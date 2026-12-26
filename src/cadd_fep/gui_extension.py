"""GUI extension for CADDForge FEP tools."""

from __future__ import annotations

import importlib.resources as resources
import json
import math
import shutil
import tempfile
from concurrent.futures import ThreadPoolExecutor
from importlib import metadata
from itertools import islice
from pathlib import Path
from typing import Any

from caddforge.core.execution import submit_prepared_workflow_job
from caddforge.core.job import Job
from caddforge.core.job_registry import get_job, record_job
from caddforge.core.result import Result
from caddforge.core.runtime_helpers import normalize_registry_path
from caddforge.gui import (
    GuiEditorSpec,
    GuiSettingsSpec,
    GuiFieldGroup,
    GuiNavItem,
    GuiRemoteModule,
    GuiResultView,
    GuiToolSpec,
)
from caddforge_gui.plugin_runtime import (
    decode_path_token,
    encode_path_token,
    ensure_job_within_run_dir,
    list_tool_jobs,
    make_staging_dir,
    move_to_directory,
    store_upload,
)
from caddforge_gui.plugin_runtime import (
    submit_gui_workflow as submit_plugin_gui_workflow,
)
from fastapi import APIRouter, File, Form, HTTPException, Request, UploadFile
from fastapi.responses import FileResponse
from starlette.concurrency import run_in_threadpool

from .openfe_rbfe_septop import settings_gui as septop_settings
from .openfe_rbfe.gui import router as hybrid_router, tool_spec as hybrid_tool_spec
from .openfe_abfe.defaults import DEFAULT_PROTOCOL_REPEATS, configure_protocol_settings
from .openfe_abfe.gui import tool_spec as abfe_tool_spec
from .openfe_abfe.workflow import OpenfeAbfeConfig, OpenfeAbfeWorkflow
from .openfe_rbfe_septop.analysis import (
    EDGE_PREVIEW,
    PREVIEW_LIGANDS,
    depiction_name,
    edge_preview,
)
from .openfe_rbfe_septop.workflow import (
    OpenfeRbfeSeptopConfig,
    OpenfeRbfeSeptopWorkflow,
    SeptopComplexInput,
)
from .rbfe import (
    LigandRecord,
    RbfeEdgeModel,
    RbfeNetworkModel,
    RbfeNetworkPlanner,
    extract_network_bundle,
    load_network,
    save_network,
)

_EXECUTOR = ThreadPoolExecutor(max_workers=2)


router = APIRouter()
router.include_router(hybrid_router)


def _runtime_input_ports(workflow) -> tuple:
    from .tool import OpenfeAbfeTool, OpenfeRbfeSeptopTool

    if isinstance(workflow, OpenfeRbfeSeptopWorkflow):
        return OpenfeRbfeSeptopTool.input_ports
    if isinstance(workflow, OpenfeAbfeWorkflow):
        return OpenfeAbfeTool.input_ports
    return ()


def _run_local(workflow, job: Job) -> None:
    submit_prepared_workflow_job(
        workflow,
        workflow.config,
        job,
        backend_name=workflow.config.backend or "local",
        local_async=True,
        input_ports=_runtime_input_ports(workflow),
    )


def _json_load_maybe(raw: str | None, *, default):
    if raw is None or not str(raw).strip():
        return default
    return json.loads(str(raw))


def _parse_multiline_list(raw: str | None) -> list[str]:
    if raw is None:
        return []
    values: list[str] = []
    for line in str(raw).replace(",", "\n").splitlines():
        item = line.strip()
        if item:
            values.append(item)
    return values


def _parse_project_compound_ids(raw: str | None) -> list[str]:
    if raw is None or not str(raw).strip():
        return []
    text = str(raw).strip()
    if text.startswith("["):
        try:
            parsed = json.loads(text)
            return [str(item).strip() for item in parsed if str(item).strip()]
        except json.JSONDecodeError:
            pass
    return _parse_multiline_list(text)


async def _store_form_upload(upload: Any, staging_dir: Path, default_name: str) -> Path | None:
    if upload is None or not getattr(upload, "filename", None):
        return None
    return await store_upload(upload, staging_dir, default_name=default_name)


async def _resolve_path_or_upload(
    form,
    *,
    file_field: str,
    path_field: str,
    staging_dir: Path,
    default_name: str,
) -> Path | None:
    upload = form.get(file_field)
    stored = await _store_form_upload(upload, staging_dir, default_name)
    if stored is not None:
        return stored.resolve()
    raw_path = str(form.get(path_field) or "").strip()
    return Path(raw_path).expanduser().resolve() if raw_path else None


async def _resolve_paths_or_uploads(
    form,
    *,
    file_field: str,
    paths_field: str,
    staging_dir: Path,
    default_prefix: str,
) -> list[Path]:
    resolved: list[Path] = []
    uploads = form.getlist(file_field)
    for idx, upload in enumerate(uploads, start=1):
        stored = await _store_form_upload(upload, staging_dir, f"{default_prefix}_{idx}.sdf")
        if stored is not None:
            resolved.append(stored.resolve())
    for raw in _parse_multiline_list(str(form.get(paths_field) or "")):
        resolved.append(Path(raw).expanduser().resolve())
    return resolved


def _molblock_to_svg(molblock: str | None) -> str | None:
    if not molblock:
        return None
    try:
        from rdkit import Chem
        from rdkit.Chem.Draw import rdMolDraw2D

        mol = Chem.MolFromMolBlock(molblock, removeHs=False)
        if mol is None:
            return None
        depiction_mol = Chem.RWMol(mol)
        hydrogen_indices_to_remove: list[int] = []
        for atom in depiction_mol.GetAtoms():
            if atom.GetAtomicNum() != 1:
                continue
            neighbors = atom.GetNeighbors()
            if len(neighbors) != 1:
                continue
            if neighbors[0].GetAtomicNum() == 6:
                hydrogen_indices_to_remove.append(atom.GetIdx())
        for atom_idx in sorted(hydrogen_indices_to_remove, reverse=True):
            depiction_mol.RemoveAtom(atom_idx)
        depiction = depiction_mol.GetMol()
        Chem.SanitizeMol(depiction)
        Chem.rdDepictor.Compute2DCoords(depiction)
        drawer = rdMolDraw2D.MolDraw2DSVG(240, 170)
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, depiction)
        drawer.FinishDrawing()
        return drawer.GetDrawingText()
    except Exception:
        return None


def _network_components(network: RbfeNetworkModel) -> list[list[str]]:
    adjacency: dict[str, set[str]] = {node.ligand_id: set() for node in network.nodes}
    for edge in network.edges:
        adjacency.setdefault(edge.source_id, set()).add(edge.target_id)
        adjacency.setdefault(edge.target_id, set()).add(edge.source_id)
    components: list[list[str]] = []
    visited: set[str] = set()
    for node in network.nodes:
        if node.ligand_id in visited:
            continue
        stack = [node.ligand_id]
        members: list[str] = []
        while stack:
            current = stack.pop()
            if current in visited:
                continue
            visited.add(current)
            members.append(current)
            stack.extend(neighbor for neighbor in adjacency.get(current, set()) if neighbor not in visited)
        components.append(members)
    return components


def _default_layout(network: RbfeNetworkModel) -> dict[str, tuple[float, float]]:
    layout: dict[str, tuple[float, float]] = {}
    components = _network_components(network)
    for comp_index, component in enumerate(components):
        base_x = 260 + (comp_index % 3) * 760
        base_y = 260 + (comp_index // 3) * 620
        if len(component) == 1:
            layout[component[0]] = (base_x, base_y)
            continue
        radius = max(180.0, 72.0 * len(component))
        for idx, ligand_id in enumerate(sorted(component)):
            angle = (2.0 * math.pi * idx) / len(component)
            layout[ligand_id] = (
                base_x + (radius * math.cos(angle)),
                base_y + (radius * math.sin(angle)),
            )
    return layout


def _serialize_network_for_gui(
    network: RbfeNetworkModel,
    *,
    saved_path: Path | None = None,
    manifest_path: Path | None = None,
    summary_path: Path | None = None,
    edge_records_path: Path | None = None,
) -> dict[str, Any]:
    payload = network.model_dump()
    edge_results = _edge_results_by_id(edge_records_path)
    defaults = _default_layout(network)
    nodes_by_id = {node.ligand_id: node for node in network.nodes}
    for node in payload["nodes"]:
        props = node.setdefault("properties", {})
        ligand_id = node["ligand_id"]
        x = props.get("layout_x")
        y = props.get("layout_y")
        if x is None or y is None:
            default_x, default_y = defaults.get(ligand_id, (200.0, 200.0))
            props["layout_x"] = float(default_x)
            props["layout_y"] = float(default_y)
            x = default_x
            y = default_y
        node["layout_x"] = float(x)
        node["layout_y"] = float(y)
        node["svg"] = _molblock_to_svg(nodes_by_id[ligand_id].molblock)
    for edge in payload["edges"]:
        scores = edge.get("scores", {})
        similarity = scores.get("similarity")
        result = edge_results.get(str(edge.get("edge_id")))
        label_parts = [edge.get("edge_kind", "edge")]
        if similarity is not None:
            label_parts.append(f"sim={similarity}")
        if result is not None:
            edge["result"] = result
            if result.get("label"):
                label_parts.append(str(result["label"]))
        edge["label"] = " · ".join(label_parts)
    return {
        "network": payload,
        "saved_path": str(saved_path) if saved_path else None,
        "transformations_manifest_path": str(manifest_path) if manifest_path else None,
        "summary_path": str(summary_path) if summary_path else None,
        "edge_records_path": str(edge_records_path) if edge_records_path else None,
        "summary_text": _summary_text_for_network(network),
    }


def _normalize_gui_network_payload(payload: dict[str, Any]) -> dict[str, Any]:
    normalized = dict(payload)
    normalized_nodes: list[dict[str, Any]] = []
    for node in payload.get("nodes", []):
        node_payload = dict(node)
        properties = dict(node_payload.get("properties") or {})
        if node_payload.get("layout_x") is not None:
            properties["layout_x"] = float(node_payload["layout_x"])
        if node_payload.get("layout_y") is not None:
            properties["layout_y"] = float(node_payload["layout_y"])
        node_payload["properties"] = properties
        node_payload.pop("layout_x", None)
        node_payload.pop("layout_y", None)
        node_payload.pop("svg", None)
        normalized_nodes.append(node_payload)

    normalized_edges: list[dict[str, Any]] = []
    for edge in payload.get("edges", []):
        edge_payload = dict(edge)
        edge_payload.pop("label", None)
        edge_payload.pop("result", None)
        normalized_edges.append(edge_payload)

    normalized["nodes"] = normalized_nodes
    normalized["edges"] = normalized_edges
    return normalized


def _deserialize_network_payload(payload: dict[str, Any]) -> RbfeNetworkModel:
    return RbfeNetworkModel.model_validate(_normalize_gui_network_payload(payload))


def _edge_key(source_id: str, target_id: str) -> frozenset[str]:
    return frozenset((source_id, target_id))


def _extension_components(network: RbfeNetworkModel) -> dict[str, set[str]]:
    adjacency: dict[str, set[str]] = {node.ligand_id: set() for node in network.nodes}
    for edge in network.edges:
        adjacency.setdefault(edge.source_id, set()).add(edge.target_id)
        adjacency.setdefault(edge.target_id, set()).add(edge.source_id)

    components: dict[str, set[str]] = {}
    visited: set[str] = set()
    for node in network.nodes:
        if node.ligand_id in visited:
            continue
        stack = [node.ligand_id]
        members: set[str] = set()
        while stack:
            ligand_id = stack.pop()
            if ligand_id in visited:
                continue
            visited.add(ligand_id)
            members.add(ligand_id)
            stack.extend(neighbor for neighbor in adjacency.get(ligand_id, set()) if neighbor not in visited)
        for ligand_id in members:
            components[ligand_id] = members
    return components


def _best_shared_clash(
    planner: RbfeNetworkPlanner,
    record_a: LigandRecord,
    record_b: LigandRecord,
) -> tuple[float, Path | None]:
    best: tuple[float, Path | None] | None = None
    for representative_protein in planner._candidate_representative_proteins([record_a, record_b]):
        source_clash = planner._clash_score_against_protein(record_a, representative_protein)
        target_clash = planner._clash_score_against_protein(record_b, representative_protein)
        shared_clash = max(source_clash, target_clash)
        if best is None or shared_clash < best[0]:
            best = (shared_clash, representative_protein)
    return best or (0.0, None)


def _extension_candidate_diagnostics(
    *,
    planner: RbfeNetworkPlanner,
    record: LigandRecord,
    existing_records: list[LigandRecord],
    pair_metrics: dict[frozenset[str], Any],
) -> list[dict[str, Any]]:
    candidates: list[dict[str, Any]] = []
    for existing_record in existing_records:
        metrics = pair_metrics.get(_edge_key(record.ligand_id, existing_record.ligand_id))
        similarity = metrics.similarity if metrics is not None else 0.0
        fingerprint_similarity = metrics.fingerprint_similarity if metrics is not None else 0.0
        shape_similarity = metrics.shape_similarity if metrics is not None else 0.0
        shared_clash, representative_protein = _best_shared_clash(planner, record, existing_record)
        rejection_reasons: list[str] = []
        if record.formal_charge != existing_record.formal_charge:
            rejection_reasons.append("formal_charge_mismatch")
        if similarity < planner.settings.compatibility_threshold:
            rejection_reasons.append("below_compatibility_threshold")
        if shared_clash > planner.settings.max_clash_score:
            rejection_reasons.append("exceeds_clash_threshold")
        candidates.append(
            {
                "ligand_id": existing_record.ligand_id,
                "display_name": existing_record.display_name,
                "formal_charge": existing_record.formal_charge,
                "similarity": round(similarity, 4),
                "fingerprint_similarity": round(fingerprint_similarity, 4),
                "shape_similarity": round(shape_similarity, 4),
                "compatible": bool(metrics.compatible) if metrics is not None else False,
                "best_shared_protein_clash_score": round(shared_clash, 4),
                "best_representative_protein_pdb": str(representative_protein) if representative_protein else None,
                "rejection_reasons": rejection_reasons,
            }
        )
    candidates.sort(
        key=lambda item: (
            item["compatible"],
            item["similarity"],
            -item["best_shared_protein_clash_score"],
        ),
        reverse=True,
    )
    return candidates


def _extension_reason_for_unconnected(
    *,
    record: LigandRecord,
    existing_records: list[LigandRecord],
    candidates: list[dict[str, Any]],
    node_edge_count: int,
    connected_to_new_only: bool,
    planner: RbfeNetworkPlanner,
) -> str:
    if not existing_records:
        return "no_existing_nodes"
    same_charge = [candidate for candidate in candidates if candidate["formal_charge"] == record.formal_charge]
    if not same_charge:
        return "formal_charge_mismatch"
    best_same_charge = same_charge[0]
    if float(best_same_charge["similarity"]) < planner.settings.compatibility_threshold:
        return "below_compatibility_threshold"
    if float(best_same_charge["best_shared_protein_clash_score"]) > planner.settings.max_clash_score:
        return "exceeds_clash_threshold"
    if connected_to_new_only:
        return "new_only_component"
    if node_edge_count == 0:
        return "no_edge_selected"
    return "not_connected_to_existing_network"


def _extension_reason_label(reason: str) -> str:
    labels = {
        "connected_to_existing_network": "connected to the existing network",
        "connected_via_new_ligands": "connected to the existing network through newly added ligands",
        "no_existing_nodes": "no existing ligands were available",
        "formal_charge_mismatch": "no existing ligand has the same formal charge",
        "below_compatibility_threshold": "best same-charge match is below the compatibility threshold",
        "exceeds_clash_threshold": "best same-charge match exceeds the shared protein clash threshold",
        "new_only_component": "only connected to newly added ligands",
        "no_edge_selected": "no edge was selected by the planner",
        "not_connected_to_existing_network": "not connected to the existing network",
    }
    return labels.get(reason, reason.replace("_", " "))


def _build_extension_report(
    *,
    existing_network: RbfeNetworkModel,
    extended_network: RbfeNetworkModel,
    input_records: list[LigandRecord],
    planner: RbfeNetworkPlanner,
) -> dict[str, Any]:
    existing_ids = {node.ligand_id for node in existing_network.nodes}
    extended_nodes = {node.ligand_id: node for node in extended_network.nodes}
    existing_edge_keys = {_edge_key(edge.source_id, edge.target_id) for edge in existing_network.edges}

    seen_ids = set(existing_ids)
    unique_new_records: list[LigandRecord] = []
    duplicate_input_ids: list[str] = []
    for record in input_records:
        if record.ligand_id in seen_ids:
            duplicate_input_ids.append(record.ligand_id)
            continue
        seen_ids.add(record.ligand_id)
        unique_new_records.append(record)

    new_record_ids = {record.ligand_id for record in unique_new_records}
    new_edges = [
        edge
        for edge in extended_network.edges
        if _edge_key(edge.source_id, edge.target_id) not in existing_edge_keys
        and (edge.source_id in new_record_ids or edge.target_id in new_record_ids)
    ]
    new_edge_ids = {edge.edge_id for edge in new_edges}

    existing_records = planner._records_for_extension(existing_network)
    all_records = existing_records + unique_new_records
    pair_metrics = planner._compute_pair_metrics(all_records)
    components = _extension_components(extended_network)

    compounds: dict[str, dict[str, Any]] = {}
    rejected_candidate_edge_count = 0
    connected_count = 0
    direct_existing_edge_count = 0
    for record in unique_new_records:
        node = extended_nodes.get(record.ligand_id)
        if node is None:
            continue
        node_edges = [
            edge
            for edge in extended_network.edges
            if record.ligand_id in {edge.source_id, edge.target_id}
        ]
        direct_existing_edges = [
            edge
            for edge in node_edges
            if (edge.source_id in existing_ids or edge.target_id in existing_ids)
        ]
        direct_existing_edge_count += len(direct_existing_edges)
        connected_existing_nodes = sorted(components.get(record.ligand_id, set()) & existing_ids)
        connected_to_existing = bool(connected_existing_nodes)
        connected_to_new_only = bool(node_edges) and not connected_to_existing
        candidates = _extension_candidate_diagnostics(
            planner=planner,
            record=record,
            existing_records=existing_records,
            pair_metrics=pair_metrics,
        )
        rejected_candidate_edge_count += sum(1 for candidate in candidates if candidate["rejection_reasons"])

        if connected_to_existing:
            connected_count += 1
            reason = "connected_to_existing_network" if direct_existing_edges else "connected_via_new_ligands"
            status = "connected"
        else:
            reason = _extension_reason_for_unconnected(
                record=record,
                existing_records=existing_records,
                candidates=candidates,
                node_edge_count=len(node_edges),
                connected_to_new_only=connected_to_new_only,
                planner=planner,
            )
            status = "unconnected"

        compounds[record.ligand_id] = {
            "ligand_id": record.ligand_id,
            "display_name": record.display_name,
            "status": status,
            "reason": reason,
            "reason_label": _extension_reason_label(reason),
            "formal_charge": record.formal_charge,
            "connected_existing_nodes": connected_existing_nodes,
            "direct_existing_edges": [edge.edge_id for edge in direct_existing_edges],
            "new_edge_ids": [edge.edge_id for edge in node_edges if edge.edge_id in new_edge_ids],
            "best_candidate": candidates[0] if candidates else None,
            "top_candidates": candidates[:5],
        }

    added_count = len(compounds)
    unconnected_count = added_count - connected_count
    return {
        "summary": {
            "input_compound_count": len(input_records),
            "added_compound_count": added_count,
            "duplicate_input_count": len(duplicate_input_ids),
            "connected_compound_count": connected_count,
            "unconnected_compound_count": unconnected_count,
            "new_edge_count": len(new_edges),
            "direct_existing_edge_count": direct_existing_edge_count,
            "rejected_candidate_edge_count": rejected_candidate_edge_count,
        },
        "thresholds": {
            "compatibility_threshold": planner.settings.compatibility_threshold,
            "project_assignment_threshold": planner.settings.project_assignment_threshold,
            "local_cluster_threshold": planner.settings.local_cluster_threshold,
            "max_clash_score": planner.settings.max_clash_score,
        },
        "new_edge_ids": sorted(new_edge_ids),
        "duplicate_input_ids": duplicate_input_ids,
        "compounds": compounds,
    }


def _node_to_record(node: Any) -> LigandRecord:
    try:
        from rdkit import Chem
    except Exception as exc:
        raise RuntimeError("RDKit is required for ligand-network editing.") from exc
    mol = Chem.MolFromMolBlock(node.molblock, removeHs=False) if node.molblock else None
    return LigandRecord(
        ligand_id=node.ligand_id,
        display_name=node.display_name,
        mol=mol,
        canonical_smiles=node.canonical_smiles,
        formal_charge=node.formal_charge,
        protein_pdb=Path(node.protein_pdb) if node.protein_pdb else None,
        is_project_compound=node.is_project_compound,
        clash_score=node.clash_score,
        source_kind=node.source_kind,
        source_key=node.source_key,
        properties=dict(node.properties),
        molblock=node.molblock,
    )


def _component_id_for_manual_edge(network: RbfeNetworkModel, source_id: str, target_id: str) -> str:
    for edge in network.edges:
        if source_id in {edge.source_id, edge.target_id} or target_id in {edge.source_id, edge.target_id}:
            return edge.component_id
    nodes = {node.ligand_id: node for node in network.nodes}
    charge = nodes[source_id].formal_charge
    return f"charge_{charge}_manual"


def _representative_protein_for_manual_edge(
    network: RbfeNetworkModel,
    source_id: str,
    target_id: str,
) -> Path | None:
    component_id = _component_id_for_manual_edge(network, source_id, target_id)
    for item in network.metadata.get("components", []):
        if item.get("component_id") == component_id:
            raw = item.get("representative_protein_pdb")
            return Path(str(raw)).resolve() if raw else None
    for edge in network.edges:
        if edge.component_id == component_id and edge.protein_pdb:
            return Path(edge.protein_pdb).resolve()
    return None


def _manual_edge_from_nodes(network: RbfeNetworkModel, source_id: str, target_id: str) -> RbfeEdgeModel:
    nodes = {node.ligand_id: node for node in network.nodes}
    if source_id not in nodes or target_id not in nodes:
        raise ValueError("Selected ligands could not be found in the network.")
    source_node = nodes[source_id]
    target_node = nodes[target_id]
    if source_node.formal_charge != target_node.formal_charge:
        raise ValueError("Ligands with different formal charge cannot be connected.")
    planner = RbfeNetworkPlanner()
    source_record = _node_to_record(source_node)
    target_record = _node_to_record(target_node)
    metrics = planner._pair_metrics(source_record, target_record)
    representative_protein = _representative_protein_for_manual_edge(network, source_id, target_id)
    if representative_protein is None:
        candidates = planner._candidate_representative_proteins([source_record, target_record])
        scored_candidates: list[tuple[float, float, Path | None]] = []
        for candidate in candidates:
            source_clash = planner._clash_score_against_protein(source_record, candidate)
            target_clash = planner._clash_score_against_protein(target_record, candidate)
            scored_candidates.append((max(source_clash, target_clash), source_clash + target_clash, candidate))
        scored_candidates.sort(key=lambda item: (item[0], item[1]))
        representative_protein = scored_candidates[0][2] if scored_candidates else None
    source_clash = planner._clash_score_against_protein(source_record, representative_protein)
    target_clash = planner._clash_score_against_protein(target_record, representative_protein)
    scores: dict[str, float | int | str] = {
        "similarity": round(metrics.similarity, 4),
        "fingerprint_similarity": round(metrics.fingerprint_similarity, 4),
        "shape_similarity": round(metrics.shape_similarity, 4),
        "source_clash_score": round(source_clash, 4),
        "target_clash_score": round(target_clash, 4),
        "shared_protein_clash_score": round(max(source_clash, target_clash), 4),
        "compatible": "true" if metrics.compatible else "false",
    }
    if representative_protein is not None:
        scores["representative_protein_pdb"] = str(representative_protein)
    return RbfeEdgeModel(
        edge_id=f"{source_id}__{target_id}",
        source_id=source_id,
        target_id=target_id,
        edge_kind="manual",
        protein_source_id=source_id,
        protein_pdb=str(representative_protein) if representative_protein else None,
        component_id=_component_id_for_manual_edge(network, source_id, target_id),
        scores=scores,
        rationale=["manual edge"],
    )


def _summary_text_for_network(network: RbfeNetworkModel) -> str:
    charge_buckets: dict[int, list[str]] = {}
    for node in network.nodes:
        charge_buckets.setdefault(node.formal_charge, []).append(node.ligand_id)
    lines = [
        "SepTop RBFE Ligand Network Summary",
        "",
        f"Total ligands: {len(network.nodes)}",
        f"Total edges: {len(network.edges)}",
        "",
        "Formal charge buckets:",
    ]
    for charge in sorted(charge_buckets):
        ligands = sorted(charge_buckets[charge])
        lines.append(f"- charge {charge}: {len(ligands)} ligands -> {', '.join(ligands)}")
    lines.extend(["", "Edges:"])
    for edge in network.edges:
        clash = edge.scores.get("shared_protein_clash_score", "n/a")
        lines.append(
            f"- {edge.source_id} -> {edge.target_id} "
            f"[{edge.edge_kind}, similarity={edge.scores.get('similarity', 'n/a')}, "
            f"shared_clash={clash}]"
        )
    return "\n".join(lines) + "\n"


def _edge_results_by_id(
    edge_records_path: Path | None, *, committed_only: bool = False
) -> dict[str, dict[str, Any]]:
    if edge_records_path is None or not edge_records_path.exists():
        return {}
    results: dict[str, dict[str, Any]] = {}
    directories = edge_records_path.iterdir()
    legacy_bytes = 32 * 1024 * 1024
    if committed_only:
        directories = islice(directories, 4000)
    for record_dir in directories:
        if not record_dir.is_dir():
            continue
        record_path = record_dir / "record.json"
        results_path = record_dir / "openfe_results.json"
        if not record_path.exists() or not results_path.exists():
            continue
        try:
            preview_path = record_dir / EDGE_PREVIEW
            read_preview = committed_only and preview_path.is_file()
            source = preview_path if read_preview else results_path
            if committed_only:
                marker = record_dir / "completed.marker"
                if not marker.is_file() or not all(
                    path.resolve().is_relative_to(edge_records_path)
                    for path in (record_path, source, marker)
                ):
                    continue
                max_source_bytes = 8 * 1024 if read_preview else 16 * 1024 * 1024
                source_bytes = source.stat().st_size
                if record_path.stat().st_size > 64 * 1024 or source_bytes > max_source_bytes:
                    continue
                if not read_preview:
                    if source_bytes > legacy_bytes:
                        continue
                    legacy_bytes -= source_bytes
            record = json.loads(record_path.read_text(encoding="utf-8"))
            if not isinstance(record, dict):
                continue
            edge_id = str(record.get("edge_id") or "").strip()
            if not edge_id:
                continue
            if committed_only and str(record.get("status", "")).lower() not in {"completed", "reused"}:
                continue
            payload = json.loads(source.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        if committed_only:
            preview = payload if read_preview else edge_preview(payload)
            if isinstance(preview, dict) and isinstance(preview.get("label"), str):
                spread = preview.get("uncertainty")
                results[edge_id] = {
                    "label": preview["label"],
                    "status": "Complete",
                    "uncertainty": spread if isinstance(spread, (int, float)) and math.isfinite(spread) and spread >= 0 else None,
                }
            continue
        summary = _summarize_openfe_results(payload)
        if summary is None:
            summary = {
                "status": str(record.get("status") or "completed"),
                "label": str(record.get("status") or "completed"),
            }
        summary["record_dir"] = str(record_dir)
        summary["status"] = str(record.get("status") or summary.get("status") or "completed")
        results[edge_id] = summary
    return results


def _summarize_openfe_results(payload: Any) -> dict[str, Any] | None:
    estimate = _find_result_value(payload, ("estimate", "ddg", "delta_delta_g", "dg", "delta_g"))
    uncertainty = _find_result_value(payload, ("uncertainty", "error", "stderr", "std_error"))
    if estimate is None:
        return None
    label = f"ddG={estimate['display']}"
    if uncertainty is not None:
        label = f"{label}+/-{uncertainty['display']}"
    result: dict[str, Any] = {
        "label": label,
        "estimate": estimate["value"],
    }
    if estimate.get("unit"):
        result["unit"] = estimate["unit"]
    if uncertainty is not None:
        result["uncertainty"] = uncertainty["value"]
        if uncertainty.get("unit") and "unit" not in result:
            result["unit"] = uncertainty["unit"]
    return result


def _find_result_value(payload: Any, names: tuple[str, ...]) -> dict[str, Any] | None:
    if isinstance(payload, dict):
        for key, value in payload.items():
            normalized = _normalize_result_key(key)
            if normalized in names:
                parsed = _parse_result_value(value)
                if parsed is not None:
                    return parsed
        for value in payload.values():
            found = _find_result_value(value, names)
            if found is not None:
                return found
    elif isinstance(payload, list):
        for value in payload:
            found = _find_result_value(value, names)
            if found is not None:
                return found
    return None


def _normalize_result_key(key: Any) -> str:
    return str(key).strip().lower().replace("-", "_").replace(" ", "_")


def _parse_result_value(value: Any) -> dict[str, Any] | None:
    if isinstance(value, (int, float)):
        return {"value": float(value), "display": _format_result_number(float(value)), "unit": None}
    if isinstance(value, str):
        try:
            number = float(value)
        except ValueError:
            return {"value": value, "display": value, "unit": None}
        return {"value": number, "display": _format_result_number(number), "unit": None}
    if not isinstance(value, dict):
        return None

    raw_value = None
    for key in ("magnitude", "value", "val", "mean", "estimate"):
        if key in value:
            raw_value = value[key]
            break
    if raw_value is None:
        return None
    try:
        number = float(raw_value)
    except (TypeError, ValueError):
        return None
    unit = value.get("unit") or value.get("units")
    unit_text = str(unit) if unit is not None else None
    display = _format_result_number(number)
    if unit_text:
        display = f"{display} {unit_text}"
    return {"value": number, "display": display, "unit": unit_text}


def _format_result_number(value: float) -> str:
    return f"{value:.3g}"


async def _network_from_shared_inputs(form, staging_dir: Path) -> tuple[RbfeNetworkModel, Path]:
    workflow = await _shared_input_workflow(form, staging_dir)
    def plan():
        return workflow._planner().build_network(tool_name=workflow.tool_name,
            records=workflow._load_ligand_records(), network_mode="create")
    network = await run_in_threadpool(plan)
    return network, staging_dir


async def _shared_input_workflow(form, staging_dir: Path) -> OpenfeRbfeSeptopWorkflow:
    protein_pdb = await _resolve_path_or_upload(
        form,
        file_field="protein_pdb_file",
        path_field="protein_pdb_path",
        staging_dir=staging_dir,
        default_name="protein.pdb",
    )
    ligand_paths = []
    ligand_single = await _resolve_path_or_upload(
        form,
        file_field="ligand_sdf_file",
        path_field="ligand_sdf_path",
        staging_dir=staging_dir,
        default_name="ligands.sdf",
    )
    if ligand_single is not None:
        ligand_paths.append(ligand_single)
    ligand_paths.extend(
        await _resolve_paths_or_uploads(
            form,
            file_field="ligand_sdf_files",
            paths_field="ligand_sdf_paths",
            staging_dir=staging_dir,
            default_prefix="ligands",
        )
    )
    if protein_pdb is None or not ligand_paths:
        raise HTTPException(status_code=400, detail="Provide one protein and at least one ligand SDF.")
    primary = ligand_paths[0]
    config = OpenfeRbfeSeptopConfig(
        operation_mode="plan",
        ligand_sdf=primary,
        ligand_sdfs=ligand_paths[1:],
        protein_pdb=protein_pdb,
        project_compound_ids=_parse_project_compound_ids(str(form.get("project_compound_ids") or "")),
        backend="local",
        run_directory=staging_dir,
        registry_path=staging_dir / "job_registry.sqlite",
    )
    return OpenfeRbfeSeptopWorkflow(config)


async def _network_from_complex_inputs(form, staging_dir: Path) -> tuple[RbfeNetworkModel, Path]:
    workflow = await _complex_input_workflow(form, staging_dir)
    def plan():
        return workflow._planner().build_network(tool_name=workflow.tool_name,
            records=workflow._load_ligand_records(), network_mode="create")
    network = await run_in_threadpool(plan)
    return network, staging_dir


async def _complex_input_workflow(form, staging_dir: Path) -> OpenfeRbfeSeptopWorkflow:
    entries = _json_load_maybe(str(form.get("complex_entries") or "[]"), default=[])
    complexes: list[SeptopComplexInput] = []
    for idx, entry in enumerate(entries):
        protein_pdb = None
        ligand_sdf = None
        if entry.get("protein_mode") == "upload":
            protein_pdb = await _store_form_upload(
                form.get(entry["protein_file_field"]),
                staging_dir,
                f"complex_{idx + 1}_protein.pdb",
            )
        else:
            raw = str(entry.get("protein_path") or "").strip()
            protein_pdb = Path(raw).expanduser().resolve() if raw else None
        if entry.get("ligand_mode") == "upload":
            ligand_sdf = await _store_form_upload(
                form.get(entry["ligand_file_field"]),
                staging_dir,
                f"complex_{idx + 1}_ligand.sdf",
            )
        else:
            raw = str(entry.get("ligand_path") or "").strip()
            ligand_sdf = Path(raw).expanduser().resolve() if raw else None
        if protein_pdb is None or ligand_sdf is None:
            raise HTTPException(status_code=400, detail="Each complex row requires protein and ligand input.")
        complexes.append(
            SeptopComplexInput(
                protein_pdb=protein_pdb.resolve(),
                ligand_sdf=ligand_sdf.resolve(),
                ligand_index=int(entry.get("ligand_index") or 0),
            )
        )
    if not complexes:
        raise HTTPException(status_code=400, detail="Add at least one complex entry.")
    config = OpenfeRbfeSeptopConfig(
        operation_mode="plan",
        complexes=complexes,
        project_compound_ids=_parse_project_compound_ids(str(form.get("project_compound_ids") or "")),
        backend="local",
        run_directory=staging_dir,
        registry_path=staging_dir / "job_registry.sqlite",
    )
    return OpenfeRbfeSeptopWorkflow(config)


def _network_summary_path_for(json_path: Path) -> Path:
    return json_path.with_name(f"{json_path.stem}_summary.txt")


def _persist_network_bundle(network: RbfeNetworkModel, json_path: Path) -> dict[str, Path]:
    graphml_path = json_path.with_suffix(".graphml")
    summary_path = _network_summary_path_for(json_path)
    save_network(network, json_path=json_path, graphml_path=graphml_path)
    summary_path.write_text(_summary_text_for_network(network), encoding="utf-8")
    return {
        "json_path": json_path,
        "graphml_path": graphml_path,
        "summary_path": summary_path,
    }


def _normalized_json_upload_path(path: Path, fallback_name: str) -> Path:
    if path.suffix.lower() == ".json":
        return path
    return path / fallback_name


def _parse_settings_overrides(raw: str | None) -> dict[str, Any]:
    text = str(raw or "").strip()
    if not text:
        return {}
    try:
        parsed = json.loads(text)
    except json.JSONDecodeError as exc:
        raise HTTPException(status_code=400, detail="settings_overrides must be valid JSON.") from exc
    if not isinstance(parsed, dict):
        raise HTTPException(status_code=400, detail="settings_overrides must be a JSON object.")
    return parsed


def _collect_sbatch_options(raw: str | None) -> list[str]:
    values: list[str] = []
    for item in str(raw or "").replace(",", "\n").splitlines():
        value = item.strip()
        if value:
            values.append(value)
    return values


def _job_response_payload(job: Job) -> dict[str, Any]:
    return {
        "job_id": job.id,
        "run_directory": str(job.run_directory) if job.run_directory else None,
        "status": job.status.value,
        "metadata": job.metadata,
    }


def _write_gui_network_to_path(network: RbfeNetworkModel, path: Path) -> dict[str, Path]:
    path.parent.mkdir(parents=True, exist_ok=True)
    return _persist_network_bundle(network, path)


def _path_is_within(path: Path, root: Path) -> bool:
    try:
        path.relative_to(root)
    except ValueError:
        return False
    return True


def _network_protein_path_values(network: RbfeNetworkModel) -> list[str]:
    values: list[str] = []
    for node in network.nodes:
        if node.protein_pdb:
            values.append(node.protein_pdb)
    for edge in network.edges:
        if edge.protein_pdb:
            values.append(edge.protein_pdb)
        protein = edge.scores.get("representative_protein_pdb")
        if protein:
            values.append(str(protein))
    for component in network.metadata.get("components", []):
        if not isinstance(component, dict):
            continue
        protein = component.get("representative_protein_pdb")
        if protein:
            values.append(str(protein))
    return sorted(set(values))


def _unique_copied_input_path(source: Path, destination_dir: Path, used_names: set[str]) -> Path:
    base_name = source.name or "protein.pdb"
    if base_name not in used_names and not (destination_dir / base_name).exists():
        used_names.add(base_name)
        return destination_dir / base_name

    stem = source.stem or "protein"
    suffix = source.suffix or ".pdb"
    index = 1
    while True:
        name = f"{stem}_{index}{suffix}"
        if name not in used_names and not (destination_dir / name).exists():
            used_names.add(name)
            return destination_dir / name
        index += 1


def _copy_network_protein_inputs_to_job(
    network: RbfeNetworkModel,
    *,
    source_network_dir: Path,
    job_dir: Path,
) -> dict[str, str]:
    destination_dir = job_dir / "network_inputs"
    upload_root = (Path(tempfile.gettempdir()) / "caddforge-uploads").resolve()
    mapping: dict[str, str] = {}
    copied_by_source: dict[Path, str] = {}
    used_names: set[str] = set()

    for value in _network_protein_path_values(network):
        raw_path = Path(value).expanduser()
        source = raw_path if raw_path.is_absolute() else source_network_dir / raw_path
        source = source.resolve()
        if _path_is_within(source, job_dir):
            continue
        if not source.exists():
            if _path_is_within(source, upload_root):
                raise HTTPException(
                    status_code=400,
                    detail=(
                        "The selected RBFE network references an uploaded protein "
                        f"that is no longer available: {source}"
                    ),
                )
            continue
        if source not in copied_by_source:
            destination_dir.mkdir(parents=True, exist_ok=True)
            target = _unique_copied_input_path(source, destination_dir, used_names)
            shutil.copyfile(source, target)
            copied_by_source[source] = str(target.resolve())
        mapping[value] = copied_by_source[source]
        mapping[str(source)] = copied_by_source[source]

    return mapping


def _rewrite_network_protein_paths(network: RbfeNetworkModel, mapping: dict[str, str]) -> RbfeNetworkModel:
    if not mapping:
        return network
    payload = network.model_dump()
    for node in payload.get("nodes", []):
        protein = node.get("protein_pdb")
        if protein in mapping:
            node["protein_pdb"] = mapping[protein]
    for edge in payload.get("edges", []):
        protein = edge.get("protein_pdb")
        if protein in mapping:
            edge["protein_pdb"] = mapping[protein]
        scores = edge.get("scores")
        if isinstance(scores, dict):
            protein = scores.get("representative_protein_pdb")
            if protein in mapping:
                scores["representative_protein_pdb"] = mapping[protein]
    metadata = payload.get("metadata")
    if isinstance(metadata, dict):
        for component in metadata.get("components", []):
            if not isinstance(component, dict):
                continue
            protein = component.get("representative_protein_pdb")
            if protein in mapping:
                component["representative_protein_pdb"] = mapping[protein]
    return RbfeNetworkModel.model_validate(payload)


def _finalize_gui_network_for_job(network_path: Path, job_dir: Path) -> Path:
    network_path = network_path.resolve()
    job_dir = job_dir.resolve()
    try:
        network = load_network(network_path)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Invalid existing network: {exc}") from exc

    mapping = _copy_network_protein_inputs_to_job(
        network,
        source_network_dir=network_path.parent,
        job_dir=job_dir,
    )
    network = _rewrite_network_protein_paths(network, mapping)
    target_path = job_dir / network_path.name
    artifacts = _write_gui_network_to_path(network, target_path)
    return artifacts["json_path"].resolve()


def _copytree_without_metadata(source_dir: Path, target_dir: Path) -> None:
    if not source_dir.exists():
        return
    if target_dir.exists():
        shutil.rmtree(target_dir)
    target_dir.mkdir(parents=True, exist_ok=False)
    for source in source_dir.rglob("*"):
        rel = source.relative_to(source_dir)
        target = target_dir / rel
        if source.is_dir():
            target.mkdir(parents=True, exist_ok=True)
            continue
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source, target)


def _resolve_edge_records_dir(raw_path: str | None) -> Path | None:
    raw = str(raw_path or "").strip()
    if not raw:
        return None
    path = Path(raw).expanduser().resolve()
    if not path.exists() or not path.is_dir():
        raise HTTPException(status_code=400, detail="edge_records_path must point to an existing directory.")
    return path


async def _resolve_gui_json_input(
    form,
    *,
    file_field: str,
    path_field: str,
    staging_dir: Path,
    default_name: str,
) -> Path | None:
    resolved = await _resolve_path_or_upload(
        form,
        file_field=file_field,
        path_field=path_field,
        staging_dir=staging_dir,
        default_name=default_name,
    )
    if resolved is None:
        return None
    return resolved.resolve()


async def _resolve_gui_bundle_input(
    form,
    *,
    file_field: str,
    path_field: str,
    staging_dir: Path,
    default_name: str,
) -> Path | None:
    resolved = await _resolve_path_or_upload(
        form,
        file_field=file_field,
        path_field=path_field,
        staging_dir=staging_dir,
        default_name=default_name,
    )
    if resolved is None:
        return None
    return resolved.resolve()


def _submit_gui_workflow(workflow, job: Job) -> dict[str, Any]:
    backend_name = workflow.config.backend or "local"
    if not isinstance(workflow, OpenfeRbfeSeptopWorkflow) and backend_name != "local":
        raise HTTPException(status_code=400, detail="Only local backend is supported for GUI runs.")
    return submit_plugin_gui_workflow(
        workflow.config,
        workflow,
        job,
        backend_name=backend_name,
        local_async=backend_name == "local",
    )


@router.get("/openfe-rbfe-septop/config")
def openfe_rbfe_septop_config() -> dict[str, Any]:
    """Return example config for the OpenFE SepTop RBFE tool."""
    return {"config": OpenfeRbfeSeptopConfig.example_dict()}


@router.get("/openfe-rbfe-septop/settings")
def openfe_rbfe_septop_settings() -> dict[str, Any]:
    """Return default SepTop protocol settings."""
    try:
        from openfe.protocols.openmm_septop import SepTopProtocol
    except ModuleNotFoundError as exc:
        raise HTTPException(status_code=500, detail="OpenFE dependencies are missing.") from exc

    settings = SepTopProtocol.default_settings()
    return {"settings": settings.model_dump()}


@router.get("/openfe-rbfe-septop/jobs")
def openfe_rbfe_septop_jobs() -> dict[str, Any]:
    """List OpenFE SepTop RBFE jobs from the registry."""
    return {"items": list_tool_jobs("openfe-rbfe-septop", section="fep")}


def _gui_runs_root(request: Request) -> Path:
    workbench = getattr(request.app.state, "workbench", None)
    return workbench.state_root / "networks" if workbench is not None else Path("runs")


@router.post("/openfe-rbfe-septop/network/build")
async def openfe_rbfe_septop_network_build(request: Request) -> dict[str, Any]:
    """Create or load a ligand network for GUI editing."""
    form = await request.form()
    input_mode = str(form.get("input_mode") or "shared").strip() or "shared"
    staging_dir = make_staging_dir(runs_root=_gui_runs_root(request))

    if input_mode == "shared":
        network, _ = await _network_from_shared_inputs(form, staging_dir)
        artifacts = _write_gui_network_to_path(network, staging_dir / "ligand_network.json")
        return await run_in_threadpool(_serialize_network_for_gui,
            network,
            saved_path=artifacts["json_path"],
            summary_path=artifacts["summary_path"],
        )

    if input_mode == "complexes":
        network, _ = await _network_from_complex_inputs(form, staging_dir)
        artifacts = _write_gui_network_to_path(network, staging_dir / "ligand_network.json")
        return await run_in_threadpool(_serialize_network_for_gui,
            network,
            saved_path=artifacts["json_path"],
            summary_path=artifacts["summary_path"],
        )

    if input_mode == "existing_network":
        network_path = await _resolve_gui_json_input(
            form,
            file_field="existing_network_file",
            path_field="existing_network_path",
            staging_dir=staging_dir,
            default_name="ligand_network.json",
        )
        if network_path is None or not network_path.exists():
            raise HTTPException(status_code=400, detail="Provide an existing ligand_network.json file.")
        network = load_network(network_path)
        summary_path = _network_summary_path_for(network_path)
        return await run_in_threadpool(_serialize_network_for_gui,
            network,
            saved_path=network_path,
            summary_path=summary_path if summary_path.exists() else None,
        )

    if input_mode == "existing_bundle":
        bundle_path = await _resolve_gui_bundle_input(
            form,
            file_field="existing_network_bundle_file",
            path_field="existing_network_bundle_path",
            staging_dir=staging_dir,
            default_name="ligand_network_bundle.zip",
        )
        if bundle_path is None or not bundle_path.exists():
            raise HTTPException(status_code=400, detail="Provide an existing ligand_network_bundle.zip file.")
        try:
            loaded_bundle = extract_network_bundle(
                bundle_path,
                extract_dir=staging_dir / "network_bundle",
            )
        except Exception as exc:
            raise HTTPException(status_code=400, detail=f"Invalid RBFE network bundle: {exc}") from exc
        artifacts = _write_gui_network_to_path(loaded_bundle.network, staging_dir / "ligand_network.json")
        edge_records_path = None
        if loaded_bundle.edge_records_dir is not None:
            edge_records_path = staging_dir / "edge_records"
            _copytree_without_metadata(loaded_bundle.edge_records_dir, edge_records_path)
        return await run_in_threadpool(_serialize_network_for_gui,
            loaded_bundle.network,
            saved_path=artifacts["json_path"],
            summary_path=artifacts["summary_path"],
            edge_records_path=edge_records_path,
        )

    if input_mode == "existing_transformations":
        manifest_path = await _resolve_gui_json_input(
            form,
            file_field="existing_transformations_manifest_file",
            path_field="existing_transformations_manifest_path",
            staging_dir=staging_dir,
            default_name="transformations_manifest.json",
        )
        if manifest_path is None or not manifest_path.exists():
            raise HTTPException(
                status_code=400,
                detail="Provide an existing transformations_manifest.json file.",
            )
        return {
            "network": None,
            "saved_path": None,
            "transformations_manifest_path": str(manifest_path),
            "summary_path": None,
            "summary_text": None,
        }

    raise HTTPException(status_code=400, detail=f"Unsupported input_mode: {input_mode}")


@router.post("/openfe-rbfe-septop/network/extend")
async def openfe_rbfe_septop_network_extend(request: Request) -> dict[str, Any]:
    """Extend an existing ligand network with new compounds."""
    form = await request.form()
    input_mode = str(form.get("input_mode") or "shared").strip() or "shared"
    network_json = str(form.get("network_json") or "").strip()
    if not network_json:
        raise HTTPException(status_code=400, detail="network_json is required for extension.")

    try:
        existing_network = _deserialize_network_payload(json.loads(network_json))
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Invalid network_json: {exc}") from exc

    staging_dir = make_staging_dir(runs_root=_gui_runs_root(request))
    if input_mode == "shared":
        workflow = await _shared_input_workflow(form, staging_dir)
    elif input_mode == "complexes":
        workflow = await _complex_input_workflow(form, staging_dir)
    else:
        raise HTTPException(
            status_code=400,
            detail="Extension only supports shared protein+ligands or complexes inputs.",
        )

    planner = RbfeNetworkPlanner(settings=existing_network.planner_settings)
    input_records = workflow._load_ligand_records()
    network = planner.build_network(
        tool_name="openfe-rbfe-septop",
        records=input_records,
        existing_network=existing_network,
        network_mode="extend",
    )
    extension_report = _build_extension_report(
        existing_network=existing_network,
        extended_network=network,
        input_records=input_records,
        planner=planner,
    )
    saved_path_raw = str(form.get("saved_path") or "").strip()
    saved_path = Path(saved_path_raw).expanduser().resolve() if saved_path_raw else None
    edge_records_path = _resolve_edge_records_dir(str(form.get("edge_records_path") or ""))
    payload = _serialize_network_for_gui(
        network,
        saved_path=saved_path,
        edge_records_path=edge_records_path,
    )
    payload["extension_report"] = extension_report
    return payload


@router.post("/openfe-rbfe-septop/network/save")
def openfe_rbfe_septop_network_save(payload: dict[str, Any], request: Request) -> dict[str, Any]:
    """Persist an edited ligand network."""
    raw_network = payload.get("network")
    if not isinstance(raw_network, dict):
        raise HTTPException(status_code=400, detail="Payload must contain a 'network' object.")
    try:
        network = _deserialize_network_payload(raw_network)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Invalid network payload: {exc}") from exc

    target_raw = str(payload.get("target_path") or payload.get("saved_path") or "").strip()
    if target_raw:
        target_path = Path(target_raw).expanduser().resolve()
    else:
        target_path = make_staging_dir(runs_root=_gui_runs_root(request)) / "ligand_network.json"
    artifacts = _write_gui_network_to_path(network, _normalized_json_upload_path(target_path, "ligand_network.json"))
    edge_records_path = _resolve_edge_records_dir(str(payload.get("edge_records_path") or ""))
    if edge_records_path is not None:
        target_edge_records = artifacts["json_path"].parent / "edge_records"
        if edge_records_path.resolve() != target_edge_records.resolve():
            _copytree_without_metadata(edge_records_path, target_edge_records)
        edge_records_path = target_edge_records
    return _serialize_network_for_gui(
        network,
        saved_path=artifacts["json_path"],
        summary_path=artifacts["summary_path"],
        edge_records_path=edge_records_path,
    )


@router.post("/openfe-rbfe-septop/network/score-edge")
def openfe_rbfe_septop_score_edge(payload: dict[str, Any]) -> dict[str, Any]:
    """Calculate metadata for a manually added ligand-network edge."""
    raw_network = payload.get("network")
    if not isinstance(raw_network, dict):
        raise HTTPException(status_code=400, detail="Payload must contain a 'network' object.")
    try:
        network = _deserialize_network_payload(raw_network)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Invalid network payload: {exc}") from exc

    source_id = str(payload.get("source_id") or "").strip()
    target_id = str(payload.get("target_id") or "").strip()
    if not source_id or not target_id or source_id == target_id:
        raise HTTPException(status_code=400, detail="Select two distinct ligand nodes.")

    existing = {
        frozenset((edge.source_id, edge.target_id))
        for edge in network.edges
    }
    if frozenset((source_id, target_id)) in existing:
        raise HTTPException(status_code=400, detail="That edge already exists.")

    try:
        edge = _manual_edge_from_nodes(network, source_id, target_id)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    edge_payload = edge.model_dump()
    similarity = edge.scores.get("similarity")
    edge_payload["label"] = (
        f"{edge.edge_kind} · sim={similarity}"
        if similarity is not None
        else edge.edge_kind
    )
    return {"edge": edge_payload}


@router.post("/openfe-rbfe-septop/run-upload")
async def openfe_rbfe_septop_run_upload(request: Request) -> dict[str, Any]:
    """Submit an OpenFE SepTop RBFE job from the GUI."""
    form = await request.form()
    backend = str(form.get("backend") or "local").strip() or "local"
    operation_mode = str(form.get("operation_mode") or "run").strip() or "run"
    staging_dir = make_staging_dir(runs_root=Path("runs"))

    raw_network_json = str(form.get("network_json") or "").strip()
    saved_path_raw = str(form.get("saved_path") or "").strip()
    manifest_path = await _resolve_gui_json_input(
        form,
        file_field="existing_transformations_manifest_file",
        path_field="existing_transformations_manifest_path",
        staging_dir=staging_dir,
        default_name="transformations_manifest.json",
    )
    existing_network_input = await _resolve_gui_json_input(
        form,
        file_field="existing_network_file",
        path_field="existing_network_path",
        staging_dir=staging_dir,
        default_name="ligand_network.json",
    )
    edge_records_path = _resolve_edge_records_dir(str(form.get("edge_records_path") or ""))

    network_path: Path | None = None
    if raw_network_json:
        try:
            network = _deserialize_network_payload(json.loads(raw_network_json))
        except Exception as exc:
            raise HTTPException(status_code=400, detail=f"Invalid network_json: {exc}") from exc
        network_artifacts = _write_gui_network_to_path(network, staging_dir / "ligand_network.json")
        network_path = network_artifacts["json_path"]
    elif existing_network_input is not None:
        network_path = existing_network_input.resolve()

    env_pack_path = await _store_form_upload(form.get("slurm_env_pack_file"), staging_dir, "slurm_env_pack.bin")
    wheelhouse_path = await _store_form_upload(
        form.get("slurm_wheelhouse_file"),
        staging_dir,
        "slurm_wheelhouse.bin",
    )
    requirements_path = await _store_form_upload(
        form.get("slurm_requirements_file"),
        staging_dir,
        "slurm_requirements.txt",
    )

    try:
        config = OpenfeRbfeSeptopConfig(
            operation_mode=operation_mode,
            existing_network_path=network_path,
            existing_transformations_manifest_path=manifest_path,
            backend=backend,
            job_name=(str(form.get("job_name") or "").strip() or None),
            slurm_partition=(str(form.get("slurm_partition") or "").strip() or None),
            slurm_time=(str(form.get("slurm_time") or "").strip() or None),
            slurm_account=(str(form.get("slurm_account") or "").strip() or None),
            slurm_env_pack_path=env_pack_path or (str(form.get("slurm_env_pack_path") or "").strip() or None),
            slurm_wheelhouse_path=wheelhouse_path
            or (str(form.get("slurm_wheelhouse_path") or "").strip() or None),
            slurm_requirements_path=requirements_path
            or (str(form.get("slurm_requirements_path") or "").strip() or None),
            sbatch_options=_collect_sbatch_options(str(form.get("sbatch_options") or "")),
            protocol_repeats=int(str(form.get("protocol_repeats") or "").strip())
            if str(form.get("protocol_repeats") or "").strip()
            else None,
            settings_overrides=_parse_settings_overrides(str(form.get("settings_overrides") or "")),
            run_directory=None,
        )
    except HTTPException:
        raise
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc
    workflow = OpenfeRbfeSeptopWorkflow(config)
    normalize_registry_path(workflow.config)
    job = workflow.prepare_job()
    if job.run_directory is None:
        raise HTTPException(status_code=500, detail="Job run directory was not created.")

    job_dir = Path(job.run_directory).resolve()
    job_dir.mkdir(parents=True, exist_ok=True)
    final_network_path: Path | None = None
    final_manifest_path: Path | None = None
    final_env_pack: Path | None = None
    final_wheelhouse: Path | None = None
    final_requirements: Path | None = None
    final_edge_records_path: Path | None = None

    if network_path is not None:
        final_network_path = _finalize_gui_network_for_job(network_path, job_dir)
    if manifest_path is not None and staging_dir in manifest_path.parents:
        final_manifest_path = move_to_directory(manifest_path, job_dir)
    else:
        final_manifest_path = manifest_path
    final_env_pack = move_to_directory(env_pack_path, job_dir)
    final_wheelhouse = move_to_directory(wheelhouse_path, job_dir)
    final_requirements = move_to_directory(requirements_path, job_dir)
    if edge_records_path is not None:
        final_edge_records_path = job_dir / "edge_records"
        if edge_records_path.resolve() != final_edge_records_path.resolve():
            _copytree_without_metadata(edge_records_path, final_edge_records_path)
        else:
            final_edge_records_path = edge_records_path

    workflow.config.existing_network_path = final_network_path
    workflow.config.existing_transformations_manifest_path = final_manifest_path
    workflow.config.edge_records_path = final_edge_records_path
    workflow.config.slurm_env_pack_path = final_env_pack or workflow.config.slurm_env_pack_path
    workflow.config.slurm_wheelhouse_path = final_wheelhouse or workflow.config.slurm_wheelhouse_path
    workflow.config.slurm_requirements_path = (
        final_requirements or workflow.config.slurm_requirements_path
    )
    workflow._write_config(job_dir)
    if saved_path_raw:
        job.metadata["source_network_path"] = saved_path_raw
    if final_network_path is not None:
        job.metadata["existing_network_path"] = str(final_network_path)
    if final_edge_records_path is not None:
        job.metadata["edge_records_path"] = str(final_edge_records_path)
    if final_manifest_path is not None:
        job.metadata["existing_transformations_manifest_path"] = str(final_manifest_path)
    job.save_metadata(job_dir / "metadata.json")
    record_job(job, registry_path=workflow.config.registry_path)

    if staging_dir.exists():
        try:
            shutil.rmtree(staging_dir)
        except Exception:
            pass
    return _submit_gui_workflow(workflow, job)


@router.get("/openfe-abfe/config")
def openfe_abfe_config() -> dict[str, Any]:
    """Return example config for the OpenFE ABFE tool."""
    return {"config": OpenfeAbfeConfig.example_dict()}


@router.post("/openfe-abfe/run")
def openfe_abfe_run(payload: dict[str, Any]) -> dict[str, Any]:
    """Submit an OpenFE ABFE job using the provided config payload."""
    try:
        config = OpenfeAbfeConfig.model_validate(payload)
    except Exception as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    workflow = OpenfeAbfeWorkflow(config)
    if (workflow.config.backend or "local") != "local":
        raise HTTPException(status_code=400, detail="Only local backend is supported for GUI runs.")

    job = workflow.prepare_job()
    _EXECUTOR.submit(_run_local, workflow, job)
    return {"job_id": job.id, "run_directory": str(job.run_directory), "status": job.status.value}


@router.get("/openfe-abfe/settings")
def openfe_abfe_settings() -> dict[str, Any]:
    """Return effective CADDForge ABFE protocol defaults."""
    try:
        from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
        from openff.units import unit
    except ModuleNotFoundError as exc:
        raise HTTPException(status_code=500, detail="OpenFE dependencies are missing.") from exc

    settings = AbsoluteBindingProtocol.default_settings()
    configure_protocol_settings(settings, unit)
    return {"settings": settings.model_dump()}


@router.get("/openfe-abfe/jobs")
def openfe_abfe_jobs() -> dict[str, Any]:
    """List OpenFE ABFE jobs from the registry."""
    return {"items": list_tool_jobs("openfe-abfe", section="fep")}


@router.get("/openfe-abfe/analysis/{job_id}")
def openfe_abfe_analysis(job_id: str) -> dict[str, Any]:
    """Collect analysis artifacts from OpenFE ABFE runs."""
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found or missing run directory.")
    run_dir = Path(job.run_directory)
    openfe_run = run_dir / "openfe_run"
    if not openfe_run.exists():
        candidates = list(run_dir.glob("**/openfe_run"))
        openfe_run = candidates[0] if candidates else openfe_run
    if not openfe_run.exists():
        raise HTTPException(status_code=404, detail="openfe_run directory not found.")

    legs: list[dict[str, Any]] = []
    for leg_dir in sorted(openfe_run.iterdir()):
        if not leg_dir.is_dir():
            continue
        label = "Leg"
        if "Complex" in leg_dir.name:
            label = "Complex"
        elif "Solvent" in leg_dir.name:
            label = "Solvent"
        yaml_path = next(leg_dir.glob("*real_time_analysis.yaml"), None)
        yaml_text = yaml_path.read_text(encoding="utf-8") if yaml_path else ""
        images = []
        for image_path in sorted(leg_dir.glob("*.png")):
            token = encode_path_token(image_path)
            images.append(
                {
                    "name": image_path.name,
                    "url": f"/api/v1/ext/fep/openfe-abfe/analysis/{job_id}/files/{token}",
                }
            )
        legs.append(
            {
                "name": leg_dir.name,
                "label": label,
                "yaml": yaml_text,
                "images": images,
            }
        )
    return {"job_id": job_id, "openfe_run": str(openfe_run), "legs": legs}


@router.get("/openfe-abfe/analysis/{job_id}/files/{token}")
def openfe_abfe_file(job_id: str, token: str):
    job = get_job(job_id)
    if not job or not job.run_directory:
        raise HTTPException(status_code=404, detail="Job not found.")
    try:
        target = ensure_job_within_run_dir(job, decode_path_token(token))
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid file path.")
    if not target.exists():
        raise HTTPException(status_code=404, detail="File not found.")

    return FileResponse(target)


@router.post("/openfe-abfe/run-upload")
async def openfe_abfe_run_upload(
    ligand_sdf: UploadFile = File(...),
    protein_pdb: UploadFile = File(...),
    slurm_env_pack_file: UploadFile | None = File(None),
    slurm_wheelhouse_file: UploadFile | None = File(None),
    slurm_requirements_file: UploadFile | None = File(None),
    backend: str = Form("local"),
    job_name: str | None = Form(None),
    slurm_partition: str | None = Form(None),
    slurm_time: str | None = Form(None),
    slurm_account: str | None = Form(None),
    slurm_env_pack_path: str | None = Form(None),
    slurm_wheelhouse_path: str | None = Form(None),
    slurm_requirements_path: str | None = Form(None),
    sbatch_options: str | None = Form(None),
    ligand_index: int = Form(0),
    fix_protein_pdb: bool = Form(False),
    partial_charge_method: str = Form("am1bcc"),
    off_toolkit_backend: str = Form("ambertools"),
    host_min_distance_nm: float = Form(0.5),
    host_max_distance_nm: float = Form(1.5),
    protocol_repeats: int | None = Form(DEFAULT_PROTOCOL_REPEATS),
    run_quickrun: bool = Form(True),
    settings_overrides: str = Form("{}"),
) -> dict[str, Any]:
    """Submit an OpenFE ABFE job with uploaded ligand/protein files."""
    try:
        overrides = json.loads(settings_overrides) if settings_overrides else {}
    except json.JSONDecodeError as exc:
        raise HTTPException(status_code=400, detail="settings_overrides must be valid JSON") from exc

    staging_dir = make_staging_dir(runs_root=Path("runs"))

    ligand_path = await store_upload(ligand_sdf, staging_dir, default_name="ligand.sdf")
    protein_path = await store_upload(protein_pdb, staging_dir, default_name="protein.pdb")
    env_pack_path = await store_upload(slurm_env_pack_file, staging_dir, default_name="slurm_env_pack.bin")
    wheelhouse_path = await store_upload(slurm_wheelhouse_file, staging_dir, default_name="slurm_wheelhouse.bin")
    requirements_path = await store_upload(
        slurm_requirements_file,
        staging_dir,
        default_name="slurm_requirements.txt",
    )

    extra_sbatch = []
    if sbatch_options:
        for item in sbatch_options.replace(",", "\n").splitlines():
            value = item.strip()
            if value:
                extra_sbatch.append(value)
    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_path,  # type: ignore[arg-type]
        protein_pdb=protein_path,  # type: ignore[arg-type]
        backend=backend,
        job_name=(job_name.strip() or None) if job_name is not None else None,
        slurm_partition=slurm_partition,
        slurm_time=slurm_time,
        slurm_account=slurm_account,
        slurm_env_pack_path=env_pack_path or (slurm_env_pack_path or None),
        slurm_wheelhouse_path=wheelhouse_path or (slurm_wheelhouse_path or None),
        slurm_requirements_path=requirements_path or (slurm_requirements_path or None),
        sbatch_options=extra_sbatch,
        ligand_index=ligand_index,
        fix_protein_pdb=fix_protein_pdb,
        partial_charge_method=partial_charge_method,
        off_toolkit_backend=off_toolkit_backend,
        host_min_distance_nm=host_min_distance_nm,
        host_max_distance_nm=host_max_distance_nm,
        protocol_repeats=protocol_repeats,
        run_quickrun=run_quickrun,
        settings_overrides=overrides,
        run_directory=None,
    )

    workflow = OpenfeAbfeWorkflow(config)
    normalize_registry_path(workflow.config)
    job = workflow.prepare_job()
    if job.run_directory is None:
        raise HTTPException(status_code=500, detail="Job run directory was not created.")
    job_dir = Path(job.run_directory)
    job_dir.mkdir(parents=True, exist_ok=True)
    final_ligand = (job_dir / ligand_sdf.filename).resolve()
    final_protein = (job_dir / protein_pdb.filename).resolve()
    final_env_pack: Path | None = None
    final_wheelhouse: Path | None = None
    final_requirements: Path | None = None
    moved_ligand = move_to_directory(ligand_path, job_dir)
    moved_protein = move_to_directory(protein_path, job_dir)
    final_ligand = moved_ligand or final_ligand
    final_protein = moved_protein or final_protein
    final_env_pack = move_to_directory(env_pack_path, job_dir)
    final_wheelhouse = move_to_directory(wheelhouse_path, job_dir)
    final_requirements = move_to_directory(requirements_path, job_dir)
    if final_ligand.stat().st_size == 0 or final_protein.stat().st_size == 0:
        raise HTTPException(status_code=400, detail="Uploaded files appear to be empty.")
    workflow.config.ligand_sdf = final_ligand
    workflow.config.protein_pdb = final_protein
    workflow.config.slurm_env_pack_path = final_env_pack or workflow.config.slurm_env_pack_path
    workflow.config.slurm_wheelhouse_path = final_wheelhouse or workflow.config.slurm_wheelhouse_path
    workflow.config.slurm_requirements_path = final_requirements or workflow.config.slurm_requirements_path
    workflow.config.run_directory = job_dir.resolve()
    if staging_dir.exists():
        try:
            shutil.rmtree(staging_dir)
        except Exception:
            pass
    job.metadata["ligand_sdf"] = str(final_ligand)
    job.metadata["protein_pdb"] = str(final_protein)
    job.save_metadata(job_dir / "metadata.json")
    record_job(job, registry_path=workflow.config.registry_path)
    config_path = job_dir / "config.json"
    config_path.write_text(
        json.dumps(workflow.config.model_dump(), indent=2, default=str),
        encoding="utf-8",
    )
    submit_prepared_workflow_job(
        workflow,
        workflow.config,
        job,
        backend_name=workflow.config.backend or "local",
        local_async=(workflow.config.backend or "local") == "local",
        input_ports=_runtime_input_ports(workflow),
    )
    return {"job_id": job.id, "run_directory": str(job.run_directory), "status": job.status.value}


def abfe_workbench_analysis(job: Job, result: Result | None) -> dict[str, Any]:
    """Read only the top-level quickrun estimate, never a nested leg estimate."""
    source: dict[str, Any] = {"kind": "metrics", "metrics": dict(result.metrics) if result else {}}
    raw = result.paths.get("results_json") if result else None
    if raw is None:
        return source
    root = Path(job.run_directory).resolve()
    path = Path(raw).resolve()
    if root not in path.parents or not path.is_file():
        source["warnings"] = ["The declared free-energy result artifact is unavailable."]
        return source
    payload = json.loads(path.read_text())
    if not isinstance(payload, dict):
        return source
    for key, label in (("estimate", "Binding free energy"), ("uncertainty", "Uncertainty")):
        parsed = _parse_result_value(payload.get(key))
        if parsed is not None and not (isinstance(parsed["value"], float) and not math.isfinite(parsed["value"])):
            source["metrics"][label] = parsed["display"]
    return source


def rbfe_workbench_analysis(job: Job, result: Result | None) -> dict[str, Any]:
    """Return a bounded topology view from the canonical network artifact."""
    if result is None or not result.paths.get("network_json"):
        return {"kind": "metrics"}
    root = Path(job.run_directory).resolve()
    path = Path(result.paths["network_json"]).resolve()
    if root not in path.parents or not path.is_file():
        return {"kind": "metrics", "warnings": ["The declared network artifact is unavailable."]}
    network = load_network(path)
    edge_records = result.paths.get("edge_records")
    directory = Path(edge_records).resolve() if edge_records else None
    edge_results = (
        _edge_results_by_id(directory, committed_only=True)
        if directory is not None and root in directory.parents
        else {}
    )
    depictions = result.paths.get("network_depictions")
    assets = Path(depictions).resolve() if depictions else None
    nodes = []
    for node in network.nodes[:PREVIEW_LIGANDS]:
        labels = {
            "id": node.ligand_id,
            "label": node.display_name,
            "smiles": node.canonical_smiles,
            "charge": node.formal_charge,
        }
        for axis in ("layout_x", "layout_y"):
            position = node.properties.get(axis)
            if isinstance(position, (int, float)) and math.isfinite(position):
                labels[axis] = position
        if assets is not None and root in assets.parents:
            thumbnail = (assets / depiction_name(node.ligand_id)).resolve()
            if thumbnail.parent == assets and thumbnail.is_file():
                labels["depiction_path"] = thumbnail
        nodes.append(labels)
    ids = {node["id"] for node in nodes}
    edges = []
    eligible_edges = [edge for edge in network.edges if edge.source_id in ids and edge.target_id in ids]
    for edge in eligible_edges[:2000]:
        computed = edge_results.get(edge.edge_id, {})
        edges.append({
            "id": edge.edge_id, "source": edge.source_id, "target": edge.target_id,
            "kind": edge.edge_kind, "scores": edge.scores,
            "result_label": computed.get("label"),
            "result_status": computed.get("status", "No committed result"),
            "uncertainty": computed.get("uncertainty"),
        })
    warnings = []
    if len(network.nodes) > PREVIEW_LIGANDS or len(eligible_edges) > 2000:
        warnings.append("The network preview is limited to 500 ligands and 2,000 transformations. The full network is available in Files.")
    return {
        "kind": "network",
        "network": {
            "directed": True, "edge_uncertainty": "OpenFE reported repeat spread",
            "nodes": nodes, "edges": edges,
        },
        "warnings": warnings,
    }


def _prepare_workbench_network(config: OpenfeRbfeSeptopConfig, job: Job) -> None:
    """Retain reviewed network inputs in the canonical job before submission."""
    if config.existing_network_path is not None:
        config.existing_network_path = _finalize_gui_network_for_job(
            config.existing_network_path, Path(job.run_directory) / "inputs" / "network"
        )
    if config.edge_records_path is not None:
        destination = Path(job.run_directory) / "inputs" / "edge_records"
        _copytree_without_metadata(Path(config.edge_records_path), destination)
        config.edge_records_path = destination.resolve()




class FepGuiExtension:
    """GUI extension manifest for the FEP plugin."""

    tools = (
        abfe_tool_spec(),
        hybrid_tool_spec(),
        GuiToolSpec("fep/openfe-rbfe-septop", "OpenFE SepTop RBFE", "Plan ligand transformations and run relative binding free-energy calculations.",
                    "Free energy", "network",
                    groups=(GuiFieldGroup("Protocol", ("operation_mode", "protocol_repeats", "run_quickrun", "partial_charge_method", "settings_overrides")),),
                    editors=(GuiEditorSpec("network", "Network", "workbench_network.js", config_fields=("existing_network_path", "portable_network")),),
                    results=(GuiResultView("network"), GuiResultView("metrics")),
                    settings=(GuiSettingsSpec("settings_overrides", "SepTop simulation settings", septop_settings.describe, ("protocol_repeats",)),),
                    config_preparer=septop_settings.validate, review_adapter=septop_settings.review,
                    job_preparer=_prepare_workbench_network, analysis_adapter=rbfe_workbench_analysis),
    )
    plugin_id = "fep"
    display_name = "FEP"
    api_version = "v1"
    ui_compat_version = "1"
    nav_items = [
        GuiNavItem(
            path="/fep",
            label="FEP",
            module="default",
            export="default",
            order=20,
        )
    ]
    remote_modules = [GuiRemoteModule(module="default", export="default")]
    router = router
    frontend_dir = str(resources.files("cadd_fep").joinpath("gui_static"))
    remote_entry = "fep.js"

    def __init__(self) -> None:
        try:
            version = metadata.version("caddforge-fep")
        except metadata.PackageNotFoundError:
            version = "dev"
        self.remote_entry = f"fep.js?v={version}"
