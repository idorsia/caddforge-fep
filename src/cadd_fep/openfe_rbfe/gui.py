"""Workbench metadata and bounded interactive network operations."""

from __future__ import annotations

import json
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING
from uuid import uuid4

from caddforge.core.filesystem import copy_verified
from caddforge.core.job import Job
from caddforge.core.result import Result
from caddforge.gui import (
    GuiEditorSpec,
    GuiFieldGroup,
    GuiResultActionSpec,
    GuiResultView,
    GuiSettingsSpec,
    GuiToolSpec,
)
from fastapi import APIRouter, HTTPException, Request
from pydantic import BaseModel, Field

from .bridge import suggest
from .network import Edge, Ligand, Network, load_bundle, save_bundle
from .planner import (
    REQUIRED_OPENFE_VERSION,
    Planner,
    components,
    installed_openfe_version,
    morgan_fingerprints,
    validate_review,
)
from .settings import ManualPair, RbfeConfig, describe, native_settings, repeat_count
from .workflow import plan_network

if TYPE_CHECKING:
    from caddforge.gui import GuiSetupWarning

router = APIRouter(prefix="/rbfe/network")


class DraftInputs(BaseModel):
    network_bundle: Path | None = None
    protein_pdb: Path | None = None
    ligand_sdfs: list[Path] = Field(default_factory=list)
    cofactor_sdfs: list[Path] = Field(default_factory=list)
    input_networks: list[Path] = Field(default_factory=list)
    allow_charge_change: bool | None = None
    minimum_mapping_score: float | None = Field(None, ge=0, le=1)
    planning_mode: str = "automatic"
    manual_pairs: list[ManualPair] = Field(default_factory=list)
    draft: Network | None = None


class PairRequest(BaseModel):
    network: Network
    source_id: str
    target_id: str


class SimilarityRequest(BaseModel):
    source: Ligand
    target: Ligand


def _picture(node, mapping=()):
    from rdkit import Chem
    from rdkit.Chem import rdDepictor
    from rdkit.Chem.Draw import rdMolDraw2D

    mol = node.molecule()
    if not mapping:
        mol = Chem.RemoveHs(mol)
    rdDepictor.Compute2DCoords(mol)
    width, height = (600, 420) if mapping else (230, 153)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    options = drawer.drawOptions()
    options.clearBackground = False
    if mapping:
        options.addAtomIndices = True
        options.fixedFontSize = 22
        options.annotationFontScale = 0.85
        options.setAnnotationColour((0.12, 0.18, 0.24))
    drawer.DrawMolecule(mol, highlightAtoms=list(mapping))
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def _payload(network: Network) -> dict:
    data = network.model_dump(mode="json")
    groups = components(network)
    node_groups = {key: i for i, group in enumerate(groups, 1) for key in group}
    for node, value in zip(network.nodes, data["nodes"]):
        value["svg"] = _picture(node)
        value["component"] = node_groups[node.ligand_id]
    for edge in data["edges"]:
        edge["scores"] = {"mapping": edge["score"]}
        edge["edge_kind"] = (
            "review" if edge["score"] < network.minimum_score else "mapped"
        )
    return {"network": data, "components": groups}


@router.post("/plan")
def plan(payload: DraftInputs) -> dict:
    try:
        return _payload(plan_network(payload, payload.draft))
    except (ValueError, OSError, RuntimeError, KeyError) as error:
        raise HTTPException(422, str(error)) from error


@router.post("/open")
def open_saved(payload: DraftInputs) -> dict:
    if not payload.network_bundle:
        raise HTTPException(422, "Select a network bundle")
    try:
        return _payload(load_bundle(payload.network_bundle))
    except (ValueError, OSError, RuntimeError) as error:
        raise HTTPException(422, str(error)) from error


@router.post("/mappings")
def mappings(payload: PairRequest) -> dict:
    try:
        planner = Planner(payload.network)
        return {
            "choices": [
                _mapped_edge(edge, planner)
                for edge in planner.propose(payload.source_id, payload.target_id)
            ]
        }
    except (ValueError, OSError, RuntimeError, KeyError) as error:
        raise HTTPException(422, str(error)) from error


@router.post("/similarity")
def similarity(payload: SimilarityRequest) -> dict[str, float]:
    from rdkit.DataStructs import TanimotoSimilarity

    try:
        source, target = payload.source, payload.target
        fps = morgan_fingerprints((source, target))
        return {
            "morgan_tanimoto": TanimotoSimilarity(
                fps[source.ligand_id], fps[target.ligand_id]
            )
        }
    except (ValueError, RuntimeError) as error:
        raise HTTPException(422, str(error)) from error


def _mapped_edge(edge: Edge, planner: Planner) -> dict:
    return {
        "edge": edge.model_dump(mode="json"),
        "first": _picture(planner.nodes[edge.source_id], edge.atom_map),
        "second": _picture(planner.nodes[edge.target_id], edge.atom_map.values()),
    }


@router.post("/bridge")
def bridge(payload: PairRequest) -> dict:
    try:
        routes = suggest(payload.network, payload.source_id, payload.target_id)

        for route in routes:
            for node in route["nodes"]:
                node["svg"] = _picture(Ligand.model_validate(node))
            nodes = {
                node["ligand_id"]: Ligand.model_validate(node)
                for node in route["nodes"]
            }
            for edge in route["edges"]:
                mapping = Edge.model_validate(edge)
                edge["first"] = _picture(nodes[mapping.source_id], mapping.atom_map)
                edge["second"] = _picture(
                    nodes[mapping.target_id], mapping.atom_map.values()
                )
        return {"routes": routes}
    except (ValueError, RuntimeError) as error:
        raise HTTPException(422, str(error)) from error


@router.post("/save")
def save(network: Network, request: Request) -> dict:
    try:
        validate_review(network, execution=True)
        roots = request.app.state.workbench.state_root / "networks"
        path = roots / f"rbfe-{uuid4().hex}.zip"
        save_bundle(network, path)
        return {"path": str(path.resolve())}
    except (ValueError, OSError, RuntimeError) as error:
        raise HTTPException(422, str(error)) from error


def retain(config: RbfeConfig, job: Job) -> None:
    if config.operation_mode == "run":
        path = Path(job.run_directory) / "inputs/rbfe-network.zip"
        copy_verified(config.network_bundle, path)
        config.network_bundle = path


def review(config: RbfeConfig) -> dict:
    network = load_bundle(config.network_bundle)
    repeat = repeat_count(config.settings_overrides)
    counts = {"same": 0, "charge": 0}
    charges = {n.ligand_id: n.formal_charge for n in network.nodes}
    for edge in network.selected_edges:
        counts[
            "same" if charges[edge.source_id] == charges[edge.target_id] else "charge"
        ] += 1
    rows, warnings = {}, []
    for key, count in counts.items():
        if not count:
            continue
        try:
            settings = native_settings(
                config.settings_overrides, charged=key == "charge"
            )
        except (ValueError, ImportError, TypeError) as error:
            warnings.append(str(error))
            continue
        windows = settings.lambda_settings.lambda_windows
        from openff.units import unit

        production_ns = settings.simulation_settings.production_length.m_as(
            unit.nanosecond
        )
        title = (
            "Corrected charge-changing edges"
            if key == "charge"
            else "Same-charge edges"
        )
        rows[title] = (
            f"{count} · {windows} windows · {production_ns:g} ns/window · {repeat} repeats/leg"
        )
    rows["Sampling tasks"] = 2 * repeat * len(network.selected_edges)
    ligands = {
        key
        for edge in network.selected_edges
        for key in (edge.source_id, edge.target_id)
    }
    rows["Ligands selected"] = f"{len(ligands)} of {len(network.nodes)}"
    if config.reuse_source_job_ids:
        rows["Reuse sources"] = ", ".join(config.reuse_source_job_ids)
    return {"rows": rows, "warnings": warnings}


def adapter(job: Job, result: Result | None) -> dict:
    payload = {"kind": "metrics"}
    if result and "view_index" in result.paths:
        payload["view_index"] = str(result.paths["view_index"])
    return payload


def extend_draft(job: Job, result: Result) -> dict:
    path = Path(result.paths["network_bundle"]).resolve()
    if not path.is_relative_to(Path(job.run_directory).resolve()):
        raise ValueError("Network bundle is outside the source job")
    config_path = Path(job.run_directory) / "config.json"
    scientific = {}
    if config_path.is_file() and config_path.stat().st_size <= 1024 * 1024:
        recorded = json.loads(config_path.read_text())
        scientific = {
            key: recorded[key]
            for key in (
                "settings_overrides",
                "complex_padding_nm",
                "solvent_padding_nm",
                "salt_molar",
            )
            if key in recorded
        }
    return {**scientific, "network_bundle": str(path), "reuse_source_job_ids": [job.id]}


def config_preparer(data: dict, **kwargs) -> dict:
    repeat_count(data.get("settings_overrides") or {})
    if data.get("network_bundle"):
        try:
            validate_review(
                load_bundle(Path(data["network_bundle"])),
                execution=True,
                verify_scores=False,
            )
        except (OSError, RuntimeError) as error:
            raise ValueError(f"Reviewed network is unavailable: {error}") from error
    from importlib.util import find_spec

    if find_spec("openfe") is not None:
        native_settings(data.get("settings_overrides") or {})
    return data


def setup_warnings() -> tuple[GuiSetupWarning, ...]:
    """Warn about the planning environment before the network editor mounts."""
    from caddforge.gui import GuiSetupWarning

    installed = installed_openfe_version()
    if installed == REQUIRED_OPENFE_VERSION:
        return ()
    requirement = (
        f"Hybrid RBFE requires OpenFE {REQUIRED_OPENFE_VERSION} on the GUI server."
    )
    if installed is None:
        return (GuiSetupWarning("OpenFE is missing", requirement),)
    return (
        GuiSetupWarning(
            "OpenFE version mismatch",
            f"This GUI server has OpenFE {installed}. {requirement}",
        ),
    )


def tool_spec() -> GuiToolSpec:
    spec = GuiToolSpec(
        "fep/rbfe",
        "OpenFE Hybrid RBFE",
        "Plan a ligand network and calculate relative binding free energies.",
        "Free energy",
        "network",
        groups=(
            GuiFieldGroup(
                "Prepared structures", ("protein_pdb", "ligand_sdfs"), step="inputs"
            ),
            GuiFieldGroup(
                "Cofactors and networks",
                ("cofactor_sdfs", "input_networks"),
                step="inputs",
                advanced=True,
            ),
            GuiFieldGroup(
                "Solvation",
                ("salt_molar", "complex_padding_nm", "solvent_padding_nm"),
                advanced=True,
            ),
            GuiFieldGroup(
                "Reuse calculations", ("reuse_source_job_ids",), advanced=True
            ),
        ),
        fixed_fields={"operation_mode": "run"},
        editors=(
            GuiEditorSpec(
                "network",
                "Network",
                "hybrid-network.js",
                config_fields=(
                    "network_bundle",
                    "allow_charge_change",
                    "planning_mode",
                    "minimum_mapping_score",
                    "manual_pairs",
                    "selected_ligands",
                ),
            ),
        ),
        settings=(GuiSettingsSpec("settings_overrides", "Hybrid topology", describe),),
        results=(
            GuiResultView("network"),
            GuiResultView("table"),
            GuiResultView("timeseries"),
            GuiResultView("matrix"),
        ),
        analysis_adapter=adapter,
        review_adapter=review,
        config_preparer=config_preparer,
        job_preparer=retain,
        terminal_diagnostics=True,
        result_actions=(
            GuiResultActionSpec(
                "extend-hybrid-network",
                "Extend network",
                "fep/rbfe",
                extend_draft,
                source_statuses=("COMPLETED", "FAILED"),
            ),
        ),
    )
    if hasattr(spec, "setup_warnings"):
        return replace(spec, setup_warnings=setup_warnings)
    return spec
