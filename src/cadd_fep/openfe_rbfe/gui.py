"""Workbench metadata and bounded interactive network operations."""

from __future__ import annotations

import json
from collections import OrderedDict
from concurrent.futures import Future, ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import BoundedSemaphore, Lock
from typing import TYPE_CHECKING
from uuid import uuid4

from caddforge.core.execution import load_result_for_job
from caddforge.core.filesystem import copy_verified, file_sha256
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import get_job
from caddforge.core.result import Result
from caddforge.gui import (
    GuiEditorSpec,
    GuiFieldGroup,
    GuiInputChoiceSpec,
    GuiResultActionSpec,
    GuiResultView,
    GuiSettingsSpec,
    GuiToolSpec,
)
from fastapi import APIRouter, HTTPException, Query, Request
from pydantic import BaseModel, Field

from .affinity import ValidationSettings
from .bridge import suggest
from .depictions import picture as _picture
from .network import Edge, Ligand, Network, load_bundle, save_bundle
from .planner import (
    REQUIRED_OPENFE_VERSION,
    Planner,
    components,
    installed_openfe_version,
    morgan_fingerprints,
    validate_review,
)
from .proposals import (
    TOPOLOGIES,
    resolve_ligand,
    suggest_connections,
    topology_proposals,
)
from .reference_selection import REPORT_NAME, comparison_page
from .settings import (
    ManualPair,
    RbfeConfig,
    ValidationTopology,
    describe,
    native_settings,
    repeat_count,
)
from .workflow import _publish_proposals, plan_network

if TYPE_CHECKING:
    from caddforge.gui import GuiSetupWarning

router = APIRouter(prefix="/rbfe/network")
_preview_slots = BoundedSemaphore(2)
_dataset_workers = ThreadPoolExecutor(max_workers=1, thread_name_prefix="rbfe-preview")
_dataset_lock = Lock()
_dataset_previews: OrderedDict[
    tuple[Path, str], tuple[TemporaryDirectory, Future[dict[str, Path]]]
] = OrderedDict()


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


def _payload(network: Network) -> dict:
    data = network.model_dump(mode="json")
    groups = components(network)
    node_groups = {key: i for i, group in enumerate(groups, 1) for key in group}
    for node, value in zip(network.nodes, data["nodes"]):
        value["svg"] = _picture(node)
        value["component"] = node_groups[node.ligand_id]
    records = network.matching_results()
    data["edge_results"] = [
        record.model_dump(mode="json") for record in records.values()
    ]
    for edge in data["edges"]:
        edge["scores"] = {"mapping": edge["score"]}
        edge["edge_kind"] = (
            "review" if edge["score"] < network.minimum_score else "mapped"
        )
    return {"network": data, "components": groups}


@router.post("/plan")
def plan(payload: DraftInputs) -> dict:
    try:
        if payload.planning_mode not in ("automatic", "manual"):
            raise ValueError(
                "Use Compare topologies in the Network editor to preview alternative edges"
            )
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


class TopologyPreviewRequest(BaseModel):
    network: Network
    star_hub: str | None = None
    include_weaker_links: bool = False


@router.post("/compare")
def compare_topologies(payload: TopologyPreviewRequest) -> dict:
    """Preview alternative edges for the same ligands without submitting a workflow."""
    if not _preview_slots.acquire(blocking=False):
        raise HTTPException(
            429, "The server is comparing other networks. Try again in a moment."
        )
    try:
        network = payload.network
        if len(network.nodes) < 2:
            raise ValueError("Build or open a network with at least two ligands")
        hub = resolve_ligand(network.nodes, payload.star_hub)
        diagnostics = {}
        options, summaries = topology_proposals(
            network,
            network.nodes,
            reference=network.reference_id,
            hub=hub,
            diagnostics=diagnostics,
            include_weak=payload.include_weaker_links,
        )
        eligible = [row for row in summaries if row["topology"] in options]
        recommendation = max(
            eligible,
            key=lambda row: (
                -row.get("unreviewed_weak", 0),
                row["cycle_coverage"],
                row["weakest_score"],
                -row["transformations"],
            ),
            default=None,
        )
        return {
            **diagnostics,
            "recommended": recommendation["topology"] if recommendation else None,
            "options": summaries,
            "variants": {
                key: [edge.model_dump(mode="json") for edge in option.edges]
                for key, option in options.items()
            },
        }
    except (ValueError, OSError, RuntimeError, KeyError) as error:
        raise HTTPException(422, str(error)) from error
    finally:
        _preview_slots.release()


class ProposalRequest(BaseModel):
    job_id: str
    topology: str | None = None
    comparison_offset: int | None = Field(None, ge=0, le=10_000)
    edge_id: str | None = Field(None, pattern=r"^edge-[0-9a-f]{24}$")


class DatasetPreviewInputs(BaseModel):
    validation_sdf: Path
    protein_pdb: Path
    validation: ValidationSettings
    validation_topology: ValidationTopology = "automatic"
    cofactor_sdfs: list[Path] = Field(default_factory=list)
    reference: str | None = None
    prioritize_reference_analogue: bool = False
    star_hub: str | None = None
    allow_charge_change: bool | None = None
    minimum_mapping_score: float | None = Field(None, ge=0, le=1)


@router.post("/dataset-preview", status_code=202)
def start_dataset_preview(payload: DatasetPreviewInputs, request: Request) -> dict:
    """Plan with the same worker routine as the CLI without registering a job."""
    state_root = request.app.state.workbench.state_root
    try:
        config = RbfeConfig(operation_mode="plan", **payload.model_dump())
    except ValueError as error:
        raise HTTPException(422, str(error)) from error
    with _dataset_lock:
        if any(not future.done() for _, future in _dataset_previews.values()):
            raise HTTPException(
                429,
                "A dataset preview is already running. Try again after it finishes.",
            )
        if len(_dataset_previews) >= 4:
            _, (previous, _) = _dataset_previews.popitem(last=False)
            previous.cleanup()
        preview_id = uuid4().hex
        directory = TemporaryDirectory(prefix="caddforge-rbfe-preview-")
        future = _dataset_workers.submit(
            _publish_proposals, config, Path(directory.name)
        )
        _dataset_previews[(state_root, preview_id)] = directory, future
    return {"preview_id": preview_id}


def _open_proposal(report_path: Path, report: dict, topology: str) -> Network:
    option = next(item for item in report["options"] if item["topology"] == topology)
    path = (report_path.parent / option["artifact"]).resolve()
    if path.parent != report_path.parent or file_sha256(path) != option["sha256"]:
        raise ValueError("The topology bundle changed after publication")
    return load_bundle(path)


def _proposal_details(
    report_path: Path,
    report: dict,
    topology: str,
    comparison_offset: int | None,
    edge_id: str | None,
) -> dict:
    if comparison_offset is not None:
        path = (report_path.parent / REPORT_NAME).resolve()
        if (
            not report.get("reference_comparisons")
            or path.parent != report_path.parent
            or not any(row["topology"] == topology for row in report["options"])
        ):
            raise ValueError("Reference comparisons are unavailable for this map")
        return comparison_page(path, topology, comparison_offset)
    network = _open_proposal(report_path, report, topology)
    if edge_id is None:
        return _payload(network)
    edge = next(item for item in network.edges if item.edge_id == edge_id)
    planner = Planner(network)
    return {
        **_mapped_edge(edge, planner),
        "source_name": planner.nodes[edge.source_id].display_name,
        "target_name": planner.nodes[edge.target_id].display_name,
    }


@router.get("/dataset-preview/{preview_id}")
def dataset_preview(
    preview_id: str,
    request: Request,
    topology: ValidationTopology | None = None,
    comparison_offset: int | None = Query(None, ge=0, le=10_000),
    edge_id: str | None = Query(None, pattern=r"^edge-[0-9a-f]{24}$"),
) -> dict:
    state_root = request.app.state.workbench.state_root
    try:
        with _dataset_lock:
            preview = _dataset_previews.get((state_root, preview_id))
            if preview is None:
                raise HTTPException(
                    404, "This preview expired. Generate the validation map again."
                )
            _, future = preview
            if not future.done():
                return {"status": "running"}
            report_path = future.result()["topology_report"]
            report = json.loads(report_path.read_text())
            if topology is None:
                return {"status": "ready", "report": report}
            return _proposal_details(
                report_path, report, topology, comparison_offset, edge_id
            )
    except (ValueError, OSError, RuntimeError, KeyError, StopIteration) as error:
        raise HTTPException(422, str(error) or "Topology unavailable") from error


def _topology_report(job: Job, result: Result) -> tuple[Path, dict]:
    root = Path(job.run_directory).resolve()
    path = Path(result.paths["topology_report"]).resolve()
    if not path.is_relative_to(root) or path.stat().st_size > 64 * 1024:
        raise ValueError("Invalid topology report artifact")
    return path, json.loads(path.read_text())


@router.post("/proposals")
def open_proposals(payload: ProposalRequest, request: Request) -> dict:
    try:
        registry = request.app.state.workbench.config.registry_path
        job = get_job(payload.job_id, registry_path=registry)
        if (
            job is None
            or job.tool_name != "rbfe"
            or job.status not in {JobStatus.COMPLETED, JobStatus.FAILED}
        ):
            raise ValueError("Select a published RBFE planning job")
        result = load_result_for_job(job)
        if result is None:
            raise ValueError("Planning results are not committed")
        report_path, report = _topology_report(job, result)
        if payload.topology is None:
            return report
        return _proposal_details(
            report_path,
            report,
            payload.topology,
            payload.comparison_offset,
            payload.edge_id,
        )
    except (ValueError, OSError, RuntimeError, KeyError, StopIteration) as error:
        raise HTTPException(422, str(error) or "Topology unavailable") from error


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


@router.post("/connections")
def connections(network: Network) -> dict:
    """Preview links between existing components for explicit approval."""
    if not _preview_slots.acquire(blocking=False):
        raise HTTPException(
            429, "The server is checking other networks. Try again in a moment."
        )
    try:
        planner = Planner(network)
        edges, remaining = suggest_connections(planner)
        return {
            "choices": [_mapped_edge(edge, planner) for edge in edges],
            "remaining_components": remaining,
        }
    except (ValueError, OSError, RuntimeError, KeyError) as error:
        raise HTTPException(422, str(error)) from error
    finally:
        _preview_slots.release()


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
        from ..portable_network import verify_inputs

        verify_inputs(config, job)
        path = Path(job.run_directory) / "inputs/rbfe-network.zip"
        copy_verified(config.network_bundle, path)
        config.network_bundle = path


def review(config: RbfeConfig) -> dict:
    if config.operation_mode == "plan":
        rows = {"Operation": "Plan ligand networks", "Sampling tasks": 0}
        if config.validation_sdf:
            rows["Validation map topology"] = TOPOLOGIES.get(
                config.dataset_topology, "Automatic · compare four topologies"
            )
        return {"rows": rows, "warnings": []}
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
    if network.validation and network.topology in TOPOLOGIES:
        rows["Validation map topology"] = TOPOLOGIES[network.topology]
    ligands = network.selected_ligands
    rows["Reviewed network"] = config.network_bundle.name
    rows["Prepared receptor"] = network.receptor_filename or "Embedded receptor"
    rows["Ligands selected"] = f"{len(ligands)} of {len(network.nodes)}"
    if network.reference_id:
        rows["Reference compound"] = next(
            node.display_name
            for node in network.nodes
            if node.ligand_id == network.reference_id
        )
    sources = sorted({node.source_key for node in ligands})
    extra_sources = f" and {len(sources) - 10} more" if len(sources) > 10 else ""
    rows["Ligand sources"] = ", ".join(sources[:10]) + extra_sources
    extra_ligands = f" and {len(ligands) - 10} more" if len(ligands) > 10 else ""
    rows["Selected ligand poses"] = (
        ", ".join(
            f"{node.display_name} ({node.source_key}, record {node.source_record_index})"
            for node in ligands[:10]
        )
        + extra_ligands
    )
    if config.reuse_source_job_ids:
        rows["Reuse sources"] = ", ".join(config.reuse_source_job_ids)
    return {"rows": rows, "warnings": warnings}


def adapter(job: Job, result: Result | None) -> dict:
    payload = {"kind": "metrics"}
    if result and "topology_report" in result.paths:
        _, report = _topology_report(job, result)
        payload["metrics"] = {
            option[
                "label"
            ]: f"{option['ligands']} ligands · {option['transformations']} transformations"
            if "artifact" in option
            else "Unavailable"
            for option in report["options"]
        }
        payload["warnings"] = [
            f"{option['label']}: {warning}"
            for option in report["options"]
            for warning in option["warnings"]
        ]
        recommendation = next(
            (
                option["label"]
                for option in report["options"]
                if option["topology"] == report["recommended"]
            ),
            "Unavailable",
        )
        requested = report.get("requested_topology")
        if requested in TOPOLOGIES:
            payload["metrics"]["Requested topology"] = TOPOLOGIES[requested]
        else:
            payload["metrics"]["Recommended topology"] = recommendation
        selected = next(
            (
                option
                for option in report["options"]
                if option["topology"] == report["selected"]
            ),
            {},
        )
        if selected.get("star_hub"):
            payload["metrics"]["Star hub"] = selected["star_hub"]
    if result:
        bundle = result.paths.get("network_bundle") or result.paths.get(
            "recommended_network_bundle"
        )
        if bundle:
            payload["downloads"] = [
                {
                    "label": "Download network bundle"
                    if "network_bundle" in result.paths
                    else "Download recommended network",
                    "path": str(bundle),
                }
            ]
        else:
            payload["disabled_actions"] = ["extend-hybrid-network"]
    if result and "view_index" in result.paths:
        payload["view_index"] = str(result.paths["view_index"])
    return payload


def extend_draft(job: Job, result: Result) -> dict:
    path = Path(
        result.paths.get("network_bundle") or result.paths["recommended_network_bundle"]
    ).resolve()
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
    if "topology_report" in result.paths:
        return {
            "network_bundle": str(path),
            "proposal_job_id": job.id,
            "operation_mode": "run",
        }
    return {**scientific, "network_bundle": str(path), "reuse_source_job_ids": [job.id]}


def config_preparer(data: dict, **kwargs) -> dict:
    if data.get("validation_sdf"):
        raise ValueError(
            "In Network, generate a validation map, apply a topology, and save the network before submitting."
        )
    if data.get("operation_mode") == "plan" and data.get("ligand_sdfs") and not data.get("network_bundle"):
        return data
    # Old interactive comparison drafts can still carry planning flags.
    data["operation_mode"] = "run"
    data["compare_topologies"] = False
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
                "Prepared structures for a new network",
                ("protein_pdb",),
                step="inputs",
                show_when={"network_bundle": None},
            ),
            GuiFieldGroup(
                "Cofactors and networks",
                ("cofactor_sdfs", "input_networks"),
                step="inputs",
                advanced=True,
                show_when={"network_bundle": None},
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
        input_choices=(
            GuiInputChoiceSpec(
                "ligand-source",
                "Ligand input",
                (
                    GuiFieldGroup(
                        "Prepared poses",
                        ("ligand_sdfs",),
                        step="inputs",
                        description="Build from prepared poses or open a saved network in the Network step.",
                    ),
                    GuiFieldGroup(
                        "Affinity dataset",
                        (
                            "validation_sdf",
                            "reference",
                            "prioritize_reference_analogue",
                            "validation",
                            "validation_topology",
                            "star_hub",
                            "minimum_mapping_score",
                        ),
                        step="inputs",
                        description="Use prepared 3D poses aligned to the receptor and measurements from one comparable assay.",
                    ),
                    GuiFieldGroup(
                        "Saved network",
                        ("network_bundle",),
                        step="inputs",
                        description="Select a reviewed network bundle. It opens automatically in Network and includes the receptor and ligand poses.",
                    ),
                ),
            ),
        ),
        editors=(
            GuiEditorSpec(
                "network",
                "Network",
                "hybrid-network.js",
                config_fields=(
                    "network_bundle",
                    "operation_mode",
                    "compare_topologies",
                    "proposal_job_id",
                    "allow_charge_change",
                    "planning_mode",
                    "minimum_mapping_score",
                    "manual_pairs",
                    "selected_ligands",
                    "portable_network",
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
                "Open network in setup",
                "fep/rbfe",
                extend_draft,
                source_statuses=("COMPLETED", "FAILED"),
            ),
        ),
    )
    if hasattr(spec, "setup_warnings"):
        return replace(spec, setup_warnings=setup_warnings)
    return spec
