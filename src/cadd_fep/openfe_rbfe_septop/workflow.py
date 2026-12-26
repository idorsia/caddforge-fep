"""Workflow for OpenFE separate-topology RBFE calculations with SepTop."""

from __future__ import annotations

import errno
import hashlib
import json
import logging
import re
import shutil
import time
from dataclasses import dataclass
from datetime import datetime
from pathlib import Path
from typing import Any, Literal
from uuid import uuid4

from caddforge.config import BaseConfig
from ..portable_network import NetworkSelection
from caddforge.core.compression import smart_open
from caddforge.core.execution import (
    CallableChildJobSpec,
    default_run_directory,
    submit_callable_child_jobs,
)
from caddforge.core.filesystem import best_effort_chmod
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import record_job, update_status
from caddforge.core.reporting import (
    current_reporter,
    report_advance,
    report_stage,
    reported_workflow,
)
from caddforge.core.result import Result
from caddforge.core.runtime_context import (
    RuntimeContext,
    context_from_job,
    invoke_with_optional_context,
)
from caddforge.core.runtime_helpers import normalize_registry_path
from caddforge.core.workflow import Workflow
from pydantic import BaseModel, Field, model_validator

from cadd_fep.rbfe import (
    LigandRecord,
    RbfeEdgeModel,
    RbfeNetworkModel,
    RbfeNetworkNodeModel,
    RbfeNetworkPlanner,
    RbfePlannerSettings,
    extract_network_bundle,
    load_network,
    save_network,
    save_network_bundle,
)

from .analysis import publish_depictions, publish_edge_preview

logger = logging.getLogger(__name__)


class SeptopComplexInput(BaseModel):
    """Alternative input source for one aligned protein-ligand complex."""

    ligand_sdf: Path
    protein_pdb: Path
    ligand_index: int = Field(0, ge=0)
    ligand_id: str | None = None

    @model_validator(mode="after")
    def _validate_paths(self) -> "SeptopComplexInput":
        if not self.ligand_sdf.exists():
            raise ValueError(f"Ligand SDF file not found: {self.ligand_sdf}")
        if not self.protein_pdb.exists():
            raise ValueError(f"Protein PDB file not found: {self.protein_pdb}")
        return self


class OpenfeRbfeSeptopConfig(BaseConfig):
    """Validated configuration for SepTop RBFE campaigns."""

    portable_network: NetworkSelection | None = None
    operation_mode: Literal["plan", "extend", "prepare", "run", "refresh_bundle"] = "run"

    ligand_sdf: Path | None = Field(
        None,
        description="Optional SDF with multiple ligands already placed in the protein frame.",
    )
    ligand_sdfs: list[Path] = Field(
        default_factory=list,
        description=(
            "Optional list of SDF files used with a shared protein structure. "
            "Each file may contain one or many ligands."
        ),
    )
    protein_pdb: Path | None = Field(
        None,
        description="Optional shared protein PDB used with ligand_sdf / ligand_sdfs inputs.",
    )
    complexes: list[SeptopComplexInput] = Field(
        default_factory=list,
        description="Optional aligned protein-ligand complexes used as ligand inputs.",
    )
    project_compound_ids: list[str] = Field(
        default_factory=list,
        description="Explicit ligand identifiers that should act as project anchors.",
    )
    existing_network_path: Path | None = Field(
        None,
        description="Persisted RBFE network JSON used for extend/prepare/run modes.",
    )
    existing_network_bundle_path: Path | None = Field(
        None,
        description="Optional portable RBFE bundle zip used for extend/prepare/run modes.",
    )
    existing_transformations_manifest_path: Path | None = Field(
        None,
        description=(
            "Optional existing transformations_manifest.json used to reuse already prepared "
            "OpenFE transformation JSON files without regenerating them."
        ),
    )
    edge_records_path: Path | None = Field(
        None,
        description=(
            "Optional edge_records directory containing reusable completed edge records. "
            "This is normally populated by the GUI when submitting an extended bundle."
        ),
    )
    bundle_refresh_source_path: Path | None = Field(
        None,
        description=(
            "Source used for operation_mode='refresh_bundle'. Accepts a campaign run directory, "
            "a results directory, a ligand_network.json path, or an existing bundle zip."
        ),
    )
    export_network_bundle: bool = True
    export_bundle_edge_records: bool = Field(
        True, description="Include native edge results and logs in exported network bundles."
    )
    reuse_completed_edges: bool = True

    partial_charge_method: str = Field("am1bcc")
    off_toolkit_backend: str = Field("ambertools")
    charge_n_conformers: int = Field(1, ge=1)
    charge_nagl_model: str | None = None
    charge_processors: int = Field(1, ge=1)
    overwrite_charges: bool = False

    protocol_repeats: int | None = Field(
        None,
        ge=1,
        description="Optional override for SepTop protocol repeats.",
    )
    settings_overrides: dict[str, Any] = Field(
        default_factory=dict,
        description="Dot-path overrides applied to SepTopProtocol settings.",
    )

    transformation_dir_name: str = "transformations"
    network_dir_name: str = "network"
    run_quickrun: bool = True
    quickrun_extra_args: list[str] = Field(default_factory=list)

    compatibility_threshold: float = Field(0.45, ge=0.0, le=1.0)
    project_assignment_threshold: float = Field(0.35, ge=0.0, le=1.0)
    local_cluster_threshold: float = Field(0.55, ge=0.0, le=1.0)
    max_clash_score: float = Field(0.35, ge=0.0)
    diagnostic_cycle_edges_per_component: int = Field(1, ge=0)

    @model_validator(mode="after")
    def _validate_inputs(self) -> "OpenfeRbfeSeptopConfig":
        if self.ligand_sdf is not None and not self.ligand_sdf.exists():
            raise ValueError(f"Ligand SDF file not found: {self.ligand_sdf}")
        for ligand_sdf in self.ligand_sdfs:
            if not ligand_sdf.exists():
                raise ValueError(f"Ligand SDF file not found: {ligand_sdf}")
        if self.protein_pdb is not None and not self.protein_pdb.exists():
            raise ValueError(f"Protein PDB file not found: {self.protein_pdb}")
        if (
            self.existing_network_bundle_path is not None
            and not self.existing_network_bundle_path.exists()
        ):
            raise ValueError(f"RBFE network bundle not found: {self.existing_network_bundle_path}")
        if (
            self.existing_transformations_manifest_path is not None
            and not self.existing_transformations_manifest_path.exists()
        ):
            raise ValueError(
                "Transformations manifest file not found: "
                f"{self.existing_transformations_manifest_path}"
            )
        if self.edge_records_path is not None and not self.edge_records_path.exists():
            raise ValueError(f"Edge records directory not found: {self.edge_records_path}")
        if self.bundle_refresh_source_path is not None and not self.bundle_refresh_source_path.exists():
            raise ValueError(f"Bundle refresh source not found: {self.bundle_refresh_source_path}")
        if (self.ligand_sdf is not None or self.ligand_sdfs) and self.protein_pdb is None:
            raise ValueError("protein_pdb is required when ligand_sdf or ligand_sdfs is provided.")
        if self.operation_mode == "refresh_bundle":
            if self.bundle_refresh_source_path is None:
                raise ValueError(
                    "bundle_refresh_source_path is required for operation_mode='refresh_bundle'."
                )
            if (self.backend or "local") != "local":
                raise ValueError("operation_mode='refresh_bundle' is only supported with backend='local'.")
        if (
            self.operation_mode == "extend"
            and self.existing_network_path is None
            and self.existing_network_bundle_path is None
        ):
            raise ValueError(
                "existing_network_path or existing_network_bundle_path is required for "
                "operation_mode='extend'."
            )
        if (
            self.operation_mode in {"prepare", "run"}
            and self.ligand_sdf is None
            and not self.ligand_sdfs
            and not self.complexes
            and self.existing_network_path is None
            and self.existing_network_bundle_path is None
            and self.existing_transformations_manifest_path is None
        ):
            raise ValueError(
                "Provide ligands, an existing network, or an existing transformations manifest "
                "for prepare/run mode."
            )
        return self

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        example = super().example_dict()
        example.update(
            {
                "operation_mode": "run",
                "ligand_sdf": "ligands.sdf",
                "ligand_sdfs": [],
                "protein_pdb": "protein.pdb",
                "complexes": [],
                "project_compound_ids": ["proj_anchor_01", "proj_anchor_02"],
                "bundle_refresh_source_path": None,
                "existing_network_path": None,
                "existing_network_bundle_path": None,
                "existing_transformations_manifest_path": None,
                "edge_records_path": None,
                "protocol_repeats": 3,
                "settings_overrides": {
                    "protocol_repeats": 3,
                    "engine_settings.compute_platform": "CUDA",
                },
                "run_quickrun": True,
                "quickrun_extra_args": [],
            }
        )
        return example


class OpenfeRbfeSeptopWorkflow(Workflow):
    """Workflow that plans, prepares, and runs SepTop RBFE campaigns."""

    tool_name = "openfe-rbfe-septop"
    section = "fep"

    def __init__(self, config: OpenfeRbfeSeptopConfig, **_compat):
        self.config = config

    def _default_run_directory(self, job_id: str) -> Path:
        if self.config.run_directory:
            return Path(self.config.run_directory)
        return default_run_directory(Path("runs"), job_id)

    def prepare_job(self) -> Job:
        job_id = uuid4().hex
        run_dir = self._default_run_directory(job_id).resolve()
        run_dir.mkdir(parents=True, exist_ok=True)
        job = Job(
            id=job_id,
            tool_name=self.tool_name,
            run_directory=run_dir,
            metadata={
                "section": self.section,
                "job_kind": "campaign",
                "operation_mode": self.config.operation_mode,
            },
        )
        if self.config.job_name:
            job.metadata["job_name"] = self.config.job_name
        self._write_config(run_dir)
        job.save_metadata(run_dir / "metadata.json")
        record_job(job, registry_path=self.config.registry_path)
        return job

    def _write_config(self, run_dir: Path) -> None:
        config_path = run_dir / "config.json"
        config_path.write_text(
            json.dumps(self.config.model_dump(), indent=2, default=str),
            encoding="utf-8",
        )

    def _configure_logging(self, run_dir: Path) -> None:
        reporter = current_reporter()
        if reporter is not None:
            reporter.attach_logger("cadd_fep")


    def _planner(self) -> RbfeNetworkPlanner:
        return RbfeNetworkPlanner(
            RbfePlannerSettings(
                compatibility_threshold=self.config.compatibility_threshold,
                project_assignment_threshold=self.config.project_assignment_threshold,
                local_cluster_threshold=self.config.local_cluster_threshold,
                max_clash_score=self.config.max_clash_score,
                diagnostic_cycle_edges_per_component=self.config.diagnostic_cycle_edges_per_component,
            )
        )

    @reported_workflow(__name__.split(".")[0])
    def run_submission_job(self, job: Job, context: RuntimeContext | None = None) -> Result:
        """Prepare an RBFE campaign and submit pending edge jobs from a parent job."""
        context = context or context_from_job(job)
        normalize_registry_path(self.config)
        run_dir = Path(job.run_directory or self._default_run_directory(job.id)).resolve()
        self._configure_logging(run_dir)
        logger.info("Preparing SepTop RBFE campaign submission in %s", run_dir)
        report_stage("campaign-preparation", summary="Preparing network and transformations")
        campaign = self._prepare_campaign(job, run_dir)
        child_jobs = self._submit_edge_jobs(job, campaign)
        reused_edges = campaign.get("reused_edge_manifest", [])

        results_dir = run_dir / "results"
        results_dir.mkdir(parents=True, exist_ok=True)
        result = Result(
            job_id=job.id,
            tool_name=self.tool_name,
            status=JobStatus.COMPLETED,
            metrics={
                "planned_edges": job.metadata.get("planned_edges", len(campaign["edge_manifest"])),
                "submitted_edges": len(child_jobs),
                "reused_edges": len(reused_edges),
            },
            paths=self._campaign_result_paths(campaign),
            extra={
                "child_job_ids": [child.id for child in child_jobs],
                "child_edges": {
                    item["edge_id"]: item["job_id"]
                    for item in campaign.get("pending_edge_manifest", campaign["edge_manifest"])
                    if "job_id" in item
                },
                "reused_edges": [item["edge_id"] for item in reused_edges],
                "submission_only": True,
            },
        )
        result.save(results_dir / "result_record.json")

        job.status = JobStatus.COMPLETED
        job.finished_at = datetime.now().astimezone()
        job.metadata["completion_scope"] = "submission"
        job.metadata["child_job_ids"] = [child.id for child in child_jobs]
        job.metadata["planned_edges"] = len(campaign["edge_manifest"])
        job.metadata["reused_edges"] = len(reused_edges)
        job.save_metadata(run_dir / "metadata.json")
        update_status(
            job.id,
            JobStatus.COMPLETED,
            finished_at=job.finished_at,
            registry_path=self.config.registry_path,
        )
        return result

    @reported_workflow(__name__.split(".")[0])
    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        context = context or context_from_job(job)
        run_dir = Path(job.run_directory or self._default_run_directory(job.id)).resolve()
        run_dir.mkdir(parents=True, exist_ok=True)
        self._configure_logging(run_dir)
        results_dir = run_dir / "results"
        results_dir.mkdir(parents=True, exist_ok=True)

        started_at = datetime.now().astimezone()
        job.started_at = started_at
        job.status = JobStatus.RUNNING
        job.save_metadata(run_dir / "metadata.json")
        update_status(
            job.id,
            JobStatus.RUNNING,
            started_at=started_at,
            registry_path=self.config.registry_path,
        )

        try:
            report_stage("campaign-preparation", summary="Preparing network and transformations")
            campaign = self._prepare_campaign(job, run_dir)
            pending_edge_manifest = campaign.get("pending_edge_manifest", campaign["edge_manifest"])
            reused_edge_manifest = campaign.get("reused_edge_manifest", [])
            edge_results = []
            if self.config.operation_mode == "run" and self.config.run_quickrun:
                edge_results = invoke_with_optional_context(
                    self._run_edges_locally,
                    pending_edge_manifest,
                    context=context,
                )
                self._refresh_network_bundle(campaign)

            failure_count = sum(1 for item in edge_results if item["returncode"] != 0)
            status = JobStatus.FAILED if failure_count else JobStatus.COMPLETED
            metrics = {
                "planned_edges": job.metadata.get("planned_edges", len(campaign["edge_manifest"])),
                "reused_edges": len(reused_edge_manifest),
                "executed_edges": len(edge_results),
                "failed_edges": failure_count,
            }
            result = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=status,
                metrics=metrics,
                paths=self._campaign_result_paths(campaign),
                extra={
                    "edges": edge_results,
                    "reused_edges": [item["edge_id"] for item in reused_edge_manifest],
                },
            )
            result.save(results_dir / "result_record.json")
            return result
        except Exception as exc:
            logger.exception("SepTop RBFE campaign failed: %s", exc)
            result = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=JobStatus.FAILED,
                metrics={},
                paths={},
                extra={"error": str(exc)},
            )
            result.save(results_dir / "result_record.json")
            raise
        finally:
            job.finished_at = datetime.now().astimezone()
            result_path = results_dir / "result_record.json"
            final_status = JobStatus.FAILED
            if result_path.exists():
                payload = json.loads(result_path.read_text(encoding="utf-8"))
                final_status = JobStatus(payload["status"])
            job.status = final_status
            job.save_metadata(run_dir / "metadata.json")
            update_status(
                job.id,
                final_status,
                finished_at=job.finished_at,
                registry_path=self.config.registry_path,
            )

    def _refresh_network_bundle(self, campaign: dict[str, Any]) -> None:
        network = campaign.get("network")
        bundle_path = campaign.get("bundle_path")
        edge_records_dir = campaign.get("edge_records_dir")
        if network is None or bundle_path is None:
            return
        save_network_bundle(
            network,
            bundle_path=Path(bundle_path),
            edge_records_dir=(
                Path(edge_records_dir)
                if self.config.export_bundle_edge_records and edge_records_dir is not None
                else None
            ),
        )

    def _prepare_campaign(self, job: Job, run_dir: Path) -> dict[str, Any]:
        from ..portable_network import verify_inputs

        verify_inputs(self.config, job)
        summary_path = (run_dir / "results" / "ligand_network_summary.txt").resolve()
        network: RbfeNetworkModel | None = None
        network_json_path: Path | None = None
        export_network_json_path: Path | None = None
        graphml_path: Path | None = None
        export_graphml_path: Path | None = None
        bundle_extract_dir: Path | None = None
        bundle_edge_records_dir: Path | None = None
        refresh_source_edge_records_dir: Path | None = None
        depictions: Path | None = None

        existing_network: RbfeNetworkModel | None = None
        if self.config.operation_mode == "refresh_bundle":
            refresh_source = self._resolve_bundle_refresh_source(
                self.config.bundle_refresh_source_path.resolve(),
                extract_dir=(run_dir / "inputs" / "refresh_bundle_source").resolve(),
            )
            existing_network = refresh_source["network"]
            network = existing_network
            refresh_source_edge_records_dir = refresh_source["edge_records_dir"]
        elif (
            self.config.existing_network_bundle_path is not None
            and self.config.existing_network_bundle_path.exists()
        ):
            bundle_extract_dir = (run_dir / "inputs" / "network_bundle").resolve()
            loaded_bundle = extract_network_bundle(
                self.config.existing_network_bundle_path.resolve(),
                extract_dir=bundle_extract_dir,
            )
            existing_network = loaded_bundle.network
            bundle_edge_records_dir = loaded_bundle.edge_records_dir
        elif self.config.existing_network_path is not None and self.config.existing_network_path.exists():
            existing_network = load_network(self.config.existing_network_path.resolve())

        if (
            existing_network is not None
            and self.config.ligand_sdf is None
            and not self.config.ligand_sdfs
            and not self.config.complexes
        ):
            network = existing_network
        elif self.config.ligand_sdf is not None or self.config.ligand_sdfs or self.config.complexes:
            records = self._load_ligand_records()
            network_mode = "extend" if self.config.operation_mode == "extend" else "create"
            network = self._planner().build_network(
                tool_name=self.tool_name,
                records=records,
                existing_network=existing_network,
                network_mode=network_mode,
            )

        if self.config.portable_network is not None:
            from ..portable_network import choose
            if self.config.operation_mode != "plan" or network is None:
                raise ValueError("Expected a reviewed network plan")
            for i, node in enumerate(network.nodes, 1):
                node.source_key = f"ligands:{i}"
            choose(network, self.config.portable_network.edges)
        if network is not None:
            network_dir = run_dir / self.config.network_dir_name
            network_json_path = (network_dir / "ligand_network.json").resolve()
            graphml_path = (network_dir / "ligand_network.graphml").resolve()
            save_network(network, json_path=network_json_path, graphml_path=graphml_path)
            export_network_json_path = (run_dir / "results" / "ligand_network.json").resolve()
            export_graphml_path = (run_dir / "results" / "ligand_network.graphml").resolve()
            save_network(
                network,
                json_path=export_network_json_path,
                graphml_path=export_graphml_path,
            )
            self._write_network_summary(network, summary_path)
            self._log_network_summary(network, summary_path)
            depictions = publish_depictions(network, run_dir / "results" / "network-ligands")

        transformation_manifest: list[dict[str, Any]] = []
        transformation_dir = run_dir / self.config.transformation_dir_name
        transformation_dir.mkdir(parents=True, exist_ok=True)
        edge_records_dir = (run_dir / "results" / "edge_records").resolve()
        edge_records_dir.mkdir(parents=True, exist_ok=True)
        if refresh_source_edge_records_dir is not None and refresh_source_edge_records_dir.exists():
            self._sync_tree_without_metadata(refresh_source_edge_records_dir, edge_records_dir)

        if self.config.operation_mode in {"prepare", "run"}:
            if self.config.existing_transformations_manifest_path is not None:
                transformation_manifest = self._load_existing_transformations_manifest(
                    self.config.existing_transformations_manifest_path.resolve(),
                    run_dir=run_dir,
                )
                logger.info(
                    "Reusing %d prepared transformations from %s",
                    len(transformation_manifest),
                    self.config.existing_transformations_manifest_path,
                )
            else:
                if network is None:
                    raise ValueError(
                        "Cannot prepare transformations without either an existing network "
                        "or an existing transformations manifest."
                    )
                transformation_manifest = self._prepare_transformations(
                    network=network,
                    transformation_dir=transformation_dir,
                    run_dir=run_dir,
                )

        transformation_manifest = self._ensure_manifest_edge_metadata(
            transformation_manifest,
            network=network,
            run_dir=run_dir,
        )
        reuse_sources = self._discover_reuse_edge_record_dirs(
            explicit_edge_records_path=self.config.edge_records_path,
            existing_network_path=self.config.existing_network_path,
            existing_transformations_manifest_path=self.config.existing_transformations_manifest_path,
            extracted_bundle_edge_records_dir=bundle_edge_records_dir,
        )
        pending_edge_manifest, reused_edge_manifest = self._apply_edge_reuse(
            transformation_manifest,
            edge_records_dir=edge_records_dir,
            reuse_sources=reuse_sources,
        )

        manifest_path = (run_dir / "results" / "transformations_manifest.json").resolve()
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(
            json.dumps({"edges": transformation_manifest}, indent=2),
            encoding="utf-8",
        )

        bundle_path: Path | None = None
        if network is not None and self.config.export_network_bundle:
            bundle_path = (run_dir / "results" / "ligand_network_bundle.zip").resolve()
            save_network_bundle(
                network,
                bundle_path=bundle_path,
                edge_records_dir=edge_records_dir if self.config.export_bundle_edge_records else None,
            )

        if self.config.portable_network is not None:
            from ..portable_network import verify
            verify_inputs(self.config, job)
            verify(self.config, bundle_path)
        if network_json_path is not None:
            job.metadata["network_json"] = str(network_json_path)
        job.metadata["planned_edges"] = (
            len(network.edges) if self.config.operation_mode == "plan" and network is not None
            else len(transformation_manifest)
        )
        job.metadata["reused_edges"] = len(reused_edge_manifest)
        job.save_metadata(run_dir / "metadata.json")
        record_job(job, registry_path=self.config.registry_path)

        return {
            "network": network,
            "network_json_path": network_json_path,
            "export_network_json_path": export_network_json_path,
            "export_graphml_path": export_graphml_path,
            "graphml_path": graphml_path,
            "summary_path": summary_path,
            "manifest_path": manifest_path,
            "edge_manifest": transformation_manifest,
            "pending_edge_manifest": pending_edge_manifest,
            "reused_edge_manifest": reused_edge_manifest,
            "edge_records_dir": edge_records_dir,
            "bundle_path": bundle_path,
            "network_depictions": depictions,
        }

    def _resolve_bundle_refresh_source(
        self,
        source_path: Path,
        *,
        extract_dir: Path,
    ) -> dict[str, Any]:
        if source_path.is_dir():
            results_dir = source_path
            campaign_dir = source_path
            if not (results_dir / "ligand_network.json").exists() and (source_path / "results").is_dir():
                results_dir = source_path / "results"
                campaign_dir = source_path
            elif source_path.name == "results":
                campaign_dir = source_path.parent
            network_json = results_dir / "ligand_network.json"
            if not network_json.exists():
                raise ValueError(
                    "refresh_bundle source directory must contain ligand_network.json directly "
                    "or under a results/ subdirectory."
                )
            network = load_network(network_json.resolve())
            edge_records_dir = self._repair_refresh_edge_records(
                results_dir=results_dir,
                campaign_dir=campaign_dir,
                network=network,
                repair_dir=extract_dir / "edge_records",
            )
            return {
                "network": network,
                "edge_records_dir": edge_records_dir,
            }

        if source_path.suffix.lower() == ".zip":
            loaded_bundle = extract_network_bundle(source_path, extract_dir=extract_dir)
            return {
                "network": loaded_bundle.network,
                "edge_records_dir": loaded_bundle.edge_records_dir,
            }

        if source_path.name == "ligand_network.json":
            edge_records_candidates = [
                source_path.parent / "edge_records",
                source_path.parent.parent / "results" / "edge_records",
            ]
            edge_records_dir = next((path for path in edge_records_candidates if path.exists()), None)
            return {
                "network": load_network(source_path.resolve()),
                "edge_records_dir": edge_records_dir.resolve() if edge_records_dir is not None else None,
            }

        raise ValueError(
            "bundle_refresh_source_path must be a campaign directory, results directory, "
            "ligand_network.json, or bundle zip."
        )

    def _repair_refresh_edge_records(
        self,
        *,
        results_dir: Path,
        campaign_dir: Path,
        network: RbfeNetworkModel,
        repair_dir: Path,
    ) -> Path | None:
        source_edge_records = results_dir / "edge_records"
        if source_edge_records.exists():
            self._sync_tree_without_metadata(source_edge_records, repair_dir)

        manifest_path = results_dir / "transformations_manifest.json"
        node_models = {node.ligand_id: node for node in network.nodes}
        edges_by_id = {edge.edge_id: edge for edge in network.edges}
        repaired = False
        repaired_edge_ids: set[str] = set()
        manifest: list[Any] = []
        if manifest_path.exists():
            try:
                raw_manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
                manifest_candidate = raw_manifest.get("edges", raw_manifest) if isinstance(raw_manifest, dict) else raw_manifest
                if isinstance(manifest_candidate, list):
                    manifest = manifest_candidate
            except Exception:
                logger.warning("Could not parse transformations manifest while refreshing bundle: %s", manifest_path)

        for item in manifest:
            if not isinstance(item, dict):
                continue
            edge_id = str(item.get("edge_id") or "").strip()
            if not edge_id:
                continue
            edge_run_dir = self._refresh_edge_run_dir(item, campaign_dir=campaign_dir, edge_id=edge_id)
            if self._backfill_refresh_edge_record(
                item,
                edge_run_dir=edge_run_dir,
                repair_dir=repair_dir,
                source_edge_records=source_edge_records,
                node_models=node_models,
                edges_by_id=edges_by_id,
            ):
                repaired = True
                repaired_edge_ids.add(edge_id)

        edges_dir = campaign_dir / "edges"
        if edges_dir.exists():
            for openfe_results in edges_dir.rglob("results/openfe_results.json"):
                edge_run_dir = openfe_results.parent.parent
                edge_id = edge_run_dir.name
                if edge_id in repaired_edge_ids:
                    continue
                item = {"edge_id": edge_id, "edge_run_dir": str(edge_run_dir)}
                edge = edges_by_id.get(edge_id)
                if edge is not None:
                    item.update(
                        {
                            "source_id": edge.source_id,
                            "target_id": edge.target_id,
                            "component_id": edge.component_id,
                            "edge_fingerprint": self._edge_fingerprint(edge, node_models=node_models),
                        }
                    )
                if self._backfill_refresh_edge_record(
                    item,
                    edge_run_dir=edge_run_dir,
                    repair_dir=repair_dir,
                    source_edge_records=source_edge_records,
                    node_models=node_models,
                    edges_by_id=edges_by_id,
                ):
                    repaired = True
                    repaired_edge_ids.add(edge_id)

        if repaired or (repair_dir.exists() and any(repair_dir.rglob("*"))):
            return repair_dir.resolve()
        return None

    def _backfill_refresh_edge_record(
        self,
        item: dict[str, Any],
        *,
        edge_run_dir: Path,
        repair_dir: Path,
        source_edge_records: Path,
        node_models: dict[str, RbfeNetworkNodeModel],
        edges_by_id: dict[str, RbfeEdgeModel],
    ) -> bool:
        edge_id = str(item.get("edge_id") or "").strip()
        if not edge_id:
            return False
        edge_results_dir = edge_run_dir / "results"
        openfe_results = edge_results_dir / "openfe_results.json"
        if not openfe_results.exists():
            return False
        edge_fingerprint = str(item.get("edge_fingerprint") or "").strip()
        edge = edges_by_id.get(edge_id)
        if not edge_fingerprint and edge is not None:
            try:
                edge_fingerprint = self._edge_fingerprint(edge, node_models=node_models)
            except Exception:
                logger.debug("Could not recompute fingerprint for edge %s during bundle refresh.", edge_id, exc_info=True)
        target_dir = repair_dir / (edge_fingerprint or edge_id)
        target_dir.mkdir(parents=True, exist_ok=True)
        for filename in ("openfe_results.json", "openfe_stdout.log", "openfe_stderr.log"):
            source = edge_results_dir / filename
            if source.exists():
                self._copy_file_with_retries(source, target_dir / filename)
        for marker in ("completed.marker", "failed.marker"):
            existing_marker = source_edge_records / (edge_fingerprint or edge_id) / marker
            if existing_marker.exists():
                (target_dir / marker).touch()
        if not (target_dir / "completed.marker").exists() and not (target_dir / "failed.marker").exists():
            (target_dir / "completed.marker").touch()
        if not (target_dir / "record.json").exists():
            record_payload = {
                "edge_id": edge_id,
                "source_id": item.get("source_id") or (edge.source_id if edge is not None else None),
                "target_id": item.get("target_id") or (edge.target_id if edge is not None else None),
                "component_id": item.get("component_id") or (edge.component_id if edge is not None else None),
                "edge_fingerprint": edge_fingerprint or None,
                "transformation_json": item.get("transformation_json"),
                "status": "completed",
                "reuse_status": item.get("reuse_status", "completed"),
                "reused_from": item.get("reused_from"),
            }
            (target_dir / "record.json").write_text(
                json.dumps(record_payload, indent=2),
                encoding="utf-8",
            )
        return True

    @staticmethod
    def _refresh_edge_run_dir(item: dict[str, Any], *, campaign_dir: Path, edge_id: str) -> Path:
        raw = item.get("edge_run_dir")
        if raw:
            edge_run_dir = Path(str(raw)).expanduser()
            if edge_run_dir.is_absolute():
                return edge_run_dir.resolve()
            return (campaign_dir / edge_run_dir).resolve()
        return (campaign_dir / "edges" / edge_id).resolve()

    def _campaign_result_paths(self, campaign: dict[str, Any]) -> dict[str, Path]:
        paths: dict[str, Path] = {
            "transformation_manifest": campaign["manifest_path"],
        }
        if campaign.get("edge_records_dir") is not None:
            paths["edge_records"] = campaign["edge_records_dir"]
        if campaign.get("network_json_path") is not None:
            paths["network_json"] = campaign["network_json_path"]
        if campaign.get("network_depictions") is not None:
            paths["network_depictions"] = campaign["network_depictions"]
        if campaign.get("summary_path") is not None and Path(campaign["summary_path"]).exists():
            paths["network_summary"] = campaign["summary_path"]
        if campaign.get("bundle_path") is not None and Path(campaign["bundle_path"]).exists():
            paths["network_bundle"] = campaign["bundle_path"]
        return paths

    def _load_ligand_records(self) -> list[LigandRecord]:
        from rdkit import Chem
        from rdkit.Chem import MolToMolBlock, MolToSmiles, rdmolops

        inputs: list[tuple[Any, Path | None, str, str]] = []
        if self.config.ligand_sdf is not None:
            supplier = Chem.SDMolSupplier(str(self.config.ligand_sdf), removeHs=False)
            for idx, mol in enumerate(supplier):
                if mol is None:
                    continue
                inputs.append((mol, self.config.protein_pdb, "shared_sdf", f"{self.config.ligand_sdf}:{idx}"))
        for ligand_sdf in self.config.ligand_sdfs:
            supplier = Chem.SDMolSupplier(str(ligand_sdf), removeHs=False)
            for idx, mol in enumerate(supplier):
                if mol is None:
                    continue
                inputs.append((mol, self.config.protein_pdb, "shared_sdf", f"{ligand_sdf}:{idx}"))
        for item in self.config.complexes:
            supplier = Chem.SDMolSupplier(str(item.ligand_sdf), removeHs=False)
            molecules = [mol for mol in supplier if mol is not None]
            if item.ligand_index >= len(molecules):
                raise ValueError(
                    f"ligand_index {item.ligand_index} out of range for {item.ligand_sdf}."
                )
            inputs.append(
                (
                    molecules[item.ligand_index],
                    item.protein_pdb,
                    "complex",
                    f"{item.ligand_sdf}:{item.ligand_index}",
                )
            )

        records: list[LigandRecord] = []
        seen_ids: set[str] = set()
        for idx, (mol, protein_pdb, source_kind, source_key) in enumerate(inputs, start=1):
            ligand_id = self._ligand_identifier(mol, fallback=f"ligand_{idx:03d}")
            if ligand_id in seen_ids:
                suffix = 2
                base_id = ligand_id
                while f"{base_id}_{suffix}" in seen_ids:
                    suffix += 1
                ligand_id = f"{base_id}_{suffix}"
            seen_ids.add(ligand_id)
            display_name = ligand_id
            canonical_smiles = MolToSmiles(Chem.RemoveHs(Chem.Mol(mol)))
            formal_charge = int(rdmolops.GetFormalCharge(mol))
            records.append(
                LigandRecord(
                    ligand_id=ligand_id,
                    display_name=display_name,
                    mol=mol,
                    canonical_smiles=canonical_smiles,
                    formal_charge=formal_charge,
                    protein_pdb=protein_pdb.resolve() if protein_pdb else None,
                    is_project_compound=ligand_id in set(self.config.project_compound_ids),
                    clash_score=0.0,
                    source_kind=source_kind,
                    source_key=source_key,
                    properties=self._extract_properties(mol),
                    molblock=MolToMolBlock(mol),
                )
            )
        if (
            not records
            and self.config.existing_network_path is None
            and self.config.existing_network_bundle_path is None
        ):
            raise ValueError("No ligands found for RBFE planning.")
        return records

    @staticmethod
    def _ligand_identifier(mol, *, fallback: str) -> str:
        for prop in ("_Name", "name", "Name", "ID", "id"):
            if mol.HasProp(prop):
                value = mol.GetProp(prop).strip()
                if value:
                    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)
        return fallback

    @staticmethod
    def _extract_properties(mol) -> dict[str, Any]:
        properties: dict[str, Any] = {}
        for prop in mol.GetPropNames():
            properties[prop] = mol.GetProp(prop)
        return properties

    def _protein_clash_score(self, mol, protein_pdb: Path | None) -> float:
        if protein_pdb is None:
            return 0.0
        ligand_positions: list[tuple[float, float, float]] = []
        conformer = mol.GetConformer()
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 1:
                continue
            pos = conformer.GetAtomPosition(atom.GetIdx())
            ligand_positions.append((float(pos.x), float(pos.y), float(pos.z)))
        protein_positions = self._load_protein_positions(protein_pdb)
        if not ligand_positions or not protein_positions:
            return 0.0

        clashes = 0
        for x1, y1, z1 in ligand_positions:
            for x2, y2, z2 in protein_positions:
                dx = x1 - x2
                dy = y1 - y2
                dz = z1 - z2
                if (dx * dx) + (dy * dy) + (dz * dz) < 2.56:
                    clashes += 1
                    break
        return clashes / len(ligand_positions)

    @staticmethod
    def _load_protein_positions(path: Path) -> list[tuple[float, float, float]]:
        positions: list[tuple[float, float, float]] = []
        for line in path.read_text(encoding="utf-8").splitlines():
            if not line.startswith(("ATOM", "HETATM")):
                continue
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if element == "H":
                continue
            try:
                positions.append(
                    (
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    )
                )
            except ValueError:
                continue
        return positions

    def _scientific_settings_payload(self) -> dict[str, Any]:
        return {
            "tool_name": self.tool_name,
            "protocol_kind": "septop",
            "partial_charge_method": self.config.partial_charge_method,
            "off_toolkit_backend": self.config.off_toolkit_backend,
            "charge_n_conformers": self.config.charge_n_conformers,
            "charge_nagl_model": self.config.charge_nagl_model,
            "charge_processors": self.config.charge_processors,
            "overwrite_charges": self.config.overwrite_charges,
            "protocol_repeats": self.config.protocol_repeats,
            "settings_overrides": self.config.settings_overrides,
        }

    @staticmethod
    def _hash_text(value: str) -> str:
        return hashlib.sha256(value.encode("utf-8")).hexdigest()

    def _hash_file(self, path: Path | None) -> str | None:
        if path is None:
            return None
        return hashlib.sha256(path.read_bytes()).hexdigest()

    def _edge_fingerprint(
        self,
        edge,
        *,
        node_models: dict[str, Any],
    ) -> str:
        source_node = node_models[edge.source_id]
        target_node = node_models[edge.target_id]
        payload = {
            "tool_name": self.tool_name,
            "source_id": edge.source_id,
            "target_id": edge.target_id,
            "source_molblock_sha256": self._hash_text(source_node.molblock or ""),
            "target_molblock_sha256": self._hash_text(target_node.molblock or ""),
            "representative_protein_sha256": self._hash_file(Path(edge.protein_pdb)) if edge.protein_pdb else None,
            "edge_kind": edge.edge_kind,
            "component_id": edge.component_id,
            "settings": self._scientific_settings_payload(),
        }
        return hashlib.sha256(
            json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
        ).hexdigest()

    def _edge_record_directory(self, edge_records_dir: Path, edge_fingerprint: str) -> Path:
        return (edge_records_dir / edge_fingerprint).resolve()

    def _write_edge_record_metadata(
        self,
        item: dict[str, Any],
        *,
        status: str,
        reused_from: str | None = None,
    ) -> None:
        edge_record_dir = Path(item["edge_record_dir"]).resolve()
        edge_record_dir.mkdir(parents=True, exist_ok=True)
        payload = {
            "edge_id": item["edge_id"],
            "source_id": item.get("source_id"),
            "target_id": item.get("target_id"),
            "component_id": item.get("component_id"),
            "edge_fingerprint": item.get("edge_fingerprint"),
            "transformation_json": item.get("transformation_json"),
            "status": status,
            "reuse_status": item.get("reuse_status", status),
            "reused_from": reused_from,
        }
        (edge_record_dir / "record.json").write_text(
            json.dumps(payload, indent=2),
            encoding="utf-8",
        )

    def _ensure_manifest_edge_metadata(
        self,
        manifest: list[dict[str, Any]],
        *,
        network: RbfeNetworkModel | None,
        run_dir: Path,
    ) -> list[dict[str, Any]]:
        if not manifest:
            return manifest
        node_models = {node.ligand_id: node for node in network.nodes} if network is not None else {}
        edges_by_id = {edge.edge_id: edge for edge in network.edges} if network is not None else {}
        edge_records_dir = (run_dir / "results" / "edge_records").resolve()
        for item in manifest:
            edge_id = str(item["edge_id"])
            edge_run_dir = Path(item.get("edge_run_dir") or (run_dir / "edges" / edge_id)).resolve()
            item["edge_run_dir"] = str(edge_run_dir)
            edge = edges_by_id.get(edge_id)
            if edge is not None:
                item.setdefault("source_id", edge.source_id)
                item.setdefault("target_id", edge.target_id)
                item.setdefault("component_id", edge.component_id)
                item.setdefault("representative_protein_pdb", edge.protein_pdb)
                item.setdefault("edge_kind", edge.edge_kind)
                if "edge_fingerprint" not in item:
                    item["edge_fingerprint"] = self._edge_fingerprint(edge, node_models=node_models)
            if "edge_fingerprint" in item:
                item["edge_record_dir"] = str(
                    self._edge_record_directory(edge_records_dir, str(item["edge_fingerprint"]))
                )
            else:
                item["edge_record_dir"] = str((edge_records_dir / edge_id).resolve())
            item.setdefault("reuse_status", "pending")
        return manifest

    def _discover_reuse_edge_record_dirs(
        self,
        *,
        explicit_edge_records_path: Path | None,
        existing_network_path: Path | None,
        existing_transformations_manifest_path: Path | None,
        extracted_bundle_edge_records_dir: Path | None,
    ) -> list[Path]:
        sources: list[Path] = []
        if explicit_edge_records_path is not None and explicit_edge_records_path.exists():
            sources.append(explicit_edge_records_path.resolve())
        if extracted_bundle_edge_records_dir is not None and extracted_bundle_edge_records_dir.exists():
            sources.append(extracted_bundle_edge_records_dir.resolve())
        if existing_network_path is not None:
            network_path = existing_network_path.resolve()
            candidates = [
                network_path.parent / "edge_records",
                network_path.parent.parent / "results" / "edge_records",
            ]
            for candidate in candidates:
                if candidate.exists():
                    sources.append(candidate.resolve())
        if existing_transformations_manifest_path is not None:
            candidate = existing_transformations_manifest_path.resolve().parent / "edge_records"
            if candidate.exists():
                sources.append(candidate.resolve())
        deduped: list[Path] = []
        seen: set[str] = set()
        for source in sources:
            key = str(source)
            if key in seen:
                continue
            seen.add(key)
            deduped.append(source)
        return deduped

    def _apply_edge_reuse(
        self,
        manifest: list[dict[str, Any]],
        *,
        edge_records_dir: Path,
        reuse_sources: list[Path],
    ) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
        pending: list[dict[str, Any]] = []
        reused: list[dict[str, Any]] = []
        for item in manifest:
            edge_record_dir = Path(item["edge_record_dir"]).resolve()
            edge_record_dir.mkdir(parents=True, exist_ok=True)
            reused_from: str | None = None
            if self.config.reuse_completed_edges and item.get("edge_fingerprint"):
                fingerprint = str(item["edge_fingerprint"])
                for source_root in reuse_sources:
                    candidate = (source_root / fingerprint).resolve()
                    if self._is_reusable_edge_record(candidate, fingerprint):
                        self._materialize_reused_edge(candidate, item)
                        item["reuse_status"] = "reused"
                        reused_from = str(candidate)
                        reused.append(item)
                        break
            if item.get("reuse_status") != "reused":
                item["reuse_status"] = "pending"
                pending.append(item)
            self._write_edge_record_metadata(item, status=item["reuse_status"], reused_from=reused_from)
        if reused:
            logger.info("Reusing %d previously completed RBFE edges.", len(reused))
        return pending, reused

    def _is_reusable_edge_record(self, edge_record_dir: Path, expected_fingerprint: str) -> bool:
        record_path = edge_record_dir / "record.json"
        if not record_path.exists():
            return False
        if not (edge_record_dir / "completed.marker").exists():
            return False
        if not (edge_record_dir / "openfe_results.json").exists():
            return False
        try:
            payload = json.loads(record_path.read_text(encoding="utf-8"))
        except Exception:
            return False
        if payload.get("edge_fingerprint") == expected_fingerprint:
            return True
        return payload.get("edge_fingerprint") is None and edge_record_dir.name == expected_fingerprint

    def _materialize_reused_edge(self, source_edge_record_dir: Path, item: dict[str, Any]) -> None:
        target_edge_record_dir = Path(item["edge_record_dir"]).resolve()
        if target_edge_record_dir.exists():
            shutil.rmtree(target_edge_record_dir)
        shutil.copytree(source_edge_record_dir, target_edge_record_dir)

        edge_results_dir = Path(item["edge_run_dir"]).resolve() / "results"
        edge_results_dir.mkdir(parents=True, exist_ok=True)
        for filename in ("openfe_results.json", "openfe_stdout.log", "openfe_stderr.log"):
            source = source_edge_record_dir / filename
            if source.exists():
                self._copy_file_with_retries(source, edge_results_dir / filename)

    def _prepare_transformations(
        self,
        *,
        network: RbfeNetworkModel,
        transformation_dir: Path,
        run_dir: Path,
    ) -> list[dict[str, Any]]:
        try:
            import openfe
            from openfe.protocols.openmm_septop import SepTopProtocol
            from openfe.protocols.openmm_utils.charge_generation import (
                bulk_assign_partial_charges,
            )
            from openfe.protocols.openmm_utils.omm_settings import (
                OpenFFPartialChargeSettings,
            )
            from openff.units import unit
            from rdkit import Chem
        except ModuleNotFoundError as exc:
            raise RuntimeError(
                "OpenFE SepTop dependencies are missing. Install openfe/openff/rdkit."
            ) from exc

        ligands_by_id: dict[str, Any] = {}
        node_models = {node.ligand_id: node for node in network.nodes}
        charge_settings = OpenFFPartialChargeSettings(
            partial_charge_method=self.config.partial_charge_method,
            off_toolkit_backend=self.config.off_toolkit_backend,
        )
        openfe_components = []
        component_ids: list[str] = []
        for node in network.nodes:
            if node.molblock is None:
                raise ValueError(f"Persisted network node {node.ligand_id} is missing molblock data.")
            mol = Chem.MolFromMolBlock(node.molblock, removeHs=False)
            if mol is None:
                raise ValueError(f"Could not reconstruct ligand {node.ligand_id} from network.")
            mol.SetProp("_Name", node.ligand_id)
            openfe_components.append(openfe.SmallMoleculeComponent.from_rdkit(mol))
            component_ids.append(node.ligand_id)

        charged = bulk_assign_partial_charges(
            molecules=openfe_components,
            overwrite=self.config.overwrite_charges,
            method=charge_settings.partial_charge_method,
            toolkit_backend=charge_settings.off_toolkit_backend,
            generate_n_conformers=self.config.charge_n_conformers,
            nagl_model=self.config.charge_nagl_model,
            processors=self.config.charge_processors,
        )
        ligands_by_id = {
            ligand_id: component
            for ligand_id, component in zip(component_ids, charged, strict=False)
        }

        protocol_settings = SepTopProtocol.default_settings()
        if self.config.protocol_repeats is not None:
            protocol_settings.protocol_repeats = self.config.protocol_repeats
        self._apply_settings_overrides(protocol_settings, unit)
        protocol = SepTopProtocol(protocol_settings)

        solvent = openfe.SolventComponent()
        manifest: list[dict[str, Any]] = []
        for edge in network.edges:
            protein_path = edge.protein_pdb or node_models[edge.protein_source_id].protein_pdb
            if protein_path is None:
                raise ValueError(f"No protein structure could be resolved for edge {edge.edge_id}.")
            protein = openfe.ProteinComponent.from_pdb_file(str(protein_path))  # type: ignore[arg-type]
            system_a = openfe.ChemicalSystem(
                {
                    "ligand": ligands_by_id[edge.source_id],
                    "protein": protein,
                    "solvent": solvent,
                },
                name=edge.source_id,
            )
            system_b = openfe.ChemicalSystem(
                {
                    "ligand": ligands_by_id[edge.target_id],
                    "protein": protein,
                    "solvent": solvent,
                },
                name=edge.target_id,
            )
            transformation = openfe.Transformation(
                stateA=system_a,
                stateB=system_b,
                mapping=None,
                protocol=protocol,
                name=self._sanitize_name(edge.edge_id),
            )
            edge_dir = (run_dir / "edges" / edge.edge_id).resolve()
            edge_dir.mkdir(parents=True, exist_ok=True)
            json_path = (transformation_dir / f"{transformation.name}.json").resolve()
            transformation.to_json(json_path)
            manifest.append(
                {
                    "edge_id": edge.edge_id,
                    "source_id": edge.source_id,
                    "target_id": edge.target_id,
                    "component_id": edge.component_id,
                    "transformation_name": transformation.name,
                    "transformation_json": str(json_path),
                    "edge_run_dir": str(edge_dir),
                    "edge_fingerprint": self._edge_fingerprint(edge, node_models=node_models),
                    "representative_protein_pdb": str(protein_path),
                    "edge_kind": edge.edge_kind,
                }
            )
        return manifest

    def _load_existing_transformations_manifest(
        self,
        manifest_path: Path,
        *,
        run_dir: Path,
    ) -> list[dict[str, Any]]:
        with smart_open(manifest_path, "r", encoding="utf-8") as handle:
            payload = json.load(handle)
        raw_edges = payload.get("edges", [])
        if not isinstance(raw_edges, list):
            raise ValueError(f"Invalid transformations manifest format: {manifest_path}")

        normalized: list[dict[str, Any]] = []
        manifest_root = manifest_path.parent
        for item in raw_edges:
            if not isinstance(item, dict):
                raise ValueError(f"Invalid edge entry in transformations manifest: {item!r}")
            edge_id = str(item.get("edge_id") or "").strip()
            transformation_json_raw = item.get("transformation_json")
            if not edge_id:
                raise ValueError("Each manifest edge entry must contain 'edge_id'.")
            if not transformation_json_raw:
                raise ValueError(
                    f"Manifest edge '{edge_id}' is missing 'transformation_json'."
                )
            transformation_json = Path(str(transformation_json_raw))
            if not transformation_json.is_absolute():
                transformation_json = (manifest_root / transformation_json).resolve()
            if not transformation_json.exists():
                raise ValueError(
                    f"Transformation JSON for edge '{edge_id}' does not exist: {transformation_json}"
                )
            edge_run_dir = (run_dir / "edges" / edge_id).resolve()
            edge_run_dir.mkdir(parents=True, exist_ok=True)
            normalized_item = dict(item)
            normalized_item["edge_id"] = edge_id
            normalized_item["transformation_json"] = str(transformation_json)
            normalized_item["edge_run_dir"] = str(edge_run_dir)
            normalized.append(normalized_item)
        return normalized

    def _write_network_summary(self, network: RbfeNetworkModel, output_path: Path) -> None:
        charge_buckets: dict[int, list[str]] = {}
        for node in network.nodes:
            charge_buckets.setdefault(node.formal_charge, []).append(node.ligand_id)

        component_nodes: dict[str, set[str]] = {}
        component_edge_kinds: dict[str, dict[str, int]] = {}
        for edge in network.edges:
            component_nodes.setdefault(edge.component_id, set()).update((edge.source_id, edge.target_id))
            kinds = component_edge_kinds.setdefault(edge.component_id, {})
            kinds[edge.edge_kind] = kinds.get(edge.edge_kind, 0) + 1

        lines = [
            "SepTop RBFE Ligand Network Summary",
            "",
            f"Total ligands: {len(network.nodes)}",
            f"Total edges: {len(network.edges)}",
            f"Project compounds: {', '.join(network.metadata.get('project_compounds', [])) or '(none)'}",
            "",
            "Formal charge buckets:",
        ]
        for charge in sorted(charge_buckets):
            ligand_ids = sorted(charge_buckets[charge])
            lines.append(
                f"- charge {charge}: {len(ligand_ids)} ligands -> {', '.join(ligand_ids)}"
            )
        lines.extend(["", "Components:"])
        for component_id in sorted(component_nodes):
            nodes = sorted(component_nodes[component_id])
            edge_kind_counts = component_edge_kinds.get(component_id, {})
            edge_kind_text = ", ".join(
                f"{kind}={count}" for kind, count in sorted(edge_kind_counts.items())
            ) or "(none)"
            representative_protein = next(
                (
                    edge.protein_pdb
                    for edge in network.edges
                    if edge.component_id == component_id and edge.protein_pdb
                ),
                None,
            )
            lines.append(
                f"- {component_id}: {len(nodes)} ligands, edge kinds: {edge_kind_text}, "
                f"representative protein: {representative_protein or '(none)'}"
            )
            lines.append(f"  ligands: {', '.join(nodes)}")
        lines.extend(["", "Edges:"])
        for edge in sorted(network.edges, key=lambda item: (item.component_id, item.source_id, item.target_id)):
            similarity = edge.scores.get("similarity", "n/a")
            clash = edge.scores.get("shared_protein_clash_score", "n/a")
            lines.append(
                f"- {edge.component_id}: {edge.source_id} -> {edge.target_id} "
                f"[{edge.edge_kind}, similarity={similarity}, shared_clash={clash}]"
            )

        output_path.parent.mkdir(parents=True, exist_ok=True)
        output_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    def _log_network_summary(
        self,
        network: RbfeNetworkModel,
        summary_path: Path,
    ) -> None:
        charge_counts: dict[int, int] = {}
        for node in network.nodes:
            charge_counts[node.formal_charge] = charge_counts.get(node.formal_charge, 0) + 1
        logger.info(
            "Generated ligand network with %d ligands and %d edges.",
            len(network.nodes),
            len(network.edges),
        )
        logger.info(
            "Project compounds present: %s",
            ", ".join(network.metadata.get("project_compounds", [])) or "(none)",
        )
        for charge in sorted(charge_counts):
            logger.info("Charge bucket %s contains %d ligands.", charge, charge_counts[charge])

        components: dict[str, list[str]] = {}
        edge_kind_counts: dict[str, dict[str, int]] = {}
        for edge in network.edges:
            components.setdefault(edge.component_id, []).extend([edge.source_id, edge.target_id])
            kinds = edge_kind_counts.setdefault(edge.component_id, {})
            kinds[edge.edge_kind] = kinds.get(edge.edge_kind, 0) + 1

        for component_id in sorted(components):
            ligands = sorted(set(components[component_id]))
            kinds = edge_kind_counts.get(component_id, {})
            kind_text = ", ".join(f"{kind}={count}" for kind, count in sorted(kinds.items())) or "(none)"
            representative_protein = next(
                (
                    edge.protein_pdb
                    for edge in network.edges
                    if edge.component_id == component_id and edge.protein_pdb
                ),
                None,
            )
            logger.info(
                "Component %s: %d ligands (%s); representative_protein=%s; ligands=%s",
                component_id,
                len(ligands),
                kind_text,
                representative_protein or "(none)",
                ", ".join(ligands),
            )
        logger.info("Wrote ligand network summary to %s", summary_path)

    @staticmethod
    def _coerce_setting_value(value, unit_module):
        if isinstance(value, str):
            parts = value.split()
            if len(parts) == 2:
                number, unit_name = parts
                try:
                    unit_obj = getattr(unit_module, unit_name)
                    return float(number) * unit_obj
                except (AttributeError, ValueError):
                    return value
        return value

    def _apply_settings_overrides(self, settings, unit_module) -> None:
        for path, value in self.config.settings_overrides.items():
            target = settings
            segments = path.split(".")
            for segment in segments[:-1]:
                if not hasattr(target, segment):
                    raise ValueError(f"Unknown settings path segment '{segment}' in '{path}'.")
                target = getattr(target, segment)
            final_attr = segments[-1]
            if not hasattr(target, final_attr):
                raise ValueError(f"Unknown settings attribute '{final_attr}' in '{path}'.")
            setattr(target, final_attr, self._coerce_setting_value(value, unit_module))

    def _run_edges_locally(
        self,
        edge_manifest: list[dict[str, Any]],
        *,
        context: RuntimeContext,
    ) -> list[dict[str, Any]]:
        results: list[dict[str, Any]] = []
        reporter = current_reporter()
        failed = 0
        for index, item in enumerate(edge_manifest, 1):
            if reporter is not None:
                reporter.tasks({"PENDING": len(edge_manifest) - index, "RUNNING": 1,
                                "COMPLETED": len(results) - failed, "FAILED": failed}, label="Edges")
            report_stage(f"edge-{item['edge_id']}/quickrun", summary=f"Running edge {index}/{len(edge_manifest)}; engine counters unavailable")
            edge_dir = Path(item["edge_run_dir"]).resolve()
            result = self._execute_edge_quickrun(
                transformation_json=Path(item["transformation_json"]).resolve(),
                edge_run_dir=edge_dir,
                context=context,
            )
            result["edge_id"] = item["edge_id"]
            self._finalize_edge_record(item, result)
            results.append(result)
            failed += int(result["returncode"] != 0)
            if reporter is not None:
                reporter.tasks({"PENDING": len(edge_manifest) - index, "RUNNING": 0,
                                "COMPLETED": len(results) - failed, "FAILED": failed}, label="Edges")
        return results

    def _submit_edge_jobs(self, campaign_job: Job, campaign: dict[str, Any]) -> list[Job]:
        specs: list[CallableChildJobSpec] = []
        report_stage("submission", len(campaign.get("pending_edge_manifest", campaign["edge_manifest"])) or None,
                     unit="edge jobs", summary="Submitting independent edge workers")
        edge_items: list[dict[str, Any]] = []
        for item in campaign.get("pending_edge_manifest", campaign["edge_manifest"]):
            edge_id = item["edge_id"]
            edge_run_dir = Path(item["edge_run_dir"]).resolve()
            child_metadata = {
                "section": self.section,
                "job_kind": "edge",
                "parent_job_id": campaign_job.id,
                "edge_id": edge_id,
                "submission_cwd": campaign_job.metadata.get("submission_cwd"),
            }
            specs.append(
                CallableChildJobSpec(
                    id=f"{campaign_job.id}-{self._short_job_token(edge_id)}",
                    tool_name=self.tool_name,
                    run_directory=edge_run_dir,
                    metadata=child_metadata,
                    run=EdgeQuickrun(self.config, dict(item)),
                )
            )
            edge_items.append(item)

        child_jobs = submit_callable_child_jobs(campaign_job, self.config, specs)
        report_advance(len(child_jobs), force=True)
        for item, child_job in zip(edge_items, child_jobs, strict=True):
            item["job_id"] = child_job.id
            backend_job_id = child_job.metadata.get("backend_job_id")
            if backend_job_id is not None:
                item["backend_job_id"] = backend_job_id
            if "slurm_job_id" in child_job.metadata:
                item["slurm_job_id"] = child_job.metadata["slurm_job_id"]
            if "edge_script" in child_job.metadata:
                item["edge_script"] = child_job.metadata["edge_script"]
        manifest_path = Path(campaign["manifest_path"])
        manifest_path.parent.mkdir(parents=True, exist_ok=True)
        manifest_path.write_text(json.dumps({"edges": campaign["edge_manifest"]}, indent=2), encoding="utf-8")
        return child_jobs

    def _finalize_edge_record(self, item: dict[str, Any], result: dict[str, Any]) -> None:
        edge_record_dir = Path(item["edge_record_dir"]).resolve()
        edge_record_dir.mkdir(parents=True, exist_ok=True)
        for marker in ("completed.marker", "failed.marker"):
            marker_path = edge_record_dir / marker
            if marker_path.exists():
                marker_path.unlink()
        results_dir = Path(item["edge_run_dir"]).resolve() / "results"
        for filename in ("openfe_results.json", "openfe_stdout.log", "openfe_stderr.log"):
            source = results_dir / filename
            if source.exists():
                self._copy_file_with_retries(source, edge_record_dir / filename)
        if result["returncode"] == 0:
            publish_edge_preview(edge_record_dir)
            (edge_record_dir / "completed.marker").touch()
            status = "completed"
        else:
            (edge_record_dir / "failed.marker").touch()
            status = "failed"
        self._write_edge_record_metadata(item, status=status, reused_from=item.get("reused_from"))

    def _resolve_edge_work_dir(
        self,
        edge_run_dir: Path,
        edge_id: str,
        *,
        context: RuntimeContext,
    ) -> Path:
        if context.allocated_runtime:
            return context.scratch_subdir(f"caddforge_openfe_rbfe_{self._short_job_token(edge_id)}")
        return edge_run_dir

    def _sync_tree_without_metadata(self, source_dir: Path, target_dir: Path) -> None:
        if not source_dir.exists():
            return
        target_dir.mkdir(parents=True, exist_ok=True)
        for source in source_dir.rglob("*"):
            rel = source.relative_to(source_dir)
            target = target_dir / rel
            if source.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            self._copy_file_with_retries(source, target)

    @staticmethod
    def _copy_file_with_retries(source: Path, target: Path) -> None:
        for attempt in range(5):
            try:
                shutil.copyfile(source, target)
                return
            except OSError as exc:
                if exc.errno in {errno.EAGAIN, errno.EWOULDBLOCK, errno.EPERM} and attempt < 4:
                    time.sleep(0.5 * (attempt + 1))
                    continue
                raise

    def _execute_edge_quickrun(
        self,
        *,
        transformation_json: Path,
        edge_run_dir: Path,
        context: RuntimeContext,
    ) -> dict[str, Any]:
        edge_run_dir.mkdir(parents=True, exist_ok=True)
        results_dir = edge_run_dir / "results"
        results_dir.mkdir(parents=True, exist_ok=True)
        edge_id = edge_run_dir.name
        work_edge_dir = self._resolve_edge_work_dir(edge_run_dir, edge_id, context=context)
        work_edge_dir.mkdir(parents=True, exist_ok=True)
        work_results_dir = work_edge_dir / "results"
        work_results_dir.mkdir(parents=True, exist_ok=True)
        quickrun_workdir = work_edge_dir / "openfe_run"
        quickrun_workdir.mkdir(parents=True, exist_ok=True)
        output_json = work_results_dir / "openfe_results.json"
        stdout_path = results_dir / "openfe_stdout.log"
        stderr_path = results_dir / "openfe_stderr.log"
        work_stdout_path = work_results_dir / "openfe_stdout.log"
        work_stderr_path = work_results_dir / "openfe_stderr.log"
        cmd = [
            "openfe",
            "quickrun",
            str(transformation_json),
            "-o",
            str(output_json),
            "-d",
            str(quickrun_workdir),
        ]
        cmd.extend(self.config.quickrun_extra_args)
        reporter = current_reporter()
        if reporter is not None:
            reporter.register_log(stdout_path, label=f"OpenFE {edge_id} output", source=work_stdout_path)
            reporter.register_log(stderr_path, label=f"OpenFE {edge_id} errors", stream="stderr", source=work_stderr_path)
        from caddforge.core.filesystem import copy_verified
        from caddforge.core.processes import run_streaming
        staged_transform = work_edge_dir / "transformation.json"
        if staged_transform.resolve() != transformation_json.resolve():
            copy_verified(transformation_json, staged_transform)
            cmd[2] = str(staged_transform)
        proc = run_streaming(cmd, cwd=work_edge_dir, stdout_path=work_stdout_path, stderr_path=work_stderr_path)
        if work_edge_dir.resolve() != edge_run_dir.resolve():
            from caddforge.core.artifact_sync import publish_closed_tree
            report_stage("publication", summary="Publishing closed edge outputs")
            if not publish_closed_tree(work_edge_dir, edge_run_dir).complete:
                context.retain_scratch("RBFE edge artifact publication incomplete")
                raise OSError(f"Edge outputs remain in {work_edge_dir}")
        return {
            "returncode": proc.returncode,
            "results_json": str(results_dir / "openfe_results.json"),
            "quickrun_workdir": str(edge_run_dir / "openfe_run"),
            "stdout": str(stdout_path),
            "stderr": str(stderr_path),
        }

    def _edge_shell_command(
        self,
        *,
        transformation_json: Path,
        edge_run_dir: Path,
        edge_record_dir: Path,
    ) -> str:
        results_dir = (edge_run_dir / "results").resolve()
        results_dir.mkdir(parents=True, exist_ok=True)
        extra_args = " ".join(self._shell_quote(arg) for arg in self.config.quickrun_extra_args)
        scratch_name = f"caddforge_openfe_rbfe_{self._short_job_token(edge_run_dir.name)}"
        base_cmd = [
            "set -euo pipefail",
            f"EDGE_RUN_DIR={self._shell_quote(str(edge_run_dir))}",
            f"EDGE_RECORD_DIR={self._shell_quote(str(edge_record_dir))}",
            f"TRANSFORMATION_JSON={self._shell_quote(str(transformation_json))}",
            'SCRATCH_BASE="${CADD_FORGE_SCRATCH_DIR:-/tmp}"',
            'mkdir -p "$SCRATCH_BASE"',
            f"SCRATCH_EDGE_DIR=\"$SCRATCH_BASE/{scratch_name}\"",
            "SCRATCH_RESULTS_DIR=\"$SCRATCH_EDGE_DIR/results\"",
            "SCRATCH_WORKDIR=\"$SCRATCH_EDGE_DIR/openfe_run\"",
            "mkdir -p \"$SCRATCH_RESULTS_DIR\" \"$SCRATCH_WORKDIR\" \"$EDGE_RUN_DIR/results\" \"$EDGE_RECORD_DIR\"",
            "if openfe quickrun \"$TRANSFORMATION_JSON\" "
            "-o \"$SCRATCH_RESULTS_DIR/openfe_results.json\" "
            "-d \"$SCRATCH_WORKDIR\""
            + (f" {extra_args}" if extra_args else "")
            + " > \"$SCRATCH_RESULTS_DIR/openfe_stdout.log\" 2> \"$SCRATCH_RESULTS_DIR/openfe_stderr.log\"; then rc=0; else rc=$?; fi",
            "while IFS= read -r -d '' d; do "
            "rel=\"${d#$SCRATCH_EDGE_DIR/}\"; mkdir -p \"$EDGE_RUN_DIR/$rel\"; "
            "done < <(find \"$SCRATCH_EDGE_DIR\" -mindepth 1 -type d -print0)",
            "while IFS= read -r -d '' f; do "
            "rel=\"${f#$SCRATCH_EDGE_DIR/}\"; mkdir -p \"$(dirname \"$EDGE_RUN_DIR/$rel\")\"; "
            "command cp -f \"$f\" \"$EDGE_RUN_DIR/$rel\"; "
            "done < <(find \"$SCRATCH_EDGE_DIR\" -mindepth 1 ! -type d -print0)",
            "rm -f \"$EDGE_RECORD_DIR/completed.marker\" \"$EDGE_RECORD_DIR/failed.marker\"",
            "for f in openfe_results.json openfe_stdout.log openfe_stderr.log; do "
            "if [[ -f \"$SCRATCH_RESULTS_DIR/$f\" ]]; then command cp -f \"$SCRATCH_RESULTS_DIR/$f\" \"$EDGE_RECORD_DIR/$f\"; fi; "
            "done",
            "if [[ \"$rc\" -eq 0 ]]; then touch \"$EDGE_RECORD_DIR/completed.marker\"; else touch \"$EDGE_RECORD_DIR/failed.marker\"; fi",
            "exit \"$rc\"",
        ]
        return "\n".join(base_cmd)

    def _write_edge_shell_script(
        self,
        *,
        transformation_json: Path,
        edge_run_dir: Path,
        edge_record_dir: Path,
    ) -> Path:
        edge_run_dir.mkdir(parents=True, exist_ok=True)
        script_path = (edge_run_dir / "edge_job.sh").resolve()
        script = "#!/bin/bash\n" + self._edge_shell_command(
            transformation_json=transformation_json,
            edge_run_dir=edge_run_dir,
            edge_record_dir=edge_record_dir,
        ) + "\n"
        script_path.write_text(script, encoding="utf-8")
        best_effort_chmod(script_path, 0o755, logger=logger, description="RBFE edge script")
        return script_path

    @staticmethod
    def _shell_quote(value: str) -> str:
        return "'" + value.replace("'", "'\"'\"'") + "'"

    @staticmethod
    def _short_job_token(value: str) -> str:
        token = re.sub(r"[^A-Za-z0-9]+", "-", value).strip("-").lower()
        return token[:40] if token else uuid4().hex[:12]

    @staticmethod
    def _sanitize_name(value: str) -> str:
        return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


@dataclass
class EdgeQuickrun:
    """Serializable scientific edge policy executed by the ordinary core worker."""

    config: OpenfeRbfeSeptopConfig
    item: dict[str, Any]

    def __call__(self, job: Job, context: RuntimeContext | None = None) -> Result:
        context = context or context_from_job(job)
        from caddforge.core.reporting import job_reporting

        with job_reporting(job, context, self.config) as reporter:
            reporter.attach_logger("cadd_fep")
            reporter.stage(
                "quickrun",
                summary="Running OpenFE edge; validated engine counters unavailable",
            )
            workflow = OpenfeRbfeSeptopWorkflow(self.config)
            result = workflow._execute_edge_quickrun(
                transformation_json=Path(self.item["transformation_json"]).resolve(),
                edge_run_dir=Path(job.run_directory).resolve(),
                context=context,
            )
            item = dict(self.item)
            item.setdefault(
                "edge_record_dir",
                str(
                    Path(job.run_directory).parent.parent
                    / "results/edge_records"
                    / item["edge_id"]
                ),
            )
            reporter.stage("publication", summary="Publishing the edge record")
            workflow._finalize_edge_record(item, result)
            status = (
                JobStatus.COMPLETED if result["returncode"] == 0 else JobStatus.FAILED
            )
            return Result(
                job.id,
                job.tool_name,
                status,
                {"return_code": result["returncode"]},
                {
                    "results_json": Path(result["results_json"]),
                    "stdout_log": Path(result["stdout"]),
                    "stderr_log": Path(result["stderr"]),
                },
            )
