"""Review a completed ABFE lineage on the controller, then run one independent child."""

from __future__ import annotations

import json
import logging
import math
from pathlib import Path
from typing import Any, Literal
from uuid import uuid4

from pydantic import ConfigDict, Field, StrictInt, field_validator
from caddforge.config import BaseConfig
from caddforge.core.artifact_sync import publish_closed_tree
from caddforge.core.execution import default_run_directory, persist_config
from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import record_job
from caddforge.core.reporting import reported_workflow, report_stage
from caddforge.core.result import Result
from caddforge.core.runtime_context import RuntimeContext, context_from_job
from caddforge.core.workflow import Workflow

from .lineage import discover, verify, check_launch

logger = logging.getLogger(__name__)


class ExtensionConfig(BaseConfig):
    """Select existing sampled states. All physical settings come from the reporter."""

    model_config = ConfigDict(extra="forbid")
    parent_job_id: str = Field(min_length=1)
    leg: Literal["solvent", "complex"]
    repeat_id: str = Field(pattern=r"^(0|[1-9][0-9]{0,38})$")
    state_ids: list[StrictInt] = Field(min_length=1)
    additional_sampling_per_state: str = Field(
        pattern=r"^[0-9]+(?:\.[0-9]+)? +(ps|ns|picoseconds?|nanoseconds?)$"
    )

    @field_validator("state_ids")
    @classmethod
    def contiguous(cls, ids: list[int]) -> list[int]:
        if ids[0] < 0 or any(b != a + 1 for a, b in zip(ids, ids[1:])):
            raise ValueError("Select increasing contiguous zero-based parent state IDs")
        return ids

    @property
    def duration_ps(self) -> float:
        value, unit = self.additional_sampling_per_state.split()
        duration = float(value) * (1000 if unit.startswith("n") else 1)
        if not math.isfinite(duration) or duration <= 0:
            raise ValueError("Additional time must be finite and positive")
        return duration

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        return {
            **super().example_dict(),
            "parent_job_id": "completed-job-id",
            "leg": "complex",
            "repeat_id": "123456789",
            "state_ids": [18, 19, 20, 21, 22, 23],
            "additional_sampling_per_state": "10 nanosecond",
        }


class ExtensionWorkflow(Workflow):
    """Create a new job with verified source provenance and no parent mutation."""

    tool_name = "openfe-abfe-extend"
    section = "fep"

    def __init__(self, config: ExtensionConfig, **kwargs: Any):
        self.config = config

    def _plan(
        self,
        selection: dict[str, Any],
        paths: tuple[Path, Path],
        *,
        review: bool = False,
    ) -> dict[str, Any]:
        from .native import inspect_parent, reporter

        cfg = self.config
        platform = selection["platform"]
        if review and cfg.backend == "slurm":
            # Submission nodes need no accelerator. Repeat the check with the
            # archived platform and device policy on the allocated worker.
            from .lineage import platform_settings

            platform = platform_settings("CPU", None)
        with reporter(*paths) as r:
            plan = inspect_parent(
                r,
                cfg.state_ids,
                cfg.duration_ps,
                selection["lineage"],
                platform,
            )
        original = selection["legs"][cfg.leg][cfg.repeat_id]["estimate"]
        if abs(plan["baseline"]["delta_kcal_mol"] - original) > 1e-4:
            raise ValueError("Native parent MBAR baseline mismatch (>0.0001 kcal/mol)")
        return plan

    def prepare_job(self) -> Job:
        cfg = self.config
        selection = discover(cfg)
        plan = self._plan(selection, verify(selection, cfg), review=True)
        selection["state_ids"] = cfg.state_ids
        selection["additional_ps"] = cfg.duration_ps
        selection["checkpoint_iteration"] = plan["info"]["checkpoint_iteration"]
        key = uuid4().hex
        root = (cfg.run_directory or default_run_directory(Path("runs"), key)).resolve()
        if root.is_relative_to(Path(selection["parent_record"]).parent.parent):
            raise ValueError("Extension output overlaps its parent")
        root.mkdir(parents=True, exist_ok=True)
        if any(root.iterdir()):
            raise FileExistsError("Use an empty extension run directory")
        path = root / "parent.json"
        atomic_write_json(path, selection)
        job = Job(
            id=key,
            tool_name=self.tool_name,
            run_directory=root,
            metadata={
                "section": self.section,
                "source_job_ids": [cfg.parent_job_id],
                "selection_sha256": file_sha256(path),
            },
        )
        persist_config(cfg, root)
        job.save_metadata(root / "metadata.json")
        record_job(job, registry_path=cfg.registry_path)
        return job

    @reported_workflow("cadd_fep")
    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        from .analysis import cycle
        from .native import propagate

        cfg = self.config
        context = context or context_from_job(job)
        root = context.run_dir
        destination = root / "results" / "extension"
        work = (
            context.scratch_subdir("extension-" + job.id)
            if context.allocated_runtime
            else root / "work"
        )
        out = work / "extension"
        if context.allocated_runtime:
            context.retain_scratch("ABFE extension publication pending")
        try:
            report_stage(
                "verification", summary="Checking completed parent and full checkpoint"
            )
            path = root / "parent.json"
            if file_sha256(path) != job.metadata["selection_sha256"]:
                raise ValueError("Reviewed parent evidence changed")
            selection = json.loads(path.read_text())
            if (
                selection["state_ids"] != cfg.state_ids
                or selection["additional_ps"] != cfg.duration_ps
            ):
                raise ValueError("Reviewed window request changed")
            check_launch(job, cfg.slurm_env_pack_path, selection["runtime"])
            original = verify(selection, cfg)
            if destination.exists():
                raise FileExistsError("Extension cannot replace a previous result")
            out.mkdir(parents=True)
            staged = (work / "parent.nc", work / "checkpoint.nc")
            for source, target in zip(original, staged):
                copy_verified(source, target)
            for name, target in zip(("trajectory", "checkpoint"), staged):
                if file_sha256(target) != selection["pair"][name]["sha256"]:
                    raise ValueError(f"Changed staged {name}")
            plan = self._plan(selection, staged)
            verify(selection, cfg)
            report_stage(
                "sampling",
                summary="Propagating selected walkers and evaluating all states",
            )
            analysis = propagate(plan, cfg.state_ids, out, selection["lineage"], job.id)
            report_stage(
                "analysis",
                summary="Updating one repeat and retaining the other cycle terms",
            )
            updated = cycle(
                selection["legs"],
                cfg.leg,
                cfg.repeat_id,
                analysis["pooled"]["delta_kcal_mol"],
            )
            analysis["updated_cycle"] = updated
            analysis["parent_binding_kcal_mol"] = selection["binding"]
            analysis["segment_change_kcal_mol"] = (
                analysis["pooled"]["delta_kcal_mol"]
                - analysis["parent"]["delta_kcal_mol"]
            )
            verify(selection, cfg)
            description = {
                "job_id": job.id,
                "parent": selection,
                "sampling": plan["info"],
                "analysis": analysis,
                "sha256": {file.name: file_sha256(file) for file in out.glob("*.nc")},
            }
            json.dumps(description, allow_nan=False)
            atomic_write_json(work / "lineage.json", description)
            report_stage(
                "publication",
                summary="Verifying closed extension reporters and lineage",
            )
            if not publish_closed_tree(out, destination).complete:
                raise OSError("Incomplete closed reporter publication")
            for name, digest in description["sha256"].items():
                if file_sha256(destination / name) != digest:
                    raise OSError(f"Reporter checksum mismatch: {name}")
            copy_verified(work / "lineage.json", destination / "lineage.json")
            result = Result(
                job.id,
                self.tool_name,
                JobStatus.COMPLETED,
                metrics={
                    "binding_kcal_mol": updated["binding_kcal_mol"],
                    "extended_leg_kcal_mol": analysis["pooled"]["delta_kcal_mol"],
                    "parent_binding_kcal_mol": selection["binding"],
                },
                paths={
                    "lineage": destination / "lineage.json",
                    "reporter": destination / "extension.nc",
                    "checkpoint": destination / "full.nc",
                },
            )
            result.save(root / "results/result_record.json")
            if context.allocated_runtime:
                context.request_scratch_cleanup()
            return result
        except Exception as exc:
            logger.exception("ABFE window extension failed")
            if context.allocated_runtime:
                context.retain_scratch(str(exc))
                atomic_write_json(
                    work / "recovery.json",
                    {
                        "job_id": job.id,
                        "destination": str(destination),
                        "error": str(exc),
                    },
                )
            raise
