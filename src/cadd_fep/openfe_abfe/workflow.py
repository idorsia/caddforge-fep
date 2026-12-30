"""Workflow for OpenFE absolute binding free energy calculations."""

from __future__ import annotations

import json
import logging
import os
import shutil
from collections.abc import Mapping
from copy import deepcopy
from datetime import datetime
from pathlib import Path
from typing import Any
from uuid import uuid4

from caddforge.config import BaseConfig
from ..host_settings import HOST_SCHEMA
from caddforge.core.execution import default_run_directory
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import record_job, update_status
from caddforge.core.reporting import (
    current_reporter,
    report_stage,
    reported_workflow,
)
from caddforge.core.result import Result
from caddforge.core.runtime_context import (
    RuntimeContext,
    context_from_job,
    invoke_with_optional_context,
)
from caddforge.core.workflow import Workflow
from pydantic import Field, field_validator, model_validator

from .defaults import (
    DEFAULT_PROTOCOL_REPEATS,
    coerce_setting_value,
    configure_protocol_settings,
    default_settings_overrides,
)

logger = logging.getLogger(__name__)


class OpenfeAbfeConfig(BaseConfig):
    """Validated configuration for OpenFE ABFE workflows."""

    ligand_sdf: Path = Field(
        ..., description="SDF file containing the ligand (neutral only)."
    )
    protein_pdb: Path = Field(..., description="PDB file for the protein receptor.")
    ligand_index: int = Field(
        0, ge=0, description="Index of the ligand in the SDF file to use."
    )
    fix_protein_pdb: bool = Field(
        False, description="If true, run pdbfixer to fill missing residues/atoms."
    )

    partial_charge_method: str = Field(
        "am1bcc", description="Partial charge method for OpenFF charge assignment."
    )
    off_toolkit_backend: str = Field(
        "ambertools", description="OpenFF toolkit backend for charge assignment."
    )
    charge_n_conformers: int = Field(
        1, ge=1, description="Number of conformers for charge generation."
    )
    charge_nagl_model: str | None = Field(
        None, description="Optional NAGL model name for charge generation."
    )
    charge_processors: int = Field(
        1, ge=1, description="Number of processors for charge assignment."
    )
    overwrite_charges: bool = Field(
        False, description="If true, overwrite existing charges on molecules."
    )
    require_neutral_ligand: bool = Field(
        True,
        description="If true, enforce neutral ligands (OpenFE ABFE limitation).",
    )

    host_min_distance_nm: float = Field(
        0.5, gt=0, description="Min distance for Boresch restraints (nm)."
    )
    host_max_distance_nm: float = Field(
        1.5, gt=0, description="Max distance for Boresch restraints (nm)."
    )
    protocol_repeats: int | None = Field(
        DEFAULT_PROTOCOL_REPEATS,
        ge=1,
        description="Number of independent protocol repeats; None keeps the OpenFE default.",
    )
    settings_overrides: dict[str, Any] = Field(
        json_schema_extra=HOST_SCHEMA,
        default_factory=default_settings_overrides,
        description=(
            "ABFE defaults merged with explicit dot-path overrides, "
            "e.g. complex_simulation_settings.production_length."
        ),
    )

    transformation_dir_name: str = Field(
        "abfe_json", description="Directory name to store OpenFE JSON transforms."
    )
    run_quickrun: bool = Field(
        True, description="If true, execute `openfe quickrun` after preparing JSON."
    )
    quickrun_workdir: Path | None = Field(
        None, description="Optional working directory for openfe quickrun."
    )
    quickrun_output: Path | None = Field(
        None, description="Optional output JSON path for openfe quickrun."
    )
    quickrun_extra_args: list[str] = Field(
        default_factory=list, description="Extra arguments passed to openfe quickrun."
    )

    @field_validator("settings_overrides", mode="before")
    @classmethod
    def _merge_settings_defaults(cls, value: Any) -> Any:
        """Keep unspecified ABFE defaults when a partial override mapping is supplied."""
        if isinstance(value, Mapping):
            defaults = default_settings_overrides()
            defaults.update(deepcopy(dict(value)))
            return defaults
        return value

    @model_validator(mode="after")
    def _validate_inputs(self) -> "OpenfeAbfeConfig":
        if not self.ligand_sdf.exists():
            raise ValueError(f"Ligand SDF file not found: {self.ligand_sdf}")
        if not self.protein_pdb.exists():
            raise ValueError(f"Protein PDB file not found: {self.protein_pdb}")
        if self.host_min_distance_nm >= self.host_max_distance_nm:
            raise ValueError(
                "host_min_distance_nm must be smaller than host_max_distance_nm."
            )
        return self

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        example = super().example_dict()
        example.update(
            {
                "ligand_sdf": "ligand_neutral.sdf",
                "protein_pdb": "protein.pdb",
                "ligand_index": 0,
                "fix_protein_pdb": False,
                "partial_charge_method": "am1bcc",
                "off_toolkit_backend": "ambertools",
                "host_min_distance_nm": 0.5,
                "host_max_distance_nm": 1.5,
                "run_quickrun": True,
                "quickrun_extra_args": [],
            }
        )
        return example


class OpenfeAbfeWorkflow(Workflow):
    """Workflow that prepares and runs OpenFE ABFE transformations."""

    tool_name = "openfe-abfe"
    section = "fep"

    def __init__(self, config: OpenfeAbfeConfig, **_compat):
        self.config = config

    def _default_run_directory(self, job_id: str) -> Path:
        if self.config.run_directory:
            return Path(self.config.run_directory)
        return default_run_directory(Path("runs"), job_id)

    def prepare_job(self) -> Job:
        job_id = uuid4().hex
        run_dir = self._default_run_directory(job_id)
        run_dir.mkdir(parents=True, exist_ok=True)

        job = Job(
            id=job_id,
            tool_name=self.tool_name,
            run_directory=run_dir,
            metadata={
                "section": self.section,
                "ligand_sdf": str(self.config.ligand_sdf),
                "protein_pdb": str(self.config.protein_pdb),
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

    def _fix_pdb(self, input_path: Path, output_path: Path) -> None:
        from openmm.app import PDBFile
        from pdbfixer import PDBFixer

        fixer = PDBFixer(filename=str(input_path))
        fixer.findMissingResidues()
        fixer.findMissingAtoms()
        fixer.addMissingAtoms()
        with output_path.open("w", encoding="utf-8") as handle:
            PDBFile.writeFile(fixer.topology, fixer.positions, handle)

    @staticmethod
    def _protein_validation_forcefields(config: OpenfeAbfeConfig) -> list[str]:
        configured = config.settings_overrides.get("forcefield_settings.forcefields")
        if configured is None:
            return ["amber14/protein.ff14SB.xml", "amber14/tip3p.xml"]
        if not isinstance(configured, (list, tuple)) or not all(
            isinstance(item, str) for item in configured
        ):
            raise ValueError(
                "settings_overrides['forcefield_settings.forcefields'] must be a list of strings."
            )
        if not configured:
            return ["amber14/protein.ff14SB.xml", "amber14/tip3p.xml"]
        return list(configured)

    @staticmethod
    def _validate_protein_pdb(protein_path: Path, forcefields: list[str]) -> None:
        from openmm.app import ForceField, PDBFile

        try:
            pdb = PDBFile(str(protein_path))
            forcefield = ForceField(*forcefields)
            forcefield.createSystem(pdb.topology)
        except Exception as exc:
            raise ValueError(
                f"Protein PDB validation failed for {protein_path}: {exc}"
            ) from exc

    @staticmethod
    def _formal_charge(mol) -> int:
        from rdkit.Chem import rdmolops

        return int(rdmolops.GetFormalCharge(mol))

    def _load_ligands(self):
        from rdkit import Chem

        supplier = Chem.SDMolSupplier(str(self.config.ligand_sdf), removeHs=False)
        ligands = []
        self._source_records = []
        for index, mol in enumerate(supplier, 1):
            if mol is not None:
                ligands.append(mol)
                self._source_records.append(index)
        if not ligands:
            raise ValueError(f"No ligands found in {self.config.ligand_sdf}")
        if self.config.ligand_index >= len(ligands):
            raise ValueError(
                f"ligand_index {self.config.ligand_index} out of range (found {len(ligands)} ligands)."
            )
        return ligands

    def _ensure_neutral(self, mol) -> None:
        if not self.config.require_neutral_ligand:
            return
        charge = self._formal_charge(mol)
        if charge != 0:
            raise ValueError(
                "OpenFE ABFE currently does not support charged ligands; "
                f"ligand formal charge is {charge}."
            )

    @staticmethod
    def _coerce_setting_value(value: Any, unit_module: Any) -> Any:
        return coerce_setting_value(value, unit_module)

    def _apply_settings_overrides(self, settings: Any, unit_module: Any) -> None:
        configure_protocol_settings(
            settings,
            unit_module,
            protocol_repeats=self.config.protocol_repeats,
            overrides=self.config.settings_overrides,
        )

    def _resolve_work_run_dir(
        self,
        run_dir: Path,
        job_id: str,
        context: RuntimeContext | None = None,
    ) -> Path:
        if context is None:
            context = context_from_job(
                Job(id=job_id, tool_name=self.tool_name, run_directory=run_dir)
            )
        if not context.allocated_runtime:
            return run_dir
        return context.scratch_subdir(f"caddforge_openfe_abfe_{job_id}")

    def _sync_work_dir_to_run_dir(self, *, work_run_dir: Path, run_dir: Path) -> None:
        if work_run_dir.resolve() == run_dir.resolve():
            return
        from caddforge.core.artifact_sync import publish_closed_tree

        if not publish_closed_tree(work_run_dir, run_dir).complete:
            raise OSError(
                f"ABFE output publication incomplete; retained {work_run_dir}"
            )

    @reported_workflow(__name__.split(".")[0])
    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        run_dir = (job.run_directory or self._default_run_directory(job.id)).resolve()
        context = context or context_from_job(job)
        run_dir.mkdir(parents=True, exist_ok=True)
        self._configure_logging(run_dir)
        report_stage("preparation", summary="Preparing and validating ABFE inputs")
        results_dir = run_dir / "results"
        results_dir.mkdir(parents=True, exist_ok=True)
        work_run_dir = invoke_with_optional_context(
            self._resolve_work_run_dir,
            run_dir,
            job.id,
            context=context,
        )
        work_run_dir.mkdir(parents=True, exist_ok=True)
        work_results_dir = work_run_dir / "results"
        work_results_dir.mkdir(parents=True, exist_ok=True)

        started_at = datetime.now().astimezone()
        job.started_at = started_at
        job.status = JobStatus.RUNNING
        update_status(
            job.id,
            JobStatus.RUNNING,
            started_at=started_at,
            registry_path=self.config.registry_path,
        )

        result_obj: Result | None = None
        error: Exception | None = None
        original_config = self.config

        try:
            report_stage("preparation", summary="Preparing and validating ABFE inputs")
            if work_run_dir != run_dir:
                logger.info("Using scratch work directory: %s", work_run_dir)
            import openfe
            from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
            from openfe.protocols.openmm_utils.charge_generation import (
                bulk_assign_partial_charges,
            )
            from openfe.protocols.openmm_utils.omm_settings import (
                OpenFFPartialChargeSettings,
            )
            from openff.units import unit
        except ModuleNotFoundError as exc:
            raise RuntimeError(
                "OpenFE dependencies are missing. Install openfe/openff/rdkit/pdbfixer."
            ) from exc

        try:
            from importlib.metadata import version

            if "host_review" in job.metadata:
                from caddforge.core.filesystem import file_sha256

                if job.metadata.get("host_input_sha256") != {
                    "receptor": [file_sha256(self.config.protein_pdb)],
                    "ligand": [file_sha256(self.config.ligand_sdf)],
                }:
                    raise ValueError("ABFE input changed after review")
            expected = job.metadata.get("settings_versions", {}).get(
                "settings_overrides"
            )
            if expected is not None and version("openfe") != expected:
                raise ValueError(
                    f"Reviewed OpenFE settings version {expected} differs from worker {version('openfe')}; use matching installations and review again"
                )
            settings = AbsoluteBindingProtocol.default_settings()
            settings.restraint_settings.host_min_distance = (
                self.config.host_min_distance_nm * unit.nanometer
            )  # type: ignore[attr-defined]
            settings.restraint_settings.host_max_distance = (
                self.config.host_max_distance_nm * unit.nanometer
            )  # type: ignore[attr-defined]
            self._apply_settings_overrides(settings, unit)
            validator = getattr(
                AbsoluteBindingProtocol, "_validate_lambda_schedule", None
            )
            if validator is not None:
                for leg in ("complex", "solvent"):
                    validator(
                        getattr(settings, leg + "_lambda_settings"),
                        getattr(settings, leg + "_simulation_settings"),
                    )
            canonical_settings = deepcopy(settings)
            if work_run_dir != run_dir:
                from caddforge.core.filesystem import copy_verified
                from caddforge.core.xml_dependencies import stage_xml_dependencies

                updates = {}
                for name in ("protein_pdb", "ligand_sdf"):
                    source = getattr(self.config, name)
                    target = work_run_dir / "inputs" / name / source.name
                    copy_verified(source, target)
                    updates[name] = target
                overrides = deepcopy(self.config.settings_overrides)
                key = "forcefield_settings.forcefields"
                names = getattr(settings.forcefield_settings, "forcefields", [])
                staged = stage_xml_dependencies(
                    names,
                    work_run_dir / "inputs/forcefields",
                    allow_external_include=lambda name: (
                        not Path(name).is_absolute()
                        and ("/" not in name or name.startswith(("amber", "charmm")))
                    ),
                )
                if staged != names:
                    settings.forcefield_settings.forcefields = staged
                    overrides[key] = staged
                self.config = self.config.model_copy(
                    update={**updates, "settings_overrides": overrides}
                )
            from caddforge.core.filesystem import atomic_write_json

            from .settings_gui import serial

            if hasattr(settings, "model_dump"):
                atomic_write_json(
                    work_results_dir / "effective-settings.json",
                    serial(settings.model_dump()),
                )
            validation_forcefields = self._protein_validation_forcefields(self.config)
            protein_path = self.config.protein_pdb
            if self.config.fix_protein_pdb:
                protein_path = work_run_dir / "protein_fixed.pdb"
                self._fix_pdb(self.config.protein_pdb, protein_path)
            logger.info(
                "Validating protein PDB with OpenMM: %s using force fields %s",
                protein_path,
                validation_forcefields,
            )
            self._validate_protein_pdb(protein_path, validation_forcefields)

            ligand_mols = self._load_ligands()
            ligand_mol = ligand_mols[self.config.ligand_index]
            if hasattr(self, "_source_records"):
                source_record = self._source_records[self.config.ligand_index]
            self._ensure_neutral(ligand_mol)

            ligands = [openfe.SmallMoleculeComponent.from_rdkit(ligand_mol)]

            charge_settings = OpenFFPartialChargeSettings(
                partial_charge_method=self.config.partial_charge_method,
                off_toolkit_backend=self.config.off_toolkit_backend,
            )
            report_stage("charges", summary="Assigning ligand partial charges")
            ligands = bulk_assign_partial_charges(
                molecules=ligands,
                overwrite=self.config.overwrite_charges,
                method=charge_settings.partial_charge_method,
                toolkit_backend=charge_settings.off_toolkit_backend,
                generate_n_conformers=self.config.charge_n_conformers,
                nagl_model=self.config.charge_nagl_model,
                processors=self.config.charge_processors,
            )

            solvent = openfe.SolventComponent()
            protein = openfe.ProteinComponent.from_pdb_file(str(protein_path))  # type: ignore
            system_a = openfe.ChemicalSystem(
                {"ligand": ligands[0], "protein": protein, "solvent": solvent},
                name=ligands[0].name or "ligand",
            )
            system_b = openfe.ChemicalSystem({"protein": protein, "solvent": solvent})

            report_stage(
                "protocol-preparation", summary="Preparing OpenFE protocol settings"
            )

            logger.info("Protocol repeats: %s", settings.protocol_repeats)
            logger.info(
                "Lambda windows (electrostatics): %s",
                len(settings.complex_lambda_settings.lambda_elec),
            )
            logger.info(
                "Production length: %s",
                settings.complex_simulation_settings.production_length,
            )
            logger.info(
                "Compute platform: %s", settings.engine_settings.compute_platform
            )

            protocol = AbsoluteBindingProtocol(settings=canonical_settings)
            transformation = openfe.Transformation(
                stateA=system_a,
                stateB=system_b,
                mapping=None,
                protocol=protocol,
                name=system_a.name,
            )

            public_transformation_dir = run_dir / self.config.transformation_dir_name
            work_transformation_dir = public_transformation_dir
            if work_run_dir != run_dir:
                work_transformation_dir = (
                    work_run_dir / self.config.transformation_dir_name
                )
            work_transformation_dir.mkdir(parents=True, exist_ok=True)
            work_transformation_path = (
                work_transformation_dir / f"{transformation.name}.json"
            )
            transformation.to_json(work_transformation_path)
            work_transformation_path = work_transformation_path.resolve()
            if not work_transformation_path.exists():
                raise RuntimeError(
                    f"Transformation JSON not found at {work_transformation_path}"
                )
            transformation_path = (
                public_transformation_dir / f"{transformation.name}.json"
            ).resolve()

            if (
                settings.forcefield_settings.forcefields
                != canonical_settings.forcefield_settings.forcefields
            ):
                # Keep the reusable canonical transformation bound to retained inputs.
                # Only the worker's execution variant references local XML copies.
                runtime_transformation = openfe.Transformation(
                    stateA=system_a,
                    stateB=system_b,
                    mapping=None,
                    protocol=AbsoluteBindingProtocol(settings=settings),
                    name=system_a.name,
                )
                work_transformation_path = (
                    work_transformation_dir / f"{transformation.name}.runtime.json"
                )
                runtime_transformation.to_json(work_transformation_path)

            quickrun_returncode = None
            quickrun_stdout = None
            quickrun_stderr = None
            results_json_path = None
            quickrun_workdir = None

            if self.config.run_quickrun:
                report_stage(
                    "quickrun",
                    summary="Running OpenFE; validated engine counters are unavailable",
                )
                public_quickrun_workdir = (
                    self.config.quickrun_workdir or (run_dir / "openfe_run")
                ).resolve()
                quickrun_workdir = public_quickrun_workdir
                work_quickrun_workdir = public_quickrun_workdir
                if work_run_dir != run_dir and self.config.quickrun_workdir is None:
                    work_quickrun_workdir = (work_run_dir / "openfe_run").resolve()
                work_quickrun_workdir.mkdir(parents=True, exist_ok=True)

                public_results_json_path = (
                    self.config.quickrun_output or (results_dir / "openfe_results.json")
                ).resolve()
                results_json_path = public_results_json_path
                work_results_json_path = public_results_json_path
                if work_run_dir != run_dir and self.config.quickrun_output is None:
                    work_results_json_path = (
                        work_results_dir / "openfe_results.json"
                    ).resolve()

                cmd = [
                    "openfe",
                    "quickrun",
                    str(work_transformation_path),
                    "-o",
                    str(work_results_json_path),
                    "-d",
                    str(work_quickrun_workdir),
                ]
                cmd.extend(self.config.quickrun_extra_args)
                logger.info(f"Quickrun command: {' '.join(cmd)}")
                print(f"Quickrun command: {' '.join(cmd)}")
                quickrun_stdout = (results_dir / "openfe_stdout.log").resolve()
                quickrun_stderr = (results_dir / "openfe_stderr.log").resolve()
                work_quickrun_stdout = quickrun_stdout
                work_quickrun_stderr = quickrun_stderr
                if work_run_dir != run_dir:
                    work_quickrun_stdout = (
                        work_results_dir / "openfe_stdout.log"
                    ).resolve()
                    work_quickrun_stderr = (
                        work_results_dir / "openfe_stderr.log"
                    ).resolve()
                reporter = current_reporter()
                reporter.register_log(
                    quickrun_stdout, label="OpenFE output", source=work_quickrun_stdout
                )
                reporter.register_log(
                    quickrun_stderr,
                    label="OpenFE errors",
                    stream="stderr",
                    source=work_quickrun_stderr,
                )
                from caddforge.core.engine_progress import EngineProgressReader
                from caddforge.core.processes import run_streaming

                from .progress import (
                    INTERVAL_ENV,
                    INVOCATION_ENV,
                    PATH_ENV,
                    observed_command,
                )

                observed, reason = observed_command(cmd, cwd=work_run_dir)
                options = {}
                if reason is None:
                    invocation = uuid4().hex
                    telemetry = work_results_dir / f"openfe-engine-{invocation}.jsonl"
                    reader = EngineProgressReader(telemetry, invocation, reporter)
                    options = {
                        "on_poll": reader.poll,
                        "env": {
                            **os.environ,
                            PATH_ENV: str(telemetry.resolve()),
                            INVOCATION_ENV: invocation,
                            INTERVAL_ENV: str(
                                self.config.progress_update_interval_seconds
                            ),
                        },
                    }
                else:
                    logger.warning("OpenFE ETA unavailable: %s", reason)
                    report_stage(
                        "quickrun",
                        summary="Running unchanged OpenFE quickrun",
                        eta_unavailable_reason=reason,
                    )
                result = run_streaming(
                    observed,
                    cwd=work_run_dir,
                    stdout_path=work_quickrun_stdout,
                    stderr_path=work_quickrun_stderr,
                    **options,
                )
                quickrun_returncode = result.returncode

            report_stage(
                "publication", summary="Publishing ABFE results and engine logs"
            )
            status = (
                JobStatus.COMPLETED
                if not self.config.run_quickrun or quickrun_returncode == 0
                else JobStatus.FAILED
            )

            metrics: dict[str, float | int | str] = {
                "ligand_index": self.config.ligand_index,
                "protocol_repeats": settings.protocol_repeats,
                "run_quickrun": self.config.run_quickrun,
            }
            if quickrun_returncode is not None:
                metrics["quickrun_returncode"] = quickrun_returncode

            paths: dict[str, Path] = {"transformation_json": transformation_path}
            if results_json_path:
                paths["results_json"] = results_json_path
            if quickrun_workdir:
                paths["quickrun_workdir"] = quickrun_workdir
            if quickrun_stdout:
                paths["quickrun_stdout"] = quickrun_stdout
            if quickrun_stderr:
                paths["quickrun_stderr"] = quickrun_stderr

            result_payload = {
                "transformation_json": str(transformation_path),
                "quickrun": self.config.run_quickrun,
                "quickrun_returncode": quickrun_returncode,
                "quickrun_output": str(results_json_path)
                if results_json_path
                else None,
            }

            if quickrun_returncode == 0:
                import sys
                from ..abfe_extension.lineage import receipt

                try:
                    if observed[0] != sys.executable or reason is not None:
                        raise ValueError("External OpenFE runtime identity cannot be verified")
                    result_payload["extension_receipt"] = receipt(
                        job, work_results_json_path, work_quickrun_workdir,
                        public_quickrun_workdir, self.config.slurm_env_pack_path,
                        engine=settings.engine_settings, repeats=settings.protocol_repeats,
                    )
                except Exception as exc:
                    result_payload["extension_unavailable"] = str(exc)
                    logger.warning("No verified ABFE extension evidence: %s", exc)
            result_obj = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=status,
                metrics=metrics,
                paths=paths,
                extra=result_payload,
            )
        except Exception as exc:
            error = exc
            logger.exception("OpenFE ABFE workflow failed: %s", exc)
            result_obj = Result(
                job_id=job.id,
                tool_name=self.tool_name,
                status=JobStatus.FAILED,
                metrics={},
                paths={},
                extra={"error": str(exc)},
            )
        finally:
            if result_obj is not None:
                try:
                    from .diagnostics import publish_views

                    raw = locals().get("work_results_json_path")
                    index = publish_views(
                        work_run_dir,
                        result_obj,
                        raw_result=raw,
                        source_record=locals().get("source_record"),
                        input_pdb=locals().get("protein_path", self.config.protein_pdb),
                        repeats=int(
                            getattr(
                                locals().get("settings"),
                                "protocol_repeats",
                                self.config.protocol_repeats or 1,
                            )
                        ),
                        executed=self.config.run_quickrun,
                    )
                    result_obj.paths["abfe_diagnostics"]=results_dir/"abfe-views/diagnostics.csv"
                    result_obj.paths["abfe_overview"]=results_dir/"abfe-views/overview.json"
                    result_obj.paths["gui_analysis_manifest"] = (
                        run_dir / index.relative_to(work_run_dir)
                    )
                    if self.config.run_quickrun:
                        result_obj.paths["free_energy"] = results_dir/"abfe-views/free_energy.csv"
                    snapshot = work_results_dir / "effective-settings.json"
                    if snapshot.is_file():
                        result_obj.paths["effective_settings"] = (
                            results_dir / snapshot.name
                        )
                except Exception as diagnostic_error:
                    logger.warning(
                        "Optional ABFE diagnostic preview unavailable: %s",
                        diagnostic_error,
                        exc_info=True,
                    )
                    result_obj.extra["gui_diagnostics_error"] = str(diagnostic_error)
            self.config = original_config
            try:
                self._sync_work_dir_to_run_dir(
                    work_run_dir=work_run_dir, run_dir=run_dir
                )
                reporter = current_reporter()
                if reporter is not None and not reporter.flush():
                    raise OSError("ABFE live logs remain unsynchronized")
            except Exception as publication_error:
                context.retain_scratch(f"ABFE outputs or logs remain in {work_run_dir}")
                if error is not None:
                    raise error from publication_error
                raise
            else:
                if work_run_dir != run_dir and work_run_dir.exists():
                    shutil.rmtree(work_run_dir, ignore_errors=True)

        job.metadata.update(
            {
                "ligand_index": self.config.ligand_index,
                "run_quickrun": self.config.run_quickrun,
                "settings_overrides": self.config.settings_overrides or {},
            }
        )

        finished_at = datetime.now().astimezone()
        job.finished_at = finished_at
        job.status = result_obj.status if result_obj else JobStatus.FAILED
        job.save_metadata(run_dir / "metadata.json")
        update_status(
            job.id,
            job.status,
            finished_at=finished_at,
            registry_path=self.config.registry_path,
        )

        if result_obj is not None:
            result_obj.save(results_dir / "result_record.json")

        if error:
            raise error

        return result_obj
