"""Workflow for OpenFE absolute binding free energy calculations."""

from __future__ import annotations

import errno
import json
import logging
import shutil
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any
from uuid import uuid4

from pydantic import Field, model_validator

from caddforge.config import BaseConfig
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import record_job, update_status
from caddforge.core.result import Result
from caddforge.core.runtime_context import RuntimeContext, context_from_job, invoke_with_optional_context
from caddforge.core.workflow import Workflow

logger = logging.getLogger(__name__)


class OpenfeAbfeConfig(BaseConfig):
    """Validated configuration for OpenFE ABFE workflows."""

    ligand_sdf: Path = Field(..., description="SDF file containing the ligand (neutral only).")
    protein_pdb: Path = Field(..., description="PDB file for the protein receptor.")
    ligand_index: int = Field(0, ge=0, description="Index of the ligand in the SDF file to use.")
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
        None, ge=1, description="Override the number of protocol repeats (replicas)."
    )
    settings_overrides: dict[str, Any] = Field(
        default_factory=dict,
        description=(
            "Dot-path overrides applied to AbsoluteBindingProtocol settings, "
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

    @model_validator(mode="after")
    def _validate_inputs(self) -> "OpenfeAbfeConfig":
        if not self.ligand_sdf.exists():
            raise ValueError(f"Ligand SDF file not found: {self.ligand_sdf}")
        if not self.protein_pdb.exists():
            raise ValueError(f"Protein PDB file not found: {self.protein_pdb}")
        if self.host_min_distance_nm >= self.host_max_distance_nm:
            raise ValueError("host_min_distance_nm must be smaller than host_max_distance_nm.")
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
                "protocol_repeats": 3,
                "settings_overrides": {
                    "protocol_repeats": 1,
                    "complex_simulation_settings.production_length": "5 nanosecond",
                    "engine_settings.compute_platform": "CUDA",
                },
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
        date_folder = datetime.now().astimezone().date().isoformat()
        return Path("runs") / date_folder / job_id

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
        log_path = run_dir / "stdout.log"
        handler = logging.FileHandler(log_path, mode="w", encoding="utf-8")
        formatter = logging.Formatter("%(asctime)s - %(levelname)s - %(message)s")
        handler.setFormatter(formatter)

        tool_logger = logging.getLogger("cadd_fep.openfe_abfe")
        tool_logger.setLevel(logging.INFO)
        tool_logger.handlers.clear()
        tool_logger.addHandler(handler)
        tool_logger.propagate = False

    def _fix_pdb(self, input_path: Path, output_path: Path) -> None:
        from pdbfixer import PDBFixer
        from openmm.app import PDBFile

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
        ligands = [mol for mol in supplier if mol is not None]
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
    def _coerce_setting_value(value, unit_module):
        if isinstance(value, str):
            parts = value.split()
            if len(parts) == 2:
                number, unit_name = parts
                try:
                    unit_obj = getattr(unit_module, unit_name)
                except AttributeError:
                    return value
                try:
                    return float(number) * unit_obj
                except ValueError:
                    return value
        return value

    def _apply_settings_overrides(self, settings, unit_module) -> None:
        if not self.config.settings_overrides:
            return
        for path, value in self.config.settings_overrides.items():
            segments = path.split(".")
            target = settings
            for segment in segments[:-1]:
                if not hasattr(target, segment):
                    raise ValueError(f"Unknown settings path segment '{segment}' in '{path}'.")
                target = getattr(target, segment)
            final_attr = segments[-1]
            if not hasattr(target, final_attr):
                raise ValueError(f"Unknown settings attribute '{final_attr}' in '{path}'.")
            coerced = self._coerce_setting_value(value, unit_module)
            setattr(target, final_attr, coerced)

    def _resolve_work_run_dir(
        self,
        run_dir: Path,
        job_id: str,
        context: RuntimeContext | None = None,
    ) -> Path:
        if context is None:
            context = context_from_job(Job(id=job_id, tool_name=self.tool_name, run_directory=run_dir))
        if not context.allocated_runtime:
            return run_dir
        return context.scratch_subdir(f"caddforge_openfe_abfe_{job_id}")

    def _sync_work_dir_to_run_dir(self, *, work_run_dir: Path, run_dir: Path) -> None:
        if work_run_dir.resolve() == run_dir.resolve():
            return
        self._sync_tree_without_metadata(work_run_dir, run_dir)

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

    def _sync_file_with_retries(self, source: Path, target: Path) -> None:
        if not source.exists() or not source.is_file():
            return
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

    def _copytree_with_metadata_fallback(self, source_dir: Path, target_dir: Path) -> None:
        try:
            shutil.copytree(source_dir, target_dir)
            return
        except shutil.Error as exc:
            if not self._is_permission_copy_error(exc):
                raise
            logger.warning(
                "Metadata-preserving copy failed for %s -> %s; retrying without metadata copy.",
                source_dir,
                target_dir,
            )
        except OSError as exc:
            if exc.errno != errno.EPERM:
                raise
            logger.warning(
                "Metadata-preserving copy failed for %s -> %s (EPERM); retrying without metadata copy.",
                source_dir,
                target_dir,
            )

        if target_dir.exists():
            shutil.rmtree(target_dir, ignore_errors=True)
        self._copytree_without_metadata(source_dir, target_dir)

    @staticmethod
    def _is_permission_copy_error(exc: shutil.Error) -> bool:
        for err in exc.args[0]:
            if len(err) >= 3 and "Operation not permitted" in str(err[2]):
                return True
        return False

    @staticmethod
    def _copytree_without_metadata(source_dir: Path, target_dir: Path) -> None:
        target_dir.mkdir(parents=True, exist_ok=False)
        for path in source_dir.rglob("*"):
            rel = path.relative_to(source_dir)
            target = target_dir / rel
            if path.is_dir():
                target.mkdir(parents=True, exist_ok=True)
                continue
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(path, target)

    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        run_dir = (job.run_directory or self._default_run_directory(job.id)).resolve()
        context = context or context_from_job(job)
        run_dir.mkdir(parents=True, exist_ok=True)
        self._configure_logging(run_dir)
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

        try:
            if work_run_dir != run_dir:
                logger.info("Using scratch work directory: %s", work_run_dir)
            import openfe
            from openfe.protocols.openmm_utils.omm_settings import OpenFFPartialChargeSettings
            from openfe.protocols.openmm_utils.charge_generation import (
                bulk_assign_partial_charges,
            )
            from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
            from openff.units import unit
        except ModuleNotFoundError as exc:
            raise RuntimeError(
                "OpenFE dependencies are missing. Install openfe/openff/rdkit/pdbfixer."
            ) from exc

        try:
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
            self._ensure_neutral(ligand_mol)

            ligands = [openfe.SmallMoleculeComponent.from_rdkit(ligand_mol)]

            charge_settings = OpenFFPartialChargeSettings(
                partial_charge_method=self.config.partial_charge_method,
                off_toolkit_backend=self.config.off_toolkit_backend,
            )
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

            settings = AbsoluteBindingProtocol.default_settings()
            settings.restraint_settings.host_min_distance = self.config.host_min_distance_nm * unit.nanometer  # type: ignore[attr-defined]
            settings.restraint_settings.host_max_distance = self.config.host_max_distance_nm * unit.nanometer  # type: ignore[attr-defined]
            if self.config.protocol_repeats is not None:
                settings.protocol_repeats = self.config.protocol_repeats  # type: ignore[attr-defined]
            self._apply_settings_overrides(settings, unit)

            logger.info("Protocol repeats: %s", settings.protocol_repeats)
            logger.info(
                "Lambda windows (electrostatics): %s",
                len(settings.complex_lambda_settings.lambda_elec),
            )
            logger.info(
                "Production length: %s",
                settings.complex_simulation_settings.production_length,
            )
            logger.info("Compute platform: %s", settings.engine_settings.compute_platform)

            protocol = AbsoluteBindingProtocol(settings=settings)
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
                work_transformation_dir = work_run_dir / self.config.transformation_dir_name
            work_transformation_dir.mkdir(parents=True, exist_ok=True)
            work_transformation_path = work_transformation_dir / f"{transformation.name}.json"
            transformation.to_json(work_transformation_path)
            work_transformation_path = work_transformation_path.resolve()
            if not work_transformation_path.exists():
                raise RuntimeError(f"Transformation JSON not found at {work_transformation_path}")
            transformation_path = (public_transformation_dir / f"{transformation.name}.json").resolve()

            quickrun_returncode = None
            quickrun_stdout = None
            quickrun_stderr = None
            results_json_path = None
            quickrun_workdir = None

            if self.config.run_quickrun:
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
                    work_results_json_path = (work_results_dir / "openfe_results.json").resolve()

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
                    work_quickrun_stdout = (work_results_dir / "openfe_stdout.log").resolve()
                    work_quickrun_stderr = (work_results_dir / "openfe_stderr.log").resolve()
                with work_quickrun_stdout.open("w", encoding="utf-8") as out, work_quickrun_stderr.open(
                    "w", encoding="utf-8"
                ) as err:
                    result = subprocess.run(
                        cmd,
                        cwd=work_run_dir,
                        stdout=out,
                        stderr=err,
                        text=True,
                    )
                quickrun_returncode = result.returncode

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
                "quickrun_output": str(results_json_path) if results_json_path else None,
            }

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
            try:
                self._sync_work_dir_to_run_dir(work_run_dir=work_run_dir, run_dir=run_dir)
            finally:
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
