from __future__ import annotations

import sys
import types
from pathlib import Path
from types import SimpleNamespace

from caddforge.core import runtime_context as runtime_context_module
from caddforge.core.job import Job, JobStatus

from cadd_fep.openfe_abfe.workflow import OpenfeAbfeConfig, OpenfeAbfeWorkflow
import cadd_fep.openfe_abfe.workflow as workflow_module


class _DummyUnit:
    def __init__(self, name: str = "nanometer") -> None:
        self.name = name

    def __rmul__(self, other: float) -> tuple[float, str]:
        return (other, self.name)


class _DummySmallMoleculeComponent:
    def __init__(self, name: str = "ligand") -> None:
        self.name = name

    @classmethod
    def from_rdkit(cls, _mol: object) -> "_DummySmallMoleculeComponent":
        return cls()


class _DummyProteinComponent:
    @staticmethod
    def from_pdb_file(_path: str) -> object:
        return object()


class _DummyChemicalSystem:
    def __init__(self, _components: dict[str, object], name: str | None = None) -> None:
        self.name = name


class _DummyTransformation:
    def __init__(
        self,
        *,
        stateA: object,
        stateB: object,
        mapping: object,
        protocol: object,
        name: str,
    ) -> None:
        self.name = name

    def to_json(self, path: Path) -> None:
        Path(path).write_text("{}", encoding="utf-8")


class _DummyOpenFFPartialChargeSettings:
    def __init__(self, partial_charge_method: str, off_toolkit_backend: str) -> None:
        self.partial_charge_method = partial_charge_method
        self.off_toolkit_backend = off_toolkit_backend


class _DummyAbsoluteBindingProtocol:
    def __init__(self, settings: object) -> None:
        self.settings = settings

    @staticmethod
    def default_settings() -> SimpleNamespace:
        return SimpleNamespace(
            restraint_settings=SimpleNamespace(
                host_min_distance=None,
                host_max_distance=None,
            ),
            forcefield_settings=SimpleNamespace(
                forcefields=[
                    "amber/ff14SB.xml",
                    "amber/tip3p_standard.xml",
                    "amber/tip3p_HFE_multivalent.xml",
                    "amber/phosaa10.xml",
                ]
            ),
            protocol_repeats=3,
            complex_lambda_settings=SimpleNamespace(
                lambda_elec=[0.0, 1.0], lambda_vdw=[0.0, 1.0], lambda_restraints=[0.0, 1.0],
            ),
            solvent_lambda_settings=SimpleNamespace(
                lambda_elec=[0.0, 1.0], lambda_vdw=[0.0, 1.0], lambda_restraints=[0.0, 0.0],
            ),
            complex_equil_simulation_settings=SimpleNamespace(
                equilibration_length=None, production_length=None, equilibration_length_nvt=None,
            ),
            solvent_equil_simulation_settings=SimpleNamespace(
                equilibration_length=None, production_length=None, equilibration_length_nvt=None,
            ),
            complex_simulation_settings=SimpleNamespace(
                equilibration_length=None, production_length=None,
                n_replicas=30, real_time_analysis_interval=None,
            ),
            solvent_simulation_settings=SimpleNamespace(
                equilibration_length=None, production_length=None,
                n_replicas=14, real_time_analysis_interval=None,
            ),
            engine_settings=SimpleNamespace(compute_platform="CPU"),
        )


def _install_openfe_stubs(monkeypatch) -> None:
    openfe_module = types.ModuleType("openfe")
    openfe_module.SmallMoleculeComponent = _DummySmallMoleculeComponent
    openfe_module.SolventComponent = type("SolventComponent", (), {})
    openfe_module.ProteinComponent = _DummyProteinComponent
    openfe_module.ChemicalSystem = _DummyChemicalSystem
    openfe_module.Transformation = _DummyTransformation

    protocols_module = types.ModuleType("openfe.protocols")
    openmm_utils_module = types.ModuleType("openfe.protocols.openmm_utils")
    omm_settings_module = types.ModuleType("openfe.protocols.openmm_utils.omm_settings")
    omm_settings_module.OpenFFPartialChargeSettings = _DummyOpenFFPartialChargeSettings
    charge_generation_module = types.ModuleType(
        "openfe.protocols.openmm_utils.charge_generation"
    )
    charge_generation_module.bulk_assign_partial_charges = lambda molecules, **_: molecules
    openmm_afe_module = types.ModuleType("openfe.protocols.openmm_afe")
    openmm_afe_module.AbsoluteBindingProtocol = _DummyAbsoluteBindingProtocol

    openff_module = types.ModuleType("openff")
    openff_units_module = types.ModuleType("openff.units")
    openff_units_module.unit = SimpleNamespace(
        nanometer=_DummyUnit(), nanosecond=_DummyUnit("nanosecond"),
        picosecond=_DummyUnit("picosecond"),
    )

    for name, module in {
        "openfe": openfe_module,
        "openfe.protocols": protocols_module,
        "openfe.protocols.openmm_utils": openmm_utils_module,
        "openfe.protocols.openmm_utils.omm_settings": omm_settings_module,
        "openfe.protocols.openmm_utils.charge_generation": charge_generation_module,
        "openfe.protocols.openmm_afe": openmm_afe_module,
        "openff": openff_module,
        "openff.units": openff_units_module,
    }.items():
        monkeypatch.setitem(sys.modules, name, module)


def test_quickrun_uses_dedicated_openfe_results_filename(tmp_path, monkeypatch) -> None:
    _install_openfe_stubs(monkeypatch)
    monkeypatch.setattr(workflow_module, "update_status", lambda *args, **kwargs: None)

    captured: dict[str, object] = {}

    def fake_run(cmd, cwd, stdout, stderr, text):
        captured["cmd"] = cmd
        captured["cwd"] = cwd
        captured["text"] = text
        assert stdout.writable()
        assert stderr.writable()
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(workflow_module.subprocess, "run", fake_run)
    monkeypatch.setattr(
        OpenfeAbfeWorkflow, "_validate_protein_pdb", lambda self, path, forcefields: None
    )
    monkeypatch.setattr(OpenfeAbfeWorkflow, "_load_ligands", lambda self: [object()])
    monkeypatch.setattr(OpenfeAbfeWorkflow, "_ensure_neutral", lambda self, mol: None)

    ligand_sdf = tmp_path / "ligand.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("dummy ligand", encoding="utf-8")
    protein_pdb.write_text("dummy protein", encoding="utf-8")

    run_dir = tmp_path / "run"
    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        run_directory=run_dir,
    )
    workflow = OpenfeAbfeWorkflow(config)
    job = Job(
        id="job-123",
        tool_name=workflow.tool_name,
        backend="local",
        run_directory=run_dir,
    )

    result = workflow.run(job)

    expected_output = (run_dir / "results" / "openfe_results.json").resolve()
    command = captured["cmd"]
    assert isinstance(command, list)
    assert command[0:2] == ["openfe", "quickrun"]
    output_index = command.index("-o") + 1
    assert Path(command[output_index]) == expected_output
    assert Path(captured["cwd"]) == run_dir.resolve()
    assert result.status == JobStatus.COMPLETED
    assert result.paths["results_json"] == expected_output
    assert result.extra["quickrun_output"] == str(expected_output)


def test_resolve_work_run_dir_local_backend_uses_run_dir(tmp_path) -> None:
    ligand_sdf = tmp_path / "ligand.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("dummy ligand", encoding="utf-8")
    protein_pdb.write_text("dummy protein", encoding="utf-8")

    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        backend="local",
    )
    workflow = OpenfeAbfeWorkflow(config, backend_name="local")
    run_dir = tmp_path / "runs" / "job"

    assert workflow._resolve_work_run_dir(run_dir, "job-123") == run_dir


def test_resolve_work_run_dir_slurm_prefers_slurm_tmpdir(tmp_path, monkeypatch) -> None:
    ligand_sdf = tmp_path / "ligand.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("dummy ligand", encoding="utf-8")
    protein_pdb.write_text("dummy protein", encoding="utf-8")
    slurm_tmp = tmp_path / "slurm_tmp"
    slurm_tmp.mkdir(parents=True)

    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        backend="slurm",
    )
    workflow = OpenfeAbfeWorkflow(config, backend_name="slurm")
    monkeypatch.setenv("SLURM_JOB_ID", "123")
    monkeypatch.setenv("SLURM_TMPDIR", str(slurm_tmp))

    resolved = workflow._resolve_work_run_dir(tmp_path / "runs" / "job", "job-123")

    assert resolved.parent == slurm_tmp
    assert resolved.name.startswith("caddforge_openfe_abfe_")


def test_resolve_work_run_dir_slurm_infers_from_env_pack_python(tmp_path, monkeypatch) -> None:
    ligand_sdf = tmp_path / "ligand.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("dummy ligand", encoding="utf-8")
    protein_pdb.write_text("dummy protein", encoding="utf-8")

    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        backend="slurm",
    )
    workflow = OpenfeAbfeWorkflow(config, backend_name="slurm")
    monkeypatch.setenv("SLURM_JOB_ID", "123")
    monkeypatch.delenv("SLURM_TMPDIR", raising=False)
    monkeypatch.delenv("TMPDIR", raising=False)
    scratch_base = tmp_path / "scratch" / "slurm_x"
    fake_python = scratch_base / "caddforge_env" / "bin" / "python"
    fake_python.parent.mkdir(parents=True, exist_ok=True)
    fake_python.write_text("#!/bin/sh\n", encoding="utf-8")
    monkeypatch.setattr(runtime_context_module.sys, "executable", str(fake_python))

    resolved = workflow._resolve_work_run_dir(tmp_path / "runs" / "job", "job-123")

    assert str(resolved).startswith(str(scratch_base / "caddforge_openfe_abfe_"))


def test_run_slurm_mode_copies_back_results_and_cleans_scratch(tmp_path, monkeypatch) -> None:
    _install_openfe_stubs(monkeypatch)
    monkeypatch.setattr(workflow_module, "update_status", lambda *args, **kwargs: None)
    monkeypatch.setattr(
        OpenfeAbfeWorkflow, "_validate_protein_pdb", lambda self, path, forcefields: None
    )
    monkeypatch.setattr(OpenfeAbfeWorkflow, "_load_ligands", lambda self: [object()])
    monkeypatch.setattr(OpenfeAbfeWorkflow, "_ensure_neutral", lambda self, mol: None)

    captured: dict[str, object] = {}

    def fake_run(cmd, cwd, stdout, stderr, text):
        captured["cmd"] = cmd
        captured["cwd"] = cwd
        work_output = Path(cmd[cmd.index("-o") + 1])
        work_output.parent.mkdir(parents=True, exist_ok=True)
        work_output.write_text('{"ok": true}', encoding="utf-8")

        workdir = Path(cmd[cmd.index("-d") + 1])
        workdir.mkdir(parents=True, exist_ok=True)
        leg_dir = workdir / "shared_AbsoluteBindingComplexUnit-test_attempt_0"
        leg_dir.mkdir(parents=True, exist_ok=True)
        (leg_dir / "complex_real_time_analysis.yaml").write_text("status: ok\n", encoding="utf-8")
        (leg_dir / "forward_reverse_convergence.png").write_text("png", encoding="utf-8")
        stdout.write("openfe stdout\n")
        stderr.write("openfe stderr\n")
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(workflow_module.subprocess, "run", fake_run)

    ligand_sdf = tmp_path / "ligand.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("dummy ligand", encoding="utf-8")
    protein_pdb.write_text("dummy protein", encoding="utf-8")

    run_dir = tmp_path / "runs" / "job_slurm"
    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        run_directory=run_dir,
        backend="slurm",
    )
    workflow = OpenfeAbfeWorkflow(config, backend_name="slurm")
    scratch = tmp_path / "scratch_area"
    monkeypatch.setenv("SLURM_JOB_ID", "123")
    monkeypatch.setattr(workflow, "_resolve_work_run_dir", lambda _run_dir, _job_id: scratch)

    job = workflow.prepare_job()
    result = workflow.run(job)

    assert result.status == JobStatus.COMPLETED
    assert Path(captured["cwd"]) == scratch.resolve()
    assert result.paths["quickrun_workdir"] == (run_dir / "openfe_run").resolve()
    assert result.paths["results_json"] == (run_dir / "results" / "openfe_results.json").resolve()
    assert result.paths["transformation_json"] == (
        run_dir / config.transformation_dir_name / "ligand.json"
    ).resolve()
    assert (run_dir / "openfe_run" / "shared_AbsoluteBindingComplexUnit-test_attempt_0").exists()
    assert (run_dir / "results" / "openfe_results.json").exists()
    assert (run_dir / "results" / "openfe_stdout.log").read_text(encoding="utf-8") == "openfe stdout\n"
    assert (run_dir / "results" / "openfe_stderr.log").read_text(encoding="utf-8") == "openfe stderr\n"
    assert not scratch.exists()


def test_run_fails_on_protein_validation_before_loading_ligands(tmp_path, monkeypatch) -> None:
    _install_openfe_stubs(monkeypatch)
    monkeypatch.setattr(workflow_module, "update_status", lambda *args, **kwargs: None)

    calls: list[str] = []

    def fail_validation(self, path: Path, forcefields: list[str]) -> None:
        calls.append(f"validate:{path.name}")
        raise ValueError("bad protein")

    def fail_if_reached(self):
        calls.append("load_ligands")
        raise AssertionError("_load_ligands should not run after protein validation fails")

    def fail_quickrun(*args, **kwargs):
        raise AssertionError("quickrun should not start after protein validation fails")

    monkeypatch.setattr(OpenfeAbfeWorkflow, "_validate_protein_pdb", fail_validation)
    monkeypatch.setattr(OpenfeAbfeWorkflow, "_load_ligands", fail_if_reached)
    monkeypatch.setattr(workflow_module.subprocess, "run", fail_quickrun)

    ligand_sdf = tmp_path / "ligand.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("dummy ligand", encoding="utf-8")
    protein_pdb.write_text("dummy protein", encoding="utf-8")

    run_dir = tmp_path / "run"
    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        run_directory=run_dir,
    )
    workflow = OpenfeAbfeWorkflow(config)
    job = Job(
        id="job-123",
        tool_name=workflow.tool_name,
        backend="local",
        run_directory=run_dir,
    )

    try:
        workflow.run(job)
    except ValueError as exc:
        assert str(exc) == "bad protein"
    else:
        raise AssertionError("workflow.run should raise when protein validation fails")

    assert calls == ["validate:protein.pdb"]
    result_record = run_dir / "results" / "result_record.json"
    assert result_record.exists()
    assert '"status": "failed"' in result_record.read_text(encoding="utf-8").lower()


def test_run_uses_configured_forcefields_for_protein_validation(tmp_path, monkeypatch) -> None:
    _install_openfe_stubs(monkeypatch)
    monkeypatch.setattr(workflow_module, "update_status", lambda *args, **kwargs: None)
    monkeypatch.setattr(OpenfeAbfeWorkflow, "_load_ligands", lambda self: [object()])
    monkeypatch.setattr(OpenfeAbfeWorkflow, "_ensure_neutral", lambda self, mol: None)

    captured: dict[str, object] = {}

    def capture_validation(self, path: Path, forcefields: list[str]) -> None:
        captured["path"] = path
        captured["forcefields"] = forcefields

    def fake_run(cmd, cwd, stdout, stderr, text):
        return SimpleNamespace(returncode=0)

    monkeypatch.setattr(OpenfeAbfeWorkflow, "_validate_protein_pdb", capture_validation)
    monkeypatch.setattr(workflow_module.subprocess, "run", fake_run)

    ligand_sdf = tmp_path / "ligand.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("dummy ligand", encoding="utf-8")
    protein_pdb.write_text("dummy protein", encoding="utf-8")

    configured_forcefields = [
        "amber/ff19SB.xml",
        "amber/opc_standard.xml",
    ]
    run_dir = tmp_path / "run"
    config = OpenfeAbfeConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        run_directory=run_dir,
        settings_overrides={"forcefield_settings.forcefields": configured_forcefields},
    )
    workflow = OpenfeAbfeWorkflow(config)
    job = Job(
        id="job-123",
        tool_name=workflow.tool_name,
        backend="local",
        run_directory=run_dir,
    )

    result = workflow.run(job)

    assert result.status == JobStatus.COMPLETED
    assert captured["path"] == protein_pdb
    assert captured["forcefields"] == configured_forcefields
