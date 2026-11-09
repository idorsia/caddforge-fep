"""Qualified engine observation preserves original execution and result semantics."""

import json
import os
import subprocess
import sys
from contextlib import nullcontext
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
from cadd_fep.openfe_abfe import progress
from caddforge.core.engine_progress import EngineTelemetry


def events(path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def test_qualification_and_interpreter_fallback_do_not_replace_external_engine(
    tmp_path, monkeypatch
):
    monkeypatch.setattr(progress, "version", lambda name: "arbitrary-version")
    assert progress.compatibility_reason(signatures=False) is None
    monkeypatch.setattr(progress, "version", lambda name: "unsupported")
    assert progress.compatibility_reason(signatures=False) is None
    command = ["openfe", "quickrun", "input.json", "--extra", "literal"]
    executable = tmp_path / "openfe"
    executable.write_text("#!/different/environment/python\n")
    monkeypatch.setattr(
        progress.shutil, "which", lambda name, **kwargs: str(executable)
    )
    assert progress.observed_command(command)[0] is command
    executable.write_text(f"#!{sys.executable}\n")
    monkeypatch.setattr(progress, "version", lambda name: "arbitrary-version")
    monkeypatch.setattr(progress, "compatibility_reason", lambda: None)
    monkeypatch.setattr(progress, "_launcher_available", lambda cwd, executable: True)
    observed, reason = progress.observed_command(command)
    assert reason is None
    assert observed[:2] == [sys.executable, "-c"]
    assert "cadd_fep.openfe_abfe.observed_quickrun" in observed[2]
    assert "sys.path[0]=" in observed[2]
    assert observed[3:] == command[1:]


@pytest.mark.parametrize("env_launcher", ["/usr/bin/env", "/bin/env"])
@pytest.mark.parametrize(
    "program", ["python", f"python{sys.version_info.major}.{sys.version_info.minor}"]
)
def test_packed_env_shebang_resolves_the_same_python(
    tmp_path, monkeypatch, env_launcher, program
):
    base_python = str(Path(sys._base_executable).resolve())
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / program).symlink_to(base_python)
    executable = bindir / "openfe"
    executable.write_text(
        f"#!{env_launcher} {program}\nimport sys; print(sys.executable)\n"
    )
    executable.chmod(0o755)
    monkeypatch.setenv("PATH", str(bindir))
    monkeypatch.setattr(progress, "compatibility_reason", lambda: None)
    monkeypatch.setattr(progress, "_launcher_available", lambda cwd, executable: True)
    # Exercise PATH/shebang resolution independently of the pytest venv.
    monkeypatch.setattr(progress, "sys", SimpleNamespace(executable=base_python))
    command = ["openfe", "quickrun", "input.json", "--extra", "literal"]
    observed, reason = progress.observed_command(command, cwd=tmp_path)
    assert reason is None
    assert observed[:2] == [base_python, "-c"]
    assert observed[3:] == command[1:]
    original = subprocess.run(
        [str(executable)], cwd=tmp_path, check=True, capture_output=True, text=True
    )
    assert Path(original.stdout.strip()).resolve() == Path(sys._base_executable).resolve()


@pytest.mark.parametrize(
    "env_program", ["python-eta-test", "./engines/python-eta-test"]
)
def test_env_shebang_uses_the_child_working_directory_for_relative_path(
    tmp_path, monkeypatch, env_program
):
    base_python = str(Path(sys._base_executable).resolve())
    caller, worker, launcher = [
        tmp_path / name for name in ("caller", "worker", "launcher")
    ]
    for directory in (caller, worker, launcher):
        directory.mkdir()
        (directory / "engines").mkdir()
    (worker / "engines/python-eta-test").symlink_to(base_python)
    (caller / "engines/python-eta-test").write_text("different interpreter")
    script = launcher / "openfe"
    script.write_text(
        f"#!/usr/bin/env {env_program}\nimport sys; print(sys.executable)\n"
    )
    script.chmod(0o755)
    monkeypatch.chdir(caller)
    monkeypatch.setenv("PATH", str(launcher) + os.pathsep + "engines")
    monkeypatch.setattr(progress, "compatibility_reason", lambda: None)
    monkeypatch.setattr(progress, "_launcher_available", lambda cwd, executable: True)
    monkeypatch.setattr(progress, "sys", SimpleNamespace(executable=base_python))
    assert progress.observed_command(["openfe", "quickrun"], cwd=worker)[1] is None
    result = subprocess.run(
        [str(script)], cwd=worker, check=True, capture_output=True, text=True
    )
    assert (worker / result.stdout.strip()).resolve() == Path(sys._base_executable).resolve()


@pytest.mark.parametrize(
    "launcher",
    [
        "#!/usr/bin/env python-different",
        "#!/usr/bin/env python-missing",
        "#!/usr/bin/env -S python -u",
        "#!/usr/bin/env PYTHONPATH=other python",
        f"#!{sys.executable} -I",
        "#!/bin/sh",
    ],
)
def test_unqualified_env_launchers_keep_the_original_command(
    tmp_path, monkeypatch, launcher
):
    script = tmp_path / "openfe"
    script.write_text(launcher + "\n")
    script.chmod(0o755)
    other = tmp_path / "python-different"
    other.write_text("other interpreter")
    other.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    command = ["openfe", "quickrun", "input.json"]
    observed, reason = progress.observed_command(command, cwd=tmp_path)
    assert observed is command
    assert reason is not None


def test_actual_sampler_dynamics_are_identical_with_observer_and_analysis_disabled(
    tmp_path,
):
    """Exercise real GUFE unit execution and real OpenMMtools iterations on Reference."""
    mm = pytest.importorskip("openmm")
    pytest.importorskip("openfe")
    from gufe import Context, ProtocolUnit
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
    from openmm import unit
    from openmmtools import cache, mcmc, states
    from openmmtools.multistate import MultiStateReporter, MultiStateSampler

    protocol = AbsoluteBindingProtocol(
        settings=AbsoluteBindingProtocol.default_settings()
    )
    results = []
    calls = []

    class TestSolventSimUnit(ProtocolUnit):
        simtype = "solvent"

        def _execute(self, ctx, **inputs):
            system = mm.System()
            system.addParticle(12)
            force = mm.CustomExternalForce("100*(x*x+y*y+z*z)")
            force.addParticle(0, [])
            system.addForce(force)
            # ThermodynamicState otherwise adds an unseeded Andersen thermostat.
            # Disable collisions in this deterministic Verlet parity fixture.
            system.addForce(
                mm.AndersenThermostat(300 * unit.kelvin, 0 / unit.picosecond)
            )
            state = states.ThermodynamicState(system, 300 * unit.kelvin)
            sample = states.SamplerState(
                positions=np.array([[0.1, 0.2, 0.3]]) * unit.nanometer,
                velocities=np.array([[0.03, 0.02, 0.01]])
                * unit.nanometer
                / unit.picosecond,
            )
            move = mcmc.IntegratorMove(
                mm.VerletIntegrator(0.001 * unit.picosecond), n_steps=5
            )
            sampler = MultiStateSampler(mcmc_moves=move, online_analysis_interval=None)
            reference = mm.Platform.getPlatformByName("Reference")
            sampler.energy_context_cache = cache.ContextCache(platform=reference)
            sampler.sampler_context_cache = cache.ContextCache(platform=reference)
            reporter = MultiStateReporter(ctx.shared / "data.nc", checkpoint_interval=1)
            try:
                sampler.create([state], [sample], storage=reporter)
                sampler.equilibrate(1)
                calls.append(("equilibrate", 1))
                sampler.extend(3)
                calls.append(("extend", 3))
                xyz = sampler.sampler_states[0].positions.value_in_unit(unit.nanometer)
                results.append((xyz.copy(), sampler.iteration))
            finally:
                reporter.close()
                sampler.energy_context_cache.empty()
                sampler.sampler_context_cache.empty()
            return {"iterations": sampler.iteration}

    original_execute = ProtocolUnit.execute
    original_timing = MultiStateSampler._update_timing
    path = tmp_path / "telemetry"
    for observed in (False, True):
        directory = tmp_path / str(observed)
        directory.mkdir()
        worker = TestSolventSimUnit(
            name="solvent fixture", protocol=protocol, repeat_id=1
        )
        writer = EngineTelemetry(path, "invocation", interval_seconds=0)
        with progress.observe_openfe(writer) if observed else nullcontext():
            result = worker.execute(
                context=Context(shared=directory, scratch=directory), raise_error=True
            )
        assert result.ok() and result.outputs["iterations"] == 3
    assert ProtocolUnit.execute is original_execute
    assert MultiStateSampler._update_timing is original_timing
    assert np.array_equal(results[0][0], results[1][0])
    assert results[0][1] == results[1][1] == 3
    assert calls == [("equilibrate", 1), ("extend", 3)] * 2
    samples = [e for e in events(path) if e["kind"] == "sample"]
    assert [e["current"] for e in samples if e.get("status") != "completed"] == [
        2,
        3,
    ]
    assert samples[-1]["status"] == "completed"
    assert all(
        e["total"] == 3 and e["initial"] == 0 and e["elapsed_seconds"] > 0
        for e in samples
    )
    assert all("Solvent" in e["stage"] for e in samples)
    assert not list(tmp_path.rglob("*real_time_analysis.yaml"))


def test_unit_failure_retries_and_observer_failure_preserve_original_exceptions(
    tmp_path, monkeypatch
):
    pytest.importorskip("openfe")
    from gufe import Context, ProtocolUnit
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
    from openmmtools.multistate import MultiStateSampler

    protocol = AbsoluteBindingProtocol(
        settings=AbsoluteBindingProtocol.default_settings()
    )
    invocations = []

    class TestComplexSimUnit(ProtocolUnit):
        simtype = "complex"

        def _execute(self, ctx, **kwargs):
            invocations.append(1)
            raise ValueError("original scientific error")

    worker = TestComplexSimUnit(name="failure", protocol=protocol, repeat_id=1)
    writer = EngineTelemetry(tmp_path / "events", "invocation", 0)
    original = MultiStateSampler._update_timing
    with (
        pytest.raises(ValueError, match="original scientific error"),
        progress.observe_openfe(writer),
    ):
        worker.execute(
            context=Context(shared=tmp_path, scratch=tmp_path), raise_error=True
        )
    assert MultiStateSampler._update_timing is original
    with progress.observe_openfe(writer):
        first = worker.execute(context=Context(shared=tmp_path, scratch=tmp_path))
        second = worker.execute(context=Context(shared=tmp_path, scratch=tmp_path))
        assert not first.ok() and not second.ok()
    stages = [e for e in events(tmp_path / "events") if e["kind"] == "stage"]
    assert any("attempt-2" in e["stage_id"] for e in stages)

    def broken(*args):
        raise RuntimeError("observer broke")

    monkeypatch.setattr(progress.OpenFEObserver, "enter", broken)
    with (
        progress.observe_openfe(writer),
        pytest.raises(ValueError, match="original scientific error"),
    ):
        worker.execute(
            context=Context(shared=tmp_path, scratch=tmp_path), raise_error=True
        )
    assert len(invocations) == 4
    assert writer.disabled


def test_launcher_delegates_cli_once_even_when_observer_installation_fails(
    tmp_path, monkeypatch
):
    pytest.importorskip("openfe")
    from cadd_fep.openfe_abfe import observed_quickrun
    from openfecli import cli

    calls = []
    monkeypatch.setenv(progress.PATH_ENV, str(tmp_path / "events"))
    monkeypatch.setattr(observed_quickrun, "compatibility_reason", lambda: None)
    monkeypatch.setattr(sys, "argv", ["shim", "quickrun", "input.json", "-d", "work"])

    def broken(*args):
        raise RuntimeError("installation failed")

    def original_cli(**kwargs):
        calls.append(kwargs)
        raise SystemExit(7)

    monkeypatch.setattr(observed_quickrun, "qualified_observation", broken)
    monkeypatch.setattr(cli, "main", original_cli)
    with pytest.raises(SystemExit) as caught:
        observed_quickrun.main()
    assert caught.value.code == 7
    assert calls == [
        {"args": ["quickrun", "input.json", "-d", "work"], "prog_name": "openfe"}
    ]


@pytest.mark.parametrize("repeats", [1, 3])
def test_multiple_legs_repeats_resume_baseline_and_early_stop_are_observed_only(
    tmp_path, repeats,
):
    from caddforge.core.engine_progress import EngineProgressReader
    from caddforge.core.job import Job, JobStatus
    from caddforge.core.reporting import JobReporting, read_progress
    from caddforge.core.runtime_context import context_from_job

    settings = SimpleNamespace(
        protocol_repeats=repeats,
        complex_simulation_settings=SimpleNamespace(
            early_termination_target_error=SimpleNamespace(m=0.1)
        ),
        solvent_simulation_settings=SimpleNamespace(
            early_termination_target_error=None
        ),
    )
    path = tmp_path / "events"
    observer = progress.OpenFEObserver(EngineTelemetry(path, "i", interval_seconds=0))
    job = Job(
        "j", "openfe-abfe", run_directory=tmp_path / "run", status=JobStatus.RUNNING
    )
    with JobReporting(job, context_from_job(job)) as reporter:
        reader = EngineProgressReader(path, "i", reporter)
        for leg, repeat in ((leg, repeat) for repeat in range(repeats) for leg in ("complex", "solvent")):
            unit = type(f"Test{leg.capitalize()}SimUnit", (), {})()
            unit.simtype, unit.key = leg, f"{leg}-{repeat}"
            unit.inputs = {
                "repeat_id": repeat,
                "protocol": SimpleNamespace(settings=settings),
            }
            state = observer.enter(unit)
            token = observer.active.set(state)
            observer.timing(SimpleNamespace(iteration=60), 2, 50, 100)
            observer.timing(SimpleNamespace(iteration=75), 5, 50, 100)
            observer.active.reset(token)
            reader.poll()
            snapshot = read_progress(job)
            assert snapshot["percent"] == 75
            assert snapshot["eta_seconds"] == 5
            if leg == "complex":
                assert snapshot["eta_kind"] == "maximum-duration"
                assert "maximum" in snapshot["eta_scope"]
            else:
                assert snapshot.get("eta_kind") != "maximum-duration"
            observer.leave(state, SimpleNamespace(ok=lambda: True))
            reader.poll()
        assert f"repeat {repeats}/{repeats}" in state["name"]
    completed = [e for e in events(path) if e.get("status") == "completed"]
    assert all(e["current"] == 75 and e["total"] == 100 for e in completed)


def test_timing_regression_clears_eta_but_preserves_next_stage(tmp_path):
    settings = SimpleNamespace(protocol_repeats=3, solvent_simulation_settings=
        SimpleNamespace(early_termination_target_error=None))
    unit = type("SolventSimUnit", (), {})()
    unit.simtype, unit.key = "solvent", "u"
    unit.inputs = {"repeat_id": 1, "protocol": SimpleNamespace(settings=settings)}
    path = tmp_path / "events"
    observer = progress.OpenFEObserver(EngineTelemetry(path, "i", 0))
    state = observer.enter(unit)
    token = observer.active.set(state)
    try:
        observer.timing(SimpleNamespace(iteration=1), 1, 0, 10)
        observer.timing(SimpleNamespace(iteration=2), 2, 0, 10)
        observer.timing(SimpleNamespace(iteration=1), 3, 0, 10)
    finally:
        observer.active.reset(token)
    assert not observer.timing_enabled
    assert "last_sample" not in state
    assert events(path)[-1]["kind"] == "stage"
    assert "regressed" in events(path)[-1]["reason"]
    observer.leave(state, SimpleNamespace(ok=lambda: True))
    assert not observer.writer.disabled
    assert events(path)[-1]["kind"] == "tasks"


def test_inconclusive_probe_uses_runtime_guards_and_retains_evidence(tmp_path, monkeypatch):
    monkeypatch.setattr(progress, "qualify_observer", lambda: {"status": "inconclusive", "reason": "timeout"})
    calls = []
    from contextlib import contextmanager
    @contextmanager
    def install(writer, **options):
        calls.append(options)
        yield
    monkeypatch.setattr(progress, "observe_openfe", install)
    path = tmp_path / "events.jsonl"
    with progress.qualified_observation(EngineTelemetry(path, "i")):
        pass
    assert calls == [{"timing_enabled": True}]
    assert json.loads(path.with_suffix(".qualification.json").read_text())["status"] == "inconclusive"
    monkeypatch.setattr(progress, "qualify_observer", lambda: {"status": "incompatible", "reason": "timing changed"})
    with progress.qualified_observation(EngineTelemetry(path, "i")):
        pass
    assert calls[-1] == {"timing_enabled": False}


def test_timing_wrapper_forwards_new_arguments_and_original_errors(tmp_path, monkeypatch):
    pytest.importorskip("openfe")
    from openmmtools.multistate import MultiStateSampler
    calls = []
    sentinel = object()
    def timing(self, iteration_time, partial_total_time, run_initial_iteration, iteration_limit, *, extra=None):
        calls.append(extra)
        if extra == "raise":
            raise ValueError("native error")
        return sentinel
    monkeypatch.setattr(MultiStateSampler, "_update_timing", timing)
    assert progress.timing_signature() is not None
    with progress.observe_openfe(EngineTelemetry(tmp_path / "events", "i")):
        assert MultiStateSampler._update_timing(object(), 1, 2, 0, 3, extra="kept") is sentinel
        with pytest.raises(ValueError, match="native error"):
            MultiStateSampler._update_timing(object(), 1, 2, 0, 3, extra="raise")
    assert calls == ["kept", "raise"]
    assert MultiStateSampler._update_timing is timing


def test_missing_timing_hook_still_installs_unit_observation(tmp_path, monkeypatch):
    pytest.importorskip("openfe")
    from gufe import ProtocolUnit
    from openmmtools.multistate import MultiStateSampler
    monkeypatch.delattr(MultiStateSampler, "_update_timing")
    original = ProtocolUnit.execute
    assert progress.qualify_observer()["status"] == "incompatible"
    with progress.observe_openfe(EngineTelemetry(tmp_path / "events", "i"), timing_enabled=False):
        assert ProtocolUnit.execute is not original
        assert not hasattr(MultiStateSampler, "_update_timing")
    assert ProtocolUnit.execute is original
    assert not hasattr(MultiStateSampler, "_update_timing")
