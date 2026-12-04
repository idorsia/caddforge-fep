"""Capability-checked, observational OpenFE production progress."""

from __future__ import annotations

import inspect
import json
import logging
import os
import shutil
import subprocess
import sys
from collections import defaultdict
from collections.abc import Iterator
from contextlib import contextmanager
from contextvars import ContextVar
from functools import wraps
from importlib.metadata import version
from pathlib import Path
from typing import Any

from caddforge.core.engine_progress import EngineTelemetry

logger = logging.getLogger(__name__)
PATH_ENV = "CADDFORGE_ABFE_TELEMETRY"
INVOCATION_ENV = "CADDFORGE_ENGINE_INVOCATION"
INTERVAL_ENV = "CADDFORGE_ENGINE_PROGRESS_INTERVAL"


def compatibility_reason(*, signatures: bool = True) -> str | None:
    """Unqualified reporting never prevents the original engine from running."""
    try:
        if not signatures:
            return None
        from gufe.protocols.protocolunit import ProtocolUnit
        parameters = inspect.signature(ProtocolUnit.execute).parameters
        if not {"self", "context", "raise_error"} <= parameters.keys():
            return "OpenFE unit execution interface is unavailable"
    except Exception:
        return "OpenFE unit execution dependencies are unavailable"
    return None


def timing_signature() -> inspect.Signature:
    """Return the supported timing interface, independently of stage reporting."""
    from openmmtools.multistate import MultiStateSampler
    signature = inspect.signature(MultiStateSampler._update_timing)
    required = {"self", "iteration_time", "partial_total_time",
                "run_initial_iteration", "iteration_limit"}
    if not required <= signature.parameters.keys():
        raise ValueError("Production timing parameters are unavailable")
    return signature


def qualify_observer() -> dict[str, Any]:
    """Check mechanics in an isolated CPU subprocess; retain guarded fallback."""
    from caddforge.core import engine_progress
    from caddforge.core.engine_qualification import cached_probe, source_fingerprint
    try:
        timing_signature()
    except Exception as exc:
        return {"status": "incompatible", "reason": str(exc)}
    try:
        import importlib.util
        import time
        started = time.monotonic()
        roots = [Path(importlib.util.find_spec(name).origin).parent
                 for name in ("openfe", "openfecli", "gufe", "openmmtools", "openmm")]
        versions = {name: version(name) for name in ("openfe", "gufe", "openmmtools", "openmm", "numpy", "scipy", "netCDF4")}
        files = [path for directory in roots for path in directory.rglob("*.py")]
        files += [Path(sys.executable).resolve(), Path(__file__), Path(engine_progress.__file__),
                  Path(engine_progress.__file__).with_name("engine_qualification.py"),
                  Path(engine_progress.__file__).with_name("processes.py"),
                  Path(engine_progress.__file__).with_name("filesystem.py"),
                  Path(__file__).with_name("probe.py")]
        fingerprint = source_fingerprint(files, versions)
        bootstrap = (
            "import sys,types,importlib.util,runpy; "
            f"sys.path[0]={sys.path[0]!r}; "
            "pkg=types.ModuleType('caddforge_observer_core'); "
            f"pkg.__path__={[str(Path(engine_progress.__file__).parent)]!r}; "
            "sys.modules[pkg.__name__]=pkg; "
            f"spec=importlib.util.spec_from_file_location('caddforge_abfe_observer',{str(Path(__file__).resolve())!r}); "
            "module=importlib.util.module_from_spec(spec); sys.modules[spec.name]=module; spec.loader.exec_module(module); "
            f"runpy.run_path({str(Path(__file__).with_name('probe.py').resolve())!r},run_name='__main__')"
        )
        result = cached_probe(fingerprint, [sys.executable, "-c", bootstrap],
                              timeout=max(.01, 30 - (time.monotonic() - started)))
        result.update(versions=versions, fingerprint=fingerprint)
        return result
    except Exception as exc:
        return {"status": "inconclusive", "reason": str(exc)}


@contextmanager
def qualified_observation(writer: EngineTelemetry, *, hybrid_leg: str | None = None) -> Iterator[None]:
    """Record qualification and install only compatible observational hooks."""
    result = qualify_observer()
    logger.log(logging.INFO if result["status"] == "passed" else logging.WARNING,
               "OpenFE telemetry qualification: %s", result)
    if writer.path is not None:
        try:
            from caddforge.core.filesystem import atomic_write_json
            atomic_write_json(writer.path.with_suffix(".qualification.json"), result)
        except Exception:
            logger.warning("Unable to retain optional telemetry qualification", exc_info=True)
    observer_options = {"hybrid_leg": hybrid_leg} if hybrid_leg is not None else {}
    with observe_openfe(writer, timing_enabled=result["status"] != "incompatible", **observer_options):
        yield


def _launcher_available(cwd: Path | None, executable: str) -> bool:
    """Check the child import environment before replacing its CLI invocation."""
    from caddforge.core import engine_progress

    expected = [
        str(Path(__file__).with_name("observed_quickrun.py").resolve()),
        str(Path(engine_progress.__file__).resolve()),
    ]
    probe = (
        f"import sys; sys.path[0]={str(Path(executable).resolve().parent)!r}; "
        "import importlib.util,json; from pathlib import Path; "
        "print(json.dumps([str(Path(importlib.util.find_spec(n).origin).resolve()) "
        "for n in ('cadd_fep.openfe_abfe.observed_quickrun','caddforge.core.engine_progress')]))"
    )
    try:
        result = subprocess.run(
            [sys.executable, "-c", probe],
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=15,
            check=False,
        )
        return result.returncode == 0 and json.loads(result.stdout) == expected
    except (OSError, ValueError, subprocess.TimeoutExpired):
        return False


def _worker_executable(program: str, cwd: Path | None) -> str | None:
    """Search the same PATH and working directory as the scientific child."""
    base = (cwd or Path.cwd()).resolve()
    if os.sep in program:
        program = str(base / program)
    search_path = os.pathsep.join(str(base / entry) for entry in os.get_exec_path())
    return shutil.which(program, path=search_path)


def _shebang_interpreter(shebang: str, cwd: Path | None) -> Path | None:
    """Resolve direct Python and conda-pack's plain env launcher without running it.

    Interpreter flags, env assignments and other wrappers remain unqualified;
    dropping them could change the original scientific execution environment.
    """
    if not shebang.startswith("#!"):
        return None
    parts = shebang[2:].split()
    if len(parts) == 1 and Path(parts[0]).is_absolute():
        return Path(parts[0]).absolute()
    if len(parts) != 2 or parts[0] not in {"/usr/bin/env", "/bin/env"}:
        return None
    program = parts[1]
    if program.startswith("-") or "=" in program:
        return None
    executable = _worker_executable(program, cwd)
    return Path(executable).absolute() if executable is not None else None


def observed_command(
    command: list[str], *, cwd: Path | None = None
) -> tuple[list[str], str | None]:
    """Qualify the interpreter selected by the native console launcher."""
    executable = _worker_executable(command[0], cwd)
    if executable is None:
        return command, "OpenFE executable is not available for progress qualification"
    try:
        with Path(executable).open("rb") as handle:
            shebang = handle.readline(512).decode().strip()
        interpreter = _shebang_interpreter(shebang, cwd)
        if interpreter is None:
            return (
                command,
                "Cannot identify the OpenFE interpreter; preserving original execution",
            )

        # A symlink alone does not create a new environment; pyvenv.cfg does.
        def identity(path: Path) -> tuple[Path, Path | None]:
            environment = path.parent.parent
            return path.resolve(), environment if (
                environment / "pyvenv.cfg"
            ).is_file() else None

        if identity(interpreter) != identity(Path(sys.executable).absolute()):
            from .external_launcher import external_command

            return external_command(command, executable, interpreter, cwd)
        reason = compatibility_reason()
        if reason is not None:
            return command, reason
        if not _launcher_available(cwd, executable):
            return (
                command,
                "Matching CADDForge telemetry modules are unavailable to the OpenFE child",
            )
    except (OSError, ValueError, UnicodeError):
        return (
            command,
            "Cannot identify the OpenFE interpreter; preserving original execution",
        )
    # Preserve the console script's import path instead of adding the scientific
    # working directory to sys.path as Python -m would do.
    bootstrap = (
        f"import sys,runpy; sys.path[0]={str(Path(executable).resolve().parent)!r}; "
        f"sys.argv[0]={executable!r}; "
        "runpy.run_module('cadd_fep.openfe_abfe.observed_quickrun',run_name='__main__')"
    )
    return [sys.executable, "-c", bootstrap, *command[1:]], None


class OpenFEObserver:
    """Copy existing unit identities and production timing into local sidecars."""

    def __init__(self, writer: EngineTelemetry, *, timing_enabled: bool = True, hybrid_leg: str | None = None) -> None:
        self.writer = writer
        self.timing_enabled = timing_enabled
        self.hybrid_leg = hybrid_leg
        self.active: ContextVar[dict | None] = ContextVar(
            "caddforge_openfe_unit", default=None
        )
        self.attempts: dict[str, int] = defaultdict(int)
        self.repeats: dict[str, list[str]] = defaultdict(list)
        self.completed: set[tuple[str, str]] = set()
        self.leg_states: dict[tuple[str, str], str] = {}
        self.failed_attempts = 0

    def safe(self, operation, *args) -> Any:
        if self.writer.disabled:
            return None
        try:
            return operation(*args)
        except Exception:
            self.writer.disabled = True
            logger.exception(
                "OpenFE observation disabled; original calculation continues"
            )
            return None

    def enter(self, unit: Any) -> dict | None:
        # Attribute identity comes from the actual executing unit; never create
        # a second DAG or guess a repeat from filenames or modification times.
        leg = self.hybrid_leg or getattr(unit, "simtype", None)
        if leg not in {"complex", "solvent"}:
            return None
        roles = {"Setup": "preparation", "Sim": "simulation", "Analysis": "analysis"}
        role = next(
            (label for token, label in roles.items() if token in type(unit).__name__),
            None,
        )
        if role is None:
            return None
        inputs = unit.inputs
        repeat = str(inputs["repeat_id"])
        settings = inputs["protocol"].settings
        total_legs = (1 if self.hybrid_leg else 2) * settings.protocol_repeats
        if repeat not in self.repeats[leg]:
            self.repeats[leg].append(repeat)
        ordinal = self.repeats[leg].index(repeat) + 1
        key = str(unit.key)
        self.attempts[key] += 1
        identity = f"{key}/attempt-{self.attempts[key]}"
        name = f"{leg.capitalize()} · repeat {ordinal}/{settings.protocol_repeats}"
        sim_settings = (settings.simulation_settings if self.hybrid_leg
                        else getattr(settings, f"{leg}_simulation_settings"))
        target = sim_settings.early_termination_target_error
        maximum = target is not None and float(target.m) > 0
        record = {
            "identity": identity,
            "name": name,
            "leg": leg,
            "repeat": repeat,
            "role": role,
            "total_legs": total_legs,
            "maximum": maximum,
        }
        self.leg_states[(leg, repeat)] = "RUNNING"
        self.writer.emit(
            force=True,
            kind="stage",
            stage_id=identity,
            stage=f"{name} · {role}",
            reason=("Production timing unavailable; see telemetry qualification"
                    if role == "simulation" and not self.timing_enabled else
                    "Live counters unavailable during setup, equilibration or analysis"),
        )
        self.tasks(total_legs)
        return record

    def tasks(self, total: int) -> None:
        running = sum(value == "RUNNING" for value in self.leg_states.values())
        failed = sum(value == "FAILED" for value in self.leg_states.values())
        self.writer.emit(
            force=True,
            kind="tasks",
            label="RBFE legs" if self.hybrid_leg else "ABFE legs",
            counts={
                "COMPLETED": len(self.completed),
                "RUNNING": running,
                "FAILED": failed,
                "PENDING": max(0, total - len(self.completed) - running - failed),
            },
        )

    def leave(self, state: dict, result: Any) -> None:
        ok = result.ok()
        if not ok:
            self.failed_attempts += 1
            self.leg_states[(state["leg"], state["repeat"])] = "FAILED"
        if "last_sample" in state:
            self.writer.emit(
                force=True,
                **{**state["last_sample"], "status": "completed" if ok else "failed"},
            )
        if state["role"] == "analysis" and ok:
            self.completed.add((state["leg"], state["repeat"]))
            self.leg_states[(state["leg"], state["repeat"])] = "COMPLETED"
        self.writer.emit(
            force=True,
            kind="stage",
            stage_id=state["identity"] + "/finished",
            stage=f"{state['name']} · {'next phase' if ok else 'attempt failed'}",
            reason="Waiting for the next engine phase"
            if ok
            else "Engine attempt failed; original retry policy applies",
            summary=f"Failed unit attempts: {self.failed_attempts}",
        )
        self.tasks(state["total_legs"])

    def timing(self, sampler: Any, elapsed: float, initial: int, limit: int) -> None:
        state = self.active.get()
        if state is None or state["role"] != "simulation" or not self.timing_enabled:
            return
        sample = {
            "kind": "sample",
            "stage_id": state["identity"] + "/production",
            "stage": f"{state['name']} · production",
            "current": sampler.iteration,
            "initial": initial,
            "total": limit,
            "unit": "iterations",
            "elapsed_seconds": elapsed,
            "eta_kind": "maximum-duration" if state["maximum"] else "stage",
            "summary": f"Current {state['leg']} production only; failed unit attempts: {self.failed_attempts}",
        }
        from caddforge.core.engine_progress import validate_measurement
        try:
            current, total, baseline, seconds = validate_measurement(sample)
            if current <= baseline:
                return
            previous = state.get("measurement")
            if previous is not None:
                old_current, old_total, old_baseline, old_seconds = previous
                if (total != old_total or baseline != old_baseline or
                        current < old_current or seconds < old_seconds):
                    raise ValueError("Production measurements changed bounds or regressed")
                if current == old_current:
                    return
            state["measurement"] = (current, total, baseline, seconds)
            if previous is None:
                self.writer.emit(force=True, kind="stage",
                                 stage_id=sample["stage_id"] + "/validating",
                                 stage=sample["stage"],
                                 reason="Waiting for two advancing production measurements")
                return
        except (ValueError, TypeError, KeyError) as exc:
            self.timing_enabled = False
            state.pop("last_sample", None)
            self.writer.emit(force=True, kind="stage",
                             stage_id=sample["stage_id"] + "/unavailable",
                             stage=sample["stage"], reason=str(exc))
            logger.warning("OpenFE timing disabled: %s", exc)
            return
        state["last_sample"] = sample
        self.writer.emit(force=sampler.iteration == limit, **sample)


@contextmanager
def observe_openfe(writer: EngineTelemetry, *, timing_enabled: bool = True, hybrid_leg: str | None = None) -> Iterator[None]:
    """Delegate every original call exactly once, restoring methods on all exits."""
    from gufe.protocols.protocolunit import ProtocolUnit
    from openmmtools.multistate import MultiStateSampler

    observer = OpenFEObserver(writer, timing_enabled=timing_enabled, hybrid_leg=hybrid_leg)
    original_execute, original_timing = (
        ProtocolUnit.execute,
        getattr(MultiStateSampler, "_update_timing", None),
    )

    @wraps(original_execute)
    def execute(unit, *args, **kwargs):
        state = observer.safe(observer.enter, unit)
        token = observer.active.set(state)
        try:
            result = original_execute(unit, *args, **kwargs)
            if state is not None:
                observer.safe(observer.leave, state, result)
            return result
        finally:
            observer.active.reset(token)

    signature = inspect.signature(original_timing) if original_timing is not None else None

    @wraps(original_timing)
    def timing(sampler, *args, **kwargs):
        result = original_timing(sampler, *args, **kwargs)
        def observe():
            try:
                bound = signature.bind(sampler, *args, **kwargs)
                bound.apply_defaults()
                values = bound.arguments
                observer.timing(sampler, values["partial_total_time"],
                                values["run_initial_iteration"], values["iteration_limit"])
            except Exception as exc:
                observer.timing_enabled = False
                state = observer.active.get()
                if state is not None:
                    state.pop("last_sample", None)
                    observer.writer.emit(force=True, kind="stage",
                        stage_id=state["identity"] + "/timing-unavailable",
                        stage=state["name"] + " · simulation", reason=str(exc))
                logger.warning("OpenFE timing unavailable: %s", exc)
        observer.safe(observe)
        return result

    try:
        ProtocolUnit.execute = execute
        if timing_enabled:
            MultiStateSampler._update_timing = timing
        yield
    finally:
        ProtocolUnit.execute = original_execute
        if original_timing is not None:
            MultiStateSampler._update_timing = original_timing
