"""Version-qualified, observational OpenFE production progress."""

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
QUALIFIED = {"openfe": "1.9.1", "gufe": "1.8.0", "openmmtools": "0.25.3"}


def compatibility_reason(*, signatures: bool = True) -> str | None:
    """Unqualified reporting never prevents the original engine from running."""
    try:
        if any(version(package) != expected for package, expected in QUALIFIED.items()):
            return "OpenFE progress adapter is not qualified for these engine versions"
        if signatures:
            from gufe.protocols.protocolunit import ProtocolUnit
            from openmmtools.multistate import MultiStateSampler

            if tuple(
                inspect.signature(MultiStateSampler._update_timing).parameters
            ) != (
                "self",
                "iteration_time",
                "partial_total_time",
                "run_initial_iteration",
                "iteration_limit",
            ) or tuple(inspect.signature(ProtocolUnit.execute).parameters) != (
                "self",
                "context",
                "raise_error",
                "inputs",
            ):
                return "OpenFE progress adapter method signatures do not match"
    except Exception:
        logger.exception("Unable to qualify OpenFE telemetry")
        return "OpenFE progress adapter dependencies are unavailable"
    return None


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

    def __init__(self, writer: EngineTelemetry) -> None:
        self.writer = writer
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
        leg = getattr(unit, "simtype", None)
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
        total_legs = 2 * settings.protocol_repeats
        if repeat not in self.repeats[leg]:
            self.repeats[leg].append(repeat)
        ordinal = self.repeats[leg].index(repeat) + 1
        key = str(unit.key)
        self.attempts[key] += 1
        identity = f"{key}/attempt-{self.attempts[key]}"
        name = f"{leg.capitalize()} · repeat {ordinal}/{settings.protocol_repeats}"
        sim_settings = getattr(settings, f"{leg}_simulation_settings")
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
            reason="Live counters unavailable during setup, equilibration or analysis",
        )
        self.tasks(total_legs)
        return record

    def tasks(self, total: int) -> None:
        running = sum(value == "RUNNING" for value in self.leg_states.values())
        failed = sum(value == "FAILED" for value in self.leg_states.values())
        self.writer.emit(
            force=True,
            kind="tasks",
            label="ABFE legs",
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
        if state is None or state["role"] != "simulation":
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
        state["last_sample"] = sample
        self.writer.emit(force=sampler.iteration == limit, **sample)


@contextmanager
def observe_openfe(writer: EngineTelemetry) -> Iterator[None]:
    """Delegate every original call exactly once, restoring methods on all exits."""
    from gufe.protocols.protocolunit import ProtocolUnit
    from openmmtools.multistate import MultiStateSampler

    observer = OpenFEObserver(writer)
    original_execute, original_timing = (
        ProtocolUnit.execute,
        MultiStateSampler._update_timing,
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

    @wraps(original_timing)
    def timing(
        sampler,
        iteration_time,
        partial_total_time,
        run_initial_iteration,
        iteration_limit,
    ):
        result = original_timing(
            sampler,
            iteration_time,
            partial_total_time,
            run_initial_iteration,
            iteration_limit,
        )
        observer.safe(
            observer.timing,
            sampler,
            partial_total_time,
            run_initial_iteration,
            iteration_limit,
        )
        return result

    ProtocolUnit.execute, MultiStateSampler._update_timing = execute, timing
    try:
        yield
    finally:
        ProtocolUnit.execute, MultiStateSampler._update_timing = (
            original_execute,
            original_timing,
        )
