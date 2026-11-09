"""Qualify telemetry inside a different native OpenFE interpreter, without installs."""

from __future__ import annotations

import hashlib
import json
import subprocess
from pathlib import Path

from caddforge.core import engine_progress
from caddforge.core.filesystem import atomic_write_json, copy_verified


def external_command(
    command: list[str], executable: str, interpreter: Path, cwd: Path | None
) -> tuple[list[str], str | None]:
    from . import progress

    try:
        script = Path(executable).read_text()
        if "from openfecli.cli import main" not in script:
            return (
                command,
                "Unrecognized OpenFE console launcher; preserving original execution",
            )
        observer = (
            Path(progress.__file__)
            .read_text()
            .replace(
                "from caddforge.core",
                "from caddforge_observer_core",
            )
        )
        writer = Path(engine_progress.__file__)
        identity = hashlib.sha256((observer + writer.read_text()).encode()).hexdigest()[
            :16
        ]
        directory = (cwd or Path.cwd()) / ".caddforge-observer" / identity
        directory.mkdir(parents=True, exist_ok=True)
        destination = directory / "telemetry.py"
        copy_verified(writer, destination)
        # Stage only shared stdlib helpers; no packages are installed in the engine.
        source = directory / "observer.py"
        from uuid import uuid4

        temporary = source.with_suffix("." + uuid4().hex + ".tmp")
        try:
            temporary.write_text(observer)
            temporary.replace(source)
        finally:
            temporary.unlink(missing_ok=True)
        for name in ("engine_progress.py", "engine_qualification.py", "filesystem.py", "processes.py"):
            copy_verified(Path(engine_progress.__file__).with_name(name), directory / name)
        copy_verified(Path(progress.__file__).with_name("probe.py"), directory / "probe.py")
        hashes = {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (source, destination, directory / "probe.py", *(directory / n for n in ("engine_progress.py", "engine_qualification.py", "filesystem.py", "processes.py")))
        }
        atomic_write_json(
            directory / "qualification.json",
            {
                "interpreter": str(interpreter),
                "policy": "capability-probe-v1",
                "sha256": hashes,
            },
        )
    except (OSError, ValueError, IndexError, subprocess.TimeoutExpired, ImportError):
        return (
            command,
            "External telemetry qualification/staging failed; preserving original execution",
        )
    bootstrap = f"""import sys,runpy,importlib.util,os,logging
sys.path[0]={str(Path(executable).absolute().parent)!r}
sys.argv[0]={executable!r}
from contextlib import ExitStack
from openfecli.cli import main
with ExitStack() as stack:
    try:
        import hashlib,pathlib
        for name,expected in {hashes!r}.items():
            if hashlib.sha256((pathlib.Path({str(directory)!r})/name).read_bytes()).hexdigest()!=expected:
                raise RuntimeError('Observer bundle checksum mismatch')
        def load(name,path):
            spec=importlib.util.spec_from_file_location(name,path)
            module=importlib.util.module_from_spec(spec);sys.modules[name]=module;spec.loader.exec_module(module);return module
        import types
        pkg=types.ModuleType('caddforge_observer_core');pkg.__path__=[{str(directory)!r}];sys.modules[pkg.__name__]=pkg
        writer=__import__('caddforge_observer_core.engine_progress',fromlist=['EngineTelemetry'])
        observer=load('caddforge_abfe_observer',{str(source)!r})
        reason=observer.compatibility_reason()
        if reason:raise RuntimeError(reason)
        telemetry=writer.EngineTelemetry(__import__('pathlib').Path(os.environ[observer.PATH_ENV]),os.environ[observer.INVOCATION_ENV],float(os.environ[observer.INTERVAL_ENV]))
        stack.enter_context(observer.qualified_observation(telemetry))
    except Exception:
        logging.getLogger('caddforge.observer').exception('Telemetry unavailable; continuing original OpenFE execution')
    main(args=sys.argv[1:],prog_name='openfe')
"""
    return [str(interpreter), "-c", bootstrap, *command[1:]], None
