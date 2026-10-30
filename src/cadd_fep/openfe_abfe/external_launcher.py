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
        probe = (
            f"import sys;sys.path[0]={str(Path(executable).absolute().parent)!r};"
            "import importlib.metadata as m,inspect,json;"
            "from gufe.protocols.protocolunit import ProtocolUnit;"
            "from openmmtools.multistate import MultiStateSampler;"
            'print(json.dumps({"versions":{p:m.version(p) for p in ["openfe","gufe","openmmtools"]},'
            '"unit":list(inspect.signature(ProtocolUnit.execute).parameters),'
            '"timing":list(inspect.signature(MultiStateSampler._update_timing).parameters)}))'
        )
        result = subprocess.run(
            [str(interpreter), "-c", probe],
            cwd=cwd,
            capture_output=True,
            text=True,
            timeout=30,
            check=False,
        )
        qualified = (
            json.loads(result.stdout.strip().splitlines()[-1])
            if result.returncode == 0
            else {}
        )
        if (
            qualified.get("versions") != progress.QUALIFIED
            or qualified.get("unit") != ["self", "context", "raise_error", "inputs"]
            or qualified.get("timing")
            != [
                "self",
                "iteration_time",
                "partial_total_time",
                "run_initial_iteration",
                "iteration_limit",
            ]
        ):
            return (
                command,
                "External OpenFE interpreter is not qualified for telemetry; preserving original execution",
            )
        observer = (
            Path(progress.__file__)
            .read_text()
            .replace(
                "from caddforge.core.engine_progress import EngineTelemetry",
                "from caddforge_observer_runtime import EngineTelemetry",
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
        # The only transformation replaces the import of a standalone stdlib writer.
        source = directory / "observer.py"
        from uuid import uuid4

        temporary = source.with_suffix("." + uuid4().hex + ".tmp")
        try:
            temporary.write_text(observer)
            temporary.replace(source)
        finally:
            temporary.unlink(missing_ok=True)
        hashes = {
            p.name: hashlib.sha256(p.read_bytes()).hexdigest()
            for p in (source, destination)
        }
        atomic_write_json(
            directory / "qualification.json",
            {
                "interpreter": str(interpreter),
                "versions": qualified["versions"],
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
        writer=load('caddforge_observer_runtime',{str(destination)!r})
        observer=load('caddforge_abfe_observer',{str(source)!r})
        reason=observer.compatibility_reason()
        if reason:raise RuntimeError(reason)
        telemetry=writer.EngineTelemetry(__import__('pathlib').Path(os.environ[observer.PATH_ENV]),os.environ[observer.INVOCATION_ENV],float(os.environ[observer.INTERVAL_ENV]))
        stack.enter_context(observer.observe_openfe(telemetry))
    except Exception:
        logging.getLogger('caddforge.observer').exception('Telemetry unavailable; continuing original OpenFE execution')
    main(args=sys.argv[1:],prog_name='openfe')
"""
    return [str(interpreter), "-c", bootstrap, *command[1:]], None
