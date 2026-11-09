"""External telemetry observes the selected environment without installing packages."""

import json
import os
import subprocess
import sys
import venv
from pathlib import Path

import pytest

from cadd_fep.openfe_abfe import progress


def test_real_separate_venv_qualifies_and_preserves_native_cli(tmp_path, monkeypatch):
    pytest.importorskip("openfe")
    environment = tmp_path / "venv"
    venv.EnvBuilder(with_pip=False, system_site_packages=True).create(environment)
    interpreter = environment / "bin/python"
    script = environment / "bin/openfe"
    script.write_text(f"#!{interpreter}\nfrom openfecli.cli import main\nmain()\n")
    script.chmod(0o755)
    monkeypatch.setenv(
        "PATH", str(environment / "bin") + os.pathsep + os.environ.get("PATH", "")
    )
    command = ["openfe", "--help"]
    observed, reason = progress.observed_command(command, cwd=tmp_path)
    assert reason is None
    assert observed[:2] == [str(interpreter), "-c"]
    assert observed[3:] == command[1:]
    qualification = next(
        (tmp_path / ".caddforge-observer").glob("*/qualification.json")
    )
    record = json.loads(qualification.read_text())
    assert record["policy"] == "capability-probe-v1"
    child_env = {
        **os.environ,
        progress.PATH_ENV: str(tmp_path / "telemetry"),
        progress.INVOCATION_ENV: "test",
        progress.INTERVAL_ENV: "0",
    }
    child_env.pop("PYTHONPATH", None)
    child_env["LD_LIBRARY_PATH"] = (
        str(Path(sys.prefix) / "lib")
        + os.pathsep
        + child_env.get("LD_LIBRARY_PATH", "")
    )
    native = subprocess.run(
        command, cwd=tmp_path, env=child_env, capture_output=True, text=True, timeout=60
    )
    wrapped = subprocess.run(
        observed,
        cwd=tmp_path,
        env=child_env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert native.returncode == wrapped.returncode == 0
    assert native.stdout == wrapped.stdout
    assert "Telemetry unavailable" not in wrapped.stderr
    evidence = json.loads((tmp_path / "telemetry.qualification.json").read_text())
    assert evidence["status"] == "passed"
    # Tampering disables optional instrumentation and executes the original CLI once.
    (qualification.parent / "observer.py").write_text(
        'raise AssertionError("must not import altered code")'
    )
    fallback = subprocess.run(
        observed,
        cwd=tmp_path,
        env=child_env,
        capture_output=True,
        text=True,
        timeout=60,
    )
    assert fallback.returncode == 0 and fallback.stdout == native.stdout
    assert "checksum mismatch" in fallback.stderr


def test_unknown_external_launcher_is_kept_verbatim(tmp_path, monkeypatch):
    script = tmp_path / "openfe"
    script.write_text('#!/other/python\nprint("custom wrapper")')
    monkeypatch.setattr(progress.shutil, "which", lambda *args, **kwargs: str(script))
    command = ["openfe", "quickrun", "a.json", "--literal", "x y"]
    observed, reason = progress.observed_command(command, cwd=tmp_path)
    assert observed is command
    assert "Unrecognized" in reason
