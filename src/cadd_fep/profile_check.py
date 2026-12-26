"""Check the installed mapper and OpenFE protocol APIs in the target interpreter."""

from __future__ import annotations

import json
import sys
from importlib.metadata import distribution
from pathlib import Path


def mapper_version() -> str:
    """Resolve Kartograf's placeholder metadata only for a matching Conda install."""
    package = distribution("kartograf")
    if package.version != "0.0.0":
        return package.version
    prefix = Path(sys.prefix).resolve()
    module = (
        Path(package.locate_file("kartograf/__init__.py")).resolve().relative_to(prefix)
    )
    records = [
        json.loads(path.read_text())
        for path in (prefix / "conda-meta").glob("kartograf-*.json")
    ]
    versions = [
        record["version"]
        for record in records
        if record.get("name") == "kartograf"
        and module.as_posix() in record.get("files", ())
    ]
    if len(versions) != 1:
        raise ValueError("Missing unambiguous Kartograf package record")
    return versions[0]


def main() -> int:
    """Validate imports and protocol defaults without scheduling a calculation."""
    from .openfe_rbfe.planner import REQUIRED_OPENFE_VERSION, installed_openfe_version

    if (
        sys.argv[2:] not in ([], ["forcefield"])
        or len(sys.argv) < 2
        or installed_openfe_version() != REQUIRED_OPENFE_VERSION
    ):
        return 1
    if sys.argv[1:] == ["mapper"]:
        print(f"kartograf {mapper_version()}")
        return 0

    from openfe import KartografAtomMapper

    if "forcefield" in sys.argv[1:]:
        from openff.toolkit import ForceField

        ForceField("openff-2.2.1.offxml")
        if sys.argv[1] == "forcefield":
            return 0
    if sys.argv[1] == "rbfe":
        from openfe.protocols.openmm_rfe import (
            RelativeHybridTopologyProtocol as Protocol,
        )
    elif sys.argv[1] == "openfe-abfe":
        from openfe.protocols.openmm_afe import AbsoluteBindingProtocol as Protocol
    elif sys.argv[1] == "openfe-rbfe-septop":
        from openfe.protocols.openmm_septop import SepTopProtocol as Protocol
    else:
        return 2
    Protocol.default_settings()
    KartografAtomMapper()
    print(f"kartograf {mapper_version()}")
    return 0
