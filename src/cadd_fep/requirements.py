"""Separate portable planning and worker profiles for the qualified OpenFE stack."""

from __future__ import annotations

from importlib.util import find_spec


def register(tool: type) -> None:
    """Keep the CLI importable without Host support or scientific engines."""
    if find_spec("caddforge.host") is None:
        return
    from caddforge.host import HostSpec, Requirement, Requirements
    from .openfe_rbfe.planner import REQUIRED_OPENFE_VERSION

    def distribution(name: str, versions: str = "") -> Requirement:
        return Requirement(
            kind="package",
            name=name,
            versions=versions,
            managed_profile=f"openfe-{REQUIRED_OPENFE_VERSION}",
            remedy=f"Install {name}{versions} in the matching conda-forge OpenFE environment",
        )

    base = (
        distribution("rdkit", ">=2024.3.1"),
        distribution("networkx", ">=3"),
        distribution("pdbfixer", ">=1.9"),
    )
    engine = (
        Requirement(
            kind="python",
            name="python",
            versions=">=3.12,<3.15",
            remedy="Use Python 3.12 for the qualified conda-forge build",
        ),
        distribution("openfe", "==" + REQUIRED_OPENFE_VERSION),
        distribution("gufe", "~=1.13.1"),
        distribution("openff-toolkit", ">=0.16.2,<0.20"),
        distribution("openff-units", "~=0.4.0"),
        distribution("openmm", ">=8.1.2,<8.5,!=8.3"),
        distribution("openmmtools", "~=0.26.0"),
        distribution("openmmforcefields", ">=0.15.1"),
        distribution("rdkit", ">=2024.9.1,<2026.3"),
        distribution("scipy", ">=1.15"),
        distribution("lomap2", "~=3.3.0"),
        distribution("kartograf"),
    )
    mapper = Requirement(
        kind="executable",
        name="caddforge-fep-check",
        arguments=("mapper",),
        timeout_seconds=60,
        versions="~=2.0.0",
        version_pattern=r"kartograf ([0-9.]+)",
        remedy="Activate the matching FEP environment with OpenFE protocol APIs and Kartograf 2.0.x",
    )
    hybrid = tool.name == "rbfe"
    planning = base + (engine + (mapper,) if hybrid else ())
    worker = (
        base
        + engine
        + (
            mapper.model_copy(
                update={
                    "arguments": (tool.name, "forcefield"),
                    "remedy": mapper.remedy
                    + " and openff-forcefields providing openff-2.2.1.offxml",
                }
            ),
        )
        + (
            distribution("pymbar", ">=4"),
            *(
                Requirement(
                    kind="executable",
                    name=name,
                    arguments=("-h",),
                    remedy=f"Install AmberTools with {name} on PATH for AM1-BCC charges",
                )
                for name in ("antechamber", "sqm")
            ),
            distribution("netCDF4"),
            Requirement(
                kind="executable",
                name="openfe",
                versions="==" + REQUIRED_OPENFE_VERSION,
                version_pattern=r"openfe, version ([0-9.]+)",
                timeout_seconds=30,
                remedy="Activate the matching OpenFE environment on PATH",
            ),
        )
    )
    if tool.name == "openfe-abfe":
        import caddforge.host as host

        if getattr(host, "PRODUCER_REVIEW_VERSION", 0):
            planning += (distribution("openmm", ">=8.1.2,<8.5,!=8.3"),)
    if tool.name == "openfe-abfe-extend":
        planning = worker = engine + (
            distribution("pymbar", ">=4"),
            distribution("netCDF4"),
        )
    tool.host_spec = HostSpec(
        requirements=Requirements(planning=planning, local=worker, allocated=worker)
    )

    if tool.name in ("rbfe", "openfe-rbfe-septop", "openfe-abfe"):
        from .portable_network import configure

        configure(tool)
