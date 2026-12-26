"""Pure SepTop settings model shared by review and native preparation."""

from __future__ import annotations

from importlib.util import find_spec
from importlib.metadata import version
from typing import Any

from ..openfe_abfe.defaults import apply_settings_overrides
from ..openfe_abfe.settings_gui import model_catalogue, serial
from ..openfe_rbfe.planner import REQUIRED_OPENFE_VERSION

LEGS = ("complex", "solvent")
LAMBDAS = tuple(
    f"lambda_{kind}_{ligand}"
    for kind in ("elec", "vdw", "restraints")
    for ligand in ("A", "B")
)


def native_settings(data: dict[str, Any]) -> Any:
    """Apply the standalone precedence and validate both six-column schedules."""
    from openfe.protocols.openmm_septop import SepTopProtocol
    from openff.units import unit

    settings = SepTopProtocol.default_settings()
    if data.get("protocol_repeats") is not None:
        settings.protocol_repeats = data["protocol_repeats"]
    apply_settings_overrides(settings, data.get("settings_overrides") or {}, unit)
    for leg in LEGS:
        schedule = getattr(settings, leg + "_lambda_settings")
        simulation = getattr(settings, leg + "_simulation_settings")
        if any(len(getattr(schedule, key)) != simulation.n_replicas for key in LAMBDAS):
            raise ValueError(f"Match all {leg} lambda columns to its replica count")
        SepTopProtocol._validate_lambda_schedule(schedule, simulation)
    return settings


def validate(data: dict[str, Any], **kwargs: Any) -> dict[str, Any]:
    """Validate settings before charge generation when the engine is installed."""
    if find_spec("openfe") is not None:
        try:
            native_settings(data)
        except (TypeError, AttributeError, ImportError) as exc:
            raise ValueError("Check installed SepTop settings") from exc
    return data


def describe(data: dict[str, Any]) -> dict[str, Any]:
    """Use only a repeat-count reference without OpenFE."""
    if find_spec("openfe") is None:
        value = (data.get("settings_overrides") or {}).get(
            "protocol_repeats", data.get("protocol_repeats") or 3
        )
        return dict(
            version=1,
            engine_name="OpenFE",
            engine_version=REQUIRED_OPENFE_VERSION,
            source="reference",
            warnings=[
                "Only the reference repeat count is available. Activate OpenFE to edit and validate native settings."
            ],
            fields=[
                dict(
                    path="protocol_repeats",
                    label="Independent repeats per leg",
                    group="Simulation",
                    schema={"type": "integer", "minimum": 1},
                    unit=None,
                    value=value,
                    default=3,
                    changed=value != 3,
                    common=True,
                )
            ],
        )
    baseline = native_settings({})
    catalog = model_catalogue(baseline, baseline.protocol_repeats)
    try:
        current = native_settings(data)
    except (TypeError, ValueError, AttributeError):
        current = baseline
        catalog["warnings"].append("Correct the invalid SepTop settings before review.")
    for field in catalog["fields"]:
        key = field["path"]
        value = current
        for part in key.split("."):
            value = getattr(value, part)
        field["value"] = (data.get("settings_overrides") or {}).get(key, serial(value))
        field["changed"] = field["value"] != field["default"]
    catalog["schedules"] = [
        dict(
            title=leg.capitalize() + " lambda schedule",
            fields=[leg + "_lambda_settings." + name for name in LAMBDAS],
            count_field=leg + "_simulation_settings.n_replicas",
        )
        for leg in LEGS
    ]
    return catalog


def review(config: Any) -> dict[str, Any]:
    """Separate publication from execution in scientific review."""
    catalog = describe(config.model_dump(mode="json"))
    values = {item["path"]: item["value"] for item in catalog["fields"]}
    return {
        "rows": {
            "Operation": config.operation_mode,
            "OpenFE settings version": catalog["engine_version"],
            "Settings source": catalog["source"],
            "Independent repeats per leg": values["protocol_repeats"],
            **{
                leg.capitalize() + " lambda replicas": values.get(
                    leg + "_simulation_settings.n_replicas", "Unavailable"
                )
                for leg in LEGS
            },
        },
        "warnings": catalog["warnings"]
        + [
            "A plan contains no sampling. Repeat spread does not establish convergence."
        ],
    }


def check_worker(job: Any) -> None:
    expected = job.metadata.get("settings_versions", {}).get("settings_overrides")
    if expected and version("openfe") != expected:
        raise ValueError(
            "Reviewed SepTop settings version changed. Review the protocol again."
        )
