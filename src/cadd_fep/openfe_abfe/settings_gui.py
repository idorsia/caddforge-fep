"""Version-aware ABFE settings descriptions; no systems or dynamics are created."""

from __future__ import annotations

import json
import warnings
from copy import deepcopy
from functools import lru_cache
from importlib.metadata import version
from pathlib import Path
from typing import TYPE_CHECKING, Any, get_args

from .defaults import DEFAULT_PROTOCOL_REPEATS, configure_protocol_settings

if TYPE_CHECKING:
    from .workflow import OpenfeAbfeConfig

COMMON = {
    "protocol_repeats",
    "complex_simulation_settings.production_length",
    "solvent_simulation_settings.production_length",
    "thermo_settings.temperature",
}
LABELS = {
    "complex": "Complex",
    "solvent": "Solvent",
    "equil": "pre-equilibration",
    "simulation": "simulation",
    "output": "output",
    "thermo": "Thermodynamics",
    "forcefield": "Force fields",
    "engine": "Engine",
    "integrator": "Integrator",
    "restraint": "Restraints",
    "alchemical": "Alchemical",
    "partial_charge": "Charge assignment",
}
HELP = {
    "protocol_repeats": "Independent complex and solvent repeats. This is separate from the number of lambda replicas.",
    "n_replicas": "Must match all three lambda schedule lengths for this leg. Editing the lambda table updates the count explicitly.",
    "production_length": "Duration per simulation or lambda replica, for each independent repeat.",
    "equilibration_length": "Equilibration before this stage's production sampling.",
    "equilibration_length_nvt": "Constant-volume equilibration in the pre-equilibration stage.",
    "real_time_analysis_interval": "How often OpenFE performs online analysis during alchemical production. This is separate from progress reporting.",
    "early_termination_target_error": "Native OpenFE early-termination error target; zero disables convergence-based early termination.",
    "forcefields": "Bundled XML names or accessible server paths. Local Include dependencies are retained and staged together.",
}


def native_settings(data: dict[str, Any]) -> Any:
    """Apply the exact existing precedence to a fresh native settings object."""
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
    from openff.units import unit

    settings = AbsoluteBindingProtocol.default_settings()
    settings.restraint_settings.host_min_distance = (
        data.get("host_min_distance_nm", 0.5) * unit.nanometer
    )
    settings.restraint_settings.host_max_distance = (
        data.get("host_max_distance_nm", 1.5) * unit.nanometer
    )
    configure_protocol_settings(
        settings,
        unit,
        protocol_repeats=data.get("protocol_repeats", DEFAULT_PROTOCOL_REPEATS),
        overrides=data.get("settings_overrides"),
    )
    # These are native, pure cross-setting checks; no DAG or system is constructed.
    validate = getattr(AbsoluteBindingProtocol, "_validate_lambda_schedule", None)
    if validate:
        for leg in ("complex", "solvent"):
            validate(
                getattr(settings, leg + "_lambda_settings"),
                getattr(settings, leg + "_simulation_settings"),
            )
    return settings


def _unit(annotation: Any) -> str | None:
    direct = getattr(getattr(annotation, "func", None), "keywords", {}).get("unit")
    if direct:
        return str(direct)
    for item in getattr(annotation, "metadata", ()):
        value = getattr(getattr(item, "func", None), "keywords", {}).get("unit")
        if value:
            return str(value)
    for item in get_args(annotation):
        found = _unit(item)
        if found:
            return found
    return None


def _nullable(annotation: Any) -> bool:
    return annotation is type(None) or any(
        _nullable(item) for item in get_args(annotation)
    )


def serial(value: Any) -> Any:
    if hasattr(value, "m") and hasattr(value, "u"):
        if hasattr(value.m, "tolist") and value.m.ndim:
            return {"val": value.m.tolist(), "unit": str(value.u)}
        return f"{value.m} {value.u}"
    if hasattr(value, "tolist"):
        return value.tolist()
    if isinstance(value, Path):
        return str(value)
    if isinstance(value, (list, tuple)):
        return [serial(v) for v in value]
    if isinstance(value, dict):
        return {str(k): serial(v) for k, v in value.items()}
    return value


def _group(name: str) -> str:
    if name in ("complex_simulation_settings", "solvent_simulation_settings"):
        return name.split("_")[0].capitalize() + " alchemical sampling"
    if name in (
        "complex_equil_simulation_settings",
        "solvent_equil_simulation_settings",
    ):
        return name.split("_")[0].capitalize() + " pre-equilibration"
    return " ".join(
        LABELS.get(part, part.capitalize())
        for part in name.removesuffix("_settings").split("_")
    )


@lru_cache(maxsize=1)
def _catalogue() -> dict[str, Any]:
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol

    return model_catalogue(
        native_settings({}), AbsoluteBindingProtocol.default_settings().protocol_repeats
    )


def model_catalogue(baseline: Any, native_repeats: int) -> dict[str, Any]:
    """Describe installed protocol fields without constructing simulation systems."""
    fields = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        schema = type(baseline).model_json_schema()

    def walk(model: Any, prefix: str = "") -> None:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            local = type(model).model_json_schema()
        for name, field in type(model).model_fields.items():
            value = getattr(model, name)
            path = f"{prefix}.{name}" if prefix else name
            if hasattr(type(value), "model_fields"):
                walk(value, path)
                continue
            definition = deepcopy(local.get("properties", {}).get(name, {}))
            definition["$defs"] = local.get("$defs", {})
            quantity_unit = (
                str(value.u)
                if hasattr(value, "u")
                else _unit(field.rebuild_annotation())
            )
            if quantity_unit:
                definition = (
                    {"anyOf": [{"type": "number"}, {"type": "null"}]}
                    if value is None or _nullable(field.annotation)
                    else {"type": "number"}
                )
                if name in {"box_size", "box_vectors"}:
                    item = {"type": "number"}
                    for _ in range(2 if name == "box_vectors" else 1):
                        item = {
                            "type": "array",
                            "items": item,
                            "minItems": 3,
                            "maxItems": 3,
                        }
                    definition = {"anyOf": [item, {"type": "null"}]}
            group = path.split(".")[0]
            common = path in COMMON
            label = {
                "protocol_repeats": "Independent repeats per leg",
                "n_replicas": "Lambda replicas",
                "lambda_elec": "Electrostatics (λ)",
                "lambda_vdw": "van der Waals (λ)",
                "lambda_restraints": "Restraints (λ)",
            }.get(name, name.replace("_", " ").capitalize())
            if path in COMMON and name == "production_length":
                label = group.split("_")[0].capitalize() + " production per replica"
            fields.append(
                {
                    "path": path,
                    "label": label,
                    "group": _group(group),
                    "schema": definition,
                    "unit": quantity_unit,
                    "default": serial(value),
                    "common": common,
                    "description": field.description or HELP.get(name, ""),
                }
            )

    walk(baseline)
    return {
        "version": 1,
        "engine_name": "OpenFE",
        "engine_version": version("openfe"),
        "native_protocol_repeats": native_repeats,
        "source": "installed",
        "fields": fields,
        "schema": schema,
        "warnings": [],
    }


def _draft_values(data: dict[str, Any], catalog: dict[str, Any]) -> dict[str, Any]:
    values = dict(data.get("settings_overrides") or {})
    requested = data.get("protocol_repeats", DEFAULT_PROTOCOL_REPEATS)
    values.setdefault(
        "protocol_repeats",
        catalog["native_protocol_repeats"] if requested is None else requested,
    )
    values.setdefault(
        "restraint_settings.host_min_distance",
        f"{data.get('host_min_distance_nm', 0.5)} nanometer",
    )
    values.setdefault(
        "restraint_settings.host_max_distance",
        f"{data.get('host_max_distance_nm', 1.5)} nanometer",
    )
    return values


def describe(data: dict[str, Any]) -> dict[str, Any]:
    """Installed models take precedence; a reference is used only when absent."""
    try:
        import openfe  # noqa: F401
    except ModuleNotFoundError as error:
        if error.name != "openfe":
            raise ValueError(f"Installed OpenFE cannot load: {error}") from error
        catalog = json.loads(
            Path(__file__).with_name("settings_reference.json").read_text()
        )
        catalog["source"] = "reference"
        catalog["warnings"] = [
            "OpenFE is absent on this server. Reference settings are shown; full native validation is deferred to the worker, which must match the reviewed version."
        ]
        values = _draft_values(data, catalog)
    else:
        catalog = deepcopy(_catalogue())
        try:
            settings = native_settings(data)
        except (ValueError, TypeError, AttributeError) as error:
            settings = None
            catalog["warnings"].append(
                "Current protocol settings are invalid: "
                + str(error)
                + ". Correct these settings before submitting."
            )
        values = _draft_values(data, catalog)

        def flatten(model: Any, prefix: str = "") -> None:
            for name in type(model).model_fields:
                value = getattr(model, name)
                path = f"{prefix}.{name}" if prefix else name
                if hasattr(type(value), "model_fields"):
                    flatten(value, path)
                else:
                    values[path] = serial(value)

        if settings is not None:
            flatten(settings)
    known = {field["path"] for field in catalog["fields"]}
    for field in catalog["fields"]:
        field["value"] = values.get(field["path"], field["default"])
        field["changed"] = field["value"] != field["default"]
    for path, value in (data.get("settings_overrides") or {}).items():
        if path not in known:
            catalog["fields"].append(
                {
                    "path": path,
                    "label": path,
                    "group": "Custom settings",
                    "schema": {},
                    "unit": None,
                    "value": value,
                    "default": None,
                    "changed": True,
                    "common": False,
                }
            )
    catalog["schedules"] = [
        {
            "title": leg.capitalize() + " lambda schedule",
            "fields": [
                leg + "_lambda_settings." + name
                for name in ["lambda_elec", "lambda_vdw", "lambda_restraints"]
            ],
            "count_field": leg + "_simulation_settings.n_replicas",
        }
        for leg in ["complex", "solvent"]
    ]
    catalog["warnings"] += [
        "Independent protocol repeats are distinct from lambda replicas. A single repeat cannot establish between-repeat reproducibility."
    ]
    return catalog


def validate_config(data: dict[str, Any], **kwargs: Any) -> dict[str, Any]:
    """Use native validation when present; retain the original configuration values."""
    try:
        import openfe  # noqa: F401
    except ModuleNotFoundError as error:
        if error.name != "openfe":
            raise ValueError(str(error)) from error
    else:
        try:
            native_settings(data)
        except Exception as error:
            raise ValueError(f"Protocol settings: {error}") from error
    return data


def review(config: OpenfeAbfeConfig) -> dict[str, Any]:
    catalog = describe(config.model_dump(mode="json"))
    values = {f["path"]: f["value"] for f in catalog["fields"]}
    rows = {
        "Operation": "Prepare and run"
        if config.run_quickrun
        else "Prepare transformations only",
        "OpenFE settings version": catalog["engine_version"],
        "Settings source": catalog["source"],
        "Independent repeats per leg": values["protocol_repeats"],
        "Complex lambda replicas": values["complex_simulation_settings.n_replicas"],
        "Solvent lambda replicas": values["solvent_simulation_settings.n_replicas"],
    }
    for leg in ("complex", "solvent"):
        for phase in ("equil_simulation_settings", "simulation_settings"):
            title = leg.capitalize() + (
                " pre-equilibration" if phase.startswith("equil") else " alchemical"
            )
            for name in ("equilibration_length", "production_length"):
                rows[title + " " + name.replace("_", " ")] = values[
                    leg + "_" + phase + "." + name
                ]
    rows["Temperature"] = values["thermo_settings.temperature"]
    for field in catalog["fields"]:
        if field["changed"]:
            value = field["value"]
            rows["Override: " + field["path"]] = (
                f"{len(value)} values (review in Method)"
                if isinstance(value, list)
                else "Disabled / null"
                if value is None
                else value
            )
    return {"rows": rows, "warnings": catalog["warnings"]}
