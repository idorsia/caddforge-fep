"""Client-editable native settings, excluding paths and execution hooks."""

from __future__ import annotations

import math
import re
from typing import Any

KEYS = (
    r"^(?:protocol_repeats|thermo_settings\.temperature|engine_settings\.compute_platform|"
    r"(?:complex_|solvent_)?(?:equil_)?simulation_settings\.(?:production_length|equilibration_length|equilibration_length_nvt|n_replicas|real_time_analysis_interval)|"
    r"(?:complex_|solvent_)?lambda_settings\.lambda_(?:windows|(?:elec|vdw|restraints)(?:_A|_B)?))$"
)
TIME = r"^[0-9.eE+-]+ (?:femto|pico|nano|micro)?second$"
TEMPERATURE = r"^[0-9.eE+-]+ kelvin$"
PLATFORMS = ("CPU", "CUDA", "OpenCL", "Reference")
HOST_SCHEMA = {
    "x-caddforge-host-overrides": {
        "type": "object",
        "propertyNames": {"pattern": KEYS},
        "additionalProperties": {
            "anyOf": [
                {"type": "number"},
                {"type": "null"},
                {"type": "array", "items": {"type": "number"}},
                {"type": "string", "pattern": TIME},
                {"type": "string", "pattern": TEMPERATURE},
                {"enum": list(PLATFORMS)},
            ]
        },
        "description": "Use matching native settings fields only. Supply quantities with explicit units. Native constraints and nullability apply.",
    }
}


def validate_overrides(settings: dict[str, Any]) -> None:
    """Restrict untrusted overrides before any native setting is assigned."""
    values = settings.get("settings_overrides", {})
    if not isinstance(values, dict):
        raise ValueError("Expected protocol settings")
    for key, value in values.items():
        if not re.fullmatch(KEYS, key):
            raise ValueError("Unsupported portable protocol setting")
        if value is None and key.endswith("real_time_analysis_interval"):
            continue
        if key == "engine_settings.compute_platform":
            if value not in PLATFORMS:
                raise ValueError("Select a native OpenMM platform")
        elif key.endswith(("length", "length_nvt", "interval", "temperature")):
            temperature = key.endswith("temperature")
            if not isinstance(value, str) or not re.fullmatch(
                TEMPERATURE if temperature else TIME, value
            ):
                raise ValueError("Use explicit native time or temperature units")
            magnitude = float(value.split()[0])
            if (
                not math.isfinite(magnitude)
                or magnitude < 0
                or (
                    magnitude == 0
                    and (temperature or key.endswith("production_length"))
                )
            ):
                raise ValueError("Invalid protocol quantity")
        elif ".lambda_" in key and not key.endswith("windows"):
            if (
                not isinstance(value, list)
                or not value
                or not all(type(v) in (int, float) and 0 <= v <= 1 for v in value)
            ):
                raise ValueError("Expected a lambda column")
        elif type(value) is not int or value < 1:
            raise ValueError("Expected a positive count")


def validate_host_settings(settings: dict[str, Any]) -> None:
    """Report portable errors against the setting, preserving the input identity."""
    from pydantic import ValidationError
    from pydantic_core import PydanticCustomError

    values = settings.get("settings_overrides", {})
    if not isinstance(values, dict):
        values = {"": None}
    for key, value in values.items():
        try:
            validate_overrides({"settings_overrides": {key: value}})
        except (ValueError, TypeError, OverflowError) as exc:
            raise ValidationError.from_exception_data(
                "Protocol",
                [
                    {
                        "type": PydanticCustomError(
                            "invalid_setting", "Check protocol units and values"
                        ),
                        "loc": ("settings_overrides", key)
                        if key
                        else ("settings_overrides",),
                        "input": None,
                    }
                ],
            ) from exc
