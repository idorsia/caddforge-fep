"""Default settings and setting application for OpenFE ABFE protocols."""

from __future__ import annotations

from collections.abc import Mapping
from copy import deepcopy
from typing import Any


DEFAULT_PROTOCOL_REPEATS = 1


def default_settings_overrides() -> dict[str, Any]:
    """Return independent copies of the default ABFE dot-path settings."""
    return {
        "complex_simulation_settings.real_time_analysis_interval": "10 picosecond",
        "complex_equil_simulation_settings.equilibration_length": "0.2 nanosecond",
        "complex_equil_simulation_settings.production_length": "0.5 nanosecond",
        "complex_equil_simulation_settings.equilibration_length_nvt": "0.10 nanosecond",
        "complex_simulation_settings.equilibration_length": "0.2 nanosecond",
        "complex_simulation_settings.production_length": "2.0 nanosecond",
        "complex_simulation_settings.n_replicas": 68,
        "solvent_equil_simulation_settings.equilibration_length": "0.1 nanosecond",
        "solvent_equil_simulation_settings.production_length": "0.5 nanosecond",
        "solvent_equil_simulation_settings.equilibration_length_nvt": "0.05 nanosecond",
        "solvent_simulation_settings.equilibration_length": "0.1 nanosecond",
        "solvent_simulation_settings.production_length": "1 nanosecond",
        "solvent_simulation_settings.real_time_analysis_interval": "10 picosecond",
        "solvent_simulation_settings.n_replicas": 60,
        "engine_settings.compute_platform": "CUDA",
        "complex_lambda_settings.lambda_elec": [
            0, 0.05, 0.1, 0.14, 0.19, 0.24, 0.29, 0.33, 0.38, 0.43, 0.48, 0.52, 0.57, 0.62,
            0.67, 0.71, 0.76, 0.81, 0.86, 0.9, 0.95, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
            1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
            1, 1, 1, 1, 1, 1,
        ],
        "complex_lambda_settings.lambda_vdw": [
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0.06, 0.12,
            0.18, 0.24, 0.28, 0.32, 0.36, 0.4, 0.44, 0.48, 0.52, 0.56, 0.6, 0.62, 0.64, 0.66,
            0.68, 0.69, 0.7, 0.71, 0.72, 0.73, 0.74, 0.75, 0.76, 0.77, 0.78, 0.79, 0.8, 0.81,
            0.82, 0.83, 0.83, 0.84, 0.85, 0.86, 0.87, 0.88, 0.89, 0.9, 0.91, 0.92, 0.94, 0.96,
            0.98, 1,
        ],
        "complex_lambda_settings.lambda_restraints": [
            0, 0, 0, 0.01, 0.01, 0.02, 0.03, 0.04, 0.06, 0.07, 0.09, 0.11, 0.13, 0.16, 0.18,
            0.21, 0.24, 0.27, 0.3, 0.33, 0.37, 0.4, 0.44, 0.49, 0.53, 0.57, 0.62, 0.67, 0.72,
            0.77, 0.83, 0.88, 0.94, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
            1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
        ],
        "solvent_lambda_settings.lambda_elec": [
            0, 0.01, 0.02, 0.03, 0.04, 0.07, 0.09, 0.11, 0.13, 0.15, 0.17, 0.22, 0.26, 0.3,
            0.35, 0.39, 0.43, 0.48, 0.52, 0.57, 0.61, 0.65, 0.7, 0.74, 0.78, 0.83, 0.87, 0.91,
            0.96, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1,
            1, 1, 1, 1, 1, 1,
        ],
        "solvent_lambda_settings.lambda_vdw": [
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0.1, 0.18, 0.26, 0.32, 0.38, 0.42, 0.46, 0.5, 0.53, 0.56, 0.59, 0.62,
            0.65, 0.68, 0.71, 0.74, 0.76, 0.78, 0.8, 0.81, 0.83, 0.84, 0.86, 0.88, 0.9, 0.92,
            0.94, 0.96, 0.98, 1,
        ],
        "solvent_lambda_settings.lambda_restraints": [
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
            0, 0, 0, 0, 0, 0,
        ],
    }


def coerce_setting_value(value: Any, unit_module: Any) -> Any:
    """Convert a '<number> <unit>' string into an OpenFF quantity when possible."""
    if isinstance(value, str):
        parts = value.split()
        if len(parts) == 2:
            number, unit_name = parts
            try:
                unit_obj = getattr(unit_module, unit_name)
            except AttributeError:
                return value
            try:
                return float(number) * unit_obj
            except ValueError:
                return value
    return value


def apply_settings_overrides(
    settings: Any,
    overrides: Mapping[str, Any],
    unit_module: Any,
) -> None:
    """Apply dot-path values, rejecting unknown settings and converting units."""
    for path, value in overrides.items():
        segments = path.split(".")
        target = settings
        for segment in segments[:-1]:
            if not hasattr(target, segment):
                raise ValueError(f"Unknown settings path segment '{segment}' in '{path}'.")
            target = getattr(target, segment)
        final_attr = segments[-1]
        if not hasattr(target, final_attr):
            raise ValueError(f"Unknown settings attribute '{final_attr}' in '{path}'.")
        setattr(target, final_attr, coerce_setting_value(deepcopy(value), unit_module))


def configure_protocol_settings(
    settings: Any,
    unit_module: Any,
    *,
    protocol_repeats: int | None = DEFAULT_PROTOCOL_REPEATS,
    overrides: Mapping[str, Any] | None = None,
) -> None:
    """Apply ABFE defaults, then explicit overrides, to a fresh OpenFE settings object."""
    effective = default_settings_overrides()
    effective.update(overrides or {})
    if protocol_repeats is not None:
        settings.protocol_repeats = protocol_repeats
    apply_settings_overrides(settings, effective, unit_module)
