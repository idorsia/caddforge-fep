"""Hybrid-topology configuration and OpenFE settings validation."""

from __future__ import annotations

import warnings
from copy import deepcopy
from importlib.util import find_spec
from pathlib import Path
from typing import Any, Literal

from caddforge.config import BaseConfig
from ..host_settings import HOST_SCHEMA
from ..portable_network import NetworkSelection
from pydantic import BaseModel, Field, PrivateAttr, model_validator

from ..openfe_abfe.defaults import coerce_setting_value
from ..openfe_abfe.settings_gui import _nullable, _unit, serial
from .affinity import ValidationSettings
from .planner import REQUIRED_OPENFE_VERSION, openfe_runtime
from .proposals import TOPOLOGIES

COMMON = {
    "protocol_repeats": ("Independent repeats per leg", None, 3),
    "simulation_settings.equilibration_length": (
        "Equilibration per window",
        "nanosecond",
        "1.0 nanosecond",
    ),
    "simulation_settings.production_length": (
        "Production per window",
        "nanosecond",
        "5.0 nanosecond",
    ),
    "thermo_settings.temperature": ("Temperature", "kelvin", "298.15 kelvin"),
    "lambda_settings.lambda_windows": ("Lambda windows", None, 11),
}
MANAGED = {"alchemical_settings.explicit_charge_correction"}


class ManualPair(BaseModel):
    source: str
    target: str
    atom_map: dict[int, int] | None = None
    accept_weak: bool = False


ValidationTopology = Literal["automatic", "star", "spanning_tree", "redundant", "lomap"]


class RbfeConfig(BaseConfig):
    """Plan a network or execute a reviewed hybrid topology bundle."""

    _resume_job_id: str | None = PrivateAttr(default=None)

    portable_network: NetworkSelection | None = None
    operation_mode: Literal["plan", "run"] = "run"
    network_bundle: Path | None = Field(None, title="Reviewed network")
    protein_pdb: Path | None = Field(None, title="Prepared receptor (PDB)")
    ligand_sdfs: list[Path] = Field(default_factory=list, title="Ligand poses (SDF)")
    cofactor_sdfs: list[Path] = Field(default_factory=list, title="Cofactors (SDF)")
    input_networks: list[Path] = Field(default_factory=list, title="Networks to merge")
    planning_mode: Literal[
        "automatic", "manual", "star", "spanning_tree", "redundant", "lomap"
    ] = "automatic"
    compare_topologies: bool = False
    validation_sdf: Path | None = Field(None, title="Affinity dataset (SDF)")
    validation_topology: ValidationTopology | None = Field(
        None,
        title="Network shape",
        json_schema_extra={
            "x-advanced": True,
            "x-help": "Automatic compares four layouts. A star connects every compound directly to one central compound.",
            "x-enum-labels": {
                "automatic": "Automatic (compare four topologies)",
                "__null": "Use planning preset",
                **TOPOLOGIES,
            },
        },
    )
    validation: ValidationSettings | None = Field(None, title="Experimental affinity")
    reference: str | None = Field(
        None,
        title="Reference compound",
        description="Optional. Enter its SDF record number, unique name, or ligand ID.",
        json_schema_extra={
            "x-help": "The planner includes this compound and uses it as the baseline for affinity comparisons."
        },
    )
    prioritize_reference_analogue: bool = Field(
        False,
        title="Prioritize a close analogue of the reference",
        description="With a reference, give one ligand slot to the eligible close analogue with the largest measured affinity difference.",
        json_schema_extra={"x-widget": "checkbox"},
    )
    star_hub: str | None = Field(
        None,
        title="Star hub",
        description="Optional. Enter its SDF record number, unique name, or ligand ID.",
        json_schema_extra={
            "x-advanced": True,
            "x-help": "Every compound in a star connects directly to the hub. By default, the planner uses the reference or chooses a hub.",
        },
    )
    proposal_job_id: str | None = None
    manual_pairs: list[ManualPair] = Field(default_factory=list)
    allow_charge_change: bool | None = None
    minimum_mapping_score: float | None = Field(
        None,
        ge=0,
        le=1,
        title="Minimum mapping score",
        json_schema_extra={
            "x-advanced": True,
            "x-help": "The planner filters out atom mappings below this score. Leave blank to use 0.40 for a new network.",
        },
    )
    selected_ligands: list[str] = Field(default_factory=list)
    settings_overrides: dict[str, Any] = Field(
        json_schema_extra=HOST_SCHEMA, default_factory=dict
    )
    complex_padding_nm: float | None = Field(None, gt=0)
    solvent_padding_nm: float | None = Field(None, gt=0)
    salt_molar: float = Field(0.15, ge=0)
    reuse_source_job_ids: list[str] = Field(default_factory=list, max_length=50)

    @property
    def dataset_topology(self) -> ValidationTopology | Literal["manual"]:
        """Use the dataset-specific selection or the legacy planning mode."""
        return self.validation_topology or self.planning_mode

    @model_validator(mode="after")
    def validate_inputs(self) -> RbfeConfig:
        if self.prioritize_reference_analogue and (
            self.validation_sdf is None or not (self.reference or "").strip()
        ):
            raise ValueError(
                "Choose an affinity dataset and enter a reference compound to prioritize a close analogue"
            )
        if self.validation_sdf is not None:
            if (
                self.operation_mode != "plan"
                or not self.protein_pdb
                or self.validation is None
            ):
                raise ValueError(
                    "Dataset planning requires a prepared receptor and experimental affinity settings"
                )
            if (
                self.network_bundle
                or self.ligand_sdfs
                or self.input_networks
                or self.manual_pairs
            ):
                raise ValueError("Start a new plan for an affinity dataset")
            if self.dataset_topology == "manual":
                raise ValueError(
                    "Choose an automatic topology to plan an affinity dataset"
                )
        if self.operation_mode == "run" and not self.network_bundle:
            raise ValueError("Save or supply a reviewed network bundle before running")
        if self.operation_mode == "plan" and not (
            self.network_bundle
            or self.input_networks
            or (self.protein_pdb and (self.ligand_sdfs or self.validation_sdf))
        ):
            raise ValueError("Supply prepared structures or an existing network")
        if self.distribution.enabled:
            raise ValueError("RBFE already schedules native edge, leg and repeat tasks")
        return self

    @classmethod
    def example_dict(cls) -> dict[str, Any]:
        example = cls(network_bundle=Path("reviewed-rbfe.zip")).model_dump(mode="json")
        example.update(
            protein_pdb="prepared-receptor.pdb",
            ligand_sdfs=["ligands.sdf"],
            cofactor_sdfs=["cofactor.sdf"],
            input_networks=["existing.zip"],
            manual_pairs=[
                {
                    "source": "Ligand A",
                    "target": "Ligand B",
                    "atom_map": None,
                    "accept_weak": False,
                }
            ],
            settings_overrides={"simulation_settings.production_length": "5 ns"},
            selected_ligands=["Ligand A"],
            validation=ValidationSettings(affinity_field="Affinity").model_dump(
                mode="json"
            ),
        )
        return example


def protocol_class():
    openfe_runtime()
    from openfe.protocols.openmm_rfe import RelativeHybridTopologyProtocol

    return RelativeHybridTopologyProtocol


def repeat_count(overrides: dict) -> int:
    value = overrides.get("protocol_repeats", 3)
    if isinstance(value, bool) or not isinstance(value, int) or not 1 <= value <= 20:
        raise ValueError("Independent repeats per leg must be an integer from 1 to 20")
    return value


def native_settings(
    overrides: dict, *, leg: str | None = None, charged: bool = False, padding=None
):
    from openff.units import unit

    settings = protocol_class().default_settings()
    if leg == "complex":
        settings.solvation_settings.solvent_padding = 1 * unit.nanometer
    if charged:
        settings.alchemical_settings.explicit_charge_correction = True
        settings.simulation_settings.production_length = 20 * unit.nanosecond
        settings.simulation_settings.n_replicas = 22
        settings.lambda_settings.lambda_windows = 22
    values = dict(overrides)
    repeat_count(values)
    windows, replicas = (
        "lambda_settings.lambda_windows",
        "simulation_settings.n_replicas",
    )
    if windows in values or replicas in values:
        if windows not in values:
            values[windows] = values[replicas]
        values.setdefault(replicas, values[windows])
        if values[windows] != values[replicas]:
            raise ValueError("Lambda windows and replicas must match")
        if charged:
            values[windows] = values[replicas] = max(22, values[windows])
    for key, value in values.items():
        if key in MANAGED:
            raise ValueError("Charge correction is controlled by the reviewed network")
        names = key.split(".")
        model = settings
        for name in names[:-1]:
            if name not in type(model).model_fields:
                raise ValueError(f"Unknown native setting {key}")
            model = getattr(model, name)
        if names[-1] not in type(model).model_fields:
            raise ValueError(f"Unknown native setting {key}")
        # Revalidate all values below, including fields whose models don't validate assignments.
        setattr(model, names[-1], coerce_setting_value(value, unit))
    if charged:
        settings.simulation_settings.production_length = max(
            20 * unit.nanosecond, settings.simulation_settings.production_length
        )
    if padding is not None:
        settings.solvation_settings.solvent_padding = padding * unit.nanometer
    validated = type(settings).model_validate(settings.model_dump())
    output = validated.output_settings
    for key in (
        "output_filename",
        "output_structure",
        "checkpoint_storage_filename",
        "forcefield_cache",
    ):
        value = getattr(output, key)
        if value is not None and (
            not value or Path(value).name != value or value in {".", ".."}
        ):
            raise ValueError(f"{key} must be a filename contained in the run directory")
    return validated


def _label(path: str) -> str:
    if path in COMMON:
        return COMMON[path][0]
    return path.split(".")[-1].replace("_", " ").capitalize()


def describe(data: dict[str, Any]) -> dict[str, Any]:
    overrides = data.get("settings_overrides") or {}
    records: list[dict] = []
    notes = []
    source = "installed"
    if find_spec("openfe") is None:
        source = "reference"
        notes.append(
            f"OpenFE {REQUIRED_OPENFE_VERSION} reference defaults. Native validation requires the OpenFE environment."
        )
        for path, (label, unit, default) in COMMON.items():
            value = overrides.get(path, default)
            records.append(
                {
                    "path": path,
                    "label": label,
                    "group": "Simulation",
                    "unit": unit,
                    "schema": {"type": "number" if unit else "integer"},
                    "value": value,
                    "default": default,
                    "changed": value != default,
                    "common": True,
                }
            )
    else:
        baseline = native_settings({})
        try:
            current = native_settings(overrides)
        except (ValueError, TypeError, AttributeError) as error:
            notes.append(str(error))
            current = baseline

        def walk(model, effective, prefix=""):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                schema = type(model).model_json_schema()
            for name, field in type(model).model_fields.items():
                value, actual = getattr(model, name), getattr(effective, name)
                path = f"{prefix}.{name}" if prefix else name
                if hasattr(type(value), "model_fields"):
                    walk(value, actual, path)
                    continue
                if path in MANAGED or path == "simulation_settings.n_replicas":
                    continue
                unit = (
                    str(value.u)
                    if hasattr(value, "u")
                    else _unit(field.rebuild_annotation())
                )
                definition = deepcopy(schema.get("properties", {}).get(name, {}))
                definition["$defs"] = schema.get("$defs", {})
                if unit:
                    shape = {"type": "number"}
                    for _ in range({"box_vectors": 2, "box_size": 1}.get(name, 0)):
                        shape = {
                            "type": "array",
                            "items": shape,
                            "minItems": 3,
                            "maxItems": 3,
                        }
                    definition = (
                        {"anyOf": [shape, {"type": "null"}]}
                        if _nullable(field.annotation)
                        else shape
                    )
                default, actual = serial(value), overrides.get(path, serial(actual))
                records.append(
                    {
                        "path": path,
                        "label": _label(path),
                        "group": path.split(".")[0]
                        .replace("_settings", "")
                        .replace("_", " ")
                        .capitalize(),
                        "unit": unit,
                        "schema": definition,
                        "value": actual,
                        "default": default,
                        "changed": actual != default,
                        "common": path in COMMON,
                        "description": field.description,
                    }
                )

        walk(baseline, current)
    return {
        "version": 1,
        "engine_name": "OpenFE",
        "engine_version": REQUIRED_OPENFE_VERSION,
        "source": source,
        "warnings": notes,
        "fields": records,
    }
