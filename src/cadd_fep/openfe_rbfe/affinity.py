"""Experimental affinity metadata and bounded validation dataset input."""

from __future__ import annotations

import math
from pathlib import Path
from typing import BinaryIO, Literal

from caddforge.core.compression import smart_open
from pydantic import BaseModel, Field, FiniteFloat, model_validator

AffinityKind = Literal["dG", "Kd", "Ki", "pKd", "pKi", "IC50", "pIC50"]
ENERGY_UNITS = {"kcal/mol": 1.0, "kJ/mol": 1 / 4.184}
CONCENTRATION_UNITS = {"M": 1.0, "mM": 1e-3, "uM": 1e-6, "nM": 1e-9, "pM": 1e-12}
MAX_RECORDS = 10_000
MAX_DATASET_BYTES = 128 * 1024 * 1024


class ValidationSettings(BaseModel):
    """Describe one comparable set of experimental measurements."""

    affinity_field: str = Field(
        min_length=1,
        max_length=200,
        title="SDF affinity property",
        description="Enter the property name exactly as it appears in the SDF.",
    )
    assay_label: str | None = Field(
        None,
        max_length=200,
        title="Assay label (optional)",
        json_schema_extra={"x-advanced": True},
    )
    measurement: AffinityKind = Field("Kd", title="Measurement type")
    unit: Literal["kcal/mol", "kJ/mol", "M", "mM", "uM", "nM", "pM", "unitless"] = (
        Field("nM", description="Use unitless for pKd, pKi, and pIC50.")
    )
    temperature_kelvin: FiniteFloat = Field(
        298.15,
        gt=0,
        title="Conversion temperature (K)",
        json_schema_extra={"x-advanced": True},
    )
    ligand_budget: int = Field(24, ge=2, le=500, title="Maximum compounds")
    transformation_budget: int = Field(
        36,
        ge=1,
        le=2000,
        title="Maximum compound comparisons",
        json_schema_extra={
            "x-help": "Each direct comparison requires simulations in both the receptor and solvent."
        },
    )
    affinity_bins: int = Field(
        5,
        ge=2,
        le=20,
        title="Affinity bands",
        json_schema_extra={
            "x-advanced": True,
            "x-help": "The planner divides the measured affinity range into equal bands and tries to select compounds across them.",
        },
    )
    max_closure_cycle: int = Field(
        5,
        ge=3,
        le=20,
        title="Maximum cycle length",
        json_schema_extra={
            "x-advanced": True,
            "x-help": "A cycle gives a second route for checking consistency. This limits the number of comparisons in a newly added cycle.",
        },
    )

    @model_validator(mode="after")
    def validate_unit(self) -> ValidationSettings:
        units = (
            ENERGY_UNITS
            if self.measurement == "dG"
            else {"unitless": 1}
            if self.measurement.startswith("p")
            else CONCENTRATION_UNITS
        )
        if self.unit not in units:
            raise ValueError(f"{self.measurement} requires one of: {', '.join(units)}")
        return self

    def energy(self, raw: str) -> float:
        value = float(raw)
        if not math.isfinite(value):
            raise ValueError("Affinity must be finite")
        if self.measurement == "dG":
            return value * ENERGY_UNITS[self.unit]
        rt = 0.00198720425864083 * self.temperature_kelvin
        if self.measurement.startswith("p"):
            return -rt * math.log(10) * value
        if value <= 0:
            raise ValueError("Affinity concentration must be positive")
        return rt * (math.log(value) + math.log(CONCENTRATION_UNITS[self.unit]))


class Affinity(BaseModel):
    raw: str = Field(max_length=200)
    dg: FiniteFloat


class LimitedReader:
    def __init__(self, stream: BinaryIO):
        self.stream = stream
        self.remaining = MAX_DATASET_BYTES

    def read(self, size: int = -1) -> bytes:
        limit = self.remaining + 1
        data = self.stream.read(limit if size < 0 else min(size, limit))
        self.remaining -= len(data)
        if self.remaining < 0:
            raise ValueError("Affinity dataset exceeds 128 MiB of decoded input")
        return data


def read_dataset(path: Path, settings: ValidationSettings):
    """Return prepared poses and per-record validation evidence."""
    from rdkit import Chem

    from .network import ligand_from_mol

    poses, report = [], []
    with smart_open(path, "rb") as handle:
        reader = LimitedReader(handle)
        supplier = Chem.ForwardSDMolSupplier(reader, removeHs=False)
        for index, mol in enumerate(supplier, 1):
            if index > MAX_RECORDS:
                raise ValueError(
                    f"Affinity datasets support up to {MAX_RECORDS:,} records"
                )
            name = (
                mol.GetProp("_Name").strip()
                if mol is not None and mol.HasProp("_Name")
                else ""
            )
            name = name or f"{path.stem} {index}"
            row = {"record": index, "ligand": name, "affinity": "", "status": ""}
            report.append(row)
            try:
                node = ligand_from_mol(mol, name, path.name, index)
            except (ValueError, RuntimeError) as error:
                row["status"] = str(error)
                continue
            row["ligand_id"] = node.ligand_id
            raw = (
                mol.GetProp(settings.affinity_field).strip()
                if mol.HasProp(settings.affinity_field)
                else ""
            )
            row["affinity"] = raw[:200]
            if not raw:
                row["status"] = "Missing affinity"
            elif raw.startswith(("<", ">", "≤", "≥")):
                row["status"] = "Censored affinity"
            else:
                try:
                    node.affinity = Affinity(raw=raw, dg=settings.energy(raw))
                except ValueError:
                    row["status"] = "Invalid affinity"
                else:
                    row["status"] = "Eligible"
            poses.append(node)
    return poses, report
