"""Review paired inputs and publish complete native diagnostics for Host consumers."""

from __future__ import annotations

import csv
import math
from pathlib import Path
from typing import Any

from caddforge.core.filesystem import file_sha256


def review_inputs(config: Any, evidence: dict[str, Any]) -> dict[str, Any]:
    """Verify exact records and schedule lengths even with a reference catalogue."""
    from rdkit import Chem

    from ..openfe_rbfe.planner import REQUIRED_OPENFE_VERSION
    from .settings_gui import describe

    catalog = describe(config.model_dump(mode="json"))
    if catalog["engine_version"] != REQUIRED_OPENFE_VERSION:
        raise ValueError("Use the qualified OpenFE version")
    values = {f["path"]: f["value"] for f in catalog["fields"]}
    for schedule in catalog["schedules"]:
        n = values[schedule["count_field"]]
        for key in schedule["fields"]:
            column = values[key]
            if len(column) != n or any(not 0 <= x <= 1 for x in column):
                raise ValueError("Each leg needs one lambda value per replica")
        electrostatics, vdw, _ = schedule["fields"]
        if any(q < 1 and v == 1 for q, v in zip(values[electrostatics], values[vdw], strict=True)):
            raise ValueError("Remove electrostatics before fully decoupling van der Waals interactions")
    serials = set()
    for line in config.protein_pdb.read_text().splitlines():
        if line.startswith(("ATOM  ", "HETATM")):
            serial = int(line[6:11])
            if (
                serial in serials
                or line[16:17].strip()
                or not all(math.isfinite(float(line[i : i + 8])) for i in (30, 38, 46))
            ):
                raise ValueError(
                    "Resolve alternate coordinates and duplicate receptor serials"
                )
            serials.add(serial)
    with config.ligand_sdf.open("rb") as handle:
        (ligand,) = Chem.ForwardSDMolSupplier(handle, removeHs=False)
    if (
        not serials
        or ligand is None
        or not ligand.GetConformer().Is3D()
        or len(Chem.GetMolFrags(ligand)) != 1
    ):
        raise ValueError("Use one complete positioned ligand and one prepared receptor")
    if not all(
        math.isfinite(float(x))
        for point in ligand.GetConformer().GetPositions()
        for x in point
    ):
        raise ValueError("Invalid coordinates")
    from .workflow import OpenfeAbfeWorkflow

    workflow = OpenfeAbfeWorkflow(config)
    workflow._ensure_neutral(ligand)
    workflow._validate_protein_pdb(
        config.protein_pdb, workflow._protein_validation_forcefields(config)
    )
    return dict(
        protocol="AbsoluteBindingProtocol",
        engine_version=catalog["engine_version"],
        source=catalog["source"],
        receptor_atoms=len(serials),
        ligand_atoms=ligand.GetNumAtoms(),
        charge=Chem.GetFormalCharge(ligand),
        coordinate_unit="angstrom",
        frame="shared as supplied",
        receptor_sha256=file_sha256(config.protein_pdb),
        ligand_sha256=file_sha256(config.ligand_sdf),
        schedules=catalog["schedules"],
    )


FIELDS = (
    "protocol",
    "leg",
    "repeat_id",
    "kind",
    "label",
    "x_axis",
    "x",
    "y_axis",
    "y",
    "value",
    "unit",
    "lower",
    "upper",
)


def publish(directory: Path, views: list[dict[str, Any]]) -> None:
    """Stream full series and matrices from native tables, independent of GUI preview limits."""
    with (directory / "diagnostics.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, FIELDS)
        writer.writeheader()
        for view in views:
            base = dict(
                protocol="AbsoluteBindingProtocol",
                leg=view["metrics"]["Leg"],
                repeat_id=view["metrics"]["Repeat ID"],
            )
            for kind in ("series", "matrices"):
                if not view[kind]:
                    writer.writerow(dict(base, kind=kind, label="unavailable"))
                for data in view[kind]:
                    with (directory / data["csv"]).open(newline="") as table:
                        for point in csv.DictReader(table):
                            if kind == "series":
                                writer.writerow(
                                    dict(
                                        base,
                                        kind=kind,
                                        label=data["label"],
                                        x_axis=data["x_label"],
                                        x=point["fraction"],
                                        y_axis=data["y_label"],
                                        value=point["free_energy"],
                                        unit=data["y_unit"],
                                        lower=point["lower"],
                                        upper=point["upper"],
                                    )
                                )
                            else:
                                writer.writerow(
                                    dict(
                                        base,
                                        kind=kind,
                                        label=data["label"],
                                        x_axis="column_state",
                                        x=point["column_state"],
                                        y_axis="row_state",
                                        y=point["row_state"],
                                        value=point["value"],
                                        unit="dimensionless",
                                    )
                                )
