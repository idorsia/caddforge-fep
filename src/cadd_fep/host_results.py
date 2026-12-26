"""Portable result columns and worker-side OpenFE repeat summaries."""

from __future__ import annotations

import csv
from pathlib import Path
from typing import Any

from .openfe_abfe.diagnostics import _quantity
from .openfe_rbfe_septop.analysis import _energy_kcal

IDENTITIES = {
    "edge_id": "transformation ID",
    "source_id": "source ligand ID",
    "target_id": "target ligand ID",
}
FIELDS = {
    **IDENTITIES,
    "leg": "thermodynamic leg or overall",
    "repeat_id": "native repeat ID",
    "status": "record completeness, not convergence",
    "requested": "independent repeats per leg",
    "estimate": "leg estimate or native overall free energy",
    "mbar_error": "per-repeat MBAR uncertainty",
    "repeat_spread": "native overall repeat spread, absent for a single repeat",
    "correction": "standard state correction",
    "correction_A": "standard state correction for A",
    "correction_B": "standard state correction for B",
    "convergence": "scientific convergence assessment",
}
ENERGY = {
    "estimate",
    "mbar_error",
    "repeat_spread",
    "correction",
    "correction_A",
    "correction_B",
    "ddg",
    "complex_spread",
    "solvent_spread",
    "edge_spread",
    "mbar_bootstrap_error",
}


def outputs(hybrid: bool = False) -> tuple:
    """Expose only supported scientific tables. Empty cells mean unavailable."""
    from caddforge.core import OutputPort
    from caddforge.host import Column, OutputSemantics

    def table(name: str, role: str, fields: dict[str, str]) -> OutputPort:
        return OutputPort(
            name,
            "file",
            name,
            required=False,
            semantics=OutputSemantics(
                role,
                "csv",
                "table",
                columns=tuple(
                    Column(key, label, "kcal/mol" if key in ENERGY else None)
                    for key, label in fields.items()
                ),
            ),
        )

    if hybrid:
        return (
            table(
                "edges",
                "Hybrid transformations",
                {
                    **IDENTITIES,
                    "source": "source name",
                    "target": "target name",
                    "ddg": "complex minus solvent",
                    "complex_spread": "complex sample standard deviation",
                    "solvent_spread": "solvent sample standard deviation",
                    "edge_spread": "root sum of squared leg spreads",
                    "status": "repeat completeness, not convergence",
                    "quality": "quality warnings",
                },
            ),
            table(
                "repeats",
                "Hybrid independent repeats",
                {
                    "edge_id": "transformation ID",
                    "leg": "thermodynamic leg",
                    "repeat": "one-based repeat",
                    "native_repeat": "native repeat ID",
                    "status": "repeat availability",
                    "estimate": "leg estimate",
                    "mbar_bootstrap_error": "MBAR bootstrap uncertainty",
                    "quality": "quality warnings",
                },
            ),
        )
    return (
        table(
            "free_energy", "Native OpenFE leg estimates and overall uncertainty", FIELDS
        ),
    )


def energy(value: Any) -> float | None:
    """Require explicit recognized units. Never substitute zero for missing data."""
    if isinstance(value, bool) or (
        isinstance(value, dict)
        and any(
            isinstance(value.get(key), bool) for key in ("val", "value", "magnitude")
        )
    ):
        return None
    quantity = _quantity(value)
    return _energy_kcal(dict(val=quantity[0], unit=quantity[1])) if quantity else None


def records(
    payload: dict,
    *,
    repeats: int,
    success: bool,
    edge: Any = None,
    source_record: int | None = None,
) -> list[dict]:
    """Keep native leg and repeat identities, including incomplete or failed runs."""
    base = dict(requested=repeats, convergence="unassessed")
    if edge is not None:
        base.update(
            edge_id=edge.edge_id, source_id=edge.source_id, target_id=edge.target_id
        )
    else:
        base.update(
            edge_id="abfe", source_id=str(source_record) if source_record else ""
        )
    if not isinstance(payload, dict):
        payload = {}
    protocol = payload.get("protocol_result", {})
    data = (
        protocol.get("data")
        if isinstance(protocol, dict)
        else getattr(protocol, "data", None)
    )
    complete = success and repeats > 0
    rows = []
    for leg in ("complex", "solvent"):
        items = data.get(leg) if isinstance(data, dict) else None
        if not isinstance(items, dict):
            items = {}
        complete &= len(items) == repeats
        if not items:
            rows.append(dict(base, leg=leg, status="missing" if success else "failed"))
        for key, units in items.items():
            unit = (
                units[0]
                if isinstance(units, (tuple, list)) and len(units) == 1
                else None
            )
            output = (
                unit.get("outputs")
                if isinstance(unit, dict)
                else getattr(unit, "outputs", None)
            )
            output = output if isinstance(output, dict) else {}
            estimate = energy(output.get("unit_estimate"))
            error = energy(output.get("unit_estimate_error"))
            if error is not None and error < 0:
                error = None
            row = dict(
                base, leg=leg, repeat_id=str(key), estimate=estimate, mbar_error=error
            )
            for suffix in ("", "_A", "_B"):
                row["correction" + suffix] = energy(
                    output.get("standard_state_correction" + suffix)
                )
            valid = estimate is not None and error is not None and bool(str(key))
            if "repeat_id" in output:
                valid &= str(output["repeat_id"]) == str(key)
            if "simtype" in output:
                valid &= output["simtype"] == leg
            if edge is not None and leg == "complex":
                valid &= (
                    row["correction_A"] is not None and row["correction_B"] is not None
                )
            elif leg == "complex" or edge is not None:
                valid &= row["correction"] is not None
            complete &= valid
            row["status"] = (
                ("complete" if valid else "incomplete") if success else "failed"
            )
            rows.append(row)
    overall = energy(payload.get("estimate"))
    spread = energy(payload.get("uncertainty"))
    complete &= overall is not None and (
        repeats == 1 or (spread is not None and spread >= 0)
    )
    rows.append(
        dict(
            base,
            leg="overall",
            estimate=overall if complete else None,
            repeat_spread=spread
            if complete and repeats > 1 and spread is not None and spread >= 0
            else None,
            status=("complete" if complete else "incomplete") if success else "failed",
        )
    )
    return rows


def write(path: Path, rows: list[dict]) -> Path:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(FIELDS))
        writer.writeheader()
        writer.writerows(rows)
    return path


def publish_septop(
    result: Any, directory: Path, network: Any, executions: list[dict], config: Any
) -> None:
    """Pair native outputs with explicit transformation IDs only."""
    from .openfe_abfe.diagnostics import _read
    from .openfe_rbfe_septop.settings_gui import native_settings

    repeats = native_settings(config.model_dump()).protocol_repeats
    by_id = {item["edge_id"]: item for item in executions}
    rows = []
    for edge in network.edges:
        item = by_id.get(edge.edge_id, {})
        raw = item.get("results_json")
        payload = {}
        if raw and Path(raw).is_file():
            try:
                payload = _read(Path(raw))
            except (OSError, ValueError):
                payload = {}
        rows.extend(
            records(
                payload, repeats=repeats, success=item.get("returncode") == 0, edge=edge
            )
        )
    result.paths["free_energy"] = write(directory / "free_energy.csv", rows)
