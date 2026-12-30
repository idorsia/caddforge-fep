"""Normalize recorded OpenFE results in workers; never recompute MBAR or dynamics."""

from __future__ import annotations

import csv
import json
import logging
import math
import struct
from pathlib import Path
from typing import Any

from caddforge.core.filesystem import atomic_write_json, copy_verified
from caddforge.core.result import Result

logger = logging.getLogger(__name__)


def _quantity(value: Any) -> tuple[float, str] | None:
    if hasattr(value, "m") and hasattr(value, "u"):
        number, unit = value.m, str(value.u)
    elif isinstance(value, dict):
        number = value.get("magnitude", value.get("val", value.get("value")))
        unit = value.get("unit", "")
    elif isinstance(value, (float, int)):
        number, unit = value, ""
    else:
        return None
    try:
        number = float(number)
        return (number, str(unit)) if math.isfinite(number) else None
    except (ValueError, TypeError):
        return None


def _array(value: Any) -> Any:
    return value.tolist() if hasattr(value, "tolist") else value


def _read(path: Path) -> dict[str, Any]:
    try:
        from gufe.tokenization import JSON_HANDLER
    except ImportError:
        return json.loads(path.read_text())
    return json.loads(path.read_text(), cls=JSON_HANDLER.decoder)


def publish_views(
    work: Path,
    result: Result,
    *,
    raw_result: Path | None,
    input_pdb: Path,
    repeats: int,
    executed: bool,
    source_record: int | None = None,
) -> Path:
    """Produce bounded manifests from native, explicitly identified result units."""
    directory = work / "results/abfe-views"
    directory.mkdir(parents=True, exist_ok=True)
    views = []
    records = []
    warnings = [
        "Diagnostic plots help assess sampling; they do not establish convergence by themselves."
    ]
    metrics = {
        "Operation": "ABFE execution" if executed else "Transformations prepared only",
        "Requested repeats per leg": repeats,
    }
    if repeats == 1 and executed:
        warnings.append(
            "Only one independent repeat was requested. Between-repeat reproducibility cannot be assessed; a zero reported repeat spread is not evidence of precise sampling."
        )
    payload = _read(raw_result) if raw_result and raw_result.is_file() else {}
    if executed:
        from ..host_results import records as leg_rows, write

        rows_out = leg_rows(
            payload,
            source_record=source_record,
            repeats=repeats,
            success=result.status.value == "COMPLETED",
        )
        write(directory / "free_energy.csv", rows_out)
    if executed and rows_out[-1]["status"] == "complete":
        for name, label in [
            ("estimate", "Binding free energy"),
            ("uncertainty", "OpenFE reported repeat spread"),
        ]:
            if name == "uncertainty" and repeats == 1:
                continue
            q = _quantity(payload.get(name))
            if q:
                metrics[label] = f"{q[0]:.10g} {q[1]}".strip()
    elif executed and result.status.value == "COMPLETED":
        warnings.append(
            "Incomplete recorded leg or uncertainty data. Overall estimate withheld."
        )
    elif executed:
        warnings.append(
            "Execution did not complete successfully. Available leg diagnostics are partial; no complete ABFE result is implied."
        )
    else:
        warnings.append(
            "This job prepared a transformation; no binding free energy has been calculated."
        )
    protocol = payload.get("protocol_result", {})
    data = (
        protocol.get("data", {})
        if isinstance(protocol, dict)
        else getattr(protocol, "data", {})
    )
    rows = []
    index = []

    def view(view_id: str, group: str, label: str, content: dict[str, Any]) -> None:
        target = directory / f"{len(index):05d}.json"
        atomic_write_json(
            target, {"version": 1, "kind": "metrics", "warnings": warnings, **content}
        )
        index.append(
            {
                "view_id": view_id,
                "group_id": group,
                "label": label,
                "manifest": target.name,
            }
        )

    structures = []
    retained = directory / "supplied-system.pdb"
    if input_pdb.is_file() and input_pdb.stat().st_size <= 32 * 1024 * 1024:
        copy_verified(input_pdb, retained)
        structures.append(
            {"path": retained.name, "label": "Supplied receptor", "format": "pdb"}
        )
    # Identity comes exclusively from protocol_result.data[leg][repeat_id].
    for leg in ("complex", "solvent"):
        repeats_data = data.get(leg, {}) if isinstance(data, dict) else {}
        if not isinstance(repeats_data, dict):
            continue
        for ordinal, (repeat_id, units) in enumerate(repeats_data.items()):
            if not isinstance(units, (list, tuple)) or len(units)!=1:
                continue
            output = getattr(units[0], "outputs", None)
            if output is None and isinstance(units[0], dict):
                output = units[0].get("outputs")
            if not isinstance(output, dict):
                continue
            if str(output.get("repeat_id",repeat_id))!=str(repeat_id) or output.get("simtype",leg)!=leg:
                warnings.append("Conflicting native repeat identity. Diagnostics omitted.")
                continue
            group = f"{leg}:{repeat_id}"
            label = f"{leg.capitalize()} · repeat {ordinal + 1} · {str(repeat_id)[:12]}"
            for key, measurement in [
                ("unit_estimate", "Leg free energy"),
                ("unit_estimate_error", "MBAR uncertainty"),
                ("standard_state_correction", "Standard-state correction"),
            ]:
                q = _quantity(output.get(key))
                if q:
                    rows.append(
                        {
                            "leg": leg,
                            "repeat_id": str(repeat_id),
                            "measurement": measurement,
                            "value": q[0],
                            "unit": q[1],
                        }
                    )
            series = []
            convergence = output.get("forward_and_reverse_energies")
            if isinstance(convergence, dict):
                fractions = _array(convergence.get("fractions", []))
                for direction in ("forward", "reverse"):
                    values = convergence.get(direction + "_DGs", [])
                    errors = convergence.get(direction + "_dDGs", [])
                    if hasattr(values, "m"):
                        unit = str(values.u)
                        values = _array(values.m)
                        errors = (
                            _array(errors.to(unit).m)
                            if hasattr(errors, "to")
                            else _array(errors)
                        )
                    else:
                        unit = ""
                        values = _array(values)
                        errors = _array(errors)
                    points = []
                    intervals = []
                    for i, (x, y) in enumerate(zip(fractions, values)):
                        if not all(v is not None and math.isfinite(float(v)) for v in (x, y)):
                            continue
                        points.append([float(x), float(y), 0])
                        error = (
                            float(errors[i])
                            if i < len(errors) and errors[i] is not None
                            else math.nan
                        )
                        intervals.append(
                            [float(y) - error, float(y) + error]
                            if math.isfinite(error) and error >= 0
                            else None
                        )
                    csv_path = directory / f"{len(index):05d}-{direction}.csv"
                    with csv_path.open("w", newline="") as stream:
                        writer = csv.writer(stream)
                        writer.writerow(["fraction", "free_energy", "lower", "upper"])
                        writer.writerows(
                            [*point[:2], *(interval or [None, None])]
                            for point, interval in zip(points, intervals)
                        )
                    if points:
                        series.append(
                            {
                                "label": direction.capitalize() + " convergence",
                                "x_label": "Fraction of recorded samples",
                                "x_unit": "",
                                "y_label": "Free energy",
                                "y_unit": unit,
                                "points": points[:4000],
                                "confidence_interval": intervals[:4000],
                                "csv": csv_path.name,
                            }
                        )
            else:
                warnings.append(
                    f"{label}: recorded forward/reverse convergence is unavailable."
                )
            matrices = []
            for key, title in [
                ("unit_mbar_overlap", "MBAR overlap"),
                ("replica_exchange_statistics", "Replica exchange"),
            ]:
                stats = output.get(key, {})
                matrix = (
                    _array(stats.get("matrix", stats.get("transition_matrix")))
                    if isinstance(stats, dict)
                    else None
                )
                if matrix is None:
                    continue
                if (
                    not isinstance(matrix, list)
                    or not matrix
                    or len(matrix) > 10000
                    or any(
                        not isinstance(row, list) or len(row) != len(matrix)
                        for row in matrix
                    )
                ):
                    warnings.append(f"{label}: invalid {title} matrix omitted.")
                    continue
                binary = directory / f"{len(index):05d}-{key}.f64"
                csv_path = binary.with_suffix(".csv")
                with (
                    binary.open("wb") as stream,
                    csv_path.open("w", newline="") as text,
                ):
                    writer = csv.writer(text)
                    writer.writerow(["row_state", "column_state", "value"])
                    for i, row in enumerate(matrix):
                        values = [float(v) if v is not None else math.nan for v in row]
                        stream.write(struct.pack("<" + "d" * len(values), *values))
                        writer.writerows(
                            (i, j, v if math.isfinite(v) else "")
                            for j, v in enumerate(values)
                        )
                matrices.append(
                    {
                        "label": title,
                        "path": binary.name,
                        "rows": len(matrix),
                        "columns": len(matrix),
                        "csv": csv_path.name,
                    }
                )
            details = {
                "metrics": {"Leg": leg, "Repeat ID": str(repeat_id)},
                "series": series,
                "matrices": matrices,
            }
            for key, title in [
                ("unit_mbar_overlap", "Overlap spectral gap"),
                ("replica_exchange_statistics", "Exchange statistics"),
            ]:
                stats = output.get(key)
                if isinstance(stats, dict) and _quantity(stats.get("scalar")):
                    details["metrics"][title] = _quantity(stats["scalar"])[0]
            recorded_structures = []
            prepared = output.get("pdb_structure")
            if isinstance(prepared, (str, Path)):
                path = Path(prepared).resolve()
                if (
                    path.is_relative_to(work.resolve())
                    and path.is_file()
                    and path.stat().st_size <= 32 * 1024 * 1024
                ):
                    retained_structure = directory / f"{len(index):05d}-prepared.pdb"
                    copy_verified(path, retained_structure)
                    recorded_structures.append(
                        {
                            "path": retained_structure.name,
                            "label": "Recorded prepared " + leg + " system",
                            "format": "pdb",
                        }
                    )
                else:
                    warnings.append(
                        f"{label}: prepared structure is unavailable or exceeds the 32 MiB preview budget; use Files for the original artifact."
                    )
            details["structures"] = recorded_structures
            # Recorded native images are a supplement; outputs must name them explicitly.
            images = []
            for key, value in output.items():
                if isinstance(value, (str, Path)) and str(value).lower().endswith(
                    (".png", ".jpg", ".webp")
                ):
                    path = Path(value).resolve()
                    if work.resolve() in path.parents and path.is_file():
                        retained_image = (
                            directory / f"{len(index):05d}-{len(images)}{path.suffix}"
                        )
                        copy_verified(path, retained_image)
                        images.append(
                            {
                                "path": retained_image.name,
                                "label": key.replace("_", " "),
                            }
                        )
            details["images"] = images
            views.append(details)
            view("diagnostics", group, label, details)
            records.append({"leg": leg, "repeat_id": str(repeat_id)})
    from .portable import publish
    publish(directory,views)
    table = directory / "estimates.csv"
    with table.open("w", newline="") as stream:
        writer = csv.DictWriter(
            stream, ["leg", "repeat_id", "measurement", "value", "unit"]
        )
        writer.writeheader()
        writer.writerows(rows)
    metrics["Recorded complex repeats"] = sum(r["leg"] == "complex" for r in records)
    metrics["Recorded solvent repeats"] = sum(r["leg"] == "solvent" for r in records)
    if executed:
        for leg in ("complex", "solvent"):
            count = sum(r["leg"] == leg for r in records)
            if count < repeats:
                warnings.append(
                    f"{leg.capitalize()}: {count} of {repeats} requested repeat results were recorded. Inspect the native output and logs for missing stages."
                )
    if executed and not records:
        warnings.append(
            "No authoritative per-leg/repeat records are available; inspect the original OpenFE output in Files."
        )
    summary = {
        "metrics": metrics,
        "table_path": table.name,
        "kind": "table",
        "columns": [
            {
                "key": key,
                "label": key.replace("_", " ").capitalize(),
                "type": "number" if key == "value" else "string",
            }
            for key in ["leg", "repeat_id", "measurement", "value", "unit"]
        ],
        "structures": structures,
        "warnings": warnings,
    }
    # Overview is always the first selected view.
    summary_path = directory / "overview.json"
    atomic_write_json(summary_path, {"version": 1, **summary})
    index.insert(
        0,
        {
            "view_id": "overview",
            "group_id": "summary",
            "label": "ABFE summary",
            "manifest": summary_path.name,
        },
    )
    # Show only recorded identities/status; missing failures are explained, never inferred.
    units = payload.get("unit_results", {})
    if isinstance(units, dict) and units:
        unit_table = directory / "units.csv"
        columns = ["unit_id", "name", "leg", "repeat_id", "outcome"]
        with unit_table.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, columns)
            writer.writeheader()
            for key, record in units.items():
                if not isinstance(record, dict):
                    continue
                output = record.get("outputs", {})
                inputs = record.get("inputs", {})
                writer.writerow(
                    {
                        "unit_id": str(key),
                        "name": record.get("name", ""),
                        "leg": output.get("simtype", ""),
                        "repeat_id": output.get(
                            "repeat_id", inputs.get("repeat_id", "")
                        ),
                        "outcome": "Failed"
                        if record.get("exception")
                        else "Recorded result",
                    }
                )
        view(
            "units",
            "recorded",
            "Recorded protocol units",
            {
                "kind": "table",
                "table_path": unit_table.name,
                "columns": [
                    {
                        "key": key,
                        "label": key.replace("_", " ").capitalize(),
                        "type": "string",
                    }
                    for key in columns
                ],
                "warnings": [
                    "Only units present in native output are listed. See engine logs for failures or stages without a result record."
                ],
            },
        )
    target = directory / "index.csv"
    with target.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, ["view_id", "group_id", "label", "manifest"])
        writer.writeheader()
        writer.writerows(index)
    return target
