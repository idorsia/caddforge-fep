"""Worker-produced campaign tables and indexed simulation diagnostics."""

from __future__ import annotations

import csv
import math
import statistics
import struct
from pathlib import Path

from caddforge.core.filesystem import atomic_write_json

from .network import Network
from .planner import components, morgan_fingerprints


def table(path: Path, fields: list[str], rows: list[dict]) -> Path:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    return path


def energy_warning(delta: float, spread: float | None) -> bool:
    return abs(delta) > 1 and (spread is None or abs(delta) > 2 * spread)


def combined(*values: float | None) -> float | None:
    return None if any(value is None for value in values) else math.hypot(*values)


def quality(data: dict) -> list[str]:
    warnings = []
    overlap = data.get("overlap")
    if overlap:
        adjacent = [
            (overlap[i][i + 1], overlap[i + 1][i]) for i in range(len(overlap) - 1)
        ]
        if any(any(x is not None and x < 0.03 for x in pair) for pair in adjacent):
            warnings.append("Low adjacent MBAR overlap")
    else:
        warnings.append("MBAR overlap unavailable")
    if data.get("exchange"):
        trips = data.get("round_trips")
        if trips is None:
            warnings.append("Replica round trips unavailable")
        elif not sum(trips):
            warnings.append("No complete replica round trip")
    if data.get("samples") is not None and data["samples"] < 50:
        warnings.append("Fewer than 50 effectively uncorrelated samples")
    convergence = data.get("convergence") or []
    half = next(
        (row for row in convergence if row[0] is not None and abs(row[0] - 0.5) < 1e-6),
        None,
    )
    if half is None or half[1] is None or half[2] is None:
        warnings.append("Half-run convergence unavailable")
    elif energy_warning(half[1] - half[2], combined(*half[3:5])):
        warnings.append("Forward and reverse half-runs disagree")
    return warnings


def diagnostic_view(directory: Path, group: str, record: dict) -> str:
    metrics = {
        label: record[key]
        for key, label in (
            ("estimate", "Leg free energy (kcal/mol)"),
            ("mbar_error", "MBAR bootstrap error (kcal/mol)"),
            ("equilibration", "Equilibration iterations"),
            ("samples", "Uncorrelated production samples"),
            ("native_repeat_id", "OpenFE repeat ID"),
        )
        if record.get(key) is not None
    }
    if record.get("round_trips") is not None:
        metrics["Replica round trips"] = sum(record["round_trips"])
    matrices = []
    for key, label in (
        ("overlap", "MBAR overlap"),
        ("exchange", "Replica exchange"),
        (
            "protein_matrix",
            f"Protein RMSD · λ 0 · stride {record.get('protein_matrix_stride', 1)} (Å)",
        ),
    ):
        values = record.get(key)
        if not values or not values[0]:
            continue
        binary = directory / f"{group}-{key}.bin"
        output = directory / f"{group}-{key}.csv"
        with binary.open("wb") as b, output.open("w", newline="") as text:
            writer = csv.writer(text)
            for row in values:
                b.write(
                    struct.pack(
                        f"<{len(row)}d", *(math.nan if x is None else x for x in row)
                    )
                )
                writer.writerow(row)
        matrices.append(
            {
                "label": label,
                "path": binary.name,
                "csv": output.name,
                "rows": len(values),
                "columns": len(values[0]),
            }
        )
    series = []
    for direction, index in (("Forward", 1), ("Reverse", 2)):
        rows = [
            {
                "fraction": row[0],
                "estimate": row[index],
                "lower": row[index] - row[index + 2]
                if row[index] is not None and row[index + 2] is not None
                else None,
                "upper": row[index] + row[index + 2]
                if row[index] is not None and row[index + 2] is not None
                else None,
            }
            for row in record.get("convergence", [])
        ]
        if rows:
            p = table(
                directory / f"{group}-{direction}.csv",
                ["fraction", "estimate", "lower", "upper"],
                rows,
            )
            points, bands = [], []
            segment = 0
            for row in rows:
                if row["fraction"] is None or row["estimate"] is None:
                    segment += 1
                    continue
                points.append([row["fraction"], row["estimate"], segment])
                bands.append(
                    [row["lower"], row["upper"]] if row["lower"] is not None else None
                )
            series.append(
                {
                    "id": direction.lower(),
                    "label": f"{direction} · MBAR analytical error",
                    "csv": p.name,
                    "x_label": "Fraction of production samples",
                    "y_label": "Free energy",
                    "y_unit": "kcal/mol",
                    "points": points,
                    "confidence_interval": bands,
                }
            )
    for key, label in (
        ("ligand_RMSD", "Hybrid ligand RMSD"),
        ("ligand_COM_drift", "Hybrid ligand COM drift"),
    ):
        rows = record.get(key, [])
        if rows:
            for index, endpoint in ((1, "A"), (2, "B")):
                path = table(
                    directory / f"{group}-{key}-{endpoint}.csv",
                    ["time", "distance"],
                    [{"time": r[0], "distance": r[index]} for r in rows],
                )
                series.append(
                    {
                        "id": f"{key}-{endpoint}",
                        "label": f"{label} · endpoint {endpoint}",
                        "csv": path.name,
                        "points": [
                            [r[0], r[index], 0]
                            for r in rows
                            if r[0] is not None and r[index] is not None
                        ],
                        "x_label": "Time",
                        "x_unit": "ps",
                        "y_label": label,
                        "y_unit": "Å",
                    }
                )
    target = directory / f"{group}.json"
    atomic_write_json(
        target,
        {
            "version": 1,
            "kind": "metrics",
            "metrics": metrics,
            "warnings": quality(record),
            "matrices": matrices,
            "series": series,
        },
    )
    return target.name


def aggregate(
    network: Network, repeats: int, records: dict, out: Path
) -> tuple[dict, bool]:
    import networkx as nx
    from rdkit.DataStructs import TanimotoSimilarity

    out.mkdir(parents=True, exist_ok=True)
    names = {node.ligand_id: node.display_name for node in network.nodes}
    rows, raw, views = [], [], []
    selected = network.selected_edges
    edge_by_pair = {}
    for edge in selected:
        values = {}
        flags = []
        for leg in ("complex", "solvent"):
            values[leg] = []
            for repeat in range(1, repeats + 1):
                group = f"{edge.edge_id}-{leg}-{repeat}"
                record = records.get(group)
                if record is None:
                    continue
                values[leg].append(record)
                label = f"{names[edge.source_id]} → {names[edge.target_id]} · {leg} · repeat {repeat}"
                views.append(
                    {
                        "view_id": "Diagnostics",
                        "group_id": group,
                        "label": label,
                        "manifest": diagnostic_view(out, group, record),
                    }
                )
                checks = quality(record)
                raw.append(
                    {
                        "edge_id": edge.edge_id,
                        "leg": leg,
                        "repeat": repeat,
                        "native_repeat": record["native_repeat_id"],
                        "estimate": record["estimate"],
                        "mbar_bootstrap_error": record["mbar_error"],
                        "quality": "; ".join(checks),
                    }
                )
                flags.extend(f"{leg} {repeat}: {item}" for item in checks)
        complete = all(len(x) == repeats for x in values.values())
        spread = {}
        for leg, measurements in values.items():
            numbers = [x["estimate"] for x in measurements]
            spread[leg] = (
                statistics.stdev(numbers)
                if len(numbers) == repeats and repeats > 1
                else None
            )
            if any(
                energy_warning(
                    a["estimate"] - b["estimate"],
                    combined(a["mbar_error"], b["mbar_error"]),
                )
                for i, a in enumerate(measurements)
                for b in measurements[i + 1 :]
            ):
                flags.append(f"{leg}: independent repeats disagree")
        ddg = (
            (
                statistics.mean(x["estimate"] for x in values["complex"])
                - statistics.mean(x["estimate"] for x in values["solvent"])
            )
            if complete
            else None
        )
        if repeats == 1:
            flags.append("Between-repeat spread unavailable")
        row = {
            "edge_id": edge.edge_id,
            "source": names[edge.source_id],
            "target": names[edge.target_id],
            "ddg": ddg,
            "complex_spread": spread["complex"],
            "solvent_spread": spread["solvent"],
            "edge_spread": combined(*spread.values()),
            "status": "Complete" if complete else "Incomplete",
        }
        rows.append((row, flags))
        edge_by_pair[edge.pair] = (edge, row, flags)
    ranks, cycles = [], []
    for index, group in enumerate(components(network, selected), 1):
        edges = [edge_by_pair[e.pair] for e in selected if e.source_id in group]
        if not edges or any(row["ddg"] is None for _, row, _ in edges):
            continue
        graph = nx.Graph()
        graph.add_edges_from((e.source_id, e.target_id) for e, _, _ in edges)
        for cycle in nx.cycle_basis(graph, min(group)):
            total, spreads, involved = 0.0, [], []
            for a, b in zip(cycle, cycle[1:] + cycle[:1]):
                edge, row, flags = edge_by_pair[frozenset((a, b))]
                total += row["ddg"] if a == edge.source_id else -row["ddg"]
                spreads.append(row["edge_spread"])
                involved.append(flags)
            sigma = combined(*spreads)
            warning = energy_warning(total, sigma)
            if warning:
                for flags in involved:
                    flags.append("Large cycle-closure residual")
            cycles.append(
                {
                    "component": index,
                    "cycle": " → ".join(names[n] for n in cycle + cycle[:1]),
                    "residual": total,
                    "spread": sigma,
                    "quality": "Review" if warning else "No flag",
                }
            )
        fit = [
            (e, row)
            for e, row, _ in edges
            if row["edge_spread"] and row["edge_spread"] > 0
        ]
        weighted = nx.Graph()
        weighted.add_nodes_from(group)
        weighted.add_edges_from((e.source_id, e.target_id) for e, _ in fit)
        if nx.is_connected(weighted):
            from cinnabar import FEMap
            from openff.units import unit

            model = FEMap()
            for edge, row in fit:
                model.add_relative_calculation(
                    edge.source_id,
                    edge.target_id,
                    row["ddg"] * unit.kilocalorie_per_mole,
                    row["edge_spread"] * unit.kilocalorie_per_mole,
                )
            model.generate_absolute_values()
            frame = model.get_absolute_dataframe()
            for entry in frame.to_dict(orient="records"):
                ranks.append(
                    {
                        "component": index,
                        "ligand": names[entry["label"]],
                        "ligand_id": entry["label"],
                        "relative_dg": entry["DG (kcal/mol)"],
                        "fit_uncertainty": entry["uncertainty (kcal/mol)"],
                    }
                )
    used = {node for edge in selected for node in (edge.source_id, edge.target_id)}
    fps = morgan_fingerprints(node for node in network.nodes if node.ligand_id in used)
    network_payload = {
        "nodes": [
            {
                "id": n.ligand_id,
                "label": n.display_name,
                "smiles": n.canonical_smiles,
                "charge": n.formal_charge,
            }
            for n in network.nodes
        ],
        "edges": [],
    }
    for edge, (row, flags) in zip(selected, rows):
        status = (
            "Incomplete" if row["ddg"] is None else ("Review" if flags else "No flags")
        )
        similarity = TanimotoSimilarity(fps[edge.source_id], fps[edge.target_id])
        row.update(quality="; ".join(dict.fromkeys(flags)))
        network_payload["edges"].append(
            {
                "id": edge.edge_id,
                "source": edge.source_id,
                "target": edge.target_id,
                "kind": "transformation",
                "scores": {"Quality": status, "Morgan Tanimoto": f"{similarity:.3f}"},
                "result_label": f"{row['ddg']:.3f} kcal/mol"
                if row["ddg"] is not None
                else None,
                "result_status": row["status"],
                "quality": status,
                "diagnostic_group": next(
                    (
                        item["group_id"]
                        for item in views
                        if item["group_id"].startswith(edge.edge_id + "-")
                    ),
                    None,
                ),
            }
        )
    outputs = {}
    for name, fields, items, numeric in (
        (
            "edges",
            [
                "edge_id",
                "source",
                "target",
                "ddg",
                "complex_spread",
                "solvent_spread",
                "edge_spread",
                "status",
                "quality",
            ],
            [row for row, _ in rows],
            {"ddg", "complex_spread", "solvent_spread", "edge_spread"},
        ),
        (
            "repeats",
            [
                "edge_id",
                "leg",
                "repeat",
                "native_repeat",
                "estimate",
                "mbar_bootstrap_error",
                "quality",
            ],
            raw,
            {"estimate", "mbar_bootstrap_error"},
        ),
        (
            "ligand_ranking",
            ["component", "ligand", "ligand_id", "relative_dg", "fit_uncertainty"],
            ranks,
            {"relative_dg", "fit_uncertainty"},
        ),
        (
            "cycles",
            ["component", "cycle", "residual", "spread", "quality"],
            cycles,
            {"residual", "spread"},
        ),
    ):
        outputs[name] = table(out / f"{name}.csv", fields, items)
        manifest = out / f"{name}.json"
        payload = {
            "version": 1,
            "kind": "table",
            "table_path": outputs[name].name,
            "columns": [
                dict(
                    key=key,
                    label=key.replace("_", " ").capitalize(),
                    type="number" if key in numeric else "string",
                    **({"unit": "kcal/mol"} if key in numeric else {}),
                )
                for key in fields
            ],
        }
        if name == "edges":
            payload["network"] = network_payload
            payload["kind"] = "network"
        atomic_write_json(manifest, payload)
        views.insert(
            list(outputs).index(name),
            {
                "view_id": name.replace("_", " ").capitalize(),
                "group_id": name,
                "label": name.replace("_", " ").capitalize(),
                "manifest": manifest.name,
            },
        )
    outputs["view_index"] = table(
        out / "views.csv", ["view_id", "group_id", "label", "manifest"], views
    )
    return outputs, bool(rows) and all(row["ddg"] is not None for row, _ in rows)
