"""Fit reference-relative ligand energies and publish experimental comparisons."""

from __future__ import annotations

import math
import statistics
from pathlib import Path

import networkx as nx

from .network import Edge, Network


def fit_component(
    network: Network, group: list[str], edges: list[tuple[Edge, dict]], index: int
) -> list[dict]:
    """Fit signed energy differences with the reference held at zero."""
    import numpy as np

    nodes = {node.ligand_id: node for node in network.nodes}
    graph = nx.Graph()
    graph.add_nodes_from(group)
    graph.add_weighted_edges_from((e.source_id, e.target_id, e.score) for e, _ in edges)
    reference = network.reference_id
    if reference not in group:
        reference = min(
            group,
            key=lambda key: (
                nodes[key].affinity is None,
                -graph.degree(key),
                -graph.degree(key, weight="weight"),
                key,
            ),
        )
    reference_value = (
        network.reference_dg if reference == network.reference_id else None
    )
    if reference_value is None and nodes[reference].affinity:
        reference_value = nodes[reference].affinity.dg
    free = [key for key in group if key != reference]
    columns = {key: col for col, key in enumerate(free)}
    weighted = [
        (edge, row)
        for edge, row in edges
        if row["edge_spread"] and row["edge_spread"] > 0
    ]
    fit_graph = nx.Graph()
    fit_graph.add_nodes_from(group)
    fit_graph.add_edges_from((edge.source_id, edge.target_id) for edge, _ in weighted)
    use_weights = nx.is_connected(fit_graph)
    fit = weighted if use_weights else edges
    design = np.zeros((len(fit), len(free)))
    targets = np.empty(len(fit))
    for i, (edge, row) in enumerate(fit):
        scale = 1 / row["edge_spread"] if use_weights else 1
        if edge.source_id != reference:
            design[i, columns[edge.source_id]] = -scale
        if edge.target_id != reference:
            design[i, columns[edge.target_id]] = scale
        targets[i] = row["ddg"] * scale
    fitted = np.linalg.lstsq(design, targets, rcond=None)[0]
    error = np.sqrt(np.diag(np.linalg.inv(design.T @ design))) if use_weights else None
    average = float(fitted.sum()) / len(group)
    ranks = []
    for key in group:
        col = columns.get(key)
        relative = float(fitted[col]) if col is not None else 0.0
        ranks.append(
            {
                "component": index,
                "ligand": nodes[key].display_name,
                "ligand_id": key,
                "relative_dg": relative - average,
                "reference_id": reference,
                "reference": nodes[reference].display_name,
                "delta_delta_g_to_reference": relative,
                "anchored_dg": relative + reference_value
                if reference_value is not None
                else None,
                "fit_uncertainty": (float(error[col]) if col is not None else 0.0)
                if use_weights
                else None,
                "fit_method": "Repeat-spread weighted" if use_weights else "Unweighted",
            }
        )
    return sorted(
        ranks, key=lambda item: (item["delta_delta_g_to_reference"], item["ligand_id"])
    )


def _ranks(values: list[float]) -> list[float]:
    from itertools import groupby

    ranks = [0.0] * len(values)
    offset = 0
    for _, indices in groupby(
        sorted(range(len(values)), key=values.__getitem__), key=values.__getitem__
    ):
        tied = list(indices)
        for i in tied:
            ranks[i] = offset + (len(tied) + 1) / 2
        offset += len(tied)
    return ranks


def comparisons(
    network: Network, ranks: list[dict], out: Path
) -> tuple[list[dict], Path]:
    """Join fitted and measured values by exact identity and exclude the calibration point from metrics."""
    import csv

    from caddforge.core.filesystem import atomic_write_json

    nodes = {node.ligand_id: node for node in network.nodes}
    records, views = [], []
    proxy = network.validation.measurement in {"IC50", "pIC50"}
    for component in sorted({row["component"] for row in ranks}):
        group = [row for row in ranks if row["component"] == component]
        ref = nodes[group[0]["reference_id"]]
        manual_value = (
            network.reference_dg if network.reference_id == ref.ligand_id else None
        )
        measured_reference = ref.affinity.dg if ref.affinity else manual_value
        if measured_reference is None:
            continue
        points = {"ddg": [], "dg": []}
        for row in group:
            node = nodes[row["ligand_id"]]
            calibration = node.ligand_id == ref.ligand_id
            if node.affinity is None and not calibration:
                continue
            measured = node.affinity.dg if node.affinity else measured_reference
            experimental = measured - measured_reference
            computed = row["delta_delta_g_to_reference"]
            records.append(
                {
                    "component": component,
                    "ligand": node.display_name,
                    "ligand_id": node.ligand_id,
                    "record": node.source_record_index,
                    "original_affinity": node.affinity.raw if node.affinity else "",
                    "reference_id": ref.ligand_id,
                    "calibration": calibration,
                    "experimental_ddg": experimental,
                    "computed_ddg": computed,
                    "experimental_dg": measured,
                    "anchored_dg": row["anchored_dg"],
                    "fit_uncertainty": row["fit_uncertainty"],
                }
            )
            point = {
                "label": node.display_name,
                "x": experimental,
                "y": computed,
                "error": row["fit_uncertainty"],
                "reference": calibration,
            }
            points["ddg"].append(point)
            if row["anchored_dg"] is not None:
                points["dg"].append({**point, "x": measured, "y": row["anchored_dg"]})
        for kind, items in points.items():
            if not items:
                continue
            scored = [p for p in items if not p["reference"]]
            x, y = [p["x"] for p in scored], [p["y"] for p in scored]
            errors = [b - a for a, b in zip(x, y)]
            correlation = len(set(x)) > 1 and len(set(y)) > 1
            metrics = {
                "Ligands scored": len(scored),
                "Reference": ref.display_name,
                "MAE (kcal/mol)": sum(map(abs, errors)) / len(errors)
                if errors
                else None,
                "RMSE (kcal/mol)": math.sqrt(sum(v * v for v in errors) / len(errors))
                if errors
                else None,
                "Spearman ρ": statistics.correlation(_ranks(x), _ranks(y))
                if correlation
                else None,
            }
            if network.validation.assay_label:
                metrics["Assay"] = network.validation.assay_label
            label = "Reference-relative ΔΔG" if kind == "ddg" else "Anchored ΔG"
            if proxy:
                label += " (apparent affinity)"
            warnings = [
                "Retrospective comparison. The calibration point is excluded from accuracy metrics."
            ]
            if len(items) < len(group):
                warnings.append(
                    f"{len(group) - len(items)} fitted ligands in this component lack comparable measurements."
                )
            if (
                kind == "dg"
                and manual_value is not None
                and manual_value != measured_reference
            ):
                warnings.append(
                    "The computed ΔG scale uses the entered reference value. The experimental axis uses the dataset value."
                )
            path = out / f"comparison-{component}-{kind}.json"
            atomic_write_json(
                path,
                {
                    "version": 1,
                    "kind": "metrics",
                    "metrics": metrics,
                    "warnings": warnings,
                    "comparison": {
                        "label": label,
                        "points": items,
                        "csv": "affinity-comparison.csv",
                    },
                },
            )
            views.append(
                {
                    "view_id": "Experimental vs computed",
                    "group_id": f"{component}-{kind}",
                    "label": f"Component {component} · {label}",
                    "manifest": path.name,
                }
            )
    path = out / "affinity-comparison.csv"
    with path.open("w", newline="") as handle:
        fields = [
            "component",
            "ligand",
            "ligand_id",
            "record",
            "original_affinity",
            "reference_id",
            "calibration",
            "experimental_ddg",
            "computed_ddg",
            "experimental_dg",
            "anchored_dg",
            "fit_uncertainty",
        ]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(records)
    if not views:
        manifest = out / "comparison-unavailable.json"
        atomic_write_json(
            manifest,
            {
                "version": 1,
                "kind": "metrics",
                "warnings": [
                    "No fully fitted component has a reference with a usable experimental measurement."
                ],
            },
        )
        views.append(
            {
                "view_id": "Experimental vs computed",
                "group_id": "unavailable",
                "label": "Comparison unavailable",
                "manifest": manifest.name,
            }
        )
    return views, path
