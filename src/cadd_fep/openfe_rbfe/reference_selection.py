"""Selection and reporting for direct comparisons to a dataset reference."""

from __future__ import annotations

import csv
from itertools import pairwise
from pathlib import Path

import networkx as nx

from .network import Edge, Ligand, Network

REPORT_NAME = "reference-comparisons.csv"
REPORT_FIELDS = (
    "topology",
    "record",
    "ligand_id",
    "ligand",
    "reference_id",
    "reference",
    "raw_affinity",
    "reference_raw_affinity",
    "experimental_ddg",
    "apparent_affinity",
    "mapping_score",
    "included",
    "priority",
    "status",
    "edge_id",
)


def priority_edge(
    graph: nx.Graph,
    nodes: dict[str, Ligand],
    reference: str | None,
    values: dict[str, float],
    *,
    hub: str | None = None,
) -> Edge | None:
    """Find the closest eligible chemical edits with the largest measured gap."""
    if reference not in values or reference not in graph:
        return None
    first = nodes[reference].molecule()
    first_count = first.GetNumHeavyAtoms()
    candidates = []
    for partner, data in graph[reference].items():
        if partner not in values or (hub and hub != reference and partner != hub):
            continue
        edge = data["edge"]
        mapping = edge.atom_map
        indices = mapping if edge.source_id == reference else mapping.values()
        mapped = sum(
            first.GetAtomWithIdx(index).GetAtomicNum() > 1 for index in indices
        )
        second = nodes[partner]
        second_count = second.molecule().GetNumHeavyAtoms()
        changes = (first_count - mapped, second_count - mapped)
        if 0 < max(changes) <= 2 and 5 * mapped >= 4 * max(first_count, second_count):
            candidates.append(
                (
                    abs(values[partner] - values[reference]),
                    edge.score,
                    -second.source_record_index,
                    edge,
                )
            )
    best = max(candidates, key=lambda item: item[:3], default=None)
    return best[3] if best else None


def retain_tree_edge(edges: list[Edge], required: Edge) -> list[Edge]:
    """Insert the required link in a tree by replacing its weakest cycle edge."""
    if any(edge.edge_id == required.edge_id for edge in edges):
        return edges
    tree = nx.Graph()
    for edge in edges:
        tree.add_edge(edge.source_id, edge.target_id, edge=edge)
    route = nx.shortest_path(tree, required.source_id, required.target_id)
    weakest = min(
        (tree[a][b]["edge"] for a, b in pairwise(route)),
        key=lambda edge: (edge.score, edge.edge_id),
    )
    return sorted(
        [edge for edge in edges if edge.edge_id != weakest.edge_id] + [required],
        key=lambda edge: edge.edge_id,
    )


def comparison_rows(
    mode: str,
    network: Network | None,
    nodes: list[Ligand],
    reference: Ligand,
    shortlisted: set[str],
    scores: dict[str, float | None],
    minimum_score: float,
    priority_id: str | None,
    *,
    apparent: bool,
) -> list[dict]:
    """Explain recorded pair tests and the final topology without further mapping."""
    included = {node.ligand_id for node in network.nodes} if network else set()
    edges = {
        next(iter(edge.pair - {reference.ligand_id})): edge.edge_id
        for edge in (network.edges if network else [])
        if reference.ligand_id in edge.pair
    }
    rows = []
    for node in nodes:
        key = node.ligand_id
        if key == reference.ligand_id:
            continue
        score = scores.get(key)
        if key in edges:
            status = "Direct comparison"
        elif key in included:
            status = "Connected through other compounds"
        elif key not in shortlisted:
            status = "Outside the mapping shortlist"
        elif key not in scores:
            status = "Direct comparison untested"
        elif score is None:
            status = "No valid direct mapping found"
        elif score < minimum_score:
            status = "Direct mapping below cutoff"
        else:
            status = (
                "Omitted from the proposal" if network else "No usable network proposal"
            )
        delta = node.affinity.dg - reference.affinity.dg if node.affinity else None
        rows.append(
            {
                "topology": mode,
                "record": node.source_record_index,
                "ligand_id": key,
                "ligand": node.display_name,
                "reference_id": reference.ligand_id,
                "reference": reference.display_name,
                "raw_affinity": node.affinity.raw if node.affinity else "",
                "reference_raw_affinity": reference.affinity.raw,
                "experimental_ddg": delta,
                "apparent_affinity": apparent,
                "mapping_score": score,
                "included": key in included,
                "priority": edges.get(key) is not None and edges[key] == priority_id,
                "status": status,
                "edge_id": edges.get(key, ""),
            }
        )
    return sorted(
        rows,
        key=lambda row: (
            not row["priority"],
            not row["included"],
            row["experimental_ddg"] is None,
            -abs(row["experimental_ddg"] or 0),
            row["record"],
        ),
    )


def comparison_page(path: Path, mode: str, offset: int, limit: int = 50) -> dict:
    """Read a bounded page of worker-produced evidence."""
    items = []
    total = 0
    with path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            if row["topology"] != mode:
                continue
            if offset <= total < offset + limit:
                items.append(row)
            total += 1
    return {"items": items, "offset": offset, "total": total}
