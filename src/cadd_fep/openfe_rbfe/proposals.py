"""Compare topology proposals using vetted mappings and explicit coverage budgets."""

from __future__ import annotations

import math
from collections import Counter, defaultdict
from collections.abc import Iterable

import networkx as nx
from caddforge.core.reporting import report_advance, report_stage

from .affinity import ValidationSettings
from .network import Edge, Ligand, Network
from .planner import Planner, components, morgan_fingerprints, openfe_runtime
from .reference_selection import priority_edge, retain_tree_edge

TOPOLOGIES = {
    "star": "Star",
    "spanning_tree": "Minimal spanning tree",
    "redundant": "Minimal redundant",
    "lomap": "LOMAP",
}


def resolve_ligand(nodes: list[Ligand], value: str | None) -> str | None:
    if value is None or not value.strip():
        return None
    matches = [
        node.ligand_id
        for node in nodes
        if value in (node.ligand_id, node.display_name, str(node.source_record_index))
    ]
    if len(matches) != 1:
        raise ValueError(
            f"Reference or hub {value!r} is missing or ambiguous. Use a ligand ID."
        )
    return matches[0]


def affinity_bins(nodes: Iterable[Ligand], count: int) -> dict[str, int]:
    values = {node.ligand_id: node.affinity.dg for node in nodes if node.affinity}
    if not values:
        return {}
    low, high = min(values.values()), max(values.values())
    return {
        key: min(count - 1, int(count * (value - low) / (high - low)))
        if high != low
        else 0
        for key, value in values.items()
    }


def deduplicate(
    nodes: list[Ligand], preferred: set[str | None], report: list[dict]
) -> list[Ligand]:
    winners: dict[str, Ligand] = {}
    for node in sorted(
        nodes,
        key=lambda n: (
            n.ligand_id not in preferred,
            n.affinity is None,
            n.source_record_index,
        ),
    ):
        kept = winners.setdefault(node.canonical_smiles, node)
        if kept is not node:
            row = report[node.source_record_index - 1]
            row["status"] = (
                f"Duplicate chemistry; kept record {kept.source_record_index}"
            )
            if (
                kept.affinity
                and node.affinity
                and abs(kept.affinity.dg - node.affinity.dg) > 1e-8
            ):
                row["status"] += " (conflicting affinity)"
    return list(winners.values())


def shortlist(
    nodes: list[Ligand], bins: dict[str, int], keep: set[str | None], budget: int
) -> list[Ligand]:
    """Cover each affinity bin with diverse chemistry before expensive mapping."""
    from rdkit import DataStructs

    grouped = defaultdict(list)
    for node in sorted(nodes, key=lambda n: (n.source_record_index, n.ligand_id)):
        grouped[bins.get(node.ligand_id, -1)].append(node)
    quota = max(16, math.ceil(8 * budget / len(grouped)))
    fps = morgan_fingerprints(nodes)
    chosen = []
    for group in grouped.values():
        selected = [node for node in group if node.ligand_id in keep]
        remaining = [node for node in group if node.ligand_id not in keep]
        if len(group) <= quota:
            chosen.extend(group)
            continue
        if not selected:
            selected.append(remaining.pop(len(remaining) // 2))
        similarities = [0.0] * len(remaining)
        for previous in selected[:-1]:
            scores = DataStructs.BulkTanimotoSimilarity(
                fps[previous.ligand_id], [fps[n.ligand_id] for n in remaining]
            )
            similarities = [max(a, b) for a, b in zip(similarities, scores)]
        while remaining and len(selected) < quota:
            scores = DataStructs.BulkTanimotoSimilarity(
                fps[selected[-1].ligand_id], [fps[n.ligand_id] for n in remaining]
            )
            similarities = [max(a, b) for a, b in zip(similarities, scores)]
            index = min(range(len(remaining)), key=similarities.__getitem__)
            selected.append(remaining.pop(index))
            similarities.pop(index)
        chosen.extend(selected)
    return chosen


def candidate_graph(
    planner: Planner,
    focus: set[str | None],
    limit: int = 8,
    *,
    expand: bool = False,
    include_weak: bool = False,
    component_ids: dict[str, int] | None = None,
    reference: str | None = None,
    reference_scores: dict[str, float | None] | None = None,
) -> nx.Graph:
    from rdkit import DataStructs

    graph = nx.Graph()
    ids = sorted(planner.nodes)
    graph.add_nodes_from(ids)
    fps = morgan_fingerprints(planner.nodes.values())
    vectors = [fps[key] for key in ids]
    pairs = set()
    for source in ids:
        if expand and source not in focus:
            continue
        similarities = DataStructs.BulkTanimotoSimilarity(fps[source], vectors)
        targets = sorted(
            (
                (-score, target)
                for score, target in zip(similarities, ids)
                if source != target
                and (
                    component_ids is None
                    or component_ids[source] != component_ids[target]
                )
            ),
        )
        pairs.update(tuple(sorted((source, target))) for _, target in targets[:limit])
        if not expand and source in focus:
            pairs.update(tuple(sorted((source, target))) for _, target in targets)
    for edge in planner.network.edges:
        if edge.pair <= graph.nodes and (
            edge.score >= planner.network.minimum_score or edge.weak_accepted
        ):
            graph.add_edge(edge.source_id, edge.target_id, score=edge.score, edge=edge)
            pairs.discard(tuple(sorted(edge.pair)))
    if pairs:
        report_stage(
            "Expand candidate mappings" if expand else "Score candidate mappings",
            total=len(pairs),
        )
    for index, pair in enumerate(sorted(pairs), 1):
        choices = planner.propose(*pair)
        if reference_scores is not None and reference in pair:
            other = pair[1] if pair[0] == reference else pair[0]
            reference_scores[other] = choices[0].score if choices else None
        if choices and (
            include_weak or choices[0].score >= planner.network.minimum_score
        ):
            edge = choices[0]
            graph.add_edge(edge.source_id, edge.target_id, score=edge.score, edge=edge)
        report_advance(index)
    return graph


def suggest_connections(planner: Planner) -> tuple[list[Edge], int]:
    """Find the strongest set of links between current components without replacing edges."""
    groups = components(planner.network)
    if len(groups) < 2:
        return [], len(groups)
    component_ids = {key: index for index, group in enumerate(groups) for key in group}
    graph = candidate_graph(
        planner, set(), include_weak=True, component_ids=component_ids
    )
    forest = nx.utils.UnionFind(range(len(groups)))
    links = []
    remaining = len(groups)
    for edge in sorted(
        (data["edge"] for _, _, data in graph.edges(data=True)),
        key=lambda edge: (-edge.score, edge.edge_id),
    ):
        a, b = component_ids[edge.source_id], component_ids[edge.target_id]
        if forest[a] != forest[b]:
            forest.union(a, b)
            links.append(edge)
            remaining -= 1
    return links, remaining


def coverage(
    ids: Iterable[str], bins: dict[str, int], values: dict[str, float], quota: float
) -> tuple:
    ids = tuple(ids)
    counted = Counter(bins[key] for key in ids if key in bins)
    measured = [values[key] for key in ids if key in values]
    return (
        len(counted),
        (max(measured) - min(measured)) if measured else 0,
        sum(min(n, quota) for n in counted.values()),
        len(measured),
    )


def select_subset(
    graph: nx.Graph,
    roots: list[str],
    bins: dict[str, int],
    values: dict[str, float],
    budget: int,
    *,
    star: bool = False,
    required: str | None = None,
    priority: Edge | None = None,
) -> tuple[set[str], str]:
    """Grow connected subsets, allowing one intermediate per growth step."""
    quota = budget / len(set(bins.values()))
    best = None
    for root in roots:
        selected = {root}
        if required and required != root:
            if not graph.has_edge(root, required):
                continue
            selected.add(required)
        scores = []
        if priority is not None:
            selected.update(priority.pair)
            scores.append(priority.score)
        while len(selected) < budget:
            frontier = {root} if star else selected
            routes = {}
            for inside in sorted(frontier):
                for node, data in graph[inside].items():
                    if node in selected:
                        continue
                    route = (node,)
                    routes[route] = max(routes.get(route, 0.0), data["score"])
                    if not star and len(selected) + 2 <= budget:
                        for other, tail in graph[node].items():
                            if other not in selected and other in bins:
                                route = (node, other)
                                score = min(data["score"], tail["score"])
                                routes[route] = max(routes.get(route, 0.0), score)
            if not routes:
                break
            measured = [values[key] for key in selected if key in values]
            counts = Counter(bins[key] for key in selected if key in bins)
            balanced = sum(min(count, quota) for count in counts.values())
            extrema = (min(measured), max(measured)) if measured else ()

            best_route = None
            for route, score in sorted(routes.items()):
                arriving = Counter(bins[key] for key in route if key in bins)
                energies = (*extrema, *(values[key] for key in route if key in values))
                grade = (
                    len(counts) + sum(key not in counts for key in arriving),
                    max(energies) - min(energies) if energies else 0,
                    balanced
                    + sum(
                        min(quota, counts[key] + count) - min(quota, counts[key])
                        for key, count in arriving.items()
                    ),
                    len(measured) + sum(arriving.values()),
                    -len(route),
                    score,
                )
                if best_route is None or grade > best_route[0]:
                    best_route = grade, route, score
            _, route, score = best_route
            selected.update(route)
            scores.append(score)
        rank = (
            coverage(selected, bins, values, quota),
            min(scores, default=0),
            -len(selected),
        )
        if best is None or rank > best[0]:
            best = rank, selected, root
    if best is None:
        raise ValueError("The proposed hub cannot connect to the selected reference")
    return best[1], best[2]


def native_edges(
    planner: Planner, graph: nx.Graph, mode: str, hub: str | None
) -> list[Edge]:
    """Adapt cached reviewed candidates to OpenFE's native topology planners."""
    from gufe import AtomMapper

    openfe = openfe_runtime()
    from .planner import component

    class CachedMapper(AtomMapper):
        def __init__(self, edges):
            self.edges = edges
            self.mappings = {}
            for source, target, pairs in edges:
                self.mappings[source, target] = dict(pairs)
                self.mappings[target, source] = {b: a for a, b in pairs}

        @classmethod
        def _defaults(cls):
            return {}

        def _to_dict(self):
            return {"edges": self.edges}

        @classmethod
        def _from_dict(cls, dct):
            return cls(**dct)

        def suggest_mappings(self, a, b):
            mapping = self.mappings.get((a.name, b.name))
            if mapping:
                yield openfe.LigandAtomMapping(a, b, mapping)

    def score(mapping):
        return graph[mapping.componentA.name][mapping.componentB.name]["score"]

    ligands = [component(planner.nodes[key]) for key in sorted(graph)]
    for ligand in ligands:
        planner.native.setdefault(ligand.name, ligand)
    mapper = CachedMapper(
        sorted(
            (edge.source_id, edge.target_id, sorted(edge.atom_map.items()))
            for _, _, edge in graph.edges(data="edge")
        )
    )
    native = openfe.ligand_network_planning
    if mode == "star":
        central = next(node for node in ligands if node.name == hub)
        result = native.generate_radial_network(
            [node for node in ligands if node != central], central, mapper, scorer=score
        )
    elif mode == "spanning_tree":
        result = native.generate_minimal_spanning_network(
            ligands, mapper, score, progress=False
        )
    elif mode == "redundant":
        result = native.generate_minimal_redundant_network(
            ligands, mapper, score, progress=False
        )
    else:
        result = native.generate_lomap_network(
            ligands,
            mapper,
            score,
            distance_cutoff=1
            - max(
                1e-6,
                math.nextafter(
                    min(score for _, _, score in graph.edges(data="score")), 0
                ),
            ),
            require_cycle_covering=True,
        )
    # Topology is undirected; keep the original mapping direction and identity.
    edges = {
        graph[mapping.componentA.name][mapping.componentB.name]["edge"].edge_id: graph[
            mapping.componentA.name
        ][mapping.componentB.name]["edge"]
        for mapping in result.edges
    }
    return [edges[key] for key in sorted(edges)]


def bounded_edges(
    graph: nx.Graph,
    preferred: list[Edge],
    budget: int,
    cycle_limit: int,
    *,
    priority: Edge | None = None,
) -> tuple[list[Edge], set[str]]:
    """Keep a connected backbone and add edges that close short local cycles."""
    preferred_ids = {edge.edge_id for edge in preferred}
    ranked = sorted(
        (data["edge"] for _, _, data in graph.edges(data=True)),
        key=lambda edge: (
            priority is None or edge.edge_id != priority.edge_id,
            edge.edge_id not in preferred_ids,
            -edge.score,
            edge.edge_id,
        ),
    )
    tree = nx.Graph()
    tree.add_nodes_from(graph)
    forest = nx.utils.UnionFind(graph)
    result = []
    for edge in ranked:
        a, b = edge.source_id, edge.target_id
        if forest[a] != forest[b]:
            forest.union(a, b)
            tree.add_edge(a, b)
            result.append(edge)
    covered = set()
    while len(result) < budget:
        # Find one canonical shortest path for each extra link.
        choices = []
        paths = {}
        for edge in ranked:
            a, b = edge.source_id, edge.target_id
            if tree.has_edge(a, b):
                continue
            if a not in paths:
                paths[a] = nx.single_source_shortest_path(
                    tree, a, cutoff=cycle_limit - 1
                )
            route = paths[a].get(b)
            if route:
                choices.append((edge, set(route)))
        if not choices:
            break
        edge, route = max(
            choices,
            key=lambda item: (
                len(item[1] - covered),
                item[0].edge_id in preferred_ids,
                item[0].score,
                item[0].edge_id,
            ),
        )
        if route <= covered:
            break
        covered.update(route)
        tree.add_edge(edge.source_id, edge.target_id)
        result.append(edge)
    return result, covered


def candidate_roots(graph: nx.Graph, bins: dict[str, int]) -> list[str]:
    """Try hubs from multiple compatible series and affinity regions."""

    def degree(key: str) -> tuple[int, str]:
        return -graph.degree(key), key

    components = sorted(
        nx.connected_components(graph),
        key=lambda group: (
            -len({bins[key] for key in group if key in bins}),
            -len(group),
            min(group),
        ),
    )
    roots = [
        key
        for group in components[:4]
        if len(group) > 1
        for key in sorted(group, key=degree)[:2]
    ]
    representatives = {}
    for key in sorted(graph, key=degree):
        if key in bins and graph.degree(key):
            representatives.setdefault(bins[key], key)
    return list(
        dict.fromkeys(
            [*roots, *representatives.values(), *sorted(graph, key=degree)[:1]]
        )
    )[:12]


def dataset_roots(
    graph: nx.Graph,
    bins: dict[str, int],
    values: dict[str, float],
    budget: int,
    reference: str | None,
    hub: str | None,
    *,
    star: bool,
) -> list[str]:
    fixed = (hub or reference) if star else reference
    if fixed:
        return [fixed]
    if not star:
        return candidate_roots(graph, bins)
    quota = budget / len(set(bins.values()))
    # Rank candidates by the affinity coverage of their direct spokes.
    return sorted(
        graph,
        key=lambda key: (
            coverage([key, *graph[key]], bins, values, quota),
            graph.degree(key, weight="score"),
            key,
        ),
        reverse=True,
    )[:12]


def comparison_graph(
    graph: nx.Graph,
    base: Network,
    diagnostics: dict,
    include_weak: bool,
    hub: str | None,
) -> nx.Graph:
    """Keep approved connectivity, optionally previewing the highest viable weaker cutoff."""
    accepted = graph.copy()
    accepted.remove_edges_from(
        (a, b)
        for a, b, edge in graph.edges(data="edge")
        if edge.score < base.minimum_score and not edge.weak_accepted
    )
    groups = sorted(
        nx.connected_components(accepted), key=lambda group: (-len(group), min(group))
    )
    labels = {node.ligand_id: node.display_name for node in base.nodes}
    diagnostics["components"] = [
        [labels[key] for key in sorted(group)] for group in groups
    ]
    diagnostics["minimum_score"] = base.minimum_score
    if not nx.is_connected(graph):
        return accepted

    # Use the strongest feasible bottleneck, either to connect groups or to
    # complete a star once reviewed mappings already connect the whole set.
    for _, _, data in graph.edges(data=True):
        edge = data["edge"]
        data["connectivity_score"] = (
            max(edge.score, base.minimum_score) if edge.weak_accepted else edge.score
        )
    if len(groups) > 1:
        tree = nx.maximum_spanning_tree(graph, weight="connectivity_score")
        floor = min(data["connectivity_score"] for _, _, data in tree.edges(data=True))
    else:
        hubs = [hub] if hub is not None else list(graph)
        if any(accepted.degree(key) == len(graph) - 1 for key in hubs):
            return accepted
        floor = max(
            (
                min(data["connectivity_score"] for data in graph[key].values())
                for key in hubs
                if graph.degree(key) == len(graph) - 1
            ),
            default=None,
        )
        if floor is None:
            return accepted
    diagnostics["connecting_score"] = floor
    if include_weak:
        accepted.add_edges_from(
            (a, b, data)
            for a, b, data in graph.edges(data=True)
            if data["score"] >= floor
        )
        diagnostics["previewing_weaker_mappings"] = True
    return accepted


def topology_proposals(
    base: Network,
    poses: list[Ligand],
    *,
    reference: str | None = None,
    hub: str | None = None,
    settings: ValidationSettings | None = None,
    all_bins: dict[str, int] | None = None,
    affinity_values: dict[str, float] | None = None,
    modes: Iterable[str] = TOPOLOGIES,
    diagnostics: dict | None = None,
    include_weak: bool = False,
    prioritize_reference_analogue: bool = False,
    reference_scores: dict[str, float | None] | None = None,
) -> tuple[dict[str, Network], list[dict]]:
    modes = tuple(modes)
    planner = Planner(base)
    planner.nodes = {node.ligand_id: node for node in poses}
    graph = candidate_graph(
        planner,
        {reference, hub},
        include_weak=diagnostics is not None,
        reference=reference,
        reference_scores=reference_scores,
    )
    if diagnostics is not None:
        graph = comparison_graph(
            graph, base, diagnostics, include_weak, hub or reference
        )
    if settings:
        bins = all_bins or {}
        values = affinity_values or {}
        budget = min(settings.ligand_budget, settings.transformation_budget + 1)
        star_only = modes == ("star",)
        trial = dataset_roots(
            graph, bins, values, budget, reference, hub, star=star_only
        )
        try:
            initial, _ = select_subset(
                graph,
                trial,
                bins,
                values,
                budget,
                star=star_only,
                required=reference,
            )
        except ValueError:
            initial = set()
        missing = set(bins.values()) - {bins[key] for key in initial if key in bins}
        if missing or len(initial) < 2:
            focus = {
                key
                for key in graph
                if bins.get(key) in missing or graph.degree(key) == 0
            }
            expanded = candidate_graph(
                planner,
                focus | set(trial),
                16,
                expand=True,
                reference=reference,
                reference_scores=reference_scores,
            )
            graph.update(expanded)
    else:
        bins, values = {}, {}
    priority = star_priority = None
    if settings and prioritize_reference_analogue:
        priority = priority_edge(graph, planner.nodes, reference, values)
        star_priority = (
            priority_edge(graph, planner.nodes, reference, values, hub=hub)
            if hub and hub != reference and "star" in modes
            else priority
        )
    variants, descriptions = {}, []
    for mode in modes:
        report_stage(f"Evaluate {TOPOLOGIES[mode]}")
        row = {"topology": mode, "label": TOPOLOGIES[mode], "warnings": []}
        descriptions.append(row)
        required_edge = star_priority if mode == "star" else priority
        if prioritize_reference_analogue and required_edge is None:
            if reference not in values:
                row["warnings"].append(
                    "The reference has no usable affinity for prioritizing an analogue."
                )
            else:
                row["warnings"].append(
                    "No tested close analogue with a measured affinity and an eligible direct mapping fits this map."
                )
        try:
            reference_id = reference
            hub_id = hub or reference
            if settings:
                budget = min(settings.ligand_budget, settings.transformation_budget + 1)
                roots = dataset_roots(
                    graph, bins, values, budget, reference, hub, star=mode == "star"
                )
                ids, root = select_subset(
                    graph,
                    roots,
                    bins,
                    values,
                    budget,
                    star=mode == "star",
                    required=reference,
                    priority=required_edge,
                )
                if mode == "star":
                    hub_id = root
                    row["star_hub"] = planner.nodes[root].display_name
                    row["eligible_spokes"] = graph.degree(root)
                    if len(ids) < 2 or not any(key in bins for key in ids):
                        raise ValueError(
                            f"Star hub {row['star_hub']} has no usable set of spokes at cutoff {base.minimum_score:.2f}."
                        )
                if len(ids) < 2 or not any(key in bins for key in ids):
                    raise ValueError(
                        "No connected set with usable affinity and acceptable mappings was found"
                    )
            else:
                ids = set(graph)
            subgraph = graph.subgraph(ids).copy()
            partitions = sorted(
                nx.connected_components(subgraph),
                key=lambda group: (-len(group), min(group)),
            )
            if len(partitions) > 1 and diagnostics is None:
                raise ValueError(
                    f"Acceptable mappings form disconnected groups of sizes {[len(group) for group in partitions]}"
                )
            preferred = []
            for group in partitions:
                if len(group) == 1:
                    continue
                part = subgraph.subgraph(group)
                chosen_hub = (
                    hub_id
                    if hub_id in part
                    else min(
                        part,
                        key=lambda key: (
                            -part.degree(key),
                            -part.degree(key, weight="score"),
                            key,
                        ),
                    )
                )
                if mode == "star" and part.degree(chosen_hub) < len(part) - 1:
                    missing = [
                        planner.nodes[key].display_name
                        for key in sorted(part)
                        if key != chosen_hub and not part.has_edge(chosen_hub, key)
                    ]
                    shown = ", ".join(missing[:5]) + (
                        f" and {len(missing) - 5} others" if len(missing) > 5 else ""
                    )
                    raise ValueError(
                        f"Star hub {planner.nodes[chosen_hub].display_name} lacks eligible links to {shown}."
                    )
                try:
                    preferred.extend(native_edges(planner, part, mode, chosen_hub))
                except (ValueError, RuntimeError, nx.NetworkXException):
                    if not settings or mode not in {"redundant", "lomap"}:
                        raise
                    row["warnings"].append(
                        f"The full {TOPOLOGIES[mode]} design was infeasible. The preview uses a connected backbone with feasible short cycles."
                    )
            if settings and mode in {"redundant", "lomap"}:
                edges, covered = bounded_edges(
                    subgraph,
                    preferred,
                    settings.transformation_budget,
                    settings.max_closure_cycle,
                    priority=required_edge,
                )
            else:
                edges = (
                    retain_tree_edge(preferred, required_edge)
                    if required_edge and mode == "spanning_tree"
                    else preferred
                )
                trial_graph = nx.Graph((e.source_id, e.target_id) for e in edges)
                covered = set().union(*map(set, nx.cycle_basis(trial_graph)))
            network = Network.model_validate(
                {
                    **base.model_dump(),
                    "nodes": [planner.nodes[key] for key in sorted(ids)],
                    "edges": edges,
                    "selected_edge_ids": None,
                    "topology": mode,
                    "reference_id": reference_id,
                    "reference_dg": base.reference_dg
                    if reference_id == base.reference_id
                    else None,
                    "validation": settings or base.validation,
                }
            )
            mapped = nx.Graph(
                (edge.source_id, edge.target_id) for edge in network.edges
            )
            if not network.edges or (
                diagnostics is None and len(components(network)) != 1
            ):
                raise ValueError("This topology did not produce a connected network")
            if diagnostics is not None and len(components(network)) != len(partitions):
                raise ValueError("This topology could not connect every mapped group")
            unreviewed = sum(
                edge.score < network.minimum_score and not edge.weak_accepted
                for edge in network.edges
            )
            if unreviewed:
                row["warnings"].append(
                    f"{unreviewed} mappings below the cutoff require individual review before saving."
                )
            row.update(
                ligands=len(ids),
                transformations=len(network.edges),
                weakest_score=min(edge.score for edge in network.edges),
                cycle_coverage=len(covered),
                mapped_ligands=len(mapped),
                mapped_components=nx.number_connected_components(mapped),
                unreviewed_weak=unreviewed,
                bins=dict(Counter(bins[key] for key in ids if key in bins)),
                available_bins=dict(Counter(bins.values())),
            )
            if settings:
                row["available_bins"] = {
                    index: row["available_bins"].get(index, 0)
                    for index in range(settings.affinity_bins)
                }
                if len(ids) < settings.ligand_budget:
                    row["warnings"].append(
                        f"Selected {len(ids)} of the {settings.ligand_budget} requested ligands within the mapping and transformation limits"
                    )
            if bins and set(row["bins"]) != set(bins.values()):
                omitted = sorted(
                    1 + index for index in set(bins.values()) - set(row["bins"])
                )
                row["warnings"].append(
                    f"Affinity bins without a selected ligand: {omitted}"
                )
            if settings and mode in {"redundant", "lomap"} and not covered:
                row["warnings"].append(
                    "No short closure fits the mapping and budget limits. This proposal is a tree."
                )
            if len(covered) < len(ids):
                row["warnings"].append(
                    f"{len(ids) - len(covered)} ligands lack a closure cycle"
                )
            distance = max(
                nx.diameter(mapped.subgraph(group))
                for group in nx.connected_components(mapped)
            )
            row["longest_shortest_path"] = distance
            if distance > 6:
                row["warnings"].append(
                    f"Some ligand pairs are {distance} transformations apart"
                )
            if required_edge is not None:
                partner = next(iter(required_edge.pair - {reference}))
                row["priority_comparison"] = {
                    "ligand_id": partner,
                    "ligand": planner.nodes[partner].display_name,
                    "edge_id": required_edge.edge_id,
                    "experimental_ddg": values[partner] - values[reference],
                }
            variants[mode] = network
        except (ValueError, RuntimeError, nx.NetworkXException) as error:
            row["warnings"].append(str(error))
    return variants, descriptions
