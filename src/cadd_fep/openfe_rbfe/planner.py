"""OpenFE atom mapping and incremental network planning."""

from __future__ import annotations

from collections.abc import Iterable
from importlib.metadata import PackageNotFoundError, version
from itertools import combinations
from pathlib import Path
from typing import TYPE_CHECKING

from caddforge.core.compression import smart_open

from .network import Edge, Ligand, Network, edge_id, ligand_from_mol, load_bundle

if TYPE_CHECKING:
    from rdkit.DataStructs import ExplicitBitVect

REQUIRED_OPENFE_VERSION = "1.13.0"


def morgan_fingerprints(nodes: Iterable[Ligand]) -> dict[str, ExplicitBitVect]:
    """Return radius-2, 2048-bit Morgan fingerprints of the prepared ligands."""
    from rdkit.Chem import rdFingerprintGenerator

    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return {node.ligand_id: generator.GetFingerprint(node.molecule()) for node in nodes}


def installed_openfe_version() -> str | None:
    """Read the OpenFE distribution version without importing the engine."""
    try:
        return version("openfe")
    except PackageNotFoundError:
        return None


def openfe_runtime():
    installed = installed_openfe_version()
    if installed is None:
        raise ValueError(f"Install OpenFE {REQUIRED_OPENFE_VERSION} for Hybrid RBFE")
    if installed != REQUIRED_OPENFE_VERSION:
        raise ValueError(
            f"Hybrid RBFE requires OpenFE {REQUIRED_OPENFE_VERSION}. Installed version is {installed}"
        )
    try:
        import openfe
    except ImportError as error:
        raise ValueError(
            f"Install the qualified OpenFE {REQUIRED_OPENFE_VERSION} environment: {error}"
        ) from error
    return openfe


def component(node: Ligand):
    mol = node.molecule()
    mol.SetProp("_Name", node.ligand_id)
    return openfe_runtime().SmallMoleculeComponent.from_rdkit(mol)


def validate_mapping(
    first: Ligand, second: Ligand, mapping: dict[int, int], allow_charge: bool
) -> None:
    a, b = first.molecule(), second.molecule()
    delta = abs(first.formal_charge - second.formal_charge)
    if delta > int(allow_charge):
        raise ValueError(f"Unsupported net charge change ({delta})")
    if not mapping or len(set(mapping.values())) != len(mapping):
        raise ValueError("Atom mapping must be one-to-one")
    for i, j in mapping.items():
        if not (0 <= i < a.GetNumAtoms() and 0 <= j < b.GetNumAtoms()):
            raise ValueError("Mapped atom index is out of range")
        left, right = a.GetAtomWithIdx(i), b.GetAtomWithIdx(j)
        if (
            left.GetAtomicNum() != right.GetAtomicNum()
            or left.IsInRing() != right.IsInRing()
        ):
            raise ValueError("Mapped elements and ring membership must agree")
        if left.HasProp("_CIPCode") and right.HasProp("_CIPCode"):
            neighbors = sorted(
                atom.GetIdx()
                for atom in left.GetNeighbors()
                if atom.GetIdx() in mapping
                and b.GetBondBetweenAtoms(j, mapping[atom.GetIdx()])
            )
            if len(neighbors) >= 3:
                from numpy.linalg import det

                positions_a = a.GetConformer().GetPositions()
                positions_b = b.GetConformer().GetPositions()
                left_side = det(positions_a[neighbors[:3]] - positions_a[i])
                right_side = det(
                    positions_b[[mapping[node] for node in neighbors[:3]]]
                    - positions_b[j]
                )
                if left_side * right_side <= 0:
                    raise ValueError(
                        "Mapped stereocentres require compatible configurations"
                    )
            elif left.GetProp("_CIPCode") != right.GetProp("_CIPCode"):
                raise ValueError(
                    "Insufficient mapped neighbours to verify stereochemistry"
                )
    if sum(a.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in mapping) < 4:
        raise ValueError("At least four mapped heavy atoms are required")
    for i, k in combinations(mapping, 2):
        x, y = (
            a.GetBondBetweenAtoms(i, k),
            b.GetBondBetweenAtoms(mapping[i], mapping[k]),
        )
        if (x is None) != (y is None):
            raise ValueError("Mapping would form or break a bond")
        if (
            x
            and y
            and (x.GetBondType() != y.GetBondType() or x.IsInRing() != y.IsInRing())
        ):
            raise ValueError("Mapped bond order and ring membership must agree")


def components(network: Network, edges: list[Edge] | None = None) -> list[list[str]]:
    import networkx as nx

    graph = nx.Graph()
    graph.add_nodes_from(n.ligand_id for n in network.nodes)
    graph.add_edges_from(
        (e.source_id, e.target_id) for e in (network.edges if edges is None else edges)
    )
    return sorted(sorted(group) for group in nx.connected_components(graph))


class Planner:
    def __init__(self, network: Network):
        self.network = network
        self.nodes = {node.ligand_id: node for node in network.nodes}
        self.native = {}
        self.cache: dict[tuple[str, str], list[Edge]] = {}

    def propose(self, source: str, target: str) -> list[Edge]:
        key = source, target
        if key in self.cache:
            return self.cache[key]
        a, b = self.nodes[source], self.nodes[target]
        if source == target or abs(a.formal_charge - b.formal_charge) > int(
            self.network.allow_charge_change
        ):
            return []
        openfe = openfe_runtime()
        for node in (a, b):
            if node.ligand_id not in self.native:
                self.native[node.ligand_id] = component(node)
        ma, mb = self.native[source], self.native[target]
        choices = {}
        for candidate in openfe.KartografAtomMapper().suggest_mappings(ma, mb):
            mapping = candidate.componentA_to_componentB
            try:
                validate_mapping(a, b, mapping, self.network.allow_charge_change)
            except ValueError:
                continue
            identifier = edge_id(source, target, mapping)
            choices[identifier] = Edge(
                edge_id=identifier,
                source_id=source,
                target_id=target,
                atom_map=mapping,
                score=float(openfe.lomap_scorers.default_lomap_score(candidate)),
            )
        ordered = sorted(choices.values(), key=lambda edge: (-edge.score, edge.edge_id))
        self.cache[key] = ordered
        return ordered

    def score_existing(self, edge: Edge) -> float:
        openfe = openfe_runtime()
        for identifier in (edge.source_id, edge.target_id):
            if identifier not in self.native:
                self.native[identifier] = component(self.nodes[identifier])
        mapping = openfe.LigandAtomMapping(
            self.native[edge.source_id],
            self.native[edge.target_id],
            edge.atom_map,
        )
        return float(openfe.lomap_scorers.default_lomap_score(mapping))

    def candidates(self, pairs):
        for source, target in pairs:
            choices = self.propose(source, target)
            if choices and choices[0].score >= self.network.minimum_score:
                yield choices[0]

    def auto(self, added: set[str]) -> Network:
        import networkx as nx
        from rdkit import DataStructs

        graph = nx.Graph()
        graph.add_nodes_from(self.nodes)
        graph.add_edges_from((e.source_id, e.target_id) for e in self.network.edges)
        membership = {
            n: i
            for i, group in enumerate(nx.connected_components(graph))
            for n in group
        }
        # Rank inexpensive fingerprints first to bound expensive pose mappings.
        fps = morgan_fingerprints(self.nodes.values())
        pairs = set()
        for source in sorted(self.nodes):
            targets = (
                target
                for target in self.nodes
                if source != target
                and (
                    source in added
                    or target in added
                    or membership[source] != membership[target]
                )
            )
            ranked = sorted(
                targets,
                key=lambda target: (
                    -DataStructs.TanimotoSimilarity(fps[source], fps[target]),
                    target,
                ),
            )
            pairs.update(
                tuple(sorted((source, target)))
                for target in ranked[:16]
                if not graph.has_edge(source, target)
            )
        candidates = sorted(
            self.candidates(sorted(pairs)), key=lambda e: (-e.score, e.edge_id)
        )
        forest = nx.utils.UnionFind(self.nodes)
        for edge in self.network.edges:
            forest.union(edge.source_id, edge.target_id)
        edges = list(self.network.edges)
        redundant = []
        for edge in candidates:
            if forest[edge.source_id] == forest[edge.target_id]:
                redundant.append(edge)
                continue
            forest.union(edge.source_id, edge.target_id)
            edges.append(edge)
        graph.add_edges_from((edge.source_id, edge.target_id) for edge in edges)
        cycled = {forest[cycle[0]] for cycle in nx.cycle_basis(graph)}
        for edge in redundant:
            group = forest[edge.source_id]
            if group not in cycled:
                edges.append(edge)
                cycled.add(group)
        return Network.model_validate(
            {**self.network.model_dump(), "edges": edges, "selected_edge_ids": None}
        )


def combine(base: Network, incoming: Network) -> Network:
    if base.receptor_key != incoming.receptor_key:
        raise ValueError("Networks use different receptor or cofactor states")
    if base.validation and incoming.validation:
        comparison = {
            "affinity_field",
            "assay_label",
            "measurement",
            "unit",
            "temperature_kelvin",
        }
        if base.validation.model_dump(
            include=comparison
        ) != incoming.validation.model_dump(include=comparison):
            raise ValueError("Networks use different experimental affinity definitions")
    nodes = {node.ligand_id: node for node in base.nodes}
    names = {node.display_name: node.ligand_id for node in base.nodes}
    for node in incoming.nodes:
        old = nodes.get(node.ligand_id)
        if old and old.partial_charges != node.partial_charges:
            raise ValueError(f"Resolve conflicting charges for {node.display_name}")
        if node.display_name in names and names[node.display_name] != node.ligand_id:
            raise ValueError(
                f"Resolve conflicting chemistry or pose for {node.display_name}"
            )
        if old and old.affinity and node.affinity and old.affinity != node.affinity:
            raise ValueError(
                f"Resolve conflicting experimental affinities for {node.display_name}"
            )
        if not old or (not old.affinity and node.affinity):
            nodes[node.ligand_id] = node
    edges = {edge.pair: edge for edge in base.edges}
    for edge in incoming.edges:
        old = edges.get(edge.pair)
        if old and old.edge_id != edge.edge_id:
            raise ValueError(
                f"Resolve competing directed mappings for {sorted(edge.pair)}"
            )
        edges.setdefault(edge.pair, edge)
    return Network.model_validate(
        {
            **base.model_dump(),
            "receptor_filename": base.receptor_filename or incoming.receptor_filename,
            "nodes": list(nodes.values()),
            "edges": list(edges.values()),
            "selected_edge_ids": None,
            "validation": base.validation or incoming.validation,
            "reference_id": base.reference_id or incoming.reference_id,
            "reference_dg": base.reference_dg
            if base.reference_id
            else incoming.reference_dg,
            "edge_results": list(
                {**incoming.matching_results(), **base.matching_results()}.values()
            ),
        }
    )


def validate_review(
    network: Network, *, execution: bool = False, verify_scores: bool = True
) -> None:
    planner = Planner(network)
    for node in [*network.nodes, *network.cofactors]:
        node.molecule()
    for edge in network.edges:
        validate_mapping(
            planner.nodes[edge.source_id],
            planner.nodes[edge.target_id],
            edge.atom_map,
            network.allow_charge_change,
        )
        score = planner.score_existing(edge) if verify_scores else edge.score
        if abs(score - edge.score) > 1e-7:
            raise ValueError(
                f"Mapping score changed for {edge.edge_id}; review the edge again"
            )
        if edge.score < network.minimum_score and not edge.weak_accepted:
            raise ValueError(f"Review the weak mapping {edge.edge_id} before saving")
    if execution:
        if not network.selected_edges:
            raise ValueError("Select at least one transformation")
        if network.selected_edge_ids is None and len(components(network)) > 1:
            raise ValueError("Select the components to run explicitly")


def import_network(path: Path, base: Network | None) -> Network:
    if path.suffix.lower() == ".zip":
        return load_bundle(path)
    if base is None:
        raise ValueError(
            "Select a prepared receptor before importing an external network"
        )
    if path.stat().st_size > 32 * 1024 * 1024:
        raise ValueError("External network exceeds the size limit")
    if path.suffix.lower() == ".graphml":
        native = openfe_runtime().LigandNetwork.from_graphml(path.read_text())
        nodes = {
            n.key: ligand_from_mol(n.to_rdkit(), n.name, path.name, i, "graphml")
            for i, n in enumerate(sorted(native.nodes, key=lambda n: str(n.key)), 1)
        }
        edges = []
        for mapping in sorted(native.edges, key=lambda e: str(e.key)):
            a, b = nodes[mapping.componentA.key], nodes[mapping.componentB.key]
            validate_mapping(
                a, b, mapping.componentA_to_componentB, base.allow_charge_change
            )
            identifier = edge_id(
                a.ligand_id, b.ligand_id, mapping.componentA_to_componentB
            )
            score = float(openfe_runtime().lomap_scorers.default_lomap_score(mapping))
            edges.append(
                Edge(
                    edge_id=identifier,
                    source_id=a.ligand_id,
                    target_id=b.ligand_id,
                    atom_map=mapping.componentA_to_componentB,
                    score=score,
                )
            )
        return Network.model_validate(
            {**base.model_dump(), "nodes": list(nodes.values()), "edges": edges}
        )
    from rdkit import Chem

    from cadd_fep.rbfe import load_network

    legacy = load_network(path)
    if legacy.tool_name not in {"openfe-rbfe-septop", "fep/openfe-rbfe-septop"}:
        raise ValueError("Expected a SepTop topology document")
    receptor_paths = {
        item.protein_pdb for item in [*legacy.nodes, *legacy.edges] if item.protein_pdb
    }
    if not receptor_paths:
        raise ValueError(
            "SepTop import requires a verifiable receptor coordinate frame"
        )
    for raw in receptor_paths:
        receptor = Path(raw)
        receptor = receptor if receptor.is_absolute() else path.parent / receptor
        with smart_open(receptor, "rt") as handle:
            if handle.read(len(base.receptor_pdb) + 1) != base.receptor_pdb:
                raise ValueError(
                    "SepTop network uses a different receptor coordinate frame"
                )
    nodes = {
        n.ligand_id: ligand_from_mol(
            Chem.MolFromMolBlock(n.molblock or "", removeHs=False),
            n.display_name,
            path.name,
            i,
            "septop",
        )
        for i, n in enumerate(legacy.nodes, 1)
    }
    draft = base.model_copy(update={"nodes": list(nodes.values()), "edges": []})
    planner = Planner(draft)
    draft.edges = list(
        planner.candidates(
            (nodes[e.source_id].ligand_id, nodes[e.target_id].ligand_id)
            for e in legacy.edges
        )
    )
    return Network.model_validate(draft.model_dump())
