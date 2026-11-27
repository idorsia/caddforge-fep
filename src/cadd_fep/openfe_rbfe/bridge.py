"""Bounded bridge proposals using supplied ligands and endpoint substituents."""

from __future__ import annotations

from itertools import combinations, pairwise, product

from .network import Edge, Ligand, Network, ligand_from_mol
from .planner import Planner


def _generated(network: Network, a: Ligand, b: Ligand) -> list[Ligand]:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdFMCS, rdRGroupDecomposition

    parents = [Chem.RemoveHs(node.molecule()) for node in (a, b)]
    core = rdFMCS.FindMCS(
        parents,
        timeout=3,
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        bondCompare=rdFMCS.BondCompare.CompareOrderExact,
        matchChiralTag=True,
    )
    if core.canceled or core.numAtoms < 4:
        return []
    scaffold = Chem.MolFromSmarts(core.smartsString)
    if scaffold is None:
        return []
    rows, unmatched = rdRGroupDecomposition.RGroupDecompose([scaffold], parents)
    if unmatched or len(rows) != 2:
        return []
    keys = sorted((set(rows[0]) | set(rows[1])) - {"Core"})
    if not 2 <= len(keys) <= 6 or any(key not in row for key in keys for row in rows):
        return []
    receptor = []
    for line in network.receptor_pdb.splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[76:78].strip() != "H":
            try:
                receptor.append([float(line[i : i + 8]) for i in (30, 38, 46)])
            except ValueError:
                continue
    for cofactor in network.cofactors:
        mol = cofactor.molecule()
        coordinates = mol.GetConformer().GetPositions()
        receptor.extend(
            coordinates[atom.GetIdx()]
            for atom in mol.GetAtoms()
            if atom.GetAtomicNum() > 1
        )
    import numpy as np
    from scipy.spatial import cKDTree

    clashes = cKDTree(np.array(receptor)) if receptor else None
    known = {node.canonical_smiles for node in network.nodes}
    found = []
    core_match = parents[0].GetSubstructMatch(scaffold)
    for choices in product((0, 1), repeat=len(keys)):
        if len(set(choices)) == 1:
            continue
        try:
            groups = {
                "Core": rows[0]["Core"],
                **{key: rows[choice][key] for key, choice in zip(keys, choices)},
            }
            candidate = Chem.molzip(groups)
            Chem.SanitizeMol(candidate)
            match = candidate.GetSubstructMatch(scaffold, useChirality=True)
            if not match or not core_match:
                continue
            candidate = Chem.AddHs(candidate)
            positions = parents[0].GetConformer()
            constraint = {
                i: positions.GetAtomPosition(j) for i, j in zip(match, core_match)
            }
            if (
                AllChem.EmbedMolecule(candidate, coordMap=constraint, randomSeed=8245)
                != 0
            ):
                continue
            AllChem.AlignMol(
                candidate, parents[0], atomMap=list(zip(match, core_match))
            )
            forcefield = AllChem.UFFGetMoleculeForceField(candidate)
            for i, point in constraint.items():
                candidate.GetConformer().SetAtomPosition(i, point)
                forcefield.AddFixedPoint(i)
            forcefield.Initialize()
            forcefield.Minimize(maxIts=150)
            xyz = [
                candidate.GetConformer().GetAtomPosition(atom.GetIdx())
                for atom in candidate.GetAtoms()
                if atom.GetAtomicNum() > 1
            ]
            if clashes is not None and any(
                distance < 1.6 for distance in clashes.query(xyz)[0]
            ):
                continue
            node = ligand_from_mol(
                candidate,
                f"Bridge {len(found) + 1} · {a.display_name} / {b.display_name}",
                f"{a.ligand_id}/{b.ligand_id}",
                len(found) + 1,
                "generated",
            )
            if node.canonical_smiles not in known:
                found.append(node)
                known.add(node.canonical_smiles)
        except (RuntimeError, ValueError):
            continue
    return found


def _paths(network: Network, a: str, b: str, generated: list[Ligand]) -> list[dict]:
    import networkx as nx
    from rdkit import DataStructs
    from rdkit.Chem import rdFingerprintGenerator

    draft = network.model_copy(update={"nodes": [*network.nodes, *generated]})
    planner = Planner(draft)
    generator = rdFingerprintGenerator.GetMorganGenerator(radius=2)
    fps = {
        key: generator.GetFingerprint(node.molecule())
        for key, node in planner.nodes.items()
    }
    ids = sorted(
        fps,
        key=lambda key: (
            -max(
                DataStructs.TanimotoSimilarity(fps[key], fps[endpoint])
                for endpoint in (a, b)
            ),
            key,
        ),
    )
    shortlist = set(ids[:18]) | {a, b} | {node.ligand_id for node in generated[:8]}
    graph = nx.Graph()
    graph.add_nodes_from(shortlist)
    existing = {edge.pair: edge for edge in network.edges}
    for source, target in combinations(sorted(shortlist), 2):
        pair = frozenset((source, target))
        if pair == {a, b}:
            continue
        edge = existing.get(pair)
        if edge is None:
            choices = planner.propose(source, target)
            edge = choices[0] if choices else None
        if edge is not None and edge.score >= network.minimum_score:
            graph.add_edge(source, target, record=edge)
    best = []
    for route in nx.all_simple_paths(graph, a, b, cutoff=4):
        items: list[Edge] = [graph.edges[pair]["record"] for pair in pairwise(route)]
        new = sum(edge.pair not in existing for edge in items)
        score = min(edge.score for edge in items)
        best.append(((-score, new, len(route), route), items))
    return [
        {
            "nodes": [planner.nodes[key].model_dump(mode="json") for key in rank[3]],
            "edges": [edge.model_dump(mode="json") for edge in edges],
            "weakest_score": -rank[0],
            "new_transformations": rank[1],
        }
        for rank, edges in sorted(best, key=lambda item: item[0])[:3]
    ]


def suggest(network: Network, a: str, b: str) -> list[dict]:
    nodes = {node.ligand_id: node for node in network.nodes}
    if a == b or a not in nodes or b not in nodes:
        raise ValueError("Select two different ligands")
    existing = _paths(network, a, b, [])
    return existing or _paths(network, a, b, _generated(network, nodes[a], nodes[b]))
