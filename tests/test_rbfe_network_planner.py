from __future__ import annotations

import gzip
import json
from pathlib import Path

from cadd_fep.rbfe import (
    LigandRecord,
    RbfeEdgeModel,
    RbfeNetworkModel,
    RbfeNetworkPlanner,
    RbfePlannerSettings,
    load_network,
)


def _record(
    ligand_id: str,
    *,
    charge: int = 0,
    project: bool = False,
) -> LigandRecord:
    return LigandRecord(
        ligand_id=ligand_id,
        display_name=ligand_id,
        mol=None,
        canonical_smiles=ligand_id,
        formal_charge=charge,
        protein_pdb=None,
        is_project_compound=project,
        clash_score=0.0,
        source_kind="test",
        source_key=ligand_id,
        properties={},
        molblock=None,
    )


def test_planner_separates_charge_buckets_and_prefers_project_hubs(
    monkeypatch, tmp_path: Path
) -> None:
    planner = RbfeNetworkPlanner(
        RbfePlannerSettings(
            compatibility_threshold=0.5,
            project_assignment_threshold=0.4,
            local_cluster_threshold=0.6,
            diagnostic_cycle_edges_per_component=0,
        )
    )
    metrics = {
        frozenset(("proj", "leaf")): (0.8, True),
        frozenset(("proj", "other")): (0.2, False),
        frozenset(("leaf", "other")): (0.75, True),
    }

    def fake_pair_metrics(record_a, record_b):
        similarity, compatible = metrics.get(frozenset((record_a.ligand_id, record_b.ligand_id)), (0.0, False))
        from cadd_fep.rbfe.network import PairMetrics

        return PairMetrics(
            fingerprint_similarity=similarity,
            shape_similarity=similarity,
            similarity=similarity,
            compatible=compatible,
        )

    monkeypatch.setattr(planner, "_pair_metrics", fake_pair_metrics)

    network = planner.build_network(
        tool_name="openfe-rbfe-septop",
        records=[
            _record("proj", project=True),
            _record("leaf"),
            _record("other"),
            _record("charged", charge=1),
        ],
    )

    edge_pairs = {frozenset((edge.source_id, edge.target_id)) for edge in network.edges}
    assert frozenset(("proj", "leaf")) in edge_pairs
    assert all("charged" not in pair for pair in edge_pairs)

    compressed_network = tmp_path / "ligand_network.json.gz"
    with gzip.open(compressed_network, "wt", encoding="utf-8") as handle:
        json.dump(network.model_dump(mode="json"), handle)
    assert load_network(compressed_network) == network


def test_planner_extension_preserves_existing_edges(monkeypatch) -> None:
    planner = RbfeNetworkPlanner(
        RbfePlannerSettings(
            compatibility_threshold=0.5,
            project_assignment_threshold=0.4,
            local_cluster_threshold=0.6,
            diagnostic_cycle_edges_per_component=0,
        )
    )
    metrics = {
        frozenset(("proj", "leaf")): (0.8, True),
        frozenset(("proj", "new_leaf")): (0.7, True),
        frozenset(("leaf", "new_leaf")): (0.6, True),
    }

    def fake_pair_metrics(record_a, record_b):
        similarity, compatible = metrics.get(frozenset((record_a.ligand_id, record_b.ligand_id)), (0.0, False))
        from cadd_fep.rbfe.network import PairMetrics

        return PairMetrics(
            fingerprint_similarity=similarity,
            shape_similarity=similarity,
            similarity=similarity,
            compatible=compatible,
        )

    monkeypatch.setattr(planner, "_pair_metrics", fake_pair_metrics)

    existing_network = RbfeNetworkModel(
        tool_name="openfe-rbfe-septop",
        network_mode="create",
        planner_settings=planner.settings,
        nodes=[_record("proj", project=True).to_node_model(), _record("leaf").to_node_model()],
        edges=[
            RbfeEdgeModel(
                edge_id="proj__leaf",
                source_id="proj",
                target_id="leaf",
                edge_kind="project_radial",
                protein_source_id="proj",
                protein_pdb=None,
                component_id="charge_0_component_1",
                inherited=True,
            )
        ],
    )

    network = planner.build_network(
        tool_name="openfe-rbfe-septop",
        records=[_record("new_leaf")],
        existing_network=existing_network,
        network_mode="extend",
    )

    edge_pairs = {frozenset((edge.source_id, edge.target_id)) for edge in network.edges}
    assert frozenset(("proj", "leaf")) in edge_pairs
    assert frozenset(("proj", "new_leaf")) in edge_pairs


def test_planner_chooses_shared_representative_protein_for_component(tmp_path: Path) -> None:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    protein_a = tmp_path / "protein_a.pdb"
    protein_b = tmp_path / "protein_b.pdb"
    protein_a.write_text(
        "ATOM      1  CA  ALA A   1      50.000  50.000  50.000  1.00 20.00           C\n",
        encoding="utf-8",
    )
    protein_b.write_text(
        "ATOM      1  CA  ALA A   1       0.000   0.000   0.000  1.00 20.00           C\n",
        encoding="utf-8",
    )

    mol_a = Chem.AddHs(Chem.MolFromSmiles("CC"))
    mol_b = Chem.AddHs(Chem.MolFromSmiles("CC"))
    assert mol_a is not None
    assert mol_b is not None
    AllChem.EmbedMolecule(mol_a, randomSeed=7)
    AllChem.EmbedMolecule(mol_b, randomSeed=11)

    planner = RbfeNetworkPlanner(
        RbfePlannerSettings(
            compatibility_threshold=0.0,
            project_assignment_threshold=0.0,
            local_cluster_threshold=0.0,
            max_clash_score=0.35,
            diagnostic_cycle_edges_per_component=0,
        )
    )

    records = [
        LigandRecord(
            ligand_id="proj",
            display_name="proj",
            mol=mol_a,
            canonical_smiles="CC",
            formal_charge=0,
            protein_pdb=protein_a,
            is_project_compound=True,
            clash_score=0.0,
            source_kind="test",
            source_key="proj",
            properties={},
            molblock=Chem.MolToMolBlock(mol_a),
        ),
        LigandRecord(
            ligand_id="leaf",
            display_name="leaf",
            mol=mol_b,
            canonical_smiles="CC",
            formal_charge=0,
            protein_pdb=protein_b,
            is_project_compound=False,
            clash_score=0.0,
            source_kind="test",
            source_key="leaf",
            properties={},
            molblock=Chem.MolToMolBlock(mol_b),
        ),
    ]

    network = planner.build_network(tool_name="openfe-rbfe-septop", records=records)

    assert len(network.edges) == 1
    edge = network.edges[0]
    assert edge.protein_pdb == str(protein_a.resolve())
    assert edge.scores["source_clash_score"] <= 0.35
    assert edge.scores["target_clash_score"] <= 0.35
