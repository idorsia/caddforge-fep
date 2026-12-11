"""Regression coverage for dataset design and the exported RBFE comparison."""

from __future__ import annotations

import gzip
import json
from itertools import pairwise

import networkx as nx
import pytest
from cadd_fep.openfe_rbfe.affinity import Affinity, ValidationSettings, read_dataset
from cadd_fep.openfe_rbfe.analysis import aggregate
from cadd_fep.openfe_rbfe.network import (
    Edge,
    Network,
    edge_id,
    ligand_from_mol,
    load_bundle,
    save_bundle,
)
from cadd_fep.openfe_rbfe.planner import Planner, installed_openfe_version
from cadd_fep.openfe_rbfe.proposals import bounded_edges, native_edges, select_subset
from rdkit import Chem
from rdkit.Chem import AllChem


@pytest.fixture
def series():
    nodes = []
    for i, smiles in enumerate(
        ["Cc1ccccc1", "CCc1ccccc1", "COc1ccccc1", "Oc1ccccc1"], 1
    ):
        molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(molecule, randomSeed=42) == 0
        nodes.append(ligand_from_mol(molecule, f"Ligand {i}", "poses.sdf", i))
    return nodes


def test_read_compressed_dataset_preserves_exact_records(tmp_path, series):
    path = tmp_path / "source.sdf"
    with Chem.SDWriter(str(path)) as writer:
        for node, value in zip(series, ["10", "<3", "NaN", ""]):
            mol = node.molecule()
            mol.SetProp("activity", value)
            writer.write(mol)
    compressed = path.with_suffix(".sdf.gz")
    compressed.write_bytes(gzip.compress(path.read_bytes()))
    config = ValidationSettings(affinity_field="activity")
    nodes, report = read_dataset(compressed, config)
    assert nodes[0].affinity.dg == pytest.approx(-10.914, abs=0.003)
    assert [row["status"] for row in report] == [
        "Eligible",
        "Censored affinity",
        "Invalid affinity",
        "Missing affinity",
    ]
    assert [node.source_record_index for node in nodes] == [1, 2, 3, 4]
    log_config = ValidationSettings(
        affinity_field="pKi", measurement="pKi", unit="unitless"
    )
    assert log_config.energy("8") == pytest.approx(config.energy("10"))


def test_coverage_uses_a_connector_and_respects_budget():
    graph = nx.Graph()
    graph.add_weighted_edges_from(
        [("ref", "bridge", 0.81), ("bridge", "weak", 0.69), ("ref", "strong", 0.99)],
        weight="score",
    )
    bins = {"ref": 0, "strong": 0, "weak": 4}
    values = {"ref": -11.0, "strong": -12.0, "weak": -4.0}
    selected, _ = select_subset(graph, ["ref"], bins, values, 3)
    assert selected == {"ref", "bridge", "weak"}
    star, _ = select_subset(graph, ["ref"], bins, values, 3, star=True)
    assert star == {"ref", "strong", "bridge"}


def ring_edges(a, b, score=0.95):
    indices = {}
    source = [atom.GetIdx() for atom in a.molecule().GetAtoms() if atom.IsInRing()]
    target = [atom.GetIdx() for atom in b.molecule().GetAtoms() if atom.IsInRing()]
    indices.update(zip(source, target))
    return Edge(
        edge_id=edge_id(a.ligand_id, b.ligand_id, indices),
        source_id=a.ligand_id,
        target_id=b.ligand_id,
        atom_map=indices,
        score=score,
    )


def test_redundancy_adds_only_short_closures(series):
    graph = nx.Graph()
    backbone = [ring_edges(a, b) for a, b in pairwise(series)]
    for edge in [
        *backbone,
        ring_edges(series[0], series[2]),
        ring_edges(series[0], series[3]),
    ]:
        graph.add_edge(edge.source_id, edge.target_id, edge=edge, score=edge.score)
    edges, covered = bounded_edges(graph, backbone, budget=4, cycle_limit=3)
    assert len(edges) == 4
    assert covered == {n.ligand_id for n in series[:3]}


@pytest.mark.skipif(
    installed_openfe_version() != "1.13.0", reason="Requires qualified OpenFE"
)
@pytest.mark.parametrize("mode", ["star", "spanning_tree", "redundant", "lomap"])
def test_native_topology_accepts_cached_mappings(series, mode):
    from itertools import combinations

    base = Network(receptor_pdb="ATOM", nodes=series, minimum_score=0)
    graph = nx.Graph()
    for a, b in combinations(series, 2):
        edge = ring_edges(a, b)
        graph.add_edge(edge.source_id, edge.target_id, edge=edge, score=edge.score)
    result = native_edges(Planner(base), graph, mode, series[0].ligand_id)
    assert nx.is_connected(nx.Graph((e.source_id, e.target_id) for e in result))
    assert len(result) == 3 if mode in {"star", "spanning_tree"} else len(result) >= 4


@pytest.mark.parametrize("manual_reference", [None, -9.1])
def test_comparison_and_result_bundle_preserve_direction_and_context(
    tmp_path, series, manual_reference
):
    first, second = series[:2]
    first.affinity = Affinity(raw="1", dg=-9.0)
    second.affinity = Affinity(raw="5", dg=-8.0)
    edge = ring_edges(first, second)
    network = Network(
        receptor_pdb="ATOM",
        nodes=[first, second],
        edges=[edge],
        validation=ValidationSettings(affinity_field="Kd"),
        reference_id=first.ligand_id,
        reference_dg=manual_reference,
    )
    records = {}
    for leg, values in [("complex", [3.8, 4.2]), ("solvent", [2.5, 2.7])]:
        for repeat, value in enumerate(values, 1):
            records[f"{edge.edge_id}-{leg}-{repeat}"] = {
                "estimate": value,
                "mbar_error": 0.1,
                "native_repeat_id": f"{leg}-{repeat}",
                "convergence": [[0.5, value, value, 0.1, 0.1]],
            }
    paths, completed = aggregate(network, 2, records, tmp_path, source_job_id="source")
    assert completed
    bundle = load_bundle(paths["network_bundle"])
    assert bundle.version == 2
    record = bundle.matching_results()[edge.edge_id]
    assert record.ddg == pytest.approx(1.4)
    assert record.source_job_id == "source"
    comparison = json.loads((tmp_path / "comparison-1-ddg.json").read_text())
    assert comparison["metrics"]["Ligands scored"] == 1
    assert comparison["metrics"]["MAE (kcal/mol)"] == pytest.approx(0.4)
    anchored = json.loads((tmp_path / "comparison-1-dg.json").read_text())
    calibration = next(
        point for point in anchored["comparison"]["points"] if point["reference"]
    )
    assert calibration["x"] == -9.0
    assert calibration["y"] == (
        manual_reference if manual_reference is not None else -9.0
    )
    assert anchored["metrics"]["Ligands scored"] == 1
    bundle.receptor_pdb += "\nREMARK changed"
    assert not bundle.matching_results()
    save_bundle(bundle, paths["network_bundle"])
    assert not load_bundle(paths["network_bundle"]).edge_results


def test_workbench_compares_existing_draft_without_job(tmp_path, series, monkeypatch):
    from cadd_fep.openfe_rbfe import gui
    from caddforge_gui.app import build_config, create_app
    from fastapi.testclient import TestClient

    old_edge = ring_edges(series[0], series[1])
    replacement = ring_edges(series[1], series[2])
    base = Network(receptor_pdb="ATOM", nodes=series, edges=[old_edge])

    def proposals(network, poses, *, reference, hub, diagnostics, include_weak):
        assert [node.ligand_id for node in poses] == [node.ligand_id for node in series]
        assert hub == series[1].ligand_id
        star = network.model_copy(update={"edges": [replacement]})
        return {"star": star}, [
            {
                "topology": "star",
                "cycle_coverage": 0,
                "weakest_score": 0.8,
                "transformations": 1,
            }
        ]

    monkeypatch.setattr(gui, "topology_proposals", proposals)
    app = create_app(build_config(runs_root=tmp_path / "runs", auth_mode="none"))
    with TestClient(app) as client:
        response = client.post(
            "/api/v1/ext/fep/rbfe/network/compare",
            json={
                "network": base.model_dump(mode="json"),
                "star_hub": series[1].ligand_id,
            },
        )
        assert response.status_code == 200, response.text
        assert response.json()["recommended"] == "star"
        assert response.json()["variants"]["star"][0]["edge_id"] == replacement.edge_id
        assert client.get("/api/v1/jobs").json()["total"] == 0
    assert base.edges == [old_edge]


@pytest.mark.skipif(
    installed_openfe_version() != "1.13.0", reason="Requires qualified OpenFE"
)
def test_comparison_keeps_groups_and_reviewed_bridges(series, monkeypatch):
    from cadd_fep.openfe_rbfe.proposals import topology_proposals

    left = ring_edges(series[0], series[1])
    right = ring_edges(series[2], series[3])
    bridge = ring_edges(series[1], series[2], 0.32)
    net = Network(receptor_pdb="ATOM", nodes=series, edges=[left, right])

    monkeypatch.setattr(
        Planner, "propose", lambda self, a, b: [bridge] if {a, b} == bridge.pair else []
    )
    diagnostics = {}
    separate, rows = topology_proposals(net, series, diagnostics=diagnostics)
    assert len(diagnostics["components"]) == 2
    assert diagnostics["connecting_score"] == pytest.approx(0.32)
    assert {edge.edge_id for edge in separate["spanning_tree"].edges} == {
        left.edge_id,
        right.edge_id,
    }
    relaxed, rows = topology_proposals(net, series, diagnostics={}, include_weak=True)
    assert len(relaxed["spanning_tree"].edges) == 3
    assert (
        next(row for row in rows if row["topology"] == "spanning_tree")[
            "unreviewed_weak"
        ]
        == 1
    )
    approved = net.model_copy(
        update={
            "edges": [left, right, bridge.model_copy(update={"weak_accepted": True})]
        }
    )
    joined, rows = topology_proposals(approved, series, diagnostics={})
    assert next(
        edge for edge in joined["spanning_tree"].edges if edge.edge_id == bridge.edge_id
    ).weak_accepted
    assert (
        next(row for row in rows if row["topology"] == "spanning_tree")[
            "unreviewed_weak"
        ]
        == 0
    )
    assert (
        "lacks eligible links"
        in next(row for row in rows if row["topology"] == "star")["warnings"][0]
    )


def test_connections_use_strongest_links_across_existing_components(
    series, monkeypatch
):
    from cadd_fep.openfe_rbfe.proposals import suggest_connections

    first, second, third, fourth = series
    present = ring_edges(first, second, 0.35).model_copy(update={"weak_accepted": True})
    weak = ring_edges(second, third, 0.33)
    strong = ring_edges(third, fourth, 0.78)
    alternate = ring_edges(first, fourth, 0.27)
    network = Network(receptor_pdb="ATOM", nodes=series, edges=[present])
    candidates = {edge.pair: edge for edge in (weak, strong, alternate)}
    seen = set()

    def propose(self, source, target):
        pair = frozenset((source, target))
        seen.add(pair)
        return [candidates[pair]] if pair in candidates else []

    monkeypatch.setattr(Planner, "propose", propose)
    assert suggest_connections(Planner(network)) == ([strong, weak], 1)
    assert present.pair not in seen
    assert network.edges == [present]
    assert not weak.weak_accepted
    del candidates[strong.pair], candidates[weak.pair]
    assert suggest_connections(Planner(network)) == ([alternate], 2)


def test_workbench_plans_dataset_in_background_without_submitting(
    tmp_path, monkeypatch
):
    from threading import Event

    from cadd_fep.openfe_rbfe import gui
    from caddforge.core.job_registry import list_jobs
    from caddforge_gui.app import build_config, create_app
    from fastapi.testclient import TestClient

    release = Event()

    def publish(config, directory):
        assert config.operation_mode == "plan"
        assert config.dataset_topology == "star"
        assert release.wait(5)
        path = directory / "topologies.json"
        path.write_text('{"selected": null, "options": []}')
        return {"topology_report": path}

    monkeypatch.setattr(gui, "_publish_proposals", publish)
    settings = build_config(runs_root=tmp_path, auth_mode="none")
    endpoint = "/api/v1/ext/fep/rbfe/network/dataset-preview"
    payload = {
        "validation_sdf": "dataset.sdf",
        "protein_pdb": "protein.pdb",
        "validation": {"affinity_field": "Kd"},
        "validation_topology": "star",
    }
    with TestClient(create_app(settings)) as client:
        accepted = client.post(endpoint, json=payload)
        assert accepted.status_code == 202
        preview_id = accepted.json()["preview_id"]
        path = f"{endpoint}/{preview_id}"
        try:
            assert client.get(path).json() == {"status": "running"}
            assert client.post(endpoint, json=payload).status_code == 429
        finally:
            release.set()
        _, future = gui._dataset_previews[(tmp_path / ".gui", preview_id)]
        future.result(timeout=5)
        assert client.get(path).json() == {
            "status": "ready",
            "report": {"selected": None, "options": []},
        }
        assert client.get(f"{endpoint}/expired").status_code == 404
        assert list(list_jobs(registry_path=settings.registry_path)) == []
        with pytest.raises(ValueError, match="save the network before submitting"):
            gui.config_preparer(payload)


@pytest.mark.skipif(
    installed_openfe_version() != "1.13.0", reason="Requires qualified OpenFE"
)
def test_priority_comparison_is_kept_and_explained(tmp_path, series, monkeypatch):
    import csv

    from cadd_fep.openfe_rbfe.gui import _proposal_details
    from cadd_fep.openfe_rbfe.settings import RbfeConfig
    from cadd_fep.openfe_rbfe.workflow import _publish_proposals

    receptor = tmp_path / "prepared.pdb"
    receptor.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n")
    dataset = tmp_path / "dataset.sdf"
    with Chem.SDWriter(str(dataset)) as writer:
        for node, value in zip(series, ("10", "100000", "10", "11")):
            mol = node.molecule()
            mol.SetProp("_Name", node.display_name)
            mol.SetProp("IC50", value)
            writer.write(mol)

    def propose(self, source, target):
        a, b = self.nodes[source], self.nodes[target]
        return [
            ring_edges(
                a,
                b,
                0.8
                if {a.source_record_index, b.source_record_index} == {1, 4}
                else 0.95,
            )
        ]

    monkeypatch.setattr(Planner, "propose", propose)
    config = {
        "operation_mode": "plan",
        "protein_pdb": receptor,
        "validation_sdf": dataset,
        "reference": "1",
        "validation": {
            "affinity_field": "IC50",
            "measurement": "IC50",
            "ligand_budget": 2,
            "transformation_budget": 1,
        },
    }
    default = _publish_proposals(RbfeConfig(**config), tmp_path / "default")
    assert {
        node.source_record_index
        for node in load_bundle(default["network_bundle"]).nodes
    } == {1, 2}
    outputs = _publish_proposals(
        RbfeConfig(**config, prioritize_reference_analogue=True), tmp_path / "priority"
    )
    report_path = outputs["topology_report"]
    report = json.loads(report_path.read_text())
    network = load_bundle(outputs["network_bundle"])
    assert {node.source_record_index for node in network.nodes} == {1, 4}
    assert len(network.edges) == 1
    assert report["reference_comparisons"]["apparent_affinity"]
    assert all(
        row["priority_comparison"]["ligand"] == "Ligand 4" for row in report["options"]
    )
    with outputs["reference_comparisons"].open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert {row["record"] for row in rows if row["priority"] == "True"} == {"4"}
    assert float(rows[0]["experimental_ddg"]) == pytest.approx(0.05647, abs=0.0001)
    page = _proposal_details(report_path, report, report["selected"], 0, None)
    assert page["total"] == 3
    assert page["items"][0]["edge_id"] == network.edges[0].edge_id
    mapping = _proposal_details(
        report_path, report, report["selected"], None, network.edges[0].edge_id
    )
    assert mapping["edge"]["edge_id"] == network.edges[0].edge_id
    assert {mapping["source_name"], mapping["target_name"]} == {"Ligand 1", "Ligand 4"}

    star = _publish_proposals(
        RbfeConfig(
            **config,
            validation_topology="star",
            star_hub="2",
            prioritize_reference_analogue=True,
        ),
        tmp_path / "fixed-hub",
    )
    star_report = json.loads(star["topology_report"].read_text())
    assert "priority_comparison" not in star_report["options"][0]
    assert {
        node.source_record_index for node in load_bundle(star["network_bundle"]).nodes
    } == {1, 2}

    no_map = _publish_proposals(
        RbfeConfig(
            **config, minimum_mapping_score=0.97, prioritize_reference_analogue=True
        ),
        tmp_path / "no-map",
    )
    assert "network_bundle" not in no_map
    no_map_report = json.loads(no_map["topology_report"].read_text())
    assert no_map_report["selected"] is None
    evidence = _proposal_details(
        no_map["topology_report"], no_map_report, "star", 0, None
    )
    assert {row["status"] for row in evidence["items"]} == {
        "Direct mapping below cutoff"
    }


def test_required_edge_replaces_weakest_cycle_edge(series):
    from cadd_fep.openfe_rbfe.reference_selection import retain_tree_edge

    left, middle, right, _ = series
    strong = ring_edges(left, middle, 0.95)
    weak = ring_edges(middle, right, 0.9)
    required = ring_edges(left, right, 0.8)
    retained = retain_tree_edge([strong, weak], required)
    assert {edge.edge_id for edge in retained} == {strong.edge_id, required.edge_id}


@pytest.mark.skipif(
    installed_openfe_version() != "1.13.0", reason="Requires qualified OpenFE"
)
def test_forced_dataset_star_selects_spokes_before_publishing(
    tmp_path, series, monkeypatch
):
    from cadd_fep.openfe_rbfe.settings import RbfeConfig
    from cadd_fep.openfe_rbfe.workflow import _publish_proposals

    receptor = tmp_path / "prepared.pdb"
    receptor.write_text("ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n")
    path = tmp_path / "dataset.sdf"
    with Chem.SDWriter(str(path)) as writer:
        for number, node in enumerate(series, 1):
            mol = node.molecule()
            mol.SetProp("_Name", node.display_name)
            mol.SetProp("Kd", str(10**number))
            writer.write(mol)

    def only_chain(self, source, target):
        a, b = self.nodes[source], self.nodes[target]
        return (
            [ring_edges(a, b)]
            if abs(a.source_record_index - b.source_record_index) == 1
            else []
        )

    monkeypatch.setattr(Planner, "propose", only_chain)
    config = RbfeConfig(
        operation_mode="plan",
        protein_pdb=receptor,
        validation_sdf=path,
        validation=ValidationSettings(affinity_field="Kd", ligand_budget=4),
        validation_topology="star",
        reference="1",
    )
    outputs = _publish_proposals(config, tmp_path / "plan")
    report = json.loads(outputs["topology_report"].read_text())
    assert report["requested_topology"] == report["selected"] == "star"
    assert len(report["options"]) == 1
    assert report["options"][0]["star_hub"] == "Ligand 1"
    assert report["options"][0]["eligible_spokes"] == 1
    network = load_bundle(outputs["network_bundle"])
    assert {node.display_name for node in network.nodes} == {"Ligand 1", "Ligand 2"}
    assert len(network.edges) == 1
    assert network.reference_id in network.edges[0].pair
    assert network.topology == "star"
    assert network.receptor_filename == receptor.name
    assert (
        config.model_copy(
            update={"validation_topology": None, "planning_mode": "star"}
        ).dataset_topology
        == "star"
    )

    from cadd_fep.openfe_rbfe import gui, workflow
    from caddforge.core.job import Job

    job = Job("reviewed-rbfe", "rbfe", backend="local", run_directory=tmp_path / "run")
    run_config = RbfeConfig(network_bundle=outputs["network_bundle"])
    receptor_text = receptor.read_text()
    receptor.unlink()
    path.unlink()
    summary = gui.review(run_config)["rows"]
    assert summary["Prepared receptor"] == receptor.name
    assert summary["Ligand sources"] == path.name
    assert summary["Ligands selected"] == "2 of 2"
    assert "Ligand 1 (dataset.sdf, record 1)" in summary["Selected ligand poses"]

    legacy = tmp_path / "legacy.zip"
    save_bundle(network.model_copy(update={"receptor_filename": None}), legacy)
    assert gui.review(RbfeConfig(network_bundle=legacy))["rows"][
        "Prepared receptor"
    ] == ("Embedded receptor")

    gui.retain(run_config, job)
    outputs["network_bundle"].unlink()

    def inspect_tasks(parent, tasks, final, **options):
        preparation = tasks[0].run
        retained = load_bundle(preparation.bundle)
        assert retained.receptor_pdb == receptor_text
        assert retained.selected_ligands == network.selected_ligands
        sampling = [task.run for task in tasks[1:]]
        assert {sample.edge for sample in sampling} == {network.edges[0].edge_id}
        assert {sample.leg for sample in sampling} == {"complex", "solvent"}
        assert len(sampling) == summary["Sampling tasks"]
        return parent

    monkeypatch.setattr(workflow, "submit_task_graph", inspect_tasks)
    assert workflow.RbfeWorkflow(run_config).submit_prepared_job(job) is job
