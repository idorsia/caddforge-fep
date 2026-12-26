"""Hybrid RBFE contract, thermodynamic arithmetic and shared local execution."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import pytest
from caddforge.core.execution import load_result_for_job, submit_workflow
from caddforge.core.filesystem import atomic_write_json
from caddforge.core.job import JobStatus
from rdkit import Chem
from rdkit.Chem import AllChem

from cadd_fep.openfe_rbfe import RbfeConfig, RbfeWorkflow, engine
from cadd_fep.openfe_rbfe.analysis import aggregate
from cadd_fep.openfe_rbfe.network import (
    Edge,
    Network,
    edge_id,
    ligand_from_mol,
    load_bundle,
    save_bundle,
)
from cadd_fep.openfe_rbfe.planner import (
    Planner,
    combine,
    validate_mapping,
    validate_review,
)


@pytest.fixture
def network():
    nodes = []
    for i, smiles in enumerate(("c1ccccc1", "c1ccccc1C")):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(mol, randomSeed=42) == 0
        nodes.append(ligand_from_mol(mol, f"Ligand {i}", "ligands.sdf", i + 1))
    a, b = [node.ligand_id for node in nodes]
    mapping = {i: i for i in range(6)}
    edge = Edge(
        edge_id=edge_id(a, b, mapping),
        source_id=a,
        target_id=b,
        atom_map=mapping,
        score=0.7,
    )
    return Network(
        receptor_pdb="ATOM      1  CA  ALA A   1       0.000   0.000   0.000\n",
        nodes=nodes,
        edges=[edge],
    )


def test_exact_bundle_retention_and_invalid_mapping(tmp_path, network):
    path = tmp_path / "reviewed.zip"
    save_bundle(network, path)
    loaded = load_bundle(path)
    assert loaded == network
    assert loaded.nodes[1].source_record_index == 2
    validate_review(loaded, execution=True, verify_scores=False)
    original = loaded.edges[0]
    with pytest.raises(ValueError, match="break a bond"):
        validate_mapping(*loaded.nodes, {0: 0, 1: 2, 2: 1, 3: 3, 4: 4, 5: 5}, False)
    incoming = loaded.model_copy(
        update={"edges": [original.model_copy(update={"edge_id": "conflict"})]}
    )
    with pytest.raises(ValueError, match="competing"):
        combine(loaded, incoming)
    with pytest.raises(ValueError, match="different receptor"):
        combine(loaded, loaded.model_copy(update={"receptor_pdb": "different"}))


def measurement(value):
    return {
        "estimate": value,
        "native_repeat_id": "native-repeat",
        "mbar_error": 0.25,
        "overlap": [[0.99, 0.01], [0.01, 0.99]],
        "convergence": [[0.5, 3.0, 0.0, 0.2, 0.2]],
    }


def test_aggregation_preserves_direction_and_requires_both_legs(tmp_path, network):
    edge = network.edges[0].edge_id
    records = {
        f"{edge}-complex-1": measurement(-5),
        f"{edge}-solvent-1": measurement(-2),
    }
    files, complete = aggregate(network, 1, records, tmp_path)
    assert complete
    with files["edges"].open() as handle:
        row = next(csv.DictReader(handle))
    assert float(row["ddg"]) == -3
    assert row["edge_spread"] == ""
    assert "Low adjacent MBAR overlap" in row["quality"]
    assert "half-runs disagree" in row["quality"]
    view = json.loads((tmp_path / "edges.json").read_text())
    assert view["network"]["edges"][0]["scores"]["Morgan Tanimoto"] == "0.286"
    _, complete = aggregate(network, 2, records, tmp_path)
    assert not complete
    with files["edges"].open() as handle:
        assert next(csv.DictReader(handle))["ddg"] == ""
    with files["repeats"].open() as handle:
        missing = [r for r in csv.DictReader(handle) if r["status"]=="missing"]
        assert {(r["leg"],r["repeat"]) for r in missing}=={("complex","2"),("solvent","2")}
    records[f"{edge}-complex-1"]["mbar_error"] = None
    files,_=aggregate(network,1,records,tmp_path)
    with files["repeats"].open() as handle:
        first=next(csv.DictReader(handle))
        assert first["status"]=="missing uncertainty"
        assert first["mbar_bootstrap_error"]==""


@pytest.mark.parametrize("recover", [False, True])
def test_real_local_graph_contract_with_engine_fixture(
    tmp_path, network, monkeypatch, recover
):
    bundle = tmp_path / "network.zip"
    save_bundle(network, bundle)
    monkeypatch.setattr(Planner, "score_existing", lambda self, edge: edge.score)
    monkeypatch.setattr("cadd_fep.openfe_rbfe.workflow.version", lambda _name: "test")

    def prepare(network, _config, directory, _cpus, _previous):
        directory.mkdir(parents=True, exist_ok=True)
        data = {}
        for edge in network.edges:
            for leg in ("complex", "solvent"):
                key = f"{edge.edge_id}-{leg}"
                atomic_write_json(directory / f"{key}.json", {"leg": leg})
                data[key] = {"file": f"{key}.json", "transformation_key": key}
        atomic_write_json(directory / "transformations.json", data)
        atomic_write_json(directory / "charges.json", {})

    invocations = []

    def sample(transform, destination, leg):
        assert json.loads(transform.read_text())["leg"] == leg
        invocations.append(leg)
        if recover and leg == "solvent" and invocations.count(leg) == 1:
            raise RuntimeError("Transient engine failure")
        atomic_write_json(destination, measurement(-5 if leg == "complex" else -2))

    monkeypatch.setattr(engine, "prepare", prepare)
    monkeypatch.setattr(engine, "quickrun", sample)
    monkeypatch.setattr(engine, "normalize", lambda path: json.loads(path.read_text()))
    config = RbfeConfig(
        network_bundle=bundle,
        settings_overrides={"protocol_repeats": 1},
        registry_path=tmp_path / "registry.sqlite",
    )
    job = submit_workflow(
        RbfeWorkflow(config), config, backend_name="local", runs_root=tmp_path / "runs"
    )
    if recover:
        from caddforge.core.job_resume import plan_job_resume, resume_recorded_job

        result = load_result_for_job(job)
        assert result.status == JobStatus.FAILED
        plan = plan_job_resume(
            job, registry_path=config.registry_path, runs_root=tmp_path / "runs"
        )
        assert plan.eligible, plan.blockers
        resumed = resume_recorded_job(
            job,
            registry_path=config.registry_path,
            runs_root=tmp_path / "runs",
            idempotency_key="rbfe-fixture-recovery",
            expected_fingerprint=plan.fingerprint,
            local_async=False,
        )
        assert resumed.id == job.id
        job = resumed
        assert invocations == ["complex", "solvent", "solvent"]
    result = load_result_for_job(job)
    assert result.status == JobStatus.COMPLETED
    assert result.metrics["Completed sampling tasks"] == 2
    assert Path(result.paths["view_index"]).is_file()
    assert len(job.metadata["child_job_ids"]) == 3


def test_schema_example_uses_normal_cli(monkeypatch):
    from caddforge.cli import app
    from typer.testing import CliRunner

    result = CliRunner().invoke(app, ["show-config", "fep", "rbfe"])
    assert result.exit_code == 0, result.output
    import yaml

    example = RbfeConfig.model_validate(yaml.safe_load(result.output))
    assert example.network_bundle
    assert example.settings_overrides["simulation_settings.production_length"] == "5 ns"


def test_workbench_can_save_a_reviewed_bundle(tmp_path, network, monkeypatch):
    from caddforge_gui.app import build_config, create_app
    from fastapi.testclient import TestClient

    monkeypatch.setattr(Planner, "score_existing", lambda self, edge: edge.score)
    network.nodes[0].layout_x = -40.25
    network.nodes[0].layout_y = 200
    config = build_config(runs_root=tmp_path / "runs", auth_mode="none")
    with TestClient(create_app(config)) as client:
        saved = client.post(
            "/api/v1/ext/fep/rbfe/network/save", json=network.model_dump(mode="json")
        )
        assert saved.status_code == 200, saved.text
        bundle = Path(saved.json()["path"])
        assert load_bundle(bundle) == network
        opened = client.post(
            "/api/v1/ext/fep/rbfe/network/open", json={"network_bundle": str(bundle)}
        )
        assert opened.status_code == 200, opened.text
        first, second = opened.json()["network"]["nodes"]
        assert (first["layout_x"], first["layout_y"]) == (-40.25, 200)
        for source, target in ((first, second), (second, first)):
            comparison = client.post(
                "/api/v1/ext/fep/rbfe/network/similarity",
                json={"source": source, "target": target},
            )
            assert comparison.status_code == 200, comparison.text
            assert comparison.json()["morgan_tanimoto"] == pytest.approx(2 / 7)
        validation = client.post(
            "/api/v1/gui/tools/fep/rbfe/validate",
            json={
                "config": {
                    "network_bundle": str(bundle),
                    "settings_overrides": {"protocol_repeats": 1},
                },
            },
        )
        assert validation.status_code == 200
        assert validation.json()["valid"], validation.text


@pytest.mark.parametrize(
    ("installed", "title"),
    [
        ("1.13.0", None),
        ("1.14.0", "OpenFE version mismatch"),
        (None, "OpenFE is missing"),
    ],
)
def test_workbench_warns_about_openfe_on_setup(tmp_path, monkeypatch, installed, title):
    from caddforge.gui import GuiToolSpec
    from caddforge_gui.app import build_config, create_app
    from fastapi.testclient import TestClient

    from cadd_fep.openfe_rbfe import planner

    if not hasattr(GuiToolSpec, "setup_warnings"):
        pytest.skip("Requires the workbench setup warning contract")

    def read_version(package):
        assert package == "openfe"
        if installed is None:
            raise planner.PackageNotFoundError(package)
        return installed

    monkeypatch.setattr(planner, "version", read_version)
    config = build_config(runs_root=tmp_path / "runs", auth_mode="none")
    with TestClient(create_app(config)) as client:
        catalog = client.get("/api/v1/gui/tools")
        assert catalog.status_code == 200
        rbfe = next(
            item for item in catalog.json()["items"] if item["tool_id"] == "fep/rbfe"
        )
        assert "setup_warnings" not in rbfe
        response = client.get("/api/v1/gui/tools/fep/rbfe")
        assert response.status_code == 200, response.text
        warnings = response.json()["setup_warnings"]
        if title is None:
            assert warnings == []
        else:
            assert len(warnings) == 1
            assert warnings[0]["title"] == title
            assert "requires OpenFE 1.13.0" in warnings[0]["message"]
            if installed:
                assert installed in warnings[0]["message"]


def test_disconnected_network_requires_an_explicit_selection(network):
    del network.edges[:]
    with pytest.raises(ValueError, match="Select at least one transformation"):
        validate_review(network, execution=True, verify_scores=False)


def test_cinnabar_fit_and_replicate_spread(tmp_path, network):
    pytest.importorskip("cinnabar")
    edge = network.edges[0].edge_id
    records = {
        f"{edge}-complex-1": measurement(-6),
        f"{edge}-complex-2": measurement(-4),
        f"{edge}-solvent-1": measurement(-3),
        f"{edge}-solvent-2": measurement(-1),
    }
    files, complete = aggregate(network, 2, records, tmp_path)
    assert complete
    with files["edges"].open() as handle:
        assert float(next(csv.DictReader(handle))["edge_spread"]) == pytest.approx(2)
    with files["ligand_ranking"].open() as handle:
        ranked = {
            row["ligand_id"]: float(row["relative_dg"])
            for row in csv.DictReader(handle)
        }
    assert ranked[network.edges[0].target_id] - ranked[
        network.edges[0].source_id
    ] == pytest.approx(-3)


def test_bridge_generation_combines_endpoint_substituents():
    pytest.importorskip("scipy")
    from cadd_fep.openfe_rbfe.bridge import _generated

    nodes = []
    for i, smiles in enumerate(("Cc1ccc(F)cc1", "CCc1ccc(Cl)cc1"), 1):
        mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
        assert AllChem.EmbedMolecule(mol, randomSeed=9) == 0
        nodes.append(ligand_from_mol(mol, str(i), "test.sdf", i))
    network = Network(
        receptor_pdb="ATOM      1  CA  ALA A   1     100.000 100.000 100.000",
        nodes=nodes,
    )
    found = _generated(network, *nodes)
    assert {node.canonical_smiles for node in found} == {
        "CCc1ccc(F)cc1",
        "Cc1ccc(Cl)cc1",
    }
    assert all(node.source_kind == "generated" for node in found)


def test_native_charge_policy_couples_windows_and_replicas():
    import importlib.metadata

    from cadd_fep.openfe_rbfe.settings import native_settings

    pytest.importorskip("openfe")
    if importlib.metadata.version("openfe") != "1.13.0":
        pytest.skip("Requires qualified OpenFE")
    from openff.units import unit

    for leg in ("complex", "solvent"):
        settings = native_settings(
            {"lambda_settings.lambda_windows": 11}, leg=leg, charged=True
        )
        assert settings.alchemical_settings.explicit_charge_correction
        assert (
            settings.lambda_settings.lambda_windows
            == settings.simulation_settings.n_replicas
            == 22
        )
        assert (
            settings.simulation_settings.production_length.m_as(unit.nanosecond) == 20
        )
    with pytest.raises(ValueError, match="must match"):
        native_settings(
            {"lambda_settings.lambda_windows": 12, "simulation_settings.n_replicas": 11}
        )
