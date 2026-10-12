from __future__ import annotations

import json
from pathlib import Path
from zipfile import ZipFile

import pytest

pytest.importorskip("fastapi")
pytest.importorskip("rdkit")
from fastapi import FastAPI
from fastapi.testclient import TestClient
from rdkit import Chem
from rdkit.Chem import AllChem

from caddforge.core.job import Job
from cadd_fep import gui_extension
from cadd_fep.rbfe import (
    RbfeEdgeModel,
    RbfeNetworkModel,
    RbfeNetworkNodeModel,
    RbfePlannerSettings,
    extract_network_bundle,
    load_network,
    save_network,
    save_network_bundle,
)


def _app() -> FastAPI:
    app = FastAPI()
    app.include_router(gui_extension.router)
    return app


def _ligand_node(ligand_id: str, smiles: str, *, project: bool = False) -> RbfeNetworkNodeModel:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert mol is not None
    AllChem.EmbedMolecule(mol, randomSeed=17)
    mol.SetProp("_Name", ligand_id)
    return RbfeNetworkNodeModel(
        ligand_id=ligand_id,
        display_name=ligand_id,
        canonical_smiles=smiles,
        formal_charge=0,
        is_project_compound=project,
        clash_score=0.02,
        source_kind="test",
        source_key=ligand_id,
        molblock=Chem.MolToMolBlock(mol),
        properties={"layout_x": 100.0, "layout_y": 100.0},
    )


def _write_ligand_sdf(path: Path, ligand_id: str, smiles: str) -> None:
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    assert mol is not None
    AllChem.EmbedMolecule(mol, randomSeed=23)
    mol.SetProp("_Name", ligand_id)
    writer = Chem.SDWriter(str(path))
    writer.write(mol)
    writer.close()


def _write_protein_pdb(path: Path) -> None:
    path.write_text(
        "\n".join(
            [
                "ATOM      1  N   GLY A   1      50.000  50.000  50.000  1.00 20.00           N",
                "ATOM      2  CA  GLY A   1      51.000  50.000  50.000  1.00 20.00           C",
                "END",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def _network() -> RbfeNetworkModel:
    return RbfeNetworkModel(
        tool_name="openfe-rbfe-septop",
        network_mode="create",
        planner_settings=RbfePlannerSettings(),
        nodes=[
            _ligand_node("proj", "CC", project=True),
            _ligand_node("leaf", "CCC"),
        ],
        edges=[],
        metadata={"project_compounds": ["proj"]},
    )


def _network_with_edge() -> RbfeNetworkModel:
    network = _network()
    network.edges = [
        RbfeEdgeModel(
            edge_id="proj__leaf",
            source_id="proj",
            target_id="leaf",
            edge_kind="project_radial",
            protein_source_id="proj",
            component_id="charge_0_component_1",
            scores={"similarity": 0.82},
        )
    ]
    return network


def test_router_exposes_septop_config() -> None:
    app = TestClient(_app())
    res = app.get("/openfe-rbfe-septop/config")
    assert res.status_code == 200
    payload = res.json()["config"]
    assert payload["operation_mode"] == "run"
    assert "existing_transformations_manifest_path" in payload


def test_build_existing_network_returns_gui_payload(tmp_path: Path) -> None:
    network_path = tmp_path / "ligand_network.json"
    save_network(_network(), json_path=network_path, graphml_path=tmp_path / "ligand_network.graphml")

    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/network/build",
        data={
            "input_mode": "existing_network",
            "existing_network_path": str(network_path),
        },
    )
    assert res.status_code == 200
    payload = res.json()
    assert payload["saved_path"] == str(network_path)
    assert payload["network"]["nodes"][0]["svg"]


def test_build_existing_bundle_returns_gui_payload_with_edge_records(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    source_edge_records = tmp_path / "source_edge_records"
    edge_record = source_edge_records / "fingerprint"
    edge_record.mkdir(parents=True)
    (edge_record / "completed.marker").write_text("", encoding="utf-8")
    (edge_record / "record.json").write_text(
        json.dumps({"edge_id": "proj__leaf", "status": "completed"}),
        encoding="utf-8",
    )
    (edge_record / "openfe_results.json").write_text(
        json.dumps(
            {
                "estimate": {"magnitude": -1.234, "unit": "kcal/mol"},
                "uncertainty": {"magnitude": 0.12, "unit": "kcal/mol"},
            }
        ),
        encoding="utf-8",
    )
    bundle_path = tmp_path / "ligand_network_bundle.zip"
    save_network_bundle(_network_with_edge(), bundle_path=bundle_path, edge_records_dir=source_edge_records)

    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/network/build",
        data={
            "input_mode": "existing_bundle",
            "existing_network_bundle_path": str(bundle_path),
        },
    )
    assert res.status_code == 200
    payload = res.json()
    assert payload["saved_path"].endswith("ligand_network.json")
    assert payload["edge_records_path"].endswith("edge_records")
    assert (Path(payload["edge_records_path"]) / "fingerprint" / "completed.marker").exists()
    assert payload["network"]["nodes"][0]["svg"]
    edge = payload["network"]["edges"][0]
    assert "ddG=-1.23 kcal/mol+/-0.12 kcal/mol" in edge["label"]
    assert edge["result"]["estimate"] == -1.234


def test_save_network_writes_json_and_summary(tmp_path: Path) -> None:
    save_path = tmp_path / "edited_network.json"
    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/network/save",
        json={
            "network": _network().model_dump(),
            "target_path": str(save_path),
        },
    )
    assert res.status_code == 200
    payload = res.json()
    assert payload["saved_path"] == str(save_path)
    assert save_path.exists()
    assert save_path.with_suffix(".graphml").exists()
    assert save_path.with_name("edited_network_summary.txt").exists()


def test_finalize_gui_network_copies_uploaded_protein_references(tmp_path: Path) -> None:
    upload_dir = tmp_path / "uploads"
    upload_dir.mkdir()
    protein_path = upload_dir / "test_protein.pdb"
    _write_protein_pdb(protein_path)

    network = _network_with_edge()
    network.nodes[0].protein_pdb = str(protein_path)
    network.edges[0].protein_pdb = str(protein_path)
    network.edges[0].scores["representative_protein_pdb"] = str(protein_path)
    network.metadata["components"] = [
        {
            "component_id": "charge_0_component_1",
            "representative_protein_pdb": str(protein_path),
        }
    ]
    network_path = upload_dir / "ligand_network.json"
    save_network(network, json_path=network_path, graphml_path=upload_dir / "ligand_network.graphml")

    job_dir = tmp_path / "runs" / "job-1"
    final_path = gui_extension._finalize_gui_network_for_job(network_path, job_dir)

    copied_protein = job_dir / "network_inputs" / "test_protein.pdb"
    finalized = load_network(final_path)
    assert final_path == job_dir / "ligand_network.json"
    assert copied_protein.exists()
    assert finalized.nodes[0].protein_pdb == str(copied_protein.resolve())
    assert finalized.edges[0].protein_pdb == str(copied_protein.resolve())
    assert finalized.edges[0].scores["representative_protein_pdb"] == str(copied_protein.resolve())
    assert finalized.metadata["components"][0]["representative_protein_pdb"] == str(copied_protein.resolve())
    assert final_path.with_suffix(".graphml").exists()
    assert final_path.with_name("ligand_network_summary.txt").exists()


def test_save_network_copies_bundle_edge_records(tmp_path: Path) -> None:
    save_path = tmp_path / "edited_network.json"
    edge_records = tmp_path / "bundle_edge_records"
    edge_records.mkdir()
    (edge_records / "completed.marker").write_text("", encoding="utf-8")

    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/network/save",
        json={
            "network": _network().model_dump(),
            "target_path": str(save_path),
            "edge_records_path": str(edge_records),
        },
    )
    assert res.status_code == 200
    payload = res.json()
    assert payload["edge_records_path"] == str(tmp_path / "edge_records")
    assert (tmp_path / "edge_records" / "completed.marker").exists()


def test_score_edge_returns_manual_edge_metadata() -> None:
    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/network/score-edge",
        json={
            "network": _network().model_dump(),
            "source_id": "proj",
            "target_id": "leaf",
        },
    )
    assert res.status_code == 200
    edge = res.json()["edge"]
    assert edge["edge_kind"] == "manual"
    assert "similarity" in edge["scores"]
    assert edge["label"].startswith("manual")


def test_extend_network_reports_unconnected_new_ligand(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)
    protein_path = tmp_path / "protein.pdb"
    ligand_path = tmp_path / "charged.sdf"
    _write_protein_pdb(protein_path)
    _write_ligand_sdf(ligand_path, "charged", "[NH4+]")

    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/network/extend",
        data={
            "input_mode": "shared",
            "network_json": json.dumps(_network_with_edge().model_dump()),
            "protein_pdb_path": str(protein_path),
            "ligand_sdf_path": str(ligand_path),
        },
    )

    assert res.status_code == 200
    payload = res.json()
    report = payload["extension_report"]
    assert report["summary"]["added_compound_count"] == 1
    assert report["summary"]["connected_compound_count"] == 0
    assert report["summary"]["unconnected_compound_count"] == 1
    assert report["summary"]["new_edge_count"] == 0
    assert report["compounds"]["charged"]["status"] == "unconnected"
    assert report["compounds"]["charged"]["reason"] == "formal_charge_mismatch"
    assert report["compounds"]["charged"]["best_candidate"]["similarity"] >= 0.0


def test_run_upload_accepts_network_json(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.chdir(tmp_path)

    captured = {}

    def _fake_submit(workflow, job: Job) -> dict[str, str]:
        captured["config"] = workflow.config
        captured["job"] = job
        return {"job_id": job.id, "run_directory": str(job.run_directory), "status": job.status.value}

    monkeypatch.setattr(gui_extension, "_submit_gui_workflow", _fake_submit)

    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/run-upload",
        data={
            "backend": "local",
            "operation_mode": "prepare",
            "network_json": json.dumps(_network().model_dump()),
            "settings_overrides": "{}",
        },
    )
    assert res.status_code == 200
    payload = res.json()
    assert payload["job_id"]
    config = captured["config"]
    assert config.operation_mode == "prepare"
    assert config.existing_network_path is not None
    assert Path(config.existing_network_path).exists()


def test_run_upload_copies_bundle_edge_records_next_to_network(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    monkeypatch.chdir(tmp_path)
    edge_records = tmp_path / "edge_records_source"
    edge_records.mkdir()
    (edge_records / "completed.marker").write_text("", encoding="utf-8")

    captured = {}

    def _fake_submit(workflow, job: Job) -> dict[str, str]:
        captured["config"] = workflow.config
        captured["job"] = job
        return {"job_id": job.id, "run_directory": str(job.run_directory), "status": job.status.value}

    monkeypatch.setattr(gui_extension, "_submit_gui_workflow", _fake_submit)

    app = TestClient(_app())
    res = app.post(
        "/openfe-rbfe-septop/run-upload",
        data={
            "backend": "local",
            "operation_mode": "prepare",
            "network_json": json.dumps(_network().model_dump()),
            "edge_records_path": str(edge_records),
            "settings_overrides": "{}",
        },
    )
    assert res.status_code == 200
    config = captured["config"]
    assert config.existing_network_path is not None
    copied = Path(config.existing_network_path).parent / "edge_records" / "completed.marker"
    assert copied.exists()
    assert captured["job"].metadata["edge_records_path"] == str(copied.parent)


def test_network_bundle_rejects_unsafe_zip_member(tmp_path: Path) -> None:
    bundle_path = tmp_path / "unsafe_bundle.zip"
    with ZipFile(bundle_path, "w") as zf:
        zf.writestr("../outside.txt", "bad")

    with pytest.raises(ValueError, match="Unsafe path"):
        extract_network_bundle(bundle_path, extract_dir=tmp_path / "extract")
