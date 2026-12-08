from __future__ import annotations

import errno
import json
from pathlib import Path
from types import SimpleNamespace
from zipfile import ZipFile

import pytest
from caddforge.core.job import JobStatus

from cadd_fep.openfe_rbfe_septop.workflow import OpenfeRbfeSeptopConfig, OpenfeRbfeSeptopWorkflow
from cadd_fep.rbfe import (
    RbfeEdgeModel,
    RbfeNetworkModel,
    RbfeNetworkNodeModel,
    RbfePlannerSettings,
    save_network,
    save_network_bundle,
)


class _DummySlurmBackend:
    def __init__(self) -> None:
        self.commands: list[tuple[object, list[str]]] = []
        self.submitted: list[object] = []
        self.workers = []

    def submit(self, job, run_callable):
        self.submitted.append(job)
        if job.metadata.get("job_kind") == "edge":
            self.workers.append(run_callable)
        else:
            run_callable(job)
        return SimpleNamespace(slurm_job_id=f"slurm-{job.id}")

    def submit_shell_commands(self, job, commands):
        self.commands.append((job, list(commands)))
        return SimpleNamespace(slurm_job_id=f"slurm-{job.id}")


def _build_simple_network(tmp_path: Path) -> RbfeNetworkModel:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    protein_pdb = tmp_path / "protein.pdb"
    protein_pdb.write_text(
        "ATOM      1  CA  ALA A   1       9.000   9.000   9.000  1.00 20.00           C\n",
        encoding="utf-8",
    )

    mol_a = Chem.AddHs(Chem.MolFromSmiles("CC"))
    mol_b = Chem.AddHs(Chem.MolFromSmiles("CCC"))
    assert mol_a is not None
    assert mol_b is not None
    AllChem.EmbedMolecule(mol_a, randomSeed=3)
    AllChem.EmbedMolecule(mol_b, randomSeed=5)

    protein_str = str(protein_pdb.resolve())
    return RbfeNetworkModel(
        tool_name="openfe-rbfe-septop",
        network_mode="create",
        planner_settings=RbfePlannerSettings(),
        nodes=[
            RbfeNetworkNodeModel(
                ligand_id="proj",
                display_name="proj",
                canonical_smiles="CC",
                formal_charge=0,
                protein_pdb=protein_str,
                is_project_compound=True,
                source_kind="test",
                source_key="proj",
                molblock=Chem.MolToMolBlock(mol_a),
            ),
            RbfeNetworkNodeModel(
                ligand_id="leaf",
                display_name="leaf",
                canonical_smiles="CCC",
                formal_charge=0,
                protein_pdb=protein_str,
                source_kind="test",
                source_key="leaf",
                molblock=Chem.MolToMolBlock(mol_b),
            ),
        ],
        edges=[
            RbfeEdgeModel(
                edge_id="proj__leaf",
                source_id="proj",
                target_id="leaf",
                edge_kind="project_radial",
                protein_source_id="proj",
                protein_pdb=protein_str,
                component_id="charge_0_component_1",
                scores={
                    "similarity": 0.82,
                    "representative_protein_pdb": protein_str,
                },
            )
        ],
        metadata={
            "project_compounds": ["proj"],
            "components": [
                {
                    "component_id": "charge_0_component_1",
                    "representative_protein_pdb": protein_str,
                    "ligand_ids": ["proj", "leaf"],
                }
            ],
        },
    )


def test_submit_prepared_job_fans_out_slurm_edge_jobs(tmp_path: Path, monkeypatch) -> None:
    ligand_sdf = tmp_path / "ligands.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("", encoding="utf-8")
    protein_pdb.write_text("", encoding="utf-8")

    config = OpenfeRbfeSeptopConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        backend="slurm",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="slurm")
    job = workflow.prepare_job()

    fake_backend = _DummySlurmBackend()
    monkeypatch.setattr(
        "caddforge.core.execution.build_backend",
        lambda *args, **kwargs: fake_backend,
    )
    monkeypatch.setattr(
        workflow,
        "_prepare_campaign",
        lambda _job, run_dir: {
            "network_json_path": run_dir / "network" / "ligand_network.json",
            "summary_path": run_dir / "results" / "ligand_network_summary.txt",
            "manifest_path": run_dir / "results" / "transformations_manifest.json",
            "edge_manifest": [
                {
                    "edge_id": "proj__leaf1",
                    "transformation_json": str(run_dir / "transformations" / "proj__leaf1.json"),
                    "edge_run_dir": str(run_dir / "edges" / "proj__leaf1"),
                },
                {
                    "edge_id": "proj__leaf2",
                    "transformation_json": str(run_dir / "transformations" / "proj__leaf2.json"),
                    "edge_run_dir": str(run_dir / "edges" / "proj__leaf2"),
                },
            ],
        },
    )

    job.backend = "slurm"
    workflow.run_submission_job(job)

    from cadd_fep.openfe_rbfe_septop.workflow import EdgeQuickrun
    assert len(fake_backend.workers) == 2
    assert not fake_backend.commands
    assert all(isinstance(worker, EdgeQuickrun) for worker in fake_backend.workers)
    assert len(job.metadata["child_run_directories"]) == 2
    assert job.status == JobStatus.COMPLETED
    result_payload = json.loads((Path(job.run_directory) / "results" / "result_record.json").read_text())
    assert result_payload["metrics"]["submitted_edges"] == 2


def test_edge_shell_script_tolerates_unsupported_chmod(tmp_path: Path, monkeypatch) -> None:
    ligand_sdf = tmp_path / "ligands.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("", encoding="utf-8")
    protein_pdb.write_text("", encoding="utf-8")
    config = OpenfeRbfeSeptopConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        backend="slurm",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config)

    original_chmod = Path.chmod

    def fake_chmod(self: Path, mode: int, *, follow_symlinks: bool = True) -> None:
        if self.name == "edge_job.sh":
            raise PermissionError(errno.EPERM, "Operation not permitted", str(self))
        original_chmod(self, mode, follow_symlinks=follow_symlinks)

    monkeypatch.setattr(Path, "chmod", fake_chmod)

    script_path = workflow._write_edge_shell_script(
        transformation_json=tmp_path / "transformation.json",
        edge_run_dir=tmp_path / "campaign" / "edges" / "proj__leaf",
        edge_record_dir=tmp_path / "campaign" / "results" / "edge_records" / "proj__leaf",
    )

    script_text = script_path.read_text(encoding="utf-8")
    assert script_path.name == "edge_job.sh"
    assert "openfe quickrun" in script_text


def test_run_local_uses_prepared_edge_manifest(tmp_path: Path, monkeypatch) -> None:
    ligand_sdf = tmp_path / "ligands.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("", encoding="utf-8")
    protein_pdb.write_text("", encoding="utf-8")

    config = OpenfeRbfeSeptopConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    job = workflow.prepare_job()

    monkeypatch.setattr(
        workflow,
        "_prepare_campaign",
        lambda _job, run_dir: {
            "network_json_path": run_dir / "network" / "ligand_network.json",
            "summary_path": run_dir / "results" / "ligand_network_summary.txt",
            "manifest_path": run_dir / "results" / "transformations_manifest.json",
            "edge_manifest": [{"edge_id": "proj__leaf", "transformation_json": "x", "edge_run_dir": "y"}],
        },
    )
    monkeypatch.setattr(
        workflow,
        "_run_edges_locally",
        lambda manifest: [{"edge_id": manifest[0]["edge_id"], "returncode": 0}],
    )

    result = workflow.run(job)

    assert result.status == JobStatus.COMPLETED
    assert result.metrics["executed_edges"] == 1


def test_config_accepts_shared_protein_with_multiple_ligand_sdfs(tmp_path: Path) -> None:
    ligand_a = tmp_path / "ligands_a.sdf"
    ligand_b = tmp_path / "ligands_b.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_a.write_text("", encoding="utf-8")
    ligand_b.write_text("", encoding="utf-8")
    protein_pdb.write_text("", encoding="utf-8")

    config = OpenfeRbfeSeptopConfig(
        ligand_sdfs=[ligand_a, ligand_b],
        protein_pdb=protein_pdb,
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )

    assert config.ligand_sdf is None
    assert config.ligand_sdfs == [ligand_a, ligand_b]


def test_load_ligand_records_combines_single_and_multiple_shared_sdfs(tmp_path: Path) -> None:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    protein_pdb = tmp_path / "protein.pdb"
    protein_pdb.write_text(
        "ATOM      1  CA  ALA A   1      99.000  99.000  99.000  1.00 20.00           C\n",
        encoding="utf-8",
    )
    ligand_single = tmp_path / "ligands_single.sdf"
    ligand_list = tmp_path / "ligands_list.sdf"

    writer_single = Chem.SDWriter(str(ligand_single))
    mol_a = Chem.AddHs(Chem.MolFromSmiles("CC"))
    assert mol_a is not None
    AllChem.EmbedMolecule(mol_a, randomSeed=7)
    mol_a.SetProp("_Name", "lig_a")
    writer_single.write(mol_a)
    writer_single.close()

    writer_list = Chem.SDWriter(str(ligand_list))
    mol_b = Chem.AddHs(Chem.MolFromSmiles("CCC"))
    assert mol_b is not None
    AllChem.EmbedMolecule(mol_b, randomSeed=11)
    mol_b.SetProp("_Name", "lig_b")
    writer_list.write(mol_b)
    writer_list.close()

    config = OpenfeRbfeSeptopConfig(
        ligand_sdf=ligand_single,
        ligand_sdfs=[ligand_list],
        protein_pdb=protein_pdb,
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")

    records = workflow._load_ligand_records()

    assert [record.ligand_id for record in records] == ["lig_a", "lig_b"]


def test_write_network_summary_creates_readable_report(tmp_path: Path) -> None:
    config = OpenfeRbfeSeptopConfig(
        existing_network_path=tmp_path / "network.json",
        operation_mode="extend",
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    network = RbfeNetworkModel(
        tool_name="openfe-rbfe-septop",
        network_mode="create",
        planner_settings=RbfePlannerSettings(),
        nodes=[
            RbfeNetworkNodeModel(
                ligand_id="proj",
                display_name="proj",
                canonical_smiles="CC",
                formal_charge=0,
                is_project_compound=True,
                source_kind="test",
                source_key="proj",
            ),
            RbfeNetworkNodeModel(
                ligand_id="leaf",
                display_name="leaf",
                canonical_smiles="CCC",
                formal_charge=0,
                source_kind="test",
                source_key="leaf",
            ),
        ],
        edges=[
            RbfeEdgeModel(
                edge_id="proj__leaf",
                source_id="proj",
                target_id="leaf",
                edge_kind="project_radial",
                protein_source_id="proj",
                component_id="charge_0_component_1",
                scores={"similarity": 0.82},
            )
        ],
        metadata={"project_compounds": ["proj"]},
    )

    summary_path = tmp_path / "summary.txt"
    workflow._write_network_summary(network, summary_path)

    text = summary_path.read_text(encoding="utf-8")
    assert "Total ligands: 2" in text
    assert "charge 0: 2 ligands" in text
    assert "proj -> leaf [project_radial, similarity=0.82, shared_clash=n/a]" in text


def test_prepare_campaign_writes_exportable_network_copy(tmp_path: Path, monkeypatch) -> None:
    ligand_sdf = tmp_path / "ligands.sdf"
    protein_pdb = tmp_path / "protein.pdb"
    ligand_sdf.write_text("", encoding="utf-8")
    protein_pdb.write_text("", encoding="utf-8")

    config = OpenfeRbfeSeptopConfig(
        ligand_sdf=ligand_sdf,
        protein_pdb=protein_pdb,
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    job = workflow.prepare_job()

    network = RbfeNetworkModel(
        tool_name="openfe-rbfe-septop",
        network_mode="create",
        planner_settings=RbfePlannerSettings(),
        nodes=[
            RbfeNetworkNodeModel(
                ligand_id="proj",
                display_name="proj",
                canonical_smiles="CC",
                formal_charge=0,
                is_project_compound=True,
                source_kind="test",
                source_key="proj",
            ),
            RbfeNetworkNodeModel(
                ligand_id="leaf",
                display_name="leaf",
                canonical_smiles="CCC",
                formal_charge=0,
                source_kind="test",
                source_key="leaf",
            ),
        ],
        edges=[
            RbfeEdgeModel(
                edge_id="proj__leaf",
                source_id="proj",
                target_id="leaf",
                edge_kind="project_radial",
                protein_source_id="proj",
                component_id="charge_0_component_1",
                scores={"similarity": 0.82},
            )
        ],
        metadata={"project_compounds": ["proj"]},
    )

    class _DummyPlanner:
        def build_network(self, **kwargs):
            return network

    monkeypatch.setattr(workflow, "_load_ligand_records", lambda: [])
    monkeypatch.setattr(workflow, "_planner", lambda: _DummyPlanner())
    monkeypatch.setattr(workflow, "_prepare_transformations", lambda **kwargs: [])

    campaign = workflow._prepare_campaign(job, Path(job.run_directory))

    exported_json = Path(job.run_directory) / "results" / "ligand_network.json"
    assert exported_json.exists()
    payload = json.loads(exported_json.read_text(encoding="utf-8"))
    assert payload["nodes"][0]["ligand_id"] == "proj"
    assert campaign["export_network_json_path"] == exported_json.resolve()


def test_prepare_campaign_reuses_existing_transformations_manifest(tmp_path: Path) -> None:
    manifest_dir = tmp_path / "prepared"
    manifest_dir.mkdir(parents=True, exist_ok=True)
    transformation_json = manifest_dir / "edge_a.json"
    transformation_json.write_text("{}", encoding="utf-8")
    manifest_path = manifest_dir / "transformations_manifest.json"
    manifest_path.write_text(
        json.dumps(
            {
                "edges": [
                    {
                        "edge_id": "proj__leaf",
                        "transformation_json": "edge_a.json",
                    }
                ]
            },
            indent=2,
        ),
        encoding="utf-8",
    )

    config = OpenfeRbfeSeptopConfig(
        operation_mode="run",
        existing_transformations_manifest_path=manifest_path,
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    job = workflow.prepare_job()

    campaign = workflow._prepare_campaign(job, Path(job.run_directory))

    assert campaign["network_json_path"] is None
    assert len(campaign["edge_manifest"]) == 1
    assert campaign["edge_manifest"][0]["transformation_json"] == str(transformation_json.resolve())
    assert Path(campaign["edge_manifest"][0]["edge_run_dir"]).parent.name == "edges"


def test_edge_shell_command_uses_slurm_tmp_and_copies_back(tmp_path: Path) -> None:
    config = OpenfeRbfeSeptopConfig(
        existing_network_path=tmp_path / "network.json",
        operation_mode="extend",
        backend="slurm",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="slurm")

    command = workflow._edge_shell_command(
        transformation_json=(tmp_path / "transformations" / "edge.json"),
        edge_run_dir=(tmp_path / "edges" / "proj__leaf"),
        edge_record_dir=(tmp_path / "results" / "edge_records" / "abc"),
    )

    assert 'SCRATCH_BASE="${CADD_FORGE_SCRATCH_DIR:-/tmp}"' in command
    assert 'mkdir -p "$SCRATCH_BASE"' in command
    assert 'SCRATCH_EDGE_DIR="$SCRATCH_BASE/' in command
    assert 'openfe quickrun "$TRANSFORMATION_JSON"' in command
    assert "cp -R" not in command
    assert 'find "$SCRATCH_EDGE_DIR" -mindepth 1 -type d -print0' in command
    assert 'find "$SCRATCH_EDGE_DIR" -mindepth 1 ! -type d -print0' in command
    assert 'command cp -f "$f" "$EDGE_RUN_DIR/$rel"' in command
    assert 'command cp -f "$SCRATCH_RESULTS_DIR/$f" "$EDGE_RECORD_DIR/$f"' in command
    assert 'EDGE_RECORD_DIR=' in command
    assert 'touch "$EDGE_RECORD_DIR/completed.marker"' in command


@pytest.mark.parametrize("include_edge_records", [True, False])
def test_prepare_campaign_reuses_completed_edges_from_bundle(
    tmp_path: Path, monkeypatch, include_edge_records: bool
) -> None:
    previous_results = tmp_path / "previous_results"
    previous_results.mkdir(parents=True, exist_ok=True)
    network = _build_simple_network(previous_results)
    network_json = previous_results / "ligand_network.json"
    save_network(network, json_path=network_json)
    bundle_path = previous_results / "ligand_network_bundle.zip"
    bootstrap_config = OpenfeRbfeSeptopConfig(
        operation_mode="run",
        existing_network_path=network_json,
        backend="local",
        run_directory=tmp_path / "bootstrap_campaign",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    workflow = OpenfeRbfeSeptopWorkflow(bootstrap_config, backend_name="local")
    node_models = {node.ligand_id: node for node in network.nodes}
    fingerprint = workflow._edge_fingerprint(network.edges[0], node_models=node_models)
    source_edge_record_dir = previous_results / "edge_records" / fingerprint
    source_edge_record_dir.mkdir(parents=True, exist_ok=True)
    (source_edge_record_dir / "completed.marker").touch()
    (source_edge_record_dir / "openfe_results.json").write_text("{}", encoding="utf-8")
    (source_edge_record_dir / "openfe_stdout.log").write_text("ok", encoding="utf-8")
    (source_edge_record_dir / "openfe_stderr.log").write_text("", encoding="utf-8")
    (source_edge_record_dir / "record.json").write_text(
        json.dumps({"edge_id": "proj__leaf", "edge_fingerprint": fingerprint, "status": "completed"}),
        encoding="utf-8",
    )
    save_network_bundle(
        network,
        bundle_path=bundle_path,
        edge_records_dir=previous_results / "edge_records",
    )

    config = OpenfeRbfeSeptopConfig(
        operation_mode="run",
        existing_network_bundle_path=bundle_path,
        export_bundle_edge_records=include_edge_records,
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")

    job = workflow.prepare_job()
    transformation_json = tmp_path / "edge.json"
    transformation_json.write_text("{}", encoding="utf-8")
    monkeypatch.setattr(
        workflow,
        "_prepare_transformations",
        lambda **kwargs: [
            {
                "edge_id": "proj__leaf",
                "transformation_json": str(transformation_json),
                "edge_run_dir": str(Path(job.run_directory) / "edges" / "proj__leaf"),
            }
        ],
    )

    campaign = workflow._prepare_campaign(job, Path(job.run_directory))

    assert len(campaign["reused_edge_manifest"]) == 1
    assert len(campaign["pending_edge_manifest"]) == 0
    reused = campaign["reused_edge_manifest"][0]
    assert reused["reuse_status"] == "reused"
    assert (Path(reused["edge_run_dir"]) / "results" / "openfe_results.json").exists()
    with ZipFile(campaign["bundle_path"]) as archive:
        has_records = any(name.startswith("edge_records/") for name in archive.namelist())
        assert has_records is include_edge_records


def test_prepare_campaign_reuses_explicit_edge_records_path(tmp_path: Path, monkeypatch) -> None:
    network_dir = tmp_path / "network_source"
    network_dir.mkdir()
    network = _build_simple_network(network_dir)
    network_json = network_dir / "ligand_network.json"
    save_network(network, json_path=network_json)

    bootstrap_config = OpenfeRbfeSeptopConfig(
        operation_mode="run",
        existing_network_path=network_json,
        backend="local",
        run_directory=tmp_path / "bootstrap_campaign",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    workflow = OpenfeRbfeSeptopWorkflow(bootstrap_config, backend_name="local")
    node_models = {node.ligand_id: node for node in network.nodes}
    fingerprint = workflow._edge_fingerprint(network.edges[0], node_models=node_models)

    edge_records = tmp_path / "bundle_edge_records"
    source_edge_record_dir = edge_records / fingerprint
    source_edge_record_dir.mkdir(parents=True)
    (source_edge_record_dir / "completed.marker").touch()
    (source_edge_record_dir / "openfe_results.json").write_text("{}", encoding="utf-8")
    (source_edge_record_dir / "record.json").write_text(
        json.dumps({"edge_id": "proj__leaf", "status": "completed"}),
        encoding="utf-8",
    )

    config = OpenfeRbfeSeptopConfig(
        operation_mode="run",
        existing_network_path=network_json,
        edge_records_path=edge_records,
        backend="local",
        run_directory=tmp_path / "campaign",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    job = workflow.prepare_job()
    transformation_json = tmp_path / "edge.json"
    transformation_json.write_text("{}", encoding="utf-8")
    monkeypatch.setattr(
        workflow,
        "_prepare_transformations",
        lambda **kwargs: [
            {
                "edge_id": "proj__leaf",
                "transformation_json": str(transformation_json),
                "edge_run_dir": str(Path(job.run_directory) / "edges" / "proj__leaf"),
            }
        ],
    )

    campaign = workflow._prepare_campaign(job, Path(job.run_directory))

    assert len(campaign["reused_edge_manifest"]) == 1
    assert len(campaign["pending_edge_manifest"]) == 0
    assert campaign["reused_edge_manifest"][0]["reuse_status"] == "reused"


def test_refresh_bundle_rebuilds_bundle_from_results_directory(tmp_path: Path) -> None:
    source_results = tmp_path / "finished_campaign" / "results"
    source_results.mkdir(parents=True, exist_ok=True)
    network = _build_simple_network(source_results)
    save_network(
        network,
        json_path=source_results / "ligand_network.json",
        graphml_path=source_results / "ligand_network.graphml",
    )

    bootstrap_config = OpenfeRbfeSeptopConfig(
        operation_mode="prepare",
        existing_network_path=source_results / "ligand_network.json",
        backend="local",
        run_directory=tmp_path / "bootstrap",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    bootstrap_workflow = OpenfeRbfeSeptopWorkflow(bootstrap_config, backend_name="local")
    node_models = {node.ligand_id: node for node in network.nodes}
    fingerprint = bootstrap_workflow._edge_fingerprint(network.edges[0], node_models=node_models)
    edge_record_dir = source_results / "edge_records" / fingerprint
    edge_record_dir.mkdir(parents=True, exist_ok=True)
    (edge_record_dir / "record.json").write_text(
        json.dumps({"edge_id": "proj__leaf", "edge_fingerprint": fingerprint, "status": "completed"}),
        encoding="utf-8",
    )
    (edge_record_dir / "completed.marker").touch()
    (edge_record_dir / "openfe_results.json").write_text("{}", encoding="utf-8")

    config = OpenfeRbfeSeptopConfig(
        operation_mode="refresh_bundle",
        bundle_refresh_source_path=source_results,
        backend="local",
        run_directory=tmp_path / "refresh",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    job = workflow.prepare_job()

    result = workflow.run(job)

    assert result.status == JobStatus.COMPLETED
    assert result.metrics["planned_edges"] == 0
    assert Path(job.run_directory, "results", "ligand_network_bundle.zip").exists()
    assert Path(job.run_directory, "results", "edge_records", fingerprint, "completed.marker").exists()


def test_refresh_bundle_backfills_edge_records_from_edge_run_results(tmp_path: Path) -> None:
    source_campaign = tmp_path / "finished_campaign"
    source_results = source_campaign / "results"
    source_results.mkdir(parents=True, exist_ok=True)
    network = _build_simple_network(source_results)
    save_network(
        network,
        json_path=source_results / "ligand_network.json",
        graphml_path=source_results / "ligand_network.graphml",
    )

    bootstrap_config = OpenfeRbfeSeptopConfig(
        operation_mode="prepare",
        existing_network_path=source_results / "ligand_network.json",
        backend="local",
        run_directory=tmp_path / "bootstrap",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    bootstrap_workflow = OpenfeRbfeSeptopWorkflow(bootstrap_config, backend_name="local")
    node_models = {node.ligand_id: node for node in network.nodes}
    edge = network.edges[0]
    fingerprint = bootstrap_workflow._edge_fingerprint(edge, node_models=node_models)
    edge_run_dir = source_campaign / "edges" / edge.edge_id
    edge_results_dir = edge_run_dir / "results"
    edge_results_dir.mkdir(parents=True, exist_ok=True)
    (edge_results_dir / "openfe_results.json").write_text(
        json.dumps({"estimate": {"magnitude": -1.2, "unit": "kcal/mol"}}),
        encoding="utf-8",
    )
    (edge_results_dir / "openfe_stdout.log").write_text("ok\n", encoding="utf-8")
    (edge_results_dir / "openfe_stderr.log").write_text("", encoding="utf-8")
    (source_results / "transformations_manifest.json").write_text(
        json.dumps(
            {
                "edges": [
                    {
                        "edge_id": edge.edge_id,
                        "source_id": edge.source_id,
                        "target_id": edge.target_id,
                        "component_id": edge.component_id,
                        "edge_fingerprint": fingerprint,
                        "edge_run_dir": str(edge_run_dir),
                    }
                ]
            }
        ),
        encoding="utf-8",
    )

    config = OpenfeRbfeSeptopConfig(
        operation_mode="refresh_bundle",
        bundle_refresh_source_path=source_campaign,
        backend="local",
        run_directory=tmp_path / "refresh",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    job = workflow.prepare_job()

    result = workflow.run(job)

    assert result.status == JobStatus.COMPLETED
    refreshed_record = Path(job.run_directory, "results", "edge_records", fingerprint)
    assert (refreshed_record / "record.json").exists()
    assert (refreshed_record / "completed.marker").exists()
    assert (refreshed_record / "openfe_results.json").exists()
    bundle_path = Path(job.run_directory, "results", "ligand_network_bundle.zip")
    assert bundle_path.exists()
    with ZipFile(bundle_path) as zf:
        assert f"edge_records/{fingerprint}/openfe_results.json" in zf.namelist()


def test_refresh_bundle_backfills_edge_records_without_manifest(tmp_path: Path) -> None:
    source_campaign = tmp_path / "finished_campaign"
    source_results = source_campaign / "results"
    source_results.mkdir(parents=True, exist_ok=True)
    network = _build_simple_network(source_results)
    save_network(
        network,
        json_path=source_results / "ligand_network.json",
        graphml_path=source_results / "ligand_network.graphml",
    )

    bootstrap_config = OpenfeRbfeSeptopConfig(
        operation_mode="prepare",
        existing_network_path=source_results / "ligand_network.json",
        backend="local",
        run_directory=tmp_path / "bootstrap",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    bootstrap_workflow = OpenfeRbfeSeptopWorkflow(bootstrap_config, backend_name="local")
    node_models = {node.ligand_id: node for node in network.nodes}
    edge = network.edges[0]
    fingerprint = bootstrap_workflow._edge_fingerprint(edge, node_models=node_models)
    edge_results_dir = source_campaign / "edges" / edge.edge_id / "results"
    edge_results_dir.mkdir(parents=True, exist_ok=True)
    (edge_results_dir / "openfe_results.json").write_text("{}", encoding="utf-8")

    config = OpenfeRbfeSeptopConfig(
        operation_mode="refresh_bundle",
        bundle_refresh_source_path=source_campaign,
        backend="local",
        run_directory=tmp_path / "refresh",
        registry_path=tmp_path / "registry.sqlite",
        run_quickrun=False,
    )
    workflow = OpenfeRbfeSeptopWorkflow(config, backend_name="local")
    job = workflow.prepare_job()

    result = workflow.run(job)

    assert result.status == JobStatus.COMPLETED
    assert Path(job.run_directory, "results", "edge_records", fingerprint, "openfe_results.json").exists()


def test_refresh_bundle_requires_local_backend(tmp_path: Path) -> None:
    source_results = tmp_path / "finished_campaign" / "results"
    source_results.mkdir(parents=True, exist_ok=True)
    (source_results / "ligand_network.json").write_text("{}", encoding="utf-8")

    try:
        OpenfeRbfeSeptopConfig(
            operation_mode="refresh_bundle",
            bundle_refresh_source_path=source_results,
            backend="slurm",
            run_directory=tmp_path / "refresh",
            registry_path=tmp_path / "registry.sqlite",
        )
    except ValueError as exc:
        assert "backend='local'" in str(exc)
    else:
        raise AssertionError("Expected refresh_bundle config validation to reject backend='slurm'.")
