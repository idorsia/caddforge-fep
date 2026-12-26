"""Scientific adapters normalize declared artifacts without executing OpenFE."""

from __future__ import annotations

import json
from pathlib import Path
from types import SimpleNamespace

from cadd_fep.gui_extension import abfe_workbench_analysis, rbfe_workbench_analysis
from caddforge.core.job import Job, JobStatus
from caddforge.core.result import Result


def test_abfe_descriptor_and_validation_use_the_shared_settings_flow(tmp_path):
    from cadd_fep.openfe_abfe.settings_gui import review
    from caddforge.gui import discover_gui_extensions
    from caddforge_gui.config import GuiConfig
    from caddforge_gui.workbench import Workbench
    extensions=[extension for extension in discover_gui_extensions() if extension.plugin_id=='fep']
    assert len(extensions)==1
    host=Workbench(GuiConfig(runs_root=tmp_path/'runs',registry_path=tmp_path/'registry.sqlite'),extensions)
    descriptor=host.descriptor('fep','openfe-abfe')
    assert descriptor['settings'][0]['config_field']=='settings_overrides'
    assert descriptor['editors']==[]
    assert all(group['advanced'] for group in descriptor['groups'] if group['step']=='method')
    (tmp_path/'ligand.sdf').write_text('synthetic')
    (tmp_path/'protein.pdb').write_text('END\n')
    config={'ligand_sdf':str(tmp_path/'ligand.sdf'),'protein_pdb':str(tmp_path/'protein.pdb'),
            'settings_overrides':{'protocol_repeats':2,'complex_simulation_settings.production_length':'4 nanosecond'}}
    cfg,errors=host.validate('fep','openfe-abfe',config)
    assert not errors
    summary=review(cfg)
    assert summary['rows']['Independent repeats per leg']==2
    magnitude, unit = summary['rows']['Complex alchemical production length'].split()
    assert float(magnitude) == 4
    assert unit == 'nanosecond'
    assert cfg.settings_overrides['complex_simulation_settings.production_length']=='4 nanosecond'


def test_abfe_reads_only_authoritative_top_level_estimate(tmp_path):
    path = tmp_path / "openfe.json"
    path.write_text(
        json.dumps(
            {
                "estimate": {"magnitude": -7.25, "unit": "kcal/mol"},
                "uncertainty": {"magnitude": 0.12, "unit": "kcal/mol"},
                "leg": {"estimate": -100},
            }
        )
    )
    job = Job(
        id="abfe", tool_name="openfe-abfe", backend="local", run_directory=tmp_path
    )
    result = Result(
        job_id=job.id,
        tool_name=job.tool_name,
        status=JobStatus.COMPLETED,
        paths={"results_json": path},
    )
    metrics = abfe_workbench_analysis(job, result)["metrics"]
    assert metrics["Binding free energy"] == "-7.25 kcal/mol"
    path.write_text(json.dumps({"leg": {"estimate": -100}}))
    assert "Binding free energy" not in abfe_workbench_analysis(job, result)["metrics"]


def test_rbfe_shows_only_committed_edge_values(tmp_path, monkeypatch):
    from cadd_fep.openfe_rbfe_septop.analysis import (
        depiction_name,
        publish_depictions,
        publish_edge_preview,
    )
    from rdkit import Chem

    network_path = tmp_path / "network.json"
    network_path.write_text("{}")
    nodes = [
        SimpleNamespace(
            ligand_id=name,
            display_name=name.upper(),
            canonical_smiles="CC",
            formal_charge=0,
            properties={"layout_x": 75},
            molblock=Chem.MolToMolBlock(Chem.MolFromSmiles("CC")),
        )
        for name in ("a", "b")
    ]
    edge = SimpleNamespace(
        edge_id="a-b",
        source_id="a",
        target_id="b",
        edge_kind="manual",
        scores={"similarity": 0.8},
    )
    monkeypatch.setattr(
        "cadd_fep.gui_extension.load_network",
        lambda path: SimpleNamespace(nodes=nodes, edges=[edge]),
    )
    records = tmp_path / "records"
    record = records / "fingerprint"
    record.mkdir(parents=True)
    (record / "record.json").write_text(
        json.dumps({"edge_id": "a-b", "status": "completed"})
    )
    (record / "openfe_results.json").write_text(
        json.dumps(
            {
                "estimate": {"magnitude": -1.23, "unit": "kcal/mol"},
                "uncertainty": {"magnitude": 0.12, "unit": "kcal/mol"},
            }
        )
    )
    marker = record / "completed.marker"
    marker.touch()
    thumbnails = publish_depictions(
        SimpleNamespace(nodes=nodes), tmp_path / "depictions"
    )
    job = Job(
        id="rbfe",
        tool_name="openfe-rbfe-septop",
        backend="local",
        run_directory=tmp_path,
    )
    result = Result(
        job_id=job.id,
        tool_name=job.tool_name,
        status=JobStatus.COMPLETED,
        paths={
            "network_json": network_path,
            "edge_records": records,
            "network_depictions": thumbnails,
        },
    )
    payload = rbfe_workbench_analysis(job, result)["network"]
    assert payload["directed"] is True
    assert payload["edge_uncertainty"] == "OpenFE reported repeat spread"
    assert payload["nodes"][0]["label"] == "A"
    assert payload["nodes"][0]["layout_x"] == 75
    assert payload["nodes"][0]["depiction_path"] == thumbnails / depiction_name("a")
    assert payload["edges"][0]["result_label"] == "-1.23 kcal/mol"
    assert payload["edges"][0]["uncertainty"] == 0.12
    (record / "openfe_results.json").write_text(
        json.dumps(
            {
                "estimate": {"magnitude": -4.184, "unit": "kilojoule_per_mole"},
                "uncertainty": {"magnitude": 0, "unit": "kilocalorie_per_mole"},
                "protocol_result": {
                    "data": {"complex": {"repeat": [{}]}, "solvent": {"repeat": [{}]}}
                },
            }
        )
    )
    publish_edge_preview(record)
    (record / "record.json").write_text(
        json.dumps({"edge_id": "a-b", "status": "reused"})
    )
    reused = rbfe_workbench_analysis(job, result)["network"]["edges"][0]
    assert reused["result_label"] == "-1 kcal/mol"
    assert reused["uncertainty"] is None
    marker.unlink()
    assert (
        rbfe_workbench_analysis(job, result)["network"]["edges"][0]["result_label"]
        is None
    )


def test_rbfe_edge_worker_uses_live_core_reporting_and_cli_logs(tmp_path, monkeypatch, capsys):
    from cadd_fep.openfe_rbfe_septop.workflow import (
        EdgeQuickrun,
        OpenfeRbfeSeptopConfig,
    )
    from caddforge.cli import main
    from caddforge.core.lifecycle import execute_job
    from caddforge.core.reporting import read_progress
    from caddforge.core.runtime_context import context_from_job
    ligand, protein, transformation = (tmp_path / name for name in ("ligand.sdf", "protein.pdb", "transform.json"))
    for path in (ligand, protein, transformation):
        path.write_text("{}")
    root = tmp_path / "edges" / "edge-1"
    config = OpenfeRbfeSeptopConfig(ligand_sdf=ligand, protein_pdb=protein, registry_path=tmp_path / "registry.sqlite")
    job = Job("edge-job", "openfe-rbfe-septop", backend="local", run_directory=root)
    context = context_from_job(job, allocated_runtime=True, scratch_dir=tmp_path / "scratch")
    item = {"edge_id": "edge-1", "edge_run_dir": str(root), "edge_record_dir": str(tmp_path / "records/edge-1"), "transformation_json": str(transformation)}
    def fake_run(command, *, cwd, stdout, stderr, text, check=False):
        stdout.write("OpenFE live output\n"); stdout.flush()
        stderr.write("OpenFE diagnostic\n"); stderr.flush()
        Path(command[command.index("-o") + 1]).write_text('{"estimate": -1}')
        # The engine is still active; a synchronous flush models a timer tick.
        from caddforge.core.reporting import current_reporter
        reporter = current_reporter()
        assert reporter.flush()
        assert (root / "results/openfe_stdout.log").read_text() == "OpenFE live output\n"
        assert read_progress(job)["eta_seconds"] is None
        return SimpleNamespace(returncode=0)
    monkeypatch.setattr("caddforge.core.processes.subprocess.run", fake_run)
    result = execute_job(job, EdgeQuickrun(config, item), context, registry_path=config.registry_path)
    assert result.status == JobStatus.COMPLETED
    assert (tmp_path / "records/edge-1/completed.marker").is_file()
    assert read_progress(job)["schema_version"] == 2
    monkeypatch.setattr(main, "get_job", lambda identifier: job)
    main.logs(job.id, follow=False)
    logs = capsys.readouterr().out
    assert "OpenFE live output" in logs and "OpenFE diagnostic" in logs and "stage=" in logs


def test_septop_structured_settings_are_absent_from_manual_groups() -> None:
    from cadd_fep.gui_extension import FepGuiExtension

    spec = next(tool for tool in FepGuiExtension.tools if tool.tool_id == "fep/openfe-rbfe-septop")
    assert spec.settings[0].config_field == "settings_overrides"
    for group in spec.groups:
        assert {"protocol_repeats", "settings_overrides"}.isdisjoint(group.fields)
