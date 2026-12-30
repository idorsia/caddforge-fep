"""Exercise both installed scoped network editors without launching simulations."""

import base64
import hashlib
import json
import os
import sys
import time

import pytest

pytest.importorskip("caddforge.host.conformance")
from caddforge.host.conformance import Client, check_descriptor


def assets(client, tmp_path, *, single=False):
    from rdkit import Chem
    from rdkit.Chem import AllChem

    def upload(path):
        source = path.read_bytes()
        return [
            client.call(
                "upload",
                data=base64.b64encode(source).decode(),
                sha256=hashlib.sha256(source).hexdigest(),
                suffix=path.suffix,
            )["handle"]
        ]

    pdb = tmp_path / "receptor.pdb"
    pdb.write_text(
        "ATOM      1  CA  ALA A   1      17.000  17.000  17.000  1.00  0.00           C  \nEND\n"
    )
    if single:
        from openmm.app import PDBFile, Modeller
        from openmm.app.forcefield import _getDataDirectories
        from pathlib import Path

        source = PDBFile(str(Path(_getDataDirectories()[0]) / "test.pdb"))
        model = Modeller(source.topology, source.positions)
        model.delete(
            [
                r
                for r in model.topology.residues()
                if r.name in {"HOH", "Cl", "Na", "CL", "NA"}
            ]
        )
        with pdb.open("w") as handle:
            PDBFile.writeFile(model.topology, model.positions, handle)
    sdf = tmp_path / "poses.sdf"
    with Chem.SDWriter(str(sdf)) as writer:
        for i, smiles in enumerate(("Cc1ccccc1", "Cc1ccc(C)cc1"), 1):
            if single and i == 2:
                break
            mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
            assert AllChem.EmbedMolecule(mol, randomSeed=41) == 0
            if i == 2:
                AllChem.AlignMol(
                    mol,
                    first,
                    atomMap=[(j if j < 5 else j + 1, j) for j in range(1, 7)],
                )
            else:
                first = mol
            mol.SetProp("_Name", f"mol-{i}")
            writer.write(mol)
    return {"receptor": upload(pdb), "ligands": upload(sdf)}


@pytest.mark.parametrize("name", ["openfe-rbfe-septop", "rbfe"])
def test_round_trip(tmp_path, name):
    client = Client(
        sys.executable, dict(os.environ, CADDFORGE_HOST_ROOT=str(tmp_path / "host"))
    )
    tool = check_descriptor(client, "fep/" + name)
    assert tool["workbench"]["editor"]["fields"] == ["portable_network"]
    if (
        name == "rbfe"
        and client.call("readiness", tool=tool["id"], target="planning")["status"]
        != "ready"
    ):
        pytest.skip("Requires native Hybrid planner")
    draft = dict(
        tool=tool["id"],
        descriptor=tool["descriptor_fingerprint"],
        inputs=assets(client, tmp_path),
        settings={"operation_mode": "plan"},
    )

    def start():
        return client.call("editor", action="start", draft=draft, version=1)

    rejected = dict(
        draft,
        inputs={"network": draft["inputs"]["ligands"]},
        settings={"operation_mode": "run"},
    )
    assert client.request("validate", **rejected)["error"] == "retained_result_required"
    a, b = start(), start()
    assert a["session"] != b["session"]
    assert str(tmp_path) not in json.dumps(a)
    assert len(a["state"]["nodes"]) == 2 and a["state"]["edges"]
    common = dict(version=1, session=a["session"])
    client.call(
        "editor",
        action="update",
        revision=0,
        state=dict(a["state"], selected=[]),
        **common,
    )
    invalid = client.request("editor", action="save", revision=1, **common)
    assert invalid["error"] == "validation_failed"
    assert invalid["fields"][0]["loc"] == ["portable_network", "edges"]
    assert client.call("editor", action="resume", **common)["dirty"]
    tampered = json.loads(json.dumps(a["state"]))
    tampered["nodes"][0]["record"] = 2
    client.call("editor", action="update", revision=1, state=tampered, **common)
    assert "error" in client.request("editor", action="save", revision=2, **common)
    client.call("editor", action="update", revision=2, state=a["state"], **common)
    saved = client.call("editor", action="save", revision=3, **common)
    assert client.call("editor", action="resume", **common)["draft"] == saved["draft"]
    assert client.call(
        "editor", version=1, action="cancel", session=b["session"], revision=0
    )["cancelled"]
    selection = saved["draft"]["settings"]["portable_network"]
    assert selection["edges"] == a["state"]["selected"]
    if client.call("readiness", tool=tool["id"], target="local")["status"] != "ready":
        assert client.request("review", **saved["draft"])["error"] == "local_not_ready"
        return
    replacement = assets(client, tmp_path)
    changed = dict(saved["draft"], inputs=replacement)
    assert client.request("review", **changed)["error"] == "stale_editor"
    review = client.call("review", **saved["draft"])
    job = client.call(
        "submit",
        review=review["review"],
        fingerprint=review["fingerprint"],
        key="network",
    )["job"]
    for _ in range(120):
        status = client.call("status", job=job)["status"]
        if status in ("FAILED", "COMPLETED"):
            break
        time.sleep(0.25)
    assert status == "COMPLETED"
    results = client.call("results", job=job)
    count = "planned_edges" if name == "openfe-rbfe-septop" else "Transformations"
    assert any(
        row["name"] == count and row["value"] == len(selection["edges"])
        for row in results["rows"]
    )
    archive = next(
        row["asset"]
        for row in results["rows"]
        if row["kind"] == "artifact" and row["name"] == "network_bundle"
    )
    assert archive["sha256"] == selection["bundle_sha256"]
    assert archive["producer"]["job"] == job
    run = dict(
        draft,
        inputs={"network": [archive["handle"]]},
        settings={
            "operation_mode": "run",
            "settings_overrides": {"protocol_repeats": 2},
        },
    )
    retained = client.call("editor", action="start", draft=run, version=1)
    assert (
        retained["state"]["frozen"]
        and retained["state"]["network"] == archive["sha256"]
    )
    confirmed = client.call(
        "editor", action="save", session=retained["session"], version=1, revision=0
    )
    snapshot = client.call("review", **confirmed["draft"])["snapshot"]
    assert (
        snapshot["settings"]["portable_network"]["bundle_sha256"] == archive["sha256"]
    )
    settings = snapshot["workbench"]["settings"]["settings_overrides"]
    assert type(settings["version"]) is int and settings["version"] == 1
    assert settings["engine_version"] == "1.13.0" and settings["source"] == "installed"
    assert (
        next(f["value"] for f in settings["fields"] if f["path"] == "protocol_repeats")
        == 2
    )
    assert snapshot["workbench"]["review"]["rows"]
    if name != "rbfe":
        assert [len(row["fields"]) for row in settings["schedules"]] == [6, 6]
    client.call("editor", action="update", revision=4, state=a["state"], **common)
    assert client.request("review", **saved["draft"])["error"] == "stale_editor"


def test_worker_rechecks_raw_inputs(tmp_path):
    from types import SimpleNamespace
    from cadd_fep.portable_network import verify_inputs
    from caddforge.core.filesystem import file_sha256

    pdb, sdf = tmp_path / "x.pdb", tmp_path / "x.sdf"
    pdb.write_bytes(b"ATOM  1\n")
    sdf.write_bytes(b"ligands\n")
    config = SimpleNamespace(
        operation_mode="plan",
        protein_pdb=pdb,
        ligand_sdfs=[sdf],
        portable_network=object(),
    )
    job = SimpleNamespace(
        metadata={
            "host_review": "review",
            "host_input_sha256": {
                "receptor": [file_sha256(pdb)],
                "ligands": [file_sha256(sdf)],
            },
        }
    )
    verify_inputs(config, job)
    for path in (sdf, pdb):
        original = path.read_bytes()
        path.write_bytes(original.replace(b"\n", b"\r\n"))
        with pytest.raises(ValueError, match="Prepared inputs"):
            verify_inputs(config, job)
        path.write_bytes(original)


def test_duplicate_hybrid_records_rejected_before_planning(tmp_path):
    from cadd_fep.openfe_rbfe.settings import RbfeConfig
    from cadd_fep.portable_network import plan
    from unittest.mock import MagicMock

    assets(MagicMock(), tmp_path)
    path = tmp_path / "poses.sdf"
    sdf = path.read_bytes()
    path.write_bytes(sdf.split(b"$$$$\n")[0] + b"$$$$\n" + sdf)
    cfg = RbfeConfig(
        operation_mode="plan", protein_pdb=tmp_path / "receptor.pdb", ligand_sdfs=[path]
    )
    with pytest.raises(ValueError, match="Duplicate Hybrid"):
        plan(cfg)


def test_ambiguous_septop_transformations_rejected():
    from types import SimpleNamespace
    from cadd_fep.portable_network import choose, projection

    network = SimpleNamespace(
        edges=[
            SimpleNamespace(edge_id="a__b__c", source_id=a, target_id=b)
            for a, b in [("a", "b__c"), ("a__b", "c")]
        ]
    )
    for callback, args in [
        (projection, (None, network)),
        (choose, (network, ["a__b__c"] * 2)),
    ]:
        with pytest.raises(ValueError, match="uniquely"):
            callback(*args)


def test_absolute_settings(tmp_path):
    pytest.importorskip("openmm")
    client = Client(
        sys.executable, dict(os.environ, CADDFORGE_HOST_ROOT=str(tmp_path / "host"))
    )
    tool = check_descriptor(client, "fep/openfe-abfe")
    inputs = assets(client, tmp_path, single=True)
    inputs["ligand"] = inputs.pop("ligands")
    draft = dict(
        tool=tool["id"],
        descriptor=tool["descriptor_fingerprint"],
        inputs=inputs,
        settings={"run_quickrun": False},
    )
    if (
        client.call("readiness", tool=tool["id"], target="planning")["status"]
        != "ready"
    ):
        assert client.request("validate", **draft)["error"] == "planning_not_ready"
        return
    assert client.call("validate", **draft)["valid"]
    if "producer-review.v1" in client.call("hello", protocol=[1, 0])["capabilities"]:
        from rdkit import Chem
        from rdkit.Chem import AllChem

        def invalid_input(role, path):
            data = path.read_bytes()
            handle = client.call(
                "upload",
                suffix=path.suffix,
                sha256=hashlib.sha256(data).hexdigest(),
                data=base64.b64encode(data).decode(),
            )["handle"]
            assert "error" in client.request(
                "validate", **dict(draft, inputs={**inputs, role: [handle]})
            )

        mol = Chem.AddHs(Chem.MolFromSmiles("C[NH3+]"))
        assert AllChem.EmbedMolecule(mol, randomSeed=3) == 0
        with Chem.SDWriter(str(tmp_path / "charged.sdf")) as writer:
            writer.write(mol)
        invalid_input("ligand", tmp_path / "charged.sdf")
        (tmp_path / "short.pdb").write_text(
            "ATOM      1  CA  ALA A   1      17.000  17.000  17.000  1.00  0.00           C  \nEND\n"
        )
        invalid_input("receptor", tmp_path / "short.pdb")
    invalid = dict(
        draft,
        settings={
            "settings_overrides": {"thermo_settings.temperature": "2 nanosecond"}
        },
    )
    issue = client.request("validate", **invalid)
    assert issue["fields"][0]["loc"] == [
        "settings_overrides",
        "thermo_settings.temperature",
    ]
    if client.call("readiness", tool=tool["id"], target="local")["status"] == "ready":
        review = client.call("review", **draft)["snapshot"]["workbench"]
        settings = review["settings"]["settings_overrides"]
        assert type(settings["version"]) is int and settings["version"] == 1
        assert (
            settings["engine_version"] == "1.13.0" and settings["source"] == "installed"
        )
        assert len(settings["schedules"]) == 2
        for key, value in [
            ("complex_lambda_settings.lambda_vdw", [0, 1]),
            ("thermo_settings.temperature", "2 nanosecond"),
        ]:
            draft["settings"]["settings_overrides"] = {key: value}
            assert "error" in client.request("validate", **draft)


def test_reference_schedule_rejects_exposed_charges(monkeypatch):
    from types import SimpleNamespace
    from cadd_fep.openfe_abfe import settings_gui
    from cadd_fep.openfe_abfe.portable import review_inputs
    fields = {"count": 2, "elec": [0, 1], "vdw": [1, 1], "restraints": [0, 1]}
    monkeypatch.setattr(settings_gui, "describe", lambda _: dict(
        engine_version="1.13.0", source="reference",
        fields=[dict(path=k, value=v) for k, v in fields.items()],
        schedules=[dict(count_field="count", fields=["elec","vdw","restraints"])]))
    with pytest.raises(ValueError, match="electrostatics"):
        review_inputs(SimpleNamespace(model_dump=lambda **kw: {}), {})
