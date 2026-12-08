"""Cross-protocol archive format and backward compatibility."""

import hashlib
import json
from pathlib import Path
from zipfile import ZipFile

import pytest
from cadd_fep.network_bundle import BUNDLE_FORMAT, HYBRID, MANIFEST, NETWORK, SEPTOP
from cadd_fep.openfe_rbfe.network import Network, load_bundle, save_bundle
from cadd_fep.rbfe import (
    RbfeEdgeModel,
    RbfeNetworkModel,
    RbfeNetworkNodeModel,
    RbfePlannerSettings,
    extract_network_bundle,
    save_network_bundle,
)


def _septop(protein: str, other: str) -> RbfeNetworkModel:
    return RbfeNetworkModel(
        tool_name=SEPTOP,
        network_mode="create",
        planner_settings=RbfePlannerSettings(),
        nodes=[
            RbfeNetworkNodeModel(
                ligand_id=identifier,
                display_name=identifier,
                canonical_smiles="CC",
                formal_charge=0,
                protein_pdb=path,
                source_kind="test",
                source_key=identifier,
            )
            for identifier, path in (("a", protein), ("b", other))
        ],
        edges=[
            RbfeEdgeModel(
                edge_id="a-b",
                source_id="a",
                target_id="b",
                edge_kind="manual",
                protein_source_id="a",
                protein_pdb=protein,
                component_id="a",
                scores={"representative_protein_pdb": protein},
            )
        ],
    )


def _assert_manifest(path: Path, protocol: str) -> None:
    with ZipFile(path) as archive:
        manifest = json.loads(archive.read(MANIFEST))
        assert manifest["format"] == BUNDLE_FORMAT
        assert manifest["version"] == 1
        assert manifest["protocol"] == protocol
        assert manifest["network_json"] == NETWORK
        assert set(manifest["sha256"]) == set(archive.namelist()) - {MANIFEST}
        for name, digest in manifest["sha256"].items():
            assert digest == hashlib.sha256(archive.read(name)).hexdigest()


def test_hybrid_new_and_legacy_bundles(tmp_path):
    network = Network(receptor_pdb="ATOM  \r\n", receptor_filename="protein.pdb")
    path = tmp_path / "hybrid.zip"
    save_bundle(network, path)
    _assert_manifest(path, HYBRID)
    with ZipFile(path) as archive:
        assert archive.read("proteins/receptor.pdb") == b"ATOM  \r\n"
        assert "receptor_pdb" not in json.loads(archive.read(NETWORK))
    assert load_bundle(path) == network
    with pytest.raises(ValueError, match="for Hybrid RBFE"):
        extract_network_bundle(path, extract_dir=tmp_path / "rejected")

    legacy = tmp_path / "legacy-hybrid.zip"
    payload = network.model_dump_json().encode()
    with ZipFile(legacy, "w") as archive:
        archive.writestr("network.json", payload)
        archive.writestr("sha256", hashlib.sha256(payload).hexdigest())
    assert load_bundle(legacy) == network


def test_septop_new_and_legacy_bundles(tmp_path):
    proteins = [
        tmp_path / directory / "receptor.pdb" for directory in ("first", "second")
    ]
    for index, protein in enumerate(proteins):
        protein.parent.mkdir()
        protein.write_bytes(f"RECEPTOR {index}".encode())
    records = tmp_path / "records"
    records.mkdir()
    (records / "completed.marker").touch()
    bundle = tmp_path / "septop.zip"
    network = _septop(*(str(protein) for protein in proteins))
    save_network_bundle(network, bundle_path=bundle, edge_records_dir=records)
    _assert_manifest(bundle, SEPTOP)
    with pytest.raises(ValueError, match="for SepTop RBFE"):
        load_bundle(bundle)
    for protein in proteins:
        protein.unlink()

    extracted = extract_network_bundle(bundle, extract_dir=tmp_path / "extract")
    for index, node in enumerate(extracted.network.nodes):
        assert Path(node.protein_pdb).read_bytes() == f"RECEPTOR {index}".encode()
    edge = extracted.network.edges[0]
    assert edge.protein_pdb == edge.scores["representative_protein_pdb"]
    assert extracted.edge_records_dir is not None
    assert (extracted.edge_records_dir / "completed.marker").exists()

    legacy = tmp_path / "legacy-septop.zip"
    legacy_network = _septop("proteins/a.pdb", "proteins/b.pdb")
    with ZipFile(legacy, "w") as archive:
        archive.writestr(NETWORK, legacy_network.model_dump_json())
        archive.writestr("proteins/a.pdb", "RECEPTOR A")
        archive.writestr("proteins/b.pdb", "RECEPTOR B")
        archive.writestr(
            MANIFEST,
            json.dumps(
                {
                    "version": 1,
                    "network_json": NETWORK,
                    "proteins_dir": "proteins",
                    "edge_records_dir": None,
                }
            ),
        )
    reopened = extract_network_bundle(legacy, extract_dir=tmp_path / "extract")
    assert reopened.bundle_root != extracted.bundle_root
    assert reopened.edge_records_dir is None
    assert Path(reopened.network.nodes[0].protein_pdb).read_text() == "RECEPTOR A"


@pytest.mark.parametrize(
    "member", ["proteins/receptor.pdb", "edge_records/completed.marker"]
)
def test_reject_modified_members_without_publishing_extraction(tmp_path, member):
    source = tmp_path / "receptor.pdb"
    source.write_text("RECEPTOR")
    bundle = tmp_path / "septop.zip"
    records = tmp_path / "records"
    records.mkdir()
    (records / "completed.marker").touch()
    save_network_bundle(
        _septop(str(source), str(source)), bundle_path=bundle, edge_records_dir=records
    )
    modified = tmp_path / "modified.zip"
    with ZipFile(bundle) as original, ZipFile(modified, "w") as export:
        for name in original.namelist():
            export.writestr(name, b"changed" if name == member else original.read(name))
    destination = tmp_path / "target"
    with pytest.raises(ValueError, match="checksum verification failed"):
        extract_network_bundle(modified, extract_dir=destination)
    assert not destination.exists()


def test_failed_export_preserves_existing_bundle(tmp_path):
    source = tmp_path / "receptor.pdb"
    source.write_text("RECEPTOR")
    bundle = tmp_path / "septop.zip"
    network = _septop(str(source), str(source))
    save_network_bundle(network, bundle_path=bundle)
    original = bundle.read_bytes()
    source.unlink()
    with pytest.raises(FileNotFoundError):
        save_network_bundle(network, bundle_path=bundle)
    assert bundle.read_bytes() == original
    assert not list(tmp_path.glob("*.pending"))
