"""Recorded native results produce portable views without recomputing science."""

import csv
import json
import struct
from pathlib import Path

import numpy as np
import pytest
from cadd_fep.openfe_abfe.diagnostics import publish_views
from caddforge.core import JobStatus, Result


def test_native_quantities_units_repeat_ids_matrices_and_structures(tmp_path):
    pytest.importorskip("openfe")
    from gufe.protocols.protocolunit import ProtocolUnitResult
    from gufe.tokenization import JSON_HANDLER, GufeKey
    from openfe.protocols.openmm_afe.afe_protocol_results import (
        AbsoluteBindingProtocolResult,
    )
    from openff.units import unit

    pdb = tmp_path / "prepared.pdb"
    pdb.write_text("END\n")
    output = {
        "unit_estimate": -3 * unit.kilocalorie_per_mole,
        "unit_estimate_error": 0.2 * unit.kilocalorie_per_mole,
        "standard_state_correction": 1 * unit.kilocalorie_per_mole,
        "pdb_structure": pdb,
        "forward_and_reverse_energies": {
            "fractions": np.array([0.5, 1]),
            "forward_DGs": np.array([-2, -3]) * unit.kilocalorie_per_mole,
            "reverse_DGs": np.array([-4, -3]) * unit.kilocalorie_per_mole,
            "forward_dDGs": np.array([0.3, 0.2]) * unit.kilocalorie_per_mole,
            "reverse_dDGs": np.array([0.4, 0.2]) * unit.kilocalorie_per_mole,
        },
        "unit_mbar_overlap": {
            "matrix": np.array([[0.9, 0.1], [0.1, 0.9]]),
            "scalar": 0.2,
        },
        "replica_exchange_statistics": {"matrix": np.eye(2)},
        "simtype": "complex",
        "repeat_id": 765,
    }
    record = ProtocolUnitResult(
        name="native record",
        source_key=GufeKey("Synthetic-123"),
        inputs={"repeat_id": 765},
        outputs=output,
    )
    protocol = AbsoluteBindingProtocolResult(complex={"765": [record]}, solvent={})
    raw = tmp_path / "native.json"
    raw.write_text(
        json.dumps(
            {
                "estimate": -7 * unit.kilocalorie_per_mole,
                "uncertainty": 0 * unit.kilocalorie_per_mole,
                "protocol_result": protocol.to_dict(),
                "unit_results": {str(record.key): record.to_keyed_dict()},
            },
            cls=JSON_HANDLER.encoder,
        )
    )
    result = Result("test", "openfe-abfe", JobStatus.COMPLETED)
    index = publish_views(
        tmp_path, result, raw_result=raw, input_pdb=pdb, repeats=1, executed=True
    )
    entries = list(csv.DictReader(index.open()))
    assert entries[0]["view_id"] == "overview"
    summary = json.loads((index.parent / entries[0]["manifest"]).read_text())
    assert "Binding free energy" not in summary["metrics"]
    portable = list(csv.DictReader((index.parent / "free_energy.csv").open()))
    assert portable[0]["repeat_id"] == "765" and float(portable[0]["mbar_error"]) == 0.2
    assert portable[-1]["status"] == "incomplete" and not portable[-1]["estimate"]
    assert any("zero reported repeat spread" in w for w in summary["warnings"])
    diagnostic = next(e for e in entries if e["view_id"] == "diagnostics")
    assert diagnostic["group_id"] == "complex:765"
    view = json.loads((index.parent / diagnostic["manifest"]).read_text())
    assert view["series"][0]["points"] == [[0.5, -2, 0], [1, -3, 0]]
    assert view["series"][0]["confidence_interval"][1] == [-3.2, -2.8]
    matrix = view["matrices"][0]
    assert struct.unpack("<4d", (index.parent / matrix["path"]).read_bytes()) == (
        0.9,
        0.1,
        0.1,
        0.9,
    )
    assert (index.parent / view["structures"][0]["path"]).read_text() == "END\n"
    assert not Path(view["structures"][0]["path"]).is_absolute()
    rows = list(csv.DictReader((index.parent / "estimates.csv").open()))
    assert (
        next(r for r in rows if r["measurement"] == "Standard-state correction")[
            "value"
        ]
        == "1.0"
    )


def test_preparation_and_partial_results_do_not_claim_overall_free_energy(tmp_path):
    raw = tmp_path / "native.json"
    raw.write_text(json.dumps({"estimate": -999, "uncertainty": 0}))
    for executed, status in [(False, JobStatus.COMPLETED), (True, JobStatus.FAILED)]:
        index = publish_views(
            tmp_path,
            Result("test", "openfe-abfe", status),
            raw_result=raw,
            input_pdb=tmp_path / "absent",
            repeats=1,
            executed=executed,
        )
        summary = json.loads((index.parent / "overview.json").read_text())
        assert "Binding free energy" not in summary["metrics"]
        assert summary["warnings"]


def test_portable_native_tables(tmp_path):
    raw=tmp_path/"partial.json"
    outputs={"forward_and_reverse_energies":{"fractions":[0.5,1],"forward_DGs":[None,-1.25]},
        "unit_mbar_overlap":{"matrix":[[1,0],[None,1]]}}
    raw.write_text(json.dumps({"protocol_result":{"data":{"complex":{"abc":[{"outputs":outputs}]}}}}))
    index=publish_views(tmp_path,Result("fixture","openfe-abfe",JobStatus.FAILED),raw_result=raw,
        input_pdb=tmp_path/"absent",repeats=2,executed=True)
    rows=list(csv.DictReader((index.parent/"diagnostics.csv").open()))
    assert rows[0]["value"]=="-1.25" and rows[0]["lower"]==""
    assert rows[2]["value"]=="0.0" and rows[3]["value"]==""
    assert all(row["repeat_id"]=="abc" and row["leg"]=="complex" for row in rows)
    assert not list(csv.DictReader((index.parent/"free_energy.csv").open()))[-1]["estimate"]
