"""Scientific completeness remains independent of transport success."""

import csv
from types import SimpleNamespace
import sys
import os

import pytest

from cadd_fep.host_results import records, write
from cadd_fep.host_settings import validate_overrides


def quantity(kcal):
    return {"val": kcal * 4.184, "unit": "kilojoule_per_mole"}


def payload():
    data = {}
    for leg in ("complex", "solvent"):
        data[leg] = {}
        for idx in (1, 2):
            data[leg][str(idx)] = [
                dict(
                    outputs={
                        "unit_estimate": quantity(idx),
                        "unit_estimate_error": quantity(0.15),
                        "standard_state_correction": quantity(0.25),
                        "standard_state_correction_A": quantity(0.125),
                        "standard_state_correction_B": quantity(0.375),
                        "simtype": leg,
                        "repeat_id": idx,
                    }
                )
            ]
    return dict(
        protocol_result=dict(data=data),
        estimate=quantity(-4.5),
        uncertainty=quantity(0.55),
    )


@pytest.mark.parametrize("relative", [False, True])
def test_leg_identity_uncertainty_and_failure(tmp_path, relative):
    edge = (
        SimpleNamespace(edge_id="e", source_id="x", target_id="y") if relative else None
    )

    def run(data, success=True):
        return records(data, repeats=2, success=success, edge=edge, source_record=5)

    rows = run(payload())
    assert rows[-1]["estimate"] == pytest.approx(-4.5)
    assert rows[-1]["repeat_spread"] == pytest.approx(0.55)
    assert all(row["convergence"] == "unassessed" for row in rows)
    assert rows[0]["source_id"] == ("x" if relative else "5")
    assert rows[0]["mbar_error"] == pytest.approx(0.15)
    assert rows[0]["leg"] == "complex" and rows[2]["leg"] == "solvent"
    assert [row["repeat_id"] for row in rows[:-1]] == ["1", "2"] * 2
    with write(tmp_path / "test.csv", rows).open() as stream:
        assert len(list(csv.DictReader(stream))) == 5
    for field in (
        "unit_estimate",
        "unit_estimate_error",
        "standard_state_correction_B" if relative else "standard_state_correction",
    ):
        data = payload()
        del data["protocol_result"]["data"]["complex"]["2"][0]["outputs"][field]
        assert run(data)[-1]["estimate"] is None
    for spread in (
        None,
        quantity(-1),
        quantity(float("inf")),
        {"val": 1, "unit": "nanosecond"},
    ):
        data = payload()
        data["uncertainty"] = spread
        assert run(data)[-1]["status"] == "incomplete"
    data = payload()
    del data["protocol_result"]["data"]["solvent"]["2"]
    assert run(data)[-1]["estimate"] is None
    failed = run(payload(), False)
    assert failed[-1]["estimate"] is None and failed[-1]["status"] == "failed"


@pytest.mark.parametrize(
    "key,value",
    [
        ("thermo_settings.temperature", "-1 kelvin"),
        ("thermo_settings.temperature", "1e999 kelvin"),
        ("complex_simulation_settings.production_length", "1e999 nanosecond"),
        ("engine_settings.compute_platform", "file"),
        ("forcefield_settings.forcefields", ["private.xml"]),
        ("protocol_repeats", True),
    ],
)
def test_reject_invalid_quantities_and_resources(key, value):
    with pytest.raises(ValueError):
        validate_overrides({"settings_overrides": {key: value}})


def test_native_septop_tables_and_version():
    pytest.importorskip("openfe")
    from cadd_fep.openfe_rbfe_septop.settings_gui import check_worker, native_settings

    for override in (
        {"complex_lambda_settings.lambda_vdw_B": [0, 1]},
        {"solvent_simulation_settings.n_replicas": 7},
        {"thermo_settings.temperature": "5 nanosecond"},
    ):
        with pytest.raises(ValueError):
            native_settings({"settings_overrides": override})
    with pytest.raises(ValueError, match="version"):
        check_worker(
            SimpleNamespace(
                metadata={"settings_versions": {"settings_overrides": "0.0.1"}}
            )
        )


def test_wire_result_roles(tmp_path):
    pytest.importorskip("caddforge.host.conformance")
    from caddforge.host.conformance import Client, check_descriptor

    client = Client(
        sys.executable, dict(os.environ, CADDFORGE_HOST_ROOT=str(tmp_path / "host"))
    )
    for name in ("rbfe", "openfe-rbfe-septop", "openfe-abfe"):
        descriptor = check_descriptor(client, "fep/" + name)
        assert (
            "x-caddforge-host-overrides"
            in descriptor["schema"]["properties"]["settings_overrides"]
        )
        columns = {
            col["name"]: col
            for port in descriptor["outputs"]
            for col in port["semantics"]["columns"]
        }
        assert columns["estimate"]["unit"] == "kcal/mol"
        assert columns["leg"]["role"]
        if name == "rbfe":
            assert columns["complex_spread"]["unit"] == "kcal/mol"
            assert columns["mbar_bootstrap_error"]["unit"] == "kcal/mol"
        else:
            assert columns["mbar_error"]["unit"] == "kcal/mol"
            assert columns["repeat_spread"]["unit"] == "kcal/mol"
