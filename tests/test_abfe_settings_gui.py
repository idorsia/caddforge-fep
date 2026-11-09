"""The editor describes native models while preserving scientific override semantics."""

from __future__ import annotations

import builtins
from copy import deepcopy
from importlib.metadata import version
from pathlib import Path

import pytest
from cadd_fep.openfe_abfe import settings_gui as gui
from cadd_fep.openfe_abfe.defaults import configure_protocol_settings
from cadd_fep.openfe_abfe.workflow import OpenfeAbfeConfig


@pytest.fixture
def native_openfe():
    """Keep native engine checks separate from portable reference-catalogue CI."""
    return pytest.importorskip("openfe")


def test_installed_models_and_defaults_are_authoritative_without_dynamics(monkeypatch, native_openfe):
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
    from openff.units import unit

    def forbidden(*args, **kwargs):
        raise AssertionError("Editing settings must not construct a protocol DAG")

    monkeypatch.setattr(AbsoluteBindingProtocol, "create", forbidden)
    expected = AbsoluteBindingProtocol.default_settings()
    expected.restraint_settings.host_min_distance = 0.5 * unit.nanometer
    expected.restraint_settings.host_max_distance = 1.5 * unit.nanometer
    configure_protocol_settings(expected, unit)
    assert gui.native_settings({}) == expected
    catalogue = gui.describe({})
    assert catalogue["source"] == "installed"
    assert catalogue["engine_version"] == version("openfe")

    def leaves(model, prefix=""):
        return {
            path
            for key in type(model).model_fields
            for path in (
                leaves(getattr(model, key), prefix + key + ".")
                if hasattr(type(getattr(model, key)), "model_fields")
                else {prefix + key}
            )
        }

    assert {f["path"] for f in catalogue["fields"]} == leaves(expected)
    assert not any(f["changed"] for f in catalogue["fields"])
    assert {field["path"] for field in catalogue["fields"] if field["common"]} == {
        "protocol_repeats",
        "complex_simulation_settings.production_length",
        "solvent_simulation_settings.production_length",
        "thermo_settings.temperature",
    }
    labels={field['path']:field['label'] for field in catalogue['fields']}
    assert labels['complex_simulation_settings.production_length']=='Complex production per replica'
    assert labels['solvent_simulation_settings.production_length']=='Solvent production per replica'
    # Every reset value, including compound units and nullable settings, is valid.
    for field in catalogue["fields"]:
        gui.native_settings({"settings_overrides": {field["path"]: field["default"]}})


def test_override_precedence_units_null_false_and_noop_roundtrip(native_openfe):
    velocity_path = next(
        field["path"] for field in gui.describe({})["fields"]
        if field["path"].endswith("integrator_settings.reassign_velocities")
    )
    overrides = {
        "protocol_repeats": 2,
        "complex_simulation_settings.production_length": "4000 picosecond",
        "thermo_settings.redox_potential": None,
        "complex_simulation_settings.early_termination_target_error": "0 kilocalorie_per_mole",
        velocity_path: False,
    }
    original = deepcopy(overrides)
    data = {"protocol_repeats": 5, "settings_overrides": overrides}
    assert gui.validate_config(data) is data
    assert overrides == original
    values = {f["path"]: f["value"] for f in gui.describe(data)["fields"]}
    assert values["protocol_repeats"] == 2
    from openff.units import Quantity

    assert Quantity(values["complex_simulation_settings.production_length"]).to(
        "nanosecond"
    ).m == pytest.approx(4)
    assert values["thermo_settings.redox_potential"] is None
    assert values[velocity_path] is False
    assert gui.native_settings({"protocol_repeats": None}).protocol_repeats == 3


@pytest.mark.parametrize(
    "override",
    [
        {"does_not_exist": 5},
        {"thermo_settings.temperature": "2 nanometer"},
        {"complex_simulation_settings.n_replicas": 2},
        {"complex_lambda_settings.lambda_elec": [0, 1]},
        {"complex_lambda_settings.lambda_vdw": [2] * 68},
    ],
)
def test_invalid_native_settings_and_coupled_schedules_are_rejected(override, native_openfe):
    with pytest.raises(ValueError):
        gui.validate_config({"settings_overrides": override})
    catalog = gui.describe({"settings_overrides": override})
    assert len(catalog["fields"]) >= 129
    assert any("settings are invalid" in message for message in catalog["warnings"])


def test_reference_only_when_openfe_absent_and_import_failures_are_explicit(
    monkeypatch,
):
    real = builtins.__import__

    def absent(name, *args, **kwargs):
        if name == "openfe":
            raise ModuleNotFoundError("No OpenFE", name="openfe")
        return real(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", absent)
    catalog = gui.describe({"settings_overrides": {"protocol_repeats": 4}})
    assert catalog["source"] == "reference"
    assert {field["path"] for field in catalog["fields"] if field["common"]} == gui.COMMON
    assert (
        next(f for f in catalog["fields"] if f["path"] == "protocol_repeats")["value"]
        == 4
    )
    assert any("validation is deferred" in w for w in catalog["warnings"])

    def broken(name, *args, **kwargs):
        if name == "openfe":
            raise ModuleNotFoundError("Broken dependency", name="openmm")
        return real(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", broken)
    with pytest.raises(ValueError, match="cannot load"):
        gui.describe({})


def test_quantity_arrays_and_nullable_box_settings_keep_native_shapes(native_openfe):
    catalog = gui.describe({})
    fields = {f["path"]: f for f in catalog["fields"]}
    assert {"type": "null"} in fields["complex_solvation_settings.solvent_padding"][
        "schema"
    ]["anyOf"]
    assert (
        fields["complex_solvation_settings.box_vectors"]["schema"]["anyOf"][0]["items"][
            "type"
        ]
        == "array"
    )
    settings = gui.native_settings(
        {
            "settings_overrides": {
                "complex_solvation_settings.solvent_padding": None,
                "complex_solvation_settings.box_shape": None,
                "complex_solvation_settings.box_size": {
                    "val": [6, 6, 6],
                    "unit": "nanometer",
                },
            }
        }
    )
    assert gui.serial(settings.complex_solvation_settings.box_size) == {
        "val": [6, 6, 6],
        "unit": "nanometer",
    }


def test_custom_xml_includes_are_retained_without_metadata_copy(tmp_path, monkeypatch):
    import shutil
    from types import SimpleNamespace

    from cadd_fep.openfe_abfe.settings_assets import retain_forcefields

    parent = tmp_path / "source"
    parent.mkdir()
    (tmp_path / "a.sdf").write_text("synthetic")
    (tmp_path / "a.pdb").write_text("END\n")
    (parent / "child.xml").write_text("<ForceField><AtomTypes/></ForceField>")
    (parent / "main.xml").write_text(
        '<ForceField><Include file="child.xml"/></ForceField>'
    )
    config = OpenfeAbfeConfig(
        ligand_sdf=tmp_path / "a.sdf",
        protein_pdb=tmp_path / "a.pdb",
        settings_overrides={
            "forcefield_settings.forcefields": [
                str(parent / "main.xml"),
                "amber/ff14SB.xml",
            ]
        },
    )

    def forbidden(*args, **kwargs):
        raise PermissionError("SMB metadata denied")

    monkeypatch.setattr(shutil, "copystat", forbidden)
    retain_forcefields(config, SimpleNamespace(run_directory=tmp_path / "job"))
    import xml.etree.ElementTree as ET

    retained = Path(config.settings_overrides["forcefield_settings.forcefields"][0])
    child = Path(ET.parse(retained).find(".//Include").get("file"))
    assert (
        child.is_relative_to(tmp_path / "job")
        and child.read_text() == (parent / "child.xml").read_text()
    )
    assert (
        config.settings_overrides["forcefield_settings.forcefields"][1]
        == "amber/ff14SB.xml"
    )
