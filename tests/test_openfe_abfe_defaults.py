"""ABFE defaults, override precedence, and effective protocol settings."""

from __future__ import annotations

import hashlib
import inspect
import json
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import pytest
from pydantic import ValidationError

from cadd_fep.openfe_abfe.defaults import configure_protocol_settings
from cadd_fep.openfe_abfe.workflow import OpenfeAbfeConfig, OpenfeAbfeWorkflow


SCALAR_DEFAULTS = {
    "complex_simulation_settings.real_time_analysis_interval": "10 picosecond",
    "complex_equil_simulation_settings.equilibration_length": "0.2 nanosecond",
    "complex_equil_simulation_settings.production_length": "0.5 nanosecond",
    "complex_equil_simulation_settings.equilibration_length_nvt": "0.10 nanosecond",
    "complex_simulation_settings.equilibration_length": "0.2 nanosecond",
    "complex_simulation_settings.production_length": "2.0 nanosecond",
    "complex_simulation_settings.n_replicas": 68,
    "solvent_equil_simulation_settings.equilibration_length": "0.1 nanosecond",
    "solvent_equil_simulation_settings.production_length": "0.5 nanosecond",
    "solvent_equil_simulation_settings.equilibration_length_nvt": "0.05 nanosecond",
    "solvent_simulation_settings.equilibration_length": "0.1 nanosecond",
    "solvent_simulation_settings.production_length": "1 nanosecond",
    "solvent_simulation_settings.real_time_analysis_interval": "10 picosecond",
    "solvent_simulation_settings.n_replicas": 60,
    "engine_settings.compute_platform": "CUDA",
}

# Fingerprints catch changes to any interior schedule value, including repeated points.
LAMBDA_SHA256 = {
    "complex_lambda_settings.lambda_elec": "9d622358884730467bc00062b69d209e299fb1eaf650752ce1aa809493950b3e",
    "complex_lambda_settings.lambda_vdw": "689398caf86808ba6ec3c804ed6141873042f1ef9132b95839144e0b9a932b05",
    "complex_lambda_settings.lambda_restraints": "2e61c54406b127bf8cb935dd2355b22fbc76ac7fd13b19d06d884e7bf714a2fe",
    "solvent_lambda_settings.lambda_elec": "39f8a08c3acd45d283f2862e1e76ef62ccd2f47577ee27ac9a6868f0132fc821",
    "solvent_lambda_settings.lambda_vdw": "d9aff7db7604fe68ecb2ddb611f7b1d550d4fb61cb1f45a95fa70d0c532aa2b5",
    "solvent_lambda_settings.lambda_restraints": "a090214f885a60c7e0ba6ca7524659071eca674484ac48fa11f26dc72a151009",
}


@pytest.fixture
def inputs(tmp_path: Path) -> dict[str, Path]:
    """Provide paths for configuration validation without molecular preparation."""
    paths = {"ligand_sdf": tmp_path / "ligand.sdf", "protein_pdb": tmp_path / "protein.pdb"}
    for path in paths.values():
        path.touch()
    return paths


def assert_lambda_schedules(overrides: dict[str, Any]) -> None:
    """Check every point of all six default schedules."""
    for name, expected in LAMBDA_SHA256.items():
        values = [float(value) for value in overrides[name]]
        assert len(values) == (68 if name.startswith("complex") else 60)
        assert all(0 <= value <= 1 for value in values)
        assert all(a <= b for a, b in zip(values, values[1:]))
        assert hashlib.sha256(json.dumps(values).encode()).hexdigest() == expected, name


@pytest.mark.parametrize("overrides", [None, {}, {"engine_settings.compute_platform": "CPU"}])
def test_configs_retain_defaults_with_omitted_empty_or_partial_overrides(
    inputs: dict[str, Path], overrides: dict[str, Any] | None,
) -> None:
    kwargs = {} if overrides is None else {"settings_overrides": overrides}
    config = OpenfeAbfeConfig(**inputs, **kwargs)
    assert config.protocol_repeats == 1
    for name, expected in SCALAR_DEFAULTS.items():
        assert config.settings_overrides[name] == (overrides or {}).get(name, expected)
    assert_lambda_schedules(config.settings_overrides)
    assert "protocol_repeats" not in config.settings_overrides


def test_config_roundtrip_retains_effective_defaults_and_custom_settings(
    inputs: dict[str, Path],
) -> None:
    custom = {"complex_simulation_settings.production_length": "4 nanosecond"}
    config = OpenfeAbfeConfig(**inputs, settings_overrides=custom)
    restored = OpenfeAbfeConfig.model_validate_json(config.model_dump_json())
    assert restored.settings_overrides == config.settings_overrides
    assert restored.settings_overrides["complex_simulation_settings.production_length"] == "4 nanosecond"
    assert restored.settings_overrides["solvent_simulation_settings.n_replicas"] == 60
    assert custom == {"complex_simulation_settings.production_length": "4 nanosecond"}


def test_configuration_and_example_defaults_are_independent(inputs: dict[str, Path]) -> None:
    first = OpenfeAbfeConfig(**inputs)
    second = OpenfeAbfeConfig(**inputs)
    first.settings_overrides["complex_lambda_settings.lambda_elec"][1] = 0.123
    first.settings_overrides["engine_settings.compute_platform"] = "CPU"
    assert second.settings_overrides["engine_settings.compute_platform"] == "CUDA"
    assert_lambda_schedules(second.settings_overrides)
    example = OpenfeAbfeConfig.example_dict()
    assert example["protocol_repeats"] == 1
    assert "protocol_repeats" not in example["settings_overrides"]
    assert_lambda_schedules(example["settings_overrides"])
    example["settings_overrides"]["solvent_lambda_settings.lambda_vdw"].clear()
    assert_lambda_schedules(OpenfeAbfeConfig.example_dict()["settings_overrides"])

    supplied = {"complex_lambda_settings.lambda_elec": second.settings_overrides[
        "complex_lambda_settings.lambda_elec"
    ]}
    custom = OpenfeAbfeConfig(**inputs, settings_overrides=supplied)
    custom.settings_overrides["complex_lambda_settings.lambda_elec"].clear()
    assert_lambda_schedules(second.settings_overrides)


def stub_settings() -> SimpleNamespace:
    """Represent supported OpenFE fields with an upstream repeat count."""
    settings = SimpleNamespace(protocol_repeats=3)
    for name in [*SCALAR_DEFAULTS, *LAMBDA_SHA256]:
        group, field = name.split(".")
        if not hasattr(settings, group):
            setattr(settings, group, SimpleNamespace())
        setattr(getattr(settings, group), field, None)
    return settings


@pytest.mark.parametrize(
    "top_level, override, expected",
    [(1, None, 1), (4, None, 4), (4, 2, 2), (None, None, 3), (None, 2, 2)],
)
def test_protocol_repeat_precedence(
    inputs: dict[str, Path], top_level: int | None, override: int | None, expected: int,
) -> None:
    values = {} if override is None else {"protocol_repeats": override}
    config = OpenfeAbfeConfig(**inputs, protocol_repeats=top_level, settings_overrides=values)
    settings = stub_settings()
    OpenfeAbfeWorkflow(config)._apply_settings_overrides(settings, SimpleNamespace())
    assert settings.protocol_repeats == expected
    assert settings.complex_simulation_settings.n_replicas == 68
    settings.complex_lambda_settings.lambda_elec.clear()
    assert_lambda_schedules(config.settings_overrides)


@pytest.mark.parametrize("path", ["unknown_group.value", "engine_settings.unknown_field"])
def test_unknown_override_paths_still_fail(inputs: dict[str, Path], path: str) -> None:
    config = OpenfeAbfeConfig(**inputs, settings_overrides={path: 1})
    with pytest.raises(ValueError, match="Unknown settings"):
        OpenfeAbfeWorkflow(config)._apply_settings_overrides(stub_settings(), SimpleNamespace())


@pytest.mark.parametrize("value", [None, [], "not a mapping"])
def test_invalid_override_types_are_rejected(inputs: dict[str, Path], value: Any) -> None:
    with pytest.raises(ValidationError):
        OpenfeAbfeConfig(**inputs, settings_overrides=value)


def test_defaults_apply_to_real_openfe_settings(inputs: dict[str, Path]) -> None:
    pytest.importorskip("openfe")
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
    from openfe.protocols.openmm_afe.equil_solvation_afe_method import AbsoluteSolvationProtocol
    from openff.units import unit

    config = OpenfeAbfeConfig(**inputs)
    settings = AbsoluteBindingProtocol.default_settings()
    OpenfeAbfeWorkflow(config)._apply_settings_overrides(settings, unit)
    assert settings.protocol_repeats == 1
    for path, expected in SCALAR_DEFAULTS.items():
        group, field = path.split(".")
        actual = getattr(getattr(settings, group), field)
        if isinstance(expected, str) and len(expected.split()) == 2:
            number, unit_name = expected.split()
            assert actual.to(getattr(unit, unit_name)).magnitude == pytest.approx(float(number))
        else:
            assert actual == expected
    schedules = {
        path: getattr(getattr(settings, path.split(".")[0]), path.split(".")[1])
        for path in LAMBDA_SHA256
    }
    assert_lambda_schedules(schedules)
    AbsoluteBindingProtocol(settings=settings)
    AbsoluteBindingProtocol._validate_lambda_schedule(
        settings.complex_lambda_settings, settings.complex_simulation_settings,
    )
    AbsoluteSolvationProtocol._validate_lambda_schedule(
        settings.solvent_lambda_settings, settings.solvent_simulation_settings,
    )

    # A partial runtime override must not drop either leg's schedule or other defaults.
    configure_protocol_settings(
        settings, unit,
        overrides={"complex_simulation_settings.production_length": "4 nanosecond"},
    )
    assert settings.complex_simulation_settings.production_length == 4 * unit.nanosecond
    assert settings.solvent_simulation_settings.production_length == 1 * unit.nanosecond


def test_gui_settings_and_config_match_workflow_defaults(inputs: dict[str, Path]) -> None:
    pytest.importorskip("fastapi")
    pytest.importorskip("caddforge_gui")
    pytest.importorskip("openfe")
    from fastapi.encoders import jsonable_encoder
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
    from openff.units import unit
    from cadd_fep import gui_extension

    expected = AbsoluteBindingProtocol.default_settings()
    config = OpenfeAbfeConfig(**inputs)
    OpenfeAbfeWorkflow(config)._apply_settings_overrides(expected, unit)
    payload = gui_extension.openfe_abfe_settings()
    assert jsonable_encoder(payload) == jsonable_encoder({"settings": expected.model_dump()})
    assert gui_extension.openfe_abfe_config()["config"]["protocol_repeats"] == 1
    upload_default = inspect.signature(gui_extension.openfe_abfe_run_upload).parameters[
        "protocol_repeats"
    ].default
    assert upload_default.default == 1


def test_cli_template_shows_effective_abfe_defaults(monkeypatch: pytest.MonkeyPatch) -> None:
    """Exercise show-config without loading unrelated installed scientific plugins."""
    from importlib import import_module
    from typer.testing import CliRunner
    import yaml

    cli = import_module("caddforge.cli.main")
    monkeypatch.setattr(cli, "get_tool", lambda *_: SimpleNamespace(config_cls=OpenfeAbfeConfig))
    result = CliRunner().invoke(cli.app, ["show-config", "fep", "openfe-abfe"])
    assert result.exit_code == 0, result.output
    config = yaml.safe_load(result.stdout)
    assert config["protocol_repeats"] == 1
    for name, expected in SCALAR_DEFAULTS.items():
        assert config["settings_overrides"][name] == expected
    assert_lambda_schedules(config["settings_overrides"])
