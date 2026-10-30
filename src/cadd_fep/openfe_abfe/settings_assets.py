"""Retain custom force-field XML graphs without changing parameter values."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING

from caddforge.core import Job
from caddforge.core.xml_dependencies import stage_xml_dependencies

if TYPE_CHECKING:
    from .workflow import OpenfeAbfeConfig


def retain_forcefields(config: OpenfeAbfeConfig, job: Job) -> None:
    key = "forcefield_settings.forcefields"
    names = config.settings_overrides.get(key)
    if names is None:
        return
    if not isinstance(names, list) or any(not isinstance(name, str) for name in names):
        raise ValueError("Force fields must be a list of XML names or paths")
    config.settings_overrides[key] = stage_xml_dependencies(
        names,
        Path(job.run_directory) / "uploads/forcefields",
        allow_external_include=lambda name: (
            not Path(name).is_absolute()
            and ("/" not in name or name.startswith(("amber", "charmm")))
        ),
    )
