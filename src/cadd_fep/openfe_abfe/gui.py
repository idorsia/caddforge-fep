"""ABFE workbench exposure with shared settings and committed diagnostic views."""

from __future__ import annotations

from pathlib import Path
from typing import TYPE_CHECKING, Any

from caddforge.core import Job, JobStatus, Result
from caddforge.gui import GuiFieldGroup, GuiResultView, GuiSettingsSpec, GuiToolSpec

from .settings_gui import describe, review, validate_config

if TYPE_CHECKING:
    from .workflow import OpenfeAbfeConfig


def prepare(config: OpenfeAbfeConfig, job: Job) -> None:
    """Retain custom scientific dependencies before native execution."""
    from .settings_assets import retain_forcefields

    retain_forcefields(config, job)


def analysis_view(job: Job, result: Result | None) -> dict[str, Any]:
    if result and result.paths.get("gui_analysis_manifest"):
        return {
            "kind": "metrics",
            "view_index": str(result.paths["gui_analysis_manifest"]),
        }
    # Keep the legacy authoritative top-level estimate adapter; never open a huge
    # serialized protocol result in an HTTP request.
    raw = result.paths.get("results_json") if result else None
    if raw and not Path(raw).resolve().is_relative_to(
        Path(job.run_directory).resolve()
    ):
        return {
            "kind": "metrics",
            "warnings": [
                "Legacy result is outside the recorded job; use its original retained artifacts."
            ],
        }
    if raw and Path(raw).is_file() and Path(raw).stat().st_size > 8 * 1024 * 1024:
        return {
            "kind": "metrics",
            "warnings": [
                "Legacy OpenFE result exceeds the preview budget. Download the original result from Files."
            ],
        }
    from cadd_fep.gui_extension import abfe_workbench_analysis

    source = abfe_workbench_analysis(job, result)
    if result and result.status != JobStatus.COMPLETED:
        source["metrics"].pop("Binding free energy", None)
        source["metrics"].pop("Uncertainty", None)
        source.setdefault("warnings", []).append(
            "Partial legacy diagnostics; no complete binding free energy is implied."
        )
    elif "Uncertainty" in source.get("metrics", {}):
        source["metrics"]["OpenFE reported repeat spread"] = source["metrics"].pop(
            "Uncertainty"
        )
    if result and result.extra.get("gui_diagnostics_error"):
        source.setdefault("warnings", []).append(
            "Recorded diagnostic preview unavailable: "
            + str(result.extra["gui_diagnostics_error"])
        )
    return source


def tool_spec() -> GuiToolSpec:
    return GuiToolSpec(
        "fep/openfe-abfe",
        "OpenFE ABFE",
        "Prepare and run absolute binding free-energy calculations with explicit complex and solvent settings.",
        "Free energy",
        "layers",
        groups=(
            GuiFieldGroup(
                "Binding system",
                ("protein_pdb", "ligand_sdf", "ligand_index"),
                step="inputs",
                description="Ligand index is zero based in the scientific configuration. Supply the bound ligand coordinates and the matching receptor.",
            ),
            GuiFieldGroup(
                "Operation",
                ("run_quickrun",),
                advanced=True,
                description="Disable execution to prepare transformations only; this does not calculate a binding free energy.",
            ),
            GuiFieldGroup(
                "Ligand charges",
                (
                    "partial_charge_method",
                    "off_toolkit_backend",
                    "charge_n_conformers",
                    "overwrite_charges",
                ),
                advanced=True,
            ),
            GuiFieldGroup(
                "Input repair",
                ("fix_protein_pdb", "require_neutral_ligand"),
                advanced=True,
                description="PDBFixer repairs missing residues/atoms using the existing native policy. Neutral-ligand restrictions are unchanged.",
            ),
            GuiFieldGroup(
                "Advanced runtime",
                (
                    "charge_nagl_model",
                    "charge_processors",
                    "transformation_dir_name",
                    "quickrun_workdir",
                    "quickrun_output",
                    "quickrun_extra_args",
                ),
                advanced=True,
            ),
        ),
        settings=(
            GuiSettingsSpec(
                "settings_overrides",
                "Simulation settings",
                describe,
                ("protocol_repeats", "host_min_distance_nm", "host_max_distance_nm"),
            ),
        ),
        config_preparer=validate_config,
        job_preparer=prepare,
        review_adapter=review,
        terminal_diagnostics=True,
        results=(
            GuiResultView("metrics"),
            GuiResultView("timeseries"),
            GuiResultView("matrix"),
            GuiResultView("structure"),
        ),
        analysis_adapter=analysis_view,
    )
