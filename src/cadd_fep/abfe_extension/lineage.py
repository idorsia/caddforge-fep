"""Bind the native ABFE result to the exact engine and archived reporter pair."""

from __future__ import annotations

import hashlib
import json
import math
import sys
from importlib import metadata
from pathlib import Path
from typing import Any

from caddforge.core.filesystem import file_sha256
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import get_job
from caddforge.core.result import Result


def runtime(pack: Path | None) -> dict[str, Any]:
    """Fingerprint installed engine code as well as package versions and worker pack."""
    import openfe

    root = Path(openfe.__file__).resolve().parent
    digest = hashlib.sha256()
    for file in sorted(root.rglob("*.py")):
        digest.update(
            str(file.relative_to(root)).encode()
            + b"\0"
            + bytes.fromhex(file_sha256(file))
        )
    return {
        "python": sys.version.split()[0],
        "openfe_code_sha256": digest.hexdigest(),
        "versions": {
            name: metadata.version(name)
            for name in (
                "openfe",
                "gufe",
                "openmm",
                "openmmtools",
                "pymbar",
                "numpy",
                "netCDF4",
            )
        },
        "pack_sha256": file_sha256(pack) if pack else None,
    }


def check_launch(job: Job, pack: Path | None, fingerprint: dict[str, Any]) -> None:
    """Check the pack selected by the Core launcher against the worker configuration."""
    if job.backend == "slurm":
        actual = job.metadata.get("slurm_env_pack") or {}
        if (
            not pack
            or not actual.get("path")
            or Path(actual["path"]).resolve() != pack.resolve()
            or actual.get("sha256") != fingerprint["pack_sha256"]
        ):
            raise ValueError("Slurm launch pack differs from the verified environment")


def platform_settings(name: str | None, devices: list[int] | None) -> dict[str, Any]:
    """Resolve the same platform and numerical properties as the OpenFE worker."""
    from openfe.protocols.openmm_utils.omm_compute import get_openmm_platform

    platform = get_openmm_platform(name, devices)
    return {
        "name": platform.getName(),
        "devices": devices,
        "properties": {
            k: platform.getPropertyDefaultValue(k)
            for k in platform.getPropertyNames()
            if k in {"Precision", "DeterministicForces", "DeviceIndex"}
        },
    }


def energy(quantity: Any) -> float:
    """Require native energy units, preserving the supplied sign."""
    value = float(quantity.to("kilocalorie_per_mole").m)
    if not math.isfinite(value):
        raise ValueError("Nonfinite parent cycle energy")
    return value


def receipt(
    job: Job,
    raw: Path,
    work: Path,
    public: Path,
    pack: Path | None,
    *,
    engine: Any,
    repeats: int,
) -> dict[str, Any]:
    """Capture reporter identities on the successful fresh-run worker before scratch relocation."""
    from ..openfe_abfe.diagnostics import _read

    if not job.metadata.get("attempt_id"):
        raise ValueError("Run through Core to record the ABFE attempt")
    fingerprint = runtime(pack)
    check_launch(job, pack, fingerprint)
    payload = _read(raw)
    protocol = payload["protocol_result"]
    data = protocol["data"] if isinstance(protocol, dict) else protocol.data
    legs = {}
    files = {}
    seen = set()
    for name in ("complex", "solvent"):
        terms = {}
        for repeat, units in data[name].items():
            if len(units) != 1:
                raise ValueError("Only single-generation ABFE repeats can be extended")
            unit = units[0]
            output = unit["outputs"] if isinstance(unit, dict) else unit.outputs
            if (
                str(output["repeat_id"]) != str(repeat)
                or output["simtype"] != name
                or output["generation"] != 0
            ):
                raise ValueError("Inconsistent ABFE leg/repeat identity")
            terms[str(repeat)] = {
                "estimate": energy(output["unit_estimate"]),
                "correction": energy(output["standard_state_correction"])
                if name == "complex"
                else 0.0,
            }
            pair = {}
            for key in ("trajectory", "checkpoint"):
                path = Path(output[key]).resolve(strict=True)
                relative = path.relative_to(work.resolve())
                if path in seen or not path.is_file():
                    raise ValueError(
                        "Reporter files must be unique to a leg and repeat"
                    )
                seen.add(path)
                pair[key] = {
                    "path": str(public.resolve() / relative),
                    "sha256": file_sha256(path),
                }
            files[f"{name}/{repeat}"] = pair
        legs[name] = terms
    if repeats < 1 or any(len(terms) != repeats for terms in legs.values()):
        raise ValueError("Incomplete repeat pairs")
    return {
        "version": 1,
        "job_id": job.id,
        "attempt_id": job.metadata["attempt_id"],
        "runtime": fingerprint,
        "platform": platform_settings(engine.compute_platform, engine.gpu_device_index),
        "native_sha256": file_sha256(raw),
        "legs": legs,
        "files": files,
        "binding": energy(payload["estimate"]),
    }


def discover(config: Any) -> dict[str, Any]:
    """Controller-only lookup. Allocated workers receive the frozen selection."""
    from .analysis import cycle

    parent = get_job(config.parent_job_id, registry_path=config.registry_path)
    if (
        not parent
        or parent.status != JobStatus.COMPLETED
        or parent.tool_name != "openfe-abfe"
        or parent.metadata.get("section") != "fep"
    ):
        raise ValueError("Select a completed registered fep/openfe-abfe parent job")
    root = Path(parent.run_directory).resolve()
    target = config.run_directory
    if target and (
        target.resolve().is_relative_to(root) or root.is_relative_to(target.resolve())
    ):
        raise ValueError("Extension run directory must be separate from the parent")
    record = root / "results/result_record.json"
    result = Result.from_dict(json.loads(record.read_text()))
    from caddforge.core.execution_state import read_state

    attempt = read_state(parent)
    if not attempt or (
        attempt.get("job_id") != parent.id
        or not parent.metadata.get("attempt_id")
        or attempt.get("phase") != "terminal"
        or attempt.get("status") != "COMPLETED"
        or attempt.get("attempt_id") != result.extra.get("execution_attempt")
        or attempt.get("attempt_id") != parent.metadata.get("attempt_id")
    ):
        raise ValueError("Parent attempt is no longer the completed result")
    quickrun = result.paths.get("quickrun_workdir")
    if (
        target
        and quickrun
        and (
            target.resolve().is_relative_to(quickrun.resolve())
            or quickrun.resolve().is_relative_to(target.resolve())
        )
    ):
        raise ValueError("Extension output overlaps parent quickrun directory")
    proof = result.extra.get("extension_receipt")
    if (
        result.job_id != parent.id
        or result.tool_name != parent.tool_name
        or result.status != JobStatus.COMPLETED
        or not proof
        or proof.get("version") != 1
        or proof["job_id"] != parent.id
        or proof["attempt_id"] != (parent.metadata.get("attempt_id") or parent.id)
    ):
        raise ValueError(
            "Missing verified completed parent attempt and full reporter provenance. "
            + result.extra.get(
                "extension_unavailable",
                "Results-only or older unverified runs cannot be extended.",
            )
        )
    if proof["native_sha256"] != file_sha256(result.paths["results_json"]):
        raise ValueError("Native ABFE result changed")
    if config.backend == "slurm" and not config.slurm_env_pack_path:
        raise ValueError("Use the compatible Slurm environment pack for extension")
    if proof["runtime"] != runtime(config.slurm_env_pack_path):
        raise ValueError("Worker pack or engine fingerprint differs from the parent")
    key = f"{config.leg}/{config.repeat_id}"
    if key not in proof["files"]:
        raise ValueError("Unknown leg or exact decimal parent repeat ID")
    legs = proof["legs"]
    original = legs[config.leg][config.repeat_id]["estimate"]
    if (
        abs(
            cycle(legs, config.leg, config.repeat_id, original)["binding_kcal_mol"]
            - proof["binding"]
        )
        > 1e-6
    ):
        raise ValueError("Inconsistent parent binding cycle or correction sign")
    selection = {k: v for k, v in proof.items() if k != "files"}
    selection.update(
        leg=config.leg,
        repeat_id=config.repeat_id,
        pair=proof["files"][key],
        attempt_sha256=file_sha256(root / "execution_attempt.json"),
        parent_record=str(record),
        record_sha256=file_sha256(record),
        native=str(result.paths["results_json"].resolve()),
    )
    selection["lineage"] = hashlib.sha256(
        json.dumps(selection, sort_keys=True).encode()
    ).hexdigest()
    return selection


def verify(selection: dict[str, Any], config: Any) -> tuple[Path, Path]:
    """Recheck frozen evidence both before submission and on the worker."""
    if (selection["job_id"], selection["leg"], selection["repeat_id"]) != (
        config.parent_job_id,
        config.leg,
        config.repeat_id,
    ):
        raise ValueError("Extension request no longer matches reviewed parent")
    if runtime(config.slurm_env_pack_path) != selection["runtime"]:
        raise ValueError("Incompatible worker engine or pack digest")
    if (
        file_sha256(
            Path(selection["parent_record"]).parent.parent / "execution_attempt.json"
        )
        != selection["attempt_sha256"]
        or file_sha256(Path(selection["parent_record"])) != selection["record_sha256"]
        or file_sha256(Path(selection["native"])) != selection["native_sha256"]
    ):
        raise ValueError("Parent result or attempt changed")
    files = []
    for key in ("trajectory", "checkpoint"):
        data = selection["pair"][key]
        path = Path(data["path"])
        if not path.is_file() or file_sha256(path) != data["sha256"]:
            raise ValueError(f"Missing or changed full parent {key}")
        files.append(path)
    return files[0], files[1]
