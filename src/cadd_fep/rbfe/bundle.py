"""SepTop network models carried by the shared RBFE container."""

from __future__ import annotations

import json
import tempfile
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import Any
from uuid import uuid4

from cadd_fep.network_bundle import (
    NETWORK,
    SEPTOP,
    open_bundle,
    write_bundle,
)

from .network import RbfeNetworkModel


@dataclass(frozen=True, slots=True)
class LoadedRbfeBundle:
    """Extracted SepTop network and optional reusable edge records."""

    bundle_root: Path
    network: RbfeNetworkModel
    network_json_path: Path
    edge_records_dir: Path | None


def _protein_references(
    payload: dict[str, Any],
) -> Iterator[tuple[dict[str, Any], str]]:
    for node in payload.get("nodes", []):
        if node.get("protein_pdb"):
            yield node, "protein_pdb"
    for edge in payload.get("edges", []):
        if edge.get("protein_pdb"):
            yield edge, "protein_pdb"
        scores = edge.get("scores", {})
        if scores.get("representative_protein_pdb"):
            yield scores, "representative_protein_pdb"
    for component in payload.get("metadata", {}).get("components", []):
        if isinstance(component, dict) and component.get("representative_protein_pdb"):
            yield component, "representative_protein_pdb"


def save_network_bundle(
    network: RbfeNetworkModel,
    *,
    bundle_path: Path,
    edge_records_dir: Path | None = None,
) -> None:
    """Archive the reviewed network, receptor files and optional native records."""
    payload = network.model_dump(mode="json")
    files: dict[str, Path | bytes] = {}
    sources: dict[Path, str] = {}
    for owner, key in _protein_references(payload):
        source = Path(owner[key]).resolve()
        if source not in sources:
            member = f"proteins/{source.name}"
            suffix = 1
            while member in files:
                member = f"proteins/{source.stem}_{suffix}{source.suffix}"
                suffix += 1
            sources[source] = member
            files[member] = source
        owner[key] = sources[source]
    if edge_records_dir is not None and edge_records_dir.is_dir():
        for record in edge_records_dir.rglob("*"):
            if record.is_file():
                if not record.resolve().is_relative_to(edge_records_dir.resolve()):
                    raise ValueError(
                        f"Edge record is outside its directory: {record.name}"
                    )
                files[
                    f"edge_records/{record.relative_to(edge_records_dir).as_posix()}"
                ] = record
    files[NETWORK] = json.dumps(payload, indent=2).encode()
    write_bundle(bundle_path, SEPTOP, files)


def extract_network_bundle(bundle_path: Path, *, extract_dir: Path) -> LoadedRbfeBundle:
    """Verify and unpack a current or legacy SepTop bundle."""
    destination = extract_dir.resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_dir() and any(destination.iterdir()):
        # Retries and repeated imports use their own artifact set.
        destination = destination / f"bundle-{uuid4().hex}"

    with open_bundle(bundle_path, SEPTOP) as archive:
        if archive.hashes is None and set(archive.members) == {
            "network.json",
            "sha256",
        }:
            raise ValueError(
                "This bundle is for Hybrid RBFE. Select a SepTop RBFE bundle."
            )
        raw_network = archive.read(NETWORK)
        payload = RbfeNetworkModel.model_validate_json(raw_network).model_dump()
        for owner, key in _protein_references(payload):
            member = owner[key]
            path = PurePosixPath(member)
            if member not in archive.members or path.parts[0] != "proteins":
                raise ValueError(
                    f"RBFE bundle receptor is missing from proteins/: {member}"
                )
            owner[key] = str(destination / member)
        network = RbfeNetworkModel.model_validate(payload)

        with tempfile.TemporaryDirectory(
            dir=destination.parent, prefix=".rbfe-bundle-"
        ) as temporary:
            staging = Path(temporary) / "contents"
            staging.mkdir()
            archive.extract(staging)
            staging.rename(destination)

    edge_records = destination / "edge_records"
    return LoadedRbfeBundle(
        bundle_root=destination,
        network=network,
        network_json_path=destination / NETWORK,
        edge_records_dir=edge_records if edge_records.is_dir() else None,
    )
