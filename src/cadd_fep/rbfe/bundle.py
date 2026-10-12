"""Portable RBFE network bundle helpers."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path, PurePosixPath
import shutil
import stat
import tempfile
from typing import Any
from zipfile import ZIP_DEFLATED, ZipFile

from .network import RbfeNetworkModel


@dataclass(frozen=True, slots=True)
class LoadedRbfeBundle:
    """Extracted RBFE bundle contents."""

    bundle_root: Path
    network: RbfeNetworkModel
    network_json_path: Path
    edge_records_dir: Path | None


def save_network_bundle(
    network: RbfeNetworkModel,
    *,
    bundle_path: Path,
    edge_records_dir: Path | None = None,
) -> None:
    """Write a self-contained RBFE network bundle."""
    bundle_path.parent.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="caddforge_rbfe_bundle_") as tmp:
        root = Path(tmp)
        proteins_dir = root / "proteins"
        network_dir = root / "network"
        network_dir.mkdir(parents=True, exist_ok=True)

        protein_mapping = _copy_bundle_proteins(network, proteins_dir)
        payload = network.model_dump()
        _rewrite_network_payload_protein_paths(payload, protein_mapping)
        (network_dir / "ligand_network.json").write_text(
            json.dumps(payload, indent=2),
            encoding="utf-8",
        )

        if edge_records_dir is not None and edge_records_dir.exists():
            shutil.copytree(edge_records_dir, root / "edge_records")

        (root / "bundle_manifest.json").write_text(
            json.dumps(
                {
                    "version": 1,
                    "network_json": "network/ligand_network.json",
                    "proteins_dir": "proteins",
                    "edge_records_dir": "edge_records" if (root / "edge_records").exists() else None,
                },
                indent=2,
            ),
            encoding="utf-8",
        )

        with ZipFile(bundle_path, "w", compression=ZIP_DEFLATED) as zf:
            for path in sorted(root.rglob("*")):
                if path.is_dir():
                    continue
                zf.write(path, arcname=str(path.relative_to(root)))


def extract_network_bundle(bundle_path: Path, *, extract_dir: Path) -> LoadedRbfeBundle:
    """Extract a bundle and return the contained network plus reusable edge records."""
    extract_dir.mkdir(parents=True, exist_ok=True)
    with ZipFile(bundle_path, "r") as zf:
        _validate_bundle_members(zf)
        zf.extractall(extract_dir)

    network_json_path = extract_dir / "network" / "ligand_network.json"
    payload = json.loads(network_json_path.read_text(encoding="utf-8"))
    _absolutize_network_payload_protein_paths(payload, extract_dir)
    network = RbfeNetworkModel.model_validate(payload)
    edge_records_dir = extract_dir / "edge_records"
    if not edge_records_dir.exists():
        edge_records_dir = None
    return LoadedRbfeBundle(
        bundle_root=extract_dir,
        network=network,
        network_json_path=network_json_path,
        edge_records_dir=edge_records_dir,
    )


def _validate_bundle_members(zf: ZipFile) -> None:
    for member in zf.infolist():
        name = member.filename
        parts = PurePosixPath(name).parts
        if not name or name.startswith(("/", "\\")) or ".." in parts:
            raise ValueError(f"Unsafe path in RBFE network bundle: {name}")
        if ":" in parts[0]:
            raise ValueError(f"Unsafe path in RBFE network bundle: {name}")
        mode = member.external_attr >> 16
        if stat.S_IFMT(mode) == stat.S_IFLNK:
            raise ValueError(f"Symlink entries are not supported in RBFE network bundles: {name}")


def _copy_bundle_proteins(network: RbfeNetworkModel, proteins_dir: Path) -> dict[str, str]:
    proteins_dir.mkdir(parents=True, exist_ok=True)
    mapping: dict[str, str] = {}
    for protein in _iter_network_protein_paths(network):
        source = Path(protein)
        if protein in mapping:
            continue
        target_name = _unique_bundle_protein_name(source, mapping.values())
        target = proteins_dir / target_name
        shutil.copyfile(source, target)
        mapping[protein] = str(Path("proteins") / target_name)
    return mapping


def _iter_network_protein_paths(network: RbfeNetworkModel) -> list[str]:
    values: list[str] = []
    for node in network.nodes:
        if node.protein_pdb:
            values.append(node.protein_pdb)
    for edge in network.edges:
        if edge.protein_pdb:
            values.append(edge.protein_pdb)
    for item in network.metadata.get("components", []):
        if isinstance(item, dict):
            protein = item.get("representative_protein_pdb")
            if protein:
                values.append(str(protein))
    return sorted(set(values))


def _unique_bundle_protein_name(source: Path, existing: Any) -> str:
    existing_names = {str(item) for item in existing}
    base = source.name or "protein.pdb"
    if base not in existing_names:
        return base
    stem = source.stem or "protein"
    suffix = source.suffix or ".pdb"
    idx = 1
    while True:
        candidate = f"{stem}_{idx}{suffix}"
        if candidate not in existing_names:
            return candidate
        idx += 1


def _rewrite_network_payload_protein_paths(payload: dict[str, Any], mapping: dict[str, str]) -> None:
    for node in payload.get("nodes", []):
        protein = node.get("protein_pdb")
        if protein in mapping:
            node["protein_pdb"] = mapping[protein]
    for edge in payload.get("edges", []):
        protein = edge.get("protein_pdb")
        if protein in mapping:
            edge["protein_pdb"] = mapping[protein]
        scores = edge.get("scores")
        if isinstance(scores, dict):
            protein = scores.get("representative_protein_pdb")
            if protein in mapping:
                scores["representative_protein_pdb"] = mapping[protein]
    metadata = payload.get("metadata")
    if not isinstance(metadata, dict):
        return
    for component in metadata.get("components", []):
        if not isinstance(component, dict):
            continue
        protein = component.get("representative_protein_pdb")
        if protein in mapping:
            component["representative_protein_pdb"] = mapping[protein]


def _absolutize_network_payload_protein_paths(payload: dict[str, Any], bundle_root: Path) -> None:
    for node in payload.get("nodes", []):
        protein = node.get("protein_pdb")
        if protein and not Path(str(protein)).is_absolute():
            node["protein_pdb"] = str((bundle_root / str(protein)).resolve())
    for edge in payload.get("edges", []):
        protein = edge.get("protein_pdb")
        if protein and not Path(str(protein)).is_absolute():
            edge["protein_pdb"] = str((bundle_root / str(protein)).resolve())
        scores = edge.get("scores")
        if isinstance(scores, dict):
            protein = scores.get("representative_protein_pdb")
            if protein and not Path(str(protein)).is_absolute():
                scores["representative_protein_pdb"] = str((bundle_root / str(protein)).resolve())
    metadata = payload.get("metadata")
    if not isinstance(metadata, dict):
        return
    for component in metadata.get("components", []):
        if not isinstance(component, dict):
            continue
        protein = component.get("representative_protein_pdb")
        if protein and not Path(str(protein)).is_absolute():
            component["representative_protein_pdb"] = str((bundle_root / str(protein)).resolve())
