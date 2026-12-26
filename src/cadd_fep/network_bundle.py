"""Shared container for portable, protocol-specific RBFE networks."""

from __future__ import annotations

import hashlib
import io
import json
import re
import stat
from collections.abc import Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path, PurePosixPath
from typing import BinaryIO
from uuid import uuid4
from zipfile import ZIP_DEFLATED, BadZipFile, ZipFile, ZipInfo

BUNDLE_FORMAT = "caddforge-rbfe-network"
MANIFEST = "bundle_manifest.json"
NETWORK = "network/ligand_network.json"
HYBRID = "openfe-relative-hybrid-topology"
SEPTOP = "openfe-rbfe-septop"
MAX_NETWORK_BYTES = 64 * 1024 * 1024

_PROTOCOL_NAMES = {HYBRID: "Hybrid RBFE", SEPTOP: "SepTop RBFE"}
_SHA256 = re.compile(r"[0-9a-f]{64}")


def _canonical_path(name: str) -> str:
    path = PurePosixPath(name)
    if (
        not path.parts
        or path.is_absolute()
        or name != path.as_posix()
        or ".." in path.parts
        or any(char in name for char in ("\\", ":", "\x00"))
    ):
        raise ValueError(f"Unsafe path in RBFE network bundle: {name!r}")
    return name


def _copy_and_hash(source: BinaryIO, target: BinaryIO) -> str:
    digest = hashlib.sha256()
    while chunk := source.read(1024 * 1024):
        digest.update(chunk)
        target.write(chunk)
    return digest.hexdigest()


def write_bundle(path: Path, protocol: str, files: Mapping[str, Path | bytes]) -> None:
    """Publish a ZIP atomically, hashing the bytes actually written."""
    if NETWORK not in files or MANIFEST in files:
        raise ValueError("The RBFE bundle requires a network payload")
    for name in files:
        _canonical_path(name)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{uuid4().hex}.pending")
    try:
        with ZipFile(temporary, "x", compression=ZIP_DEFLATED) as archive:
            hashes = {}
            for name, content in sorted(files.items()):
                source = (
                    content.open("rb")
                    if isinstance(content, Path)
                    else io.BytesIO(content)
                )
                with source, archive.open(name, "w", force_zip64=True) as target:
                    hashes[name] = _copy_and_hash(source, target)
            archive.writestr(
                ZipInfo(MANIFEST),  # Fixed timestamp for reproducible reviewed bundle hashes.
                json.dumps(
                    {
                        "format": BUNDLE_FORMAT,
                        "version": 1,
                        "protocol": protocol,
                        "network_json": NETWORK,
                        "sha256": hashes,
                    },
                    indent=2,
                ),
            )
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


@dataclass(frozen=True)
class BundleArchive:
    """Validated archive inventory and reader for verified members."""

    archive: ZipFile
    members: Mapping[str, ZipInfo]
    hashes: Mapping[str, str] | None

    def _copy(self, name: str, target: BinaryIO, limit: int | None = None) -> None:
        member = self.members.get(name)
        if member is None:
            raise ValueError(f"RBFE bundle member is missing: {name}")
        if limit is not None and member.file_size > limit:
            raise ValueError(f"RBFE bundle member exceeds its size limit: {name}")
        with self.archive.open(member) as source:
            actual = _copy_and_hash(source, target)
        if self.hashes is not None and name != MANIFEST and actual != self.hashes[name]:
            raise ValueError(f"RBFE bundle checksum verification failed for {name}")

    def read(self, name: str, limit: int | None = None) -> bytes:
        """Read and verify one member with an optional size limit."""
        target = io.BytesIO()
        self._copy(name, target, limit)
        return target.getvalue()

    def extract(self, directory: Path) -> None:
        """Extract verified files into an empty staging directory."""
        for name in self.members:
            destination = directory / name
            destination.parent.mkdir(parents=True, exist_ok=True)
            with destination.open("xb") as target:
                self._copy(name, target)


@contextmanager
def open_bundle(path: Path, protocol: str) -> Iterator[BundleArchive]:
    """Validate the container and select a protocol-specific reader."""
    try:
        with ZipFile(path) as archive:
            names = set()
            members = {}
            for member in archive.infolist():
                name = _canonical_path(
                    member.orig_filename.removesuffix("/")
                    if member.is_dir()
                    else member.orig_filename
                )
                if name in names:
                    raise ValueError(f"Duplicate member in RBFE network bundle: {name}")
                names.add(name)
                kind = stat.S_IFMT(member.external_attr >> 16)
                if stat.S_ISLNK(kind):
                    raise ValueError(
                        f"Symlink entries are not supported in RBFE bundles: {name}"
                    )
                if not member.is_dir():
                    members[name] = member
            for name in members:
                if any(
                    parent.as_posix() in members
                    for parent in PurePosixPath(name).parents
                ):
                    raise ValueError(
                        f"Conflicting member paths in RBFE network bundle: {name}"
                    )
            reader = BundleArchive(archive, members, None)
            if MANIFEST not in members:
                yield reader
                return
            manifest = json.loads(reader.read(MANIFEST, MAX_NETWORK_BYTES))
            if (
                isinstance(manifest, dict)
                and manifest.keys()
                == {"version", "network_json", "proteins_dir", "edge_records_dir"}
                and manifest["version"] == 1
                and manifest["network_json"] == NETWORK
                and manifest["proteins_dir"] == "proteins"
                and manifest["edge_records_dir"] in (None, "edge_records")
            ):
                yield reader
                return
            if (
                not isinstance(manifest, dict)
                or manifest.get("format") != BUNDLE_FORMAT
                or type(manifest.get("version")) is not int
                or manifest["version"] != 1
            ):
                raise ValueError("Unsupported RBFE network bundle format or version")
            if manifest.get("protocol") != protocol:
                actual = _PROTOCOL_NAMES.get(
                    str(manifest.get("protocol")), "another protocol"
                )
                raise ValueError(
                    f"This bundle is for {actual}. Select a {_PROTOCOL_NAMES[protocol]} bundle."
                )
            hashes = manifest.get("sha256")
            if (
                manifest.get("network_json") != NETWORK
                or NETWORK not in members
                or not isinstance(hashes, dict)
                or hashes.keys() != members.keys() - {MANIFEST}
                or any(
                    not isinstance(value, str) or not _SHA256.fullmatch(value)
                    for value in hashes.values()
                )
            ):
                raise ValueError("Invalid RBFE bundle network or checksum inventory")
            yield BundleArchive(archive, members, hashes)
    except (BadZipFile, NotImplementedError) as error:
        raise ValueError("Invalid CADDForge RBFE network bundle") from error
