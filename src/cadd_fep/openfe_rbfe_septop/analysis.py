"""Publish lightweight previews for SepTop's shared network results view."""

from __future__ import annotations

import hashlib
import json
import logging
import math
from pathlib import Path
from typing import Any

from caddforge.core.filesystem import atomic_write_json

from cadd_fep.openfe_rbfe.depictions import molecule_picture
from cadd_fep.rbfe import RbfeNetworkModel

logger = logging.getLogger(__name__)
PREVIEW_LIGANDS = 500
EDGE_PREVIEW = "gui-edge.json"
ENERGY_SCALE = {
    "kilocalorie/mole": 1.0,
    "kilocalories/mole": 1.0,
    "kilocalorie_per_mole": 1.0,
    "kcal/mol": 1.0,
    "kilojoule/mole": 1 / 4.184,
    "kilojoules/mole": 1 / 4.184,
    "kilojoule_per_mole": 1 / 4.184,
    "kj/mol": 1 / 4.184,
}


def depiction_name(ligand_id: str) -> str:
    return hashlib.sha256(ligand_id.encode()).hexdigest() + ".png"


def publish_depictions(network: RbfeNetworkModel, directory: Path) -> Path | None:
    """Draw exact prepared ligands on the worker and skip unavailable depictions."""
    from rdkit import Chem

    try:
        directory.mkdir(parents=True, exist_ok=True)
    except OSError:
        logger.warning("Could not create SepTop ligand thumbnails", exc_info=True)
        return None
    published = False
    for node in network.nodes[:PREVIEW_LIGANDS]:
        if not node.molblock:
            continue
        try:
            mol = Chem.MolFromMolBlock(node.molblock, removeHs=False)
            if mol is not None:
                (directory / depiction_name(node.ligand_id)).write_bytes(
                    molecule_picture(mol, png=True)
                )
                published = True
        except (ValueError, RuntimeError, OSError):
            logger.warning("Could not depict SepTop ligand %s", node.ligand_id)
    return directory if published else None


def _energy_kcal(raw: Any) -> float | None:
    if not isinstance(raw, dict):
        return None
    unit = "".join(str(raw.get("unit", "")).lower().split())
    scale = ENERGY_SCALE.get(unit)
    value = raw.get("magnitude", raw.get("val", raw.get("value")))
    if scale is None or not isinstance(value, (int, float)) or isinstance(value, bool):
        return None
    return value * scale if math.isfinite(value) else None


def _repeat_spread_kcal(payload: dict[str, Any]) -> float | None:
    value = _energy_kcal(payload.get("uncertainty"))
    if value is None or value < 0:
        return None
    protocol = payload.get("protocol_result")
    recorded = protocol.get("data") if isinstance(protocol, dict) else None
    if isinstance(recorded, dict):
        for leg in ("complex", "solvent"):
            repeats = recorded.get(leg)
            if (
                isinstance(repeats, dict)
                and sum(bool(records) for records in repeats.values()) < 2
            ):
                return None
    return value


def edge_preview(payload: Any) -> dict[str, Any]:
    """Normalize only explicitly recorded overall SepTop estimates and repeat spread."""
    if not isinstance(payload, dict):
        return {}
    estimate = _energy_kcal(payload.get("estimate"))
    if estimate is None:
        return {}
    return {
        "label": f"{estimate:.3g} kcal/mol",
        "status": "Complete",
        "uncertainty": _repeat_spread_kcal(payload),
    }


def publish_edge_preview(directory: Path) -> None:
    try:
        (directory / EDGE_PREVIEW).unlink(missing_ok=True)
        raw = json.loads((directory / "openfe_results.json").read_text())
        atomic_write_json(directory / EDGE_PREVIEW, edge_preview(raw))
    except (OSError, ValueError):
        logger.warning(
            "Could not publish the SepTop edge preview in %s", directory.name
        )
