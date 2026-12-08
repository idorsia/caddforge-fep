"""Reviewed hybrid RBFE network, chemistry validation and portable storage."""

from __future__ import annotations

import hashlib
import json
import math
from pathlib import Path
from typing import Literal

from caddforge.core.compression import smart_open
from pydantic import BaseModel, Field, FiniteFloat, model_validator

from cadd_fep.network_bundle import (
    HYBRID,
    MAX_NETWORK_BYTES,
    NETWORK,
    open_bundle,
    write_bundle,
)

from .affinity import Affinity, ValidationSettings

RECEPTOR = "proteins/receptor.pdb"
MAX_LIGANDS = 500
MAX_EDGES = 2000


def digest(value: str | bytes) -> str:
    return hashlib.sha256(
        value.encode() if isinstance(value, str) else value
    ).hexdigest()


def fingerprint(value: object) -> str:
    return digest(
        json.dumps(value, sort_keys=True, separators=(",", ":"), allow_nan=False)
    )


class Ligand(BaseModel):
    ligand_id: str = Field(pattern=r"^lig-[0-9a-f]{24}$")
    display_name: str
    canonical_smiles: str
    formal_charge: int
    molblock: str
    source_key: str
    source_record_index: int = Field(ge=1)
    source_kind: Literal["sdf", "graphml", "septop", "generated"] = "sdf"
    partial_charges: list[float] | None = None
    affinity: Affinity | None = None
    layout_x: FiniteFloat | None = None
    layout_y: FiniteFloat | None = None

    def molecule(self):
        from rdkit import Chem

        mol = Chem.MolFromMolBlock(self.molblock, removeHs=False)
        if mol is None or not mol.GetNumConformers() or not mol.GetConformer().Is3D():
            raise ValueError(f"{self.display_name} requires a valid 3D pose")
        if not all(
            math.isfinite(x)
            for point in mol.GetConformer().GetPositions()
            for x in point
        ):
            raise ValueError(f"{self.display_name} contains non-finite coordinates")
        if len(Chem.GetMolFrags(mol)) != 1 or any(
            a.GetNumImplicitHs() for a in mol.GetAtoms()
        ):
            raise ValueError(
                f"{self.display_name} must be one molecule with explicit hydrogens"
            )
        if any(
            tag == "?"
            for _, tag in Chem.FindMolChiralCenters(mol, includeUnassigned=True)
        ):
            raise ValueError(f"{self.display_name} has undefined atom stereochemistry")
        if (
            Chem.GetFormalCharge(mol) != self.formal_charge
            or Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
            != self.canonical_smiles
            or self.ligand_id != ligand_id(self.molblock)
        ):
            raise ValueError(
                f"Chemistry or pose identity changed for {self.display_name}"
            )
        if self.partial_charges is not None:
            if (
                len(self.partial_charges) != mol.GetNumAtoms()
                or not all(math.isfinite(x) for x in self.partial_charges)
                or abs(sum(self.partial_charges) - self.formal_charge) > 1e-3
            ):
                raise ValueError(f"Invalid partial charges for {self.display_name}")
            mol.SetProp(
                "atom.dprop.PartialCharge", " ".join(map(str, self.partial_charges))
            )
            for atom, charge in zip(mol.GetAtoms(), self.partial_charges):
                atom.SetDoubleProp("PartialCharge", charge)
        return mol


def ligand_id(block: str) -> str:
    # Ignore the presentation header and preserve the exact indexed atom records.
    return "lig-" + digest("\n".join(block.splitlines()[3:]))[:24]


def ligand_from_mol(
    mol, name: str, source: str, index: int, kind: str = "sdf"
) -> Ligand:
    from rdkit import Chem

    if mol is None:
        raise ValueError(f"Invalid molecule in {source}, record {index}")
    block = Chem.MolToMolBlock(mol, forceV3000=True)
    atoms = list(mol.GetAtoms())
    charges = None
    if any(a.HasProp("PartialCharge") for a in atoms):
        if not all(a.HasProp("PartialCharge") for a in atoms):
            raise ValueError(f"Incomplete partial charges in {source}, record {index}")
        charges = [float(a.GetProp("PartialCharge")) for a in atoms]
    elif mol.HasProp("atom.dprop.PartialCharge"):
        charges = [float(x) for x in mol.GetProp("atom.dprop.PartialCharge").split()]
    node = Ligand(
        ligand_id=ligand_id(block),
        display_name=name,
        canonical_smiles=Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True),
        formal_charge=Chem.GetFormalCharge(mol),
        molblock=block,
        source_kind=kind,
        source_key=source,
        source_record_index=index,
        partial_charges=charges,
    )
    node.molecule()
    return node


def read_ligands(paths: list[Path]) -> list[Ligand]:
    from rdkit import Chem

    nodes = []
    for path in paths:
        with smart_open(path, "rb") as handle:
            for index, mol in enumerate(
                Chem.ForwardSDMolSupplier(handle, removeHs=False), 1
            ):
                if len(nodes) >= MAX_LIGANDS:
                    raise ValueError(f"A network supports up to {MAX_LIGANDS} ligands")
                name = (
                    mol.GetProp("_Name").strip()
                    if mol is not None and mol.HasProp("_Name")
                    else ""
                )
                nodes.append(
                    ligand_from_mol(
                        mol, name or f"{path.stem} {index}", path.name, index
                    )
                )
    return nodes


class Edge(BaseModel):
    edge_id: str = Field(pattern=r"^edge-[0-9a-f]{24}$")
    source_id: str
    target_id: str
    atom_map: dict[int, int]
    score: float = Field(ge=0, le=1)
    weak_accepted: bool = False

    @property
    def pair(self) -> frozenset[str]:
        return frozenset((self.source_id, self.target_id))


def edge_id(source: str, target: str, mapping: dict[int, int]) -> str:
    return "edge-" + fingerprint([source, target, sorted(mapping.items())])[:24]


class EdgeResult(BaseModel):
    edge_id: str
    context_key: str
    source_job_id: str
    status: Literal["Complete", "Incomplete"]
    ddg: FiniteFloat | None = None
    spread: FiniteFloat | None = Field(None, ge=0)


class Network(BaseModel):
    version: Literal[1, 2] = 1
    protocol: Literal["openfe-relative-hybrid-topology"] = (
        "openfe-relative-hybrid-topology"
    )
    receptor_pdb: str
    receptor_filename: str | None = Field(None, max_length=255)
    cofactors: list[Ligand] = Field(default_factory=list, max_length=12)
    nodes: list[Ligand] = Field(default_factory=list, max_length=MAX_LIGANDS)
    edges: list[Edge] = Field(default_factory=list, max_length=MAX_EDGES)
    allow_charge_change: bool = False
    minimum_score: float = Field(0.4, ge=0, le=1)
    selected_edge_ids: list[str] | None = None
    reference_id: str | None = None
    reference_dg: FiniteFloat | None = None
    validation: ValidationSettings | None = None
    topology: str | None = None
    edge_results: list[EdgeResult] = Field(
        default_factory=list, max_length=2 * MAX_EDGES
    )

    def edge_context(self, edge: Edge) -> str:
        return self.edge_contexts([edge])[edge.edge_id]

    def edge_contexts(self, edges: list[Edge]) -> dict[str, str]:
        nodes = {node.ligand_id: node for node in self.nodes}
        receptor = self.receptor_key
        return {
            edge.edge_id: fingerprint(
                [
                    receptor,
                    edge.edge_id,
                    nodes[edge.source_id].partial_charges,
                    nodes[edge.target_id].partial_charges,
                ]
            )
            for edge in edges
        }

    def matching_results(self) -> dict[str, EdgeResult]:
        if not self.edge_results:
            return {}
        contexts = self.edge_contexts(self.edges)
        return {
            record.edge_id: record
            for record in self.edge_results
            if contexts.get(record.edge_id) == record.context_key
        }

    @property
    def receptor_key(self) -> str:
        return fingerprint(
            [
                digest(self.receptor_pdb),
                sorted(
                    (node.ligand_id, node.partial_charges) for node in self.cofactors
                ),
            ]
        )

    @property
    def selected_edges(self) -> list[Edge]:
        if self.selected_edge_ids is None:
            return self.edges
        return [
            edge for edge in self.edges if edge.edge_id in set(self.selected_edge_ids)
        ]

    @property
    def selected_ligands(self) -> list[Ligand]:
        identifiers = {
            key
            for edge in self.selected_edges
            for key in (edge.source_id, edge.target_id)
        }
        return [node for node in self.nodes if node.ligand_id in identifiers]

    @model_validator(mode="after")
    def validate_graph(self) -> Network:
        nodes = {node.ligand_id for node in self.nodes}
        pairs = {edge.pair for edge in self.edges}
        if (
            not self.receptor_pdb
            or len(nodes) != len(self.nodes)
            or len(pairs) != len(self.edges)
        ):
            raise ValueError(
                "Use one receptor, unique ligand identities and one mapping per pair"
            )
        if len({node.ligand_id for node in self.cofactors}) != len(self.cofactors):
            raise ValueError("Cofactor identities must be unique")
        for edge in self.edges:
            if len(edge.pair) != 2 or not edge.pair <= nodes:
                raise ValueError(
                    "Each edge must connect distinct ligands in the network"
                )
            if edge.edge_id != edge_id(edge.source_id, edge.target_id, edge.atom_map):
                raise ValueError("Edge mapping identity has changed")
        if self.selected_edge_ids is not None and (
            len(set(self.selected_edge_ids)) != len(self.selected_edge_ids)
            or not set(self.selected_edge_ids) <= {edge.edge_id for edge in self.edges}
        ):
            raise ValueError("Invalid selected edge identities")
        if self.reference_id is not None and self.reference_id not in nodes:
            raise ValueError("Reference compound must belong to the network")
        if self.reference_dg is not None and self.reference_id is None:
            raise ValueError("Select a reference compound before supplying its ΔG")
        return self


def save_bundle(network: Network, path: Path) -> None:
    results = list(network.matching_results().values())
    version = (
        2
        if (results or network.reference_id or network.validation or network.topology)
        else network.version
    )
    payload = network.model_copy(
        update={"version": version, "edge_results": results}
    ).model_dump(mode="json")
    receptor = payload.pop("receptor_pdb").encode()
    payload["receptor_path"] = RECEPTOR
    data = json.dumps(payload, allow_nan=False).encode()
    if max(len(data), len(receptor)) > MAX_NETWORK_BYTES:
        raise ValueError("Network exceeds the bundle size limit")
    write_bundle(path, HYBRID, {NETWORK: data, RECEPTOR: receptor})


def load_bundle(path: Path) -> Network:
    with open_bundle(path, HYBRID) as archive:
        if archive.hashes is None:
            if archive.members.keys() != {"network.json", "sha256"}:
                if NETWORK in archive.members:
                    raise ValueError(
                        "This bundle is for SepTop RBFE. Select a Hybrid RBFE bundle."
                    )
                raise ValueError("Expected a CADDForge Hybrid RBFE bundle")
            data = archive.read("network.json", MAX_NETWORK_BYTES)
            if digest(data).encode("ascii") != archive.read("sha256", 64):
                raise ValueError("Network checksum verification failed")
            return Network.model_validate_json(data)

        if archive.hashes.keys() != {NETWORK, RECEPTOR}:
            raise ValueError("Invalid Hybrid RBFE bundle contents")
        payload = json.loads(archive.read(NETWORK, MAX_NETWORK_BYTES))
        if (
            not isinstance(payload, dict)
            or payload.pop("receptor_path", None) != RECEPTOR
        ):
            raise ValueError("Invalid Hybrid RBFE bundle receptor reference")
        payload["receptor_pdb"] = archive.read(RECEPTOR, MAX_NETWORK_BYTES).decode()
        return Network.model_validate(payload)
