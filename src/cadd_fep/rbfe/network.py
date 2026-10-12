"""RBFE ligand-network models, persistence, and planning helpers."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any
import xml.etree.ElementTree as ET

from pydantic import BaseModel, ConfigDict, Field

from caddforge.core.compression import smart_open


class RbfePlannerSettings(BaseModel):
    """Planner thresholds used to create or extend RBFE ligand networks."""

    compatibility_threshold: float = Field(0.45, ge=0.0, le=1.0)
    project_assignment_threshold: float = Field(0.35, ge=0.0, le=1.0)
    local_cluster_threshold: float = Field(0.55, ge=0.0, le=1.0)
    max_clash_score: float = Field(0.35, ge=0.0)
    diagnostic_cycle_edges_per_component: int = Field(1, ge=0)


class RbfeNetworkNodeModel(BaseModel):
    """Persisted node representation for one ligand in the RBFE network."""

    ligand_id: str
    display_name: str
    canonical_smiles: str
    formal_charge: int
    protein_pdb: str | None = None
    is_project_compound: bool = False
    clash_score: float = 0.0
    source_kind: str
    source_key: str
    molblock: str | None = None
    properties: dict[str, Any] = Field(default_factory=dict)


class RbfeEdgeModel(BaseModel):
    """Persisted edge representation for one planned RBFE transformation."""

    edge_id: str
    source_id: str
    target_id: str
    edge_kind: str
    protein_source_id: str
    protein_pdb: str | None = None
    component_id: str
    scores: dict[str, float | int | str] = Field(default_factory=dict)
    rationale: list[str] = Field(default_factory=list)
    inherited: bool = False


class RbfeNetworkModel(BaseModel):
    """Canonical persisted ligand-network document."""

    model_config = ConfigDict(arbitrary_types_allowed=True)

    version: int = 1
    tool_name: str
    network_mode: str
    planner_settings: RbfePlannerSettings
    nodes: list[RbfeNetworkNodeModel]
    edges: list[RbfeEdgeModel]
    metadata: dict[str, Any] = Field(default_factory=dict)

    def to_graphml(self) -> str:
        """Export a small GraphML view for later inspection."""
        graphml = ET.Element(
            "graphml",
            xmlns="http://graphml.graphdrawing.org/xmlns",
        )
        graph = ET.SubElement(graphml, "graph", edgedefault="undirected")
        for node in self.nodes:
            node_el = ET.SubElement(graph, "node", id=node.ligand_id)
            ET.SubElement(node_el, "data", key="label").text = node.display_name
            ET.SubElement(node_el, "data", key="charge").text = str(node.formal_charge)
            ET.SubElement(node_el, "data", key="project").text = str(node.is_project_compound).lower()
        for edge in self.edges:
            edge_el = ET.SubElement(
                graph,
                "edge",
                id=edge.edge_id,
                source=edge.source_id,
                target=edge.target_id,
            )
            ET.SubElement(edge_el, "data", key="kind").text = edge.edge_kind
            if "similarity" in edge.scores:
                ET.SubElement(edge_el, "data", key="similarity").text = str(edge.scores["similarity"])
        return ET.tostring(graphml, encoding="unicode")


@dataclass(slots=True)
class LigandRecord:
    """In-memory planning representation for one ligand pose."""

    ligand_id: str
    display_name: str
    mol: Any
    canonical_smiles: str
    formal_charge: int
    protein_pdb: Path | None
    is_project_compound: bool
    clash_score: float
    source_kind: str
    source_key: str
    properties: dict[str, Any]
    molblock: str | None = None

    def to_node_model(self) -> RbfeNetworkNodeModel:
        """Convert the in-memory record to a persisted network node."""
        return RbfeNetworkNodeModel(
            ligand_id=self.ligand_id,
            display_name=self.display_name,
            canonical_smiles=self.canonical_smiles,
            formal_charge=self.formal_charge,
            protein_pdb=str(self.protein_pdb) if self.protein_pdb else None,
            is_project_compound=self.is_project_compound,
            clash_score=self.clash_score,
            source_kind=self.source_kind,
            source_key=self.source_key,
            molblock=self.molblock,
            properties=self.properties,
        )


@dataclass(frozen=True, slots=True)
class PairMetrics:
    """Scored relationship between two ligands for network planning."""

    fingerprint_similarity: float
    shape_similarity: float
    similarity: float
    compatible: bool


@dataclass(frozen=True, slots=True)
class RepresentativeComponent:
    """One charge-homogeneous ligand subset that shares a representative protein."""

    component_id: str
    representative_protein: Path | None
    records: list[LigandRecord]


class RbfeNetworkPlanner:
    """Create and extend radial RBFE ligand networks."""

    def __init__(self, settings: RbfePlannerSettings | None = None) -> None:
        self.settings = settings or RbfePlannerSettings()
        self._protein_positions_cache: dict[str, list[tuple[float, float, float]]] = {}
        self._clash_cache: dict[tuple[str, str | None], float] = {}

    def build_network(
        self,
        *,
        tool_name: str,
        records: list[LigandRecord],
        existing_network: RbfeNetworkModel | None = None,
        network_mode: str = "create",
    ) -> RbfeNetworkModel:
        """Create a new network or extend an existing one."""
        if not records and existing_network is None:
            raise ValueError("No ligands were provided to the network planner.")

        existing_nodes = {node.ligand_id: node for node in (existing_network.nodes if existing_network else [])}
        if existing_nodes:
            seen_ids = set(existing_nodes)
        else:
            seen_ids = set()

        unique_records: list[LigandRecord] = []
        for record in records:
            if record.ligand_id in seen_ids:
                continue
            seen_ids.add(record.ligand_id)
            unique_records.append(record)

        all_records = self._records_for_extension(existing_network) + unique_records
        pair_metrics = self._compute_pair_metrics(all_records)

        base_edges = list(existing_network.edges) if existing_network else []
        planned_edges = self._plan_edges(
            all_records=all_records,
            new_records=unique_records,
            pair_metrics=pair_metrics,
            existing_edges=base_edges,
        )

        nodes = [record.to_node_model() for record in all_records]
        metadata = dict(existing_network.metadata) if existing_network else {}
        metadata["node_count"] = len(nodes)
        metadata["edge_count"] = len(planned_edges)
        metadata["project_compounds"] = sorted(
            record.ligand_id for record in all_records if record.is_project_compound
        )
        component_metadata: dict[str, dict[str, Any]] = {}
        for edge in planned_edges:
            entry = component_metadata.setdefault(
                edge.component_id,
                {
                    "component_id": edge.component_id,
                    "representative_protein_pdb": edge.protein_pdb,
                    "ligand_ids": set(),
                },
            )
            entry["ligand_ids"].update((edge.source_id, edge.target_id))
        metadata["components"] = [
            {
                "component_id": item["component_id"],
                "representative_protein_pdb": item["representative_protein_pdb"],
                "ligand_ids": sorted(item["ligand_ids"]),
            }
            for _, item in sorted(component_metadata.items())
        ]
        return RbfeNetworkModel(
            tool_name=tool_name,
            network_mode=network_mode,
            planner_settings=self.settings,
            nodes=nodes,
            edges=planned_edges,
            metadata=metadata,
        )

    def _records_for_extension(self, existing_network: RbfeNetworkModel | None) -> list[LigandRecord]:
        if existing_network is None:
            return []
        from rdkit import Chem

        records: list[LigandRecord] = []
        for node in existing_network.nodes:
            mol = Chem.MolFromMolBlock(node.molblock, removeHs=False) if node.molblock else None
            records.append(
                LigandRecord(
                    ligand_id=node.ligand_id,
                    display_name=node.display_name,
                    mol=mol,
                    canonical_smiles=node.canonical_smiles,
                    formal_charge=node.formal_charge,
                    protein_pdb=Path(node.protein_pdb) if node.protein_pdb else None,
                    is_project_compound=node.is_project_compound,
                    clash_score=node.clash_score,
                    source_kind=node.source_kind,
                    source_key=node.source_key,
                    properties=dict(node.properties),
                    molblock=node.molblock,
                )
            )
        return records

    def _compute_pair_metrics(
        self,
        records: list[LigandRecord],
    ) -> dict[frozenset[str], PairMetrics]:
        metrics: dict[frozenset[str], PairMetrics] = {}
        for idx, record_a in enumerate(records):
            for record_b in records[idx + 1 :]:
                metrics[frozenset((record_a.ligand_id, record_b.ligand_id))] = self._pair_metrics(
                    record_a,
                    record_b,
                )
        return metrics

    def _pair_metrics(self, record_a: LigandRecord, record_b: LigandRecord) -> PairMetrics:
        from rdkit import DataStructs
        from rdkit.Chem import AllChem, rdShapeHelpers

        fingerprint_similarity = 0.0
        shape_similarity = 0.0

        if record_a.mol is not None and record_b.mol is not None:
            fp_a = AllChem.GetMorganFingerprintAsBitVect(record_a.mol, 2, nBits=2048)
            fp_b = AllChem.GetMorganFingerprintAsBitVect(record_b.mol, 2, nBits=2048)
            fingerprint_similarity = float(DataStructs.TanimotoSimilarity(fp_a, fp_b))

            try:
                shape_similarity = 1.0 - float(rdShapeHelpers.ShapeTanimotoDist(record_a.mol, record_b.mol))
            except Exception:
                shape_similarity = 0.0

        similarity = (0.45 * fingerprint_similarity) + (0.55 * shape_similarity)
        compatible = (
            record_a.formal_charge == record_b.formal_charge
            and similarity >= self.settings.compatibility_threshold
        )
        return PairMetrics(
            fingerprint_similarity=fingerprint_similarity,
            shape_similarity=shape_similarity,
            similarity=similarity,
            compatible=compatible,
        )

    def _plan_edges(
        self,
        *,
        all_records: list[LigandRecord],
        new_records: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
        existing_edges: list[RbfeEdgeModel],
    ) -> list[RbfeEdgeModel]:
        existing_keys = {
            frozenset((edge.source_id, edge.target_id))
            for edge in existing_edges
        }
        edges = list(existing_edges)

        charge_buckets: dict[int, list[LigandRecord]] = defaultdict(list)
        for record in all_records:
            charge_buckets[record.formal_charge].append(record)

        for charge, bucket_records in charge_buckets.items():
            components = self._representative_components(charge, bucket_records, pair_metrics)
            for representative_component in components:
                component = representative_component.records
                component_id = representative_component.component_id
                component_set = {record.ligand_id for record in component}
                component_edges = {
                    key for key in existing_keys if key.issubset(component_set)
                }
                if component_edges and not any(record.ligand_id in {r.ligand_id for r in new_records} for record in component):
                    continue
                edges.extend(
                    self._plan_component_edges(
                        component=component,
                        component_id=component_id,
                        representative_protein=representative_component.representative_protein,
                        pair_metrics=pair_metrics,
                        existing_edge_keys=existing_keys,
                    )
                )
                existing_keys.update(
                    frozenset((edge.source_id, edge.target_id))
                    for edge in edges
                )

        # Drop duplicate edge definitions while preserving inherited edges.
        deduped: dict[frozenset[str], RbfeEdgeModel] = {}
        for edge in edges:
            key = frozenset((edge.source_id, edge.target_id))
            if key not in deduped:
                deduped[key] = edge
                continue
            if deduped[key].inherited and not edge.inherited:
                continue
            if edge.inherited and not deduped[key].inherited:
                deduped[key] = edge
        return list(deduped.values())

    def _representative_components(
        self,
        charge: int,
        records: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
    ) -> list[RepresentativeComponent]:
        initial_components = self._connected_components(records, pair_metrics)
        representative_components: list[RepresentativeComponent] = []
        component_index = 1
        for initial_component in initial_components:
            for representative_protein, component in self._split_by_representative_protein(
                initial_component,
                pair_metrics,
            ):
                representative_components.append(
                    RepresentativeComponent(
                        component_id=f"charge_{charge}_component_{component_index}",
                        representative_protein=representative_protein,
                        records=component,
                    )
                )
                component_index += 1
        return representative_components

    def _split_by_representative_protein(
        self,
        records: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
    ) -> list[tuple[Path | None, list[LigandRecord]]]:
        remaining = list(records)
        partitions: list[tuple[Path | None, list[LigandRecord]]] = []

        while remaining:
            best_component: list[LigandRecord] | None = None
            best_protein: Path | None = None
            best_score: tuple[int, int, float] | None = None

            for representative_protein in self._candidate_representative_proteins(remaining):
                compatible_records = [
                    record
                    for record in remaining
                    if self._clash_score_against_protein(record, representative_protein)
                    <= self.settings.max_clash_score
                ]
                if not compatible_records:
                    continue
                for component in self._connected_components(compatible_records, pair_metrics):
                    if not component:
                        continue
                    projects = sum(1 for record in component if record.is_project_compound)
                    total_similarity = self._component_similarity_sum(component, pair_metrics)
                    score = (len(component), projects, total_similarity)
                    if best_score is None or score > best_score:
                        best_component = component
                        best_protein = representative_protein
                        best_score = score

            if best_component is None:
                seed = remaining[0]
                best_component = [seed]
                best_protein = seed.protein_pdb

            partitions.append((best_protein, best_component))
            assigned_ids = {record.ligand_id for record in best_component}
            remaining = [record for record in remaining if record.ligand_id not in assigned_ids]

        return partitions

    @staticmethod
    def _component_similarity_sum(
        component: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
    ) -> float:
        total = 0.0
        for idx, source in enumerate(component):
            for target in component[idx + 1 :]:
                metrics = pair_metrics.get(frozenset((source.ligand_id, target.ligand_id)))
                if metrics is not None:
                    total += metrics.similarity
        return total

    @staticmethod
    def _candidate_representative_proteins(records: list[LigandRecord]) -> list[Path | None]:
        seen: set[str] = set()
        candidates: list[Path | None] = []
        for record in records:
            protein = record.protein_pdb.resolve() if record.protein_pdb else None
            key = str(protein) if protein is not None else "__none__"
            if key in seen:
                continue
            seen.add(key)
            candidates.append(protein)
        if not candidates:
            candidates.append(None)
        return candidates

    def _connected_components(
        self,
        records: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
    ) -> list[list[LigandRecord]]:
        graph: dict[str, set[str]] = {record.ligand_id: set() for record in records}
        for idx, record_a in enumerate(records):
            for record_b in records[idx + 1 :]:
                metrics = pair_metrics.get(frozenset((record_a.ligand_id, record_b.ligand_id)))
                if metrics is None or not metrics.compatible:
                    continue
                graph[record_a.ligand_id].add(record_b.ligand_id)
                graph[record_b.ligand_id].add(record_a.ligand_id)

        components: list[list[LigandRecord]] = []
        visited: set[str] = set()
        records_by_id = {record.ligand_id: record for record in records}
        for record in records:
            if record.ligand_id in visited:
                continue
            stack = [record.ligand_id]
            component_ids: list[str] = []
            while stack:
                current = stack.pop()
                if current in visited:
                    continue
                visited.add(current)
                component_ids.append(current)
                stack.extend(neighbor for neighbor in graph[current] if neighbor not in visited)
            components.append([records_by_id[item] for item in component_ids])
        return components

    def _plan_component_edges(
        self,
        *,
        component: list[LigandRecord],
        component_id: str,
        representative_protein: Path | None,
        pair_metrics: dict[frozenset[str], PairMetrics],
        existing_edge_keys: set[frozenset[str]],
    ) -> list[RbfeEdgeModel]:
        project_records = [record for record in component if record.is_project_compound]
        if len(project_records) > 2:
            project_records = self._best_centers(
                component,
                project_records,
                pair_metrics,
                representative_protein=representative_protein,
                count=2,
            )

        component_edges: list[RbfeEdgeModel] = []

        if not project_records:
            hub = self._best_centers(
                component,
                component,
                pair_metrics,
                representative_protein=representative_protein,
                count=1,
            )[0]
            project_records = [hub]
            others = [record for record in component if record.ligand_id != hub.ligand_id]
            for record in others:
                component_edges.append(
                    self._build_edge(
                        source=hub,
                        target=record,
                        component_id=component_id,
                        representative_protein=representative_protein,
                        pair_metrics=pair_metrics,
                        edge_kind="auto_hub",
                    )
                )
            component_edges.extend(
                self._diagnostic_edges(
                    component=component,
                    hubs=project_records,
                    component_id=component_id,
                    representative_protein=representative_protein,
                    pair_metrics=pair_metrics,
                    existing_edge_keys=existing_edge_keys | {frozenset((edge.source_id, edge.target_id)) for edge in component_edges},
                )
            )
            return component_edges

        assigned_to_project: dict[str, str] = {}
        remaining: list[LigandRecord] = []
        for record in component:
            if record.ligand_id in {hub.ligand_id for hub in project_records}:
                continue
            best_hub, best_score = self._nearest_center(record, project_records, pair_metrics)
            if best_hub is not None and best_score >= self.settings.project_assignment_threshold:
                assigned_to_project[record.ligand_id] = best_hub.ligand_id
                component_edges.append(
                    self._build_edge(
                        source=best_hub,
                        target=record,
                        component_id=component_id,
                        representative_protein=representative_protein,
                        pair_metrics=pair_metrics,
                        edge_kind="project_radial",
                    )
                )
            else:
                remaining.append(record)

        for cluster in self._local_clusters(remaining, pair_metrics):
            if not cluster:
                continue
            hub = self._best_centers(
                cluster,
                cluster,
                pair_metrics,
                representative_protein=representative_protein,
                count=1,
            )[0]
            best_hubs = self._best_centers(
                project_records,
                project_records,
                pair_metrics,
                representative_protein=representative_protein,
                count=min(2, len(project_records)),
            )
            for project_hub in best_hubs:
                component_edges.append(
                    self._build_edge(
                        source=project_hub,
                        target=hub,
                        component_id=component_id,
                        representative_protein=representative_protein,
                        pair_metrics=pair_metrics,
                        edge_kind="local_bridge",
                    )
                )
            for record in cluster:
                if record.ligand_id == hub.ligand_id:
                    continue
                component_edges.append(
                    self._build_edge(
                        source=hub,
                        target=record,
                        component_id=component_id,
                        representative_protein=representative_protein,
                        pair_metrics=pair_metrics,
                        edge_kind="local_cluster",
                    )
                )

        # Maximize connectivity inside the component by attaching any still-uncovered ligands.
        covered = {
            ligand_id
            for edge in component_edges
            for ligand_id in (edge.source_id, edge.target_id)
        }
        covered.update(hub.ligand_id for hub in project_records)
        uncovered = [record for record in component if record.ligand_id not in covered]
        for record in uncovered:
            candidates = [records for records in component if records.ligand_id in covered]
            nearest, _ = self._nearest_center(record, candidates, pair_metrics)
            if nearest is None:
                continue
            component_edges.append(
                self._build_edge(
                    source=nearest,
                    target=record,
                    component_id=component_id,
                    representative_protein=representative_protein,
                    pair_metrics=pair_metrics,
                    edge_kind="connectivity",
                )
            )

        component_edges.extend(
            self._diagnostic_edges(
                component=component,
                hubs=project_records,
                component_id=component_id,
                representative_protein=representative_protein,
                pair_metrics=pair_metrics,
                existing_edge_keys=existing_edge_keys | {frozenset((edge.source_id, edge.target_id)) for edge in component_edges},
            )
        )
        return component_edges

    def _local_clusters(
        self,
        records: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
    ) -> list[list[LigandRecord]]:
        if not records:
            return []
        graph: dict[str, set[str]] = {record.ligand_id: set() for record in records}
        for idx, record_a in enumerate(records):
            for record_b in records[idx + 1 :]:
                metrics = pair_metrics.get(frozenset((record_a.ligand_id, record_b.ligand_id)))
                if metrics is None or metrics.similarity < self.settings.local_cluster_threshold:
                    continue
                graph[record_a.ligand_id].add(record_b.ligand_id)
                graph[record_b.ligand_id].add(record_a.ligand_id)
        records_by_id = {record.ligand_id: record for record in records}
        clusters: list[list[LigandRecord]] = []
        visited: set[str] = set()
        for record in records:
            if record.ligand_id in visited:
                continue
            stack = [record.ligand_id]
            cluster: list[str] = []
            while stack:
                current = stack.pop()
                if current in visited:
                    continue
                visited.add(current)
                cluster.append(current)
                stack.extend(neighbor for neighbor in graph[current] if neighbor not in visited)
            clusters.append([records_by_id[item] for item in cluster])
        return clusters

    def _best_centers(
        self,
        component: list[LigandRecord],
        candidates: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
        representative_protein: Path | None,
        *,
        count: int,
    ) -> list[LigandRecord]:
        scored: list[tuple[float, LigandRecord]] = []
        for candidate in candidates:
            score = 0.0
            for record in component:
                if record.ligand_id == candidate.ligand_id:
                    continue
                metrics = pair_metrics.get(frozenset((candidate.ligand_id, record.ligand_id)))
                if metrics is not None:
                    score += metrics.similarity
            score -= self._clash_score_against_protein(candidate, representative_protein)
            scored.append((score, candidate))
        scored.sort(key=lambda item: item[0], reverse=True)
        return [candidate for _, candidate in scored[:count]]

    def _nearest_center(
        self,
        record: LigandRecord,
        centers: list[LigandRecord],
        pair_metrics: dict[frozenset[str], PairMetrics],
    ) -> tuple[LigandRecord | None, float]:
        best_center: LigandRecord | None = None
        best_score = -1.0
        for center in centers:
            if center.ligand_id == record.ligand_id:
                continue
            metrics = pair_metrics.get(frozenset((record.ligand_id, center.ligand_id)))
            if metrics is None:
                continue
            if metrics.similarity > best_score:
                best_score = metrics.similarity
                best_center = center
        return best_center, best_score

    def _build_edge(
        self,
        *,
        source: LigandRecord,
        target: LigandRecord,
        component_id: str,
        representative_protein: Path | None,
        pair_metrics: dict[frozenset[str], PairMetrics],
        edge_kind: str,
    ) -> RbfeEdgeModel:
        metrics = pair_metrics.get(frozenset((source.ligand_id, target.ligand_id)))
        similarity = metrics.similarity if metrics is not None else 0.0
        source_clash = self._clash_score_against_protein(source, representative_protein)
        target_clash = self._clash_score_against_protein(target, representative_protein)
        scores = {
            "similarity": round(similarity, 4),
            "source_clash_score": round(source_clash, 4),
            "target_clash_score": round(target_clash, 4),
            "shared_protein_clash_score": round(max(source_clash, target_clash), 4),
        }
        if metrics is not None:
            scores["fingerprint_similarity"] = round(metrics.fingerprint_similarity, 4)
            scores["shape_similarity"] = round(metrics.shape_similarity, 4)
        if representative_protein is not None:
            scores["representative_protein_pdb"] = str(representative_protein)
        return RbfeEdgeModel(
            edge_id=f"{source.ligand_id}__{target.ligand_id}",
            source_id=source.ligand_id,
            target_id=target.ligand_id,
            edge_kind=edge_kind,
            protein_source_id=source.ligand_id,
            protein_pdb=str(representative_protein) if representative_protein else None,
            component_id=component_id,
            scores=scores,
            rationale=[
                f"{edge_kind} edge",
                f"similarity={scores['similarity']}",
                f"shared_protein_clash_score={scores['shared_protein_clash_score']}",
            ],
        )

    def _diagnostic_edges(
        self,
        *,
        component: list[LigandRecord],
        hubs: list[LigandRecord],
        component_id: str,
        representative_protein: Path | None,
        pair_metrics: dict[frozenset[str], PairMetrics],
        existing_edge_keys: set[frozenset[str]],
    ) -> list[RbfeEdgeModel]:
        if self.settings.diagnostic_cycle_edges_per_component <= 0:
            return []
        if len(component) < 3:
            return []
        hub_ids = {hub.ligand_id for hub in hubs}
        candidates: list[tuple[float, LigandRecord, LigandRecord]] = []
        for idx, source in enumerate(component):
            for target in component[idx + 1 :]:
                key = frozenset((source.ligand_id, target.ligand_id))
                if key in existing_edge_keys:
                    continue
                if source.ligand_id in hub_ids and target.ligand_id in hub_ids:
                    continue
                metrics = pair_metrics.get(key)
                if metrics is None or not metrics.compatible:
                    continue
                candidates.append((metrics.similarity, source, target))
        candidates.sort(key=lambda item: item[0], reverse=True)
        edges: list[RbfeEdgeModel] = []
        for _, source, target in candidates[: self.settings.diagnostic_cycle_edges_per_component]:
            edges.append(
                self._build_edge(
                    source=source,
                    target=target,
                    component_id=component_id,
                    representative_protein=representative_protein,
                    pair_metrics=pair_metrics,
                    edge_kind="diagnostic",
                )
            )
        return edges

    def _clash_score_against_protein(
        self,
        record: LigandRecord,
        protein_pdb: Path | None,
    ) -> float:
        protein_key = str(protein_pdb.resolve()) if protein_pdb else None
        cache_key = (record.ligand_id, protein_key)
        cached = self._clash_cache.get(cache_key)
        if cached is not None:
            return cached

        if protein_pdb is None or record.mol is None:
            self._clash_cache[cache_key] = 0.0
            return 0.0

        ligand_positions: list[tuple[float, float, float]] = []
        conformer = record.mol.GetConformer()
        for atom in record.mol.GetAtoms():
            if atom.GetAtomicNum() == 1:
                continue
            pos = conformer.GetAtomPosition(atom.GetIdx())
            ligand_positions.append((float(pos.x), float(pos.y), float(pos.z)))
        protein_positions = self._load_protein_positions(protein_pdb)
        if not ligand_positions or not protein_positions:
            self._clash_cache[cache_key] = 0.0
            return 0.0

        clashes = 0
        for x1, y1, z1 in ligand_positions:
            for x2, y2, z2 in protein_positions:
                dx = x1 - x2
                dy = y1 - y2
                dz = z1 - z2
                if (dx * dx) + (dy * dy) + (dz * dz) < 2.56:
                    clashes += 1
                    break
        score = clashes / len(ligand_positions)
        self._clash_cache[cache_key] = score
        return score

    def _load_protein_positions(self, path: Path) -> list[tuple[float, float, float]]:
        key = str(path.resolve())
        cached = self._protein_positions_cache.get(key)
        if cached is not None:
            return cached
        positions: list[tuple[float, float, float]] = []
        for line in path.read_text(encoding="utf-8").splitlines():
            if not line.startswith(("ATOM", "HETATM")):
                continue
            element = line[76:78].strip().upper() if len(line) >= 78 else ""
            if element == "H":
                continue
            try:
                positions.append(
                    (
                        float(line[30:38]),
                        float(line[38:46]),
                        float(line[46:54]),
                    )
                )
            except ValueError:
                continue
        self._protein_positions_cache[key] = positions
        return positions


def save_network(
    network: RbfeNetworkModel,
    *,
    json_path: Path,
    graphml_path: Path | None = None,
) -> None:
    """Persist the canonical JSON network document and optional GraphML view."""
    json_path.parent.mkdir(parents=True, exist_ok=True)
    json_path.write_text(json.dumps(network.model_dump(), indent=2), encoding="utf-8")
    if graphml_path is not None:
        graphml_path.parent.mkdir(parents=True, exist_ok=True)
        graphml_path.write_text(network.to_graphml(), encoding="utf-8")


def load_network(path: Path) -> RbfeNetworkModel:
    """Load a persisted RBFE network from JSON."""
    with smart_open(path, "r", encoding="utf-8") as handle:
        return RbfeNetworkModel.model_validate_json(handle.read())
