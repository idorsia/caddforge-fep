"""Hybrid RBFE campaign orchestration using registered core task graphs."""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass
from importlib.metadata import version
from pathlib import Path
from uuid import uuid4

from caddforge.core.artifact_sync import publish_closed_tree
from caddforge.core.compression import smart_open
from caddforge.core.execution import default_run_directory
from caddforge.core.filesystem import atomic_write_json, copy_verified, file_sha256
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import get_job
from caddforge.core.job_resume import ResumeTask, ToolResumeSpec
from caddforge.core.reporting import report_advance, report_stage, reported_workflow
from caddforge.core.result import Result
from caddforge.core.runtime_context import RuntimeContext
from caddforge.core.task_graph import Task, read_task_result, submit_task_graph
from caddforge.core.workflow import Workflow

from . import engine
from .affinity import read_dataset
from .analysis import aggregate, table
from .network import (
    Edge,
    Network,
    edge_id,
    fingerprint,
    load_bundle,
    read_ligands,
    save_bundle,
)
from .planner import (
    Planner,
    combine,
    components,
    import_network,
    validate_mapping,
    validate_review,
)
from .proposals import (
    TOPOLOGIES,
    affinity_bins,
    coverage,
    deduplicate,
    resolve_ligand,
    shortlist,
    topology_proposals,
)
from .reference_selection import REPORT_FIELDS, REPORT_NAME, comparison_rows
from .settings import RbfeConfig, repeat_count

logger = logging.getLogger(__name__)


def _planning_inputs(config, base: Network | None = None) -> tuple[Network, set[str]]:
    if base is None and config.network_bundle:
        base = load_bundle(config.network_bundle)
    if config.cofactor_sdfs and not config.protein_pdb:
        raise ValueError("Supply the prepared receptor when specifying cofactors")
    if config.protein_pdb:
        with smart_open(config.protein_pdb, "rt") as handle:
            receptor = handle.read(16 * 1024 * 1024 + 1)
        if len(receptor) > 16 * 1024 * 1024 or not any(
            line.startswith("ATOM  ") for line in receptor.splitlines()
        ):
            raise ValueError("Supply a prepared PDB containing protein coordinates")
        supplied = Network(
            receptor_pdb=receptor,
            receptor_filename=config.protein_pdb.name,
            cofactors=read_ligands(config.cofactor_sdfs),
        )
        base = combine(base, supplied) if base is not None else supplied
    if base is not None:
        updates = {}
        if config.allow_charge_change is not None:
            updates["allow_charge_change"] = config.allow_charge_change
        if config.minimum_mapping_score is not None:
            updates["minimum_score"] = config.minimum_mapping_score
        base = base.model_copy(update=updates)
    inherited = {node.ligand_id for node in base.nodes} if base else set()
    for path in config.input_networks:
        incoming = import_network(path, base)
        base = incoming if base is None else combine(base, incoming)
    if base is None:
        raise ValueError("Choose a prepared receptor or a hybrid network bundle")
    base = base.model_copy(
        update={
            "allow_charge_change": base.allow_charge_change
            if config.allow_charge_change is None
            else config.allow_charge_change,
            "minimum_score": base.minimum_score
            if config.minimum_mapping_score is None
            else config.minimum_mapping_score,
        }
    )
    if config.ligand_sdfs:
        additional = base.model_copy(
            update={
                "nodes": read_ligands(config.ligand_sdfs),
                "edges": [],
                "selected_edge_ids": None,
            }
        )
        base = combine(base, additional)
    return base, inherited


def plan_network(config, base: Network | None = None) -> Network:
    base, inherited = _planning_inputs(config, base)
    if not base.nodes:
        raise ValueError("Supply ligands")
    reference = (
        resolve_ligand(base.nodes, getattr(config, "reference", None))
        or base.reference_id
    )
    if reference != base.reference_id:
        base.reference_id, base.reference_dg = reference, None
    planner = Planner(base)
    if config.planning_mode == "automatic":
        base = planner.auto(set(planner.nodes) - inherited)
    elif config.planning_mode in TOPOLOGIES:
        options, details = topology_proposals(
            base,
            base.nodes,
            reference=reference,
            hub=resolve_ligand(base.nodes, getattr(config, "star_hub", None)),
            modes=[config.planning_mode],
        )
        if not options:
            raise ValueError(" · ".join(details[0]["warnings"]))
        base = options[config.planning_mode]
    edges = {edge.pair: edge for edge in base.edges}

    def resolve(value: str) -> str:
        if value in planner.nodes:
            return value
        matches = [node.ligand_id for node in base.nodes if node.display_name == value]
        if len(matches) != 1:
            raise ValueError(f"Unknown or ambiguous ligand {value}")
        return matches[0]

    for pair in config.manual_pairs:
        a, b = resolve(pair.source), resolve(pair.target)
        if pair.atom_map is None:
            choices = planner.propose(a, b)
            if not choices:
                raise ValueError(f"No viable mapping for {pair.source} → {pair.target}")
            edge = choices[0].model_copy(update={"weak_accepted": pair.accept_weak})
        else:
            validate_mapping(
                planner.nodes[a],
                planner.nodes[b],
                pair.atom_map,
                base.allow_charge_change,
            )
            edge = Edge(
                edge_id=edge_id(a, b, pair.atom_map),
                source_id=a,
                target_id=b,
                atom_map=pair.atom_map,
                score=0,
                weak_accepted=pair.accept_weak,
            )
            edge.score = planner.score_existing(edge)
        edges[edge.pair] = edge
    result = Network.model_validate(
        {**base.model_dump(), "edges": list(edges.values()), "selected_edge_ids": None}
    )
    wanted = {resolve(name) for name in getattr(config, "selected_ligands", [])}
    if wanted:
        selected = set().union(
            *(set(group) for group in components(result) if wanted.intersection(group))
        )
        result.selected_edge_ids = [
            edge.edge_id for edge in result.edges if edge.source_id in selected
        ]
        if not result.selected_edge_ids:
            raise ValueError(
                "Selected ligands are isolated; add a transformation first"
            )
    return result


def _publish_proposals(config: RbfeConfig, out: Path) -> dict[str, Path]:
    base, _ = _planning_inputs(config)
    settings = config.validation if config.validation_sdf is not None else None
    records = []
    reference_scores: dict[str, float | None] = {}
    if settings:
        report_stage("Read and validate affinity records")
        nodes, records = read_dataset(config.validation_sdf, settings)
        reference = resolve_ligand(nodes, config.reference)
        hub = resolve_ligand(nodes, config.star_hub)
        nodes = deduplicate(nodes, {reference, hub}, records)
        if not {key for key in (reference, hub) if key} <= {n.ligand_id for n in nodes}:
            raise ValueError(
                "Reference and star hub must identify distinct compounds or the same pose"
            )
        bins = affinity_bins(nodes, settings.affinity_bins)
        values = {node.ligand_id: node.affinity.dg for node in nodes if node.affinity}
        candidates = (
            shortlist(nodes, bins, {reference, hub}, settings.ligand_budget)
            if bins
            else []
        )
    else:
        nodes = candidates = base.nodes
        if len(nodes) < 2:
            raise ValueError("Supply at least two prepared ligands")
        reference = resolve_ligand(nodes, config.reference) or base.reference_id
        hub = resolve_ligand(nodes, config.star_hub)
        bins, values = {}, {}
    requested = config.dataset_topology if settings else config.planning_mode
    if settings:
        modes = [requested] if requested in TOPOLOGIES else TOPOLOGIES
    else:
        modes = TOPOLOGIES if config.compare_topologies else [requested]
    if candidates:
        variants, details = topology_proposals(
            base,
            candidates,
            reference=reference,
            hub=hub,
            settings=settings,
            all_bins=bins,
            affinity_values=values,
            modes=modes,
            prioritize_reference_analogue=config.prioritize_reference_analogue,
            reference_scores=reference_scores
            if settings and reference in values
            else None,
        )
    else:
        variants = {}
        details = [
            {
                "topology": mode,
                "label": TOPOLOGIES[mode],
                "warnings": ["No prepared ligands have usable experimental affinities"],
            }
            for mode in modes
        ]
    recommendation = None
    if variants:
        recommendation = max(
            (row for row in details if row["topology"] in variants),
            key=lambda row: (
                bool(row.get("priority_comparison")),
                abs(row.get("priority_comparison", {}).get("experimental_ddg", 0)),
                coverage(
                    [n.ligand_id for n in variants[row["topology"]].nodes],
                    bins,
                    values,
                    settings.ligand_budget / len(set(bins.values())) if bins else 0,
                ),
                row["cycle_coverage"],
                row["weakest_score"],
                -row["transformations"],
            ),
        )["topology"]
    chosen = requested if requested in TOPOLOGIES else recommendation
    out.mkdir(parents=True, exist_ok=True)
    outputs = {"topology_report": out / "topologies.json"}
    reference_summary = None
    if settings and reference in values:
        ref = next(node for node in nodes if node.ligand_id == reference)
        shortlisted_ids = {node.ligand_id for node in candidates}
        apparent = settings.measurement in {"IC50", "pIC50"}
        reference_summary = {
            "ligand": ref.display_name,
            "ligand_id": reference,
            "apparent_affinity": apparent,
            "prioritization_requested": config.prioritize_reference_analogue,
        }
        outputs["reference_comparisons"] = table(
            out / REPORT_NAME,
            list(REPORT_FIELDS),
            [
                item
                for row in details
                for item in comparison_rows(
                    row["topology"],
                    variants.get(row["topology"]),
                    nodes,
                    ref,
                    shortlisted_ids,
                    reference_scores,
                    base.minimum_score,
                    row.get("priority_comparison", {}).get("edge_id"),
                    apparent=apparent,
                )
            ],
        )
    for row in details:
        mode = row["topology"]
        if mode in variants:
            validate_review(variants[mode], execution=True, verify_scores=False)
            path = out / f"network-{mode}.zip"
            save_bundle(variants[mode], path)
            row.update(artifact=path.name, sha256=file_sha256(path))
            if mode == chosen:
                outputs["network_bundle"] = path
            elif mode == recommendation and chosen not in variants:
                outputs["recommended_network_bundle"] = path
    atomic_write_json(
        outputs["topology_report"],
        {
            "requested_topology": requested,
            "recommended": recommendation,
            "selected": chosen if chosen in variants else None,
            "options": details,
            "candidate_records": len(candidates),
            "eligible_records": len(nodes),
            **(
                {"reference_comparisons": reference_summary}
                if reference_summary
                else {}
            ),
        },
    )
    if settings:
        picked = (
            {node.source_record_index for node in variants[chosen].nodes}
            if chosen in variants
            else set()
        )
        shortlisted = {node.source_record_index for node in candidates}
        for row in records:
            if row["status"] == "Eligible" and row["record"] not in picked:
                row["status"] = (
                    "Not selected in the preferred map"
                    if row["record"] in shortlisted
                    else "Outside the bounded mapping shortlist"
                )
            row["selected"] = row["record"] in picked
            row["affinity_bin"] = bins.get(row.get("ligand_id"), -1) + 1 or ""
        outputs["affinity_records"] = table(
            out / "affinity-records.csv",
            [
                "record",
                "ligand",
                "ligand_id",
                "affinity",
                "status",
                "affinity_bin",
                "selected",
            ],
            records,
        )
    return outputs


def _publish(source: Path, destination: Path) -> None:
    report = publish_closed_tree(source, destination)
    if report.pending:
        raise OSError(
            f"{len(report.pending)} artifact copies remain pending. Scratch retained at {source}"
        )


def _attempt(job: Job) -> str:
    return str(job.metadata.get("attempt_id") or "direct")


def _verified(path: Path, root: Path, checksum: str) -> bool:
    return (
        path.resolve().is_relative_to(root.resolve())
        and path.is_file()
        and file_sha256(path) == checksum
    )


@dataclass
class Preparation:
    config: RbfeConfig
    bundle: Path
    bundle_checksum: str
    sources: tuple[Path, ...]
    reviewed_version: str | None

    @reported_workflow("cadd_fep")
    def __call__(self, job: Job, context: RuntimeContext | None = None) -> Result:
        report_stage("Verify inputs and prepare transformations")
        if self.reviewed_version and version("openfe") != self.reviewed_version:
            raise ValueError("Worker OpenFE version differs from the reviewed version")
        if file_sha256(self.bundle) != self.bundle_checksum:
            raise ValueError("Retained RBFE bundle changed after submission")
        context.retain_scratch("RBFE preparation publication incomplete")
        work = context.scratch_subdir(f"prepare-{_attempt(job)}")
        network = load_bundle(self.bundle)
        validate_review(network, execution=True)
        cached, references = {}, {}
        for source in self.sources:
            source_root = source.parents[2]
            try:
                data = json.loads(source.read_text())
                charge_path = Path(data["charges"]["path"])
                if _verified(charge_path, source_root, data["charges"]["sha256"]):
                    for key, value in json.loads(charge_path.read_text()).items():
                        cached.setdefault(key, value)
                for record in data["samples"]:
                    references.setdefault(
                        record["fingerprint"], {**record, "root": str(source_root)}
                    )
            except (KeyError, OSError, ValueError):
                logger.warning(
                    "Ignoring unavailable reuse data from %s", source_root.name
                )
        engine.prepare(network, self.config, work, context.cpus_per_task, cached)
        atomic_write_json(work / "reuse.json", references)
        destination = context.results_dir / f"prepared-{_attempt(job)}"
        _publish(work, destination)
        context.request_scratch_cleanup()
        return Result(
            job.id,
            job.tool_name,
            JobStatus.COMPLETED,
            paths={
                "transformation_manifest": destination / "transformations.json",
                "charges": destination / "charges.json",
            },
        )


@dataclass
class Sampling:
    config: RbfeConfig
    preparation: Job
    edge: str
    leg: str
    repeat: int

    @reported_workflow("cadd_fep")
    def __call__(self, job: Job, context: RuntimeContext | None = None) -> Result:
        report_stage(f"{self.leg.capitalize()} · repeat {self.repeat}")
        prepared = read_task_result(self.preparation)
        manifest_path = prepared.paths["transformation_manifest"]
        item = json.loads(manifest_path.read_text())[f"{self.edge}-{self.leg}"]
        signature = fingerprint(
            [
                item["transformation_key"],
                self.repeat,
                *(
                    version(name)
                    for name in (
                        "openfe",
                        "gufe",
                        "OpenMM",
                        "openmmtools",
                        "openff-toolkit",
                        "pymbar",
                    )
                ),
            ]
        )
        record = json.loads((manifest_path.parent / "reuse.json").read_text()).get(
            signature
        )
        context.retain_scratch("RBFE sampling publication incomplete")
        work = context.scratch_subdir(f"sample-{_attempt(job)}")
        work.mkdir(parents=True, exist_ok=True)
        summary, raw = work / "summary.json", work / "quickrun.json"
        provenance = None
        if record:
            root = Path(record["root"])
            source = Path(record["summary"])
            if _verified(source, root, record["summary_sha256"]):
                copy_verified(source, summary)
                provenance = record["job_id"]
                logger.info("Reused committed leg/repeat from %s", provenance)
        if provenance is None:
            transformation = work / "transformation.json"
            copy_verified(manifest_path.parent / item["file"], transformation)
            try:
                engine.quickrun(transformation, raw, self.leg)
                normalized = engine.normalize(raw)
                atomic_write_json(summary, normalized)
            except BaseException:
                # Preserve native failure evidence where possible.
                _publish(work, context.results_dir / f"failed-{_attempt(job)}")
                raise
        report_stage("Publish native results and diagnostics")
        destination = context.results_dir / f"sample-{_attempt(job)}"
        if raw.is_file():
            # Native JSON paths refer to the runtime where quickrun executed.
            # Update only our own work-directory references for portable inspection.
            data = raw.read_text()
            raw.write_text(data.replace(str(work), str(destination)))
        _publish(work, destination)
        context.request_scratch_cleanup()
        return Result(
            job.id,
            job.tool_name,
            JobStatus.COMPLETED,
            paths={
                "summary": destination / summary.name,
                **({"native_result": destination / raw.name} if raw.exists() else {}),
            },
            extra={
                "fingerprint": signature,
                "reused_from": provenance,
                "edge_id": self.edge,
                "leg": self.leg,
                "repeat": self.repeat,
            },
        )


@dataclass
class Reduction:
    config: RbfeConfig
    bundle: Path
    preparation: Job
    samples: dict[str, Job]

    @reported_workflow("cadd_fep")
    def __call__(self, job: Job, context: RuntimeContext | None = None) -> Result:
        report_stage("Read committed repeat results", total=len(self.samples))
        values, reusable = {}, []
        for index, (identity, child) in enumerate(self.samples.items(), 1):
            result = read_task_result(child)
            if result is not None and result.status == JobStatus.COMPLETED:
                path = result.paths["summary"]
                if path.resolve().is_relative_to(Path(child.run_directory).resolve()):
                    values[identity] = json.loads(path.read_text())
                    reusable.append(
                        {
                            "job_id": child.id,
                            "fingerprint": result.extra["fingerprint"],
                            "summary": str(path),
                            "summary_sha256": file_sha256(path),
                        }
                    )
            report_advance(index)
        report_stage("Analyze transformations and network")
        work = context.scratch_subdir(f"analysis-{_attempt(job)}")
        output, complete = aggregate(
            load_bundle(self.bundle),
            repeat_count(self.config.settings_overrides),
            values,
            work,
            source_job_id=job.id,
        )
        prepared = read_task_result(self.preparation)
        if prepared and prepared.status == JobStatus.COMPLETED:
            charges = prepared.paths["charges"]
            atomic_write_json(
                work / "reuse-manifest.json",
                {
                    "charges": {"path": str(charges), "sha256": file_sha256(charges)},
                    "samples": reusable,
                },
            )
            output["reuse_manifest"] = work / "reuse-manifest.json"
            output["transformation_manifest"] = prepared.paths[
                "transformation_manifest"
            ]
        destination = context.results_dir / "rbfe"
        context.retain_scratch("RBFE analysis publication incomplete")
        _publish(work, destination)
        context.request_scratch_cleanup()
        paths = {
            name: destination / path.name if path.is_relative_to(work) else path
            for name, path in output.items()
        }
        return Result(
            job.id,
            job.tool_name,
            JobStatus.COMPLETED if complete else JobStatus.FAILED,
            metrics={
                "Completed sampling tasks": len(values),
                "Requested sampling tasks": len(self.samples),
            },
            paths={"network_bundle": self.bundle, **paths},
        )


class RbfeWorkflow(Workflow):
    tool_name = "rbfe"
    defer_slurm_submission = True

    def __init__(self, config: RbfeConfig):
        self.config = config

    def prepare_job(self) -> Job:
        if self.config._resume_job_id is not None:
            directory = Path(self.config.run_directory).resolve()
            job = Job.from_metadata_dict(
                json.loads((directory / "metadata.json").read_text())
            )
            if job.id != self.config._resume_job_id or job.tool_name != self.tool_name:
                raise ValueError("Recorded RBFE job ownership changed")
            bundle = directory / "inputs/rbfe-network.zip"
            if not _verified(bundle, directory, job.metadata.get("bundle_sha256", "")):
                raise ValueError("Retained RBFE network checksum changed")
            return job
        identifier = uuid4().hex
        return Job(
            identifier,
            self.tool_name,
            run_directory=self.config.run_directory
            or default_run_directory("runs", identifier),
            metadata={
                "section": "fep",
                "operation_mode": self.config.operation_mode,
                "source_job_ids": list(
                    dict.fromkeys(
                        [
                            *self.config.reuse_source_job_ids,
                            *(
                                [self.config.proposal_job_id]
                                if self.config.proposal_job_id
                                else []
                            ),
                        ]
                    )
                ),
            },
        )

    @reported_workflow("cadd_fep")
    def run(self, job: Job, context: RuntimeContext | None = None) -> Result:
        if self.config.operation_mode != "plan":
            raise ValueError(
                "Submit the RBFE workflow through the shared workflow executor"
            )
        report_stage("Plan ligand transformations")
        if self.config.validation_sdf or self.config.compare_topologies:
            work = context.scratch_subdir(f"plan-{_attempt(job)}")
            outputs = _publish_proposals(self.config, work)
            _publish(work, context.results_dir)
            return Result(
                job.id,
                self.tool_name,
                JobStatus.COMPLETED
                if "network_bundle" in outputs
                else JobStatus.FAILED,
                paths={
                    key: context.results_dir / path.name
                    for key, path in outputs.items()
                },
            )
        from ..portable_network import verify_inputs

        verify_inputs(self.config, job)
        network = plan_network(self.config)
        if self.config.portable_network is not None:
            from ..portable_network import choose
            choose(network, self.config.portable_network.edges)
        validate_review(network)
        report_stage("Publish network bundle")
        path = context.results_dir / "rbfe-network.zip"
        save_bundle(network, path)
        if self.config.portable_network is not None:
            from ..portable_network import verify
            verify_inputs(self.config, job)
            verify(self.config, path)
        return Result(
            job.id,
            self.tool_name,
            JobStatus.COMPLETED,
            metrics={
                "Ligands": len(network.nodes),
                "Transformations": len(network.edges),
            },
            paths={"network_bundle": path},
            extra={"retained_sha256": {"network_bundle": file_sha256(path)}}
            if self.config.portable_network
            else {},
        )

    def submit_prepared_job(
        self,
        job: Job,
        *,
        emit=None,
        submission_cwd=None,
        local_async=False,
        backend_options=None,
        runtime_input_ports=(),
    ) -> Job:
        if self.config.operation_mode == "plan":
            from caddforge.core.execution import build_backend, prepare_runtime_callable

            backend = build_backend(
                job.backend,
                self.config,
                options=backend_options,
                local_async=local_async,
            )
            backend.submit(
                job,
                prepare_runtime_callable(
                    self.run,
                    self.config,
                    runtime_input_ports,
                    backend_name=job.backend,
                    slurm_nodes=backend_options.slurm_nodes
                    if backend_options
                    else None,
                ),
            )
            return job
        root = Path(job.run_directory).resolve()
        bundle = root / "inputs" / "rbfe-network.zip"
        from ..portable_network import verify_inputs

        verify_inputs(self.config, job)
        bundle_checksum = file_sha256(self.config.network_bundle)
        if not bundle.exists():
            copy_verified(self.config.network_bundle, bundle)
        elif file_sha256(bundle) != bundle_checksum:
            raise ValueError("Run input differs from the retained reviewed bundle")
        self.config.network_bundle = bundle
        job.metadata["bundle_sha256"] = bundle_checksum
        network = load_bundle(bundle)
        validate_review(network, execution=True, verify_scores=False)
        repeats = repeat_count(self.config.settings_overrides)
        sources = []
        for identifier in self.config.reuse_source_job_ids:
            source = get_job(identifier, registry_path=self.config.registry_path)
            result = (
                read_task_result(source)
                if source is not None and source.tool_name == "rbfe"
                else None
            )
            path = result.paths.get("reuse_manifest") if result is not None else None
            if path is not None:
                expected = (
                    Path(source.run_directory).resolve()
                    / "results/rbfe/reuse-manifest.json"
                )
                if path.resolve() == expected:
                    sources.append(path)
        job.metadata["results_export_include_children"] = True

        def child(name: str, label: str) -> Job:
            item = Job(
                f"{job.id}-{name}",
                "rbfe-task",
                backend=job.backend,
                run_directory=root / "tasks" / name,
                metadata={
                    "section": "fep",
                    "parent_job_id": job.id,
                    "job_name": label,
                },
            )
            return item

        def task(item: Job, worker, dependencies=()) -> Task:
            config = self.config.model_copy(
                update={"run_directory": item.run_directory, "export_results": False}
            )
            return Task(item, config, worker, dependencies=dependencies)

        preparation = child("prepare", "Prepare transformations")
        reviewed_version = job.metadata.get("settings_versions", {}).get(
            "settings_overrides"
        )
        tasks = [
            task(
                preparation,
                Preparation(
                    self.config,
                    bundle,
                    bundle_checksum,
                    tuple(sources),
                    reviewed_version,
                ),
            )
        ]
        samples = {}
        labels = {node.ligand_id: node.display_name for node in network.nodes}
        for edge in network.selected_edges:
            for leg in ("complex", "solvent"):
                for repeat in range(1, repeats + 1):
                    identity = f"{edge.edge_id}-{leg}-{repeat}"
                    item = child(
                        identity,
                        f"{labels[edge.source_id]} → {labels[edge.target_id]} · {leg} · {repeat}",
                    )
                    samples[identity] = item
                    tasks.append(
                        task(
                            item,
                            Sampling(
                                self.config, preparation, edge.edge_id, leg, repeat
                            ),
                            (preparation,),
                        )
                    )
        final = Task(
            job,
            self.config,
            Reduction(self.config, bundle, preparation, samples),
            dependencies=tuple(node.job for node in tasks),
            require_success=False,
        )
        return submit_task_graph(
            job,
            tasks,
            final,
            backend_options=backend_options,
            local_async=local_async,
            emit=emit,
        )


def _resume_tasks(job: Job, config: RbfeConfig) -> list[ResumeTask]:
    if config.operation_mode != "run":
        return [
            ResumeTask(
                job.id,
                "Network planning",
                "Retry as a new job",
                blockers=("Task recovery requires a simulation campaign",),
            )
        ]
    root = Path(job.run_directory)
    paths = job.metadata.get("child_run_directories", {})
    tasks = []
    for identifier, directory in paths.items():
        if identifier == job.metadata.get("submission_operation_id"):
            continue
        path = Path(directory)
        record = json.loads((path / "metadata.json").read_text())
        child = Job.from_metadata_dict(record)
        result = read_task_result(child)
        complete = result is not None and result.status == JobStatus.COMPLETED
        tasks.append(
            ResumeTask(
                identifier,
                child.metadata.get("job_name", path.name),
                "Reuse completed task" if complete else "Start a fresh task attempt",
            )
        )
    if not tasks or not (root / "inputs/rbfe-network.zip").is_file():
        return [
            ResumeTask(
                job.id,
                "Campaign",
                "Retry as new job",
                blockers=("Recorded task graph is unavailable",),
            )
        ]
    return tasks


def _resume_config(job: Job, config: RbfeConfig) -> RbfeConfig:
    resumed = config.model_copy(
        update={"network_bundle": Path(job.run_directory) / "inputs/rbfe-network.zip"}
    )
    resumed._resume_job_id = job.id
    return resumed


RESUME = ToolResumeSpec(_resume_tasks, _resume_config, execution_graph=True)
