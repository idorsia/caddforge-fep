"""Prepare and run native OpenFE transformations in scientific workers."""

from __future__ import annotations

import itertools
import json
import logging
import math
import os
import sys
from pathlib import Path

from caddforge.core.engine_progress import EngineProgressReader
from caddforge.core.filesystem import atomic_write_json
from caddforge.core.processes import run_streaming
from caddforge.core.reporting import current_reporter

from .network import Network
from .planner import component, openfe_runtime
from .settings import RbfeConfig, native_settings, protocol_class

logger = logging.getLogger(__name__)


def prepare(
    network: Network, config: RbfeConfig, directory: Path, cpus: int, previous: dict
) -> dict:
    from openfe.protocols.openmm_utils.charge_generation import (
        bulk_assign_partial_charges,
    )
    from openff.units import unit

    openfe = openfe_runtime()
    directory.mkdir(parents=True, exist_ok=True)
    protein_path = directory / "receptor.pdb"
    protein_path.write_text(network.receptor_pdb)
    protein = openfe.ProteinComponent.from_pdb_file(protein_path)
    solvent = openfe.SolventComponent(ion_concentration=config.salt_molar * unit.molar)
    used = {
        node
        for edge in network.selected_edges
        for node in (edge.source_id, edge.target_id)
    }
    all_nodes = {
        n.ligand_id: n
        for n in [*network.cofactors, *network.nodes]
        if n.ligand_id in used or n in network.cofactors
    }
    nodes = {key: component(node) for key, node in all_nodes.items()}
    settings = native_settings(config.settings_overrides)
    charge_settings = settings.partial_charge_settings
    charge_identity = charge_settings.model_dump(mode="json")
    forcefields = settings.forcefield_settings.forcefields
    ligand_forcefield = settings.forcefield_settings.small_molecule_forcefield
    if any(
        Path(name).is_absolute() or ".." in Path(name).parts or Path(name).is_file()
        for name in [*forcefields, ligand_forcefield]
    ):
        raise ValueError(
            "RBFE requires bundled force-field XMLs; custom XML assets are unsupported"
        )
    from .network import fingerprint

    charge_key = fingerprint([charge_identity, forcefields, ligand_forcefield])
    for key, node in list(nodes.items()):
        cached = previous.get(key)
        if (
            cached
            and cached["charge_key"] == charge_key
            and all_nodes[key].partial_charges is None
        ):
            from .network import Ligand

            retained = Ligand.model_validate(
                {**all_nodes[key].model_dump(), "partial_charges": cached["charges"]}
            )
            nodes[key] = component(retained)
    assigned = bulk_assign_partial_charges(
        list(nodes.values()),
        overwrite=False,
        method=charge_settings.partial_charge_method,
        toolkit_backend=charge_settings.off_toolkit_backend,
        generate_n_conformers=charge_settings.number_of_conformers,
        nagl_model=charge_settings.nagl_model,
        processors=max(1, cpus),
    )
    nodes = {molecule.name: molecule for molecule in assigned}
    charges = {}
    for key, molecule in nodes.items():
        vector = molecule.to_openff().partial_charges
        if vector is None:
            raise ValueError(
                f"OpenFE did not assign charges to {all_nodes[key].display_name}"
            )
        values = vector.m_as(unit.elementary_charge).tolist()
        if (
            not all(math.isfinite(x) for x in values)
            or abs(sum(values) - all_nodes[key].formal_charge) > 1e-3
        ):
            raise ValueError(
                f"Invalid assigned partial charges for {all_nodes[key].display_name}"
            )
        charges[key] = {"charge_key": charge_key, "charges": values}
    atomic_write_json(directory / "charges.json", charges)
    manifest = {}
    for edge in network.selected_edges:
        a, b = nodes[edge.source_id], nodes[edge.target_id]
        mapping = openfe.LigandAtomMapping(a, b, edge.atom_map)
        charged = bool(mapping.get_alchemical_charge_difference())
        for leg in ("complex", "solvent"):
            effective = native_settings(
                config.settings_overrides,
                leg=leg,
                charged=charged,
                padding=getattr(config, f"{leg}_padding_nm"),
            )
            effective.protocol_repeats = 1
            components = {"solvent": solvent}
            if leg == "complex":
                components["protein"] = protein
                components.update(
                    {
                        f"cofactor_{i}": nodes[node.ligand_id]
                        for i, node in enumerate(network.cofactors)
                    }
                )
            identity = f"{edge.edge_id}-{leg}"
            transformation = openfe.Transformation(
                openfe.ChemicalSystem({**components, "ligand": a}, name=a.name),
                openfe.ChemicalSystem({**components, "ligand": b}, name=b.name),
                mapping=mapping,
                protocol=protocol_class()(effective),
                name=identity,
                validate=True,
            )
            path = directory / f"{identity}.json"
            transformation.to_json(path)
            manifest[identity] = {
                "file": path.name,
                "transformation_key": str(transformation.key),
                "edge_id": edge.edge_id,
                "leg": leg,
            }
    atomic_write_json(directory / "transformations.json", manifest)
    return manifest


def quickrun(transformation: Path, output: Path, leg: str) -> None:
    from ..openfe_abfe.progress import INTERVAL_ENV, INVOCATION_ENV, PATH_ENV

    reporter = current_reporter()
    directory = output.parent
    native_work = directory / "engine"
    native_work.mkdir(exist_ok=True)
    invocation = directory.name
    stdout, stderr = directory / "openfe.stdout.log", directory / "openfe.stderr.log"
    sidecar = directory / "telemetry.jsonl"
    env = dict(
        os.environ,
        **{
            PATH_ENV: str(sidecar),
            INVOCATION_ENV: invocation,
            INTERVAL_ENV: "5",
            "CADDFORGE_RBFE_LEG": leg,
        },
    )
    on_poll = None
    if reporter:
        reporter.register_log(
            reporter.root / "openfe.stdout.log", label="OpenFE stdout", source=stdout
        )
        reporter.register_log(
            reporter.root / "openfe.stderr.log",
            label="OpenFE stderr",
            stream="stderr",
            source=stderr,
        )
        reader = EngineProgressReader(sidecar, invocation, reporter)
        on_poll = reader.poll
    result = run_streaming(
        [
            sys.executable,
            "-m",
            "cadd_fep.openfe_rbfe.engine",
            "quickrun",
            str(transformation),
            "-d",
            str(native_work),
            "-o",
            str(output),
        ],
        cwd=directory,
        stdout_path=stdout,
        stderr_path=stderr,
        env=env,
        on_poll=on_poll,
    )
    if result.returncode or not output.is_file():
        raise RuntimeError(
            f"OpenFE quickrun failed ({result.returncode}). {result.stderr[-2500:]}"
        )


def _main() -> None:
    from caddforge.core.engine_progress import EngineTelemetry
    from openfecli.cli import main

    from ..openfe_abfe.progress import (
        INTERVAL_ENV,
        INVOCATION_ENV,
        PATH_ENV,
        qualified_observation,
    )

    writer = EngineTelemetry(
        Path(os.environ[PATH_ENV]),
        os.environ[INVOCATION_ENV],
        float(os.environ[INTERVAL_ENV]),
    )
    with qualified_observation(writer, hybrid_leg=os.environ["CADDFORGE_RBFE_LEG"]):
        main(args=sys.argv[1:], prog_name="openfe")


def normalize(output: Path) -> dict:
    from gufe.tokenization import JSON_HANDLER
    from openff.units import unit

    payload = json.loads(output.read_text(), cls=JSON_HANDLER.decoder)
    protocol = payload["protocol_result"]
    if isinstance(protocol, dict):
        protocol = protocol_class().result_cls.from_dict(protocol)
    if len(protocol.data) != 1:
        raise ValueError("Expected one native repeat in the child result")
    native_id, unit_results = next(iter(protocol.data.items()))
    if len(unit_results) != 1:
        raise ValueError("Expected one completed native analysis unit")
    data = unit_results[0].outputs

    def finite(value):
        return float(value) if value is not None and math.isfinite(value) else None

    def energy(value):
        return (
            finite(value.m_as(unit.kilocalorie_per_mole)) if value is not None else None
        )

    estimate, error = protocol.get_individual_estimates()[0]
    if energy(estimate) is None:
        raise ValueError("OpenFE leg estimate is unavailable")
    summary = {
        "native_repeat_id": str(native_id),
        "estimate": energy(estimate),
        "mbar_error": energy(error),
    }
    for name, native in (
        ("equilibration", "equilibration_iterations"),
        ("samples", "production_iterations"),
    ):
        try:
            summary[name] = finite(getattr(protocol, native)()[0])
        except (KeyError, ValueError, TypeError):
            summary[name] = None
    for label, key in (
        ("overlap", "unit_mbar_overlap"),
        ("exchange", "replica_exchange_statistics"),
    ):
        value = data.get(key)
        if value and value.get("matrix") is not None:
            summary[label] = [[finite(x) for x in row] for row in value["matrix"]]
    forward = data.get("forward_and_reverse_energies")
    if forward:
        summary["convergence"] = [
            [
                finite(fraction),
                *(
                    energy(forward[key][i])
                    for key in (
                        "forward_DGs",
                        "reverse_DGs",
                        "forward_dDGs",
                        "reverse_dDGs",
                    )
                ),
            ]
            for i, fraction in enumerate(forward["fractions"])
        ]
    if summary.get("exchange"):
        try:
            states = protocol.get_replica_states()[0]
            end = len(summary["exchange"]) - 1
            round_trips = []
            for series in states.T:
                endpoints = [int(x) for x in series if x in (0, end)]
                transitions = sum(a != b for a, b in itertools.pairwise(endpoints))
                round_trips.append(transitions // 2)
            summary["round_trips"] = round_trips
        except (KeyError, ValueError, OSError):
            logger.warning("Replica round trips are unavailable", exc_info=True)
    import numpy as np

    structural = data.get("structural_analysis")
    if structural and Path(structural).is_file():
        with np.load(structural, allow_pickle=False) as arrays:
            for key in ("ligand_RMSD", "ligand_COM_drift"):
                if key in arrays and arrays[key].ndim == 2:
                    values = arrays[key]
                    time = arrays["time_ps"]
                    if values.shape[-1] != len(time) and values.shape[0] == len(time):
                        values = values.T
                    if values.shape[-1] != len(time) or not len(values):
                        continue
                    stride = max(1, (values.shape[-1] + 1999) // 2000)
                    summary[key] = [
                        [finite(time[i]), finite(values[0, i]), finite(values[-1, i])]
                        for i in range(0, values.shape[-1], stride)
                    ]
            matrix = arrays.get("protein_2D_RMSD", None)
            if matrix is not None and matrix.ndim == 3 and matrix.shape[0]:
                endpoint = matrix[0]
                stride = max(1, (len(endpoint) + 255) // 256)
                summary["protein_matrix"] = [
                    [finite(x) for x in row] for row in endpoint[::stride, ::stride]
                ]
                summary["protein_matrix_stride"] = stride
    return summary


if __name__ == "__main__":
    _main()
