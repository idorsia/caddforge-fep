"""Read a completed compatible replica-exchange archive without restarting it."""

from __future__ import annotations

from contextlib import contextmanager
from pathlib import Path
from typing import Any, Iterator

import numpy as np

from .analysis import analyze, finite, fit, read_segment, take

ENERGY_ATOL = 1e-3


@contextmanager
def reporter(main: Path, checkpoint: Path) -> Iterator[Any]:
    """Open both files read-only and require committed matching checkpoint data."""
    from openmmtools.multistate import MultiStateReporter
    from netCDF4 import Dataset

    with Dataset(main, "r") as a, Dataset(checkpoint, "r") as b:
        if not a.UUID or a.UUID != b.UUID:
            raise ValueError("Mismatched reporter and checkpoint UUID")
        interval = int(a.CheckpointInterval)
        if interval < 1 or interval != int(b.CheckpointInterval):
            raise ValueError("Mismatched checkpoint intervals")
    r = MultiStateReporter(
        str(main),
        open_mode="r",
        checkpoint_storage=str(checkpoint.resolve()),
        checkpoint_interval=interval,
    )
    try:
        last = r.read_last_iteration(last_checkpoint=False)
        if last < 1 or last % interval or r.read_last_iteration() != last:
            raise ValueError("Final iteration lacks a full checkpoint")
        a, b = r._storage_analysis, r._storage_checkpoint
        if (
            len(a.dimensions["iteration"]) != last + 1
            or len(b.dimensions["iteration"]) != last // interval + 1
        ):
            raise ValueError(
                "Uncommitted reporter rows or inconsistent checkpoint length"
            )
        if (
            not a["timestamp"][last]
            or a["timestamp"][last] != b["timestamp"][last // interval]
        ):
            raise ValueError("Checkpoint timestamp mismatch")
        for name in ("positions", "velocities", "box_vectors"):
            if name not in b.variables:
                raise ValueError(f"Required full checkpoint lacks {name}")
            data = finite(b[name][last // interval], name)
            if name == "velocities" and np.any(~np.any(data != 0, axis=(1, 2))):
                raise ValueError("Full checkpoint lacks usable velocities")
            if name == "box_vectors" and np.any(np.linalg.det(data) <= 0):
                raise ValueError("Invalid checkpoint periodic box")
        for name in ("states", "energies", "unsampled_energies"):
            if name in a.variables:
                for start in range(0, last + 1, 128):
                    finite(a[name][start : start + 128], name)
        yield r
    finally:
        r.close()


def inspect_parent(
    r: Any,
    selected: list[int],
    duration_ps: float,
    lineage: str,
    platform_info: dict[str, Any],
) -> dict[str, Any]:
    """Verify storage shape, inverted walker permutation, cadence and energy differences."""
    from openmm import unit
    from openmmtools import states, cache, mcmc, multistate

    options = r.read_dict("options")
    if (
        options.get("replica_mixing_scheme") != "swap-all"
        or options.get("locality") is not None
    ):
        raise ValueError(
            "Only full-energy OpenFE swap-all replica exchange is supported"
        )
    ts, extra = r.read_thermodynamic_states()
    if (
        extra
        or not selected
        or selected[0] < 0
        or selected[-1] >= len(ts)
        or selected != list(range(selected[0], selected[-1] + 1))
    ):
        raise ValueError(
            "Require contiguous sampled parent states and no extra endpoint states"
        )
    parent = read_segment(r, list(range(len(ts))), lineage, "parent")
    last = r.read_last_iteration()
    if parent.generating.shape != (last + 1, len(ts)):
        raise ValueError("Expected one parent walker per sampled state")
    walkers = np.argsort(parent.generating[-1])[selected].tolist()
    ss = r.read_sampler_states(last)
    moves = r.read_mcmc_moves()
    if len(moves) != len(ts) or any(
        type(move) is not mcmc.LangevinDynamicsMove for move in moves
    ):
        raise ValueError("Expected a stored OpenFE Langevin move per state")
    cadence = [m.n_steps * m.timestep.value_in_unit(unit.picoseconds) for m in moves]
    if min(cadence) <= 0 or len(set(cadence)) != 1:
        raise ValueError("Inconsistent iteration length")
    count = round(duration_ps / cadence[0])
    if count < 2 or abs(count * cadence[0] - duration_ps) > 1e-8:
        raise ValueError("Additional time must be at least two whole parent iterations")
    thermal = ts[0].kT.value_in_unit(unit.kilocalories_per_mole)
    if any(t.kT != ts[0].kT or t.n_particles != ss[0].n_particles for t in ts):
        raise ValueError("Inconsistent temperature or stripped checkpoint")
    from .lineage import platform_settings
    from openmm import Platform

    if (
        platform_settings(platform_info["name"], platform_info["devices"])
        != platform_info
    ):
        raise ValueError("Incompatible parent OpenMM platform or precision")
    platform = Platform.getPlatformByName(platform_info["name"])
    energy_cache = cache.ContextCache(platform=platform)
    deviations = []
    for state, walker in zip(selected, walkers):
        now = finite(
            states.reduced_potential_at_states(ss[walker], ts, energy_cache),
            "restored potentials",
        )
        diff = now - parent.energies[-1, walker]
        deviations.append(float(np.max(abs(diff - diff[state]))))
    if max(deviations) > ENERGY_ATOL:
        raise ValueError(f"Restored reduced-energy differences exceed {ENERGY_ATOL} kT")
    analyzer = multistate.MultiStateSamplerAnalyzer(r)
    rows = np.asarray(analyzer._decorrelated_iterations, dtype=int)
    baseline = fit([take(parent, rows)], thermal, (0, len(ts) - 1))
    if baseline["N_k"] != analyzer._unbiased_decorrelated_N_l.tolist():
        raise ValueError("Native retained counts disagree")
    return dict(
        platform=platform,
        states=ts,
        walkers=walkers,
        samples=[ss[i] for i in walkers],
        moves=[moves[i] for i in selected],
        count=count,
        thermal=thermal,
        rows=rows,
        parent=parent,
        baseline=baseline,
        info={
            "platform": platform_info,
            "reassign_velocities_before_move": [
                bool(moves[i].reassign_velocities) for i in selected
            ],
            "checkpoint_iteration": last,
            "parent_walker_by_child": walkers,
            "iteration_ps": cadence[0],
            "energy_error_kT": deviations,
            "energy_tolerance_kT": ENERGY_ATOL,
            "iterations": count,
            "parent_uuid": r._storage_analysis.UUID,
            "temperature_K": float(ts[0].temperature.value_in_unit(unit.kelvin)),
            "atom_indices": list(map(int, r.analysis_particle_indices))
            or list(range(ss[0].n_particles)),
        },
    )


def propagate(
    plan: dict[str, Any], selected: list[int], out: Path, lineage: str, job_id: str
) -> dict[str, Any]:
    """Use new stochastic contexts, never execute parent setup or a sibling leg."""
    from openmmtools import multistate, cache
    import secrets

    ts = plan["states"]
    other = [i for i in range(len(ts)) if i not in selected]
    columns = selected + other
    seeds = secrets.randbits(32)
    info = plan["info"]
    info.update(
        sampled_parent_ids=selected,
        evaluation_parent_ids=other,
        energy_columns=columns,
        numpy_seed=seeds,
        stochastic_streams="fresh OpenMM contexts with automatic unique seeds, NumPy host seed and independent automatic Numba exchange RNG",
        checkpoint_interval=1,
        position_units="nm",
        velocity_units="nm/ps",
        additional_ps=plan["count"] * info["iteration_ps"],
    )
    path = out / "extension.nc"
    checkpoint = out / "full.nc"
    if path.exists() or checkpoint.exists():
        raise FileExistsError("Extension requires a new reporter pair")
    state = np.random.get_state()
    np.random.seed(seeds)
    r = multistate.MultiStateReporter(
        str(path),
        checkpoint_storage=checkpoint.name,
        checkpoint_interval=1,
        analysis_particle_indices=info["atom_indices"],
        position_interval=1,
        velocity_interval=1,
    )
    try:
        sampler = multistate.ReplicaExchangeSampler(
            mcmc_moves=plan["moves"],
            number_of_iterations=plan["count"],
            online_analysis_interval=None,
            replica_mixing_scheme="swap-all",
        )
        sampler.energy_context_cache = cache.ContextCache(platform=plan["platform"])
        sampler.sampler_context_cache = cache.ContextCache(platform=plan["platform"])
        sampler.create(
            [ts[i] for i in selected],
            plan["samples"],
            r,
            initial_thermodynamic_states=list(range(len(selected))),
            unsampled_thermodynamic_states=[ts[i] for i in other],
            metadata={"lineage": lineage, "job_id": job_id, "column_map": columns},
        )
        sampler.run()
    finally:
        r.close()
        np.random.set_state(state)
    with reporter(path, checkpoint) as saved:
        if (
            saved.read_last_iteration() != plan["count"]
            or saved.read_dict("metadata")["lineage"] != lineage
        ):
            raise ValueError("Incomplete extension or incorrect lineage")
        child = read_segment(saved, columns, lineage, job_id)
        if child.generating[0].tolist() != selected:
            raise ValueError("Incorrect initialization walker permutation")
        for initial, restored in zip(plan["samples"], saved.read_sampler_states(0)):
            for attr in ("positions", "velocities", "box_vectors"):
                if not np.array_equal(
                    np.asarray(getattr(initial, attr)),
                    np.asarray(getattr(restored, attr)),
                ):
                    raise ValueError(f"Child did not restore checkpoint {attr}")
        accepted, proposed = saved.read_mixing_statistics()
        info.update(
            accepted_swaps=accepted[1:].sum(axis=0).tolist(),
            proposed_swaps=proposed[1:].sum(axis=0).tolist(),
        )
        return analyze(plan["parent"], child, plan["rows"], selected, plan["thermal"])
