"""State-indexed MBAR using actual retained counts from each segment."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np


@dataclass(frozen=True)
class Segment:
    """Iteration, walker, evaluation-state energies and generating state IDs."""

    lineage: str
    identity: str
    energies: np.ndarray
    generating: np.ndarray


def finite(values: Any, name: str) -> np.ndarray:
    """Reject incomplete NetCDF arrays before stripping masks."""
    if np.ma.is_masked(values) or not np.isfinite(values).all():
        raise ValueError(f"Missing or nonfinite {name}")
    return np.asarray(values)


def read_segment(
    reporter: Any, columns: list[int], lineage: str, identity: str
) -> Segment:
    """Restore each sampled or evaluated column to parent order."""
    sampled, neighborhoods, evaluation = reporter.read_energies()
    if (
        sampled.ndim != 3
        or sampled.shape[1] != sampled.shape[2]
        or neighborhoods.shape != sampled.shape
        or evaluation.ndim != 3
        or evaluation.shape[:2] != sampled.shape[:2]
    ):
        raise ValueError(
            "Require one walker per sampled state and complete evaluation columns"
        )
    if not np.all(finite(neighborhoods, "energy neighborhoods") == 1):
        raise ValueError("Missing cross-energies")
    energies = np.concatenate(
        (
            finite(sampled, "sampled energies"),
            finite(evaluation, "evaluation energies"),
        ),
        axis=2,
    )
    assignments = finite(
        reporter.read_replica_thermodynamic_states(), "walker assignments"
    )
    if (
        assignments.shape != energies.shape[:2]
        or not np.issubdtype(assignments.dtype, np.integer)
        or sorted(columns) != list(range(energies.shape[2]))
        or not np.all(np.sort(assignments, axis=1) == np.arange(assignments.shape[1]))
    ):
        raise ValueError("Invalid state columns or non-permutation of walkers")
    return Segment(
        lineage,
        identity,
        energies[:, :, np.argsort(columns)],
        np.asarray(columns)[assignments],
    )


def fit(
    parts: list[Segment], thermal: float, endpoints: tuple[int, int]
) -> dict[str, Any]:
    """Pool only disjoint segments of one repeat. Return conditional fit errors."""
    from pymbar import MBAR

    if len({p.lineage for p in parts}) != 1 or len({p.identity for p in parts}) != len(
        parts
    ):
        raise ValueError("Different lineages or duplicate segment")
    k = parts[0].energies.shape[-1]
    energies, states = [], []
    for part in parts:
        if (
            part.energies.shape != (*part.generating.shape, k)
            or not part.generating.size
        ):
            raise ValueError("Incomplete cross-energies or empty segment")
        energies.append(finite(part.energies, "energy matrix").reshape(-1, k))
        states.append(part.generating.ravel())
    ids = np.concatenate(states)
    if not np.issubdtype(ids.dtype, np.integer) or np.any(ids < 0) or np.any(ids >= k):
        raise ValueError("Invalid generating state")
    counts = np.bincount(ids, minlength=k)
    matrix = np.concatenate(energies)[np.argsort(ids, kind="stable")].T
    estimator = MBAR(matrix, counts, solver_protocol="robust")
    delta = estimator.compute_free_energy_differences()
    overlap = estimator.compute_overlap()["matrix"]
    sampled = np.flatnonzero(counts)
    # Each sampled component would otherwise have its own arbitrary free-energy zero.
    graph = finite(overlap, "MBAR overlap")[np.ix_(sampled, sampled)] > 0
    reachable = {0}
    for _ in sampled:
        reachable.update(np.flatnonzero(graph[list(reachable)].any(axis=0)))
    if len(reachable) != len(sampled):
        raise ValueError("Disconnected sampled-state overlap")
    finite(
        [delta["Delta_f"][endpoints], delta["dDelta_f"][endpoints]],
        "MBAR estimate or uncertainty",
    )
    return {
        "single_state_identity": endpoints[0] == endpoints[1],
        "from_state": int(endpoints[0]),
        "to_state": int(endpoints[1]),
        "delta_kcal_mol": float(delta["Delta_f"][endpoints] * thermal),
        "within_fit_sigma_kcal_mol": float(delta["dDelta_f"][endpoints] * thermal),
        "N_k": counts.tolist(),
        "adjacent_overlap": [
            [int(i), int(j), float(overlap[i, j]), float(overlap[j, i])]
            for i, j in zip(sampled, sampled[1:])
        ],
    }


def take(part: Segment, rows: np.ndarray) -> Segment:
    """Select retained iterations without changing lineage or segment identity."""
    return Segment(
        part.lineage, part.identity, part.energies[rows], part.generating[rows]
    )


def cycle(
    legs: dict[str, dict[str, dict[str, float]]], leg: str, repeat: str, value: float
) -> dict[str, Any]:
    """Replace one repeat in the OpenFE solvent minus corrected complex cycle."""
    terms = {}
    for name in ("solvent", "complex"):
        terms[name] = [
            (value if (name, r) == (leg, repeat) else entry["estimate"])
            + (entry["correction"] if name == "complex" else 0.0)
            for r, entry in legs[name].items()
        ]
    if repeat not in legs[leg] or any(not values for values in terms.values()):
        raise ValueError("Missing cycle term")
    return {
        "binding_kcal_mol": float(
            np.mean(terms["solvent"]) - np.mean(terms["complex"])
        ),
        "repeat_counts": {name: len(values) for name, values in terms.items()},
        "between_repeat_sd_kcal_mol": {
            name: float(np.std(values, ddof=1)) if len(values) > 1 else None
            for name, values in terms.items()
        },
    }


def analyze(
    parent: Segment,
    child: Segment,
    parent_rows: np.ndarray,
    selected: list[int],
    thermal: float,
) -> dict[str, Any]:
    """Retain native parent selection. Discard child initialization and estimate decorrelation."""
    from pymbar import timeseries

    effective = np.take_along_axis(
        child.energies, child.generating[:, :, None], axis=2
    )[:, :, 0].sum(axis=1)[1:]
    if len(effective) < 2:
        raise ValueError("Need at least two additional iterations for analysis")
    start, g, _ = timeseries.detect_equilibration(effective)
    rows = (
        np.asarray(
            timeseries.subsample_correlated_data(effective[start:], g=g), dtype=int
        )
        + int(start)
        + 1
    )
    p, c = take(parent, parent_rows), take(child, rows)
    endpoints = (0, p.energies.shape[-1] - 1)
    blocks = []
    for block in np.array_split(rows, 2):
        if len(block):
            blocks.append(
                fit([p, take(child, block)], thermal, endpoints)["delta_kcal_mol"]
            )
    return {
        "parent_iterations": parent_rows.tolist(),
        "child_iterations": rows.tolist(),
        "child_first_production_iteration": int(start) + 1,
        "child_statistical_inefficiency": float(g),
        "parent": fit([p], thermal, endpoints),
        "extension_sampled_segment": fit([c], thermal, (selected[0], selected[-1])),
        "pooled": fit([p, c], thermal, endpoints),
        "parent_plus_each_child_half_kcal_mol": blocks,
        "walker_state_visits": [
            np.bincount(row, minlength=len(parent.generating[0])).tolist()
            for row in child.generating[1:].T
        ],
    }
