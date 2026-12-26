"""Opt-in CPU integration with real NetCDF reporters and synthetic systems."""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("openfe")
from gufe.tokenization import JSON_HANDLER
from openff.units import unit as uff
from openmm import unit, System, NonbondedForce, CustomBondForce
from openmmtools import states, mcmc, multistate
from caddforge.core.job import Job, JobStatus
from caddforge.core.job_registry import record_job
from caddforge.core.result import Result
from caddforge.core.filesystem import file_sha256
from cadd_fep.abfe_extension.lineage import receipt
from cadd_fep.abfe_extension.workflow import ExtensionWorkflow, ExtensionConfig
from cadd_fep.abfe_extension.native import reporter


def thermodynamic(i: int, charged: bool, complex_leg: bool):
    system = System()
    f = NonbondedForce()
    f.setNonbondedMethod(f.CutoffPeriodic)
    f.setCutoffDistance(0.9)
    f.addGlobalParameter("lambda_test", i / 4)
    charge = 1 if charged else 0
    for q in [charge, -charge, 0, 0, 0, 0, 0]:
        system.addParticle(100)
        f.addParticle(q, 0.22, 0.1)
    if charged:
        f.addParticleParameterOffset("lambda_test", 0, -0.1, 0, 0)
        f.addParticleParameterOffset("lambda_test", 1, 0.1, 0, 0)
    system.addForce(f)
    for a, b in [(0, 2), (1, 3)]:
        bond = CustomBondForce(f"{50 + i * 10}*(r-{0.3 + a * 0.1})^2")
        bond.addBond(a, b, [])
        system.addForce(bond)
    t = states.ThermodynamicState(system, temperature=300 * unit.kelvin)
    if not complex_leg:
        return t
    from openfe.protocols.restraint_utils.geometry.boresch import (
        BoreschRestraintGeometry,
    )
    from openfe.protocols.restraint_utils.openmm.omm_restraints import (
        BoreschRestraint,
        RestraintParameterState,
    )
    from openfe.protocols.restraint_utils.settings import BoreschRestraintSettings

    geometry = BoreschRestraintGeometry(
        host_atoms=[2, 3, 4],
        guest_atoms=[0, 5, 6],
        r_aA0=0.45 * uff.nanometer,
        theta_A0=1.6 * uff.radian,
        theta_B0=1.5 * uff.radian,
        phi_A0=1.58 * uff.radian,
        phi_B0=-1.57 * uff.radian,
        phi_C0=1.59 * uff.radian,
    )
    BoreschRestraint(BoreschRestraintSettings()).add_force(
        t, geometry, "lambda_restraints"
    )
    return states.CompoundThermodynamicState(
        t, [RestraintParameterState(lambda_restraints=0.85 + i * 0.05)]
    )


def archive(root: Path, charged: bool):
    root.mkdir()
    ts = [thermodynamic(i, charged, root.name == "complex") for i in range(4)]
    ss = [
        states.SamplerState(
            positions=(
                np.array(
                    [
                        [1, 1, 1],
                        [0.5, 0.5, 1.3],
                        [0.55, 0.7, 0.65],
                        [0.55, 0.7, 1],
                        [0.55, 1, 1],
                        [1, 1, 1.35],
                        [1, 1.35, 1.35],
                    ]
                )
                + i * 0.01
            )
            * unit.nanometer,
            velocities=np.ones((7, 3))
            * (i + 1)
            * 0.1
            * unit.nanometer
            / unit.picosecond,
            box_vectors=np.eye(3) * 2 * unit.nanometer,
        )
        for i in range(4)
    ]
    move = mcmc.LangevinDynamicsMove(
        timestep=1 * unit.femtosecond, n_steps=5, reassign_velocities=False
    )
    r = multistate.MultiStateReporter(
        str(root / "parent.nc"),
        checkpoint_storage="full.nc",
        checkpoint_interval=1,
        analysis_particle_indices=[0, 1],
        velocity_interval=1,
    )
    try:
        x = multistate.ReplicaExchangeSampler(
            mcmc_moves=move,
            number_of_iterations=25,
            online_analysis_interval=None,
            replica_mixing_scheme="swap-all",
        )
        x.create(ts, ss, r, initial_thermodynamic_states=[3, 2, 0, 1])
        x.run()
        while list(r.read_replica_thermodynamic_states(-1)) == [0, 1, 2, 3]:
            x.extend(1)
        a = multistate.MultiStateSamplerAnalyzer(r)
        return float(
            a.get_free_energy()[0][0, -1]
            * ts[0].kT.value_in_unit(unit.kilocalories_per_mole)
        )
    finally:
        r.close()


def parent(root: Path, charged: bool, pack: Path | None = None) -> ExtensionConfig:
    work = root / "parent"
    work.mkdir()
    registry = root / "jobs.sqlite"
    job = Job(
        "parent",
        "openfe-abfe",
        status=JobStatus.COMPLETED,
        run_directory=work,
        metadata={"section": "fep", "attempt_id": "first"},
    )
    (work / "execution_attempt.json").write_text(
        json.dumps(
            dict(
                job_id=job.id, attempt_id="first", phase="terminal", status="COMPLETED"
            )
        )
    )
    record_job(job, registry_path=registry)
    raw = work / "native.json"
    data = {}
    terms = {}
    kcal = uff.kilocalorie_per_mole
    for leg in ("solvent", "complex"):
        d = work / leg
        estimate = archive(d, charged)
        correction = -2.5 if leg == "complex" else 0
        terms[leg] = estimate + correction
        output = dict(
            unit_estimate=estimate * kcal,
            standard_state_correction=correction * kcal,
            trajectory=d / "parent.nc",
            checkpoint=d / "full.nc",
            simtype=leg,
            generation=0,
            repeat_id=123,
        )
        data[leg] = {"123": [{"outputs": output}]}
    raw.write_text(
        json.dumps(
            {
                "estimate": (terms["solvent"] - terms["complex"]) * kcal,
                "protocol_result": {"data": data},
            },
            cls=JSON_HANDLER.encoder,
        )
    )
    from types import SimpleNamespace

    proof = receipt(
        job,
        raw,
        work,
        work,
        pack,
        engine=SimpleNamespace(compute_platform="CPU", gpu_device_index=None),
        repeats=1,
    )
    Result(
        job.id,
        job.tool_name,
        job.status,
        paths={"results_json": raw},
        extra={"extension_receipt": proof, "execution_attempt": "first"},
    ).save(work / "results/result_record.json")
    return ExtensionConfig(
        registry_path=registry,
        run_directory=root / "child",
        parent_job_id="parent",
        repeat_id="123",
        leg="complex",
        state_ids=[1, 2],
        additional_sampling_per_state="0.05 ps",
        slurm_env_pack_path=pack,
    )


@pytest.mark.parametrize("charged", [False, True])
def test_extend(tmp_path, charged):
    cfg = parent(tmp_path, charged)
    source = tmp_path / "parent"
    original = {p: file_sha256(p) for p in source.rglob("*") if p.is_file()}
    workflow = ExtensionWorkflow(cfg)
    job = workflow.prepare_job()
    result = workflow.run(job)
    assert all(file_sha256(p) == digest for p, digest in original.items())
    lineage = json.loads(result.paths["lineage"].read_text())
    assert lineage["sampling"]["energy_columns"] == [1, 2, 0, 3]
    with (
        reporter(result.paths["reporter"], result.paths["checkpoint"]) as r,
        reporter(source / "complex/parent.nc", source / "complex/full.nc") as p,
    ):
        assert r.read_last_iteration() == 10
        assert r.read_energies()[0].shape == (11, 2, 2)
        assert np.isfinite(r.read_energies()[2]).all()
        walkers = np.argsort(p.read_replica_thermodynamic_states(-1))[[1, 2]]
        assert lineage["sampling"]["parent_walker_by_child"] == walkers.tolist()
        for child, walker in zip(r.read_sampler_states(0), walkers):
            for attr in ("positions", "velocities", "box_vectors"):
                np.testing.assert_array_equal(
                    getattr(child, attr)._value,
                    getattr(p.read_sampler_states(-1)[walker], attr)._value,
                )
        from openmm import XmlSerializer

        sampled, other = r.read_thermodynamic_states()
        for state, i in zip(sampled + other, [1, 2, 0, 3]):
            assert XmlSerializer.serialize(state.system) == XmlSerializer.serialize(
                p.read_thermodynamic_states()[0][i].system
            )
    a = lineage["analysis"]
    assert 0 not in a["child_iterations"]
    n, m = len(a["parent_iterations"]), len(a["child_iterations"])
    assert a["pooled"]["N_k"] == [n, n + m, n + m, n]
    assert a["updated_cycle"]["binding_kcal_mol"] == pytest.approx(
        lineage["parent"]["legs"]["solvent"]["123"]["estimate"]
        - a["pooled"]["delta_kcal_mol"]
        + 2.5
    )


def test_parent_rejections(tmp_path, monkeypatch):
    from netCDF4 import Dataset
    from cadd_fep.abfe_extension import workflow

    cfg = parent(tmp_path, False)
    source = tmp_path / "parent/complex"
    pack = tmp_path / "changed.tar"
    pack.write_bytes(b"wrong")
    for change, reason in [
        ({"repeat_id": "111"}, "Unknown leg"),
        ({"state_ids": [4]}, "contiguous"),
        ({"additional_sampling_per_state": "0.012 ps"}, "whole parent"),
        ({"slurm_env_pack_path": pack}, "fingerprint"),
        ({"run_directory": source / "new"}, "separate"),
    ]:
        with pytest.raises(ValueError, match=reason):
            ExtensionWorkflow(cfg.model_copy(update=change)).prepare_job()
    main, chk = source / "parent.nc", source / "full.nc"
    with pytest.raises(ValueError, match="UUID"):
        with reporter(main, tmp_path / "parent/solvent/full.nc"):
            pass
    for key, value, reason in [
        ("velocities", 0, "velocities"),
        ("timestamp", "stale", "timestamp"),
    ]:
        copy = tmp_path / (key + ".nc")
        copy.write_bytes(chk.read_bytes())
        with Dataset(copy, "a") as nc:
            nc[key][-1] = value
        with pytest.raises(ValueError, match=reason):
            with reporter(main, copy):
                pass
    original = workflow.copy_verified

    def corrupt(src, dst):
        original(src, dst)
        dst.write_bytes(b"truncated")

    monkeypatch.setattr(workflow, "copy_verified", corrupt)
    w = ExtensionWorkflow(cfg)
    job = w.prepare_job()
    with pytest.raises(ValueError, match="staged"):
        w.run(job)
    assert not (cfg.run_directory / "results/result_record.json").exists()
    chk.rename(tmp_path / "missing.nc")
    with pytest.raises(ValueError, match="checkpoint"):
        w.prepare_job()
