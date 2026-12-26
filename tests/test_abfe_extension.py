"""Engine-free validation and independent unequal-count MBAR check."""

from dataclasses import replace
import numpy as np
import pytest
from cadd_fep.abfe_extension.analysis import Segment, cycle, fit, read_segment
from cadd_fep.abfe_extension.workflow import ExtensionConfig


@pytest.mark.parametrize("ids", [[], [True], [1.0], [0, 2], [2, 1], [0, 0], [-1]])
def test_invalid_selection(ids):
    fields = ExtensionConfig.example_dict()
    ExtensionConfig.model_validate(fields)
    with pytest.raises(ValueError):
        ExtensionConfig.model_validate({**fields, "state_ids": ids})


def test_cycle_preserves_other_repeats():
    legs = {
        "solvent": {"1": {"estimate": 2}, "2": {"estimate": 6}},
        "complex": {
            "1": {"estimate": 8, "correction": -2},
            "2": {"estimate": 7, "correction": -1},
        },
    }
    result = cycle(legs, "complex", "2", 11)
    assert result["binding_kcal_mol"] == 4 - (6 + 10) / 2
    assert result["repeat_counts"] == {"solvent": 2, "complex": 2}
    assert legs["complex"]["2"]["estimate"] == 7


def test_column_map():
    class Reporter:
        def read_energies(self):
            return (
                np.array([[[1, 2], [3, 4]]]),
                np.ones((1, 2, 2)),
                np.array([[[5], [6]]]),
            )

        def read_replica_thermodynamic_states(self):
            return np.array([[1, 0]])

    segment = read_segment(Reporter(), [1, 2, 0], "line", "child")
    assert segment.energies.tolist() == [[[5, 1, 2], [6, 3, 4]]]
    assert segment.generating.tolist() == [[2, 1]]


def test_unequal_mbar():
    pytest.importorskip("pymbar")
    rng = np.random.default_rng(42)
    a = Segment(
        "line", "parent", rng.normal(size=(8, 3, 3)), np.tile([2, 0, 1], (8, 1))
    )
    b = Segment("line", "child", rng.normal(size=(5, 2, 3)), np.tile([1, 2], (5, 1)))
    u = np.vstack([a.energies.reshape(-1, 3), b.energies.reshape(-1, 3)])
    n = np.array([8, 13, 13])
    f = np.zeros(3)
    for _ in range(100):
        denominator = np.exp(f - u) @ n
        f = -np.log(np.exp(-u).T @ (1 / denominator))
        f -= f[0]
    estimate = fit([a, b], 0.6, (0, 2))
    assert estimate["N_k"] == n.tolist()
    assert estimate["delta_kcal_mol"] == pytest.approx(0.6 * f[2], abs=1e-8)
    for bad in (
        a,
        replace(b, lineage="other"),
        replace(b, energies=b.energies[:, :, :2]),
        replace(b, energies=b.energies * np.nan),
    ):
        with pytest.raises(ValueError):
            fit([a, bad], 0.6, (0, 2))


def test_missing_sampled_column_and_disconnected_fit():
    class BadReporter:
        def read_energies(self):
            return np.zeros((1, 2, 1)), np.ones((1, 2, 1)), np.zeros((1, 2, 3))

    with pytest.raises(ValueError, match="walker"):
        read_segment(BadReporter(), [0, 1, 2, 3], "line", "bad")
    pytest.importorskip("pymbar")
    bad = Segment(
        "line",
        "parent",
        np.tile([[0.0, 1000.0], [1000.0, 0.0]], (4, 1, 1)),
        np.tile([0, 1], (4, 1)),
    )
    with pytest.raises(ValueError, match="Disconnected"):
        fit([bad], 0.59616, (0, 1))


def test_launched_pack(tmp_path):
    from caddforge.core.job import Job
    from cadd_fep.abfe_extension.lineage import check_launch

    job = Job("one", "openfe-abfe", backend="slurm")
    pack = tmp_path / "pack"
    with pytest.raises(ValueError, match="launch pack"):
        check_launch(job, pack, {"pack_sha256": "abc"})
    job.metadata["slurm_env_pack"] = {"path": str(pack), "sha256": "different"}
    with pytest.raises(ValueError, match="launch pack"):
        check_launch(job, pack, {"pack_sha256": "abc"})


def test_default_destination_under_parent_workdir(tmp_path, monkeypatch):
    from caddforge.core.job import Job, JobStatus
    from caddforge.core.result import Result
    from cadd_fep.abfe_extension import lineage, workflow

    root = tmp_path / "parent"
    external = tmp_path / "external"
    parent = Job(
        "test",
        "openfe-abfe",
        status=JobStatus.COMPLETED,
        run_directory=root,
        metadata={"section": "fep", "attempt_id": "abc"},
    )
    Result(
        parent.id,
        parent.tool_name,
        parent.status,
        paths={"quickrun_workdir": external},
        extra={"execution_attempt": "abc"},
    ).save(root / "results/result_record.json")
    (root / "execution_attempt.json").write_text(
        '{"job_id":"test","attempt_id":"abc","phase":"terminal","status":"COMPLETED"}'
    )
    monkeypatch.setattr(lineage, "get_job", lambda *a, **k: parent)
    monkeypatch.setattr(workflow, "default_run_directory", lambda *a: external / "new")
    cfg = ExtensionConfig.model_validate(
        {
            **ExtensionConfig.example_dict(),
            "run_directory": None,
            "parent_job_id": "test",
        }
    )
    with pytest.raises(ValueError, match="quickrun"):
        workflow.ExtensionWorkflow(cfg).prepare_job()
    assert not external.exists()
