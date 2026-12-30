"""Exercise planning separately from execution using installed metadata."""

import os
import sys

import pytest

pytest.importorskip("caddforge.host.conformance")
from caddforge.host import Requirements, readiness
from caddforge.host.conformance import Client


def test_planning_and_worker_profiles(tmp_path):
    client = Client(
        sys.executable, dict(os.environ, CADDFORGE_HOST_ROOT=str(tmp_path / "host"))
    )
    tools = {
        tool["id"]: tool
        for tool in client.call("catalog")["tools"]
        if tool["id"].startswith("fep/")
    }
    assert set(tools) == {"fep/rbfe", "fep/openfe-abfe-extend", "fep/openfe-abfe", "fep/openfe-rbfe-septop"}
    for key, tool in tools.items():
        requirements = Requirements.model_validate(tool["spec"]["requirements"])
        assert requirements.local and requirements.allocated == requirements.local
        assert (
            client.call("readiness", tool=key, target="allocated")["status"]
            == "unknown"
        )
        planner = client.call("readiness", tool=key, target="planning")
        engine = [
            check
            for check in planner["checks"]
            if check["requirement"]["name"] == "openfe"
        ]
        assert bool(engine) == (key in {"fep/rbfe", "fep/openfe-abfe-extend"})
        if key == "fep/openfe-abfe" and planner["status"] != "ready":
            assert planner["status"] == "blocked"
            assert any(c["requirement"]["name"] == "openmm" and c["status"] in {"missing","incompatible"} for c in planner["checks"])
        elif not engine:
            assert planner["status"] == "ready"
        else:
            assert engine[0]["requirement"]["versions"] == "==1.13.0"


def test_wrong_planner_and_compute_versions(tmp_path, monkeypatch):
    from cadd_fep.openfe_rbfe.tool import RbfeTool
    from cadd_fep.tool import OpenfeAbfeTool, OpenfeRbfeSeptopTool

    info = tmp_path / "openfe-1.12.0.dist-info"
    info.mkdir()
    (info / "METADATA").write_text(
        "Metadata-Version: 2.1\nName: openfe\nVersion: 1.12.0\n"
    )
    monkeypatch.syspath_prepend(str(tmp_path))
    monkeypatch.setenv("PATH", str(tmp_path))
    for tool in (RbfeTool, OpenfeAbfeTool, OpenfeRbfeSeptopTool):
        plan = tool.host_spec.requirements
        for target in ("local", "allocated", "planning"):
            report = readiness(plan, target, on_allocated_worker=target == "allocated")
            if target == "planning" and tool is not RbfeTool:
                if tool is OpenfeAbfeTool and report.status == "blocked":
                    assert any(c.requirement.name=="openmm" and c.status in {"missing","incompatible"} for c in report.checks)
                else:
                    assert report.status == "ready"
                continue
            assert report.status == "blocked"
            assert any(
                item.requirement.name == "openfe" and item.status == "incompatible"
                for item in report.checks
            )


def test_missing_charge_tools_do_not_block_planning(tmp_path, monkeypatch):
    from cadd_fep.openfe_rbfe.tool import RbfeTool
    from cadd_fep.tool import OpenfeAbfeTool, OpenfeRbfeSeptopTool

    monkeypatch.setenv("PATH", str(tmp_path))
    for tool in (RbfeTool, OpenfeAbfeTool, OpenfeRbfeSeptopTool):
        plan = tool.host_spec.requirements
        assert not {"antechamber", "sqm"}.intersection(c.name for c in plan.planning)
        report = readiness(plan, "local")
        assert {"antechamber", "sqm"} <= {
            c.requirement.name for c in report.checks if c.status == "missing"
        }
