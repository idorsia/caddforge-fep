"""Private, isolated CPU exercise of native and observed execution mechanics."""
from __future__ import annotations

import json
import sys
from pathlib import Path
from contextlib import nullcontext


def run() -> None:
    """Publish evidence only after a deterministic native/observed comparison."""
    import openmm as mm
    from openmm import unit
    from gufe import Context, ProtocolUnit
    from openmmtools import cache, mcmc, states
    from openmmtools.multistate import MultiStateSampler, MultiStateReporter
    observer = sys.modules["caddforge_abfe_observer"]
    results = []
    from openfe.protocols.openmm_afe import AbsoluteBindingProtocol
    settings = AbsoluteBindingProtocol.default_settings()
    settings.protocol_repeats = 3
    protocol = AbsoluteBindingProtocol(settings=settings)

    class ProbeSolventSimUnit(ProtocolUnit):
        simtype = "solvent"

        def _execute(self, ctx, **inputs):
            system = mm.System()
            system.addParticle(12)
            force = mm.CustomExternalForce("100*(x*x+y*y+z*z)")
            force.addParticle(0, [])
            system.addForce(force)
            system.addForce(mm.AndersenThermostat(300 * unit.kelvin, 0 / unit.picosecond))
            thermo = states.ThermodynamicState(system, 300 * unit.kelvin)
            sample = states.SamplerState(positions=[[0.1, 0.2, 0.3]] * unit.nanometer,
                velocities=[[0.03, 0.02, 0.01]] * unit.nanometer / unit.picosecond)
            sampler = MultiStateSampler(mcmc_moves=mcmc.IntegratorMove(
                mm.VerletIntegrator(.001 * unit.picosecond), n_steps=5), online_analysis_interval=None)
            platform = mm.Platform.getPlatformByName("Reference")
            sampler.energy_context_cache = cache.ContextCache(platform=platform)
            sampler.sampler_context_cache = cache.ContextCache(platform=platform)
            reporter = MultiStateReporter(ctx.shared / "data.nc", checkpoint_interval=1)
            try:
                sampler.create([thermo], [sample], storage=reporter)
                sampler.equilibrate(1)
                sampler.extend(3)
                results.append((sampler.iteration, sampler.sampler_states[0].positions.value_in_unit(unit.nanometer).tolist()))
            finally:
                reporter.close()
                sampler.energy_context_cache.empty()
                sampler.sampler_context_cache.empty()
            return {"iterations": sampler.iteration}

    original = (ProtocolUnit.execute, MultiStateSampler._update_timing)
    for enabled in (False, True):
        directory = Path(str(enabled)).resolve()
        directory.mkdir()
        writer = observer.EngineTelemetry(Path("events"), "probe", 0)
        with observer.observe_openfe(writer) if enabled else nullcontext():
            result = ProbeSolventSimUnit(protocol=protocol, repeat_id=1).execute(
                context=Context(shared=directory, scratch=directory), raise_error=True)
            assert result.ok()
        assert (ProtocolUnit.execute, MultiStateSampler._update_timing) == original
    assert len(results) == 2 and results[0] == results[1]
    events = [json.loads(line) for line in Path("events").read_text().splitlines()]
    samples = [e for e in events if e["kind"] == "sample"]
    assert any(e["current"] == 3 and e["total"] == 3 and e["elapsed_seconds"] > 0 for e in samples)
    assert any(e["kind"] == "stage" and "repeat 1/3" in e["stage"] for e in events)


if __name__ == "__main__":
    try:
        run()
        result = {"status": "passed"}
    except AssertionError:
        result = {"status": "incompatible", "reason": "Native/observed mechanics differ"}
    except Exception as exc:
        result = {"status": "inconclusive", "reason": str(exc)}
    print("CADDFORGE_PROBE=" + json.dumps(result), flush=True)
