"""One explicit-solvent simulation of one candidate complex, resumably.

OpenMM is imported lazily inside the functions that need it, so the rest of
the package stays importable where OpenMM is absent and the dependency
check can report a clear message first.

The solvated system is written once and reread on every resume: water
placement is random, so re-solvating would produce a different particle
count and silently invalidate the saved checkpoint.
"""

import time
from pathlib import Path

from ..fileio import atomic_json, atomic_path
from .models import (FORCE_FIELD_FILES, PROTOCOL_ID, SOLVENT_RESIDUES,
                     WATER_MODEL)

#: Run states. Anything but ``done`` may be continued from the checkpoint.
RESERVED, MINIMIZED, EQUILIBRATED, RUNNING = (
    'reserved', 'minimized', 'equilibrated', 'running')
DONE, INCOMPLETE, FAILED = 'done', 'incomplete', 'error'
RESUMABLE = (MINIMIZED, EQUILIBRATED, RUNNING, INCOMPLETE)


def solute_indices(topology):
    """Index every atom that is not solvent, in topology order."""
    return [atom.index for atom in topology.atoms()
            if atom.residue.name not in SOLVENT_RESIDUES]


def force_field():
    from openmm import app
    return app.ForceField(*FORCE_FIELD_FILES)


def build_solvated_system(job, config, files):
    """Solvate once and publish the starting system and trajectory subset."""
    from openmm import app, unit

    files = dict(files)
    if Path(files['start_pdb']).is_file():
        return app.PDBFile(str(files['start_pdb']))

    pdb = app.PDBFile(str(job.complex_pdb))
    modeller = app.Modeller(pdb.topology, pdb.positions)
    modeller.addSolvent(
        force_field(), model=WATER_MODEL,
        padding=config.padding_nm * unit.nanometer,
        ionicStrength=config.ionic_strength_m * unit.molar,
        neutralize=True)

    subset = solute_indices(modeller.topology)
    if not subset:
        raise RuntimeError(f'{job.complex_pdb} contains no solute atoms')
    with atomic_path(files['start_pdb']) as temporary:
        with temporary.open('w', encoding='utf-8') as handle:
            app.PDBFile.writeFile(modeller.topology, modeller.positions,
                                  handle, keepIds=True)
    _write_subset_pdb(modeller, subset, files['trajectory_atoms'])
    return app.PDBFile(str(files['start_pdb']))


def _write_subset_pdb(source, subset, path):
    """Write the trajectory's own atoms, in the order the DCD stores them."""
    from openmm import app

    keep = app.Modeller(source.topology, source.positions)
    chosen = set(subset)
    keep.delete([atom for atom in keep.topology.atoms()
                 if atom.index not in chosen])
    with atomic_path(path) as temporary:
        with temporary.open('w', encoding='utf-8') as handle:
            app.PDBFile.writeFile(keep.topology, keep.positions, handle,
                                  keepIds=True)


def build_simulation(start, config, files, platform_info):
    """Create the NPT simulation for an already solvated system."""
    import openmm as mm
    from openmm import app, unit

    platform, properties, _ = platform_info
    system = force_field().createSystem(
        start.topology,
        nonbondedMethod=app.PME,
        nonbondedCutoff=config.nonbonded_cutoff_nm * unit.nanometer,
        constraints=app.HBonds,
        rigidWater=True,
        hydrogenMass=config.hydrogen_mass_amu * unit.amu)
    system.addForce(mm.MonteCarloBarostat(
        config.pressure_bar * unit.bar,
        config.temperature_k * unit.kelvin, 100))
    integrator = mm.LangevinMiddleIntegrator(
        config.temperature_k * unit.kelvin,
        config.friction_per_ps / unit.picosecond,
        config.timestep_fs * unit.femtoseconds)
    integrator.setRandomNumberSeed(config.seed)
    simulation = app.Simulation(start.topology, system, integrator,
                                platform, properties)
    simulation.context.setPositions(start.positions)
    return simulation


def _add_reporters(simulation, config, files, subset, *, appending):
    from openmm import app

    simulation.reporters.append(app.DCDReporter(
        str(files['trajectory']), config.steps_per_frame,
        append=appending, enforcePeriodicBox=False, atomSubset=subset))
    # Logged per frame, so the mean temperature in the summary is measured
    # over the same sampling the matrices are computed from.
    simulation.reporters.append(app.StateDataReporter(
        str(files['log']), config.steps_per_frame, step=True, time=True,
        potentialEnergy=True, temperature=True, volume=True, density=True,
        speed=True, append=appending))


def trajectory_frames(path):
    """Count frames already written, or zero when nothing is there."""
    import prody

    path = Path(path)
    if not path.is_file() or path.stat().st_size == 0:
        return 0
    handle = prody.DCDFile(str(path))
    try:
        return handle.numFrames()
    finally:
        handle.close()


def truncate_trajectory(path, frames):
    """Drop frames written after the last checkpoint.

    A killed run can leave frames the checkpoint does not know about.
    Appending to those would place a gap in the middle of the trajectory
    and quietly corrupt every correlation computed from it.
    """
    import prody

    present = trajectory_frames(path)
    if present <= frames:
        return present
    ensemble = prody.parseDCD(str(path))
    # The temporary name keeps the .dcd suffix: ProDy appends one otherwise.
    temporary = path.with_name(path.name + '.truncating.dcd')
    try:
        prody.writeDCD(str(temporary), ensemble[:frames])
        temporary.replace(path)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    return frames


def run_simulation(job, config, files, platform_info, state, *,
                   deadline=None, announce=None):
    """Advance one candidate as far as the deadline allows.

    Returns the updated state mapping. ``status`` is ``done`` only when the
    full production target has been written.
    """
    from openmm import unit

    state = dict(state)
    files = dict(files)
    Path(files['state']).parent.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()

    start = build_solvated_system(job, config, files)
    subset = solute_indices(start.topology)
    simulation = build_simulation(start, config, files, platform_info)
    state.setdefault('solvated_atoms', start.topology.getNumAtoms())
    state.setdefault('trajectory_atoms', len(subset))

    resuming = (state.get('status') in RESUMABLE
                and Path(files['checkpoint']).is_file())
    if resuming:
        simulation.loadCheckpoint(str(files['checkpoint']))
    else:
        state.update(production_steps_done=0, equilibration_steps_done=0)
        simulation.minimizeEnergy()
        simulation.context.setVelocitiesToTemperature(
            config.temperature_k * unit.kelvin, config.seed)
        state['status'] = MINIMIZED
        _save(simulation, files, state)

    def expired():
        return deadline is not None and time.monotonic() >= deadline

    # Equilibration writes no frames; its only product is the checkpoint.
    done = state.get('equilibration_steps_done', 0)
    while done < config.equilibration_steps:
        if expired():
            return _finish(state, INCOMPLETE, started, files, simulation)
        chunk = min(config.steps_per_checkpoint,
                    config.equilibration_steps - done)
        simulation.step(chunk)
        done += chunk
        state.update(equilibration_steps_done=done, status=RUNNING)
        _save(simulation, files, state)
    state['status'] = EQUILIBRATED

    produced = state.get('production_steps_done', 0)
    frames = truncate_trajectory(files['trajectory'],
                                 produced // config.steps_per_frame)
    state['frames'] = frames
    _add_reporters(simulation, config, files, subset,
                   appending=frames > 0)
    if announce:
        announce(f'{job.job_id}: {config.nanoseconds(produced):.3f} of '
                 f'{config.production_ns:g} ns produced')

    while produced < config.production_steps:
        if expired():
            return _finish(state, INCOMPLETE, started, files, simulation)
        chunk = min(config.steps_per_checkpoint,
                    config.production_steps - produced)
        simulation.step(chunk)
        produced += chunk
        state.update(production_steps_done=produced, status=RUNNING,
                     frames=produced // config.steps_per_frame)
        _save(simulation, files, state)
    return _finish(state, DONE, started, files, simulation)


def _save(simulation, files, state):
    simulation.saveCheckpoint(str(files['checkpoint']))
    atomic_json(files['state'], state)


def _finish(state, status, started, files, simulation):
    state['status'] = status
    state['wall_seconds'] = round(
        state.get('wall_seconds', 0.0) + time.monotonic() - started, 3)
    _save(simulation, files, state)
    return state


def initial_state(job, config, platform_info, complex_sha256):
    """Describe a run before it starts, for the refusal and resume checks."""
    import openmm as mm

    _, _, device = platform_info
    return {
        'job_id': job.job_id,
        'site': job.site,
        'sample': job.sample,
        'status': RESERVED,
        'protocol_id': PROTOCOL_ID,
        'signature': config.signature(),
        'complex_pdb': str(job.complex_pdb),
        'complex_sha256': complex_sha256,
        'platform': platform_info[0].getName(),
        'device': device,
        'precision': config.precision,
        'openmm_version': mm.version.short_version,
        'equilibration_steps_done': 0,
        'production_steps_done': 0,
        'frames': 0,
        'wall_seconds': 0.0,
        'error': '',
    }
