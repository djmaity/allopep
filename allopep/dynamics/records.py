"""Report fields and trajectory diagnostics.

The manifest records what was simulated; the summary records how the run
behaved. The summary carries the diagnostics that decide whether a matrix
means anything: a peptide that leaves its site still produces a complete
trajectory and a perfectly plausible heatmap, so dissociation is reported
next to every run rather than left for a reader to notice.
"""

import numpy as np

from .models import FORCE_FIELD_FILES, PROTOCOL_ID, WATER_MODEL

MANIFEST_FIELDS = (
    'id', 'site', 'sample', 'vina_rank', 'peptide_sequence',
    'complex_pdb', 'complex_sha256', 'protocol_id', 'signature',
    'force_field', 'water_model', 'peptide_chain', 'receptor_chains',
    'production_ns', 'equilibration_ns', 'timestep_fs',
    'hydrogen_mass_amu', 'temperature_k', 'pressure_bar', 'padding_nm',
    'ionic_strength_m', 'nonbonded_cutoff_nm', 'frame_interval_ps', 'seed',
    'platform', 'device', 'precision', 'openmm_version',
    'solvated_atoms', 'trajectory_atoms', 'trajectory',
)

SUMMARY_FIELDS = (
    'id', 'site', 'sample', 'vina_rank', 'status', 'error',
    'production_ns_completed', 'production_ns_requested', 'frames',
    'wall_seconds', 'ns_per_day', 'mean_temperature_k',
    'receptor_ca_rmsd_mean_a', 'receptor_ca_rmsd_final_a',
    'peptide_rmsd_final_a', 'peptide_com_drift_a',
    'interface_contacts_first', 'interface_contacts_last',
    'peptide_dissociated', 'trajectory', 'log',
)

DCCM_FIELDS = (
    'id', 'site', 'sample', 'vina_rank', 'kind', 'status', 'error',
    'residues', 'frames_used', 'frames_discarded', 'discard_ns',
    'mean_correlation', 'mean_absolute_correlation', 'fraction_above_0.5',
    'max_correlation', 'min_correlation',
    'mean_absolute_difference', 'max_absolute_difference',
    'matrix', 'plot', 'difference_matrix', 'difference_plot',
)

#: Heavy-atom distance defining an interface contact, in angstroms.
CONTACT_CUTOFF_A = 5.0

#: A peptide whose contacts vanish is no longer describing its complex.
DISSOCIATION_CONTACTS = 1


def manifest_row(job, config, state, files):
    return {
        'id': job.job_id,
        'site': job.site,
        'sample': job.sample,
        'vina_rank': job.vina_rank,
        'peptide_sequence': job.peptide_sequence,
        'complex_pdb': str(job.complex_pdb),
        'complex_sha256': state.get('complex_sha256', ''),
        'protocol_id': PROTOCOL_ID,
        'signature': config.signature(),
        'force_field': ';'.join(FORCE_FIELD_FILES),
        'water_model': WATER_MODEL,
        'peptide_chain': job.peptide_chain,
        'receptor_chains': ';'.join(job.receptor_chains),
        'production_ns': config.production_ns,
        'equilibration_ns': config.equilibration_ns,
        'timestep_fs': config.timestep_fs,
        'hydrogen_mass_amu': config.hydrogen_mass_amu,
        'temperature_k': config.temperature_k,
        'pressure_bar': config.pressure_bar,
        'padding_nm': config.padding_nm,
        'ionic_strength_m': config.ionic_strength_m,
        'nonbonded_cutoff_nm': config.nonbonded_cutoff_nm,
        'frame_interval_ps': config.frame_interval_ps,
        'seed': config.seed,
        'platform': state.get('platform', ''),
        'device': state.get('device', ''),
        'precision': config.precision,
        'openmm_version': state.get('openmm_version', ''),
        'solvated_atoms': state.get('solvated_atoms', ''),
        'trajectory_atoms': state.get('trajectory_atoms', ''),
        'trajectory': str(files['trajectory']),
    }


def summary_row(job, config, state, files, diagnostics):
    completed = config.nanoseconds(state.get('production_steps_done', 0))
    wall = state.get('wall_seconds', 0.0) or 0.0
    row = {
        'id': job.job_id,
        'site': job.site,
        'sample': job.sample,
        'vina_rank': job.vina_rank,
        'status': state.get('status', ''),
        'error': state.get('error', ''),
        'production_ns_completed': round(completed, 4),
        'production_ns_requested': config.production_ns,
        'frames': state.get('frames', 0),
        'wall_seconds': round(wall, 1),
        'ns_per_day': (round(completed / wall * 86400, 1) if wall else ''),
        'trajectory': str(files['trajectory']),
        'log': str(files['log']),
    }
    row.update({field: '' for field in (
        'mean_temperature_k', 'receptor_ca_rmsd_mean_a',
        'receptor_ca_rmsd_final_a', 'peptide_rmsd_final_a',
        'peptide_com_drift_a', 'interface_contacts_first',
        'interface_contacts_last', 'peptide_dissociated')})
    row.update(diagnostics or {})
    return row


def mean_temperature(log_file):
    """Average the reported temperature, or '' when nothing was logged."""
    import csv
    from pathlib import Path

    path = Path(log_file)
    if not path.is_file():
        return ''
    with path.open(newline='', encoding='utf-8') as handle:
        rows = list(csv.DictReader(handle))
    column = next((name for name in (rows[0] if rows else {})
                   if name and 'Temperature' in name), None)
    if not column:
        return ''
    values = []
    for row in rows:
        try:
            values.append(float(row[column]))
        except (TypeError, ValueError):
            continue
    return round(sum(values) / len(values), 2) if values else ''


def _rmsd(coords, reference):
    difference = np.asarray(coords) - np.asarray(reference)
    return float(np.sqrt((difference ** 2).sum(axis=-1).mean()))


def trajectory_diagnostics(structure_pdb, trajectory_dcd, job):
    """Measure whether the simulated complex stayed a complex.

    Returns a mapping of summary fields. Raises only on unreadable input;
    a short trajectory yields what it can.
    """
    import prody

    from .dccm import CALPHA

    structure = prody.parsePDB(str(structure_pdb))
    if structure is None:
        raise RuntimeError(f'Could not parse {structure_pdb}')
    frames = prody.parseDCD(str(trajectory_dcd)).getCoordsets()
    if frames.shape[0] < 1:
        return {}

    chains = ' '.join(sorted(job.receptor_chains))
    receptor_ca = structure.select(f'{CALPHA} and chain {chains}')
    peptide = structure.select(
        f'noh and chain {job.peptide_chain}')
    receptor_heavy = structure.select(f'noh and chain {chains}')
    if receptor_ca is None or peptide is None or receptor_heavy is None:
        raise RuntimeError(
            f'{structure_pdb} does not contain receptor chains '
            f'{chains} and peptide chain {job.peptide_chain}')

    # The receptor defines the frame of reference: peptide motion is only
    # meaningful relative to the protein it is supposed to be bound to.
    receptor_index = receptor_ca.getIndices()
    transformed = _align_all(frames, receptor_index)
    receptor_ca_coords = transformed[:, receptor_index, :]
    rmsd_values = [_rmsd(frame, receptor_ca_coords[0])
                   for frame in receptor_ca_coords]

    peptide_coords = transformed[:, peptide.getIndices(), :]
    receptor_coords = transformed[:, receptor_heavy.getIndices(), :]
    first_contacts = _contacts(peptide_coords[0], receptor_coords[0])
    last_contacts = _contacts(peptide_coords[-1], receptor_coords[-1])
    drift = float(np.linalg.norm(peptide_coords[-1].mean(axis=0)
                                 - peptide_coords[0].mean(axis=0)))
    return {
        'receptor_ca_rmsd_mean_a': round(float(np.mean(rmsd_values)), 3),
        'receptor_ca_rmsd_final_a': round(rmsd_values[-1], 3),
        'peptide_rmsd_final_a': round(
            _rmsd(peptide_coords[-1], peptide_coords[0]), 3),
        'peptide_com_drift_a': round(drift, 3),
        'interface_contacts_first': first_contacts,
        'interface_contacts_last': last_contacts,
        'peptide_dissociated': last_contacts < DISSOCIATION_CONTACTS,
    }


def _align_all(frames, reference_index):
    """Superpose whole frames using only the receptor for the fit."""
    import prody

    coords = np.array(frames, dtype=np.float64)
    target = coords[0][reference_index]
    for index, frame in enumerate(coords):
        transformation = prody.calcTransformation(
            frame[reference_index], target)
        coords[index] = transformation.apply(frame)
    return coords


def _contacts(peptide_coords, receptor_coords, cutoff=CONTACT_CUTOFF_A):
    """Count peptide heavy atoms within the cutoff of the receptor."""
    peptide = np.asarray(peptide_coords)
    receptor = np.asarray(receptor_coords)
    close = 0
    # Chunked so a large receptor does not need a full pairwise matrix.
    for start in range(0, len(peptide), 64):
        block = peptide[start:start + 64]
        distances = np.linalg.norm(
            block[:, None, :] - receptor[None, :, :], axis=-1)
        close += int((distances.min(axis=1) <= cutoff).sum())
    return close
