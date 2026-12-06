"""Dynamic cross-correlation matrices from a production trajectory.

The matrix is the normalised covariance of Cα displacements,

    C[i, j] = <dr_i . dr_j> / sqrt(<|dr_i|^2> <|dr_j|^2>),

computed after removing overall rotation and translation. ProDy's
``calcCrossCorr`` takes normal modes rather than a trajectory, so the
trajectory form is computed here and checked against ProDy's mode-based
result over a full-rank PCA in the test suite.

Receptor residues are identical across every candidate for one target, so
the receptor matrices share an axis and can be differenced. That identity
is asserted rather than assumed: a mismatch makes a difference map
meaningless, so it is refused.
"""

import numpy as np

#: Residues whose Cα defines a matrix axis.
CALPHA = 'name CA'


def residue_labels(atoms):
    """Describe each selected Cα, in trajectory order."""
    return [
        {
            'chain': str(chain or ''),
            'resnum': int(number),
            'icode': str(icode or '').strip(),
            'resname': str(name or ''),
        }
        for chain, number, icode, name in zip(
            atoms.getChids(), atoms.getResnums(),
            atoms.getIcodes(), atoms.getResnames())
    ]


def label_key(label):
    return (label['chain'], label['resnum'], label['icode'],
            label['resname'])


def cross_correlation(coordsets):
    """Normalised covariance of displacements from the mean structure.

    ``coordsets`` has shape (frames, residues, 3) and must already be
    superposed.
    """
    coords = np.asarray(coordsets, dtype=np.float64)
    if coords.ndim != 3 or coords.shape[2] != 3:
        raise ValueError('expected coordinates shaped (frames, atoms, 3)')
    frames = coords.shape[0]
    if frames < 2:
        raise ValueError('a cross-correlation needs at least two frames')
    deviations = coords - coords.mean(axis=0)
    # <dr_i . dr_j> summed over x, y, z for every residue pair at once.
    covariance = np.einsum('fix,fjx->ij', deviations, deviations) / frames
    fluctuations = np.sqrt(np.diag(covariance))
    if not np.all(fluctuations > 0):
        raise ValueError(
            'a residue does not move in this trajectory, so its '
            'correlation is undefined')
    matrix = covariance / np.outer(fluctuations, fluctuations)
    matrix = (matrix + matrix.T) / 2
    np.fill_diagonal(matrix, 1.0)
    return np.clip(matrix, -1.0, 1.0)


def superpose(coordsets, reference=None):
    """Remove rigid-body motion, superposing every frame on a reference.

    Overall rotation and translation would otherwise dominate the
    covariance and make every residue pair look correlated.
    """
    import prody

    coords = np.array(coordsets, dtype=np.float64)
    target = np.asarray(coords[0] if reference is None else reference,
                        dtype=np.float64)
    for index, frame in enumerate(coords):
        transformation = prody.calcTransformation(frame, target)
        coords[index] = transformation.apply(frame)
    return coords


def selected_coordsets(structure_pdb, trajectory_dcd, selection, *,
                       discard=0):
    """Read the trajectory, keep the selected atoms, and superpose them."""
    import prody

    structure = prody.parsePDB(str(structure_pdb))
    if structure is None:
        raise RuntimeError(f'Could not parse {structure_pdb}')
    atoms = structure.select(selection)
    if atoms is None or atoms.numAtoms() < 2:
        raise RuntimeError(
            f'{structure_pdb} has fewer than two atoms matching '
            f'"{selection}"')
    if discard < 0:
        raise ValueError('discard must not be negative')

    frames = prody.parseDCD(str(trajectory_dcd)).getCoordsets()
    if frames.shape[1] != structure.numAtoms():
        raise RuntimeError(
            f'{trajectory_dcd} stores {frames.shape[1]} atoms but '
            f'{structure_pdb} describes {structure.numAtoms()}')
    if frames.shape[0] - discard < 2:
        raise RuntimeError(
            f'{trajectory_dcd} has {frames.shape[0]} frames; discarding '
            f'{discard} leaves too few to correlate')
    kept = frames[discard:][:, atoms.getIndices(), :]
    return superpose(kept), residue_labels(atoms)


def receptor_selection(receptor_chains):
    chains = ' '.join(sorted(receptor_chains))
    return f'{CALPHA} and chain {chains}'


def matrices_for_run(structure_pdb, trajectory_dcd, receptor_chains, *,
                     discard=0):
    """Return the complex and receptor matrices with their shared labels."""
    complex_coords, complex_labels = selected_coordsets(
        structure_pdb, trajectory_dcd, CALPHA, discard=discard)
    receptor_coords, receptor_labels_ = selected_coordsets(
        structure_pdb, trajectory_dcd, receptor_selection(receptor_chains),
        discard=discard)
    return {
        'complex': (cross_correlation(complex_coords), complex_labels),
        'receptor': (cross_correlation(receptor_coords), receptor_labels_),
    }, complex_coords.shape[0]


def require_matching_labels(labels_by_job):
    """Return the shared receptor axis, or refuse to compare.

    ``labels_by_job`` maps a job id to its receptor labels.
    """
    reference_id, reference = next(iter(labels_by_job.items()))
    keys = [label_key(label) for label in reference]
    for job_id, labels in labels_by_job.items():
        if [label_key(label) for label in labels] != keys:
            raise ValueError(
                f'Receptor residues differ between {reference_id} and '
                f'{job_id}; the candidates do not share a cross-correlation '
                'axis, so no difference map was written')
    return reference


def mean_matrix(matrices):
    stacked = np.stack([np.asarray(matrix) for matrix in matrices])
    return stacked.mean(axis=0)


def matrix_statistics(matrix):
    """Summarise a matrix by its off-diagonal correlations."""
    matrix = np.asarray(matrix)
    size = matrix.shape[0]
    off_diagonal = ~np.eye(size, dtype=bool)
    values = matrix[off_diagonal]
    absolute = np.abs(values)
    return {
        'residues': size,
        'mean_correlation': round(float(values.mean()), 6),
        'mean_absolute_correlation': round(float(absolute.mean()), 6),
        'fraction_above_0.5': round(float((absolute > 0.5).mean()), 6),
        'max_correlation': round(float(values.max()), 6),
        'min_correlation': round(float(values.min()), 6),
    }


def difference_statistics(matrix, reference):
    """Summarise how far one receptor map sits from the cohort reference."""
    delta = np.asarray(matrix) - np.asarray(reference)
    size = delta.shape[0]
    off_diagonal = ~np.eye(size, dtype=bool)
    values = np.abs(delta[off_diagonal])
    return {
        'mean_absolute_difference': round(float(values.mean()), 6),
        'max_absolute_difference': round(float(values.max()), 6),
    }
