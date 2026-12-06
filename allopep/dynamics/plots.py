"""Cross-correlation heatmaps.

Correlations are signed and bounded, so the colour scale is diverging and
fixed to the full range: an autoscaled map would make a weakly coupled
candidate look as structured as a strongly coupled one.
"""

from ..fileio import atomic_path
from .dccm import label_key

#: Fixed limits, in correlation units.
LIMIT = 1.0
DIFFERENCE_LIMIT = 0.5


def pyplot():
    """Import pyplot with a headless backend, before any figure is made."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    return plt


def _figure(matrix, labels, title, *, limit, colormap, bar_label):
    plt = pyplot()

    size = max(4.0, min(12.0, 0.04 * len(labels) + 3.5))
    figure, axes = plt.subplots(figsize=(size + 1.2, size), dpi=150)
    image = axes.imshow(matrix, origin='lower', cmap=colormap,
                        vmin=-limit, vmax=limit, interpolation='nearest')
    axes.set_title(title, fontsize=10)
    axes.set_xlabel('residue index')
    axes.set_ylabel('residue index')

    # Mark chain boundaries so the peptide block is identifiable at a glance.
    boundaries, previous = [], None
    for index, label in enumerate(labels):
        if previous is not None and label['chain'] != previous:
            boundaries.append(index - 0.5)
        previous = label['chain']
    for boundary in boundaries:
        axes.axhline(boundary, color='black', linewidth=0.6, alpha=0.6)
        axes.axvline(boundary, color='black', linewidth=0.6, alpha=0.6)

    bar = figure.colorbar(image, ax=axes, fraction=0.046, pad=0.04)
    bar.set_label(bar_label)
    figure.tight_layout()
    return figure


def write_heatmap(path, matrix, labels, title):
    """Publish a correlation heatmap in the −1…1 range."""
    plt = pyplot()
    figure = _figure(matrix, labels, title, limit=LIMIT, colormap='RdBu_r',
                     bar_label='correlation')
    try:
        with atomic_path(path) as temporary:
            figure.savefig(temporary, format='png')
    finally:
        plt.close(figure)
    return path


def write_difference_heatmap(path, matrix, labels, title,
                             limit=DIFFERENCE_LIMIT):
    """Publish a difference heatmap on a narrower, still fixed, scale."""
    plt = pyplot()
    figure = _figure(matrix, labels, title, limit=limit, colormap='PuOr_r',
                     bar_label='correlation difference')
    try:
        with atomic_path(path) as temporary:
            figure.savefig(temporary, format='png')
    finally:
        plt.close(figure)
    return path


def axis_rows(labels):
    """Flatten the shared axis for the residue CSV."""
    return [
        {'index': index, 'chain': chain, 'resnum': resnum,
         'icode': icode, 'resname': resname}
        for index, (chain, resnum, icode, resname) in enumerate(
            label_key(label) for label in labels)
    ]
