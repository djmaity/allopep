"""Repository anchors and the output directory layout.

Keep this module dependency-free apart from the standard library: it is
imported from the ``gaps`` and ``PepGLAD`` environments as well as from
``allopep``.
"""

import re
from dataclasses import dataclass
from pathlib import Path

PACKAGE_DIR = Path(__file__).resolve().parent
REPO_ROOT = PACKAGE_DIR.parent
OUTPUT_BASE = Path('output')

_VALIDATION_SUFFIXES = ('.csv', '.jsonl', '_manifest.json')


@dataclass(frozen=True)
class OutputLayout:
    """Every path AlloPep writes for one input structure.

    Names are derived here and nowhere else, so renaming an artifact is a
    single edit. Site numbers start at 1.
    """

    root: Path
    prefix: str

    @classmethod
    def for_input(cls, pdb_file, base=OUTPUT_BASE):
        prefix = Path(pdb_file).stem
        return cls(Path(base) / f'{prefix}_output', prefix)

    @classmethod
    def at(cls, root, prefix):
        """Adopt an existing output directory, as the resume paths do."""
        return cls(Path(root), prefix)

    def resolved(self):
        return OutputLayout(self.root.resolve(), self.prefix)

    # Files directly under the output directory.

    @property
    def input_pdb(self):
        return self.root / f'{self.prefix}.pdb'

    @property
    def gaps_scores(self):
        return self.root / f'{self.prefix}_GAPS_scores.json'

    @property
    def gaps_output_pdb(self):
        return self.root / f'{self.prefix}_GAPS_output.pdb'

    @property
    def sampling_summary(self):
        return self.root / f'{self.prefix}_sampling_summary.json'

    @property
    def peptides_csv(self):
        return self.root / f'{self.prefix}_peptides.csv'

    @property
    def lock_file(self):
        return self.root / '.sampling.lock'

    @property
    def md_lock_file(self):
        return self.root / '.md.lock'

    # Directories.

    @property
    def sites_dir(self):
        return self.root / f'{self.prefix}_allosteric_sites'

    @property
    def designs_dir(self):
        return self.root / f'{self.prefix}_PepGLAD_outputs'

    @property
    def valid_complexes_dir(self):
        return self.root / f'{self.prefix}_valid_complexes'

    @property
    def score_dir(self):
        return self.root / f'{self.prefix}_vina_score'

    @property
    def md_dir(self):
        return self.root / f'{self.prefix}_md'

    @property
    def dccm_dir(self):
        return self.root / f'{self.prefix}_dccm'

    # Per-site and per-round paths.

    def pocket_file(self, site):
        return self.sites_dir / f'{self.prefix}_allosteric_site_{site}.json'

    def site_dir(self, site):
        return (self.designs_dir
                / f'{self.prefix}_allosteric_site_{site}_codesign')

    def round_dir(self, site, index):
        return self.site_dir(site) / f'round_{index:06d}'

    def valid_complex_file(self, site, sample):
        return (self.valid_complexes_dir / f'site_{site}'
                / f'{self.prefix}_site_{site}_peptide_{sample}.pdb')

    # Molecular dynamics and cross-correlation paths. One run directory per
    # candidate holds the trajectory and its resume state; the matrices and
    # plots are published separately so a trajectory can be discarded without
    # losing the analysis.

    def candidate_stem(self, site, sample):
        return f'site_{site}_peptide_{sample}'

    def md_run_dir(self, site, sample):
        return self.md_dir / self.candidate_stem(site, sample)

    def md_run_files(self, site, sample):
        """Name every file one simulation owns, keyed by role."""
        directory = self.md_run_dir(site, sample)
        return {
            'start_pdb': directory / 'complex_start.pdb',
            'trajectory': directory / 'trajectory.dcd',
            'trajectory_atoms': directory / 'trajectory_atoms.pdb',
            'checkpoint': directory / 'state.chk',
            'log': directory / 'md.log',
            'state': directory / 'run.json',
        }

    def dccm_file(self, site, sample, kind):
        stem = f'{self.prefix}_{self.candidate_stem(site, sample)}_dccm_{kind}'
        return self.dccm_dir / f'{stem}.npy'

    def dccm_plot(self, site, sample, kind):
        return self.dccm_file(site, sample, kind).with_suffix('.png')

    def site_number(self, path):
        """Recover a site number from a design or pocket path, or None."""
        pattern = re.compile(
            rf'^{re.escape(self.prefix)}_allosteric_site_([1-9]\d*)'
            r'(?:_codesign|\.json)$')
        match = pattern.fullmatch(Path(path).name)
        return int(match.group(1)) if match else None

    # Reports. The same three validation reports are written both into
    # the score directory and into each sampling round directory.

    def validation_reports(self, directory):
        return tuple(
            Path(directory) / f'{self.prefix}_pepglad_validation{suffix}'
            for suffix in _VALIDATION_SUFFIXES)

    @property
    def vina_manifest(self):
        return self.score_dir / f'{self.prefix}_vina_manifest.csv'

    @property
    def vina_results(self):
        return self.score_dir / f'{self.prefix}_vina_results.csv'

    @property
    def vina_ranked(self):
        return self.score_dir / f'{self.prefix}_vina_ranked.csv'

    @property
    def md_manifest(self):
        return self.md_dir / f'{self.prefix}_md_manifest.csv'

    @property
    def md_summary(self):
        return self.md_dir / f'{self.prefix}_md_summary.csv'

    @property
    def dccm_summary(self):
        return self.dccm_dir / f'{self.prefix}_dccm_summary.csv'

    @property
    def dccm_residues(self):
        return self.dccm_dir / f'{self.prefix}_dccm_residues.csv'

    @property
    def dccm_mean(self):
        return self.dccm_dir / f'{self.prefix}_dccm_receptor_mean.npy'

    @property
    def dccm_mean_plot(self):
        return self.dccm_mean.with_suffix('.png')

    # PyMOL session stems; the session and its script share a stem.

    @property
    def site_session_stem(self):
        return f'{self.prefix}_allosteric_site'

    @property
    def aligned_session_stem(self):
        return f'{self.prefix}_pepglad_aligned'
