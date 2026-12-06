"""Simulation settings and per-candidate job identity.

Settings are frozen and validated on construction, so an impossible
protocol is refused before any GPU time is spent rather than discovered in
a half-finished trajectory. Every field enters the resume signature: a
trajectory may only be continued under the protocol that produced it.
"""

import hashlib
import json
from dataclasses import asdict, dataclass, replace
from pathlib import Path

#: Atom selections kept out of the trajectory subset.
SOLVENT_RESIDUES = ('HOH', 'WAT', 'NA', 'CL', 'K', 'MG', 'CA', 'ZN')

PROTOCOL_ID = 'charmm36_tip3p_npt_langevin_v1'
FORCE_FIELD_FILES = ('charmm36.xml', 'charmm36/water.xml')
WATER_MODEL = 'tip3p'
PLATFORM_CHOICES = ('auto', 'CUDA', 'OpenCL', 'CPU')
PRECISION_CHOICES = ('mixed', 'single', 'double')
DCCM_KINDS = ('complex', 'receptor')


@dataclass(frozen=True)
class MDConfig:
    """One explicit-solvent protocol, shared by every candidate in a run."""

    production_ns: float = 100.0
    equilibration_ns: float = 10.0
    timestep_fs: float = 4.0
    hydrogen_mass_amu: float = 1.5
    temperature_k: float = 300.0
    friction_per_ps: float = 1.0
    pressure_bar: float = 1.0
    padding_nm: float = 1.0
    ionic_strength_m: float = 0.15
    nonbonded_cutoff_nm: float = 1.0
    frame_interval_ps: float = 20.0
    checkpoint_interval_ps: float = 100.0
    platform: str = 'auto'
    precision: str = 'mixed'
    seed: int = 0
    deadline_hours: float = 0.0
    top_n: object = 10
    dccm_discard_ns: float = 0.0

    def __post_init__(self):
        for name in ('production_ns', 'timestep_fs', 'temperature_k',
                     'friction_per_ps', 'padding_nm', 'nonbonded_cutoff_nm',
                     'frame_interval_ps', 'checkpoint_interval_ps',
                     'hydrogen_mass_amu'):
            if getattr(self, name) <= 0:
                raise ValueError(f'{name} must be positive')
        for name in ('equilibration_ns', 'ionic_strength_m', 'deadline_hours',
                     'dccm_discard_ns', 'pressure_bar'):
            if getattr(self, name) < 0:
                raise ValueError(f'{name} must not be negative')
        if self.platform not in PLATFORM_CHOICES:
            raise ValueError(
                f'platform must be one of {", ".join(PLATFORM_CHOICES)}')
        if self.precision not in PRECISION_CHOICES:
            raise ValueError(
                f'precision must be one of {", ".join(PRECISION_CHOICES)}')
        if self.seed < 0:
            raise ValueError('seed must not be negative')
        if self.top_n != 'all' and (not isinstance(self.top_n, int)
                                    or self.top_n < 1):
            raise ValueError('top_n must be a positive integer or "all"')
        if self.dccm_discard_ns >= self.production_ns:
            raise ValueError(
                'dccm_discard_ns must leave production frames to analyse')
        if self.steps_per_frame < 1:
            raise ValueError(
                'frame_interval_ps is shorter than one integration step')
        if self.frames_expected < 2:
            raise ValueError(
                'the protocol yields fewer than two frames; raise '
                'production_ns or lower frame_interval_ps')

    # Step arithmetic. Intervals are rounded down to whole steps so the
    # reported interval is the one actually written, not the one requested.

    @property
    def steps_per_frame(self):
        return int(self.frame_interval_ps * 1000 / self.timestep_fs)

    @property
    def steps_per_checkpoint(self):
        """A whole number of frames, so a resumed trajectory never splits one."""
        frames = max(1, round(self.checkpoint_interval_ps
                              / self.frame_interval_ps))
        return frames * self.steps_per_frame

    @property
    def equilibration_steps(self):
        return int(self.equilibration_ns * 1e6 / self.timestep_fs)

    @property
    def production_steps(self):
        """Whole frames only, so a resumed run has an exact target."""
        return self.frames_expected * self.steps_per_frame

    @property
    def frames_expected(self):
        return int(self.production_ns * 1e6 / self.timestep_fs
                   / self.steps_per_frame)

    @property
    def frames_discarded(self):
        return int(self.dccm_discard_ns * 1e6 / self.timestep_fs
                   / self.steps_per_frame)

    def nanoseconds(self, steps):
        return steps * self.timestep_fs / 1e6

    def signature(self):
        """Digest every setting that makes trajectories incomparable."""
        payload = dict(asdict(self))
        payload['top_n'] = str(payload['top_n'])
        payload['protocol_id'] = PROTOCOL_ID
        payload['force_field'] = list(FORCE_FIELD_FILES)
        payload['water_model'] = WATER_MODEL
        # Neither the candidate count nor the wall-clock budget changes the
        # physics, so they must not invalidate a saved trajectory.
        for ignored in ('top_n', 'deadline_hours', 'dccm_discard_ns'):
            payload.pop(ignored, None)
        encoded = json.dumps(payload, sort_keys=True).encode('utf-8')
        return hashlib.sha256(encoded).hexdigest()

    def with_seed(self, seed):
        return replace(self, seed=seed)


@dataclass(frozen=True)
class MDJob:
    """One candidate complex to simulate, with its published identity."""

    site: int
    sample: int
    complex_pdb: Path
    peptide_chain: str
    receptor_chains: tuple = ()
    vina_rank: object = ''
    peptide_sequence: str = ''

    def __post_init__(self):
        if self.site < 1:
            raise ValueError('site numbers start at 1')
        if self.sample < 0:
            raise ValueError('sample indices must not be negative')
        if not self.peptide_chain:
            raise ValueError('peptide_chain is required')
        if self.peptide_chain in self.receptor_chains:
            raise ValueError(
                f'peptide chain {self.peptide_chain} is also a receptor chain')
        if not Path(self.complex_pdb).is_file():
            raise FileNotFoundError(self.complex_pdb)

    @property
    def job_id(self):
        return f'site_{self.site}_sample_{self.sample}'

    @property
    def chains(self):
        return tuple(self.receptor_chains) + (self.peptide_chain,)
