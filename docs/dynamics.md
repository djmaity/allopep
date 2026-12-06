# Molecular dynamics and cross-correlation

The design and ranking stages work from single structures. This stage
simulates the selected complexes in explicit solvent and reports a
**dynamic cross-correlation matrix** (DCCM) of Cα displacements for each
one, so candidates can be compared on the correlated receptor motion they
accompany.

It is **opt-in** and the most expensive stage in the pipeline: 100 ns per
candidate is roughly 6–7 hours of GPU time for a 190-residue complex, so a
cohort of ten is a few days. It never runs unless `--md` or `--md-existing`
is given.

> **What a DCCM from this stage does and does not support**
>
> One unreplicated trajectory per candidate describes the correlated motion
> of **that trajectory**, under this force field, over this length. It is
> not a converged estimate, and because no apo receptor is simulated, a
> difference between candidates is **not** a measurement of what the peptide
> did to the free receptor. See
> [Scientific interpretation](scientific-scope.md).

## Run it

Append the simulation to a full run:

```bash
allopep input/structure.pdb --md
```

Or simulate the candidates an earlier run already selected and ranked,
without redesigning or rescoring anything:

```bash
allopep input/structure.pdb --md-existing
```

`--md-existing` reads `structure_peptides.csv` for the selected complexes
and `structure_vina_ranked.csv` for their order, so it reproduces the
earlier cohort exactly. It is also how an interrupted campaign is
continued: rerunning it resumes every unfinished trajectory from its
checkpoint.

One complex can be simulated on its own, which is the cheapest way to try a
protocol before committing a cohort to it:

```bash
python -m allopep.dynamics complex.pdb -c C -r A -r B -d run_dir \
    --ns 100 --equilibration-ns 10
```

## Options

| Option | Default | Effect |
| --- | --- | --- |
| `--md` | off | Simulate after ranking, in a full run. |
| `--md-existing` | off | Simulate a previous run's selected complexes; resumes unfinished runs. |
| `--md-top-n` | `10` | Candidates to simulate, best Vina rank first; `all` for every selected complex. |
| `--md-ns` | `100` | Production length per candidate, in nanoseconds. |
| `--md-equilibration-ns` | `10` | Equilibration per candidate. No frames are written, so it cannot enter a matrix. |
| `--md-frame-ps` | `20` | Frame interval. 100 ns yields 5,000 frames. |
| `--md-timestep-fs` | `4` | Integration timestep. The default relies on hydrogen mass repartitioning. |
| `--md-platform` | `auto` | `auto`, `CUDA`, `OpenCL`, or `CPU`. |
| `--md-precision` | `mixed` | GPU precision. |
| `--md-seed` | `0` | Integrator and initial-velocity seed. |
| `--md-deadline-hours` | no limit | Stop at a checkpoint after this many hours, leaving every run resumable. |
| `--dccm-discard-ns` | `0` | Extra production time excluded from the matrices. |

A named platform that cannot be used is an error rather than a silent
fallback: a requested GPU run quietly demoted to the CPU would take months.
With `auto`, the stage tries CUDA, then OpenCL, then CPU, by building a real
context for each — a CUDA build can be installed and still fail against an
older driver — and records the platform and device it chose in the manifest.

## Protocol

| Step | Setting |
| --- | --- |
| Force field | `charmm36.xml` with `charmm36/water.xml`, the same family as the relaxation applied during generation |
| Solvation | TIP3P, 1.0 nm padding, 0.15 M ionic strength, neutralised |
| System | PME, 1.0 nm cutoff, `HBonds` constraints, hydrogen mass 1.5 amu |
| Ensemble | NPT: Langevin middle integrator at 300 K, 1 ps⁻¹ friction, Monte Carlo barostat at 1 bar |
| Sequence | Minimise, assign velocities, equilibrate, then produce |
| Trajectory | DCD, solute atoms only |

The selected complexes already carry hydrogens from the generation stage, so
they parameterise directly with no rebuilding step.

Only the solute is written to the trajectory, which is what keeps a 100 ns
run near 200 MB instead of several gigabytes. The water is still simulated;
it is simply not stored.

### Resume and refusal

The solvated system is written once as `complex_start.pdb` and reread on
every resume. Water placement is random, so re-solvating would change the
particle count and invalidate the checkpoint.

Progress lives in `run.json` beside each trajectory, with a signature over
the input structure and every protocol setting. On a resume:

- a completed run is skipped;
- an unfinished run continues from `state.chk`, and any frames written
  after that checkpoint are **dropped before appending**, so the trajectory
  never gains a gap in the middle;
- a changed protocol or a changed input structure is **refused**, because
  the saved frames and the ones that would follow would not be comparable.
  Use a fresh output prefix instead.

## Results

```text
output/structure_output/
├── structure_md/
│   ├── structure_md_manifest.csv
│   ├── structure_md_summary.csv
│   └── site_1_peptide_60/
│       ├── complex_start.pdb        solvated starting system
│       ├── trajectory.dcd           production frames, solute only
│       ├── trajectory_atoms.pdb     the atoms the DCD stores, in order
│       ├── state.chk                resume checkpoint
│       ├── md.log                   step, energy, temperature, volume, speed
│       └── run.json                 status, progress, signature, platform
└── structure_dccm/
    ├── structure_dccm_summary.csv
    ├── structure_dccm_residues.csv
    ├── structure_dccm_receptor_mean.npy / .png
    ├── structure_site_1_peptide_60_dccm_complex.npy / .png
    ├── structure_site_1_peptide_60_dccm_receptor.npy / .png
    └── structure_site_1_peptide_60_dccm_receptor_delta.npy / .png
```

Each matrix is a symmetric NumPy array with a unit diagonal, saved with
`numpy.save` and readable with `numpy.load`. Row and column order is the
trajectory's Cα order, described once in `structure_dccm_residues.csv`.

| File | Contents |
| --- | --- |
| `*_dccm_complex.npy` | Receptor **and** peptide Cα. |
| `*_dccm_receptor.npy` | Receptor Cα only. This is the comparable block: every candidate for one target shares its axis. |
| `*_dccm_receptor_delta.npy` | That candidate's receptor matrix minus the cohort mean. |
| `*_dccm_receptor_mean.npy` | The mean receptor matrix over the analysed candidates. |

With no apo simulation, the cohort mean is the only reference available, so
the difference maps compare candidates **with each other**. They say nothing
about the unbound receptor. If the candidates do not share a receptor axis,
the per-candidate matrices are still written and the comparison is withheld
rather than computed from mismatched residues.

### Reading the summary before the matrices

`structure_md_summary.csv` holds the diagnostics that decide whether a
matrix means anything:

| Column | Why it matters |
| --- | --- |
| `status` | `done`, or `incomplete` when a deadline stopped the run, or `error`. |
| `production_ns_completed` | What was actually produced, against `production_ns_requested`. |
| `mean_temperature_k` | A thermostat that did not hold invalidates the rest. |
| `receptor_ca_rmsd_mean_a`, `receptor_ca_rmsd_final_a` | Whether the receptor stayed folded. |
| `peptide_rmsd_final_a`, `peptide_com_drift_a` | How far the peptide moved from its designed pose. |
| `interface_contacts_first`, `interface_contacts_last` | Heavy-atom contacts within 5 Å, at the start and end. |
| `peptide_dissociated` | True when no contact remains. |

A peptide that leaves its site still produces a complete trajectory and a
perfectly plausible heatmap. `peptide_dissociated` is the column that says
the heatmap does not describe a complex; the stage also prints a warning for
each such run.

### Cross-correlation definition

For superposed Cα positions, with displacements measured from the mean
structure over the analysed frames:

```text
C[i,j] = <dr_i . dr_j> / sqrt( <|dr_i|^2> * <|dr_j|^2> )
```

Every frame is superposed on the first before the covariance is taken;
overall rotation and translation would otherwise make every pair of residues
look correlated. Equilibration frames are never written, and
`--dccm-discard-ns` removes further production time from the front.

The test suite checks this against ProDy's mode-based `calcCrossCorr` over a
full-rank PCA of the same ensemble, which is the independent confirmation
that the quantity reported here is the standard DCCM.

## Costs

Measured on one 190-residue complex (37,537 atoms solvated) on an
RTX A4500 using OpenCL: **about 370 ns/day**, so 100 ns takes roughly
6.5 hours and a cohort of ten about 2.7 days. Trajectories at the default
frame interval are near 200 MB per candidate; the stage refuses to start if
the output filesystem cannot hold the cohort.

For a long campaign, either leave it running under `--md` or bound each
session with `--md-deadline-hours` and continue later with `--md-existing`.

## Related pages

- [Usage and CLI](usage.md) for the rest of the options
- [Outputs and visualization](outputs.md) for the other artifacts
- [Scientific interpretation](scientific-scope.md) for what these results
  support
- [Troubleshooting](troubleshooting.md) for platform and dependency failures
