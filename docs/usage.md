# Usage and CLI

Run commands from any directory with the `allopep` environment active.
`python -m allopep` is equivalent to `allopep`. AlloPep accepts a receptor
structure in PDB format; provide the receptor chains intended for design. This
CLI does not expose input cleaning or native peptide removal.

## Start a bounded design run

```bash
conda activate allopep
allopep input/structure.pdb \
  --max_rank 1 \
  --length_min 8 --length_max 13 \
  --num_samples 5 --max_num_peptides 500
```

This designs against the highest-ranked pocket, samples lengths **8–12**, and
seeks five physically valid structures with at most 500 candidate attempts.
Results use the input filename stem: `structure.pdb` maps to
`output/structure_output/` under the current directory.

Use `-o` to choose a different parent folder:

```bash
allopep /data/structure.pdb -o /results
```

This writes to `/results/structure_output/`. Later `--resume`,
`--validate-existing`, and `--rank-existing` runs look in the same place, so
repeat the same `-o`, or run from the same directory if you did not use `-o`.
If no previous results are found there, these three modes stop with exit
status `1` before generating or scoring anything, rather than starting a fresh
run in the wrong place.

> **Peptide length uses an exclusive upper bound**
>
> PepGLAD samples `length_min <= length < length_max`. The defaults `5` and
> `10` therefore generate lengths **5–9**. To request only length eight, use
> `--length_min 8 --length_max 9`. Keep the upper bound strictly greater than
> the lower bound.

## Command-line reference

```text
allopep PDB_FILE [OPTIONS]
```

| Argument | Default | Meaning |
| --- | --- | --- |
| `pdb_file` | Required | Receptor PDB path; its stem determines the output directory. |
| `-o`, `--output-dir` | `./output` | Parent folder for results, written to `OUTPUT_DIR/<input-stem>_output/`. |
| `-r`, `--max_rank` | `all` | Use every ranked GAPS pocket, or the first positive integer number of pockets. |
| `-l`, `--length_min` | `5` | Minimum generated peptide length, inclusive. |
| `-L`, `--length_max` | `10` | Maximum length, exclusive in PepGLAD. |
| `-n`, `--num_samples` | `10` | Target number of physically valid complexes across all selected sites. |
| `--peptides-per-site` | Off | Apply the target and attempt cap separately to each site. |
| `--attempt-multiplier` | `1000` | Positive integer multiplied by `-n` to calculate the attempt cap. |
| `--max_num_peptides` | Calculated | Absolute attempt cap; overrides the multiplier and must be at least `-n`. |
| `--round-timeout-seconds` | `3600` | Shared deadline for one round's generation, relaxation, and validation. |
| `-c`, `--peptide-chain` | From summary | Known peptide chain ID; must agree with PepGLAD's summary. One alphanumeric character. |
| `-v`, `--validate-existing` | Off | Validate saved available complexes without generation or Vina scoring. |
| `-R`, `--rank-existing` | Off | Validate and rank saved available complexes without generation. |
| `--resume` | Off | Reuse compatible saved rounds and continue incomplete sites. |
| `--md-existing` | Off | Simulate the complexes a previous run selected and ranked, without generation or rescoring. |
| `-h`, `--help` | — | Display help and exit. |

`--validate-existing`, `--rank-existing`, `--resume`, and `--md-existing` are
mutually exclusive. The target, multiplier, cap, and round timeout must be
positive integers.

### Molecular dynamics and cross-correlation

These options are described in full on [Molecular dynamics and
cross-correlation](dynamics.md). The stage is off unless `--md` or
`--md-existing` is given, because it costs hours of GPU time per candidate.

| Argument | Default | Meaning |
| --- | --- | --- |
| `--md` | Off | After ranking, simulate the selected complexes and write their cross-correlation matrices. |
| `--md-top-n` | `10` | Candidates to simulate, best Vina rank first, or `all`. |
| `--md-ns` | `100` | Production length per candidate, in nanoseconds. |
| `--md-equilibration-ns` | `10` | Equilibration per candidate; no frames are written. |
| `--md-frame-ps` | `20` | Trajectory frame interval in picoseconds. |
| `--md-timestep-fs` | `4` | Integration timestep; the default relies on hydrogen mass repartitioning. |
| `--md-platform` | `auto` | `auto`, `CUDA`, `OpenCL`, or `CPU`. A named platform that fails is an error, not a fallback. |
| `--md-precision` | `mixed` | GPU precision: `mixed`, `single`, or `double`. |
| `--md-seed` | `0` | Integrator and initial-velocity seed. |
| `--md-deadline-hours` | No limit | Stop at a checkpoint after this many hours; runs stay resumable. |
| `--dccm-discard-ns` | `0` | Extra production time excluded from the matrices. |

## Choose the attempt budget

Without an explicit cap:

```text
attempt cap = num_samples × attempt_multiplier
```

For example, `-n 10 --attempt-multiplier 200` permits 2,000 candidates overall.
`-n 10 --max_num_peptides 1000` instead sets a cap of 1,000. Add
`--peptides-per-site` to apply the cap and requested valid count separately
to each site:

```bash
allopep input/structure.pdb -n 10 --peptides-per-site
```

Every candidate consumes an attempt, including invalid coordinates, relaxation
failures, and rejected structures. Different structures with the same peptide
sequence count separately. See [Sampling and resume](sampling-and-resume.md)
for adaptive rounds, reservation accounting, and selected structures.

## Continue sampling

Use the same input and generation settings:

```bash
allopep input/structure.pdb --max_rank 1 \
  --length_min 8 --length_max 13 -n 5 --max_num_peptides 1000 --resume
```

You may change the valid-structure target or attempt budget, but the cap cannot
be less than attempts already charged. Changed pockets, incompatible generation
settings, or altered saved artifacts cause resume to fail. The
`--peptides-per-site` setting must also match. See the
[compatibility rules](sampling-and-resume.md#resume-compatibility).

## Recheck or rerank saved structures

```bash
allopep input/structure.pdb --validate-existing
allopep input/structure.pdb --rank-existing
```

These modes discover available structures in round directories and check every
available candidate, including rejected structures and retained valid extras.
They then apply `-n` and `--peptides-per-site` to the copied complexes and
peptide CSV. `--rank-existing` scores only that selection. They do not generate
replacement samples. Source coordinates remain available. See
[report retention](outputs.md#report-and-structure-retention).

## Exit status

| Status | Meaning |
| --- | --- |
| `0` | The requested valid-complex count was reached, overall or at each site with `--peptides-per-site`. |
| `2` | The requested count was not reached. Partial valid results are retained and ranked when requested. |
| `1` | Operational failure, such as a timeout, incompatible resume state, failed dependency, or all Vina jobs failing. |

A partial Vina scoring failure is recorded in the results CSV and does not
cause replacement sampling. Exit status alone does not give the number of
valid structures or successful scores.

Implementation: `allopep/cli.py::parse_args()`,
`allopep/cli.py::sampling_config()`, and `allopep/cli.py::main()`.
