"""The README written into every output directory.

The text is built from :class:`~allopep.layout.OutputLayout` rather than
from literal names, so a renamed artifact cannot leave the explanation
pointing at a file that is no longer there.
"""

import importlib.metadata
from datetime import date


def _attribution():
    """Name the writer, carrying its version only when one is installed.

    A source checkout has no distribution metadata, and a README saying
    the version is unknown is worse than one that does not claim a
    version at all.
    """
    try:
        return f"AlloPep {importlib.metadata.version('allopep')}"
    except importlib.metadata.PackageNotFoundError:
        return 'AlloPep'


def readme_text(layout, *, generated_on=None):
    """Describe one output directory, stage by stage."""
    prefix = layout.prefix
    gaps, pepglad, vina = (layout.gaps_dir.name, layout.pepglad_dir.name,
                           layout.vina_dir.name)
    sites = layout.sites_dir.name
    designs = layout.designs_dir.name
    inputs = layout.vina_inputs_dir.name
    scores = layout.score_dir.name
    validation = layout.validation_dir.name
    complexes = layout.valid_complexes_dir.name
    reports = [path.name for path in layout.validation_reports(layout.root)]
    report_list = '`, `'.join(reports)
    generated_on = date.today() if generated_on is None else generated_on
    return f"""\
# AlloPep results for {prefix}

Written by {_attribution()} on {generated_on:%Y-%m-%d}. Everything here came
from one run on `{layout.input_pdb.name}`.

AlloPep scores the receptor's surface with GAPS, designs peptides against the
selected pockets with PepGLAD, checks each complex for physical validity with
OpenStructure, and ranks the survivors with rigid-pose AutoDock Vina scoring.
Each external tool has a directory here holding what it was given and what it
produced, so no stage has to be taken on trust.

## Start here

| File | What it answers |
| --- | --- |
| `{layout.peptides_csv.name}` | One row per selected complex: sequence, pocket, validation and Vina score. |
| `{complexes}/site_N/` | The selected complexes themselves, receptor and peptide in one PDB. |
| `{vina}/{scores}/{layout.vina_ranked.name}` | The ranking, best `score_total` first. |
| `{layout.site_session_stem}.pse` | PyMOL session of the receptor coloured by GAPS score, with the selected pockets. |
| `{layout.aligned_session_stem}.pse` | PyMOL session of the selected peptides aligned on the original receptor. |
| `{layout.sampling_summary.name}` | How many candidates were attempted and accepted per site, and why each site stopped. |

Open either session with:

```bash
conda run --no-capture-output -n allopep pymol {layout.site_session_stem}.pse
```

## Directory map

```text
{layout.root.name}/
├── {layout.readme.name}
├── {layout.input_pdb.name}                    the receptor every stage read
├── {layout.peptides_csv.name}
├── {layout.sampling_summary.name}
├── {layout.site_session_stem}.pml / .pse
├── {layout.aligned_session_stem}.pse
├── {complexes}/site_N/*.pdb
├── {validation}/                 OpenStructure reports for every checked complex
├── {gaps}/
│   ├── {layout.gaps_command.name}              the command that ran GAPS
│   └── {layout.gaps_out_dir.name}/
├── {pepglad}/
│   ├── {sites}/                  pocket definitions, one per designed site
│   └── {designs}/                 one directory per site, then per round
└── {vina}/
    ├── {inputs}/                  one directory per scored complex
    └── {scores}/
```

## GAPS — allosteric site prediction

Input: `{layout.input_pdb.name}` in this directory. That file is the only thing
GAPS reads, so this stage has no input subdirectory of its own.

| File | Contents |
| --- | --- |
| `{gaps}/{layout.gaps_command.name}` | The exact command line, including the Conda environment and the device. |
| `{gaps}/{layout.gaps_out_dir.name}/{layout.gaps_scores.name}` | Full-precision per-residue scores with chain, number, insertion code and C-alpha position. This file, not the PDB B-factors, drives pocket selection. |
| `{gaps}/{layout.gaps_out_dir.name}/{layout.gaps_output_pdb.name}` | The receptor with GAPS scores written into the B-factor column, for quick viewing. |

AlloPep then groups surface residues scoring above 0.5 into connected pockets
and ranks them; the pockets it selected are the JSON files under
`{pepglad}/{sites}/`.

## PepGLAD — peptide co-design

Input: the saved receptor and one pocket definition per site.

| Path | Contents |
| --- | --- |
| `{pepglad}/{sites}/{prefix}_allosteric_site_N.json` | The pocket residues handed to PepGLAD for site N, as chain and residue identifiers. |
| `{pepglad}/{designs}/{prefix}_allosteric_site_N_codesign/round_NNNNNN/` | One sampling round. |

Sampling is adaptive: rounds continue until the requested number of valid
complexes is reached or the attempt budget runs out, so the number of rounds
varies per site. Each round directory holds:

- `command.txt` — the exact PepGLAD command line for that round.
- `round.json` — the sample ID range reserved for the round.
- `summary.jsonl` — PepGLAD's own record per design, including sequence and chains.
- `{prefix}_<i>.pdb` — the generated complexes, after OpenMM relaxation.
- `invalid_designs/` — complexes that failed the physical checks, kept rather than deleted.
- `pepglad.log`, `validation.log` — stdout and stderr of generation and checking.
- `{report_list}` — the validation verdict for that round's designs.

## Validation — OpenStructure

The `{validation}/` directory holds the same three reports covering every
complex checked in the run, not just one round:

| File | Contents |
| --- | --- |
| `{reports[2]}` | What was submitted for checking. |
| `{reports[0]}` | One row per complex: valid, invalid or error, with buried SASA, contact counts and the minimum interface distance. |
| `{reports[1]}` | The full measurement record per complex, including which rule rejected it. |

A complex has to pass here before it is scored, so an absent Vina score is
often answered in these files.

## Vina — rigid-pose scoring

Vina scores the complexes as PepGLAD built them. There is no docking search:
neither the receptor nor the peptide is moved, so the score grades the pose
that was generated rather than a pose Vina found.

`{vina}/{inputs}/site_N_sample_M/` holds everything one scoring job consumed:

- `complex.pdb` — the complex as selected, copied from its round directory.
- `receptor.pdb`, `peptide.pdb` — the two components after chain selection.
- `receptor.pdbqt`, `peptide.pdbqt` — the rigid PDBQT files Vina actually read.
- `box.json` — the affinity-map centre and size, the grid spacing, the Meeko
  command line that produced each PDBQT, and the Vina and Meeko versions.

`{vina}/{scores}/` holds the results:

| File | Contents |
| --- | --- |
| `{layout.vina_manifest.name}` | What was submitted for scoring, with a SHA-256 per complex. |
| `{layout.vina_results.name}` | Every job's outcome, including failures and their error text. |
| `{layout.vina_ranked.name}` | Successful jobs only, ranked by `score_total` ascending. |

## Repeating or extending this run

Re-running `allopep` on this directory with `--resume` continues sampling;
`--validate-existing` re-checks the complexes already generated, and
`--rank-existing` re-checks and re-scores them. All three need the same
`-o/--output-dir` and the same working directory as the original run.

Full documentation: <https://github.com/djmaity/allopep>, `docs/outputs.md`.
"""


def write_readme(layout, *, generated_on=None):
    """Publish the README for this output directory, replacing any older one."""
    layout.root.mkdir(parents=True, exist_ok=True)
    layout.readme.write_text(
        readme_text(layout, generated_on=generated_on), encoding='utf-8')
    return layout.readme
