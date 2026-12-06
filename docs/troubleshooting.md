# Troubleshooting

Start with the console error, `structure_sampling_summary.json`, and the affected
round's `pepglad.log` and `validation.log`. For scoring errors, inspect the
results CSV and the design-specific `interface.log`.

## Missing dependencies or environments

| Symptom | Action |
| --- | --- |
| `Vina scoring dependencies are unavailable` | Activate `allopep` and run `conda env update -n allopep -f environment.yml`; check that Meeko's `mk_prepare_receptor.py` is available. Validation-only skips scorer checks. |
| `OpenStructure ost executable not found` | Run the CLI from the `allopep` environment and check its installation. |
| Missing `ost`, `mmtbx`, `freesasa`, or `pymol` | Use `conda run -n allopep`; rerun the installer to apply the declared dependencies if needed. |
| Missing Ramachandran/rotamer data | Check `chem_data` in `allopep`, then rebuild the rotarama cache. |
| `ModuleNotFoundError: No module named 'api'` for a direct PepGLAD command | Run `python -m api.run` from the `PepGLAD/` checkout in the `PepGLAD` environment. The top-level CLI sets this working directory itself. |
| CUDA unavailable | Check GPU visibility and CUDA availability in both `gaps` and `PepGLAD`; also check OpenMM platforms. See [installation checks](installation.md#check-the-installation). |

Rebuild conformation tables with:

```bash
conda run --no-capture-output -n allopep mmtbx.rebuild_rotarama_cache
```

## No usable GAPS pockets

`No usable GAPS-guided receptor contexts found` means selection produced no
connected component of at least two eligible residues. Inspect the score
sidecar and receptor mapping. Eligible residues need GAPS score **>0.5**,
absolute SASA **>0 Å²**, and a Cα atom; links must be **≤8 Å**.

The CLI exposes a pocket-count limit, not threshold overrides. Older commands
using radius, relative-accessibility, blend, or `GuidanceSelection` settings do
not describe the current [selector](pocket-selection.md).

## Existing outputs or resume mismatch

| Message or condition | Meaning and next step |
| --- | --- |
| `Existing PepGLAD outputs require --resume` | Use `--resume` for the same run or a separate input filename stem for a fresh run. |
| Output contains a different input PDB | Two different inputs share a filename/output prefix. Preserve the existing output and use a distinct prefix. |
| `Saved sampling ... differs` | Input, generation code/checkpoint, settings, or validator no longer match. Reproduce the original settings or start a separate run. |
| `Saved sampling site count differs` | The selected pocket count changed, possibly through `--max_rank` or selector changes. |
| `Saved PepGLAD pocket differs for site N` | The selected residue identities or JSON format changed. Legacy three-field scored pockets do not equal the current two-field format. |
| `Saved sampling artifact changed` | A cached candidate, report, summary, or round record no longer matches its saved hash. |
| Already-charged attempts exceed the cap | Increase the cap to at least the charged count; resume does not reset attempts. |

Do not edit a checkpoint to force compatibility. Use
[resume checks](sampling-and-resume.md#resume-compatibility) to identify the
actual difference.

## Unrelaxed or malformed saved candidates

If resume reports unrelaxed samples, inspect the affected directory with
`python -m allopep.recover_relaxation` in the `PepGLAD` environment. Its default is
read-only; `--apply` quarantines malformed generated PDBs and relaxes pending
designs. The complete [recovery commands](sampling-and-resume.md#interrupted-openmm-relaxation)
include the per-design timeout.

Do not reinterpret overflowed or non-finite PDB coordinates as a normal
geometric outlier. They can prevent measurements and produce an error instead.

## No structures pass validation

Inspect the semicolon-separated reasons in the validation CSV and the detailed
JSONL. The [validation reference](validation.md#all-16-rejection-criteria)
explains every threshold. Reasons overlap, so summing their counts overstates
the number of failed structures.

Check `valid_count`, `attempted`, and `completion_reason` at each site. A
sampling exit status of `2` means the requested count was not reached;
increasing the cap allows more sampling but does not guarantee valid output.
A positive validation
result is required before scoring, regardless of interface contacts or an
otherwise favorable energy.

## Missing rejected PDBs

The sampler preserves written rejected coordinates in their round directories
or `invalid_designs/`. Candidates rejected during generation can have no usable
PDB; inspect `summary.jsonl` and error records. Missing or changed saved
candidates break resume integrity. See
[report retention](outputs.md#report-and-structure-retention).

## Round timeout or apparent stall

Use log timestamps and the round's reserved sample range to determine whether
generation, OpenMM, or validation was active. The round timeout covers all three
stages and terminates the process tree when exceeded. Resume retains the
charged range; recover unrelaxed saved candidates before continuing.

Only one sampling controller can use an output directory at a time. For
`Another sampling process is using ...`, check for the actual live process;
deleting `.sampling.lock` does not safely resolve a held advisory lock.

## Vina errors or missing ranked rows

Inspect the `error` and `warnings` fields in `structure_vina_results.csv`.
Common causes include chain mismatch, missing or unsupported residue templates,
Meeko preparation warnings, changed or lost heavy atoms, insufficient worker
memory, or non-finite `score_total`. Preparation errors fail the complete pose.

The ranked CSV includes only successful jobs. The sampling target counts valid
structures, so a scoring error does not schedule a replacement peptide. If a
valid extra was never selected during sampling, it also need not appear in the
manifest. See [Vina ranking](scoring.md).

## No usable OpenMM platform, or a GPU that is not used

The dynamics stage resolves its platform before simulating and reports what
it tried. Check it directly:

```bash
conda run --no-capture-output -n allopep python -c \
  "from allopep.dynamics import check_md_dependencies as c; print(c())"
```

A CUDA build can be installed and still fail to run. `CUDA_ERROR_UNSUPPORTED_PTX_VERSION`
means the OpenMM build is newer than the installed NVIDIA driver, and
`Failed to initialize NVML: Driver/library version mismatch` from
`nvidia-smi` means the kernel module and the userspace driver differ, usually
after a driver upgrade without a reboot. Compare them:

```bash
cat /proc/driver/nvidia/version
nvidia-smi --query-gpu=name,driver_version --format=csv
```

Reboot to load the matching kernel module, or run with
`--md-platform OpenCL`, which uses the same GPU through a different
interface. `--md-platform CPU` works everywhere and is orders of magnitude
slower, so the stage never selects it in place of a GPU you asked for: a
named platform that fails is an error rather than a silent fallback.

## A simulation stopped early, or will not continue

`status` in `structure_md_summary.csv` distinguishes the cases. `incomplete`
means a `--md-deadline-hours` budget expired; rerun with `--md-existing` to
continue from the checkpoint. `error` records the OpenMM message in the same
row, and `run.json` beside the trajectory holds the full state.

A refusal that mentions a *different MD protocol* or a *different structure*
means the saved trajectory cannot be continued under the settings now given,
because the frames would not be comparable. Either restore the original
settings, which `structure_md_manifest.csv` records in full, or use a fresh
output prefix. Nothing is deleted automatically.

If the stage refuses to start over disk space, lower `--md-ns` or raise
`--md-frame-ps`: both reduce the frames stored per candidate.

## A heatmap that cannot be trusted

Read `structure_md_summary.csv` before any matrix. `peptide_dissociated` is
true when no peptide heavy atom remains within 5 A of the receptor, and a
dissociated run still yields a complete, plausible-looking matrix that does
not describe a complex. Large `receptor_ca_rmsd_final_a` or a
`mean_temperature_k` away from the requested temperature invalidates a run
the same way.

An absent `structure_dccm_receptor_mean.npy` with a *Receptor residues
differ* message means the candidates do not share a residue axis, so no
difference map was computed. The per-candidate matrices are still written.
See [Scientific interpretation](scientific-scope.md).

## PyMOL launch or session failure

Use the launcher and Python module from the same environment:

```bash
conda run --no-capture-output -n allopep python -c "import pymol"
conda run --no-capture-output -n allopep \
  pymol -cq output/structure_output/structure_allosteric_site.pml
```

The second command checks the generated script without opening a GUI. A GUI
session additionally needs an available display. Updating `environment.yml`
alone does not update an existing environment; rerun the installer or apply
the environment update explicitly.
