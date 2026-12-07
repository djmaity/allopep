# AlloPep

AlloPep finds candidate allosteric sites with GAPS, designs peptides with
PepGLAD, checks their physical validity, and ranks valid protein–peptide
complexes with rigid-pose Vina scoring.

## Quick start

Requires Linux, Conda, and a CUDA-capable GPU. See
[installation](docs/installation.md) for prerequisites and environment setup.

```bash
git clone https://github.com/djmaity/allopep.git
cd allopep
bash install.sh
conda activate allopep
allopep input/structure.pdb -n 10
```

`-n` requests valid complexes across all selected sites. Add
`--peptides-per-site` to request that many at each site.

You can run `allopep` from any directory, with the input PDB at any path.
Results are saved in `<input-stem>_output/` under the current directory,
including a generated `README.md`, the peptide CSV, selected valid complexes,
validation reports, PyMOL sessions, and a `GAPS/`, `PepGLAD/` and `Vina/`
directory holding each tool's own inputs and outputs. Use `-o DIR` to write to
`DIR/<input-stem>_output/` instead.

## Documentation

See the [full documentation](docs/index.md) for detailed instructions.

- [Installation](docs/installation.md)
- [Usage and CLI](docs/usage.md) · [Sampling and resume](docs/sampling-and-resume.md)
- [Pocket selection](docs/pocket-selection.md) · [Validation](docs/validation.md) · [Vina ranking](docs/scoring.md)
- [Outputs and visualization](docs/outputs.md) · [Troubleshooting](docs/troubleshooting.md)
- [Scientific interpretation](docs/scientific-scope.md) · [Development](docs/development.md)

## License

[GNU GPL v3](LICENSE).
