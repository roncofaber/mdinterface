# mdinterface

Python package that builds molecular dynamics systems (electrolyte/electrode interfaces, solvent boxes, polymers) and writes LAMMPS data, with experimental GROMACS output. Setup, checks and conventions are in `CONTRIBUTING.md`.

## Rules

- Work on `dev` and reach `main` through a pull request that the user merges.
- Plans, reviews and scratch files go in `dev/` (ignored), never under `docs/`.
- BOSS is licensed software: never add BOSS files, or images built from them, to the repository or `environment-full.yml`.

## Where things are

| Path | Holds |
|---|---|
| `mdinterface/build/builder.py` | `SimCell`, the layer builder |
| `mdinterface/build/` | Packing (`box.py` runs PACKMOL), solvent, regions, polymers |
| `mdinterface/core/` | `Specie`, `Polymer` and topology types |
| `mdinterface/database/` | Built-in species (`Water`, `Ion`, `Metal111`, ...) |
| `mdinterface/io/` | LAMMPS and GROMACS writers, LAMMPS readers |
| `mdinterface/externals/` | Optional backends: LigParGen, PySCF RESP, ASE relaxation and MD |
| `docs/guide/` | User guides, one per public API area |
| `docs/development/releasing.md` | Release steps |
| `examples/` | Runnable scripts |
