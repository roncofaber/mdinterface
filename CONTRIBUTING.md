# Contributing to mdinterface

## Setup

```bash
pip install -e ".[test]"
```

This installs PACKMOL. Add the `resp` or `aimd` extra only when working on those features. For LigParGen and OpenFF work, use `mamba env create -f environment-full.yml`; BOSS is not included and is configured through `BOSSdir` in the mdinterface `config.ini`.

## Checks

```bash
pytest -q
pytest -q -m integration
ruff check
mkdocs build --strict
```

Integration tests run PACKMOL, and LAMMPS or GROMACS when they are on `PATH`. CI also tests Python 3.11 with the lowest allowed dependencies (`uv pip install --resolution lowest-direct -e ".[test]"`).

## Conventions

- A bug fix or behavior change comes with a test; tests that run PACKMOL get the `integration` marker.
- Public APIs have NumPy-style docstrings, from which the API reference is generated; a change to a public API also updates its guide in `docs/guide/`.
- Markdown paragraphs and list items stay on one unwrapped line.
- LAMMPS writers renumber atom and bonded types against the interactions in the assembled universe, so stored type IDs need not be contiguous.
- OpenFF is not a supported `Specie` backend: its Fourier torsions and CVFF impropers clash with the OPLS-style topology and GROMACS paths.

## Changelog

Add every user-visible change under `Unreleased` in `CHANGELOG.md`, grouped as `Added`, `Changed`, `Fixed` or `Deprecated`: one unwrapped sentence per bullet, one change per bullet, leading with the affected API. Releases follow `docs/development/releasing.md`.
