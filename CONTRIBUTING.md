# Contributing to mdinterface

## Development setup

Create and activate a Python environment, then install the package with its test dependencies in editable mode. This also installs the upstream PACKMOL package and executable:

```bash
pip install -e .[test]
```

Install optional dependencies only when working on the corresponding feature:

```bash
pip install -e .[resp]
pip install -e .[aimd]
```

RESP fitting also requires the platform-specific `gpu4pyscf` package, which is not installed by the `resp` extra.

Install `libarvo` separately when working on molecular volume or radius estimation.

### Full parameterization environment

Use the reproducible full environment when working on LigParGen, BOSS integration, or the planned OpenFF backend:

```bash
mamba env create -f environment-full.yml
mamba activate mdinterface-full
```

The environment uses Python 3.12 and NumPy 1.x for compatibility with the current AmberTools dependency stack. It includes CPU-only NAGL and PyTorch, AmberTools, Open Babel, OpenFF Toolkit and Interchange, PACKMOL, tests, and documentation tooling. It installs the mdinterface-compatible LigParGen fork from GitHub at the verified commit pinned in `environment-full.yml`. Developers with a sibling LigParGen checkout containing commit `ad78036` (chemistry-preserving atom reordering) can use it instead:

```bash
python -m pip install -e ../ligpargen
```

BOSS is never included in the environment and must be obtained and configured separately. Set `BOSSdir` in the platform-specific mdinterface `config.ini` or export it before running LigParGen tests.

## Tests

Run the relevant test module while developing, then run the complete suite and the linter before submitting a change:

```bash
pytest -q tests/test_builder.py
pytest -q
ruff check
```

`ruff check` uses the bug-finding rules configured in `pyproject.toml`; CI pins the ruff version.

Tests marked `integration` execute PACKMOL. Run only unit tests with `pytest -q -m "not integration"` or only integration tests with `pytest -q -m integration`. Changes to LAMMPS output should verify section structure and counts, and should load the generated data with LAMMPS when that executable is available.

Generate an informational coverage report with `pytest -q --cov=mdinterface --cov-report=term-missing`. The project does not currently enforce a coverage threshold.

CI also runs the suite on Python 3.11 with the lowest dependency versions allowed by `pyproject.toml`. Reproduce it with `uv pip install --resolution lowest-direct -e .[test]` in a fresh environment before changing a version floor.

## Documentation

Install the documentation dependencies and build the site with warnings treated strictly:

```bash
pip install -r docs/requirements.txt
mkdocs build --strict
```

Update the relevant guide when changing a documented public API or workflow. API reference pages are generated from NumPy-style docstrings, so keep public docstrings current.

## Changelog

Add every user-visible change to `CHANGELOG.md` under `Unreleased`, grouped under `Added`, `Changed`, `Fixed`, or `Deprecated`. Write one concise, unwrapped sentence per bullet and describe one observable change. Omit internal refactoring, agent instructions, contributor-only documentation, CI maintenance, and release-process changes unless they affect what package users install or receive.

See `docs/development/releasing.md` for the release process.

### GROMACS conversion checks

`pytest -q tests/test_gromacswriter.py` checks topology structure, parameter validation, molecule ordering, and unit conversions. With `gmx_d` (preferred), or `gmx`, and `lmp` on `PATH`, it also runs GROMACS preprocessing and compares single-point energies and forces against LAMMPS. Engine-dependent tests use the `integration` marker and skip when the executables are unavailable. Hosted integration CI installs both engines. `GMX_BINARY` can select a specific GROMACS executable; the packed electrolyte force comparison requires double precision. Frozen common-molecule fixtures avoid a BOSS dependency in CI. These tests use matched coordinates and explicit OPLS settings; they do not select production simulation protocols.
