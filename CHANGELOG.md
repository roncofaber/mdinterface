# Changelog

All notable changes to mdinterface are documented here.

## [Unreleased]

## [2.2.0] - 2026-12-23

Preserves the types, molecule IDs and coordinates of LAMMPS data files, and fixes graphene and hexagonal slabs, layered builds, `conmodel` ion counts and polymer junction refinement. Some scripts need changes and some systems need rebuilding: read the upgrade notes first.

### Upgrade notes
- Replace `update()`, `set_label()` and attribute assignment on `Atom`, `Bond`, `Angle`, `Dihedral` and `Improper` with `replace()`, which returns a changed copy.
- Change a species' types with `Specie.update_type()` and `Specie.set_label()`.
- Add 1 to molecule IDs in input scripts and analysis that select molecules of written data files by number.
- Rebuild systems made from `Graphene()` or another slab with a non-orthogonal cell.
- Rebuild systems made with `conmodel`.
- Rebuild systems made with `build(layered=True)` from slabs with bonds between atomic layers.
- Run `Polymer.refine_junctions()` again for chains built from explicit parameter lists.
- Give atoms with different parameters different labels.
- Pass `unbonded_elements=[]`, or declare the `Bond`, for metal complexes and oxides built from coordinates.
- Call `Specie.detect_bonds()` after reactive runs that relied on bonds changing with the coordinates.
- Replace metal labels such as `Au_AuAuAuAuAu` with `Au_` in `lj` keys and label selections.

### Added
- `Specie(connectivity=...)` takes bonded atom index pairs instead of detecting bonds, and `Specie(unbonded_elements=...)` selects elements that get no detected bonds.
- `Specie.detect_bonds()` finds the bonds again in the current structure, for example after a reactive simulation.
- Bond detection warns about pairs close to the distance limit and atoms with too many neighbours.
- `Specie.update_type()` changes named parameters of one type, and `Specie.set_label()` renames atom-type labels in the atoms, types and interactions.
- `Specie(extra_bonds=...)` takes bonds between the end atoms of an angle, written as bonds but kept out of the bond graph.
- `Specie(lammps_data=...)` and `read_lammps_data_file()` read `lj/charmm` Pair Coeffs and PairIJ Coeffs, such as LAMMPS `write_data` output for `lj/charmm/coul/long`, when the 1-4 parameters equal eps and sigma, and raise `ValueError` when they differ.
- `Specie(lammps_data=...)` adds zero-coefficient angles and dihedrals for bonded paths the file leaves out, such as mdinterface 1.x output, and `SimCell.write_lammps(zero_interactions=False)` leaves out angles, dihedrals and impropers with zero force constants.

### Changed
- Breaking: topology types are immutable values; `update()`, `set_label()`, `set_id()`, `set_resname()` and `set_formula()` are removed, and types with different kept type IDs, atom masses or classes no longer compare equal.
- Breaking: metals get no detected bonds unless a `Bond` is declared for the pair, so their labels no longer list neighbours.
- Breaking: detected bonds reach 0.4 Å beyond the covalent radii instead of 0.6 Å, which bonded H-H at 1.2 Å.
- Breaking: `SimCell.write_lammps()` numbers molecules from 1 instead of 0; indices in Python still start at 0.
- Breaking: `Specie` raises `ValueError` when atom types with one label, or interactions over the same labels, have different parameters, instead of using the last one.
- `SimCell.build()` raises `ValueError` for a solute or solvent without an amount, a cell without atoms, a prebuilt layer with a sheared XY cell, and a non-orthogonal `hijack` cell with `stack_axis="x"` or `"y"`.
- Conditions that were only logged, and so hidden by default, emit `UserWarning`.
- `build(layered=True)` keeps atomic layers joined by bonds in one molecule.
- The NetworkX floor is raised to 3.1.
- Bonded-type comments and metadata annotations of slab and prebuilt layers carry the layer's `_s{i}` suffix, so two layers of one species can be told apart.
- `SimCell.build(stack_axis="x")` and `stack_axis="y"` rotate the system instead of mirroring it, so chiral molecules keep their handedness; the former stacking coordinate now runs in reverse (`xsize - x` or `ysize - y`).
- `Specie(lammps_data=...)` keeps the file's atom, bond, angle, dihedral and improper type IDs by default, including unused types, and `SimCell.write_lammps()` writes them unchanged, so input scripts that select types by number keep working; pass `keep_ids=False` to merge identical types and renumber.
- `SimCell.write_lammps()` keeps the molecule IDs of species read with `keep_ids=True` and numbers other molecules, tiled copies and colliding IDs after the highest kept ID.
- LAMMPS data, coefficient, GROMACS `.itp`, `.top` and `.gro` files name the mdinterface version and source commit in their title or header line, and `structure.json` adds `generator.commit`.
- `SimCell.add_prebuilt()` keeps the layer's positions instead of centering it in its cell, and `Specie(lammps_data=..., pbc=True)` keeps the file's box with positions measured from its lower corner, so a periodic data file round-trips with its coordinates.
- `SimCell.write_lammps()` writes atoms outside the box wrapped into it with image flags, as LAMMPS `write_data` does, so molecules read unwrapped from image flags round-trip; files whose atoms all lie in the box are unchanged.
- `SimCell.write_lammps()` raises `ValueError` when kept type IDs of different species conflict or leave gaps.
- `write_lammps()` metadata adds a `type_ids` key with each output type's source ID, species and use; `schema_version` stays 1.
- `write_lammps_coefficients()` takes a `TypeMap` from `mdinterface.io.typemap.build_type_map()` instead of sorted type lists, and `SimCell.get_sorted_attribute()` is removed.
- `Polymer` accepts and forwards `keep_ids`.
- The LigParGen error for a missing `BOSSdir` names a leftover pre-2.0 `BOSS_CONTAINER` config key, which is no longer read.

### Fixed
- Bonds detected from coordinates stay fixed when atoms move; a stretched bond was dropped, with its angles, after a relaxation or MD run.
- Slabs with a non-orthogonal cell, such as `Graphene()`, tile to an intact lattice at every size; many sizes had mismatched rows at the Y boundary.
- `Graphene()` slabs carry their improper terms: `Improper("C")` with unset neighbours now applies to every three-coordinated atom of that label or element.
- `build(layered=True)` keeps bonds between atomic layers, which were dropped.
- `Specie.repeat()` connects bonds read from a periodic data file to the neighbouring copy instead of across the whole cell, and keeps the species' `cutoff`.
- `conmodel` places one ion per unit of the cumulative concentration, so the ion count matches the profile's integral on any grid.
- `calculate_RESP_charges()` works with pymbxas versions that name the GPU argument `is_gpu` and have no `md` module.
- `make_ase_calc_pyscf()` applies its default functional, method and GPU settings, and passes each argument to the pymbxas function that accepts it.
- `Polymer.refine_junctions()` keeps interactions declared by element or with wildcards.
- `Specie.relax_structure()`, `run_aimd()` and `repeat()` keep the attached calculator.
- `build(hijack=..., stack_axis="x")` and `"y"` keep the hijacked cell.
- `SimCell.to_ase()` accepts isotopes such as deuterium.
- `Metal111(lj=[epsilon, r0])` accepts the documented list.
- `nsolute` and `nsolvent` accept NumPy integers and arrays.
- Ring detection finishes on fused cages such as C60.
- `Polymer.refine_junctions()` applies a junction's refined parameters only to the atoms around that junction; chains built from explicit parameter lists, whose repeats share labels, also changed matching atoms at chain ends and other junctions.
- `Polymer.refine_junctions()` and `Specie.parameterize()` replace stored interactions with refined ones listed in the opposite atom order, which were ignored.
- `Perchlorate` passes `validate_force_field()` and can be written with coefficients: its O-O terms are extra bonds, so they no longer create Cl-O-O and O-O-O paths without angle types. Its oxygen label is now `O_Cl`.
- `Specie` keeps impropers whose central atom is not their lowest-numbered atom, which were silently dropped when read from a LAMMPS data file or LigParGen output.
- `SimCell.write_gromacs()` exports tiled slabs and repeated slab or prebuilt layers of one species, each as a molecule of its tiled slab, named `{resname}_s{i}` when layers share a name; `.itp` atom names are element symbols, matching the `.gro` file.
- `SimCell.add_solvent(dilate=...)` counts solvent and solute for the undilated box, so `concentration` no longer multiplies the solute count by `dilate`, and regions no longer overpack the solvent.
- `SimCell.build()` skips slab layers with `nlayers=0` instead of raising `AttributeError`, and `populate_box()` returns `None` without running PACKMOL when every count is zero.
- `make_solvent_box()` accepts a tuple or array `volume`.
- `DATAWriter` header counts only interactions inside the written selection, and rows without charges are labelled `Atoms # molecular`.
- `Specie(lammps_data=...)` reads header type counts separated by tabs.
- `SimCell.add_prebuilt()` no longer tiles a layer whose cell is smaller than the requested XY size; the layer keeps its own cell.
- `SimCell.write_lammps()` with coefficients writes data files with the permissions set by the umask instead of `0600`, which hid them from group members on shared storage.
- `load_config()` reads `config.ini` from `MDINT_CONFIG_DIR` when it is set, so the file read matches the path named in the LigParGen `BOSSdir` error.

## [2.1.0] - 2026-12-01

Requires Python 3.11 and makes solvent building reproducible and explicit: seeds cover PACKMOL, molecule counts are rounded and reported, and impossible requests raise instead of silently dropping molecules. Relaxation and MD work with any ASE calculator, and LAMMPS data files written by LAMMPS or mdinterface read back reliably.

### Added
- `mdinterface.MDInterfaceDeprecationWarning` marks deprecated options and subclasses `FutureWarning` so the warnings are visible by default.
- `run_aimd()` and `Specie.run_aimd()` accept `seed` to reproduce the initial velocities and thermostat noise.

### Changed
- mdinterface requires Python 3.11 or newer.
- Dependency floors are raised to tested releases (MDAnalysis 2.7.0, ASE 3.23.0, NumPy 1.23.2, NetworkX 2.6.2 and SciPy 1.9.2, now declared directly), and the `configparser` backport is no longer installed.
- The undocumented `mdinterface.read` trajectory modules and the `mdinterface.utils.poisson` and `mdinterface.utils.units` helpers are removed; use mdatlas for LAMMPS trajectory analysis.
- `populate_box()` no longer accepts the `"zfixed"` instruction, which ignored its coordinates and placed molecules anywhere along z.
- `make_solvent_box()` no longer accepts `species` and takes keyword arguments only.
- `Specie` names are no longer truncated to 4 characters, so default names are the full chemical formula.
- `SimCell.write_lammps()` labels data-file sections with style comments such as `Atoms # full` and `Dihedral Coeffs # opls`, so files identify their parameter format.
- `Specie.relax_structure()`, `run_aimd()` and `Specie.run_aimd()` use any ASE calculator, passed as `calc` or attached, and raise `ValueError` when there is none, instead of always loading FAIRChem UMA on a CUDA device for MD.
- `Specie.relax_structure(charge=...)` raises `ValueError` when the charge conflicts with the stored total charge, as the charge-estimation methods do.
- `run_aimd()` and `Specie.run_aimd()` default to a Langevin friction of 0.01 /fs, replacing 0.1 /fs and 0.001 /fs respectively.
- `run_aimd()` and `Specie.run_aimd()` no longer fix the center of mass by default, following ASE's recommendation for correct NVT sampling; pass `fixcm=True` to restore it.

### Fixed
- `Specie(lammps_data=...)` and `read_lammps_data_file()` read LAMMPS `write_data` output and mdinterface's own exports, including atomic-style files, five-term `multi/harmonic` dihedrals, velocities, type labels, `PairIJ Coeffs`, unsorted atom IDs and files without coefficient sections, whose parameters load unset with a logged warning.
- `read_lammps_data_file()` raises `ValueError` for unsupported sections, styles or coefficient layouts, including OpenFF Fourier torsions, instead of misreading them.
- `SimCell.write_lammps(atom_style="atomic")` omits bonded topology and bonded coefficients, which LAMMPS rejects for the atomic style.
- `SimCell.write_lammps()` raises `ValueError` for atom styles other than `full` or `atomic` instead of writing an empty Atoms section.
- `SimCell.build()` assigns packed molecules to species by packing order, so molecules no longer receive another species' topology when names coincide.
- `SimCell.build()` raises an error when PACKMOL output does not match the packing instructions instead of silently dropping molecules.
- `SimCell` layer methods raise `ValueError` when a different species reuses a name already in the cell.
- Repeated `SimCell.build()` calls tile and size the cell from the requested `xysize` instead of the previous build's final, possibly axis-permuted, dimensions.
- `SimCell.build(hijack=...)` raises `ValueError` when the atom count differs from the built system and warns when element symbols differ, instead of failing with a NumPy shape error or silently mapping the topology onto the wrong atoms.
- `populate_box()` rejects unknown instruction types before running PACKMOL and names the valid types.
- Deprecated `solute_pos` values (`"box"`, `"left"`, `"right"`) warn at the `SimCell.add_solvent()` call instead of emitting a `DeprecationWarning` that Python hid from users.
- `SimCell.add_solvent(seed=...)` and `make_solvent_box(seed=...)` also seed PACKMOL and `conmodel` placement, so the same seed reproduces identical coordinates.
- `concentration` and `density` are converted to molecule counts by rounding instead of truncating, which underfilled small boxes, and `ratio` with `nsolvent` gives exactly `nsolvent` molecules.
- Molecule counts derived from `concentration`, `density` or `ratio` are logged, and a warning is emitted when rounding moves them more than 10% from the request.
- A positive `concentration` or a `ratio` entry that yields no molecules raises `ValueError` instead of silently adding none or one.
- `conmodel` solute placement raises `ValueError` when a molecule cannot be placed instead of silently dropping it.
- `Specie.relax_structure()` and `Specie.run_aimd()` work on a copy, return the final `ase.Atoms` and update the Specie only when `update_positions=True`, which `run_aimd` previously ignored.
- `Specie.relax_structure()` and `Specie.run_aimd()` no longer write spin multiplicity 0 to `atoms.info["spin"]` by default, an unphysical input that FAIRChem UMA accepted.
- `relax_structure()` warns when the optimizer does not converge instead of only logging it.

## [2.0.1] - 2026-09-28

Fixes GROMACS topology generation and validation for single- and multi-species systems, with LAMMPS/GROMACS energy and force regression coverage. Charge audits now report numerical noise near zero as `0.0` without changing atomic partial charges.

### Fixed
- Parameterization and polymer charge audits normalize numerical noise within `1e-12 e` of zero without altering atomic partial charges.
- GROMACS exports restore scaled 1-4 interactions using explicit pairs derived from bond connectivity, including zero-valued torsions.
- `SimCell.write_gromacs()` writes shared atom types before molecule definitions so mixed-species topologies can be preprocessed.
- GROMACS system topologies preserve consecutive molecule order to match the coordinate file.
- GROMACS exports reject incomplete or unsupported parameters and conflicting species definitions before writing files.
- `SimCell.write_gromacs()` rejects assembled residues whose atom types, charges, masses, or atom counts differ from their species definitions.

## [2.0.0] - 2026-09-28

Makes `SimCell` the sole system builder, removing the deprecated `SimulationBox` and `BoxBuilder` APIs and adding spatially constrained solvent regions and optional LAMMPS structural metadata. This major release also changes explicit centering behavior, requires Python 3.10 or newer, and adds RDKit molecular preparation, atomic force-field parameterization, export validation, and improved external-tool diagnostics.

### Added
- `Specie.parameterize()` applies complete LigParGen results atomically and returns a charge audit for direct or segmented parameterization.
- `Specie.mark_attachment_sites()` selects validated polymer leaving atoms using atom maps.
- `Specie.validate_force_field()` and coefficient-bearing LAMMPS exports check parameter completeness, with optional `expected_charge` validation at export.
- `Specie.generate_conformer()` and `minimize_geometry()`, inherited by `Polymer`, provide separate or combined RDKit embedding and MMFF94 minimization while preserving simulation parameters.
- A mapped-SMILES polymer example prepares and parameterizes a charged chain and exports it with counterions.
- `Specie(smiles=...)` and RDKit molecule inputs preserve chemical graphs, formal charges, stereochemistry, and atom maps, with `to_rdkit()` and `to_smiles()` conversion.
- `SimCell.write_lammps(metadata=...)` optionally exports versioned structural JSON with final atom/type IDs, species groups, connectivity, coefficients and a data-file checksum, without choosing simulation settings.
- `Sphere`, `Box`, and `Cylinder` regions for spatially constrained PACKMOL placement
- `Region.fill()` for assigning content to a region
- `SimCell.add_solvent(regions=...)` for spatially heterogeneous solvent layers
- Nested regions through `Region.fill(regions=...)`
- Reproducible automatic region placement through `center="random"` and `SimCell.add_solvent(seed=...)`

### Changed
- `Polymer` inherits force-field parameters from `Specie` monomers with distinct labels per repeat unless explicit topology overrides are supplied.
- Large-molecule parameterization uses explicit charge-correction options and checks capped segment and expanded junction sizes before running LigParGen.
- `Polymer.refine_junctions(snippet_radius=..., charge_correction=..., cap_element=...)` replaces `refine_polymer_topology()` and returns a charge audit, with public `junction_bonds` for connectivity.
- The piperion example prepares geometry with RDKit and prints the refinement charge audit instead of recommending a neutral-charge ML relaxation for an ionic chain.
- RDKit is now a required core dependency for molecular graph handling and SMILES support.
- `Polymer` preserves explicit junction bonds and validates monomer chemistry instead of deriving junction connectivity from coordinates.
- RDKit-backed LigParGen inputs use MOL files, and installation instructions and the full environment pin the compatible fork to commit `ad78036` to preserve chemistry during atom reordering.
- `SimulationBox`, its module `mdinterface.simulationbox`, and the `BoxBuilder` alias are removed; migrate to `SimCell` using the 2.0 migration guide.
- Legacy examples are removed from the repository and source distribution; current examples use `SimCell` and `Polymer`.
- `SimCell.build(center=True)` now places the first layer at the box midpoint instead of across the periodic boundary; the default remains `False`.
- Minimum supported Python version is now 3.10
- Supported Python versions are now tested through Python 3.14
- PACKMOL is now installed automatically from its upstream PyPI package
- Importing `mdinterface` no longer loads optional AIMD and plotting dependencies or reads user configuration
- PACKMOL execution and output failures now raise `PackmolError` with retained diagnostic file locations instead of returning `None`
- LigParGen setup, execution, and output failures now raise `LigParGenError` with actionable installation or configuration guidance and retained diagnostic file locations
- `build.box.populate_box()` now accepts `Specie` objects and returns `ase.Atoms`
- PACKMOL templates now use ASE instead of MDAnalysis, eliminating PDB-completeness warnings for temporary files

### Fixed
- Source distributions include the full parameterization environment and MkDocs configuration referenced by the bundled setup instructions.
- SMILES parsing preserves explicit hydrogen atom maps used to select polymer attachment sites.
- `Specie.repeat()` scales the stored molecular charge and preserves the original copy's atom maps.
- Junction refinement retains distinct improper assignments with identical coefficients.
- Database ions retain their formal molecular charge independently of scaled force-field partial charges.
- LAMMPS coefficient export uses unique temporary files instead of overwriting `tmp_data.lammps` in the working directory.
- Explicit zero-valued bonded parameters are retained instead of being discarded during type mapping.
- Imported LAMMPS bond connectivity survives trajectory coordinate updates, atom reordering, and `Specie.repeat()` without distance-based bond inference.
- Junction refinement leaves the original chain unchanged if any parameterization fails.
- Charge estimation uses the stored molecular charge, rejects conflicting overrides, and passes the charge through the Open Babel and RESP backends.
- `Specie(ligpargen=True)` now retains the partial charges returned by parameterization.
- Polymer refinement preserves charged groups, uses neutral snippet caps, and no longer reuses parameters based only on element strings.
- The piperion example locates its charged nitrogen correctly and validates charge neutrality after refinement.
- Nested regions now remain inside their parent's actual shape, including randomly placed regions.
- `Region.fill()` validates content parameters, and solvent mixtures reject ambiguous scalar counts without a mixing ratio instead of silently omitting species.
- Bulk solutes now exclude filled regions and use the remaining volume for concentration-based counts; incompatible fixed-center and concentration-profile placement raises an error.
- Water model documentation now describes `Water(model="ewald")` as modified TIP3P for Ewald electrostatics (its parameters were always TIP3P-Ewald, not SPC/E) and no longer swaps variable names in the database guide
- Slab tiling producing cells smaller than the requested XY dimensions when the nearest repeat count rounded down
- Spurious MDAnalysis topology-guessing warnings in `Specie.to_universe()` and `build.box.populate_box()`
- Missing `elements` topology data in universes created by `Specie.to_universe()`
- Region-constrained PACKMOL placements exceeding requested boundaries because of loose default solver precision
- Wheels including repository documentation, examples, tests, and local planning files because package discovery was not limited to `mdinterface`
- Missing `mdinterface/config.ini` in wheels, which broke the default configuration fallback after installation

### Deprecated
- `add_solvent(solute_pos="left"/"right")` - pass an equivalent `Region`, such as `Box.from_bounds(...)`, instead

---

## [1.5.4] - 2026-08-12

Automates PyPI releases with a test gate and a required changelog summary, and fixes `SimulationBox` crashing on its most common usage (density-based single solvent) while making its deprecation warning actually visible.

### Changed
- Release process: `publish.yml` replaced by `release.yml` - now runs the test suite and requires a changelog summary paragraph before publishing to PyPI, and creates a draft (not published) GitHub release with changelog-sourced notes instead of autogenerated commit notes
- `.github/workflows/release.yml` also accepts manual `workflow_dispatch` (with a `tag` input) for re-running a release without re-tagging

### Added
- `.claude/skills/release` documenting the version-bump/changelog/tag procedure
- `scripts/extract_changelog_summary.py` for extracting a version's changelog summary paragraph

### Deprecated
- `SimulationBox` now emits a `DeprecationWarning` on construction; use `SimCell` instead

### Fixed
- `simulationbox.py` called `warnings.filterwarnings('ignore')` at import time, silently suppressing all warnings process-wide for the rest of the program (including the existing `BoxBuilder` deprecation warning and this module's own warnings) - removed
- `SimulationBox` crashed with `AttributeError: AtomGroup has no attribute get_masses` when using a single solvent with density (no `ratio`/`nsolvent`) - its most common usage

---

## [1.5.3] — 2026-07-09

### Fixed
- `NameError` in `DATAWriter` when `convert_units=False` (`coordinates` and `triv` were only assigned inside the conditional branch)
- Improper type label in LAMMPS coefficient output was silently truncated to the first atom; now writes the full four-atom type string
- `NameError` in `Specie.estimate_charges(assign=True)` for non-RESP methods (`atoms` was only defined in the RESP branch)
- Wrong return-type annotation on `SimCell._stack_layers` (declared 2-tuple, returns 3-tuple)
- `map_impropers(None)` returned a 2-tuple instead of the consistent 3-tuple returned by all other `map_*` functions
- Dead unreachable error-checking code removed from `generate_missing_interactions`

### Changed
- Canonical repository moved from GitLab to GitHub
- Deployment: tag/version consistency check and GitHub Release creation added to publish workflow
- Deployment: docs workflow now only rebuilds when source files change

---

## [1.5.2] — 2026-03-31

### Fixed
- Topology label mismatch for large molecules in LigParGen segmentation

---

## [1.5.1] — 2026-03-31

### Added
- GitHub Actions workflow for automated PyPI publishing on version tags
- GROMACS output: `write_gromacs_itp`, `write_gromacs_top`, `Specie.write_gro()`
- `refine_large_specie_topology` for LigParGen parameterisation of molecules with more than 200 atoms
- `Specie.write_gro()` for writing GROMACS structure files
- `BOSSdir` config key supporting local install, container, and direct-path modes

### Fixed
- Junction LJ type correction in segment and polymer refinement
- Docs CI: use `--no-deps` to avoid building compiled dependencies (libarvo)
- PACKMOL and LigParGen now use a temp directory; kept on failure for inspection

### Changed
- `libarvo` made optional; only required for volume/radius estimation
- Logging style updated throughout; improved SimCell and externals API docs

---

## [1.5.0] — 2026-02-01

### Added
- MkDocs documentation site with Material theme
- Polymer guide and reorganised examples
- `SimCell` fluent builder API (replaces `BoxBuilder`)
- Multi-solvent support with `ratio` and mixed `nsolvent` lists
- `solvent.py` extracted from `build.py` for clarity
- `dilate` and `packmol_tolerance` parameters on `add_solvent`
- `hijack`, `stack_axis`, `match_cell` options on `SimCell.build()`
- Logging infrastructure with `set_verbosity` and structured headers

### Changed
- `ions`/`nions` renamed to `solute`/`nsolute` throughout
- `populate_with_ions` renamed to `populate_solutes`
- `BoxBuilder` retained as a deprecated alias for `SimCell`
- Examples reorganised into `simulation_box/` and `box_builder/` subfolders

### Fixed
- Duplicate log output caused by missing `propagate=False`
- Mutable default arguments in several functions

---

## [1.4.0]

### Added
- Initial `BoxBuilder` fluent API for multi-layer simulation box assembly
- `to_ase()` output method
- Noble gases in database

### Fixed
- Shell injection and insecure temp file naming
- Bare `except` clauses replaced throughout
- Raise-string bugs fixed
- Improper detection corrected

---
