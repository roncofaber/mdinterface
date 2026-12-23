# Species

A `Specie` is the fundamental unit in `mdinterface`. It holds the geometry of a single molecule or repeating unit, and optionally its force-field parameters (charges, bonds, angles, …) for LAMMPS output.

## Loading from the database

The easiest way to get a `Specie` is from the built-in database:

```python
from mdinterface.database import Water, Ion, Metal111, Graphene, NobleGas

water   = Water(model="ewald")           # modified TIP3P for Ewald electrostatics
na      = Ion("Na", ffield="Cheatham")
cl      = Ion("Cl", ffield="Cheatham")
gold    = Metal111("Au")                 # FCC (111) gold surface
grap    = Graphene()
argon   = NobleGas("Ar")
```

See the [Database guide](database.md) for a full list of available entries.

## SMILES and RDKit molecules

RDKit is a core dependency. Use the explicit `smiles=` keyword to preserve chemical connectivity, bond orders, formal charges, and stereochemistry:

```python
from mdinterface import Specie
from rdkit import Chem

ethanol = Specie(smiles="CCO", name="ETOH", seed=42)
cation = Specie(smiles="C[N+](C)(C)C", name="TMA")
from_rdkit = Specie(Chem.MolFromSmiles("C[C@H](O)C(=O)O"), seed=42)

mol = cation.to_rdkit()
smiles = ethanol.to_smiles()
mapped_smiles = ethanol.to_smiles(mapped=True)
```

Explicit mapped hydrogens in SMILES are preserved. RDKit adds any remaining hydrogens and generates a conformer with ETKDG when coordinates are absent. Existing RDKit coordinates are retained. Inputs must describe one connected species; create separate species for disconnected salts. `Specie("CO")` retains its ASE molecule-name meaning, while `Specie(smiles="CO")` creates methanol. `smiles` cannot be combined with `atoms` or `lammps_data`.

The chemical graph stays fixed when coordinates change. `Specie.graph` remains a NetworkX graph and includes bond orders for RDKit-backed structures. `to_rdkit()` returns an independent molecule in ASE atom order with current coordinates. For ASE inputs without a stored chemical graph, it attempts RDKit bond perception using the specified total charge and raises if the chemistry cannot be determined. Periodic slabs retain the existing geometric graph and do not require a molecular RDKit representation.

`nominal_charge` contains integer formal-charge annotations; `atom_map` contains unique persistent atom identifiers. These are separate from force-field partial charges. A SMILES input alone does not provide OPLS parameters or partial charges. Supply `ligpargen=True` to parameterize, or provide force-field data explicitly. Conflicting `tot_charge` or modified formal-charge annotations raise an error rather than silently changing the chemistry.

RDKit-backed inputs are passed to LigParGen as MOL files, preserving bonds and formal charges. This path requires the mdinterface-compatible LigParGen fork at commit [`ad78036`](https://github.com/roncofaber/ligpargen/commit/ad78036842318f166531be41cfcbc3563d7c5476) pinned in the [installation instructions](../installation.md); older revisions reconstruct the molecule from PDB coordinates and can lose chemical information. ASE-only inputs retain the XYZ/Open Babel path.

`repeat()` scales the stored total charge with the number of copies and retains the first copy's atom maps while assigning distinct maps to additional copies.

## Preparing molecular geometry

```python
ethanol.generate_conformer(seed=42)
energy = ethanol.minimize_geometry(max_iterations=1000)
# Or embed and minimize together, applying coordinates only if both succeed:
energy = ethanol.generate_conformer(seed=42, minimize=True)
```

`generate_conformer()` embeds a new ETKDGv3 conformer; `minimize_geometry()` applies MMFF94 to existing coordinates. Both preserve chemistry, atom maps and simulation parameters and leave coordinates unchanged on failure. Periodic, disconnected or constrained structures are rejected. MMFF94 energies are in kcal/mol and are not OPLS-AA simulation energies. See the [polymer workflow](polymer.md) for junction parameterization and charge auditing.

## Relaxation and MD with an ASE calculator

`relax_structure()` relaxes the geometry with an ASE optimizer (`FIRE`, `BFGS` or `LBFGS`) and any ASE calculator, passed as `calc` or attached with `Specie(calc=...)`. It works on a copy and returns the relaxed `ase.Atoms`; the Specie takes the new coordinates unless `update_positions=False`. The stored total charge is written to `atoms.info["charge"]`, and an optional `spin` multiplicity to `atoms.info["spin"]`, for calculators that read them. A relaxation that does not reach `fmax` within `steps` emits a warning.

For example, with the FAIRChem UMA model on the OMol task (`pip install fairchem-core`; downloading the UMA weights requires an approved Hugging Face account):

```python
from fairchem.core import FAIRChemCalculator, pretrained_mlip

predictor = pretrained_mlip.get_predict_unit("uma-s-1p1", device="cuda")  # or device="cpu"
calc = FAIRChemCalculator(predictor, task_name="omol")

ethanol = Specie(smiles="CCO", name="ETOH", seed=42)
relaxed = ethanol.relax_structure(calc=calc, spin=1, fmax=0.02)
```

UMA OMol reads `charge` and `spin` from `atoms.info`, where `spin` is the spin multiplicity: 1 for a closed-shell singlet, 2 for a doublet. Without `spin`, FAIRChem assumes a singlet and logs a warning.

`run_aimd()` runs Langevin molecular dynamics with the same calculator, `charge` and `spin` handling, starting from Maxwell-Boltzmann velocities. It also works on a copy, returns the final `ase.Atoms` and updates the Specie unless `update_positions=False`. `timestep` (fs), `temperature_K`, `friction` (1/fs, default 0.01) and `steps` set the run, and `seed` makes the velocities and thermostat noise reproducible:

```python
final = ethanol.run_aimd(calc=calc, spin=1, temperature_K=300, steps=2000, seed=1)
```

## Charge estimation

`estimate_charges(method="ligpargen")`, `estimate_charges(method="obabel")`, `estimate_charges(method="resp")`, and `estimate_OPLSAA_parameters()` use the species' stored total charge. An explicit conflicting `charge` raises an error. Set `tot_charge` when constructing a coordinate-only species; SMILES-backed species derive it from the chemical graph. Open Babel receives RDKit-backed chemistry through MOL data, and RESP receives the total charge explicitly when constructing its electronic structure calculation.

## Defining a Specie manually

For molecules not in the database, create a `Specie` from an ASE `Atoms` object and set the parameters manually:

```python
from ase import Atoms
from mdinterface import Specie

mol = Atoms("OCO", positions=[[0,0,0],[1.16,0,0],[-1.16,0,0]])
co2 = Specie(mol, charges=[-0.3298, 0.6596, -0.3298])
# ... set atom types, bonds, angles as needed
```

Bonds between the end atoms of an angle that are not chemically bonded, such as perchlorate's O-O terms across Cl, go in `extra_bonds=[Bond("O", "O", kr=33.445, r0=2.459)]`. They are written as bonds but are not graph edges, so they add no angles or dihedrals; written as bonds, they also count as bonded for LAMMPS `special_bonds` and GROMACS exclusions.

## How bonds are found

Bonds come from the SMILES, RDKit molecule or data file when there is one. For other inputs, give them as atom index pairs, or let `Specie` detect them from distances:

```python
co2 = Specie(mol, connectivity=[(0, 1), (0, 2)])  # these bonds only; [] for none
```

Detection bonds two atoms closer than the sum of their covalent radii plus 0.4 Å; `cutoff` scales the radii. A `UserWarning` names pairs within 0.1 Å of that limit and atoms with too many neighbours, such as hydrogen with two.

Bonds stay fixed when atoms move, whatever their source. After a reactive simulation, call `detect_bonds()` to find them again in the current structure:

```python
specie.run_aimd(calc=calc, steps=1000)
specie.detect_bonds()  # warns which bonds formed or broke
```

This also replaces bonds from SMILES or a data file and drops SMILES bond orders. Atom labels, types and parameters are unchanged.

Metals get no detected bonds. To change that:

| Input | Detected bonds |
|---|---|
| default | None to metals |
| `bonds=[Bond("Pt", "N", kr=..., r0=...)]` | Also Pt-N, but not Pt-Pt |
| `unbonded_elements=["Au"]` | All except those of Au |
| `unbonded_elements=[]` | All, metals included |

## Changing types

Atom, bond, angle, dihedral and improper types are immutable. `replace()` returns a changed copy, such as `Bond("O", "H", kr=450, r0=0.9572).replace(kr=500)`. To change a species' types, use its methods, which keep its atoms, interactions and kept type IDs consistent:

```python
water.update_type(water._btype[0], kr=500)  # only the named parameters change
water.set_label("O_HH", "O_W")              # or set_label({"O_HH": "O_W", "H_O": "H_W"})
```

New labels keep the element prefix before `_`, through which interactions declared by element, such as `Bond("O", "H")`, find their atoms.

Atoms that share a label share one set of parameters: `Specie` raises `ValueError` when two atom types with one label, or two interactions over the same labels, have different parameters.

Two types are equal when their class, kept type ID, elements and coefficients match, plus the mass for atom types; labels are not compared. Impropers compare only their first atom's element, so impropers with the same coefficients share a type.

## Reading a LAMMPS data file

```python
system = Specie(lammps_data="system.data")
```

The reader accepts `full` and `atomic` atom styles, `lj/cut` or `lj/charmm` pair coefficients, harmonic bonds and angles, OPLS or `multi/harmonic` dihedrals and CVFF impropers, as written by LAMMPS `write_data` or by mdinterface; other styles raise `ValueError`. `lj/charmm` rows load when their 1-4 parameters equal eps and sigma. A `Specie` stores per-type LJ parameters only, so set the mixing rule and 1-4 scaling in the LAMMPS input.

`keep_ids=True`, the default for data files, keeps the file's atom, bond, angle, dihedral and improper type IDs, including types that no atom uses. `SimCell.write_lammps()` writes them unchanged, so an input script that selects `group ... type 10` or `fix shake ... a 16` still applies to the same atoms and angles (see [Output](simcell.md#output)). Molecule IDs are kept too, including all-zero ones: the species' molecules keep their file IDs, other molecules are numbered after the highest kept ID, and tiled copies or a later species whose IDs are taken get new IDs after it, with a warning. Types that share element and parameters, such as two electrodes, stay separate. Kept types are identified by their ID and coefficients, so one file type may cover several element patterns, as wildcard torsions do.

Data files written by mdinterface 1.x leave out angles and dihedrals whose coefficients were all zero. `Specie` adds every bonded three- or four-atom path that has no angle or dihedral row as a zero-coefficient one, with a warning, and these get new types after the kept IDs. `write_lammps(zero_interactions=False)` leaves out angles, dihedrals and impropers whose force constants are zero; this changes the physics only under `special_bonds ... angle yes` or `dihedral yes`. Bonds are always written.

Pass `keep_ids=False` to merge identical types and let `write_lammps()` number them. `parameterize()`, `refine_large_topology()` and `Polymer.refine_junctions()` replace the force field, so they drop kept IDs with a warning.

## Generating OPLS-AA parameters with LigParGen

For organic molecules, `mdinterface` can call LigParGen to obtain OPLS-AA force-field parameters automatically:

```python
from mdinterface import Specie

methanol = Specie("CH3OH", ligpargen=True)
```

This requires a working LigParGen installation and the `BOSSdir` configured in `config.ini` (see [Installation](../installation.md)).

Missing LigParGen, Open Babel, or BOSS configuration and failed LigParGen runs raise `LigParGenError` with actionable setup guidance. Failed runs retain their temporary directory and `ligpargen.log` for inspection.

For an existing species, `parameterize()` assigns a complete LigParGen result atomically:

```python
cation = Specie(smiles="C[N+](C)(C)C")
report = cation.parameterize(charge_correction="none")
cation.validate_force_field()
```

Coordinates stay unchanged. The charge audit reports the initial, raw refined and final totals, formal target, residual, correction per atom and number of junctions. Charge correction is always explicit: `"none"` is the default, and `"uniform"` distributes the residual over all atoms. `ligpargen=True` uses this same parameterization path. Charge-audit totals and residuals within `1e-12 e` of zero are reported as `0.0`, without applying a numerical-noise correction or changing individual atomic partial charges.

**Large molecules (>200 atoms):** `parameterize()` splits the molecule into chemically valid capped segments and refines the junctions. `segment_size` counts caps and cannot exceed 200. All segments and expanded junction snippets are checked before any LigParGen calculation. If the molecule cannot be split safely or a junction remains too large, parameterization fails with guidance rather than sending an oversized structure to BOSS. `snippet_radius` controls junction extent, and `cap_element` selects a neutral monovalent cap. All calculations and validation must succeed before parameters are applied. `refine_large_topology()` delegates to the same workflow with the same options and report.

`validate_force_field()` checks finite charges, assigned pair coefficients, and molecular bond, angle and proper-torsion coverage. Explicit zero-valued coefficients are valid. Assigned improper coefficients are checked, but missing impropers cannot be inferred universally from connectivity. This validation does not select constraints or establish compatibility between different force-field conventions.

## OpenFF status

OpenFF-to-LAMMPS export and re-import into `Specie` have been validated, but OpenFF is not yet a supported parameterization backend. The LAMMPS data file preserves numeric coefficients but does not encode every required convention, including Fourier torsion style, mixing rules, switching behavior, and 1-4 scaling. Until mdinterface carries this metadata through system assembly and output, do not treat OpenFF-generated coefficients as OPLS coefficients or mix OpenFF and LigParGen molecular species without an independent force-field compatibility analysis.

## Polymers

`Polymer` extends `Specie` to build linear chains from one or more monomer units, including co-polymers with arbitrary sequences. See the dedicated [Polymer guide](polymer.md) for the full workflow.

## Inspecting a Specie

```python
specie.atoms          # ase.Atoms
specie.universe       # mda.Universe
print(specie)         # summary: formula, n atoms, charges, ...
```
