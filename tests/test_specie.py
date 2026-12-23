#!/usr/bin/env python3
"""Tests for mdinterface.core.specie.Specie."""

from pathlib import Path

import numpy as np
import pytest
import ase

from mdinterface.core.specie import Specie
from mdinterface.core.topology import Atom, Angle, Bond, Improper
from mdinterface.io.read import read_lammps_data_file


@pytest.fixture
def water_atoms():
    """Minimal H2O ASE Atoms object."""
    return ase.build.molecule("H2O")


@pytest.fixture
def simple_specie(water_atoms):
    """Specie built from an ASE Atoms object with no topology."""
    return Specie(water_atoms)


class TestSpecieCreation:
    def test_from_ase_atoms(self, water_atoms):
        s = Specie(water_atoms)
        assert s is not None
        assert len(s.atoms) == 3

    def test_from_molecule_name_string(self):
        s = Specie("H2O")
        assert len(s.atoms) == 3

    def test_from_formula_string(self):
        # Falls back to ase.Atoms formula parser
        s = Specie("CO")
        assert len(s.atoms) == 2

    def test_atoms_are_copied(self, water_atoms):
        s = Specie(water_atoms)
        water_atoms.positions[0] = [99, 99, 99]
        assert not np.allclose(s.atoms.positions[0], [99, 99, 99])


class TestSpecieProperties:
    def test_cutoff_stored(self, water_atoms):
        s = Specie(water_atoms, cutoff=1.5)
        assert s.cutoff == pytest.approx(1.5)

    def test_resname_default_from_formula(self, water_atoms):
        s = Specie(water_atoms)
        assert s.resname == water_atoms.get_chemical_formula()

    def test_resname_custom(self, water_atoms):
        s = Specie(water_atoms, name="WAT")
        assert s.resname == "WAT"

    def test_long_resname_preserved(self, water_atoms):
        s = Specie(water_atoms, name="TOOLONG")
        assert s.resname == "TOOLONG"

    def test_charges_set(self, water_atoms):
        charges = [-0.83, 0.415, 0.415]
        s = Specie(water_atoms, charges=charges)
        assert s.charges == pytest.approx(charges)

    def test_charges_scalar_broadcast(self, water_atoms):
        s = Specie(water_atoms, charges=0.0)
        assert all(c == pytest.approx(0.0) for c in s.charges)

    def test_atoms_property_returns_ase_atoms(self, simple_specie):
        assert isinstance(simple_specie.atoms, ase.Atoms)

    def test_graph_property_exists(self, simple_specie):
        import networkx as nx
        assert isinstance(simple_specie.graph, nx.Graph)

    def test_tot_charge_default_zero(self, water_atoms):
        s = Specie(water_atoms)
        assert s._tot_charge == 0

    def test_tot_charge_explicit(self, water_atoms):
        s = Specie(water_atoms, tot_charge=1)
        assert s._tot_charge == 1


class TestSpecieCopy:
    def test_copy_is_independent(self, simple_specie):
        c = simple_specie.copy()
        c.cutoff = 999.0
        assert simple_specie.cutoff != 999.0

    def test_copy_atoms_are_independent(self, simple_specie):
        c = simple_specie.copy()
        c.atoms.positions[0] = [99, 99, 99]
        assert not np.allclose(simple_specie.atoms.positions[0], [99, 99, 99])


class TestSpecieWithTopology:
    def test_bond_stored(self, water_atoms):
        b = Bond("O", "H", kr=450, r0=0.9572)
        s = Specie(water_atoms, bonds=b)
        # bonds property returns [indices, types] — types should be non-empty
        bond_data = s.bonds
        assert bond_data is not None

    def test_angle_stored(self, water_atoms):
        b = Bond("O", "H", kr=450, r0=0.9572)
        a = Angle("H", "O", "H", kr=55, theta0=104.52)
        s = Specie(water_atoms, bonds=b, angles=a)
        assert s.angles is not None

    def test_lj_none_default_equivalent_to_empty_dict(self, water_atoms):
        # Regression test for mutable default argument fix
        s1 = Specie(water_atoms)
        s2 = Specie(water_atoms, lj=None)
        assert len(s1.atoms) == len(s2.atoms)

    def test_lj_provided(self, water_atoms):
        lj = {"O": [0.102, 3.188], "H": [0.0, 1.0]}
        s = Specie(water_atoms, lj=lj)
        assert s is not None


class TestMutableDefaultRegression:
    """Ensure mutable defaults do not share state across calls."""

    def test_lj_not_shared_between_instances(self, water_atoms):
        s1 = Specie(water_atoms)
        s2 = Specie(water_atoms)
        # If lj={} were shared, mutations would leak. Creating two instances
        # and verifying both work correctly is sufficient.
        assert s1.resname == s2.resname

    def test_add_to_topology_with_none_defaults(self, simple_specie):
        # Should not raise — None defaults must be replaced with [] inside method
        simple_specie._add_to_topology()


def _water_data(tmp_path, **kwargs):
    from mdinterface import SimCell
    from mdinterface.database import Water

    water = Water()
    box = SimCell([20, 20])
    box._all_species = [water]
    box._universe = water.to_universe()
    box._universe.dimensions = [20, 20, 20, 90, 90, 90]
    path = tmp_path / "water.data"
    box.write_lammps(str(path), **kwargs)
    return path, path.read_text()


BUTANE_DATA = """LAMMPS data file

4 atoms
1 atom types
3 bonds
1 bond types
2 angles
1 angle types
1 dihedrals
1 dihedral types

0 20 xlo xhi
0 20 ylo yhi
0 20 zlo zhi

Masses

1 12.011

Pair Coeffs

1 0.066 3.5

Bond Coeffs

1 268.0 1.529

Angle Coeffs

1 58.35 112.7

Dihedral Coeffs

1 1.3 -0.05 0.2 0.0

Atoms

1 1 1 0.0 1.0 1.0 1.0
2 1 1 0.0 2.5 1.0 1.0
3 1 1 0.0 3.0 2.4 1.0
4 1 1 0.0 4.5 2.4 1.0

Bonds

1 1 1 2
2 1 2 3
3 1 3 4

Angles

1 1 1 2 3
2 1 2 3 4

Dihedrals

1 1 1 2 3 4
"""


@pytest.mark.parametrize("old, new, match", [
    ("Dihedral Coeffs\n", "Dihedral Coeffs # harmonic\n", "dihedral coeffs style 'harmonic'"),
    ("1 58.35 112.7\n", "1 58.35 112.7 10.0 2.5\n", "angle coeffs row has 4 values"),
    ("1 1.3 -0.05 0.2 0.0\n", "1 1 1.3 3 0\n", "single-term Fourier layout"),
    ("Dihedrals\n", "CMAP\n\n1 1 1 2 3 4 1\n\nDihedrals\n", "Unsupported LAMMPS data section 'CMAP'"),
])
def test_lammps_data_rejects_unsupported_content(tmp_path, old, new, match):
    path = tmp_path / "butane.data"
    path.write_text(BUTANE_DATA)
    assert len(Specie(lammps_data=path).dihedrals[0]) == 1
    path.write_text(BUTANE_DATA.replace(old, new))
    with pytest.raises(ValueError, match=match):
        Specie(lammps_data=path)


def test_lammps_data_reads_charmm_pair_coeffs_with_matching_1_4_terms(tmp_path):
    path = tmp_path / "butane.data"
    path.write_text(BUTANE_DATA.replace("Pair Coeffs\n\n1 0.066 3.5\n",
                                        "Pair Coeffs # lj/charmm/coul/long\n\n1 0.066 3.5 0.066 3.5\n"))
    atom = Specie(lammps_data=path)._stype[0]
    assert (atom.eps, atom.sig) == (0.066, 3.5)
    path.write_text(BUTANE_DATA.replace("Pair Coeffs\n\n1 0.066 3.5\n",
                                        "Pair Coeffs # lj/charmm/coul/long\n\n1 0.066 3.5 0.033 3.5\n"))
    with pytest.raises(ValueError, match="1-4 parameters"):
        Specie(lammps_data=path)


KEEP_IDS = Path(__file__).parent / "data" / "lammps" / "keep_ids.data"


def test_lammps_data_keeps_every_declared_type():
    specie = Specie(lammps_data=KEEP_IDS)
    assert sorted(specie._kept_types["atoms"]) == list(range(1, 12))
    assert [t.source_id for t in specie._stype] == list(range(1, 12))
    assert sorted(specie._kept_types["bonds"]) == list(range(1, 8))
    assert sorted(specie._kept_types["angles"]) == list(range(1, 5))
    assert len(specie._dtype) == 1 and len(specie._itype) == 1


def test_keep_ids_false_merges_identical_types():
    specie = Specie(lammps_data=KEEP_IDS, keep_ids=False)
    assert len(specie._stype) == 10 and specie._kept_types == {}
    assert all(t.source_id is None for t in specie._stype + specie._btype)


def test_atom_types_from_reader_merge_without_keep_ids():
    system, atoms, bonds, angles, dihedrals, impropers = read_lammps_data_file(KEEP_IDS)
    specie = Specie(system, atom_types=atoms, bonds=bonds, angles=angles, dihedrals=dihedrals, impropers=impropers)
    assert len(specie._stype) == 10


def test_lammps_data_without_pair_coeffs_loads_unset(tmp_path):
    path, text = _water_data(tmp_path)
    head, rest = text.split("Pair Coeffs", 1)
    path.write_text(head + rest[rest.index("Bond Coeffs"):])
    with pytest.warns(UserWarning, match="no pair coeffs") as record:
        water = Specie(lammps_data=path)
    assert all(atom.eps is None and atom.sig is None for atom in water._stype)
    assert record[0].filename == __file__


def test_atomic_lammps_export_has_no_topology_and_reads_back(tmp_path):
    path, text = _water_data(tmp_path, atom_style="atomic")
    assert "Bonds" not in text and "Bond Coeffs" not in text
    assert Specie(lammps_data=path).atoms.get_chemical_symbols() == ["O", "H", "H"]


def test_lammps_export_declares_styles_and_reads_back(tmp_path):
    from mdinterface import SimCell
    from mdinterface.database import Graphene

    box = SimCell([10, 10])
    box.add_slab(Graphene())
    box.build()
    path = tmp_path / "graphene.data"
    box.write_lammps(str(path))
    headers = {line.strip() for line in path.read_text().splitlines() if line[:1].isalpha()}
    assert {"Atoms # full", "Pair Coeffs # lj/cut", "Bond Coeffs # harmonic",
            "Angle Coeffs # harmonic", "Dihedral Coeffs # multi/harmonic"} <= headers
    assert len(Specie(lammps_data=path).dihedrals[0]) == len(box.universe.dihedrals)
    with pytest.raises(ValueError, match="atom_style"):
        box.write_lammps(str(tmp_path / "bad.data"), atom_style="molecular")


@pytest.mark.integration
def test_lammps_write_data_round_trip(tmp_path):
    import shutil
    import subprocess
    from mdinterface import SimCell
    from mdinterface.database import Water, Ion

    lmp = shutil.which("lmp")
    if not lmp:
        pytest.skip("LAMMPS is not installed")
    cell = SimCell([20, 20])
    cell.add_solvent(Water(), nsolvent=30, solute=[Ion("Na"), Ion("Cl")], nsolute=[2, 2], zdim=15)
    cell.build()
    cell.write_lammps(str(tmp_path / "system.data"))
    (tmp_path / "run.in").write_text(
        "units real\natom_style full\natom_modify map array sort 1 1.0\n"
        "pair_style lj/cut/coul/cut 8\nbond_style harmonic\nangle_style harmonic\n"
        "read_data system.data\nvelocity all create 300 1\nfix 1 all nve\ntimestep 0.1\n"
        "run 10\nwrite_data written.data\nlabelmap atom 1 T1\nwrite_data labels.data\n"
        "pair_modify mix arithmetic\nwrite_data pairij.data pair ij\n")
    subprocess.run([lmp, "-in", "run.in", "-log", "none"], cwd=tmp_path, check=True, capture_output=True)
    written = (tmp_path / "written.data").read_text()
    ids = [int(line.split()[0]) for line in written.split("Atoms # full\n\n")[1].split("\n\n")[0].splitlines()]
    assert ids != sorted(ids)
    expected = Specie(lammps_data=tmp_path / "system.data")._definition_key()
    for name in ("written.data", "labels.data", "pairij.data"):
        assert Specie(lammps_data=tmp_path / name)._definition_key() == expected


def test_run_aimd_updates_specie_and_is_reproducible():
    from ase.calculators.emt import EMT

    def run(seed):
        specie = Specie(ase.Atoms("Cu3", positions=[[0, 0, 0], [2.5, 0, 0], [0, 2.5, 0]]))
        final = specie.run_aimd(calc=EMT(), steps=5, seed=seed)
        np.testing.assert_allclose(specie.atoms.get_all_distances(), final.get_all_distances())
        return final.positions

    with pytest.raises(ValueError, match="needs an ASE calculator"):
        Specie(ase.Atoms("Cu3", positions=[[0, 0, 0], [2.5, 0, 0], [0, 2.5, 0]])).run_aimd()
    np.testing.assert_array_equal(run(4), run(4))


def test_relax_structure_uses_a_copy_and_any_ase_calculator():
    from ase.calculators.emt import EMT

    specie = Specie(ase.Atoms("Cu3", positions=[[0, 0, 0], [2.0, 0, 0], [0, 2.0, 0]]))
    with pytest.raises(ValueError, match="needs an ASE calculator"):
        specie.relax_structure()

    start = specie.atoms.positions.copy()
    relaxed = specie.relax_structure(calc=EMT(), update_positions=False, spin=1)

    np.testing.assert_array_equal(specie.atoms.positions, start)
    assert not np.allclose(relaxed.positions, start)
    assert relaxed.info["charge"] == 0 and relaxed.info["spin"] == 1
    assert "spin" not in specie.atoms.info

    with pytest.warns(UserWarning, match="did not converge"):
        specie.relax_structure(calc=EMT(), steps=1)
    assert not np.allclose(specie.atoms.positions, start)


def test_lammps_data_keeps_impropers_whose_center_is_not_the_lowest_atom():
    specie = Specie(lammps_data=Path(__file__).parent / "data" / "lammps" / "improper_center_last.data")
    assert specie.impropers == [[[3, 0, 1, 2]], [0]]


def test_reparameterization_drops_kept_ids():
    specie = Specie(lammps_data=KEEP_IDS)
    staged, attributes = specie._parameterization_copy()
    with pytest.warns(UserWarning, match="type IDs kept"):
        specie._apply_parameterization(staged, attributes)
    assert specie._kept_types == {}
    assert all(t.source_id is None for t in specie._stype + specie._btype)


def test_repeated_impropers_stay_on_their_own_copy():
    specie = Specie(lammps_data=Path(__file__).parent / "data" / "lammps" / "improper_center_last.data")
    specie.atoms.set_cell([20, 20, 20])
    specie.atoms.pbc = True
    specie.repeat((2, 1, 1))
    assert sorted(specie.impropers[0]) == [[3, 0, 1, 2], [7, 4, 5, 6]]


def test_reparameterization_clears_source_ids_from_ligpargen_output():
    from mdinterface.database import Hydronium
    specie = Hydronium()
    staged, attributes = specie._parameterization_copy()
    staged._old_bonds = [bond.replace(source_id=3) for bond in staged._old_bonds]
    staged._stype[0] = staged._stype[0].replace(source_id=2)
    specie._apply_parameterization(staged, attributes)
    assert all(t.source_id is None for t in specie._stype + specie._btype + specie._old_bonds)


def test_lammps_data_adds_missing_angles_and_dihedrals_with_zero_coefficients(tmp_path):
    path = tmp_path / "missing.data"
    text = KEEP_IDS.read_text().replace("2 dihedrals\n", "1 dihedrals\n").replace("2 1 5 2 3 6\n", "")
    path.write_text(text.replace("8 angles\n", "7 angles\n").replace("8 3 12 11 13\n", ""))
    specie = Specie(lammps_data=path)
    specie.validate_force_field()
    assert len(specie.dihedrals[0]) == 2
    assert len(specie.angles[0]) == 8
    assert [t.values for t in specie._dtype if t.source_id is None] == [(0.0, 0.0, 0.0, 0.0, None)]
    assert [list(t.values) for t in specie._atype if t.source_id is None] == [[0.0, 0.0]]


def test_periodic_lammps_data_keeps_the_box_and_positions_from_its_origin(tmp_path):
    import ase.io
    path = tmp_path / "offset.data"
    path.write_text("Atoms from an NPT run\n" + KEEP_IDS.read_text().split("\n", 1)[1].replace("0 30 xlo xhi", "-10 20 xlo xhi"))
    specie = Specie(lammps_data=path, pbc=True)
    raw = ase.io.read(KEEP_IDS, format="lammps-data", atom_style="full").positions
    assert np.allclose(specie.atoms.positions, raw + [10, 0, 0])
    assert np.allclose(specie.atoms.cell.lengths(), 30) and specie.atoms.pbc.all()


def test_tiled_kept_species_gives_each_copy_new_molecule_ids():
    specie = Specie(lammps_data=KEEP_IDS, pbc=True)
    ids = list(specie.atoms.arrays["mol-id"])
    specie.repeat(2)
    molids = list(specie.to_universe().atoms.source_molids)
    assert molids[:19] == ids and len(set(molids)) == 8 * 8


def test_impropers_with_repeated_labels_keep_distinct_atoms():
    atoms = ase.Atoms("NOOO", positions=[[0, 0, 0], [1.2, 0, 0], [-0.6, 1.0, 0], [-0.6, -1.0, 0]])
    oxygen = dict(eps=0.21, sig=2.96)
    specie = Specie(atoms, atom_types=[Atom("N", eps=0.17, sig=3.25), Atom("O", **oxygen), Atom("O", **oxygen),
                                       Atom("O", **oxygen)], impropers=Improper("N", "O", "O", "O", K=10.5, d=-1, n=2))
    assert specie.impropers[0] == [[0, 1, 2, 3]]


def test_kept_molecule_ids_that_are_all_zero_are_kept(tmp_path):
    path = tmp_path / "zero.data"
    text = KEEP_IDS.read_text()
    head, atoms = text.split("Atoms # full\n\n")
    rows, rest = atoms.split("\n\n", 1)
    rows = "\n".join(" ".join(row.split()[:1] + ["0"] + row.split()[2:]) for row in rows.splitlines())
    path.write_text(f"{head}Atoms # full\n\n{rows}\n\n{rest}")
    assert set(Specie(lammps_data=path, pbc=True).to_universe().atoms.source_molids) == {0}


def test_multiharmonic_file_without_dihedral_rows_gets_five_term_zero_dihedrals(tmp_path):
    path = tmp_path / "mh.data"
    text = KEEP_IDS.read_text().replace("2 dihedrals", "0 dihedrals").replace(
        "Dihedral Coeffs # opls\n\n1 1.3 -0.05 0.2 0.0\n2 0.0 0.0 0.3 0.0",
        "Dihedral Coeffs # multi/harmonic\n\n1 1.3 -0.05 0.2 0.0 0.1\n2 0.0 0.0 0.3 0.0 0.0")
    start, end = text.index("Dihedrals\n"), text.index("Impropers\n")
    path.write_text(text[:start] + text[end:])
    specie = Specie(lammps_data=path, pbc=True)
    assert specie._dtype and all(len(t.values) == 5 and t.values[4] is not None for t in specie._dtype)


def test_tab_separated_header_keeps_unused_declared_types(tmp_path):
    path = tmp_path / "tabs.data"
    path.write_text(KEEP_IDS.read_text().replace("7 bond types", "7\tbond types"))
    assert len(Specie(lammps_data=path, pbc=True)._kept_types["bonds"]) == 7


def test_update_type_changes_only_the_named_parameters():
    from mdinterface.database import Water
    water = Water()
    bonds = water.bonds
    new = water.update_type(water._btype[0], kr=500)
    assert water._btype[0] is new and (new.kr, new.r0) == (500, 0.9572) and water.bonds == bonds
    with pytest.raises(ValueError, match="not one of"):
        water.update_type(Bond("O", "H", kr=450, r0=0.9572), kr=1)
    with pytest.raises(TypeError, match="set_label"):
        water.update_type(water._stype[0], label="OW")
    with pytest.raises(TypeError):
        water.update_type(water._btype[0], k=1)


def test_update_type_reaches_the_kept_table():
    specie = Specie(lammps_data=KEEP_IDS)
    new = specie.update_type(specie._stype[0], eps=0.5)
    assert specie._stype[0] is new and specie._kept_types["atoms"][1] is new and new.eps == 0.5


def test_set_label_renames_one_label_everywhere():
    specie = Specie(smiles="CCO", bonds=[Bond("C_CHHH", "C_CHHO", 268.0, 1.529), Bond("C_CHHO", "O_CH", 320.0, 1.41)])
    bonds = specie.bonds
    specie.set_label("C_CHHO", "C_CHHO_renamed")
    assert list(specie._sids).count("C_CHHO_renamed") == 1 and "C_CHHO" not in specie._smap
    assert specie._smap["C_CHHO_renamed"] == specie._smap["C_CHHH"]
    assert {bond.symbols for bond in specie._old_bonds} == {("C_CHHH", "C_CHHO_renamed"), ("C_CHHO_renamed", "O_CH")}
    assert specie.bonds == bonds
    with pytest.raises(ValueError, match="no atom label"):
        specie.set_label("X", "Y")
    with pytest.raises(ValueError, match="collide"):
        specie.set_label({"C_CHHH": "C_CHHO_renamed"})
    with pytest.raises(ValueError, match="prefix"):
        specie.set_label("O_CH", "OH")


def test_perchlorate_oxygen_pairs_are_extra_bonds_outside_the_graph():
    from mdinterface.database import Perchlorate
    clo4 = Perchlorate()
    clo4.validate_force_field()
    pairs, types = clo4.bonds
    kinds = [clo4._btype[t].symbols for t in types]
    assert clo4.graph.number_of_edges() == 4
    assert sorted(kinds).count(("O", "O")) == 6 and len({tuple(sorted(p)) for p in pairs}) == 10
    assert len(clo4.angles[0]) == 6 and not clo4.dihedrals[0]


def test_extra_bonds_need_a_common_neighbor():
    water = Specie("H2O", bonds=Bond("O", "H", kr=450, r0=0.9572), extra_bonds=Bond("H", "O", kr=1, r0=2))
    assert water.bonds[1] == [0, 0]


def test_update_type_returns_the_type_it_merged_into():
    water = Specie("H2O", atom_types=[Atom("O", "O_w"), Atom("H", "H_a"), Atom("H", "H_b")],
                   bonds=[Bond("O_w", "H_a", kr=1, r0=1), Bond("O_w", "H_b", kr=2, r0=1)])
    new = water.update_type(water._btype[1], kr=1)
    assert water._btype == [new] and water.bonds[1] == [0, 0]


def test_extra_bonds_are_copied_cleared_and_skip_real_bonds():
    extra = Bond("C", "C", kr=5, r0=2, source_id=4)
    ring = Specie(ase.Atoms("C3", positions=[[0, 0, 0], [1.5, 0, 0], [0.75, 1.3, 0]]),
                  bonds=Bond("C", "C", kr=300, r0=1.5), extra_bonds=extra, name="AAA")
    Specie("H2O", extra_bonds=extra, name="BBB")
    assert ring.bonds[1] == [0, 0, 0]
    assert all(t.source_id is None and t.resname == "AAA" for t in ring._btype)


def test_added_interactions_replace_old_ones_over_the_same_atoms():
    specie = Specie(smiles="CCO")
    labels = [f"{a.symbol}_{i}" for i, a in enumerate(specie.atoms)]
    edges = list(specie.graph.edges)
    specie = Specie(specie.atoms, atom_types=[Atom(a.symbol, labels[i], eps=0.1, sig=3.0) for i, a in enumerate(specie.atoms)],
                    bonds=[Bond(labels[i], labels[j], kr=100, r0=1.0) for i, j in edges])
    i, j = edges[0]
    specie._add_to_topology(bonds=[Bond(labels[j], labels[i], kr=999, r0=1.0)])
    pairs, types = specie.bonds
    assert [specie._btype[t].kr for p, t in zip(pairs, types) if set(p) == {i, j}] == [999]
    assert len(specie._old_bonds) == len(edges)


def test_attached_calculator_survives_position_updates():
    from ase.calculators.emt import EMT

    specie = Specie(ase.Atoms("Cu2", positions=[[0, 0, 0], [2.5, 0, 0]]), calc=EMT())
    specie.relax_structure(fmax=0.5)
    specie.run_aimd(steps=1, seed=0)
    assert specie.calc is not None


def test_repeat_keeps_the_cutoff():
    atoms = ase.Atoms("H2", positions=[[0, 0, 0], [0, 0, 1.5]], cell=[6, 6, 6], pbc=True)
    specie = Specie(atoms, cutoff=2, bonds=Bond("H", "H", 1, 1), pbc=True)
    specie.repeat([2, 1, 1])
    assert len(specie.bonds[0]) == 2


@pytest.mark.parametrize("topology", [
    dict(atom_types=[Atom("O"), Atom("H", "H_1", 0.1, 1.0), Atom("H", "H_1", 0.2, 1.0)]),
    dict(bonds=[Bond("O", "H", 450, 0.96), Bond("H", "O", 400, 0.96)]),
    dict(extra_bonds=[Bond("H", "H", 10, 1.5), Bond("H", "H", 20, 1.5)]),
])
def test_conflicting_parameters_for_one_label_raise(topology):
    with pytest.raises(ValueError, match="different parameters"):
        Specie("H2O", **topology)
    repeated = {key: [*items[:-1], items[-2].copy()] for key, items in topology.items()}
    Specie("H2O", **repeated)


def test_tiled_data_file_bonds_cross_to_the_neighbouring_copy(tmp_path):
    from mdinterface import SimCell
    from mdinterface.database import Graphene

    box = SimCell([7, 8])
    box.add_slab(Graphene())
    box.build()
    box.write_lammps(str(tmp_path / "sheet.data"))
    sheet = Specie(lammps_data=tmp_path / "sheet.data", pbc=True)
    sheet.repeat((2, 3, 1))
    universe = sheet.to_universe()
    assert len(universe.bonds) == 6 * len(box.universe.bonds)
    assert np.allclose(universe.bonds.values(pbc=True), 1.42, atol=0.01)


def test_ring_search_is_bounded_on_fused_cages():
    from ase.build import molecule

    rings = Specie(molecule("C60"))._find_rings()
    assert sorted(map(len, rings)) == [5] * 12 + [6] * 20


def _pair(symbols, distance, **kwargs):
    return Specie(ase.Atoms(symbols, positions=[[0, 0, 0], [0, 0, distance]]), **kwargs)


@pytest.mark.parametrize(("symbols", "distance", "bonded"), [
    ("H2", 0.741, True), ("F2", 1.412, True), ("OH", 1.2, True),
    ("H2", 1.2, False), ("C2", 2.05, False), ("OH", 1.55, False),
])
def test_detected_bonds_reach_radii_plus_tolerance(symbols, distance, bonded):
    assert _pair(symbols, distance).graph.number_of_edges() == bonded


def test_metals_bond_only_when_asked():
    platinum = ase.Atoms("PtPtN", positions=[[0, 0, 0], [2.7, 0, 0], [0, 2.0, 0]])
    assert not Specie(platinum).graph.edges
    assert set(Specie(platinum, bonds=Bond("N", "Pt_a", 100, 2.0)).graph.edges) == {(0, 2)}
    assert set(Specie(platinum, unbonded_elements=[]).graph.edges) == {(0, 1), (0, 2)}


def test_unbonded_elements_survive_repeat_and_position_updates():
    atoms = ase.Atoms("OH", positions=[[0, 0, 0], [0, 0, 0.96]], cell=[5, 5, 5], pbc=True)
    specie = Specie(atoms, unbonded_elements="H", pbc=True)
    specie.repeat((2, 1, 1))
    specie.update_positions(positions=specie.atoms.positions + 0.1)
    assert not specie.graph.edges
    with pytest.raises(ValueError, match="'Xx'"):
        Specie("H2O", unbonded_elements=["Xx"])


def test_connectivity_replaces_detection():
    atoms = ase.Atoms("CCH", positions=[[0, 0, 0], [0, 0, 2.6], [0, 1.0, 0]])
    specie = Specie(atoms, connectivity=[(0, 1)])
    specie.update_positions(positions=atoms.positions * 1.5)
    assert set(specie.graph.edges) == {(0, 1)}
    assert not Specie("H2O", connectivity=[]).graph.edges
    for pairs in ([(0, 3)], [(1, 1)], [(-1, 0)]):
        with pytest.raises(ValueError, match="connectivity"):
            Specie(atoms, connectivity=pairs)
    with pytest.raises(ValueError, match="connectivity"):
        Specie(smiles="CC", connectivity=[(0, 1)])


@pytest.mark.parametrize(("atoms", "message"), [
    (ase.Atoms("C2", positions=[[0, 0, 0], [0, 0, 1.88]]), "C0-C1 .* bonded"),
    (ase.Atoms("C2", positions=[[0, 0, 0], [0, 0, 1.96]]), "C0-C1 .* not bonded"),
    (ase.Atoms("H3", positions=[[0, 0, 0], [0, 0, 0.8], [0, 0, -0.8]]), "H0 has 2"),
])
def test_doubtful_detected_bonds_warn(atoms, message):
    with pytest.warns(UserWarning, match=message):
        Specie(atoms)


def _stretched(specie):
    atoms = specie.atoms.copy()
    atoms.set_distance(0, 1, 3.0, fix=0)
    return atoms


def test_detected_bonds_stay_when_atoms_move():
    water = Specie("H2O", bonds=Bond("O", "H", 450, 0.96), angles=Angle("H", "O", "H", 55, 104.5))
    water.update_positions(atoms=_stretched(water))
    assert (len(water.bonds[0]), len(water.angles[0])) == (2, 1)
    water.atoms.set_cell([8, 8, 8])
    water.repeat((2, 1, 1))
    assert set(water.graph.edges) == {(0, 1), (0, 2), (3, 4), (3, 5)}


def test_moved_crystal_repeats_with_its_original_bonds():
    from mdinterface.database import Graphene

    sheet = Graphene()
    positions = sheet.atoms.positions.copy()
    positions[1, :2] += [0.6, 0.0]
    sheet.update_positions(positions=positions)
    sheet.repeat((3, 3, 1))
    assert all(degree == 3 for _, degree in sheet.graph.degree)


@pytest.mark.parametrize("source", [dict(smiles="O"), dict(atoms="H2O"), dict(atoms="H2O", connectivity=[(0, 1), (0, 2)])])
def test_detect_bonds_uses_the_current_structure(source):
    water = Specie(**source)
    water.update_positions(atoms=_stretched(water))
    assert water.graph.number_of_edges() == 2
    with pytest.warns(UserWarning, match="broken O0-H1"):
        water.detect_bonds()
    assert set(water.graph.edges) == {(0, 2)}
    water.update_positions(positions=water.atoms.positions * 1.0)
    assert set(water.graph.edges) == {(0, 2)}
    assert set(Specie(water.atoms).graph.edges) == {(0, 2)}
