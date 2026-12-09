"""Output type numbering: kept LAMMPS type IDs and the default order."""

from pathlib import Path

import MDAnalysis as mda
import numpy as np
import pytest
from ase import Atoms

from mdinterface import SimCell, Specie
from mdinterface.core.topology import Atom
from mdinterface.database import Water
from mdinterface.io.typemap import TypeMap, build_type_map

KEEP_IDS = Path(__file__).parent / "data" / "lammps" / "keep_ids.data"
KINDS = ("bonds", "angles", "dihedrals", "impropers")


def _kept(**kwargs):
    specie = Specie(lammps_data=KEEP_IDS, **kwargs)
    specie.atoms.set_cell([30, 30, 30])
    specie.atoms.pbc = True
    return specie


def _write(tmp_path, *species, name="out.data", **kwargs):
    cell = SimCell([30, 30], verbose=False)
    for specie in species:
        cell.add_prebuilt(specie)
    cell.build(padding=0)
    path = tmp_path / name
    cell.write_lammps(str(path), **kwargs)
    return path


def _sections(path):
    """{section title: {type id: [values]}} for the Masses and Coeffs sections."""
    sections, current = {}, None
    for line in Path(path).read_text().splitlines():
        body = line.split("#")[0].strip()
        if not body:
            continue
        if body[0].isalpha():
            current = body if body == "Masses" or body.endswith("Coeffs") else None
            if current:
                sections[current] = {}
        elif current:
            fields = body.split()
            sections[current][int(fields[0])] = [float(x) for x in fields[1:]]
    return sections


def _interaction_types(universe, kind):
    return {tuple(item.indices): int(item.type) for item in getattr(universe, kind)}


def test_round_trip_keeps_every_type_id(tmp_path):
    out = _write(tmp_path, _kept())
    source = mda.Universe(str(KEEP_IDS), format="DATA")
    written = mda.Universe(str(out), format="DATA")
    np.testing.assert_array_equal(written.atoms.types, source.atoms.types)
    for kind in KINDS:
        assert _interaction_types(written, kind) == _interaction_types(source, kind), kind
    expected, actual = _sections(KEEP_IDS), _sections(out)
    for title in ("Masses", "Bond Coeffs", "Angle Coeffs", "Dihedral Coeffs", "Improper Coeffs"):
        assert actual[title].keys() == expected[title].keys(), title
        for type_id, values in expected[title].items():
            np.testing.assert_allclose(actual[title][type_id], values, err_msg=f"{title} {type_id}")
    for type_id, values in expected["Pair Coeffs"].items():
        np.testing.assert_allclose(actual["Pair Coeffs"][type_id], values[:2])


def test_kept_slab_copies_share_ids(tmp_path):
    specie = _kept()
    written = mda.Universe(str(_write(tmp_path, specie, specie)), format="DATA")
    half = len(written.atoms) // 2
    np.testing.assert_array_equal(written.atoms.types[:half], written.atoms.types[half:])
    assert len(set(written.atoms.types)) == 11


def test_database_types_follow_kept_ids(tmp_path):
    water = Water()
    water.atoms.set_cell([30, 30, 5])
    water.atoms.pbc = True
    written = mda.Universe(str(_write(tmp_path, _kept(), water)), format="DATA")
    water_atoms = written.atoms[-3:]
    assert sorted(set(water_atoms.types.astype(int))) == [12, 13]
    assert {int(t) for t in water_atoms.bonds.types()} == {8}
    assert {int(t) for t in water_atoms.angles.types()} == {5}
    source = mda.Universe(str(KEEP_IDS), format="DATA")
    np.testing.assert_array_equal(written.atoms.types[:len(source.atoms)], source.atoms.types)


def test_atomic_style_keeps_atom_ids(tmp_path):
    out = _write(tmp_path, _kept(), atom_style="atomic", write_coeff=False)
    written = mda.Universe(str(out), format="DATA", atom_style="id type x y z")
    source = mda.Universe(str(KEEP_IDS), format="DATA")
    np.testing.assert_array_equal(written.atoms.types, source.atoms.types)
    assert "Bonds" not in out.read_text()


def _single_type_specie(name, eps, source_id=1):
    atoms = Atoms("C", positions=[[1, 1, 1]], cell=[30, 30, 30], pbc=True)
    atom = Atom("C", label="C_000", eps=eps, sig=3.5, mass=12.011, source_id=source_id)
    return Specie(atoms, atom_types=[atom], charges=[0.0], name=name, keep_ids=True)


def test_conflicting_kept_ids_raise(tmp_path):
    with pytest.raises(ValueError, match="atoms type 1"):
        _write(tmp_path, _single_type_specie("CA", 0.07), _single_type_specie("CB", 0.10))


def test_hole_in_kept_ids_raises(tmp_path):
    with pytest.raises(ValueError, match="missing.*2"):
        _write(tmp_path, _single_type_specie("CA", 0.07), _single_type_specie("CB", 0.10, source_id=3))


def test_without_kept_ids_matches_legacy_order():
    water = Water()
    water.atoms.set_cell([30, 30, 5])
    water.atoms.pbc = True
    cell = SimCell([30, 30], verbose=False)
    cell.add_prebuilt(water)
    cell.add_prebuilt(_kept(keep_ids=False))
    cell.build(padding=0)
    assert build_type_map(cell._all_species, cell.universe).ids == TypeMap.from_universe(cell.universe).ids


CH_DATA = """LAMMPS data file

2 atoms
2 atom types
1 bonds
1 bond types

0 30 xlo xhi
0 30 ylo yhi
0 30 zlo zhi

Masses

1 12.011
2 1.008

Pair Coeffs

1 0.07 3.55
2 0.03 2.42

Bond Coeffs

1 {kr} 1.09

Atoms # full

1 1 1 0.0 1.0 1.0 1.0
2 1 2 0.0 2.09 1.0 1.0

Bonds

1 1 1 2
"""


def test_atomic_style_ignores_bonded_conflicts(tmp_path):
    species = []
    for name, kr in (("CHA", 340.0), ("CHB", 300.0)):
        path = tmp_path / f"{name}.data"
        path.write_text(CH_DATA.format(kr=kr))
        specie = Specie(lammps_data=path, name=name)
        specie.atoms.set_cell([30, 30, 30])
        specie.atoms.pbc = True
        species.append(specie)
    with pytest.raises(ValueError, match="bonds type 1"):
        _write(tmp_path, *species)
    _write(tmp_path, *species, name="atomic.data", atom_style="atomic")


def test_zero_interactions_false_leaves_out_zero_angles_dihedrals_and_impropers(tmp_path):
    path = tmp_path / "zero.data"
    text = KEEP_IDS.read_text().replace("2 dihedrals\n", "1 dihedrals\n").replace("2 1 5 2 3 6\n", "")
    text = text.replace("8 angles\n", "7 angles\n").replace("8 3 12 11 13\n", "")
    text = text.replace("1 1.3 -0.05 0.2 0.0\n", "1 0.0 0.0 0.0 0.0\n").replace("1 2.5 -1 2\n", "1 0.0 -1 2\n")
    path.write_text(text)
    specie = Specie(lammps_data=path)
    specie.atoms.set_cell([30, 30, 30])
    specie.atoms.pbc = True
    full = mda.Universe(_write(tmp_path, specie), format="DATA")
    assert (len(full.angles), len(full.dihedrals), len(full.impropers)) == (8, 2, 2)
    lean = _write(tmp_path, specie, name="lean.data", zero_interactions=False)
    text = lean.read_text()
    assert all(f" {count}  {kind}\n" in text for count, kind in ((11, "bonds"), (7, "angles"),
                                                                (0, "dihedrals"), (0, "impropers")))
    assert sorted(_sections(lean)["Dihedral Coeffs"]) == [1, 2]
    _write(tmp_path, specie, name="atomic.data", atom_style="atomic", zero_interactions=False)
    _write(tmp_path, specie, name="bare.data", write_coeff=False, zero_interactions=False)


def test_kept_species_keep_their_molecule_ids_and_a_colliding_copy_is_numbered_after(tmp_path):
    out = _write(tmp_path, _kept(), _kept())
    source = mda.Universe(str(KEEP_IDS), format="DATA").atoms.resids
    written = mda.Universe(str(out), format="DATA").atoms.resids
    assert list(written) == list(source) + list(source + source.max())


def _variant(tmp_path, filename, *replacements, **kwargs):
    text = KEEP_IDS.read_text()
    for old, new in replacements:
        assert old in text
        text = text.replace(old, new)
    path = tmp_path / filename
    path.write_text(text)
    specie = Specie(lammps_data=path, **kwargs)
    specie.atoms.set_cell([30, 30, 30])
    specie.atoms.pbc = True
    return specie


def test_tiled_copies_of_a_kept_species_are_numbered_after_every_kept_molecule_id(tmp_path):
    rows = KEEP_IDS.read_text().split("Atoms # full\n\n")[1].split("\n\n")[0].splitlines()
    shifted = [(row, " ".join([row.split()[0], str(int(row.split()[1]) + 8)] + row.split()[2:])) for row in rows]
    cell = SimCell([30, 30], verbose=False)
    cell.add_slab(_kept(), nlayers=2)
    cell.add_prebuilt(_variant(tmp_path, "shifted.data", *shifted))
    cell.build(padding=0)
    path = tmp_path / "tiled.data"
    cell.write_lammps(str(path))
    source = mda.Universe(str(KEEP_IDS), format="DATA").atoms.resids
    written = mda.Universe(str(path), format="DATA").atoms.resids
    assert list(written) == list(source) + list(source + 16) + list(source + 8)


def test_unused_kept_type_without_coefficients_raises_before_writing(tmp_path):
    impropers = KEEP_IDS.read_text().split("Impropers\n")[1]
    specie = _variant(tmp_path, "noimp.data", ("2 impropers", "0 impropers"),
                      ("Improper Coeffs # cvff\n\n1 2.5 -1 2\n2 1.1 -1 2\n\n", ""), ("Impropers\n" + impropers, ""))
    with pytest.raises(ValueError, match="improper"):
        _write(tmp_path, specie)
    assert not (tmp_path / "out.data").exists()


def test_kept_atom_types_with_different_masses_conflict(tmp_path):
    heavy = _variant(tmp_path, "heavy.data", ("1 12.011\n", "1 12.000\n"), name="HEAVY")
    with pytest.raises(ValueError, match="atoms type 1"):
        _write(tmp_path, _kept(), heavy)


def test_unkept_type_with_a_kept_label_takes_the_kept_id():
    from mdinterface.io.typemap import _number
    kept, unkept = Atom("C", "C1", 0.1, 3.0, mass=12.0, source_id=2), Atom("C", "C1", 0.1, 3.0, mass=12.0)
    other = Atom("H", "H1", 0.0, 1.0, mass=1.0, source_id=1)
    ids, _ = _number("atoms", [("A", other, "H"), ("A", kept, "C"), ("B", unkept, "C")], {"H", "C"})
    assert ids == {"H": 1, "C": 2}


def test_data_writer_without_type_map_declares_only_the_selection_types(tmp_path):
    from mdinterface.io.lammpswriter import DATAWriter
    universe = _kept().to_universe()
    universe.dimensions = [30, 30, 30, 90, 90, 90]
    path = tmp_path / "part.data"
    with DATAWriter(str(path)) as writer:
        writer.write(universe.atoms[:1])
    assert " 1  atom types\n" in path.read_text()


def test_data_writer_header_counts_only_bonds_inside_the_selection(tmp_path):
    from mdinterface.io.lammpswriter import DATAWriter
    universe = _kept().to_universe()
    universe.dimensions = [30, 30, 30, 90, 90, 90]
    path = tmp_path / "cut.data"
    with DATAWriter(str(path)) as writer:
        writer.write(universe.atoms[:3])
    written = mda.Universe(str(path), format="DATA")
    assert f" {len(written.bonds)}  bonds\n" in path.read_text() and len(written.bonds) == 1


def test_data_writer_without_charges_labels_rows_molecular(tmp_path):
    from mdinterface.io.lammpswriter import DATAWriter
    universe = _kept().to_universe(charges=False)
    universe.dimensions = [30, 30, 30, 90, 90, 90]
    path = tmp_path / "nocharge.data"
    with DATAWriter(str(path)) as writer:
        writer.write(universe.atoms)
    assert "Atoms # molecular\n" in path.read_text()
