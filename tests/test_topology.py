#!/usr/bin/env python3
"""Tests for mdinterface.core.topology classes."""

import pytest
from mdinterface.core.topology import Atom, Bond, Angle, Dihedral, Improper


class TestAtom:
    def test_creation_minimal(self):
        a = Atom("C")
        assert a.symbol == "C"
        assert a.label == "C"

    def test_creation_with_lj(self):
        a = Atom("O", eps=0.102, sig=3.188)
        assert a.eps == pytest.approx(0.102)
        assert a.sig == pytest.approx(3.188)

    def test_custom_label(self):
        a = Atom("C", label="CT")
        assert a.symbol == "C"
        assert a.label == "CT"

    def test_types_are_immutable(self):
        a = Atom("N", eps=0.1, sig=3.0)
        with pytest.raises(AttributeError, match="replace"):
            a.eps = 0.9
        with pytest.raises(TypeError, match="replace"):
            a.update(eps=0.9)
        with pytest.raises(TypeError, match="replace"):
            a.set_label("N2")

    def test_equality(self):
        a = Atom("O", eps=0.102, sig=3.188)
        b = Atom("O", eps=0.102, sig=3.188)
        assert a == b

    def test_inequality(self):
        a = Atom("O", eps=0.102, sig=3.188)
        b = Atom("O", eps=0.200, sig=3.188)
        assert a != b


class TestBond:
    def test_creation(self):
        b = Bond("O", "H", kr=450, r0=0.9572)
        assert b.symbols == ("O", "H")
        assert b.kr == pytest.approx(450)
        assert b.r0 == pytest.approx(0.9572)

    def test_equality_reversed(self):
        b1 = Bond("O", "H", kr=450, r0=0.9572)
        b2 = Bond("H", "O", kr=450, r0=0.9572)
        assert b1 == b2

    def test_replace_returns_a_changed_copy(self):
        b = Bond("O", "H", kr=450, r0=0.9572, source_id=2)
        b._assign(id=3, resname="WAT")
        c = b.replace(kr=999)
        assert (c.kr, c.r0, c.symbols, c.source_id, c.id, c.resname) == (999, 0.9572, ("O", "H"), 2, 3, "WAT")
        assert b.kr == 450 and c is not b
        with pytest.raises(TypeError):
            b.replace(k=1)
        with pytest.raises(AssertionError):
            Improper("C", "O", "N", "H", K=1.0, d=1, n=2).replace(d=0)

    def test_values_property(self):
        b = Bond("C", "C", kr=300, r0=1.54)
        assert b.values == (300, 1.54)


class TestAngle:
    def test_creation(self):
        a = Angle("H", "O", "H", kr=55, theta0=104.52)
        assert a.symbols == ("H", "O", "H")
        assert a.kr == pytest.approx(55)
        assert a.theta0 == pytest.approx(104.52)

    def test_equality_reversed(self):
        a1 = Angle("H", "O", "H", kr=55, theta0=104.52)
        a2 = Angle("H", "O", "H", kr=55, theta0=104.52)
        assert a1 == a2


class TestDihedral:
    def test_creation(self):
        d = Dihedral("H", "C", "C", "H", A1=0.0, A2=0.0, A3=0.3)
        assert d.symbols == ("H", "C", "C", "H")
        assert d.values[2] == pytest.approx(0.3)

    def test_equality(self):
        d1 = Dihedral("H", "C", "C", "H", A1=1.0, A2=2.0)
        d2 = Dihedral("H", "C", "C", "H", A1=1.0, A2=2.0)
        assert d1 == d2


class TestImproper:
    def test_creation(self):
        i = Improper("C", "O", "N", "H", K=1.0, d=1, n=2)
        assert i.values == (1.0, 1, 2)
        assert i.symbols == ("C", "O", "N", "H")

    def test_invalid_d_raises(self):
        with pytest.raises(AssertionError):
            Improper("C", "O", "N", "H", K=1.0, d=0, n=2)

    def test_invalid_n_raises(self):
        with pytest.raises(AssertionError):
            Improper("C", "O", "N", "H", K=1.0, d=1, n=9)


def test_definition_is_orientation_independent():
    assert Bond("C_1", "H_2", 340.0, 1.09).definition == Bond("H_9", "C_8", 340.0, 1.09).definition
    assert Angle("H_1", "C_2", "O_3", 35.0, 109.5).definition == Angle("O_3", "C_2", "H_1", 35.0, 109.5).definition
    assert Dihedral("H_1", "C_2", "C_3", "O_4", 0.1, 0.2, 0.3, 0.0).definition == \
        Dihedral("O_4", "C_3", "C_2", "H_1", 0.1, 0.2, 0.3, 0.0).definition
    assert Improper("C_1", "C_2", "C_3", "H_4", K=2.5, d=-1, n=2).definition == \
        Improper("C_1", "C_5", "C_6", "C_7", K=2.5, d=-1, n=2).definition


def test_coefficients_ignore_elements():
    a = Dihedral("H_1", "C_2", "C_3", "H_4", 0.1, 0.2, 0.3, 0.0)
    b = Dihedral("H_1", "C_2", "C_3", "C_4", 0.1, 0.2, 0.3, 0.0)
    assert a.definition != b.definition and a.coefficients == b.coefficients
    assert Atom("Pt", eps=7.8, sig=2.53461).coefficients == ("Pt", 7.8, 2.53461)


def test_source_id_and_mass_survive_copy():
    atom = Atom("Pt", label="Pt_000", eps=7.8, sig=2.53461, mass=195.084, source_id=10)
    clone = atom.copy()
    assert (clone.source_id, clone.mass) == (10, 195.084)
    assert Bond("C_1", "H_2", 340.0, 1.09, source_id=3).copy().source_id == 3


def test_equality_uses_definition():
    assert Atom("C", label="C_1", eps=0.07, sig=3.55) == Atom("C", label="C_9", eps=0.07, sig=3.55)
    assert len({Bond("C_1", "H_2", 340.0, 1.09), Bond("H_3", "C_4", 340.0, 1.09)}) == 1


def test_equality_tells_apart_source_ids_masses_and_classes():
    pt = dict(eps=7.8, sig=2.53461, mass=195.084)
    assert len({Atom("Pt", source_id=10, **pt), Atom("Pt", source_id=11, **pt)}) == 2
    assert Atom("H", eps=0.0, sig=0.0, mass=1.008) != Atom("H", eps=0.0, sig=0.0, mass=2.014)

    class Twin(Bond):
        pass
    assert Bond("C", "H", 340.0, 1.09) != Twin("C", "H", 340.0, 1.09)


def test_map_types_merges_by_definition():
    from mdinterface.utils.map import map_types
    bonds = [Bond("C_1", "H_2", 340.0, 1.09), Bond("C_1", "C_3", 268.0, 1.529), Bond("H_4", "C_1", 340.0, 1.09)]
    types, index = map_types(bonds)
    assert len(types) == 2 and index == [0, 1, 0]


def test_map_types_keeps_source_ids_in_order():
    from mdinterface.utils.map import map_types
    pt = dict(eps=7.8, sig=2.53461)
    atoms = [Atom("Pt", "Pt_0", source_id=11, **pt), Atom("C", "C_1", eps=0.07, sig=3.55, source_id=1),
             Atom("Pt", "Pt_2", source_id=10, **pt)]
    types, index = map_types(atoms)
    assert [t.source_id for t in types] == [1, 10, 11] and index == [2, 0, 1]


def test_map_types_uses_declared_objects():
    from mdinterface.utils.map import map_types
    declared = {16: Angle("H_0", "O_1", "H_2", 55.0, 104.52, source_id=16)}
    types, _ = map_types([Angle("H_5", "O_6", "H_7", 55.0, 104.52, source_id=16)], declared)
    assert types[0] is declared[16]


def test_map_types_rejects_one_source_id_with_two_coefficient_sets():
    from mdinterface.utils.map import map_types
    with pytest.raises(ValueError, match="type 3"):
        map_types([Bond("C_1", "H_2", 340.0, 1.09, source_id=3), Bond("C_3", "H_4", 300.0, 1.09, source_id=3)])


def test_frozen_types_copy_and_pickle():
    import copy
    import pickle
    d = Dihedral("H_1", "C_2", "C_3", "H_4", 0.1, 0.2, 0.3, 0.0)
    for clone in (copy.deepcopy(d), pickle.loads(pickle.dumps(d))):
        assert clone == d and clone.values == (0.1, 0.2, 0.3, 0.0, None)
        with pytest.raises(AttributeError):
            clone._values = ()
