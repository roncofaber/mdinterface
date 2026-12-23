#!/usr/bin/env python3
"""Tests for mdinterface.build.builder.SimCell."""

import logging
import pytest
import numpy as np
import MDAnalysis as mda

from mdinterface import SimCell, Specie
from mdinterface.utils.logger import set_verbosity
from mdinterface.database import Water, Ion, Metal111
from mdinterface.build.compartment import SlabCompartment, SolventCompartment, VacuumCompartment


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def water():
    return Water()


@pytest.fixture
def na():
    return Ion("Na")


@pytest.fixture
def cl():
    return Ion("Cl")


@pytest.fixture
def builder():
    return SimCell(xysize=[20, 20])


# ---------------------------------------------------------------------------
# Construction and xysize validation
# ---------------------------------------------------------------------------

class TestSimCellCreation:

    def test_basic_creation(self):
        b = SimCell(xysize=[20, 20])
        assert b is not None

    def test_stores_xysize(self):
        b = SimCell(xysize=[15.5, 12.3])
        assert np.isclose(b._xsize, 15.5)
        assert np.isclose(b._ysize, 12.3)

    def test_tuple_xysize(self):
        b = SimCell(xysize=(10, 10))
        assert np.isclose(b._xsize, 10.0)

    def test_numpy_xysize(self):
        b = SimCell(xysize=np.array([12.0, 8.0]))
        assert np.isclose(b._xsize, 12.0)

    def test_xysize_wrong_length_one(self):
        with pytest.raises(ValueError):
            SimCell(xysize=[10])

    def test_xysize_wrong_length_three(self):
        with pytest.raises(ValueError):
            SimCell(xysize=[10, 10, 10])

    def test_xysize_non_sequence_raises(self):
        with pytest.raises(TypeError):
            SimCell(xysize=20)

    def test_xysize_non_numeric_raises(self):
        with pytest.raises(ValueError):
            SimCell(xysize=["a", "b"])

    def test_xysize_zero_raises(self):
        with pytest.raises(ValueError):
            SimCell(xysize=[0, 10])

    def test_xysize_negative_raises(self):
        with pytest.raises(ValueError):
            SimCell(xysize=[-5, 10])

    def test_initial_universe_is_none(self):
        b = SimCell(xysize=[20, 20])
        assert b.universe is None


# ---------------------------------------------------------------------------
# Fluent layer API (no build)
# ---------------------------------------------------------------------------

class TestLayerAccumulation:

    def test_add_vacuum_returns_none(self, builder):
        assert builder.add_vacuum(zdim=5) is None

    def test_add_solvent_returns_none(self, builder, water):
        assert builder.add_solvent(water, zdim=25, density=1.0) is None

    def test_chain_three_calls(self, builder, water):
        builder.add_vacuum(5)
        builder.add_solvent(water, zdim=20, density=1.0)
        builder.add_vacuum(5)
        assert len(builder._layers) == 3

    def test_vacuum_layer_stored(self, builder):
        builder.add_vacuum(zdim=10)
        vac = [lay for lay in builder._layers if isinstance(lay, VacuumCompartment)]
        assert len(vac) == 1
        assert vac[0].zdim == 10

    def test_solvent_layer_stored(self, builder, water):
        builder.add_solvent(water, zdim=30, density=1.0)
        solv = [lay for lay in builder._layers if isinstance(lay, SolventCompartment)]
        assert len(solv) == 1
        assert solv[0].zdim == 30

    def test_solvent_solute_stored(self, builder, water, na, cl):
        builder.add_solvent(water, solute=[na, cl], nsolute=[3, 3], zdim=25, density=1.0)
        assert len(builder._layers[0].solute) == 2

    def test_multiple_solvent_layers(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0)
        builder.add_solvent(water, zdim=20, density=1.0)
        solvs = [lay for lay in builder._layers if isinstance(lay, SolventCompartment)]
        assert len(solvs) == 2

    def test_add_solvent_requires_zdim(self, builder, water):
        with pytest.raises(ValueError, match="zdim"):
            builder.add_solvent(water, density=1.0)

    def test_species_registered_for_solvent(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0)
        assert len(builder._all_species) == 1

    def test_solute_registered(self, builder, water, na, cl):
        builder.add_solvent(water, solute=[na, cl], nsolute=[2, 2], zdim=20, density=1.0)
        assert len(builder._all_species) == 3  # water + na + cl

    def test_same_species_not_duplicated(self, builder, water):
        # Each add_solvent() copies the species, so 2 copies → 2 entries
        builder.add_solvent(water, zdim=20, density=1.0)
        builder.add_solvent(water, zdim=20, density=1.0)
        assert len(builder._all_species) == 2

    def test_write_before_build_raises(self, builder):
        with pytest.raises(RuntimeError, match="build"):
            builder.write_lammps("dummy.lammps")

    def test_to_ase_before_build_raises(self, builder):
        with pytest.raises(RuntimeError, match="build"):
            builder.to_ase()


# ---------------------------------------------------------------------------
# Solute-only solvent layer (solvent=None)
# ---------------------------------------------------------------------------

class TestSoluteOnlyLayer:

    def test_solute_only_layer_accepted(self, builder, na, cl):
        builder.add_solvent(None, solute=[na, cl], nsolute=[3, 3], zdim=20)
        solv = builder._layers[0]
        assert solv.solvent == []
        assert len(solv.solute) == 2

    def test_solute_only_registered(self, builder, na, cl):
        builder.add_solvent(None, solute=[na, cl], nsolute=[2, 2], zdim=20)
        assert len(builder._all_species) == 2  # na + cl, no solvent

    def test_solute_only_returns_none(self, builder, na):
        assert builder.add_solvent(None, solute=[na], nsolute=5, zdim=15) is None


# ---------------------------------------------------------------------------
# Dilate parameter
# ---------------------------------------------------------------------------

class TestDilate:

    def test_dilate_stored(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0, dilate=1.5)
        assert builder._layers[0].dilate == 1.5

    def test_dilate_default_is_one(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0)
        assert builder._layers[0].dilate == 1.0

    def test_dilate_zero_raises(self, builder, water):
        with pytest.raises(ValueError, match="dilate"):
            builder.add_solvent(water, zdim=20, density=1.0, dilate=0)

    def test_dilate_negative_raises(self, builder, water):
        with pytest.raises(ValueError, match="dilate"):
            builder.add_solvent(water, zdim=20, density=1.0, dilate=-1.0)


# ---------------------------------------------------------------------------
# PACKMOL tolerance parameter
# ---------------------------------------------------------------------------

class TestPackmolTolerance:

    def test_tolerance_stored(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0, packmol_tolerance=1.5)
        assert builder._layers[0].packmol_tolerance == 1.5

    def test_tolerance_default(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0)
        assert builder._layers[0].packmol_tolerance == 2.0

    def test_tolerance_zero_raises(self, builder, water):
        with pytest.raises(ValueError, match="packmol_tolerance"):
            builder.add_solvent(water, zdim=20, density=1.0, packmol_tolerance=0)

    def test_tolerance_negative_raises(self, builder, water):
        with pytest.raises(ValueError, match="packmol_tolerance"):
            builder.add_solvent(water, zdim=20, density=1.0, packmol_tolerance=-0.5)


# ---------------------------------------------------------------------------
# Multi-solvent support
# ---------------------------------------------------------------------------

class TestMultiSolvent:

    def test_solvent_list_stored(self, builder, water, na):
        """A list of solvents is stored as a list, not wrapped in another list."""
        builder.add_solvent([water, na], zdim=20, nsolvent=[10, 5])
        solv = builder._layers[0]
        assert isinstance(solv.solvent, list)
        assert len(solv.solvent) == 2

    def test_single_solvent_stored_as_list(self, builder, water):
        """A single Specie is normalised to a 1-element list."""
        builder.add_solvent(water, zdim=20, density=1.0)
        solv = builder._layers[0]
        assert isinstance(solv.solvent, list)
        assert len(solv.solvent) == 1

    def test_ratio_stored(self, builder, water, na):
        builder.add_solvent([water, na], zdim=20, ratio=[3, 1], density=1.0)
        assert builder._layers[0].ratio == [3, 1]

    def test_ratio_none_by_default(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0)
        assert builder._layers[0].ratio is None

    def test_nsolvent_list_stored(self, builder, water, na):
        builder.add_solvent([water, na], zdim=20, nsolvent=[50, 10])
        assert builder._layers[0].nsolvent == [50, 10]

    def test_multi_solvent_registers_all(self, builder, water, na, cl):
        builder.add_solvent([water, na, cl], zdim=20, nsolvent=[100, 5, 5])
        assert len(builder._all_species) == 3


# ---------------------------------------------------------------------------
# Regions
# ---------------------------------------------------------------------------

class TestRegions:

    def test_regions_stored(self, builder, water, na):
        from mdinterface.build.regions import Sphere

        pocket = Sphere(center=(10.0, 10.0, 15.0), radius=4.0)
        builder.add_solvent(water, zdim=20, density=1.0, regions=[pocket.fill(na, nsolvent=2)])
        assert len(builder._layers[0].regions) == 1
        assert builder._layers[0].regions[0].region is pocket  # shared, not copied

    def test_regions_default_empty(self, builder, water):
        builder.add_solvent(water, zdim=20, density=1.0)
        assert builder._layers[0].regions == []

    def test_region_species_registered(self, builder, water, na):
        from mdinterface.build.regions import Sphere

        pocket = Sphere(center=(10.0, 10.0, 15.0), radius=4.0)
        builder.add_solvent(water, zdim=20, density=1.0, regions=[pocket.fill(na, nsolvent=2)])
        assert any(sp.resname == na.resname for sp in builder._all_species)

    def test_region_solute_species_registered(self, builder, water, na, cl):
        from mdinterface.build.regions import Sphere

        pocket = Sphere(center=(10.0, 10.0, 15.0), radius=4.0)
        builder.add_solvent(
            water, zdim=20, density=1.0,
            regions=[pocket.fill(solute=[na, cl], nsolute=[1, 1])],
        )
        resnames = {sp.resname for sp in builder._all_species}
        assert na.resname in resnames
        assert cl.resname in resnames


# ---------------------------------------------------------------------------
# match_cell resolution
# ---------------------------------------------------------------------------

class TestMatchCell:

    def test_false_gives_no_ref_no_match(self, builder):
        cell_ref, do_match = builder._resolve_match_cell(False)
        assert cell_ref is None
        assert do_match is False

    def test_true_gives_no_ref_with_match(self, builder):
        cell_ref, do_match = builder._resolve_match_cell(True)
        assert cell_ref is None
        assert do_match is True

    def test_species_gives_ref_and_match(self, builder, water):
        cell_ref, do_match = builder._resolve_match_cell(water)
        assert cell_ref is water
        assert do_match is True

    def test_species_ref_is_exact_object(self, builder, na, cl):
        cell_ref, _ = builder._resolve_match_cell(na)
        assert cell_ref is na
        assert cell_ref is not cl


# ---------------------------------------------------------------------------
# Slab suffix uniqueness
# ---------------------------------------------------------------------------

class TestSlabSuffixes:

    def test_slab_suffix_increments(self, water):
        b = SimCell(xysize=[20, 20])
        b.add_slab(water)
        b.add_slab(water)
        slabs = [lay for lay in b._layers if isinstance(lay, SlabCompartment)]
        label0 = slabs[0].species._stype[0].label
        label1 = slabs[1].species._stype[0].label
        assert label0.endswith("_s0")
        assert label1.endswith("_s1")


# ---------------------------------------------------------------------------
# Logging
# ---------------------------------------------------------------------------

class TestDeprecatedSolutePosition:

    def test_add_solvent_warns_at_call_site(self, builder, water, na):
        from mdinterface import MDInterfaceDeprecationWarning

        with pytest.warns(MDInterfaceDeprecationWarning, match="solute_pos='left'") as record:
            builder.add_solvent(water, zdim=20, nsolvent=5, solute=[na], nsolute=1, solute_pos="left")
        assert record[0].filename == __file__


class TestSpeciesNames:

    def test_different_species_with_same_name_rejected(self, builder):
        from mdinterface import Specie

        builder.add_solvent(Specie(smiles="CCO", name="MOL"), nsolvent=2, zdim=20)
        with pytest.raises(ValueError, match="already used by a different species"):
            builder.add_solvent(Specie(smiles="COC", name="MOL"), nsolvent=2, zdim=20)
        assert len(builder._layers) == 1

    @pytest.mark.integration
    def test_packed_molecules_keep_their_species_topology(self, builder):
        from mdinterface import Specie

        butanol = Specie(smiles="CCCCO", name="BUTANOL")
        butanone = Specie(smiles="CCC(=O)C", name="BUTANONE")
        builder.add_solvent([butanol, butanone], nsolvent=[3, 3], zdim=20)
        builder.build()
        expected = {"BUTANOL": list(butanol.get_atom_types()),
                    "BUTANONE": list(butanone.get_atom_types())}
        residues = builder.universe.residues
        assert sorted(residues.resnames) == ["BUTANOL"] * 3 + ["BUTANONE"] * 3
        for residue in residues:
            assert list(residue.atoms.types) == expected[residue.resname]


class TestLogging:

    def test_add_slab_logs_debug(self, water, caplog):
        b = SimCell(xysize=[20, 20])
        with caplog.at_level(logging.DEBUG, logger="mdinterface"):
            b.add_slab(water)
        assert any("slab" in r.message for r in caplog.records)

    def test_add_solvent_logs_debug(self, water, caplog):
        b = SimCell(xysize=[20, 20])
        with caplog.at_level(logging.DEBUG, logger="mdinterface"):
            b.add_solvent(water, zdim=20, density=1.0)
        assert any("solvent" in r.message for r in caplog.records)

    def test_add_vacuum_logs_debug(self, caplog):
        b = SimCell(xysize=[20, 20])
        with caplog.at_level(logging.DEBUG, logger="mdinterface"):
            b.add_vacuum(zdim=5)
        assert any("vacuum" in r.message for r in caplog.records)


# ---------------------------------------------------------------------------
# verbose parameter and _configure_logger
# ---------------------------------------------------------------------------

class TestVerbose:

    def _clean_handlers(self):
        """Remove StreamHandlers added by previous tests from the parent logger."""
        lg = logging.getLogger("mdinterface")
        lg.handlers = [h for h in lg.handlers
                       if not isinstance(h, logging.StreamHandler)]

    def test_verbose_true_sets_info(self):
        self._clean_handlers()
        set_verbosity(True)
        assert logging.getLogger("mdinterface").level == logging.INFO

    def test_verbose_false_sets_warning(self):
        self._clean_handlers()
        set_verbosity(False)
        assert logging.getLogger("mdinterface").level == logging.WARNING

    def test_verbose_string_debug(self):
        self._clean_handlers()
        set_verbosity("DEBUG")
        assert logging.getLogger("mdinterface").level == logging.DEBUG

    def test_verbose_int_level(self):
        self._clean_handlers()
        set_verbosity(logging.WARNING)
        assert logging.getLogger("mdinterface").level == logging.WARNING

    def test_verbose_in_constructor(self):
        self._clean_handlers()
        b = SimCell(xysize=[20, 20], verbose="DEBUG")
        assert logging.getLogger("mdinterface").level == logging.DEBUG
        assert b is not None

    def test_verbose_none_does_not_add_handler(self):
        self._clean_handlers()
        n_before = len(logging.getLogger("mdinterface").handlers)
        SimCell(xysize=[20, 20], verbose=None)
        n_after = len(logging.getLogger("mdinterface").handlers)
        assert n_after == n_before

    def test_configure_logger_adds_handler(self):
        self._clean_handlers()
        set_verbosity(True)
        handlers = logging.getLogger("mdinterface").handlers
        assert any(isinstance(h, logging.StreamHandler) for h in handlers)

    def test_configure_logger_not_duplicated(self):
        self._clean_handlers()
        set_verbosity(True)
        set_verbosity(True)
        handlers = [h for h in logging.getLogger("mdinterface").handlers
                    if isinstance(h, logging.StreamHandler)]
        assert len(handlers) == 1


@pytest.mark.parametrize("axis, index", [("x", 0), ("y", 1), ("z", 2)])
@pytest.mark.parametrize("center", [False, True])
def test_center_places_first_slab_at_box_midpoint(axis, index, center):
    from mdinterface.database import Metal111

    box = SimCell(xysize=[10, 10], verbose=False)
    box.add_slab(Metal111('Au'), nlayers=1)
    box.add_vacuum(30)
    box.build(center=center, stack_axis=axis)
    positions = box.universe.atoms.positions[:, index]
    length = box.universe.dimensions[index]
    expected = length / 2 if center else (length - 30) / 2
    assert (positions.min() + positions.max()) / 2 == pytest.approx(expected)


def test_hijack_checks_atom_count_and_elements():
    import ase
    from mdinterface.database import Graphene

    box = SimCell(xysize=[10, 10], verbose=False)
    box.add_slab(Graphene())
    box.build()
    u = box.universe
    hijack = ase.Atoms(u.atoms.elements, positions=u.atoms.positions + 0.1, cell=u.dimensions, pbc=True)
    with pytest.raises(ValueError, match="hijack has 59 atoms but the built system has 60"):
        box.build(hijack=hijack[:-1])
    hijack[3].symbol = "O"
    with pytest.warns(UserWarning, match="differ from the built system at 1 of 60 atoms .first: atom 3 is O"):
        box.build(hijack=hijack)
    np.testing.assert_allclose(box.universe.atoms.positions, hijack.positions, atol=1e-5)


@pytest.mark.integration
def test_rebuild_uses_requested_xysize():
    from mdinterface.database import Metal111

    box = SimCell(xysize=[15, 15], verbose=False)
    box.add_slab(Metal111("Au"), nlayers=3)
    box.add_solvent(Water(), nsolvent=20, zdim=12)
    box.build(stack_axis="y")
    dimensions, n_atoms = box.universe.dimensions.copy(), len(box.universe.atoms)
    box.build(stack_axis="y")
    np.testing.assert_allclose(box.universe.dimensions, dimensions)
    assert len(box.universe.atoms) == n_atoms


def test_prebuilt_layer_keeps_its_positions():
    from pathlib import Path
    specie = Specie(lammps_data=Path(__file__).parent / "data" / "lammps" / "keep_ids.data", pbc=True)
    cell = SimCell([30, 30], verbose=False)
    cell.add_prebuilt(specie)
    cell.build(padding=0)
    assert np.allclose(cell.universe.atoms.positions, specie.atoms.positions, atol=1e-4)


def test_prebuilt_layer_smaller_than_the_requested_cell_is_not_tiled():
    from pathlib import Path
    specie = Specie(lammps_data=Path(__file__).parent / "data" / "lammps" / "keep_ids.data", pbc=True)
    specie.atoms.set_cell([29.9, 29.9, 30])
    cell = SimCell([30, 30], verbose=False)
    cell.add_prebuilt(specie)
    cell.build(padding=0)
    assert len(cell.universe.atoms) == len(specie.atoms)
    assert np.allclose(cell.universe.dimensions[:2], 29.9)


@pytest.mark.parametrize("axis", ["x", "y"])
def test_stack_axis_rotates_without_mirroring(axis):
    universe = mda.Universe.empty(4, trajectory=True)
    universe.atoms.positions = [[1, 1, 1], [3, 1, 1], [1, 4, 1], [1, 1, 6]]
    handedness = lambda p: np.linalg.det(p[1:] - p[0])
    before = handedness(universe.atoms.positions)
    universe, *_ = SimCell._apply_stack_axis(universe, 10.0, 12.0, 20.0, axis)
    positions = universe.atoms.positions
    assert np.sign(handedness(positions)) == np.sign(before)
    assert (positions >= 0).all() and (positions <= universe.dimensions[:3]).all()


def test_slab_with_zero_layers_is_skipped():
    cell = SimCell([10, 10], verbose=False)
    cell.add_slab(Metal111("Au"), nlayers=0)
    cell.add_slab(Metal111("Au"), nlayers=1)
    cell.build()
    assert len(cell.universe.atoms) > 0


def test_two_prebuilt_layers_of_one_species_get_distinct_bonded_labels(tmp_path):
    from pathlib import Path
    specie = Specie(lammps_data=Path(__file__).parent / "data" / "lammps" / "keep_ids.data", pbc=True, keep_ids=False)
    cell = SimCell([30, 30], verbose=False)
    cell.add_prebuilt(specie)
    cell.add_prebuilt(specie)
    cell.build(padding=0)
    cell.write_lammps(str(tmp_path / "two.data"))
    coeffs = (tmp_path / "two.data").read_text().split("Bond Coeffs")[1].split("\n\n")[1].splitlines()
    labels = [line.split("#")[1].split("|")[0].strip() for line in coeffs]
    assert len(set(labels)) == len(labels) == 10


@pytest.mark.parametrize("xysize", [[10, 10], [10, 8]])
def test_graphene_tiles_to_an_intact_lattice_with_impropers(xysize):
    from mdinterface.database import Graphene

    box = SimCell(xysize=xysize, verbose=False)
    box.add_slab(Graphene(), nlayers=2)
    box.build(layered=True)
    u = box.universe
    assert len(u.bonds) == 1.5 * len(u.atoms)
    assert np.allclose(u.bonds.values(pbc=True), 1.42, atol=0.01)
    assert len(u.impropers) == len(u.atoms)
    assert len(u.residues) == 2


def test_layered_slab_keeps_bonds_between_atomic_layers():
    import ase
    from mdinterface.core.topology import Bond

    unit = ase.Atoms("OH", positions=[[2, 2, 1], [2, 2, 1.96]], cell=[4, 4, 6], pbc=True)
    hydroxyl = Specie(unit, bonds=Bond("O", "H", 450, 0.96), pbc=True)
    box = SimCell(xysize=[8, 8], verbose=False)
    box.add_slab(hydroxyl, nlayers=2)
    box.build(layered=True)
    assert len(box.universe.bonds) == 8
    assert len(box.universe.residues) == 2


def test_prebuilt_layer_with_a_sheared_cell_raises():
    from ase.build import fcc111

    box = SimCell(xysize=[10, 10], verbose=False)
    box.add_prebuilt(Specie(fcc111("Au", (2, 2, 1), periodic=True), pbc=True))
    with pytest.raises(ValueError, match="prebuilt"):
        box.build()


def test_hijack_cell_survives_stack_axis():
    box = SimCell(xysize=[15, 15], verbose=False)
    box.add_slab(Metal111("Au"))
    box.build()
    hijack = box.to_ase()
    hijack.set_cell([18, 21, 30])
    box.build(hijack=hijack, stack_axis="x")
    assert np.allclose(box.universe.dimensions, [30, 21, 18, 90, 90, 90])
    assert np.allclose(box.universe.atoms.positions[:, 2], 18 - hijack.positions[:, 0], atol=1e-4)
    hijack.set_cell([18, 21, 30, 90, 90, 120])
    with pytest.raises(ValueError, match="orthogonal"):
        box.build(hijack=hijack, stack_axis="x")


def test_build_without_atoms_raises():
    box = SimCell(xysize=[15, 15], verbose=False)
    box.add_vacuum(10)
    with pytest.raises(ValueError, match="no atoms"):
        box.build()


@pytest.mark.integration
def test_isotopes_convert_to_ase_and_molecule_ids_start_at_one(tmp_path, water):
    masses = water.atoms.get_masses()
    masses[1:] = 2.014
    water.atoms.set_masses(masses)
    box = SimCell(xysize=[15, 15], verbose=False)
    box.add_solvent(water, nsolvent=np.int64(3), zdim=15, seed=1)
    box.build()
    assert box.to_ase().get_chemical_symbols() == ["O", "H", "H"] * 3
    box.write_lammps(str(tmp_path / "heavy.data"))
    rows = (tmp_path / "heavy.data").read_text().split("Atoms # full\n\n")[1].split("\n\n")[0].splitlines()
    assert [row.split()[1] for row in rows] == list("111222333")
