#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Core Specie class representing a single molecule with its force-field parameters.

A Specie bundles an ASE Atoms object with the topology information needed for
a LAMMPS simulation: atom types, partial charges, bonds, angles, dihedrals,
and Lennard-Jones parameters.  It is the building block for SimCell layers
and the parent class for Polymer and all database species.
"""

import logging

import ase
import ase.build
from ase.data import vdw_radii
from ase.data.colors import jmol_colors
import MDAnalysis as mda
from MDAnalysis.core.topologyattrs import AtomAttr
from rdkit import Chem
from mdinterface.core.chemistry import (
    _MOLECULE_KEY,
    atoms_from_molecule, stored_molecule, perceive_molecule,
    graph_from_molecule, store_molecule,
)

logger = logging.getLogger(__name__)

import mdinterface.utils.map as pmap
from mdinterface.core.topology import Atom, Improper
from mdinterface.io.read import read_lammps_data_file
from mdinterface.utils.auxiliary import as_list, find_smallest_missing, round_list_to_sum
from mdinterface.utils.logger import warn_user
from mdinterface.utils.rings import find_rings, get_rings_containing_atoms
from mdinterface.externals import run_ligpargen, run_OBChargeModel, calculate_RESP_charges,\
    relax_structure, run_aimd
    
from mdinterface.utils.graphs import METALS, molecule_to_graph, find_unique_paths_of_length,\
    find_improper_idxs,find_relevant_distances, find_atom_types

import copy
import numpy as np
import networkx as nx

#%%

class SourceMolIDs(AtomAttr):
    """Molecule IDs from a data file read with ``keep_ids``: -1 for atoms without one, -2 and below for tiled copies."""
    attrname = "source_molids"
    singular = "source_molid"
    dtype = int


class Specie(object):
    """
    A single molecular species with geometry and force-field parameters.

    Combines an ASE :class:`ase.Atoms` object with the topology (atom types,
    bonds, angles, dihedrals, impropers) and Lennard-Jones parameters needed
    to write a LAMMPS data file.  All database entries (Water, Ion, Metal111,
    …) and Polymer inherit from this class.

    .. note::
        All topology parameters (``bonds``, ``angles``, ``dihedrals``,
        ``impropers``, ``lj``, ``atom_types``, ``charges``) are **optional**.
        A bare ``Specie(atoms)`` containing only positions is perfectly valid
        and sufficient for geometry tasks, AIMD, or ML-MD workflows.
        Force-field parameters are only needed when writing LAMMPS data files.

    Parameters
    ----------
    atoms : ase.Atoms, rdkit.Chem.Mol or str, optional
        Molecular geometry.  A chemical formula string (e.g. ``"H2O"``) is
        accepted and converted to an ``ase.Atoms`` object.
    charges : float, list, or array-like, optional
        Partial charges in elementary charge units.  A scalar broadcasts to
        all atoms.
    atom_types : list of Atom, optional
        Force-field atom-type objects.  If *None* and *lj* is provided, types
        are inferred from element symbols.
    bonds : Bond or list of Bond, optional
        Bond interaction definitions.
    angles : Angle or list of Angle, optional
        Angle interaction definitions.
    dihedrals : Dihedral or list of Dihedral, optional
        Dihedral interaction definitions.
    impropers : Improper or list of Improper, optional
        Improper dihedral definitions.
    extra_bonds : Bond or list of Bond, optional
        Bonds between the end atoms of an angle (1-3 pairs, such as O-O
        across Cl in perchlorate), matched by label like ``bonds``. They are
        written as bonds but are not graph edges, so they add no angles or
        dihedrals.
    lj : dict, optional
        Lennard-Jones parameters keyed by element symbol:
        ``{element: [epsilon (kcal/mol), sigma (Å)]}``.
    cutoff : float, default 1.0
        Scale factor of the covalent radii in bond detection, which bonds
        atoms closer than the sum of their radii plus 0.4 Å. Not used when
        the bonds come from SMILES, RDKit, a data file or *connectivity*.
    unbonded_elements : str or list of str, optional
        Elements that get no detected bonds, except to elements they share a
        ``bonds`` entry with. Defaults to all metals; ``[]`` detects bonds
        between all elements.
    connectivity : list of (int, int), optional
        Bonded atom index pairs, which replace bond detection. ``[]`` means
        no bonds. Cannot be combined with ``smiles``, an RDKit molecule or
        ``lammps_data``.
    name : str, optional
        Residue name identifying this species in assembled systems and
        exported files. Defaults to the chemical formula. Distinct species
        added to the same SimCell must have distinct names.
    lammps_data : str, optional
        Path to a LAMMPS data file.  When provided, geometry and topology are
        read from this file and all other structural arguments are ignored.
    fix_missing : bool, default False
        If True, attempt to auto-generate missing bond/angle/dihedral entries
        based on the bond graph.
    chg_scaling : float, default 1.0
        Multiplicative scale factor applied to *charges*.
    pbc : bool, default False
        Whether to treat the atomic cell as periodic.
    ligpargen : bool, default False
        If True, call LigParGen to generate OPLS-AA force-field parameters.
        Requires a working LigParGen installation and ``BOSSdir`` in config.
    tot_charge : int, optional
        Total molecular charge (integer).  Inferred from ``nominal_charge``
        arrays if not supplied.
    prune_z : bool, default False
        Remove the Z-coordinate component from atom positions.
    calc : ase.Calculator, optional
        ASE calculator to attach to the ``ase.Atoms`` object.
    keep_ids : bool, optional
        Keep the data file's atom, bond, angle, dihedral and improper type IDs,
        including types no atom uses, so :meth:`SimCell.write_lammps` writes
        them unchanged. ``False`` merges types with identical elements and
        parameters. Defaults to ``True`` for ``lammps_data`` and ``False``
        otherwise. Re-parameterization drops kept IDs.
    smiles : str, optional
        Explicit SMILES input, including formal charges and stereochemistry.
        Cannot be combined with ``atoms`` or ``lammps_data``. Hydrogens and
        a three-dimensional conformer are generated by RDKit. An RDKit
        molecule may also be passed as ``atoms``.
    seed : int, default 0
        Random seed for RDKit conformer generation when coordinates are absent.

    Examples
    --------
    Load from the built-in database::

        from mdinterface.database import Water, Ion
        water = Water(model="ewald")
        na    = Ion("Na", ffield="Cheatham")

    Define a custom molecule::

        from ase import Atoms
        from mdinterface import Specie
        mol = Atoms("CO2", positions=[[0,0,0],[1.16,0,0],[-1.16,0,0]])
        co2 = Specie(mol, charges=[-0.3298, 0.6596, -0.3298])

    Generate OPLS-AA parameters with LigParGen::

        methanol = Specie("CH3OH", ligpargen=True)
    """

    def __init__(self, atoms=None, charges=None, atom_types=None, bonds=None,
                 angles=None, dihedrals=None, impropers=None, lj=None, cutoff=1.0,
                 name=None, lammps_data=None, fix_missing=False, chg_scaling=1.0,
                 pbc=False, ligpargen=False, tot_charge=None, prune_z=False,
                 calc=None, keep_ids=None, smiles=None, seed=0, extra_bonds=None,
                 unbonded_elements=None, connectivity=None):

        # store int. variables
        self.cutoff = cutoff
        self._unbonded = METALS if unbonded_elements is None else frozenset(as_list(unbonded_elements))
        unknown = sorted(self._unbonded - set(ase.data.chemical_symbols[1:]))
        if unknown:
            raise ValueError(f"unbonded_elements contains unknown element symbols: {unknown}.")
        self._bonded_pairs = {frozenset(label.split("_")[0] for label in bond.symbols)
                              for bond in ([] if bonds is None else as_list(bonds))}
        if smiles is not None:
            if atoms is not None or lammps_data is not None:
                raise ValueError("smiles cannot be combined with atoms or lammps_data.")
            parser = Chem.SmilesParserParams()
            parser.removeHs = False
            mol = Chem.MolFromSmiles(smiles, parser)
            if mol is None:
                raise ValueError(f"Invalid SMILES: {smiles!r}")
            atoms = atoms_from_molecule(mol, seed=seed)
        elif isinstance(atoms, Chem.Mol):
            atoms = atoms_from_molecule(atoms, seed=seed)
        
        # if file provided, read it
        if keep_ids is None:
            keep_ids = lammps_data is not None
        if lammps_data is not None:
            atoms, atom_types, bonds, angles, dihedrals, impropers = read_lammps_data_file(lammps_data, pbc=pbc)
            declared_dihedrals = atoms.info.get("mdinterface_types", {}).get("dihedrals", {}).values()
            zero_angles = pmap.zero_angles(bonds, angles)
            zero_dihedrals = pmap.zero_dihedrals(bonds, dihedrals, declared_dihedrals)
            if zero_angles or zero_dihedrals:
                warn_user(f"{lammps_data}: added {len(zero_angles)} angles and {len(zero_dihedrals)} dihedrals that the "
                          "data file leaves out, with zero coefficients; write_lammps(zero_interactions=False) leaves "
                          "out all-zero interactions.")
                angles, dihedrals = angles + zero_angles, dihedrals + zero_dihedrals
        else:
            # read/update atoms atoms
            atoms, atom_types_tmp = self._read_atoms(atoms, charges,
                                                 chg_scaling=chg_scaling, pbc=pbc)
            if atom_types is None:
                atom_types = atom_types_tmp
        
        chemical_mol = stored_molecule(atoms)
        if connectivity is not None:
            if chemical_mol is not None or lammps_data is not None:
                raise ValueError("connectivity cannot be combined with smiles, an RDKit molecule or lammps_data.")
            self._store_connectivity(atoms, connectivity)
        if chemical_mol is not None and tot_charge is not None:
            if Chem.GetFormalCharge(chemical_mol) != tot_charge:
                raise ValueError("tot_charge conflicts with the SMILES/RDKit formal charge.")

        # setup nominal charge
        if tot_charge is None:
            if not "nominal_charge" in atoms.arrays:
                atoms.set_array("nominal_charge", np.array(len(atoms)*[0]))
            tot_charge = int(np.sum(atoms.arrays["nominal_charge"]))

        # assign name
        if name is None:
            name = atoms.get_chemical_formula()
        self.resname = name
        
        declared = atoms.info.get("mdinterface_types") if keep_ids else None
        self._old_extra_bonds = [bond.copy() if keep_ids else bond.replace(source_id=None)
                                 for bond in ([] if extra_bonds is None else as_list(extra_bonds))]

        # set up atoms and generate graph of specie
        self.set_atoms(atoms, cutoff, prune_z=prune_z, warn=True)
        self.atoms.info.pop("mdinterface_types", None)
        
        # read atom_types from LJ
        if atom_types is None:
            atom_types = self._atom_types_from_lj(lj if lj is not None else {})
            
        # set up internal topology attributes
        self._setup_topology(atom_types, bonds, angles, dihedrals, impropers,
                             keep_ids=keep_ids, declared=declared)
        
        if fix_missing:
            self._fix_missing_interactions()
            
        # initialize topology indexing
        self._update_topology_indexing()

        # run ligpargen to calculate parameters; for large molecules use the
        # segment-and-junction strategy automatically
        self._tot_charge = tot_charge
        if ligpargen:
            self.parameterize()
            self.atoms.set_initial_charges(self.charges * chg_scaling)

        # add calculator if provided
        self.assign_calculator(calc)
        
        return
    
    @property
    def atoms(self):
        return self._atoms
    
    @property
    def graph(self):
        return self._graph

    def to_rdkit(self):
        """Return an independent RDKit molecule with current coordinates.

        Returns
        -------
        rdkit.Chem.Mol
            Explicit-hydrogen molecular graph in ASE atom order. For inputs
            without stored chemistry, bonds are perceived from coordinates
            using the specified total charge.

        Raises
        ------
        ValueError
            If coordinate-based perception is requested for a periodic
            structure, or chemistry conflicts with formal-charge annotations.
        """
        return perceive_molecule(self.atoms, charge=self._tot_charge)

    def generate_conformer(self, seed=0, minimize=False, max_iterations=1000):
        """Generate molecular coordinates with RDKit ETKDGv3.

        Parameters
        ----------
        seed : int, default 0
            Nonnegative 32-bit embedding seed.
        minimize : bool, default False
            Also minimize the new coordinates with MMFF94.
        max_iterations : int, default 1000
            Maximum MMFF94 iterations when ``minimize=True``.

        Returns
        -------
        float or None
            MMFF94 energy in kcal/mol when minimized, otherwise None.

        Raises
        ------
        ValueError
            If options or chemistry are invalid, MMFF parameters are missing,
            or the structure is periodic, disconnected, or constrained.
        RuntimeError
            If embedding or minimization fails. Coordinates are unchanged.

        Notes
        -----
        Preserves atom ordering, topology and charges. A conformer is an
        isolated-molecule starting geometry, not an equilibrated ensemble.
        """
        from rdkit.Chem import rdDistGeom
        from mdinterface.core.chemistry import minimize_molecule

        if not isinstance(seed, (int, np.integer)) or not 0 <= seed < 2**31:
            raise ValueError("seed must be a nonnegative 32-bit integer.")
        if not isinstance(max_iterations, (int, np.integer)) or max_iterations < 1:
            raise ValueError("max_iterations must be a positive integer.")
        mol = self._geometry_molecule()
        params = rdDistGeom.ETKDGv3()
        params.randomSeed = int(seed)
        if rdDistGeom.EmbedMolecule(mol, params) < 0:
            raise RuntimeError("RDKit could not embed the molecule; try another seed.")
        energy = minimize_molecule(mol, max_iterations) if minimize else None
        positions = mol.GetConformer().GetPositions()
        if not np.isfinite(positions).all():
            raise RuntimeError("RDKit produced nonfinite coordinates.")
        self.atoms.set_positions(positions)
        return energy

    def minimize_geometry(self, max_iterations=1000):
        """Minimize existing molecular coordinates with RDKit MMFF94.

        Parameters
        ----------
        max_iterations : int, default 1000
            Maximum minimization iterations.

        Returns
        -------
        float
            MMFF94 energy in kcal/mol, not an OPLS-AA energy.

        Raises
        ------
        ValueError
            If arguments or chemistry are invalid, parameters are unavailable,
            or the structure is periodic, disconnected, or constrained.
        RuntimeError
            If minimization fails. Original coordinates remain unchanged.

        Notes
        -----
        Does not embed a new conformer or change simulation parameters.
        """
        from mdinterface.core.chemistry import minimize_molecule

        mol = self._geometry_molecule()
        energy = minimize_molecule(mol, max_iterations)
        self.atoms.set_positions(mol.GetConformer().GetPositions())
        return energy

    def _geometry_molecule(self):
        if any(self.atoms.pbc) or self.atoms.constraints:
            raise ValueError("Geometry preparation requires an unconstrained, nonperiodic molecule.")
        mol = self.to_rdkit()
        if len(Chem.GetMolFrags(mol)) != 1:
            raise ValueError("Geometry preparation requires one connected molecule.")
        return mol

    def to_smiles(self, mapped=False):
        """Return canonical isomeric SMILES for the molecular structure.

        Parameters
        ----------
        mapped : bool, default False
            Include persistent atom-map numbers.

        Returns
        -------
        str
            SMILES with formal charges and stereochemistry.
        """
        mol = self.to_rdkit()
        if not mapped:
            for atom in mol.GetAtoms():
                atom.SetAtomMapNum(0)
        return Chem.MolToSmiles(Chem.RemoveHs(mol), isomericSmiles=True)
    
    @property
    def bonds(self):
        bonds = self._find_interactions(1, self._bmap) if self._bmap else [[], []]
        if self._xmap:
            pairs, types = self._find_extra_bonds()
            bonds = [bonds[0] + pairs, bonds[1] + types]
        return bonds

    def _find_extra_bonds(self):
        found = {}
        for i, _, k in find_unique_paths_of_length(self.graph, 2):
            if self.graph.has_edge(i, k):
                continue
            labels = (self._sids[i], self._sids[k])
            symbols = tuple(label.split("_")[0] for label in labels)
            for key, pair in ((labels, [i, k]), (labels[::-1], [k, i]), (symbols, [i, k]), (symbols[::-1], [k, i])):
                if key in self._xmap:
                    found.setdefault(frozenset((i, k)), (pair, self._xmap[key]))
                    break
        return [pair for pair, _ in found.values()], [index for _, index in found.values()]
    
    @property
    def angles(self):
        if not self._amap: return [[], []]
        return self._find_interactions(2, self._amap)
    
    @property
    def dihedrals(self):
        if not self._dmap: return [[], []]
        return self._find_interactions(3, self._dmap)
    
    @property
    def impropers(self):
        if not self._imap: return [[], []]
        return self._find_interactions(3, self._imap, impropers=True)
        
    @property
    def _sids(self):
        return self.atoms.arrays["sids"]

    @_sids.setter
    def _sids(self, atom_ids):
        self.atoms.arrays["sids"] = atom_ids
            
    def copy(self):
        return copy.deepcopy(self)

    def update_type(self, old, **changes):
        """
        Change parameters of one of this species' types.

        Every interaction of ``old``'s type takes the new parameters and keeps
        its own atom labels; rename labels with :meth:`set_label`.

        Parameters
        ----------
        old : Atom, Bond, Angle, Dihedral or Improper
            The type to change, as held by this species (``_stype``, ``_btype``, ...).
        **changes
            Fields to change, such as ``eps=0.2`` or ``kr=500``.

        Returns
        -------
        Topology
            The new type, now held by this species.

        Raises
        ------
        ValueError
            If ``old`` is not one of this species' types.
        TypeError
            If a field is unknown or is a label.
        """
        labels = {"label", "a1", "a2", "a3", "a4"} & changes.keys()
        if labels:
            raise TypeError(f"update_type() does not change labels ({', '.join(sorted(labels))}): use set_label().")
        new = old.replace(**changes)
        if any(atom is old for atom in self._stype):
            self._stype = [new if atom is old else atom for atom in self._stype]
            self._swap_kept_type(old, new)
            self._update_topology_indexing()
            return new
        for kind, name in zip("badi", ("bonds", "angles", "dihedrals", "impropers")):
            types = getattr(self, f"_{kind}type")
            index = next((i for i, item in enumerate(types) if item is old), None)
            if index is None:
                continue
            ids = getattr(self, f"_{kind}ids")
            items = getattr(self, f"_old_{name}")
            changed = [i for i in range(len(items)) if ids[i] == index]
            setattr(self, f"_old_{name}", [item.replace(**changes) if i in changed else item
                                            for i, item in enumerate(items)])
            extra = [item for item in self._old_extra_bonds if kind == "b" and self._xmap[item.symbols] == index]
            if extra:
                self._old_extra_bonds = [item.replace(**changes) if item in extra else item
                                         for item in self._old_extra_bonds]
            self._swap_kept_type(old, new)
            self._update_topology_mappings()
            position = getattr(self, f"_{kind}ids")[changed[0]] if changed else self._xmap[extra[0].symbols]
            return getattr(self, f"_{kind}type")[position]
        raise ValueError(f"{old!r} is not one of the types of {self.resname}.")

    def _swap_kept_type(self, old, new):
        for table in self._kept_types.values():
            for key, kept in table.items():
                if kept is old:
                    table[key] = new

    def set_label(self, old, new=None):
        """
        Rename atom-type labels in the atoms, the types and every interaction.

        Parameters
        ----------
        old : str or dict
            The label to rename, or a ``{old: new}`` mapping.
        new : str, optional
            The new label, when ``old`` is a label.

        Raises
        ------
        ValueError
            If a label is unknown, two labels would collide, or a new label
            changes the element prefix before ``_``.
        """
        mapping = dict(old) if isinstance(old, dict) else {old: new}
        unknown = sorted(set(mapping) - set(self._smap))
        if unknown:
            raise ValueError(f"{self.resname} has no atom label {', '.join(map(str, unknown))}.")
        prefix = sorted(old for old, new in mapping.items() if str(new).split("_")[0] != old.split("_")[0])
        if prefix:
            raise ValueError(f"New labels must keep the element prefix before '_' of {', '.join(prefix)}: "
                             "interactions declared by element match through it.")

        def rename(label):
            return mapping.get(label, label)

        if len({rename(label) for label in self._smap}) < len(self._smap):
            raise ValueError(f"Renaming {mapping} would make labels of {self.resname} collide.")

        def relabel(item):
            if isinstance(item, Atom):
                return item.replace(label=rename(item.label)) if item.label in mapping else item
            if not mapping.keys() & set(item.symbols):
                return item
            return item.replace(**{f"a{i + 1}": rename(label) for i, label in enumerate(item.symbols)})

        swapped = {id(atom): relabel(atom) for atom in self._stype}
        self._stype = [swapped[id(atom)] for atom in self._stype]
        self._kept_types = {kind: {key: swapped[id(kept)] if id(kept) in swapped else relabel(kept)
                                   for key, kept in table.items()}
                            for kind, table in self._kept_types.items()}
        for name in ("bonds", "angles", "dihedrals", "impropers", "extra_bonds"):
            setattr(self, f"_old_{name}", [relabel(item) for item in getattr(self, f"_old_{name}")])
        self._sids = np.array([rename(label) for label in self._sids])
        self._smap = {rename(label): index for label, index in self._smap.items()}
        self._update_topology_mappings()

    def _definition_key(self):
        """Return a comparable description of this species, excluding coordinates."""
        labels, indices = self.get_atom_types(return_index=True)
        atoms = tuple(
            (str(label), int(number), float(mass), float(charge),
             self._stype[index].eps, self._stype[index].sig, self._stype[index].source_id)
            for label, index, number, mass, charge in zip(
                labels, indices, self.atoms.numbers, self.atoms.get_masses(), self.charges)
        )
        edges = tuple(sorted(tuple(sorted((int(a), int(b)))) for a, b in self.graph.edges))
        interactions = []
        for name, key in (("bonds", "_btype"), ("angles", "_atype"),
                          ("dihedrals", "_dtype"), ("impropers", "_itype")):
            members, types = getattr(self, name)
            parameters = getattr(self, key)
            interactions.append(tuple(
                (tuple(int(i) for i in ids), tuple(parameters[tid].values), parameters[tid].source_id)
                for ids, tid in zip(members, types)
            ))
        return atoms, edges, tuple(interactions)
    
    @property
    def charges(self):
        return self.atoms.get_initial_charges()
    
    @property
    def calc(self):
        return self.atoms.calc
    
    # read atoms to return ase.Atoms
    @staticmethod
    def _read_atoms(atoms, charges, chg_scaling=1.0, pbc=False):
        
        # initialize atoms obj
        if isinstance(atoms, str):
            try:
                atoms = ase.io.read(atoms)
            except Exception:
                try:
                    atoms = ase.build.molecule(atoms)
                except Exception:
                    atoms = ase.Atoms(atoms)
        elif isinstance(atoms, ase.Atoms):
            atoms = atoms.copy()
        
        # assign charges
        if charges is not None:
            charges = as_list(charges)
            if len(charges) == 1:
                charges = len(atoms)*charges
        else:
            charges = atoms.get_initial_charges()
            
        # rescale charges if needed
        charges = chg_scaling*np.asarray(charges)
        atoms.set_initial_charges(charges)
        
        # see if stype is already present and contains Atom objects (not raw
        # strings from a serialized xyz -- those can't be used without LJ data)
        if "stype" in atoms.arrays:
            stype = atoms.arrays["stype"]
            if len(stype) == 0 or not hasattr(stype[0], "label"):
                stype = None
        else:
            stype = None
            
        return atoms, stype
    
    def _setup_topology(self, atoms, bonds, angles, dihedrals, impropers,
                        keep_ids=False, declared=None):
        """
        Set up the topology from per-atom types and per-interaction items.

        With ``keep_ids``, items keep their ``source_id`` and ``declared`` (one
        type per file type ID and kind) becomes ``_kept_types``; otherwise
        source IDs are cleared and identical types merge.
        """
        atoms, bonds, angles, dihedrals, impropers, declared = copy.deepcopy(
            ([*as_list(atoms)], [*as_list(bonds)], [*as_list(angles)], [*as_list(dihedrals)],
             [*as_list(impropers)], declared or {}))
        if not keep_ids:
            declared = {}
            atoms, bonds, angles, dihedrals, impropers = (
                [item.replace(source_id=None) for item in items] for items in (atoms, bonds, angles, dihedrals, impropers))
        self._kept_types = declared

        self._stype, index = pmap.map_types(atoms, declared.get("atoms"))
        self._smap = pmap.index_by_label(atoms, index)
        self._sids = np.array([atom.label for atom in atoms])

        self._old_bonds = bonds
        self._old_angles = angles
        self._old_dihedrals = dihedrals
        self._old_impropers = impropers
        
        # map list of inputs
        self._update_topology_mappings()
        
        return
    
    def _update_topology_mappings(self):
        """
        Update topology mappings.
        """
        extra = self._old_extra_bonds
        for kind, name in zip("badi", ("bonds", "angles", "dihedrals", "impropers")):
            items = getattr(self, f"_old_{name}")
            types, index = pmap.map_types(items + extra if kind == "b" else items, self._kept_types.get(name))
            setattr(self, f"_{kind}type", types)
            setattr(self, f"_{kind}map", pmap.index_by_label(items, index))
            setattr(self, f"_{kind}ids", np.array(index[:len(items)]))
            if kind == "b":
                self._xmap = pmap.index_by_label(extra, index[len(items):])

        # Update topology to ensure consistency
        self._update_topology_indexing()

        return
    
    def _update_topology_indexing(self):
        formula = self.atoms.get_chemical_formula()
        
        for declared in getattr(self, "_kept_types", {}).values():
            for attr in declared.values():
                attr._assign(formula=formula, resname=self.resname)

        for attributes in ["_btype", "_atype", "_dtype", "_itype", "_stype"]:
            attr_type = []
            for attr in self.__getattribute__(attributes):
                attr._assign(formula=formula, resname=self.resname)
                if attr.id is None or attr.id in attr_type:
                    idx = find_smallest_missing(attr_type, start=1)
                    attr._assign(id=idx)
                else:
                    idx = attr.id
                attr_type.append(idx)
        
        return

    def _update_junction_lj_types(self, cut_idxs, snippet_idxs, sn_atypes):
        """Update LJ atom types for junction atoms using a snippet LigParGen result.

        Called after a junction snippet run to correct the OPLS types of atoms
        that had H caps substituting their real bonded partner during the
        segment/monomer LigParGen run.  Only the atoms in *cut_idxs* are
        updated; atoms further from the cut already have correct context.

        Parameters
        ----------
        cut_idxs : iterable of int
            Original atom indices whose types need correcting (typically the
            two atoms on either side of the cut bond).
        snippet_idxs : array-like of int
            Mapping from snippet positions to original atom indices.
        sn_atypes : list of Atom
            Atom-type objects returned by ``run_ligpargen`` for the snippet.
        """
        for cut_idx in cut_idxs:
            sn_pos     = int(np.argwhere(snippet_idxs == cut_idx)[0][0])
            new_atom   = sn_atypes[sn_pos]
            atom_label = str(self._sids[cut_idx])
            existing_idx = next(
                (idx for idx, a in enumerate(self._stype) if a == new_atom),
                None)
            if existing_idx is None:
                self._stype.append(new_atom.replace(label=atom_label))
                existing_idx = len(self._stype) - 1
            self._smap[atom_label] = existing_idx

    def _add_to_topology(self, bonds=None, angles=None, dihedrals=None, impropers=None):
        """Add interactions, replacing those already stored over the same atoms."""
        def atoms_of(item):
            if isinstance(item, Improper):
                return {frozenset(item.symbols)}
            return {item.symbols, item.symbols[::-1]}

        for name, items in (("bonds", bonds), ("angles", angles), ("dihedrals", dihedrals), ("impropers", impropers)):
            items = [*as_list(items)] if items is not None else []
            covered = set().union(*map(atoms_of, items))
            setattr(self, f"_old_{name}",
                    [old for old in getattr(self, f"_old_{name}") if not atoms_of(old) & covered] + items)
        self._update_topology_mappings()

    def _split_labels(self):
        """Give every atom its own label and every interaction its own item, keeping all parameters."""
        labels = [f"{sid}_{index}" for index, sid in enumerate(self._sids)]

        def instances(found, types):
            return [types[t].replace(**{f"a{k + 1}": labels[i] for k, i in enumerate(ids)}) for ids, t in zip(*found)]

        atoms = [self._stype[self._smap[sid]].replace(label=label) for sid, label in zip(self._sids, labels)]
        regular = self._find_interactions(1, self._bmap) if self._bmap else [[], []]
        extra = self._find_extra_bonds() if self._xmap else [[], []]
        self._old_extra_bonds = instances(extra, self._btype)
        self._setup_topology(atoms, instances(regular, self._btype), instances(self.angles, self._atype),
                             instances(self.dihedrals, self._dtype), instances(self.impropers, self._itype))

    def _cleanup_topology(self):
        """Drop interactions whose labels, elements or wildcards match none of the remaining atoms."""
        known = {"x", *self._sids, *(sid.split("_")[0] for sid in self._sids)}
        for name in ("bonds", "angles", "dihedrals", "impropers"):
            items = getattr(self, f"_old_{name}")
            setattr(self, f"_old_{name}", [item for item in items if known.issuperset(item.symbols)])
        self._update_topology_mappings()

    def _fix_missing_interactions(self):
        
        mss_bnd = pmap.generate_missing_interactions(self, "bonds")
        mss_ang = pmap.generate_missing_interactions(self, "angles")
        mss_dih = pmap.generate_missing_interactions(self, "dihedrals")
        mss_imp = pmap.generate_missing_interactions(self, "impropers")
        
        self._add_to_topology(mss_bnd, mss_ang, mss_dih, mss_imp)
        
        return
    
    # function to setup atom types
    def _atom_types_from_lj(self, lj):
        
        # use function to retrieve IDs
        atom_type_ids, types_map = find_atom_types(self.graph, max_depth=1)
        
        atom_types = []
        for atom_id in atom_type_ids:
            
            atom_symbol = types_map[atom_id][0]
            atom_neighs = "".join(types_map[atom_id][1])
            
            label = "{}_{}".format(atom_symbol, atom_neighs)
            # types_map[atom_type] = label
            
            if label in lj:
                eps, sig = lj[label]
            elif atom_symbol in lj:
                eps, sig = lj[atom_symbol]
            else:
                eps, sig = None,None
            
            atom = Atom(atom_symbol, label=label, eps=eps, sig=sig)
            atom_types.append(atom)
                
        return atom_types
    
    def round_charges(self, nround=7):
        
        rcharges = round_list_to_sum(self.charges, round(sum(self.charges), nround), nround)
        self.atoms.set_initial_charges(rcharges)
        
        return
    
    @staticmethod
    def _store_connectivity(atoms, connectivity):
        pairs = np.array(connectivity, dtype=int).reshape(-1, 2)
        if np.any(pairs < 0) or np.any(pairs >= len(atoms)) or np.any(pairs[:, 0] == pairs[:, 1]):
            raise ValueError(f"connectivity needs pairs of different atom indices from 0 to {len(atoms) - 1}.")
        atoms.info["mdinterface_bonds"] = [tuple(pair) for pair in pairs.tolist()]
        atoms.set_array("topology_atom_id", np.arange(len(atoms), dtype=int))

    def set_atoms(self, atoms, cutoff=1.0, prune_z=False, warn=False):
        self._place_atoms(atoms, prune_z=prune_z)
        self._set_graph(self._atoms, cutoff, warn=warn)

    def _place_atoms(self, atoms, prune_z=False):
        
        # make sure no mess
        calc = atoms.calc
        atoms = atoms.copy()
        atoms.calc = calc
        
        if prune_z:
            zmin = atoms.get_positions(wrap=True)[:,2].min()
            zmax = atoms.get_positions(wrap=True)[:,2].max()
            atoms.translate([0,0,-zmin])
            atoms.cell[2][2] = zmax-zmin
            atoms.pbc[2] = False
        
        if not any(atoms.pbc):
            atoms.set_center_of_mass([0,0,0])
        
        self._atoms = atoms

    def _set_graph(self, reference, cutoff, warn=False):
        """Set the bond graph from the stored bonds, or detect it from the coordinates of *reference*."""
        atoms = self._atoms
        self._bond_reference = None
        mol = stored_molecule(atoms)
        if mol is not None:
            self._graph = graph_from_molecule(mol)
        elif "mdinterface_bonds" in atoms.info:
            ids = atoms.arrays["topology_atom_id"]
            if len(set(ids)) != len(ids):
                raise ValueError("Imported topology atom identifiers must be unique.")
            index = {int(number): position for position, number in enumerate(ids)}
            self._graph = nx.Graph()
            self._graph.add_nodes_from((i, {"element": symbol}) for i, symbol in enumerate(atoms.get_chemical_symbols()))
            self._graph.add_edges_from((index[a], index[b]) for a, b in atoms.info["mdinterface_bonds"] if a in index and b in index)
        else:
            self._graph = molecule_to_graph(reference, cutoff_scale=cutoff, unbonded=self._unbonded,
                                            bonded_pairs=self._bonded_pairs, warn=warn)
            # repeat() detects bonds on this structure, so they do not depend on later moves
            self._bond_reference = reference.copy()

    def detect_bonds(self):
        """
        Detect the bonds again from the current coordinates.

        Bonds otherwise stay as they were when the species was created. Use
        this after a reactive simulation. It replaces bonds from SMILES,
        RDKit, a data file or ``connectivity``, and drops the stored RDKit
        molecule with its bond orders. Atom labels, types, parameters and
        charges are unchanged, so a ``UserWarning`` lists the bonds that
        formed or broke.
        """
        before = {frozenset(edge) for edge in self.graph.edges}
        for key in (_MOLECULE_KEY, "mdinterface_bonds"):
            self._atoms.info.pop(key, None)
        self._set_graph(self._atoms, self.cutoff, warn=True)
        after = {frozenset(edge) for edge in self.graph.edges}

        symbols = self._atoms.get_chemical_symbols()
        changes = [f"{status} " + "-".join(f"{symbols[index]}{index}" for index in sorted(bond))
                   for status, bonds in (("formed", after - before), ("broken", before - after))
                   for bond in sorted(bonds, key=sorted)]
        if changes:
            more = f" and {len(changes) - 5} more" if len(changes) > 5 else ""
            warn_user(f"{self.resname}: bonds changed: {', '.join(changes[:5])}{more}. Atom labels and parameters still "
                      "describe the previous bonds.")
    
    def assign_calculator(self, calc=None):
        self.atoms.calc = calc
        return
    
    # covnert to mda.Universe
    def to_universe(self, charges=True, layered=False, match_cell=False, xydim=None):
        
        # empty top object
        top = mda.core.topology.Topology(n_atoms=len(self.atoms))
        
        # empty universe
        uni = mda.Universe(top, self.atoms.get_positions(), to_guess=())
        
        # add some stuff
        uni.add_TopologyAttr("masses", self.atoms.get_masses())
        uni.add_TopologyAttr("resnames", [self.resname])
        # add atom symbols
        atom_symbols = self.atoms.get_chemical_symbols()
        uni.add_TopologyAttr("names", atom_symbols)
        uni.add_TopologyAttr("elements", atom_symbols)
        
        # generate type
        types, indexes = self.get_atom_types(return_index=True)
        uni.add_TopologyAttr("types", types)
        uni.add_TopologyAttr("type_index", indexes)
        molids = self.atoms.arrays.get("mol-id") if getattr(self, "_kept_types", {}) else None
        uni.add_TopologyAttr(SourceMolIDs(np.full(len(self.atoms), -1) if molids is None else np.asarray(molids, dtype=int)))
        
        # populate with bonds and angles
        for att in ["bonds", "angles", "dihedrals", "impropers"]:
            attribute, types = self.__getattribute__(att)
            att_types = self._type2id(att, types)
            uni._add_topology_objects(att, attribute, types=att_types)
        
        # add charges
        if charges:
            uni.add_TopologyAttr("charges", self.atoms.get_initial_charges())
            
        # layer it nicely
        if layered:
            layer_idxs, __ = ase.geometry.get_layers(self.atoms, [0,0,1],
                                                      tolerance=0.01)
            # layers joined by bonds stay together: merging separate groups drops the bonds between them
            joined = nx.Graph()
            joined.add_nodes_from(layer_idxs.tolist())
            joined.add_edges_from((layer_idxs[a], layer_idxs[b]) for a, b in self.bonds[0])
            groups = [uni.atoms[np.flatnonzero(np.isin(layer_idxs, list(layers)))]
                      for layers in sorted(nx.connected_components(joined), key=min)]
                
            uni = mda.Merge(*groups)
            
            # uni.residues[0].resids = layer_idxs
        
        # match the cell!
        if match_cell:
            assert xydim is not None
            zz = self.atoms.get_cell()[2][2]
            tatoms = self.atoms.copy()
            
            tatoms.set_cell([xydim[0], xydim[1], zz], scale_atoms=True)
            
            uni.dimensions = tatoms.cell.cellpar()
            uni.atoms.positions = tatoms.get_positions()
            
        # if has cell info, pass them along
        elif self.atoms.get_cell():
            uni.dimensions = self.atoms.cell.cellpar()
                
        return uni
    
    def repeat(self, rep, make_cubic=False):
        
        reference = self._bond_reference
        if reference is None or np.allclose(reference.positions, self.atoms.positions):
            reference = self.atoms
        reference = reference.copy()
        reference.pbc = self.atoms.pbc
        if reference.cell.rank < 3:
            reference.set_cell(self.atoms.cell)
        reference = reference.repeat(rep)
        atoms = self.atoms.repeat(rep)
        atoms.calc = self.calc
        multiplier = len(atoms) // len(self.atoms)
        mol = stored_molecule(self.atoms)
        if mol is not None:
            combined = Chem.Mol(mol)
            map_stride = max(a.GetAtomMapNum() for a in mol.GetAtoms())
            for repetition in range(1, multiplier):
                extra = Chem.Mol(mol)
                for atom in extra.GetAtoms():
                    atom.SetAtomMapNum(atom.GetAtomMapNum() + repetition * map_stride)
                combined = Chem.CombineMols(combined, extra)
            store_molecule(atoms, combined)

        if multiplier > 1 and getattr(self, "_kept_types", {}) and "mol-id" in atoms.arrays:
            ids = self.atoms.arrays["mol-id"]
            span = ids.max() - ids.min() + 1
            copies = [-2 - (ids - ids.min()) - copy * span for copy in range(1, multiplier)]
            atoms.set_array("mol-id", np.concatenate([ids, *copies]))
            warn_user(f"{self.resname}: tiled copies of a kept species get new molecule IDs after the highest kept ID.")

        if "mdinterface_bonds" in atoms.info:
            atoms.info["mdinterface_bonds"] = self._repeated_edges((rep,) * 3 if np.isscalar(rep) else tuple(rep))
            atoms.set_array("topology_atom_id", np.arange(len(atoms), dtype=int))

        if make_cubic:  # Note: assumes orthogonal cell; off-diagonal components are discarded
            
            for tiled in (atoms, reference):
                tiled.set_cell([*np.diag(tiled.cell), 90, 90, 90])
                tiled.wrap()
        
        self._place_atoms(atoms)
        self._set_graph(reference, self.cutoff)
        self._tot_charge *= multiplier
        
        return
    
    def _repeated_edges(self, rep):
        """Bond graph edges after ``ase.Atoms.repeat(rep)``, joining each atom to its nearest periodic image."""
        edges = np.array(self.graph.edges, dtype=int).reshape(-1, 2)
        vectors = self.atoms.positions[edges[:, 1]] - self.atoms.positions[edges[:, 0]]
        images = np.zeros_like(vectors, dtype=int)
        if any(self.atoms.pbc):
            fractions = np.linalg.solve(self.atoms.cell.complete().T, vectors.T).T
            images = -np.round(fractions).astype(int) * self.atoms.pbc
        tiled = []
        for tile in np.ndindex(*rep):
            neighbors = np.ravel_multi_index(((np.array(tile) + images) % rep).T, rep)
            first = np.ravel_multi_index(tile, rep) * len(self.atoms) + edges[:, 0]
            tiled += zip(first.tolist(), (neighbors * len(self.atoms) + edges[:, 1]).tolist())
        return tiled

    def _find_interactions(self, path_length, tag_map, impropers=False):
        
        if not impropers:
            paths = find_unique_paths_of_length(self.graph, path_length)
        else:
            paths = find_improper_idxs(self.graph)
            
        interaction_list = []
        interaction_type = []
        # impropers that match no stored order fall back to their atom labels, with the central atom
        # placed where its label first occurs, since its position depends on the force field
        by_labels = {tuple(sorted(key)): key for key in tag_map} if impropers else {}
        by_center = {key[0]: key for key in tag_map if key[1:] == ("x", "x", "x")} if impropers else {}

        def central(indices):
            return next(index for index in indices if self.graph.degree(index) == 3
                        and all(self.graph.has_edge(index, other) for other in indices if other != index))

        for indices in paths:
            atoms = [self._sids[idx] for idx in indices]
            symbols = [atom.split("_")[0] for atom in atoms]

            if tuple(atoms) in tag_map:
                interaction_list.append(indices)
                interaction_type.append(tag_map[tuple(atoms)])
            elif tuple(atoms[::-1]) in tag_map:
                interaction_list.append(indices[::-1])
                interaction_type.append(tag_map[tuple(atoms[::-1])])
            elif tuple(symbols) in tag_map:
                interaction_list.append(indices)
                interaction_type.append(tag_map[tuple(symbols)])
            elif tuple(symbols[::-1]) in tag_map:
                interaction_list.append(indices[::-1])
                interaction_type.append(tag_map[tuple(symbols[::-1])])
            elif tuple(sorted(atoms)) in by_labels:
                key = by_labels[tuple(sorted(atoms))]
                center = central(indices)
                free = [index for index in indices if index != center]
                ordered = []
                for label in key:
                    if center is not None and label == self._sids[center]:
                        ordered.append(center)
                        center = None
                    else:
                        match = next(index for index in free if self._sids[index] == label)
                        free.remove(match)
                        ordered.append(match)
                interaction_list.append(ordered)
                interaction_type.append(tag_map[key])
            elif by_center:
                center = central(indices)
                key = by_center.get(self._sids[center]) or by_center.get(self._sids[center].split("_")[0])
                if key is not None:
                    interaction_list.append([center, *(index for index in indices if index != center)])
                    interaction_type.append(tag_map[key])
        
        interaction_list = np.array(interaction_list, dtype=int)
        interaction_type = np.array(interaction_type, dtype=int)
        
        return [interaction_list.tolist(), interaction_type.tolist()]
    
    def get_atom_types(self, return_index=False):
        
        type_indexes = np.array([self._smap[ii] for ii in self._sids])
        atom_types   = np.array([self._stype[ii].extended_label for ii in type_indexes])
            
        if return_index:
            return atom_types, type_indexes
        
        return atom_types
    
    # method to estimate the volume of the specie
    def estimate_specie_volume(self, probe_radius=0):
        
        try:
            from libarvo import molecular_vs
        except ImportError:
            raise ImportError(
                "libarvo is required for volume estimation but is not installed. "
                "Install it with: pip install libarvo"
            )

        centers = self.atoms.get_positions()
        radii = [vdw_radii[ii] for ii in self.atoms.get_atomic_numbers()]

        volume, surface = molecular_vs(centers, radii, probe_radius)

        return volume
    
    # method to estimate the radius of the specie if it were a sphere
    def estimate_specie_radius(self, probe_radius=0):
        volume = self.estimate_specie_volume(probe_radius=probe_radius)
        return (3 * volume / (4 * np.pi)) ** (1/3)
    
    def view(self):
        from ase.visualize import view

        view(self.atoms)
        return

    def _type2id(self, attribute, types):
        
        # Get the corresponding attribute list
        if attribute == "bonds":
            attribute_list = self._btype
        elif attribute == "angles":
            attribute_list = self._atype
        elif attribute == "dihedrals":
            attribute_list = self._dtype
        elif attribute == "impropers":
            attribute_list = self._itype
        elif attribute == "atoms":
            attribute_list = self._stype
        else:
            raise ValueError("Invalid topology attribute type.")
        
        return [attribute_list[idx].id for idx in types]
    
    def suggest_missing_interactions(self, stype="all"):
        
        # Check for missing interactions
        missing_bonds = pmap.find_missing_bonds(self)
        missing_angles = pmap.find_missing_angles(self)
        missing_dihedrals = pmap.find_missing_dihedrals(self)
        missing_impropers = pmap.find_missing_impropers(self)
        
        suggestions = {
            "bonds": missing_bonds,
            "angles": missing_angles,
            "dihedrals": missing_dihedrals,
            "impropers": missing_impropers
        }
        
        if stype == "all":
            return suggestions
        return suggestions[stype]

    def __repr__(self):
        return f"{self.__class__.__name__}({self.resname})"

    def find_relevant_distances(self, Nmax, Nmin=0, centers=None, Ninv=0):
        
        unique_pairs_list = find_relevant_distances(self.graph, Nmax, Nmin=Nmin,
                                                    centers=centers, Ninv=Ninv)
        return unique_pairs_list

    def plot_graph(self, show_bonds=False):
        import matplotlib.pyplot as plt

        from mdinterface.utils.draw import draw_bond_markers

        
        colors = [jmol_colors[a.number] for a in self.atoms]
        
        # node_pos = nx.spring_layout(self.graph, k=1.5/np.sqrt(self.graph.order()))
        node_pos = nx.kamada_kawai_layout(self.graph)
        
        fig, ax = plt.subplots()
        nx.draw(self.graph, pos=node_pos, with_labels=True, node_color=colors,
                node_size=1000, edge_color='black', linewidths=2, font_size=15,
                edgecolors="black", ax=ax, width=2)
        
        if show_bonds:
            draw_bond_markers(ax, self, node_pos, jmol_colors)
    
        plt.show()
        
        return

    def update_positions(self, positions=None, cellpar=None, atoms=None, prune_z=False):
        """
        Replace the coordinates and cell, keeping the bonds and parameters.

        Parameters
        ----------
        positions : array-like, optional
            New coordinates in Å, in the current atom order.
        cellpar : array-like, optional
            New cell, in any form ``ase.Atoms.set_cell`` accepts.
        atoms : ase.Atoms, optional
            Structure to take both from instead.
        prune_z : bool, default False
            Shrink the cell to the atoms along Z and make Z nonperiodic.

        See Also
        --------
        detect_bonds : Detect the bonds again from the new coordinates.
        """
        if atoms is not None:
            positions = atoms.get_positions()
            cellpar   = atoms.get_cell()
        
        atoms = self._atoms.copy()
        atoms.calc = self.calc
        
        if positions is not None:
            atoms.set_positions(positions)
        if cellpar is not None:
            atoms.set_cell(cellpar)
            
        self._place_atoms(atoms, prune_z=prune_z)
        
        return
    
    def write_gromacs_itp(self, filename=None, *, include_atomtypes=True):
        """
        Write a GROMACS include topology (.itp) file for this species.

        See :func:`~mdinterface.io.gromacswriter.write_gromacs_itp` for full
        documentation.

        Parameters
        ----------
        filename : str, optional
            Output filename. Defaults to ``{resname}.itp``.
        include_atomtypes : bool, default True
            Include atom types in this file. For multi-species exports, use
            False and supply ``species`` to ``write_gromacs_top`` to define
            all atom types before all molecule definitions.
        """
        warn_user("write_gromacs_itp is experimental -- verify output before production use.")
        from mdinterface.io.gromacswriter import write_gromacs_itp
        write_gromacs_itp(self, filename=filename, include_atomtypes=include_atomtypes)

    def validate_force_field(self):
        """Raise if molecular parameters required for classical export are missing.

        Returns
        -------
        None
            Successful validation returns None.

        Raises
        ------
        ValueError
            If charges or coefficients are nonfinite, pair parameters are
            missing, or molecular bonds, angles or proper torsions are unassigned.

        Notes
        -----
        Completeness uses explicit chemistry or an existing bonded topology.
        Improper coefficients are checked when assigned; missing impropers
        cannot be inferred universally from connectivity. Constraints and
        force-field compatibility remain the caller's responsibility.
        """
        errors = []
        if not np.isfinite(self.charges).all():
            errors.append("nonfinite partial charges")
        for index in set(self._smap[sid] for sid in self._sids):
            atom = self._stype[index]
            if any(value is None or not np.isfinite(value) or value < 0 for value in (atom.eps, atom.sig)):
                errors.append(f"missing or invalid pair parameters for {atom.label}")
        molecular = stored_molecule(self.atoms) is not None or any((self._old_bonds, self._old_angles, self._old_dihedrals))
        for kind, type_key, finder in (("bonds", "_btype", pmap.find_missing_bonds),
                                       ("angles", "_atype", pmap.find_missing_angles),
                                       ("dihedrals", "_dtype", pmap.find_missing_dihedrals),
                                       ("impropers", "_itype", None)):
            if molecular and finder is not None:
                missing = finder(self)
                if missing:
                    errors.append(f"{len(missing)} unassigned {kind} (first: {missing[0]})")
            _, indices = getattr(self, kind)
            for index in set(indices):
                parameter = getattr(self, type_key)[index]
                values = parameter.values[:4] if kind == "dihedrals" and parameter.values[-1] is None else parameter.values
                if any(value is None or not np.isfinite(value) for value in values):
                    errors.append(f"missing or nonfinite {kind} coefficients for {parameter.symbols}")
        for kind, declared in getattr(self, "_kept_types", {}).items():
            for type_id, parameter in declared.items():
                values = (parameter.eps, parameter.sig) if kind == "atoms" else parameter.values
                if kind == "dihedrals" and parameter.values[-1] is None:
                    values = values[:4]
                if any(value is None or not np.isfinite(value) for value in values):
                    errors.append(f"missing coefficients for kept {kind[:-1]} type {type_id}")
        if errors:
            raise ValueError(f"Incomplete force field for {self.resname}: " + "; ".join(errors))

    def _parameterization_copy(self):
        attributes = ["_stype", "_smap"]
        attributes += [f"_{kind}{suffix}" for kind in "badi" for suffix in ("type", "map", "ids")]
        attributes += [f"_old_{kind}" for kind in ("bonds", "angles", "dihedrals", "impropers")]
        staged = copy.copy(self)
        staged._atoms = self.atoms.copy()
        staged.__dict__.update(copy.deepcopy({key: getattr(self, key) for key in attributes}))
        return staged, attributes

    def _apply_parameterization(self, staged, attributes):
        self.atoms.set_initial_charges(staged.charges)
        self._sids = staged._sids.copy()
        self._graph = staged._graph
        self.atoms.info.update(staged.atoms.info)
        for name in ("nominal_charge", "atom_map"):
            if name in staged.atoms.arrays:
                self.atoms.set_array(name, staged.atoms.arrays[name].copy())
        self.__dict__.update({key: getattr(staged, key) for key in attributes})
        if self._kept_types:
            warn_user(f"{self.resname}: re-parameterization replaced its types, so the LAMMPS type IDs kept from "
                      "the data file are dropped.")
            self._kept_types = {}
        # LigParGen output is read as a data file, so its type numbers arrive as source IDs
        self._stype = [atom.replace(source_id=None) for atom in self._stype]
        for name in ("bonds", "angles", "dihedrals", "impropers"):
            setattr(self, f"_old_{name}", [item.replace(source_id=None) for item in getattr(self, f"_old_{name}")])
        self._update_topology_mappings()

    def parameterize(self, snippet_radius=12, charge_correction="none",
                     cap_element="H", segment_size=200):
        """Assign LigParGen OPLS-AA parameters atomically.

        Parameters
        ----------
        snippet_radius : int, default 12
            Graph radius of junction snippets when segmentation is needed.
        charge_correction : {"none", "uniform"}, default "none"
            Optional uniform correction to the stored molecular charge.
        cap_element : str, default "H"
            Neutral monovalent cap used at segment boundaries.
        segment_size : int, default 200
            Maximum atoms per segment, including caps, at most 200.

        Returns
        -------
        dict
            Charge audit with initial, refined and final charges, formal
            target, residual, correction per atom, and junction count.

        Raises
        ------
        ValueError
            If options, returned parameters, or capped fragment sizes are invalid.
        RuntimeError
            If fragmentation or parameterization fails. Original parameters
            and coordinates remain unchanged.

        Notes
        -----
        Small molecules are parameterized directly. Larger molecules use
        capped segments and junction refinement. Coordinates are preserved.
        """
        from mdinterface.externals.ligpargen import refine_large_specie_topology
        return refine_large_specie_topology(
            self, snippet_radius=snippet_radius, charge_correction=charge_correction,
            cap_element=cap_element, segment_size=segment_size)

    def refine_large_topology(self, snippet_radius=12, cap_element="H",
                              charge_correction="none", segment_size=200):
        """Parameterize using the same atomic workflow as :meth:`parameterize`.

        Parameters
        ----------
        snippet_radius : int, default 12
            Graph radius for junction snippets.
        cap_element : str, default "H"
            Neutral monovalent capping element.
        charge_correction : {"none", "uniform"}, default "none"
            Optional uniform correction to the stored total charge.
        segment_size : int, default 200
            Maximum segment size including caps.

        Returns
        -------
        dict
            Parameterization charge audit.
        """
        return self.parameterize(snippet_radius, charge_correction, cap_element, segment_size)

    def mark_attachment_sites(self, head_map, tail_map, leaving_element="H"):
        """Mark neutral terminal leaving atoms using RDKit atom-map identifiers.

        Parameters
        ----------
        head_map, tail_map : int
            Maps of the head and tail leaving atoms, or their anchor atoms.
            Anchors with multiple candidate leaving atoms are accepted only
            for equivalent hydrogens on a non-stereogenic center.
        leaving_element : str, default "H"
            Element of the neutral singly bonded leaving atoms.

        Raises
        ------
        ValueError
            If maps are absent, sites overlap, or a leaving atom is ambiguous,
            charged, or not terminal. Existing annotations remain unchanged.
        """
        mol = self.to_rdkit()
        by_map = {a.GetAtomMapNum(): a for a in mol.GetAtoms()}
        selected = []
        for number in (head_map, tail_map):
            if number not in by_map:
                raise ValueError(f"Atom map {number} is not present in the molecule.")
            atom = by_map[number]
            candidates = ([atom] if atom.GetSymbol() == leaving_element else
                          [a for a in atom.GetNeighbors() if a.GetSymbol() == leaving_element])
            candidates = [a for a in candidates if a.GetDegree() == 1 and a.GetFormalCharge() == 0
                          and mol.GetBondBetweenAtoms(a.GetIdx(), a.GetNeighbors()[0].GetIdx()).GetBondType() == Chem.BondType.SINGLE]
            if len(candidates) > 1:
                equivalent_h = leaving_element == "H" and len({a.GetIsotope() for a in candidates}) == 1
                if not equivalent_h or atom.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED:
                    raise ValueError(f"Ambiguous leaving atoms at map {number}; specify the leaving atom's map.")
            if not candidates:
                raise ValueError(f"Map {number} has no neutral terminal {leaving_element} leaving atom.")
            selected.append(candidates[0].GetIdx())
        if selected[0] == selected[1]:
            raise ValueError("Head and tail must select different leaving atoms.")
        marks = np.zeros(len(self.atoms), dtype=int)
        marks[selected] = [1, 2]
        self.atoms.set_array("polymerize", marks)

    def write_gro(self, filename=None):
        """
        Write a GROMACS structure (.gro) file for this species.

        Parameters
        ----------
        filename : str, optional
            Output filename. Defaults to ``{resname}.gro``.
        """
        if filename is None:
            filename = f"{self.resname}.gro"
        from mdinterface.io.gromacswriter import write_gro
        write_gro(self.to_universe().atoms, filename)

    def _resolve_charge(self, charge):
        target = self._tot_charge
        mol = stored_molecule(self.atoms)
        if mol is not None and Chem.GetFormalCharge(mol) != target:
            raise ValueError("Stored charge conflicts with the chemical graph.")
        if charge is not None and charge != target:
            raise ValueError("charge conflicts with the stored molecular charge; set tot_charge when constructing the species.")
        return target

    def estimate_charges(self, method="obabel", charge=None, assign=False, **respargs):
        """Estimate partial charges using the stored molecular charge.

        Parameters
        ----------
        method : {"obabel", "ligpargen", "resp"}, default "obabel"
            Charge estimation backend.
        charge : int, optional
            Defaults to the stored total charge. Conflicting values raise.
        assign : bool, default False
            Assign the result, including optimized RESP coordinates if used.
        **respargs
            Additional RESP calculation options.

        Returns
        -------
        numpy.ndarray
            Estimated partial charges in elementary-charge units.
        """
        charge = self._resolve_charge(charge)
        if method == "obabel":
            charges = run_OBChargeModel(self.atoms, charge=charge)
        elif method == "ligpargen":
            system, _, _, _, _, _ = run_ligpargen(self.atoms, charge=charge)
            charges = system.get_initial_charges()
        elif method == "resp":
            charges, atoms = calculate_RESP_charges(self, charge=charge, **respargs)
        else:
            raise ValueError("method must be 'obabel', 'ligpargen', or 'resp'.")
        if assign:
            self.atoms.set_initial_charges(charges)
            if method == "resp":
                self.atoms.set_positions(atoms.get_positions())
        return charges

    def estimate_OPLSAA_parameters(self, charge=None):
        """Return LigParGen parameters using the stored molecular charge.

        Parameters
        ----------
        charge : int, optional
            Defaults to the stored total charge. Conflicting values raise.

        Returns
        -------
        tuple
            Parameterized atoms, atom types, bonds, angles, dihedrals and
            impropers. The species is not modified.
        """
        return run_ligpargen(self.atoms, charge=self._resolve_charge(charge))

    def relax_structure(self, optimizer='FIRE', fmax=0.05,
                       steps=200, update_positions=True, trajectory=None,
                       logfile=None, charge=None, spin=None, calc=None, **kwargs):
        """
        Relax the Specie geometry with an ASE optimizer and any ASE calculator.

        The relaxation runs on a copy of the atoms, so the Specie changes only
        when *update_positions* is true.

        Parameters
        ----------
        optimizer : str, default 'FIRE'
            ASE optimizer: 'BFGS', 'LBFGS' or 'FIRE'.
        fmax : float, default 0.05
            Force convergence threshold in eV/Å.
        steps : int, default 200
            Maximum number of optimization steps.
        update_positions : bool, default True
            Copy the relaxed positions and cell back to the Specie.
        trajectory : str, optional
            Path to save the optimization trajectory.
        logfile : str, optional
            Path to save the optimization log.
        charge : int, optional
            Total charge written to ``atoms.info["charge"]`` for calculators
            that read it, such as FAIRChem UMA. Defaults to the stored total
            charge; a conflicting value raises ``ValueError``.
        spin : int, optional
            Spin multiplicity (2S+1) written to ``atoms.info["spin"]`` for
            calculators that read it, such as FAIRChem UMA. Not set by default.
        calc : ase.calculators.calculator.Calculator, optional
            Calculator for the energies and forces. Defaults to the calculator
            attached to the Specie.
        **kwargs
            Additional arguments passed to the ASE optimizer.

        Returns
        -------
        ase.Atoms
            The relaxed structure, with the calculator attached.

        Raises
        ------
        ValueError
            If no calculator is given or attached, or *charge* conflicts with
            the stored total charge.

        Warns
        -----
        UserWarning
            If the optimizer does not reach *fmax* within *steps*.
        """
        atoms = self._calculation_copy("relax_structure", calc, charge, spin)
        relaxed_atoms = relax_structure(
            atoms, optimizer=optimizer, fmax=fmax, steps=steps,
            trajectory=trajectory, logfile=logfile, **kwargs)

        if update_positions:
            self.update_positions(atoms=relaxed_atoms, prune_z=False)

        return relaxed_atoms

    def run_aimd(self, timestep=0.5, temperature_K=300, friction=0.01,
              steps=1000, update_positions=True, trajectory=None,
              logfile=None, charge=None, spin=None, calc=None, seed=None, **kwargs):
        """
        Run Langevin molecular dynamics on the Specie with any ASE calculator.

        The run starts from a copy of the atoms, so the Specie changes only
        when *update_positions* is true.

        Parameters
        ----------
        timestep : float, default 0.5
            Time step in fs.
        temperature_K : float, default 300
            Langevin target temperature in Kelvin.
        friction : float, default 0.01
            Langevin friction coefficient in 1/fs.
        steps : int, default 1000
            Number of time steps.
        update_positions : bool, default True
            Copy the final positions and cell back to the Specie.
        trajectory : str, optional
            Path to save the MD trajectory.
        logfile : str, optional
            Path to save the MD log.
        charge : int, optional
            Total charge written to ``atoms.info["charge"]``; see
            :meth:`relax_structure`.
        spin : int, optional
            Spin multiplicity (2S+1) written to ``atoms.info["spin"]``; see
            :meth:`relax_structure`.
        calc : ase.calculators.calculator.Calculator, optional
            Calculator for the energies and forces. Defaults to the calculator
            attached to the Specie.
        seed : int, optional
            Seed for the initial velocities and the Langevin noise.
        **kwargs
            Additional arguments passed to the Langevin integrator.

        Returns
        -------
        ase.Atoms
            The structure at the end of the run, with the calculator attached.

        Raises
        ------
        ValueError
            If no calculator is given or attached, or *charge* conflicts with
            the stored total charge.
        """
        atoms = self._calculation_copy("run_aimd", calc, charge, spin)
        final_atoms = run_aimd(atoms, timestep=timestep, temperature_K=temperature_K,
                               friction=friction, steps=steps, trajectory=trajectory,
                               logfile=logfile, seed=seed, **kwargs)

        if update_positions:
            self.update_positions(atoms=final_atoms, prune_z=False)

        return final_atoms

    def _calculation_copy(self, method, calc, charge, spin):
        """Copy of the atoms with a calculator and charge/spin info for ASE runs."""
        calc = calc if calc is not None else self.atoms.calc
        if calc is None:
            raise ValueError(
                f"{method} needs an ASE calculator: pass calc=..., or attach one "
                "with Specie(calc=...) or assign_calculator()."
            )
        atoms = self.atoms.copy()
        atoms.calc = calc
        atoms.info["charge"] = self._resolve_charge(charge)
        if spin is not None:
            atoms.info["spin"] = spin
        return atoms

    def _find_rings(self, max_ring_size=8):
        return find_rings(self.graph, max_ring_size=max_ring_size)

    def _get_rings_containing_atoms(self, atom_indices, max_ring_size=8):
        return get_rings_containing_atoms(self.graph, atom_indices, max_ring_size=max_ring_size)
