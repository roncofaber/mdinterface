#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
LAMMPS data-file writer for MDAnalysis Universe objects.

Writes atom positions, bonds, angles, dihedrals, and impropers in the
LAMMPS ``full`` (or ``atomic``) atom style, optionally appending a
force-field coefficient block for direct use with LAMMPS ``include``.
"""

import io
import logging
from typing import Optional, TextIO
import numpy as np

logger = logging.getLogger(__name__)

from MDAnalysis.lib import util, mdamath
from mdinterface.io.typemap import TypeMap
from mdinterface.utils import provenance
from mdinterface.utils.logger import warn_user
from MDAnalysis.core.groups import requires
from MDAnalysis.exceptions import NoDataError
from MDAnalysis.coordinates import base
import MDAnalysis as mda


btype_sections = {'bond':'Bonds', 'angle':'Angles',
                  'dihedral':'Dihedrals', 'improper':'Impropers'}


class DATAWriter(base.WriterBase):
    """Write out the current time step as a LAMMPS DATA file.

    This writer supports the sections Atoms, Masses, Velocities, Bonds,
    Angles, Dihedrals, and Impropers. This writer will write the header
    and these sections (if applicable). Atoms section is written in the
    "full" sub-style if charges are available or "molecular" sub-style
    if they are not. Molecule IDs count residues from 1, except in kept species.

    Note
    ----
    This writer assumes "conventional" or "real" LAMMPS units where length
    is measured in Angstroms and velocity is measured in Angstroms per
    femtosecond. To write in different units, specify `lengthunit`

    If atom types are not already positive integers, the user must set them
    to be positive integers, because the writer will not automatically
    assign new types.

    To preserve numerical atom types when writing a selection, the Masses
    section will have entries for each atom type up to the maximum atom type.
    If the universe does not contain atoms of some type in
    {1, ... max(atom_types)}, then the mass for that type will be set to 1.

    In order to write bonds, each selected bond type must be explicitly set to
    an integer >= 1.

    """
    format = 'DATA'

    def __init__(self, filename, convert_units=True, type_map=None, **kwargs):
        """Set up a DATAWriter

        Parameters
        ----------
        filename : str
            output filename
        convert_units : bool, optional
            units are converted to the MDAnalysis base format; [``True``]
        type_map : TypeMap, optional
            Output type IDs; defaults to :meth:`TypeMap.from_universe`.
        """
        self.filename = util.filename(filename, ext='data', keep=True)
        self.type_map = type_map

        self.convert_units = convert_units

        self.units = {'time': 'fs', 'length': 'Angstrom'}
        self.units['length'] = kwargs.pop('lengthunit', self.units['length'])
        self.units['time'] = kwargs.pop('timeunit', self.units['time'])
        self.units['velocity'] = kwargs.pop('velocityunit',
                                 self.units['length']+'/'+self.units['time'])

    def _write_atoms(self, atoms, data, atom_style):
        try:
            charges = atoms.charges
            has_charges = True
        except (NoDataError, AttributeError):
            has_charges = False

        self.f.write('\n')
        self.f.write(f'Atoms # {"molecular" if atom_style == "full" and not has_charges else atom_style}\n')
        self.f.write('\n')

        indices = atoms.indices + 1
        i_l = len(str(indices.max()))
        
        types = np.array([self._types.ids["atoms"][t] for t in atoms.types])
        t_l = len(str(len(self._types.types["atoms"])))

        moltags = _molecule_tags(atoms)
        m_l = len(str(moltags.max()))+1
    
        coordinates, images = _wrap(atoms.positions, atoms.dimensions)
        flags = [""] * len(atoms) if images is None else [" {} {} {}".format(*image) for image in images]
        if self.convert_units:
            coordinates = self.convert_pos_to_native(coordinates, inplace=False)

        b_l = len(str(int(coordinates.max()))) + 1
        b_t = b_l + 6

        if atom_style == "atomic":
            for index, atype, coords, flag in zip(indices, types, coordinates, flags):
                x, y, z = coords
                self.f.write(f"{index:{i_l}d}  {atype:{t_l}d}"
                             f"  {x:> {b_t}.5f} {y:> {b_t}.5f} {z:> {b_t}.5f}{flag}\n")
        elif atom_style == "full":
            
            if not has_charges:
                for index, moltag, atype, coords, flag in zip(indices, moltags, types,
                        coordinates, flags):
                    x, y, z = coords
                    self.f.write(f"{index:{i_l}d} {moltag:{m_l}d} {atype:{t_l}d}"
                                 f" {x:> {b_t}.5f} {y:> {b_t}.5f} {z:> {b_t}.5f}{flag}\n")
            elif has_charges:
                for index, moltag, atype, charge, coords, flag in zip(indices, moltags,
                                                                types, charges, coordinates, flags):
                    x, y, z = coords
                    self.f.write(f"{index:{i_l}d} {moltag:{m_l}d} {atype:{t_l}d}"
                                 f"  {charge: .7f}"
                                 f" {x:> {b_t}.5f} {y:> {b_t}.5f} {z:> {b_t}.5f}{flag}\n")

    def _write_velocities(self, atoms):
        self.f.write('\n')
        self.f.write('Velocities\n')
        self.f.write('\n')
        indices = atoms.indices + 1
        velocities = self.convert_velocities_to_native(atoms.velocities,
                                                       inplace=False)
        for index, vel in zip(indices, velocities):
            self.f.write('{i:d} {x:f} {y:f} {z:f}\n'.format(i=index, x=vel[0],
                y=vel[1], z=vel[2]))

    def _write_masses(self, atoms):
        # self.f.write('\n')
        self.f.write('Masses\n')
        self.f.write('\n')
        
        keys = {}
        for key, out_id in self._types.ids["atoms"].items():
            keys.setdefault(out_id, []).append(key)
        types = np.array([self._types.ids["atoms"][t] for t in atoms.types])
        for out_id, output in sorted(self._types.types["atoms"].items()):
            masses = set(atoms.masses[types == out_id])
            if len(masses) > 1:
                raise ValueError('LAMMPS DATAWriter: to write data file, '+
                        'atoms with same type must have same mass')
            mass = masses.pop() if masses else getattr(output.type, "mass", None) or 1.0
            label = min(keys[out_id]) if out_id in keys else output.type.extended_label
            self.f.write('{:>3d} {:> 8.3f}   # {}\n'.format(out_id, mass, label))

    def _write_bonds(self, bonds):
        self.f.write('\n')
        self.f.write('{}\n'.format(btype_sections[bonds.btype]))
        self.f.write('\n')
        remap = self._types.ids[btype_sections[bonds.btype].lower()]
        for bond, i in zip(bonds, range(1, len(bonds)+1)):
            try:
                btype_id = remap[int(bond.type)]
                self.f.write('{:d} {:d} '.format(i, btype_id)+\
                        ' '.join((bond.atoms.indices + 1).astype(str))+'\n')
            except TypeError:
                errmsg = (f"LAMMPS DATAWriter: Trying to write bond, but bond "
                          f"type {bond.type} is not numerical.")
                raise TypeError(errmsg) from None

    def _write_dimensions(self, dimensions):
        """Convert dimensions to triclinic vectors, convert lengths to native
        units and then write the dimensions section
        """
        triv = mdamath.triclinic_vectors(dimensions)
        if self.convert_units:
            triv = self.convert_pos_to_native(triv, inplace=False)
        self.f.write('\n')
        self.f.write('{:f} {:f} xlo xhi\n'.format(0., triv[0][0]))
        self.f.write('{:f} {:f} ylo yhi\n'.format(0., triv[1][1]))
        self.f.write('{:f} {:f} zlo zhi\n'.format(0., triv[2][2]))
        if any([triv[1][0], triv[2][0], triv[2][1]]):
            self.f.write('{xy:f} {xz:f} {yz:f} xy xz yz\n'.format(
                xy=triv[1][0], xz=triv[2][0], yz=triv[2][1]))
        self.f.write('\n')

    @requires('types', 'masses')
    def write(self, selection, frame=None, atom_style='full'):
        """Write selection at current trajectory frame to file.

        The sections for Atoms, Masses, Velocities, Bonds, Angles,
        Dihedrals, and Impropers (if these are defined) are
        written. The Atoms section is written in the "full" sub-style
        if charges are available or "molecular" sub-style if they are
        not.

        No other sections are written to the DATA file.
        As of this writing, other sections are not parsed into the topology
        by the :class:`DATAReader`.

        Note
        ----
        If the selection includes a partial fragment, then only the bonds,
        angles, etc. whose atoms are contained within the selection will be
        included.

        Parameters
        ----------
        selection : AtomGroup or Universe
            MDAnalysis AtomGroup (selection or Universe.atoms) or also Universe
        frame : int (optional)
            optionally move to frame number `frame`

        """
        if atom_style not in ("full", "atomic"):
            raise ValueError(f"atom_style must be 'full' or 'atomic', got {atom_style!r}.")
        u = selection.universe
        if frame is not None:
            u.trajectory[frame]
        else:
            frame = u.trajectory.ts.frame

        # make sure to use atoms (Issue 46)
        atoms = selection.atoms
        self._types = self.type_map if self.type_map is not None else TypeMap.from_universe(atoms)

        # check that types can be converted to ints if they aren't ints already
        # try:
        #     atoms.types.astype(np.int32)
        # except ValueError:
        #     errmsg = ("LAMMPS.DATAWriter: atom types must be convertible to "
        #               "integers")
        #     raise ValueError(errmsg) from None

        has_velocities = hasattr(atoms, "velocities")

        features = {}
        with util.openany(self.filename, 'wt') as self.f:
            self.f.write(f'LAMMPS data file via MDAnalysis and mdinterface {provenance.stamp()}\n')
            self.f.write('\n')
            self.f.write('{:>12d}  atoms\n'.format(len(atoms)))

            attrs = [('bond', 'bonds'), ('angle', 'angles'),
                ('dihedral', 'dihedrals'), ('improper', 'impropers')]

            counted = []
            for btype, attr_name in attrs if atom_style == "full" else []:
                try:
                    features[btype] = atoms.__getattribute__(attr_name).atomgroup_intersection(
                                        atoms, strict=True)
                    self.f.write('{:>12d}  {}\n'.format(len(features[btype]),
                                                        attr_name))
                    counted.append(btype)
                except AttributeError:
                    if self._types.types[attr_name]:
                        self.f.write('{:>12d}  {}\n'.format(0, attr_name))
                        counted.append(btype)

            self.f.write('\n')
            
            self.f.write('{:>12d}  atom types\n'.format(len(self._types.types["atoms"])))

            for btype in counted:
                self.f.write('{:>12d}  {} types\n'.format(
                    len(self._types.types[btype + "s"]), btype))

            self._write_dimensions(atoms.dimensions)

            self._write_masses(atoms)
            self._write_atoms(atoms, u.trajectory.ts.data, atom_style)
            for attr in features.values():
                if attr is None or len(attr) == 0:
                    continue
                self._write_bonds(attr)

            if has_velocities:
                self._write_velocities(atoms)


def _molecule_tags(atoms):
    """Molecule IDs: one per residue, except kept species, which keep their file IDs.

    Tiled copies of a kept species, a kept species whose IDs are already taken, and every other residue are
    numbered after the highest kept ID.
    """
    resindices = atoms.resindices
    source = getattr(atoms, "source_molids", None)
    if source is None or not np.any(source >= 0):
        # LAMMPS leaves molecule ID 0 out of per-molecule analysis
        return resindices + 1
    keys, first, inverse = np.unique(np.column_stack([resindices, source]), axis=0,
                                     return_index=True, return_inverse=True)
    inverse = inverse.ravel()
    residues = {}
    for molecule in np.argsort(first):
        residues.setdefault(keys[molecule][0], []).append(molecule)
    tags, claimed, pending, collided = np.empty(len(keys), dtype=int), set(), [], False
    for molecules in residues.values():
        kept = [molecule for molecule in molecules if keys[molecule][1] >= 0]
        ids = {int(keys[molecule][1]) for molecule in kept}
        if kept and claimed.isdisjoint(ids):
            claimed |= ids
            tags[kept] = keys[kept, 1]
            pending.extend(molecule for molecule in molecules if keys[molecule][1] < 0)
        else:
            collided = collided or bool(kept)
            pending.extend(molecules)
    if collided:
        warn_user("Kept molecule IDs collide with an earlier species; its molecules are numbered after the highest kept ID.")
    tags[pending] = max(claimed) + 1 + np.arange(len(pending))
    return tags[inverse]


def _wrap(positions, dimensions):
    """
    Positions wrapped into the box and their image flags, as LAMMPS ``write_data`` writes them.

    Image flags are None, and positions unchanged, when every atom already lies
    inside the box or the system has no box.
    """
    if dimensions is None or not np.all(dimensions[:3] > 0):
        return positions.copy(), None
    vectors = mdamath.triclinic_vectors(dimensions)
    images = np.floor(positions @ np.linalg.inv(vectors)).astype(int)
    if not images.any():
        return positions.copy(), None
    return positions - images @ vectors, images


def write_lammps_coefficients(
    system: mda.Universe,
    type_map: TypeMap,
    fout: Optional[TextIO] = None,
    fname: str = "coefficients.lammps"
) -> None:
    """
    Write LAMMPS pair, bond, angle, dihedral and improper coefficients.

    Parameters
    ----------
    system : MDAnalysis.Universe
        The system whose types are written.
    type_map : TypeMap
        Output type IDs and the type objects holding their parameters, from
        :func:`~mdinterface.io.typemap.build_type_map`.
    fout : file object, optional
        Open file to write to. If None, creates a new file named `fname`.
    fname : str, optional
        Filename to create if `fout` is None. Default: "coefficients.lammps".
    """
    remember_to_close = False
    if fout is None:
        fout = open(fname, "w")
        fout.write(f"# LAMMPS coefficients from mdinterface {provenance.stamp()}\n\n")
        remember_to_close = True

    def entries(kind):
        return [(out_id, output.type) for out_id, output in sorted(type_map.types[kind].items())]

    pair_rows = []
    for idx, atom in entries("atoms"):
        eps = atom.eps if atom.eps is not None else 0
        sig = atom.sig if atom.sig is not None else 0
        pair_rows.append("{:>5}    {:>12.8f}    {:>12.8f}  # {}\n".format(
            idx, eps, sig, atom.extended_label))
    _write_section(fout, "Pair Coeffs # lj/cut", pair_rows)

    bond_rows = []
    for idx, bond in entries("bonds"):
        kr = bond.kr if bond.kr is not None else 0
        r0 = bond.r0 if bond.r0 is not None else 0
        btype = "{}-{}".format(*bond.symbols)
        bond_rows.append("{:>5}    {:>10.6f}    {:>10.6f}  #  {:<5} | {}\n".format(
            idx, kr, r0, btype, bond.resname))
    _write_section(fout, "Bond Coeffs # harmonic", bond_rows)

    angle_rows = []
    for idx, angle in entries("angles"):
        kr = angle.kr if angle.kr is not None else 0
        theta0 = angle.theta0 if angle.theta0 is not None else 0
        atype = "{}-{}-{}".format(*angle.symbols)
        angle_rows.append("{:>5}    {:>10.6f}    {:>10.6f}  #  {:<8} | {}\n".format(
            idx, kr, theta0, atype, angle.resname))
    _write_section(fout, "Angle Coeffs # harmonic", angle_rows)

    dihedral_rows = []
    terms = set()
    for idx, dihedral in entries("dihedrals"):
        buffer = io.StringIO()
        dihedral.write(buffer, idx=idx)
        dihedral_rows.append(buffer.getvalue())
        terms.add(5 if dihedral.values[-1] is not None else 4)
    dihedral_style = {frozenset({4}): " # opls", frozenset({5}): " # multi/harmonic"}.get(frozenset(terms), "")
    if len(terms) > 1:
        warn_user("Dihedral types mix four-term OPLS and five-term multi/harmonic coefficients; "
                  "the Dihedral Coeffs section has no style comment and LAMMPS needs dihedral_style hybrid.")
    _write_section(fout, "Dihedral Coeffs" + dihedral_style, dihedral_rows)

    improper_rows = []
    for idx, improper in entries("impropers"):
        atype = "{}-{}-{}-{}".format(*improper.symbols)
        value = "{:>7.4f}    {:>2d}    {:>2d}".format(*improper.values)
        improper_rows.append("{:>5}    {}  #  {:<2} | {}\n".format(idx, value, atype, improper.resname))
    _write_section(fout, "Improper Coeffs # cvff", improper_rows)

    if remember_to_close:
        fout.close()


def _write_section(fout, header, rows):
    if rows:
        fout.write(f"{header}\n\n")
        fout.writelines(rows)
        fout.write("\n")
