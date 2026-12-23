#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Readers for LAMMPS data and dump files.

Wraps ASE's LAMMPS I/O with mdinterface topology reconstruction so that
:class:`~mdinterface.core.specie.Specie` objects can be initialised directly
from LAMMPS data files, and trajectory frames can be loaded for use with the
``hijack`` mode of :meth:`~mdinterface.build.builder.SimCell.build`.
"""

import collections
import logging
from io import StringIO

import numpy as np

logger = logging.getLogger(__name__)

import ase
from ase.data import chemical_symbols
import ase.visualize
import ase.io.lammpsdata
import ase.io.lammpsrun
from mdinterface.core.topology import Atom, Bond, Angle, Dihedral, Improper
from mdinterface.utils.auxiliary import mass2symbol
from mdinterface.utils.logger import warn_user

#%%

_SECTIONS = {
    "masses": "masses",
    "pair coeffs": "pair_coeff",
    "pairij coeffs": "pairij_coeff",
    "bond coeffs": "bond_coeff",
    "angle coeffs": "angle_coeff",
    "dihedral coeffs": "dihedral_coeff",
    "improper coeffs": "improper_coeff",
    "atoms": "atoms",
    "bonds": "bonds",
    "angles": "angles",
    "dihedrals": "dihedrals",
    "impropers": "impropers",
}

# Velocities and type-label names do not affect the parsed topology.
_IGNORED_SECTIONS = {"velocities", "atom type labels", "bond type labels", "angle type labels",
                     "dihedral type labels", "improper type labels"}

_STYLES = {
    "atoms": ("full", "atomic"),
    "pair_coeff": ("lj/cut", "lj/charmm"),
    "pairij_coeff": ("lj/cut", "lj/charmm"),
    "bond_coeff": ("harmonic",),
    "angle_coeff": ("harmonic",),
    "dihedral_coeff": ("opls", "multi/harmonic"),
    "improper_coeff": ("cvff",),
}

# Accepted value counts per coefficient row; other counts indicate a different style.
_VALUE_COUNTS = {
    "masses": (1,),
    "pair_coeff": (2,),
    "pairij_coeff": (2, 3),
    "bond_coeff": (2,),
    "angle_coeff": (2,),
    "dihedral_coeff": (4, 5),
    "improper_coeff": (3,),
}

_STYLE_VALUE_COUNTS = {("dihedral_coeff", "opls"): (4,), ("dihedral_coeff", "multi/harmonic"): (5,)}

_COEFFS_FOR = {"bonds": "bond_coeff", "angles": "angle_coeff",
               "dihedrals": "dihedral_coeff", "impropers": "improper_coeff"}


def _section_name(key):
    return key.replace("pairij", "PairIJ").replace("_coeff", " coeffs").replace("_", " ")


_HEADER_TYPES = {"atom types": "atoms", "bond types": "bonds", "angle types": "angles",
                 "dihedral types": "dihedrals", "improper types": "impropers"}


def _read_sections(filename):
    """
    Return ``(sections, type_counts)`` for a LAMMPS data file: ``{section key: (style
    comment or None, rows)}`` and the header's ``{kind: number of declared types}``.
    """
    sections = {}
    type_counts = {}
    seen = set()
    rows = None
    with open(filename, "r") as file:
        next(file, None)
        for line in file:
            body, _, comment = line.partition("#")
            body = body.strip()
            if not body:
                continue
            if body[0].isalpha():
                name = body.lower()
                if name in seen:
                    raise ValueError(f"Duplicate LAMMPS data section {body!r} in {filename}.")
                seen.add(name)
                if name in _IGNORED_SECTIONS:
                    rows = None
                    continue
                key = _SECTIONS.get(name)
                if key is None:
                    raise ValueError(f"Unsupported LAMMPS data section {body!r} in {filename}.")
                sections[key] = (comment.strip() or None, [])
                rows = sections[key][1]
            elif rows is not None:
                rows.append(body.split())
            else:
                count, *words = body.split()
                name = " ".join(words)
                if name in _HEADER_TYPES and count.isdigit():
                    type_counts[_HEADER_TYPES[name]] = int(count)
    return sections, type_counts


def _check_style(key, style):
    if style is None:
        return
    name = style.split()[0]
    allowed = _STYLES[key]
    supported = name.startswith(allowed) if key in ("pair_coeff", "pairij_coeff") else name in allowed
    if not supported:
        raise ValueError(
            f"Unsupported LAMMPS {_section_name(key)} style {style!r}; "
            f"mdinterface reads {' / '.join(allowed)} only."
        )


def _check_atom_rows(sections):
    rows = sections.get("atoms", (None, []))[1]
    lengths = {len(row) for row in rows}
    if lengths <= {7, 10} or lengths <= {5, 8}:
        if lengths <= {5, 8} and rows and any(key in sections for key in _COEFFS_FOR):
            raise ValueError("LAMMPS atomic-style data files cannot contain bonded topology.")
        return
    row = next(row for row in rows if len(row) not in (7, 10))
    raise ValueError(
        f"LAMMPS Atoms row has {len(row)} fields; mdinterface reads the full "
        f"(id molecule type charge x y z [ix iy iz]) or atomic (id type x y z [ix iy iz]) "
        f"atom style: {' '.join(row)}"
    )


def _is_integer_token(token):
    return token.lstrip("-").isdigit()


def _check_fourier_dihedrals(sections):
    """Reject uncommented single-term Fourier torsions, which have as many values as OPLS rows."""
    if "dihedral_coeff" not in sections:
        return
    style, rows = sections["dihedral_coeff"]
    if style is not None or not rows:
        return
    if all(len(row) == 5 and row[1] == "1" and _is_integer_token(row[3]) and int(row[3]) >= 1
           and row[4] in ("0", "180") for row in rows):
        raise ValueError(
            "LAMMPS Dihedral Coeffs have the single-term Fourier layout (m K n d), as written by "
            "OpenFF Interchange; mdinterface reads OPLS dihedrals only. Add a style comment if "
            "these are OPLS coefficients."
        )


def _coefficient_table(sections, key, parse, ids=1):
    if key not in sections:
        return None
    table = {}
    style = (sections[key][0] or "").split()
    counts = _STYLE_VALUE_COUNTS.get((key, style[0] if style else None), _VALUE_COUNTS[key])
    if key in ("pair_coeff", "pairij_coeff") and style and style[0].startswith("lj/charmm"):
        counts = (2, 4)
    for row in sections[key][1]:
        values = row[ids:]
        if len(values) not in counts:
            raise ValueError(
                f"LAMMPS {_section_name(key)} row has {len(values)} values, expected "
                f"{' or '.join(map(str, counts))}; the file may use an unsupported style: {' '.join(row)}"
            )
        try:
            table[tuple(int(i) for i in row[:ids]) if ids > 1 else int(row[0])] = parse(values)
        except ValueError as exc:
            raise ValueError(f"Malformed LAMMPS {_section_name(key)} row: {' '.join(row)}") from exc
    return table


def _parse_improper(values):
    K, d, n = float(values[0]), int(values[1]), int(values[2])
    if d not in (-1, 1) or not 0 <= n <= 6:
        raise ValueError(f"CVFF improper requires d = +/-1 and n = 0..6, got d={d}, n={n}")
    return [K, d, n]


def _pair_table(sections):
    if "pair_coeff" in sections and "pairij_coeff" in sections:
        raise ValueError("LAMMPS data file contains both Pair Coeffs and PairIJ Coeffs.")
    key = "pairij_coeff" if "pairij_coeff" in sections else "pair_coeff"
    style = sections.get(key, (None, None))[0]
    charmm = style is not None and style.split()[0].startswith("lj/charmm")
    parse = (lambda v: (float(v[0]), float(v[1]), *map(float, v[2:4]))) if charmm else \
        (lambda v: (float(v[0]), float(v[1])))
    if charmm:
        warn_user(
            f"LAMMPS {_section_name(key)} style {style!r}: per-type LJ parameters are read, but lj/charmm mixes "
            "arithmetically unless pair_modify sets geometric mixing, and the GROMACS export assumes geometric mixing.")
    pairs = _coefficient_table(sections, key, parse, ids=2 if key == "pairij_coeff" else 1)
    if charmm and pairs is not None:
        if any(len(v) == 4 and not np.allclose(v[2:], v[:2], rtol=1e-6, atol=1e-8) for v in pairs.values()):
            raise ValueError("LAMMPS lj/charmm pair coefficients have 1-4 parameters (eps14, sigma14) that "
                             "differ from eps and sigma; mdinterface stores one LJ pair per type.")
        pairs = {k: v[:2] for k, v in pairs.items()}
    if key == "pair_coeff":
        return pairs
    table = {i: value for (i, j), value in pairs.items() if i == j}
    cross = {(i, j): value for (i, j), value in pairs.items() if i != j}
    for i, j in cross:
        if i not in table or j not in table:
            raise ValueError(f"LAMMPS PairIJ Coeffs lack diagonal entries for types {i} and {j}.")

    def follows(sigma_rule):
        for (i, j), (eps, sig) in cross.items():
            (eps_i, sig_i), (eps_j, sig_j) = table[i], table[j]
            if not np.isclose(eps, np.sqrt(eps_i * eps_j), rtol=1e-4, atol=1e-6):
                return False
            # sigma has no effect when the cross-term epsilon is zero
            if eps != 0 and not np.isclose(sig, sigma_rule(sig_i, sig_j), rtol=1e-4, atol=1e-6):
                return False
        return True

    if follows(lambda a, b: np.sqrt(a * b)):
        return table
    if follows(lambda a, b: (a + b) / 2):
        warn_user(
            "LAMMPS PairIJ Coeffs follow arithmetic mixing; mdinterface keeps per-type LJ parameters "
            "and its GROMACS export assumes geometric mixing."
        )
        return table
    raise ValueError(
        "LAMMPS PairIJ Coeffs contain cross terms that follow neither geometric nor arithmetic "
        "mixing; mdinterface stores per-type LJ parameters only."
    )


def _lookup(table, type_id, key):
    if table is None:
        return None
    if type_id not in table:
        raise ValueError(f"LAMMPS {_section_name(key)} section has no entry for type {type_id}.")
    return table[type_id]


_BONDED = {"bonds": (Bond, "bond_coeff", 2), "angles": (Angle, "angle_coeff", 3),
           "dihedrals": (Dihedral, "dihedral_coeff", 4), "impropers": (Improper, "improper_coeff", 4)}


def _bonded(kind, coeffs, type_id, atom_labels):
    cls, key, _ = _BONDED[kind]
    values = _lookup(coeffs[key], type_id, key)
    if kind == "impropers":
        K, d, n = values or (None, 1, 0)
        return Improper(*atom_labels, K=K, d=d, n=n, source_id=type_id)
    return cls(*atom_labels, *(values or ()), source_id=type_id)


def _declared_types(type_counts, masses, pair_coeff, coeffs, atoms, interactions):
    """One type object per declared type ID and kind, including IDs that no row uses."""
    declared = {"atoms": {}}
    for atom in atoms:
        declared["atoms"].setdefault(atom.source_id, atom)
    for type_id in range(1, type_counts.get("atoms", 0) + 1):
        if type_id not in declared["atoms"] and type_id in masses:
            symbol = mass2symbol(masses[type_id], chemical_symbols[1:])
            eps, sig = _lookup(pair_coeff, type_id, "pair_coeff") or (None, None)
            declared["atoms"][type_id] = Atom(symbol, f"{symbol}_type{type_id}", eps, sig,
                                              mass=masses[type_id], source_id=type_id)
    for kind, items in interactions.items():
        declared[kind] = {}
        for item in items:
            declared[kind].setdefault(item.source_id, item)
        for type_id in range(1, type_counts.get(kind, 0) + 1):
            if type_id not in declared[kind]:
                declared[kind][type_id] = _bonded(kind, coeffs, type_id, ["X"] * _BONDED[kind][2])
    return {kind: dict(sorted(table.items())) for kind, table in declared.items()}


def _box_origin(filename):
    """The ``xlo ylo zlo`` corner of a LAMMPS data file's box."""
    origin = {}
    with open(filename) as fh:
        next(fh, None)
        for line in fh:
            words = line.split("#")[0].split()
            if len(words) == 4 and words[2:] in (["xlo", "xhi"], ["ylo", "yhi"], ["zlo", "zhi"]):
                origin[words[2][0]] = float(words[0])
            if len(origin) == 3 or words[:1] in (["Masses"], ["Atoms"]):
                break
    return np.array([origin.get(axis, 0.0) for axis in "xyz"])


def read_lammps_data_file(filename, pbc=False, ato_start_idx=0, is_snippet=False):
    """
    Read a LAMMPS data file into ASE atoms and mdinterface topology objects.

    Supports ``full`` and ``atomic`` atom styles with ``lj/cut`` or ``lj/charmm`` pair
    coefficients (the latter when 1-4 parameters equal eps and sigma),
    harmonic bonds and angles, OPLS or five-term multi/harmonic dihedrals and
    CVFF impropers. Section
    style comments and the number of values per row are validated, velocities
    and type-label sections are ignored, and atoms may appear in any ID order.
    ``PairIJ Coeffs`` are accepted when cross terms follow geometric or arithmetic mixing.
    Every atom and interaction records its file type as ``source_id``, and
    ``system.info["mdinterface_types"]`` holds one type object per declared type
    and kind, including types that no row uses.
    Missing coefficient sections leave the corresponding parameters unset and
    emit a warning.

    Parameters
    ----------
    filename : str or path-like
        LAMMPS data file.
    pbc : bool, default False
        Keep the periodic cell, with positions measured from the box's lower
        corner; otherwise the cell and periodicity are removed.
    ato_start_idx : int, default 0
        Offset added to atom indices in generated atom-type labels.
    is_snippet : bool, default False
        Mark generated atom-type labels as belonging to a parameterization snippet.

    Returns
    -------
    tuple
        ``(system, atoms, bonds, angles, dihedrals, impropers)`` where
        *system* is an ``ase.Atoms`` sorted by atom ID.

    Raises
    ------
    ValueError
        If the file contains unsupported sections or styles, or coefficients
        are missing for individual types.
    """
    logger.debug("Reading LAMMPS data file: %s", filename)
    sections, type_counts = _read_sections(filename)
    for key in _STYLES:
        if key in sections:
            _check_style(key, sections[key][0])
    _check_atom_rows(sections)
    _check_fourier_dihedrals(sections)

    try:
        system = ase.io.lammpsdata.read_lammps_data(filename)
    except Exception as exc:
        raise ValueError(f"ASE could not read LAMMPS data file {filename}: {exc}") from exc
    if "mol-id" not in system.arrays and {len(row) for row in sections.get("atoms", (None, []))[1]} <= {7, 10}:
        system.set_array("mol-id", np.zeros(len(system), dtype=int))
    if pbc:
        system.translate(-_box_origin(filename))
    else:
        system.set_pbc(False)
        system.set_cell(None)

    unique_symbols = set(system.get_chemical_symbols())
    masses = _coefficient_table(sections, "masses", lambda v: float(v[0])) or {}
    pair_coeff = _pair_table(sections)
    coeffs = {
        "bond_coeff": _coefficient_table(sections, "bond_coeff", lambda v: (float(v[0]), float(v[1]))),
        "angle_coeff": _coefficient_table(sections, "angle_coeff", lambda v: (float(v[0]), float(v[1]))),
        "dihedral_coeff": _coefficient_table(sections, "dihedral_coeff", lambda v: [float(x) for x in v]),
        "improper_coeff": _coefficient_table(sections, "improper_coeff", _parse_improper),
    }
    missing = [] if pair_coeff is not None else ["pair_coeff"]
    missing += [key for section, key in _COEFFS_FOR.items() if section in sections and coeffs[key] is None]
    if missing:
        warn_user(f"LAMMPS data file {filename} has no {', '.join(_section_name(key) for key in missing)}; "
                  "these parameters are left unset.")

    atoms = []
    for atom_id, atom_type in zip(system.arrays["id"], system.arrays["type"]):
        atom_type = int(atom_type)
        if atom_type not in masses:
            raise ValueError(f"LAMMPS Masses section has no entry for atom type {atom_type}.")
        try:
            symbol = mass2symbol(masses[atom_type], unique_symbols)
        except ValueError as exc:
            raise ValueError(
                f"LAMMPS atom type {atom_type} has mass {masses[atom_type]}, which matches no element "
                "within 0.1 g/mol; coarse-grained, Drude or virtual sites are not supported."
            ) from exc
        index = str(ato_start_idx + int(atom_id) - 1).zfill(3)
        atom_name = f"{symbol}_{index}sn" if is_snippet else f"{symbol}_{index}"
        eps, sig = _lookup(pair_coeff, atom_type, "pair_coeff") or (None, None)
        atoms.append(Atom(symbol, atom_name, eps, sig, mass=masses[atom_type], source_id=atom_type))

    position = {int(atom_id): index for index, atom_id in enumerate(system.arrays["id"])}

    def labels(row, count, section):
        try:
            return [atoms[position[int(atom_id)]].label for atom_id in row[2:2 + count]]
        except (KeyError, ValueError, IndexError) as exc:
            raise ValueError(f"LAMMPS {section} row references an unknown atom: {' '.join(row)}") from exc

    def rows(section):
        return sections[section][1] if section in sections else []

    bonds = [_bonded("bonds", coeffs, int(row[1]), labels(row, 2, "bonds")) for row in rows("bonds")]
    angles = [_bonded("angles", coeffs, int(row[1]), labels(row, 3, "angles")) for row in rows("angles")]
    dihedrals = [_bonded("dihedrals", coeffs, int(row[1]), labels(row, 4, "dihedrals")) for row in rows("dihedrals")]
    impropers = [_bonded("impropers", coeffs, int(row[1]), labels(row, 4, "impropers")) for row in rows("impropers")]
    system.info["mdinterface_types"] = _declared_types(
        type_counts, masses, pair_coeff, coeffs, atoms, dict(bonds=bonds, angles=angles,
                                                             dihedrals=dihedrals, impropers=impropers))

    system.new_array("stype", np.array(atoms))
    label_index = {atom.label: index for index, atom in enumerate(atoms)}
    system.set_array("topology_atom_id", np.arange(len(atoms), dtype=int))
    system.info["mdinterface_bonds"] = [(label_index[bond.symbols[0]], label_index[bond.symbols[1]]) for bond in bonds]
    logger.debug("  >> %d atoms, %d bonds, %d angles, %d dihedrals, %d impropers",
                 len(atoms), len(bonds), len(angles), len(dihedrals), len(impropers))
    return system, atoms, bonds, angles, dihedrals, impropers


# ---------------------------------------------------------------------------
# LAMMPS dump frame reader
# ---------------------------------------------------------------------------

def _iter_lammps_dump_frames(filename):
    """Yield raw text chunks, one per frame, from a LAMMPS dump file."""
    with open(filename) as fh:
        lines = []
        for line in fh:
            if line.startswith("ITEM: TIMESTEP") and lines:
                yield "".join(lines)
                lines = []
            lines.append(line)
        if lines:
            yield "".join(lines)


def _read_last_frame_text(filename):
    """Return the raw text of the last frame by seeking backwards from EOF.

    Scans from the end of the file in 64 KiB chunks until the last
    ``ITEM: TIMESTEP`` marker is found.  This is O(frame size) rather than
    O(file size), making it orders of magnitude faster on multi-GB trajectories.
    """
    marker = b"ITEM: TIMESTEP"
    chunk_size = 1 << 16  # 64 KiB
    with open(filename, "rb") as fh:
        fh.seek(0, 2)
        pos = fh.tell()
        buf = b""
        while True:
            step = min(chunk_size, pos)
            pos -= step
            fh.seek(pos)
            buf = fh.read(step) + buf
            idx = buf.rfind(marker)
            if idx != -1:
                return buf[idx:].decode()
            if pos == 0:
                break
    return buf.decode()


def read_lammps_nth_frame(filename, frame=-1):
    """
    Read a single frame from a LAMMPS dump file without loading the full trajectory.

    Parameters
    ----------
    filename : str
        Path to the LAMMPS dump file.
    frame : int
        Frame index. ``0`` = first frame, ``-1`` = last frame (default),
        ``-2`` = second-to-last, etc.
        Reading the last frame (``frame=-1``) seeks from the end of the file
        and is O(frame size), making it fast even for multi-GB trajectories.

    Returns
    -------
    ase.Atoms
        The requested frame as an ASE Atoms object with cell and PBC set.

    Raises
    ------
    IndexError
        If the requested frame index is out of range.
    """
    logger.debug("Reading frame %d from dump: %s", frame, filename)
    if frame == -1:
        # Fast path: seek from EOF -- O(frame size) regardless of file size.
        return ase.io.lammpsrun.read_lammps_dump_text(
            StringIO(_read_last_frame_text(filename))
        )
    elif frame >= 0:
        for ii, chunk in enumerate(_iter_lammps_dump_frames(filename)):
            if ii == frame:
                return ase.io.lammpsrun.read_lammps_dump_text(StringIO(chunk))
        raise IndexError(
            f"Dump file '{filename}' has fewer than {frame + 1} frame(s)."
        )
    else:
        # Negative index: keep a rolling buffer of the last abs(frame) chunks.
        buf = collections.deque(maxlen=-frame)
        for chunk in _iter_lammps_dump_frames(filename):
            buf.append(chunk)
        if len(buf) < -frame:
            raise IndexError(
                f"Dump file '{filename}' has fewer than {-frame} frame(s)."
            )
        return ase.io.lammpsrun.read_lammps_dump_text(StringIO(buf[0]))
