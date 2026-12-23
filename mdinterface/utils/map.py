#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Mon Oct 28 11:30:04 2024

@author: roncofaber
"""

# not repo

# repo
import itertools

from mdinterface.core.topology import Atom, Bond, Angle, Dihedral, Improper
from mdinterface.utils.graphs import find_unique_paths_of_length, find_improper_idxs
#%%

def map_types(items, declared=None):
    """
    Group atoms or interactions into types.

    Items with a ``source_id`` are grouped by it, in ``source_id`` order, and
    map to ``declared[source_id]`` when given; other items are grouped by
    ``definition``, in order of first appearance, after the source groups.

    Returns
    -------
    tuple
        ``(types, index)``: the distinct type objects and, for each item, the
        position of its type in ``types``.

    Raises
    ------
    ValueError
        If items sharing a ``source_id`` have different coefficients.
    """
    declared = declared or {}
    groups, types, index = {}, [], []
    for item in items:
        sid = item.source_id
        key = ("definition", item.definition) if sid is None else ("source", sid)
        if key not in groups:
            groups[key] = len(types)
            types.append(declared.get(sid, item) if sid is not None else item)
        kind = types[groups[key]]
        if sid is not None and kind.coefficients != item.coefficients:
            raise ValueError(f"{type(item).__name__} type {sid} has two coefficient sets: "
                             f"{kind.coefficients} and {item.coefficients}.")
        index.append(groups[key])
    order = sorted(range(len(types)), key=lambda i: (types[i].source_id is None,
                                                     types[i].source_id or 0, i))
    position = {old: new for new, old in enumerate(order)}
    return [types[i] for i in order], [position[i] for i in index]

def index_by_label(items, index):
    """
    Map atom labels, or the label tuples of interactions, to type positions.

    Raises
    ------
    ValueError
        If two items over the same labels have different parameters.
    """
    table, first = {}, {}
    for item, position in zip(items, index):
        if isinstance(item, Atom):
            key = group = item.label
        else:
            key = item.symbols
            group = key if isinstance(item, Improper) else min(key, key[::-1])
        other = first.setdefault(group, item)
        if (other.coefficients, getattr(other, "mass", None)) != (item.coefficients, getattr(item, "mass", None)):
            raise ValueError(f"{type(item).__name__} {key if isinstance(key, str) else '-'.join(key)} is given twice "
                             f"with different parameters: {other} and {item}. Use one label per parameter set.")
        table[key] = position
    return table

#%%

def find_missing_bonds(nas):
    tmp_bonds, _ = nas.bonds
    all_bonds = find_unique_paths_of_length(nas.graph, 1)

    # Convert tmp_bonds to a set of tuples for efficient membership checking
    tmp_bonds_set = set(tuple(bond) for bond in tmp_bonds)
    tmp_bonds_set.update(tuple(reversed(bond)) for bond in tmp_bonds)

    missing_bonds = []
    for tmp_bond in all_bonds:
        tmp_bond_tuple = tuple(tmp_bond)
        tmp_bond_tuple_rev = tuple(reversed(tmp_bond_tuple))
        if tmp_bond_tuple not in tmp_bonds_set and tmp_bond_tuple_rev not in tmp_bonds_set:
            missing_bonds.append(tuple(nas._sids[ii] for ii in tmp_bond_tuple))

    return missing_bonds

def find_missing_angles(nas):
    tmp_angles, _ = nas.angles
    all_angles = find_unique_paths_of_length(nas.graph, 2)

    # Convert tmp_angles to a set of tuples for efficient membership checking
    tmp_angles_set = set(tuple(angle) for angle in tmp_angles)
    tmp_angles_set.update(tuple(reversed(angle)) for angle in tmp_angles)

    missing = []
    for tmp_ang in all_angles:
        tmp_ang_tuple = tuple(tmp_ang)
        tmp_ang_tuple_rev = tuple(reversed(tmp_ang_tuple))
        if tmp_ang_tuple not in tmp_angles_set and tmp_ang_tuple_rev not in tmp_angles_set:
            missing.append(tuple(nas._sids[ii] for ii in tmp_ang_tuple))
    return missing

def _neighbors(bonds):
    neighbors = {}
    for bond in bonds:
        a, b = bond.symbols
        neighbors.setdefault(a, set()).add(b)
        neighbors.setdefault(b, set()).add(a)
    return neighbors

def _listed(items):
    return {item.symbols for item in items} | {item.symbols[::-1] for item in items}

def zero_angles(bonds, angles):
    """Zero-coefficient angles for every bonded path ``a-b-c`` that ``angles`` leaves out, by atom label."""
    neighbors, listed = _neighbors(bonds), _listed(angles)
    return [Angle(a, b, c, 0.0, 0.0) for b, ends in neighbors.items()
            for a, c in itertools.combinations(sorted(ends), 2) if (a, b, c) not in listed]

def zero_dihedrals(bonds, dihedrals, declared=()):
    """
    Zero-coefficient dihedrals for every bonded path ``a-b-c-d`` that ``dihedrals`` leaves out.

    Atoms are identified by label. The term count follows the existing
    dihedrals and ``declared`` types: five for multi/harmonic, four otherwise.
    """
    neighbors, listed = _neighbors(bonds), _listed(dihedrals)
    terms = [0.0] * (5 if any(item.values[4] is not None for item in [*dihedrals, *declared]) else 4)
    zeros = []
    for bond in bonds:
        b, c = bond.symbols
        for a in neighbors[b] - {c}:
            for d in neighbors[c] - {b, a}:
                if (a, b, c, d) not in listed:
                    zeros.append(Dihedral(a, b, c, d, *terms))
    return zeros

def find_missing_dihedrals(nas):
    tmp_dihedrals, _ = nas.dihedrals
    all_dihedrals = find_unique_paths_of_length(nas.graph, 3)

    # Convert tmp_dihedrals to a set of tuples for efficient membership checking
    tmp_dihedrals_set = set(tuple(dihedral) for dihedral in tmp_dihedrals)
    tmp_dihedrals_set.update(tuple(reversed(dihedral)) for dihedral in tmp_dihedrals)

    missing_dihedrals = []
    for tmp_dihedral in all_dihedrals:
        tmp_dihedral_tuple = tuple(tmp_dihedral)
        tmp_dihedral_tuple_rev = tuple(reversed(tmp_dihedral_tuple))
        if tmp_dihedral_tuple not in tmp_dihedrals_set and tmp_dihedral_tuple_rev not in tmp_dihedrals_set:
            missing_dihedrals.append(tuple(nas._sids[ii] for ii in tmp_dihedral_tuple))

    return missing_dihedrals

def find_missing_impropers(nas):
    tmp_impropers, _ = nas.impropers

    # Impropers are star-shaped: one central atom bonded to exactly 3 neighbors.
    # Use find_improper_idxs (degree-3 nodes) instead of linear paths.
    all_impropers = find_improper_idxs(nas.graph)

    # Match by frozenset since improper atom ordering is not directional
    tmp_impropers_set = set(frozenset(imp) for imp in tmp_impropers)

    missing_impropers = []
    for tmp_improper in all_impropers:
        if frozenset(tmp_improper) not in tmp_impropers_set:
            missing_impropers.append(tuple(nas._sids[ii] for ii in tmp_improper))

    return missing_impropers

#%%

def generate_missing_interactions(nas, interaction_type):
    mss_interactions = nas.suggest_missing_interactions(interaction_type)

    new_interactions = []
    interaction_type_map = {}

    # Determine the appropriate attributes based on the interaction type
    if interaction_type == "bonds":
        interaction_list = nas._btype
        num_atoms = 2
    elif interaction_type == "angles":
        interaction_list = nas._atype
        num_atoms = 3
    elif interaction_type == "dihedrals":
        interaction_list = nas._dtype
        num_atoms = 4
    elif interaction_type == "impropers":
        interaction_list = nas._itype
        num_atoms = 4
    else:
        raise ValueError("Invalid interaction type")

    # Create a mapping of interaction types for faster lookup
    for itype in interaction_list:
        try:
            ctypes = tuple(nas._smap[ii] for ii in itype.symbols)
            interaction_type_map[ctypes] = itype
            interaction_type_map[ctypes[::-1]] = itype  # Add the reversed tuple as well
        except KeyError:
            continue

    for mss_interaction in mss_interactions:
        stypes = tuple(nas._smap[ii] for ii in mss_interaction)
        stypes_rev = stypes[::-1]

        # topology attribute already existing in map
        if stypes in interaction_type_map or stypes_rev in interaction_type_map:
            if stypes in interaction_type_map:
                ninteraction = interaction_type_map[stypes]
            else:
                ninteraction = interaction_type_map[stypes_rev]
                mss_interaction = mss_interaction[::-1]

            ninteraction = ninteraction.replace(**{f"a{i + 1}": label for i, label in enumerate(mss_interaction)})
            new_interactions.append(ninteraction)

        # new topology attribute — type not yet defined, create bare object
        else:
            a1, a2, *rest = mss_interaction

            if num_atoms == 2:
                ninteraction = Bond(a1, a2)
            elif num_atoms == 3:
                ninteraction = Angle(a1, a2, rest[0])
            elif num_atoms == 4:
                ninteraction = Dihedral(a1, a2, rest[0], rest[1])

            new_interactions.append(ninteraction)
            
    return new_interactions
