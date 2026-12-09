"""
Output numbering of LAMMPS atom and interaction types.

Types kept from a data file (``source_id`` set) are written at their source
ID; other types follow, in mdinterface's default order. Every section of a
LAMMPS export reads its type IDs from one :class:`TypeMap`.
"""

from dataclasses import dataclass, field
from numbers import Number
from typing import Any, Dict, Optional, Tuple

import numpy as np

KINDS = ("atoms", "bonds", "angles", "dihedrals", "impropers")
_TYPE_LISTS = {"atoms": "_stype", "bonds": "_btype", "angles": "_atype",
               "dihedrals": "_dtype", "impropers": "_itype"}


@dataclass(frozen=True)
class OutputType:
    """One output type: its parameters, source ID, species and whether anything uses it."""

    type: Any
    source_id: Optional[int]
    species: Tuple[str, ...]
    used: bool


@dataclass
class TypeMap:
    """Output type IDs per kind: ``ids[kind][universe key]`` and ``types[kind][output ID]``."""

    ids: Dict[str, Dict[Any, int]] = field(default_factory=lambda: {kind: {} for kind in KINDS})
    types: Dict[str, Dict[int, OutputType]] = field(default_factory=lambda: {kind: {} for kind in KINDS})

    @classmethod
    def from_universe(cls, universe):
        """Default numbering from the types a universe uses, without parameters."""
        type_map = cls()
        for kind, keys in _present_keys(universe).items():
            for out_id, key in enumerate(sorted(keys), start=1):
                type_map.ids[kind][key] = out_id
                type_map.types[kind][out_id] = OutputType(None, None, (), True)
        return type_map


def _present_keys(universe):
    present = {"atoms": set(universe.atoms.types)}
    for kind in KINDS[1:]:
        group = getattr(universe.atoms, kind, None)
        present[kind] = {int(t) for t in group.types()} if group is not None and len(group) else set()
    return present


def _key(kind, item):
    return item.extended_label if kind == "atoms" else item.id


def _same(a, b):
    return len(a) == len(b) and all(
        np.isclose(x, y, rtol=1e-6, atol=0) if isinstance(x, Number) and isinstance(y, Number) else x == y
        for x, y in zip(a, b))


def _parameters(kind, item):
    return (*item.coefficients, item.mass) if kind == "atoms" else item.coefficients


def _number(kind, entries, present):
    """Map ``(species name, type, universe key or None)`` entries of one kind to output IDs."""
    pinned, appended = {}, {}
    for species, item, key in entries:
        if item.source_id is None:
            if key in present:
                appended.setdefault(key, (species, item))
            continue
        slot = pinned.setdefault(item.source_id, dict(type=item, species=[], keys=set()))
        if not _same(_parameters(kind, slot["type"]), _parameters(kind, item)):
            raise ValueError(
                f"Kept LAMMPS {kind} type {item.source_id} has different parameters in "
                f"{', '.join(slot['species'])} {_parameters(kind, slot['type'])} and {species} {_parameters(kind, item)}; "
                "pass keep_ids=False for one of these species.")
        if species not in slot["species"]:
            slot["species"].append(species)
        if key is not None:
            slot["keys"].add(key)
    missing = sorted(set(range(1, max(pinned, default=0) + 1)) - pinned.keys())
    if missing:
        raise ValueError(f"Kept LAMMPS {kind} type IDs are missing {missing}; LAMMPS needs IDs "
                         "1 to N. Pass keep_ids=False to renumber.")
    ids, types = {}, {}
    for out_id, slot in sorted(pinned.items()):
        ids.update({key: out_id for key in slot["keys"]})
        types[out_id] = OutputType(slot["type"], out_id, tuple(slot["species"]),
                                   bool(slot["keys"] & present))
    for out_id, key in enumerate(sorted(appended.keys() - ids.keys()), start=len(pinned) + 1):
        species, item = appended[key]
        ids[key] = out_id
        types[out_id] = OutputType(item, None, (species,), True)
    return ids, types


def build_type_map(species, universe, kinds=KINDS):
    """
    Number the atom and interaction types of an assembled system.

    Parameters
    ----------
    species : list of Specie
        Species registered in the system, after ``SimCell`` indexing.
    universe : MDAnalysis.Universe
        The system to write; only types it uses are numbered, except kept types.
    kinds : tuple of str, optional
        Kinds to number; the others stay empty.

    Returns
    -------
    TypeMap

    Raises
    ------
    ValueError
        If two kept types share an ID with different parameters, or kept IDs
        leave a gap.
    """
    present = _present_keys(universe)
    type_map = TypeMap()
    for kind in kinds:
        entries = []
        for specie in species:
            listed = getattr(specie, _TYPE_LISTS[kind])
            entries += [(specie.resname, item, _key(kind, item)) for item in listed]
            declared = getattr(specie, "_kept_types", {}).get(kind, {})
            entries += [(specie.resname, item, None) for item in declared.values()
                        if not any(item is other for other in listed)]
        type_map.ids[kind], type_map.types[kind] = _number(kind, entries, present[kind])
    return type_map
