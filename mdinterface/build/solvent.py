#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
solvent.py — solvent box assembly.

Contains parameter validation, molecule-count computation, and the
high-level ``make_solvent_box`` entry point.  Low-level PACKMOL
orchestration lives in ``box.py`` (``populate_box``).
"""

from typing import Any, Dict, List, Optional, Tuple, Union

import numbers
import warnings
from dataclasses import replace

import numpy as np
import MDAnalysis as mda
from ase import units

from mdinterface.build.box import populate_box, _molecule_count
from mdinterface.build.continuum2sim import discretize_concentration
from mdinterface.build.regions import Region, Box, FilledRegion, _contains_region
from mdinterface.deprecation import MDInterfaceDeprecationWarning

import logging

logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def _validate_solvent_box_parameters(
    nsolute: Optional[Union[int, List[int]]],
    concentration: Optional[float],
    conmodel: Optional[Dict[int, Tuple[List[float], List[float]]]],
    solute: Optional[List[Any]],
    solvents: List[Any],
    density: Optional[float],
    nsolvent=None,
    ratio: Optional[List[float]] = None,
) -> None:
    """Validate parameter combinations for make_solvent_box."""

    if solute and nsolute is None and concentration is None and conmodel is None:
        raise ValueError("Give the amount of 'solute' with 'nsolute', 'concentration' or 'conmodel'.")

    if nsolute is not None and concentration is not None:
        raise ValueError("Cannot specify both 'nsolute' and 'concentration'. Use one or the other.")

    if conmodel is not None and (solute is None or len(solute) == 0):
        raise ValueError("When using 'conmodel', 'solute' must be provided and non-empty.")

    if isinstance(nsolute, (list, tuple)) and solute is not None:
        if len(nsolute) != len(solute):
            raise ValueError(f"Length of 'nsolute' ({len(nsolute)}) must match number of solute species ({len(solute)}).")

    if ratio is not None:
        if len(ratio) != len(solvents):
            raise ValueError(f"Length of 'ratio' ({len(ratio)}) must match number of solvent species ({len(solvents)}).")
        if isinstance(nsolvent, (list, tuple)):
            raise ValueError("Cannot use 'ratio' with 'nsolvent' as a list; use ratio+density or ratio+nsolvent(int).")
        if density is None and nsolvent is None:
            raise ValueError("'ratio' requires either 'density' or 'nsolvent' (total count).")

    if isinstance(nsolvent, (list, tuple)) and solvents:
        if len(nsolvent) != len(solvents):
            raise ValueError(f"Length of 'nsolvent' ({len(nsolvent)}) must match number of solvent species ({len(solvents)}).")

    if len(solvents) > 1 and ratio is None and not isinstance(nsolvent, (list, tuple)):
        raise ValueError("For a solvent mixture, specify 'nsolvent' (list), 'ratio'+'density', or 'ratio'+'nsolvent'.")

    if solvents and density is None and nsolvent is None:
        raise ValueError("Give the amount of 'solvent' with 'density' or 'nsolvent'.")

    if density is not None and nsolvent is not None and ratio is None:
        warnings.warn(
            "Both 'density' and 'nsolvent' are specified. Using 'nsolvent' and ignoring 'density'.",
            UserWarning, stacklevel=4,
        )

    if (density is not None or nsolvent is not None) and not solvents:
        warnings.warn("Density or nsolvent specified but no solvent provided. Will be ignored.",
                      UserWarning, stacklevel=4)

    if not solvents and (solute is None or len(solute) == 0):
        warnings.warn("No solvent or solute specified. Empty box will be created.",
                      UserWarning, stacklevel=3)


_DEPRECATED_SOLUTE_POS = {
    "box": "solute_pos='box' is deprecated; use solute_pos='packmol'.",
    "left": ("solute_pos='left' is deprecated; pass an equivalent Region instead, "
             "e.g. Box.from_bounds(xmin, ymin, zmin, xmax, ymax, zdim / 2)."),
    "right": ("solute_pos='right' is deprecated; pass an equivalent Region instead, "
              "e.g. Box.from_bounds(xmin, ymin, zdim / 2, xmax, ymax, zmax)."),
}


def _warn_deprecated_solute_pos(solute_pos, stacklevel):
    """Warn about a deprecated solute_pos string, attributed *stacklevel* frames above the caller."""
    if isinstance(solute_pos, str) and solute_pos in _DEPRECATED_SOLUTE_POS:
        warnings.warn(_DEPRECATED_SOLUTE_POS[solute_pos], MDInterfaceDeprecationWarning,
                      stacklevel=stacklevel + 1)


def _plain_counts(counts):
    """Molecule counts with NumPy scalars and arrays converted to int and list."""
    if isinstance(counts, np.ndarray):
        return counts.tolist()
    if isinstance(counts, numbers.Integral) and not isinstance(counts, bool):
        return int(counts)
    return counts


# ---------------------------------------------------------------------------
# Solute placement — internal helpers
# ---------------------------------------------------------------------------

def _place_sp(sp, volume, coords, radii, rng, zpos=None, max_attempts=100):
    """Try to find a non-overlapping random position for one molecule."""
    radius = sp.estimate_specie_radius()
    for _ in range(max_attempts):
        new_coord = radius + 1 + rng.random(3) * (volume - 2 * (radius + 1))
        if zpos is not None:
            new_coord[2] = zpos
        if not coords or np.all(
            np.linalg.norm(np.array(coords) - new_coord, axis=1)
            >= np.array(radii) + radius + 1
        ):
            return new_coord
    raise ValueError(
        f"Could not place {sp} without overlap after {max_attempts} attempts; "
        "lower the conmodel concentration or enlarge the box."
    )


def _place_conmodel(solute, conmodel, volume, rng):
    """Fixed-coordinate placement from a spatial concentration profile."""
    coords = []
    radii = []
    instructions = []
    for cc, sp in enumerate(solute):
        z_coords, conc_profile = conmodel[cc]
        z_positions = discretize_concentration(sp, conc_profile, z_coords, volume)
        for zpos in z_positions:
            new_coord = _place_sp(sp, volume, coords, radii, rng, zpos=zpos)
            coords.append(new_coord)
            radii.append(sp.estimate_specie_radius())
            instructions.append((sp, new_coord, "fixed"))
    return instructions


# ---------------------------------------------------------------------------
# Solute placement — public API
# ---------------------------------------------------------------------------

def populate_solutes(solute, nsolute, volume, solute_pos=None, conmodel=None, rng=None):
    """
    Build PACKMOL/fixed-coord placement instructions for solute molecules.

    Parameters
    ----------
    solute : list of Specie
        Solute species.
    nsolute : int or list of int
        Number of molecules per species.
    volume : list of float
        Box dimensions [x, y, z] in Å.
    solute_pos : str or None
        Placement mode:

        - ``None`` / ``"packmol"`` — PACKMOL random placement in the full box
          (default).
        - ``"left"``   — PACKMOL random placement in the left half (z ≤ z/2).
        - ``"right"``  — PACKMOL random placement in the right half (z ≥ z/2).
        - ``"center"`` — each molecule fixed at the box centre.
        - ``"box"``    — deprecated alias for ``"packmol"``.

    conmodel : dict or None
        Spatially varying concentration model; takes precedence over
        *solute_pos* when provided.
    rng : numpy.random.Generator, optional
        Generator for the random in-plane positions used with *conmodel*;
        ``None`` uses fresh entropy.
    """
    nsolute = _plain_counts(nsolute)
    volume = np.array(volume)
    # Padded PACKMOL bounding box [xmin, ymin, zmin, xmax, ymax, zmax]
    box = [1.0, 1.0, 1.0, volume[0] - 1.0, volume[1] - 1.0, volume[2] - 1.0]

    # conmodel takes precedence — fixed z-coordinate per molecule
    if conmodel is not None:
        assert len(conmodel) == len(solute), "Need one profile per solute species"
        return _place_conmodel(solute, conmodel, volume,
                               rng if rng is not None else np.random.default_rng())

    # center — fixed at box centre (one fixed instruction per molecule)
    if solute_pos == "center":
        coord = list(volume / 2)
        return [
            (sp, coord, "fixed")
            for cc, sp in enumerate(solute)
            for _ in range(nsolute if isinstance(nsolute, int) else nsolute[cc])
        ]

    _warn_deprecated_solute_pos(solute_pos, stacklevel=2)
    if solute_pos == "box":
        solute_pos = "packmol"

    region = None
    if isinstance(solute_pos, Region):
        region = solute_pos
    elif solute_pos == "left":
        region = Box.from_bounds(box[0], box[1], box[2], box[3], box[4], volume[2] / 2)
    elif solute_pos == "right":
        region = Box.from_bounds(box[0], box[1], volume[2] / 2, box[3], box[4], box[5])
    elif solute_pos not in (None, "packmol"):
        raise ValueError(
            f"Unknown solute_pos {solute_pos!r}. "
            "Choose from: None, 'packmol', 'center', or a Region instance."
        )

    logger.debug("  >> solute placement: %s", solute_pos or "packmol (full box)")

    if region is not None:
        return [
            (
                sp,
                nsolute if isinstance(nsolute, int) else nsolute[cc],
                "region",
                region,
            )
            for cc, sp in enumerate(solute)
        ]

    return [
        (
            sp,
            nsolute if isinstance(nsolute, int) else nsolute[cc],
            "box",
            box,
        )
        for cc, sp in enumerate(solute)
    ]


# ---------------------------------------------------------------------------
# Solvent-count helpers
# ---------------------------------------------------------------------------

_MAX_COUNT_DEVIATION = 0.1


def _warn_if_far(requested, achieved, message):
    """Warn when rounding to whole molecules moves *achieved* more than 10% from *requested*."""
    if requested > 0 and abs(achieved / requested - 1) > _MAX_COUNT_DEVIATION:
        warnings.warn(f"{message} ({achieved / requested - 1:+.0%} from the request); "
                      "increase the volume or molecule count, or pass explicit counts.",
                      UserWarning, stacklevel=3)


def _report_density(solvents, counts, density, volume_cm3):
    masses = [sp.atoms.get_masses().sum() for sp in solvents]
    achieved = float(np.dot(counts, masses)) / units.mol / volume_cm3
    names = ", ".join(f"{n} {sp.resname}" for sp, n in zip(solvents, counts))
    logger.info("  >> density %g g/cm³ -> %s (%.3g g/cm³)", density, names, achieved)
    _warn_if_far(density, achieved, f"density={density} g/cm³ gives {names}, {achieved:.3g} g/cm³")


def _report_ratio(solvents, counts, ratio_arr):
    wanted = ratio_arr / ratio_arr.sum()
    got = np.asarray(counts, dtype=float) / sum(counts)
    logger.info("  >> ratio %s -> %s (fractions %s)", ratio_arr.tolist(), list(counts),
                " : ".join(f"{f:.3g}" for f in got))
    for sp, w, g in zip(solvents, wanted, got):
        _warn_if_far(w, g, f"ratio={ratio_arr.tolist()} gives counts {list(counts)}, "
                           f"{sp.resname} fraction {g:.3g} instead of {w:.3g}")


def _compute_solvent_counts(solvents, density, nsolvent, ratio, volume_cm3):
    """Per-species molecule counts for a solvent mixture given density/nsolvent/ratio."""
    if ratio is not None:
        ratio_arr = np.array(ratio, dtype=float)
        if nsolvent is not None:
            # largest-remainder split, so the counts sum to exactly nsolvent
            exact = ratio_arr / ratio_arr.sum() * nsolvent
            counts = np.floor(exact).astype(int)
            for i in np.argsort(counts - exact, kind="stable")[: int(nsolvent) - counts.sum()]:
                counts[i] += 1
            counts = counts.tolist()
        else:
            masses = np.array([s.atoms.get_masses().sum() for s in solvents])
            mass_per_unit = float(np.dot(ratio_arr, masses))
            n_units = units.mol * density * volume_cm3 / mass_per_unit
            counts = [round(r * n_units) for r in ratio_arr]
        empty = [sp.resname for sp, r, n in zip(solvents, ratio_arr, counts) if r > 0 and n == 0]
        if empty:
            raise ValueError(
                f"ratio={list(ratio)} gives no molecules of {', '.join(empty)} "
                f"(counts {counts}); increase nsolvent, density or the volume."
            )
        _report_ratio(solvents, counts, ratio_arr)
        if nsolvent is None:
            _report_density(solvents, counts, density, volume_cm3)
    elif isinstance(nsolvent, (list, tuple)):
        counts = list(nsolvent)
    elif nsolvent is not None:
        counts = [int(nsolvent)]
    else:
        mass = solvents[0].atoms.get_masses().sum()
        counts = [round(units.mol * density * (1.0 / mass) * volume_cm3)]
        _report_density(solvents[:1], counts, density, volume_cm3)
    return counts


def _concentration_to_nsolute(concentration, volume_A3):
    """Convert a Molar concentration to a solute molecule count for the given volume (Å³)."""
    per_molar = volume_A3 * units.mol / ((units.m / 10) ** 3)
    nsolute = round(concentration * per_molar)
    if concentration > 0 and nsolute == 0:
        raise ValueError(
            f"concentration={concentration} M gives no solute molecules in {volume_A3:.0f} Å³ "
            f"({concentration * per_molar:.2f} expected); use at least {0.5 / per_molar:.3g} M, "
            "a larger volume, or nsolute."
        )
    if nsolute:
        achieved = nsolute / per_molar
        logger.info("  >> concentration %g M -> %d molecules per solute species (%.3g M)",
                    concentration, nsolute, achieved)
        _warn_if_far(concentration, achieved,
                     f"concentration={concentration} M gives {nsolute} molecules per solute "
                     f"species in {volume_A3:.0f} Å³, {achieved:.3g} M")
    return nsolute


def _validate_regions(regions, bounds, parent=None):
    """Raise if any region extends outside `bounds`; warn on bbox overlap.

    `bounds` is an explicit (xmin, ymin, zmin, xmax, ymax, zmax) tuple.
    When `parent` is supplied, check containment in its actual shape too.
    """
    if not regions:
        return
    xmin, ymin, zmin, xmax, ymax, zmax = bounds
    for fr in regions:
        rxmin, rymin, rzmin, rxmax, rymax, rzmax = fr.region.bounding_box()
        if (rxmin < xmin or rymin < ymin or rzmin < zmin
                or rxmax > xmax or rymax > ymax or rzmax > zmax
                or (parent is not None and not _contains_region(parent, fr.region))):
            raise ValueError(
                f"Region {fr.region!r} extends outside its parent volume "
                f"[{xmin}, {xmax}] x [{ymin}, {ymax}] x [{zmin}, {zmax}]."
            )
    for i in range(len(regions)):
        for j in range(i + 1, len(regions)):
            if _bboxes_overlap(regions[i].region.bounding_box(), regions[j].region.bounding_box()):
                warnings.warn(
                    f"Regions {regions[i].region!r} and {regions[j].region!r} have "
                    "overlapping bounding boxes; verify they don't actually intersect.",
                    UserWarning,
                    stacklevel=3,
                )


def _bboxes_overlap(a, b):
    ax0, ay0, az0, ax1, ay1, az1 = a
    bx0, by0, bz0, bx1, by1, bz1 = b
    return ax0 < bx1 and ax1 > bx0 and ay0 < by1 and ay1 > by0 and az0 < bz1 and az1 > bz0


def _resolve_random_regions(regions, bounds, rng, max_attempts=100, parent=None):
    """Replace `center="random"` on each region with a concrete center via rejection sampling.

    Candidates are drawn uniformly within `bounds` (inset by the region's own
    half-extents) and rejected if they extend outside `parent` or their
    bounding box overlaps a fixed sibling or an already-resolved random one.
    Returns a new list of FilledRegion; regions without a random center are
    passed through unchanged, and no input Region is mutated.
    """
    if not regions:
        return regions
    xmin, ymin, zmin, xmax, ymax, zmax = bounds
    placed_bboxes = [fr.region.bounding_box() for fr in regions if not fr.region.is_random]

    resolved = []
    for fr in regions:
        if not fr.region.is_random:
            resolved.append(fr)
            continue

        hx, hy, hz = fr.region._half_extents()
        lo = (xmin + hx, ymin + hy, zmin + hz)
        hi = (xmax - hx, ymax - hy, zmax - hz)
        if lo[0] > hi[0] or lo[1] > hi[1] or lo[2] > hi[2]:
            raise ValueError(
                f"Region {fr.region!r} is too large to place randomly inside its parent volume."
            )

        for _ in range(max_attempts):
            candidate = tuple(rng.uniform(lo, hi))
            candidate_region = fr.region._with_center(candidate)
            bbox = candidate_region.bounding_box()
            if parent is not None and not _contains_region(parent, candidate_region):
                continue
            if not any(_bboxes_overlap(bbox, other) for other in placed_bboxes):
                break
        else:
            raise ValueError(
                f"Could not find a non-overlapping random placement for {fr.region!r} "
                f"after {max_attempts} attempts."
            )

        placed_bboxes.append(bbox)
        resolved.append(replace(fr, region=candidate_region))

    return resolved


def _region_instructions(fr, parent_bounds, rng):
    """
    Recursively build PACKMOL instructions for one FilledRegion and its nested regions.

    fr's own solute/solvent fill excludes its immediate children (they get
    their own instructions from the recursive call below), mirroring how the
    top-level bulk fill excludes top-level regions. One flat instruction list
    is produced per top-level FilledRegion, regardless of nesting depth, so
    the caller still makes exactly one populate_box() call per layer.
    """
    if fr.conmodel is not None:
        raise ValueError(
            "conmodel is not yet supported inside a region; "
            "use concentration or nsolute for region fills."
        )

    fr = replace(fr, nsolute=_plain_counts(fr.nsolute), nsolvent=_plain_counts(fr.nsolvent))
    children = _resolve_random_regions(fr.regions, fr.region.bounding_box(), rng, parent=fr.region)
    _validate_regions(children, fr.region.bounding_box(), parent=fr.region)

    if fr.solvent is None:
        r_solvents = []
    elif isinstance(fr.solvent, (list, tuple)):
        r_solvents = list(fr.solvent)
    else:
        r_solvents = [fr.solvent]
    if r_solvents or fr.solute:
        _validate_solvent_box_parameters(
            fr.nsolute, fr.concentration, fr.conmodel, fr.solute,
            r_solvents, fr.density, fr.nsolvent, fr.ratio,
        )

    instructions = []
    child_outside = [child.region.packmol_line("outside") for child in children]
    child_volume_A3 = sum(child.region.volume() for child in children)

    r_nsolute = fr.nsolute
    if fr.concentration is not None:
        r_nsolute = _concentration_to_nsolute(
            fr.concentration, fr.region.volume() - child_volume_A3
        )

    if fr.solute is not None and r_nsolute is not None:
        for cc, sp in enumerate(fr.solute):
            n = r_nsolute if isinstance(r_nsolute, int) else r_nsolute[cc]
            if n > 0:
                instructions.append((sp, n, "region", fr.region, child_outside))

    if r_solvents:
        r_volume_cm3 = 1e-24 * (fr.region.volume() - child_volume_A3)
        r_counts = _compute_solvent_counts(
            r_solvents, fr.density, fr.nsolvent, fr.ratio, r_volume_cm3
        )
        for sp, n in zip(r_solvents, r_counts):
            if n > 0:
                instructions.append((sp, n, "region", fr.region, child_outside))

    for child in children:
        instructions.extend(_region_instructions(child, fr.region.bounding_box(), rng))

    return instructions


def _assemble_packed(packed, instructions):
    """Assign PACKMOL output atoms to the species of the instructions that placed them.

    PACKMOL writes molecules in the order of its structure blocks, so each
    instruction's molecules occupy the next consecutive block of atoms.
    """
    symbols = packed.get_chemical_symbols()
    templates = {}
    molecules = []
    start = 0
    for instruction in instructions:
        count = _molecule_count(instruction)
        if count == 0:
            continue
        specie = instruction[0]
        if id(specie) not in templates:
            templates[id(specie)] = specie.to_universe()
        template = templates[id(specie)]
        expected = specie.atoms.get_chemical_symbols()
        for _ in range(count):
            stop = start + len(expected)
            if symbols[start:stop] != expected:
                raise RuntimeError(
                    f"PACKMOL output atoms {start + 1}-{stop} do not match species "
                    f"{specie.resname!r} from the packing instructions."
                )
            molecule = template.copy()
            molecule.atoms.positions = packed.positions[start:stop]
            molecules.append(molecule.atoms)
            start = stop
    if start != len(packed):
        raise RuntimeError(
            f"PACKMOL output has {len(packed)} atoms, but the packing instructions account for {start}."
        )
    return molecules


# ---------------------------------------------------------------------------
# Main entry point
# ---------------------------------------------------------------------------

def make_solvent_box(
    *,
    solvent: Optional[Any],
    solute: Optional[List[Any]],
    volume: List[float],
    density: Optional[float],
    nsolute: Optional[Union[int, List[int]]],
    concentration: Optional[float],
    conmodel: Optional[Dict[int, Tuple[List[float], List[float]]]],
    solute_pos: Optional[str],
    nsolvent=None,
    tolerance: float = 2.0,
    ratio: Optional[List[float]] = None,
    regions: Optional[List["FilledRegion"]] = None,
    seed: Optional[int] = None,
    dilate: float = 1.0,
) -> Optional[mda.Universe]:
    """
    Build a solvent box with optional dissolved species.

    Parameters
    ----------
    solvent : Specie, list of Specie, or None
        Solvent molecule(s). Pass a list for mixed-solvent boxes.
    solute : list of Specie or None
        Species to dissolve (ions, neutral molecules, …).
    volume : list of float
        Box dimensions [x, y, z] in Å.
    density : float or None
        Solvent density in g/cm³.  Ignored when *nsolvent* is given.
    nsolute : int, list, or None
        Number of each solute species.
    concentration : float or None
        Solute concentration in Molar (alternative to *nsolute*).
    conmodel : dict or None
        Spatially varying concentration model.
    solute_pos : str or None
        Solute placement strategy: ``"box"``, ``"center"``, ``"left"``, or
        ``None`` for random fixed placement.
    nsolvent : int, list, or None
        Number of solvent molecules.  List length must match *solvent* list.
    tolerance : float
        PACKMOL minimum inter-molecule distance (Å).  Default 2.0.
    ratio : list of float or None
        Molar mixing ratio for multi-solvent boxes.  Must be used with
        either *density* or *nsolvent* (int).
    regions : list of FilledRegion or None
        Spatially-heterogeneous sub-regions carved out of this layer (e.g. a
        gas pocket). Each is a Region (Sphere/Box/Cylinder) paired with its
        own content via Region.fill(). A FilledRegion may itself carry
        `regions=[...]` for further nested sub-regions, to arbitrary depth.
        A region's `center` may be `"random"`, resolved here via rejection
        sampling against the parent volume and sibling regions.
        See SimCell.add_solvent's `regions` parameter.
        Bulk solvent and solute exclude these regions; density and concentration
        use the remaining volume. Cannot be combined with ``conmodel`` or
        fixed-center solute placement.
    seed : int or None
        Seed for every random choice in the box: `center="random"` regions,
        `conmodel` positions and the PACKMOL seed. The same seed and inputs
        reproduce identical coordinates; ``None`` gives a different box each call.
    dilate : float
        Factor by which *volume* is larger than the box the molecules are
        counted for: density and concentration give the counts of
        ``volume / dilate`` minus the regions, packed into *volume*.

    Returns
    -------
    MDAnalysis.Universe or None
    """

    # Normalise solvent to a list (backward-compatible).
    if solvent is None:
        solvents = []
    elif isinstance(solvent, (list, tuple)):
        solvents = list(solvent)
    else:
        solvents = [solvent]

    nsolute, nsolvent = _plain_counts(nsolute), _plain_counts(nsolvent)
    _validate_solvent_box_parameters(nsolute, concentration, conmodel, solute,
                                     solvents, density, nsolvent, ratio)

    instructions = []

    # regions carve volume out of the bulk and get their own PACKMOL constraints
    rng = np.random.default_rng(seed)
    regions = _resolve_random_regions(regions or [], (0.0, 0.0, 0.0) + tuple(volume), rng)
    _validate_regions(regions, (0.0, 0.0, 0.0) + tuple(volume))
    region_volume_A3 = sum(fr.region.volume() for fr in regions)
    outside_lines = [fr.region.packmol_line("outside") for fr in regions]
    if regions and (conmodel is not None or (solute and solute_pos == "center")):
        raise ValueError(
            "regions cannot be combined with conmodel or solute_pos='center'; "
            "use Region.fill() for confined solutes."
        )
    count_volume_A3 = np.prod(volume) / dilate - region_volume_A3
    if concentration is not None:
        nsolute = _concentration_to_nsolute(concentration, count_volume_A3)
    if (conmodel is not None) or (nsolute is not None and solute is not None):
        solute_instr = populate_solutes(solute, nsolute, volume, solute_pos=solute_pos,
                                       conmodel=conmodel, rng=rng)
        if outside_lines:
            solute_instr = [(*instruction, outside_lines) for instruction in solute_instr]
        instructions.extend(solute_instr)

    # solvents
    if solvents:
        solvent_volume = 1e-24 * count_volume_A3
        counts = _compute_solvent_counts(solvents, density, nsolvent, ratio, solvent_volume)

        for sp, n in zip(solvents, counts):
            if n > 0:
                instructions.append([sp, n, "box", None, outside_lines])

    # region fills (recursive - each region may itself contain nested regions)
    for fr in regions:
        instructions.extend(_region_instructions(fr, (0.0, 0.0, 0.0) + tuple(volume), rng))

    packed = populate_box(volume, instructions, tolerance=tolerance, rng=rng)

    if packed is None:
        return None

    solution = mda.Merge(*_assemble_packed(packed, instructions))
    solution.dimensions = [*volume, 90, 90, 90]

    return solution
