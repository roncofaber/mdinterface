#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
SimCell: layer-by-layer builder for assembling multi-layer MD simulation boxes.

Add slabs, solvent regions, and vacuum gaps one step at a time, then call
:meth:`SimCell.build` to pack and assemble the full system.
"""

import logging
import json
import warnings
from pathlib import Path
import tempfile
import shutil
from collections import Counter
from typing import List, Optional, Union, Tuple, Any

from mdinterface.utils.auxiliary import find_smallest_missing
from mdinterface.io.lammpswriter import DATAWriter, write_lammps_coefficients
from mdinterface.io.typemap import _TYPE_LISTS, KINDS, build_type_map
from mdinterface.io.gromacswriter import write_gro, write_gromacs_itp, write_gromacs_top, _prepare_species
from mdinterface.build.box import make_interface_slab, add_component
from mdinterface.build.regions import FilledRegion
from mdinterface.build.solvent import _warn_deprecated_solute_pos
from mdinterface.build.compartment import (
    Compartment, SlabCompartment, SolventCompartment, VacuumCompartment,
)

import ase
import MDAnalysis as mda
import numpy as np

from mdinterface.utils import provenance
from mdinterface.utils.logger import warn_user, set_verbosity, log_banner, log_header, log_subheader



def _cell_xy(specie):
    """The X and Y lattice-vector projections of a species cell, which a prebuilt layer keeps without tiling."""
    cell = specie.atoms.get_cell()
    return float(cell[0][0]), float(cell[1][1])


def _zero_force(kind, values):
    """Whether an interaction type contributes no energy: harmonic K, OPLS terms or CVFF K all zero."""
    if kind == "dihedrals":
        return all(value in (0, None) for value in values)
    return values[0] == 0

#%%

logger = logging.getLogger(__name__)


def _log_layer_result(n_atoms, dims, zdim, layer_zdim, extra_lines=()):
    """
    Emit the standard size / z lines after a layer is assembled.

    Parameters
    ----------
    n_atoms : int or None
        Atom count; omit the size line if None.
    dims : tuple (x, y, z) or None
        Cell dimensions in Å; omit the size line if None.
    zdim : float
        Running total Z height after this layer.
    layer_zdim : float
        Z contributed by this layer.
    extra_lines : iterable of str
        Additional lines (without leading ``>`` or indent) emitted between the
        size line and the total-z line.  Each is prefixed with ``    > ``.
    """
    if n_atoms is not None and dims is not None:
        x, y, z = dims
        logger.info("  >> %d atoms  |  %.3f x %.3f x %.3f Å", n_atoms, x, y, z)
    for line in extra_lines:
        logger.info("  >> %s", line)
    logger.info("  >> layer z: +%.2f Å  |  total z: %.2f Å", layer_zdim, zdim)


def _collect_region_species(fr: FilledRegion) -> List[Any]:
    """Flatten a FilledRegion's own species plus every nested region's species."""
    species: List[Any] = []
    if fr.solvent is None:
        pass
    elif isinstance(fr.solvent, (list, tuple)):
        species.extend(fr.solvent)
    else:
        species.append(fr.solvent)
    if fr.solute:
        species.extend(fr.solute)
    for child in fr.regions:
        species.extend(_collect_region_species(child))
    return species


class SimCell:
    """
    Fluent builder for assembling layered simulation boxes.

    Layers are stacked in the order they are added. Slabs (solid interfaces),
    solvent regions, and vacuum gaps can be freely combined.

    Example
    -------
    >>> simbox = SimCell(xysize=[15, 15])
    >>> simbox.add_slab(gold, nlayers=3)
    >>> simbox.add_solvent(water, solute=[na, cl], nsolute=[5, 5], zdim=25, density=1.0)
    >>> simbox.add_slab(gold, nlayers=3)
    >>> simbox.add_vacuum(zdim=5)
    >>> simbox.build()
    >>> simbox.write_lammps("data.lammps")
    """

    def __init__(
        self,
        xysize: Union[List[float], Tuple[float, float]],
        verbose: Union[None, bool, int, str] = None,
    ) -> None:
        """
        Parameters
        ----------
        xysize : list or tuple of float
            XY dimensions of the simulation box in Å, e.g. ``[15.0, 15.0]``.
        verbose : None, bool, int, or str, optional
            Controls package-wide log verbosity via :func:`set_verbosity`.
            ``None`` (default) leaves the current level unchanged.

            Integer scale:

            - ``0`` / ``False`` — WARNING (quiet)
            - ``1`` / ``True``  — INFO  (normal)
            - ``2``             — DEBUG (detailed)
            - ``3``, ``4``, …  — DEBUG (same as 2 for values < 10)

            Integers ≥ 10 are treated as raw ``logging`` level constants.
            Strings are resolved by name (``"DEBUG"``, ``"INFO"``, …).
        """
        if verbose is not None:
            set_verbosity(verbose)
        
        xsize, ysize = self._validate_xysize(xysize)
        self._xsize = xsize
        self._ysize = ysize
        self._layers: List[Compartment] = []
        self._all_species: List[Any] = []
        self._definitions: dict = {}
        self._universe: Optional[mda.Universe] = None
        
        log_banner(logger, "mdinterface :: SimCell", f"version {provenance.stamp()}")
        logger.info("  >> xysize: %.2f x %.2f Å", xsize, ysize)

    # ------------------------------------------------------------------
    # Layer-adding methods (chainable)
    # ------------------------------------------------------------------

    def add_slab(self, species: Any, nlayers: int = 1) -> None:
        """
        Add a solid-interface layer (slab).

        Parameters
        ----------
        species : Specie
            The unit-cell species to tile into a slab.
        nlayers : int
            Number of unit-cell layers to stack along Z.
        """
        slab_sp = species.copy()
        key = slab_sp._definition_key()
        slab_idx = sum(1 for lay in self._layers if isinstance(lay, SlabCompartment))
        suffix = f"_s{slab_idx}"
        slab_sp.set_label({label: label + suffix for label in slab_sp._smap})
        self._register(slab_sp, keys=[key])
        self._layers.append(SlabCompartment(species=slab_sp, nlayers=nlayers, label="slab"))
        logger.info("  + slab     %s,  %d layer(s)",
                    getattr(slab_sp, "resname", "?"), nlayers)

    def add_prebuilt(self, species: Any, nlayers: int = 1) -> None:
        """
        Add a pre-built layer whose atomic positions come from a prior MD run.

        Semantically equivalent to :meth:`add_slab` but intended for species
        whose positions have already been set (e.g. via
        :meth:`~mdinterface.core.specie.Specie.update_positions`).  No XY
        tiling is performed; the species cell is used as-is.

        Positions are kept as they are in the species cell; unlike
        :meth:`add_slab`, the layer is not centered. Read a periodic data
        file with ``Specie(lammps_data=..., pbc=True)`` to keep its box and
        positions. Any pre-processing (centering, trimming, …) should be done
        on the species before passing it here.

        Parameters
        ----------
        species : Specie or Polymer
            Species with positions already set from a prior trajectory.
        nlayers : int
            Number of repeat units to stack along Z (usually 1).
        """
        slab_sp = species.copy()
        key = slab_sp._definition_key()
        slab_idx = sum(1 for lay in self._layers if isinstance(lay, SlabCompartment))
        suffix = f"_s{slab_idx}"
        slab_sp.set_label({label: label + suffix for label in slab_sp._smap})
        self._register(slab_sp, keys=[key])
        self._layers.append(SlabCompartment(species=slab_sp, nlayers=nlayers, label="prebuilt"))
        logger.info("  + prebuilt %s,  %d layer(s)",
                    getattr(slab_sp, "resname", "?"), nlayers)

    def add_solvent(
        self,
        solvent: Optional[Any] = None,
        solute: Optional[List[Any]] = None,
        nsolute: Optional[Union[int, List[int]]] = None,
        zdim: Optional[float] = None,
        density: Optional[float] = None,
        nsolvent: Optional[Union[int, List[int]]] = None,
        concentration: Optional[float] = None,
        conmodel: Optional[dict] = None,
        solute_pos: Optional[str] = None,
        dilate: float = 1.0,
        packmol_tolerance: float = 2.0,
        ratio: Optional[List[float]] = None,
        regions: Optional[List[FilledRegion]] = None,
        seed: Optional[int] = None,
    ) -> None:
        """
        Add a solvent (liquid) layer, optionally with dissolved species.

        Parameters
        ----------
        solvent : Specie or list of Specie or None
            Solvent molecule(s). Pass ``None`` for a solute-only region.
        solute : list of Specie, optional
            Species to dissolve (ions, neutral molecules, …).
        nsolute : int or list of int, optional
            Number of each solute species (alternative to *concentration*).
        zdim : float
            Thickness of this region in Angstroms.
        density : float, optional
            Solvent density in g/cm³ (alternative to *nsolvent*).
        nsolvent : int or list of int, optional
            Explicit number of solvent molecules (alternative to *density*).
        concentration : float, optional
            Solute concentration in Molar (alternative to *nsolute*), rounded
            to the nearest molecule count per species. Raises ``ValueError``
            if that count is zero.
        conmodel : dict or list, optional
            Concentration profile of each solute, indexed like *solute*, as
            ``(z_coords, concentration)`` in Å and Molar. One ion is placed
            each time the cumulative ion count along z grows by one.
        solute_pos : str, optional
            Solute placement strategy:

            - ``None`` / ``"packmol"`` — PACKMOL random placement in the full
              box (default).
            - ``"left"``   — PACKMOL random placement in the left half
              (z ≤ zdim/2).
            - ``"right"``  — PACKMOL random placement in the right half
              (z ≥ zdim/2).
            - ``"center"`` — each molecule fixed at the box centre.
        dilate : float, optional
            Dilation factor > 1 for concentrated systems. PACKMOL will pack
            into a box ``dilate`` times taller at ``density / dilate``,
            keeping the number of solvent molecules identical. The larger box
            gives PACKMOL more breathing room; subsequent NpT equilibration
            compresses the system to the correct density. Default is ``1.0``
            (no dilation).
        packmol_tolerance : float, optional
            Minimum distance (Å) between atoms of different molecules during
            PACKMOL packing. Reduce from the default of ``2.0`` for very
            concentrated systems if PACKMOL cannot find a valid packing.
        regions : list of FilledRegion, optional
            Spatially-heterogeneous sub-regions within this layer (e.g. a gas
            pocket embedded in the bulk solvent). Build with
            ``SomeRegion(...).fill(solvent=..., density=...)`` — see
            :mod:`mdinterface.build.regions`. A region's ``center`` may be
            ``"random"`` to have a non-overlapping placement chosen
            automatically within its parent volume.
            Bulk solvent and solute exclude these regions; density and
            concentration use the remaining volume. Cannot be combined with
            ``conmodel`` or ``solute_pos="center"``.
        seed : int, optional
            Seed for every random choice in this layer: ``center="random"``
            regions, ``conmodel`` positions and the PACKMOL seed. The same seed
            and inputs reproduce identical coordinates, so two identical layers
            given the same seed are exact copies.
        """
        _warn_deprecated_solute_pos(solute_pos, stacklevel=2)
        if zdim is None:
            raise ValueError("'zdim' is required for add_solvent()")
        if dilate <= 0:
            raise ValueError(f"'dilate' must be positive, got {dilate}")
        if packmol_tolerance <= 0:
            raise ValueError(f"'packmol_tolerance' must be positive, got {packmol_tolerance}")

        # Normalise solvent to a list; copy each species.
        if solvent is None:
            solv_copies = []
        elif isinstance(solvent, (list, tuple)):
            solv_copies = [s.copy() for s in solvent]
        else:
            solv_copies = [solvent.copy()]

        solute_copies = [sp.copy() for sp in (solute or [])]

        region_copies = [self._copy_filled_region(fr) for fr in (regions or [])]
        region_species: List[Any] = []
        for fr in region_copies:
            region_species.extend(_collect_region_species(fr))

        self._register(*solv_copies, *solute_copies, *region_species)

        self._layers.append(SolventCompartment(
            solvent=solv_copies,
            solute=solute_copies,
            nsolute=nsolute,
            zdim=zdim,
            density=density,
            nsolvent=nsolvent,
            concentration=concentration,
            conmodel=conmodel,
            solute_pos=solute_pos,
            dilate=dilate,
            packmol_tolerance=packmol_tolerance,
            ratio=ratio,
            regions=region_copies,
            seed=seed,
        ))
        solv_str = "+".join(getattr(s, "resname", "?") for s in solv_copies) or "ions"
        rho_str  = (f"ρ={density:.2f} g/cm³" if density is not None
                    else f"nsolvent={nsolvent}" if nsolvent is not None else "density=?")
        solute_info = ""
        if solute_copies:
            sol_names = "+".join(getattr(s, "resname", "?") for s in solute_copies)
            solute_info = f",  solute: {sol_names} (n={nsolute})"
        region_info = f",  {len(region_copies)} region(s)" if region_copies else ""
        logger.info("  + solvent  %s,  zdim=%.1f Å,  %s%s%s",
                    solv_str, zdim, rho_str, solute_info, region_info)

    def add_vacuum(self, zdim: float = 0.0) -> None:
        """
        Add an empty vacuum gap.

        Parameters
        ----------
        zdim : float
            Thickness of the vacuum gap in Angstroms.
        """
        self._layers.append(VacuumCompartment(zdim=zdim))
        logger.info("  + vacuum   zdim=%.1f Å", zdim)

    # ------------------------------------------------------------------
    # Build
    # ------------------------------------------------------------------

    def build(
        self,
        padding: float = 0.5,
        center: bool = False,
        layered: bool = False,
        match_cell: Union[bool, Any] = True,
        hijack: Optional[ase.Atoms] = None,
        stack_axis: str = "z",
    ) -> None:
        """
        Assemble all layers into a simulation box.

        Parameters
        ----------
        padding : float
            Spacing (Å) inserted between adjacent layers.
        center : bool
            If True, shift the system so the center of the first layer falls
            in the middle of the box (z=zdim/2), using its allocated thickness,
            then wrap individual atoms. The periodic seam falls in the
            opposite part of the system, which need not be vacuum.
            Before version 2.0.0, True centered the first layer on the
            periodic boundary instead. Default is False.
        layered : bool
            Assign distinct molecule indices to each slab layer for LAMMPS.
            Atomic layers joined by the species' bonds stay one molecule, so a
            stack of graphene sheets gives one molecule per sheet.
        match_cell : bool or Specie
            Controls XY cell matching:

            - ``True`` — scale all slabs to the largest fitted XY cell
              (default). Ensures the solid/liquid interface is well-defined
              with no XY mismatch between layers.
            - ``False`` — no scaling; each slab keeps its natural tiled XY.
            - *Specie* — lock XY to that species' cell and stretch all other
              slabs to match. The reference species is left unscaled. Useful
              when a polymer or pre-relaxed slab should define the cell and
              electrodes should conform to it.
        hijack : ase.Atoms, optional
            After assembly, override both positions and cell dimensions with
            this external ``ase.Atoms`` object. Useful when you have a
            pre-relaxed structure you want to map the topology onto. It must
            hold the same atoms in the same order as the built system: a
            different atom count raises ``ValueError``, and differing element
            symbols emit a ``UserWarning``. It is stacked along Z and is
            reoriented with the system by *stack_axis*.
        stack_axis : str, optional
            Axis along which layers are stacked in the output file.
            Assembly always happens along Z; a final coordinate permutation
            reorients the box. Accepted values: ``"x"``, ``"y"``, ``"z"``
            (default ``"z"``).

        """
        stack_axis = stack_axis.lower()
        if stack_axis not in ("x", "y", "z"):
            raise ValueError(
                f"stack_axis must be 'x', 'y', or 'z', got {stack_axis!r}"
            )

        log_header(logger, "Build")
        logger.info("  >> %d layer(s)  |  inter-layer padding: %.2f Å",
                    len(self._layers), padding)

        self._update_topology_indexes()

        xsize, ysize, cell_ref, do_match = self._resolve_xy(match_cell)
        xsize, ysize = self._fit_slabs(xsize, ysize, cell_ref)

        system, zdim, first_layer_zdim = self._stack_layers(
            xsize, ysize, padding, layered, do_match
        )

        if system is None:
            raise ValueError("The cell has no atoms: add a slab or a filled solvent layer before build().")
        system.dimensions = [xsize, ysize, zdim] + [90, 90, 90]
        res_counts = Counter(res.resname for res in system.residues)

        log_header(logger, "Done")
        logger.info("  >> %d atoms  |  %.3f x %.3f x %.3f Å",
                    len(system.atoms), xsize, ysize, zdim)
        logger.info("  >> %d layers  |  %d residues",
                    len(self._layers), len(system.residues))
        parts = [f"{name} ({n} mol)" for name, n in res_counts.items()]
        for i in range(0, len(parts), 3):
            logger.info("  >> %s", ",  ".join(parts[i:i + 3]))

        if center:
            shift = (zdim - first_layer_zdim) / 2
            system.atoms.translate([0, 0, shift])
            _ = system.atoms.wrap()
            logger.info("  >> system centered on first layer (shift %.2f Å)", shift)

        if hijack is not None:
            if len(hijack) != len(system.atoms):
                raise ValueError(f"hijack has {len(hijack)} atoms but the built system has {len(system.atoms)}; "
                                 "it must contain the same atoms in the same order.")
            built, given = list(system.atoms.elements), hijack.get_chemical_symbols()
            differ = [i for i, (a, b) in enumerate(zip(built, given)) if a != b]
            if differ:
                i = differ[0]
                warnings.warn(f"hijack elements differ from the built system at {len(differ)} of {len(built)} atoms "
                              f"(first: atom {i} is {given[i]} in hijack, {built[i]} in the system); check the atom order, "
                              "or the element symbols if hijack comes from a LAMMPS dump without an element column.",
                              UserWarning, stacklevel=2)
            system.dimensions = hijack.cell.cellpar()
            system.atoms.positions = hijack.get_positions()
            logger.info("  >> positions and cell overridden by hijack ase.Atoms")

        if stack_axis != "z":
            xsize, ysize, zdim, *angles = map(float, system.dimensions)
            if not np.allclose(angles, 90):
                raise ValueError("stack_axis='x' or 'y' needs an orthogonal cell; the hijack cell has "
                                 f"angles {angles}.")
            system, xsize, ysize = self._apply_stack_axis(system, xsize, ysize, zdim, stack_axis)

        self._universe = system
        
        return

    # Output
    def write_lammps(
        self,
        filename: str = "data.lammps",
        atom_style: str = "full",
        write_coeff: bool = True,
        metadata: Optional[str] = None,
        expected_charge: Optional[float] = None,
        zero_interactions: bool = True,
    ) -> None:
        """
        Write a LAMMPS data file (and optional force-field coefficients).

        .. note::
            This method is only needed for classical MD with LAMMPS.  If you
            are using the assembled structure for AIMD, ML-MD, or any other
            workflow, use :meth:`to_ase` or :attr:`universe` instead — no
            force-field parameters are required for those paths.

        Parameters
        ----------
        filename : str
            Output file path.
        atom_style : str
            LAMMPS atom style, ``"full"`` or ``"atomic"``. Atomic exports
            contain no charges or bonded topology.
        write_coeff : bool
            Whether to write force-field coefficient blocks.
        metadata : str, optional
            Path for a schema-versioned JSON description of the final export.
            Includes exported IDs, species, topology, coefficients and checksum.
            Requires elements and, for full style, charges. Does not select MD settings.
        expected_charge : float, optional
            Required total charge in elementary-charge units, checked with an
            absolute tolerance of 1e-5. Omit for systems with no specified target.
            Nonfinite charges and incomplete coefficients are always rejected
            when writing force-field coefficients.
        zero_interactions : bool
            Write angles, dihedrals and impropers whose force constants are
            all zero. With False they are left out, and only kept types stay
            declared; this changes the physics only under ``special_bonds ...
            angle yes`` or ``dihedral yes``. Bonds are always written, since
            they set the ``special_bonds`` exclusions. Ignored without bonded
            topology (``atom_style="atomic"`` or ``write_coeff=False``).

        """
        if self._universe is None:
            raise RuntimeError("Call build() before write_lammps().")
        if atom_style not in {"full", "atomic"}:
            raise ValueError(f"atom_style must be 'full' or 'atomic', got {atom_style!r}.")
        if metadata is not None:
            if Path(metadata).resolve() == Path(filename).resolve():
                raise ValueError("Metadata and LAMMPS data paths must differ.")
            if Path(metadata).exists():
                raise FileExistsError(metadata)
            if not hasattr(self._universe.atoms, "elements"):
                raise ValueError("Metadata requires explicit atom elements.")
            if atom_style == "full" and not hasattr(self._universe.atoms, "charges"):
                raise ValueError("Full-style metadata requires atom charges.")

        if hasattr(self._universe.atoms, "charges"):
            charges = self._universe.atoms.charges
            if not np.isfinite(charges).all():
                raise ValueError("Cannot export nonfinite partial charges.")
            if expected_charge is not None:
                if not np.isfinite(expected_charge) or not np.isclose(charges.sum(), expected_charge, atol=1e-5, rtol=0):
                    raise ValueError(f"Total charge {charges.sum():.8f} does not match expected_charge={expected_charge}.")
        elif expected_charge is not None:
            raise ValueError("expected_charge requires atomic charge data.")
        if write_coeff:
            active_types = set(self._universe.atoms.types)
            for specie in self._all_species:
                if active_types.intersection(specie.get_atom_types()):
                    specie.validate_force_field()

        log_header(logger, "Output")
        logger.info("  >> LAMMPS data file: %s  (style=%s,  coeff=%s)", filename, atom_style, write_coeff)
        system = self._universe.copy()

        if not write_coeff or atom_style == "atomic":
            for attr in ["bonds", "angles", "dihedrals", "impropers"]:
                try:
                    system.del_TopologyAttr(attr)
                except Exception:
                    pass

        if not zero_interactions and write_coeff and atom_style != "atomic":
            for kind in ("angles", "dihedrals", "impropers"):
                zero = {str(t.id) for specie in self._all_species for t in getattr(specie, _TYPE_LISTS[kind])
                        if _zero_force(kind, t.values)}
                group = getattr(system.atoms, kind, [])
                getattr(system, f"delete_{kind}")([item for item in group if str(item.type) in zero])

        bonded = write_coeff and atom_style != "atomic"
        type_map = build_type_map(self._all_species, system, kinds=KINDS if bonded else ("atoms",))

        with DATAWriter(filename, type_map=type_map) as dt:
            dt.write(system.atoms, atom_style=atom_style)

        if write_coeff:
            temp_file = None
            try:
                with tempfile.NamedTemporaryFile(mode="w", prefix=".mdinterface-", suffix=".lammps",
                                                 dir=Path(filename).resolve().parent, delete=False) as tfile:
                    temp_file = Path(tfile.name)
                    with open(filename, "r") as ffile:
                        for fl in ffile:
                            if fl.startswith("Atoms"):
                                write_lammps_coefficients(system, type_map, fout=tfile)
                            tfile.write(fl)
                shutil.copymode(filename, temp_file)
                temp_file.replace(filename)
            finally:
                if temp_file is not None:
                    temp_file.unlink(missing_ok=True)

        if metadata is not None:
            from mdinterface.io.structure_metadata import lammps_metadata

            description = lammps_metadata(filename, system, atom_style, provenance.version(), type_map)
            Path(metadata).write_text(json.dumps(description, indent=2, allow_nan=False) + "\n")

        try:
            nbonds = len(system.atoms.bonds)
        except Exception:
            nbonds = 0
        logger.info("  >> Written: %d atoms,  %d bonds", len(system.atoms), nbonds)
        return

    def write_gromacs(
        self,
        prefix: str = "system",
        outdir: str = ".",
        system_name: str = "MD System",
    ) -> None:
        """
        Write GROMACS input files for the assembled system.

        Produces (all written to *outdir*):

        - ``{prefix}.gro`` - atomic coordinates and box vectors.
        - ``{resname}.itp`` - per-species include topology (one per unique
          species), with ``[ moleculetype ]``, ``[ atoms ]``,
          ``[ bonds ]``, ``[ pairs ]``, ``[ angles ]``, and ``[ dihedrals ]`` sections.
        - ``{prefix}.top`` - system topology that defines shared atom types, includes the ITP files, and
          lists molecule counts matching the GRO file.

        Parameters
        ----------
        prefix : str
            Base name for the ``.gro`` and ``.top`` files. Default ``"system"``.
        outdir : str
            Directory in which all files are written. Created if it does not
            exist. Default ``"."`` (current working directory).
        system_name : str
            Title written in the ``[ system ]`` section of the ``.top`` file.

        Raises
        ------
        RuntimeError
            If called before :meth:`build`.

        ValueError
            If parameters are incomplete or unsupported, species names collide
            with different definitions, or assembled residues do not match.

        .. warning::
            Experimental export for harmonic bonds/angles, four-term OPLS
            torsions, CVFF impropers, geometric LJ mixing and 0.5 LJ/Coulomb
            1-4 scaling. Constraints and simulation settings are not generated.
        """
        if self._universe is None:
            raise RuntimeError("Call build() before write_gromacs().")

        species, universe = self._gromacs_molecules()
        species = _prepare_species(species, universe)

        import os
        os.makedirs(outdir, exist_ok=True)

        log_header(logger, "Output")
        warn_user("write_gromacs is experimental -- verify output before production use.")

        itp_basenames = []
        for sp in species:
            itp_name = f"{sp.resname}.itp"
            itp_path = os.path.join(outdir, itp_name)
            write_gromacs_itp(sp, filename=itp_path, include_atomtypes=False)
            itp_basenames.append(itp_name)
            logger.info("  >> Species topology: %s", itp_path)

        # -- coordinates (.gro) --------------------------------------------
        gro_file = os.path.join(outdir, f"{prefix}.gro")
        write_gro(self._universe.atoms, gro_file)
        logger.info("  >> Coordinates:      %s  (%d atoms)", gro_file, len(self._universe.atoms))

        # -- system topology (.top) ----------------------------------------
        top_file = os.path.join(outdir, f"{prefix}.top")
        write_gromacs_top(universe, itp_basenames,
                          filename=top_file, system_name=system_name, species=species)
        logger.info("  >> System topology:  %s", top_file)

    def _gromacs_molecules(self):
        """Species and universe for GROMACS: each slab layer is one molecule of its tiled slab."""
        if getattr(self, "_layer_residues", None) is None:
            return self._all_species, self._universe
        layers = [layer for layer, _ in self._layer_residues if isinstance(layer, SlabCompartment)]
        species = [sp for sp in self._all_species if not any(sp is layer.species for layer in self._layers
                                                               if isinstance(layer, SlabCompartment))]
        shared = Counter(layer.species.resname for layer in layers)
        slab_layers = [layer for layer in self._layers if isinstance(layer, SlabCompartment)]
        universe = self._universe.copy()
        resnames = universe.residues.resnames.copy()
        start = 0
        for layer, count in self._layer_residues:
            if isinstance(layer, SlabCompartment):
                slab = layer._slab.copy()
                if shared[slab.resname] > 1:
                    slab.resname = f"{slab.resname}_s{next(i for i, other in enumerate(slab_layers) if other is layer)}"
                resnames[start:start + count] = slab.resname
                species.append(slab)
            start += count
        universe.residues.resnames = resnames
        return species, universe

    def to_ase(self) -> ase.Atoms:
        """
        Convert the assembled system to an ``ase.Atoms`` object.

        Returns
        -------
        ase.Atoms
            The simulation box as an ASE Atoms object with cell and PBC set.

        Raises
        ------
        RuntimeError
            If called before :meth:`build`.
        """
        if self._universe is None:
            raise RuntimeError("Call build() before to_ase().")

        system = self._universe
        positions = system.atoms.positions
        atoms = ase.Atoms(symbols=system.atoms.elements, positions=positions)

        if system.dimensions is not None:
            atoms.set_cell(system.dimensions)
            atoms.set_pbc(True)

        try:
            if system.atoms.charges is not None:
                atoms.set_initial_charges(system.atoms.charges)
        except Exception:
            pass

        return atoms
    
    def to_universe(self):
        return self.universe

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------

    @property
    def universe(self) -> Optional[mda.Universe]:
        """The assembled MDAnalysis Universe (available after build())."""
        return self._universe
    
    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _resolve_xy(self, match_cell):
        """
        Determine the starting XY cell dimensions and match-cell settings.

        Returns
        -------
        xsize, ysize : float
            Starting XY dimensions in Å.
        cell_ref : Specie or None
            Reference species that locks the XY cell, or ``None``.
        do_match : bool
            Whether slab conversion should apply XY scaling.
        """
        cell_ref, do_match = self._resolve_match_cell(match_cell)

        if cell_ref is not None:
            # Pre-fit through make_interface_slab to get *tiled* dimensions.
            # For a polymer (xrep=yrep=1) this is a no-op; for a crystalline
            # slab it tiles to xysize and returns the correct fitted cell.
            prebuilt = any(layer.species is cell_ref and layer.label == "prebuilt" for layer in self._layers
                           if isinstance(layer, SlabCompartment))
            target = _cell_xy(cell_ref) if prebuilt else (self._xsize, self._ysize)
            ref_fitted = make_interface_slab(cell_ref, *target)
            if ref_fitted is not None:
                xsize = np.dot([1, 0, 0], ref_fitted.atoms.cell @ [1, 0, 0])
                ysize = np.dot([0, 1, 0], ref_fitted.atoms.cell @ [0, 1, 0])
            else:
                xsize = cell_ref.atoms.get_cell()[0][0]
                ysize = cell_ref.atoms.get_cell()[1][1]
            logger.info("  >> Reference cell: %s:  %.3f x %.3f Å",
                        getattr(cell_ref, "resname", "?"), xsize, ysize)
            logger.info("  >> All slabs will be stretched to match it")
        else:
            xsize, ysize = self._xsize, self._ysize
            if do_match:
                logger.info("  >> No reference cell: using largest XY slab")

        return xsize, ysize, cell_ref, do_match

    def _fit_slabs(self, xsize: float, ysize: float, cell_ref) -> Tuple[float, float]:
        """
        First pass: tile every slab layer and finalise the XY cell size.

        Tiled slabs are cached in ``layer["_slab"]``.  When no *cell_ref* is
        set, *xsize*/*ysize* grow to accommodate the largest slab footprint.

        Returns
        -------
        xsize, ysize : float
            Final XY dimensions in Å.
        """
        slab_layers = [l for l in self._layers if isinstance(l, SlabCompartment)]
        if slab_layers:
            log_subheader(logger, "Slab tiling")

        slab_dims = []
        for layer in self._layers:
            if not isinstance(layer, SlabCompartment):
                continue
            prebuilt = layer.label == "prebuilt"
            target = _cell_xy(layer.species) if prebuilt else (xsize, ysize)
            tslab = make_interface_slab(layer.species, *target, layers=layer.nlayers, center=not prebuilt)
            layer._slab = tslab
            if tslab is None:
                continue
            if prebuilt and len(tslab.atoms) != layer.nlayers * len(layer.species.atoms):
                raise ValueError(f"The prebuilt layer {layer.species.resname} has a sheared XY cell; "
                                 "give it an orthogonal cell, or tile it with add_slab().")
            xi = np.dot([1, 0, 0], tslab.atoms.cell @ [1, 0, 0])
            yi = np.dot([0, 1, 0], tslab.atoms.cell @ [0, 1, 0])
            zi = np.dot([0, 0, 1], tslab.atoms.cell @ [0, 0, 1])
            slab_dims.append((xi, yi))
            layer._native_xy = (xi, yi)
            logger.info("  >> %s:  %.3f x %.3f x %.3f Å,  %d atoms",
                        getattr(layer.species, "resname", "?"),
                        xi, yi, zi, len(tslab.atoms))

        if slab_dims:
            if cell_ref is None:
                # Cell XY is defined by the largest fitted slab, not the
                # requested xysize (which was only used as a tiling target).
                xsize = max(d[0] for d in slab_dims)
                ysize = max(d[1] for d in slab_dims)
            logger.info("  >> Final XY size: %.3f x %.3f Å", xsize, ysize)
            self._check_xy_mismatch(slab_dims, xsize, ysize)

        return xsize, ysize

    def _stack_layers(
        self,
        xsize: float,
        ysize: float,
        padding: float,
        layered: bool,
        do_match: bool,
    ) -> Tuple[mda.Universe, float, float]:
        """
        Second pass: assemble all layers into a single Universe.

        Returns
        -------
        system : mda.Universe
        zdim : float
            Total Z height in Å (excluding final cell padding).
        first_layer_zdim : float
            Z height after the first layer only, used for centering.
        """
        system = None
        zdim = 0.0
        first_layer_zdim = 0.0
        n_layers = len(self._layers)
        self._layer_residues = []

        for ii, layer in enumerate(self._layers):
            tag = f"[{ii + 1}/{n_layers}]"

            if isinstance(layer, SlabCompartment):
                name  = getattr(layer.species, "resname", "?")
                log_subheader(logger, f"Layer {tag}")
                logger.info("  >> %s: %s,  %d layer(s)", layer.label, name, layer.nlayers)
                slab_u = layer.build(xsize, ysize, layered=layered, do_match=do_match)
                if slab_u is None:
                    continue
                self._layer_residues.append((layer, len(slab_u.residues)))
                zdim_before = zdim
                system, zdim = add_component(system, slab_u, zdim, padding=padding)
                sx, sy, sz = slab_u.dimensions[:3]
                native_xi, native_yi = layer._native_xy or (sx, sy)
                layer_zdim = zdim - zdim_before
                stretched = (do_match and not
                             (np.isclose(native_xi, sx, rtol=1e-2) and
                              np.isclose(native_yi, sy, rtol=1e-2)))
                extras = ([f"native XY: {native_xi:.3f} x {native_yi:.3f} Å"]
                          if stretched else [])
                _log_layer_result(len(slab_u.atoms), (sx, sy, sz),
                                  zdim, layer_zdim, extra_lines=extras)

            elif isinstance(layer, SolventCompartment):
                solv_names = " + ".join(
                    getattr(s, "resname", "?") for s in layer.solvent
                ) or "ions"
                log_subheader(logger, f"Layer {tag}")
                logger.info("  >> solvent: %s", solv_names)
                if layer.density is not None:
                    logger.info("  >> density: %.2f g/cm³", layer.density)
                solv_box = layer.build(xsize, ysize)
                if solv_box is not None:
                    self._layer_residues.append((layer, len(solv_box.residues)))
                    zdim_before = zdim
                    system, zdim = add_component(system, solv_box, zdim, padding=padding)
                    layer_zdim = zdim - zdim_before
                    svx, svy, svz = solv_box.dimensions[:3]
                    mol_counts = Counter(res.resname for res in solv_box.residues)
                    # one line listing every species (solvent + solute) with counts
                    all_sp = list(layer.solvent) + list(layer.solute)
                    mol_line = ",  ".join(
                        f"{getattr(s, 'resname', '?')} ({mol_counts.get(getattr(s, 'resname', '?'), 0)} mol)"
                        for s in all_sp
                    )
                    if mol_line:
                        logger.info("  >> %s", mol_line)
                    _log_layer_result(len(solv_box.atoms), (svx, svy, svz),
                                      zdim, layer_zdim)
                else:
                    warn_user(f"Solvent layer {ii + 1} ({solv_names}) holds no molecules and adds no thickness; "
                              "use add_vacuum() for an empty gap.")
                    system, zdim = add_component(system, solv_box, zdim, padding=padding)

            elif isinstance(layer, VacuumCompartment):
                layer_zdim = layer.zdim
                zdim += layer_zdim
                log_subheader(logger, f"Layer {tag}")
                logger.info("  >> vacuum: %.1f Å", layer_zdim)
                _log_layer_result(None, None, zdim, layer_zdim)

            if ii == 0:
                first_layer_zdim = zdim

        return system, zdim, first_layer_zdim

    @staticmethod
    def _resolve_match_cell(match_cell):
        """
        Parse the *match_cell* parameter used in :meth:`build`.

        Returns
        -------
        cell_ref : Specie or None
            The reference species whose XY cell locks *xsize/ysize*, or
            ``None`` when a plain bool was supplied.
        do_match : bool
            Whether ``to_universe`` should apply XY scaling.
        """
        if match_cell is False or match_cell is True:
            return None, bool(match_cell)
        return match_cell, True

    @staticmethod
    def _validate_xysize(
        xysize: Union[List[float], Tuple[float, float]]
    ) -> Tuple[float, float]:
        if not isinstance(xysize, (list, tuple, np.ndarray)):
            raise TypeError(
                f"xysize must be a list, tuple, or numpy array, "
                f"got {type(xysize).__name__}."
            )
        if len(xysize) != 2:
            raise ValueError(
                f"xysize must have exactly 2 elements [x, y], "
                f"got {len(xysize)}: {xysize}."
            )
        try:
            xsize, ysize = float(xysize[0]), float(xysize[1])
        except (ValueError, TypeError) as e:
            raise ValueError(f"xysize elements must be numeric: {e}") from e
        if xsize <= 0 or ysize <= 0:
            raise ValueError(
                f"xysize values must be positive, got [{xsize}, {ysize}]."
            )
        return xsize, ysize

    def _check_xy_mismatch(
        self, slab_dims: list, xsize: float, ysize: float
    ) -> None:
        """Warn if slabs have inconsistent XY sizes or differ much from requested."""
        threshold = 0.1   # 10 % relative difference triggers a warning

        # Check consistency across slabs.
        if len(slab_dims) > 1:
            xs = [d[0] for d in slab_dims]
            ys = [d[1] for d in slab_dims]
            x_spread = (max(xs) - min(xs)) / xsize
            y_spread = (max(ys) - min(ys)) / ysize
            if x_spread > threshold or y_spread > threshold:
                warn_user(
                    "Slab XY dimensions are inconsistent: "
                    f"x range [{min(xs):.2f} – {max(xs):.2f} Å], y range [{min(ys):.2f} – {max(ys):.2f} Å]. "
                    "Consider using match_cell=True in build()."
                )

        # Check against original requested xysize.
        req_x, req_y = self._xsize, self._ysize
        dx = abs(xsize - req_x) / req_x
        dy = abs(ysize - req_y) / req_y
        if dx > threshold or dy > threshold:
            warn_user(
                f"Actual cell size ({xsize:.2f} × {ysize:.2f} Å) differs from requested "
                f"({req_x:.2f} × {req_y:.2f} Å) by {dx * 100:.1f}% / {dy * 100:.1f}%. "
                "The slab periodicity determines the final XY size."
            )

    @staticmethod
    def _apply_stack_axis(
        system: mda.Universe,
        xsize: float,
        ysize: float,
        zdim: float,
        stack_axis: str,
    ):
        """
        Permute atomic coordinates so that the stacking direction is *stack_axis*.

        Assembly always builds along Z.  This method applies a lossless
        rotation, which keeps the handedness of chiral molecules, and updates
        the cell dimensions accordingly:

        - ``"x"`` : (x, y, z) → (z, y, xsize - x)  |  cell [zdim, ysize, xsize]
        - ``"y"`` : (x, y, z) → (x, z, ysize - y)  |  cell [xsize, zdim, ysize]

        Returns the updated (system, new_xsize, new_ysize).
        """
        pos = system.atoms.positions
        if stack_axis == "x":
            system.atoms.positions = np.column_stack([pos[:, 2], pos[:, 1], xsize - pos[:, 0]])
            system.dimensions = [zdim, ysize, xsize, 90, 90, 90]
            new_xsize, new_ysize = zdim, ysize
        else:  # "y"
            system.atoms.positions = np.column_stack([pos[:, 0], pos[:, 2], ysize - pos[:, 1]])
            system.dimensions = [xsize, zdim, ysize, 90, 90, 90]
            new_xsize, new_ysize = xsize, zdim
        logger.info("  >> axis permuted Z -> %s", stack_axis.upper())
        return system, new_xsize, new_ysize

    def _register(self, *species: Any, keys: Optional[List[Any]] = None) -> None:
        """Add species to the registry, rejecting a name used by a different species definition."""
        species = [sp for sp in species if sp is not None]
        if keys is None:
            keys = [sp._definition_key() for sp in species]
        definitions = dict(self._definitions)
        for sp, key in zip(species, keys):
            if definitions.setdefault(sp.resname, key) != key:
                raise ValueError(
                    f"Species name {sp.resname!r} is already used by a different species in this "
                    "SimCell. Give each distinct species its own name, e.g. Specie(..., name='ETOH')."
                )
        self._definitions = definitions
        for sp in species:
            if not any(s is sp for s in self._all_species):
                self._all_species.append(sp)

    @staticmethod
    def _copy_filled_region(fr: FilledRegion) -> FilledRegion:
        """Deep-copy a FilledRegion's species and nested regions (region geometry is immutable, shared as-is)."""
        if fr.solvent is None:
            solvent_copy = None
        elif isinstance(fr.solvent, (list, tuple)):
            solvent_copy = [s.copy() for s in fr.solvent]
        else:
            solvent_copy = fr.solvent.copy()
        solute_copy = [sp.copy() for sp in fr.solute] if fr.solute else None
        return FilledRegion(
            region=fr.region,
            solvent=solvent_copy,
            solute=solute_copy,
            nsolute=fr.nsolute,
            density=fr.density,
            nsolvent=fr.nsolvent,
            concentration=fr.concentration,
            conmodel=fr.conmodel,
            ratio=fr.ratio,
            regions=[SimCell._copy_filled_region(child) for child in fr.regions],
        )

    def _update_topology_indexes(self) -> None:
        n_species = len(self._all_species)
        nitems: dict = {
            "_btype": [],
            "_atype": [],
            "_dtype": [],
            "_itype": [],
        }
        for attribute in nitems:
            for specie in self._all_species:
                for attr in specie.__getattribute__(attribute):
                    if attr.id not in nitems[attribute]:
                        nitems[attribute].append(attr.id)
                    else:
                        idx = find_smallest_missing(nitems[attribute], start=1)
                        attr._assign(id=idx)
                        nitems[attribute].append(attr.id)

        # Sort atom types alphabetically by extended label.
        atom_types = []
        for specie in self._all_species:
            atom_types.extend([stype.extended_label for stype in specie._stype])
        atom_types.sort()

        for specie in self._all_species:
            for stype in specie._stype:
                idx = np.argwhere(stype.extended_label == np.array(atom_types))[0][0]
                stype._assign(id=idx + 1)

        logger.debug(
            "  >> %d species,  %d atom types,  %d bond,  %d angle,  %d dihedral,  %d improper",
            n_species, len(atom_types), len(nitems["_btype"]),
            len(nitems["_atype"]), len(nitems["_dtype"]), len(nitems["_itype"]),
        )
