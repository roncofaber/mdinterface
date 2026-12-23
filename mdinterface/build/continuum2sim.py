#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Convert a continuum concentration profile into discrete ion positions for PACKMOL.

Integrates a spatially-varying concentration curve (e.g. from a DFT-continuum
model or a fit to MD data) over the simulation-box cross-section to compute
how many ions belong in each Z-slice, then returns the bin positions to be
passed as PACKMOL fixed-placement instructions.
"""

import logging

from ase import units
import numpy as np
from scipy import integrate

from mdinterface.utils.logger import warn_user

logger = logging.getLogger(__name__)

#%%
def discretize_concentration(specie, conc_profile, z_coords, volume):
    """
    Z positions of the ions of a continuum concentration profile.

    One ion is placed per unit of the cumulative ion count, where the count
    reaches the middle of that unit (0.5, 1.5, ...).

    Parameters
    ----------
    specie : Specie
        Species to place, named in warnings.
    conc_profile, z_coords : array-like
        Concentration in Molar at each z coordinate in Å.
    volume : sequence of float
        Box dimensions ``[x, y, z]`` in Å.

    Returns
    -------
    list of float
        One z coordinate per ion; the count is the integral rounded to the
        nearest integer.
    """
    xsize, ysize, _ = volume
    per_molar = units.mol / 1e27 * xsize * ysize
    count = integrate.cumulative_trapezoid(conc_profile, z_coords, initial=0) * per_molar
    count = np.maximum.accumulate(count)
    nions = int(np.floor(count[-1] + 0.5))
    if nions == 0 and count[-1] > 0:
        warn_user(f"The conmodel profile of {specie} integrates to {count[-1]:.2g} ions, so none is placed.")
    logger.debug("  >> concentration model: %d ions placed from %d z-points", nions, len(z_coords))
    return np.interp(np.arange(nions) + 0.5, count, z_coords).tolist()
