#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Langevin molecular dynamics with ASE and any ASE calculator.

@author: roncofaber
"""

import logging

import numpy as np
from ase import units
from ase.io import Trajectory
from ase.md import MDLogger
from ase.md.langevin import Langevin

try:
    from ase.md.velocitydistribution import thermalize_momenta
except ImportError:  # ASE < 3.29
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

    def thermalize_momenta(atoms, temperature_K, rng=None):
        MaxwellBoltzmannDistribution(atoms, temperature_K=temperature_K, rng=rng)

logger = logging.getLogger(__name__)

#%%

def run_aimd(atoms, timestep=0.5, temperature_K=300, friction=0.01, steps=1000,
             trajectory=None, logfile=None, seed=None, **kwargs):
    """
    Run Langevin molecular dynamics with the calculator attached to *atoms*.

    Parameters
    ----------
    atoms : ase.Atoms
        Starting structure, with an ASE calculator attached. It is not modified.
    timestep : float, default 0.5
        Time step in fs.
    temperature_K : float, default 300
        Langevin target temperature in Kelvin; also used for the initial
        Maxwell-Boltzmann velocities.
    friction : float, default 0.01
        Langevin friction coefficient in 1/fs.
    steps : int, default 1000
        Number of time steps.
    trajectory : str, optional
        Path to save the MD trajectory.
    logfile : str, optional
        Path to save the MD log.
    seed : int, optional
        Seed for the initial velocities and the Langevin noise. The same seed
        and inputs reproduce the same trajectory with a deterministic calculator.
    **kwargs
        Additional arguments passed to the Langevin integrator. ``fixcm``
        defaults to False, which ASE recommends because fixing the center of
        mass does not sample the NVT ensemble exactly.

    Returns
    -------
    ase.Atoms
        A copy of *atoms* at the end of the run, with the calculator attached.

    Raises
    ------
    ValueError
        If *atoms* has no calculator.
    """
    if atoms.calc is None:
        raise ValueError("run_aimd needs an ASE calculator attached to atoms (atoms.calc = ...).")

    logger.info("MD: %d atoms,  T=%d K,  dt=%.2f fs,  %d steps  (%.3f ps)",
                len(atoms), temperature_K, timestep, steps, timestep * steps / 1000)

    rng = np.random.default_rng(seed)
    md_atoms = atoms.copy()
    md_atoms.calc = atoms.calc

    thermalize_momenta(md_atoms, temperature_K, rng=rng)
    kwargs.setdefault("fixcm", False)

    dyn = Langevin(
            md_atoms,
            timestep=timestep * units.fs,
            temperature_K=temperature_K,
            friction=friction / units.fs,
            rng=rng,
            **kwargs
            )

    traj = None
    if trajectory:
        traj = Trajectory(trajectory, mode="w", atoms=md_atoms)
        dyn.attach(traj.write, interval=1)
        logger.debug("  >> trajectory -> %s", trajectory)
    if logfile:
        dyn.attach(MDLogger(dyn, md_atoms, logfile, stress=False, peratom=False, mode="w"),
                   interval=1)
        logger.debug("  >> log        -> %s", logfile)

    try:
        dyn.run(steps)
    finally:
        if traj is not None:
            traj.close()
    logger.info("  >> done: %.3f ps simulated", timestep * steps / 1000)

    return md_atoms
