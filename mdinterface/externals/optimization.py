#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Structure relaxation with ASE optimizers and any ASE calculator

Created on XXX

@author: roncofaber
"""

import logging
import warnings

from ase.optimize import BFGS, LBFGS, FIRE

logger = logging.getLogger(__name__)

#%%

def relax_structure(atoms, optimizer='FIRE', fmax=0.05, steps=200,
                       trajectory=None, logfile=None, **kwargs):
    """
    Relax *atoms* in place with an ASE optimizer and its attached calculator.

    Parameters
    ----------
    atoms : ase.Atoms
        The structure to relax, with an ASE calculator attached.
    optimizer : str, default 'FIRE'
        Optimizer to use ('BFGS', 'LBFGS', 'FIRE')
    fmax : float, default 0.05
        Maximum force threshold for convergence (eV/Å)
    steps : int, default 200
        Maximum number of optimization steps
    trajectory : str, optional
        Path to save optimization trajectory
    logfile : str, optional
        Path to save optimization log
    **kwargs
        Additional arguments passed to the optimizer

    Returns
    -------
    ase.Atoms
        The same *atoms* object, relaxed.

    Warns
    -----
    UserWarning
        If the optimizer does not reach *fmax* within *steps*.
    """

    # Select optimizer
    optimizer_dict = {
        'BFGS': BFGS,
        'LBFGS': LBFGS,
        'FIRE': FIRE
    }

    if optimizer not in optimizer_dict:
        raise ValueError(f"Unknown optimizer: {optimizer}. Available: {list(optimizer_dict.keys())}")
    
    # Initialize optimizer
    opt_class = optimizer_dict[optimizer]
    
    logger.info("Relaxing: %d atoms,  optimizer=%s,  fmax=%.3f eV/Å,  max steps=%d",
                len(atoms), optimizer, fmax, steps)

    dyn = opt_class(atoms, trajectory=trajectory, logfile=logfile, **kwargs)
    converged = dyn.run(fmax, steps)

    if converged:
        logger.info("  >> converged in %d steps", dyn.get_number_of_steps())
    else:
        warnings.warn(f"Relaxation did not converge to fmax={fmax} eV/Å in {steps} steps.",
                      UserWarning, stacklevel=2)

    return atoms

