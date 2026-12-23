#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Oct 21 11:23:00 2025

@author: roncofaber
"""

import logging

# ase stuff

logger = logging.getLogger(__name__)

#%%

def get_default_config():
    
    default_pyscfargs = {
        "basis"     : '6-31gs',#'def2-svpd',
        "xc"        : "b3lyp",
        "calc_type" : "UKS",
        "is_gpu"    : True,
        "spin"      : None,
        "charge"    : None,
        }
    
    
    return default_pyscfargs

def make_ase_calc_pyscf(specie, **pyscfargs):
    
    try:
        # pymbxas stuff
        from pymbxas.build.structure import ase_to_mole

        # gpu4pyscf stuff
        from gpu4pyscf.tools.ase_interface import PySCF
    except ImportError:
        raise ImportError("You need to install gpu4pyscf AND pymbxas to run this.")

    from mdinterface.externals.pyscf import make_calculator
    
    # load default values
    pyscf_arguments = get_default_config()

    # update values
    pyscf_arguments.update(pyscfargs)
    logger.info("PySCF calculator: basis=%s,  xc=%s,  type=%s",
                pyscf_arguments.get("basis"), pyscf_arguments.get("xc"),
                pyscf_arguments.get("calc_type"))
    
    if pyscf_arguments["charge"] is None:
        pyscf_arguments["charge"] = specie._tot_charge

    # make pyscf mol
    is_gpu = pyscf_arguments.pop("is_gpu")
    molecule = {key: pyscf_arguments.pop(key) for key in ("basis", "charge", "spin")}
    mol = ase_to_mole(specie.atoms, is_gpu=is_gpu, **molecule)

    mol.cart = True    # PySCF uses spherical basis by default

    # generate pyscf calculator
    mf = make_calculator(mol, is_gpu, **pyscf_arguments)
    
    # return ASE version
    return PySCF(method=mf)
