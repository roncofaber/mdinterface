#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Optional integrations with third-party tools.

Exposes wrappers for LigParGen (OPLS-AA parameters), Open Babel (charge
models), PySCF/gpu4pyscf (RESP charges), ASE optimisers (structure
relaxation and Langevin MD with any ASE calculator).  Missing optional dependencies are handled
gracefully at import time.
"""

from .ligpargen import LigParGenError, run_ligpargen, refine_large_specie_topology
from .obabel import run_OBChargeModel
from .pyscf import calculate_RESP_charges
from .optimization import relax_structure


def run_aimd(*args, **kwargs):
    """Run Langevin MD; see :func:`mdinterface.externals.aimd.run_aimd`."""
    from .aimd import run_aimd as _run_aimd

    return _run_aimd(*args, **kwargs)
