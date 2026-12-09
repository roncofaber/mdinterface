#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Force-field topology data classes: Atom, Bond, Angle, Dihedral, Improper.

These lightweight dataclasses store the per-interaction parameters that are
written to the LAMMPS data file by
:class:`~mdinterface.io.lammpswriter.DATAWriter`.  They are matched against
the molecular graph inside :class:`~mdinterface.core.specie.Specie` to
identify which parameter set applies to each interaction.
"""

import copy
#%%

class Topology(object):
    
    def __init__(self, resname=None, formula=None, topid=None, source_id=None):
        
        self.set_id(topid)
        self.source_id = source_id
        self._formula = formula
        self._resname = resname
        
        return

    @property
    def coefficients(self):
        """Parameters of this type, without the elements it applies to."""
        return tuple(self.values)

    @property
    def definition(self):
        """Hashable description of what is written for this type: class, file type ID, elements and coefficients."""
        return (type(self), self.source_id, min(self.elements, self.elements[::-1]), self.coefficients)

    def __eq__(self, other):
        if not isinstance(other, Topology):
            return NotImplemented
        return self.definition == other.definition

    def __hash__(self):
        return hash(self.definition)
    
    @property
    def id(self):
        return self._id
    
    @property
    def formula(self):
        return self._formula
    
    @property
    def resname(self):
        return self._resname
    
    def set_id(self, value):
        self._id = value
        return
    
    def set_formula(self, value):
        self._formula = value
        
    def set_resname(self, value):
        self._resname = value
        
    def copy(self):
        return copy.deepcopy(self)

#%%

class Atom(Topology):
    def __init__(self, symbol, label=None, eps=None, sig=None,
                 atoid=None, mass=None, source_id=None):
        
        super().__init__(topid=atoid, source_id=source_id)
        
        self.symbol  = symbol
        self.mass = mass
        
        self.eps = eps
        self.sig = sig
        
        if label is None:
            label = symbol

        self.set_label(label)
        
        return
    
    def set_label(self, value):
        self._label = value
        return
    
    @property
    def label(self):
        return self._label
    
    @property
    def extended_label(self):
        return self._label + "_" + self.resname
    
    def __repr__(self):
        return f"{self.__class__.__name__}({self.label}, eps={self.eps}, sig={self.sig})"
    
    @property
    def coefficients(self):
        return (self.symbol, self.eps, self.sig)

    @property
    def definition(self):
        return (type(self), self.source_id, self.coefficients, self.mass)

    def update(self, symbol=None, label=None, eps=None, sig=None):
        """Update atom properties based on provided values."""
        if symbol is not None:
            self.symbol = symbol
        
        if label is not None:
            self.set_label(label)
        
        if eps is not None:
            self.eps = eps
        
        if sig is not None:
            self.sig = sig

        return

#%%

class Bond(Topology):
    def __init__(self, a1, a2, kr=None, r0=None, source_id=None):
        super().__init__(source_id=source_id)
        self._a1 = a1
        self._a2 = a2
        self.kr = kr
        self.r0 = r0

    @property
    def symbols(self):
        return self._a1, self._a2

    def __repr__(self):
        return f"{self.__class__.__name__}({'-'.join(self.symbols)}, kr={self.kr}, r0={self.r0})"
    
    @property
    def elements(self):
        return self._a1.split('_')[0], self._a2.split('_')[0]

    @property
    def values(self):
        return self.kr, self.r0
    
    def __bool__(self):
        return any([bool(val) for val in self.values])

    def update(self, a1=None, a2=None, kr=None, r0=None):
        """Update bond properties based on provided values."""
        if a1 is not None:
            self._a1 = a1
        
        if a2 is not None:
            self._a2 = a2
        
        if kr is not None:
            self.kr = kr
        
        if r0 is not None:
            self.r0 = r0

        return
    
    def __eq_strict__(self, other):
        return (self.kr == other.kr and self.r0 == other.r0 and
                (self.symbols == other.symbols or self.symbols == other.symbols[::-1]))


class Angle(Topology):
    def __init__(self, a1, a2, a3, kr=None, theta0=None, source_id=None):
        super().__init__(source_id=source_id)
        self._a1 = a1
        self._a2 = a2
        self._a3 = a3
        self.kr = kr
        self.theta0 = theta0

    @property
    def symbols(self):
        return self._a1, self._a2, self._a3
    
    @property
    def elements(self):
        return self._a1.split('_')[0], self._a2.split('_')[0], self._a3.split('_')[0]
    
    @property
    def values(self):
        return self.kr, self.theta0
    
    def __repr__(self):
        return f"{self.__class__.__name__}({'-'.join(self.symbols)}, kr={self.kr}, theta0={self.theta0})"

    def __eq_strict__(self, other):
        return (self.kr == other.kr and self.theta0 == other.theta0 and
                (self.symbols == other.symbols or self.symbols == other.symbols[::-1]))

    def __bool__(self):
        return any([bool(val) for val in self.values])

    def update(self, a1=None, a2=None, a3=None, kr=None, theta0=None):
        """Update angle properties based on provided values."""
        if a1 is not None:
            self._a1 = a1
        
        if a2 is not None:
            self._a2 = a2
        
        if a3 is not None:
            self._a3 = a3
        
        if kr is not None:
            self.kr = kr
        
        if theta0 is not None:
            self.theta0 = theta0

        return


class Dihedral(Topology):
    def __init__(self, a1, a2, a3, a4, A1=None, A2=None, A3=None, A4=None, A5=None, source_id=None):
        super().__init__(source_id=source_id)
        self._a1 = a1
        self._a2 = a2
        self._a3 = a3
        self._a4 = a4
        self._values = [A1, A2, A3, A4, A5]

    @property
    def symbols(self):
        return self._a1, self._a2, self._a3, self._a4

    @property
    def values(self):
        return self._values
    
    @property
    def elements(self):
        return self._a1.split('_')[0], self._a2.split('_')[0],\
            self._a3.split('_')[0], self._a4.split('_')[0]

    def __repr__(self):
        symbols = '-'.join(self.symbols)
        values = '|'.join([str(ii) for ii in self._values])
        return f"{self.__class__.__name__}({symbols}, A={values})"

    def __eq_strict__(self, other):
        return (self.values == other.values and
                (self.symbols == other.symbols or self.symbols == other.symbols[::-1]))

    def write(self, fout, idx=None):
        atype = "{}-{}-{}-{}".format(*self.symbols)
        if self._values[-1] is not None:
            value = "{:>7.4f}  {:>7.4f}  {:>7.4f}  {:>7.4f}  {:>7.4f}".format(*self.values)
        else:
            value = "{:>7.4f}  {:>7.4f}  {:>7.4f}  {:>7.4f}".format(*self.values[:-1])
        fout.write("{:>5}    {}  #  {:<8} | {}\n".format(
            idx if idx is not None else self.id, value, atype, self.resname))
        
    def __bool__(self):
        return any([bool(val) for val in self.values])

    def update(self, a1=None, a2=None, a3=None, a4=None, A1=None, A2=None, A3=None, A4=None, A5=None):
        """Update dihedral properties based on provided values."""
        if a1 is not None:
            self._a1 = a1
        
        if a2 is not None:
            self._a2 = a2

        if a3 is not None:
            self._a3 = a3
        
        if a4 is not None:
            self._a4 = a4
        
        if A1 is not None:
            self._values[0] = A1

        if A2 is not None:
            self._values[1] = A2

        if A3 is not None:
            self._values[2] = A3

        if A4 is not None:
            self._values[3] = A4

        if A5 is not None:
            self._values[4] = A5

        return


class Improper(Topology):
    def __init__(self, a1, a2="x", a3="x", a4="x", K=None, d=None, n=None, source_id=None):
        super().__init__(source_id=source_id)
        self._a1 = a1
        self._a2 = a2
        self._a3 = a3
        self._a4 = a4
        self._K = K
        
        assert d in [1, -1], "Wrong 'd' value"
        self._d = d
        
        assert n in [0, 1, 2, 3, 4, 5, 6], "Wrong 'n' value"
        self._n = n

    @property
    def symbols(self):
        return self._a1, self._a2, self._a3, self._a4

    @property
    def values(self):
        return self._K, self._d, self._n
    
    def __repr__(self):
        symbols = '-'.join(self.symbols)
        values = '|'.join([str(ii) for ii in self.values])
        return f"{self.__class__.__name__}({symbols}, K,d,n={values})"

    @property
    def definition(self):
        return (type(self), self.source_id, self._a1.split('_')[0], self.coefficients)

    def __eq_strict__(self, other):
        return self.values == other.values and self.symbols == other.symbols

    def __bool__(self):
        return any([bool(val) for val in self.values])

    def update(self, a1=None, a2=None, a3=None, a4=None, K=None, d=None, n=None):
        """Update improper properties based on provided values."""
        if a1 is not None:
            self._a1 = a1
        
        if a2 is not None:
            self._a2 = a2

        if a3 is not None:
            self._a3 = a3
        
        if a4 is not None:
            self._a4 = a4
        
        if K is not None:
            self._K = K

        if d in [1, -1]:
            self._d = d  # Ensure valid assignment as specified during initialization

        if n in [0, 1, 2, 3, 4, 5, 6]:
            self._n = n  # Ensure valid assignment as specified during initialization

        return