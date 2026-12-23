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

class Topology:
    """Immutable base of the topology types: build a changed copy with :meth:`replace`."""

    _fields = ()

    def __init__(self, resname=None, formula=None, topid=None, source_id=None):
        self.__dict__.update(_id=topid, source_id=source_id, _formula=formula, _resname=resname)

    def __setattr__(self, name, value):
        raise AttributeError(f"{type(self).__name__} is immutable: use replace() to build a changed copy.")

    def __delattr__(self, name):
        raise AttributeError(f"{type(self).__name__} is immutable: use replace() to build a changed copy.")

    def update(self, *args, **kwargs):
        raise TypeError(f"{type(self).__name__} is immutable: use replace() to build a changed copy, "
                        "or Specie.update_type() to change a species' type.")

    def set_label(self, *args, **kwargs):
        raise TypeError(f"{type(self).__name__} is immutable: use replace(label=...) to build a relabeled copy, "
                        "or Specie.set_label() to rename a species' type.")

    def _field_values(self):
        return {name: getattr(self, name) for name in self._fields}

    def replace(self, **changes):
        """Return a copy with the given fields changed, keeping ``id``, ``resname`` and ``formula``."""
        fields = self._field_values()
        unknown = sorted(changes.keys() - fields.keys())
        if unknown:
            raise TypeError(f"{type(self).__name__} has no field {', '.join(unknown)}; fields: {', '.join(fields)}.")
        new = type(self)(**{**fields, **changes})
        new._assign(id=self._id, resname=self._resname, formula=self._formula)
        return new

    def _assign(self, **values):
        """Set the output bookkeeping fields ``id``, ``resname`` and ``formula``."""
        for name, value in values.items():
            if name not in ("id", "resname", "formula"):
                raise TypeError(f"_assign() sets id, resname or formula, not {name}.")
            self.__dict__[f"_{name}"] = value

    @property
    def coefficients(self):
        """Parameters of this type, without the elements it applies to."""
        return tuple(self.values)

    @property
    def definition(self):
        """Hashable description of what is written for this type: class, file type ID, elements and coefficients."""
        cached = self.__dict__.get("_definition")
        if cached is None:
            cached = self._definition()
            self.__dict__["_definition"] = cached
        return cached

    def _definition(self):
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

    def copy(self):
        return copy.deepcopy(self)

    def __deepcopy__(self, memo):
        new = object.__new__(type(self))
        new.__dict__.update(self.__dict__)
        return new

    def __bool__(self):
        return any(bool(val) for val in self.values)

#%%

class Atom(Topology):
    _fields = ("symbol", "label", "eps", "sig", "mass", "source_id")

    def __init__(self, symbol, label=None, eps=None, sig=None,
                 atoid=None, mass=None, source_id=None):
        self.__dict__.update(_id=atoid, source_id=source_id, _formula=None, _resname=None,
                             symbol=symbol, mass=mass, eps=eps, sig=sig,
                             _label=symbol if label is None else label)

    def __bool__(self):
        return True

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

    def _definition(self):
        return (type(self), self.source_id, self.coefficients, self.mass)

#%%

class _Interaction(Topology):

    @property
    def symbols(self):
        return self._symbols

    @property
    def elements(self):
        return tuple(symbol.split('_')[0] for symbol in self._symbols)

    a1 = property(lambda self: self._symbols[0])
    a2 = property(lambda self: self._symbols[1])
    a3 = property(lambda self: self._symbols[2])
    a4 = property(lambda self: self._symbols[3])

    def __eq_strict__(self, other):
        return (self.values == other.values and
                (self.symbols == other.symbols or self.symbols == other.symbols[::-1]))


class Bond(_Interaction):
    _fields = ("a1", "a2", "kr", "r0", "source_id")

    def __init__(self, a1, a2, kr=None, r0=None, source_id=None):
        self.__dict__.update(_id=None, source_id=source_id, _formula=None, _resname=None,
                             _symbols=(a1, a2), kr=kr, r0=r0)

    def __repr__(self):
        return f"{self.__class__.__name__}({'-'.join(self.symbols)}, kr={self.kr}, r0={self.r0})"

    @property
    def values(self):
        return self.kr, self.r0


class Angle(_Interaction):
    _fields = ("a1", "a2", "a3", "kr", "theta0", "source_id")

    def __init__(self, a1, a2, a3, kr=None, theta0=None, source_id=None):
        self.__dict__.update(_id=None, source_id=source_id, _formula=None, _resname=None,
                             _symbols=(a1, a2, a3), kr=kr, theta0=theta0)

    def __repr__(self):
        return f"{self.__class__.__name__}({'-'.join(self.symbols)}, kr={self.kr}, theta0={self.theta0})"

    @property
    def values(self):
        return self.kr, self.theta0


class Dihedral(_Interaction):
    _fields = ("a1", "a2", "a3", "a4", "A1", "A2", "A3", "A4", "A5", "source_id")

    def __init__(self, a1, a2, a3, a4, A1=None, A2=None, A3=None, A4=None, A5=None, source_id=None):
        self.__dict__.update(_id=None, source_id=source_id, _formula=None, _resname=None,
                             _symbols=(a1, a2, a3, a4), _values=(A1, A2, A3, A4, A5))

    def _field_values(self):
        return {**dict(zip(("a1", "a2", "a3", "a4"), self.symbols)),
                **dict(zip(("A1", "A2", "A3", "A4", "A5"), self._values)), "source_id": self.source_id}

    @property
    def values(self):
        return self._values

    def __repr__(self):
        values = '|'.join(str(value) for value in self._values)
        return f"{self.__class__.__name__}({'-'.join(self.symbols)}, A={values})"

    def write(self, fout, idx=None):
        atype = "{}-{}-{}-{}".format(*self.symbols)
        if self._values[-1] is not None:
            value = "{:>7.4f}  {:>7.4f}  {:>7.4f}  {:>7.4f}  {:>7.4f}".format(*self.values)
        else:
            value = "{:>7.4f}  {:>7.4f}  {:>7.4f}  {:>7.4f}".format(*self.values[:-1])
        fout.write("{:>5}    {}  #  {:<8} | {}\n".format(
            idx if idx is not None else self.id, value, atype, self.resname))


class Improper(_Interaction):
    _fields = ("a1", "a2", "a3", "a4", "K", "d", "n", "source_id")

    def __init__(self, a1, a2="x", a3="x", a4="x", K=None, d=None, n=None, source_id=None):
        assert d in [1, -1], "Wrong 'd' value"
        assert n in [0, 1, 2, 3, 4, 5, 6], "Wrong 'n' value"
        self.__dict__.update(_id=None, source_id=source_id, _formula=None, _resname=None,
                             _symbols=(a1, a2, a3, a4), K=K, d=d, n=n)

    @property
    def values(self):
        return self.K, self.d, self.n

    def __repr__(self):
        values = '|'.join(str(value) for value in self.values)
        return f"{self.__class__.__name__}({'-'.join(self.symbols)}, K,d,n={values})"

    def _definition(self):
        return (type(self), self.source_id, self.a1.split('_')[0], self.coefficients)

    def __eq_strict__(self, other):
        return self.values == other.values and self.symbols == other.symbols
