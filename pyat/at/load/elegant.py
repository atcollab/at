"""Using `Elegant`_ files with PyAT.
==================================

PyAT can read lattice descriptions in Elegant format (.lte files), and can export
lattices in Elegant format.

However, because of intrinsic differences between PyAT and Elegant, some
incompatibilities must be taken into account.

1. Translation losses
---------------------

Multipoles
^^^^^^^^^^^^^^

Elegant thick multipoles are limited to a single multipole order. For AT
:py:class:`.Multipole` elements combining several orders, the lowest order is converted
and higher orders are discarded. AT :py:class:`.ThinMultipole` elements are expanded
to a series of thin ``MULT`` elements with length 0.

Elegant elements absent from AT
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^
Many Elegant elements have no equivalent in AT. They are replaced by
:py:class:`.Marker` or :py:class:`.Drift` elements, depending on their length.

Incompatible attributes
^^^^^^^^^^^^^^^^^^^^^^^^^^^
Some AT element attributes have no Elegant equivalent, and vice versa.

When exporting to an Elegant file:

- the dipole and quadrupole fringe fields, `NumIntSteps` and the PassMethods are
  converted back as listed below for reading. `FringeBendEntrance`,
  `FringeBendExit` = 2, 3, 4 are exported as `EDGE1_EFFECTS`, `EDGE2_EFFECTS` = 1,
- `R1`, `R2`, `T1`, `T2` are discarded,
- `RApertures`, `EApertures` are discarded.

When reading an Elegant file:

- `TILT` is interpreted and converted to `R1` and `R2` attributes,
- `DX`, `DZ` are converted to `T1`and `T2` attributes,
- `N_SLICES`, if specified, is converted to `NumIntSteps`. If not, `NumIntSteps` is
  left to its default value (10).
- PassMethods follow the Elegant integrators: CSBEND, SBEN, RBEN use
  :ref:`ExactCurvilinearBendPass` (``BndMPoleSymplectic4Pass`` with
  `EXPAND_HAMILTONIAN=1`), KQUAD, KSEXT, KOCT, KQUSE and thick MULT use
  ``ExactMultipolePass`` (``StrMPoleSymplectic4Pass`` with `EXPAND_HAMILTONIAN=1`),
  EDRIFT uses ``ExactDriftPass``, EKICKER, EHKICK, EVKICK use
  :ref:`ExactCorrectorPass`,
- CSBEND `EDGE1_EFFECTS`, `EDGE2_EFFECTS` = 0, 1 (default), 4 are converted to
  `FringeBendEntrance`, `FringeBendExit` = 0, 1, 5; `FINT` (default 0.5), `FINT1`,
  `FINT2`, `H1`, `H2` are kept, `K1` ... `K8` go to `PolynomB`,
- KQUAD `EDGE1_EFFECTS`, `EDGE2_EFFECTS` = 2, 3 and the fringe integrals `I0P` ...
  `LAMBDA2M` are converted to `FringeQuadEntrance`, `FringeQuadExit` = 2 and
  `fringeIntM0`, `fringeIntP0` (1 without fringe integrals). `EDGE_EFFECTS` = 1 has no
  effect without fringe integrals,
- unsupported parameters (CSBEND `EDGE_ORDER` > 1, `NONLINEAR=0`, `EXPANSION_ORDER`,
  `FRINGE1K0` ... `FRINGE2K6`, other `EDGE_EFFECTS` values, KQUAD `EDGE_EFFECTS` = 1
  with fringe integrals) give a warning.

2. Usage
--------

Usage Elegant files is similar to :ref:`using MAD-X files <using-mad-x-files>`. The
Elegant RPN calculator is emulated.

3. Functions and classes
------------------------

.. _elegant: https://ops.aps.anl.gov/manuals/elegant_latest/elegant.html#elegantse9.html
"""

from __future__ import annotations

__all__ = ["ElegantParser", "_ElegantExporter", "load_elegant", "save_elegant"]

import functools
from math import sqrt, factorial
from collections.abc import Iterable, Container, Sequence
from pathlib import Path
from typing import ClassVar
import warnings

import numpy as np
from scipy.constants import c as clight

from .allfiles import register_format
from .file_input import ElementDescr, BaseParser, UpperCaseParser
from .file_input import skip_class, ignore_class
from .file_output import Exporter
from ..lattice import (
    Particle,
    Lattice,
    AtWarning,
    elements as elt,
    tilt_elem,
    shift_elem,
)

# noinspection PyProtectedMember
from .madx import sinc, _Line, p_dict, p_list
from . import Rpn

# -------------------
#  Utility functions
# -------------------


def elegant_element(func):
    """Decorator which tilts and shifts the decorated AT element."""

    @functools.wraps(func)
    def wrapper(
        self,
        *args,
        tilt=0.0,
        dx=0.0,
        dy=0.0,
        n_slices=None,
        n_kicks=None,
        **kwargs,
    ):
        if n_kicks is not None:  # Deprecated parameter
            kwargs["NumIntSteps"] = int(n_kicks / 4)
        if n_slices is not None:
            kwargs["NumIntSteps"] = n_slices
        elems = func(self, *args, **kwargs)
        for el in elems:
            if tilt != 0.0:
                tilt_elem(el, tilt)
            if not (dx == 0.0 and dy == 0.0):
                shift_elem(el, dx=dx, dy=dy)
            el.origin = self.origin
        return elems

    return wrapper


def _expanded_pass(params, expand_hamiltonian):
    """Select the multipole PassMethod from EXPAND_HAMILTONIAN."""
    params.setdefault(
        "PassMethod",
        "StrMPoleSymplectic4Pass" if expand_hamiltonian else "ExactMultipolePass",
    )


def _ignored(name, *parameters):
    """Warn about Elegant parameters without AT equivalent."""
    if parameters:
        warnings.warn(
            AtWarning(f"{name}: {', '.join(parameters)} not supported, ignored"),
            stacklevel=3,
        )


def _export_integrator(el, kwargs, expanded_prefix):
    """Export NumIntSteps and the expanded-Hamiltonian PassMethods."""
    num_int_steps = kwargs.pop("NumIntSteps", None)
    if num_int_steps:
        el["N_SLICES"] = num_int_steps
    if kwargs.pop("PassMethod", "").startswith(expanded_prefix):
        el["EXPAND_HAMILTONIAN"] = 1


def _edge_effects(name, edge_effects):
    """AT FringeBend method for an Elegant CSBEND EDGE_EFFECTS value."""
    if edge_effects in (0, 1):
        return edge_effects
    if edge_effects == 4:
        return 5
    _ignored(name, f"EDGE_EFFECTS={edge_effects} (using 1)")
    return 1


# ------------------------------
#  Base class for Elegant elements
# ------------------------------


class _ElegantElement(ElementDescr):
    """Description of MADX elements."""

    str_attr: ClassVar[set[str]] = {"filename", "group", "mode", "insert_from"}


# ------------------------------
#  Elegant classes
# ------------------------------


# noinspection PyPep8Naming
class DRIF(_ElegantElement):
    @elegant_element
    def to_at(self, l=0.0, **params):  # noqa: E741
        return [elt.Drift(self.name, l, **params)]


# noinspection PyPep8Naming
class EDRIFT(DRIF):
    @elegant_element
    def to_at(self, l=0.0, **params):  # noqa: E741
        return [elt.Drift(self.name, l, PassMethod="ExactDriftPass", **params)]


# noinspection PyPep8Naming
class MARK(_ElegantElement):
    at2mad: ClassVar[dict[str, str]] = {}

    @elegant_element
    def to_at(self, **params):
        return [elt.Marker(self.name, **params)]


# noinspection PyPep8Naming
class KQUAD(_ElegantElement):
    @elegant_element
    def to_at(
        self,
        l,  # noqa: E741
        k1=0.0,
        edge1_effects=0,
        edge2_effects=0,
        i0m=0.0,
        i1m=0.0,
        i2m=0.0,
        i3m=0.0,
        lambda2m=0.0,
        i0p=0.0,
        i1p=0.0,
        i2p=0.0,
        i3p=0.0,
        lambda2p=0.0,
        expand_hamiltonian=0,
        **params,
    ):
        fringe_int_m = np.array([i0m, i1m, i2m, i3m, lambda2m], dtype=float)
        fringe_int_p = np.array([i0p, i1p, i2p, i3p, lambda2p], dtype=float)
        soft_edge = np.any(fringe_int_m != 0.0) or np.any(fringe_int_p != 0.0)
        if soft_edge:
            params.update(fringeIntM0=fringe_int_m, fringeIntP0=fringe_int_p)
        for edge_effects, key in (
            (edge1_effects, "FringeQuadEntrance"),
            (edge2_effects, "FringeQuadExit"),
        ):
            if edge_effects == 1 and soft_edge:
                _ignored(self.name, "EDGE_EFFECTS=1 (using FringeQuad 2)")
            if edge_effects > 1 or (edge_effects == 1 and soft_edge):
                params[key] = 2 if soft_edge else 1
        _expanded_pass(params, expand_hamiltonian)
        return [elt.Quadrupole(self.name, l, k1, **params)]

    @classmethod
    def from_at(cls, kwargs):
        el = super().from_at(kwargs)
        el.update(p_dict(["", "K1"], kwargs.pop("PolynomB", ())))
        fringe_int_m = kwargs.pop("fringeIntM0", None)
        fringe_int_p = kwargs.pop("fringeIntP0", None)
        for key, elegant_key in (
            ("FringeQuadEntrance", "EDGE1_EFFECTS"),
            ("FringeQuadExit", "EDGE2_EFFECTS"),
        ):
            if kwargs.pop(key, 0):
                el[elegant_key] = 2
        if el.get("EDGE1_EFFECTS") or el.get("EDGE2_EFFECTS"):
            names = ["I0", "I1", "I2", "I3", "LAMBDA2"]
            for suffix, values in (("M", fringe_int_m), ("P", fringe_int_p)):
                if values is not None:
                    el.update(
                        (n + suffix, v) for n, v in zip(names, values, strict=True) if v
                    )
        _export_integrator(el, kwargs, "StrMPole")
        return el


# noinspection PyPep8Naming
class KSEXT(_ElegantElement):
    @elegant_element
    def to_at(self, l, k2=0.0, expand_hamiltonian=0, **params):  # noqa: E741
        _expanded_pass(params, expand_hamiltonian)
        return [elt.Sextupole(self.name, l, k2 / 2.0, **params)]

    @classmethod
    def from_at(cls, kwargs):
        el = super().from_at(kwargs)
        el.update(p_dict(["", "K1", "K2"], kwargs.pop("PolynomB", ())))
        _export_integrator(el, kwargs, "StrMPole")
        return el


# noinspection PyPep8Naming
class KQUSE(_ElegantElement):
    @elegant_element
    def to_at(self, l, k1=0.0, k2=0.0, expand_hamiltonian=0, **params):  # noqa: E741
        poly_b = [0.0, k1, k2 / 2.0]
        _expanded_pass(params, expand_hamiltonian)
        return [elt.Multipole(self.name, l, [], poly_b, **params)]


# noinspection PyPep8Naming
class KOCT(_ElegantElement):
    @elegant_element
    def to_at(self, l, k3=0.0, expand_hamiltonian=0, **params):  # noqa: E741
        _expanded_pass(params, expand_hamiltonian)
        return [elt.Octupole(self.name, l, k3 / 6.0, **params)]

    @classmethod
    def from_at(cls, kwargs):
        el = super().from_at(kwargs)
        el.update(p_dict(["", "", "", "K3"], kwargs.pop("PolynomB", ())))
        _export_integrator(el, kwargs, "StrMPole")
        return el


class MULT(_ElegantElement):
    at2mad: ClassVar[dict[str, str]] = {"Length": "L", "Order": "ORDER", "Value": "KNL"}

    @elegant_element
    def to_at(
        self, l=0, knl=0.0, order=1, expand_hamiltonian=0, **params  # noqa: E741
    ):
        poly_a = np.zeros(order + 1)
        poly_b = np.zeros(order + 1)
        if l == 0.0:
            poly_b[order] = knl / factorial(order)
            return [elt.ThinMultipole(self.name, poly_a, poly_b, **params)]
        else:
            poly_b[order] = knl / factorial(order) / l
            _expanded_pass(params, expand_hamiltonian)
            return [elt.Multipole(self.name, l, poly_a, poly_b, **params)]


# noinspection PyPep8Naming
class CSBEND(_ElegantElement):
    at2mad: ClassVar[dict[str, str]] = {
        "Length": "L",
        "BendingAngle": "ANGLE",
        "EntranceAngle": "E1",
        "ExitAngle": "E2",
    }

    @elegant_element
    def to_at(
        self,
        l,  # noqa: E741
        angle,
        e1=0.0,
        e2=0.0,
        k1=0.0,
        k2=0.0,
        k3=0.0,
        k4=0.0,
        k5=0.0,
        k6=0.0,
        k7=0.0,
        k8=0.0,
        hgap=None,
        fint=0.5,
        fint1=-1.0,
        fint2=-1.0,
        h1=0.0,
        h2=0.0,
        edge1_effects=1,
        edge2_effects=1,
        edge_order=1,
        nonlinear=1,
        expansion_order=0,
        expand_hamiltonian=0,
        **params,
    ):
        lindberg_integrals = [
            k for k in params if k.startswith(("fringe1k", "fringe2k"))
        ]
        _ignored(
            self.name,
            *[k.upper() for k in lindberg_integrals if params.pop(k) != 0.0],
            *(["EDGE_ORDER"] if edge_order > 1 else []),
            *(["NONLINEAR=0"] if not nonlinear else []),
            *(["EXPANSION_ORDER"] if expansion_order else []),
        )
        params["FringeBendEntrance"] = _edge_effects(self.name, edge1_effects)
        params["FringeBendExit"] = _edge_effects(self.name, edge2_effects)
        params.setdefault(
            "PassMethod",
            (
                "BndMPoleSymplectic4Pass"
                if expand_hamiltonian
                else "ExactCurvilinearBendPass"
            ),
        )
        if hgap is not None:
            params.update(
                FullGap=2.0 * hgap,
                FringeInt1=fint1 if fint1 >= 0.0 else fint,
                FringeInt2=fint2 if fint2 >= 0.0 else fint,
            )
        if h1 != 0.0:
            params["H1"] = h1
        if h2 != 0.0:
            params["H2"] = h2
        strengths = [k2, k3, k4, k5, k6, k7, k8]
        if any(strengths):
            params["PolynomB"] = [0.0, k1] + [
                k / factorial(n + 2) for n, k in enumerate(strengths)
            ]
        return [
            elt.Dipole(
                self.name,
                l,
                angle,
                k1,
                EntranceAngle=e1,
                ExitAngle=e2,
                **params,
            )
        ]

    @classmethod
    def from_at(cls, kwargs):
        el = super().from_at(kwargs)
        el.update(
            p_dict(
                ["K0", "K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8"],
                kwargs.pop("PolynomB", ()),
            )
        )
        for key, elegant_key in (
            ("FringeBendEntrance", "EDGE1_EFFECTS"),
            ("FringeBendExit", "EDGE2_EFFECTS"),
        ):
            fringe_bend = kwargs.pop(key, None)
            if fringe_bend is not None:
                if fringe_bend not in (0, 1, 5):
                    warnings.warn(
                        AtWarning(
                            f"{el.name}: {key}={fringe_bend} exported as "
                            f"{elegant_key}=1"
                        ),
                        stacklevel=2,
                    )
                el[elegant_key] = {0: 0, 5: 4}.get(fringe_bend, 1)
        full_gap = kwargs.pop("FullGap", None)
        if full_gap is not None:
            el["HGAP"] = 0.5 * full_gap
            el["FINT1"] = kwargs.pop("FringeInt1", 0.0)
            el["FINT2"] = kwargs.pop("FringeInt2", 0.0)
        for key in ("H1", "H2"):
            if kwargs.get(key):
                el[key] = kwargs.pop(key)
        _export_integrator(el, kwargs, "BndMPole")
        return el


# noinspection PyPep8Naming
class RBEN(CSBEND):
    @elegant_element
    def to_at(self, l, angle, e1=0.0, e2=0.0, **params):  # noqa: E741
        hangle = abs(0.5 * angle)
        arclength = l / sinc(hangle)
        return super().to_at(arclength, angle, e1=hangle + e1, e2=hangle + e2, **params)

    @property
    def length(self):
        """Element length."""
        hangle = 0.5 * self["angle"]
        return self["l"] / sinc(hangle)


# noinspection PyPep8Naming
class KICKER(_ElegantElement):
    @elegant_element
    def to_at(self, l=0.0, hkick=0.0, vkick=0.0, **params):  # noqa: E741
        kicks = np.array([hkick, vkick], dtype=float)
        return [elt.Corrector(self.name, l, kicks, **params)]

    @classmethod
    def from_at(cls, kwargs):
        el = super().from_at(kwargs)
        kicks = kwargs.pop("KickAngle", (0.0, 0.0))
        el["HKICK"] = kicks[0]
        el["VKICK"] = kicks[1]
        return el


# noinspection PyPep8Naming
class HKICK(KICKER):
    @elegant_element
    def to_at(self, l=0.0, kick=0.0, **params):  # noqa: E741
        return super().to_at(l=l, hkick=kick, **params)


# noinspection PyPep8Naming
class VKICK(KICKER):
    @elegant_element
    def to_at(self, l=0.0, kick=0.0, **params):  # noqa: E741
        return super().to_at(l=l, vkick=kick, **params)


# noinspection PyPep8Naming
class EKICKER(KICKER):
    @elegant_element
    def to_at(self, l=0.0, hkick=0.0, vkick=0.0, **params):  # noqa: E741
        kicks = np.array([hkick, vkick], dtype=float)
        params["PassMethod"] = "ExactCorrectorPass"
        return [elt.Corrector(self.name, l, kicks, **params)]


# noinspection PyPep8Naming
class EHKICK(EKICKER):
    @elegant_element
    def to_at(self, l=0.0, kick=0.0, **params):  # noqa: E741
        return super().to_at(l=l, hkick=kick, **params)


# noinspection PyPep8Naming
class EVKICK(EKICKER):
    @elegant_element
    def to_at(self, l=0.0, kick=0.0, **params):  # noqa: E741
        return super().to_at(l=l, vkick=kick, **params)


# noinspection PyPep8Naming
class RFCA(_ElegantElement):
    at2mad: ClassVar[dict[str, str]] = {
        "Length": "L",
        "Voltage": "VOLT",
        "Frequency": "FREQ",
    }

    @elegant_element
    def to_at(
        self,
        l=0.0,  # noqa: E741
        volt=0.0,
        freq=np.nan,
        **params,
    ):
        cavity = elt.RFCavity(
            self.name,
            l,
            volt,
            freq,
            0,
            0.0,
            PassMethod="IdentityPass" if l == 0.0 else "DriftPass",
            **params,
        )
        return [cavity]


# noinspection PyPep8Naming
class MONI(_ElegantElement):
    @elegant_element
    def to_at(self, l=0.0, **params):  # noqa: E741
        if l == 0.0:
            return [elt.Monitor(self.name, **params)]
        else:
            hl = 0.5 * l
            return [
                elt.Drift(self.name, hl, origin="MONI"),
                elt.Monitor(self.name, **params),
                elt.Drift(self.name, hl, origin="MONI"),
            ]


# noinspection PyPep8Naming
class HMON(MONI):
    pass


# noinspection PyPep8Naming
class VMON(MONI):
    pass


def multipole(kwargs):
    """AT ThinMultipole or Multipole converted to Elegant MULT."""

    def singlemul(nm, o, v):
        if nm is None:
            nm = ".".join((name, str(o)))
        return MULT.from_at({"FamName": nm, "Length": length, "Order": o, "Value": v})

    name = kwargs.pop("FamName")
    length = kwargs.pop("Length", 0.0)
    poly_b = p_list(kwargs.pop("PolynomB", ()))
    if length == 0.0:
        return [singlemul(None, o, v) for o, v in enumerate(poly_b) if v != 0.0]
    else:
        for order, v in enumerate(poly_b):
            if v != 0.0:
                return singlemul(name, order, length * v)
        return singlemul(name, len(poly_b) - 1, 0.0)


def ignore(kwargs):
    """AT element ignored in Elegant: convert to marker or drift."""
    length = kwargs.get("Length", 0.0)
    if length == 0.0:
        print(f"{kwargs['name']} is replaced by a marker")
        return MARK.from_at(kwargs)
    else:
        print(f"{kwargs['name']} is replaced by a drift")
        return DRIF.from_at(kwargs)


_elegant_env = {
    "DRIF": DRIF,
    "DRIFT": DRIF,
    "EDRIFT": EDRIFT,
    "MARK": MARK,
    "KQUAD": KQUAD,
    "QUAD": KQUAD,
    "QUADRUPOLE": KQUAD,
    "KSEXT": KSEXT,
    "SEXT": KSEXT,
    "SEXTUPOLE": KSEXT,
    "KQUSE": KQUSE,
    "KOCT": KOCT,
    "OCTUPOLE": KOCT,
    "OCTU": KOCT,
    "MULT": MULT,
    "MULTIPOLE": MULT,
    "CSBEND": CSBEND,
    "SBEND": CSBEND,
    "SBEN": CSBEND,
    "CSBEN": CSBEND,
    "CSRCSBEN": CSBEND,
    "RBEN": RBEN,
    "RBEND": RBEN,
    "CRBEND": RBEN,
    "CRBEN": RBEN,
    "KICKER": KICKER,
    "HKICK": HKICK,
    "HKICKER": HKICK,
    "VKICK": VKICK,
    "VKICKER": VKICK,
    "EKICKER": EKICKER,
    "EHKICK": EHKICK,
    "EVKICK": EVKICK,
    "RFCA": RFCA,
    "RFCW": RFCA,
    "MONI": MONI,
    "MONITOR": MONI,
    "HMON": HMON,
    "HMONITOR": HMON,
    "VMON": VMON,
    "VMONITOR": VMON,
    "LINE": _Line,
    "__builtins__": {},
}

_ignore_names = ["SOLENOID", "SCRAPER", "ECOL", "RCOL", "CSRDRIF"]

_elegant_env.update(
    (name, ignore_class(name, _ElegantElement)) for name in _ignore_names
)

_skip_names = [
    "MAXAMP",
    "CHARGE",
    "RECIRC",
    "MALIGN",
    "SREFFECTS",
    "PFILTER",
    "ENERGY",
    "SCATTER",
    "WATCH",
    "WAKE",
]

_elegant_env.update((name, skip_class(name, _ElegantElement)) for name in _skip_names)


class ElegantParser(UpperCaseParser, BaseParser):
    # noinspection PyUnresolvedReferences
    """Elegant parser.

    The parser is a subclass of :py:class:`dict` and is a database containing all the
    Elegant objects.

    Example:
        Parse a file:

        >>> parser = at.ElegantParser()
        >>> parser.parse_file("file1")

        Look at the "qf1" element

        >>> parser["QF1"]
        QUAD(name=QF1, l=1.0, k1=0.5, tilt=0.001)

        Generate an AT :py:class:`.Lattice` from the "RING" sequence

        >>> ring = parser.lattice(use="RING")  # generate an AT Lattice
    """

    _continuation = "&"
    _linecomment = "!"
    _endfile = "RETURN"

    def __init__(self, **kwargs):
        """
        Args:
            verbose:    If :py:obj:`True`, print details on the processing
            **kwargs:   Initial variable definitions.
        """
        super().__init__(_elegant_env, **kwargs)
        self.rpn = Rpn()

    def _format_statement(self, line: str) -> str:
        line = super()._format_statement(line)
        return line.replace("LINE=", "LINE,")

    def _command(self, label, cmdname, *args: str, **kwargs):
        # Special treatment of label #INCLUDE
        if label == "#INCLUDE":
            file = cmdname[1:-1] if cmdname[0] == '"' else cmdname
            self.parse_files(file, final=False)
            return None
        else:
            return super()._command(label, cmdname, *args, **kwargs)

    def _statement(self, line: str) -> bool:
        # Special treatment of RPN definitions
        if line[0] == "%":
            self.rpn.input(line[1:])
            return True
        else:
            return super()._statement(line)

    def _argparser(
        self,
        argcount: int,
        argstr: str,
        *,
        bool_attr: Container[str] = (),
        str_attr: Container[str] = (),
        pos_args: Sequence[str] = (),
    ):
        """Evaluate a command argument and return a pair (key, value)."""

        def arg_value(k, v):
            if k in str_attr:
                return v[1:-1] if v[0] == '"' else v
            elif v[0] == '"':
                return self.rpn.evaluate(v[1:-1])
            else:
                return self.evaluate(v)

        key, *value = argstr.split(sep="=", maxsplit=1)
        if value:  # Keyword argument
            key = key.lower()
            return key, arg_value(key, value[0])
        else:
            try:
                key = pos_args[argcount]
            except IndexError:
                print(f"Unexpected positional argument '{argstr}' ignored")
                return None
            return key, arg_value(key, argstr)

    def _generator(self, params: dict) -> Iterable[elt.Element]:
        def beta() -> float:
            rest_energy = params["particle"].rest_energy
            if rest_energy == 0.0:
                return 1.0
            else:
                gamma = float(params["energy"] / rest_energy)
                return sqrt(1.0 - 1.0 / gamma / gamma)

        cavities = []
        cell_length = 0.0

        for elem in super()._generator(params):
            if isinstance(elem, elt.RFCavity):
                cavities.append(elem)
            cell_length += getattr(elem, "Length", 0.0)
            yield elem

        part = params.setdefault("particle", "relativistic")
        if isinstance(part, str):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", category=UserWarning)
                params["particle"] = Particle(part)

        rev = beta() * clight / cell_length

        # Set the cavities' Energy and harmonic number
        for cav in cavities:
            h = cav.Frequency / rev
            cav.HarmNumber = h


def load_elegant(
    *files: str | Path, use: str = "RING", verbose: bool = False, **kwargs
) -> Lattice:
    """Create a :py:class:`.Lattice` from Elegant lattice files.

    - Elegant lattice files do not specify the beam energy. :py:class:`ElegantParser`
      sets it by default to 1.0 GeV. Use the *energy* keyword to set it to the
      desired value.
    - Long elements are split according to the default AT value of *NumIntSteps* (10)
      unless *N_SLICES* is specified in the Elegant element definition.

    Parameters:
        files:              Names of one or several Elegant lattice description files
        use:                Name of the Elegant LINE describing the desired
          lattice. Default: ``RING``
        verbose:            If :py:obj:`True`, print details on the processing

    Keyword Args:
        name (str):         Name of the lattice. Default: Elegant sequence name
        particle(Particle): Circulating particle. Default: Particle("relativistic")
        energy (float):     Energy of the lattice [eV]. Default: 1.0E9
        periodicity(int):   Number of periods. Default: 1
        *:                  Other keywords will be used as Lattice attributes

    Returns:
        lattice (Lattice):  New :py:class:`.Lattice` object

    See Also:
        :py:func:`.load_lattice` for a generic lattice-loading function.
    """
    parser = ElegantParser(verbose=verbose)
    parser.parse_files(*files)
    return parser.lattice(use=use, **kwargs)


_AT2EL = {
    elt.Quadrupole: KQUAD.from_at,
    elt.Sextupole: KSEXT.from_at,
    elt.Octupole: KOCT.from_at,
    elt.ThinMultipole: multipole,
    elt.Multipole: multipole,
    elt.RFCavity: RFCA.from_at,
    elt.Drift: lambda kwargs: (
        EDRIFT if kwargs.get("PassMethod") == "ExactDriftPass" else DRIF
    ).from_at(kwargs),
    elt.Bend: CSBEND.from_at,
    elt.Marker: MARK.from_at,
    elt.Monitor: MONI.from_at,
    elt.Corrector: lambda kwargs: (
        EKICKER if kwargs.get("PassMethod") == "ExactCorrectorPass" else KICKER
    ).from_at(kwargs),
}


class _ElegantExporter(Exporter):
    delimiter = ""
    continuation = "&"
    bool_fmt: ClassVar[dict[bool, str]] = {False: ".FALSE.", True: ".TRUE."}
    use_line = True

    def generate_madelems(
        self, eltype: type[elt.Element], elemdict: dict
    ) -> ElementDescr | list[ElementDescr]:
        return _AT2EL.get(eltype, ignore)(elemdict)


def at2elegant(attype):
    return _AT2EL.get(attype, ignore)


def save_elegant(
    ring: Lattice,
    filename: str | Path | None = None,
    **kwargs,
):
    """Save a :py:class:`.Lattice` as an Elegant file.

    Args:
        ring:   lattice
        filename: file to be created. If None, write to sys.stdout

    Keyword Args:
        use (str | None): name of the created SEQUENCE of LINE.
          Default: name of the PyAT lattice
    """
    exporter = _ElegantExporter(ring, **kwargs)
    exporter.export(filename)


register_format(
    ".lte",
    load_elegant,
    save_elegant,
    descr="Elegant lattice description. See :py:func:`.load_elegant`.",
)
