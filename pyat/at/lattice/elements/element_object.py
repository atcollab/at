"""Base :py:class:`.Element` object."""

from __future__ import annotations

__all__ = ["Element", "ReferencePoint", "transform_attr", "transform_options"]

import re
import sysconfig
from collections.abc import Generator, Callable
from enum import Enum
from warnings import warn, filterwarnings
from pathlib import Path
from copy import copy, deepcopy
from typing import TYPE_CHECKING, Any, ClassVar

import numpy as np

from .conversions import _array, _array66, _int, _float
from ..exceptions import AtWarning
from ... import integrators

_ext_suffix = sysconfig.get_config_var("EXT_SUFFIX")
_integrator_path = Path(integrators.__path__[0])

filterwarnings("always", category=AtWarning, module=__name__)


class ReferencePoint(Enum):
    """Definition of the reference point for the geometric transformations."""

    CENTRE = 0  #: Origin at the centre of the element.
    ENTRANCE = 1  #: Origin at the entrance of the element.


if TYPE_CHECKING:
    # Alias used where the name "ReferencePoint" is shadowed in Element
    _ReferencePoint = ReferencePoint
    from ...load.xtcompat import element_from_xtrack


class _TransFormOptions:
    referencepoint = ReferencePoint.CENTRE


transform_options = _TransFormOptions()
transform_attr = ["dx", "dy", "dz", "pitch", "yaw", "tilt", "reference"]


def _nop(value):
    return value


def _no_encoder(v):
    """type encoding for .mat files."""
    return v


def _values_equal(value, default) -> bool:
    if isinstance(value, dict) and isinstance(default, dict):
        return value.keys() == default.keys() and all(
            _values_equal(value[key], default[key]) for key in value
        )
    return np.array_equal(value, default)


def _passmethod(v):
    """Check for existing PassMethod."""
    pm = str(v)
    file_path = _integrator_path / pm
    if not (
        file_path.with_suffix(_ext_suffix).exists()
        or file_path.with_suffix(".py").exists()
    ):
        msg = f"PassMethod {pm} is missing."
        warn(AtWarning(msg), stacklevel=4)
    return pm


class Element:
    """Base class for AT elements."""

    _BUILD_ATTRIBUTES: ClassVar[list[str]] = ["FamName"]
    _conversions: ClassVar[dict[str, Callable[[Any], Any]]] = {
        "FamName": str,
        "PassMethod": _passmethod,
        "Length": _float,
        "R1": _array66,
        "R2": _array66,
        "T1": lambda v: _array(v, (6,)),
        "T2": lambda v: _array(v, (6,)),
        "RApertures": lambda v: _array(v, (4,)),
        "EApertures": lambda v: _array(v, (2,)),
        "PolynomB": _array,
        "PolynomA": _array,
        "BendingAngle": _float,
        "MaxOrder": _int,
        "NumIntSteps": lambda v: _int(v, vmin=0),
        "Energy": _float,
        "_referencepoint": _int,
    }
    _file_classname: ClassVar[str]

    _entrance_fields: ClassVar[list[str]] = ["T1", "R1"]
    _exit_fields: ClassVar[list[str]] = ["T2", "R2"]
    _no_swap = _entrance_fields + _exit_fields
    # For the moment keep T1, T2, R1, R2 for Matlab compatibility
    # _drop_attr = ["T1", "T2", "R1", "R2"]
    _drop_attr: ClassVar[list[str]] = [
        "_enable_passmethod",
    ]
    _convert_attr: ClassVar[dict] = {
        "_dx": "dx",
        "_dy": "dy",
        "_dz": "dz",
        "_pitch": "pitch",
        "_yaw": "yaw",
        "_tilt": "tilt",
        "_tilt_frame": "tilt_frame",
        "_referencepoint": "reference",
    }

    if TYPE_CHECKING:
        # Methods and properties attached to Element at import time by other
        # modules ("Element.xxx = xxx"). They are declared here only for static
        # analysis tools (IDE completion, type checkers). Keep it in sync when
        # attaching new methods to Element.

        # at.lattice.transformation
        from ..transformation import transform_elem as transform  # noqa: PLC0415

        ReferencePoint: _ReferencePoint  #: Reference point for the transformations
        dx: float  #: Horizontal translation of the element [m]
        dy: float  #: Vertical translation of the element [m]
        dz: float  #: Longitudinal translation of the element [m]
        tilt: float  #: Rotation of the element around the z axis [rd]
        pitch: float  #: Rotation of the element around the x axis [rd]
        yaw: float  #: Rotation of the element around the y axis [rd]
        tilt_frame: float  #: Tilt of the reference frame [rd]

        # at.tracking
        from ...tracking.track import element_track as track  # noqa: PLC0415

        # at.load
        from ...load.xtcompat import element_to_xtrack as to_xtrack  # noqa: PLC0415

        from_xtrack = staticmethod(element_from_xtrack)

    def __init__(self, family_name: str, **kwargs):
        """
        Parameters:
            family_name:    Name of the element.

        All keywords will be set as attributes of the element
        """

        self.FamName = family_name
        self.Length = kwargs.pop("Length", 0.0)
        self.PassMethod = kwargs.pop("PassMethod", "IdentityPass")
        self.update(kwargs)

    def __setattr__(self, attrname: str, value: Any) -> None:
        """Override __setattr__ to handle parameter conversions.

        This method applies the appropriate conversion function to the value
        before setting it as an attribute.
        """
        try:
            value = self._conversions.get(attrname, _nop)(value)
        except Exception as exc:
            # Conversion failed
            exc.args = (f"{self._ident(attrname)}: {exc}",)
            raise
        else:
            # Conversion succeeded
            super().__setattr__(attrname, value)

    def __str__(self):
        return "\n".join(
            [self.__class__.__name__ + ":"]
            + [f"{k:>14}: {v!s}" for k, v in self.items() if k not in self._drop_attr]
        )

    def __repr__(self):
        clsname, args, kwargs = self.definition
        keywords = [f"{arg!r}" for arg in args]
        keywords += [f"{k}={v!r}" for k, v in kwargs.items()]
        args = re.sub(r"\n\s*", " ", ", ".join(keywords))
        return f"{clsname}({args})"

    def _ident(self, attrname: str | None = None, index: int | None = None):
        """Return an element's identifier for error messages."""
        if attrname is None:
            return f"{self.__class__.__name__}({self.FamName!r})"
        elif index is None:
            return f"{self.__class__.__name__}({self.FamName!r}).{attrname}"
        else:
            return f"{self.__class__.__name__}({self.FamName!r}).{attrname}[{index}]"

    @classmethod
    def subclasses(cls) -> Generator[type[Element], None, None]:
        """Yields all the class subclasses.

        Some classes may appear several times because of diamond-shape inheritance
        """
        for subclass in cls.__subclasses__():
            yield from subclass.subclasses()
        yield cls

    def enable(self):
        """Function to enable an element in the lattice.

        Restore the element PassMethod.
        """
        if hasattr(self, "_enable_passmethod"):
            self.PassMethod = self._enable_passmethod
            del self._enable_passmethod

    def disable(self):
        """Function to disable an element in the lattice.

        Set the element PassMethod to DriftPass or IdentityPass depending on its length.
        """
        if not hasattr(self, "_enable_passmethod"):
            # noinspection attribute-outside-init
            self._enable_passmethod = self.PassMethod
            self.PassMethod = "IdentityPass" if self.Length == 0.0 else "DriftPass"

    def to_dict(self):
        return vars(self).copy()

    def equals(self, other) -> bool:
        """Whether an element is equivalent to another.

        This implementation was found to be too slow for the generic
        __eq__ method when comparing lattices.
        """
        return repr(self) == repr(other)

    def divide(self, frac) -> list[Element]:
        # noinspection PyUnresolvedReferences
        """split the element in len(frac) pieces whose length is frac[i]*self.Length.

        Parameters:
            frac:           length of each slice expressed as a fraction of the
              initial length. ``sum(frac)`` may differ from 1.

        Returns:
            elem_list:  a list of elements equivalent to the original.

        Example:

            >>> Drift("dr", 0.5).divide([0.2, 0.6, 0.2])
            [Drift('dr', 0.1), Drift('dr', 0.3), Drift('dr', 0.1)]
        """
        # Bx default, the element is indivisible
        return [self]

    def swap_faces(self, copy=False):
        """Swap the faces of an element, alignment errors are ignored."""

        def swapattr(element, attro, attri):
            val = getattr(element, attri)
            delattr(element, attri)
            return attro, val

        el = self.copy() if copy else self
        # Remove and swap entrance and exit attributes
        fin = dict(
            swapattr(el, kout, kin)
            for kin, kout in zip(el._entrance_fields, el._exit_fields, strict=True)
            if kin in vars(el) and kin not in el._no_swap
        )
        fout = dict(
            swapattr(el, kin, kout)
            for kin, kout in zip(el._entrance_fields, el._exit_fields, strict=True)
            if kout in vars(el) and kout not in el._no_swap
        )
        # Apply swapped entrance and exit attributes
        for key, value in fin.items():
            setattr(el, key, value)
        for key, value in fout.items():
            setattr(el, key, value)
        return el if copy else None

    def update(self, *args, **kwargs):
        """
        update(**kwargs)
        update(mapping, **kwargs)
        update(iterable, **kwargs)
        Update the element attributes with the given arguments.
        """
        attrs = dict(*args, **kwargs)
        for key, value in attrs.items():
            setattr(self, key, value)

    def copy(self) -> Element:
        """Return a shallow copy of the element."""
        return copy(self)

    def deepcopy(self) -> Element:
        """Return a deep copy of the element."""
        return deepcopy(self)

    @property
    def definition(self) -> tuple[str, tuple, dict]:
        """tuple (class_name, args, kwargs) defining the element."""
        attrs = self.to_dict()
        arguments = tuple(
            attrs.pop(k, getattr(self, k)) for k in self._BUILD_ATTRIBUTES
        )
        defelem = self.__class__(*arguments)
        keywords = {
            k: v
            for k, v in sorted(attrs.items())
            if not _values_equal(v, getattr(defelem, k, None))
            and k not in self._drop_attr
        }
        return self.__class__.__name__, arguments, keywords

    def items(self) -> Generator[tuple[str, Any], None, None]:
        """Iterates through the data members."""
        v = self.to_dict()
        for k in ["FamName", "Length", "PassMethod"]:
            yield k, v.pop(k)
        for k, val in sorted(v.items()):
            yield k, val

    def is_compatible(self, other: Element) -> bool:
        """Checks if another :py:class:`Element` can be merged."""
        return False

    def merge(self, other) -> None:
        """Merge another element."""
        if not self.is_compatible(other):
            badname = getattr(other, "FamName", type(other))
            msg = f"Cannot merge {self.FamName} and {badname}"
            raise TypeError(msg)

    # noinspection PyMethodMayBeStatic
    def _get_longt_motion(self):
        return False

    # noinspection PyMethodMayBeStatic
    def _get_collective(self):
        return False

    @classmethod
    def new_from_dict(
        cls,
        **elem_dict,
    ) -> Element:
        """Generate an Element from a dictionary of attributes.

        This creates an instance of the class without calling the constructor,
        sets the attributes from the provided dictionary, and applies any specified
        transformations.

        Parameters:
            elem_dict:  Dictionary of :py:class:`.Element` attributes

        Returns:
            element(Element):       :py:class:`.Element`
        """
        # Create the elem
        elem = cls.__new__(cls)
        # Set the elem attributes
        for k, vdef in (("FamName", ""), ("Length", 0.0), ("PassMethod", "DriftPass")):
            elem.__dict__[k] = elem._conversions.get(k, _nop)(elem_dict.pop(k, vdef))
        for k, v in elem_dict.items():
            elem.__dict__[k] = elem._conversions.get(k, _nop)(v)
        return elem

    @classmethod
    def init_from_dict(cls, **elem_dict) -> Element:
        """Generate an Element from a dictionary of attributes.

        Returns:
            elem(Element):       :py:class:`.Element`
        """
        # Separate the positional arguments
        elem_args = [
            arg
            for attr in cls._BUILD_ATTRIBUTES
            if (arg := elem_dict.pop(attr, None)) is not None
        ]
        # Remove the transformation attributes
        trs = {attr: elem_dict.pop(attr, None) for attr in transform_attr}
        # Create the element
        element = cls(*elem_args, **elem_dict)
        # Transform the element if necessary
        if not all(v is None for v in trs.values()):
            refval = trs.pop("reference", transform_options.referencepoint.value)
            element.transform(reference=ReferencePoint(refval), **trs)
        return element

    @property
    def longt_motion(self) -> bool:
        """:py:obj:`True` if the element affects the longitudinal motion."""
        return self._get_longt_motion()

    @property
    def is_collective(self) -> bool:
        """:py:obj:`True` if the element involves collective effects."""
        return self._get_collective()
