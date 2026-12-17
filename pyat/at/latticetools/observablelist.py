r"""Grouping of :py:class:`.Observable` objects for fast evaluation.

:py:class:`ObservableList`\ (lattice, ...)
    This container based on :py:class:`list` is in charge of optics
    computations and provides each individual :py:class:`.Observable` with its
    specific data.

:py:class:`ObservableList` provides the :py:meth:`~ObservableList.evaluate`
method and the following properties:

- :py:attr:`~ObservableList.values`
- :py:attr:`~ObservableList.flat_values`
- :py:attr:`~ObservableList.weights`
- :py:attr:`~ObservableList.flat_weights`
- :py:attr:`~ObservableList.weighted_values`
- :py:attr:`~ObservableList.flat_weighted_values`
- :py:attr:`~ObservableList.deviations`
- :py:attr:`~ObservableList.flat_deviations`
- :py:attr:`~ObservableList.residuals`
- :py:attr:`~ObservableList.sum_residuals`
"""

from __future__ import annotations

__all__ = [
    "EvaluationVariable",
    "ObservableList",
]

from collections.abc import Iterable, Iterator
from functools import reduce
from typing import ClassVar, Any, SupportsIndex, overload
import contextlib

import numpy as np
import numpy.typing as npt

# noinspection PyProtectedMember
from .observables import Observable, ElementObservable, Need
from .rdt_observable import RDTObservable
from ..lattice import AtError, frequency_control
from ..lattice import Lattice, Refpts, All, ItemVariable
from ..physics import linopt6, RDTType
from ..tracking import internal_lpass


def _flatten(vals, order="F") -> npt.NDArray[np.float64]:
    return np.concatenate([np.reshape(v, -1, order=order) for v in vals])


class _ObsResIter(Iterator):
    """Iterator object for the _ObsResult class."""

    def __init__(self, obsiter):
        self.base = obsiter

    def __next__(self):
        # Raises the stored error when reaching a missing value
        return Observable.check_value(next(self.base))


class _ObsResults(tuple):
    """Tuple-like object for the output of  ObservableList.evaluate.

    _ObsResult implements a special treatment when the evaluation ends with an error.
    The error is stored instead of the value. This object raises the error a posteriori,
    when accessing the missing value.
    """

    __slots__ = ()

    def __getitem__(self, item):
        # Raises the stored error when accessing a missing value
        if isinstance(item, slice):
            return _ObsResults(super().__getitem__(item))
        else:
            return Observable.check_value(super().__getitem__(item))

    def __iter__(self):
        return _ObsResIter(super().__iter__())

    def __repr__(self):
        return repr(tuple(super().__iter__()))


class ObservableList(list[Observable]):
    """Handles a list of Observables to be evaluated together.

    :py:class:`ObservableList` supports all the :py:class:`list` methods, like
    appending, insertion or concatenation with the "+" operator.
    """

    # class attributes
    _needs_ring: ClassVar[set[Need]] = {
        Need.RING,
        Need.ORBIT,
        Need.MATRIX,
        Need.GLOBALOPTICS,
        Need.LOCALOPTICS,
        Need.TRAJECTORY,
        Need.EMITTANCE,
        Need.GEOMETRY,
        Need.GLOBALEMIT,
        Need.LOCALEMIT,
    }
    _needs_orbit: ClassVar[set[Need]] = {
        Need.ORBIT,
        Need.MATRIX,
        Need.GLOBALOPTICS,
        Need.LOCALOPTICS,
        Need.EMITTANCE,
        Need.GLOBALEMIT,
        Need.LOCALEMIT,
    }
    _needs_optics: ClassVar[set[Need]] = {Need.GLOBALOPTICS, Need.LOCALOPTICS}
    _needs_6d: ClassVar[set[Need]] = {Need.NEED_6D, Need.GLOBALEMIT, Need.LOCALEMIT}
    _needs_4d: ClassVar[set[Need]] = {Need.NEED_4D}

    # Instance attributes
    needs: set[Need]  #: Requirements of all the observables
    eval_kw: dict[str, Any]  #: Evaluation keywords
    _rdt_type: set[RDTType]

    def __init__(
        self,
        obsiter: Iterable[Observable] = (),
        ring: Lattice | None = None,
        **eval_kw,
    ):
        # noinspection PyUnresolvedReferences
        r"""
        Args:
            obsiter:    Iterable of :py:class:`.Observable`\ s
            ring:       Default lattice. It will be used if *ring* is not provided to
              the :py:meth:`~ObservableList.evaluate` function.

        The following keyword arguments define the default values to be used when not
        given to the :py:meth:`~ObservableList.evaluate` method

        Keyword Args:
            orbit (Orbit):  Initial orbit. Avoids looking for the closed
              orbit if it is already known. Used for
              :py:class:`.MatrixObservable` and :py:class:`.LocalOpticsObservable`
            twiss_in:       Initial conditions for transfer line optics.
              See :py:func:`.get_optics`. Used for
              :py:class:`.LocalOpticsObservable`
            r_in (Orbit):   Initial trajectory, used for
              :py:class:`.TrajectoryObservable`, Default: zeros(6)
            dp (float):     Momentum deviation. Defaults to :py:obj:`None`
            dct (float):    Change of ct per turn [m]. Defaults to :py:obj:`None`
            df (float):     Deviation from the nominal RF frequency.
              Defaults to :py:obj:`None`
            method (Callable):  Method for linear optics. Used for
              :py:class:`.LocalOpticsObservable`.
              Default: :py:obj:`~.linear.linopt6`
            use_mp (bool):  Activate parallel calculation. Used for
              :py:class:`.RDTObservable`, Default: :py:obj:`False`
            pool_size (int | None):    Number of processes used for parallelization.
              Used for :py:class:`.RDTObservable`, Default: :py:obj:`None`
            **eval_kw:       Other keywords are passed to the evaluation functions.


        Example:
            >>> obslist = ObservableList()

            Create an empty Observable list

            >>> obslist.append(OrbitObservable(at.Monitor, plane="x"))
            >>> obslist.append(GlobalOpticsObservable("tune"))
            >>> obslist.append(EmittanceObservable("emittances", plane="h"))

            Add observables for horizontal closed orbit at Monitor locations,
            tunes and horizontal emittance

            >>> obslist.evaluate(ring, initial=True)

            Compute the values and mark them as the initial value

            >>> obslist.values
            [array([-3.02189464e-09,  4.50695130e-07,  4.08205818e-07,
                     2.37899969e-08, -1.31783561e-08,  2.47230794e-08,
                     2.95310770e-08, -4.05598110e-07, -4.47398092e-07,
                     2.24850671e-09]),
            array([3.81563019e-01, 8.54376397e-01, 1.09060730e-04]),
            1.320391045951568e-10]

            >>> obslist.get_flat_values("tune", "emittances[h]")
            array([3.815630e-01, 8.543764e-01, 1.090607e-04, 1.320391e-10])

            Get a flattened array of tunes and horizontal emittance
        """
        if ring is not None:
            eval_kw["ring"] = ring
        self.orbitrefs = None
        self.opticsrefs = None
        self.passrefs = None
        self.matrixrefs = None
        self.rdtrefs = None
        self.emitrefs = None
        self.needs = set()
        self._rdt_type = set()
        self.eval_kw = eval_kw
        self._inited = False
        super().__init__(obsiter)

    # noinspection PyProtectedMember
    def _setup(self, ring: Lattice | None):
        # Compute the union of all needs
        needs: set[Need] = set()
        rdt_type: set[RDTType] = set()
        for obs in self:
            needs |= obs.needs
            if isinstance(obs, ElementObservable):
                needs.add(Need.RING)
            if isinstance(obs, RDTObservable):
                rdt_type.add(obs._rdt_type)

        if (needs & self._needs_ring) and ring is None:
            msg = "At least one Observable needs a ring argument."
            raise ValueError(msg)

        self.needs = needs
        self._inited = True
        self._rdt_type = rdt_type
        if ring is None:
            # Initialise each observable
            for obs in self:
                obs._setup(ring)
        else:
            # Initialise each observable and make a summary all refpoints
            noref = ring.get_bool_index(None)
            orbitrefs = opticsrefs = passrefs = matrixrefs = rdtrefs = emitrefs = noref
            for obs in self:
                obs._setup(ring)
                obsneeds = obs.needs
                if isinstance(obs, ElementObservable):
                    if Need.ORBIT in obsneeds:
                        orbitrefs |= obs._boolrefs
                    if Need.MATRIX in obsneeds:
                        matrixrefs |= obs._boolrefs
                    if Need.LOCALOPTICS in obsneeds:
                        if Need.ALL_POINTS in obsneeds:
                            opticsrefs = ring.get_bool_index(All)
                        else:
                            opticsrefs |= obs._boolrefs
                    if Need.TRAJECTORY in obsneeds:
                        passrefs |= obs._boolrefs
                    if Need.RDT in obsneeds:
                        rdtrefs |= obs._boolrefs
                    if Need.LOCALEMIT in obsneeds:
                        emitrefs |= obs._boolrefs
            self.orbitrefs = orbitrefs
            self.opticsrefs = opticsrefs
            self.rdtrefs = rdtrefs
            self.passrefs = passrefs
            self.matrixrefs = matrixrefs
            self.emitrefs = emitrefs

    # The return type depends on the key: an integer gives an Observable, a slice gives
    # an ObservableList. typing.overload declares this to static tools (IDEs, type
    # checkers); it has no effect at runtime.
    @overload
    def __getitem__(self, index: SupportsIndex) -> Observable: ...

    @overload
    def __getitem__(self, index: slice) -> ObservableList: ...

    def __getitem__(self, index):
        if isinstance(index, slice):
            return type(self)(super().__getitem__(index), **self.eval_kw)
        else:
            return super().__getitem__(index)

    def __iadd__(self, other: ObservableList) -> ObservableList:
        if not isinstance(other, ObservableList):
            msg = f"Cannot add a {type(other)} to an ObservableList."
            raise TypeError(msg)
        self.extend(other)
        return self

    def __add__(self, other: ObservableList) -> ObservableList:
        nobs = ObservableList(self, **self.eval_kw)
        nobs += other
        return nobs

    def append(self, obs: Observable):
        """Append observable to the end of the list."""
        if not isinstance(obs, Observable):
            msg = f"Cannot add a {type(obs)} to an ObservableList."
            raise TypeError(msg)
        self._inited = False
        super().append(obs)

    def extend(self, obsiter: Iterable[Observable]):
        """Extend list by appending Observables from the iterable."""
        self._inited = False
        with contextlib.suppress(AttributeError):
            self.eval_kw |= obsiter.eval_kw
        super().extend(obsiter)

    def insert(self, index: SupportsIndex, obs: Observable):
        """Insert Observable before index."""
        if not isinstance(obs, Observable):
            msg = f"Cannot insert a {type(obs)} to an ObservableList."
            raise TypeError(msg)
        self._inited = False
        super().insert(index, obs)

    # noinspection PyProtectedMember
    def __str__(self):
        values = "\n".join(obs._all_lines() for obs in self)
        return "\n".join((Observable._header(), values))

    def evaluate(
        self,
        ring: Lattice | None = None,
        *,
        initial: bool = False,
        **eval_kw,
    ):
        r"""Compute all the :py:class:`Observable` values.

        Args:
            ring:           Lattice used for evaluation
            initial:        If :py:obj:`True`, store the values as *initial values*

        Keyword Args:
            orbit (Orbit):  Initial orbit. Avoids looking for the closed
              orbit if it is already known. Used for
              :py:class:`.MatrixObservable` and :py:class:`.LocalOpticsObservable`
            twiss_in:       Initial conditions for transfer line optics.
              See :py:func:`.get_optics`. Used for
              :py:class:`.LocalOpticsObservable`
            r_in (Orbit):   Initial trajectory, used for
              :py:class:`.TrajectoryObservable`, Default: zeros(6)
            dp (float):     Momentum deviation. Defaults to :py:obj:`None`
            dct (float):    Change of ct per turn [m]. Defaults to :py:obj:`None`
            df (float):     Deviation from the nominal RF frequency.
              Defaults to :py:obj:`None`
            method (Callable):  Method for linear optics. Used for
              :py:class:`.LocalOpticsObservable`.
              Default: :py:obj:`~.linear.linopt6`
            use_mp (bool):  Activate parallel calculation. Used for
              :py:class:`.RDTObservable`, Default: :py:obj:`False`
            pool_size (int | None):    Number of processes used for parallelization.
              Used for :py:class:`.RDTObservable`, Default: :py:obj:`None`
            **eval_kw:      Evaluation keywords passed to the evaluation functions.
        """

        def set_6d(rg: Lattice, **kwargs) -> Lattice:
            """Return a 6d lattice if necessary."""
            if self.needs & self._needs_6d and not rg.is_6d:
                rg = rg.enable_6d(copy=True)
                if kwargs:
                    rg.set_rf_frequency(**kwargs)
            return rg

        def set_4d(rg: Lattice) -> Lattice:
            """Return a 4d lattice if necessary."""
            if self.needs & self._needs_4d and rg.is_6d:
                rg = rg.disable_6d(copy=True)
            return rg

        def obseval(obs: Observable, **kwargs):
            """Evaluate a single observable."""

            def check_error(dt, refpts):
                return dt if isinstance(dt, Exception) else dt[refpts]

            def select_ring(needs):
                if Need.NEED_6D in needs:
                    return ring6
                elif Need.NEED_4D in needs:
                    return ring4
                else:
                    return ring

            obsneeds = obs.needs
            obsrefs = getattr(obs, "_boolrefs", None)
            data = []
            if Need.RING in obsneeds:
                data.append(select_ring(obsneeds))
            elif ring is not None:
                kwargs["ring"] = ring
            if Need.ORBIT in obsneeds:
                data.append(check_error(orbits, obsrefs[self.orbitrefs]))
            if Need.MATRIX in obsneeds:
                data.append(check_error(mxdata, obsrefs[self.matrixrefs]))
            if Need.GLOBALOPTICS in obsneeds:
                data.append(rgdata)
            if Need.LOCALOPTICS in obsneeds:
                data.append(check_error(eldata, obsrefs[self.opticsrefs]))
            if Need.TRAJECTORY in obsneeds:
                data.append(trajs[obsrefs[self.passrefs]])
            if Need.EMITTANCE in obsneeds:
                data.append(emdata)
            if Need.GEOMETRY in obsneeds:
                data.append(geodata[obsrefs])
            if Need.RDT in obsneeds:
                data.append(check_error(rdtdata, obsrefs[self.rdtrefs]))
            if Need.GLOBALEMIT in obsneeds:
                data.extend(*globemit)
            if Need.LOCALEMIT in obsneeds:
                data.append(locemit)
            return obs.evaluate(*data, initial=initial, **(obs.eval_kw | kwargs))

        @frequency_control
        def ringeval(ring: Lattice, **dpdctdf):
            """Optics computations."""
            keep_lattice = False
            trajs = orbits = rgdata = eldata = emdata = mxdata = None
            geodata = rdtdata = locemit = None
            globemit = (None, None)
            twiss_in = kw.get("twiss_in")
            o0 = kw.get("orbit", getattr(twiss_in, "closed_orbit", None))
            needs = self.needs
            needs_o0 = (needs & self._needs_orbit) and (o0 is None)

            if Need.TRAJECTORY in needs:
                # Trajectory computation
                r_in = kw.get("r_in", np.zeros(6))
                r_out = internal_lpass(ring, r_in.copy(), 1, refpts=self.passrefs)
                trajs = r_out[:, :, :, 0].T
                keep_lattice = True

            if Need.ORBIT in needs or needs_o0:
                # Closed orbit computation
                try:
                    o0, orbits = ring.find_orbit(
                        refpts=self.orbitrefs,
                        orbit=o0,
                        keep_lattice=keep_lattice,
                        **dpdctdf,
                    )
                except AtError as err:
                    orbits = mxdata = rgdata = eldata = emdata = err
                else:
                    keep_lattice = True

            if Need.MATRIX in needs and o0 is not None:
                # Transfer matrix computation
                find_m = ring.find_m66 if ring.is_6d else ring.find_m44
                # noinspection PyUnboundLocalVariable
                _, mxdata = find_m(
                    refpts=self.matrixrefs,
                    orbit=o0,
                    keep_lattice=keep_lattice,
                    **dpdctdf,
                )
                keep_lattice = True

            if (needs & self._needs_optics) and o0 is not None:
                # Linear optics computation
                try:
                    _, rgdata, eldata = ring.get_optics(
                        refpts=self.opticsrefs,
                        orbit=o0,
                        keep_lattice=keep_lattice,
                        get_chrom=Need.CHROMATICITY in needs,
                        get_w=Need.W_FUNCTIONS in needs,
                        twiss_in=twiss_in,
                        method=kw.get("method", linopt6),
                        **dpdctdf,
                    )
                except AtError as err:
                    rgdata = eldata = err
                else:
                    keep_lattice = True

            if Need.GEOMETRY in needs:
                # Geometry computation
                geodata, _ = ring.get_geometry()

            if Need.RDT in needs:
                # RDT computation
                try:
                    _, _, rdtdata = ring.get_rdts(
                        refpts=self.rdtrefs,
                        rdt_type=self._rdt_type,
                        second_order=Need.RDT_2ND_ORDER in needs,
                        use_mp=kw.get("use_mp", False),
                        pool_size=kw.get("pool_size"),
                    )
                except Exception as err:
                    rdtdata = err

            if Need.EMITTANCE in needs and o0 is not None:
                # Emittance computation
                rpar = (
                    ring.envelope_parameters
                    if ring.is_6d
                    else ring.radiation_parameters
                )
                try:
                    emdata = rpar(orbit=o0, **dpdctdf)
                except Exception as err:
                    emdata = err

            if needs & {Need.LOCALEMIT, Need.GLOBALEMIT}:
                # ohmi_envelope computation
                orbit6 = o0 if ring6 is ring else None
                try:
                    *globemit, locemit = ring6.ohmi_envelope(
                        refpts=self.emitrefs, orbit=orbit6
                    )
                except Exception as err:
                    globemit = (err, err)
                    locemit = err

            return (
                trajs,
                orbits,
                rgdata,
                eldata,
                emdata,
                mxdata,
                geodata,
                rdtdata,
                globemit,
                locemit,
            )

        if ring is not None:
            eval_kw["ring"] = ring
        kw = self.eval_kw | eval_kw
        ring = kw.pop("ring", None)

        if not self._inited or initial:
            self._setup(ring)

        if ring is not None:
            momargs = {}
            for key in ["dp", "dct", "df"]:
                v = kw.get(key)
                if v is not None:
                    momargs[key] = v
            ring6 = set_6d(ring, **momargs)
            ring4 = set_4d(ring)
            (
                trajs,
                orbits,
                rgdata,
                eldata,
                emdata,
                mxdata,
                geodata,
                rdtdata,
                globemit,
                locemit,
            ) = ringeval(ring, **momargs)
        else:
            ring4 = ring6 = ring

        return _ObsResults(obseval(ob, **kw) for ob in self)

    def check(self) -> bool:
        """Check if all observables are evaluated.

        Returns:
            ok: :py:obj:`True` if evaluation is done, :py:obj:`False` otherwise

        Raises:
            AtError:    any value is doubtful: evaluation failed, empty value…
        """
        return all(obs.check() for obs in self)

    @property
    def axis_label(self) -> str:
        """y-axis label combining the axis_label of all observables (read only)."""
        labs = {obs.axis_label for obs in self if obs.axis_label is not None}
        return ", ".join(labs)

    # noinspection PyProtectedMember
    def exclude(self, obsname: str, excluded: Refpts):
        """Set the excluded mask on the selected observable."""
        for obs in self:
            if obs.name == obsname and isinstance(obs, ElementObservable):
                obs._excluded = excluded
        self._inited = False

    def _lookup(self, *ids: int | str) -> list[Observable]:
        """Observable lookup function."""

        def select(obsid):
            if isinstance(obsid, str):
                for obs in self:
                    if obs.name == obsid:
                        return obs
                raise KeyError(obsid)
            else:
                return self[obsid]

        if ids:
            return [select(oid) for oid in ids]
        else:
            return self

    def _collect(self, attrname: str, *obsid: str | int, err: float | None = None):
        def val(obs):
            try:
                res = getattr(obs, attrname)
            except AtError:
                if err is None:
                    raise
                else:
                    # noinspection PyProtectedMember
                    shp = obs._shape
                    res = err if shp is None else np.broadcast_to(err, shp)
            return res

        obslist = self._lookup(*obsid)
        return tuple(val(obs) for obs in obslist)

    def get_shapes(self, *obsid: str | int) -> tuple:
        """Return the shapes of all values.

        Args:
            *obsid: name or index of selected observables (Default all)
        """
        return self._collect("_shape", *obsid)

    def get_flat_shape(self, *obsid: str | int) -> tuple[int]:
        """Return the shape of the flattened values.

        Args:
            *obsid: name or index of selected observables (Default all)
        """
        vals = (
            reduce(lambda x, y: x * y, shp, 1)
            for shp in self._collect("_shape", *obsid)
        )
        return (sum(vals),)

    def get_values(self, *obsid: str | int, err: float | None = None) -> tuple:
        """Return the values of observables.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.

        Raises:
            Exception: Any exception raised during evaluation, unless *err* has been
              set.
        """
        return self._collect("value", *obsid, err=err)

    def get_flat_values(
        self, *obsid: str | int, err: float | None = None, order: str = "F"
    ) -> npt.NDArray[float]:
        """Return a 1-D array of Observable values.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
            order:  Ordering for reshaping. See :py:func:`~numpy.reshape`
        """
        return _flatten(self._collect("value", *obsid, err=err), order=order)

    def get_weighted_values(self, *obsid: str | int, err: float | None = None) -> tuple:
        """Return the weighted values of observables.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
        """
        return self._collect("weighted_value", *obsid, err=err)

    def get_flat_weighted_values(
        self, *obsid: str | int, err: float | None = None, order: str = "F"
    ) -> npt.NDArray[float]:
        """Return a 1-D array of Observable weighted values.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
            order:  Ordering for reshaping. See :py:func:`~numpy.reshape`
        """
        return _flatten(self._collect("weighted_value", *obsid, err=err), order=order)

    def get_deviations(self, *obsid: str | int, err: float | None = None) -> tuple:
        """Return the deviations from target values.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
        """
        return self._collect("deviation", *obsid, err=err)

    def get_flat_deviations(
        self, *obsid: str | int, err: float | None = None, order: str = "F"
    ) -> npt.NDArray[np.float64]:
        """Return a 1-D array of deviations from target values.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
            order:  Ordering for reshaping. See :py:func:`~numpy.reshape`
        """
        return _flatten(self._collect("deviation", *obsid, err=err), order=order)

    def get_weighted_deviations(
        self, *obsid: str | int, err: float | None = None
    ) -> tuple:
        """Return the weighted deviations from target values.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
        """
        return self._collect("weighted_deviation", *obsid, err=err)

    def get_flat_weighted_deviations(
        self, *obsid: str | int, err: float | None = None, order: str = "F"
    ) -> npt.NDArray[float]:
        """Return a 1-D array of weighted deviations from target values.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
            order:  Ordering for reshaping. See :py:func:`~numpy.reshape`
        """
        return _flatten(
            self._collect("weighted_deviation", *obsid, err=err), order=order
        )

    def get_weights(self, *obsid: str | int) -> tuple:
        """Return the weights of observables.

        Args:
            *obsid: name or index of selected observables (Default all)
        """
        return self._collect("weight", *obsid)

    def get_flat_weights(
        self, *obsid: str | int, order: str = "F"
    ) -> npt.NDArray[float]:
        """Return a 1-D array of Observable weights.

        Args:
            *obsid: name or index of selected observables (Default all)
            order:  Ordering for reshaping. See :py:func:`~numpy.reshape`
        """
        return _flatten(self._collect("weight", *obsid), order=order)

    def get_residuals(self, *obsid: str | int, err: float | None = None) -> tuple:
        """Return the residuals of observables.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
        """
        return self._collect("residual", *obsid, err=err)

    def get_sum_residuals(self, *obsid: str | int, err: float | None = None) -> float:
        """Return the sum of residual values.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
        """
        return sum(np.sum(res) for res in self._collect("residual", *obsid, err=err))

    def get_targets(self, *obsid: str | int, err: float | None = None) -> tuple:
        """Return the target values of observables.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
                default, an Exception is raised.
        """
        return self._collect("target", *obsid, err=err)

    def get_flat_targets(self, *obsid: str | int) -> npt.NDArray[float]:
        """Return a 1-D array of target values of observables.

        Args:
            *obsid: name or index of selected observables (Default all)
            err:    Default observable value to be used when the evaluation failed. By
              default, an Exception is raised.
        """
        return _flatten(self._collect("target", *obsid))

    shapes = property(get_shapes, doc="Shapes of all values")
    flat_shape = property(get_flat_shape, doc="Shape of the flattened values")
    values = property(get_values, doc="values of all observables")
    flat_values = property(get_flat_values, doc="1-D array of Observable values")
    weighted_values = property(
        get_weighted_values, doc="Weighted values of all observables"
    )
    flat_weighted_values = property(
        get_flat_weighted_values, doc="1-D array of Observable weighted values"
    )
    deviations = property(get_deviations, doc="Deviations from target values")
    flat_deviations = property(
        get_flat_deviations, doc="1-D array of deviations from target value"
    )
    weighted_deviations = property(
        get_weighted_deviations, doc="Weighted deviations from target values"
    )
    flat_weighted_deviations = property(
        get_flat_weighted_deviations,
        doc="1-D array of weighted deviations from target values",
    )
    weights = property(get_weights, doc="Weights of all observables")
    flat_weights = property(get_flat_weights, doc="1-D array of Observable weights")
    residuals = property(get_residuals, doc="Residuals of all observable")
    sum_residuals = property(get_sum_residuals, doc="Sum of all residual values")
    targets = property(get_targets, doc="Target values of all observables")
    flat_targets = property(get_flat_targets, doc="1-D array of target values")


class EvaluationVariable(ItemVariable):
    r"""A reference to a parameter given to the ObservableList.evaluate method.

    The variable drives the default value of a :py:meth:`.ObservableList.evaluate`
    keyword argument.
    """

    def __init__(self, obslist: ObservableList, key, *keys):
        # noinspection PyUnresolvedReferences
        """
        Args:
            obslist:    The :py:class:`.ObservableList` to control,
            key:        Index or attribute name of the variable.  A :py:class:`str`
              argument is interpreted as a dictionary key. Attribute names must be
              decorated with ``attr_(attrname)`` to distinguish them from directory
              keys.
            *keys:      additional sequence of indices or attribute names allowing to
              extract elements deeper in the object structure.

        Keyword Args:
            name (str):     Name of the Variable. Default: ``''``
            bounds (tuple[float, float]):   Lower and upper bounds of the
              variable value. Default: (-inf, inf)
            delta (float):  Step. Default: 1.0

        Example:
            Create a *twiss_in* input for computing optics in transfer-line mode:

            >>> twiss_in = {"alpha": np.zeros(2), "beta": np.array([9.0, 2.5])}

            Create the :py:class:`.ObservableList`:

            >>> obs = at.ObservableList(
            ...     [
            ...         at.LocalOpticsObservable([0], "beta", plane="x"),
            ...         at.LocalOpticsObservable([0], "beta", plane="y"),
            ...     ],
            ...     ring=ring,
            ...     dp=0.01,
            ...     orbit=np.zeros(6),
            ...     twiss_in=twiss_in,
            ... )

            Create a variable controlling :math:`\\delta`:

            >>> v3 = at.EvaluationVariable(obs, "dp")
            >>> v3.value
            0.01

            Create a variable controlling :math:`p_x`:

            >>> v2 = at.EvaluationVariable(obs, "orbit", 1)
            >>> v2.value
            np.float64(0.0)

            Create a variable controlling :math:`\\beta_x`:

            >>> v1 = at.EvaluationVariable(obs, "twiss_in", "beta", 0)
            >>> v1.value
            np.float64(9.0)
        """
        obslist.eval_kw.setdefault(key, 0.0)
        super().__init__(obslist.eval_kw, key, *keys)
