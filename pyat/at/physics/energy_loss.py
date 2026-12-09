from __future__ import annotations

__all__ = ["ELossMethod", "get_energy_loss", "get_timelag_fromU0", "set_cavity_phase"]

from enum import Enum
from warnings import warn
from collections.abc import Sequence

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from at.constants import clight, _cgamma
from at.lattice import Lattice, Dipole, Wiggler, RFCavity, Refpts, EnergyLoss
from at.lattice import Collective, SimpleQuantDiff, QuantumDiffusion
from at.lattice import SimpleRadiation, VariableThinMultipole
from at.lattice import check_radiation, AtError, AtWarning, All
from at.lattice import get_bool_index, set_value_refpts
from at.lattice import DConstant

_EXCLUDED = [Collective, SimpleQuantDiff, QuantumDiffusion]


class ELossMethod(Enum):
    """methods for the computation of energy losses."""

    #: The losses are obtained from
    #: :math:`E_{loss}=C_\gamma/2\pi . E^4 . I_2`.
    #: Takes into account bending magnets and wigglers.
    INTEGRAL = 1
    #: The losses are obtained by tracking without cavities.
    #: Needs radiation ON, takes into account all radiating elements
    TRACKING = 2


def get_energy_loss(
    ring: Lattice, method: ELossMethod | None = ELossMethod.INTEGRAL, orbit6=None
) -> float:
    """Computes the energy loss per turn.

    Parameters:
        ring:           Lattice description
        method:         Method for energy loss computation.
          See :py:class:`ELossMethod`.
        orbit6:         6d orbit to use as initial condition for tracking

    Returns:
        eloss (float):  Energy loss per turn [eV]
    """

    # noinspection PyShadowingNames
    def integral(ring):
        """Losses = Cgamma / 2pi * EGeV^4 * i2."""

        def wiggler_i2(wiggler: Wiggler):
            rhoinv = wiggler.Bmax / ring.BRho
            coefh = wiggler.By[1, :]
            coefv = wiggler.Bx[1, :]
            return (
                wiggler.Length
                * (np.sum(coefh * coefh) + np.sum(coefv * coefv))
                * rhoinv**2
                / 2
            )

        def dipole_i2(dipole: Dipole):
            return dipole.BendingAngle**2 / dipole.Length

        def eloss_i2(eloss: EnergyLoss):
            return eloss.EnergyLoss / coef

        def simplerad_i2(simplerad: SimpleRadiation):
            return simplerad.U0 / coef

        i2 = 0.0
        coef = _cgamma(ring.particle) / 2.0 / np.pi * ring.energy**4 * ring.beta**3
        for el in ring:
            if isinstance(el, Dipole):
                i2 += dipole_i2(el)
            elif isinstance(el, Wiggler) and el.PassMethod != "DriftPass":
                i2 += wiggler_i2(el)
            elif isinstance(el, EnergyLoss) and el.PassMethod != "IdentityPass":
                i2 += eloss_i2(el)
            elif isinstance(el, SimpleRadiation):
                i2 += simplerad_i2(el)
        e_loss = coef * i2
        return e_loss

    # noinspection PyShadowingNames
    @check_radiation(True)
    def tracking(ring, orbit6):
        """Losses from tracking."""
        energy = ring.energy
        particle = ring.particle
        delta = 0.0

        if len(ring[SimpleRadiation]) > 0:
            return ring[SimpleRadiation][0].U0
        else:
            try:
                ring = ring.disable_6d(*_EXCLUDED, copy=True)
                for e in ring[VariableThinMultipole]:
                    e.disable()
                if orbit6 is None:
                    o6, *_ = ring.find_orbit(method=ELossMethod.INTEGRAL)
                else:
                    o6 = orbit6
                o6l, *_ = ring.disable_6d(RFCavity, copy=True).track(o6)
                for e in ring[VariableThinMultipole]:
                    e.enable()
                delta = np.squeeze(o6l)[4] - o6[4]
                # Particle lost within a turn
                if np.isnan(o6l[0]):
                    _, o6a = ring.find_orbit(method=ELossMethod.INTEGRAL, refpts=All)
                    de = o6a[1:, 4] - o6a[:-1, 4]
                    cavs = ring.get_bool_index(RFCavity)[:-1]
                    delta = np.sum(de[~cavs])
            except AtError:
                delta = 0.0
                msg = (
                    "Closed orbit not found, falling back to energy loss "
                    "calculation excluding orbit effects"
                )
                warn(AtWarning(msg), stacklevel=2)
                for e in ring:
                    if e.PassMethod.endswith("RadPass"):
                        ot = e.track(np.zeros(6), energy=energy, particle=particle)
                        delta += ot[4]
            return -delta * ring.beta**2 * energy

    if isinstance(method, str):
        method = ELossMethod[method.upper()]
        warn(FutureWarning(f"You should use {method!s}"), stacklevel=2)
    if method is ELossMethod.INTEGRAL:
        return ring.periodicity * integral(ring)
    elif method == ELossMethod.TRACKING:
        return ring.periodicity * tracking(ring, orbit6)
    else:
        err_string = f"Invalid method: {method}"
        raise AtError(err_string)


def _rf_phase(
    ring: Lattice,
    u0: float | None = None,
    voltage: float | None = None,
    slip_factor: float | None = None,
) -> float:
    """RF phase π - phi_s of the synchronous particle, with energy gain q·voltage.

    Arguments default to the values of *ring*.
    """
    if u0 is None:
        u0 = get_energy_loss(ring)
    if voltage is None:
        voltage = ring.rf_voltage
    if slip_factor is None:
        slip_factor = ring.disable_6d(copy=True).slip_factor
    energy_gain = ring.particle.charge * voltage
    rf_phase = np.arcsin(u0 / abs(energy_gain))
    if slip_factor > 0.0:
        rf_phase = np.pi - rf_phase
    if energy_gain > 0.0:
        rf_phase -= np.pi
    return rf_phase


def _synchronous_points(
    freq: np.ndarray,
    Vc: np.ndarray,
    tl0: np.ndarray,
    u0: float,
    *,
    slip_factor: float,
    beta: float = 1.0,
    npoints: int = 128,
    ts_tol: float = 1.0e-9,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Find all the zeros of the energy balance over one main RF period."""
    k = 2.0 * np.pi * freq / (beta * clight)
    potential_sign = -1.0 if slip_factor > 0.0 else 1.0

    def dE(ct):
        return np.sum(Vc * np.sin(k * np.subtract.outer(ct, tl0)), axis=-1)

    def g(ct):
        return dE(ct) - u0

    def Vp(ct):
        integ = np.sum(-Vc / k * np.cos(k * np.subtract.outer(ct, tl0)), axis=-1)
        return potential_sign * (u0 * ct - integ)

    imain = np.argmin(freq)
    period = beta * clight / freq[imain]
    ct0 = tl0[imain] - 0.5 * period
    nsteps = int(np.ceil(npoints * np.amax(freq) / freq[imain]))
    step = period / (nsteps - 1)
    ctg = ct0 + np.linspace(0.0, period, nsteps)
    ctg = np.concatenate(([ctg[0] - step], ctg, [ctg[-1] + step]))
    gg = g(ctg)

    def extremum(j):
        sign = np.sign(dg[j - 1])
        res = minimize_scalar(
            lambda x: -sign * g(x),
            bounds=(ctg[j - 1], ctg[j + 1]),
            method="bounded",
            options={"xatol": ts_tol * period},
        )
        return res.x

    dg = np.diff(gg)
    iext = np.flatnonzero(dg[:-1] * dg[1:] < 0.0) + 1
    ctext = np.array([extremum(j) for j in iext])
    if len(ctext) > 0:
        ctg = np.sort(np.concatenate((ctg, ctext)))
        gg = g(ctg)
    dE_max = np.amax(gg) + u0
    nonzero = gg != 0.0
    ctg = ctg[nonzero]
    gg = gg[nonzero]

    positive = gg > 0.0
    idx = np.flatnonzero(positive[:-1] != positive[1:])

    ct = np.array([brentq(g, ctg[j], ctg[j + 1], xtol=ts_tol * period) for j in idx])
    in_period = (ct >= ct0 - 0.5 * step) & (ct < ct0 + period - 0.5 * step)
    ct = ct[in_period]
    idx = idx[in_period]
    kind = np.where(positive[idx] != (slip_factor > 0.0), 1, -1)
    potential = Vp(ct)
    depth = np.full(len(ct), np.nan)

    ctu = ct[kind == -1]
    if len(ctu) > 0:
        ctu = np.concatenate((ctu - period, ctu, ctu + period))
        for i in np.flatnonzero(kind == 1):
            left = ctu[ctu < ct[i]][-1]
            right = ctu[ctu > ct[i]][0]
            barrier = np.amin(Vp(np.array([left, right])))
            depth[i] = barrier - potential[i]
    return ct, kind, depth, dE_max


# noinspection PyPep8Naming
def get_timelag_fromU0(
    ring: Lattice,
    *,
    method: ELossMethod | None = ELossMethod.TRACKING,
    cavpts: Refpts | None = None,
    ts_tol: float | None = None,
) -> tuple[Sequence[float], float]:
    """
    Get the TimeLag attribute of RF cavities based on frequency,
    voltage and energy loss per turn, so that the synchronous phase is zero.
    Used in set_cavity_phase().

    With several frequencies, all the synchronous points over one period of
    the lowest frequency are computed (see :py:func:`_synchronous_points`).
    Among the stable ones, the deepest potential well is selected. A warning
    is issued when there are several.

    Parameters:
        ring:               Lattice description
        method:             Method for energy loss computation.
          See :py:class:`ELossMethod`.
        cavpts:             Cavity location. If None, use all cavities.
          This allows to ignore harmonic cavities.
        ts_tol: tolerance on the synchronous position, as a fraction of the
          period of the lowest frequency, default is 1.0e-9.
          The default can be changed by setting `at.DConstant.TStol`
    Returns:
        timelag (float):    (ncav,) array of *Timelag* values
        ts (float):         Time difference with the present value
    """

    def singlev(values):
        vals = np.unique(values)
        if len(vals) > 1:
            err_string = "values not equal for all cavities"
            raise AtError(err_string)
        return vals[0]

    if cavpts is None:
        cavpts = get_bool_index(ring, RFCavity)
    if ts_tol is None:
        ts_tol = DConstant.TStol
    u0 = get_energy_loss(ring, method=method) / ring.periodicity
    freq = np.array([cav.Frequency for cav in ring.select(cavpts)])
    if np.any(freq <= 0.0):
        err_string = "All cavities must have a positive frequency"
        raise AtError(err_string)
    voltages = np.array([cav.Voltage for cav in ring.select(cavpts)])
    Vc = ring.particle.charge * voltages
    tl0 = np.array([cav.TimeLag for cav in ring.select(cavpts)])
    try:
        frf = singlev(freq)
        tml = singlev(tl0)
    except AtError:
        ratio = freq / np.amin(freq)
        if not np.allclose(ratio, np.round(ratio), rtol=0.0, atol=1.0e-9):
            msg = (
                "Cavity frequencies are not all multiples of the lowest one: "
                "only one period of the lowest frequency is searched for Phis"
            )
            warn(AtWarning(msg), stacklevel=2)
        ct, kind, depth, dE_max = _synchronous_points(
            freq,
            Vc,
            tl0,
            u0,
            beta=ring.beta,
            slip_factor=ring.disable_6d(copy=True).slip_factor,
            ts_tol=ts_tol,
        )
        if dE_max <= u0:
            err_string = (
                f"The Max. energy gain ({dE_max * ring.periodicity:.3e} eV) is lower "
                f"than the radiation losses ({u0 * ring.periodicity:.3e} eV)."
            )
            raise AtError(err_string) from None
        ct = ct[kind == 1]
        depth = depth[kind == 1]
        if len(ct) == 0:
            err_string = "No stable solution found for Phis: check RF settings"
            raise AtError(err_string)
        best = np.argmax(depth)
        if len(ct) > 1:
            msg = "More than one stable solution found for Phis: check RF settings"
            warn(AtWarning(msg), stacklevel=2)
        ts = -ct[best]
        timelag = ts + tl0
    else:
        vrf = np.sum(Vc)
        if u0 > abs(vrf):
            v1 = ring.periodicity * abs(vrf)
            v2 = ring.periodicity * u0
            err_string = (
                f"The RF voltage ({v1:.3e} eV) is lower than "
                f"the radiation losses ({v2:.3e} eV)."
            )
            raise AtError(err_string)

        rf_phase = _rf_phase(ring, u0, np.sum(voltages))
        timelag = ring.beta * clight / (2 * np.pi * frf) * rf_phase
        ts = timelag - tml
        timelag *= np.ones(ring.refcount(cavpts))
    return timelag, ts


def set_cavity_phase(
    ring: Lattice,
    *,
    method: ELossMethod = ELossMethod.TRACKING,
    refpts: Refpts | None = None,
    cavpts: Refpts | None = None,
    copy: bool = False,
) -> None:
    """
    Adjust the TimeLag attribute of RF cavities based on frequency,
    voltage and energy loss per turn, so that the synchronous phase is zero.
    An error occurs if all cavities do not have the same frequency.

    .. Warning::

       This function changes the time reference, this should be avoided

    Parameters:
        ring:       Lattice description
        method:     Method for energy loss computation.
          See :py:class:`ELossMethod`.
        cavpts:     Cavity location. If None, use all cavities.
          This allows to ignore harmonic cavities.
        copy:       If True, returns a shallow copy of ring with new
          cavity elements. Otherwise, modify ring in-place.
    """
    # refpts is kept for backward compatibility
    if cavpts is None and refpts is not None:
        warn(FutureWarning('You should use "cavpts" instead of "refpts"'), stacklevel=2)
        cavpts = refpts
    elif cavpts is None:
        cavpts = get_bool_index(ring, RFCavity)
    timelag, _ = get_timelag_fromU0(ring, method=method, cavpts=cavpts)
    set_value_refpts(ring, cavpts, "TimeLag", timelag, copy=copy)


Lattice.get_energy_loss = get_energy_loss
Lattice.energy_loss = property(get_energy_loss)
Lattice.set_cavity_phase = set_cavity_phase
