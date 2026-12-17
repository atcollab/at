"""
Non-linear optics.
"""

from collections.abc import Sequence
import numpy as np
from scipy.special import factorial
import warnings

from ..lattice import Lattice, AtError, DeltaQ, AtWarning
from ..tracking import internal_lpass
from .harmonic_analysis import get_tunes_harmonic
from .linear import get_chrom, get_tune, linopt4, linopt6
from .orbit import Orbit, find_orbit

__all__ = ["chromaticity", "detuning", "gen_detuning_elem", "tunes_vs_amp"]


def tunes_vs_amp(
    ring: Lattice,
    amp: Sequence[float] | None = None,
    dim: int = 0,
    nturns: int = 512,
    dp: float = None,
    **kwargs,
) -> np.ndarray:
    r"""Generates a range of tunes for varying x, y, or z amplitudes.

    Parameters:
        ring:               Lattice description
        amp:                Oscillation amplitude. If amp is None the
                            tunes are calculated from :py:func:`.linopt6`
                            else tracking is used
        dim:                Coordinate index of the oscillation
        nturns:             Number of turns
        method:             ``'laskar'`` or ``'fft'``. Default: ``'laskar'``
        num_harmonics:      Number of harmonic components to compute (before
                            mask applied)
        fmin:               Lower bound for tune
        fmax:               Upper bound for tune
        hann:               Turn on Hanning window. Default: :py:obj:`False`

    Returns:
        tunes (ndarray):    Array of tunes qx, qy with shape (len(amp), 2)
    """

    def _gen_part(ring, amp, dim, orbit, ld, nturns):
        invx = np.array(
            [
                [1 / np.sqrt(ld["beta"][0]), 0],
                [ld["alpha"][0] / np.sqrt(ld["beta"][0]), np.sqrt(ld["beta"][0])],
            ]
        )

        invy = np.array(
            [
                [1 / np.sqrt(ld["beta"][1]), 0],
                [ld["alpha"][1] / np.sqrt(ld["beta"][1]), np.sqrt(ld["beta"][1])],
            ]
        )
        part = np.array([orbit] * len(amp)).T + 1.0e-6
        part[dim, :] += amp
        part = internal_lpass(ring, part, nturns=nturns)
        sh = part.shape
        partx = np.reshape(part[0, :], (sh[1], sh[3]))
        partxp = np.reshape(part[1, :], (sh[1], sh[3]))
        party = np.reshape(part[2, :], (sh[1], sh[3]))
        partyp = np.reshape(part[3, :], (sh[1], sh[3]))
        px = np.array([np.matmul(invx, [partx[i], partxp[i]]) for i in range(len(amp))])
        py = np.array([np.matmul(invy, [party[i], partyp[i]]) for i in range(len(amp))])
        return px[:, 0, :] - 1j * px[:, 1, :], py[:, 0, :] - 1j * py[:, 1, :]

    l0, bd, _ = linopt6(ring, dp=dp)
    orbit = l0["closed_orbit"]
    tunes = bd["tune"]

    if amp is not None:
        partx, party = _gen_part(ring, amp, dim, orbit, l0, nturns)
        qx = get_tunes_harmonic(partx, **kwargs)
        qy = get_tunes_harmonic(party, **kwargs)
        tunes = np.vstack((qx, qy)).T
        
    return np.array(tunes)


def detuning(
    ring: Lattice,
    xm: float = 0.3e-4,
    ym: float = 0.3e-4,
    npoints: int = 3,
    nturns: int = 512,
    dp: float = None,
    minQ_res_sep: float = 1e-3,
    **kwargs,
) -> tuple:
    """Compute the tunes for a sequence of amplitudes.

    This function uses :py:func:`tunes_vs_amp` to compute the tunes for
    the specified amplitudes. Then it fits this data and returns
    the detuning coefficiant dQx/Jx, dQy/Jx, dQx/Jy, dQy/Jy and the
    qx, qy arrays versus x, y arrays.

    Tracking is done in 4D.

    Parameters:
        ring: Lattice description
        xm: Maximum x amplitude
        ym: Maximum y amplitude
        npoints: Number of points in each plane
        nturns: Number of turns for tracking
        method: ``'laskar'`` or ``'fft'``. Default: ``'laskar'``
        num_harmonics: Number of harmonic components to compute
            (before mask applied)
        fmin: Lower bound for tune
        fmax: Upper bound for tune
        hann: Turn on Hanning window. Default: :py:obj:`False`
        minQ_res_sep:  In the presence of coupling, the fitting of the
                       detuning coefficients can become innaccurate.
                       This is the minimum tune distance from
                       a coupling resonance before a warning is thrown. 
                       
    Returns:
        q0 (ndarray): qx, qy from horizontal and vertical amplitude scans.
                      Fit results with shape (2, 2). Only the fractional part
                      is returned
        q1 (ndarray): Amplitude detuning coefficients with shape (2, 2)
                      ``[[dQx/dJx, dQy/dJx], [dQx/dJy, dQy/dJy]]``
        x (ndarray): x amplitudes (npoints, )
        q_dx (ndarray): qx, qy tunes as a function of x amplitude (npoints, 2)
                        Only the fractional parts are returned
        y (ndarray): y amplitudes (npoints, )
        q_dy (ndarray): qx, qy tunes as a function of y amplitude (npoints, 2)
                        Only the fractional parts are returned
    """
    ring4d = ring.disable_6d(copy=True)

    lindata0, *_ = linopt4(ring4d, dp=dp)
    gamma = (1 + lindata0.alpha * lindata0.alpha) / lindata0.beta

    _x = np.linspace(-xm, xm, npoints)
    _y = np.linspace(-ym, ym, npoints)
    _x2 = _x * _x
    _y2 = _y * _y

    q_dx = tunes_vs_amp(ring4d, amp=_x, dim=0, nturns=nturns, dp=dp, **kwargs)
    q_dy = tunes_vs_amp(ring4d, amp=_y, dim=2, nturns=nturns, dp=dp, **kwargs)
    q_dx, _ = np.modf(q_dx * ring4d.periodicity)
    q_dy, _ = np.modf(q_dy * ring4d.periodicity)

    def _check_coupling(q_arr, minQ_res_sep=minQ_res_sep):     
        check_sum = np.any(np.abs(q_arr[:,0] + q_arr[:,1]) < minQ_res_sep)
        check_diff = np.any(np.abs(q_arr[:,0] - q_arr[:,1]) < minQ_res_sep)

        if check_sum or check_diff:
            msg = f"Approaching a coupling resonance, detuning values may be innaccurate"
            warnings.warn(AtWarning(msg), stacklevel=1)
        
    _check_coupling(q_dx)
    _check_coupling(q_dy)
    
    idx = np.isfinite(q_dx[:, 0]) & np.isfinite(q_dx[:, 1])
    idy = np.isfinite(q_dy[:, 0]) & np.isfinite(q_dy[:, 1])

    f_x = np.polyfit(_x2[idx], q_dx[idx], 1)
    f_y = np.polyfit(_y2[idy], q_dy[idy], 1)

    q_0 = np.array([[f_x[1, 0], f_x[1, 1]], [f_y[1, 0], f_y[1, 1]]])
    q_1 = np.array(
        [
            [2 * f_x[0, 0] / gamma[0], 2 * f_x[0, 1] / gamma[0]],
            [2 * f_y[0, 0] / gamma[1], 2 * f_y[0, 1] / gamma[1]],
        ]
    )

    return q_0, q_1, _x, q_dx, _y, q_dy


def chromaticity(
    ring: Lattice,
    method: str = "linopt",
    dpm: float = 0.02,
    npoints: int = 11,
    order: int = 3,
    dp: float = 0,
    **kwargs,
):
    r"""Computes the non-linear chromaticities.

    This function computes the tunes for the specified momentum offsets.
    Then it fits this data and returns the chromaticity up to the given
    order (npoints>order).

    Parameters:
        ring:       Lattice description
        method:     ``'linopt'`` (dfault) returns the tunes from the
          :py:func:`linopt6` function,

          ``'fft'`` tracks a single particle and computes the tunes with fft,

          ``'laskar'`` tracks a single particle and computes the tunes with
          NAFF.
        dpm:        Maximum momentum deviation
        npoints:    Number of momentum deviations
        order:      Order of the fit
        dp:         Central momentum deviation

    Returns:
        fit (ndarray): Horizontal Vertical polynomial coefficients
                       from ``np.polyfit`` of shape (2, order+1).
                       The polynomial coefficients are multiplied by
                       ```k!``` where ```k``` is the order of the
                       coefficient.
        dpa: dp array of shape (npoints,)
        qz: tune array of shape (npoints, 2)
    """
    if order == 0:
        return get_chrom(ring, dp=dp, **kwargs)
    elif order > npoints - 1:
        msg = f"order should be smaller than npoints-1={npoints-1}"
        raise ValueError(msg)
    else:
        dpa = np.linspace(-dpm, dpm, npoints)
        qz = []
        dpf = []
        for dpi in dpa:
            try:
                qi = get_tune(ring, method=method, dp=dp + dpi, **kwargs)
                qz.append(qi)
                dpf.append(dpi)
            except AtError:
                msg = f"Unstable ring, skip step dp={dpi}"
                warnings.warn(AtWarning(msg), stacklevel=1)
        fit = np.polyfit(dpf, qz, order)[::-1]
        fitx = fit[:, 0] * factorial(np.arange(order + 1))
        fity = fit[:, 1] * factorial(np.arange(order + 1))
        return np.array([fitx, fity]), dpf, np.array(qz)


def gen_detuning_elem(
    ring: Lattice,
    orbit: Orbit | None = None,
    orbit6: Orbit | None = None,
    qpx: Sequence[float] | None = None,
    qpy: Sequence[float] | None = None,
    detuning_coeff: Sequence[float] | None = None,
    alphac: Sequence[float] | None = None,
    dp: float = None,
) -> DeltaQ:
    """Generates a detuning element.

    The detuning coefficients and chromaticities are computed in using the 4D
    lattice model if they are not provided by the user.

    Parameters:
        ring:           Lattice description
        orbit:          Avoids looking for initial the closed orbit if it is
          already known ((6,) array).
        qpx:            horizontal chromatic detuning coefficients. Default None.
          If specified qpy should also be provided, if not first order term computed
          automatically from ring. Higher order terms can be calculated with
          physics.chromaticity()
        qpy:            vertical chromatic detuning coefficients. Default None.
          If specified qpy should also be provided, if not first order term computed
          automatically from ring. Higher order terms can be calculated with
          physics.chromaticity()
        detuning_coeff: First order amplitude detuning coefficients
          [dQx/dJx, dQx/dJy, dQy/dJy]. Default None: coefficient computer from ring.
          Can be claculated with physics.detuning()
        alphac: Higher order momentum compaction factor. Default None. Can be
          Can be claculated with physics.mcf()

    Returns:
        nonlin_elem:     DeltaQ Element reproducing the detuning of the ring with
          amplitude and momentum
    """
    ringnorad = ring.disable_6d(copy=True)
    ringrad = ring.enable_6d(copy=True)
    if (qpx is None and qpy is not None) or (qpy is None and qpx is not None):
        msg = (
            "Both transverse planes have to be provided for"
            "manual non-linear chromaticity input"
        )
        raise AtError(msg)
    elif qpx is None and qpy is None:
        qpx, qpy = get_chrom(ringnorad)[:2]

    if detuning_coeff is None:
        _, r1, *_ = detuning(ringnorad, xm=1.0e-4, ym=1.0e-4, npoints=3)
        detuning_coeff = [r1[0][0], r1[0][1], r1[1][1]]

    if orbit is None:
        orbit, _ = find_orbit(ringnorad, dp=dp)

    if orbit6 is None:
        orbit6, _ = find_orbit(ringrad, dp=dp)

    ld_norad, _, _ = ringnorad.linopt6(get_chrom=False, orbit=orbit, dp=dp)
    ld_rad, _, _ = ringrad.linopt6(get_chrom=False, orbit=orbit6, dp=dp)

    nonlin_elem = DeltaQ(
        "NonLinear",
        ld_norad.beta,
        ld_norad.alpha,
        ld_norad.dispersion,
        ld_rad.beta,
        ld_rad.alpha,
        ld_rad.dispersion,
        np.atleast_1d(qpx),
        np.atleast_1d(qpy),
        detuning_coeff,
        alphac,
        T1=-orbit,
        T2=orbit,
        T1Rad=-orbit6,
        T2Rad=orbit6,
    )
    return nonlin_elem
