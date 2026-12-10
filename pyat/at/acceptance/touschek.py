"""
Module to compute the touschek lifetime of the ring
"""

import at
import numpy as np
from ..lattice import Lattice, AtError, AtWarning
import warnings
from enum import Enum
from numbers import Real
from scipy.special import i0e
from scipy import integrate
from scipy.optimize import fsolve
from ..constants import qe, clight, _e_radius

__all__ = [
    "TouschekMethod",
    "get_bunch_length_espread",
    "get_lifetime",
    "get_scattering_rate",
    "get_polarization_scattering_rate",
]


class TouschekMethod(Enum):
    r"""Touschek lifetime formula used in :py:func:`get_lifetime`."""

    #: Piwinski formula, :math:`1/\tau` for unpolarized beam
    PIWINSKI = 1
    #: Fu et al. formula including the beam polarization degree
    FU = 2


def get_bunch_length_espread(ring, zn=None, bunch_curr=None, espread=None):
    """Haissinski equation solver

    Solves the Haissinski formula and returns the bunch length and energy
    spread for given bunch current and :math:`Z/n`. If both ``zn`` and
    ``bunch_curr`` are ``None``, zero current case, otherwise both are needed
    for the calculation

    args:
        ring:             ring use for tracking

    keyword args:
        zn=None:          :math:`Z/n` for the full ring
        bunch_curr=None:  Bunch current
        espread=None:     Energy spread, if ``None`` use lattice parameter

    Returns:
        Bunch length, energy spread
    """

    def haissinski(x, cst):
        return x**3 - x - cst

    ep = at.envelope_parameters(ring.radiation_on(copy=True))
    bl0 = ep.sigma_l
    if espread is None:
        espread = ep.sigma_e
    if zn is None and bunch_curr is None:
        bl = bl0
    elif zn is None or bunch_curr is None:
        raise AtError(
            "Please provide both current and Z/n for bunch length calculation"
        )
    else:
        vrf = ring.get_rf_voltage()
        h = ring.harmonic_number
        etac = at.get_slip_factor(ring.radiation_off(copy=True))
        cs = np.cos(ep.phi_s)
        nus = ep.f_s / ring.revolution_frequency
        cst = (
            -0.5
            * np.sqrt(np.pi)
            * bunch_curr
            * zn
            / (vrf * h * cs * (abs(etac) * espread / nus) ** 3)
        )
        bl = bl0 * fsolve(haissinski, np.array([1.0]), args=cst)[0]
    return bl, espread


def get_beam_sizes(ring, bunch_curr, zn=None, emitx=None, sigs=None, sigp=None):
    if zn is None:
        bunch_curr = None
    if sigs is None or sigp is None:
        sigsi, sigpi = get_bunch_length_espread(
            ring, zn=zn, bunch_curr=bunch_curr, espread=sigp
        )
        if sigs is None:
            sigs = sigsi
        if sigp is None:
            sigp = sigpi
    if emitx is None:
        _, bd, _ = at.ohmi_envelope(ring.radiation_on(copy=True))
        emitx = bd.mode_emittances[0]
    return emitx, sigs, sigp


def int_piwinski(k, km, B1, B2):
    r"""Integrand of the Piwinski formula

    The lower bound is :math:`k_m = \arctan\sqrt{t_m}` with
    :math:`t_m = u_m/(1-u_m)` and :math:`u_m = \beta^2\delta_m^2`.
    """
    tm = np.tan(km) ** 2
    t = np.tan(k) ** 2
    fact = (
        (2 * t + 1) ** 2 * (t / tm / (1 + t) - 1) / t
        + t
        - np.sqrt(t * tm * (1 + t))
        - (2 + 1 / (2 * t)) * np.log(t / tm / (1 + t))
    )
    return fact * np.exp((B2 - B1) * t) * i0e(B2 * t) * np.sqrt(1 + t)


def _int_c(k, km, B1, B2):
    r"""Integrand of C(s), from Fu et al., Eq. (27)

    The lower bound is :math:`k_m = \arctan\sqrt{t_m}` with
    :math:`t_m = u_m/(1-u_m)` and :math:`u_m = \beta^2\delta_m^2`. The
    substitution :math:`t = \tan^2 k` has Jacobian :math:`dt/dk = 2\sqrt{t}(1+t)`,
    the same finite-interval transformation used after Eq. (42) in Piwinski's
    https://arxiv.org/abs/physics/9903034.
    """
    tm = np.tan(km) ** 2
    t = np.tan(k) ** 2
    fact = np.sqrt((1 + t) ** 5 / t**3) * (
        t / (tm * (1 + t)) - 1 + 0.5 * np.log(tm * (1 + t) / t)
    )
    return fact * np.exp((B2 - B1) * t) * i0e(B2 * t) * 2 * np.sqrt(t) * (1 + t)


def _int_f(k, km, B1, B2):
    r"""Integrand of F(s), from Fu et al., Eq. (28)

    The substitution, bounds and Jacobian are as in :func:`_int_c`.
    """
    tm = np.tan(km) ** 2
    t = np.tan(k) ** 2
    fact = 0.5 * np.sqrt((1 + t) ** 5 / t**3) * np.log(tm * (1 + t) / t)
    return fact * np.exp((B2 - B1) * t) * i0e(B2 * t) * 2 * np.sqrt(t) * (1 + t)


def _get_vals(
    ring,
    rp,
    ma,
    emity,
    bunch_curr,
    emitx=None,
    sigs=None,
    sigp=None,
    zn=None,
    method=TouschekMethod.PIWINSKI,
    compute_f=False,
    epsabs=1.0e-16,
    epsrel=1.0e-12,
):
    """Touschek kernels for both planes, in s^-1

    Returns ``(val_c, val_f)``, each of shape (2, len(rp)). For
    ``TouschekMethod.PIWINSKI`` ``val_c`` is the Piwinski rate and ``val_f``
    is None. For ``TouschekMethod.FU`` ``val_c`` is C(s) and ``val_f`` is F(s)
    when ``compute_f`` is True, otherwise None.
    """
    emitx, sigs, sigp = get_beam_sizes(
        ring, bunch_curr, zn=zn, emitx=emitx, sigs=sigs, sigp=sigp
    )

    nc = bunch_curr / ring.revolution_frequency / qe
    beta2 = ring.beta * ring.beta
    gamma2 = ring.gamma * ring.gamma

    emit = np.array([emitx, emity])
    _, _, ld = ring.get_optics(refpts=rp)
    bxy = ld.beta
    bxy2 = bxy * bxy
    axy = ld.alpha
    dxy = ld.dispersion[:, [0, 2]]
    dxy2 = dxy * dxy
    dpxy = ld.dispersion[:, [1, 3]]
    sigb = np.sqrt(bxy * emit)
    sigb2 = sigb * sigb
    sigp2 = sigp * sigp
    dt = dxy * axy + dpxy * bxy
    dt2 = dt * dt
    sigh2 = 1 / (1 / sigp2 + np.sum((dxy2 + dt2) / sigb2, axis=1))

    bs = bxy2 / sigb2 * (1 - (sigh2 * (dt2 / sigb2).T).T)
    bg2i = 1 / (2 * beta2 * gamma2)
    B1 = bg2i * np.sum(bs, axis=1)
    B2sq = (
        bg2i
        * bg2i
        * (
            np.diff(bs, axis=1).T ** 2
            + 4
            * sigh2
            * sigh2
            * np.prod(bxy2 * dt2, axis=1)
            / np.prod(sigb2 * sigb2, axis=1)
        )
    )
    B2 = np.sqrt(B2sq).ravel()

    piwinski = method is TouschekMethod.PIWINSKI
    if piwinski:
        integrands = [int_piwinski]
    elif compute_f:
        integrands = [_int_c, _int_f]
    else:
        integrands = [_int_c]

    vals = [np.zeros((2, len(rp))) for _ in integrands]
    for i in range(2):
        dpp = ma[:, i]
        um = beta2 * dpp * dpp
        if np.any(um >= 1):
            raise ValueError(
                "Momentum aperture is too large for Touschek lifetime "
                "calculation, beta^2 * dp^2 >= 1"
            )
        km = np.arctan(np.sqrt(um / (1 - um)))

        for ii in range(len(rp)):
            args = (km[ii], B1[ii], B2[ii])
            for func, val in zip(integrands, vals):
                val[i, ii], *_ = integrate.quad(
                    func,
                    km[ii],
                    np.pi / 2,
                    args=args,
                    epsabs=epsabs,
                    epsrel=epsrel,
                )

    if piwinski:
        sig = np.sqrt(sigb2 + sigp2 * dxy2)
        sig2 = sig * sig
        prefactor = (
            _e_radius**2
            * clight
            * nc
            / (
                8
                * np.pi
                * gamma2
                * sigs
                * np.sqrt(np.prod(sig2, axis=1) - sigp2 * sigp2 * np.prod(dxy2, axis=1))
            )
            * 2
            * np.sqrt(np.pi * (B1 * B1 - B2 * B2))
        )
        return vals[0] * prefactor, None

    prefactor = (
        clight
        * _e_radius**2
        * np.prod(bxy, axis=1)
        * np.sqrt(sigh2)
        * nc
        / (
            8
            * np.sqrt(np.pi)
            * beta2
            * gamma2**2
            * np.prod(sigb2, axis=1)
            * sigs
            * sigp
        )
    )
    val_c = vals[0] * prefactor
    val_f = vals[1] * prefactor if compute_f else None
    return val_c, val_f


def _init_ma_rp(
    ring,
    refpts=None,
    offset=None,
    momap=None,
    interpolate=True,
    check_zero=True,
    **kwargs,
):
    if refpts is None:
        refpts = ring.get_uint32_index(at.All, endpoint=False)
    else:
        refpts = ring.get_uint32_index(refpts)

    if offset is not None:
        try:
            offset = np.broadcast_to(offset, (len(refpts), 6))
        except ValueError:
            msg = "offset and refpts have incoherent shapes: {0}, {1}".format(
                offset.shape, refpts.shape
            )
            raise AtError(msg)

    if momap is not None:
        assert len(momap) == len(
            refpts
        ), "Input momap and refpts have different lengths"

    if check_zero:
        mask = [ring[r].Length > 0.0 for r in refpts]
    else:
        mask = [True for _ in refpts]

    if not np.all(mask):
        zerolength_warning = "zero-length elements removed from lifetime calculation"
        warnings.warn(AtWarning(zerolength_warning))
        assert (
            len(refpts[mask]) > 2
        ), "After removing zero-length elements: len(refpts)<=2"

    refpts = refpts[mask]
    if offset is not None:
        offset = offset[mask]

    if momap is None:
        resolution = kwargs.pop("resolution", 1.0e-3)
        amplitude = kwargs.pop("amplitude", 0.1)
        kwargs.update({"refpts": refpts})
        kwargs.update({"offset": offset})
        momap, _, _ = ring.get_momentum_acceptance(resolution, amplitude, **kwargs)
    else:
        momap = momap[mask]

    if interpolate:
        refpts_all = np.array(
            [i for i in range(refpts[0], refpts[-1] + 1) if ring[i].Length > 0]
        )
        spos = np.squeeze(ring.get_s_pos(refpts))
        spos_all = np.squeeze(ring.get_s_pos(refpts_all))
        momp = np.interp(spos_all, spos, momap[:, 0])
        momn = np.interp(spos_all, spos, momap[:, 1])
        momap_all = np.vstack((momp, momn)).T
        ma, rp = momap_all, refpts_all
    else:
        ma, rp = momap, refpts
    return ma, rp


def _check_method(method):
    if not isinstance(method, TouschekMethod):
        raise TypeError("method must be a TouschekMethod")


def _check_polarization(method, polarization):
    _check_method(method)
    if isinstance(polarization, bool) or not isinstance(polarization, Real):
        raise TypeError("polarization must be a real scalar degree.")
    if not 0.0 <= polarization <= 1.0:
        raise ValueError("polarization must be finite and between 0 and 1")
    polarization = float(polarization)
    if method is TouschekMethod.PIWINSKI and polarization != 0.0:
        raise ValueError("polarization is only supported with TouschekMethod.FU")
    return polarization


def get_lifetime(
    ring,
    emity,
    bunch_curr,
    emitx=None,
    sigs=None,
    sigp=None,
    zn=None,
    momap=None,
    refpts=None,
    offset=None,
    method=TouschekMethod.PIWINSKI,
    polarization=0.0,
    **kwargs,
):
    r"""Touschek lifetime calculation

    Computes the touschek lifetime using the Piwinski formula [1]_
    (``method=TouschekMethod.PIWINSKI``, default) or the formula of Fu et al.
    [2]_ (``method=TouschekMethod.FU``), which includes the beam polarization.

    args:
        ring:            ring use for tracking
        emity:           vertical emittance [m]
        bunch_curr:      bunch current [A]

    keyword args:
        emitx=None:      horizontal emittance [m]
        sigs=None:       rms bunch length [m]
        sigp=None:       energy spread
        zn=None:         full ring :math:`Z/n` [Ohm]
        momap=None:      momentum aperture, has to be consistent with
                         ``refpts`` if provided the momentum aperture is
                         not calculated
        refpts=None:     ``refpts`` where the momentum aperture is calculated,
                         the default is to compute it for all elements in the
                         ring, ``len(refpts)>2`` is required
        resolution:      minimum distance between 2 grid points, default=1.0e-3
        amplitude:       max. amplitude for ``RADIAL`` and ``CARTESIAN`` or
                         initial step in ``RECURSIVE`` [m]
                         default = 0.1
        nturns=1024:     Number of turns for the tracking
        dp=None:         static momentum offset
        offset:         initial orbit. Default: closed orbit
        method:          :py:class:`TouschekMethod`. ``PIWINSKI`` (default)
                         or ``FU``
        polarization:    beam polarization degree between 0 and 1, default 0.
                         Only used with ``method=TouschekMethod.FU``
        grid_mode:       ``at.GridMode.CARTESIAN/RADIAL`` track full vector
                         (default). ``at.GridMode.RECURSIVE``: recursive search
        use_mp=False:    Use python multiprocessing (``patpass``, default use
                         ``lattice_pass``). In case multi-processing is not
                         enabled ``GridMode`` is forced to
                         ``RECURSIVE`` (most efficient in single core)
        verbose=False:   Print out some inform
        epsabs, epsrel:  integral absolute and relative tolerances

    Returns:
        tl: touschek lifetime, double expressed in seconds, at the given
                ``polarization``
        ma: momentum aperture (len(refpts), 2) array
        refpts: refpts used for momentum aperture calculation
                (len(refpts), ) array

    Raises:
        TypeError: If ``polarization`` is not a real scalar
        ValueError: If ``polarization`` is outside [0, 1], or nonzero with
                ``method=TouschekMethod.PIWINSKI``

    .. note::

       * When``use_mp=True`` all the available CPUs will be used.
         This behavior can be changed by setting
         ``at.DConstant.patpass_poolsize`` to the desired value
       * When multiple ``refpts`` are provided particles are first
         projected to the beginning of the ring with tracking. Then,
         all particles are tracked up to ``nturns``. This allows to
         do most of the work in a single function call and allows for
         full parallelization.
       * ``TouschekMethod.FU`` follows Fu et al. [2]_, assuming
         ultrarelativistic electrons in the laboratory frame and
         nonrelativistic collisions in the center-of-mass frame. The
         inverse lifetime is :math:`1/\tau(P) = \langle C\rangle +
         \langle F\rangle P^2`, with length-weighted averages
         :math:`\langle\cdot\rangle`. The rate :math:`C` is given by
         :py:func:`get_scattering_rate` and the term :math:`\langle F\rangle P^2`
         by :py:func:`get_polarization_scattering_rate`.

    .. [1] A. Piwinski, "The Touschek Effect in Strong Focusing Storage
       Rings", arXiv:physics/9903034 (1999).
       https://doi.org/10.48550/arXiv.physics/9903034

    .. [2] H. Fu, Z. Duan, and J. Wang, "New analytical formula on the
       Touschek lifetime of the polarized electron beam in electron storage
       rings", Phys. Rev. Accel. Beams 27, 124401 (2024).
       https://doi.org/10.1103/PhysRevAccelBeams.27.124401
    """
    polarization = _check_polarization(method, polarization)
    interpolate = kwargs.pop("interpolate", True)
    epsabs = kwargs.pop("epsabs", 1.0e-16)
    epsrel = kwargs.pop("epsrel", 1.0e-12)
    ma, rp = _init_ma_rp(
        ring,
        refpts=refpts,
        offset=offset,
        momap=momap,
        interpolate=interpolate,
        **kwargs,
    )
    lengths = np.array([e.Length for e in ring[rp]])
    compute_f = polarization > 0.0
    val_c, val_f = _get_vals(
        ring,
        rp,
        ma,
        emity,
        bunch_curr,
        emitx=emitx,
        sigs=sigs,
        sigp=sigp,
        zn=zn,
        method=method,
        compute_f=compute_f,
        epsabs=epsabs,
        epsrel=epsrel,
    )
    c = np.mean(val_c, axis=0)
    c_avg = np.average(c, weights=lengths)
    if val_f is None:
        return 1 / c_avg, ma, rp

    f = np.mean(val_f, axis=0)
    f_avg = np.average(f, weights=lengths)
    tl = 1 / (c_avg + f_avg * polarization**2)
    return tl, ma, rp


def get_scattering_rate(
    ring,
    emity,
    bunch_curr,
    emitx=None,
    sigs=None,
    sigp=None,
    zn=None,
    momap=None,
    refpts=None,
    offset=None,
    method=TouschekMethod.PIWINSKI,
    **kwargs,
):
    r"""Touschek scattering rate calculation

    Computes the polarization-independent Touschek scattering rate with the
    Piwinski formula (``method=TouschekMethod.PIWINSKI``, default) or the
    :math:`C` rate of Fu et al. (``method=TouschekMethod.FU``). For the
    polarization dependence use :py:func:`get_polarization_scattering_rate`.

    args:
        ring:            ring use for tracking
        emity:           verticla emittance
        bunch_curr:      bunch current

    keyword args:
        emitx=None:      horizontal emittance
        sigs=None:       rms bunch length
        sigp=None:       energy spread
        zn=None:         full ring :math:`Z/n`
        momap=None:      momentum aperture, has to be consistent with
                         ``refpts`` if provided the momentum aperture
                         is not calculated
        refpts=None:     ``refpts`` where the momentum aperture is calculated,
                         the default is to compute it for all elements in the
                         ring, ``len(refpts)>2`` is required
        method:          :py:class:`TouschekMethod`, ``PIWINSKI`` (default)
                         or ``FU``
        resolution:      minimum distance between 2 grid points, default=1.0e-3
        amplitude:       max. amplitude for ``RADIAL`` and ``CARTESIAN`` or
                         initial step in ``RECURSIVE``
                         default = 0.1
        nturns=1024:     Number of turns for the tracking
        dp=None:         static momentum offset
        grid_mode:       ``at.GridMode.CARTESIAN/RADIAL`` track full vector
                         (default). ``at.GridMode.RECURSIVE``: recursive search
        use_mp=False:    Use python multiprocessing (``patpass``, default use
                         ``lattice_pass``). In case multi-processing is not
                         enabled ``GridMode`` is forced to
                         ``RECURSIVE`` (most efficient in single core)
        verbose=False:   Print out some inform
        epsabs, epsrel:  integral absolute and relative tolerances

    Returns:
        scattering_rate: scattering rate double array (len(refpts), )
                         expressed in event/seconds
        ma: momentum aperture (len(refpts), 2) array
        refpts: refpts used for momentum aperture calculation
                (len(refpts), ) array
    """
    _check_method(method)
    interpolate = kwargs.pop("interpolate", True)
    epsabs = kwargs.pop("epsabs", 1.0e-16)
    epsrel = kwargs.pop("epsrel", 1.0e-12)
    ma, rp = _init_ma_rp(
        ring,
        refpts=refpts,
        offset=offset,
        momap=momap,
        interpolate=interpolate,
        check_zero=False,
        **kwargs,
    )
    val_c, _ = _get_vals(
        ring,
        rp,
        ma,
        emity,
        bunch_curr,
        emitx=emitx,
        sigs=sigs,
        sigp=sigp,
        zn=zn,
        method=method,
        epsabs=epsabs,
        epsrel=epsrel,
    )
    scattering_rate = (
        np.mean(val_c, axis=0) * bunch_curr / ring.revolution_frequency / qe
    )
    return scattering_rate, ma, rp


def get_polarization_scattering_rate(
    ring,
    emity,
    bunch_curr,
    emitx=None,
    sigs=None,
    sigp=None,
    zn=None,
    momap=None,
    refpts=None,
    offset=None,
    polarization=0.0,
    **kwargs,
):
    r"""Polarization term of the Touschek scattering rate of Fu et al.

    Returns :math:`\langle F\rangle P^2` expressed in event/seconds at each
    ``refpts``, averaged over the two planes, where :math:`F` is the
    coefficient of :math:`P^2` in :math:`C + FP^2`, see
    :py:func:`get_lifetime`. Fu et al., Phys. Rev. Accel. Beams 27, 124401
    (2024), https://doi.org/10.1103/PhysRevAccelBeams.27.124401.
    Arguments are as in :py:func:`get_scattering_rate`, with the
    ``TouschekMethod.FU`` formula always used, plus:

        polarization:    beam polarization degree between 0 and 1, default 0.

    Returns:
        scattering_rate: double array (len(refpts), ) in event/seconds
        ma: momentum aperture (len(refpts), 2) array
        refpts: refpts used for momentum aperture calculation
                (len(refpts), ) array
    """
    polarization = _check_polarization(TouschekMethod.FU, polarization)
    interpolate = kwargs.pop("interpolate", True)
    epsabs = kwargs.pop("epsabs", 1.0e-16)
    epsrel = kwargs.pop("epsrel", 1.0e-12)
    ma, rp = _init_ma_rp(
        ring,
        refpts=refpts,
        offset=offset,
        momap=momap,
        interpolate=interpolate,
        check_zero=False,
        **kwargs,
    )
    _, val_f = _get_vals(
        ring,
        rp,
        ma,
        emity,
        bunch_curr,
        emitx=emitx,
        sigs=sigs,
        sigp=sigp,
        zn=zn,
        method=TouschekMethod.FU,
        compute_f=True,
        epsabs=epsabs,
        epsrel=epsrel,
    )
    scattering_rate = (
        np.mean(val_f, axis=0)
        * polarization**2
        * bunch_curr
        / ring.revolution_frequency
        / qe
    )
    return scattering_rate, ma, rp


Lattice.get_bunch_length_espread = get_bunch_length_espread
Lattice.get_lifetime = get_lifetime
Lattice.get_scattering_rate = get_scattering_rate
Lattice.get_polarization_scattering_rate = get_polarization_scattering_rate
