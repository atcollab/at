import at
import numpy
import pytest
import warnings
from numpy.testing import assert_allclose as assert_close
from at.collective import Wake, WakeElement, ResonatorElement
from at.collective import WakeComponent, ResWallElement
from at.collective import add_beamloading, remove_beamloading
from at import lattice_track
from at import lattice_pass
from sys import platform
from at.collective import FeedbackMode, CavityMode


def _issorted(a):
    return numpy.all(a[:-1] <= a[1:])


def test_fillpattern(hmba_lattice):
    ring = hmba_lattice.enable_6d(copy=True)
    nbunch = 16
    current = 0.2
    ring.set_fillpattern(nbunch)
    ring.beam_current = current
    assert ring.fillpattern.shape == (ring.harmonic_number,)
    assert numpy.sum(ring.fillpattern) == 1
    assert ring.bunch_list.shape == (nbunch,)
    assert ring.nbunch == nbunch
    assert ring.bunch_currents.shape == (nbunch,)
    assert numpy.sum(ring.bunch_currents) == current


def test_build_srange():
    bspacing = 10
    wlength = 20
    bsize = 0.1
    steps = 1.0e-3
    stepl = 1.0e-2
    srange = Wake.build_srange(-bsize, bsize, steps, stepl, bspacing, wlength)
    assert len(numpy.unique(srange)) == len(srange)
    assert _issorted(srange)
    assert_close(max(srange), wlength + bsize - bspacing - stepl)
    assert min(srange) == -bsize
    assert_close(min(numpy.diff(srange)), steps)
    assert_close(min(numpy.diff(srange[srange > bsize])), stepl)


def test_wake_object():
    srange = [0, 1, 1]
    with pytest.raises(AssertionError):
        Wake(srange)
    srange = Wake.build_srange(-0.36, 0.36, 1.0e-5, 1.0e-2, 844, 844)
    with pytest.raises(ValueError):
        Wake.resistive_wall(srange, WakeComponent.DX, 1.0, 1.0e-3, 1.0, 1.0)
    srange = Wake.build_srange(0.0, 0.36, 1.0e-5, 1.0e-2, 844, 844)
    long_res = Wake.long_resonator(srange, 1.0e9, 1.0, 1.0e3, 1.0)
    assert 1.0e-24 in long_res.srange
    assert long_res.Z.shape == long_res.srange.shape


def test_wake_element(hmba_lattice):
    ring = hmba_lattice.enable_6d(copy=True)
    srange = Wake.build_srange(0.0, 0.36, 1.0e-5, 1.0e-2, 844, 844)
    long_res = Wake.long_resonator(srange, 1.0e9, 1.0, 1.0e3, 1.0)
    welem = WakeElement("WELEM", ring, long_res)
    assert welem.TurnHistory.shape == (ring.nbunch * welem.Nslice * welem.Nturns, 4)
    ring.append(welem)
    ring.set_fillpattern(16)
    assert welem.TurnHistory.shape == (ring.nbunch * welem.Nslice * welem.Nturns, 4)
    ring.disable_6d(at.Collective)
    assert welem.PassMethod == "IdentityPass"


def test_resonator_element(hmba_lattice):
    ring = hmba_lattice.enable_6d(copy=True)
    srange = Wake.build_srange(0.0, 0.36, 1.0e-5, 1.0e-2, 844, 844)
    welem = ResonatorElement("WELEM", ring, srange, WakeComponent.Z, 1.0e9, 1.0, 1.0e3)
    assert welem.ResFrequency == 1.0e9
    assert welem.Qfactor == 1
    assert welem.Rshunt == 1.0e3
    assert_close(welem.WakeZ[[0, 1]], [3.14159265e12, 6.28318531e12], rtol=1e-8)
    welem.ResFrequency += 100
    assert welem.ResFrequency == 1.0e9 + 100


def test_resistive_wall_element(hmba_lattice):
    ring = hmba_lattice.enable_6d(copy=True)
    srange = Wake.build_srange(0.0, 0.36, 1.0e-5, 1.0e-2, 844, 844)
    welem = ResWallElement("WELEM", ring, srange, WakeComponent.DX, 1.0, 1.0e-2, 1.0e6)
    assert welem.RWLength == 1.0
    assert welem.Conductivity == 1.0e6
    assert_close(welem.WakeDX[[0, 1]], [0.0000000e00, -1.0449877e24], rtol=1e-8)
    welem.Conductivity += 100
    assert welem.Conductivity == 1.0e6 + 100


def test_beamloading(hmba_lattice):
    ring = hmba_lattice.enable_6d(copy=True)
    with pytest.raises(TypeError):
        add_beamloading(ring, 2 * 44e3, 2 * 400, 1, cavpts=range(len(ring)))
    add_beamloading(ring, 2 * 44e3, 2 * 400, 1)
    cavs = ring.get_elements(at.RFCavity)
    for cav in cavs:
        assert cav.PassMethod == "BeamLoadingCavityPass"
        assert hasattr(cav, "Vbeam")
        assert hasattr(cav, "Vgen")
        assert hasattr(cav, "Vcav")
    ring.disable_6d(at.RFCavity)
    for cav in cavs:
        assert cav.PassMethod == "IdentityPass"
    ring.enable_6d(at.RFCavity)
    for cav in cavs:
        assert cav.PassMethod == "BeamLoadingCavityPass"
    remove_beamloading(ring)
    cavs = ring.get_elements(at.RFCavity)
    for cav in cavs:
        assert cav.PassMethod == "RFCavityPass"


@pytest.mark.parametrize("func", (lattice_track, lattice_pass))
def test_track_beamloading(hmba_lattice, func):
    ring = hmba_lattice.enable_6d(copy=True)
    ring.set_fillpattern(2)
    ring.set_beam_current(0.2)
    at.add_beamloading(ring, 2 * 44e3, 2 * 400, 1)
    rin = numpy.zeros((6, 1))
    if "win" in platform:
        with pytest.raises(Exception):  # noqa: B017
            func(ring, rin, refpts=[], in_place=True)
    else:
        with pytest.raises(ValueError):
            func(ring, rin, refpts=[])
        rin = numpy.zeros((6, 2))
        if func == lattice_track:
            func(ring, rin, refpts=[], in_place=True)
        else:
            func(ring, rin, refpts=[])
        assert_close(
            rin[:, 0],
            numpy.array(
                [-2.327000e-08, -1.604262e-09, 0.0, 0.0, -1.316005e-05, -1.449765e-08]
            ),
            atol=5e-10,
        )


def test_buffers(hmba_lattice):
    ring = hmba_lattice.enable_6d(copy=True)
    ring.periodicity = 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ring.harmonic_number = 32
    nturns = 11
    nbunch = 4
    nslice = 51
    ns = nbunch * nslice
    ls = ns * ring.circumference / ring.periodicity

    ring.set_fillpattern(nbunch)
    ring.beam_current = 0.2

    add_beamloading(
        ring, 2 * 44e3, 2 * 400, 1, Nturns=nturns, Nslice=nslice, buffersize=nturns
    )
    rin = numpy.zeros((6, nbunch)) + 1.0e-6
    bl_elem = ring.get_elements("*_BL")[0]
    th = numpy.zeros((nturns, *bl_elem.TurnHistory.shape))
    vbh = numpy.zeros((nturns, *bl_elem.Vbeam_buffer.shape))
    vgh = numpy.zeros((nturns, *bl_elem.Vgen_buffer.shape))
    vbbh = numpy.zeros((nturns, *bl_elem.Vbunch_buffer.shape))
    if "win" in platform:
        pass
    else:
        for i in numpy.arange(nturns):
            ring.track(rin, nturns=1, refpts=None, in_place=True)
            th[i] = bl_elem.TurnHistory
            vbh[i] = bl_elem.Vbeam_buffer
            vgh[i] = bl_elem.Vgen_buffer
            vbbh[i] = bl_elem.Vbunch_buffer
        for i in numpy.arange(1, nturns):
            dth = (
                numpy.sum(
                    th[i - 1, (nturns - i) * ns :]
                    - th[i, (nturns - i - 1) * ns : (nturns - 1) * ns]
                )
                - i * ls
            )
            dvbh = numpy.sum(
                vbh[i - 1, :, (nturns - i) :]
                - vbh[i, :, (nturns - i - 1) : (nturns - 1)]
            )
            dvgh = numpy.sum(
                vgh[i - 1, :, (nturns - i) :]
                - vgh[i, :, (nturns - i - 1) : (nturns - 1)]
            )
            dvbbh = numpy.sum(
                vbbh[i - 1, :, (nturns - i) :]
                - vbbh[i, :, (nturns - i - 1) : (nturns - 1)]
            )
        assert_close([dth, dvbh, dvgh, dvbbh], numpy.zeros(4), atol=1e-9)


@pytest.fixture(scope="module")
def ibs_ring(hmba_lattice):
    ring = hmba_lattice.enable_6d(copy=True)
    ring.set_fillpattern(1)
    ring.beam_current = 0.01
    return ring


@pytest.mark.parametrize("constraint", list(at.IBSConstraint))
def test_ibs_equilibrium(ibs_ring, constraint):
    ex0 = ibs_ring.envelope_parameters().emittances[0]
    kwargs = {"emity": 0.1 * ex0, "constraint": constraint}
    root = at.ibs_equilibrium(ibs_ring, **kwargs)
    hist = at.ibs_equilibrium(ibs_ring, history=True, **kwargs)
    assert_close(root["emittances"], hist["emittances"], rtol=1.0e-4)
    assert root["emittances"][0] > ex0


def test_ibs_element(ibs_ring):
    ring = ibs_ring.deepcopy()
    rp = ring.envelope_parameters()
    _, _, ld = ring.get_optics(refpts=0)
    ex, _, ez = rp.emittances
    rmat = ld.R[0]
    rin = at.beam(200, numpy.einsum("k,kij->ij", [ex, 0.1 * ex, ez], rmat))
    sigma = numpy.cov(rin, bias=True)
    j6 = numpy.kron(numpy.eye(3), numpy.array([[0.0, 1.0], [-1.0, 0.0]]))
    emit = 0.5 * numpy.einsum("kij,ji->k", j6.T @ rmat @ j6, sigma)
    expected = at.ibs_rates(
        ring,
        emit[0],
        emit[1],
        numpy.sqrt(sigma[4, 4]),
        numpy.sqrt(sigma[5, 5]),
    )
    ibs = at.IBSElement("IBS", ring)
    ring.insert(0, ibs)
    ring.track(rin, nturns=1, in_place=True)
    assert_close(ibs.rates[0], expected, rtol=1.0e-6)


def _bl_ring(hmba_lattice, fbmode, buffersize=0, **kwargs):
    """hmba with 32 buckets, 3/4 filled (gap), one beam loaded cavity."""
    ring = hmba_lattice.enable_6d(copy=True)
    ring.periodicity = 1
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ring.harmonic_number = 32
    fill = numpy.zeros(32)
    fill[:24] = 1.0
    ring.set_fillpattern(fill)
    ring.beam_current = 0.2
    add_beamloading(
        ring,
        2 * 44e3,
        2 * 400,
        1,
        cavitymode=CavityMode.ACTIVE,
        fbmode=fbmode,
        buffersize=buffersize,
        TunerGain=0.0,
        Gain=[0.5, 1e3],
        Delay=2,
        Every=3,
        SampleNum=4,
        **kwargs,
    )
    rin = numpy.zeros((6, 24)) + 1.0e-6
    return ring, rin


@pytest.mark.skipif(platform.startswith("win"), reason="beam loading not on Windows")
def test_pi_dfb_zero_gain(hmba_lattice):
    """PI_DFB with DFB_Gain=0 reduces to PROP_INTEGRAL."""
    ring_pi, rin_pi = _bl_ring(hmba_lattice, FeedbackMode.PROP_INTEGRAL)
    ring_dfb, rin_dfb = _bl_ring(hmba_lattice, FeedbackMode.PI_DFB, DFB_Gain=0.0)
    ring_pi.track(rin_pi, nturns=50, refpts=None, in_place=True)
    ring_dfb.track(rin_dfb, nturns=50, refpts=None, in_place=True)
    cav_pi = ring_pi.get_elements("*_BL")[0]
    cav_dfb = ring_dfb.get_elements("*_BL")[0]
    assert_close(rin_dfb, rin_pi, rtol=1e-9, atol=1e-15)
    assert_close(
        cav_dfb._generator_phasor_record, cav_pi._generator_phasor_record, rtol=1e-9
    )
    assert_close(cav_dfb.Vgen, cav_pi.Vgen, rtol=1e-9)


@pytest.mark.skipif(platform.startswith("win"), reason="beam loading not on Windows")
def test_pi_dfb(hmba_lattice):
    """DFB active: stable tracking, it changes the generator, diagnostics defined."""
    ring_pi, rin_pi = _bl_ring(hmba_lattice, FeedbackMode.PROP_INTEGRAL)
    ring, rin = _bl_ring(
        hmba_lattice, FeedbackMode.PI_DFB, DFB_Gain=0.5, DFB_PhaseShift=1.0
    )
    ring_pi.track(rin_pi, nturns=50, refpts=None, in_place=True)
    ring.track(rin, nturns=50, refpts=None, in_place=True)
    cav = ring.get_elements("*_BL")[0]
    cav_pi = ring_pi.get_elements("*_BL")[0]
    assert numpy.all(numpy.isfinite(rin))
    assert not numpy.allclose(
        cav._generator_phasor_record, cav_pi._generator_phasor_record, rtol=1e-6
    )
    # DFB current is non zero and the recorded current includes it
    assert numpy.abs(cav._DFB_ig_phasor).max() > 0
    assert_close(
        cav._ig_phasor_record,
        cav._ig_phasor + cav._DFB_ig_phasor,
        rtol=1e-12,
        atol=1e-12,
    )
    for v in (cav.DFB_psi, cav.DFB_alpha, cav.DFB_gamma, cav.DFB_Rs):
        assert v is not None and numpy.isfinite(v)
    # DFB open loop: generator identical to PROP_INTEGRAL
    ring_o, rin_o = _bl_ring(
        hmba_lattice,
        FeedbackMode.PI_DFB,
        DFB_Gain=0.5,
        DFB_PhaseShift=1.0,
        DFB_OpenLoop=1,
    )
    ring_o.track(rin_o, nturns=50, refpts=None, in_place=True)
    cav_o = ring_o.get_elements("*_BL")[0]
    assert_close(
        cav_o._generator_phasor_record, cav_pi._generator_phasor_record, rtol=1e-9
    )


@pytest.mark.skipif(platform.startswith("win"), reason="beam loading not on Windows")
@pytest.mark.parametrize(
    "fbmode", (FeedbackMode.PROP, FeedbackMode.PROP_INTEGRAL, FeedbackMode.PI_DFB)
)
def test_vgen_bunch_buffer(hmba_lattice, fbmode):
    """Vgen_bunch_buffer: same layout as Vbunch_buffer, Vcav = Vbunch + Vgen."""
    nturns = 5
    kw = (
        {"DFB_Gain": 0.5, "DFB_PhaseShift": 1.0}
        if fbmode == FeedbackMode.PI_DFB
        else {}
    )
    ring, rin = _bl_ring(hmba_lattice, fbmode, buffersize=nturns, **kw)
    ring.track(rin, nturns=20, refpts=None, in_place=True)
    cav = ring.get_elements("*_BL")[0]
    vb, vg = cav.Vbunch_buffer, cav.Vgen_bunch_buffer
    assert vg.shape == vb.shape == (2, nturns, 32)
    if fbmode == FeedbackMode.PROP:
        # scalar generator in every bucket, phase carg = theta_g + pi/2
        vgen = cav.Vgen_buffer
        assert_close(
            vg[0], numpy.broadcast_to(vgen[0][:, None], vg[0].shape), rtol=1e-12
        )
        dphi = numpy.angle(numpy.exp(1j * (vg[1] - vgen[1][:, None] - numpy.pi / 2)))
        assert_close(dphi, 0.0, atol=1e-9)
    else:
        rec = cav._cavity_phasor_record
        vcav = vb[0, -1] * numpy.exp(1j * vb[1, -1]) + vg[0, -1] * numpy.exp(
            1j * vg[1, -1]
        )
        assert_close(vcav, rec[:, 0] + 1j * rec[:, 1], rtol=0, atol=1e-9 * cav.Voltage)
        # the complex mean over buckets is the scalar Vgen of that turn
        g = vg[0, -1] * numpy.exp(1j * vg[1, -1])
        assert_close(numpy.abs(g.mean()), cav.Vgen_buffer[0][-1], rtol=1e-12)


@pytest.mark.skipif(platform.startswith("win"), reason="beam loading not on Windows")
@pytest.mark.parametrize("fbmode", (FeedbackMode.PROP_INTEGRAL, FeedbackMode.PI_DFB))
def test_ig_modulation(hmba_lattice, fbmode):
    """IgModulation: a zero signal changes nothing; a kick in one bucket on
    the last turn enters the generator voltage from that bucket onwards."""
    kw = {}
    if fbmode == FeedbackMode.PI_DFB:
        kw = {"DFB_Gain": 0.5, "DFB_PhaseShift": 1.0}
    h, nt, kb = 32, 20, 5
    mod = numpy.zeros((nt + 1, h), dtype=complex)
    mod[nt, kb] = 1.0 + 0.5j  # row nt is used on turn nt only
    ring0, rin0 = _bl_ring(hmba_lattice, fbmode, **kw)
    ring1, rin1 = _bl_ring(hmba_lattice, fbmode, IgModulation=numpy.zeros(h), **kw)
    ring2, rin2 = _bl_ring(hmba_lattice, fbmode, IgModulation=mod, **kw)
    for ring, rin in ((ring0, rin0), (ring1, rin1), (ring2, rin2)):
        ring.track(rin, nturns=nt + 1, refpts=None, in_place=True)
    cav0, cav1, cav2 = (r.get_elements("*_BL")[0] for r in (ring0, ring1, ring2))
    assert_close(cav2.IgModulation, mod, rtol=0, atol=0)
    # zero modulation: bitwise identical
    assert numpy.array_equal(rin1, rin0)
    assert numpy.array_equal(
        cav1._generator_phasor_record, cav0._generator_phasor_record
    )
    # last turn: buckets before kb unchanged, then kloss*T1*m decaying by a
    # constant factor per bucket (cavity response)
    g0 = cav0._generator_phasor_record @ [1, 1j]
    g2 = cav2._generator_phasor_record @ [1, 1j]
    assert numpy.array_equal(g2[:kb], g0[:kb])
    d = g2[kb:] - g0[kb:]
    # d is ~1e-7 of the generator voltage: rounding limits the precision
    k = d[0] / mod[nt, kb]  # kloss*T1: real and positive
    assert k.real > 0 and abs(k.imag) < 1e-6 * k.real
    ratio = d[1:] / d[:-1]  # cavity decay factor per bucket
    assert_close(ratio, ratio[0], rtol=1e-6)
