from __future__ import annotations

import warnings
from enum import IntEnum
from collections.abc import Sequence

import numpy as np

from ..constants import clight
from ..lattice import Lattice, AtWarning, AtError, RFCavity, Collective
from ..lattice import Refpts, uint32_refpts, make_copy
from ..lattice.elements.conversions import _array
from ..physics import get_timelag_fromU0


class CavityMode(IntEnum):
    """
    CavityMode.ACTIVE is an active feedback loop, acting on both
    detuning and generator voltages to compensate the beam induced
    voltage.

    CavityMode.PASSIVE takes a fixed cavity frequency and assumes
    zero generator voltage.

    CavityMode.PASSIVE_SETVOLTAGE is a feedback loop for a passive harmonic
    cavity. The frequency of the cavity is varied in order to maintain
    a voltage setpoint.
    """

    ACTIVE = 1
    PASSIVE = 2
    PASSIVE_SETVOLTAGE = 3


class FeedbackMode(IntEnum):
    """
    The feedback modules implemented in PyAT are based on the implementation
    in Mbtrack2 [1].

    FeedbackMode.PROP means the feedback is only using the most recent
    turn, and the delta is applied each turn multiplied by Gain[0]
    (amplitude) or Gain[1] (phase).
    The generator voltage is a single amplitude and phase per turn,
    applied to all bunches.

    FeedbackMode.PROP_INTEGRAL is a proportional-integral loop acting on
    the generator current [2]. The cavity voltage averaged over SampleNum
    buckets is sampled every Every buckets, filtered with IIRCutoff and
    the error is corrected with Gain[0] (proportional) and Gain[1]
    (integral) after Delay buckets.
    The generator voltage is computed bucket by bucket and each bunch
    receives the generator voltage of its own bucket, so the modulation
    of the generator voltage along the turn (e.g. with a gap in the fill)
    is seen by the beam. Vgen is the turn average.

    FeedbackMode.PI_DFB is the PROP_INTEGRAL loop combined with a Direct
    RF Feedback (DFB) acting on the generator current [3, 4]. The PI loop
    is always active: to use the DFB alone, set Gain=[0, 0], so the PI part
    reduces to the feedforward constant.


    References:
        [1] A. Gamelin, W. Foosang, R. Nagaoka, "mbtrack2, a collective
            effect library in Python", IPAC'21, MOPAB070 (2021).
            doi:10.18429/JACoW-IPAC2021-MOPAB070
        [2] N. Yamamoto, T. Takahashi, S. Sakanaka, "Reduction and
            compensation of the transient beam loading effect in a double
            rf system of synchrotron light sources", PRAB 21, 012001 (2018).
            doi:10.1103/PhysRevAccelBeams.21.012001
        [3] K. Akai, "Stability analysis of rf accelerating mode with
            feedback loops under heavy beam loading in SuperKEKB",
            PRAB 25, 102002 (2022). doi:10.1103/PhysRevAccelBeams.25.102002
        [4] N. Yamamoto et al., "Stability survey of a double RF system with
            RF feedback loops for bunch lengthening in a low-emittance
            synchrotron ring", IPAC'23, WEPL161 (2023).
            doi:10.18429/JACoW-IPAC2023-WEPL161
    """

    PROP = 1
    PROP_INTEGRAL = 2
    PI_DFB = 3


def add_beamloading(
    ring: Lattice,
    qfactor: float | Sequence[float],
    rshunt: float | Sequence[float],
    cavitybeta: float | Sequence[float],
    cavpts: Refpts = None,
    copy: bool | None = False,
    **kwargs,
):
    r"""Function to add beam loading to a cavity element, the cavity
    element is changed to a beam loading element that combines the energy
    kick from both the cavity and the resonator.

    Parameters:
        ring:           Lattice object
        qfactor:        Unloaded Q. Scalar or array of float are accepted
        rshunt:         Unloaded Shunt impedance, [:math:`\Omega`] for longitudinal
                        Scalar or array of float are accepted
        cavitybeta:     Cavity coupling factor.

    Keyword Arguments:
        cavpts (Refpts):    refpts of the cavity. If None (default) apply
                            to all cavity in the ring
        Nslice (int):       Number of slices per bunch. Default: 101
        Nturns (int):       Number of turn for the wake field. Default: 1
        ZCuts:              Limits for fixed slicing, default is adaptive
        NormFact (float):   Normalization factor
        copy:       If True, returns a shallow copy of ring with new
                    beam loading elements. Otherwise, modify ring in-place
        cavitymode (CavityMode):     Define PASSIVE or ACTIVE cavity
        fbmode (FeedbackMode):  Feedback mode of an ACTIVE cavity, PROP
                (default), PROP_INTEGRAL or PI_DFB
        buffersize (int):  Size of the history buffer for vbeam, vgen, vbunch
                and vgen per bunch (default 0)

        Other keyword arguments (detune, feedback and tuner parameters) are
        passed to :py:class:`BeamLoadingElement`.
    """

    @make_copy(copy)
    def apply(ring, cavpts, newelems):
        for ref, elem in zip(cavpts, newelems, strict=True):
            ring[ref] = elem

    if cavpts is None:
        cavpts = ring.get_refpts(RFCavity)
    else:
        cavpts = uint32_refpts(cavpts, len(ring))
    qfactor = np.broadcast_to(qfactor, (len(cavpts),))
    rshunt = np.broadcast_to(rshunt, (len(cavpts),))
    cavitybeta = np.broadcast_to(cavitybeta, (len(cavpts),))
    new_elems = []
    for ref, qf, rs, be in zip(cavpts, qfactor, rshunt, cavitybeta, strict=True):
        cav = ring[ref]
        if not isinstance(cav, RFCavity):
            raise TypeError(
                "Beam loading can only be assigned" + "to an RFCavity element"
            )
        new_elems.append(
            BeamLoadingElement.build_from_cav(cav, ring, qf, rs, be, **kwargs)
        )
    return apply(ring, cavpts, new_elems)


def remove_beamloading(ring, cavpts: Refpts = None, copy: bool | None = False):
    """Function to remove beam loading from a cavity element, the beam
    loading element is changed to a beam loading element that
    combines the energy kick from both the cavity and the resonator.

    Parameters:
        ring:           Lattice object

    Keyword Arguments:
        cavpts (Refpts):    refpts of the beam loading Elements.
                            If None (default) apply to all elements
        copy:       If True, returns a shallow copy of ring with new
                      cavity elements. Otherwise, modify ring in-place
    """

    @make_copy(copy)
    def apply(ring, cavpts, newelems):
        for ref, elem in zip(cavpts, newelems, strict=True):
            ring[ref] = elem

    if cavpts is None:
        cavpts = ring.get_refpts(BeamLoadingElement)
    else:
        cavpts = uint32_refpts(cavpts, len(ring))
    new_elems = []
    for ref in cavpts:
        bl = ring[ref]
        if not isinstance(bl, BeamLoadingElement):
            raise TypeError("Cannot remove beam loading: " + "not a BeamLoadingElement")
        family_name = bl.FamName.replace("_BL", "")
        harm = np.round(bl.Frequency * ring.circumference / (ring.beta * clight))
        new_elems.append(
            RFCavity(
                family_name,
                bl.Length,
                bl.Voltage,
                bl.Frequency,
                harm,
                bl.Energy,
                TimeLag=getattr(bl, "TimeLag", 0.0),
                PhaseLag=getattr(bl, "PhaseLag", 0.0),
            )
        )
    return apply(ring, cavpts, new_elems)


class BeamLoadingElement(RFCavity, Collective):
    """Class to generate a beamloading element, inherits from Element
    additional argument are ring, cavity, qfactor, rshunt, cavitybeta.
    """

    default_pass = {False: "DriftPass", True: "BeamLoadingCavityPass"}
    _conversions = dict(
        RFCavity._conversions,
        Rshunt=float,
        Qfactor=float,
        CavityBeta=float,
        NormFact=float,
        TunerGain=float,
        Gain=lambda v: _array(v, shape=(2,)),
        cutoff=float,
        FF=bool,
        OpenLoop=bool,
        DFB_OpenLoop=bool,
        DFB_Gain=float,
        DFB_PhaseShift=float,
        DFB_IIRCutoff=float,
        _beta=float,
        _wakefact=float,
        _nslice=int,
        ZCuts=lambda v: _array(v),
        _cavitymode=int,
        _nturns=int,
        _phis=float,
        _buffersize=int,
        _vbeam_phasor=lambda v: _array(v, shape=(2,)),
        _vbeam=lambda v: _array(v, shape=(2,)),
        _vcav=lambda v: _array(v, shape=(2,)),
        _vgen=lambda v: _array(v, shape=(3,)),
        _delay=int,
        _every=int,
        _samplenum=int,
        _recordsize=int,
        _DFB_delay=int,
        _DFB_every=int,
        _DFB_samplenum=int,
        _DFB_recordsize=int,
    )

    def __init__(
        self,
        family_name: str,
        length: float,
        voltage: float,
        frequency: float,
        ring: Lattice,
        qfactor: float,
        rshunt: float,
        cavitybeta: float,
        detune: float | None = 0.0,
        cavitymode: CavityMode | None = CavityMode.ACTIVE,
        fbmode: FeedbackMode | None = FeedbackMode.PROP,
        **kwargs,
    ):
        r"""
        Parameters:
            ring:            Lattice object
            length:          Length of the cavity
            voltage:         Cavity voltage [V]
            frequency:       Cavity frequency [Hz]
            qfactor:         Unloaded Q factor
            rshunt:          Unloaded Shunt impedance, [:math:`\Omega`].
            cavitybeta:      Cavity coupling factor
            detune:          Detuning of the cavity from resonance [Hz]
            cavitymode:      Is cavity ACTIVE (default), PASSIVE or
                PASSIVE_SETVOLTAGE (Passive with a voltage feedback).
                For PASSIVE_SETVOLTAGE, the voltage setpoint is specified with
                PassiveVoltage
            fbmode:          Feedback mode of an ACTIVE cavity. PROP (default)
                takes only the proportional component, compared to
                PROP_INTEGRAL which takes the Proportional and Integral
                parts. PI_DFB adds a Direct RF Feedback to PROP_INTEGRAL.

        Keyword Arguments:
            Nslice (int):       Number of slices per bunch. Default: 101
            Nturns (int):       Number of turn for the wake field. Default: 1
            ZCuts:              Limits for fixed slicing, default is adaptive
            NormFact (float):   Normalization factor

            SystemHarmonic (float): Used to compute the nominal rf frequency
                for the given system. e.g. third of fourth harmonic of
                rf_frequency. If None, then will be computed to the nearest
                integer multiple of rf_frequency.
            ts (float):        The timelag of the synchronous particle in the
                full RF system [m]. If not specified, it will be calculated
                using get_timelag_fromU0. Defines the expected position of the
                beam to be used for the beam loading setpoints.
            buffersize (int):  Size of the history buffer for vbeam, vgen,
                vbunch and vgen per bunch (default 0). Not related to
                feedbacks, only data storage.

            PassiveVoltage [V] (float): Voltage setpoint for the passive
                cavity with feedback.

            TunerGain (float): Used for detuning of the cavities. States the gain
                of the correction factor to be applied.
            TunerOffset (rad): Fixed detuning from optimal tuning
                angle. For a negative slope of the RF voltage at the
                synchronous position, the optimum detuning is negative.
                Applying a positive TunerOffset will therefore
                reduce the detuning. The reverse is true for positive RF
                slope.
            TunerAveragingPeriod (int): Detuning is applied in steps of
                TunerAveragingPeriod with the average difference over this period.


            Gain ([float, float]):  Used for cavity feedbacks. If FBMode is PROP
                then Gain[0] is the amplitude gain, and Gain[1] is the phase gain.
                If FBMode is PROP_INTEGRAL, then Gain[0] is Prop gain and Gain[1]
                is Integral gain.
            Delay (int): Loop delay. If FBMode is PROP, then the units are in turns,
                if FBMode is PROP_INTEGRAL, then the units are in buckets.
            SampleNum (int): Number of bunch over which the mean cavity voltage
                is computed. Units are in bucket numbers.
            Every (int): Sampling and clock period of the feedback controller
                Time interval between two cavity voltage monitoring and feedback.
                Units are in bucket numbers.

            IIRCutoff (float): Cutoff frequency of the IIR filter in [Hz].
                If 0, cutoff frequency is infinity.
                Default is 0.
            FF (bool): Boolean switch to use feedforward constant.
                True is recommended to prevent a cavity voltage drop in the beginning
                of the tracking.
            OpenLoop (bool): Do you want to apply the changes or just monitor?
                Only the PROP or PROP_INTEGRAL loop is opened, the tuner
                is controlled by TunerGain.
                For PI_DFB, the generator is not updated at all.
            DFB_OpenLoop (bool): For PI_DFB, compute the DFB generator
                current but do not apply it. Default False.
            DFB_Gain (float): Gain of the Direct RF Feedback. Default 0.
            DFB_PhaseShift (float): Phase shift of the DFB [rad]. The phase
                applied is DFB_PhaseShiftRelative = psi - DFB_PhaseShift.
                Default 0.
            DFB_Delay (int): Loop delay of the DFB [buckets].
                Default: Delay.
            DFB_Every (int): Sampling and clock period of the DFB [buckets].
                Default: Every.
            DFB_SampleNum (int): Number of buckets over which the cavity
                voltage is averaged for the DFB. Default: SampleNum.
            DFB_IIRCutoff (float): Cutoff frequency [Hz] of a first-order
                low-pass (IIR) filter on the cavity voltage measured by the
                DFB, as IIRCutoff for the PI loop. 0 (default): no filter,
                as in mbtrack2. A cutoff between the synchrotron and the
                revolution frequency keeps the DFB acting on the coherent
                synchrotron motion but stops it following the transient
                beam loading at the revolution harmonics, which lowers the
                peak generator power (see Pgen_peak). The filter adds phase
                lag, so the stable DFB_PhaseShift may change. Applied when
                the DFB is initialised.
            IgModulation (complex array): Modulation signal [A] added to the
                generator current of each bucket (as mbtrack2
                ig_modulation_signal), for PROP_INTEGRAL and PI_DFB. Shape
                (h,) for a constant signal, or (n, h): row turn % n is added
                on each turn. Same phasor frame as the generator current.
                No effect with OpenLoop. Default None.
        Returns:
            bl_elem (Element): beam loading element
        """
        kwargs.setdefault("PassMethod", self.default_pass[True])

        # Initialise ring parameters
        self.circumference = ring.circumference
        self.bunch_spos = ring.bunch_spos
        self.ring_harmonic_number = (
            ring.harmonic_number
        )  # ring harmonic number (nbuckets)
        energy = ring.energy
        self.SystemHarmonic = kwargs.pop(
            "SystemHarmonic", int(np.round(frequency / ring.rf_frequency))
        )
        harmonic_number = (
            self.SystemHarmonic * ring.harmonic_number
        )  # cavity harmonic number
        if harmonic_number % 1 != 0:
            error_string = (
                "Cavity harmonic number must be an integer"
                "Please check SystemHarmonic"
            )
            raise AtError(error_string)
        harmonic_number = int(harmonic_number)

        self._nbunch = ring.nbunch
        self._beta = ring.beta  # particle velocity (NOT cavity beta)
        self._cavitymode = int(cavitymode)

        # Initialise resonator parameters
        self.CavityBeta = cavitybeta
        self.Rshunt = rshunt / (1 + self.CavityBeta)
        self.Rshunt_unloaded = rshunt
        self.Qfactor = qfactor / (1 + self.CavityBeta)

        self.Qfactor_unloaded = qfactor

        # Initialise wake computation parameters
        self._wakefact = -ring.circumference / (clight * ring.energy * ring.beta)
        self._nslice = kwargs.pop("Nslice", 101)
        self._nturns = kwargs.pop("Nturns", 1)
        self._turnhistory = None  # Defined here to avoid warning
        self._vbunch = None
        self.NormFact = kwargs.pop("NormFact", 1.0)

        zcuts = kwargs.pop("ZCuts", None)  # fixed or adaptive slicing
        if zcuts is not None:
            self.ZCuts = zcuts

        # Initialise tuner parameters
        self.TunerGain = kwargs.pop("TunerGain", 0.01)
        self.TunerOffset = kwargs.pop("TunerOffset", 0)
        self.TunerAveragingPeriod = kwargs.pop("TunerAveragingPeriod", 1)
        if self.TunerAveragingPeriod < 1:
            error_string = "Tuner Averaging Period must be >= 1"
            raise AtError(error_string)

        # Initialise common regulator parameters
        self.Gain = kwargs.pop("Gain", [1e-3, 1e-3])
        self._delay, self._every, self._samplenum = self._check_fb_params(
            kwargs.pop("Delay", 1), kwargs.pop("Every", 1), kwargs.pop("SampleNum", 1)
        )

        self.cutoff = kwargs.pop("IIRCutoff", 0.0)
        self.FF = kwargs.pop("FF", 1)  # bool
        self._IIRcoef = np.zeros(1)
        self._IIRout = np.zeros(2)
        self._FFconst = np.zeros(2)
        self._I_record = np.zeros(2)
        self.OpenLoop = int(kwargs.pop("OpenLoop", 0))
        self._DFB_openloop = bool(kwargs.pop("DFB_OpenLoop", 0))

        # Initlise CavityMode=Passive parameters
        self.detune = detune

        # Initialise CavityMode=Passive_SetVoltage parameters
        self._passive_vset = kwargs.pop("PassiveVoltage", 0.0)

        # Initialise DFB Parameters
        # private storage: the public properties re-initialise the DFB
        self._DFB_gain = float(kwargs.pop("DFB_Gain", 0.0))
        self._DFB_phaseshift = float(kwargs.pop("DFB_PhaseShift", 0.0))
        self._DFB_iircutoff = float(kwargs.pop("DFB_IIRCutoff", 0.0))
        self._DFB_delay, self._DFB_every, self._DFB_samplenum = self._check_fb_params(
            kwargs.pop("DFB_Delay", self._delay),
            kwargs.pop("DFB_Every", self._every),
            kwargs.pop("DFB_SampleNum", self._samplenum),
        )
        self.IgModulation = kwargs.pop("IgModulation", None)
        ####################################
        ### Next we perform all the checks #
        ####################################
        if not isinstance(cavitymode, CavityMode):
            error_string = "CavityMode has to be an instance of CavityMode"
            raise TypeError(error_string)

        if self._cavitymode == 1:
            if not isinstance(fbmode, FeedbackMode):
                err_string = (
                    "For an active cavity, fbmode has to be defined as an "
                    "instance of FeedbackMode"
                )
                raise TypeError(err_string)
            self._fbmode = int(fbmode)
        else:
            self._fbmode = 0

        # Here we make checks relating to the passive cavity with FB
        if self.detune == 0 and self._cavitymode == 3:
            err_string = (
                "Cannot start passive cavity feedback from zero detuning."
                "You must decide at the beginning which polarity you want."
                "This problem arises because the loop does not know which "
                "polarity to take!"
            )
            raise AtError(err_string)

        # Check that the cavity frequency provided is SystemHarmonic * ring.rf_frequency
        check_frequency = np.abs(frequency - self.SystemHarmonic * ring.rf_frequency)
        if check_frequency > 1.0:  # 1 Hz is the limit for the float check
            error_string = (
                "Cavity frequency must be SystemHarmonic*rf_frequency within 1 Hz."
                "For detuned cavities, set the cavity frequency to be on resonance "
                "then use the detune argument."
            )
            raise AtError(error_string)

        # buffer size
        self._buffersize = kwargs.pop("buffersize", 0)

        # Initlise the buffers before super. Redefined later.
        self._vgen_buffer = np.zeros(1)
        self._vbeam_buffer = np.zeros(1)
        self._vbunch_buffer = np.zeros(1)
        self._vgen_bunch_buffer = np.zeros(1)

        super().__init__(
            family_name, length, voltage, frequency, harmonic_number, energy, **kwargs
        )

        # ts says where the beam will be. Is either provided or computed.
        ts = kwargs.pop("ts", None)
        if ts is None:
            _, ts = get_timelag_fromU0(ring)
        self._ts = ts

        # this one has to come after the super in order to properly initialise
        cavity_voltage = self.Voltage
        if self._cavitymode == 3:
            cavity_voltage = self._passive_vset

        # phis must be defined in such a way that the beam loading compensation
        # works for any value of TimeLag.
        self._phis = (
            2
            * np.pi
            * self.Frequency
            * (-self._ts - self.TimeLag)
            / (self._beta * clight)
        )
        if ring.particle.charge > 0.0:
            self._phis += np.pi

        # The below is needed because atan2 returns phases between -pi and pi
        # this prevents a setpoint being provided that is impossible
        # to achieve
        while self._phis < -np.pi:
            self._phis += 2 * np.pi
        while self._phis > np.pi:
            self._phis -= 2 * np.pi

        # Initlise some parameters needed
        self._vbeam_phasor = np.zeros(2)
        self._vbeam = np.zeros(2)
        self._vgen = np.zeros(3)

        # Here we define the cavity setpoints, finally
        self._vcav = np.array([cavity_voltage, self._phis])
        self.clear_history(ring=ring)

        # these big chaps are all for the memory assignment in C
        self._ig_phasor = np.zeros((ring.harmonic_number, 2), order="F")
        self._ig_phasor_record = np.zeros((ring.harmonic_number, 2), order="F")
        self._generator_phasor_record = np.zeros((ring.harmonic_number, 2), order="F")
        self._cavity_phasor_record = np.zeros((ring.harmonic_number, 2), order="F")

        self._samplestart = np.zeros(1, dtype=np.int64)
        self._DFB_samplestart = np.zeros(1, dtype=np.int64)

    def is_compatible(self, other):
        return False

    def clear_history(self, ring=None):
        if ring is not None:
            self._vbunch = np.zeros((self.ring_harmonic_number, 2), order="F")
            self._init_bl_params(ring)
            self._init_fb_buffers()
            self._init_dfb_buffers()
            self._TunerParams = np.array([0.0, 0.0])  # TunerCount and TunerDiff

        tl = self._nturns * self._nslice * self._nbunch
        self._turnhistory = np.zeros((tl, 4), order="F")

        if self._buffersize > 0:
            self._vgen_buffer = np.zeros((3, self._buffersize), order="F")
            self._vbeam_buffer = np.zeros((2, self._buffersize), order="F")
            self._vbunch_buffer = np.zeros(
                (self.ring_harmonic_number, 2, self._buffersize), order="F"
            )
            self._vgen_bunch_buffer = np.zeros(
                (self.ring_harmonic_number, 2, self._buffersize), order="F"
            )

    def _set_optimum_detuning(self, current):
        psi = np.arctan(-2 * current * self.Rshunt / self.Voltage * np.cos(self._phis))
        return psi

    def _compute_generator_parameters(self, current, psi):
        """
        This function was taken from MBTRACK2 (A. Gamelin et al),
        which is based on [1].

        [1] Wilson, P. B. (1994). Fundamental-mode rf design in e+ e- storage ring
            factories. In Frontiers of Particle Beams: Factories with e+ e-Rings
            (pp. 293-311). Springer, Berlin, Heidelberg.
        """
        # Generator power [W] - Eq. (4.1.2) [1] corrected with factor
        # (1+beta)**2 instead of (1+beta**2)

        Pg = (
            self.Voltage**2
            * (1 + self.CavityBeta) ** 2
            / (2 * self.Rshunt_unloaded * 4 * self.CavityBeta * np.cos(psi) ** 2)
            * (
                (
                    -np.sin(self._phis)
                    + 2
                    * current
                    * self.Rshunt_unloaded
                    / (self.Voltage * (1 + self.CavityBeta))
                    * np.cos(psi) ** 2
                )
                ** 2
                + (
                    np.cos(self._phis)
                    + 2
                    * current
                    * self.Rshunt_unloaded
                    / (self.Voltage * (1 + self.CavityBeta))
                    * np.cos(psi)
                    * np.sin(psi)
                )
                ** 2
            )
        )

        # Generator voltage at resonance [V] - Eq. (3.2.2) [1]
        Vgr = (
            2
            * self.CavityBeta ** (1 / 2)
            / (1 + self.CavityBeta)
            * (2 * self.Rshunt_unloaded * Pg) ** (1 / 2)
        )

        # Generator voltage [V]
        Vg = Vgr * np.cos(psi)

        vbr = 2 * current * self.Rshunt

        numerator = self.Voltage * np.cos(self._phis) + vbr * np.cos(psi) * np.sin(psi)

        denominator = -self.Voltage * np.sin(self._phis) + vbr * np.cos(psi) ** 2
        theta_g = np.arctan2(numerator, denominator) - np.pi / 2

        ## This needs checking
        """
        if numerator>0 and denominator<0:
            theta_g -= np.pi
        elif numerator>0 and denominator>0:
            theta_g -= np.pi
        if theta_g < np.pi:
            theta_g += 2*np.pi
        """
        return np.array([Vg, theta_g, Pg])

    def _init_bl_params(self, ring):
        current = ring.beam_current
        if (self._cavitymode == 1) and (current > 0.0):
            psi = self._set_optimum_detuning(current)
            if np.isnan(psi):
                psi = 0.0
                warning_string = (
                    "Unusual cavity configuration found."
                    "Setting initial psi to 0 to avoid NaNs"
                )
                warnings.warn(AtWarning(warning_string), stacklevel=2)
            psi += self.TunerOffset
            vgen, theta_g, _ = self._compute_generator_parameters(current, psi)

        elif self._cavitymode in {2, 3}:
            vgen = 0
            theta_g = 0
            psi = np.arctan(
                2 * self.Qfactor * (1 - self.Frequency / (self.Frequency + self.detune))
            )
        else:
            vgen = self.Voltage
            psi = 0
            theta_g = self._phis

        self._vbeam = np.array([2 * current * self.Rshunt * np.cos(psi), np.pi + psi])

        self._vgen = np.array([vgen, theta_g, psi])

        omr = 2 * np.pi * self.ResFrequency
        alpha = 1j * omr - omr / (2 * self.Qfactor)
        kloss = self.Rshunt * omr / (2 * self.Qfactor)
        t0 = ring.circumference / (ring.beta * clight)
        tb = ring.bunch_spos / (ring.beta * clight)
        jumps = -2 * kloss * ring.bunch_currents * t0
        vbp_complex = np.sum(jumps * np.exp(alpha * (t0 - tb))) / (
            1 - np.exp(alpha * t0)
        )

        self._vbeam_phasor = np.array([np.abs(vbp_complex), np.angle(vbp_complex)])

    def _check_fb_params(self, delay, every, samplenum):
        if delay < 1:
            error_string = "Attribute Delay must be >= 1"
            raise AtError(error_string)
        if not 1 <= every <= self.ring_harmonic_number:
            error_string = "Attribute Every must be between 1 and ring.harmonic_number"
            raise AtError(error_string)
        if samplenum < 1:
            error_string = "Attribute SampleNum must be >= 1"
            raise AtError(error_string)
        if samplenum > self.ring_harmonic_number:
            warning_string = (
                "SampleNum cannot be greater than number of buckets. "
                "Setting SampleNum to ring.harmonic_number. "
                "Consider using Delay instead of SampleNum."
            )
            warnings.warn(AtWarning(warning_string), stacklevel=2)
            samplenum = self.ring_harmonic_number
        return delay, every, samplenum

    def _init_fb_buffers(self):
        self._recordsize = int(np.ceil(self._delay / self._every))
        self._voltdelay = np.ones(self._delay) * self._vcav[0]
        self._phasedelay = np.ones(self._delay) * self._vcav[1]
        self._vc_previous = np.zeros((self._samplenum, 2), order="F")
        self._diff_record = np.zeros((self._recordsize, 2), order="F")
        self._pil_init = np.zeros(1)

    def _init_dfb_buffers(self):
        self._DFB_recordsize = int(np.ceil(self._DFB_delay / self._DFB_every))

        self._DFB_vc_previous = np.zeros((self._DFB_samplenum, 2), order="F")
        self._DFB_vc_record = np.zeros((self._DFB_recordsize, 2), order="F")

        self._DFB_ig_phasor = np.zeros((self.ring_harmonic_number, 2), order="F")

        self._DFB_init = np.zeros(1)
        self._DFB_IIRcoef = np.zeros(1)
        self._DFB_IIRout = np.zeros(2)

    @property
    def Delay(self):
        """Loop delay, in turns (PROP) or buckets (PROP_INTEGRAL)."""
        return self._delay

    @Delay.setter
    def Delay(self, value):
        self._delay, self._every, self._samplenum = self._check_fb_params(
            int(value), self._every, self._samplenum
        )
        self._init_fb_buffers()

    @property
    def DFB_Delay(self):
        """Loop delay of DFB in buckets."""
        return self._DFB_delay

    @DFB_Delay.setter
    def DFB_Delay(self, value):
        self._DFB_delay, self._DFB_every, self._DFB_samplenum = self._check_fb_params(
            int(value), self._DFB_every, self._DFB_samplenum
        )
        self._init_dfb_buffers()

    @property
    def DFB_Gain(self):
        """Gain of the DFB. Setting it re-initialises the DFB."""
        return self._DFB_gain

    @DFB_Gain.setter
    def DFB_Gain(self, value):
        self._DFB_gain = float(value)
        self._init_dfb_buffers()

    @property
    def DFB_PhaseShift(self):
        """Phase shift of the DFB [rad]. Setting it re-initialises the DFB."""
        return self._DFB_phaseshift

    @DFB_PhaseShift.setter
    def DFB_PhaseShift(self, value):
        self._DFB_phaseshift = float(value)
        self._init_dfb_buffers()

    @property
    def DFB_OpenLoop(self):
        """DFB current computed but not applied. Setting it re-initialises the DFB."""
        return self._DFB_openloop

    @DFB_OpenLoop.setter
    def DFB_OpenLoop(self, value):
        self._DFB_openloop = bool(value)
        self._init_dfb_buffers()

    @property
    def DFB_IIRCutoff(self):
        """Cutoff of the DFB low-pass filter [Hz]. Setting it re-initialises the DFB."""
        return self._DFB_iircutoff

    @DFB_IIRCutoff.setter
    def DFB_IIRCutoff(self, value):
        self._DFB_iircutoff = float(value)
        self._init_dfb_buffers()

    @property
    def DFB_PhaseShiftRelative(self) -> float:
        """Phase shift applied by the DFB [rad]: psi - DFB_PhaseShift,
        with psi the cavity detuning angle Vgen[2]."""
        return self.Vgen[2] - self.DFB_PhaseShift

    @property
    def IgModulation(self):
        """Modulation signal added to the generator current [A], shape (n, h).

        Row turn % n is added to the generator current of each bucket on
        that turn, for PROP_INTEGRAL and PI_DFB. None if not set. It only
        drives the generator voltage: it is not included in _ig_phasor,
        _ig_phasor_record, FFconst or Pgen_*.
        """
        mod = getattr(self, "_ig_modulation", None)
        if mod is None:
            return None
        h = self.ring_harmonic_number
        return (mod[:h] + 1j * mod[h:]).T

    @IgModulation.setter
    def IgModulation(self, value):
        if value is None:
            if hasattr(self, "_ig_modulation"):
                del self._ig_modulation
            return
        h = self.ring_harmonic_number
        mod = np.atleast_2d(np.asarray(value, dtype=complex))
        if mod.ndim != 2 or mod.shape[1] != h:
            error_string = f"IgModulation must have shape ({h},) or (n, {h})"
            raise AtError(error_string)
        # (2h, n): column t = [Re, Im] of turn t, read by the C code
        self._ig_modulation = np.asfortranarray(np.vstack((mod.real.T, mod.imag.T)))

    @property
    def DFB_psi(self) -> float | None:
        """
        Return detuning angle value with Direct RF feedback in [rad].
        None until the DFB is initialised by tracking.

        Fig. 4 of Akai, PRAB 25, 102002 (2022), see FeedbackMode [3].
        """
        value = None
        if self._DFB_init:
            phase_cavity = np.mean(self._cavity_phasor_record, axis=0)
            phase_cavity = np.angle(phase_cavity[0] + 1j * phase_cavity[1])

            phase_generator = np.mean(self._ig_phasor_record, axis=0)
            phase_generator = np.angle(phase_generator[0] + 1j * phase_generator[1])
            # wrapped to (-pi, pi]: the two angles can straddle the branch cut
            value = np.angle(np.exp(1j * (phase_cavity - phase_generator)))
        return value

    @property
    def DFB_alpha(self) -> float | None:
        """
        Return the amplitude ratio alpha of the DFB in [dB].
        None until the DFB is initialised by tracking.

        Near Eq. (13) of Akai, PRAB 25, 102002 (2022), see FeedbackMode [3].
        """
        value = None
        if self._DFB_init:
            mean_ig_phasor = np.mean(self._ig_phasor_record, axis=0)
            mean_ig_phasor = mean_ig_phasor[0] + 1j * mean_ig_phasor[1]

            mean_dfb_phasor = np.mean(self._DFB_ig_phasor, axis=0)
            mean_dfb_phasor = mean_dfb_phasor[0] + 1j * mean_dfb_phasor[1]

            fac = np.abs(mean_dfb_phasor / mean_ig_phasor)
            value = 20 * np.log10(fac)
        return value

    @property
    def DFB_gamma(self) -> float | None:
        """
        Return the gain gamma of the DFB.
        None until the DFB is initialised by tracking.

        Near Eq. (13) of Akai, PRAB 25, 102002 (2022), see FeedbackMode [3].
        """
        value = None
        if self._DFB_init:
            mean_ig_phasor = np.mean(self._ig_phasor_record, axis=0)
            mean_ig_phasor = mean_ig_phasor[0] + 1j * mean_ig_phasor[1]

            mean_dfb_phasor = np.mean(self._DFB_ig_phasor, axis=0)
            mean_dfb_phasor = mean_dfb_phasor[0] + 1j * mean_dfb_phasor[1]

            fac = np.abs(mean_dfb_phasor / mean_ig_phasor)
            value = fac / (1 - fac)
        return value

    @property
    def DFB_Rs(self) -> float | None:
        """
        Return the unloaded shunt impedance with the DFB in [ohm].
        Diagnostic only, not used by the feedback.
        None until the DFB is initialised by tracking.

        Eq. (15) of Akai, PRAB 25, 102002 (2022), see FeedbackMode [3].
        """
        value = None
        if self._DFB_init:
            value = self.Rshunt_unloaded / (1 + self.DFB_gamma * np.cos(self.DFB_psi))
        return value

    @property
    def Every(self):
        """Sampling and clock period of the PI loop [buckets]."""
        return self._every

    @Every.setter
    def Every(self, value):
        self._delay, self._every, self._samplenum = self._check_fb_params(
            self._delay, int(value), self._samplenum
        )
        self._init_fb_buffers()

    @property
    def DFB_Every(self):
        """Sampling and clock period of the DFB loop [buckets]."""
        return self._DFB_every

    @DFB_Every.setter
    def DFB_Every(self, value):
        self._DFB_delay, self._DFB_every, self._DFB_samplenum = self._check_fb_params(
            self._DFB_delay, int(value), self._DFB_samplenum
        )
        self._init_dfb_buffers()

    @property
    def SampleNum(self):
        """Number of buckets for the mean cavity voltage of the PI loop."""
        return self._samplenum

    @SampleNum.setter
    def SampleNum(self, value):
        self._delay, self._every, self._samplenum = self._check_fb_params(
            self._delay, self._every, int(value)
        )
        self._init_fb_buffers()

    @property
    def DFB_SampleNum(self):
        """Number of buckets for the mean cavity voltage of the DFB loop."""
        return self._DFB_samplenum

    @DFB_SampleNum.setter
    def DFB_SampleNum(self, value):
        self._DFB_delay, self._DFB_every, self._DFB_samplenum = self._check_fb_params(
            self._DFB_delay, self._DFB_every, int(value)
        )
        self._init_dfb_buffers()

    @property
    def VoltDelay(self):
        """Delayed cavity voltage measurements of the PROP loop."""
        return self._voltdelay

    @property
    def PhaseDelay(self):
        """Delayed cavity phase measurements of the PROP loop."""
        return self._phasedelay

    @property
    def RecordSize(self):
        """Length of the PI loop delay record."""
        return self._recordsize

    @property
    def DFB_RecordSize(self):
        """Length of the DFB loop delay record."""
        return self._DFB_recordsize

    @property
    def Buffersize(self):
        return self._buffersize

    @Buffersize.setter
    def Buffersize(self, value):
        self._buffersize = value
        self.clear_history()

    @property
    def Vgen_buffer(self):
        """Stored generator voltage data."""
        return self._vgen_buffer

    @property
    def Vbeam_buffer(self):
        """Stored beam induced voltage data."""
        return self._vbeam_buffer

    @property
    def Vbunch_buffer(self):
        """Stored bunch induced voltage data."""
        return np.moveaxis(self._vbunch_buffer, 0, -1)

    @property
    def Vgen_bunch_buffer(self):
        """Stored generator voltage seen by each bucket (amplitude, phase)."""
        return np.moveaxis(self._vgen_bunch_buffer, 0, -1)

    @property
    def Pgen_bunch(self):
        """Generator forward power driving each bucket in the last turn [W].

        P_k = Rshunt_unloaded / (8 CavityBeta) * |ig_k|**2, which is the
        steady-state generator power formula (Wilson, as used in
        _compute_generator_parameters) applied bucket by bucket. ig_k is
        the generator current driving bucket k, including the DFB current.
        For PROP, OpenLoop, or before the PI loop is initialised, the
        scalar generator voltage Vgen is used for all buckets.
        The modulation signal (IgModulation) is not included.
        """
        if self._cavitymode != 1:
            return np.zeros(self.ring_harmonic_number)
        fac = self.Rshunt_unloaded / (8 * self.CavityBeta)
        if self._fbmode >= 2 and self._pil_init[0] and not self.OpenLoop:
            ig = self._ig_phasor_record if self._fbmode == 3 else self._ig_phasor
            return fac * np.sum(ig**2, axis=1)
        rl = self.Rshunt_unloaded / (1 + self.CavityBeta)
        igr = self.Vgen[0] / (rl * np.cos(self.Vgen[2]))
        return np.full(self.ring_harmonic_number, fac * igr**2)

    @property
    def Pgen_mean(self):
        """Generator forward power averaged over the last turn [W]."""
        return np.mean(self.Pgen_bunch)

    @property
    def Pgen_peak(self):
        """Peak generator forward power over the last turn [W]."""
        return np.max(self.Pgen_bunch)

    @property
    def Nslice(self):
        """Number of slices per bunch."""
        return self._nslice

    @Nslice.setter
    def Nslice(self, nslice):
        self._nslice = nslice
        self.clear_history()

    @property
    def Nturns(self):
        """Number of turn for the wake field."""
        return self._nturns

    @Nturns.setter
    def Nturns(self, nturns):
        self._nturns = nturns
        self.clear_history()

    @property
    def TurnHistory(self):
        """Turn history of the slices center of mass."""
        return self._turnhistory

    @property
    def ResFrequency(self):
        """Resonator frequency."""
        delta = (
            self.Frequency * np.tan(self.Vgen[2]) / self.Qfactor
        ) ** 2 + 4 * self.Frequency**2
        freqres = (
            self.Frequency * np.tan(self.Vgen[2]) / self.Qfactor + np.sqrt(delta)
        ) / 2

        return freqres

    @property
    def Vbeam(self):
        """Beam phasor (amplitude, phase)."""
        return self._vbeam

    @property
    def Vbunch(self):
        """Bunch phasor (amplitude, phase)."""
        return self._vbunch

    @property
    def Vcav(self):
        """Cavity phasor (amplitude, phase)."""
        return self._vcav

    @property
    def Vgen(self):
        """Generator phasor (amplitude, phase)."""
        return self._vgen

    @Vgen.setter
    def Vgen(self, value):
        self._vgen = value

    @staticmethod
    def build_from_cav(
        cav: RFCavity,
        ring: Sequence,
        qfactor: float,
        rshunt: float,
        cavitybeta: float,
        cavitymode: CavityMode | None = CavityMode.ACTIVE,
        buffersize: int | None = 0,
        **kwargs,
    ):
        r"""Function to build the BeamLoadingElement from a cavity
        the FamName, Length, Voltage, Frequency and HarmNumber are
        taken from the cavity element.

        Parameters:
            ring:            Lattice object
            qfactor:         Q factor
            rshunt:          Shunt impedance, [:math:`\Omega`]
            cavitybeta:      Cavity coupling factor

        Keyword Arguments:
            Nslice (int):       Number of slices per bunch. Default: 101
            Nturns (int):       Number of turn for the wake field. Default: 1
            ZCuts:              Limits for fixed slicing, default is adaptive
            NormFact (float):   Normalization factor
            cavitymode (CavityMode):  type of beam loaded cavity ACTIVE
                (default) for a cavity with active compensation, or
                PASSIVE to only include the beam induced voltage
            buffersize (int):  Size of the history buffer for vbeam, vgen,
                vbunch and vgen per bunch (default 0)

        Returns:
            bl_elem (Element): beam loading element
        """
        _CAV_ATTRIBUTES = ["Length", "Voltage", "Frequency"]
        _EXCL_ATTRIBUTES = ["PassMethod", "Energy", "HarmNumber"]
        cav_attrs = dict(cav.items())
        family_name = cav_attrs.pop("FamName") + "_BL"
        [cav_attrs.pop(k) for k in _EXCL_ATTRIBUTES]
        cav_args = [cav_attrs.pop(k, getattr(cav, k)) for k in _CAV_ATTRIBUTES]
        if cavitymode == CavityMode.PASSIVE:
            if cav_args[1] != 0.0:
                warnings.warn(AtWarning("Setting Cavity Voltage to 0"), stacklevel=2)
            cav_args[1] = 0.0

        return BeamLoadingElement(
            family_name,
            *cav_args,
            ring,
            qfactor,
            rshunt,
            cavitybeta,
            cavitymode=cavitymode,
            buffersize=buffersize,
            **cav_attrs,
            **kwargs,
        )

    def __repr__(self):
        """Simplified __repr__ to avoid errors due to arguments
        not defined as attributes.
        """
        att = {k: v for (k, v) in self.items() if not k.startswith("_")}
        return f"{self.__class__.__name__}({att})"
