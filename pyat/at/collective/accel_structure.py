"""Accelerating structure with RF focusing and short-range wakefields."""

from __future__ import annotations

__all__ = ["AccelStructure", "set_bunch_charge", "reference_energy"]

import numpy

from ..constants import clight
from ..lattice import Lattice, RFCavity, Collective, All, Refpts
# noinspection PyProtectedMember
from ..lattice.elements.conversions import _array
from .wake_functions import bane_long_wf, bane_trans_wf


class AccelStructure(RFCavity, Collective):
    """Accelerating structure with reference energy change, RF focusing and short-range wakes."""

    _BUILD_ATTRIBUTES = [*RFCavity._BUILD_ATTRIBUTES[:4], "Energy"]
    default_pass = {False: "DriftPass", True: "AccelStructurePass"}
    _conversions = dict(
        RFCavity._conversions,
        NumIntSteps=int,
        Eta=float,
        BetaWave=float,
        EdgeFocusing=int,
        ChangeReference=int,
        NumWakeKicks=int,
        FieldMapBeta=float,
        FieldMapRe=lambda v: _array(v),
        FieldMapIm=lambda v: _array(v),
        IrisRadius=float,
        Gap=float,
        CellLength=float,
        _nslice=int,
        _nelem=int,
        ZCuts=lambda v: _array(v),
        _wakeT=lambda v: _array(v),
        _wakeZ=lambda v: _array(v),
        _wakeDX=lambda v: _array(v),
        _wakeDY=lambda v: _array(v),
    )

    def __init__(
        self,
        family_name: str,
        length: float,
        voltage: float,
        frequency: float,
        energy: float,
        structure_type: str = "SW",
        **kwargs,
    ):
        """
        Args:
            family_name:    Name of the element
            length:         Element length [m]
            voltage:        RF voltage [V]
            frequency:      RF frequency [Hz]
            energy:         Energy [eV], used only when tracking the element alone. In a
              :py:class:`.Lattice` it is replaced by the lattice energy, which must be
              the entrance energy; the reference energy then follows the tracking
            structure_type: ``'SW'`` (standing wave, Eta=1) or ``'TW'`` (travelling wave, Eta=0)

        Keyword Arguments:
            TimeLag=0:          Time lag [m], as in :py:class:`.RFCavity`
            PhaseLag=0:         Phase lag [rad], as in :py:class:`.RFCavity`.
              On crest for ``PhaseLag=pi/2`` (negative charge) or ``-pi/2`` (positive
              charge) with positive voltage
            HarmNumber=0:       Harmonic number
            NumIntSteps=50:     Number of integration steps
            Eta:                Ponderomotive focusing factor (Rosenzweig-Serafini).
              Default given by ``structure_type``
            BetaWave=1:         Phase velocity of the wave / c. The reference particle
              slips in phase when its velocity differs. 0: synchronous with the
              reference particle along the structure (no slip)
            EdgeFocusing=1:    Entrance and exit focusing kicks
            ChangeReference=1:  Update the reference energy along the structure
            IrisRadius:         Iris radius a [m], enables the short-range wakes
            Gap:                Gap length g [m]
            CellLength:         Cell length L [m]
            Nslice=101:         Number of slices per bunch for the wakes
            NumWakeKicks=1:     Number of wake kicks, at the centres of equal sections
            wake_range=0.05:    Range of the wake tables [m], must exceed the bunch
              length: the wake is zero beyond it
            wake_points=10001:  Number of points of the wake tables
            ZCuts:              Limits for fixed slicing, default is adaptive
            field_map:          On-axis field profile E(z), real (standing wave) or
              complex (travelling wave, E(z) = exp(-ikz) for a forward wave), sampled
              uniformly from 0 to ``length``. The field is
              ``Ez(z, t) = Voltage * Im(E(z) * exp(i*phi))`` with phi the RF phase as in
              :py:class:`.RFCavity`. It replaces the averaged model: ``Eta`` and
              ``BetaWave`` are not used. NumIntSteps must resolve the map (20-50
              steps per wavelength)
            FieldMapBeta=1:     Velocity / c of the particle used to normalise the map:
              it gains Voltage on crest, at the same PhaseLag as the averaged model

        With a field map, the energy kick and the paraxial transverse force
        ``-(q r/2)(dEz/dz + (beta/c) dEz/dt)`` are computed from the local field at each
        step, with linear interpolation of the map and of its derivative.

        The focusing follows the averaged Rosenzweig-Serafini (SW) and Chambers (TW)
        models, with the body force of the synchronous wave added for particles slower
        than light or than the wave (RF defocusing, zero for ultra-relativistic
        particles). On crest it agrees with full-field tracking; off crest the real
        end-cell fields change the transfer matrix at the 1e-4 level. Body focusing
        of a real structure can be tuned with ``Eta``. The transfer map is not
        symplectic when the reference energy changes (adiabatic damping): Twiss
        parameters propagated through it are geometric, not normalised.

        The Bane wakes are fits valid for 0.34 <= a/L <= 0.69, 0.54 <= g/L <= 0.87
        and s/L <= 0.15. The transfer matrix error scales as 1/NumIntSteps**2:
        about 3e-5 with 50 steps for an energy gain of the order of the entrance energy.

        Default PassMethod: ``AccelStructurePass``
        """
        harmonic_number = kwargs.pop("HarmNumber", 0)
        wake_range = kwargs.pop("wake_range", 0.05)
        wake_points = kwargs.pop("wake_points", 10001)
        self._nslice = kwargs.pop("Nslice", 101)
        self._nbunch = 1
        field_map = kwargs.pop("field_map", None)
        if field_map is not None:
            if "Eta" in kwargs or "BetaWave" in kwargs:
                raise ValueError("Eta and BetaWave are not used with a field map")
            kwargs.setdefault("FieldMapBeta", 1.0)
            normalised_map = _normalised_map(field_map, length, frequency, kwargs["FieldMapBeta"])
            kwargs.update(Eta=0.0, FieldMapRe=normalised_map.real, FieldMapIm=normalised_map.imag)
        kwargs.setdefault("Eta", 1.0 if structure_type == "SW" else 0.0)
        kwargs.setdefault("NumIntSteps", 50)
        kwargs.setdefault("EdgeFocusing", 1)
        kwargs.setdefault("ChangeReference", 1)
        kwargs.setdefault("PassMethod", self.default_pass[True])
        super().__init__(
            family_name, length, voltage, frequency, harmonic_number, energy, **kwargs
        )
        if hasattr(self, "IrisRadius"):
            self.build_wake(numpy.linspace(0.0, wake_range, wake_points))

    def build_wake(self, srange):
        """Build the Bane short-range wake tables on srange."""
        args = (self.IrisRadius, self.Gap, self.CellLength)
        self._wakeT = srange
        self._nelem = len(srange)
        self._wakeZ = self.Length * bane_long_wf(srange, *args)
        self._wakeDX = self.Length * bane_trans_wf(srange, *args)
        self._wakeDY = self._wakeDX.copy()
        self.clear_history()

    def clear_history(self, ring: Lattice | None = None):
        """Reset the slice history."""
        if ring is not None:
            self._nbunch = getattr(ring, "nbunch", 1)
        self._turnhistory = numpy.zeros((self._nslice * self._nbunch, 4), order="F")

    @property
    def field_map(self) -> numpy.ndarray | None:
        """Normalised on-axis field map, None for the averaged model."""
        if hasattr(self, "FieldMapRe"):
            return self.FieldMapRe + 1j * self.FieldMapIm
        return None

    def _part(self, fr, sumfr):
        if hasattr(self, "FieldMapRe"):
            raise NotImplementedError(f"{self.FamName}: a structure with a field map cannot be split")
        pp = super()._part(fr, sumfr)
        if hasattr(self, "_wakeT"):
            pp._wakeZ = fr * self._wakeZ
            pp._wakeDX = fr * self._wakeDX
            pp._wakeDY = fr * self._wakeDY
            pp._turnhistory = self._turnhistory.copy()
        return pp

    def is_compatible(self, other) -> bool:
        return False

    def _get_longt_motion(self):
        return self.PassMethod != self.default_pass[False]

    def _get_collective(self):
        return hasattr(self, "_wakeT") and self.PassMethod != self.default_pass[False]

    @property
    def Nslice(self):
        """Number of slices per bunch"""
        return self._nslice

    @Nslice.setter
    def Nslice(self, nslice):
        self._nslice = nslice
        self.clear_history()


def set_bunch_charge(ring: Lattice, charge: float):
    """Set the beam current giving the bunch charge [C] in single-pass tracking."""
    ring.beam_current = charge * ring.nbunch * ring.beta * clight / ring.circumference


def _normalised_map(field_map, length: float, frequency: float, beta: float) -> numpy.ndarray:
    """Field map scaled to a unit on-crest gain for a particle of velocity beta*c."""
    field_map = numpy.asarray(field_map, dtype=complex)
    positions = numpy.linspace(0.0, length, field_map.size)
    gain = numpy.trapezoid(field_map * numpy.exp(2j * numpy.pi * frequency * positions / (beta * clight)), positions)
    return field_map / gain


def _exit_energy(elem: AccelStructure, energy: float, rest_energy: float, charge: float) -> float:
    """Reference energy at the exit of elem, as computed by AccelStructurePass."""
    nsteps = elem.NumIntSteps
    step_length = elem.Length / nsteps
    beta_wave = getattr(elem, "BetaWave", 1.0)
    omega = 2 * numpy.pi * elem.Frequency
    field_map = elem.field_map
    if field_map is not None:
        grid = numpy.linspace(0.0, elem.Length, field_map.size)
        centres = (numpy.arange(nsteps) + 0.5) * step_length
        fields = numpy.interp(centres, grid, field_map.real) + 1j * numpy.interp(centres, grid, field_map.imag)
    time = 0.0
    wave_time = 0.0
    for step in range(nsteps):
        inv_beta = 1.0 / numpy.sqrt(1.0 - (rest_energy / energy) ** 2)
        segment = 0.5 * step_length if step == 0 else step_length
        time += segment * inv_beta / clight
        wave_time += segment * (1.0 / beta_wave if beta_wave > 0.0 else inv_beta) / clight
        field = fields[step] if field_map is not None else numpy.exp(-1j * omega * wave_time) / elem.Length
        phase = omega * (time - elem.TimeLag * inv_beta / clight) - elem.PhaseLag
        energy += charge * elem.Voltage * step_length * (field * numpy.exp(1j * phase)).imag
    return energy


def reference_energy(ring: Lattice, refpts: Refpts = All) -> numpy.ndarray:
    """Reference energy [eV] at refpts in single-pass tracking."""
    rest_energy, charge = ring.particle.rest_energy, ring.particle.charge
    energies = [ring.energy]
    for elem in ring:
        energy = energies[-1]
        if elem.PassMethod == "AccelStructurePass" and elem.ChangeReference:
            energy = _exit_energy(elem, energy, rest_energy, charge)
        energies.append(energy)
    return numpy.array(energies)[ring.get_uint32_index(refpts)]
