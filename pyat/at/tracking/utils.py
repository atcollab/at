"""
Utility functions for tracking simulations
"""
from __future__ import annotations
import numpy
import functools
from contextlib import contextmanager
from collections.abc import Sequence, Iterable
from typing import Optional
from ..lattice import Lattice, Element
from ..lattice import BeamMoments, SliceMoments, Collective, QuantumDiffusion
from ..lattice import SimpleQuantDiff, VariableThinMultipole
from ..lattice import elements, refpts_iterator, set_value_refpts
from ..lattice import DConstant, checktype, checkattr, get_bool_index, AtError
from ..lattice import RFCavity, get_uint32_index
from ..constants import clight


__all__ = ['fortran_align', 'get_bunches', 'format_results',
           'get_bunches_std_mean', 'unfold_beam', 'has_collective',
           'initialize_lpass', 'disable_varelem', 'variable_refs']


DIMENSION_ERROR = 'Input to lattice_pass() must be a 6xN array.'
_COLLECTIVE_ELEMS = (BeamMoments, SliceMoments, Collective)
_VAR_ELEMS = (QuantumDiffusion, SimpleQuantDiff, VariableThinMultipole)
_DISABLE_ELEMS = _COLLECTIVE_ELEMS + _VAR_ELEMS


def _set_beam_monitors(ring: Sequence[Element], nbunch: int, nturns: int):
    """Function to initialize the beam monitors"""
    monitors = list(refpts_iterator(ring, elements.BeamMoments))
    monitors += list(refpts_iterator(ring, elements.SliceMoments))
    for m in monitors:
        m.set_buffers(nturns, nbunch)  
    return len(monitors) == 0


def variable_refs(ring):
    idref = get_bool_index(ring, checkattr('PassMethod', 'IdentityPass'))
    varref = get_bool_index(ring, checktype(_DISABLE_ELEMS))
    varref = varref & ~idref
    return varref


def has_collective(ring) -> bool:
    """True if any element involves collective effects"""
    refs = get_bool_index(ring, checktype(_COLLECTIVE_ELEMS))
    return sum(refs) > 0


def disable_varelem(ring):
    """Function to disable collective effects elements"""
    refs = variable_refs(ring)
    if sum(refs) > 0:
        ring = set_value_refpts(ring, refs, 'PassMethod',
                                'IdentityPass', copy=True)
        # Beam loading cavities keep their nominal RF kick
        for elem in refpts_iterator(ring, refs):
            if isinstance(elem, elements.RFCavity):
                elem.PassMethod = 'RFCavityPass'
    return ring


def _get_bunch_config(lattice, unfoldbeam):
    """Function to get the bunch configuration"""
    nbunch = getattr(lattice, 'nbunch', 1)
    bunch_currents = getattr(lattice, 'bunch_currents', numpy.zeros(1))
    if unfoldbeam:
        bunch_spos = getattr(lattice, 'bunch_spos', numpy.zeros(1))
    else:
        bunch_spos = numpy.zeros(len(bunch_currents))
    return nbunch, bunch_spos, bunch_currents


def _check_ramp(ramp, name: str) -> numpy.ndarray:
    """Function to validate a turn-by-turn ramp"""
    ramp = numpy.array(ramp, dtype=float)
    if ramp.ndim != 1:
        msg = f"{name} must be a 1D array"
        raise AtError(msg)
    return ramp


def _element_values(lattice, ramps: dict) -> dict:
    """Turn-by-turn values of the ramped element attributes"""
    values = {}
    for refpts, attribute, *item, ramp in ramps.get("elements", []):
        elem_indices = get_uint32_index(lattice, refpts, endpoint=False)
        if len(elem_indices) == 0:
            raise AtError(f"No element selected for the {attribute} ramp")
        for elem_index in elem_indices:
            values[int(elem_index), attribute, item[0] if item else -1] = _check_ramp(ramp, attribute)
    return values


def _add_phase_ramps(lattice, values, revolution_times, elapsed_times):
    """Add the phase lags keeping the RF phase continuous for frequency ramps"""
    for elem_index, attribute, _ in list(values):
        if attribute == "Frequency":
            frequency = values[elem_index, attribute, -1]
            rf_cycles = numpy.cumsum(frequency * revolution_times) - frequency * revolution_times
            phase_lag = values.get((elem_index, "PhaseLag", -1), getattr(lattice[elem_index], "PhaseLag", 0.0))
            values[elem_index, "PhaseLag", -1] = phase_lag - 2.0 * numpy.pi * (rf_cycles - frequency * elapsed_times)


def _set_ramps(lattice, ramps: dict, kwargs, originals: dict[int, Element]):
    """Replace the ramped elements by copies and set the ramps of the tracking engine"""
    unknown = set(ramps) - {"energy", "elements"}
    if unknown:
        raise AtError(f"Unknown ramps: {unknown}")
    particle = kwargs.get("particle", getattr(lattice, "particle", None))
    rest_energy = 0.0 if particle is None else particle.rest_energy
    values = _element_values(lattice, ramps)
    lengths = {len(ramp) for ramp in values.values()}
    if "energy" in ramps:
        energy_ramp = _check_ramp(ramps["energy"], "energy ramp")
        if numpy.any(energy_ramp <= rest_energy):
            raise AtError("energy ramp values must be larger than the rest energy")
        kwargs["energy_ramp"] = energy_ramp
        lengths.add(len(energy_ramp))
    if len(lengths) > 1:
        raise AtError("All ramps must have the same length")

    if "energy" in ramps or any(isinstance(lattice[i], RFCavity) for i, _, _ in values):
        if any(elem.PassMethod == "IBSPass" and getattr(elem, "_model", "") != "MODES_4D" for elem in lattice):
            raise AtError("Energy or RF ramps require IBSElements with model=IBSModel.MODES_4D")
    if any(attribute == "Frequency" for _, attribute, _ in values):
        lattice_energy = kwargs.get("energy", getattr(lattice, "energy", None))
        energies = kwargs.get("energy_ramp", numpy.full(lengths.pop(), lattice_energy))
        betas = 1.0 / numpy.sqrt(1.0 + rest_energy**2 / (energies**2 - rest_energy**2))
        revolution_times = sum(getattr(elem, "Length", 0.0) for elem in lattice) / (betas * clight)
        elapsed_times = numpy.cumsum(revolution_times) - revolution_times
        _add_phase_ramps(lattice, values, revolution_times, elapsed_times)

    originals.update((elem_index, lattice[elem_index]) for elem_index, _, _ in values)
    for elem_index, element in originals.items():
        lattice[elem_index] = element.copy() if isinstance(element, Collective) else element.deepcopy()
    for elem_index, attribute, item in values:
        if item >= 0:
            array = numpy.array(getattr(lattice[elem_index], attribute), dtype=float)
            if array.ndim != 1 or item >= array.size:
                raise AtError(f"{attribute}[{item}] of {lattice[elem_index].FamName} cannot be ramped")
            setattr(lattice[elem_index], attribute, array)
    kwargs["element_ramps"] = [(*key, ramp) for key, ramp in values.items()]


@contextmanager
def ramped_lattice(lattice: list[Element], kwargs):
    """Replace the ramped elements of the lattice by copies during tracking."""
    ramps = kwargs.pop("ramps", None)
    originals = {}
    try:
        if ramps is not None:
            _set_ramps(lattice, ramps, kwargs, originals)
        yield
    finally:
        for elem_index, element in originals.items():
            lattice[elem_index] = element


def initialize_lpass(lattice: Iterable[Element], nturns: int,
                     kwargs) -> list[Element]:
    """Function to initialize keyword arguments for lattice tracking"""
    periodicity = getattr(lattice, "periodicity", 1)
    if not isinstance(lattice, list):
        lattice = list(lattice)
    if periodicity != 1 and any(e.is_collective for e in lattice):
        msg = "Tracking with collective effects requires periodicity=1"
        raise AtError(msg)
    unfoldbeam = kwargs.pop('unfold_beam', True)
    nbunch, bspos, bcurrents = _get_bunch_config(lattice, unfoldbeam)
    harmonic_number = getattr(lattice, 'harmonic_number', 1)
    fillpattern = getattr(lattice, 'fillpattern', numpy.zeros(harmonic_number)) 
    kwargs.update(bunch_currents=bcurrents, bunch_spos=bspos,
                  harmonic_number=harmonic_number, fillpattern=fillpattern)
    no_bm = _set_beam_monitors(lattice, nbunch, nturns)
    kwargs['keep_lattice'] = kwargs.get('keep_lattice', False) and no_bm
    pool_size = kwargs.pop('pool_size', None)
    start_method = kwargs.pop('start_method', None)
    if kwargs.get('use_mp', False):
        kwargs['pool_size'] = pool_size
        kwargs['start_method'] = start_method
    return lattice


def fortran_align(func):
    # noinspection PyShadowingNames
    """decorator to ensure that *r_in* is Fortran-aligned

    :py:func:`fortran_align` ensures that the 2nd argument (usually *r_in*) of
    the decorated function is Fortran-aligned before calling the function

    Example:

        >>> @fortran_align
        ... def element_pass(element: Element, r_in, **kwargs):
        ... ...

        Ensure that *r_in* is Fortran-aligned
    """
    @functools.wraps(func)
    def wrapper(lattice, r_in, *args, **kwargs):
        assert r_in.shape[0] == 6 and r_in.ndim in (1, 2), DIMENSION_ERROR
        if r_in.flags.f_contiguous:
            return func(lattice, r_in, *args, **kwargs)
        else:
            r_fin = numpy.asfortranarray(r_in)
            r_out = func(lattice, r_fin, *args, **kwargs)
            r_in[:] = r_fin[:]
            return r_out
    return wrapper


def format_results(results, r_in, losses):
    """Function to format the ouput of parallelized tracking"""
    lin, lout = zip(*results)
    # Update r_in with values at the end of tracking
    numpy.concatenate(lin, out=r_in, axis=1)
    if losses:
        lout, ldic = zip(*lout)
        keys = ldic[0].keys()
        dicout = dict(((k, numpy.hstack([li[k] for li in ldic]))
                      for k in keys))
        return numpy.concatenate(lout, axis=1), dicout
    else:
        return numpy.concatenate(lout, axis=1)


def get_bunches(r_in: numpy.ndarray, nbunch: int,
                selected_bunches: Optional[numpy.ndarray] = None):
    """Function to get the bunches particles 6D coordinates

    Parameters:
      r_in: 6 x n_particles Fortran-ordered numpy array.
      nbunch: integer, total number of bunches
      selected_bunches: integer or array of integers, index
      of the selected bunches

    Returns:
      List of ndarray containing the 6 x n particles coordinates
      of the selected bunches
    """
    if selected_bunches is None:
        selected_bunches = numpy.arange(nbunch)
    else:
        selected_bunches = numpy.atleast_1d(selected_bunches)
    bunches = [r_in.T[ib::nbunch].T for ib in selected_bunches]
    return bunches


def get_bunches_std_mean(r_in: numpy.ndarray, nbunch: int,
                         selected_bunches: Optional[numpy.ndarray] = None):
    """Function to get the bunches standard deviation and center
    of mass

    Parameters:
      r_in: 6 x n_particles Fortran-ordered numpy array.
      nbunch: integer, total number of bunches
      selected_bunches: integer or array of integers, index
      of the selected bunches

    Returns:
      Lists of ndarray containing the 6D standard deviation
      and center of mass (std, mean)
    """
    bunches = [b[:, ~numpy.isnan(b[0])]
               for b in get_bunches(r_in, nbunch, selected_bunches)]
    std = [numpy.std(b, axis=1) for b in bunches]
    mean = [numpy.mean(b, axis=1) for b in bunches]
    return std, mean


def unfold_beam(ring: Lattice, beam: numpy.ndarray,
                **kwargs) -> numpy.ndarray:
    """Function to unfold the beam based on the ring fill pattern.
    The input particle distribution has to be in on bucket 0.
    Particle are distributed in bunches using ``i%ring.nbunch``
    where i is the particle index.
    For each bunches the absolute ``ct`` is computed using the 6D
    closed orbit search, this closed orbit is added to the input
    particles.

    Parameters:
        ring: Lattice description
        beam: array with shape(6, nparticles)

    Keyword Arguments:
        convergence (float):    Convergence criterion for 6D orbit
          Default: :py:data:`DConstant.OrbConvergence <.DConstant>`
        max_iterations (int):   Maximum number of iterations for
          6D orbit.
          Default: :py:data:`DConstant.OrbMaxIter <.DConstant>`
    Return:
        beam (numpy.ndarray): unfolded beam
    """
    conv = kwargs.pop('convergence', DConstant.OrbConvergence)
    maxiter = kwargs.pop('max_iterations', DConstant.OrbMaxIter)
    o60, _ = ring.find_orbit(max_iterations=maxiter, convergence=conv)
    unfolded_beam = numpy.zeros(beam.shape)
    for i, spos in enumerate(ring.bunch_spos):
        guess = o60.copy()
        guess[5] += spos
        o6, _ = ring.find_orbit(guess=guess, max_iterations=maxiter,
                                convergence=conv)
        unfolded_beam[:, i::ring.nbunch] = (beam[:, i::ring.nbunch].T + o6).T
    return unfolded_beam
