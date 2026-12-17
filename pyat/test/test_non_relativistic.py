import numpy as np
import pytest
from scipy.constants import physical_constants

import at
from at.collective.ibs import IBSElement
from at.constants import clight, e_mass, p_mass


def _energy(rest_energy, beta0):
    return rest_energy / np.sqrt(1.0 - beta0 * beta0)


def _proton_ring(hmba_lattice, energy, voltage):
    ring = hmba_lattice.deepcopy()
    ring.particle = "proton"
    ring.energy = energy
    ring.disable_6d()
    ring.set_rf_frequency()
    ring.set_rf_voltage(voltage)
    return ring


def test_particles():
    assert at.Particle("antiproton").rest_energy == p_mass
    u_mass = (
        1.0e6 * physical_constants["atomic mass constant energy equivalent in MeV"][0]
    )
    rest_energy = 208 * u_mass - 82 * e_mass
    energy = 1.5 * rest_energy
    particle = at.Particle("Pb208", rest_energy=rest_energy, charge=82)
    ring = at.Lattice([at.Drift("D", 1.0)], energy=energy, particle=particle)
    pc = np.sqrt(energy**2 - rest_energy**2)
    np.testing.assert_allclose(ring.BRho, pc / clight / 82, rtol=1e-15)


@pytest.mark.parametrize("particle", ["relativistic", "proton"])
def test_drift_tof(particle):
    length, beta0 = 10.0, 0.5
    energy = _energy(p_mass, beta0)
    deltas = np.array([-1.0e-3, 1.0e-4, 1.0e-3])
    r = np.zeros((6, 3), order="F")
    r[4] = deltas
    at.Drift("D", length).track(
        r, energy=energy, particle=at.Particle(particle), in_place=True
    )
    if particle == "relativistic":
        np.testing.assert_array_equal(r[5], 0.0)
    else:
        betagamma = beta0 / np.sqrt(1.0 - beta0**2) * (1.0 + deltas)
        betarel = betagamma / np.sqrt(1.0 + betagamma**2)
        expected = length * (1.0 - betarel / beta0)
        np.testing.assert_allclose(r[5], expected, rtol=1e-10)


@pytest.mark.parametrize("particle", ["proton", "antiproton"])
def test_rf_kick(particle):
    voltage, frequency, ct = 1.0e6, 1.0e8, 0.1
    beta0 = 0.5
    energy = _energy(p_mass, beta0)
    charge = at.Particle(particle).charge
    cavity = at.RFCavity("RF", 0.0, voltage, frequency, 1, energy)
    r = np.zeros((6, 1), order="F")
    r[5] = ct
    cavity.track(r, energy=energy, particle=at.Particle(particle), in_place=True)
    tau = ct / (beta0 * clight)
    energy_out = energy + charge * voltage * np.sin(2.0 * np.pi * frequency * tau)
    p0 = np.sqrt(energy**2 - p_mass**2)
    p_out = np.sqrt(energy_out**2 - p_mass**2)
    np.testing.assert_allclose(r[4, 0], p_out / p0 - 1.0, rtol=1e-12)
    np.testing.assert_allclose(r[5, 0], ct * (p_out / energy_out) / beta0, rtol=1e-12)


def test_slip_factor(hmba_lattice):
    ring = _proton_ring(hmba_lattice, _energy(p_mass, 0.9), 0.0)
    dp = 1.0e-6
    ct = []
    for d in (-dp, dp):
        orbit = ring.find_orbit4(dp=d)[0].reshape(6, 1).copy()
        ct.append(ring.track(orbit)[0][5, 0, 0, 0])
    dct_ddelta = (ct[1] - ct[0]) / (2.0 * dp)
    expected = (ring.mcf - 1.0 / ring.gamma**2) * ring.cell_length
    np.testing.assert_allclose(dct_ddelta, expected, rtol=1e-6)
    np.testing.assert_allclose(
        ring.slip_factor, -expected / ring.cell_length, rtol=1e-12
    )


def test_orbit_df(hmba_lattice):
    ring = _proton_ring(hmba_lattice, _energy(p_mass, 0.9), 0.0)
    frequency = ring.get_rf_frequency()
    df = 1.0e-6 * frequency
    orbit, _ = ring.find_orbit4(df=df)
    np.testing.assert_allclose(orbit[4], df / frequency / ring.slip_factor, rtol=1e-3)


def test_ibs_negative_rate(hmba_lattice):
    ring = _proton_ring(hmba_lattice, 1.4e9, 1.0e6)
    ring.enable_6d(at.RFCavity)
    ring.set_cavity_phase()
    ring.beam_current = 1.0e-3
    ibs_ring = ring.deepcopy()
    ibs_ring.insert(0, IBSElement("IBS", ring))
    ibs_ring.periodicity = 1
    sigma = at.sigma_matrix(
        ring, emitx=1.0e-7, emity=1.0e-8, blength=0.05, espread=1.0e-4
    )
    r0 = at.beam(1000, sigma)
    with pytest.raises(ValueError):
        ibs_ring.track(r0, nturns=1, refpts=None)
