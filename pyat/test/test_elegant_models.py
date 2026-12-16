import numpy as np
import pytest

import at


def test_lindberg_fringe_needs_gap():
    bend = at.Dipole(
        "B",
        1.0,
        0.1,
        FringeBendEntrance=5,
        FullGap=0.0,
        PassMethod="ExactSectorBendPass",
    )
    with pytest.raises(ValueError):
        at.element_pass(bend, np.zeros(6))


def test_exact_corrector_reference_orbit():
    length, kicks = 0.5, (0.02, 0.01)
    corrector = at.Corrector("C", length, kicks, PassMethod="ExactCorrectorPass")
    rout = at.element_pass(corrector, np.zeros(6))
    pz = np.sqrt(1.0 - rout[1] ** 2 - rout[3] ** 2)
    theta = np.arctan(np.hypot(*np.tan(kicks)))
    tilt = np.arctan2(np.tan(kicks[1]), np.tan(kicks[0]))
    offset = length * np.tan(theta / 2)
    np.testing.assert_allclose(rout[[1, 3]] / pz, np.tan(kicks), rtol=0, atol=1e-16)
    np.testing.assert_allclose(
        rout[[0, 2]],
        offset * np.array([np.cos(tilt), np.sin(tilt)]),
        rtol=0,
        atol=1e-16,
    )


def test_load_elegant_edge_models(tmp_path):
    lattice_file = tmp_path / "lattice.lte"
    lattice_file.write_text(
        "B: CSBEND, L=1.0, ANGLE=0.5, HGAP=0.02, FINT2=0.4, H1=0.1, EDGE1_EFFECTS=4\n"
        "Q: KQUAD, L=0.3, K1=1.2, EDGE1_EFFECTS=2, EDGE2_EFFECTS=2,"
        " I0P=0.01, I0M=-0.01\n"
        "C: EKICKER, L=0.2, HKICK=1e-3, VKICK=2e-3\n"
        "RING: LINE=(B,Q,C)\n"
    )
    bend, quad, corrector = at.load_elegant(lattice_file, use="RING")
    assert (
        bend.PassMethod,
        bend.FringeBendEntrance,
        bend.FringeBendExit,
        bend.FullGap,
    ) == ("ExactCurvilinearBendPass", 5, 1, 0.04)
    assert (bend.FringeInt1, bend.FringeInt2, bend.H1) == (0.5, 0.4, 0.1)
    assert (quad.PassMethod, quad.FringeQuadEntrance, quad.fringeIntP0[0]) == (
        "ExactMultipolePass",
        2,
        0.01,
    )
    assert isinstance(corrector, at.Corrector)
    assert corrector.PassMethod == "ExactCorrectorPass"


def test_exact_corrector_not_split():
    corrector = at.Corrector("C", 0.5, (0.02, 0.01), PassMethod="ExactCorrectorPass")
    assert corrector.divide([0.5, 0.5]) == [corrector]


def test_lindberg_sector_equals_rectangular():
    attributes = {
        "EntranceAngle": 0.05,
        "ExitAngle": 0.05,
        "FullGap": 0.05,
        "FringeInt1": 0.5,
        "FringeInt2": 0.5,
        "FringeBendEntrance": 5,
        "FringeBendExit": 5,
    }
    sector = at.Dipole("B", 1.0, 0.1, PassMethod="ExactSectorBendPass", **attributes)
    rectangular = at.Dipole(
        "B", 1.0, 0.1, PassMethod="ExactRectangularBendPass", **attributes
    )
    rin = np.array([1e-3, 1e-4, 1e-3, 1e-4, 1e-3, 0.0])
    np.testing.assert_allclose(
        at.element_pass(rectangular, rin.copy()),
        at.element_pass(sector, rin.copy()),
        rtol=0,
        atol=1e-13,
    )


def test_curvilinear_pure_dipole():
    rin = np.array([1e-3, 1e-4, 1e-3, 1e-4, 1e-3, 0.0])
    rout = [
        at.element_pass(at.Dipole("B", 1.0, 0.1, PassMethod=method), rin.copy())
        for method in ("ExactSectorBendPass", "ExactCurvilinearBendPass")
    ]
    np.testing.assert_array_equal(rout[0], rout[1])


def test_elegant_round_trip(tmp_path):
    lattice_file = tmp_path / "lattice.lte"
    lattice_file.write_text(
        "B: CSBEND, L=1.0, ANGLE=0.1, E1=0.05, HGAP=0.02, FINT2=0.4, K1=0.3, K2=5,"
        " EDGE1_EFFECTS=4, N_SLICES=20\n"
        "BX: CSBEND, L=1.0, ANGLE=0.1, EDGE1_EFFECTS=0, EXPAND_HAMILTONIAN=1\n"
        "Q: KQUAD, L=0.3, K1=1.2, EDGE1_EFFECTS=2, I0P=0.01, I0M=-0.01\n"
        "D: EDRIFT, L=0.5\n"
        "C: EKICKER, L=0.2, HKICK=1e-3, VKICK=2e-3\n"
        "RING: LINE=(B,BX,Q,D,C)\n"
    )
    loaded = at.load_elegant(lattice_file, use="RING")
    at.save_elegant(loaded, tmp_path / "saved.lte", use="RING")
    reloaded = at.load_elegant(tmp_path / "saved.lte", use="RING")
    rin = np.array([1e-3, 1e-4, 1e-3, 1e-4, 1e-3, 0.0])
    assert [e.PassMethod for e in reloaded] == [e.PassMethod for e in loaded]
    np.testing.assert_array_equal(
        reloaded.track(rin.copy())[0], loaded.track(rin.copy())[0]
    )
