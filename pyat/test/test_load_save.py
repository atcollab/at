"""pyat test."""

from __future__ import annotations

import os
from importlib.resources import files
from pathlib import Path
from tempfile import mkstemp
from typing import Any

import at
import machine_data
import numpy as np
import pytest
from at.lattice import Lattice
from at.lattice import elements as elt
from at.lattice.elements.idtable_element import InsertionDeviceKickMap
from at.lattice.elements.variable_elements import VariableThinMultipole
from at.load import load_xsuite, save_xsuite
from at.load.safe_repr import from_repr
from numpy.testing import assert_allclose, assert_equal


@pytest.fixture()
def simple_hmba(hmba_lattice: Lattice) -> Lattice:
    """Modify hmba_lattice to make it compatible with MAD-X and Elegant.

    Arguments:
        hmba_lattice: AT Lattice.

    Returns:
        Lattice: AT lattice
    """
    ring = hmba_lattice.deepcopy()
    # Set NumIntSteps to default, remove FringeQuadEntrance and FringeQuadExit
    for mult in ring.select(elt.Multipole):
        mult.NumIntSteps = 10
        if isinstance(mult, (elt.Dipole, elt.Quadrupole)):
            del mult.FringeQuadEntrance
            del mult.FringeQuadExit
    # Replace Multipoles by Octupoles
    for idx in ring.get_uint32_index("OF*"):
        _q = ring[idx]
        ring[idx] = elt.Octupole(_q.FamName, _q.Length, _q.PolynomA, _q.PolynomB)
    # Disable useless elements
    for idx in ring.get_uint32_index("SH*"):
        _q = ring[idx]
        ring[idx] = elt.Drift(_q.FamName, _q.Length)
    return ring


@pytest.mark.parametrize("lattice", ["dba_lattice", "simple_hmba"])
@pytest.mark.parametrize(
    ("suffix", "options"),
    [
        (".m", {}),
        (".repr", {}),
        (".mat", {"use": "abcd"}),
        (".mat", {"mat_key": "efgh"}),
        (".json", {}),
        (".pkl", {}),
        (".seq", {"use": "ring", "particle": "relativistic"}),
        (".lte", {"use": "ring"}),
    ],
)
def test_m(request, lattice: str, suffix: str, options: dict[str, Any]) -> None:
    """Test m.

    Arguments:
        request: request from fixture
        lattice: AT lattice
        suffix: output filename extension
        options: options
    """
    ring0 = request.getfixturevalue(lattice)
    fhandle, fname = mkstemp(suffix=suffix)
    os.close(fhandle)

    # Create a new file
    ring0.save(fname, **options)

    # load the new file
    ring1 = Lattice.load(fname, **options)

    # Check that we get back the original lattice
    _, rg1, _ = ring0.linopt6()
    _, rg2, _ = ring1.linopt6()

    assert_allclose(rg1.tune, rg2.tune, atol=1.0e-12)  # act

    assert_allclose(rg1.chromaticity, rg2.chromaticity, atol=1.0e-12)

    # delete temporary file
    temp_file = Path(fname)
    temp_file.unlink()


def test_long_arrays_in_m_file() -> None:
    """Test long array saving in .m files."""
    # create an element with long arrays
    thepath = files(machine_data).as_posix()
    theidfname = "/kickmap_w150_20mm.txt"
    elem = InsertionDeviceKickMap("idmap", 10, thepath + theidfname, 6.04)

    # check the block first value
    assert_equal(elem.xkick[0, 0], 6.67990811546754e-06)
    assert_equal(elem.ykick[0, 0], -1.278532829646418e-07)

    # save a ring with one element into a temporary file
    ring0 = Lattice([elem], energy=6.04e9)
    fhandle, fname = mkstemp(suffix=".m")
    os.close(fhandle)
    ring0.save(fname)

    # retrieve the ring
    ring1 = Lattice.load(fname)

    assert_equal(ring1[0].xkick.shape, ring0[0].xkick.shape)  # act

    # delete temporary file
    temp_file = Path(fname)
    temp_file.unlink()


def test_save_variable_element() -> None:
    elem = VariableThinMultipole(
        "v",
        at.ACMode.SINE,
        AmplitudeA=1e-3,
        AmplitudeB=2e-3,
        FrequencyA=10,
        FrequencyB=100,
        PhaseA=0,
        PhaseB=1.5707963267948966,
    )

    # save a ring with one element into a temporary file
    ring0 = Lattice([elem], energy=6.04e9)
    fhandle, fname = mkstemp(suffix=".m")
    os.close(fhandle)
    ring0.save(fname)

    # retrieve the ring
    ring1 = Lattice.load(fname)

    assert_equal(ring1[0].Mode, ring0[0].Mode)  # act

    # delete temporary file
    temp_file = Path(fname)
    temp_file.unlink()


@pytest.mark.parametrize("lattice", ["dba_lattice", "simple_hmba"])
def test_xsuite_json(request, lattice: str) -> None:
    """Test xsuite JSON saving.

    This checks that the Xsuite json output can be written and read without loosing
    information, but does not check that Xsuite can interpret it.
    """
    ring0 = request.getfixturevalue(lattice)
    fhandle, fname = mkstemp(suffix=".json")
    os.close(fhandle)

    # Create a new file
    save_xsuite(ring0, fname)

    # load the new file
    ring1 = load_xsuite(fname, particle="relativistic")

    # Check that we get back the original lattice
    _, rg1, _ = ring0.linopt6()
    _, rg2, _ = ring1.linopt6()

    assert_allclose(rg1.tune, rg2.tune, atol=1.0e-12)  # act

    assert_allclose(rg1.chromaticity, rg2.chromaticity, atol=1.0e-12)

    # delete temporary file
    temp_file = Path(fname)
    temp_file.unlink()


@pytest.mark.parametrize(
    "expr",
    [
        "__import__('os').getcwd()",
        "print('run')",
        "().__class__",
        "np.loadtxt('file')",
        "[print(i) for i in (1,)]",
        "Drift(*print('run'))",
        "Drift(**{'FamName': print('run')})",
        "{'name': print('run')}",
        "[1] * 1000",
        "2**10",
    ],
)
def test_from_repr_refuses_code(expr: str, capsys) -> None:
    """Test that only literals and AT objects are accepted."""
    with pytest.raises(ValueError, match="Not a"):
        from_repr(expr)
    assert not capsys.readouterr().out


def test_from_repr_elements() -> None:
    """Test the representation of elements with various attributes."""
    elem = elt.Quadrupole(
        "Q'1\"",
        0.5,
        -1.2,
        T1=np.arange(6.0) * 1.0e-5,
        R1=np.identity(6),
        Limits=[-np.inf, np.nan],
        Flags=(True, None, np.True_, np.int64(3), np.float32(1.5)),
        Options={"a": 1 - 2j, "b": np.array([], dtype=np.uint8)},
    )
    with np.printoptions(formatter={"float_kind": repr}, linewidth=1000):
        result = from_repr(repr(elem))
    assert type(result) is elt.Quadrupole
    assert_equal(vars(result), vars(elem))

    for particle in (
        at.Particle("electron"),
        at.Particle("muon", rest_energy=1.05e8, charge=1.0),
    ):
        assert from_repr(repr(particle)).to_dict() == particle.to_dict()


@pytest.mark.parametrize("line", [0, 1])
def test_load_repr_does_not_run_code(line: int, tmp_path: Path, capsys) -> None:
    """Test that loading a .repr file does not execute its contents."""
    filename = tmp_path / "ring.repr"
    ring = Lattice([elt.Drift("D1", 1.0), elt.Marker("M1")], name="ring", energy=3.0e9)
    ring.save(filename)
    lines = filename.read_text().splitlines()
    lines[line] = f"print('run') or {lines[line]}"
    filename.write_text("\n".join(lines))

    with pytest.raises(ValueError, match="Not allowed in a lattice file"):
        Lattice.load(filename)
    assert not capsys.readouterr().out


def test_load_m_does_not_run_code(tmp_path: Path, capsys) -> None:
    """Test that loading a .m file does not execute its contents."""
    filename = tmp_path / "ring.m"
    ring = Lattice(
        [elt.Drift("D1", 1.0, Tag=1234), elt.Marker("M1")], name="ring", energy=3.0e9
    )
    ring.save(filename)
    text = filename.read_text()
    assert "1234" in text
    filename.write_text(text.replace("1234", "print('run')"))

    with pytest.warns(at.AtWarning, match="replacing by None"):
        loaded = Lattice.load(filename)
    assert loaded[0].Tag is None
    assert not capsys.readouterr().out
