"""Particle-block integrators: block tracking and vectorisation of particle loops."""

import shlex
import shutil
import subprocess
import sys
import sysconfig
from pathlib import Path

import numpy as np
import pytest

from at import Particle, element_track
from at.lattice import elements

integrator_dir = Path(__file__).resolve().parents[2] / "atintegrators"

straight_passes = [
    "StrMPoleSymplectic4Pass",
    "StrMPoleSymplectic4RadPass",
    "StrMPoleSymplectic6Pass",
    "ExactMultipolePass",
]
bend_passes = [
    "BndMPoleSymplectic4Pass",
    "BndMPoleSymplectic4RadPass",
    "ExactSectorBendPass",
    "ExactRectBendPass",
]


def make_magnet(passmethod, max_order):
    """Magnet with random multipoles up to max_order."""
    rng = np.random.default_rng(max_order)
    polynom_a = 0.1 * rng.standard_normal(max_order + 1)
    polynom_b = 0.1 * rng.standard_normal(max_order + 1)
    bend_attributes = (
        {"BendingAngle": 0.05, "EntranceAngle": 0.0, "ExitAngle": 0.0}
        if passmethod in bend_passes
        else {}
    )
    return elements.Multipole(
        "magnet",
        1.0,
        polynom_a,
        polynom_b,
        PassMethod=passmethod,
        NumIntSteps=10,
        **bend_attributes,
    )


@pytest.mark.parametrize("particle, energy", [("electron", 6.0e9), ("proton", 1.0e9)])
@pytest.mark.parametrize("max_order", [0, 1, 2, 5, 11, 13])
@pytest.mark.parametrize("passmethod", straight_passes + bend_passes)
def test_block_equals_single_particle(passmethod, max_order, particle, energy):
    magnet = make_magnet(passmethod, max_order)
    rng = np.random.default_rng(1)
    r_block = 1.0e-3 * rng.standard_normal((6, 150))
    r_block[4] *= 0.1
    r_block[:, 70] = np.nan
    r_single = r_block.copy()
    element_track(
        magnet, r_block, in_place=True, energy=energy, particle=Particle(particle)
    )
    for index in range(r_single.shape[1]):
        r_particle = r_single[:, index : index + 1].copy()
        element_track(
            magnet,
            r_particle,
            in_place=True,
            energy=energy,
            particle=Particle(particle),
        )
        r_single[:, index : index + 1] = r_particle
    np.testing.assert_array_equal(r_block, r_single)


def loop_line(source_lines, signature):
    """Line number of the first loop after the function signature."""
    start = next(i for i, line in enumerate(source_lines) if signature in line)
    return (
        next(
            i
            for i in range(start, len(source_lines))
            if source_lines[i].lstrip().startswith("for (")
        )
        + 1
    )


@pytest.mark.skipif(
    sys.platform.startswith("win"), reason="MSVC reports are not parsed"
)
@pytest.mark.skipif(not integrator_dir.is_dir(), reason="C sources not available")
def test_particle_loops_vectorised(tmp_path):
    compiler = shlex.split(sysconfig.get_config_var("CC") or "")
    if not compiler or shutil.which(compiler[0]) is None:
        pytest.skip("C compiler not available")
    version = subprocess.run(
        [*compiler, "--version"], capture_output=True, text=True, check=False
    ).stdout
    report_flags = (
        ["-Rpass=loop-vectorize"]
        if "clang" in version
        else ["-fopt-info-vec-optimized"]
    )
    python_flags = shlex.split(sysconfig.get_config_var("CFLAGS") or "")
    python_flags = [
        flag
        for i, flag in enumerate(python_flags)
        if flag != "-arch" and (i == 0 or python_flags[i - 1] != "-arch")
    ]
    build_flags = [
        *python_flags,
        "-std=c99",
        "-O3",
        "-fno-math-errno",
        "-DPYAT",
        f"-I{sysconfig.get_paths()['include']}",
        f"-I{np.get_include()}",
        f"-I{integrator_dir}",
    ]
    result = subprocess.run(
        [
            *compiler,
            *build_flags,
            *report_flags,
            "-c",
            str(integrator_dir / "StrMPoleSymplectic4Pass.c"),
            "-o",
            str(tmp_path / "pass.o"),
        ],
        capture_output=True,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stderr
    source_lines = (integrator_dir / "integrators.h").read_text().splitlines()
    reports = [line for line in result.stderr.splitlines() if "vectoriz" in line]

    def vectorised_count(line_number):
        return sum(f"integrators.h:{line_number}:" in report for report in reports)

    drift_loop = loop_line(source_lines, "void drift_block(")
    kick_loop = loop_line(source_lines, "void kick_block(")
    assert (
        vectorised_count(drift_loop) >= 1
    ), f"drift_block loop (line {drift_loop}) not vectorised"
    assert (
        vectorised_count(kick_loop) >= 12
    ), f"kick_block loop (line {kick_loop}) not vectorised for orders 0-11"
