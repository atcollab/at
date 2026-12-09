import sys
import numpy as np

if sys.version_info >= (3, 13):
    from types import CapsuleType
else:
    CapsuleType = object

from at.lattice import Element, Particle

_defref = np.array([], dtype=np.uint32)

def store_line(
    line: list[Element],
    energy: float | None = None,
    particle: Particle | None = None,
    bunch_spos=None,
): ...
def line_pass(
    linedata: CapsuleType,
    r_in: np.ndarray,
    nturns: int,
    refpts: np.ndarray = ...,
    energy: float | None = None,
    particle: Particle | None = None,
    bunch_spos: np.ndarray | None = None,
    turn: int = 0,
    keep_counter: bool = False,
    seed: int = 0,
    rank: int = 0,
    omp_num_thread: int = 0,
    losses: bool = False,
    start_elem: int = 0,
    end_elem: int = 0,
): ...
def elem_pass(
    element: Element,
    r_in: np.ndarray,
    energy: float | None = None,
    particle: Particle | None = None,
): ...
def diffusion_matrix(
    element: Element,
    r_in: np.ndarray,
    energy: float | None = None,
    particle: Particle | None = None,
): ...
def get_turn_number(linedata: CapsuleType) -> int: ...
def set_turn_number(linedata: CapsuleType, turn_number: int) -> None: ...
def reset_rng(*, rank: int = 0, seed: int | None = None) -> None: ...
def common_rng() -> float: ...
def thread_rng() -> float: ...
