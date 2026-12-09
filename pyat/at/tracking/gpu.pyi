import numpy as np

from collections.abc import Sequence
from at.lattice import Element, Particle

def gpuinfo(): ...
def gpupass(
    line: Sequence[Element],
    r_in: np.ndarray,
    nturns: int,
    refpts: np.ndarray = ...,
    turn: int = 0,
    energy: float | None = None,
    particle: Particle | None = None,
    keep_counter: bool = False,
    reuse: bool = False,
    losses: bool = False,
    bunch_spos=None,
    bunch_current=None,
    gpu_pool: list[int] | None = None,
    integrator=4,
    verbose: bool = False,
    start_elem: int | None = None,
    end_elem: int | None = None,
): ...
