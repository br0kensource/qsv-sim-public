"""Circuits built from the gates: the CNOT copier (no-cloning), oracles, Deutsch."""

import numpy as np
from .gates import CNOT
from .states import ZERO, tensor

COPIER = CNOT(0, 1)


def copy_attempt(a, blank=ZERO, U=COPIER) -> np.ndarray:
    return np.asarray(U, dtype=complex) @ tensor(blank, a)
