"""Probabilities, sampling, and basis changes."""

import numpy as np

from .gates import H, S, dagger
from .states import MINUS, MINUS_I, ONE, PLUS, PLUS_I, ZERO

BASES = {
    "Z": (ZERO, ONE),
    "X": (PLUS, MINUS),
    "Y": (PLUS_I, MINUS_I),
}

TO_Z = {
    "Z": np.eye(2, dtype=complex),
    "X": H,
    "Y": H @ dagger(S),
}


def probs(state, basis: str = "Z") -> np.ndarray:
    state = np.asarray(state, dtype=complex)
    basis = basis.upper()
    if basis not in BASES:
        raise ValueError(f"Basis should be one of {list(BASES)}, but got {basis!r}")
    return np.array([abs(np.vdot(b, state)) ** 2 for b in BASES[basis]])


def bloch_vector(state) -> np.ndarray:
    """
    (x,y,z) coords of a normalised state on the Bloch sphere.

    x = 2Re(a*b), y = 2Im(a*b), z = |a|^2 - |b|^2
    """
    a, b = np.asarray(state, dtype=complex)
    ab = np.conj(a) * b
    return np.array([2 * ab.real, 2 * ab.imag, abs(a) ** 2 - abs(b) ** 2])
