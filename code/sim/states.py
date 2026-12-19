"""Kets, normalisation, tensor products."""

from functools import reduce
import numpy as np

ATOL = 1e-10


def ket(bits: str) -> np.ndarray:
    if not bits or any(b not in "01" for b in bits):
        raise ValueError(f"Needs a non-empty string of 0s and 1s only, for {bits!r}")
    state = np.zeros(2 ** len(bits), dtype=complex)
    state[int(bits, 2)] = 1
    return state


def normalise(state) -> np.ndarray:
    state = np.asarray(state, dtype=complex)
    norm = np.linalg.norm(state)
    if norm < ATOL:
        raise ValueError("Can't normalise zero vector")
    return state / norm


def equal_to_glob_phase(a, b) -> bool:
    a = np.asarray(a, dtype=complex)
    b = np.asarray(b, dtype=complex)
    if a.shape != b.shape:
        return False
    return bool(np.isclose(abs(np.vdot(a, b)), 1.0, atol=ATOL))


def tensor(*states) -> np.ndarray:
    """
    Get Kronecker product of some states where highest-numbered qubit is the leftmost argument.
    """
    if not states:
        raise ValueError("Tensor needs at least one state")
    return reduce(np.kron, (np.asarray(state, dtype=complex) for state in states))


ZERO = ket("0")
ONE = ket("1")
PLUS = normalise(ZERO + ONE)
MINUS = normalise(ZERO - ONE)
PLUS_I = normalise(ZERO + 1j * ONE)
MINUS_I = normalise(ZERO - 1j * ONE)
