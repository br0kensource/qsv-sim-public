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


def is_product(state) -> bool:
    c = np.asarray(state, dtype=complex)
    if c.shape != (4,):
        raise ValueError("Function needs two-qubit states")
    return bool(abs(c[0] * c[3] - c[1] * c[2]) < ATOL)


def factorise(state):
    """
    Split two-qubit product state into (q1 factor, q0 factor)
    """
    if not is_product(state):
        raise ValueError("Can't factorise entangled state")
    M = np.asarray(state, dtype=complex).reshape(2, 2)
    i, j = np.unravel_index(np.argmax(np.abs(M)), M.shape)
    a = M[:, j]
    b = M[i, :] / M[i, j]
    return a / np.linalg.norm(a), b / np.linalg.norm(b)


def bell_state() -> np.ndarray:
    from .gates import CNOT, H, on_qubit  # imported here to avoid a circular import

    return CNOT(1, 0) @ on_qubit(H, 1, 2) @ ket("00")


# The Bell states from L4
PHI_PLUS = normalise(ket("00") + ket("11"))
PHI_MINUS = normalise(ket("00") - ket("11"))
PSI_PLUS = normalise(ket("01") + ket("10"))
PSI_MINUS = normalise(ket("01") - ket("10"))


def overlap(a, b) -> float:
    """
    Does |<a|b>|^2. Will be 1 if a and b are same state, 0 if orthogonal.
    """
    return float(
        abs(np.vdot(np.asarray(a, dtype=complex), np.asarray(b, dtype=complex))) ** 2
    )
