"""Circuits built from the gates: the CNOT copier (no-cloning), oracles, Deutsch."""

import numpy as np

from .measure import qubit_probs
from .gates import CNOT, H, X, I, on_qubit
from .states import ZERO, ket, tensor

COPIER = CNOT(0, 1)


def copy_attempt(a, blank=ZERO, U=COPIER) -> np.ndarray:
    return np.asarray(U, dtype=complex) @ tensor(blank, a)


# The four one-bit functions (L5 slide 9.2)
FUNCTIONS = {
    "0": lambda x: 0,
    "x": lambda x: x,
    "1-x": lambda x: 1 - x,
    "1": lambda x: 1,
}
CONSTANT = ("0", "1")
BALANCED = ("x", "1-x")


def oracle(f) -> np.ndarray:
    """
    U_f |x, y> = |x, y XOR f(x)> (L5 slide 9.4).

    2*x+y orders input basis state where x is high bit and y is low bit: |00⟩=0, |01⟩=1, |10⟩=2, |11⟩=3.
    """
    U = np.zeros((4, 4), dtype=complex)
    for x in (0, 1):
        for y in (0, 1):
            U[2 * x + (y ^ f(x)), 2 * x + y] = 1
    return U


# The same four oracles built from gates (L5 slide 9.5)
ORACLE_GATES = {
    "0": np.kron(I, I),
    "1": on_qubit(X, 0, 2),
    "x": CNOT(1, 0),
    "1-x": on_qubit(X, 0, 2) @ CNOT(1, 0),
}


def deutsch_state(f) -> np.ndarray:
    """
    L5 slide 9.6 gives: (H OTIMES I) U_f (H OTIMES H) |01> as state at end of Deutsch circuit.
    """
    HH = np.kron(H, H)
    return on_qubit(H, 1, 2) @ oracle(f) @ HH @ ket("01")


def deutsch(f) -> np.ndarray:
    """
    Probabilities (P(x=0), P(x=1)) at end of Deutsch circuit.
    """
    return qubit_probs(deutsch_state(f), qubit=1)
