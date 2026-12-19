"""Gate matrices and building multi-qubit gates."""

import numpy as np

from sim.states import tensor

ATOL = 1e-10

I = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.array([[1, 0], [0, -1]], dtype=complex)
H = np.array([[1, 1], [1, -1]], dtype=complex) / np.sqrt(2)
S = np.array([[1, 0], [0, 1j]], dtype=complex)
T = np.array([[1, 0], [0, np.exp(1j * np.pi / 4)]], dtype=complex)


def dagger(U) -> np.ndarray:
    return np.asarray(U).conj().T


def is_unitary(U) -> bool:
    """
    Matrix is unitary if its inverse is the same as its conjugate transpose.
    """
    U = np.asarray(U, dtype=complex)
    if U.ndim != 2 or U.shape[0] != U.shape[1]:
        return False
    return bool(np.allclose(dagger(U) @ U, np.eye(U.shape[0]), atol=ATOL))


P0 = np.array([[1, 0], [0, 0]], dtype=complex)
P1 = np.array([[0, 0], [0, 1]], dtype=complex)


def on_qubit(U, target: int, n: int) -> np.ndarray:
    """
    Turns single-qubit gate U (2x2 matrix) into a 2^nx2^n matrix that applies U to one qubit of an n-qubit register, and leaves all the other qubits alone.
    """
    if not 0 <= target < n:
        raise ValueError(f"Target must be in 0..{n-1}, got {target}")
    ops = [I] * n  # Repeat identity n times for qubits we don't want to touch
    ops[n - 1 - target] = np.asarray(U, dtype=complex)
    return tensor(*ops)


def CNOT(control: int, target: int, n: int = 2) -> np.ndarray:
    if control == target:
        raise ValueError("CNOT control and target should be different qubits")
    return on_qubit(P0, control, n) + on_qubit(P1, control, n) @ on_qubit(X, target, n)


# SWAP can be built from truth table or CNOTs
# def SWAP() -> np.ndarray:
#    return CNOT(1, 0) @ CNOT(0, 1) @ CNOT(1, 0)


SWAP = np.array(
    [
        [1, 0, 0, 0],
        [0, 0, 1, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
    ],
    dtype=complex,
)
