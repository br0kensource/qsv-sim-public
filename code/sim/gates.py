"""Gate matrices and building multi-qubit gates."""

import numpy as np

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
