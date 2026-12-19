"""Tests for Stage 2: two qubits and ordering.

Every test is derived from a tutorial question (W4 tutorial sheet, Section 7).
Ordering convention throughout: |q1 q0> = |q1> ⊗ |q0>.
"""

import numpy as np
import pytest

from sim.gates import CNOT, SWAP, I, X, Z, on_qubit
from sim.states import ket, tensor

PSI_712 = np.array([1, 2, -1j, 0]) / np.sqrt(6)
# Solution 7.1.2: psi' = (I⊗X)psi, psi'' = (Z⊗I)psi'.
PSI_712_PRIME = np.array([2, 1, 0, -1j]) / np.sqrt(6)
PSI_712_DOUBLE_PRIME = np.array([2, 1, 0, 1j]) / np.sqrt(6)
# Z ⊗ X = [[X, 0], [0, -X]] (block form from solution 7.1.2(d)).
# NB the official solution's final 4x4 matrix drops the minus signs, and its
# (Z⊗X)|psi> = (2, 1, 0, -1)/sqrt6 is wrong; the correct product is psi''.
Z_TENSOR_X = np.array(
    [
        [0, 1, 0, 0],
        [1, 0, 0, 0],
        [0, 0, 0, -1],
        [0, 0, -1, 0],
    ]
)
# Solution 7.2.1(a).
CNOT_10 = np.array(
    [
        [1, 0, 0, 0],
        [0, 1, 0, 0],
        [0, 0, 0, 1],
        [0, 0, 1, 0],
    ]
)

BITS = [(a, b) for a in (0, 1) for b in (0, 1)]


def basis(a, b):
    return ket(f"{a}{b}")


# --- 7.1.1: constructing a two-qubit product state --------------------------


def test_711():
    a = np.array([np.sqrt(3), 1]) / 2  # q1
    b = np.array([1, -1j]) / np.sqrt(2)  # q0
    ab = tensor(a, b)
    assert np.allclose(
        ab, np.array([np.sqrt(3), -1j * np.sqrt(3), 1, -1j]) / (2 * np.sqrt(2))
    )
    assert np.allclose(np.abs(ab) ** 2, [3 / 8, 3 / 8, 1 / 8, 1 / 8])


# --- 7.1.2: which Kronecker factor acts on which qubit ----------------------


def test_712a():
    assert np.allclose(on_qubit(X, 0, 2), tensor(I, X))
    assert np.allclose(on_qubit(X, 0, 2) @ PSI_712, PSI_712_PRIME)


def test_712b():
    assert np.allclose(on_qubit(Z, 1, 2), tensor(Z, I))
    assert np.allclose(on_qubit(Z, 1, 2) @ PSI_712_PRIME, PSI_712_DOUBLE_PRIME)


def test_712cd():
    ZX = tensor(Z, X)
    assert np.allclose(ZX, Z_TENSOR_X)
    # (c)/(d): local operations on different qubits can be applied separately,
    # in either order, or together as one Kronecker product.
    assert np.allclose(ZX @ PSI_712, PSI_712_DOUBLE_PRIME)
    assert np.allclose(on_qubit(Z, 1, 2) @ on_qubit(X, 0, 2), ZX)
    assert np.allclose(on_qubit(X, 0, 2) @ on_qubit(Z, 1, 2), ZX)


# --- 7.2.1(a): the CNOT 1->0 matrix -----------------------------------------


def test_721a():
    assert np.allclose(CNOT(1, 0), CNOT_10)


# --- 7.2.2: three CNOTs make a SWAP -----------------------------------------


@pytest.mark.parametrize("a,b", BITS)
def test_722a_trace(a, b):
    """|ab> -> |a, a⊕b> -> |b, a⊕b> -> |ba>, step by step."""
    s1 = CNOT(1, 0) @ basis(a, b)
    assert np.allclose(s1, basis(a, a ^ b))
    s2 = CNOT(0, 1) @ s1
    assert np.allclose(s2, basis(b, a ^ b))
    s3 = CNOT(1, 0) @ s2
    assert np.allclose(s3, basis(b, a))


def test_722b_matrix_equals_swap():
    """(b): agreement on all basis states means the matrices are equal."""
    assert np.allclose(CNOT(1, 0) @ CNOT(0, 1) @ CNOT(1, 0), SWAP)
