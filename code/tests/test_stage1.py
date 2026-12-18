"""Tests for Stage 1: single qubit.

Every test is derived from a tutorial question (W2/W3 tutorial sheets).
"""

import numpy as np
import pytest

from sim.gates import H, S, Z, is_unitary
from sim.measure import bloch_vector, probs
from sim.states import ZERO, equal_to_glob_phase, normalise

PSI_421 = normalise([1 + 1j, 2j])


# --- 4.2.1: relative phase becomes observable in another basis --------------


def test_421():
    # (a) normalise
    assert np.allclose(PSI_421, np.array([1 + 1j, 2j]) / np.sqrt(6))
    # (b) Z-basis probabilities
    assert np.allclose(probs(PSI_421, "Z"), [1 / 3, 2 / 3])
    # (c) X-basis probabilities
    assert np.allclose(probs(PSI_421, "X"), [5 / 6, 1 / 6])


def test_421e():
    # (1+i)|0> - 2i|1> is Z applied to the 4.2.1 state.
    psi_prime = normalise([1 + 1j, -2j])
    assert np.allclose(Z @ PSI_421, psi_prime)
    assert np.allclose(probs(psi_prime, "Z"), probs(PSI_421, "Z"))
    assert np.allclose(probs(psi_prime, "X"), probs(PSI_421, "X")[::-1])


# --- 5.1.2: reconstructing a state from measurement data --------------------


def test_512():
    """x-z plane, P0 = 3/4, P+ > P-  =>  (sqrt3|0> + |1>)/2."""
    psi = np.array([np.sqrt(3), 1]) / 2
    assert np.isclose(probs(psi, "Z")[0], 3 / 4)
    assert np.allclose(
        bloch_vector(psi), [np.sqrt(3) / 2, 0, 1 / 2]
    )  # theta = pi/3, phi = 0
    assert np.allclose(probs(psi, "X"), [(2 + np.sqrt(3)) / 4, (2 - np.sqrt(3)) / 4])


# --- 6.1.1: recognising a unitary matrix ------------------------------------


@pytest.mark.parametrize("delta", [0.0, 0.4, np.pi / 2, np.pi])
def test_611(delta):
    """A and C are unitary (inverse = dagger), B is not."""
    A = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
    B = np.array([[1, 1], [1, 1j]]) / np.sqrt(2)
    C = np.array([[1, 0], [0, np.exp(1j * delta)]])
    assert is_unitary(A)
    assert not is_unitary(B)
    assert is_unitary(C)
    assert np.allclose(np.linalg.inv(A), np.array([[1, -1j], [-1j, 1]]) / np.sqrt(2))
    assert np.allclose(np.linalg.inv(C), np.diag([1, np.exp(-1j * delta)]))


# --- 6.2.2: gate order and basis change -------------------------------------


def test_622c_outputs_on_zero():
    hs, sh = H @ S @ ZERO, S @ H @ ZERO
    assert np.allclose(hs, np.array([1, 1]) / np.sqrt(2))  # |+>
    assert np.allclose(sh, np.array([1, 1j]) / np.sqrt(2))  # |+i>


def test_622d_distinguishing_measurement():
    hs, sh = H @ S @ ZERO, S @ H @ ZERO
    assert not equal_to_glob_phase(hs, sh)
    # X-basis measurement gives + with probability 1 and 1/2 respectively.
    assert np.isclose(probs(hs, "X")[0], 1)
    assert np.isclose(probs(sh, "X")[0], 1 / 2)


def test_622e_matrices_differ():
    HS = np.array([[1, 1j], [1, -1j]]) / np.sqrt(2)
    SH = np.array([[1, 1], [1j, -1j]]) / np.sqrt(2)
    assert np.allclose(H @ S, HS)
    assert np.allclose(S @ H, SH)
    assert not np.allclose(HS, SH)
