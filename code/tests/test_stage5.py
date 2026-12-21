"""Tests for Stage 5: oracles, phase kickback, and Deutsch.

Derived from W5 tutorial questions 9.1.1 and 9.1.2, and from the Deutsch
circuit checkpoint (L5 slides 9.4, 9.5, 9.6, 9.8, 9.9).
Ordering: |q1 q0> = |x, y>, with x = q1 the input and y = q0 the target.
"""

import numpy as np
import pytest

from sim.algorithms import (
    CONSTANT,
    FUNCTIONS,
    ORACLE_GATES,
    deutsch,
    deutsch_state,
    oracle,
)
from sim.gates import is_unitary
from sim.measure import qubit_probs
from sim.states import MINUS, ONE, PLUS, ZERO, equal_to_glob_phase, ket, tensor

NAMES = list(FUNCTIONS)

# --- 9.1.1: the complemented oracle, f(x) = 1 - x ----------------------------

U_NOT = oracle(FUNCTIONS["1-x"])


def test_911a_truth_table():
    """(x, y) -> (x, y'): 00 -> 01, 01 -> 00, 10 -> 10, 11 -> 11, all distinct."""
    table = {"00": "01", "01": "00", "10": "10", "11": "11"}
    for inp, out in table.items():
        assert np.allclose(U_NOT @ ket(inp), ket(out))
    assert is_unitary(U_NOT)


def test_911b_self_inverse():
    """y XOR f(x) XOR f(x) = y, so U_f^2 = I and U_f^-1 = U_f."""
    assert np.allclose(U_NOT @ U_NOT, np.eye(4))


def test_911c_circuit():
    """U_f = [I ⊗ X] CNOT_{1->0}, with q1 as control."""
    assert np.allclose(ORACLE_GATES["1-x"], U_NOT)


def test_911d_matrix():
    expected = np.array(
        [
            [0, 1, 0, 0],
            [1, 0, 0, 0],
            [0, 0, 1, 0],
            [0, 0, 0, 1],
        ]
    )
    assert np.allclose(U_NOT, expected)


def test_911e_plus_minus():
    """U_f |+-> = -|->_x ⊗ |->_y (the minus sign is exact, not just up to phase)."""
    assert np.allclose(U_NOT @ tensor(PLUS, MINUS), -tensor(MINUS, MINUS))


# --- 9.1.2: f(x) = x, U_f = CNOT_{x->y}: can we discard the phase? -----------

U_X = oracle(FUNCTIONS["x"])


def test_912a_global_phase_on_basis_inputs():
    """U_f|0-> = |0->, U_f|1-> = -|1->: each is only a global phase."""
    for x, sign in ((ZERO, 1), (ONE, -1)):
        inp = tensor(x, MINUS)
        out = U_X @ inp
        assert np.allclose(out, sign * inp)
        assert equal_to_glob_phase(out, inp)


def test_912b_superposition_input():
    """U_f|+-> = |->_x ⊗ |->_y, which is NOT |+-> up to a global phase."""
    inp = tensor(PLUS, MINUS)
    out = U_X @ inp
    assert np.allclose(out, tensor(MINUS, MINUS))
    assert not equal_to_glob_phase(out, inp)


def test_912c_z_basis_cannot_detect():
    """P(x=0) = P(x=1) = 1/2 both before and after the oracle."""
    inp = tensor(PLUS, MINUS)
    assert np.allclose(qubit_probs(inp, 1, "Z"), [1 / 2, 1 / 2])
    assert np.allclose(qubit_probs(U_X @ inp, 1, "Z"), [1 / 2, 1 / 2])


def test_912d_x_basis_detects():
    """X basis: + with certainty before, - with certainty after.
    H then a Z measurement implements it (outcome 0 = +, 1 = -)."""
    inp = tensor(PLUS, MINUS)
    assert np.allclose(qubit_probs(inp, 1, "X"), [1, 0])
    assert np.allclose(qubit_probs(U_X @ inp, 1, "X"), [0, 1])


# --- L5 slides 9.4-9.5: the four oracles --------------------------------------


@pytest.mark.parametrize("name", NAMES)
def test_slide94_95_oracles(name):
    """Truth-table oracle is unitary, self-inverse (as 9.1.1(b)) and matches the
    gate circuit from slide 9.5."""
    U = oracle(FUNCTIONS[name])
    assert is_unitary(U)
    assert np.allclose(U @ U, np.eye(4))
    assert np.allclose(ORACLE_GATES[name], U)


# --- L5 slide 9.8: phase kickback, U_f|x>|-> = (-1)^f(x) |x>|-> ----------------


@pytest.mark.parametrize("name", NAMES)
@pytest.mark.parametrize("x", [0, 1])
def test_slide98_kickback(name, x):
    f = FUNCTIONS[name]
    inp = tensor(ket(str(x)), MINUS)
    assert np.allclose(oracle(f) @ inp, (-1) ** f(x) * inp)


# --- L5 slide 9.9: the comparison of f(0), f(1) lands in x's relative phase ---


@pytest.mark.parametrize("name", NAMES)
def test_slide99_state_after_oracle(name):
    """U_f|+>|-> = (-1)^f(0) |+>|-> if constant, (-1)^f(0) |->|-> if balanced."""
    f = FUNCTIONS[name]
    x_out = PLUS if name in CONSTANT else MINUS
    expected = (-1) ** f(0) * tensor(x_out, MINUS)
    assert np.allclose(oracle(f) @ tensor(PLUS, MINUS), expected)


# --- L5 slide 9.6: the full Deutsch circuit -----------------------------------


@pytest.mark.parametrize("name", NAMES)
def test_slide96_deutsch(name):
    """Measuring x gives 0 with certainty if f is constant, 1 if balanced."""
    expected = [1, 0] if name in CONSTANT else [0, 1]
    assert np.allclose(deutsch(FUNCTIONS[name]), expected)
    # Output state is |0>|-> or |1>|-> up to the (-1)^f(0) global phase.
    x_out = ZERO if name in CONSTANT else ONE
    assert equal_to_glob_phase(deutsch_state(FUNCTIONS[name]), tensor(x_out, MINUS))
