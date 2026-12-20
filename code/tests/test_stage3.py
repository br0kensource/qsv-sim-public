"""Tests for Stage 3: entanglement and Bell states.

Every test is derived from a tutorial question (W4 tutorial sheet, Section 8).
Ordering convention throughout: |q1 q0> = |q1> ⊗ |q0>.
"""

import numpy as np
import pytest

from sim.gates import CNOT, SWAP, X, Z, on_qubit
from sim.measure import conditional, frequencies, prob_of, sample
from sim.states import (
    MINUS,
    PHI_MINUS,
    PHI_PLUS,
    PLUS,
    PLUS_I,
    PSI_MINUS,
    PSI_PLUS,
    ZERO,
    bell_state,
    equal_to_glob_phase,
    factorise,
    is_product,
    tensor,
)

PSI_1 = np.array([1, 1, 1, 1]) / 2
PSI_2 = np.array([1, 0, 0, 1]) / np.sqrt(2)
PSI_3 = np.array([1, 1j, -1, -1j]) / 2
PSI_4 = np.array([1, 1, 1, -1]) / 2

SHOTS = 10_000
# Binomial standard error at p = 1/2 is 0.005 for 10k shots; allow ~6 sigma.
SAMPLING_ATOL = 0.03


def check_812(p, atol=1e-10):
    """All four parts of 8.1.2 for a (possibly estimated) probability vector p."""
    # (a) joint distribution
    assert np.allclose(p, [1 / 2, 0, 0, 1 / 2], atol=atol)
    # (b) marginals
    assert np.isclose(prob_of(p, {0: 0}), 1 / 2, atol=atol)
    assert np.isclose(prob_of(p, {1: 0}), 1 / 2, atol=atol)
    # (c) conditionals: perfectly correlated
    assert np.isclose(conditional(p, {0: 0}, given={1: 0}), 1, atol=atol)
    assert np.isclose(conditional(p, {0: 0}, given={1: 1}), 0, atol=atol)
    # (d) joint != product of marginals, so not independent
    joint = prob_of(p, {1: 0, 0: 0})
    product = prob_of(p, {1: 0}) * prob_of(p, {0: 0})
    assert np.isclose(joint, 1 / 2, atol=atol)
    assert np.isclose(product, 1 / 4, atol=atol)


# --- 8.1.1: product or entangled? -------------------------------------------


@pytest.mark.parametrize(
    "state,product",
    [(PSI_1, True), (PSI_2, False), (PSI_3, True), (PSI_4, False)],
    ids=["psi1", "psi2", "psi3", "psi4"],
)
def test_811_classify(state, product):
    assert is_product(state) == product


@pytest.mark.parametrize(
    "state,q1,q0",
    [(PSI_1, PLUS, PLUS), (PSI_3, MINUS, PLUS_I)],
    ids=["psi1=|+>|+>", "psi3=|->|+i>"],
)
def test_811_factorise(state, q1, q0):
    a, b = factorise(state)
    assert np.allclose(tensor(a, b), state)
    assert equal_to_glob_phase(a, q1)
    assert equal_to_glob_phase(b, q0)


@pytest.mark.parametrize("state", [PSI_2, PSI_4], ids=["psi2", "psi4"])
def test_811_entangled_states_do_not_factorise(state):
    with pytest.raises(ValueError):
        factorise(state)


# --- 8.1.2: marginal and conditional probabilities --------------------------


def test_812_exact():
    check_812(np.abs(PHI_PLUS) ** 2)


def test_812_sampled():
    samples = sample(PHI_PLUS, SHOTS, np.random.default_rng(812))
    check_812(frequencies(samples, 2), atol=SAMPLING_ATOL)


# --- 8.2.1(a): H then CNOT makes |Φ+> ---------------------------------------


def test_821a():
    assert np.allclose(bell_state(), PHI_PLUS)


# --- 8.2.1(b): Paulis on q0 give the other Bell states ----------------------


@pytest.mark.parametrize(
    "op,target",
    [
        (on_qubit(Z, 0, 2), PHI_MINUS),  # (I ⊗ Z)
        (on_qubit(X, 0, 2), PSI_PLUS),  # (I ⊗ X)
        (on_qubit(X @ Z, 0, 2), PSI_MINUS),  # (I ⊗ XZ): Z first, then X
    ],
    ids=["Phi-", "Psi+", "Psi-"],
)
def test_821b(op, target):
    assert equal_to_glob_phase(op @ PHI_PLUS, target)


# --- 8.2.1(c): CNOT is entangling -------------------------------------------


def test_821c():
    product_input = tensor(PLUS, ZERO)  # (H ⊗ I)|00>, the input in 8.2.1(a)
    assert is_product(product_input)
    assert not is_product(CNOT(1, 0) @ product_input)


# --- 8.2.1(d): SWAP is not entangling: SWAP(|a>|b>) = |b>|a> ----------------


@pytest.mark.parametrize(
    "a,b",
    [(PLUS, ZERO), (PLUS, PLUS), (MINUS, PLUS_I)],
    ids=["|+>|0>", "psi1", "psi3"],
)
def test_821d(a, b):
    out = SWAP @ tensor(a, b)
    assert is_product(out)
    assert np.allclose(out, tensor(b, a))
