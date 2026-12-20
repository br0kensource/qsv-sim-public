"""Tests for Stage 4: no-cloning.

Every test is derived from tutorial question 8.2.2 (W4 tutorial sheet).
Ordering convention: |q1 q0> = |b a>, with Alice's qubit a on q0 and Eve's
blank b on q1. The copier is U = CNOT_{0->1} with |b> = |0> (solution 8.2.2(d)).
"""

import numpy as np
import pytest

from sim.algorithms import copy_attempt
from sim.gates import CNOT, X, on_qubit
from sim.states import (
    MINUS,
    ONE,
    PHI_MINUS,
    PHI_PLUS,
    PLUS,
    ZERO,
    is_product,
    overlap,
    tensor,
)

# --- 8.2.2(b), (d): the CNOT copier copies Z-basis states --------------------


@pytest.mark.parametrize("a", [ZERO, ONE], ids=["|0>", "|1>"])
def test_822bd_copies_z_basis(a):
    """U|b0> = |00>, U|b1> = |11>."""
    out = copy_attempt(a)
    assert np.allclose(out, tensor(a, a))
    assert np.isclose(overlap(tensor(a, a), out), 1)
    assert is_product(out)


# --- 8.2.2(c), (e): it fails for X-basis states, giving Bell states ----------


@pytest.mark.parametrize(
    "a,bell,expected_overlap",
    [(PLUS, PHI_PLUS, 1 / 2), (MINUS, PHI_MINUS, 0)],
    ids=["|+>", "|->"],
)
def test_822ce_fails_on_x_basis(a, bell, expected_overlap):
    """U|0+> = (|00> + |11>)/√2 and U|0-> = (|00> - |11>)/√2: entangled, not |aa>."""
    out = copy_attempt(a)
    assert np.allclose(out, bell)
    assert not is_product(out)
    assert not np.allclose(out, tensor(a, a))
    # |<aa|out>|^2 from the states written out in solution (e):
    # <++|Φ+> = (1/2)(1 + 1)/√2, <--|Φ-> = (1/2)(1 - 1)/√2.
    assert np.isclose(overlap(tensor(a, a), out), expected_overlap)


# --- 8.2.2(f): the output has no |01>, |10> components, but |aa> does ---------


@pytest.mark.parametrize("a", [PLUS, MINUS], ids=["|+>", "|->"])
def test_822f_missing_cross_terms(a):
    out = copy_attempt(a)
    target = tensor(a, a)
    # Basis order 00, 01, 10, 11: indices 1 and 2 are |01> and |10>.
    assert np.allclose(out[[1, 2]], 0)
    assert np.allclose(np.abs(target[[1, 2]]), 1 / 2)


# --- 8.2.2(g): a different blank |b> does not help ---------------------------


def test_822g_other_blank():
    """With |b> = |1>, U = CNOT_{0->1}(X on q1) still satisfies part (b)
    but gives the same Bell states for the X-basis inputs."""
    U = CNOT(0, 1) @ on_qubit(X, 1, 2)
    for a in (ZERO, ONE):
        assert np.allclose(copy_attempt(a, blank=ONE, U=U), tensor(a, a))
    for a, bell in ((PLUS, PHI_PLUS), (MINUS, PHI_MINUS)):
        out = copy_attempt(a, blank=ONE, U=U)
        assert np.allclose(out, bell)
        assert not np.allclose(out, tensor(a, a))


# --- 8.2.2(a), (g): unitaries preserve inner products ------------------------


def test_822ag_inner_products():
    """<0|+> = 1/√2 is preserved by U, but perfect copies would need
    <00|++> = <0|+>^2 = 1/2, so no unitary can copy both |0> and |+>."""
    assert np.isclose(np.vdot(ZERO, PLUS), 1 / np.sqrt(2))
    assert np.isclose(np.vdot(copy_attempt(ZERO), copy_attempt(PLUS)), 1 / np.sqrt(2))
    assert np.isclose(np.vdot(tensor(ZERO, ZERO), tensor(PLUS, PLUS)), 1 / 2)
