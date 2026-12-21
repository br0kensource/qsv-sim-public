"""Probabilities, sampling, and basis changes."""

import numpy as np

from .gates import H, S, dagger
from .states import MINUS, MINUS_I, ONE, PLUS, PLUS_I, ZERO

BASES = {
    "Z": (ZERO, ONE),
    "X": (PLUS, MINUS),
    "Y": (PLUS_I, MINUS_I),
}

TO_Z = {
    "Z": np.eye(2, dtype=complex),
    "X": H,
    "Y": H @ dagger(S),
}


def probs(state, basis: str = "Z") -> np.ndarray:
    state = np.asarray(state, dtype=complex)
    basis = basis.upper()
    if basis not in BASES:
        raise ValueError(f"Basis should be one of {list(BASES)}, but got {basis!r}")
    return np.array([abs(np.vdot(b, state)) ** 2 for b in BASES[basis]])


def bloch_vector(state) -> np.ndarray:
    """
    (x,y,z) coords of a normalised state on the Bloch sphere.

    x = 2Re(a*b), y = 2Im(a*b), z = |a|^2 - |b|^2
    """
    a, b = np.asarray(state, dtype=complex)
    ab = np.conj(a) * b
    return np.array([2 * ab.real, 2 * ab.imag, abs(a) ** 2 - abs(b) ** 2])


def sample(state, shots: int, rng=None) -> np.ndarray:
    """
    Make shots independent measurements, with a random outcome to make it realistic to hardware.
    """
    rng = np.random.default_rng() if rng is None else rng
    p = np.abs(np.asarray(state, dtype=complex)) ** 2
    return rng.choice(len(p), size=shots, p=p / p.sum())


def frequencies(samples, n: int) -> np.ndarray:
    samples = np.asarray(samples)
    return np.bincount(samples, minlength=2**n) / len(samples)


def prob_of(p, event: dict) -> float:
    """P(event), where event = {qubit: bit}, e.g. {1: 0, 0: 0} is P(q1=0, q0=0)."""
    p = np.asarray(p, dtype=float)
    idx = np.arange(len(p))
    mask = np.ones(len(p), dtype=bool)
    for qubit, bit in event.items():
        mask &= ((idx >> qubit) & 1) == bit
    return float(p[mask].sum())


def conditional(p, event: dict, given: dict) -> float:
    """P(event | given) = P(event and given) / P(given)."""
    denom = prob_of(p, given)
    if denom == 0:
        raise ValueError("Can't condition on an event with zero probability")
    return prob_of(p, {**given, **event}) / denom


def qubit_probs(state, qubit: int, basis: str = "Z") -> np.ndarray:
    """
    Outcome Probabilities (P(0), P(1)) for measuring one qubit of n-qubit state.
    """
    from .gates import on_qubit

    state = np.asarray(state, dtype=complex)
    n = int(np.log2(len(state)))
    basis = basis.upper()
    if basis not in TO_Z:
        raise ValueError(f"Basis must be one of {list(TO_Z)}, but got {basis!r}")
    p = np.abs(on_qubit(TO_Z[basis], qubit, n) @ state) ** 2
    return np.array([prob_of(p, {qubit: 0}), prob_of(p, {qubit: 1})])
