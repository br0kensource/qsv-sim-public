Run the tests from this folder with `python -m pytest`.

# Stage 1: single qubit
**Topics:** measurement, unitaries and gates, global vs. relative phase.
**Questions:** 4.2.1, 5.1.2, 6.1.1, 6.2.2.

- `states.py`: kets, normalisation, equality up to a global phase, the six cardinal states.
- `gates.py`: `I, X, Y, Z, H, S, T`, and the unitarity check.
- `measure.py`: Born-rule probabilities in the Z, X, and Y bases, and Bloch vectors.

# Stage 2: two qubits and ordering
**Topics:** Kronecker products and qubit ordering, two-qubit gates.
**Questions:** 7.1.1, 7.1.2, 7.2.1(a), 7.2.2.

- `states.py`: tensor products of states.
- `gates.py`: placing a gate on one qubit of a register, CNOT in either direction (built from projectors), and SWAP. Includes the check that three CNOTs make a SWAP.

# Stage 3: entanglement and Bell states
**Topics:** product vs. entangled states, Bell states and measurement correlations.
**Questions:** 8.1.1, 8.1.2, 8.2.1.

- `states.py`: the determinant test for product states, factorising product states, and the four Bell states.
- `measure.py`: sampling measurement outcomes, and joint, marginal and conditional probabilities.

# Stage 4: no-cloning
**Topics:** the no-cloning theorem, and distinguishing non-orthogonal states.
**Questions:** 8.2.2.

- `states.py`: overlap |<a|b>|^2.
- `algorithms.py`: a CNOT "copier". It copies |0⟩ and |1⟩, but turns |+⟩ and |−⟩ into entangled Bell states.

# Stage 5: oracles, phase kickback and Deutsch
**Topics:** oracles and phase kickback, the Deutsch algorithm.
**Questions:** 9.1.1, 9.1.2, and the Deutsch circuit (L5 slides 9.4–9.9).

- `measure.py`: measuring one qubit of a two-qubit state in any basis.
- `algorithms.py`: oracles U_f built from truth tables (checked against their gate circuits), phase kickback, and the full Deutsch circuit.
