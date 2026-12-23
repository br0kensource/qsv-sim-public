[IBM Page](https://quantum.cloud.ibm.com/learning/en/courses/basics-of-quantum-information/quantum-circuits/circuits)
# Quantum Circuits
- Wires = qubits, gates = operations on qubits.
- Gates on the circuit appear reversed to how they are notated. E.g: a gate implementing $H$, then $S$, then $T$ would be applied as an operation $TSH$.
- Running a circuit $U$ composed of a Hadamard followed by a CNOT (where the top qubit is the control and bottom the target) produces the (maximally entangled) bell states.
- In a quantum circuit, wires for _classical bits_ are represented by double lines, for example to write measurement outcomes onto classical bits.