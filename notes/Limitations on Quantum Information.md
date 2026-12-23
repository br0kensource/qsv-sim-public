[IBM Page](https://quantum.cloud.ibm.com/learning/en/courses/basics-of-quantum-information/quantum-circuits/limitations-on-quantum-information)
# Irrelevance of Global Phase
- Let $\ket{\phi}=\alpha\ket{\psi}$ where $\alpha$ is some complex number ($\alpha=e^{i \theta})$. In this case, the two states differ by a _global phase_, $\alpha$.
- Measuring gives identical probabilities regardless of $a$ since it disappears in absolute value: $$|\braket{a|\phi}|^2 = |\alpha|^2\,|\braket{a|\psi}|^2 = |\braket{a|\psi}|^2$$
- Makes no difference how many unitary operations are applied first because $U\ket{\phi} = \alpha U\ket{\psi}$ so the outcomes are the same anyway.
- A standard basis measurement cannot separate $\ket{+}$ and $\ket{-}$ since both gives 50% probabilities, so must apply a Hadamard first to create a visible difference: $H\ket{+}=\ket{0}$ and $H\ket{-}=\ket{1}$.
# No-Cloning
- No single procedure can make a perfect copy of an arbitrary quantum state.
- For classical state sets (with at least two elements) $X$ and $Y$, there is no state $\ket{\phi}$ of $Y$ and unitary $U$ on $(X,Y)$ such that $U(\ket{\psi} \otimes \ket{\phi}) = \ket{\psi} \otimes \ket{\psi}$, for every state $\ket{\psi}$.
- __Proof by contradiction__: let $U$ and $\ket{\phi}$ exist, and $a,b$ are two classical states:
	1. Cloning works on each basis state: $U(\ket{a}\ket{\phi}) = \ket{a}\ket{a} \quad U(\ket{b}\ket{\phi}) = \ket{b}\ket{b}$.
	2. $U$ is linear, so actions on the superposition are already fixed by first step: $U(\frac{1}{\sqrt2}(\ket{a} + \ket{b}) \otimes \ket{\phi}) = \frac{1}{\sqrt2}(\ket{a}\ket{a} + \ket{b}\ket{b})$.
	3. A true clone would give two independent copies: $\frac{1}{\sqrt2}(\ket{a} + \ket{b}) \otimes \frac{1}{\sqrt2}(\ket{a} + \ket{b}) = \frac12(\ket{a}\ket{a} + \ket{a}\ket{b} + \ket{b}\ket{a} + \ket{b}\ket{b})$.
	4. There's a contradiction here because there are terms in 3 that aren't in 2.
- Only _perfect_ copies are impossible, it is possible to make imperfect ones.
- This is also true in non-quantum domains: if a random number generator generates some number, you can copy that number but not produce a second independent sample from the same distribution (say 1 to 10).
# Non-Orthogonal States Can't be Perfectly Discriminated
- Given one of two states (known to be either $\ket{\psi}$ or $\ket{\phi}$), to say which it is with no chance of error, this must be true: $\braket{\psi|\phi}=0$ (orthogonal).
## Perfect Discrimination $\implies$ Orthogonal
- Apply any unitary (or combination of unitaries) $U$ to the states and to the workspace qubits $\ket{0...0}$, then measure one qubit in the standard basis. Outcome 0 means $\ket{\psi}$ and outcome 1 means $\ket{\phi}$.
1. Split output by value of measured qubit: $U(\ket{0\cdots0}\ket{\psi}) = \ket{\gamma_0}\ket{0} + \ket{\gamma_1}\ket{1}$.
2. Outcome 1 has probability $\| \ket{\gamma_1}\| ^2$. For $\ket{\psi}$ it must not happen, so $\ket{\gamma_1}=0$, and same for the other one, leaving: $$U(\ket{0...0}\ket{\psi}) = \ket{\gamma_0}\ket{0} \quad\quad U(\ket{0...0}\ket{\phi}) = \ket{\delta_1}\ket{1}$$
3. Undo $U$ by applying $U^{\dagger}$ to both sides: $$\ket{0\cdots0}\ket{\psi} = U^\dagger(\ket{\gamma_0}\ket{0}) \quad\quad \ket{0\cdots0}\ket{\phi} = U^\dagger(\ket{\delta_1}\ket{1})$$
4. Take the inner product of these:
	- LHS gives $\braket{0\cdots0|0\cdots0}\,\braket{\psi|\phi} = \braket{\psi|\phi}$.
	- RHS gives $\braket{\gamma_0|\delta_1}\,\braket{0|1} = 0$, because $UU^{\dagger}=I$ cancels.
5. So we have $\braket{\psi|\phi}=0$.
## Orthogonal $\implies$ Perfect Discrimination
- Use projective measurement $\{\ket{\phi}\bra{\phi},\ I - \ket{\phi}\bra{\phi}\}$:
	- For $\ket{\phi}$: $\ket{\phi}\braket{\phi|\phi} = \ket{\phi}$, so the first outcome is certain.
	- For $\ket{\psi}$: $\ket{\phi}\braket{\phi|\psi} = 0$, so first outcome never happens and the second is certain.