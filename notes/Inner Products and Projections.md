[IBM Page](https://quantum.cloud.ibm.com/learning/en/courses/basics-of-quantum-information/quantum-circuits/inner-products-and-projections)
# Inner Products
- If $\ket{\psi}$, then $\bra{\psi}=(\ket{\psi})^{\dagger}$.
- The inner product of two vectors (a bra and a ket) gives a scalar result. I.e: $$\braket{\psi|\phi}=\begin{pmatrix}
\overline{\alpha_{1}}&  ...& \overline{\alpha_{n}}\end{pmatrix}\begin{pmatrix}
 \beta _{1}\\
 ...\\

\beta _{n}\end{pmatrix}=\overline{\alpha_{1}}\beta_{1}+...+\overline{\alpha_{n}}\beta_{n}$$
- For classical states $a$ and $b$ satisfying $a \neq b$, $\braket{a|a}=1$ and $\braket{a|b}=0$.
- __Euclidian norm__: $||\ket{\psi}||=\sqrt{\braket{\psi|\psi}}$. Always non-negative and always a real number.
- __Conjugate symmetry__: $\overline{\braket{\psi|\phi}}=\braket{\phi|\psi}$.
- __Linearity__: for $\ket{\psi}=\alpha_1\ket{\psi_1}+\alpha_2\ket{\psi_2}$: $$\braket{\psi|\phi}=(\overline{\alpha_1}\bra{\psi_1}+\overline{\alpha_2}\bra{\psi_2})\ket{\phi}=\overline{\alpha_1}\braket{\psi_1|\phi}+\overline{\alpha_2}\braket{\psi_2|\phi}$$
- __Cauchy-Schwarz inequality__: for every choice of vectors $\ket{\phi}$ and $\ket{\psi}$ which have the same number of entries: $$|\braket{\psi|\phi}|\leq||\ket{\phi}||||\ket{\psi}||$$
  For two quantum states, the inner product therefore has magnitude at most 1.
# Orthogonal and Orthonormal Sets
- Orthogonal vectors have $\braket{\psi|\phi}=0$ and are perpendicular.
- In an _orthogonal set_, every possible pair of vectors is orthogonal.
- In an _orthonormal set_, every vector has length 1 and every pair is orthogonal.
- __Orthonormal basis__: an orthonormal set spanning the whole space (e.g: the Bell basis: $\{\ket{\phi^+}, \ket{\phi^-}, \ket{\psi^+}, \ket{\psi^-} \}$).
- Extending to a basis: orthonormal vectors are always linearly independent, so $m$ of them span an $m$-dimensional subspace, and an $n$-dimensional space holds at most $n$ of them. If $m < n$, then $n-m$ vectors can be added to reach a full orthonormal basis.
# Orthonormal Sets and Unitary Matrices
- __Unitary matrix__ $U$ has the following:
	- $U^{\dagger}U=I=UU^{\dagger}$.
	- The columns of $U$ are orthonormal, and so are the rows.
- Why columns are orthonormal:
	- Let $\ket{\psi_k}$ be column $k$. The rows of $U^{\dagger}$ are $\bra{\psi_j}$, so: $$U^\dagger U = \begin{pmatrix} \braket{\psi_1|\psi_1} & \braket{\psi_1|\psi_2} & \braket{\psi_1|\psi_3} \\ \braket{\psi_2|\psi_1} & \braket{\psi_2|\psi_2} & \braket{\psi_2|\psi_3} \\ \braket{\psi_3|\psi_1} & \braket{\psi_3|\psi_2} & \braket{\psi_3|\psi_3} \end{pmatrix}$$
	  This equals $I$ when diagonal entries are 1 and rest is 0, which is definition of orthonormal.
- Why rows are orthonormal: $U$ is unitary only when $U^T$ is, transposing swaps rows and columns.
- Given an orthonormal set $\{\ket{\psi_1}, \dots, \ket{\psi_m}\}$, there is a unitary with those vectors as its first $m$ columns.
# Projections
- A square matrix $\Pi$ is a __projection__ if:
	- $\Pi=\Pi^{\dagger}$ (Hermitian).
	- $\Pi^2=\Pi$ (applying it twice is same as applying it once).
- $\Pi=\ket{\psi}\bra{\psi}$, checking both conditions:
	- $(\ket{\psi}\bra{\psi})^\dagger = \ket{\psi}\bra{\psi}$, because $(AB)^{\dagger}=B^{\dagger}A^{\dagger}$.
	- $(\ket{\psi}\bra{\psi})^2 = \ket{\psi}\braket{\psi|\psi}\bra{\psi} = \ket{\psi}\bra{\psi}$, because $\braket{\psi|\psi}=1$.
# Projective Measurements
- A set of projections that sum to the identity: $\sum_{\alpha}\Pi_{\alpha}=I$.
- Measuring a system in state $\ket{\psi}$: $$\Pr(a) = \| \Pi_a \ket{\psi} \|^2 \quad\quad \text{state after outcome } a:\ \frac{\Pi_a\ket{\psi}}{\| \Pi_a\ket{\psi} \|}$$
  Why:
	- $Pi_a\ket{\psi}$ is the part of $\ket{\psi}$ belonging to outcome $a$. Its squared length is the probability. Dividing by its length gives a unit vector, the new state.
	- Why probs sum to 1: $\| \Pi_a\ket{\psi} \|^2 = \bra{\psi}\Pi_a^\dagger\Pi_a\ket{\psi} = \bra{\psi}\Pi_a\ket{\psi}$, summing over $a$ gives $\bra{\psi}I\ket{\psi}$.
- Measuring $X$ with $\{\Pi_a \}$ without touching $Y$ is same as measuring $X$ and $Y$ with $\{ \Pi_a \otimes I \}$.