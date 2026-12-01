# Orthogonal Iteration and Eigenvalues

Orthogonal iteration gives us a basis $Q_k$ with $p$ orthonormal columns. How can we use this basis to estimate eigenvalues of $A$?

## Extracting Eigenvalues from a Subspace

Write a vector in the current subspace as $u=Q_ky$. Applying $A$ can take $u$ outside the subspace. Projecting $Au$ back gives

$$
Q_kQ_k^HAu=Q_kT_ky,
\qquad T_k=Q_k^HAQ_k.
$$

The $p\times p$ matrix $T_k$ represents this projected action in the basis $Q_k$. For $p=1$, it is the Rayleigh quotient. For larger $p$, solve the small eigenvalue problem $T_ky=\theta y$ with $\|y\|_2=1$. Then $\theta$ is a **Ritz value** and $u=Q_ky$ is its **Ritz vector**.

How closely does this pair satisfy the original equation? With $E_k=AQ_k-Q_kT_k$, its residual is

$$
Au-\theta u=AQ_ky-Q_kT_ky=E_ky,
\qquad \|Au-\theta u\|_2\le\|E_k\|_2.
$$

The residual is perpendicular to the subspace because $Q_k^HE_k=0$. An invariant subspace gives $E_k=0$, so every Ritz pair is exact. For a nonnormal matrix, even a small residual can accompany a large eigenvalue error.

When the subspace converges to the leading $p$-dimensional invariant subspace, its Ritz values converge as a set to the leading $p$ eigenvalues, counting multiplicities. The basis can still rotate within that space, so we use the eigenvalues of $T_k$ here. Its diagonal entries alone can give different values.

## Reading Eigenvalues from the Diagonal

With a full basis ($p=n$), $T_k=Q_k^HAQ_k$ already has the same eigenvalues as $A$. What improves with iteration is that those eigenvalues become visible on the diagonal.

Assume $|\lambda_1|>\cdots>|\lambda_n|>0$ and the {ref}`starting-space condition <sec:oi-nested-schur-directions>` holds for each leading set of columns. Then the first $j$ columns approach an invariant subspace for every $j$. Applying $A$ to column $j$ therefore leaves a vanishing component along the later columns. These components are precisely the entries below the diagonal in column $j$ of $T_k$. The limiting Schur directions give

$$
\boxed{(T_k)_{jj}\longrightarrow\lambda_j,
\qquad (T_k)_{ij}\longrightarrow0\quad(i>j).}
$$

[QR iteration](qr_iteration.md) computes the same sequence by updating $T_k$ directly. Its diagonal estimates can then guide the choice of [shifts](qr_iteration_with_shifts.md) to accelerate convergence.
