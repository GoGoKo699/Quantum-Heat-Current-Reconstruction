# Recovering currents without choosing logarithm branches

[Overview](../README.md) · [Model](model.md) · [Resonance](resonance.md) · [Precision](precision.md)

**Theorem.** In the [assigned-bath model](model.md), suppose the sampled restriction $`P=e^{\tau A}`$ is cyclic, meaning one Jordan block per distinct eigenvalue over the complex numbers. In particular, distinct eigenvalues suffice. For every such positive lag the restricted generator $`A`$ and all steady currents are uniquely determined. After spectral analysis the reconstruction requires only real linear equations and a stationary-state solve.

Sampling hides the number of complete turns of an oscillating mode. The modulus of its sampled eigenvalue nevertheless records the real part of the continuous rate. The key question is whether two generators can differ only in the hidden phase information. Thermal pairing rules this out when the generators must share a triangular basis.

## A positive quadratic form on differences

Use an orthonormal Hermitian matrix basis of each energy space. Maps preserving Hermiticity then have real matrices, and the adjoint is transpose. Write $`\mathrm{tr}`$ for a trace on this operator space and $`\mathrm{Tr}`$ for an ordinary physical trace.

Subtract the known coherent term from $`A`$. Its remaining block diagonal part is self-adjoint. Each loss is an anticommutator with a Hermitian operator, and the zero-frequency term has that symmetry by hypothesis. The blocks that lower energy by $`\omega`$ are paired with the adjoint blocks multiplied by $`q_\omega`$. Allow arbitrary such blocks and arbitrary self-adjoint diagonal blocks, even if some choices would be unphysical. This enlarged affine space is convenient for linear inversion.

For a difference $`D`$ in this space let $`B`$ denote the diagonal blocks and $`X_\omega`$ the full downward part at frequency $`\omega`$. Products shifting energy by a nonzero amount have zero trace. Orthogonality of distinct blocks now gives

```math
\begin{aligned}
D&=B+\sum_{\omega\gt0}(X_\omega+q_\omega X_\omega^\dagger),\\
\mathrm{tr}(D^2)&=\|B\|_F^2+
   2\sum_{\omega\gt0}q_\omega\|X_\omega\|_F^2,\\
\|D\|_F^2&=\|B\|_F^2+
  \sum_{\omega\gt0}(1+q_\omega^2)\|X_\omega\|_F^2 .
\end{aligned}
```

Thus $`\mathrm{tr}(D^2)\ge c\|D\|_F^2`$, where $`c`$ is the minimum of 1 and all $`2q_\omega/(1+q_\omega^2)`$. It is positive at fixed finite temperatures and energies. There is no assumption of a common equilibrium state. The coefficient can be small at low temperature.

For a population process this is especially simple. A change to one downward rate forces a change of the same sign to its partner. Their product enters the trace of the square twice. For degenerate energies the same argument uses entire matrices of transfer amplitudes.

## The linear equations

For each distinct eigenvalue $`\lambda_j`$ of $`P`$, let $`R_j`$ be the spectral projector onto its generalized eigenspace along the others. Its rank is $`m_j`$. These projectors need not be orthogonal. All eigenvalues are nonzero. Solve for $`Y`$ in the enlarged affine space using

```math
[Y,P]=0,\qquad
\mathrm{Re}\,\mathrm{tr}(R_jY)
=\frac{m_j}{\tau}\log|\lambda_j| .
```

1. **Consistency.** The true generator commutes with its exponential. On each generalized eigenspace, the determinant of its exponential has modulus $`|\lambda_j|^{m_j}`$. Taking the real logarithm gives exactly the displayed equation.
2. **Uniqueness.** On a single Jordan block every commuting matrix is upper triangular with constant diagonal. To see this, a commuting matrix is determined by its action on a cyclic vector and hence is a polynomial in the block. Commutation also preserves each generalized eigenspace. The homogeneous equations therefore force the diagonal of a solution difference in this basis to be purely imaginary. The trace of its square is nonpositive. The positive quadratic form forces the difference to vanish.
3. **Readout.** Solve $`P\rho_*=\rho_*`$ with trace one, then insert the recovered off-diagonal transfers in the [heat formula](model.md#heat-from-the-measured-sector). Primitivity makes the state unique.

These equations give a unique answer under the physical promise. With arbitrary input data, verify positivity, the generator structure and the exponential relation separately before making a physical inference. The linear system alone does not test embeddability. For noisy data see [precision](precision.md).

If the entire channel is available, the same proof recovers the full generator when each sampled Bohr sector is cyclic. In a sector of fixed left-minus-right energy, label its blocks by the left energy. A jump shifts both energies by the same amount, so the same adjoint pairing and loss symmetry hold there in a complex orthonormal basis. Use real-linear equations on those blocks. Coincidences between different sectors are harmless. Heat recovery needs only the sector with difference zero.

## A misleading principal logarithm

Consider energies 0, 1 and 2. Both adjacent transitions have up/down ratio $`3/4`$, and the direct transition across two units has ratio $`1/64`$. Use downward rates $`1,1/2,3/2`$ in that order. The column generator is

```math
Q=\begin{pmatrix}
-99/128 & 1 & 3/2\\
3/4 & -11/8 & 1/2\\
3/128 & 3/8 & -2
\end{pmatrix}.
```

The two nonzero eigenvalues are $`(-531\pm i\sqrt{5591})/256`$. By lag 17 the oscillation has accumulated about 4.9654 radians, beyond the principal range. The [numerical check](../verification/README.md) finds a principal logarithm that is itself a valid population generator but violates the given thermal ratios. The linear solution instead recovers the displayed rates and a hot current of about 0.18696. The data require very high precision because the decaying eigenvalues are already close to zero.

If two modes coincide in the same sampled sector and have independent eigenvectors, the commuting matrices can mix them. The trace equation then fixes a sum of real parts without fixing the individual parts. The [four-level construction](resonance.md) shows this loss can change the current.
