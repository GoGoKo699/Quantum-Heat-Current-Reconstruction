# How many calls does a near collision cost?

[Overview](../README.md) · [Model](model.md) · [Exact inverse](reconstruction.md) · [Resonant pair](resonance.md)

Exact recovery can require extremely accurate channel data. We quantify one source of instability, the separation between sampled eigenvalues, while controlling other sources explicitly.

## Statistical statement

Fix the dimension and the [calibrations](model.md). Use one known lag in a fixed compact subinterval of positive times. On the measured sector assume

```math
\begin{gathered}
\|A\|_F\le M,\qquad P=V\Lambda V^{-1},\\
\|V\|_2\|V^{-1}\|_2\le \kappa,\qquad
\min_{i\ne j}|\lambda_i-\lambda_j|\ge g ,
\end{gathered}
```

where $`0\lt g\le1`$ is a supplied lower bound and $`\|\cdot\|_2`$ on matrices of maps is the spectral norm. Take at least two modes. The constants below may depend on the dimension, calibration, lag interval, $`M`$ and $`\kappa`$, independently of $`g`$. We count uses of the channel with fresh baths. Inputs, tests and classical processing are ideal. There is no intermediate access or coherent control over a dilation of the unknown channel.

**Upper bound.** For $`0\lt\epsilon\le1`$ and failure probability $`0\lt\delta\le1/4`$, all steady currents can simultaneously be estimated to additive error $`\epsilon`$ with

```math
O\!\left(\frac{\log(1/\delta)}{g^2\epsilon^2}\right)
```

calls using only preparations and measurements in the equal-energy sector.

**Matching dependence on separation.** There are fixed four-level calibrations, a fixed lag, finite bounds $`M,\kappa`$ and $`\epsilon_0\gt0`$ for which the minimax cost at each fixed $`0\lt\epsilon\lt\epsilon_0`$ is

```math
\Theta\!\left(g^{-2}\log(1/\delta)\right)
\quad\text{as }g\to0 .
```

This lower bound allows adaptive strategies with arbitrary quantum memory, entangled inputs and full system readout. It concerns the worst case in a class containing the resonant pair and its perturbations. For example, with a single bath the steady current is always zero. No matching joint dependence on vanishing $`\epsilon`$ is claimed.

## A stable reconstruction procedure

Use a Hermitian orthonormal basis on the measured sector, so states are vectors with Euclidean norm equal to their Hilbert–Schmidt norm. Estimate $`P`$ as $`\widehat P`$ with spectral norm error at most $`\eta`$. The fixed spanning measurements in the [model](model.md#the-measured-sector), Hoeffding's inequality and a union bound give this event with probability at least $`1-\delta`$ using $`O(\eta^{-2}\log(1/\delta))`$ calls. The finite basis inversion has a fixed norm. No positivity of the raw estimate is needed.

### Recover the invariant lines

Write $`R_j`$ for the algebraic spectral projectors of $`P`$. Their norms are at most $`\kappa`$. For sufficiently small $`\eta/g`$, the estimates have simple eigenvalues with a matching such that

```math
\begin{aligned}
|\widehat\lambda_j-\lambda_j|&\le\kappa\eta,\\
\|\widehat R_j-R_j\|_2&\le 6\kappa^2\eta/g .
\end{aligned}
```

Indeed, the resolvent on the circle of radius $`g/3`$ about each true eigenvalue has norm at most $`3\kappa/g`$. For $`\kappa\eta\lt g/6`$, the entire linear interpolation to the estimated matrix has resolvent norm at most twice this value by a geometric series. The contour projection keeps its rank one. Integrating the resolvent identity gives the second bound. The first follows by applying the unperturbed resolvent at an estimated eigenvalue to its unit eigenvector, unless it already equals a true eigenvalue. The matching is only for analysis.

All true moduli are at least $`r=\exp(-\tau_{\max}M)`$. Taking $`\kappa\eta\lt r/2`$ as well makes the log-modulus errors at most $`2\kappa\eta/r`$. This factor explains the restriction on duration and strength.

### Fit a generator with two residuals

Over the real affine space in [linear reconstruction](reconstruction.md#the-linear-equations) intersected with $`\|Y\|_F\le M`$, minimize

```math
\begin{aligned}
&g^{-1}\|[Y,\widehat P]\|_F\\
&+\max_j\left|
 \mathrm{Re}\,\mathrm{tr}(\widehat R_jY)
 -\tau^{-1}\log|\widehat\lambda_j|
\right| .
\end{aligned}
```

This is a convex fit using computed eigenvalues and projectors. The true generator is feasible. Its commutator has norm at most $`2M\eta`$ and the second residual is $`O(\eta/g)`$. Thus a minimizer $`\widehat A`$ achieves objective $`O(\eta/g)`$. The same conclusion holds for a fit within $`\eta/g`$ of optimal. If the observed matrix has repeated or zero eigenvalues, one may return a failure indication, which cannot occur on the stated good event.

Put $`D=\widehat A-A`$. Returning to the true matrix and projectors using the norm bound gives

```math
\|[D,P]\|_F=O(\eta),\qquad
|\mathrm{Re}\,\mathrm{tr}(R_jD)|=O(\eta/g).
```

For $`Z=V^{-1}DV`$ the second estimate bounds each real diagonal part. Every off-diagonal entry of $`[Z,\Lambda]`$ is multiplied by an eigenvalue difference relative to $`Z`$. Hence

```math
\|Z_{\mathrm{off}}\|_F
\le\kappa\|[D,P]\|_F/g .
```

The imaginary diagonal parts enter the real trace of the square with a minus sign. Bounding each pair of off-diagonal products by the sum of their squared moduli yields

```math
\begin{aligned}
c\|D\|_F^2
&\le \mathrm{Re}\,\mathrm{tr}(Z^2)\\
&\le\sum_j(\mathrm{Re}\,Z_{jj})^2
 +\|Z_{\mathrm{off}}\|_F^2
=O(\eta^2/g^2).
\end{aligned}
```

The first inequality is exactly the [thermal quadratic form](reconstruction.md#a-positive-quadratic-form-on-differences). The enlarged affine space preserves it even when a fitted generator is unphysical.

### Estimate the stationary state directly

Minimize $`\|(\widehat P-I)\rho\|_2`$ over block-diagonal density matrices, writing the vector norm in the chosen basis. The true stationary state gives residual at most $`\eta`$. A minimizer $`\widehat\rho`$ therefore obeys

```math
\|(P-I)(\widehat\rho-\rho_*)\|_2\le 2\eta .
```

The difference is traceless, so its component on the stationary line vanishes. On that complement the inverse of $`P-I`$ has norm at most $`\kappa/g`$. This estimates the state from the same data without amplifying the generator error a second time.

The heat formula is a fixed bounded bilinear functional of state and restricted generator. Both estimates have error $`O(\eta/g)`$ and bounded norm. Set $`\eta`$ to a sufficiently small constant times $`g\epsilon`$ to obtain the announced bound. This counts experiments. It does not bound the cost of many-body tomography or finite-precision eigensolvers.

## Lower bound for arbitrary adaptive tests

Use the [four-level pair](resonance.md#moving-away-from-resonance) at fixed lag $`\tau_*`$. Scale both dissipators by $`1+s/\tau_*`$ for small positive $`s`$. Their eigenbases on populations are fixed within each family. For $`a=e^{-4\tau_*}`$ the minimum sampled separation is asymptotic to $`a\omega s`$. Choose $`s=Cg`$ with $`C\gt1/(a\omega)`$. Both models satisfy the separation requirement for sufficiently small $`g`$ with some fixed norm and conditioning bounds. Their currents approach two values separated by $`\Delta\gt0`$. Fix $`\epsilon_0=\Delta/4`$. Accurate current estimation would discriminate the pair by thresholding halfway between their two currents.

Let $`\Phi_+,\Phi_-`$ be the **full quantum channels** at this perturbation and set

```math
S=(\Phi_++\Phi_-)/2,\qquad
X=(\Phi_+-\Phi_-)/2 .
```

Write $`C(\cdot)`$ for the unnormalized Choi matrix. Analytic dependence on $`s`$ gives $`\|C(X)\|_2=O(g)`$. At zero the channels agree at an interior point, so $`C(S)\ge\mu I`$ for some fixed $`\mu\gt0`$ near zero. Choose $`b=C' g\le 1/2`$ with $`C'`$ sufficiently large. Both $`T_\pm=S\pm X/b`$ are completely positive. They preserve trace because $`X`$ annihilates trace.

Each unknown channel can thus be simulated by selecting the same two known channels with different coin probabilities,

```math
\Phi_\pm=\tfrac{1\pm b}{2}T_+
              +\tfrac{1\mp b}{2}T_- .
```

This applies the [classical simulation method](../references/RELATED_WORK.md) to a pair of hypotheses. Even a protocol adapting its next input to a quantum memory can be run given an independent list of coin outcomes, one per call. Conditioned on that list the output law is independent of the hypothesis. By data processing, the relative entropy of the final decision is at most

```math
n b\log\frac{1+b}{1-b}\le 4nb^2 .
```

A binary decision with both errors at most $`\delta`$ has relative entropy at least $`(1-2\delta)\log((1-\delta)/\delta)`$ by the binary formula. This proves the lower bound, including the confidence factor.

**Why interiority matters.** Small channel distance alone cannot give this conclusion. The identity and a qubit phase of $`\pi/n`$ are close in one call, yet applying the unknown gate $`n`$ times to an equal superposition gives orthogonal outputs. Our resonant channels contain a full-rank replacement component, which permits the common coin simulation.
