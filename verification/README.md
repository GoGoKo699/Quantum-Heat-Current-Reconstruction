# Reproduce the reconstruction and resonance tests

[Overview](../README.md) · [Model](../science/model.md) · [Check script](check.py)

Run these commands from the repository root. The script uses Python 3 and one external package. It runs locally without data files, random sampling or network access.

```sh
python3 -m pip install mpmath==1.3.0
python3 verification/check.py
```

A successful run ends with `All checks passed.` The script uses integer arithmetic for the determinant and 180 decimal digits for the numerical examples. Its absolute tolerance for reconstruction and scaled identities is $`10^{-55}`$. Matrix errors use the Frobenius norm. Small residuals give consistency checks on these examples. The [four-level existence proof](../science/resonance.md) establishes exact equality analytically.

## A phase beyond the principal branch

Take a qutrit with energies 0, 1 and 2. The rates below specify the input to a forward simulation. The [inverse calculation](../science/reconstruction.md) receives the sampled population matrix, the lag, the energies and ratios, and a zero coherent term on populations. It fits all allowed diagonal and thermally paired off-diagonal entries by linear least squares.

| Transition | Downward rate | Upward / downward |
|---|---:|---:|
| 1 to 0 | 1 | 3/4 |
| 2 to 1 | 1/2 | 3/4 |
| 2 to 0 | 3/2 | 1/64 |

At lag 17 the true oscillation angle is about 4.96539 radians. The principal logarithm divided by the lag fits the data, has zero column sums and has positive transition rates. Yet on the first transition its upward rate differs from three quarters of its downward rate by about 0.24535. The calibrated inversion recovers the true generator and yields a hot current of 0.18695749 into the system. The minimum sampled eigenvalue separation is only about $`9.40\times10^{-16}`$, so the example requires accurate input.

## A coherent degenerate energy space

For energies 0, 1, 1 and 2 the sampled map acts on six real coordinates. The four populations and both quadratures of the middle coherence form an orthonormal Hermitian basis after normalization. The function `degenerate_doublet` specifies five lowering operators, their thermally weighted adjoints and a known coherent term that mixes the two middle levels.

At lag 0.9 the reconstruction yields a stationary state with $`|\rho_{12}|\approx0.03621`$. The script compares the current from the recovered off-block entries with the energy change computed directly from the hot jump operators. Both give 0.18896935. If the coherence is deleted from the same state before evaluating the jumps, the current changes by about 0.03986. This illustrates why the data include the whole equal-energy block.

## Four levels at resonance

The script constructs the six constraint rows in the order used in the [proof](../science/resonance.md). After clearing denominators it sums the 720 signed products with integer arithmetic. This checks both $`\det D=-441/64`$ and the scaled hot-current derivative $`441/8`$ along the stated tangent.

For a numerical example set $`h=0.2`$. Solve first for a skew center, then for two nearby points with the same stationary distribution, zero trace and determinant of the shifted three-dimensional block, and a common squared frequency parameter $`f`$ equal to its central value minus $`0.25^2`$. The script checks all transition ratios and verifies that the dephasing rates $`4+Q_{ii}`$ are positive. Without this adjustment the two bare coherence decay rates differ by more than 0.04 on at least one pair.

| Quantity | Numerical value |
|---|---:|
| Resonant lag | 46.26473028 |
| Common population decay factor | 4.2651 × 10⁻⁸¹ |
| First hot current | 0.1277631653 |
| Second hot current | 0.1289511230 |
| Lower bound on the smallest unnormalized Choi eigenvalue | 0.09604168 |

The decay factor explains why direct double-precision comparison could give false agreement. With $`R`$ the stationary projection, the script checks the original channel at tolerance $`10^{-55}e^{-4\tau_*}`$ on populations. It also checks the scaled identity separately for each generator.

```math
\exp\!\left(\tau_*[Q+4(I-R)]\right)=I .
```

At small lag offsets the script removes the common damping from the difference and from the minimum population eigenvalue separation. Both quantities grow linearly to first order, as in the [precision analysis](../science/precision.md).

| Lag offset | Scaled map distance | Scaled eigenvalue separation |
|---:|---:|---:|
| 0.01 | 0.00150919 | 0.00135809 |
| 0.001 | 0.000150922 | 0.000135809 |
| 0.0001 | 0.0000150922 | 0.0000135809 |

These tests check local separation. The measurement bounds also require a statistical argument about the allowed experiments.

## A separate all-jump detector

The reconstruction script also computes [empty-window probabilities](../science/counts.md) from the inelastic exits at one time unit and at the common channel lag. It checks the exact activity slope and all thirty simple paths used to order stationary weights.

Run the additional [equal-exit certificate](constant_certificate.py) from the repository root. Tested with Python, NumPy 2.3.5 and SymPy 1.14.0.

```sh
python3 -m pip install numpy==2.3.5 sympy==1.14.0
python3 verification/constant_certificate.py
```

The [proof](../science/equal-exits.md) reduces the sign question to exact polynomial divisions, integer coefficient tests and a finite subdivision of the nonnegative orthant. A successful run reports 471 nodes. NumPy arrays use Python integers. Neither floating-point roots nor a grid of parameter values enter this check.

The fixed-singleton reduction uses an independent [polynomial division](triple_midpoint.py). Run `python3 verification/triple_midpoint.py` with the same dependencies. It checks the factorization and the 144 terms of the shifted slope, whose smallest coefficient is four. This step eliminates a variable. It does not certify the final feasibility test.

For a fixed singleton and equal opposite contrasts run `python3 verification/triple_cycle.py` with the same SymPy version. The [six-order calculation](triple_cycle.py) verifies the midpoint substitution, separation factor and nonnegative coefficient identities used to exclude any single-bath four-cycle.
