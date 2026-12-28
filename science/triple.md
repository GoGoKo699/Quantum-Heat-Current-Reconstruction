# A triple and one exceptional exit

[Counts and currents](counts.md) · [Equal exits](equal-exits.md) · [Checks](../verification/README.md)

Let the singleton i have exit $`\mu`$, and the three other states have a common different exit $`\lambda`$. Use row generators here. We assume six positive distinct gaps with active edges, fixed energies, two fixed finite positive temperatures and one fixed bath per edge. The two channels coincide at the same known positive lag. Diagonal dephasing is silent.

## An exact test for the whole record

The stationary mass $`p_i`$ and diagonal return function $`C_i(t)=(e^{tQ})_{ii}`$ suffice once the exits and their multiplicities are known. Conversely they follow from one-window count laws. The [counting proof](https://github.com/GoGoKo699/Quantum-Counting-Time-Arrow/blob/e3056457e817d559459cebbc385ca5a5518d2b32/science/comparing-counters.md) factors ordered insertions of the singleton projector. In particular the count law is reversible. Check equality of the masses and powers $`(Q^k)_{ii}`$ for k from 0 to 7 to compare the entire record, allowing different physical singleton labels. The population channel already supplies the common stationary vector in physical labels.

Use the singleton first in each candidate. Let c be the row of jumps from it, s the column of jumps to it and J the internal jump matrix of the triple. The return resolvent is

```math
\begin{aligned}
Q&=\begin{pmatrix}-\mu&c\\s&J-\lambda I\end{pmatrix},
& s&=(\lambda I-J)\mathbf1,\\
G(z)&=\int_0^\infty e^{-zt}C_i(t)\,dt
=\frac{\det((z+\lambda)I-J)}{\det(zI-Q)} .
\end{aligned}
```

The integral is for positive z. Equality there gives equality as rational functions. If the reduced denominator has degree at least three, it determines the whole monic quartic in the denominator since its trace coefficient is fixed by the exits. Thus the two internal characteristic polynomials agree as well. In particular the sums of reciprocal rate products over the three internal edges agree. So do the corresponding sums over the three singleton contacts, by the second derivative of the return at zero. The internal determinants agree too.

## A canceled oscillation

A distinct pair requires a nonreal eigenvalue in at least one generator, since for real spectra the principal logarithm is unique. Consider such a generator if the reduced denominator has degree at most two. The pole at zero has residue $`p_i\gt 0`$. The complex conjugate pair must cancel together. The numerator then shows that J has this pair shifted by $`\lambda`$ along with its real Perron eigenvalue. The off-diagonal entries of J are positive and its row sums are strictly below $`\lambda`$.

The Schur complement gives $`1/G(z)=z+\mu-c((z+\lambda)I-J)^{-1}s`$. Cancellation of the two simple nonreal poles in the last term means either c annihilates the two corresponding right eigenvectors or the two left eigenvectors annihilate s. Indeed each residue factors into the two overlaps and the choices are conjugate. Thus c is a left Perron row or s a right Perron column. In the first case stationarity makes c proportional to the triple stationary weights $`p_B=p_i c(\lambda I-J)^{-1}`$. In the second case $`\mathbf1=(\lambda I-J)^{-1}s`$ makes s constant.

**With the same singleton this already fixes the rates.** Write $`\xi_j=c_j/s_j`$ for the known positive ratios. The return fixes $`cs=\sum_j\xi_j s_j^2`$. If s is constant, this quadratic is strictly minimized at s subject to $`\sum_j\xi_j s_j=\mu`$. If c is proportional to $`p_B`$, it is strictly minimized at s subject to $`p_Bs=p_i\mu`$. Both candidates satisfy both linear constraints. The minimizer is unique, so the two stars agree. The three known residual row sums of J now determine its three strengths. In the coefficient matrix there are just two nonzero determinant terms, of the same sign, since the three edges form a triangle.

## Four variables when the singleton stays fixed

Suppose the currents differ. Orient the [square](counts.md) starting at singleton 0. Let $`a,b,c,d`$ be the reciprocals of its positive clockwise contrasts. Do not rotate to order these numbers.

Divide each row of the jump matrix by its exit. The resulting stochastic matrix M has stationary weights proportional to $`p_j r_j`$. The normalization is common. Symmetric flows are divided by that normalization, leaving contrasts unchanged. Hence the [flow formulas](equal-exits.md#one-parameter-remains) apply using embedded stationary weights in place of p. Use S, T, P, C and $`n_i`$ from that proof. Only the parameterization carries over. Row division need not preserve the channel or bare rate order.

In order 01, 12, 23, 30, 02, 13 set

```math
\begin{aligned}
j=&\big(2abd+P(b-d),\,2abc+P(a-c),\\
&\quad 2bcd+P(d-b),\,2acd+P(c-a),\,P,\,-P\big),\\
g=&\big(-b-d,-a-c,-b-d,-a-c,1,1\big).
\end{aligned}
```

The symmetric flows are $`j_e+Cg_e`$ times positive factors independent of C. Put $`D=abcd\prod_i n_i`$. Define weights by $`4D M_{ij}M_{ji}=w_e(j_e+Cg_e)^2`$ on edge e joining i and j. Substitution gives the six polynomials in [the exact calculation](../verification/triple_midpoint.py).

On singleton edges put $`A_1=\sum_e w_e j_e g_e`$ and $`A_2=\sum_e w_e g_e^2`$. Define $`B_1,B_2`$ similarly on internal edges. The two sums of reciprocal products remain fixed in M, since each group is divided by a common exit product. Their quadratics must have the same axis of symmetry, the midpoint $`C_*`$ of the distinct C values. Thus

```math
C_*=-A_1/A_2=-B_1/B_2 .
```

This fixes P uniquely if feasible. Indeed $`A_1 B_2-A_2 B_1`$ divided by the positive factor

```math
(P+ad)(ab-P)(P+bc)(cd-P)\,ab^2c^2d(a+d)(T+S)
```

is linear in P. After writing each reciprocal as one plus a positive variable the slope has 144 nonzero coefficients, all positive, the least four. The calculation checks the exact polynomial division and signs.

The internal determinant is a fixed positive multiple of the product of three internal flow factors since each direction on an edge is proportional to its flow. Write $`y_e=C_*+j_e/g_e`$ for those three edges. Equality at $`C_*\pm\delta`$ gives

```math
\delta^2=-\sum_{e\lt f}y_e y_f .
```

This determines both embedded candidates from four numbers, up to interchange. All off-diagonal entries and the squared separation must be positive.

Normalize $`\lambda=1`$. The common channel on the decaying space must have a triple eigenvalue by the rank argument. Both generators have equal real parts there and both have a nonreal pair by equality of characteristic polynomials. For a candidate let A and B now denote the sums of embedded reciprocal products on singleton and internal edges respectively. Necessary conditions are

```math
\begin{aligned}
\det(Q+(1+\mu/3)I)&=0,\\
\mathrm{tr}(Q^2)-(3+\mu)^2/3
&=2\mu^2/3+2(A-1)\mu+2B\lt 0 .
\end{aligned}
```

The determinant is a polynomial in the exit ratio $`\mu`$ with nonzero leading coefficient, since only row zero of Q scales with that ratio. The quadratic requires $`3(1-A)^2\gt 4B`$. Both devices must still give the same calibrated ratios on all six edges. For isospectral candidates passing these tests a common full turn matches the population channels. Diagonal dephasing can raise the damping at each level to a common constant above all exits, as in the [construction](resonance.md). A current difference must be checked separately.

## Equal opposite contrasts exclude a fixed singleton

The [integer calculation](../verification/triple_cycle.py) excludes $`a=c`$ and $`b=d`$ when the singleton stays fixed. This eliminates every assignment with a monochromatic four-cycle in this case.

To see the connection, the directed square itself cannot be monochromatic since each clockwise log flux ratio is positive. Consider a monochromatic cycle $`01,13,32,20`$. Write $`x,y,z,w`$ for the four clockwise contrasts and $`u=t_{02},v=t_{13}`$. The log ratios sum to zero on the monochromatic cycle because the stationary weights and the Gibbs factors telescope. Taking the hyperbolic tangent of the difference of inverse hyperbolic tangents gives

```math
\frac{x-z}{1-xz}=\frac{u-v}{1-uv}.
```

But $`u-v=(x-z)(y+w)/(x+y+z+w)`$ and $`uv\le xz`$ by the chord formulas. Indeed, when both are positive they are bounded respectively by x and z. When both are negative their magnitudes are bounded by z and x. Thus $`x=z`$, or $`a=c`$. The other crossing cycle gives $`b=d`$ by the same calculation. With neither monochromatic triangles nor four-cycles, both bath graphs are forests. Each must then have three edges, and neither can be a star because its complement would be a triangle. Only two complementary paths can remain.

Here is the proof of the sign test. It suffices to consider $`a=c`$. For $`b=d`$ reverse the stationary flows of the embedded chains and reverse the square numbering while fixing 0. This exchanges the two conditions, preserves reciprocal products and the internal determinants, and requires no thermal interpretation of the reversed chains.

Use $`A_*,B_*`$ for the two reciprocal sums at $`C_*`$. They are the minima of strictly convex quadratics. The midpoint is stochastic with positive off-diagonal entries, so $`A_*\lt A\lt1`$ and $`B_*\lt B`$. The necessary quadratic condition would imply

```math
4B_*-3(1-A_*)^2\lt0.
```

The [midpoint equation](../verification/triple_midpoint.py) has the following solution when $`a=c`$, verified by substitution in the calculation.

```math
\begin{aligned}
w_0&=(2a+b+d)\big[a^2(b+d)+2abd+2ad^2+2bd^2-b+d\big],\\
w_0P&=-ad(b-d)\big[a^2(b+d)+2abd+2a+b+d\big].
\end{aligned}
```

Scale the affine numerators and $`n_i`$ by $`w_0`$, so the new variable is $`w_0 C`$. In these scaled coefficients let $`r_e=j_e B_2-g_e B_1`$. The squared half-separation in the new variable, multiplied by $`B_2^2 g_{1} g_2`$, equals

```math
K=-r_1r_2-g_1r_2r_5-g_2r_1r_5 .
```

Edge indices start at zero in the order $`01,12,23,30,02,13`$. Thus $`K\gt0`$.

The calculation reduces $`4B_*-3(1-A_*)^2`$ to a fraction with numerator F and positive denominator. It extracts a factor H of K with positive remaining multiplier on the feasible domain. All required factor signs follow from positive masses and nonnegative coefficients after shifting $`a,b,d`$ by one. In particular $`H\gt0`$.

Finally the calculation verifies an exact identity

```math
256 F=H L+(d-b)^2 G
```

where the code uses the adjusted factors L plus m times the squared difference and G minus mH, leaving the identity unchanged. These adjusted factors are nonnegative on each of the six orders of $`a,b,d`$. The code gives the explicit multipliers. To check the signs on any order $`i\le j\le k`$, substitute $`i=1+x`$, $`j=i(1+y)`$, $`k=j(1+z)`$. Every coefficient of the two adjusted factors is nonnegative in the three nonnegative variables. This proves $`F\ge0`$, a contradiction.

## When the singleton moves

Suppose it moves from 0 to 1. Its mass forces a tie. Rescale the stationary row to $`(1,1,p,q)`$ and set $`\lambda=1`$. Write $`\theta_{ij}=q_{ij}/q_{ji}`$ and

```math
(\xi,\eta,\zeta,\omega,\tau)
=(\theta_{02},\theta_{12},\theta_{03},\theta_{13},\theta_{23}).
```

Here $`\tau`$ is a ratio. Put $`u=q_{23}`$. The exits and stationary arrivals at 2 and 3 give

```math
\begin{aligned}
(\xi-\eta)q_{20}&=p-\eta+(\eta-q/\tau)u,\\
(\zeta-\omega)q_{30}&=q-\omega+(\omega/\tau-p)u,\\
q_{21}&=1-u-q_{20},\\
q_{31}&=1-u/\tau-q_{30}.
\end{aligned}
```

The two remaining exits summed together give

```math
q_{01}+q_{10}=1+\mu-p-q+(p+q/\tau)u .
```

At most one left coefficient can vanish. Equal ratios from 0 and 1 to a third level require opposite bath choices. Each choice uniquely fixes its energy. Using both choices for 2 and 3 forces $`E_2+E_3=E_0+E_1`$, violating distinct gaps.

If $`\xi=\eta`$ and u changes, the first identity forces $`p=\xi=q/\tau`$. Then edges 02, 12, 23 balance. Both rates from 3 to 0 and 1 are proportional to $`1-u/\tau`$. Stationarity at 0 requires the absolute net flux on 03 to equal that on 01. The former decreases strictly with u since the latter is nonzero. The latter increases strictly by the last identity and the fixed nonunit ratio. This is impossible. If u stays fixed, only edges 02, 12 can change and their net flows are fixed by stationarity at 0, 1. Exchange 2 and 3 to treat $`\zeta=\omega`$.

For different currents, therefore, both coefficients are nonzero and u changes. With fixed weights and exits **all rates are affine in u** by the displayed equations and calibration. Stationarity at 0 requires the affine identity

```math
\frac{\theta_{01}-1}{\theta_{01}+1}(q_{01}+q_{10})
+(\xi-p)q_{20}+(\zeta-q)q_{30}=0.
```

Both coefficients must vanish since the identity holds at two distinct u values. The two singleton exit equations at 0 fix the respective values of u, as that exit must change between devices.

Two additional restrictions for moving singletons require care. A [hidden pair of modes](hidden.md) is impossible, even allowing time reversal of just the auxiliary argument. A [collision on only a plane](plane.md) contradicts the signs of the thermal changes on two triangles. Thus, as with fixed labels, the denominators and numerators match separately and the sampled decay is scalar.

## The unresolved feasibility test

In either placement, the following is now an **equivalent finite test for existence** when one can choose the common lag. Fix the stated thermal ratios, positive rates, common normalized stationary row p, triple exit 1 and exceptional exit $`\mu\ne1`$, with equal masses at the two singleton positions i and j. Require a hot-current difference. Write $`Q,Q'`$ for the two row generators and $`a=1+\mu/3`$. Test

```math
\begin{aligned}
\det(Q+aI)&=\det(Q'+aI)=0,\\
\mathrm{tr}(Q^2)&=\mathrm{tr}((Q')^2)\lt 3a^2,\\
(Q^2)_{ii}&=((Q')^2)_{jj}.
\end{aligned}
```

Necessity follows from the reductions above. For sufficiency these constraints give common simple eigenvalues $`0,-a,-a\pm i\omega`$ with $`2\omega^2=3a^2-\mathrm{tr}(Q^2)\gt 0`$. At lag $`2\pi/\omega`$ the shared stationary projection and three identical decay factors give identical population channels. Silent dephasing matches the coherences. The two return functions have the same constant part by equal stationary mass. Their remaining three exponential coefficients are uniquely fixed by their value and first two derivatives at zero, since the three exponents are distinct. These data agree by normalization, the common singleton exit and the last test. Hence all count laws agree.

This leaves a feasibility question over thermal rates. Neither a positive solution nor an exclusion for all choices of the energies and two temperatures is established here.
