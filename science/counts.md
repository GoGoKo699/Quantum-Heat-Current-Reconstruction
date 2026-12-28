# Can counting restore the lost heat current?

[Overview](../README.md) · [One-lag collision](resonance.md) · [Checks](../verification/README.md)

**Two independent experiments.** Measure the full channel at one known positive lag. Separately, start in stationarity and record the counts in arbitrary adjacent windows. Every jump changing the energy gives one click. The counter supplies no sign, level or bath label. Silent diagonal dephasing is allowed. There is no simultaneous access to the system and its record.

Take four distinct energies, all six positive gaps different, all edges active, and two known finite positive temperatures. Use the same energies and assignment of each gap to a bath in the two candidates. Let $`q_{ij}=Q_{ji}`$ be the rate **from i to j**, where Q uses the [column convention](model.md). Write $`r_i=-Q_{ii}`$. Thermal calibration gives

```math
\frac{q_{ij}}{q_{ji}}=\exp[\beta_{ij}(E_i-E_j)].
```

**Results.** The joint observations determine the hot current for the entire calibration of the [published collision](resonance.md), at all positive temperatures in its fixed ratio and for every choice of positive strengths. For arbitrary calibrations the arguments below exclude distinct currents for four different exits, a pair and two singletons, two pairs, and four equal exits. The last case uses an exact integer certificate. The only outstanding pattern is a triple and a singleton. The [finite feasibility test](triple.md#the-unresolved-feasibility-test) requires three coincident sampled decays and a common visible oscillation. With a fixed singleton each bath must form a path through all four levels. With a moved singleton the two candidate positions must tie in stationary probability.

## A direct test of the collision

In the numerical example the inverse temperatures are 0.2 and 0.4. Use the two roots in the order returned by [the verification program](../verification/check.py). The following values are rounded.

| Observable | First | Second |
|---|---:|---:|
| Steady hot current into the system | 0.1277631653 | 0.1289511230 |
| Stationary clicks per unit time | 2.7158463884 | 2.6958425249 |
| No clicks in one time unit | 0.0746155666 | 0.0764849978 |
| No clicks at the common lag of about 46.265 | 2.58173 × 10⁻⁴⁵ | 6.08236 × 10⁻⁴⁵ |

For the stationary population p, the no-click probability over time s is $`Z(s)=\sum_i p_i e^{-r_i s}`$. Indeed diagonal preparation and every counted or silent evolution preserve diagonality, and a silent diagonal dissipator vanishes on populations. Including the silent dephasing jumps as clicks would incorrectly give $`e^{-4s}`$ for both devices.

The distinction holds analytically near the original small-h construction. Use its curve parameter t and tangent v. With $`\mathbf 1`$ the all-ones column, summing the tangent on edges incident to each level gives

```math
\begin{aligned}
p&=\mathbf 1/4+h(15,6,-4,-17)^T/16+O(h^2),\\
\lim_{h\to0}\partial_t r(h,0)/h&=(-189,-291,61,419)^T.
\end{aligned}
```

The sum of exits is constant and p is independent of t. Thus the derivative of the mean activity $`-Z'(0)=p^T r`$ in t, divided by $`h^2`$, extends analytically to the origin with value $`-2987/4`$. It stays negative locally. The two nearby roots are separated even by the mean activity.

## Reading the exit classes

The population block $`P=e^{\tau Q}`$ of the channel is positive. It determines p with its physical labels, and $`\sum_i r_i=-\log(\det P)/\tau`$. No branch of a matrix logarithm is required. The distinct rates a and masses $`w_a=\sum_{r_i=a}p_i`$ follow from the independent exponentials in Z. Their multiplicities follow too. With three classes the trace gives the single extra rate after subtracting one of each. With two classes the trace and dimension form a nonsingular linear system.

Let $`P_a`$ select class a and $`J=Q+\mathrm{diag}(r)`$. Short one-click intervals interleaved with empty intervals of independently variable lengths recover the word weights

```math
W(a_0,\ldots,a_k)=
\mathbf 1^T P_{a_k} J P_{a_{k-1}}\cdots J P_{a_0}p .
```

Divide by the product of short lengths, take the limit and read off the coefficients of the empty-interval exponentials. In particular $`W(a)=w_a`$. The [comparison theorem](https://github.com/GoGoKo699/Quantum-Counting-Time-Arrow/blob/e3056457e817d559459cebbc385ca5a5518d2b32/science/comparing-counters.md) proves that two adjacent windows of arbitrary widths already suffice for equality of **all** count laws in this four-state setting. That project develops the counting results. Here we use thermal information to interpret the weights.

* With four classes, $`W(a,b)/w_a`$ gives every directed rate between distinct classes. The larger of the two opposite rates points downhill. The resulting total order assigns the physical labels, even if some stationary weights tie.
* Within a pair of rate a and ordered internal rates x and y, $`W(a,a,a)=w_a xy`$ and $`W(a,a)=p_i x+p_j y`$. If the physical pair is fixed, the known ratio and measured product give x and y.
* If all exits coincide the record is a homogeneous Poisson process. The full channel is then essential to our proof.

## Rigidity when the physical exits match

Suppose both generators have the same exit at each physical level. Set

```math
F_{ij}=p_i q_{ij},\quad s_{ij}=(F_{ij}+F_{ji})/2,\quad
t_{ij}=\frac{F_{ij}-F_{ji}}{F_{ij}+F_{ji}} .
```

Here F is a directed flow. The contrast t is fixed by p and the thermal ratios. The hot current sums $`2(E_j-E_i)s_{ij}t_{ij}`$ over hot unordered edges. Stationarity gives $`\sum_{j\ne i}s_{ij}t_{ij}=0`$ and $`\sum_{j\ne i}s_{ij}=p_i r_i`$.

The changes in s have zero diagonal and zero row sums. Adding the equations on two vertices and subtracting the other two gives equal changes on opposite edges. The three matching changes sum to zero. For a nonzero change exchange devices if necessary and label the changes $`\alpha,\beta,-(\alpha+\beta)`$, where $`\alpha,\beta\ge0`$ and $`\alpha+\beta\gt 0`$. The first two matchings form a square. Call its diagonals chords.

At each vertex the outgoing chord contrast is the average of the two outgoing square contrasts with weights $`\alpha,\beta`$ by subtracting the stationarity equations. Positive original flows s then force the two square contrasts to have opposite signs or both vanish. A zero **square** contrast propagates around the square and forces all currents to vanish. A zero chord alone need not propagate.

Otherwise orient the square so its clockwise contrasts x, y, z, w are positive, starting with an edge of change $`\alpha`$. Chord antisymmetry gives $`\alpha(x+z)=\beta(y+w)`$. Thus both coefficients are strictly positive and **no edge can stay fixed** in an ambiguity with different currents. In this ordering,

```math
t_{02}=\frac{xy-zw}{x+y+z+w},\qquad
t_{13}=\frac{yz-xw}{x+y+z+w}.
```

On every triangle traversed by two clockwise steps and the return chord the sum of log flux ratios is positive. For example $`t_{02}\lt x`$ implies $`2(\mathrm{artanh}\,x+\mathrm{artanh}\,y-\mathrm{artanh}\,t_{02})\gt 0`$. The stationary weights telescope. A triangle on one bath would have zero sum by energy conservation.

This proves rigidity if one edge stays fixed or one triangle uses a single temperature. In any remaining matched-exit ambiguity the difference of generators has rank three. A principal three-by-three minor is the sum of two oriented triangle products of the same nonzero sign. On the three-dimensional decaying subspace the common population exponential must have a triple real eigenvalue. Otherwise a simple real eigenvalue forces a common real eigenline with the same real logarithm, contradicting rank three.

## Why the original calibration is fully identifiable

Return to the energy order 0, 1, 3, 7. The inverse temperature is 2h on 01 and 02 and h elsewhere, for any positive h.

For each undirected spanning tree, orient its edges toward root j and weight it by the product of its rates. Sums of these products over trees, normalized over roots, give p. Indeed append an outgoing edge from each root. The resulting graph has one directed cycle through the root. Cutting instead the incoming cycle edge yields a tree rooted at its predecessor and a marked jump into the original root. This weight-preserving bijection equates outgoing and incoming totals.

Rerooting from j to i reverses the unique path from i to j. Thus $`p_i/p_j`$ is a positive weighted mean of exponentials, with exponents the sums of inverse temperature times energy increase along such paths. The five possible simple paths per pair give these extrema in units of h.

| Pair | 01 | 02 | 03 | 12 | 13 | 23 |
|---|---:|---:|---:|---:|---:|---:|
| Minimum | 1 | 3 | 7 | 1 | 3 | 1 |
| Maximum | 4 | 6 | 10 | 5 | 8 | 4 |

All stationary probabilities are strictly ordered. Each singleton is identified by mass. With two pairs the only possible ambiguity interchanges 03 and 12 when each has mass one half. Pairs of equal mass cannot share just one vertex, and the other complementary splits have unequal masses.

For a pair at rate a in increasing energy order put $`L=\log(p_i/p_j)`$ and $`v=\beta_{ij}(E_j-E_i)`$. Its measured ratio

```math
m_{ij}=\frac{W(a,a)}{\sqrt{W(a)W(a,a,a)}}=
\frac{\cosh((L-v)/2)}{\cosh(L/2)}
```

decreases with L at fixed positive v by the addition formula. The path bounds give

```math
m_{03}\le\frac1{\cosh(7h/2)}
\lt \frac1{\cosh(5h/2)}\le m_{12}.
```

The exits match physically in every partition. Triangle 123 has only hot edges. The rigidity argument applies, and balance on every edge is impossible because 013 has nonzero thermal affinity. Even the **population generator** is unique. Silent dephasing strengths need not be recovered.

## Other assignments

A pair with fixed physical labels fixes its internal edge. [Reassigning pairs](paired-exits.md) treats the possibilities when the physical assignments differ and no rate occurs more than twice. For a single class of size four the [equal-exit proof](equal-exits.md) uses the thermal ordering of bare rates and the channel spectrum. For a [triple](triple.md) the singleton label can change only across tied stationary probabilities.

Ties are genuine. Take energies 0, 2, 3, 7, hot inverse temperature $`\log 2`$, and only 01 cold at twice that value. Weights proportional to $`1,1/10,1/10,1/256`$ permit net flows of 2, 1, 1, 1, 2, 3 respectively along $`0\to2,0\to3,2\to1,2\to3,3\to1,1\to0`$. They balance at every vertex. Their signs agree with each thermal contrast, so dividing by twice the corresponding contrast gives positive symmetric flows realizing them. This example establishes only the possibility of tied weights.
