# When all four exit rates coincide

[Counts and currents](counts.md) · [Exact sign certificate](../verification/constant_certificate.py)

A detector that counts every inelastic jump sees a Poisson process when all four exit rates agree. Each waiting time has the same exponential law even conditional on the full history. In this case the question is whether the sampled channel can hide two currents **at that same exit rate**.

**Theorem.** Suppose every transition is active and the two devices have the same calibrated forward-to-backward rate ratio on each edge. Assume the larger rate always points down in a common strict energy order. If the exit rate is constant across all levels and both devices, equality of their population channels at one positive lag implies equality of every steady edge current.

The proof uses the strict order of the rates. It works even if the edge ratios do not come from just two temperatures. Silent diagonal dephasing makes no contribution to the argument.

## What a change of rates would have to preserve

Use **row** generators on this page, so an entry in row $`i`$ gives a rate out of $`i`$. Measure time in units of the common mean holding time. The generator becomes $`M-I`$, where $`M`$ has zero diagonal and row sums one. The population channel determines the unique stationary probability row $`p`$ because the sampled matrix is strictly positive.

For each edge define the symmetric stationary flow and the signed contrast

```math
s_{ij}=\frac{p_i M_{ij}+p_j M_{ji}}2,
\qquad
t_{ij}=\frac{p_i M_{ij}-p_j M_{ji}}{2s_{ij}}.
```

The calibration and $`p`$ fix $`t_{ij}`$ in both devices. It changes sign on reversing the edge. Stationarity gives

```math
\sum_{j\ne i}s_{ij}=p_i,
\qquad
\sum_{j\ne i}t_{ij}s_{ij}=0 .
```

If the two arrays $`s`$ coincide, the rates coincide. Otherwise their difference is symmetric with zero diagonal and zero row sums. Such a difference is equal on opposite edges. Indeed, adding two row sums and subtracting the other two leaves twice the difference on that matching. By interchanging devices and relabeling levels, write the three changes as

| Matching | Change |
|---|---|
| 01 and 23 | $`\alpha`$ |
| 12 and 30 | $`\beta`$ |
| 02 and 13 | $`-\alpha-\beta`$ |

Here $`\alpha,\beta\ge 0`$ and $`\alpha+\beta\gt 0`$. Subtracting the two stationarity equations shows that at every vertex the outgoing chord contrast is a weighted average of the two outgoing cycle contrasts, with weights $`\alpha,\beta`$. Since the original flows are positive, the two outgoing cycle contrasts must have opposite signs or both be zero. A zero **cycle** contrast propagates around the cycle, making every steady current zero. A chord contrast alone may vanish.

In the remaining case orient the cycle so that

```math
(x,y,z,w)=(t_{01},t_{12},t_{23},t_{30})
\quad\text{are all positive.}
```

Antisymmetry of the chord contrasts gives $`\alpha(x+z)=\beta(y+w)`$. Both weights are therefore positive. Substitution gives

```math
\tau=x+y+z+w,\qquad
t_{02}=\frac{xy-zw}{\tau},\qquad
t_{13}=\frac{yz-xw}{\tau}.
```

## One parameter remains

Put $`(a,b,c,d)=(1/x,1/y,1/z,1/w)`$. All four numbers exceed one. Rotate the cycle so $`a\le c`$ and $`b\le d`$. This is possible since a one-step rotation takes $`(a-c,b-d)`$ to $`(b-d,c-a)`$. Define

```math
\begin{aligned}
S&=a+b+c+d,& T&=abcd\,\tau,\\
P&=\frac{S}{\tau}(p_0+p_2-p_1-p_3),&
C&=\frac{2S}{\tau}(s_{02}+s_{13}).
\end{aligned}
```

Only $`C`$ can vary between devices. Here are the flows as functions of $`C`$.

```math
\begin{aligned}
4S s_{02}&=(C+P)\tau,&4S s_{13}&=(C-P)\tau,\\
4S s_{01}&=2a-\frac{C+P}{b}-\frac{C-P}{d},\\
4S s_{12}&=2b-\frac{C+P}{a}-\frac{C-P}{c},\\
4S s_{23}&=2c-\frac{C+P}{d}-\frac{C-P}{b},\\
4S s_{30}&=2d-\frac{C+P}{c}-\frac{C-P}{a}.
\end{aligned}
```

To derive the first line, use $`p_0+p_2-p_1-p_3=2(s_{02}-s_{13})`$. Once the chords are fixed, balance determines the four quantities $`xs_{01},ys_{12},zs_{23},ws_{30}`$ up to one common additive constant. For example, at vertex zero the displayed expressions give

```math
4S(xs_{01}-ws_{30})
=-(C+P)\left(\frac1{ab}-\frac1{cd}\right)
=-4S t_{02}s_{02}.
```

The other three balances follow by rotation. The six flows sum to $`1/2`$, fixing the additive constant uniquely because its coefficient is $`S\gt0`$. Adding incident flows gives

```math
\begin{aligned}
2S p_0&=(a+d)(1+P/(ad)),\\
2S p_1&=(a+b)(1-P/(ab)),\\
2S p_2&=(b+c)(1+P/(bc)),\\
2S p_3&=(c+d)(1-P/(cd)).
\end{aligned}
```

In particular $`P\lt ab`$. The formula $`M_{ij}=s_{ij}(1+t_{ij})/p_i`$ now describes an affine line of matrices. Only its physically admissible points need have positive rates.

## Why the channel cannot coincide twice

On the common three-dimensional subspace $`\ker p`$, write $`B`$ for the restriction of $`M+I/3`$. The other eigenvalue of $`M`$ is one, on the constant column. Thus $`B`$ has trace zero. Consider the two quadratics

```math
\begin{aligned}
F(C)&=\mathrm{tr}(B^2)=\mathrm{tr}(M^2)-4/3,\\
E(C)&=\frac{d}{dC}\det B\\
&=\frac13\frac{d}{dC}\left(\mathrm{tr}(M^3)+F(C)\right).
\end{aligned}
```

The second identity uses $`\det B=\mathrm{tr}(B^3)/3`$ and the constant trace of $`M`$.

**Sign lemma.** The leading coefficient of $`E`$ is strictly positive. If $`F`$ takes any negative value, $`E`$ is strictly positive on the entire real line.

The [integer calculation below](#proof-of-the-sign-lemma) proves the lemma. First see how it settles the problem. The leading coefficient of $`E`$ is $`3\det B'`$, so $`B'`$ is invertible. Distinct choices of $`C`$ must therefore give generators whose difference is invertible on $`\ker p`$.

Suppose two such generators give the same sampled matrix. Both commute with it. Any simple real eigenvalue of its restriction to $`\ker p`$ would supply a common invariant real line. On that line the generators must agree, since the exponential is injective on real scalars. This contradicts invertibility of their difference. Every real three-dimensional spectrum except a triple real eigenvalue has a simple real eigenvalue.

At a triple real eigenvalue, the real parts of the three generator eigenvalues agree. Their sum is $`-4`$, so each real part is $`-4/3`$. Equivalently each $`B`$ has spectrum $`0,\pm i\omega`$ for some real $`\omega`$. The two frequencies need not be equal. If both vanish, the two $`B`$ matrices are nilpotent. Removing the scalar damping leaves their equal exponentials, and the terminating logarithm of a unipotent matrix recovers each nilpotent matrix uniquely. Otherwise $`F=-2\omega^2\lt0`$ for at least one device. The lemma makes $`\det B`$ strictly increasing, yet it would have to vanish at two different values of $`C`$. This proves the theorem.

## Proof of the sign lemma

The [certificate](../verification/constant_certificate.py) uses only polynomial identities over the integers and coefficient comparisons. No fitted parameters or floating-point tests enter the proof.

Let $`d_i`$ denote the entries of $`(ad,ab,bc,cd)`$ in order. Write $`n_i=2S p_i d_i`$, $`J=abcd\prod_i n_i`$ and $`N=(a+d)(a+b)(b+c)(c+d)`$. These numbers are positive and independent of $`C`$. Expand

```math
\begin{aligned}
6JF&=f_2 C^2+2f_1 C+f_0,\\
36JE&=e_2 C^2+e_1 C+e_0.
\end{aligned}
```

The code forms the first trace from the six products $`M_{ij}M_{ji}`$, each appearing twice. It forms $`\mathrm{tr}(M^3)/3`$ from the four triangles in both directions. The coefficient $`f_2`$ is positive since each reciprocal pair has proportional slopes with a positive ratio and at least one pair varies. The expansion gives

```math
e_2=54abcd(a+c)(b+d)S(T+S)\gt0.
```

To compare the minima define

```math
\begin{aligned}
D&=\frac{f_2 f_0-f_1^2}
{12(abcd)^2(P+ad)(ab-P)(P+bc)(cd-P)},\\
H&=4e_2e_0-e_1^2 .
\end{aligned}
```

All factors in the denominator are positive by the formulas for $`p`$. The division is exact in the polynomial ring. It suffices to show $`D\lt0`$ implies $`H\gt0`$.

The polynomial $`D`$ is quadratic in $`P`$ with leading coefficient $`16NS(T+S)`$. Begin with $`R=H`$ and $`W=0`$. For $`k=4,3,2`$ in order, let $`q`$ be the coefficient of $`P^k`$ in $`R`$ divided by $`16S(T+S)`$ and multiplied by $`P^{k-2}`$. The divisions are exact. Replace $`(R,W)`$ by $`(NR-qD,NW-q)`$. This eliminates one power at a time. At the end the code checks the exact factorization of the linear remainder

```math
2R=2N^3H+2WD=27(abcd)^2(T+S)(U+VP)
```

with $`U,V`$ independent of $`P`$. Write $`W=W_0+W_1P+W_2P^2`$. Substitute

```math
a=1+A,\quad b=1+B_0,\quad c=a+G,\quad d=b+L .
```

All four new variables are nonnegative. The coefficient lists of $`U,-V,W_0,-W_1,W_2,W_0+abW_1`$ are nonnegative, and the last polynomial has positive constant term. Hence $`W\gt0`$ for $`P\lt ab`$. For $`P\le0`$ the remainder is nonnegative too, which proves the implication in that range.

For $`0\lt P\lt ab`$ set $`P=ab\,t/(1+t)`$ with $`t\gt0`$. The only case still needing exclusion has both $`D\lt0`$ and $`U+VP\lt0`$. The final part of the certificate proves that this would force the three comparisons

```math
M_{02}\ge M_{20},\qquad M_{23}\ge M_{32},\qquad M_{30}\ge M_{03}.
```

These imply a directed cycle of decreasing energy, impossible because each comparison is strict. The comparisons use only the sign of the rate difference. For example, the sign on edge 02 is that of

```math
(T+cd-ab)n_2d_0-(T-cd+ab)n_0d_2 .
```

This follows by canceling the positive symmetric flow and using the contrast formula. The other two signs follow in the same way.

Here is the finite verification of the implication. Clear positive powers of $`1+t`$ in the two polynomials and three comparison numerators. Beginning with the nonnegative orthant, stop on a region whenever either of the first two polynomials has all coefficients nonnegative, or all three comparison numerators do. Otherwise split the next coordinate in cyclic order $`A,B_0,G,L,t`$ into the ranges from zero to one and from one to infinity. For the lower child substitute $`z/(1+z)`$ and clear the denominator to the coordinate degree. For the upper child substitute $`1+z`$. The two children cover the full range, and each coefficient test is sufficient for nonnegativity. The code uses Pascal addition for translation, reversing the coefficient order before and after translation for the lower child. A comparison already proved on a region remains valid on every subregion. All branches close in **471 visited nodes**, including the initial region.
