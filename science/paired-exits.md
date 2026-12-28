# When a repeated exit rate moves to other levels

[Scientific guide](README.md) · [Counting jumps](counts.md) · [Thermal model](model.md)

**Claim.** Suppose the four energy levels have six distinct positive gaps, all active. Each edge has the same designated bath in both devices, drawn from two fixed positive finite temperatures. The population channels at a common positive lag agree, and the stationary records of all unmarked inelastic jumps agree. If each exit rate occurs at most twice, reassigning the rate classes cannot change any steady edge current. The case of identical assignments is treated in [Counting jumps](counts.md).

The difficulty is that an unmarked record can identify a pair by its exit rate without identifying either of its physical levels. Most of the proof uses short sequences of visited rate classes and stationary balance. The last case also uses the common sampled channel to rule out a change of generator.

## What the record fixes

Use row generators, with $`q_{ij}`$ the rate from $`i`$ to $`j`$. A prime denotes the other device. Both generators have the same stationary row $`p`$ by positivity and equality of their exponentials. We sometimes rescale $`p`$ by a common positive constant. Write

```math
F_{ij}=p_iq_{ij},\qquad
f_{ij}=F_{ij}-F_{ji},\qquad
r_{ij}=\sqrt{q_{ji}/q_{ij}}
=\exp\!\left[\beta_{ij}(E_j-E_i)/2\right].
```

The calibrated $`r_{ij}`$ are unchanged and never one. At each vertex $`\sum_j f_{ij}=0`$. Equality of physical $`f_{ij}`$ suffices for equality of the hot current since each hot edge contributes $`(E_j-E_i)f_{ij}`$ after normalizing $`p`$.

A class is the set of states with a given exit rate. Compare classes by that rate. We use the [class words recovered from the count law](counts.md). The weight for classes $`A,B,C`$ in that order is $`p_A J_{AB}J_{BC}\mathbf1`$, where $`p_A`$ is the restriction of the stationary row and $`J`$ is the off-diagonal part of the generator. The shorter and longer words follow the same rule. All weights below use the same normalization.

For a pair $`A=\{i,j\}`$, put $`k=\sqrt{q_{ij}q_{ji}}`$ and $`r=r_{ij}`$. The block

```math
J_{AA}=k\begin{pmatrix}0&1/r\\r&0\end{pmatrix}
```

squares to $`k^2 I`$. Thus the three words $`A,AA,AAA`$ fix the mass, $`k`$, and $`p_i/r+p_j r`$. If the pair becomes $`\{i,j'\}`$ with $`p_{j'}=p_j`$, put $`r'=r_{ij'}`$. Factoring the equality of the last expressions leaves two possibilities.

- **Direct.** If $`r'=r`$, the ordered internal rates agree in the displayed orders.
- **Reversed.** Otherwise $`rr'=p_i/p_j`$. The new internal stationary fluxes are the old ones in reverse order.

We align the devices by listing the new states in the order corresponding to the old classes. The calibrated ratios stay attached to the physical edges throughout.

## One pair and two singletons

The two singletons can only move to states of equal respective stationary weights. If only the two singletons exchange places, their ordered one-jump rates would reverse on the same edge. This contradicts its calibrated ratio.

### Disjoint pairs

Suppose the pair $`12`$ becomes $`34`$, and the singleton classes move from $`3,4`$ to $`1,2`$ in that order. Here $`p_1=p_3`$ and $`p_2=p_4`$. The two ordered singleton rates give $`r_{12}=r_{34}`$, so the pair blocks agree after alignment.

Let $`X`$ be the two-by-two block of stationary fluxes from pair to singletons, and $`Y`$ the transpose of the reverse block. Each ordered singleton-to-pair row is known from the words that start at this singleton and then visit the pair once or twice. Indeed $`\mathbf1,J_{AA}\mathbf1`$ are independent since $`r\ne1`$. Thus $`Y'=Y`$, even when a row of observations from the pair would give only one independent constraint.

All row and column sums of $`X'-X`$ vanish by the exits and stationarity. Its diagonals are equal, and its two other entries have the opposite value. For $`i,j\in\{1,2\}`$ put $`L_{ij}=F_{i,j+2}/F_{j+2,i}`$. The aligned relations are

```math
X_{ij}=L_{ij}Y_{ij},\qquad X'_{ij}=Y_{ij}/L_{ji}.
```

Neither diagonal can stay fixed, since the two weights on the corresponding edge agree while its energies differ. Interchanging the devices if necessary gives $`L_{11},L_{22}\gt1`$ and $`L_{12}L_{21}\lt1`$. Thus $`E_1\gt E_3`$, $`E_2\gt E_4`$, and

```math
\beta_{14}(E_1-E_4)+\beta_{23}(E_2-E_3)\lt0.
```

Reversing both pair orders if necessary gives $`E_3\lt E_1\lt E_4\lt E_2`$. Call the successive gaps $`a,b,c`$. The last inequality requires $`\beta_{14}/\beta_{23}\gt(a+b+c)/b`$. But $`r_{12}=r_{34}`$ gives $`\beta_{12}(b+c)=\beta_{34}(a+b)`$. The two gaps differ, so the larger inverse temperature divided by the smaller is exactly

```math
\max\left\{\frac{a+b}{b+c},\frac{b+c}{a+b}\right\}
\lt\frac{a+b+c}{b}.
```

This excludes disjoint pairs.

### Pairs sharing a state

Take $`12`$ to $`13`$, with $`p_1=P`$ and $`p_2=p_3=1`$. The singletons either move by the transposition $`(23)`$ or by the three-cycle $`2\to3\to4\to2`$ on the full list of states.

In the direct case with a transposition, the singleton-to-pair rows are determined as above. In physical labels $`F_{32}=F'_{23}`$ and $`F_{31}=F'_{21}`$. Since $`r_{12}=r_{13}`$, also $`F_{13}=F'_{12}`$. Subtract this last component from the total pair-to-singleton flux to get $`F_{23}=F'_{32}`$, contradicting the calibrated ratio on $`23`$.

For the reversed case we need the change in the two contacts with each singleton. Let $`v=(F_{1j},F_{2j})^t`$ and $`u=(F_{j1},F_{j2})^t`$ for an old singleton $`j`$, using aligned coordinates for the new columns. Write

```math
\begin{aligned}
L(z)&=\frac1{P+1}
\begin{pmatrix}P+z&P(1-z)\\1-z&1+Pz\end{pmatrix},\\
\kappa&=\frac{r_{13}-1/r_{13}}{r_{12}-1/r_{12}}.
\end{aligned}
```

Then $`v'=L(\kappa)v`$ and $`u'=L(1/\kappa)u`$. To check this, the column totals are fixed. For the incoming column the extra jump inside the pair fixes $`u_1/r_{12}+r_{12}u_2`$ against the corresponding primed expression. For the outgoing column an extra internal jump before leaving fixes $`r_{12}v_1/P+Pv_2/r_{12}`$. Solving each two-equation system gives the stated maps using $`r_{12}r_{13}=P`$. Neither system is singular since both ratios differ from one. The map $`L(z)`$ fixes $`(P,1)^t`$ and multiplies $`(1,-1)^t`$ by $`z`$.

**Transposition.** The singleton rates force $`r_{24}=r_{34}`$. Thus in the contacts with $`4`$ the ratios $`v_i/u_i`$ do not change under alignment. If these ratios differ, the two column totals determine both columns uniquely. If they coincide, $`v`$ is proportional to $`u`$ with the same factor in both devices, so $`L(\kappa)u=L(1/\kappa)u`$. Either way, for $`\kappa^2\ne1`$ both columns are proportional to $`(P,1)^t`$.

The value $`\kappa=1`$ is direct. The value $`\kappa=-1`$ forces $`P=1`$ and $`E_1`$ between $`E_2,E_3`$. Among these three equal-weight levels the lowest receives net flux from the other two, and the highest loses net flux. They need opposite net contacts with $`4`$, impossible since $`r_{24}=r_{34}`$.

Hence all three contacts with $`4`$ have a common ratio of forward to reverse flux in each device. Balance at $`4`$ forces each contact to balance. On the remaining triangle, one oriented circulation determines all net fluxes. The new flux on $`13`$ reverses the old flux on $`12`$, so that circulation agrees in physical labels.

**Three-cycle.** Now $`p_2=p_3=p_4=1`$. The ordered singleton rates give $`T=q_{34}/q_{43}=q_{42}/q_{24}`$, so $`E_4`$ lies between $`E_2,E_3`$. Exchanging devices and swapping the names $`2,3`$ if necessary gives $`E_2\lt E_4\lt E_3`$. Balance requires the net contacts of $`2`$ and $`3`$ with $`1`$ to have opposite signs. This excludes the direct case. In the reversed case let $`R=r_{12}/r_{13}`$, $`U=q_{32}/q_{23}`$ and $`G=F_{14}/F_{41}`$. Then

```math
\frac{F_{12}}{F_{21}}=1/R,\qquad
\frac{F_{13}}{F_{31}}=R,\qquad R\gt1.
```

Thus $`E_1`$ lies outside the triple and $`\beta_{12}\ne\beta_{13}`$, so $`\kappa\gt0`$ and $`\kappa\ne1`$.

The contacts to the singleton moving from $`3`$ to $`4`$ require

```math
L(\kappa)\mathrm{diag}(R,1/U)u
=\mathrm{diag}(G,T)L(1/\kappa)u.
```

There is at most one admissible $`G`$. After subtracting the right side, row two is independent of $`G`$ and its first coefficient is $`(1-\kappa)(R+T/\kappa)/(P+1)\ne0`$. This fixes $`u`$ up to scale, and the first component of $`L(1/\kappa)u`$ is positive.

The contacts to the singleton moving from $`4`$ to $`2`$ transform ratios $`(G,1/T)`$ to $`(1/R,U)`$. Invert the transformation and exchange incoming and outgoing. Since $`L(z)^{-1}=L(1/z)`$, this gives the same equation with $`1/G`$ in place of $`G`$. Hence $`G=1`$.

That equality makes $`\beta_{14}(E_4-E_1)`$ the mean of $`\beta_{12}(E_2-E_1)`$ and $`\beta_{13}(E_3-E_1)`$. The first endpoint exceeds the second since $`R\gt1`$. Choosing $`\beta_{14}=\beta_{12}`$ gives a value above the first, and choosing $`\beta_{14}=\beta_{13}`$ gives one below the second. These exhaust the two temperatures.

## Two pairs with one exchanged state

Write the reassignment as $`12\mid43\to13\mid42`$, so $`p_2=p_3`$. This section aligns the second device by swapping $`2,3`$. For each edge write $`S_{ij}=F_{ij}+F_{ji}`$ and $`t_{ij}=f_{ij}/S_{ij}`$. The internal $`S`$ values agree, and the $`t`$ values on the two internal edges are preserved or negated according to the respective direct or reversed choices.

Stationarity gives $`\sum_{j\ne i}S_{ij}=2p_i\lambda_i`$ where $`\lambda_i`$ is the exit rate. Thus the aligned change in $`S`$ on the four cross edges, with rows $`1,2`$ and columns $`4,3`$, has the form

```math
\begin{pmatrix}h&-h\\-h&h\end{pmatrix}.
```

**Both direct.** The actual outgoing and incoming cross blocks separately have fixed margins, so their respective changes each have this same matrix form with possibly different coefficients. On the cross edges $`14,13,24`$ the three reciprocal flux ratios are unchanged by alignment. If either block changes, both must change, and the three ratios in the direction from $`12`$ to $`43`$ must coincide. Then all three outgoing-to-incoming ratios at $`1`$ coincide by the direct rule on $`12`$, so each is one. The same conclusion holds at $`4`$. This leaves edge $`23`$ balanced, impossible given $`p_2=p_3`$ and distinct energies. If neither block changes, aligning the devices reverses $`23`$ while preserving its ordered fluxes, again impossible.

**One reversed.** Exchange the pair names as needed so the reversed pair is $`12`$. Put $`b=t_{42}=t_{43}`$ and $`c=t_{14}`$. At $`4`$,

```math
c S_{14}=b(S_{42}+S_{43}),\qquad (c+b)h=0,
```

where the second identity subtracts the balances. If $`h\ne0`$, both $`b,c`$ vanish. If $`h=0`$, the aligned net fluxes reverse on triangle $`123`$ and are unchanged elsewhere. Subtracting the two stationary balances shows the triangle is itself a circulation. In either case all contacts with $`4`$ balance in both devices. The reversed internal flux fixes the same physical triangle circulation as in the one-pair transposition.

**Both reversed.** Set

```math
a=t_{12}=-t_{13},\quad b=t_{43}=-t_{42},
\quad c=t_{14},\quad d=t_{23}\ne0.
```

Alignment negates every $`t`$ except $`t_{14}`$. Add the two stationary balances at $`1,4,2`$ respectively to obtain

```math
(a-c)h=2cS_{14},\qquad
(b+c)h=-2cS_{14},\qquad
(b-d)h=0.
```

For example, the balances at $`2`$ are

```math
\begin{aligned}
-aS_{12}+bS_{42}+dS_{23}&=0,\\
aS_{12}-b(S_{42}-h)-d(S_{23}+h)&=0.
\end{aligned}
```

If $`h\ne0`$, then $`-a=b=d`$, contradicting the first balance since all three strengths are positive. Therefore $`h=0`$ and $`14`$ balances. Each of $`1,4`$ has two other contacts with opposite net fluxes. Negating these fluxes and exchanging $`2,3`$ restores them in physical labels. On $`23`$ the exchange also cancels the sign flip.

## Two pairs exchanging their entire classes

Suppose $`12\mid34\to34\mid12`$. Call the physical pairs $`A,B`$ and put the lower energy first in each, so $`r=r_{12}\gt1`$ and $`s=r_{34}\gt1`$. Their masses agree. Normalize each to one.

### A basis determined by the internal jumps

Let $`k,l`$ be the geometric mean internal rates on $`A,B`$ in the first device. They exchange in the other device. The single-jump pair words divided by these rates give a common value

```math
m=p_1/r+p_2r=p_3/s+p_4s.
```

If $`C`$ is the total flux from $`A`$ to $`B`$, the total reverse flux is also $`C`$. The exits are $`C+km,C+lm`$ and $`C`$ is unchanged under the exchange. Thus $`k\ne l`$. Rescale time to set $`k=1+d,l=1-d`$ with $`0\lt|d|\lt1`$. Put $`h=1-m^2`$.

On $`A`$ use the column basis $`\mathbf1,u`$ with $`u=(1/r-m,r-m)^t`$, and use $`\mathbf1,v`$ on $`B`$ with $`s`$ replacing $`r`$. The contrasts have zero weighted means and positive variances $`a=-u_{1} u_2`$, $`b=-v_{1} v_2`$, with local indices in each pair. Pointwise,

```math
a=m(r+1/r)-1-m^2,\qquad
u^2=a\mathbf1+\frac{a+h}{m}u,
```

and similarly for $`b,v`$. In either basis the normalized internal jump matrix is

```math
\begin{pmatrix}m&h\\1&-m\end{pmatrix}
```

because it sends $`\mathbf1`$ to the mean plus the contrast and squares to the identity. Row sums and stationarity now give the cross blocks in the two bases as

```math
J_{AB}=\begin{pmatrix}C&-lh\\-k&X\end{pmatrix},
\qquad J_{BA}=\begin{pmatrix}C&-kh\\-l&Y\end{pmatrix}.
```

For instance, the first column of $`J_{AB}`$ supplies the remaining exit from $`A`$, and its first row supplies the remaining stationary inflow to $`B`$.

When $`h\ne0`$ the quantities $`X,Y`$ exchange. Indeed, a cross jump with zero or one internal jump before it gives two independent starting rows in the displayed basis. Zero or one internal jump after it gives two independent terminal columns. These four class words determine the cross matrix. When $`h=0`$ the following argument allows arbitrary changes of $`X,Y`$.

### Comparing opposite directions on each physical edge

Write $`X=x+dz`$ and $`Y=y+dw`$, with the second device using $`-d`$. In the following formulas $`u,v`$ denote the contrast values at the two states of one cross edge. Divide each ordered rate by the destination weight. The two results are $`A_0+dD`$ and $`B_0+dE`$, where

```math
\begin{aligned}
A_0&=C-u-hv/b+xuv/b,\\
B_0&=C-v-hu/a+yuv/a,\\
D&=-u+hv/b+zuv/b,\\
E&=v-hu/a+wuv/a.
\end{aligned}
```

These expressions follow by expanding each cross matrix in the two weighted bases. For example the dual row to the second contrast on $`B`$ has entries $`p_j v_j/b`$.

The calibrated ratio on each edge requires $`A_0 E=B_0 D`$ at all four combinations of $`u,v`$. The midpoints $`A_0,B_0`$ are positive, so $`D,E`$ have matching signs, including zeros. Reduce $`A_0E-B_0D`$ using the pointwise square identities. Each coefficient of $`1,u,v,uv`$ must vanish.

**When the observation rows span.** For $`h\ne0`$, the exchange gives $`y=x,w=-z`$. The constant coefficient gives $`xz=0`$. The next two coefficients, multiplied by $`a,b`$ respectively, then give

```math
\begin{aligned}
(a-h)(C+x)+(a+h)z&=0,\\
(b-h)(C+x)+(b+h)z&=0.
\end{aligned}
```

If $`a=b`$, monotonicity of $`r+1/r`$ above one gives $`r=s`$, and equal means give identical ordered weights. The change is then the literal permutation exchanging the two pairs. It reverses edge $`13`$ on tied weights, impossible.

Hence $`a\ne b`$, giving $`x=-C`$ and $`z=0`$. The last coefficient is now $`2(C+m)(h^2-ab)/(mab)`$, so $`ab=h^2`$. If $`h\lt0`$, we get $`D=(h/b)E`$, contradicting the matching signs since $`D=-u+hv/b`$ cannot vanish on all four combinations. If $`h\gt0`$, each full generator in these coordinates is self-adjoint for the positive diagonal metric $`\mathrm{diag}(1,h,1,h)`$. This follows from the displayed blocks and $`X=Y`$. Both spectra are real.

**When the observation rows are dependent.** For $`h=0`$, the constant and two linear coefficients give

```math
wx=yz,\qquad z=-C-x,\qquad w=C+y.
```

Divide $`D,E`$ by $`uv`$ and multiply by the respective positive variances $`b,a`$. The resulting expressions $`z-b/v`$ and $`w+a/u`$ have matching signs for every combination. Each takes two distinct values independently, so all four values have one strict sign. Both contrasts straddle zero, hence $`z,w`$ share that sign.

Substitution gives $`C(z-w)=2wz`$, so $`z\gt w`$. If both are positive, $`C\gt2w`$. If both are negative, $`C\gt-2z`$. Either way $`x\lt-|z|`$ and $`y\lt-|w|`$. Thus both devices have $`X,Y\lt0`$. Group the means first and then the contrasts. The generator is block lower triangular with diagonal blocks

```math
\begin{pmatrix}-C&C\\C&-C\end{pmatrix},
\qquad
\begin{pmatrix}-C-2k&X\\Y&-C-2l\end{pmatrix}.
```

Both blocks have real spectrum, the second because $`XY\gt0`$.

In both real-spectrum branches the principal matrix logarithm of the common population channel, divided by the lag, recovers each generator. This holds for repeated real eigenvalues as well, by analytic composition on Jordan blocks. The two generators would be equal, contradicting the exchange of different exit rates. This completes the proof.
