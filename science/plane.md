# A moving singleton requires a scalar sampled decay

[The triple case](triple.md) uses row generators. The common repeated exit
is one. The exceptional exit $`\mu\ne 1`$ moves from state 0 to state 1,
and the common stationary row $`p`$ satisfies $`p_0=p_1`$. Suppose two
candidates have different currents, the same sampled population matrix
and the same stationary counts. We use three consequences of the triple
analysis. The rate $`u=q_{23}`$ must change, $`q_{01}+q_{10}`$ strictly
increases with $`u`$, and the return probability at state 0 for the first
candidate agrees at every time with that at state 1 for the second.

**Claim.** The sampled population matrix acts as a scalar on the
three-dimensional space $`\ker p`$.

## What a two-dimensional collision would imply

Write $`Q,Q'`$ for the generators and put $`U=(Q+Q')/2`$. Choose
$`D=Q-Q'`$ or its negative so that $`D_{23}\gt 0`$. On each edge the two
rates have a fixed positive ratio. Hence the two directions of $`D`$
have matching signs and vanish together. In particular

```math
\mathrm{tr}(D^2)=\sum_i D_{ii}^2+2\sum_{i\lt j}D_{ij}D_{ji}\gt 0.
```

The generators cannot commute. Otherwise the exponential of $`D`$ times
the common lag would be the identity, forcing purely imaginary or zero
eigenvalues and a nonpositive trace of the square. Each generator
commutes with the sampled matrix. If its restriction to $`\ker p`$ has
simple spectrum, the two generators are simultaneously diagonal there
over the complex numbers, and both kill the constant column, a
contradiction.

At least one generator has a nonreal pair. If both had real spectra,
the principal logarithm of the common sample divided by the lag would
recover both, including any Jordan blocks. A generator with a nonreal
pair has three distinct eigenvalues on $`\ker p`$, so its exponential
is diagonalizable. A nonscalar sample with a repeated eigenvalue must
therefore have a real two-dimensional eigenspace and a separate real
line on that space. On the line both generators have the same real
logarithm per unit time. On the plane their traces agree by the
determinant of the exponential. Neither generator can be scalar on the
plane, since then they would commute. Each thus has a nonreal conjugate
pair there. Indeed a real spectrum on this plane would give the scalar
principal logarithm.

Let $`\Pi`$ be the projection onto the plane along the line and the
stationary direction. The difference vanishes on those other directions
and is traceless on the plane. Cayley–Hamilton gives

```math
D^2=\tfrac12\mathrm{tr}(D^2)\Pi.
```

Both $`\Pi_{00}`$ and $`\Pi_{11}`$ are positive because the corresponding
diagonals of $`D^2`$ each include $`(\mu-1)^2`$ and only nonnegative
additional terms. The return probability at either of these states
contains the plane's damped cosine with coefficient $`\Pi_{ii}`$. This
follows by exponentiating the plane restriction after subtracting half
its trace. Thus equality of the two singleton returns forces the same
positive angular frequency, by linear independence of exponentials.
It follows that $`\mathrm{tr}(Q^2)=\mathrm{tr}((Q')^2)`$ and
$`\mathrm{tr}(UD)=0`$. On the plane two traceless matrices have
anticommutator equal to the trace of their product times the identity.
Apply this identity to $`D`$ and the traceless part of $`U`$ to get

```math
UD+DU=\gamma D
```

on the full space, where $`\gamma`$ is the trace of $`U`$ on the plane.

## A sign conflict on two triangles

The rank of $`D`$ is two. Its diagonal entries at 2 and 3 are zero,
and those at 0 and 1 are nonzero and opposite. For $`i=0,1`$, the
vanishing principal minor on $`i,2,3`$ gives

```math
D_{i2}D_{23}D_{3i}+D_{i3}D_{32}D_{2i}=D_{ii}D_{23}D_{32}.
```

The two terms on the left have matching signs. All four edges joining
$`\{0,1\}`$ to $`\{2,3\}`$ are consequently nonzero in $`D`$, and the
triangle products on 023 and 123 have opposite signs. The edge 01 also
has both entries positive by the strict increase stated above.

For every physical edge define $`\lambda_{ij}=U_{ij}/D_{ij}`$. This is
nonzero, symmetric in $`i,j`$ and has the sign of $`D_{ij}`$. To see the
additional restriction imposed by the anticommutator, view the four
states as vertices of a tetrahedron. Index each face by its missing
state. Orient faces 0 through 3 respectively as 123, 032, 013 and 021,
so a shared edge has opposite orientations in the two faces. On a face
$`f`$ oriented $`ijk`$, put

```math
x_f=D_{ij}D_{jk}D_{ki}-D_{ji}D_{kj}D_{ik}.
```

Write $`L_{fg}=\lambda_{ij}`$ when faces $`f,g`$ share physical edge
$`ij`$. Set $`y_f=x_f\sum_{g\ne f}L_{fg}`$. Then

```math
y_f-y_g=L_{fg}(x_f-x_g).
```

Indeed multiply the $`ij`$ entry of the anticommutator equation by
$`D_{ji}`$, and subtract the $`ji`$ entry multiplied by $`D_{ij}`$.
The diagonal terms and the right side cancel. The two other vertices
contribute the two oriented differences of products, each weighted by
the sum of the two edge ratios other than $`\lambda_{ij}`$ on its face,
with opposite signs. This gives the displayed relation.

The sign of the triangle product on face $`f`$ is the sign of
$`\prod_{g\ne f}L_{fg}`$. In particular the products for faces 0 and 1
must have opposite signs. The following cases show why that cannot occur.

## Four values, including coincidences and zeros

**Four distinct values.** Interpolate $`y_f=Y(x_f)`$ by a polynomial of
degree at most three. The edge labels are its divided differences, so

```math
Y(x_f)=x_f\sum_{g\ne f}\frac{Y(x_f)-Y(x_g)}{x_f-x_g}.
```

Let $`e_1,e_2`$ be the first two elementary symmetric sums of the four
values. For $`Y(t)=A+Bt+Ct^2+Kt^3`$, the sum of divided differences
at $`t=x_f`$ equals
$`3B+C(2t+e_1)+K(t^2+e_1t+e_1^2-2e_2)`$.
Matching the two cubics at four distinct points gives
$`Y(t)=K(t^3-e_1t^2+e_2t)`$. Hence $`L_{fg}=K x_h x_k`$ for the two
remaining faces $`h,k`$. A zero value would force a zero label. Otherwise
all four incident products have the sign of $`K`$.

**Three distinct values.** Name the values $`A,A,B,C`$. The equal pair
has equal $`y`$ values. Write $`d`$ for its internal label, $`b,c`$ for
its common labels to the faces with values $`B,C`$ respectively, and
$`z`$ for the label between those last two faces. The equations are

```math
A(d+c)=B(b+z),\qquad A(d+b)=C(c+z),\qquad Bb=Cc.
```

Neither $`B`$ nor $`C`$ can be zero. Subtraction gives
$`A(c-b)=(B-C)z`$, so $`A`$ is nonzero too. Now $`z=Ab/C`$ and
$`d=Bb/A`$, whence $`dz=bc`$. The incident products $`dbc,b^2z,c^2z`$
all have the same sign.

**Three equal values.** The three labels to the lone face are equal,
say to $`z`$. If the repeated value is zero, the equation at the lone
nonzero face gives $`2z=0`$. Otherwise equal $`y`$ values imply equal
incident sums there, so the three internal labels agree, say at $`d`$.
The products $`zd^2`$ and $`z^3`$ have the same sign.

**Two equal pairs.** All four labels between the two groups are equal.
Faces 0 and 1 must be in different groups since members of one group
have identical incident products. Thus faces 2 and 3 also split. The
label between faces 0 and 1 is $`\lambda_{23}\gt 0`$, so all cross labels
are positive. Taking the complementary pair of vertices preserves this
crossing property. Hence in the physical graph each vertex has two
positive cross entries of $`D`$. Its row sums at vertices 2 and 3 force
the remaining within-group entries negative. As 2 and 3 are in different
groups, both internal labels are negative. All incident products are
then negative.

**All equal.** For a common nonzero value, the four incident sums agree.
Adding the sums at one pair and subtracting the sums at the other shows
that opposite labels agree. Each incident product is then the same.
If all values are zero, the forward and reverse products agree on every
triangle. Since the ratios of $`D`$ agree with those of $`Q`$, all
triangle affinities of $`Q`$ vanish. Ratios along edges from vertex 0
then give a detailed-balance distribution on the complete graph. By
uniqueness it is $`p`$, contradicting $`p_0=p_1`$ and the nonunit
thermal ratio on 01.

This exhausts the possibilities, ruling out the two-dimensional
collision. Any remaining moving-singleton ambiguity must have a single
sampled eigenvalue on the entire decaying subspace.
