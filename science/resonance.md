# Four levels can hide a heat current

[Overview](../README.md) · [Model](model.md) · [Reconstruction](reconstruction.md) · [Precision](precision.md)

**Theorem.** In the [assigned-bath model](model.md), dimension four suffices for two primitive devices with the same Hamiltonian, bath temperatures and frequency assignments to give exactly the same full channel at one positive lag and different steady hot-bath currents. The construction allows unknown diagonal dephasing. In dimension at most three the steady currents are identifiable at every positive lag.

The idea is to make two population modes complete a rotation while all three decaying modes contract by the same factor. At the end of a period only the stationary distribution and this factor remain visible. We must change the current without changing either of them or the rotation period. A count of free parameters alone cannot guarantee that.

## Why three levels are insufficient

With at most two distinct energies, at most one bath exchanges nonzero energy. Its steady current vanishes by energy conservation, including when an energy is degenerate.

For three distinct energies the population generator $`Q`$ is a classical rate matrix in the column convention. In this proof the entry $`Q_{ij}`$ gives the rate from $`j`$ to $`i`$ for $`i\ne j`$. Even for repeated gaps, the diagonal sector is invariant and the rate ratio on each pair is fixed. Indeed, for a fixed gap and source level there is at most one destination. Cross terms between different transitions vanish on a diagonal input. Zero-frequency terms and the commuting coherent term do not change populations.

The sampled population map $`P=e^{\tau Q}`$ determines its unique stationary probability vector $`p`$ and $`\mathrm{Tr}\,Q=\log(\det P)/\tau`$. Orient the three edges cyclically. Each stationary edge flux is its unknown nonnegative strength times a **known** coefficient, since $`p`$ and both directional rates per unit strength are known. Use the prescribed ratio even on a possibly absent edge. Stationarity forces all three oriented fluxes to agree.

- If one coefficient vanishes, all three fluxes vanish and so do all currents.
- Otherwise a nonzero common flux fixes the strengths up to one scale. Its sign is fixed by positivity, and the trace fixes the scale since the total exit rate is positive. A zero common flux would turn off all edges, contradicting primitivity.

This argument identifies the currents even if the sampled eigenvalues coincide.

## A family with fixed thermal ratios

Take the four energies $`E=(0,1,3,7)^T`$ and $`H=\mathrm{diag}(E)`$. In edge order $`01,02,03,12,13,23`$ let $`b=(2,2,1,1,1,1)^T`$. The cold and hot inverse temperatures are $`2h`$ and $`h`$, with $`h\gt0`$ small. All six gaps are different. Let $`N`$ have columns $`e_i-e_j`$ for $`i\lt j`$, and write

```math
d=N^T E,\qquad z=\mathrm{diag}(b)d.
```

For a real edge vector $`x`$, use the positive off-diagonal rates

```math
\begin{aligned}
Q_{ij}&=(1+h x_{ij})e^{-h z_{ij}/2},\\
Q_{ji}&=(1+h x_{ij})e^{h z_{ij}/2}\quad(i\lt j).
\end{aligned}
```

Choose the diagonals for zero column sums. We use bounded $`x`$ and sufficiently small $`h`$, so all rates are strictly positive and the up/down ratios are exactly thermal. Define the oriented stationary flux and current into the system by

```math
\begin{aligned}
F_{ij}&=Q_{ij}p_j-Q_{ji}p_i,\\
J_{\mathrm{hot}}&=\sum_{b_e=1} d_e F_e .
\end{aligned}
```

Here $`Qp=NF`$. We first construct a reference rate matrix, then vary its six strengths at fixed $`p`$.

### Centering the decaying modes

Let $`u=(1,1,1,1)^T`$ and choose the orthonormal frame

```math
T=\tfrac12\begin{pmatrix}
1&1&1\\
1&-1&-1\\
-1&1&-1\\
-1&-1&1
\end{pmatrix}
```

of the invariant subspace $`u^\perp`$. At $`h=0`$, $`Q=-4TT^T`$. The matrix

```math
M(h,x)=T^T(Q+4I)T/h
```

extends analytically to zero. To see its structure, let $`U`$ be skew with $`U_{ij}=-z_{ij}/2`$ for $`i\lt j`$. Expanding the rates and the column sums gives

```math
\begin{aligned}
M(0,x)&=A+B+S(x),\\
B&=T^T\mathrm{diag}(Uu)T,\\
A&=T^TUT,\\
S(x)&=-T^TN\mathrm{diag}(x)N^TT .
\end{aligned}
```

The linear map $`S`$ is an isomorphism onto the symmetric three-by-three matrices. Indeed, the underlying weighted Laplacian kills $`u`$, so its compression determines the whole matrix, whose off-diagonal entries recover the six weights. Both spaces have dimension six.

Thus there is an analytic center $`x_0(h)`$ making $`M(h,x_0(h))`$ skew for all small $`h`$, by the implicit function theorem on its symmetric part. Direct substitution gives

```math
\begin{aligned}
x_0(0)&=(21,11,-2,2,-11,-21)^T/8,\\
A&=\tfrac14\begin{pmatrix}
0&2&-1\\
-2&0&-3\\
1&3&0
\end{pmatrix}.
\end{aligned}
```

Write $`Q_0=Q(h,x_0(h))`$ and let $`p=p(h)`$ be its normalized stationary distribution. It is analytic near zero since the zero eigenvalue is simple. The first-order correction follows by differentiating $`Q_0p=0`$ and using $`Uu=-Nz/2`$. It gives

```math
p=u/4-hNz/16+O(h^2).
```

### Keeping the stationary state and changing the heat

Set $`x=x_0(h)+y`$. In what follows $`p`$ always denotes the reference distribution. For the chosen $`p`$, the flux per unit strength on each edge is

```math
\begin{aligned}
G_{ij}&=e^{-h z_{ij}/2}p_j-e^{h z_{ij}/2}p_i\\
&=-h c_{ij}/4+O(h^2),\\
c&=(I-N^TN/4)z\\
&=(1,-5,4,2,-1,-3)^T/4 .
\end{aligned}
```

The change on edge $`ij`$ is exactly $`h y_{ij}G_{ij}`$. Consequently changes in flux from $`y`$ are of order $`h^2`$. The following five scalar constraints extend analytically to zero. Use the first three components of the vector constraint, since its entries sum to zero, and evaluate $`M`$ at the shifted point.

```math
\begin{gathered}
(Q-Q_0)p/h^2=0,\\
\mathrm{Tr}\,M=0,\qquad \det M=0 .
\end{gathered}
```

At $`(h,y)=(0,0)`$ their differentials in $`y`$, up to nonzero row factors, are the first five rows of the following six-row matrix. A superscript $`[2]`$ means entrywise squaring, and $`\mathbf 1_6`$ is the vector of six ones.

```math
\begin{aligned}
w&=(0,-3/2,1/2,1)^T,\\
D&=\begin{pmatrix}
(N\mathrm{diag}(c))_{\mathrm{first\ three\ rows}}\\
\mathbf 1_6^T\\
((N^Tw)^{[2]})^T\\
(c^{[2]})^T
\end{pmatrix}.
\end{aligned}
```

Indeed, the flux expansion yields the first three rows, and $`\mathrm{Tr}\,S(y)=-2\sum_e y_e`$. For the fifth row, $`A`$ has rank two with kernel spanned by $`T^Tw`$. Its adjugate is a nonzero multiple of $`T^Tww^TT`$, so the determinant differential is proportional to $`-\sum_e (N^Tw)_e^2 y_e`$.

The last row measures the heat change. On the limiting stationary slice $`N\mathrm{diag}(c)y=0`$, the hot current difference divided by $`h^2`$ extends to

```math
\begin{aligned}
-\tfrac14\sum_{b_e=1} d_e c_e y_e
&=\tfrac14\sum_e z_e c_e y_e\\
&=\tfrac14\sum_e c_e^2 y_e .
\end{aligned}
```

The first equality uses the hot indicator $`2-b_e`$ and stationarity. The second uses that $`z-c`$ lies in the range of $`N^T`$.

Direct rational arithmetic gives $`\det D=-441/64`$. For an explicit tangent, take

```math
\begin{aligned}
v&=(-357,35,133,-97,163,123)^T,\\
Dv&=(0,0,0,0,0,441/2)^T .
\end{aligned}
```

Hence the five constraints have an analytic local solution curve $`y(h,t)`$ for each small $`h`$, with $`y(h,0)=0`$ and $`\partial_t y(0,0)=v`$. This follows by appending a linear coordinate along $`v`$ to the five constraints. The derivative in $`t`$ of the scaled hot current difference at the origin is $`441/8`$. By continuity it stays positive locally.

### Matching the rotation period exactly

Along this curve put $`f(h,t)=-\mathrm{Tr}(M^2)/2`$. At $`h=0`$ the symmetric and skew parts are trace-orthogonal, so

```math
f(0,t)=7/8-\tfrac12\|S(y(0,t))\|_{\mathrm F}^2 .
```

Since $`S(v)\ne0`$, this function has a nondegenerate maximum at zero. Fix a positive value $`f`$ sufficiently close to and below $`7/8`$. At $`h=0`$ the equation $`f(0,t)=f`$ has two nearby roots on opposite sides of zero with nonzero derivatives. Both roots persist for small positive $`h`$ by the implicit function theorem. Their hot currents differ by strict monotonicity of the scaled current. The exact continued roots enforce the constraints beyond first order.

Denote the resulting generators by $`Q_+,Q_-`$. Trace and determinant zero force the characteristic polynomial of each $`M`$ to be $`\lambda(\lambda^2+f)`$. Thus, with $`\omega=h\sqrt f`$, each population generator has the four distinct eigenvalues

```math
0,\quad -4,\quad -4+i\omega,\quad -4-i\omega.
```

At $`\tau_*=2\pi/\omega`$ the rotation phases agree. With $`R=pu^T`$, both population maps equal

```math
e^{\tau_* Q_\pm}=R+e^{-4\tau_*}(I-R).
```

## Matching the entire quantum channel

Use the Hamiltonian $`H`$ and a separate jump $`\sqrt{Q_{ij}}\,|i\rangle\langle j|`$ for every ordered transition. Add diagonal jumps $`\sqrt{4+Q_{ii}}\,|i\rangle\langle i|`$. These zero-frequency rates are positive for small $`h`$ since $`Q_{ii}\to-3`$. They leave all populations and heat currents unchanged. The exit rate plus dephasing rate at each level is now four. Every off-diagonal matrix unit acquires the factor $`e^{-4\tau-i\tau(E_i-E_j)}`$ in both devices. Positivity of every population rate and decay of every coherence give primitivity.

Writing $`a=e^{-4\tau_*}`$, $`V=e^{-i\tau_* H}`$ and $`\rho_*=\mathrm{diag}(p)`$, the common channel is exactly

```math
X\mapsto aVXV^\dagger+(1-a)\mathrm{Tr}(X)\,\rho_* .
```

Its Choi matrix is positive definite because the replacement component has positive weight and $`p`$ has full support. Different dephasing strengths are allowed here. With dephasing fixed in advance, the individual exit rates could leave extra information in the coherences.

## Moving away from resonance

Fix the pair at a sufficiently small positive $`h`$. For $`\tau=\tau_*+s`$ the three decaying eigenvalues are $`e^{-4\tau}`$ times $`1,e^{i\omega s},e^{-i\omega s}`$. Thus for sufficiently small nonzero $`s`$ the population spectrum is simple with minimum separation proportional to $`|s|`$. Each eigenbasis can be held fixed. The derivative of the difference of the two maps on populations at the common lag is

```math
\begin{gathered}
\left.\frac{d}{d\tau}(e^{\tau Q_+}-e^{\tau Q_-})\right|_{\tau_*}\\
=a(Q_+-Q_-)\ne0,
\end{gathered}
```

using $`Q_\pm R=0`$. The coherence factors still agree, so in any fixed norm the full channel distance is also proportional to $`|s|`$.

Equivalently, hold the lag fixed at $`\tau_*`$ and multiply all dissipative rates of both devices by $`1+s/\tau_*`$. This leaves the Hamiltonian and thermal ratios unchanged, gives the same perturbed population maps and keeps the coherence factors equal across devices. The heat difference is multiplied by the same factor, so it stays bounded away from zero. These constants depend on the fixed pair. In particular $`a`$ can be extremely small. The [precision analysis](precision.md) uses this distinction between exact recovery and measurement cost.
