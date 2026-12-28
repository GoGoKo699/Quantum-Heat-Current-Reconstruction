# A change of singleton cannot hide a conjugate pair

[Back to the triple and singleton](triple.md)

Work in the row convention of the [triple analysis](triple.md). The singleton exit is $`\mu`$, the triple exit is $`\lambda`$, and $`\mu\ne\lambda`$. Suppose the singleton moves between levels 0 and 1, with equal stationary mass $`q=p_0=p_1`$. We rule out distinct generators with a common sampled matrix when their common singleton return resolvent has reduced denominator of degree at most two.

At least one generator must have a nonreal pair. Otherwise the principal logarithm fixes both real-spectrum generators. The return resolvent has a pole at zero, so the nonreal pair must cancel by conjugacy. We use the [cancellation argument](triple.md) for this device. Its column of rates from the triple to the singleton is constant either in the forward generator or in the stationary time reversal. The latter possibility is equivalent to the row of rates out of the singleton being proportional to the stationary weights on the triple.

## Which direction has a constant column?

When the column is constant, its common value is $`s=\mu q/(1-q)`$ by balance. The triple jump matrix has constant row sum $`t=\lambda-s\gt0`$. After dividing by $`t`$ the matrix has form

```math
L=\begin{pmatrix}
0&\alpha&1-\alpha\\
x&0&1-x\\
y&1-y&0
\end{pmatrix}.
```

Its two non-Perron eigenvalues are nonreal exactly when

```math
\alpha x+(1-\alpha)y+(1-x)(1-y)\lt3/4.
```

This follows from their sum $`-1`$ and the trace of $`L^2`$. Interchange the last two labels to take $`y\ge x`$. For $`y=x`$ the left side is $`1-x+x^2\ge3/4`$. For $`y\gt x`$ it decreases in $`\alpha`$. At $`\alpha=x`$ and $`\alpha=1-y`$ its values are respectively $`1-x+x^2`$ and $`1-y+y^2`$. Consequently a nonreal pair requires

```math
y\gt x,\qquad \alpha\gt x,\qquad 1-\alpha\lt y .
```

The larger rates would form a strict directed cycle. The forward rates point down in energy, so the constant column must occur in the stationary reversal. Its triple matrix indeed has a nonreal pair, since the two-class chain has real spectrum and the other two eigenvalues of the generator are the non-Perron eigenvalues of $`tL-\lambda I`$. This decomposition follows by taking the quotient by columns constant on each class.

## The visible decay must also collide

Write $`Q`$ for the forward generator of the device with the canceled pair and $`j`$ for its singleton. The constant incoming column in reversal gives the forward left eigenrow

```math
(e_j^{\mathsf T}-p)Q=-(\mu+s)(e_j^{\mathsf T}-p).
```

The singleton return probability is $`q+(1-q)e^{-(\mu+s)r}`$ at time $`r`$. In particular the nonzero pole is present.

If the sampled eigenvalue from this decay were simple, the partner generator would preserve the same real left eigenline by commutation with the sampled matrix. The scalar exponential fixes the same eigenvalue $`-(\mu+s)`$ on that line. Because $`p`$ is stationary in both devices, the partner's exit at $`j`$ would be $`(\mu+s)(1-q)=\mu`$. This contradicts the change of singleton.

Thus the visible decay coincides after sampling with both members of the conjugate pair. The sampled matrix acts as a scalar on $`\ker p`$, since the generator with the nonreal pair has distinct eigenvalues. A real-spectrum partner would be the principal logarithm divided by the lag, of the form $`-(\mu+s)(I-\mathbf 1p)`$. Its exits at levels 0 and 1 would be equal, also impossible. This excludes repeated real roots without making any diagonalizability assumption about a triple submatrix.

Both devices therefore have a canceled nonreal pair and both have a constant incoming column in reversal. The nonreal pair has real part $`-\lambda-t/2`$ since the non-Perron eigenvalues of $`L`$ sum to $`-1`$. Equality of sampled moduli gives

```math
\mu+s=\lambda+t/2,\qquad
\mu=3t/2,\qquad
w=\frac{s}{t}=\frac{3q}{2(1-q)} .
```

## Compare the two reversed chains

Set $`u=p_2/q`$ and $`v=p_3/q`$. In the stationary reversal the ordered edge ratio is

```math
\frac{Q^*_{ij}}{Q^*_{ji}}
=\left(\frac{p_j}{p_i}\right)^2\frac{Q_{ji}}{Q_{ij}}.
```

It is therefore common to the devices. Choose the order of levels 0 and 1 so the reversed ratio on 01 is $`R\gt1`$. This strict choice is possible by the equal weights and distinct energies. Choose the order of 2 and 3 so the reversed ratio on 23 is $`C\gt1`$. Equality on 23 was excluded by the strict cycle condition above.

Index the two devices by the tied level $`i\in\{0,1\}`$ **inside** the triple. Its singleton is the other tied level $`j=1-i`$. Use the order $`(i,2,3)`$ for its normalized triple matrix $`L_i`$ and denote its entries by $`\alpha_i,x_i,y_i`$ as above. Put

```math
\begin{aligned}
R_0&=R,& R_1&=1/R,\\
A_i&=\alpha_i/x_i\gt1,&
B_i&=(1-\alpha_i)/y_i\lt1,\\
1-x_i&=C(1-y_i),&
A_i x_i+B_i y_i&=1 .
\end{aligned}
```

Here $`R_i`$ is the reversed ratio from $`i`$ to $`j`$. The ratios $`A_i,B_i`$ are from $`i`$ to 2 and 3. In the device with singleton $`i`$ these ratios fix its outgoing rates as $`sA_i,sB_i`$, since the incoming rates are $`s`$. The rate to the other tied level is $`sR_i`$. The singleton row sum consequently gives

```math
A_i+B_i+R_i=\mu/s=1+u+v .
```

In the device with $`i`$ **inside** the triple, balance at $`i`$ gives

```math
u x_i+v y_i=1+w-w/R_i .
```

Since $`x_i=1-C+Cy_i`$, the left side increases strictly with $`y_i`$. Thus $`y_0\gt y_1`$ and $`x_0\gt x_1`$.

Define $`F_i=A_i-u`$ and $`G_i=B_i-v`$. Their sum is $`1-R_i`$ and their weighted sum $`x_{i} F_i+y_{i} G_i`$ is $`w/R_i-w`$. Solving gives

```math
F_i=\frac{(R_i-1)(w/R_i-y_i)}{y_i-x_i},
\qquad
G_i=\frac{(R_i-1)(x_i-w/R_i)}{y_i-x_i}.
```

Both $`F_i`$ cannot be positive, since this would require $`y_0\lt w/R\lt wR\lt y_1`$. Likewise both $`G_i`$ cannot be negative. As $`A_i\gt1`$ and $`B_i\lt1`$, we have $`u\gt1`$ and $`v\lt1`$. In particular

```math
Cu-v\gt0,\qquad
0\lt w=\frac{3}{2(1+u+v)}\lt1 .
```

## Balance gives a contradiction

Still using device $`i`$ with singleton $`j`$, balance at 2 and 3 gives

```math
\begin{aligned}
(1+w)u&=wA_j+\alpha_i+v(1-y_i),\\
(1+w)v&=wB_j+1-\alpha_i+u(1-x_i).
\end{aligned}
```

The subscript $`j`$ matters here because the incoming rates from the singleton use its own two ratios. Subtracting and regrouping the terms in each equation gives

```math
0\lt(Cu-v)(1-y_i)
=w F_j+x_i F_i
=-w G_j-y_i G_i .
```

Hence exactly one $`F_i`$ is positive. If $`F_0\gt0`$, then $`y_0\lt w/R`$, which implies $`F_1\lt0`$. Using $`y_i-x_i=(C-1)(1-y_i)`$ gives

```math
\frac{F_0}{|F_1|}
=\frac{w-Ry_0}{wR-y_1}\frac{1-y_1}{1-y_0}
\lt1 .
```

The last inequality uses $`y_0\gt y_1`$ and the strict decrease of $`(w-y)/(1-y)`$ for $`w\lt1`$. But $`x_0\lt y_0\lt w`$, so $`wF_1+x_{0} F_0\lt0`$, a contradiction.

We must have $`F_1\gt0`$, whence $`y_0\gt y_1\gt wR`$ and $`F_0\lt0`$. Now

```math
\frac{|F_0|}{F_1}
=\frac{Ry_0-w}{y_1-wR}\frac{1-y_1}{1-y_0}
\gt1 .
```

The positive sum $`wF_0+x_{1} F_1`$ forces $`x_1\gt w`$. Consequently $`x_0\gt x_1\gt w`$, so $`G_0\gt0`$. The inequality $`wG_1+y_{0} G_0\lt0`$ then requires $`G_1\lt0`$. Using $`y_i-x_i=(1-1/C)(1-x_i)`$ gives

```math
\frac{G_0}{|G_1|}
=\frac{Rx_0-w}{x_1-wR}\frac{1-x_1}{1-x_0}
\gt1 .
```

Since $`y_0\gt w`$, the same sum $`wG_1+y_{0} G_0`$ is strictly positive. This final contradiction excludes a change of singleton whenever the conjugate modes are hidden from the return experiment.
