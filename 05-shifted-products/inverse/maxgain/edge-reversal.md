# The largest pair score can go from 2 to 5 and back

Use normalized coordinates, $f_c(v)=\lfloor(1-c)v+c\rfloor$,
$\delta=c/(1-c)$, $a_i=i+(i-1)\delta$, $`Q_i=\sqrt{a_i}`$ and $q=Q_2$.
For a fixed target minimize total mass subject to scoring **at least**
that many points. Ignore permutations and zero coordinates.

Define a sequence of neighboring targets by

```math
Y+X\sqrt2=(1+3\sqrt2)(3+2\sqrt2)^s,\qquad
k=(Y+1)/2,\quad n=(X+1)/2,\quad M_j=C(k)+j\quad(j=1,2).
```

Here $C(k)=k(k-1)/2$. Both coefficients are odd, and
$Y^2-2X^2=-17$ gives $M_2=n(n-1)$. We take $s\ge65$, so $`k>10^{49}`$.

**Theorem.** The largest pair score of the unique minimizing vector
has the following values. Superscripts in square brackets denote repetition.

| Shift $c$ | Target $M_1$ | Target $M_2$ |
|---|---:|---:|
| $2.4/k$ | 2 | 2 |
| $2.7/k$ | 5 | 2 |
| $3.2/k$ | 5 | 5 |
| $1/50$ | 2 | 3 |

The first row has the same optimizer for both targets. It overshoots
$M_1$ by one point. In the second row, asking for that extra point
**reduces** the number of positive coordinates from $k-2$ to $n+1$,
a proportionate decrease tending to $1-1/\sqrt2$. The main label
still moves from 2 to 1. It is the strongest edge that reverses direction.

More precisely, on $2.4\le kc\le3.2$ the only possible minimizers are

```math
\begin{aligned}
P&=(q^{[n-1]},(1/q)^{[2]}),\\
F_1&=(1^{[k-5]},Q_5,Q_5,a_3/Q_5),\\
F_2&=(1^{[k-8]},Q_5^{[4]}).
\end{aligned}
```

For target $M_j$ use $P$ until its cost equals that of $F_j$, then
$F_j$. At the crossing both and only these two vectors minimize.
Write

```math
U_1=2Q_5+a_3/Q_5-5,\qquad U_2=4Q_5-8,\qquad
\lambda_j=4\left(U_j(0)-\frac{\sqrt2-1}{2}\right).
```

The two crossings are strictly bracketed by the respective shifts
$\lambda_j/k\pm100/k^2$. The constants $`\lambda_1,\lambda_2`$ are
approximately $2.42668,2.94866$. For example at $s=65$,

```math
k=75566480635251366983042519029576325074459870075016 .
```

At either target the two bracketing shifts differ by less than
$3.51\cdot10^{-98}$, yet every optimizer changes its highest score
from 2 to 5.

## Proof that all minimizers are covered

Take any minimizer at shift $2.4\le kc\le3.2$, with score $B\ge M_j$
and mass $T$. Both displayed candidates for its target are feasible, so

```math
k\lt T\le\min\{T_P,k+U_j\},\qquad T_P=(n-1)q+2/q=nq-\delta/q .
```

For the strict lower bound one can use $2B\le T(T-1)$ from the
[sampling inequality](../seven-rows.md). The vector minimizes the cost
of its own edge demands, hence has the tight-edge multipliers used in
the [finite concentration theorem](../scaling/finite-concentration.md).
That theorem applies at budget $T$ with $\epsilon=10^{-11}$. Indeed its
baseline comparison for row 2 follows from $`2T/q<2n`$ and
$`H_2(2n-1)=(n-1)^2<M_1`$. For $d=3,5,6,7$, putting $`X_d=dT/Q_d`$ gives

```math
\frac{X_d}{\sqrt d}\le T\bigl(1-c(1-1/d)/2\bigr)
\le k+0.2,\qquad
H_d(\lfloor X_d\rfloor)\le\tfrac12(X_d/\sqrt d-\sqrt d/2)^2\lt C(k).
```

The theorem excludes all nonintegral rows except 2, since
$`(3-\sqrt d)/(1-1/d)+200\epsilon<2.4`$ for $d\ge3$.

**Integer groups.** Apply the estimates of the
[integer argument](integer-catalogue.md), with exceptional mass
at most $10^{-9}k$. Here we detail why ties are covered as well.
Only $`B>C(k)`$ and the multipliers are needed for the following steps.

* If the group near 2 has mass at most $0.01k$, Section 2 forces
  $`\sum_i f_c(y_i)=k`$. The total error is therefore at most $U_j$.
  The [first](../plusone/first-jump.md) and
  [second](two-point-bound.md) jump equality cases force $F_j$.
* In the mixed case, the median estimate in Section 2 forces $r=0$
  and an ordinary tail with gain at least $j$ and error at most
  $T-k-0.99U$, where $`U>0.002ck`$. The transfer there supplies a shifted
  witness at error at most $`U_j-0.99U+9\delta<U_j`$, impossible.
* In the remaining case Section 3 forces $M=2k+1$ in its notation
  and $`2T>M+0.73ck`$, contradicting $`T<k+1`$.

**Row 2.** Let $N$ count all exact copies of $q$. We have
$(1-10^{-8})k/\sqrt2\le N\le n$. For the other entries put
$`t_i=q y_i`$, $`b_i=f_c(t_i)`$, $`e_i=t_i-b_i`$, $E=\sum e_i$.
Keeping the diagonal and the mutual losses of the $N$ copies, as
well as their losses to all other entries, gives

```math
2N+N^2\delta+2NE\le T^2-2B
\le 2n+n^2\delta+2 .
```

Thus $`E<10^{-6}`$ since $`n<k/\sqrt2+1`$ and $`\delta<4/k`$.
By the [small-error splitting argument](../stability/quantitative-tails.md#2-small-error-and-the-stable-range),
replacing each remaining entry of label $b$ by $\lfloor b/2\rfloor$
copies of $q$ and $b\bmod2$ copies of $1/q$ cannot decrease the score.
For $b\ge3$ this strictly reduces its mass since
$`b+\lfloor b/2\rfloor\delta<a_b`$. A positive entry of label zero
also saves mass, and equality for labels 1 and 2 requires the exact
values $1/q$ and $q$. Thus every minimizer in this case is a pair list.

For $r$ copies of $q$ and $\ell$ reciprocals put $w=2r+\ell$.
The mixed edges score one, so $4B=(w-1)^2-(\ell-1)^2$.
The low diagonal and low pair losses give $`\ell^2/q^2\le T^2-2B<3k+1`$.
The cost bound implies $w-c\ell/(2-c)\le2n$, hence $w\le2n$ by
integrality. If $`w<2n`$ then $`B\le(n-1)^2<M_1`$.
At $w=2n$ we have $B=M_2+\ell(2-\ell)/4$. Only $\ell=0,2$ qualify,
and $\ell=2$ is strictly cheaper. This proves uniqueness of $P$ within
this case.

## Crossings and the return

The derivative of $T_P$ is
$`(n-1-2/q^2)/(2q(1-c)^2)>k/5`$, while $`0<U_j'<4`$ on this interval.
Furthermore

```math
\left|T_P-k-\frac{\sqrt2-1}{2}-\frac{kc}{4}\right|\lt 10/k .
```

Indeed $`n\sqrt2-k=(\sqrt2-1)/2+17/[2(\sqrt2 X+Y)]`$,
$`q-\sqrt2=\delta/(q+\sqrt2)<1.2/k`$ and $`\delta-c<11/k^2`$.
Together with $`|U_j(c)-U_j(0)|<13/k`$ these bounds prove the claimed
brackets and strict ordering of crossings.

Finally at $c=1/50$ the two jump costs are $2q-2$ and $2q+a_3/q-4$,
both below one. At the first budget reaching either target, every
minimizer has the maximum score there by the
[explicit stability theorem](explicit-stability.md), since each jump
is a single point. Section 2 of its proof excludes a deficit of integer
parts for every such minimizer, so the jump equality cases again apply.
The unique lists are $k-2$ ones with $(q,q)$ and $k-4$ ones with
$(q,q,a_3/q)$, respectively. Their largest pair scores are 2 and 3.
