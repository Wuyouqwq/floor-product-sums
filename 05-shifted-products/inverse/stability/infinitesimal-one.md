# Rational ordinary minima under a positive shift

Let $T_c(M)$ be the minimum normalized sum at score **at least** $M$,
using $f_c(v)=\lfloor(1-c)v+c\rfloor$ and thresholds
$a_i=(i-c)/(1-c)$, $`0\le c<1`$. Write $g(M)=T_0(M)$ and
$M=C(k)+j$, where $C(k)=\binom k2$ and $1\le j\le k$.
Ignore zeros and permutations.

**Proposition.** Fix $M\ge381$ with $g(M)$ rational.

* If $g(M)$ is integral, $T_c(M)=k+1$ for every shift. For every
  $`c>0`$ the unique minimizer is $k+1$ ones, scoring $C(k+1)$.
* Otherwise $`j\in\{1,2\}`$ and $g(M)=k+1/2+j/6$. For all sufficiently
  small $`c>0`$ the unique minimizer is
  $`\displaystyle (Q^{[n]},h^{[b]},(1/h)^{[j]}),\qquad Q=\sqrt{a_4},\quad h=a_3/Q,\quad b=\begin{cases}j+1& k\text{ odd},\\ j+3& k\text{ even},\end{cases} \qquad n=(2k+1-3b-j)/4.`$
  It scores exactly $M$. This gives the two row-4 choices of the
  [two-multiplicity cover](../sharp/two-multiplicities.md).

## Integer cost

The integer-cost assertion holds without the restriction $M\ge381$.

The [sampling bound](../finite-method.md) gives $`k<g(M)\le k+1`$.
Since $f_c(v)\le\lfloor v\rfloor$ for $v\ge0$ and $f_c(1)=1$,
we have $g(M)\le T_c(M)\le k+1$. This proves the value.

For uniqueness put $N=k+1$ and take any minimizer at $`c>0`$.
Use its actual pair scores as ordinary demands. Every demand $m\ge2$
has strict slack since $`a_m>m`$. Multiply all entries above one by $t$
and divide all entries below one by $t$, leaving ones fixed. Every
tight positive ordinary demand has product one and stays tight. Thus
both directions near $t=1$ are ordinary feasible. Minimality at zero
forces the masses above and below one to be equal.

If there are $s$ ones and $`R=N-s>0`$, each of these masses is $`R/2>1`$,
so $R$ is an integer at least three. Each one earns at most
$\lfloor R/2\rfloor$ against the nonunit entries. Among nonunits,
only high-high and high-low pairs score, contributing at most
$(R/2)^2/2+(R/2)^2$. Thus the total score is at most
```math
C(s)+s\lfloor R/2\rfloor+3R^2/8.
```
Subtracting this bound from $C(N-1)$ gives at least
$`s+R^2/8-3R/2+1=N-23/2+(R-10)^2/8>0`$ for $N\ge12$,
contradicting $`M>C(N-1)`$.

For $N\le11$ there are fewer than $R/2$ high entries. Cauchy–Schwarz
on their squares improves the last term of the score bound to
```math
\frac{R^2}{8}\left(3-\frac1{\lfloor(R-1)/2\rfloor}\right).
```
For $N=2$ there is no $R\ge3$. Substituting $3\le R\le N$ gives the
following integer upper bounds, all strictly below the first target
of the corresponding [ordinary plateau](../../../04-computations/exact-results-through-381.md).

| $N$ | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Bound with nonunits | 2 | 4 | 7 | 11 | 16 | 21 | 27 | 34 | 42 |
| First target with $g(M)=N$ | 3 | 5 | 10 | 13 | 19 | 26 | 32 | 43 | 52 |

## Nonintegral rational cost

In the [ordinary formula](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
the only nonintegral rational costs in $(k,k+1)$ are $k+2/3,k+5/6$,
scoring $C(k)+1,C(k)+2$ respectively. The cheaper construction is
available for both parities since $k\ge28$. Hence $j$ is as stated
and $`g(M+1)>g(M)`$. By the
[ordinary endpoint classification](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md)
the only optimizers are the displayed vector at zero and, for $j=2$,
its variant merging the two lows into one $4/3$.

For every shift the displayed vector retains all its pair scores.
Indeed $Qh=a_3$, $`1<Q/h<2`$, $`a_2<h^2<a_3`$ and $h(1/h)=1$.
Its sum tends to $g(M)$. Among the finitely many
[demand records](../finite-method.md) of total $M$, any with ordinary
minimum above $g(M)$ is therefore excluded for sufficiently small $c$.
Every remaining record coincides with the full score graph of an
ordinary optimizer, since the endpoint precludes any excess score.

Here is a lower bound on those graphs valid for **every** $`0<c<1`$.
Write $p,t$ for the mean values in the groups of $n$ mains and $b$
highs, and $L$ for the sum of the lows. Pairwise AM–GM on the mains
and averaging the cross demands give
```math
p\ge Q,\qquad pt\ge Qh,\qquad tL\ge j.
```
The last inequality is strict for the merged low since $`a_2>2`$.
Put $`A=b-j/h^2>0`$. By the tangent inequality for $1/t$ and
$p/Q+t/h\ge2$,
```math
np+bt+L-(nQ+bh+j/h)
\ \ge\ n(p-Q)+A(t-h)
\ \ge\ (n-Ah/Q)(p-Q)\ \ge\ 0 .
```
Indeed $`n\ge10>b`$ and $`h<Q`$. Equality requires $p=Q$, $t=h$,
and $L=j/h$. Equality in the main-pair bound forces all mains to
equal $Q$. Their individual demands then force every high to equal
$h$, and the high-low demands force every low to equal $1/h$.
