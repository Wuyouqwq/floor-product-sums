# The two length scales of common plateaus

Take the [maximal intervals](../common.md) $[L,J]$ of positive targets
with the same function $c\mapsto S_c(M)$ and put $W=J-L+1$.
There are two sizes to look for. One interval in each triangular
row has length of order $M^{1/2}$. Every other interval has length
$O(M^{1/4})$, with a sharp constant determined by **label 3**.

For a uniform random target through $X$, about **48.87%** lie in
the long intervals. For a uniform random **interval** through
$X$, the long ones have probability tending to zero.

## 1. The last interval of each row

Write $C(k)=\binom k2$ and $C(k)\lt M\le C(k+1)$.
The interval ending at $C(k+1)$ is exactly
```math
 \boxed{[F_0((k+1)^-)+1,\ C(k+1)] .}
```
Indeed its members have ordinary minimum $k+1$, so
$S_c(M)=(k+1)\sqrt{1-c}$ for every shift by the
[normalized comparison](../stability/infinitesimal-one.md).
No earlier target has the same function. Call these intervals
**terminal**. Put $n=k+1$ and $D=\{2,3,5,6,7\}$. Then
```math
 \frac Wn=\min_{d\in D}
  \left(\frac{\sqrt d-1}2+\frac{\{n\sqrt d\}}{\sqrt d}\right)+O(n^{-1}).
```
For each nonpure label expand the [ordinary baseline](../../forward/six-rows.md)
at $p=\lfloor n\sqrt d\rfloor$. The short corrections add at
most three. Row 1 gives $C(n-1)+O(1)$, always beaten for large
$n$ since the term at $d=2$ is bounded above by $\sqrt2-1/2$.

The five fractional parts are jointly uniform. Thus the limiting
range is $[(\sqrt2-1)/2,\sqrt2-1/2]$, and the limiting proportion
of targets in terminal intervals is
```math
 \int_0^1\prod_{d\in D}
 \min\left(1,\left[1-\sqrt d\left(x-\frac{\sqrt d-1}2\right)\right]_+\right)
 \,dx=0.4886939241\ldots .
```
Here $[u]_+=\max(u,0)$. This is the expected minimum of the
five independent variables. Weighting rows by $n$ does not change
the integral, by partial summation. It equals the probability of
the [path consisting only of label 1](../plusone/inverse-switches.md#2-exact-switches-and-their-limiting-distribution).

## 2. A uniform bound for every other interval

For any nonterminal interval
```math
 \boxed{\displaystyle W\le \sigma(2L)^{1/4}+O(1),\qquad
 \sigma=\sqrt{6\sqrt2-3\sqrt3}=1.8135955865\ldots .}           \tag{1}
```
The coefficient is best possible. For example the interval
$[10\,006\,166\,378\,999,\ 10\,006\,166\,382\,828]$ contains
3,830 targets. Its ratio to $(2L)^{1/4}$ is $1.810816\ldots$.
Throughout this interval
```math
 S_c(M)=\min\left\{
 \frac{7\,748\,357-2\,585\,339c}{\sqrt{3-c}},\
 4\,473\,516\sqrt{1-c}\right\}.
```

To prove (1), let $t=\sqrt{2L}$, $g=S_0(L)$. In row 2 the
baseline with index $\lceil\sqrt2\,t+1\rceil$ reaches at least $L$,
so $g\le t+\sqrt2$. On the first open piece for $L$, the highest
actual score is at least $J$. For a nonterminal interval the
first price is not pure, by continuity. All fixed-tail corrections
have bounded excess by the [compact formula](../compact.md).
Thus if $W$ is large the first piece is an integer price with
index $p=\sqrt d\,g$ and unbounded remainder $u$. For such a width
the [length table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
forces zero slack, top score $B=dC(R)+Ru$, $p=dR+u$, and
$W\le B-L+1\le u$. Here $u\ge13$ can be assumed, since bounded
remainders give bounded excess.

From $B\ge L$,
```math
 (u-d/2)^2\le (p-d/2)^2-2dL,\qquad
 W\le\sqrt{2dt(g-t-\sqrt d/2)+d(g-t-\sqrt d/2)^2}+d/2.
```
Therefore the five possible coefficients of $\sqrt t$ are at most

| $d$ | 2 | 3 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|
| $\sqrt{2d(\sqrt2-\sqrt d/2)}$ | 1.68179 | 1.81360 | 1.72099 | 1.50785 | 1.13081 |

The strict maximum is in row 3. The same calculation works at
any later piece of large excess, replacing $g$ by $p/\sqrt d$.
The [record count](common-records.md) refines sharpness to an
estimate for the difference from the leading term.

## 3. How the winning pieces cut out an interval

In this section choose $M$ uniformly through $X$ and put
$t=\sqrt{2M}$. Use the [joint score law](score-law.md) including
its notation $w_d,p_d,R_d,u_d,Z_d,\sigma_d=\sqrt{2d w_d}$.
Let $P$ be the set of **nonpure** winners. Suppose $P\ne\varnothing$.
For each $d\in P$ put $B_d=dC(R_d)+R_du_d$ and
$(\ell_2,\ell_3,\ell_5,\ell_6,\ell_7)=(0,0,1,2,2)$.
With probability tending to one the actual endpoints are
```math
 L=\max_{d\in P}(B_d-u_d+\ell_d+1),\qquad J=\min_{d\in P}B_d .  \tag{2}
```
For the example of length 16,500 in the
[common plateau theorem](../common.md), label 7 sets the left
endpoint and label 2 the right.

Indeed, on compact interiors of the phases the first indices
stay constant for all targets within any fixed multiple of
$\sqrt t$ of $M$. All ordinary endpoints and short corrections
are a distance of order $t$ away. The previous block in row
$d$ ends at $B_d-u_d+\ell_d$ by the
[integer table](../../forward/20-hits.md#1-counting-at-an-individual-price).
Every target from the next one through $B_d$ uses exactly the
same price in that row. This includes the first target where
extra words may tie. Every inactive row remains separated by
a fixed margin in normalized cost throughout the bounded scaled
shift range. Indeed the expansion by lines is uniform in this
target window, since each length is $p_d/d+O(\sqrt t)$.
For larger shifts only the pure row matters. The pure row itself
is unchanged in the entire window. Thus the whole function stays
fixed on (2). One step outside, test an interior shift of the row
giving the corresponding endpoint. Its price strictly changes
while it remains the unique winning label. Compact interiors
exhaust the limiting distribution. This proves (2).

Conditionally on the limiting intercepts, put
$A=(M-L)/\sqrt t$, $B=(J-M)/\sqrt t$. For $a,b\ge0$ the joint
limiting survival function is
```math
 \boxed{\displaystyle
 \Pr(A\gt a,\ B\gt b)\ \longrightarrow\
         \prod_{d\in P}\left(1-\frac{a+b}{\sigma_d}\right)_+.} \tag{3}
```
In fact the limiting distances are
$\min_d\sigma_d(1-Z_d)$ and $\min_d\sigma_d Z_d$ for the **same**
independent uniforms $Z_d$. The minimum on either side has a
unique label almost surely. The left endpoint is an exact hit
for some positive shift exactly when its label is not 2, up to
events of vanishing probability, by the extra words in the table.

For sharpness of (1), take the limiting intercept of row 3 just
below $\sqrt2$. Choose row 1 slightly higher, still below
$\sqrt2$, and every other intercept higher than row 1. Each choice
has an open range. The path is $3,1$ and (3) gives a limiting
total length $\sigma_3$ arbitrarily close to $\sigma$.
This also shows that for every fixed positive tolerance a positive
proportion of targets in the full sequence lie in nonterminal
intervals within that tolerance of the upper coefficient.

## 4. Sampling the intervals instead of the targets

Choose one common plateau uniformly from those ending through $X$.
Scale its length by $(2L)^{1/4}$. For $x\gt0$ the limiting fraction
above $x$ is
```math
 \frac{2^{7/4}}{3K}
 \mathbb E\!\left[
 \sum_{i\in P}\frac{[x\lt\sigma_i]}{\sigma_i}
                 \prod_{d\in P\setminus\{i\}}(1-x/\sigma_d)_+
 \right],\qquad K=1.091412028870\ldots .                    \tag{4}
```
A bracket is a truth value. An empty sum is zero.
At zero the limiting law has an atom of size
$1-1.039866300370\ldots/K$, from the singleton intervals.

Here is a direct verification. In (3) write $G(y)$ for the
product at $y=a+b$, and let $V$ be the limiting total scaled
length. Uniform sampling inside each interval gives
$G(y)=\mathbb E[(1-y/V)_+]$ conditionally on the intercepts.
To see this, on a nonterminal interval the phases determining
the intercepts vary by $O(1/\sqrt t)$ except at the discarded
ceiling boundaries. The scale changes by a vanishing relative
amount. A fraction $(1-(a+b)/V)_+$ lies at the specified
distances from the two ends, up to vanishing grid errors.
Test against continuous functions of the intercepts to pass
to conditional distributions. Thus
$-G'_+(x)=\mathbb E[[V\gt x]/V]$ conditionally.
It is exactly the summand in (4) after summation over $i$.

Now weight each integer in an interval by the reciprocal of its
length. Terminal intervals contribute only $O(\sqrt X)$ to
the count. Elsewhere for fixed $x\gt0$ the rescaled weight
is bounded by $1/x$ up to vanishing errors. The exceptional sets
in (2) are harmless, and the limiting length has no atom at
a positive fixed $x$ after averaging the intercepts. Indeed (3)
allows positive atoms only at a $\sigma_d$, each continuously
distributed. Partial summation gives
$\sum_{M\le X}(2M)^{-1/4}\sim 2^{7/4}X^{3/4}/3$.
Divide by the [number of common plateaus](common-count.md).
At $x\downarrow0$ the expectation tends to
$\mathbb E\sum_{i\in P}1/\sigma_i$ by monotone convergence.
Integrating in $w_i$ gives exactly the all-ones weight in
[the counting formula](common-count.md#1-which-steps-of-the-staircase-matter)
after multiplying by $2^{7/4}/3$. This proves the assertion
about the atom and leaves no unaccounted mass.
