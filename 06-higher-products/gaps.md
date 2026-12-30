# How long until the score goes up?

[Higher products](README.md) · [Higher orders](higher-orders.md) · [Chinese proof of the waiting theorem](zh/proofs/gaps.md)

Suppose the score is already positive. How much extra total guarantees
another $`h`$ points? The worst case always occurs at the first point. There can be ties, and they are determined by the longest
plateaus and one exceptional pair of targets.

A different question asks whether a large jump predicts a long wait
for the next one. For pair products the answer involves five random
phases. In higher orders a reflection of a planar point set exchanges
jump heights with waiting times and reverses the whole sequence.

## 1. The sharp waiting time

Fix an integer $`r\ge2`$. For any finite list of nonnegative reals put

```math
 S_r(x)=\sum_{|I|=r}\left\lfloor\prod_{i\in I}x_i\right\rfloor,
 \qquad F_r(t)=\max_{\sum x_i\le t} S_r(x),
 \qquad g_r(M)=\min_{S_r(x)\ge M}\sum x_i .
```

The indices in each set $`I`$ are distinct. Any unused total can go
to one coordinate. For a positive integer target $`M`$ we can keep a
witness for each point, using at most $`rM`$ coordinates. On a bounded
simplex the condition of scoring at least $`M`$ is a finite union of
closed product constraints, so the minimum exists. The bound
$`S_r(x)\le t^r/r!`$ also makes the maximum finite.

**Waiting theorem.** Let $`W_r(t,h)`$ be the least $`u\ge0`$ such that
$`F_r(t+u)\ge F_r(t)+h`$. For every positive integer $`h`$,

```math
 W_r(t,h)=g_r(F_r(t)+h)-t,\qquad
 \boxed{\displaystyle\max_{t\ge r} W_r(t,h)=g_r(h+1)-r.}       \tag{1}
```

For example, in order two the [minimum sum formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
gives $`g_2(31)=4\sqrt5`$. The worst wait for 30 more points is
$`4\sqrt5-2`$, attained at total 2.

The underlying inequality, for positive integer targets, is

```math
 \boxed{g_r(M+K-1)\le g_r(M)+g_r(K)-r.}                       \tag{2}
```

It is equivalent to
$`F_r(r+s+t)\ge F_r(r+s)+F_r(r+t)-1`$ for $`s,t\ge0`$.
Substitute the two scores into (2), or substitute the two minimum
totals minus $`r`$ into the score inequality. In the score version,
with $`M=F_r(r+s)`$ and $`K=F_r(r+t)`$, equality means exactly
$`r+s+t\lt g_r(M+K)`$. This test allows for skipped scores.

**All equality cases in (2).** Order the targets so that $`M\le K`$.
Write $`T_r=r(2^{1/r}-1)`$.

* For $`M=1`$ equality always holds.
* For $`M=2`$ equality holds precisely when the plateau at score $`K`$
  has length $`T_r`$. Its left endpoint is an integer $`n`$ and
  $`K=\binom nr`$.
* For $`M\ge3`$ the only equality is $`r=2,\ M=K=3`$.

Apply (2) to $`h+1`$ and $`F_r(t)`$. Since $`g_r(F_r(t))\le t`$, this
proves the upper bound in (1), with equality at $`t=r`$ because
$`F_r(r)=1`$. Every maximizing total must satisfy $`t=g_r(F_r(t))`$.
Thus for $`h=1`$ the maximizing totals are exactly the left endpoints
of the longest positive plateaus. For $`h\ge2`$ start with $`r`$, add
$`g_r(2)`$ if the plateau at score $`h+1`$ has length $`T_r`$, and add
3 when $`r=h=2`$. Here $`F_r(g_r(2))=2`$ by the first thresholds below.

## 2. Proof of the addition inequality

We use two elementary bounds. First,
$`F_r(t)\le\binom tr`$ for $`t\ge r`$, with equality at every integer
by taking ones. To see the upper bound, sample indices successively
without replacement in proportion to their remaining weights $`x_i`$.
For a set $`I`$ with product $`P\ge1`$ its mean $`\bar x`$ is at least 1.
Averaging the ordered sampling probabilities over its permutations
and using convexity of $`-\log`$ on each remaining total gives

```math
 \Pr(I)\ge\frac{r!P}{\prod_{j=0}^{r-1}(t-j\bar x)}
 \ge\frac{\lfloor P\rfloor}{\binom tr}.
```

Sum over these sets, called **positive edges** below. Second, the
[first thresholds](zh/proofs/finite.md) in §2 of the finite solution are

```math
 g_r(1)=r,\qquad
 g_r(h+1)=r(1+1/h)^{h/r}\quad(1\le h\le r).                  \tag{3}
```

One point requires at least $`r`$ by AM–GM and is attained by $`r`$ ones.
For the remaining thresholds record $`M=h+1`$ points as $`M`$ rows of indices.
An edge used $`w_I`$ times has product at least $`w_I`$. If column $`i`$
occurs $`d_i`$ times, weighted AM–GM applied to $`Mx_i/d_i`$ with
weights $`d_i/(rM)`$ gives

```math
 rM\log(t/r)\ge\sum_I w_I\log w_I+\sum_{d_i\gt0}d_i\log(M/d_i).
```

Each adjacent logarithmic difference through $`M`$ is at least
$`c=\log(M/(M-1))`$. The first sum is at least $`c`$ times the number
of ordered pairs of distinct rows with identical index sets. The
second is at least $`c\sum_i d_i(M-d_i)`$, counting at least once
every ordered pair with different sets. This gives (3) as a lower
bound. For equality take $`r-h`$ copies of $`a=(1+1/h)^{h/r}`$ and
$`h+1`$ copies of $`ah/(h+1)`$. Omitting any one of the latter gives
product 1.

### One more point

Put $`\lambda=2^{1/r}-1`$. Increase every coordinate of a positive
edge by $`\lambda`$. For arbitrary nonnegative increments $`u_i`$,

```math
 \left(\prod_{i\in I}(x_i+u_i)\right)^{1/r}
 \ge P^{1/r}+\left(\prod_{i\in I}u_i\right)^{1/r}.
```

This follows by normalizing both vectors by their geometric means
and applying weighted AM–GM coordinatewise, with zero entries
handled by continuity. Here
$`(P^{1/r}+\lambda)^r\ge P+1`$, proving (2) for $`M=2`$.
The first plateau has length $`T_r=r\lambda`$ by (3).
If $`P\gt1`$ or the coordinates on the edge differ, there is strict
slack and a slightly smaller increment works. Consequently at the
start of any plateau of length $`T_r`$ every positive edge consists
of ones. A shortest list has no unused positive coordinates, so its
total is an integer and its score is the claimed binomial coefficient.
Since $`g_r(K+1)-g_r(K)`$ is the plateau length, or zero if $`K`$ is
skipped, this proves the equality criterion for $`M=2`$.

In order two only $`n=2`$ works. For odd $`n\ge3`$ start with
$`(2/3,3/2,3/2)`$, and for even $`n\ge6`$ start with $`2/3`$ and four
copies of $`3/2`$. Append 2 repeatedly. The starting scores are 4
and 16, and each step from $`n`$ to $`n+2`$ adds $`2n+1`$ points, giving
$`\binom n2+1`$ at total $`n+2/3`$. For $`n=4`$ use
$`(\sqrt3,\sqrt3,2/\sqrt3)`$. For $`r\ge3`$ a positive density of
integers attain $`T_r`$, as shown in §5 below.

### When the smaller target costs less than one extra unit

Take $`3\le M\le K`$ and write $`s=g_r(M)-r,\ t=g_r(K)-r`$.
If $`s\lt1`$ then $`h=M-1`$ lies between 2 and $`r-1`$. We must gain
$`h`$ points at cost strictly below $`s=r(e^{\mu/r}-1)`$, where
$`\mu=h\log(1+1/h)`$. At total $`g_r(K)`$ take a maximizing list.
Merge any two entries sharing no positive edge. Edges containing
both score zero and the other affected edges pair up by their
remaining indices, so superadditivity of the floor preserves the
maximum. Repeat until every pair shares a positive edge.

If some edge has product $`P\ge2`$, append $`u=2^{h/r-1}`$. Replacing
each of its entries in turn by $`u`$ gives $`r`$ new products whose
product is $`u^rP^{r-1}\ge2^{h-1}`$. Their floors must sum to at least
$`h`$, since $`z\lt1+\lfloor z\rfloor\le2^{\lfloor z\rfloor}`$.
Indeed $`u\le(1+h/r)/2\lt s`$ by the chord bound for the exponential,
$`\mu\gt1-1/(2h)`$ and $`s\gt\mu+\mu^2/(2r)`$.

Otherwise each positive edge scores one. Sort the list in decreasing
order. The largest $`r-2`$ entries together with any two others form a
positive edge, by considering the two smallest entries. Take the
least $`\ell`$ with $`\binom\ell2\ge h`$. If there are enough entries,
raise the common $`r-2`$ by $`a=\lambda(\ell/2)^{2/r}`$ each and
$`\ell`$ others by $`2a/\ell`$ each. Each selected edge has increment
product $`\lambda^r`$, at total cost $`ra`$. With fewer entries raise
all by $`\lambda`$, at cost at most $`(r+\ell-3)\lambda`$.

The [small-target estimates](zh/proofs/low_gaps.md), §§2–4, compare
both costs with $`s`$ using $`s/(r\lambda)\gt\mu/\log2`$. For the
shorter list, $`\ell=3`$ is immediate. For $`\ell\ge4`$ use
$`r\ge\binom{\ell-1}2+2\ge4(\ell-3)`$ and
$`\mu\ge4\log(5/4)\gt(5/4)\log2`$. For the longer list with
$`h=3`$, the factor $`(\ell/2)^{2/r}\le\sqrt{3/2}\lt\mu/\log2`$.
For $`h\ge4,\ r\ge6`$ the same factor is at most
$`2^{1/3}\lt\mu/\log2`$, as proved in §2 by induction on $`\ell`$.
Two cases require different constructions.

* For $`h=2`$ and at least $`r+1`$ entries, put
  $`B^2=x_1\cdots x_{r-2}`$. If $`B\gt1/s`$, append $`1/B`$ to get two
  new positive edges. Otherwise §3 bounds the cost of matching
  $`x_{r+1}`$ to $`x_r`$ and raising the first $`r-1`$ entries by
  $`(r-1)(2^{1/(r-1)}-1)s^{-1/(r-1)}\lt s`$.
* For $`(5,4)`$ with at least seven entries, if four positive edges
  occur among the first six, give the four omitted indices increments
  $`3a/4`$ and the other two $`a`$, now with $`a=\lambda(4/3)^{3/5}`$.
  This costs $`5a\lt s`$. Otherwise every edge contains the top three.
  Section 4 shows that five or more remaining entries lose to an
  all-ones list at the current total. With four remaining entries
  the score is 6 and seven ones fit strictly below $`g_5(K)+s`$.

### When the smaller target costs between one and two extra units

Suppose $`1\le s\lt2`$. We use the [strict one-unit gain lemma](zh/proofs/one_gaps.md),
§2. For every real $`T\ge r+1`$,

```math
 F_r((T+1)^-)\ge F_r(T)+r
 \quad\text{except at }(r,T)=(2,3).                         \tag{4}
```

The left limit is attained at a strictly smaller total because the
scores are locally bounded integers. The strictness matters. For
example, on an edge of product $`P\ge2`$, appending a coordinate just
below 1 earns $`\sum_i(\lceil P/x_i\rceil-1)`$ from its replacements.
If this falls short of $`r`$, then

```math
 2^{r-1}\le P^{r-1}\le\prod_{i\in I}\lceil P/x_i\rceil
 \le 2^{\sum_i(\lceil P/x_i\rceil-1)}\le2^{r-1}.
```

Equality forces the edge to be $`(2,1,\ldots,1)`$. The cited lemma
handles this configuration, the lists with unit scores on every
positive edge, and all integer starting totals separately.

Equation (4) suffices when $`F_r(r+s)=r+1`$. At the exception (3)
forces $`M=K=3`$, and $`F_2(4^-)=4,\ F_2(4)=6`$, so $`g_2(5)=4`$.
For the rest write $`s=1+a,\ t=k+b`$ with $`0\le a,b\lt1`$ and put
$`n=r+k+1`$. Now $`a\gt0`$. If $`a+b\gt1`$, use $`n+1`$ ones.
The gain over $`\binom nr`$ is $`\binom n{r-1}`$, at least
$`\binom{r+2}r`$ for $`r\ge3`$ and at least 4 for pairs.

For $`a+b\le1`$ use $`n`$ ones. The precise estimate needed here is
[§3, equation (5)](zh/proofs/one_gaps.md),

```math
 \binom nr-F_r(r+k+b)\ge F_r(r+1+a)-1.
```

Its left side is at least $`\binom nr-\binom{n-a}r`$, increasing
with $`n`$ and $`a`$. The proof uses this bound for pairs and for
$`a\ge1/2,\ k\ge2`$. For $`r\ge3,\ a\le1/2`$ it uses the
[second interval of thresholds](zh/proofs/finite.md), §6, which
forces $`a\gt0.19`$ and bounds the smaller score by $`r+3`$.
When $`k=1`$ the ordering $`s\le t`$ forces $`a\le1/2`$.
This covers the boundary $`a+b=1`$ too, always with $`n\lt r+s+t`$.

### When both targets cost at least two extra units

Put $`C(x)=\binom{r+x}r`$, $`w=s+t`$ and $`m=\lfloor w\rfloor\ge4`$.
Convexity gives
$`M+K-1\le C(2)+C(w-2)-1`$. If $`w`$ is nonintegral then
$`C(w-2)\lt C(m-1)`$ and
$`C(m)-C(m-1)=\binom{r+m-1}{r-1}\ge C(2)-1`$.
Use $`r+m`$ ones. If $`w=m`$, use $`r+m-1`$ ones since
$`C(m-1)-C(m-2)\ge C(2)-1`$ except at $`r=2,\ m=4`$.
Both comparisons follow by putting $`m=4`$ in the increasing
differences, or $`m=5`$ for the second comparison with pairs.
In the exception $`s=t=2`$ and four copies of $`\sqrt2`$ score
12 at total $`4\sqrt2\lt6`$, against a target at most 11.
All these costs are strict, completing (2) and its equality proof.

## 3. A metric that determines the order

Define $`d_r(m,n)=g_r(|m-n|+1)-r`$ on the integers.
Equation (2) and monotonicity give the triangle inequality, and
$`g_r(2)\gt r`$ gives positive definiteness. A closed ball of radius
$`s`$ centered at 0 is the integer interval from $`1-F_r(r+s)`$ to
$`F_r(r+s)-1`$. Let $`D_r(k)`$ be the smallest number of radius-$`s`$
balls sufficient to cover any radius-$`ks`$ ball, uniformly in $`s\gt0`$,
with integer centers.

**Covering theorem.** For integers $`k\ge2`$, $`D_r(k)=k^r`$ with
exactly five exceptions. Each exception is attained only when the
smaller ball is a singleton.

| Order | Factor | Covering number | All maximizing radii |
| ---: | ---: | ---: | --- |
| 2 | 2 | 7 | $`(5/\sqrt2-2)/2\le s\lt T_2`$ |
| 2 | 3 | 11 | $`2/3\le s\lt T_2`$ |
| 2 | 4 | 19 | $`3/4\le s\lt T_2`$ |
| 2 | 5 | 29 | $`4/5\le s\lt T_2`$ |
| 3 | 2 | 9 | $`((7/2)2^{1/3}-3)/2\le s\lt T_3`$ |

Thus the doubling numbers $`7,9,16,32,64,\ldots`$ distinguish every
order. Here is a proof using [the interval estimates](zh/proofs/metric.md).

The balls can be laid end to end. Writing $`b_r(s)=2F_r(r+s)-1`$
and $`A_r(x)=2\binom{r+x}r-1`$ gives

```math
 D_r(k)=\sup_{s\gt0}\left\lceil\frac{b_r(ks)}{b_r(s)}\right\rceil,
 \qquad A_r(\lfloor s\rfloor)\le b_r(s)\le A_r(s).
```

The ratio tends to $`k^r`$ as $`s\to\infty`$. For upper bounds use
the positive coefficients of $`A_r`$, which make $`A_r(kx)/k^r`$
decreasing in $`k`$. For $`n\ge0,\ y=k(n+1)`$ and $`r\ge4`$,

```math
 \frac{A_{r+1}(y)/A_{r+1}(n)}{A_r(y)/A_r(n)}
 =\frac{r+1+y(1+1/A_r(y))}{r+1+n(1+1/A_r(n))}\lt k ,
```

since $`A_r(y)\ge1+2y`$ and $`k+y/A_r(y)\lt(k-1)(r+1)`$.

**Radii at least one.** Set $`n=\lfloor s\rfloor,\ x=n-1`$.
The ratio is strictly below $`A_r(k(n+1))/A_r(n)`$. The following
expansions and the two monotonicities settle $`r\ge4`$ and also
$`r=3,\ k\ge3`$.

```math
 \begin{aligned}
 16A_4(n)-A_4(2n+2)&=5+40x+30\binom x2+8\binom x3,\\
 27A_3(n)-A_3(3n+3)&=22+52x+18\binom x2.
 \end{aligned}
```

For cubic doubling with $`n=1`$ split at $`s=3/2`$. The ratio is at
most $`39/7`$ below the split and $`69/9`$ above it, since
$`g_3(5)=(7/2)2^{1/3}\lt4.5`$. For $`n\ge2`$ set $`z=n-2`$. When
$`s\lt n+5/6`$ use

```math
 81\big(8A_3(n)-A_3(2n+5/3)\big)=433+792z+216\binom z2.
```

Otherwise raise two of $`n+3`$ ones to $`\sqrt2`$. This adds at least
$`n+1`$ points, enough since $`A_3(2n+2)-8A_3(n)=2n+11`$.

For pairs use

```math
 \begin{aligned}
 6A_2(n)-A_2(2n+2)&=1+8x+2x^2,\\
 k^2A_2(n)-A_2(k(n+1))&=k(k-3)n-3k-1 .
 \end{aligned}
```

The second difference is nonnegative for $`k\ge7`$, and for $`k=6`$
except at $`n=1`$, where the odd numerator is strictly below 181.
For $`k=4,5`$ the deficits are at most 9 and 6 with denominator
at least 5. For $`k=3`$ the deficit is 10, enough when $`n\ge2`$.
At $`n=1`$ use $`A_2(4.8)/5`$ for $`s\lt1.6`$ and $`55/7`$ thereafter,
since $`g_2(4)=5/\sqrt2`$. All five exceptional covering numbers
are therefore out of reach for $`s\ge1`$.

**Smaller radii.** If $`T_r\le s\lt1`$, the denominator is at least
3 and $`A_r(2)=(r+1)(r+2)-1\le3\cdot2^r`$, so monotonicity in $`k`$
suffices. Below $`T_r`$ the denominator is 1. For $`r\ge4,\ k\ge3`$
start at $`A_4(3)=69\lt81`$ and apply both monotonicities with $`n=0`$.
For doubling use $`A_r(2)\le2^r`$ when $`r\ge6`$. In orders 4 and 5,
$`r+2T_r\lt r4^{1/r}=g_r(r+3)`$ by the second threshold table, so
the larger ball has at most $`2r+3`$ points.

For cubics $`T_3\lt0.78`$ and $`A_3(3\cdot0.78)\lt27`$ settle
$`k\ge3`$. For doubling,
$`g_3(5)\lt3+2T_3\lt g_3(6)=3\cdot4^{1/3}`$.
For pairs $`A_2(9T_2)\lt81`$ settles $`k\ge9`$. For $`k=2,\ldots,8`$
the [exact six-row formula](../05-shifted-products/forward/six-rows.md)
gives, in order,

```math
 g_2(m)\lt2+kT_2\le g_2(m+1),\qquad
 m=4,6,10,15,18,25,30 .
```

The maximum size below $`T_r`$ is $`2m-1`$ in each of these tests.
It first occurs at $`s=(g_r(m)-r)/k`$, proving the table.

## 4. The jump at an integer and the wait for three points

In order two choose an integer $`n`$ uniformly from $`2,\ldots,X`$.
Define

```math
 L_n=\frac{F_2(n)-F_2(n^-)}n,\qquad
 R_n=W_2(n,3).
```

As $`X\to\infty`$ the pair converges in law to an **exchangeable**
pair $`(L,R)`$. Set $`D=\{2,3,5,6,7\}`$,
$`a_d=1/\sqrt d,\ b_d=(\sqrt d-1)/2`$ and
$`[z]_a=z-a\lfloor z/a\rfloor`$. Use independent
$`U_d\sim\mathrm{Unif}[0,a_d)`$, taking the same phases in both minima.

```math
 \boxed{\displaystyle
 L=\min_{d\in D}(b_d+U_d),\qquad
 R=\min_{d\in D}(b_d+[-U_d-b_d]_{a_d}).}                       \tag{5}
```

The map $`U_d\mapsto[-U_d-b_d]_{a_d}`$ is a measure-preserving
involution, proving exchangeability. Jointly with this pair the
waits for one and two points converge to $`\min(R,2/3)`$ and
$`\min(R,5/6)`$. For each fixed $`h\ge3`$, $`W_2(n,h)=R_n`$ on a set of
integers of density one.

**Proof.** In the [six-row formula](../05-shifted-products/forward/six-rows.md),
branch $`d`$ begins a row at $`j a_d`$, where $`j=dm+s,\ 0\le s\lt d`$.
Its baseline is $`H_d(j)=d\binom m2+ms`$. Write $`j a_d=n+v`$. Then

```math
 H_d(j)-\binom n2=n(v-b_d)+\frac{v^2-\sqrt d\,v}{2}
                         +\frac{s(d-s)}{2d}.
```

Corrections within a row add at most three. Just before $`n`$ the
last start has $`v=-[n]_{a_d}`$. Branch 1 loses $`n+O(1)`$, while
$`b_2+a_2=\sqrt2-1/2\lt1`$. Thus the first minimum with phases
$`[n]_{a_d}`$ gives $`L_n`$ up to $`O(1/n)`$.

On the right the decisive start is the first one past $`n+b_d`$.
Indeed for $`|v|\le2`$ the bounded terms and corrections cannot affect
whether the row stays below $`\binom n2`$ or starts at least $`h`$
above it, except when $`|v-b_d|\le C_h/n`$ for a fixed sufficiently
large $`C_h`$. The [independence of the square roots](../01-bounds/error-distribution.md)
over the rationals, together with 1, gives joint equidistribution
of the five phases. The exceptional bands have density zero by
first enlarging them to fixed width and then shrinking that width.
Branch 2 guarantees a decisive start before $`n+1`$. For large $`n`$
branch 1 adds just one point at $`n+2/3`$ and a second at $`n+5/6`$.
This proves all the assertions.

**The same constant in a shifted problem.** Write $`[z]_0^1`$ for
clipping to $`[0,1]`$. Both marginal tails equal

```math
 S(x)=\prod_{d\in D}\left[1-\frac{x-b_d}{a_d}\right]_0^1,
 \qquad
 \mathbb E L=\mathbb E R=\int_0^1 S(x)\,dx=0.4886939241\ldots .
```

In the [common plateaus of shifted pair products](../05-shifted-products/inverse/sharp/common-widths.md),
the last interval of targets in a triangular row is
$`[F_2(n^-)+1,\binom n2]`$ in our notation. Its length is exactly
$`nL_n`$. Partial summation shows that weighting the bounded sequence
$`L_n`$ by $`n`$ preserves its limiting mean. Hence the proportion of
targets in these terminal intervals equals the limiting mean wait
for **three** points at an ordinary integer total. Convergence of
the mean waits follows from the uniform bound (1).

### Four atoms and two gaps

For each branch the two quantities inside (5) trace line segments.
Write $`C_{d,k}=b_d+k a_d`$ and let

```math
 I_{d,k}=[l_{d,k},v_{d,k}]
 =[b_d,b_d+a_d]\cap[(k-1)a_d,k a_d].
```

Keep the two intervals of positive length for each $`d`$.
On either one the coordinates are $`z,C_{d,k}-z`$, with density
$`1/a_d`$ in $`z`$. With $`[u]_+=\max(u,0)`$ this gives the joint tail

```math
 \begin{aligned}
 B_d(x,y)&=\frac1{a_d}\sum_k
 [\min(v_{d,k},C_{d,k}-y)-\max(l_{d,k},x)]_+,\\
 \Pr(L\gt x,R\gt y)&=\prod_{d\in D} B_d(x,y).
 \end{aligned}
```

For instance the joint tail at $`x=y=2/3`$ is $`0.07438943\ldots`$,
more than three times the product of the two marginal tails.

Fix one interval per branch. The image under $`L+R`$ of the closed
box is an interval. Its maximum is the least selected $`C_{d,k}`$,
attained at all midpoints. Its minimum is the smaller of that
maximum and the least sum of lower endpoints from distinct
branches, attained by taking opposite ends in those branches.
Calling the earlier and later intervals low and high, substitution
gives the following unions over the unspecified choices.

| Choices | Support of the sum | Mass at the right endpoint |
| --- | --- | ---: |
| 2 low | $`[b_2+b_3,C_{2,1}]`$ | $`0.4105841260`$ |
| 2 high, 3 low | $`\{C_{3,1}\}`$ | $`0.1072063587`$ |
| 2 and 3 high, 5 low | $`[a_3+b_5,C_{5,2}]`$ | $`0.0007608559`$ |
| 2, 3 and 5 high | $`[a_3+a_2,C_{3,2}]`$ | $`0.0144193347`$ |

The last two intervals overlap. The singleton $`C_{3,1}`$ lies in
the gap between the first interval and their union, leaving open
gaps on both sides. Distinct minimizing branches give an absolutely
continuous contribution. A common minimizing branch forces the sum
to the right endpoint, with mass

```math
 \frac1{a_d}\int_{l_{d,k}}^{v_{d,k}}
       \prod_{e\ne d}B_e(x,C_{d,k}-x)\,dx.
```

Splitting at the interval endpoints and their reflections about
$`C_{d,k}/2`$ leaves polynomials of degree at most four.
The [four masses](zh/proofs/pair_duality.md) sum to
$`0.5329706753`$ to ten decimal places.

## 5. Reversing the sequence of large jumps

Fix $`r\ge3`$ and put $`p=r-1`$. Retain the jumps at totals $`u`$ for
which $`F_r(u)-F_r(u^-)\gt u^{p-3/4}`$. Call these **principal jumps**.
Choose one uniformly from those in $`[r,X]`$, number it 0, and index
its neighbors in increasing order. For a jump at $`u_i`$ with winning
branch $`q_i`$ set

```math
 J_i=\frac{p!}{u_i^p}\big(F_r(u_i)-F_r(u_i^-)\big),
 \qquad G_i=u_{i+1}-u_i .
```

**Reversal theorem.** As $`X\to\infty`$, every fixed finite block
converges in law. The limiting sequence is stationary under shifts
of the index and satisfies

```math
 \boxed{\displaystyle
 (q_i,J_i,G_i)_{i\in\mathbb Z}
 \ \overset{\mathrm{law}}=\ (q_{-i},G_{-i},J_{-i})_{i\in\mathbb Z}.} \tag{6}
```

In particular $`J_0`$ and $`G_0`$ are exchangeable even conditional on
$`q_0`$. The normalization divides a score change by the leading
local slope of the binomial polynomial.

### From rows to records

Here are the inputs from the [large-total reduction](zh/proofs/higher.md),
§§6–9, and the [jump estimates](zh/proofs/higher_jumps.md), §§2–3.
Use the labels and parameters

```math
 \mathcal Q=\{q\in\mathbb Z:1\le q\lt 2(r/p)^r\},\qquad
 a_q=q^{1/r-1},\quad \eta_q=\frac p2(q^{1/r}-1).
```

These are labels 1 through 6 for $`3\le r\le5`$, and 1 through 5
thereafter. For sufficiently large $`t`$, $`F_r(t)`$ is the maximum
of branch scores $`B_q(t)`$ satisfying

```math
 \frac{p!}{t^p}\left(\binom tr-B_q(t)\right)
 =\eta_q+[t]_{a_q}+O_r(t^{-1/2}).
```

Rows start at multiples of $`a_q`$. Within a row there are boundedly
many changes of size $`O_r(t^{p-1})`$. The larger error displayed
above allows for the special even rows of branch 4. The frequencies
$`1/a_q`$ are rationally independent. These inputs suffice without
enumerating the smaller jumps.

Give each branch an independent uniform shift
$`U_q\in[0,a_q)`$. Plot all its row starts as planar points

```math
 (x,v)=(m a_q-U_q,\ m a_q-U_q-\eta_q),\qquad m\in\mathbb Z .
```

A point is a **record** if no earlier point is higher. At time $`t`$
the last point of branch $`q`$ has height $`t-\eta_q-[t+U_q]_{a_q}`$.
Thus records are exactly the starts that take the lead. The
horizontal distance between successive records is $`G_i`$, and the
vertical rise is $`J_{i+1}`$. Indeed the preceding and new normalized
deficits at the same time differ by just this rise.

To sample a record uniformly, first fix a start of branch $`q`$ at
time zero, with the other shifts independent and uniform. Restrict
to the event that this start is a record. Sum these restricted
measures with weights $`1/a_q`$ and divide by their total mass

```math
 Q_j(z)=\left[1-\frac{z-\eta_j}{a_j}\right]_0^1,\qquad
 P_q(z)=\prod_{j\ne q}Q_j(z),\qquad
 \rho=\sum_{q\in\mathcal Q}\frac{P_q(\eta_q)}{a_q}.
```

Here $`1/a_q`$ counts starts per unit length and $`P_q(\eta_q)`$
is the probability that the other branches are behind.

This construction gives the actual limiting law. Along the starts
$`m a_q`$ the other phases are jointly equidistributed, since 1 and
the ratios $`a_q/a_j`$ for $`j\ne q`$ are rationally independent.
Every fixed block fits in a bounded window because every start of
branch 1 is a record, and every sufficiently large integer is a
principal jump by the uniform deficit estimate. Only boundedly
many starts occur in that window. Ties, coincidences and window
boundary hits have probability zero in the shifted model. Outside
arbitrarily small neighborhoods of them, comparison of the leading
deficits determines all winners and all positive record rises exceed
the normalized cutoff for large totals. Changes inside a row are
below that cutoff. Letting the neighborhoods shrink proves the
convergence, including the heights. Moving the sampled index by one
changes only the end terms in the empirical average, giving
stationarity.

### The reflection

Given the branch $`q`$ at zero, apply

```math
 (x,v)\longmapsto(-v-\eta_q,-x-\eta_q).
```

On the line $`v=x-\eta_j`$ this sends $`x`$ to $`\eta_j-\eta_q-x`$.
It fixes the chosen point $`(0,-\eta_q)`$ and preserves the independent
uniform shifts on all other lines. A point strictly above and to
the left maps to a point strictly above and to the left of the
transformed reference point. Hence record status, including the
conditioning at zero, is preserved. Both coordinates increase along
the record sequence, so their negated interchange reverses its
order and exchanges horizontal gaps with vertical rises. This
proves (6).

For an explicit joint law put $`\delta_j=\eta_j-\eta_q`$. Let
$`|E\bmod a|`$ denote the length of the projection of $`E`$ onto the
circle of circumference $`a`$. Treat reversed intervals as empty.
For $`x,y\ge0`$ the limiting probability is

```math
 \Pr(q_0=q,G_0\gt x,J_0\gt y)
 =\frac{\mathbf1_{\{\max(x,y)\lt a_q\}}}{\rho a_q}
 \prod_{j\ne q}\left(1-
 \frac{|((\delta_j-y,0]\cup(\delta_j,x])\bmod a_j|}{a_j}\right).
```

The first forbidden interval excludes earlier points high enough
to leave a rise of at most $`y`$. The second excludes points that
would beat the record by time $`x`$. Their projections can overlap,
so the union must be measured on each circle. The adjacent points
of branch $`q`$ itself impose the cutoff $`a_q`$.

The same geometry for pairs uses $`\mathcal Q=\{1\}\cup D`$ from
§4 and the bounded corrections there. Conditioning on branch 1
recovers (5). For $`r\ge3`$, condition on branch 1 and put $`y=0`$.
The next principal gap has tail $`P_1(x)`$ for $`0\le x\lt1`$.
By the [first-branch thresholds](zh/proofs/quartic_14.md), §5,
the first change within this branch after a large integer is exactly
at $`T_r`$, adding one point. Outside the vanishing set of near ties,
a competing branch takes over before then precisely if its first
record comes sooner. Thus the density of integer starts of plateaus
of length exactly $`T_r`$ is

```math
 P_1(T_r)\gt0,\qquad
 T_r\lt\min_{q\in\mathcal Q}(\eta_q+a_q)=\frac{1+T_r}{2}.
```

The minimum occurs at $`q=2`$ by differentiating in $`q`$.

## 6. Sampling a target or a total

Write $`\ell_r(M)`$ for the solution of $`\binom{\ell_r(M)}r=M`$
on $`[r,\infty)`$. For a uniform integer target $`1\le M\le X`$ put
$`u=g_r(M)`$ and let $`q`$ be the winning branch there. Measure the
overshoot and the previous shortfall in the same units as $`J_i`$,

```math
 O=\frac{p!}{u^p}\big(F_r(u)-M\big),\qquad
 I=\frac{p!}{u^p}\big(M-F_r(u^-)\big).
```

For a uniform real total $`t\in[r,X]`$, let $`A,B`$ be the elapsed
and remaining times between the surrounding principal jumps, and
$`q'`$ the branch of the preceding one. Put
$`E_r(t)=p!(\binom tr-F_r(t))/t^p`$.
Then

```math
 (q,O,I,u-\ell_r(M))\quad\text{and}\quad(q',A,B,E_r(t))
```

have the same limiting law. The last coordinate is $`\eta_q+O`$
or equivalently $`\eta_{q'}+A`$. The first three are determined by

```math
 \Pr(q=i,O\gt x,I\gt y)
 =\frac1{a_i}\int_{x+y}^{a_i}P_i(\eta_i+z)\,dz
 \qquad(x,y\ge0),                                             \tag{7}
```

where the probability refers to the limit and an empty range gives zero.

**Proof.** Each principal gap contributes a whole interval of
possible totals. For any bounded continuous test function $`\Phi`$
the limiting average is

```math
 \rho\,\mathbb E\int_0^{G_0}
 \Phi(q_0,v,G_0-v,\eta_{q_0}+v)\,dv .
```

Here the expectation samples records as in §5. The intervening
smaller jumps contribute $`o(1)`$ after normalization, so the deficit
increases by $`v+o(1)`$ along the interval.

For targets let $`T=\ell_r(X)`$. The binomial bound and the all-ones
construction give $`T\le g_r(X)\le\lceil T\rceil`$. There are
$`O_r(T)`$ jumps up to this point. Those below the principal cutoff
cover $`O_r(T^{r-3/4})=o(X)`$ targets altogether. Each principal jump
covers the integers from $`F_r(u^-)+1`$ through $`F_r(u)`$. The normalized
overshoots traverse $`[0,J_0)`$ with mesh $`p!/u^p`$, and expansion of
the binomial polynomial gives $`u-\ell_r(M)=\eta_{q_0}+O+o(1)`$
uniformly there. Thus each jump contributes a Riemann sum with
weight $`u^p/p!`$. Partial summation preserves the limiting record
average, since $`\int_0^T u^p/p!\,du\sim X`$. The result is the same
integral with $`J_0`$ in place of $`G_0`$, equal by (6). Finally the
gap tail with label $`i`$ is $`P_i(\eta_i+z)/(\rho a_i)`$ for
$`0\le z\lt a_i`$, by the forbidden intervals in §5. Integrating
from $`x+y`$ gives (7).

**Scope.** The reversal concerns principal jumps at fixed order.
The [full jump laws](zh/proofs/higher_jumps.md) also count smaller
changes and give second terms for the counts. A different limit
[first sends the observation range to infinity and then increases the order](zh/proofs/order_limit.md).
Counting every positive jump in a uniformly placed unit interval
and dividing by $`r`$ then gives limiting values $`0,1,2`$ with
probabilities approximately $`0.652523,\ 0.342061,\ 0.005416`$.
A zero here allows a number of jumps growing more slowly than $`r`$.
