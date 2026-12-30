# Counting early changes in logarithmically many operations

Fix a positive rational $h$. For each target $M\gt66$ let $\tau_1(M)$
be the first **change of winning label** as $c$ increases from zero,
with value $+\infty$ if the label never changes. Put
```math
 A_h(X)=\#\{66\lt M\le X:M\tau_1(M)\le h\}.
```

**Theorem.** [The interval calculator](../early.py) returns all maximal
runs of these targets using $O_h(\log(2X))$ integer arithmetic
operations on $O_h(\log(2X))$-bit integers. Operations include
division with remainder and integer square root. This is an arithmetic
count. The time for a single operation depends on the bit length.
There are $O_h(1)$ runs in $[X,2X]$, of total length $O_h(\sqrt X)$.

The answer can be surprisingly uneven. At $h=1/8$ just 242 targets
precede the first run of length at least three. That run has
**703 digits in its length**. See [the example and its arithmetic](critical.md).

Two simplifications make such counts feasible. Continued fractions
locate the few pairs of prices close enough to change places. For
each pair, **two quadratic inequalities** leave only a bounded
number of distinct lengths to examine, even at an exact threshold.
Neither step uses an asymptotic cutoff to decide a comparison.

## 1. What counts as a change?

Write $C(k)=k(k-1)/2$ and $M=C(k)+j$, $1\le j\le k$.
Use the [selected prices](../all-targets.md) in original units.
At zero take their unique cheapest analytic continuation. The
[ordering theorem](all-paths.md) and the
[rule at equality](../queries.md#all-minimizers-at-a-switch)
give the following test.

* An initial label 1 never changes label, even if its formula changes.
* For any higher initial label, compare its price with all lower
  labels at $c=\min(h/M,1/4)$. A lower price **or equality** suffices.
  The winning label cannot return and the pure formula wins strictly
  from $1/4$ on. The lower competitor need not be the first successor.

Here the comparisons use the selected **expressions** for the lower
envelope. Their minimum is valid at the test point. For the initial
label to be unchanged it must still win alone there. The only extra
list for $M\gt66$ occurs at an actual switch of 79. See
[the endpoint argument](../queries.md#follow-the-winners-in-order).

Test the rows $k\lt K_0=\max(64,\lceil64h\rceil)$ directly.
For $M\le C(64)$ use `curves.tests` with $X$ ranked first at 213.
For larger $M$ the implementation uses `compact.solve` at the two
shifts. A nonpure test is identified by its kind and counts,
including $(d,p)$ for a digit price. The
[coefficient check](three-shifts.md#2-why-equality-at-a-switch-is-rigid)
works already at $k\ge64$ since the long multiplicity in label 2
exceeds four. Label 4 gives the distinct rational offsets $2/3,5/6$
from $k$. The two stable forms have a nonzero rational part and a
radical. Thus ties of lists with the same digit price do not trigger
a change of label.

## 2. Which indices could meet?

In a block $K\le k\lt2K$, $K=2^r K_0$, we have
$c=h/M\lt 1/(32(k-1))\lt1/2000$. The
[stable alternatives](../stable-formula.md) have no internal
switch this early. Write a zero-shift price as
$p/\sqrt d+\gamma$. The following table gives all offsets in
the block. A pure price counts as $I$ with $d=1,p=k+1$.

| Test | Index convention | $\gamma$ |
|:---|:---|:---|
| $I$ | $d=1,2,3,5,6,7$ | $0$ |
| $T,V$ | $d=1,p=k$ at $j=1,2$ | $13/\sqrt5-5,\ 4\sqrt5-8$ |
| $B,D$ | $g=1,2$ respectively, including $p=2k+1$ for $d=4$ | $g/((d-1)\sqrt d)$ |
| $G$ | $d=3$ | $(7\sqrt2-9)/\sqrt3$ |
| $A_s$ | $d=2,\ v=[s\le4]$ | $s\sqrt5+2v/\sqrt5-(3s+v)/\sqrt2$ |
| $E_s$ | $d=5$ | $s(\sqrt2-3/\sqrt5)$ |

For $d=2,3,5,6,7$ put $H_d(p)=\lfloor(2p-d)^2/(8d)\rfloor$.
Let $l(p)$ be the number of entries in the
[lookup cell](../all-targets.md) at $p\bmod d$, and $i(p)$ the
number of initial $I$'s. The exact domain for $I$ is
```math
 H_d(p-1)+l(p-1)+1\ \le M\le\ H_d(p)+i(p).
```
The other entries occupy their listed offsets above $H_d(p)$.
Only $A_6$ uses two consecutive targets. For $d=1$ the pure price
is selected at $j\ge3$, and the other two positions have the
indicated tests of labels 1 and 4.

Let $d$ win at zero and let $e\lt d$ cost at most as much at
$c=h/M$. Denote their zero prices by $g_d,g_e$. Then
```math
 0\lt g_e-g_d\lt\frac hK
 \begin{cases}4& K\lt4096,\\2/e& K\ge4096.\end{cases}             \tag{1}
```
Indeed each original entry is at least $(1-c)^{3/2}$ times its
value at zero. There are at most three factors $\sqrt{i-c}$ in
the numerator and the denominator cannot increase. The initial
price at the test point is at most $g_d\le k+1$. For a digit
price this follows from $n\ge p/d$ in $(p-nc)/\sqrt{d-c}$.
For a fixed tail it follows from the decreasing main term and
the explicit tail expressions. In particular the only potentially
increasing entry in $G$ is $\sqrt{(2-c)(3-c)/(1-c)}$. Its
derivative is below 1 on this range and there are at least
30 main entries of $\sqrt{3-c}$. The other tails decrease
term by term. Hence
$g_e-g_d\le(k+1)((1-c)^{-3/2}-1)\lt 4h/k$ and $g_e\lt k+2$.
Labels 4 and 1 cannot meet this test since their offsets differ
by more than $0.11$.

For the tighter bound, the drop of a digit price is at most
$c(m-q/(2e))/\sqrt{e-c}$, by rationalizing the denominator.
Use $m-q/e\le4\sqrt k$ from the
[length bound](../roots.md#2-no-lengths-until-the-squared-prices-are-close)
and $q/\sqrt e\lt k+2$. In a fixed correction the main entries
drop by at most $c(k+2)/(2e-c)$ in total. There are at most nine
other entries, each initially at most three, losing at most $3c/2$
of its initial value. In either case the drop is at most
$0.7kc/e$ for $k\ge4096$, $e\le6$, giving (1).

### An integer strip of bounded width

Let $\alpha=\sqrt{e/d}$ and $\beta=\sqrt e(\gamma_d-\gamma_e)$.
For the two indices $p,q$, (1) constrains
$\eta=q-p\alpha-\beta$ to a positive interval of length $O_h(1/K)$.
Also $\sqrt d(K-1)\lt p\lt2K\sqrt d$ since $k\lt g_d\le k+1$
and $0\le\gamma_d\lt1$. Take the first continued fraction
convergent $a/b$ of $\alpha$ with $b\ge K$. Then
```math
 K\le b\le14K,\quad |b\alpha-a|\lt1/b,\qquad
 m=bq-ap=(b\alpha-a)p+b\beta+b\eta .                          \tag{2}
```
Indeed $de$ is nonsquare after excluding $(4,1)$. Start with
$(\sqrt{de}+u)/v$ at $(u,v)=(0,d)$. Taking the integer part $z$
and inverting the remainder replaces $u$ by $zv-u$ and $v$ by
$(de-u^2)/v$ using the new $u$. The first complete quotient
after zero is $\sqrt{de}/e$. Thereafter $|u|\lt\sqrt{de}$ and
$v$ is a positive integer by the recurrence. Thus $z\le12$.
Consecutive convergents have determinant $\pm1$, and the value
lies between them, giving the error bound in (2).

The number of possible integers $m$ is bounded in terms of $h$.
Each gives one residue $p\equiv-a^{-1}m\bmod b$, using the
preceding denominator and determinant for the inverse. There
are only boundedly many such $p$ in the indicated range. The
convergents continue from block to block. Their denominators at
least double every two steps.

### Rounding outwards

For clarity, the following are the precise tolerances in
`early._tasks`. Set $S=4096K,\ Z=8KS,\ A=\lfloor Z\alpha\rfloor$
and choose an integer $B$ with $|B-S\beta|\lt2$.
At the largest scale $Q$ the program floors each radical in
$\beta$ at scale $4096\cdot4096Q$, combines the rational
coefficients and floors after division by 4096. The sum of the
absolute coefficients is below 4096. The error is less than
two units, still true after division by a power of two and
flooring for earlier blocks. The floors for $\alpha$ are exact
after the corresponding division by powers of four.

Take $P=\lfloor K\sqrt d\rfloor-2,\ U=\lfloor2K\sqrt d\rfloor$.
Write $R=bA-aZ$ and $T=1+\lfloor4096\sqrt e\,h\,s\rfloor$,
where $s=4$ or $2/e$ as in (1). Then
```math
 \min_{P\le p\le U} Rp + 8Kb(B-2)
 \lt Zm\lt
 \max_{P\le p\le U}(R+b)p+8Kb(B+2+T).
```
The additional filter $S q-\lfloor pA/(8K)\rfloor-B$
differs from $S\eta$ by less than four since $p\lt8K$.
Keep values from $-4$ through $T+4$. Intersect the two exact
domains with the current block and the requested range.
For a pair with a fixed correction use Section 1 directly.
The remaining pairs are treated next.

## 3. Reducing a whole interval to a bounded number of lengths

Suppose both tests are $I$, with indices $p,q$ and lengths
$n=n_d(M),m=n_e(M)$, using $m=q$ for $e=1$.
Write $g=p/\sqrt d$ and $\Delta=dq^2-ep^2$.
Discard $\Delta\le0$. On the common domain $[L,J]$ the price
$g$ is always available at zero. If `solve(J)` costs less, discard
this interval by monotonicity. Otherwise increase $L$ to at least
the first target with minimum $g$, given by the
[plateau formula](../../forward/plateau.md). Now $d$ wins at zero
throughout the remaining interval.

At $c=h/M$ compare the squares after clearing denominators.
The lower label costs at most as much precisely when
```math
\begin{aligned}
D&=(p-nc)^2(e-c)-(q-mc)^2(d-c)\\
 &=-\Delta+cV+c^2W+c^3Z\ge0,\\
V&=q^2-p^2+2(dqm-epn),\\
W&=en^2-dm^2+2(pn-qm),\qquad Z=m^2-n^2 .
\end{aligned}                                                     \tag{3}
```
Taking the union over lower labels is exact by Section 1.
From now on write $h=a/b$ in lowest terms and $s=b\Delta$.
Since $n\le p,\ m\le q$, put
```math
 E=\left\lceil\frac{a^2(ep^2+dq^2+2p^2+2q^2)}{bL}
             +\frac{a^3(p^2+q^2)}{(bL)^2}\right\rceil .
```
Thus $|bMD-(aV-sM)|\le E=O_h(1)$. Both lengths decrease weakly
as $M$ increases. For a quick rejection bound $V$ above using
$n(J),m(L)$ and use $M=L$ in $-sM$. The opposite endpoints
give a lower bound for accepting the whole interval.

### Two quadratic cuts

Let $J_0=\min(J,H_d(p))$. There are at most two targets past
$J_0$ in the domain, checked directly. For $L\le M\le J_0$ set
$X_d=(2p-d)^2-8dM,\ X_e=(2q-e)^2-8eM$. Both are nonnegative.
In fact
```math
 T=dX_e-eX_d=4\Delta+de(4(p-q)-(d-e))\gt0 .
```
The final filter of Section 2 gives
$0\lt q/\sqrt e-g\lt1$ even for the extra pairs it passes,
since $K\ge64h$. Thus $p-q\gt k(d-e)/(2\sqrt7)-\sqrt e$.

The [digit formula](../compact.md#1-six-ordinary-prices) gives
```math
 \left|n-\frac pd-\frac{d-1}{2d}\sqrt{X_d}\right|\le2(d-1).       \tag{4}
```
Indeed its $U$ differs from $\sqrt{X_d}/2$ by at most $d-1$
and the length correction has magnitude at most three, zero for
$d=2,3$. The analogous estimate for $m$ is exact at $e=1$.

The two radicals in (4) replace **both** lengths. Set
```math
\begin{aligned}
 A&=ae^2p(d-1),\quad B=ad^2q(e-1),\\
 P&=de\{a(q^2-p^2)-sL\}+2a(d^2q^2-e^2p^2),\\
 R&=de\{s(J_0-L)+E+4a[dq(e-1)+ep(d-1)]\}.
\end{aligned}
```
Then
```math
 \left|de\,bMD-\left(P+B\sqrt{X_e}-A\sqrt{X_d}\right)\right|\le R .
```
We need just two cuts at which $B\sqrt{X_e}-A\sqrt{X_d}$
first reaches $-R-P$ and $R-P$. Before the first cut every
comparison fails. From the second onwards every one succeeds.

To obtain a cut at height $t$, put $y=\sqrt{X_d}$. The function
```math
 B\sqrt{(ey^2+T)/d}-Ay
```
is decreasing in $y$, with derivative at most $B\sqrt{e/d}-A$.
This is negative of order $g$ for fixed $h$. For $e\gt1$ the
ratio $A/(B\sqrt{e/d})$ is
$((1-1/d)/(1-1/e))g/(q/\sqrt e)\gt (36/35)64/65\gt1$.
For $e=1$ we have $B=0$.

If $t\gt B\sqrt{T/d}$ there is no solution. Otherwise the
largest allowed $y$ is the larger root of
```math
 (dA^2-eB^2)y^2+2dtAy+dt^2-B^2T=0 .
```
This root has $t+Ay\ge0$ since the original equation has
a unique solution and the inequality holds from zero up to it.
The floor of its square requires one integer square root of
the squared cross term, rounded with the appropriate sign.
Rounding $M$ up now gives the first integer in the range.
See `early._cut`.

### Why the remaining work is bounded

Here $\Delta=O_h(1)$ by the strip test,
$J-L=O(g)$ by the domain formula, and $R=O_h(g)$.
The derivative bound shows that $\sqrt{X_d}$ varies by $O_h(1)$
between cuts. The same holds for $\sqrt{X_e}$, whose derivative
in $y$ is bounded by $\sqrt{e/d}$. By (4) and monotonicity there
are only $O_h(1)$ distinct pairs of lengths in this band.

At its leftmost remaining target take both lengths and their
[last scores at the same length](../compact.md#4-proof-that-no-winner-is-lost)
from `compact._digits`. This gives a constant pair up to the
smaller last score, clipped to the band. In such a piece all
$M\le(aV-E)/s$ qualify and all $M\gt(aV+E)/s$ fail. At most
$1+2E/s$ integers require (3) directly. Advance to the next
piece. All equalities are decided by integers.

Each block produces $O_h(1)$ intervals before merging. Sort just
that block and concatenate the blocks in order. Their number
is logarithmic. Together with (2) this proves the operation
bound and the assertions about runs in $[X,2X]$.

## 4. A consequence for limiting frequencies

On every interval $[X,2X]$ there is a gap of length
$\gg_h X$ without a qualifying target, for all sufficiently
large $X$. Indeed there are boundedly many runs of total
length $O_h(\sqrt X)$. Across such a gap the numerator in
$A_h(X)/\sqrt X$ stays constant and the denominator changes by
a factor bounded away from one. Thus the ratio **cannot tend
to a positive constant**.

For $h\gt1/2$ the
[matching lower bound](early-switches.md#3-exactly-at-the-first-critical-scale)
gives
```math
 0\lt\liminf_{X\to\infty}\frac{A_h(X)}{\sqrt X}
 \lt\limsup_{X\to\infty}\frac{A_h(X)}{\sqrt X}\lt\infty .
```
Every intermediate value is a subsequential limit, since
one step changes the ratio by $O_h(X^{-1/2})$.

## 5. A small independent check

Run in `05-shifted-products/inverse`. This comparison uses
the full piecewise curves, including their root polynomials.
It does not use the pair search or the cuts.

~~~python
from fractions import Fraction as F
from curves import pieces, sign
from early import intervals

def reached(r, c):
    if c >= r.hi:
        return True
    if c <= r.lo:
        return False
    return sign(r.poly, c)*sign(r.poly, r.lo) <= 0

X = 100_000
cuts = [F(1,2), F(1,3), F(499,1000), F(1,4), F(1,5), F(1,8),
        F(1,13), F(99,80), F(15,7), F(11,4), F(4)]
direct = {h: [] for h in cuts}
for M in range(67, X+1):
    winners, switches = pieces(M)
    if switches and winners[0][0] != 1:
        for h in cuts:
            if reached(switches[0], h/M):
                direct[h].append(M)
for h in cuts:
    assert direct[h] == [m for a,b in intervals(X,h) for m in range(a,b+1)]
assert [len(direct[h]) for h in cuts] == [31,3,29,2,1,0,0,408,757,947,1290]
~~~

[The first long run](critical.md) · [Five growth thresholds](critical-thresholds.md) · [Earliest switches](early-switches.md) · [Inverse formulas](../README.md)
