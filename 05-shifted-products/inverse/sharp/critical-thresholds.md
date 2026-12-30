# Five possible thresholds for the growth of the count

Fix a real number $h\gt0$. Mark the targets $M\gt66$ at which
the winning label changes by shift $h/M$, and write $A_h(X)$
for their number through $X$. The first change is taken to be
infinitely late if the label stays fixed. As in
[the first long run](critical.md), $S_0(M)$ denotes the least
sum reaching score $M$ at zero shift and $C(k)=k(k-1)/2$.

**Theorem.** Every fixed $h$ satisfies exactly one of the two
growth laws in (1).
```math
 \begin{aligned}
 &A_h(X)=O_h(\log(2X)),\\
 &\limsup_{X\to\infty}
       \frac{\log(1+A_h(X))}{\log X}=\frac12 .
 \end{aligned}                                                   \tag{1}
```
The infimum of $h$ giving the second alternative belongs to
```math
 \boxed{\left\{\frac18,\frac15,\frac14,\frac13,\frac12\right\}.}
```
Which of these five is the infimum is open. The second alternative
permits large oscillations. In fact $A_h(X)/\sqrt X$
[cannot tend to a positive constant](critical-count.md#4-a-consequence-for-limiting-frequencies).

## 1. Seven ranges below one half

Within **each** row of the next table, changing between any two
fixed thresholds changes the set of marked targets through $X$
in at most $O_{h,h'}(\log(2X))$ places. Each row keeps all
earlier contributions except where a partial interval is
explicitly replaced by its full interval.

| Range for $h$ | New contribution of potentially large intervals |
|:---|:---|
| $0\lt h\lt1/8$ | None |
| $h=1/8$ | $7q^2-3p^2=1$ |
| $1/8\lt h\le1/5$ | $5q^2-p^2=1$ |
| $1/5\lt h\le1/4$ | $6q^2-p^2=2$ |
| $1/4\lt h\lt1/3$ | $7q^2-p^2=3$ |
| $h=1/3$ | $5q^2-2p^2=2$, cut at $x_*=1.381448865\ldots$ |
| $1/3\lt h\lt1/2$ | The full intervals for $5q^2-2p^2=2$ |

An interval in the row $d q^2-e p^2=\Delta$ consists of the
targets with $S_0(M)=p/\sqrt d$. It can be empty.
The table follows from the [five-equation classification](critical.md#2-why-five-equations-appear).
At equality a comparison with the pure price adds at most
one target per pair in this table. There are boundedly many
pairs per doubling of $p$ by the
[strip estimate](critical-count.md#2-which-indices-could-meet).
That estimate works for fixed real $h$ by majorizing it by
a rational constant. A correction at either price contributes
at most two targets per choice of indices. This proves the
claim about differences within a row. There is no assertion
that all seven ranges are distinct modulo this error.

## 2. A formula using only fractional parts

Write $\mathcal D=\{1,2,3,5,6,7\}$ and $b_i=\sqrt i/2$.
Use positive integer solutions of $dq^2-ep^2=\Delta$ for
$d,e\in\mathcal D$, $d\gt e$, and
$0\lt\Delta\le2h(d-e)$. Omit equality when $e=1$.
For each pair put $g=p/\sqrt d$ and
```math
 z=\min\left(b_d+\frac1{\sqrt d},\
             b_e+\frac1{\sqrt e},\
             \min_{i\in\mathcal D\setminus\{d,e\}}
                    \left(b_i+\frac{\{g\sqrt i\}}{\sqrt i}\right)\right).
```
At equality replace $z$ by $\min(z,x_*)$ using
[the crossing of the two length terms](critical.md#3-what-happens-at-equality).
Call the resulting value $z_h$ and put $w=z_h-b_d$.
A positive value is equivalent to the short list of tests
```math
 \{p\sqrt{i/d}\}\gt\sqrt i(b_d-b_i)
 \quad (i\in\mathcal D,\ i\lt d,\ i\ne e).                     \tag{2}
```
Indeed $b_i+1/\sqrt i\ge\sqrt2\gt b_7$ for every label,
and $x_*\gt b_d$ for $e\gt1$.

**Approximate the set, including its positions.** For every
such pair with $g\le\sqrt{2X}+2$, mark the integers of
$[67,X]$ in
```math
 \left[g^2/2-gz_h,\ \ g^2/2-g b_d\right] .                       \tag{3}
```
Treat an interval with the left end above the right end as empty.
The union differs from the true set in
$O_h(\log(2X))$ positions unless a pair with $e\gt1$ at equality
has $x_*\lt\sqrt2$. In that case the error is $O_h(X^{1/4})$.
For $0\lt h\lt1/2$ this larger error is needed in the argument
only at $1/3$. The [exact algorithm](critical-count.md) handles
even the boundary without any approximation for rational $h$.

**Proof.** If $g$ is a zero price at $M\le X$, then
$g\le k+1\le\sqrt{2X}+2$ for $C(k)\lt M\le C(k+1)$.
The preceding scores in the six rows are
$g^2/2-g z_i+O_h(1)$ with the six coefficients in the
minimum defining $z$. This follows by substituting
$p-1,q-1$ and $\lfloor g\sqrt i\rfloor$ in the
[ordinary table](../../forward/six-rows.md), since
$q/\sqrt e=g+O_h(1/g)\gt g$. The digit maximum at $p$
is $g^2/2-gb_d+O(1)$. Only this row can jump at $g$
for sufficiently large $p$. Thus the full interval before
cutting differs at only $O_h(1)$ positions from the expression
using $z$, even when one interval is empty.

By the [cubic expansion](critical.md#3-what-happens-at-equality)
all sufficiently large strict comparisons give the full interval
or nothing, according to the side of the threshold. At equality
with $e=1$ the comparison can affect only $O_h(1)$ targets.
For $e\gt1$ a cut within the allowed range introduces at most
$O_h(\sqrt g)$ uncertain targets. The only pairs with
$x_*\le\sqrt2$ are $(3,2)$ and $(5,2)$, both strict, by
substitution in the expression for $x_*$. Summing over
doubling ranges gives the stated errors.

For clarity, the error bounds for the set also account for
all fixed corrections by Section 1. If the pair involved in
the first change is a digit pair, one may also compare the
initial price with the **winning** price at $h/M$. This gives
the union criterion even if several changes have occurred.

## 3. When can the count be large?

For each fixed triple $d,e,\Delta$ used in Section 2,
either (2) holds only finitely often or every sufficiently
late visit contributes a run of length at least
$c_{h,\epsilon}g^{1-\epsilon}$ for each $\epsilon\gt0$.
To see this, the argument with four linear forms in
[the proof for $7,3$](critical.md#4-one-recurrence-and-four-fractional-parts)
applies unchanged with $d,e,i$. In detail, the two small forms
are
```math
 q-p\sqrt{e/d},\qquad p\sqrt{i/d}-v-\sqrt i(b_d-b_i)
 \quad\text{with }v=\lfloor p\sqrt{i/d}\rfloor .
```
The first is $O_h(1/p)$. Multiplying these two forms by $p$
and the last coordinate 1 and applying
[Schmidt's Subspace Theorem](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)
excludes infinitely many second forms of absolute value below
$p^{-\epsilon}$. Indeed $1,\sqrt{e/d},\sqrt{i/d}$ are rationally
independent. The remaining terms in $z_h-b_d$ are either
uniformly positive or come from those forms.

Thus an eventual failure of (2) makes even the full ordinary
interval empty. A visit gives $w\gg_{h,\epsilon}g^{-\epsilon}$.
For sufficiently small $\epsilon$ the interior left after
deleting the bounded endpoints and the possible
$O_h(\sqrt g)$ cut uncertainty still contains a consecutive
interval of the claimed length. This argument concerns full
intervals before clipping to $X$.

It follows that **one triple with infinitely many visits**
is necessary and sufficient for the second alternative in (1).
If none exists, the only remaining contributions come from
fixed corrections and comparisons with $e=1$ at equality.
They are logarithmically bounded. With infinitely many visits,
take $X$ at the ends of the indicated intervals and use the
[general upper bound](early-switches.md#3-exactly-at-the-first-critical-scale).
This proves (1). Below $1/8$ there are no eligible triples.
Above $1/2$ the same reference gives a lower bound of order
$\sqrt X$. The seven ranges now prove the assertion about the
infimum, including the possibility that it is not attained.

Two refinements distinguish size from frequency.

* The upper limit of $A_h(X)/\sqrt X$ is positive exactly when
  $w$ exceeds some fixed $\eta\gt0$ infinitely often.
* The count is $\Theta_h(\sqrt X)$ exactly when some fixed
  $\eta\gt0,\ C\gt1$ give a pair with $w\ge\eta$ and
  $G/C\le g\le G$ for every sufficiently large $G$.

For sufficiency use the interior of (3), taking $G=\sqrt X$
in the second claim. For necessity discard $g\lt G/C$ at
$X=G^2/4$. The corresponding targets lie below $(G/C)^2$
for large $G$ and contribute $O_h(G/C)$ by the general upper
bound. Choose $C$ large compared with the reciprocal of the
assumed positive lower bound along the sequence, or for all
large $G$ in the second case. Only $O_{h,C}(1)$ pairs remain,
all with $g\le G$. The errors in Section 2 are $o(G)$.
At least one remaining interval has length bounded below
by a positive multiple of $G$. This forces the stated margin.

## 4. Six recurrences below one half

All the positive solutions needed below $1/2$ are given by
```math
 (p,q)\longmapsto (ap+dbq,\ ebp+aq),\qquad a^2-deb^2=1.
```
Here are the seeds and a finite experiment. One step means
one application to the seed. The counts test (2) at steps
1 through 1,000, irrespective of whether the threshold itself
includes the pair. One visit counts one index, regardless of
the number of targets at its price.

| $d,e,\Delta$ | $a,b$ | Seed | Indices tested in (2) | Visits | First visit |
|:---|:---|:---|:---|---:|---:|
| $5,1,1$ | $9,4$ | $2,1$ | $2,3$ | 218 | 3 |
| $7,3,1$ | $55,12$ | $3,2$ | $1,2,5,6$ | 7 | 345 |
| $6,1,2$ | $5,2$ | $2,1$ | $2,3,5$ | 79 | 3 |
| $7,1,3$ | $8,3$ | $2,1$ | $2,3,5,6$ | 22 | 30 |
| $7,1,3$ | $8,3$ | $5,2$ | $2,3,5,6$ | 20 | 17 |
| $5,2,2$ | $19,6$ | $3,2$ | $1,3$ | 234 | 2 |

**Completeness.** The inverse sends a solution to
$(ap-dbq,aq-ebp)$. The second coordinate is positive since
$p/q\lt\sqrt{d/e}$. If the first coordinate is positive,
the second is less than $q/a$ by $ap\gt dbq$. Otherwise
$dq^2\le a^2\Delta$ by squaring. The finite check in the next
block lists every seed in this last range.

For positive $2p-d$ and $2v-i$, (2) is simply the integer test
$i(2p-d)^2\gt d(2v-i)^2$. Run in `05-shifted-products/inverse`.
The second check at each iterate uses the actual last digit
score to test whether the ordinary minimum really takes the
value $p/\sqrt d$. The two decisions agree at all 6,000 inputs
in the experiment. This agreement does not supply the ineffective
cutoff in Section 3.

~~~python
from math import isqrt
from fractions import Fraction as F
from compact import KAPPA, solve

def visit(d,e,p):
    for i in (1,2,3,5,6,7):
        if i >= d or i == e:
            continue
        f = isqrt(i*p*p//d)
        assert 2*p > d and 2*f > i
        if i*(2*p-d)**2 <= d*(2*f-i)**2:
            return False
    return True

cases = [
    (5,1,1,9,4,[(2,1)]),
    (7,3,1,55,12,[(3,2)]),
    (6,1,2,5,2,[(2,1)]),
    (7,1,3,8,3,[(2,1),(5,2)]),
    (5,2,2,19,6,[(3,2)])]
counts = []
for d,e,delta,a,b,seeds in cases:
    assert a*a-d*e*b*b == 1
    found = []
    for q in range(1,isqrt(a*a*delta//d)+1):
        p = isqrt((d*q*q-delta)//e)
        if p > 0 and d*q*q-e*p*p == delta:
            found.append((p,q))
    assert found == seeds
    for p,q in seeds:
        visits = []
        for j in range(1,1001):
            p,q = a*p+d*b*q, e*b*p+a*q
            B = ((2*p-d)**2+KAPPA[d])//(8*d)
            hit = visit(d,e,p)
            assert hit == (solve(B).cost == (F(p*p,d),0))
            if hit:
                visits.append(j)
        counts.append((len(visits),visits[0]))
assert counts == [(218,3),(7,345),(79,3),(22,30),(20,17),(234,2)]
~~~

## 5. A longer finite experiment

The fractional-part test can be run far beyond the range
where one would want to print individual targets. In the
following table each sequence starts at step 1 and stops at
step 100,000. A visit means that the ordinary minimum really
takes the value $p/\sqrt d$ at some target. The table in
Section 1 determines when such an interval contributes.

| $d,e$ | Seed | Visits | Observed proportion | Box volume |
|:---|:---|---:|---:|---:|
| $5,1$ | $2,1$ | 23,785 | 0.23785 | 0.23603 |
| $7,3$ | $3,2$ | 967 | 0.00967 | 0.00942 |
| $6,1$ | $2,1$ | 7,719 | 0.07719 | 0.07726 |
| $7,1$ | $2,1$ | 1,107 | 0.01107 | 0.01110 |
| $7,1$ | $5,2$ | 1,106 | 0.01106 | 0.01110 |
| $5,2$ | $3,2$ | 21,600 | 0.21600 | 0.21524 |

The volume column is the product
$\prod_{i\lt d,\ i\ne e}(1-\sqrt i(b_d-b_i))$ over
$i\in\mathcal D$. It describes a box in a unit cube. Comparing
the observed proportions with this volume is an experiment.
No distribution theorem for these recurrence orbits is assumed.

**Computing the phases.** Each index satisfies
$p_{j+2}=2ap_{j+1}-p_j$. One integer square root per tested
base $i$ gives $r=\lfloor2^k\sqrt{i/d}\rfloor$ at sufficient
precision for the entire sequence. Iterate the recurrence on
$p_jr\bmod2^k$. Choose $k$ so that $p_j2^{-k}\lt2^{-48}$ for
all $j\le n$, using $p_j\le p_1(2a)^{j-1}$. Let $f$ denote
the first 48 fractional bits as an integer. The true phase
times $2^{48}$ lies in $[f,f+2)$ provided $f\lt2^{48}-1$.
The assertions below check the wraparound and comparison margins.
Use `cases` from the preceding block.

~~~python
from math import isqrt

def other_offsets(i):
    unit = 1 << 48
    s = isqrt(10 << 96)
    return {1: [2*unit//3, 5*unit//6],
            2: [17*s//5-10*unit, 5*s-15*unit, 6*s-18*unit, 22*s//5-13*unit],
            5: [unit//4, unit//2, 3*s-9*unit, 4*s-12*unit],
            6: [2*unit//5]}[i]

def visits(d,e,a,b,p,q,n):
    p1 = a*p+d*b*q
    k = (2*a).bit_length()*n+p1.bit_length()+51  # three guard bits
    mask = (1 << k)-1
    hit = bytearray([1])*(n+1)
    for i in (1,2,3,5,6,7):
        if i >= d or i == e:
            continue
        r = isqrt((i << (2*k))//d)
        v,w = (p*r)&mask, (p1*r)&mask
        cut = isqrt(i*d << 94)-(i << 47)
        fine = isqrt(i*d << 110)-(i << 55)
        assert 1 <= fine-256*cut <= 254
        for j in range(1,n+1):
            if hit[j]:
                f = w >> (k-48)
                assert f < (1 << 48)-1 and not cut-1 <= f <= cut
                if f < cut:
                    hit[j] = 0
                elif (d,e) == (7,3):
                    assert f < (1 << 48)-3
                    assert min(abs(f-z) for z in other_offsets(i)) > 10
            v,w = w,(2*a*w-v)&mask
    return [j for j in range(1,n+1) if hit[j]]

result = []
for d,e,delta,a,b,seeds in cases:
    for p,q in seeds:
        times = visits(d,e,a,b,p,q,100_000)
        result.append((len(times),times[-1]))
assert result == [(23785,99998),(967,99991),(7719,99995),
                  (1107,99943),(1106,99869),(21600,99997)]
~~~

**Why this certifies actual ordinary prices.** The `fine` check
keeps the threshold more than $2^{-56}$ from either end of
its 48-bit cell. Thus every positive test, and at least one
failed test for each rejection, has margin at least $2^{-56}$.
For $p\ge2^{64}$ this suffices to remove the bounded errors
in Section 2. In detail, put $z_i=b_i+\{g\sqrt i\}/\sqrt i$
for $i\ne d,e$. At the preceding index $v$ we have exactly
```math
 H_i(v)=\left\lfloor g^2/2-gz_i+z_i^2/2\right\rfloor .
```
Comparing with $H_d(p)$, the linear terms differ by at least
$2^8/\sqrt{di}$ for each tested $i$. The constant terms are
below two in magnitude, rounding changes the difference by
less than one and each correction is at most three. The
untested $i\gt d$ and the predecessors in rows $d,e$ have
$z_i\gt b_d+0.08$, taking $z_d=b_d+1/\sqrt d$ and
$z_e=b_e+1/\sqrt e-(q/\sqrt e-g)$. Thus every visit gives
an ordinary interval and every failure rules it out. All
smaller $p$ are covered directly in Section 4 since the indices
at least double at every step.

**An effective check at $1/8$.** For $d=7,e=3$ in this experiment,
each visit really gives consecutive targets changing label by
$1/(8M)$. Here are explicit bounds to avoid invoking an
ineffective asymptotic cutoff. The earlier 1,000 steps are also
covered by the [endpoint comparisons](critical.md#5-verifying-the-long-run).
For $p\ge2^{64}$ with $S_0(M)=g$, row 2 below $g$ and the
digit maximum in row 7 give $1.32\lt x\lt\sqrt2$ with
$x=(g^2/2-M)/g$. The selected row 3 index is $q$ since
$H_3(q)\gt H_7(p)+1$ and even the largest row 3 correction
at $q-1$ costs less than $g$.

Use $f_i$ from [the threshold calculation](critical.md#3-what-happens-at-equality).
The length errors in $n_i=p_i/i+\sqrt{ig}f_i(x)+O(1)$ are
at most 20. In the digit formula
$|(2p_i-i)^2-8iM-8ig(x-b_i)|\le50$ here, so the square root
after truncation at zero changes by at most $\sqrt{50}$. The
remainder rounding changes $U$ by at most $i-1$, and the
length correction by at most three. Also $f_3-f_7\gt1/4$
throughout this range, by bounding $f_3$ at 1.32 and $f_7$
at $\sqrt2$. Hence in [the cubic](critical-count.md#3-reducing-a-whole-interval-to-a-bounded-number-of-lengths)
```math
 V\ge4g^2+42g^{3/2}/4-40(7q+3p)\gt4g^2+g^{3/2}.
```
Since $|W|\le64g^2,\ |Z|\le11g^2$ and $g^2/3\lt M\lt g^2/2$,
we get $8MD=V-8M+W/(8M)+Z/(8M)^2\gt0$. Thus label 7
has already been overtaken.

**The first successor in all 967 cases.** For the sequence
$7,3$ the extra assertions in `visits` check the
[ordinary correction offsets](../../forward/six-rows.md) in
each outside row $i$. Each integer in `other_offsets` differs
from $2^{48}$ times the corresponding offset by less than seven,
using $0\le2^{48}\sqrt{10}-s\lt1$. The distance greater than ten
and the check at the upper end of the unit interval therefore
leave the true phase at least $2^{-48}$ from any **higher** offer
in index units. At the first two positions the label 4 offer
already lies below the stable alternatives at zero, so the same
lower bound applies to them.

Every other label thus costs at least $g+2^{-48}/\sqrt7$
at zero. All visits have $p\ge2^{64}$. Multiplication by
$(1-1/(8M))^{3/2}$ still leaves a sum strictly above $g$
since $M\gt g^2/3$. Consequently only label 3 can take over
from 7 on this interval of shifts. This proves the strict first
change throughout all 967 intervals. This count concerns the
first 100,000 indices of one recurrence. Other kinds of changes
can also occur between these intervals.

**One large example.** The last visit occurs at step 99,991.
Its first target has **408,235 digits**. Its length has
**204,117 digits**. Here is a short check that avoids decimal
conversion of the large integers.

~~~python
from compact import solve
from sharp.count_below import H
from fractions import Fraction as F

p,q = 3,2
u,v = 55,12
n = 99_991
while n:
    if n % 2:
        p,q = u*p+7*v*q, 3*v*p+u*q
    n //= 2
    if n:
        u,v = u*u+21*v*v, 2*u*v
B = H(7,p)+1
answer = solve(B)
assert (answer.cost, answer.points) == ((F(p*p,7),0),B)
A = answer.first
assert A // 10**408219 == 2687482953111016
assert (B-A+1) // 10**204101 == 1732866570936865
~~~

[The first long run](critical.md) · [Exact counting](critical-count.md) · [Separation theorem](critical-gaps.md)
