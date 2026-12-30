# 242 targets, then a run whose length has 703 digits

For finite nonnegative lists let $S_c(M)$ be the least sum for which
$\sum_{i\lt j}\lfloor x_ix_j+c\rfloor\ge M$. Hold $M\gt66$ fixed
and increase $c$ from zero. How early does the first winning
[label](../all-targets.md) change? Call this shift $\tau_1(M)$,
set it to $+\infty$ if the label never changes, and ignore
changes of formula internal to label 1. Write $C(k)=k(k-1)/2$.

The [earliest-switch theorem](early-switches.md) suggests looking
at $M\tau_1(M)$. Here we ask how often it is at most $1/8$.
The first four qualifying targets are easy to list.

| $M$ | First change | $M\tau_1(M)$, approximately |
|---:|:---:|---:|
| 313,237 | $4\to2$ | 0.098072 |
| 1,063,993 | $2\to1$ | 0.117253 |
| 4,892,932,552 | $3\to2$ | 0.026577 |
| 4,892,932,553 | $3\to2$ | 0.026577 |

The last two even share the same three formulas. Their middle
one is $69941\sqrt{2-c}+6\sqrt{5-c}$. Could there be three
consecutive targets this early?

## 1. The first run of at least three

**Finite result.** For $66\lt M\le10^{1409}$ the complete list
of maximal runs with $M\tau_1(M)\le1/8$ consists of **238 singletons,
two pairs and one longer run**. The longer run $[A,B]$ comes last.
Its endpoints are specified exactly below. To indicate the scale,
```math
 A=2.250254517681877863\ldots\times10^{1408},\qquad
 B-A+1=5.366923814407291293\ldots\times10^{702}.
```
At **every** target in this run the first switch is $7\to3$ and
$M\tau_1(M)\lt1/8$ strictly. The common zero-shift price is
$p/\sqrt7$. The lengths of the optimal lists can vary across the run.

Write $A_h(X)=\#\{66\lt M\le X:M\tau_1(M)\le h\}$. The counts
just before this run barely suggest what happens next.

| $r$ | 10 | 20 | 50 | 100 | 200 | 500 | 1000 | 1400 | 1408 |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $A_{1/8}(10^r)$ | 4 | 5 | 10 | 21 | 39 | 82 | 169 | 241 | 242 |

**Exact construction.** Starting at $(p_0,q_0)=(3,2)$, apply
```math
 \binom{p_{r+1}}{q_{r+1}}=
 \begin{pmatrix}55&84\\36&55\end{pmatrix}\binom{p_r}{q_r}.
                                                               \tag{1}
```
Use $(p,q)=(p_{345},q_{345})$. Then
```math
 H_d(p)=\left\lfloor\frac{(2p-d)^2}{8d}\right\rfloor,\qquad
 B=H_7(p)+1,\qquad A=1+F_0\big((p/\sqrt7)^-\big),
```
where $F_0(t^-)$ is the maximum score at sums strictly below $t$.
The [six-row formula](../../forward/six-rows.md) computes it directly.

**Why can a shift this small matter?** The two initial sums are
$p/\sqrt7$ and $q/\sqrt3$. Although each has more than 700 digits
before the decimal point, the difference of their squares is just
```math
 \frac{q^2}{3}-\frac{p^2}{7}=\frac{7q^2-3p^2}{21}=\frac1{21}.
```
To first order their squared sums decrease at rates $2M/7$
and $2M/3$. Dividing $1/21$ by the difference of these rates
gives precisely $1/(8M)$. The leading terms alone leave the
direction of the strict inequality undecided. The lengths of
the two lists decide it in Section 3.

There are two separate proof obligations. To see that the whole
run qualifies takes just a few endpoint comparisons, given in
Section 5. To certify that no earlier triple occurs we use
[the exact interval count](critical-count.md), whose arithmetic
operation count grows only logarithmically in the upper limit.
The large finite calculation proves neither infinitude nor a
frequency law.

## 2. Why five equations appear

The [selection rule](../all-targets.md) has two kinds of tests.
A **digit price** has the form $(p-nc)/\sqrt{d-c}$, where $p$
is an integer and $n$ is the longest feasible length. We include
the pure price as $d=1,n=p$. The other prices have a fixed
correction. A fixed correction occupies at most two consecutive
targets per index. The [strip argument](critical-count.md#2-which-indices-could-meet)
bounds their total contribution to $A_h(X)$ by $O_h(\log(2X))$.

Suppose digit label $d$ wins initially and a lower digit label $e$
has caught up by $c=h/M$. Write $p,q$ for their indices and
```math
 g=p/\sqrt d,\qquad \Delta=dq^2-ep^2,\qquad
 h_0=\Delta/(2(d-e)).
```
The positive integer $\Delta$ is bounded for fixed $h$ by the
same strip argument. The switch threshold is $h_0+O_h(g^{-1/2})$
for this pair. Section 3 resolves the sign at $h=h_0$.

**For $0\lt h\lt1/2$ only five equations can contribute at
arbitrarily large targets.** In this table assume $S_0(M)=p/\sqrt d$.
If $h\gt h_0$, the whole interval of such targets qualifies for
large $p$. If $h\lt h_0$ the pair contributes nothing for large
$p$. The last column is the extra test at equality, with
$r=p\bmod d$.

| $d\to e$ | Equation | $h_0$ | Contribution at $h=h_0$ |
|:---:|:---|:---:|:---|
| $5\to1$ | $5q^2-p^2=1$ | $1/8$ | Only $M=H_5(p)$ with $r=2$ |
| $7\to3$ | $7q^2-3p^2=1$ | $1/8$ | The whole interval |
| $6\to1$ | $6q^2-p^2=2$ | $1/5$ | Only $M=H_6(p)+1$ with $r=4$ |
| $7\to1$ | $7q^2-p^2=3$ | $1/4$ | Only $M=H_7(p)+1$, either residue |
| $5\to2$ | $5q^2-2p^2=2$ | $1/3$ | A cut at $x=1.381448865\ldots$ as in Section 3 |

Each row describes a pairwise comparison. Taking the union over
competitors gives the first-change test. A pair need not appear
at the minimum just because its integer equation has a solution.

Here is a small residue check for completeness. It leaves just
these five triples among $1\le\Delta\lt d-e$. The seeds
$(2,1),(3,2),(2,1),(2,1),(3,2)$ in table order show that the
equations themselves are soluble.

~~~python
from itertools import combinations
def possible(d, e, delta):
    for m in (3,4,5,7,8,9,16,25,27,32,49):
        if not any((d*q*q-e*p*p-delta) % m == 0
                   for p in range(m) for q in range(m)):
            return False
    return True

rows = {(d,e,t) for e,d in combinations((1,2,3,5,6,7),2)
        for t in range(1,d-e) if possible(d,e,t)}
assert rows == {(5,1,1),(7,3,1),(6,1,2),(7,1,3),(5,2,2)}
~~~

Why is it legitimate to start from a solution $p,q$ and retain
just the condition $S_0(M)=g$? The
[ordinary table](../../forward/six-rows.md) shows that only the
digit price of $d$ can give this value for large $p$. Other rows
have different square classes, or two radicals, or a nonintegral
index in the same class. Also $q/\sqrt e=g+O_h(1/g)$ and
$H_e(q)-H_d(p)=(\sqrt d-\sqrt e)g/2+O_h(1)$. Thus the test of
index $q$ reaches $M$. Every earlier index in row $e$, including
its nonzero corrections, costs at most $(q-\eta)/\sqrt e$ for
some fixed $\eta\gt0$, too small to reach $M$. At $e=1$ the
bottom two positions also cost strictly less than $q$ by a fixed
amount, so the pure test is selected. This proves the assertion.

## 3. What happens at equality?

Put $b_i=\sqrt i/2$ and
```math
 x=\frac{g^2/2-M}{g},\qquad
 f_i(x)=(1-1/i)\sqrt{2(x-b_i)_+}.
```
The maximum in row $d$ and the preceding score in row 2 give
$b_d-O(1/g)\le x\le\sqrt2+O(1/g)$. Indeed at sums strictly
below $g$, row 2 alone scores at least
$g^2/2-(b_2+1/\sqrt2)g+O(1)$.

For either index $p_i=p,q$, the length in the
[digit formula](../compact.md#1-six-ordinary-prices) satisfies
```math
 n_i=p_i/i+\sqrt{ig}\,f_i(x)+O_h(1).
```
To see this, use $(2p_i-i)^2-8iM=8ig(x-b_i)+O_h(1)$ under
the square root. The bounded error remains bounded even near
zero. For $i=1$ the length is exact. Substitute into the
[cubic comparison](critical-count.md#3-reducing-a-whole-interval-to-a-bounded-number-of-lengths)
at $c=h/M$. The sign needed for a change is $D\ge0$, with
```math
 D=-\Delta+2h(d-e)+\frac{4hde}{\sqrt g}(f_e(x)-f_d(x))
       +O_h(1/g).                                               \tag{2}
```
This proves the claims off the threshold. The same expansion at
the actual crossing gives the error estimate for $h_0$.

For $e\gt1$ let $u_i=(1-1/i)^2$. At $h=h_0$ the leading sign
is positive below
```math
 x_*=\frac{u_d b_d-u_e b_e}{u_d-u_e}
```
and negative above. The error can affect only
$|x-x_*|=O_h(g^{-1/2})$, since the difference of the squares
of the $f_i$ is linear near their positive crossing. For $7,3$
this gives $x_*=2.022427603\ldots\gt\sqrt2$, so every target
in the interval qualifies strictly. For $5,2$ the cut falls at
$1.381448865\ldots$. At most $O_h(\sqrt g)$ targets near it
need the finer comparison, made exactly by
[the two quadratic cuts](critical-count.md#two-quadratic-cuts).

For $e=1$, $f_1=0$, so a qualifying target has
$M=H_d(p)+O_h(1)$. Put $R=dn_d-p$. In (3) of the counting proof
$m=q$, and
```math
 MD/h_0=V-2(d-1)M+O_h(1)
       =\left(d-1-\frac{2R}{d}\right)p+O_h(1).
```
Thus the sign depends on whether $R$ is below or above $C(d)$.
Only the residues listed below are possible modulo $d$. In
each case the largest digit score $J$ and the last two lengths
come directly from the digit formula.

| $d$ | $p\bmod d$ | $J-H_d(p)$ | $R(J)$ | $R(J-1)$ | $C(d)$ |
|:---:|:---:|---:|---:|---:|---:|
| 5 | 2 | 0 | 8 | 13 | 10 |
| 5 | 3 | 0 | 12 | 12 | 10 |
| 6 | 2 | 1 | 16 | 22 | 15 |
| 6 | 4 | 1 | 14 | 20 | 15 |
| 7 | 2 | 1 | 19 | 26 | 21 |
| 7 | 5 | 1 | 16 | 30 | 21 |

Earlier targets have at least as great a length. This proves
the three single-target tests. In particular the two equations
at $1/8$ behave very differently.

## 4. One recurrence and four fractional parts

**Theorem at $1/8$.** For every sufficiently large target,
a run of three or more qualifying targets comes from (1).
Whether the corresponding price $g=p_r/\sqrt7$ occurs for any
target is eventually decided by just four inequalities:
```math
 \boxed{\quad \{g\sqrt i\}\gt\sqrt i\,(b_7-b_i),
          \qquad i=1,2,5,6 .\quad}                              \tag{3}
```
Whenever it occurs, the whole interval at this price qualifies,
with first change $7\to3$. If $W$ is its length, then
```math
 W=g\left[\min_{i=1,2,5,6}
          \left(b_i+\frac{\{g\sqrt i\}}{\sqrt i}\right)-b_7
       \right]_++O(1).                                         \tag{4}
```
Nonempty intervals on this sequence have length
$M^{1/2-o(1)}$. All remaining sufficiently late runs are
singletons or pairs. The [separation proof](critical-gaps.md)
rules out attachments to the long runs and identifies the only
possible correction in a pair.

**Proof.** The map (1) has determinant one and preserves
$7q^2-3p^2=1$. Its inverse gives $p'=55p-84q$ and
$q'=55q-36p\gt0$. For $q\gt2$ we have $q'\lt q$. If
$p'\le0$, squaring and using the equation gives $7q^2\le3025$.
Checking $1\le q\le20$ leaves only $(3,2)$. This proves that
(1) enumerates all positive solutions.

Each value $g$ first becomes available just after the largest
score at sums strictly below $g$, provided the value occurs. For $i=1,2,5,6$ the preceding
index is $\lfloor g\sqrt i\rfloor$. Its score, including all
corrections, is
```math
 g^2/2-g\left(b_i+\{g\sqrt i\}/\sqrt i\right)+O(1)
```
by the [ordinary table](../../forward/six-rows.md).
For row 7 the preceding index is $p-1$. For row 3 it is $q-1$
since $q/\sqrt3=g+O(1/g)\gt g$. The linear coefficients for
these two rows are $b_i+1/\sqrt i$, both larger than $\sqrt2$.
Row 2 gives a coefficient at most $\sqrt2$, so the two preceding
indices cannot control the start. The last score of digit row 7
is $H_7(p)+1$ since $p\equiv\pm3\pmod7$. Only this row can jump at $g$.
Taking the positive part gives (4).

There is one small-denominator issue. For each of the four $i$
and each $\epsilon\gt0$ we have, eventually,
```math
 \left|\{p\sqrt{i/7}\}-\sqrt i(b_7-b_i)\right|\gt p^{-\epsilon}.
```
Otherwise apply [Schmidt's Subspace Theorem, statement 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)
to the integer vector $(p,q,v,1)$ with $v=\lfloor p\sqrt{i/7}\rfloor$.
The independent algebraic forms
```math
 p,\quad q-p\sqrt{3/7},\quad
 p\sqrt{i/7}-v-\sqrt i(b_7-b_i)\cdot1,\quad 1
```
would have product $O(p^{-\epsilon})$. Some fixed rational
relation would hold infinitely often. Divide by $p$. The
numbers $1,\sqrt{3/7},\sqrt{i/7}$ are rationally independent,
forcing the three coefficients to vanish, and the final coordinate
is 1. This contradiction proves the claim.

Thus the bounded error cannot change the eventual sign in (4),
and positive lengths are $\gg_\epsilon g^{1-\epsilon}$. This
part of the proof has no effective cutoff. The finite calculation
in Sections 1 and 5 uses only exact inequalities.

**What remains open?** Do the four inequalities (3) hold for
infinitely many iterates of (1)? There is a dichotomy:
```math
 \begin{array}{ll}
 \text{finitely many visits:}& A_{1/8}(X)=O(\log(2X)),\\
 \text{infinitely many visits:}&
 \displaystyle\limsup_{X\to\infty}
 \frac{\log(1+A_{1/8}(X))}{\log X}=\frac12 .
 \end{array}
```
The first line follows from the fixed corrections and the
single-target rule for $5,1$. The second follows by evaluating at
the ends of the long runs and using the general $O(\sqrt X)$
bound. In particular the finite examples do not justify treating
these four fractional parts as independent uniform samples.
For arbitrary $h$ the [growth theorem](critical-thresholds.md)
gives the same dichotomy. Below $1/2$ all candidates for
large runs come from just six recurrences.
In the [longer experiment](critical-thresholds.md#5-a-longer-finite-experiment)
the first 100,000 steps of (1) yield exactly 967 ordinary prices
with nonempty intervals. Each interval qualifies in full.

## 5. Verifying the long run

Run the Python blocks in `05-shifted-products/inverse`, with
assertions enabled. The first one proves the strict change
on an entire interval using only its endpoints.

Write $A,B$ for the ends of the interval under test.
Both are in the same row $C(k)+j$ with $j\ge3$.
The [selection cells](../all-targets.md) give nondecreasing
zero prices in $M$ for each label separately on these positions.
Indeed the offsets in each cell are nondecreasing and smaller
than $1/\sqrt d$. Equal index and test $I$ at the two ends
therefore fix that test throughout. All other labels start so far
above $p/\sqrt7$ at $A$ that even multiplying their prices by
$(1-1/(8A))^{3/2}$ leaves them strictly above it. This uses the
[entry bound](critical-count.md#2-which-indices-could-meet).
The price of label 7 can only decrease.

For the remaining two tests their lengths are nonincreasing.
In (3) of the counting proof, the coefficients $V,Z$ decrease
in the length of 7 and increase in the length of 3. For $W$
the directions reverse. Substituting the corresponding endpoint
lengths gives lower bounds $v,w,z$. The signs give
```math
 D\ \ge\ -1+\frac{v}{8B}+\frac{w}{(8A)^2}+\frac{z}{(8B)^3}\gt0
```
at $c=1/(8M)$. Thus these two tests exchange order strictly
before the prescribed shift. No other label can intervene.

~~~python
from fractions import Fraction as F
from compact import solve
from curves import tests, row
from sharp.count_below import H, C, terms
from sharp.longest import longest

def run(r):
    p,q = 3,2
    for _ in range(r):
        p,q = 55*p+84*q, 36*p+55*q
    assert 7*q*q-3*p*p == 1 and p % 7 in (3,4)
    B = H(7,p)+1
    s = solve(B)
    assert (s.cost, s.points) == ((F(p*p,7),0), B)
    A = max(s.first, C(row(B))+3)
    assert A <= B and row(A) == row(B)
    if r == 345:
        assert A == s.first

    for N in (A,B):
        choices = tests(N)
        for d,i in ((7,p),(3,q)):
            assert any(t[:3] == (d,i,'I') for t in choices)
    limit = F(p*p,7)*F(8*A,8*A-1)**3
    for t in tests(A):
        if t[0] not in (3,7):
            L,D,R = terms(*t)
            diff = limit*D[0]-L[0]-R[0]
            assert diff < 0 or diff**2 < 4*L[0]*R[0]

    def lengths(M):
        return [sum(longest(d,i,M)[0]) for d,i in ((7,p),(3,q))]
    n0,m0 = lengths(A)
    n1,m1 = lengths(B)
    v = q*q-p*p+2*(7*q*m1-3*p*n0)
    w = 3*n1*n1-7*m0*m0+2*(p*n1-q*m0)
    z = m1*m1-n0*n0
    assert v > 0 and w < 0 and z > 0
    assert -1+F(v,8*B)+F(w,(8*A)**2)+F(z,(8*B)**3) > 0
    return A,B

A,B = run(345)
assert (len(str(A)), len(str(B-A+1))) == (1409,703)
print(str(A)[:19], str(B-A+1)[:19])
for r in (444,445,549,651,728,971):
    a,b = run(r)
    print(r, len(str(b-a+1)))
~~~

The six later intervals have lengths of **905, 908, 1119, 1327,
1484 and 1981 digits**. For them the argument may omit the first
two positions of a triangular row. It asserts inclusion only.

The slower calculation below establishes the **first** occurrence
and all counts in Section 1. It includes all labels and fixed
corrections. It is independent of the asymptotic classification.

~~~python
from collections import Counter
from fractions import Fraction as F
from compact import solve
from early import intervals
from sharp.count_below import H

p,q = 3,2
for _ in range(345):
    p,q = 55*p+84*q, 36*p+55*q
B = H(7,p)+1
A = solve(B).first
runs = intervals(10**1409, F(1,8))
assert runs[-1] == (A,B) and len(runs) == 241
assert Counter(b-a+1 for a,b in runs[:-1]) == {1:238, 2:2}
assert runs[:3] == [(313237,313237), (1063993,1063993),
                    (4892932552,4892932553)]
def count(X):
    return sum(min(b,X)-a+1 for a,b in runs if a <= X)
assert count(A-1) == 242
powers = (10,20,50,100,200,500,1000,1400,1408)
assert [count(10**i) for i in powers] == [4,5,10,21,39,82,169,241,242]
~~~

[Exact counting algorithm](critical-count.md) · [Gaps between runs](critical-gaps.md) · [Earlier scales](early-switches.md)
