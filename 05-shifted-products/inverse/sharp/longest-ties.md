# How many longest partitions can tie?

Fix positive integers $d,p,M$. Partition $p$ into parts $1,\ldots,d$,
discarding order, and write
```math
S(b)=\sum_{i\lt j}\left\lfloor b_i b_j/d\right\rfloor .
```
Among partitions with $S(b)\ge M$ take those of greatest length. Let
$A$ count them all and $E$ count just those with $S(b)=M$. Assume
at least one partition qualifies. The two right-endpoint conditions are
different.

* At a **length plateau right endpoint**, $M$ is the highest score
  at the winning length. Equivalently $A=E$.
* At an **ordinary right endpoint**, $M$ is the highest score at this
  index $p$ across all lengths.

**Theorem.** The four columns below are sharp. The last two bound $A=E$
under the two stated conditions. Each bound in these five rows is
attained infinitely often even with the additional condition
$g(M)=p/\sqrt d$ in the ordinary real problem.

| $d$ | $A$ | $E$ | Length plateau endpoint | Ordinary endpoint |
|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | 1 |
| 3 | 3 | 2 | 2 | 2 |
| 5 | 2 | 2 | 2 | 2 |
| 6 | 9 | 6 | 4 | 2 |
| 7 | 8 | 6 | 5 | 3 |

Under the hypotheses of the [small-shift continuation](../stability/infinitesimal-integers.md),
the shifted price in original units is $(p-cn)/\sqrt{d-c}$ for length
$n$. A length plateau right endpoint therefore means that the shifted
minimum rises at the next target. The maximum nine counts five exact solutions
and four overshoots. Six exact solutions are possible at another price.
If the minimum rises at the next target, the maximum is five.
These statements concern one lattice index. At a crossing of two prices
one must consider both rows. Section 4 gives smaller bounds when the
deficit from the ordinary endpoint diverges. Section 6 treats the other
two integer alphabets $d=1,4$ separately.

## 1. A necessary condition that keeps ties with extra score

For a partition of length $n$ write
```math
p-n=(d-1)R+H,\quad 0\le H\le d-2,\quad U=p-dR,\qquad
D(R,U)=d\binom R2+RU .
```
Here $U\ge0$ since $`d(b_i-1)\le(d-1)b_i`$. Write $I$ for its word of
digits $2,\ldots,d-1$ and put
```math
l=|I|,\quad q=\sum I,\quad z=S(I),\quad
q-l=(d-1)m+H,\quad u=q-dm,\quad T=z-d\binom m2 .
```
At this price the word is feasible exactly when $m\le R$ and $u\le U$.
Fill in $R-m$ copies of $d$ and $U-u$ ones. The score becomes
```math
D(R,U)+B,\qquad B=T-mU .                  \tag{1}
```
We say the price wins if this length is greatest for the target.
If $`H>0`$, the cheaper partition with $R$ copies of $d$ and $U$ ones
scores $D(R,U)$. If $H=0$, then $R\ge1$ for a positive target and
the cheaper partition with $R-1$ copies of $d$ scores $D(R,U)-U$.
Consequently every winning word must satisfy
```math
T-(m-k)U\ge1,\qquad k=\mathbf 1_{\{H=0\}}.       \tag{2}
```
For every nonempty word $m\ge k$. Testing (2) first at $U=u$ is thus
necessary. This compares only to **strictly cheaper** partitions.
Discarding a word when a replacement preserves length and improves
score could lose some of the optimizers counted by $A$.

For completeness put $J=q(d-q)+2dz$ and $w=(dl-q)/(d-1)$.
Then $u=w+dH/(d-1)$ lies in $`[w,w+d)`$. At $U=u$, multiplying
the left side of (2) by $2d$ gives
```math
J+u(u-d+2dk)\le J+w(w+d).
```
For $k=1$ there is equality since $u=w$. For $k=0$ use the maximum
of the convex quadratic on the indicated interval. By the quadratic
estimate in [Section 6 of the uniform catalogue](../stability/uniform-catalogue.md),
```math
J\le2dl-l^2,\qquad
J+w(w+d)\le \left(2d+\frac{d(d-2)}{d-1}\right)l-\kappa_d l^2,
```
where $`(\kappa_3,\kappa_5,\kappa_6,\kappa_7)=(3/4,5/8,2/3,7/12)`$.
Condition (2) requires the latter bound to be at least $2d$.
In particular the respective cutoffs $10,22,26,34$ for $l$ suffice.
Row 2 has only the empty word.

## 2. Finite reduction in all three parameters

Keep the empty word and every word passing (2) at $u$. For the five
rows the numbers kept are $1,3,9,110,103$. The check in Section 5 gives
```math
m\le5,\quad u\le12,\quad T-mu\le3,\quad
m\gt k\ \Longrightarrow\ T-13(m-k)\lt 1.                           \tag{3}
```
In row 2 the maximum bonus is zero. This list contains a maximizer
under **any** price ceiling. Indeed take one of greatest length among
all partitions of highest score under that ceiling. If the score is
positive the chosen word wins for that target, and for zero the
partition into ones suffices.

For a proposed price $(R,H)$ let $P$ be the greatest bonus, measured
from $D(R,U)$, at any strictly cheaper price. Take the maximum of
the following contributions whenever available.

* At $(R,U)$ use (1) for words with slack less than $H$.
* At $(R-1,U+d)$ use (1) for any slack and subtract $U$.

Indeed a word with $R-j$ in place of $R$, $j\ge2$, contributes at
most $3-jU-d\binom j2\le-U$ for $d\ge3$. For row 2 use zero in place
of three. The empty word at $R-1$ already gives $-U$ when $R\ge1$.
Every price other than $(0,0)$ has at least one cheaper choice.

Let $Z$ be the multiset of bonuses at exactly $(R,H)$ exceeding $P$,
one per feasible word. If nonempty, for
$`P<b\le\max Z`$ put $M=D(R,U)+b$. Then
```math
A=\#\{B\in Z:B\ge b\},\qquad
E=\#\{B\in Z:B=b\}.                       \tag{4}
```
The length plateau endpoint takes $b=\max Z$. For the ordinary endpoint
compare with the [fixed-lattice maximum](../../../03-unrestricted-dimension/01-minimum-sum/fixed-lattices.md).
In rows 6 and 7 at $p=d$ the maximum is only one. Directly for
$`p<d`$ in these rows only $p=d-1$ can have positive score, also one.

All feasibility comparisons stabilize by $R=6$ because both $R$ and
$R-1$ then admit every $m$. Relative to $D(R,U)$ the ordinary
endpoint also stabilizes, since adding one $d$ increases both scores
by the same $p$. For $U\ge13$ only $m=k$ can win outside the empty
word. Section 4 verifies directly that $U=13$ captures all maxima in
this range. This proves the finite reduction used in Section 5.

## 3. Attainment and examples

Each row below specifies a construction for **all** $R\ge6$ by
$`p=dR+U,\ M=D(R,U)+b`$. The last two columns give examples where the
ordinary real minimum is $p/\sqrt d$. A star denotes a length plateau
endpoint and a double star an ordinary endpoint as well.

| $d$ | $(U,H,b)$ | $(A,E)$ | Example $p$ | Example $M$ |
|---:|---:|---:|---:|---:|
| 2 | $(1,0,0)$ | $`(1,1)^{**}`$ | 15 | 49 |
| 3 | $(2,0,-1)$ | $(3,2)$ | 29 | 125 |
| 3 | $(1,0,0)$ | $`(2,2)^{**}`$ | 19 | 51 |
| 5 | $(2,0,0)$ | $`(2,2)^{**}`$ | 82 | 632 |
| 6 | $(5,0,-2)$ | $(9,5)$ | 431 | 15263 |
| 6 | $(6,0,-3)$ | $(8,6)$ | 438 | 15765 |
| 6 | $(4,0,0)$ | $`(4,4)^*`$ | 154 | 1900 |
| 6 | $(4,1,1)$ | $`(2,2)^{**}`$ | 100 | 785 |
| 7 | $(5,0,-2)$ | $(8,5)$ | 2140 | 326043 |
| 7 | $(9,4,1)$ | $(7,6)$ | 2172 | 335884 |
| 7 | $(10,4,1)$ | $`(5,5)^*`$ | 1648 | 193168 |
| 7 | $(5,2,1)$ | $`(3,3)^{**}`$ | 2140 | 326046 |

For example at the ninefold tie the five exact words are
```math
233,\quad2223,\quad222334,\quad223333,\quad233333444.
```
The three words $2222333,22233344,22333334$ score one more, and
the empty word scores two more. The construction in Section 1
specifies the ones and main entries even for these overshoots.
In fact (4) gives $A=9$ only for $(d,U,H,b)=(6,5,0,-2)$ and $R\ge4$.
The only cases with $E=6$ are $(6,6,0,-3)$ for $R\ge4$ and
$(7,9,4,1)$ for $R\ge3$. Five at a length plateau endpoint occurs
only for $(7,10,4,1)$ with $R\ge3$.

To see infinite attainment in the ordinary real problem, put
$t=(dR+U)/\sqrt d$. Require
```math
.98\lt \{\sqrt j\,t\}\lt .99
\qquad(j\in\{1,2,3,5,6,7\},\ j\ne d).
```
These conditions hold for infinitely many $R$. The rotation steps
$\sqrt{jd}$ have distinct nontrivial square classes and hence are
rationally independent together with one. By the
[ordinary formula](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md),
each other row at sum at most $t$ scores at most
```math
\frac{t^2}2-
t\left(\frac{\sqrt j}2+\frac{\{\sqrt j\,t\}}{\sqrt j}\right)+O(1).
```
The coefficient of $t$ in parentheses exceeds $\sqrt7/2$, while
$M=t^2/2-t\sqrt d/2+O(1)$. In its own row any strictly smaller sum
loses at least one index and hence order $R$ points. Thus $g(M)=t$
for all sufficiently large $R$ satisfying the conditions. For each
such example the continuation theorem applies on a positive interval
depending on the example. In particular any prescribed finite number
of examples persists simultaneously for every sufficiently small shift.

## 4. The counts far below the ordinary endpoint

At the winning price $U\ge13$ the sharp bounds become

| $d$ | $A$ | $E$ | Length plateau endpoint | Ordinary endpoint |
|---:|---:|---:|---:|---:|
| 2 | 1 | 1 | 1 | impossible |
| 3 | 2 | 1 | 1 | impossible |
| 5 | 2 | 1 | 1 | impossible |
| 6 | 3 | 2 | 1 | impossible |
| 7 | 3 | 2 | 2 | impossible |

Here is the full rule. Write $L_d=0,0,1,2,2$ in row order. For
$H=0$ and $R\ge1$ the allowed bonuses $b$ run from $1+L_d-U$ to
zero. The empty word always qualifies and is exact only at zero.
At the **lowest** $b$ alone, also include the following exact words.

| $d$ | Extra exact words at $H=0$ | Positive $H$ choices $(H,b,I)$ |
|---:|---|---|
| 2 | none | none |
| 3 | $22$ | none |
| 5 | $223$ | $(3,1,23)$ |
| 6 | $`233,\ 2223`$ | $`(3,1,23),\ (4,2,223)`$ |
| 7 | $`333,\ 2224`$ | $`(4,1,24),\ (4,1,33),\ (5,2,224)`$ |

For positive $H$ these are all the choices, all exact, even if $R=0$.
Indeed in (3) the only surviving nonempty words at $`H>0`$ have $m=0$.
Their feasibility and scores are independent of $U,R$ here. The
successive strict increases above zero in their scores are precisely the
last column. The greatest bonus over all slacks is $L_d$.
At $H=0$ the previous cell $(R-1,U+d)$ therefore gives $P=L_d-U$.
Among $m=1$ words, only $`T>L_d`$ survives and all such words have
$T=L_d+1$. These tests use just the candidates of Section 1.

For the ordinary reference score $H_d(p)$ and $r=p\bmod d$,
```math
H_d(p)-M=\frac{U(U-d)+r(d-r)}{2d}-b .
```
This is positive for $U\ge13$ since $b\le3$. In particular
$H_d(p)-M\to\infty$ forces $U\to\infty$, as (2) bounds $b$ below
by $1-U$ at every winning price. The bounds in this section are attained
also along sequences with $U\to\infty$. Fix any such $U$ at a time
and use the rotation argument of Section 3 with $R$ sufficiently large.

## 5. Reproducing the enumeration

The following Python block prints $d$, the candidate count, the number
of distinct words that actually tie or win, and the four sharp bounds.
The middle two columns are $(1,1),(3,3),(9,3),(110,49),(103,42)$.
The key returned by the generator is $(U,R,H,b)$.

~~~python
from itertools import combinations_with_replacement as words, combinations
from math import comb

def candidates(d, cap):
    for l in range(cap+1):
        for I in words(range(2, d), l):
            q = sum(I)
            m, H = divmod(q-l, d-1)
            u = q-d*m
            k = int(H == 0)
            if l and 2*d*l-l*l+u*(u+d*(2*k-1)) < 2*d:
                continue
            T = sum(i*j//d for i,j in combinations(I, 2))-d*comb(m, 2)
            if l and T-(m-k)*u < 1:
                continue
            assert m <= 5 and u <= 12
            assert T-m*u <= (0 if d < 5 else 3)
            assert m <= k or T-(m-k)*13 < 1
            yield (I, m, H, u, T)

def cells(d, C):
    def eligible(U, R, limit):
        return [T-m*U for I,m,H,u,T in C
                if m <= R and u <= U and H <= limit]

    for U in range(14):
        for R in range(7):
            p = U+d*R
            base = d*comb(R, 2)+R*U
            a, r = divmod(p, d)
            top = d*comb(a, 2)+a*r+int(d >= 6)+int(d >= 5 and r == 0)
            if d >= 6 and p == d:
                top = 1
            for H in range(d-1):
                if R == H == 0:
                    continue
                prev = max(eligible(U, R, H-1)+
                           [B-U for B in eligible(U+d, R-1, d-2)])
                S = {I:T-m*U for I,m,L,u,T in C
                     if m <= R and u <= U and L == H and T-m*U > prev}
                if not S:
                    continue
                peak = max(S.values())
                for b in range(prev+1, peak+1):
                    A = [I for I in S if S[I] >= b]
                    E = [I for I in A if S[I] == b]
                    yield (U, R, H, b), A, E, b == peak, base+b == top

for d, cap in [(2,0), (3,10), (5,22), (6,26), (7,34)]:
    C = list(candidates(d, cap))
    data = list(cells(d, C))
    used = {I for _,A,*_ in data for I in A}
    print(d, len(C), len(used),
          max(len(A) for _,A,E,P,O in data),
          max(len(E) for _,A,E,P,O in data),
          max(len(A) for _,A,E,P,O in data if P),
          max(len(A) for _,A,E,P,O in data if O))
~~~

## 6. The two remaining alphabets

For $d=1$ all four bounds are one. For the abstract partition problem
at $d=4$ they are $4,2,2,2$. Only the first three are attained
infinitely often. This alphabet is separate from the five continuation
rows above.

Write $q=p-n$, $Q=\lfloor p/2\rfloor$. The ordinary maximum is
$\binom Q2$, attained with $Q$ twos and possibly one unit.
For even $p$ this follows from the [sampling inequality](../finite-method.md)
at sum $p/2$. For odd $p$ let $o$ count odd parts and $h$ count twos.
In the expansion of $8S-p(p-4)$ each odd part contributes three,
each two contributes four, and pair remainders are subtracted twice.
Two odd parts have remainder at least one and an odd part paired with
a two has remainder two. Hence
```math
8\left(S-\binom Q2\right)\le(o-1)(3-o)-4h(o-1)\le0 .
```
Thus any winning price has $q\le Q$. If $a,b$ count fours and threes,
there are $q-3a-2b$ twos, and the number of ones is nonnegative
automatically. The score is
```math
G_q(a)-b(q-3a-b),\qquad
G_q(a)=\binom q2+a(p-3q-1/2)+5a^2/2 .
```
When $b\ge1$ this does not exceed $G_{q-1}(a)$, since
$b(q-3a-b)\ge q-3a-1$. Only $b=0$ can win. Strict convexity gives
at most two exact solutions.

Put $q=3T+s$ with $0\le s\le2$ and let $P$ be the previous maximum.
For $s\ge1$ both $0$ and $T$ were available at $q-1$. Interpolating
the quadratic between them gives
```math
G_q(a)-P\le q-1-3a-5a(T-a)/2 .
```
For $`2\le a<T`$ this is nonpositive. For $s=0$ interpolate on
$`[0,T-1]`$ instead to get
$G_q(a)-P\le q-1-3a-5a(T-1-a)/2$ there, nonpositive for
$`2\le a<T-1`$. Thus only $0,1,T-1,T$ can win, including the
short intervals where no interpolation is needed.

For even $T\ge4$ choose $q=3T$, $p=13T/2$ and
$M=\binom{q-1}2+1$. The preceding maximum is $M-1$ and all four
values qualify. For odd $T\ge1$ choose $q=3T+2$, $p=13(T+1)/2$
and $M=\binom q2$. Now $0,T$ tie at the new maximum.
Finally, at the ordinary endpoint an even $p$ forces all twos.
For odd $p$ the displayed remainder bound with $b=0$ requires either
one unit, or three units and no twos. The former forces $a=0$ by
$q\le Q$ and the latter forces $a\le1$. Thus only $p=7$ gives two
longest solutions there, namely $2221$ and $4111$.
