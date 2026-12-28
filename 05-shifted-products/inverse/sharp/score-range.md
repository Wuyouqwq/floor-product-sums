# Eight different scores for a fixed target

Fix a positive integer $M$. For each $`0<c<1`$, take **all** lists of
minimum sum scoring at least $M$ under
$`B_c(x)=\sum_{i<j}\lfloor x_i x_j+c\rfloor`$. Let $\mathcal S(M)$
be the set of their actual scores, taking the union over the shifts.

**Theorem.** One has $`|\mathcal S(M)|\le8`$. Equality occurs at
```math
M=541\,008\,266\,011\,427\,745
 =\binom{1\,040\,200\,237}{2}+4\,099\,779.
```
Every target attaining eight has the form
$M=7\binom n2+5n-2$ for some positive integer $n$. In fact
```math
\#\{M\le X:|\mathcal S(M)|=8\}
\ \sim\ \frac{\sqrt{10/7}}{432000}
    \left(\frac{3-\sqrt7}2\right)^5\sqrt X .
```
Section 3 proves the asymptotic formula separately.

The [nine-piece example](pieces.md) has seven distinct scores.
Here six pieces suffice to give eight. Scores on consecutive pieces
can decrease even when both pieces have unique minimizers.

## 1. Counting positive excesses

Put $C(k)=k(k-1)/2$, $`C(k)<M\le C(k+1)`$, and call $B_c(x)-M$
the excess. For $`M>66`$ use the [all-target table](../all-targets.md),
including its four corrections to label 2. Each of the labels
$2,3,5,6,7$ has a **single** selected test for all shifts.

The [scores on open pieces](../queries.md#scores-on-open-pieces)
persist up to their endpoints. At [a switch](../queries.md#all-minimizers-at-a-switch)
take the union of the adjacent sets, allowing also score 79 from the
extra list at 79. The remaining isolated lists concern smaller targets.

* Pure ones give $C(k+1)$. The other stable lists, label 4 and the
  extra list at 213 all score $M$. Every fixed tail in the other
  labels gives one score. Of those fixed tails only $A_6$ can overshoot, by one.
* In an integer test of label $d$, a pair of digits $i,j$ scores
  $\lfloor ij/d\rfloor$ whenever the test wins. Thus the excesses
  can be counted directly from the longest partitions at the selected
  index, even when more than one word qualifies.

Here is the key restriction on an integer test. Use the notation of
[the longest-partition proof](longest-ties.md). For index $p$ and
winning length $N$ set
```math
R=\left\lfloor\frac{p-N}{d-1}\right\rfloor,\quad U=p-dR,\quad
D=dC(R)+RU,\quad b=M-D.
```
Across all longest partitions there is **at most one distinct positive
excess**, except in the following cases. The last column gives the
possibilities when there are at least two.

| $d$ | $U$ | $b$ | Positive excesses |
|---:|---:|---:|:---|
| 6 | 5 | $-2$ | 1, 2 |
| 6 | 6 | $-3$ | 1, 3 |
| 7 | 5 | $-2$ | 1, 2 |

Indeed, for $U\ge13$, [Section 4](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
of that proof gives only exact hits and possibly the baseline score
$D$. Otherwise [Section 2](longest-ties.md#2-finite-reduction-in-all-three-parameters)
reduces the question to $0\le R\le6$. Feasibility of the words and
their bonuses relative to $D$, including the comparison with longer
partitions, stabilize by $R=6$. The maximum bonus is three, and
for $R\ge1$ the partition with $R-1$ main digits and $U+d$ ones has greater
length and scores $D-U$. Thus $1-U\le b\le3$, also when $R=0$
by positivity of $M$. The short check in Section 2 prints the table.

It follows that labels 6 and 7 together give at most three positive
excesses, since two from either label must include 1. The total is
therefore at most
```math
\underbrace{2}_{M,\ C(k+1)}
+\underbrace{3}_{2,3,5}
+\underbrace{3}_{6,7}=8.
```
The first 66 targets give at most three scores by direct inspection
of [the small tables](../all-targets.md#3-the-first-66-targets),
also checked below. The extra list at 4 and the isolated additions
at 11, 22 and 46 all score the target.

### A necessary condition for eight

Equality requires both labels 6 and 7 to win and at least one of
the three exceptional rows to occur. By the
[descending path theorem](all-paths.md) and the switch rule,
label 7 must win for all sufficiently small positive shifts.
Write $H_d(dq+r)=dC(q)+qr$ for $`0\le r<d`$. If the exception were
in label 6, its index $p_6$ would satisfy $`H_6(p_6)\le M+3`$
since $U=5$ or $6$. The selected index $p_7$ satisfies
$`H_7(p_7)\ge M-2`$ by the [integer rule](../cert/inverse-menu.md).
Completing squares gives, for $M\ge2000$,
```math
\frac{p_7}{\sqrt7}\ge\frac{\sqrt7}{2}+\sqrt{2M-4}
\gt \frac{\sqrt6}{2}+\sqrt{2M+7.5}\ge\frac{p_6}{\sqrt6}.
```
The strict inequality follows from
$`11.5/(2\sqrt{3996})<(\sqrt7-\sqrt6)/2`$.
Thus label 7 is too expensive already at zero. For $`66<M<2000`$
the same exclusion by some cheaper price at zero is checked below
at the two possible sequences $M=6C(R)+RU+b$.
Only the exception in label 7 remains, giving
$M=7C(R)+5R-2$ and hence the upper estimate $O(\sqrt X)$.

## 2. An exact example

Take the displayed $M$ and $`k=1\,040\,200\,237`$. Each test point
below is strictly inside its piece. The price in original units for
$`d>1`$ is $(p-Nc)/\sqrt{d-c}$. The last piece uses pure ones.
The [descending path theorem](all-paths.md) rules out any further
labels because $`M-C(k)>2`$.

| $1000kc$ | $d$ | $p$ | $N$ | All excesses |
|---:|---:|---:|---:|---:|
| 40 | 7 | 2752111143 | 393158739 | 0, 1, 2 |
| 110 | 6 | 2547959813 | 424689293 | 4047 |
| 200 | 5 | 2325958442 | 465228930 | 14176 |
| 350 | 3 | 1801679662 | 600596346 | 35918 |
| 440 | 2 | 1471065284 | 735559110 | 11221 |
| 500 | 1 | | | 1036100458 |

Run the following from the directory containing [curves.py](../curves.py).
The first loop prints the three exceptional rows, and the last one
compares all prices at each rational point by exact squaring.

~~~python
from sharp.count_below import C, score
from sharp.longest import longest
from sharp.all_paths import early, point
from curves import tests, lists_at, pieces

extra = set()
for d in (2, 3, 5, 6, 7):
    for R in range(7):
        for U in range(13):
            p, D = d*R+U, d*C(R)+R*U
            for b in range(1-U, 4):
                M = D+b
                if M <= 0:
                    continue
                g = longest(d, p, M)
                if not g or (p-sum(g[0]))//(d-1) != R:
                    continue
                e = {score(v)-M for v in g} - {0}
                if len(e) > 1:
                    extra.add((d, U, b, tuple(sorted(e))))
print(sorted(extra))
M = 7*C(6)+5*6-2
assert {score(v)-M for v in longest(7, 47, M)} == {0, 1, 2}

for U, b in ((5,-2), (6,-3)):
    for R in range(27):  # 6*C(27) > 2000
        M = 6*C(R)+R*U+b
        if 66 < M < 2000:
            t = early(M)
            x, = (x for x in t if x[0] == 7)
            assert any(point(x,y,0,1) > 0 for y in t)

for M in range(1, 67):
    B = {s for x in tests(M) for s, _ in lists_at(M, x)}
    assert len(B | {M}) <= 3

k, M = 1040200237, 541008266011427745
assert M-C(k) == 4099779
t = early(M)
for h in (40, 110, 200, 350, 440, 500):
    x, = (x for x in t if all(point(x,y,h,1000*k) < 0 for y in t if y != x))
    scores = sorted(s-M for s, _ in lists_at(M, x))
    if x[0] != 7:
        assert len(scores) == 1
    print(h, x, sorted(set(scores)))

M = C(49917069244)+2
assert len({s for x in pieces(M)[0] for s, _ in lists_at(M,x)}) == 7
~~~

## 3. How often eight scores occur

We count among the necessary targets $M=7C(n)+5n-2$. First we
compute the proportion of $n$ giving the full path of six labels.
Then we show that coincidences of the scores on this path affect
only a set of density zero.

### Six winning prices

Write
```math
p_7=7n+5,\qquad t=p_7/\sqrt7,\qquad 2M=t^2-\sqrt7\,t-18/7 .
```
For $d=6,5,3,2,1$ put
```math
p_d=\lceil t\sqrt d\rceil,\qquad
\delta_d=p_d/\sqrt d-t,\qquad
b_d=\frac1{\sqrt d}-\frac{\sqrt7-\sqrt d}2 .
```
These five gaps $\delta_d$ are jointly uniform in the limit on
the box $\prod_d(0,1/\sqrt d)$, by the independence over $\mathbb Q$
of 1 and the five distinct squarefree radicals $\sqrt{7d}$.
Throughout the calculation of the density we may work away from
finitely many boundary hyperplanes, then let the thickness of their
excluded neighborhoods tend to zero.

First identify the winning indices. For each of the five labels
$`2H_d(p_d)-2M=(\sqrt7-\sqrt d+2\delta_d)t+O(1)`$,
and taking one index less subtracts $2t/\sqrt d+O(1)$.
If $`\delta_d>b_d`$ for some $d$, its baseline at $p_d-1$ qualifies
and costs less than $t$ at zero, excluding label 7 from the start.
If all $`\delta_d<b_d`$, then
```math
H_d(p_d-1)+3\lt M\lt H_d(p_d)
```
for the five labels. In particular $k+1=p_1$ and $`M-C(k)>2`$.
Labels $6,5,3,2$ use integer tests at the displayed indices.
Label 7 always uses $p_7$ for large $n$, since $`H_7(p_7)=M+2`$
and $`H_7(p_7-1)=M+2-n`$. Its longest partitions have excesses
$0,1,2$ by the check at $R=6,U=5,b=-2$ and stabilization.

Put $\delta_7=0$, $\alpha_d=(d-1)/(2d)$. At $c=\lambda/t$
the normalized prices, uniformly for $0\le\lambda\le4$, are
```math
t+\delta_d+\alpha_d\lambda+o(1).
```
This follows by expanding the integer price with length
$p_d/d+O(\sqrt t)$, since $D+3\ge M$ forces $U=O(\sqrt t)$
via $`2dD=p_d(p_d-d)-U(U-d)`$ in Section 1. Beyond this range
only pure ones win by
[stability](../stable-formula.md), since $k/t\to1$ and $`M-C(k)>2`$.

Let $`(d_0,\ldots,d_5)=(7,6,5,3,2,1)`$. The six prices all win
on open intervals precisely when the limiting lines meet in order,
away from the stated boundaries. Explicitly the condition is
```math
0\lt \lambda_1\lt \cdots\lt \lambda_5,\qquad
\lambda_i=\frac{\delta_{d_i}-\delta_{d_{i-1}}}
                {\alpha_{d_{i-1}}-\alpha_{d_i}}.
```
Indeed the slopes strictly decrease and $`\lambda_5<4b_1<4`$
in the ordered case. Each line then wins strictly between the
adjacent crossings. A strict reversal leaves a middle line strictly
above the minimum of its two neighbors throughout. The conclusions
persist under the uniform errors by compactness off the boundaries.

For ordered crossings it suffices to impose $`\delta_1<b_1`$.
In fact $`\delta_2/(\alpha_7-\alpha_2)`$ averages the first four
crossings with weights given by the slope gaps. Including the last
one increases the average. Thus
```math
0\lt \delta_6\lt \delta_5\lt \delta_3\lt \delta_2
\lt (5/12)b_1\lt \min_{d=2,3,5,6} b_d .
```
Set $\lambda_0=0$ and $`v_i=\lambda_i-\lambda_{i-1}`$.
The region is the simplex $`v_i>0`$,
$`\delta_1=\sum_i\alpha_{d_{i-1}}v_i<b_1`$.
The triangular map from $v$ to the five gaps has determinant
$`\prod_i(\alpha_{d_{i-1}}-\alpha_{d_i})`$. Dividing its image
volume by the volume of the original box gives the density
```math
P=\sqrt{180}\frac{b_1^5}{5!}
  \prod_{i=1}^5\frac{\alpha_{d_{i-1}}-\alpha_{d_i}}{\alpha_{d_{i-1}}}
 =\frac{\sqrt5}{432000}\left(\frac{3-\sqrt7}2\right)^5 .
```

### The rounding needed in each row

For $d=6,5,3,2$ the baseline score at $r$ main digits and $p_d-dr$
ones is $`D_d(r)=p_dr-dr(r+1)/2`$. Set
```math
\rho_d=\frac{p_d-d/2-\sqrt{(p_d-d/2)^2-2dM}}d,\qquad
R_d=\lceil\rho_d\rceil.
```
Here $R_d$ rounds the smaller real root of $D_d(r)=M$ upwards.
If $\rho_d$ stays at distance at least $`\eta>0`$ from the integers,
then $`D_d(R_d)-M`$ is of order $\sqrt n$ and $`D_d(R_d-1)<M-3`$
for large $n$. Indeed the derivative at the root is the radical,
of order $\sqrt n$, and $`0<R_d<p_d/d`$. If a longer partition
qualified, a longest one would have $R\le R_d-1$ in Section 1
and score at most $`D_d(R_d-1)+3<M`$. Thus the baseline minimizes
when the row wins. Its excess eventually exceeds two and is less
than the excess of pure ones, of order $n$ off the boundaries.

### Distribution of a single rounding

Let $Q$ be any fixed product of distinct primes at least 11 and set
$L=30Q$. Put
```math
y_{d,n}=\{t\sqrt d/L\},\qquad
y_n=(y_{6,n},y_{5,n},y_{3,n},y_{2,n},y_{1,n}).
```
Again $y_n$ is uniformly distributed. Each $p_d$ modulo $L$ is
given by $\lceil L y_{d,n}\rceil$ modulo $L$, so the five residues
are jointly uniform. For each $d=6,5,3,2$, expanding the radical gives
```math
\rho_d/Q=\frac{p_d}{dQ}-\frac1{2Q}-\sqrt n\,f_d(y_{d,n})+O(n^{-1/2}),
\quad f_d(u)=\frac{7^{1/4}}{Q\sqrt d}
      \sqrt{\sqrt7-\sqrt d+2(\lceil Lu\rceil-Lu)/\sqrt d}.
```
We claim that $`(y_n,\{\sqrt n f_d(y_{d,n})\})`$ is uniformly
distributed for each $d$ separately. Since $dQ$ divides $L$,
$\rho_d$ is then uniform modulo $Q$ in the limit even conditional
on all five residues. In particular $R_d$ is uniform modulo $Q$
under that condition. No joint assertion about two roundings is
needed.

Here is a proof of the claim. Write $f=f_d$ and $e(z)=\exp(2\pi i z)$.
By the Fourier criterion, on $`N<n\le2N`$ consider the mean of
```math
z_n=e(m\cdot y_n+s\sqrt n f(y_{d,n})),
\qquad m\in\mathbb Z^5,\quad 0\ne s\in\mathbb Z .
```
The frequency $s=0$, $m\ne0$ already follows by a geometric sum.
For $\alpha=\sqrt{7d}/L$ choose $1\le h\le\sqrt N$ with
$h\alpha$ differing from an integer by $\epsilon=O(N^{-1/2})$
by the pigeonhole principle. Also $h\gg\sqrt N$, since
$`|7dh^2-L^2a^2|\ge1`$ for the nearest integer $a$ to $h\alpha$.
Along a subsequence let $`h/\sqrt N\to A>0`$ and
$\epsilon\sqrt N\to B$. Such a subsequence exists inside any
sequence tending to infinity.

For fixed positive $j$ the absolute value of the correlation,
$`\left|N^{-1}\sum z_{n+jh}\overline{z_n}\right|`$, tends to
```math
I_j=\left|\int_1^2\int_0^1
e\left(js\left(\frac{A f(u)}{2\sqrt x}
                 +B\sqrt x f'(u)\right)\right)\,du\,dx\right|.
```
Indeed the linear phase contributes a constant factor of modulus
one. Taylor expansion at $x=n/N$, $u=y_{d,n}$ gives the stated
phase uniformly except within $O_j(N^{-1/2})$ of one of the
finitely many jumps at multiples of $1/L$, affecting $o(N)$ terms.
The pair $(n/N,y_{d,n})$ is uniformly distributed on this rectangle
by applying the rotation estimate on each subinterval
of $`[1,2]`$. For fixed $u$, the phase inside parentheses has at
most one stationary point in $x$ since $`A f(u)>0`$. Splitting there
and integrating away from it gives decay as $j\to\infty$. Hence
$I_j\to0$ by dominated convergence. Averaging the $J$ translates
by $0,h,\ldots,(J-1)h$ changes the mean by $o(1)$ for fixed $J$.
Cauchy–Schwarz bounds the limiting upper squared modulus by
$`1/J+(2/J)\sum_{j=1}^{J-1}I_j`$, which tends to zero. This proves
the claim on these blocks and hence on initial intervals.

### Excluding equal scores

Inside the six-label region it remains to distinguish the four
integers $`D_d(R_d)`$. We bound collisions even without conditioning
on this region. For a prime $\ell\mid Q$ complete the square modulo
$\ell$ to get
```math
8D_d(R_d)\equiv a_d-dx_d^2,\qquad
a_d=(2p_d-d)^2/d,\qquad x_d=2R_d+1-2p_d/d .
```
For distinct $d,e$ among $6,5,3,2$, equality requires
$`d x_d^2-e x_e^2=a_d-a_e`$ in this field.
When $`a_d\ne a_e`$, at most $(\ell+3)/2$ residues of $R_d$ can
work even allowing $R_e$ to vary freely. Indeed the conic has
at most $\ell+1$ points. If it has a point, the tangent there
contributes no other point and the other $\ell$ lines through it
each contribute at most one, since the conic is nonsingular.
At most two $x_d$ admit $x_e=0$ and other admissible $x_d$ give
two points each.

By the single-rounding result, $`(p_d,p_e,R_d)`$ is jointly uniform
modulo $Q$ in the limit. The exceptional event $`a_d=a_e`$ occupies
at most $2/\ell$ of the residue pairs, by fixing $p_d$ and solving
the quadratic in $p_e$. Thus the fraction of triples passing this
necessary test modulo $\ell$ is at most
$2/\ell+(\ell+3)/(2\ell)\le9/11$. The Chinese remainder theorem
bounds the upper density of a collision by $(9/11)^s$ if $Q$
has $s$ prime factors. Taking $s$ arbitrarily large proves density
zero for each of the six pairs.

The four distance conditions together fail on an upper proportion
at most $8\eta$. Letting $\eta\downarrow0$ now gives density $P$
among $n$ for eight different scores. Finally
$M=7C(n)+5n-2\sim7n^2/2$, so
```math
\#\{M\le X:|\mathcal S(M)|=8\}
\ \sim\ \frac{\sqrt{10/7}}{432000}
    \left(\frac{3-\sqrt7}2\right)^5\sqrt X .
```
