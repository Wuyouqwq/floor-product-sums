# When can a minimizer score exactly the target?

Let $E_M$ be the set of $`0<c<1`$ for which **some** list attaining
$S_c(M)$ scores exactly $M$. Count connected components in $(0,1)$,
allowing singletons. Write $C(k)=\binom k2$ and $M=C(k)+j$,
$1\le j\le k$.

**Theorem.** The sharp bound is **three components**. Every count
from zero to three occurs infinitely often. The only isolated
components are $`\{1/5\}`$ at $M=22,46,79$. At 46 and 79 this is the
entire set.

The frequency estimates in Section 5 show that $E_M$ is empty for
a set of targets of natural density one. For the leading coefficient
of $N_1(Y)$ see [the weighted counting formula](exact-density.md).
For the leading term of $N_2(Y)$ and bounds on $N_3(Y)$ see the
[refined count](../../forward/24-count.md) and the
[first two targets in each row](../../forward/25-two.md).

## 1. Counting runs

Mark each open [piece](pieces.md) by 1 if any minimizer scores $M$,
and by 0 otherwise. The [switch rule](../queries.md#all-minimizers-at-a-switch)
gives the union of both neighboring lists of minimizers at a cut,
apart from four extra lists. In particular the marked pieces include
their endpoints within $(0,1)$, and a run of ones gives one component.

At 11 the extra exact list adjoins a marked piece. At 22, 46 and 79
the extra exact list occurs at $1/5$, between an integer price in
label 2 scoring $24,48,80$, respectively, and pure ones scoring
$28,55,91$. Thus each gives an isolated component. At 22 the first
piece is also marked. At 4 the extra list on the right keeps both
pieces marked. The [small tables](../all-targets.md#3-the-first-66-targets)
give at most one component for every other $M\le66$.

For $`M>66`$ use the [descending path](all-paths.md). Each label gives
one mark, except that label 1 may give several. Its nonpure formulas
all hit $M$, followed by pure ones scoring $C(k+1)$. Thus its marks
add at most one run, and may be compressed to a single bit for
counting runs. Label 4 always hits, as direct substitution gives
```math
4C(n)+(3a+j)n+2C(a)+ja=C(k)+j
```
with the [label 4 counts](../all-targets.md#1-the-formula-for-m66).
Four runs in at most seven bits require all seven labels and the
pattern $1010101$. The fourth bit would be 0, impossible for label 4.
The shorter path at 213 and the isolated point at 79 also respect
the bound.

## 2. A three-component example

Take
```math
k=108\,495\,204\,489,\qquad M=C(k)+2=5\,885\,604\,698\,500\,715\,273\,318.
```
The five strict price minima below suffice.

| $1000kc$ | Winning label | All scores minus $M$ |
|---:|---:|---:|
| 20 | 6 | 0 |
| 90 | 5 | 345244 |
| 170 | 4 | 0 |
| 250 | 2 | 437120 |
| 500 | 1 | 0 |

In fact the seven successive pieces have labels $6,5,4,2,1,1,1$.
With their six cuts $`r_1<\cdots<r_6`$, this gives
```math
E_M=(0,r_1]\ \cup\ [r_2,r_3]\ \cup\ [r_4,r_6].
```

Here is an exact check using [curves.py](../curves.py) from its directory.

~~~python
from curves import C, tests, point, lists_at, pieces

k = 108495204489
M = C(k)+2
v = tests(M)
for b in (20, 90, 170, 250, 500):
    x, = [x for x in v if all(x == y or point(x, y, b, 1000*k) < 0 for y in v)]
    print(b, x[0], [s-M for s, _ in lists_at(M, x)])
w, cuts = pieces(M)
assert [x[0] for x in w] == [6, 5, 4, 2, 1, 1, 1]
assert [any(s == M for s, _ in lists_at(M, x)) for x in w] == [1, 0, 1, 0, 1, 1, 0]
~~~

## 3. Two tests for the infinite constructions

In an integer test of index $p$ and label $d$, write $r$ for the
number of digits $d$, $V=p-dr$ for the sum of the remaining digits
and $z$ for the score among those remaining digits. The score is
$dC(r)+rV+z$. Exactness therefore implies
```math
(2V-d)^2=(2p-d)^2-8d(M-z).                                      \tag{1}
```
The [longest-word table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
allows only $z=0$ for label 2 and $z=0,1,2$ for label 5
(empty word, $23$, $223$) when the deficit $H_d(p)-M$ tends to
infinity. In particular, for $j=2$ impose
```math
k\equiv3,\quad p_2\equiv1,\quad p_5\equiv2
      \pmod {11}.                               \tag{2}
```
Here $M\equiv5$. The right side of (1) is 8 for label 2 and
$10,6,2$ for label 5, all nonsquares modulo 11. These two labels
must miss, even allowing all ties at the winning length.

For $`d\in\{2,3,5,6,7\}`$ put $b_d=(\sqrt d-1)/2$. Choose an index
$p_d$ with $`A_d=p_d/\sqrt d-k`$ in a fixed closed subinterval of
$`(b_d,b_d+1/\sqrt d)`$. For $j=2$ this forces the integer test
at $p_d$ for large $k$, since
```math
H_d(p_d)-M=(A_d-b_d)k+O(1)
```
and the preceding index misses by order $k$. In normalized units and
at bounded $\lambda=kc$, the prices satisfy
```math
T_d-k=A_d+\frac{d-1}{2d}\lambda+o(1).                            \tag{3}
```
Indeed (1) with the actual score in place of $M$ gives $V=O(\sqrt k)$
using the bounded middle words, hence the length is $p_d/d+O(\sqrt k)$.
Expand $(p_d-cn)/\sqrt{(1-c)(d-c)}$ for this length $n$.
The same formula holds for labels 4 and 1 with
$A_4=5/6$, $A_1=4\sqrt5-8$, by their explicit prices.

Use small fixed open neighborhoods of the following intercepts.

| Construction | $A_7$ | $A_6$ | $A_5$ | $A_3$ | $A_2$ |
|---|---:|---:|---:|---:|---:|
| Two components | 1.05 | .95 | .90 | .90 | .861 |
| Three components | 1.05 | .828 | .829 | .90 | .861 |

In the first row the successive winning lines are $4,2,1$.
In the second they are $6,5,4,2,1$, with consecutive crossing
parameters $`.060,\ .17333\ldots,\ .22133\ldots,\ .33308\ldots`$.
Thus strict winners at interior sample points persist by (3).
In the first row, 4 wins already at zero and 3 cannot intervene,
since 2 starts cheaper and the [one-way comparison](switch-thousand.md)
holds through $\lambda=1.91$. After 1 wins the path cannot return.
This gives exactly two components under (2). The required phases
occur for a positive proportion of $k\equiv3\bmod 11$ by
equidistribution of $(k\sqrt d/11)_d$ modulo one. Indeed the square
roots of these distinct squarefree integers and 1 are rationally
independent, and each strict intercept window with a prescribed
residue of $p_d$ gives a nonempty open arc. In the second row it
remains to make label 6 hit.

## 4. Forcing the first hit

Set $\eta=5+2\sqrt6$ and, for $n\ge1$, put
```math
u+v\sqrt6=\eta^{3n+1},\qquad
q=11l,\qquad t=u+2vq,\qquad k=ut,\qquad R=vt,\qquad U=q+3.
```
Since $\eta^3\equiv1\bmod 11$, we have $k\equiv3\bmod 11$.
The identity $u^2-6v^2=1$ gives
```math
6C(R)+RU=C(k),\qquad p_6=6R+U,\qquad
A_6=b_6+\frac{q/\sqrt6-1/2}{(u+v\sqrt6)^2}.
```
Choose $l$ in a fixed interval $`[a v^2,b v^2]`$ with $`0<a<b`$
making $A_6$ close enough to $.828$. This is possible since the
coefficient of $l/v^2$ tends to $11/(24\sqrt6)$. At this index
the word $223$ with $R$ sixes and $U-7$ ones scores $C(k)+2$.
It is longest by the [large-slack rule](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
for $(H,b)=(4,2)$ in label 6. Thus label 6 hits.

We need the other four phases $(k\sqrt d/11)_{d=2,3,5,7}$ in
a fixed open box including the residue conditions (2). As $l$
varies their step vector is $x_n(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$ with
```math
z_n+x_n\sqrt6=(u+v\sqrt6)^2,\qquad x_n=2uv\asymp v^2 .
```

**Claim.** For a set of $n$ with bounded gaps, at least a fixed
positive fraction of these $l$ work.

For each nonzero integer frequency vector $h$, write
$\beta=h\cdot(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$. Then
$\beta\notin\mathbb Q(\sqrt6)$ by the same square-root independence.
For fixed $`B>0`$ call $n$ bad for $h$ if
$`\|x_n\beta\|\le B/x_n`$, using distance to the nearest integer.
No fixed separation $`s>0`$ can occur infinitely often between bad
indices for this $h$. Indeed, with $Z+X\sqrt6=\eta^{6s}$,
```math
x_{n+s}=Zx_n+Xz_n .
```
If both indices are bad, there exist integers
$`A=x_n X\beta+O(1/x_n)`$ and $`D=z_n X\beta+O(1/x_n)`$.
The integers $`z_n D-6x_n A`$ and $`z_n A-x_n D`$ are bounded since
$`z_n^2-6x_n^2=1`$. Along an infinite subsequence fix their values
$P,Q$. Inverting gives $`A=x_n P+z_n Q`$, hence
$X\beta=P+\sqrt6 Q$, a contradiction.

To prove the claim take a nonnegative continuous function bounded
by the box indicator with positive integral. Approximate it uniformly
by a trigonometric polynomial to within a quarter of that integral.
For each of its finitely many nonconstant frequencies the geometric
sum over the $L\asymp x_n$ consecutive choices of $l$, divided by
$L$, has modulus at most $`1/(2L\|x_n\beta\|)`$. Outside the bad
indices this is $O(1/B)$. Choose $B$ large enough that the combined
contribution is less than a quarter of the integral. For $m$ such
frequencies, every sufficiently late block of $m+1$ indices has a
good index for all of them, by the separation just proved. The
average of the continuous function there is bounded below by a
positive constant, proving the claim.

Since $M\asymp v^8$ and the good indices have bounded gaps, for
every large $Y$ we can choose a good $n$ with $v\asymp Y^{1/8}$
and all constructed targets at most $Y$. Indeed $v$ grows by a
bounded factor per step, and we can go back a bounded number of
steps from the largest $n$ satisfying a sufficient bound
$C_0v^8\le Y$. The successful $l$ give $\gg v^2$ distinct targets
with the alternating marks $10101$. This proves a lower bound of
order $Y^{1/4}$ for three components.

## 5. How many targets have a hit?

Let $N_i(Y)$ count $1\le M\le Y$ with exactly $i$ components, for
integer $Y$. Then for every $`\varepsilon>0`$,
```math
\begin{aligned}
 Y-N_0(Y)&=\Theta(Y^{3/4}),\qquad N_1(Y)=\Theta(Y^{3/4}),\\
 Y^{1/2}&\ll N_2(Y)\ll_\varepsilon Y^{1/2+\varepsilon},\\
 Y^{1/4}&\ll N_3(Y)\ll_\varepsilon Y^{1/2+\varepsilon}.
\end{aligned}
```

**At least one hit.** For fixed $k$, set aside $j=1,2,k$.
Only the five nonsquare labels can hit. Each has $`p=\sqrt d\,k+O(1)`$
by the two-index rule, so fixed tails contribute only $O(1)$
targets per $k$. For integer tests the bounded middle words give
$z=O(1)$, and (1) gives $V=O(\sqrt k)$. Each $d,p,z,V$ determines
at most one $M$. Summing $O(\sqrt k)$ over $k=O(\sqrt Y)$ gives
the first upper bound.

For a lower bound take $`\sqrt Y/2<k<\sqrt Y`$ such that
$`.31<p/\sqrt2-k<.33`$ for an integer $p$. A positive proportion
work by irrational rotation. For each choose all
$`.2\sqrt k<V<.3\sqrt k`$ with $V\equiv p\bmod 2$ and put
```math
M=\frac{p(p-2)-V(V-2)}4 .
```
These are distinct integers, with $`.07k<j<.13k`$ for large $k$
by expansion. At label 2 the preceding index misses by order $k$,
and $r=(p-V)/2$ twos with $V$ ones are longest since one fewer
two loses $V$ points. Every competing nonsquare label has normalized
intercept at least $k+b_3-O(1/k)$, by $`H_d(p_d)\ge M-3`$ and the
nonnegative [fixed offsets](../seven-rows.md#fixed-tails-ordered-by-increasing-cost-at-each-residue).
This exceeds $k+.33$, and label 1 costs $k+1$. Thus 2 wins near
zero and hits. We obtain $\gg Y^{3/4}$ targets.

**At least two components.** The lower bounds follow from Sections
3 and 4. For the upper bound, again discard $O(1)$ targets per $k$
for the three exceptional $j$ and all fixed tails. By Section 1 we
need two distinct integer labels $d,e$ hitting the same target.
For each of the boundedly many choices of labels, indices and $z$
values, eliminate $M$ from the two equations (1). This gives
```math
A^2-de B^2=N,\qquad A=e(2V_d-d),\quad B=2V_e-e ,
```
where $N=O(k)$ is fixed and $A,B=O(\sqrt k)$. Since $de$ is
nonsquare, $N=0$ gives only the zero pair.

For clarity, there are $O_\varepsilon(k^\varepsilon)$ possible
pairs when $N\ne0$. Divide out $g=\gcd(A,B)$ with $g^2\mid N$
and write the primitive solution as $(a,b)$, $D=de$,
$`m=|N|/g^2`$. Then $b$ is a unit modulo $m$ and $a/b$ is a square
root of $D$ there. There are $O_D(\tau(m))$ such roots by the
Chinese remainder theorem. Odd prime powers coprime to $D$ have at
most two, and for primes dividing $2D$ the counts are bounded in
terms of $D$ by extracting the fixed prime powers from $D$.
Two solutions with the same $g$ and root have quotient
$(a+b\sqrt D)/(a'+b'\sqrt D)$ in $`\mathbb Z[\sqrt D]`$ of norm 1,
by rationalizing and reducing both numerators modulo $m$.
Up to sign their absolute values are therefore separated by a
fixed factor greater than one, since a positive norm-one unit
greater than one has integer rational part at least 2. They lie
between constant multiples of $k^{-1/2}$ and $k^{1/2}$ by the
nonzero integer norm. This gives $O(\log k)$ possibilities per
group. The divisor bound $\tau(n)\ll_\varepsilon n^\varepsilon$
proves the assertion. Summing over $k$ proves the remaining upper
bounds, and subtracting them leaves $\Theta(Y^{3/4})$ targets
with just one component.
