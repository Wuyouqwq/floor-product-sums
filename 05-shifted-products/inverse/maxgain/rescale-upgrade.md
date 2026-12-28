# Mixed rescaling from a tenth of the mass at $k=10^4$

**Theorem.** The complete selection rule of
[all nonintegral optimizers, Section 1](all-nonintegral.md) holds for
```math
k\ge 10^4,\qquad 0\lt ck\lt L=6-2\sqrt2,\qquad
nQ_d\ge k/10,\qquad d\in\{2,3,5,6,7\}.
```
Here $N=C(k)+j$, $1\le j\le k$, and $n$ counts all exact copies
of $Q_d$ in a given minimum-sum vector reaching $N$. In particular
the rule retains every tie, including vectors scoring above $N$.
The block hypothesis is the only concentration assumption.

Use the notation of [mixed rescaling](mixed-rescaling.md), with
$p$ in place of its integer sum $M$. Thus $Q=Q_d$,
$a_i=(i-c)/(1-c)$ for $i\ge1$, $f(v)=\lfloor(1-c)v+c\rfloor$,
$\gamma=1-d/Q^2=c(d-1)/(d-c)$. Drop zero entries.
Write $T$ for the least mass, $B$ for the actual score and
$D=T^2-2B$. As in [the strict comparison](all-nonintegral.md),
```math
k\lt T\le k+1,\qquad D\le3k+1,\qquad
T'\lt T\ \Longrightarrow\ B'\lt N\le B.
```
On the tail put $`b_i=f(Qy_i)`$, $`z_i=Qy_i`$ for $`b_i<d`$ and
$`z_i=dy_i/Q`$ otherwise, $`e_i=z_i-b_i`$, $P=\sum b_i$,
$p=dn+P$, $E=\sum e_i$, $`U=\sum_{b_i<d}z_i`$ and $\beta=\gamma U$.
We use
```math
\begin{aligned}
X&=dT/Q=p+A,\quad A=E-\beta,\quad h=\lceil X\rceil-1-p,\\
R&=2dB-p(p-d)=\sum b_i(d-b_i)+2\sum_{i\lt j}g_{ij},\\
g_{ij}&=df(y_i y_j)-b_i b_j\le b_i e_j+b_j e_i+e_i e_j,\\
D&=\gamma T^2+(d+2A)T/Q-A-A^2/d-R/d .
\end{aligned} \tag{1}
```
In particular $`h<A\le h+1`$. The construction at $p+h$ with
main entries and at most $d-1$ copies of $1/Q$ gives
$`B>H_d(p+h)`$. Also $`E<27`$. Indeed the diagonal and the mutual
losses on entries below 1 contribute at least $T-1/4$ to $D$,
since their combined mass $w$ contributes $w^2\ge w-1/4$ and
the other diagonal entries contribute at least their masses.
The block-to-tail losses contribute at least $2nE$ separately.

## 1. A quadratic bound when $`A>0`$

Suppose $h\ge0$. In particular $R\ge0$. Call a tail entry good
if $1\le b_i\le d+1$, $b_i\ne d$, and $e_i\le 1/a$, where
$a=2d+3$. Let $r$ count these entries. On good pairs the product
increment is at most $`2(d+1)/a+1/a^2<1`$. Thus in the sum bounding
$R$ by (1) we may subtract at least
```math
r^2-(d-1)r. \tag{2}
```
Indeed the ordered sum of $`b_i b_j\bmod d`$ including the diagonal
is at least $r^2$. For primes each term is positive. For $d=6$
the residues $2,4$ with combined count $u$ and residue 3 with
count $v$ contribute at least $2u^2+3v^2\ge(u+v)^2$ between them,
and all other products have nonzero residue. The diagonal costs
at most $(d-1)r$. The same argument works for any subset of
nonzero residues with product increments below 1.

Let $m=\max b_i$, with $m=0$ on an empty tail, and $Z=m+E$.
The number of tail entries in class $d$ satisfies
```math
n_d\le 4EZ/d .
```
If there is such an entry then $`Z>d`$. At most $2EZ/d$ of them
have $`e_i>d/(2Z)`$. Any positive tight neighbor $j$ of a remaining
one lies in the tail and scores more than $b_j$, since $`y_i>Q`$.
Thus $`d\le g_{ij}\le d e_j+Z e_i`$, giving $e_j\ge1/2$.
The selected entries have no tight edges to one another. By the
[tight-edge multipliers](../stable-formula.md) their mass is at
most the mass of their neighbors, at most $2E QZ/d$.

Set
```math
\begin{gathered}
t=(d-1)a+1,\quad
c_0=\frac{2\gamma\sqrt d(0.9k+1)}{1-\gamma},\quad
F=(d+2)^2/4+c_0(d-1),\\
J=F+d-1,\qquad K=8(d+2)+aF+c_0,\\
V_h(r)=\frac{h+1+\gamma(d-1)r}{1-\gamma t}.
\end{gathered}
```
Then
```math
\begin{aligned}
U&\le(d-1)r+tE,\qquad E\le V_h(r),\\
R-2hP&\le25E^2+KE+Jr-r^2
\le W_h(r):=25V_h(r)^2+KV_h(r)+Jr-r^2. \tag{3}
\end{aligned}
```
In fact $P\le\sqrt d(0.9k+1)/(1-\gamma)$, so
$2(E-h)P\le2P+c_0U$. The positive classes up to $d+1$ other
than $d$ have count at most $r+aE$, each contributing at most
$(d+2)^2/4$ to $`\sum b_i(d+2-b_i)`$. Retain the negative term
$-m(m-d-2)_+$ if $`m>d+2`$. It combines with
$2d n_d\le8E(m+E)$ to give at most $8(d+2)E+24E^2$.
The remaining $E^2$ comes from (1), and (2) gives (3).

Here are upper bounds for use in (3). For each column headed by
$h\ge1$ the quantity bounded is $`\max_r W_h(r)/h`$.

| $d$ | $h=1$ | $h=2$ | $h=27$ | $`\max_r W_0(r)`$ | $U$ at $h=0$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 310 | 270 | 830 | 140 | 25 |
| 3 | 670 | 510 | 970 | 365 | 80 |
| 5 | 2480 | 1690 | 1580 | 1635 | 336 |
| 6 | 4180 | 2770 | 2080 | 2880 | 559 |
| 7 | 6580 | 4260 | 2750 | 4690 | 860 |

For reproduction substitute $k=10000$, $c=3.172/k$ in $\gamma$
and $c_0$, which bounds both parameters from above. Write
$W_h(r)=u+vr-wr^2$ with $`w>0`$. Use $u+v^2/(4w)$ for the maximum,
and at $h=0$ use $r\le(v+\sqrt{v^2+4wu})/(2w)$ and $E\le V_0(r)$
for $U$. All rounding is outward. The quotient of the maximum
by $h$ is convex for $`h>0`$, being a positive quadratic in $h$
divided by $h$ with positive constant term.

If $h\ge1$, comparison at $p+h$ gives
```math
(R-2hP)/h\gt 2dn+h-d\ge0.2k\sqrt{d(1-\gamma)}+1-d .
```
The table excludes all possibilities except $d=7$, $h=1$.
For this case $ck\le0.6$ gives $`\max_r W_1(r)<1870`$ by the same
substitution. For $`ck>0.6`$ use row 2 at
$\lceil2T/Q_2\rceil-1$. Its strictly smaller cost gives
```math
D\le\gamma_2 T^2+4T/Q_2-3.5,\qquad \gamma_2=c/(2-c), \tag{4}
```
by $H_2(v)\ge v(v-2)/4$ and integer scores.
Substitution of $A=1+x$, $`0<x\le1`$, in (1) gives
```math
R-2P\gt 2dn+1-d+dT\big((\gamma-\gamma_2)T+d/Q-4/Q_2\big).
```
Here the omitted $x$ term is $`x(2dT/Q-d-x)>0`$.
The bracket exceeds $`0.6(5/14)+2.645-2\sqrt2>0.030`$,
so the bound exceeds 6580. This proves $h=0$ whenever $`A>0`$.

## 2. Direct splitting when $A\le0$

This branch uses the excess above the shifted label thresholds.
Let $l$ count $`0<b_i<d`$, and put $\tau=c/(d-c)$,
$`x_i=(1-c)Qy_i+c`$. Define $`v_i=x_i-b_i`$ on these $l$ entries
and $`v_i=e_i`$ elsewhere. Write $\eta=\sum v_i$. Since
$`dy_i/Q=(1+\tau)x_i-d\tau`$, we have
```math
(1-\gamma)\eta\le A+\tau\sum_{0\lt b_i\lt d}(d-b_i)
\le\gamma l,\qquad A\ge-\gamma l . \tag{5}
```
For two positive labels the exact identity is
```math
d((1-c)y_i y_j+c)=x_i x_j+\tau(d-x_i)(d-x_j). \tag{6}
```
Among the $l$ entries at least $r\ge l-2d\eta$ have
$v_i\le1/(2d)$. On those pairs the increment in (6) is at most
$`(d-1)/d+1/(4d^2)+\tau d^2<1`$. Since
$`y_i y_j\ge(1-\gamma)b_i b_j/d`$, the remainder estimate (2)
now bounds the actual mutual losses. The diagonal contributes at
least $T-0.251l$, as each positive low label can cost at most
$1/4$ and the entire class-zero mass is at most $`\eta/Q<0.001l`$
when $`l>0`$. Thus
```math
(1-\gamma(d-1)^2)r^2-(d-1)r
\le d(2k+1+0.251l).
```
Since $`\gamma<2.72/k`$, $r\ge0.996l$. The last inequality forces
$`l<4\sqrt k`$ by substitution at $4\sqrt k$ and monotonicity
thereafter. Hence $`-0.11<A\le0`$, $h=-1$ and $`\eta<0.11`$.

Split labels $b=ad+s$, $`0\le s<d`$, into $a$ mains and, if
$`s>0`$, one $a_s/Q$, discarding class zero. This is the split of
[mixed rescaling, Section 3](mixed-rescaling.md). Between groups
it gives $`\lfloor b_i b_j/d\rfloor`$ by the residual identity,
since $`\tau d^2<1`$. No loss is possible for $`b_i,b_j\le d`$.
Indeed for positive labels below $d$ the increment in (6) is
at most $`d\eta+\eta^2+\tau d^2<1`$. For $`b_i<d\le b_j`$,
```math
df(y_i y_j)\le(b_i+v_i)(b_j+v_j)
```
by (6), $`x_j\le z_j`$ and the sign of its correction, using (1)
instead if $b_i=0$. This bound also holds if both labels are
at least $d$. A zero label paired with a low label scores zero
by $z_i\le\eta$ and $`z_j<d`$.

Put $`W=\sum_{b_j>d} b_j`$ and let $u$ be the sum of $v_i$ on
$b_i\le d$. Each loss of $m\ge1$ units satisfies $m\le g_{ij}$
by integrality. For fixed $`b_j>d`$ the total loss against labels
at most $d$ is therefore bounded by
```math
\frac{b_j u}{1-(d+\eta)v_j}\le b_j(u+v_j),
```
since $`(d+\eta)(u+v_j)<1`$. On pairs above $d$ sum (1) directly,
giving at most $`\sum_{b_j>d} b_j(\eta-u-v_j)+\eta^2/2`$.
If $`W>0`$ the total loss is below $W/8$, since $W\ge3$.
The internal gain $dC(a)+as\ge b/(d+1)$ on each $`b>d`$ pays
for it. Thus the split never lowers the score. By strict comparison
no mass can be saved. Every tail entry already equals $a_b/Q$
with $`1\le b<d`$, since $`a a_d+a_s<a_b`$ for $`b>d`$ (use $a_0=0$)
and the exact copies of $Q$ have been removed from the tail.
The full integer tie rule now follows from
[Section 3 of the nonintegral classification](all-nonintegral.md).

## 3. Entering the ordinary local ranges when $`A>0`$

We have $`0<A\le1`$ and $`H_d(p)<N`$. For $d=2$, $E\ge1$ is
impossible. Take the smallest integer $`\ell>U`$ of parity $p+1$,
so $`\ell\le U+2<27`$. The profile at $p+1$ with $\ell$ labels 1
and the remaining labels 2 has scaled cost
$`p+1-\gamma\ell<p+E-\beta`$. Its score exceeds $B$ since
$`H_2(p+1)-H_2(p)\ge n>(27^2+140)/4`$, by (3).

For $d\ge3$ use (1) and (4) to obtain
```math
\begin{aligned}
E&\le 2Q/Q_2-d/2+\beta-(\gamma-\gamma_2)QT/2\\
 &\hspace{12mm}+\frac{Q}{2T}(R/d+A+A^2/d-3.5)\\
 &\le\sqrt{2d}-d/2+\frac{1.001(R-2d)_+}{2\sqrt d\,k}.
\end{aligned}\tag{7}
```
Indeed $2Q/Q_2\le\sqrt{2d}+4c$, $\beta\le860c$ and
$`(\gamma-\gamma_2)QT/2\ge ck(d-2)/(4\sqrt d)>1400c`$.
This already gives $`E<1`$.

For a second bound let $`E<e\le1`$. In (2) use $a=2d+3$ as
before, or $a=2d-1$ if $e\le1/2$, omitting $d+1$ from the
good classes in that case. Put
```math
F=(d+2e)^2/4,\quad s=\lceil ae\rceil-1,\quad
K=3+2d\,\mathbf1_{\{e\ge2(\sqrt{d(d+1)}-d)\}}+Fs.
```
Then
```math
0\le R\le K+(F+d-1)r-r^2,\qquad U\le(d-1)(r+s)+e. \tag{8}
```
To see this, pairs of classes below $d$ with class $d$ have
$g_{ij}\le0$ by the integer gap. Within class $d$ at most one
pair has positive gain, at most $d$, and the sum of its errors
is at least $2(\sqrt{d(d+1)}-d)$. Two such pairs cannot be
disjoint, and at a common endpoint each partner would need
$`e_j\ge d(1-e_i)/(d+e_i)>(1-e_i)/2`$.
For $`b_i>d`$, $b_j=d$, a positive gain is at least $d$ and
```math
g_{ij}\le d e_i+(b_i+e_i)e_j
\quad\Longrightarrow\quad g_{ij}\le (b_i+e_i)e_j/(1-e_i).
```
Summed over class $d$, this costs at most $`(b_i+1)e_i`$ beyond
$`b_i\sum_{b_j=d}e_j`$. The other edges use (1), with the saving
(2). The terms $`-2b_i e_i`$ from excluding self-pairs leave
at most $`2E+E^2<3`$ in total beyond
$`\sum_{b_i\ne d} b_i(d+2e-b_i)`$ and the possible class-$d$
pair. This proves (8).

The table uses (3) and (7) for the starting value $e$, then
(8) and (7) for the next one. For row 2 use $`E<1`$ directly.
Each $U$ bound uses the **integer** part of the positive root
in (8).

| $d$ | $e$ | $`R<`$ | $`U<`$ | next bound on $E$ |
|---:|---:|---:|---:|---:|
| 2 | 1 | 38 | 15 | 1 |
| 3 | 0.961 | 74 | 41 | 0.952 |
| 5 | 0.700 | 146 | 113 | 0.667 |
| 5 | 0.667 | 133 | 105 | $2/3$ |
| 6 | 0.524 | 166 | 141 | 0.472 |
| 6 | 0.472 | 136 | 126 | $7/15$ |
| 7 | 0.332 | 169 | 163 | $1/4$ |

In particular for $d=6$ the last use of (7) gives
$`\sqrt{12}-3+1.001(136-12)/(20000\sqrt6)<0.46664`$.

## 4. Two small changes to the ordinary checks

Apply the ordinary local results linked in
[the uniform catalogue, Section 5](../stability/uniform-catalogue.md)
to the entries $z_i$ and $n$ copies of $d$. The integer sum is $p$
and the ordinary score with divisor $d$ is at least $B$. We record
the precise extensions of the finite checks needed below.

* In [row 2](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md)
  the first-point checks actually cover $`E<193/256`$ for even
  and $`E<208/256`$ for odd $p$. The sole use of the respective
  cutoffs in the search is the bound 192 or 207 on the sum of
  $\lfloor256e_i\rfloor$. The hand argument still has $`E<0.92`$.
* In [row 3](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md)
  use $`e_*=19/20+40/10240`$ for the first and third checks and
  $e_0=1/2+100/10240$ for the boundary check in
  [the endpoint proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md).
  In the original program replace the assignment to $A$ and
  the test beginning with the condition $h=12$ by the following
  respective lines, keeping the indentation and the test body.

  ~~~python
  A, step = a*D//20 + (100 if h == 6 else 40), D//10
  if (h == 12 and sorted(b for b,l,u in H) == [1,2,2,4]) or (h == 6 and sorted(b for b,l,u in H) in ([1,2],[1,2,2])):
  ~~~

  The four counts in the original order of calls are
  $(3664,804,1876,0)$, $(537,25,25,10)$ and
  $(12160,1737,3291,51)$. The prefix, deletion and pair arguments
  still use $`E<1`$. For clarity, the large-label bracket in that
  proof is at most
  $`\displaystyle b(3+2e-b)+2(1-\sqrt{(b+1)(1-e)})_+^2,`$
  by maximizing in the fractional part. At $`e=e_*`$ it is
  negative for $b\ge5$ and below $-6$ for $b\ge6$.
  At $e=e_0$ it is below $-11.8$ for $b\ge6$, while
  $`S_A+2CX<18-2(e_*-e_0)<17.12`$ if $C\ge1$ by the first
  check, and this small term is zero for $C=0$.
  Thus a label at least 6 is excluded in each relevant test.
  In the four-entry hand calculation a class-2 pair scoring 2
  would now leave fractional part below $0.055$ on class 1,
  still impossible since $`1.055\cdot2.477<3`$.
  The other edge upper bounds $1,2,3$ remain unchanged.
  This proves the ordinary table for large padded $p$ through
  $`E<e_*`$, and the first-point carry test through $`E<e_0`$.

Let $\Delta=B-H_d(p)\ge1$ and let $\varepsilon$ be the ordinary
minimum offset for this increment and residue. All the local
patterns can be padded since $`n>370`$. A zero offset is impossible,
as the corresponding integer profile has scaled cost at most
$`p<X`$. In particular row 7 is excluded. Use the corresponding
fixed tail $Y$ from the [seven-row table](../seven-rows.md),
and put $`\varepsilon_Y(c)=d\sum_{y\in Y}y/Q-\sum_{y\in Y}f(Qy)`$.
The scores persist by
[the explicit continuation, Section 1](../stability/explicit-continuation.md),
which applies for $c\le0.001$. Since the tail reaches $B$,
```math
0\le E-\varepsilon\le\gamma U+\varepsilon_Y(c)-\varepsilon. \tag{9}
```
The lower bounds on $\varepsilon$ are inclusive. Both upper bounds are strict.

| $d$ | lower bound on $\varepsilon$ | $`ck<`$ | $`E-\varepsilon<\zeta`$ |
|---:|---:|---:|---:|
| 2 | 0.75 | 1.07 | 0.0011 for $`A_3,A_5`$, 0.0012 otherwise |
| 3 | 0.5 | 1.07 | 0.004 |
| 5 | 0.25 | 0.72 | 0.0065 |
| 6 | 0.4 | 0.31 | 0.004 |

For the third column first take $`\gamma_*=(d-1)3.172/(dk-3.172)`$.
Use (1) and the final bounds on $R,U$ from (8) in
```math
(1-1/d)ck\le 3+\frac{2.5+R/d}{k}
 -(d+2\varepsilon-2\gamma_* U)\sqrt{(1-\gamma_*)/d}.
```
For the last column the scaled high and unit low of the rational
tails are $d(d-1-c)/(d-c)$ and $d(1-c)/(d-1-c)$, both decreasing.
The entries in the row-5 irrational families are
$5\sqrt{(2-c)/(5-c)}$ and $5(2-c)/(5-c)$ in these units,
also decreasing.
For $G$ the scaled list is
```math
\left(\frac{3\sqrt{(1-c)(2-c)}}{3-c},
\ 3\sqrt{\frac{1-c}{2-c}},\ 3\sqrt{\frac{1-c}{2-c}},
\ 3\sqrt{\frac{2-c}{1-c}}\right).
```
Its sum has derivative below 2. For $A_s$ the sum is
$2s\sqrt{(5-c)/(2-c)}+2\mathbf1_{s\le4}\sqrt{(2-c)/(5-c)}$,
with derivative at most $0.476s$ throughout $0\le c\le0.001$.
These estimates give the table by (9). In particular the first
two row-2 offsets plus $0.0011$ are below $193/256,208/256$
respectively.

## 5. Projection after merging

Merge ordinary tail entries with product below $d$ by addition
until all pair products are at least $d$. The sum of integer
parts and $E$ are unchanged, and the score cannot decrease.
Call the resulting sums $T_I$. We claim that each can be assigned
an ideal $v_I$ with the same integer part, with
```math
|T_I-v_I|\le0.026,\qquad v_I\le7,\qquad
\sum_I\{v_I\}=\varepsilon . \tag{10}
```
We use the ordinary reductions in
[mixed rescaling, Section 5](mixed-rescaling.md), doing all
mergers before deletions. Deleted entries have total fractional
part at most $\zeta$, since the remaining pattern needs at least
$\varepsilon$. In row 3 deletions preserve the lower bound on
$6\Delta+r(3-r)$, where $r=p\bmod3$, which suffices for this
assertion by the two row-3 tests. Assign deleted entries their
integer parts as ideals.

**The two rows with $\sqrt{10}$.** The row-2 tests still apply
by Section 4. The row-5 irrational offsets plus $0.0065$ are
below $1/2,2/3$ respectively. The ordinary tests leave the
cliques of highs with pair products at least 10, allowing one
deficiency on six highs. The possible additional low has ideal
$4/\sqrt{10}$ in row 2 or 2 in row 5. By the high-sum argument
of mixed rescaling, each high differs from $\sqrt{10}$ by at
most $4\zeta$ and the low differs from its ideal by at most
$2\zeta$. The only deletions in row 5 are of class 5.

In row 2 restore the deleted even labels in reverse order.
Assuming all restored entries so far have label 2, all present
entries have labels at most 3 and fractional parts below $0.28$.
An entry of label zero and fractional part at most $\zeta$ could
not have survived merging. Restoring $2h+u$, $h\ge1$, $u\le\zeta$,
changes the increment by
```math
\sum_i\left\lfloor h\{T_i\}+u T_i/2\right\rfloor-h(h-1)
```
over the present entries, with exact padding contributing zero.
For $h=1,2$ all floors vanish. For $h\ge3$ their sum is at
most $hE/(1-2\zeta)$ by the integer gap, so the increment
decreases by at least 2. This also holds for $h=2$.
Even the six-high case allows a loss of at most 1 in total,
and every restoration has nonpositive effect by the deletion
rule. Thus only label 2 can be restored.

**The second point of row 3.** The enlarged check gives
$(2,3,3,6)/\sqrt2$. The weighted triangle inequalities of
mixed rescaling give errors at most $6\zeta$. All deleted
labels are at most 5 by Section 4.

**The rational offsets.** A carry of labels $(a,b)$ with
product at least $(a+\varepsilon)b$ is necessary for the
following respective triples $(d,a,b)$,
```math
(3,1,2),\quad(5,1,4),\quad(5,2,4),\quad(6,2,5).
```
For row 3 this follows from the enlarged check and merging.
For row 5 use the endpoint checks at $22/84,43/84$ as in
mixed rescaling. The present errors fit strictly inside both
cutoffs, and all merged labels are at most 7.

For row 6 use the [ordinary quadratic estimates](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md).
In their notation $C\ge29$. In the absence of a $(2,5)$ carry,
the two applicable upper bounds for $Q(\lambda)$ at $2/5$
are at most 28 and those at $7/15$ at most $452/15$.
Interpolate linearly for each fixed count vector and endpoint
of $\lambda$, using $e=0.404$. It gives
$`C\le28+0.06(452/15-28)+0.404^2<29`$.
Also no merged label $m\ge8$ is possible. In the proof of
inequality $`(*)`$ there, keep the additional saving
```math
m(m-6-14/15)-(2m+1)\mathbf1_{m\gt 12}
```
from that label's diagonal and its edges to class 6.
This is at least $8(2-14/15)$, whereas even the largest bound
before this saving is $`107/3+(7/15)^2<36`$.

For each required carry write the pair as $a+x,b+y$. Then
```math
x+y\ge\varepsilon,\qquad
y\le\frac{b\zeta}{b-a-\varepsilon-\zeta},
```
by expansion and $x+y\le\varepsilon+\zeta$.
The bound for $y$ is at most $4.04\zeta,2.7\zeta,2\zeta$
in rows 3, 5, 6 respectively. Assign $a+\varepsilon,b$
to this pair and use integer parts elsewhere. This proves (10).

For all these ideals the gap from $`v_Iv_J`$ to the next strictly
larger **multiple of $d$** is at least 1. For integer products
this is immediate. In the rational cases pair the single low
with integers up to 5 in row 3 and up to 7 in rows 5 and 6.
The remaining gaps are at least $d/(d-1)$ since the low is
$d/(d-1)$ or $2d/(d-1)$. In the irrational cases one checks
the sets $`\{2,\sqrt{10},4/\sqrt{10}\}`$,
$`\{2,5,\sqrt{10}\}`$ and $`\{3,\sqrt2,3/\sqrt2,3\sqrt2\}`$
respectively, omitting self-pairs of singleton entries.
Here for the second point of row 3 all deleted labels are 3,
since the reduced and original values of $6\Delta+r(3-r)$
are both 12, and class zero cannot pair with the retained low.
The product error is at most $`14(0.026)+0.026^2<1`$.
Consequently every ordinary group score survives projection.

## 6. The individual coordinates and all ties

The projected groups have exactly the minimum ordinary offset.
They must form one of the ordinary equality patterns in
[Section 5 of the catalogue](../stability/uniform-catalogue.md),
possibly with extra copies of $d$. A split low cannot already
occur as two separate groups, since its two halves would have
product below $d$ even with the errors in (10).
For distinct groups
```math
\sum_{i\in I,j\in J} f(y_i y_j)
\le\lfloor T_I T_J/d\rfloor\le\lfloor v_I v_J/d\rfloor.
```
Every internal edge scores zero. All displayed inequalities
are equalities except for at most one missing unit in the
six-high case of row 2 with $\Delta=2$. This follows from the
ordinary tables at the exact minimum offset.

It remains to check which groups can have several original
members. Every original entry has a positive edge by minimality.
No original label is zero. Indeed an entry of label zero would
be at most the largest fractional part of a group, while any
partner is bounded by the largest group or $d$ in the scaled
coordinates. Upper bounds for these two quantities in rows
2, 3, 5, 6 respectively are
```math
(0.30,3.2),\quad(0.53,4.3),\quad(0.53,5.1),\quad(0.43,6.1).
```
Their products are below $d$. These bounds follow from (10)
and the ordinary equality list.

Consider the last merger inside any given group, keeping all
other groups whole. The two child labels are positive, add to
the parent label and have product below $d$. Their actual
fractional parts add to the parent's fractional part.
The table shows the splits that necessarily lose a unit against
a whole external partner. In the table $z=\sqrt{10}$, and
labels in the split column denote integer parts.

| row and pattern | split | partner ideal | upper sum of the two floors | required |
|---|---|---|---:|---:|
| 2 | $2=1+1$ | $z$ | 2 | 3 |
| 3, rational | $2=1+1$ | $3/2$ | 0 | 1 |
| 3, rational | $3=1+2$ | 2 | 1 | 2 |
| 3, second | $2=1+1$ | $\sqrt2$ | 0 | 1 |
| 3, second | $3=1+2$ | $\sqrt2$ | 0 | 1 |
| 5, irrational | $2=1+1$ | $z$ | 0 | 1 |
| 5, irrational | $3=1+2$ | $z$ | 1 | 2 |
| 5, irrational | $5=1+4$ | $z$ | 2 | 3 |
| 5, rational | $4=1+3$ | $5/4$ or $5/2$ | 0 or 1 | 1 or 2 |
| 5, rational | $4=2+2$ | another 4 | 2 | 3 |
| 5, rational | $5=1+4$ | 4 | 3 | 4 |
| 6 | $5=1+4$ | $12/5$ | 1 | 2 |
| 6 | $6=1+5$ | 5 | 4 | 5 |

For example the second row-3 pattern has child bounds
$1+3/\sqrt2-2+0.026$ for a split class 2, and
$1+0.026,2+0.026$ for a split class 3. Multiply by
$\sqrt2+0.026$ in both cases. All other rows follow by
the same substitution of $`\{v_I\}+0.026`$ for a child's
fractional part and $v_J+0.026$ for its partner.
Further splitting cannot recover a loss by superadditivity
of the floor. In row 2 the loss occurs against every high,
so even one permitted deficiency cannot pay for the split.
The only splits left are $2=1+1$ for the rational lows
$5/2,12/5$. Their two children must each score 1 against
each high, since neither can score 2. No further split is possible.

An extra singleton assigned ideal $d$ has label $d$ and could
be lowered to $Q$ without losing any required edge, contradicting
minimality. Thus the individual requirements are precisely those
in [the nonintegral classification, Section 4](all-nonintegral.md).
Its strict mass comparisons and uniqueness in logarithmic
coordinates now apply, with the numerical margins of
[explicit continuation, Section 1](../stability/explicit-continuation.md).
This removes a combined two-unit low and the two dominated high
counts, and forces the actual shifted tail in every remaining
case, including all six highs in the potentially deficient case.

## 7. Ordering the two indices

For either branch $`X>p-0.11`$. The increment $B-H_d(p)$ is
at most 3 for a positive offset. For an integer word it is
at most $(2ds+d^2/4)/(2d)$ by the bound on $J$ in
[the integer tie rule](all-nonintegral.md), where $s\le33$.
Both bounds are below $`n\le H_d(p+1)-H_d(p)`$.
Thus $`p_d-1\le p\le p_d`$, as any $`p>p_d`$ permits a strictly
cheaper construction at $p_d$.

The scaled offsets of the listed tails stay strictly ordered
within each cell of the seven-row table, by the formulas in
Section 4. More explicitly, each changes by less than $0.004$
since the absolute derivatives there are below 10 and
$`c<0.000318`$, and the gaps at zero within cells exceed $0.01$.
All are positive. Upper bounds in rows 2, 3, 5, 6 are
$0.975,0.904,0.66,0.41$, respectively, using the sharper
$0.476s$ derivative for row 2.

To compare with an integer minimizer at the next index, in row 3
we have $`p-X\le4\gamma\sqrt k<0.085`$ by (5). Rows 5 and 6
already have $`p-X<0.11`$. In row 2 let $\ell$ be the number of
ones in label coordinates. If $p-X=\gamma\ell\ge0.025$,
put $u=\ell/\sqrt k\le4$. Then $\gamma k\ge2.5/u$ and (1)
with $R=\ell(2-\ell)$ gives
```math
D/k\ge 2.5/u+1.25+u^2/2-0.04\gt 3.001,
```
impossible. Hence any earlier qualifying index is strictly
cheaper, and at a fixed index integer profiles take precedence.
This proves the necessity of the selection rule for target $N$
even if the actual score $B$ is larger.

Conversely all its candidates reach $N$. The elementary bounds
on $p_d$ and $\ell$ from [Section 5 of the classification](all-nonintegral.md)
still give $`p>\sqrt d(k-1)-1`$, $`\ell<9\sqrt k`$ and word sum
at most 198. Thus every output has main mass above
$`k-1-(9\sqrt k+199)/\sqrt d>k/10`$, with the same conclusion
immediate for the fixed tails. Retaining all candidates of
mass $T$ therefore gives precisely the claimed set.
