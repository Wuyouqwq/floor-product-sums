# Why fewer families cannot give the same leading error

We prove the lower bounds of the [fixed-size theorem](fixed-size.md).
Use its notation and normalized units throughout. A family may
depend arbitrarily on $c$ and have as many fixed entries as desired.

Take a sequence $c\downarrow0$ and $K$ families with uniform loss
$a$ such that $ca\to x\lt\infty$. Subsequences will always be
allowed. We prove that $x$ satisfies the necessary lower bounds.
The proof has three ingredients. A near maximum must have a
restricted limiting set of coordinates. We can prescribe all the
competing phases at once. Finally a family forced at a large sum
has limited freedom at smaller sums.

## 1. The phase of an arbitrary list

Suppose $cT\to\lambda\in(0,\infty)$ and a feasible list of sum
$T'\le T$ and score $B$ has $I_T(B)\le1-\epsilon$ for some
$\epsilon\gt0$. Put
```math
 \delta=\lim(T-T'),\qquad \xi_j=\lim\{X_j\}\in[0,1].
```
Take subsequences to obtain these limits. The first is finite
because $T^2-2B=O(T)$ and $2B\le(T')^2$.

Assign each coordinate $y$ probability $y/T'$. In the limit all
positive mass is supported on integer multiples of $\sqrt j$ for
one $j\in\{1,2,3,5,6,7\}$. Call this **class $j$**. Moreover
```math
\liminf I_T(B)\ \ge\
 L_j(\lambda)+\delta+
 \frac{\{\xi_j-\sqrt j\,\delta\}}{\sqrt j}.                 \tag{1}
```
Here the fractional part is taken **after** passage to the limit,
so at the right endpoint $\{1\}=0$.

We recall the argument of the [row inequality](../stability/uniform-catalogue.md#2-which-main-entries-can-occur)
and specify what it uses. The diagonal and all rounding losses are
nonnegative and sum, with the losses doubled, to $(T')^2-2B=O(T)$.
Thus mass is tight by the diagonal estimate. Mass below $1-\eta$
is $O_\eta(\sqrt T)$ in unnormalized units by the internal losses.
Any two limiting support points have integral product, including
a point paired with itself, by the same bound on two small
neighborhoods. The least point is below 3 by the diagonal.
These facts give precisely the possible squarefree parts above.

As in that row inequality, take groups $G$ carrying all but $o(T)$
mass, writing their entries $y_i=s_i+v_i$ with $s_i=m_i\sqrt j$
a support point, $y_i\ge Q_{s_i^2}$, $v_i=o(1)$ and
$y_i y_l\lt s_i s_l+1$. For each fixed support point only
$O(\sqrt T)$ nearby entries can fall below its threshold, by their
mutual losses. Use a slowly increasing cutoff on the labels.
Write
```math
 U=\sum_G v_i,\quad Z=U+T-T',\quad W=\sum_{i\notin G}y_i=o(T).
```
Losses inside $G$ give $U=O(1)$, since they are at least
$(\sum_G s_i-\max_G s_i)U$. With limiting mass fractions $\pi_s$,
```math
 \liminf U\ge\frac{\lambda}{2}\sum_s\pi_s(1-s^{-2})
 \ge\alpha_j\lambda,\qquad
 I_T(B)\ge\sum_G\frac{s_i}{T}
 \left(\frac{s_i-1}2+Z+\frac{\{y_iW\}}{s_i}\right)-o(1).      \tag{2}
```
The first bound follows by expanding $Q_{s^2}$ for each fixed $s$.
The second retains the diagonal, the unused sum and the losses
to the complement, at least $\{y_iW\}$ on row $i$.

Put $b^*=T(1-\sqrt j/Q_j)$, so $b^*\to\alpha_j\lambda$.
For $b=b^*+\delta-\eta$ with $\eta\gt0$ fixed we have
$v_iW\le s_i(Z-b)$ outside $o(T)$ rows, as $UW=o(T)$.
On these good rows the congruence
$y_iW\equiv s_i(T-Z)+v_iW\pmod1$ gives
```math
 Z+\{y_iW\}/s_i\ \ge\ b+\{s_i(T-b)\}/s_i .
```
With $u=\{\sqrt j(T-b)\}$ the extra contribution from a multiple
$m\sqrt j$ compared with $\sqrt j$ is
```math
 (m-1)\sqrt j/2-\lfloor mu\rfloor/(m\sqrt j)\ge0 .
```
Sum first over finitely many labels, then pass to the full mass.
The omitted terms of (2) are nonnegative. Since
$\sqrt j(T-b^*)=X_j$, letting $\eta$ decrease to zero from
above proves (1), including at discontinuities.

We need two consequences.

* For $0\lt\xi_j\lt1$, (1) gives at least
  $L_j+\xi_j/\sqrt j$. Add at least $1/\sqrt j$ if
  $\delta\gt\xi_j/\sqrt j$.
* For $\xi_j\in\{0,1\}$, a limiting value strictly below
  $L_j+1/\sqrt j$ forces $Z=b^*+o(1)$. Indeed, if $Z$
  exceeds $b^*$ by a fixed positive amount along a subsequence,
  use $b=b^*+\eta$ with small fixed $\eta\gt0$ in the same
  argument. This gives $L_j+1/\sqrt j$. Thus $\delta=0$, and
  (2) forces all mass to concentrate at $\sqrt j$, since
  $\lambda\gt0$.

In the second case even **one** coordinate tending to a fixed
$v$ with $\sqrt j\,v$ nonintegral is impossible. Separate it
from $W$ in the rounding estimate. On all but $o(T)$ of the
main rows we have $v_iW=o(1)$ and $y_iW$ tends to an integer
modulo one. The two losses retained on such a row have lower
limit at least $\{\sqrt j\,v\}+\{-\sqrt j\,v\}=1$.
This again gives $L_j+1/\sqrt j$.

## 2. Choosing test sums and counting families

Pass to limits of the free values of each family and of
$\Lambda=\lim c\sum_{y\in Y}y$ for its fixed multiset $Y$,
allowing infinity. In any open interval of possible $\lambda$
avoid these finitely many $\Lambda$. Then a serving family must
use some free value $q$ carrying a positive fraction of the
mass. In class $j$ the limit of that value is $m\sqrt j$
for an integer $m\ge1$. Moreover
```math
 q=Q_{jm^2}+O(c).
```
Indeed the multiplicity is of order $T$, so its internal loss
per pair is $O(1/T)=O(c)$, forcing $f(q^2)=jm^2$ and the
displayed estimate. In particular, with just one free value
a family can serve only one such class.

For every fixed $c$ at least one family has a free value exactly
1. Otherwise for arbitrarily large $T$ the self-products of each
free value satisfy $f(q^2)\lt q^2$, and at least one free value
must carry a positive fraction of the sum to approach $C(\lfloor T\rfloor)$.
The resulting quadratic loss exceeds any fixed allowance.
Keep one such family after passing to a subsequence.

Fix $d\in\mathcal D$, a residue $r$ and a generic $\lambda$ as
above. Choose $p\equiv r\bmod d$ with $cpQ_d/d\to\lambda$.
For a finite set of $\tau\ge0$, choose $\nu\equiv r\bmod d$
with $ch_d(\nu)\to\tau$, using $r$ at zero. Use the **same**
$p$ for the tests
```math
 T=T_d(p,\nu)=pQ_d/d-O(\sqrt c).
```
At each test $X_d=p+o(1)$. For $i\ne d$, including $i=1$,
we may prescribe $\xi_i=1-\zeta$ for any small fixed $\zeta\gt0$.
If $d\ne2$ we may also prescribe the parity of $\lfloor X_2\rfloor$.

For clarity, advancing $p$ by $d$ advances the other phases by
$iQ_d/Q_i=\sqrt{di}+O(c)$. Use the phase $X_2/2$ if prescribing
parity. The five limiting steps together with 1 are rationally
independent by independence of distinct squarefree roots, after
division by $\sqrt d$. The [rotation argument](../plusone/family-count.md#3-forcing-every-interior-label-sum-at-the-same-shift)
gives a net of any fixed precision in a bounded block, uniformly
in translation. Use blocks of length tending to infinity with
$c$ times that length tending to zero, and increase precision
slowly. Passing from $pQ_d/d$ to the finitely many actual test
sums changes every phase by $o(1)$.

The pair at the test sum attains
$H_d(p)-\tau/c+o(1/c)$. Hence any serving list must have
```math
 I_T(B)\le L_d(\lambda)+(\tau+x)/\lambda+o(1).               \tag{3}
```
First use tests satisfying
```math
 \tau+x\lt\lambda(E(\lambda)-L_d(\lambda)).                 \tag{4}
```
Take $\zeta$ small compared with all strict margins.
By (1) all other classes are excluded. In class $d$ the right
side of (3) stays below $L_d+1/\sqrt d$. Thus the list has sum
$pQ_d/d+o(1)$ and all its mass concentrates at $\sqrt d$.

The actual score of any serving list also satisfies
```math
 \tau-o(1)\le c(H_d(p)-B)\le\tau+x+o(1).                     \tag{5}
```
For the left inequality it suffices to bound the six pairs up
to three points by the [six-pair theorem](../six-pairs.md).
In other rows the next index is separated from $X_i$ by a
positive constant, so no competitive pair can reach it by
(4) of the [upper bound](fixed-size.md#3-the-scale-on-which-a-row-can-win)
and its index estimate. The preceding index in row $d$ loses
$\lambda/\sqrt d+o(1)$ on the scaled score, more than $\tau$.
At index $p$ no shorter tail is affordable and a longer one
does no better. A higher index is inaccessible to competitive
pairs by the same index estimate.

With one free value the forced value is $q=Q_d+O(c)$. A family
can serve only one of the chosen residues at this $\lambda$.
Indeed subtraction of its two sum identities gives
```math
 (n-n')q=(p-p')Q_d/d+o(1),\qquad c(n-n')=o(1),
```
so $p-p'$ is divisible by $d$. At the same $p$ it must use
the **same** multiplicity. Therefore tests with $\tau$ spaced
strictly more than $x$ apart require distinct families by (5).
For any positive integer $l$ with $lx\lt A_d$, choose $\lambda$
close enough to a maximizer and $l$ such tests per residue
starting at $\tau=0$. This forces $dl$ class $d$ families.
In particular $x=0$ is impossible with one free value.

Let $k_d$ count the families whose sole free value tends to a
positive integer multiple of $\sqrt d$, and $m_d=\lfloor k_d/d\rfloor$.
We have proved
```math
 1+\sum d\,m_d\le K,\qquad (m_d+1)x\ge A_d.                \tag{6}
```
The first summand counts the required family with free value 1.

## 3. Two free multiplicities

For each $d$ with $A_d\gt x$ use tests (4) with $\tau=0$
in all residues. Select a serving family for each of these
finitely many tests, taking a subsequence to keep the choices
fixed. Include label 1 with the family already selected for it.
Every family selected for label $d$ must have a free value
tending to $\sqrt d$, so at most two labels can share it.

If it serves both $d\gt1$ and another label $e$, the value
tending to $\sqrt e$ must be absent at every test for $d$.
Indeed $\sqrt{de}$ is nonintegral and Section 1 excludes
even one occurrence. Thus a shared family can serve only
one residue for $d$ by the subtraction argument.

Make a graph on the selected labels with an edge per shared
family, allowing parallel edges. Count private families
separately at their vertex. Every connected component has at
least as many families as vertices. This is immediate if it
has a cycle or a private family. Otherwise it would be a tree
with at least two leaves, or an isolated vertex without a family.
Both are impossible since every $d\gt1$ without private families
needs at least $d$ edges, and only vertex 1 can be a leaf.
Consequently $K\ge1+\#\{d:A_d\gt x\}$, as required.

## 4. Why a shortage in row 2 affects rows 6 and 7

It remains to strengthen (6) for one free value. Put
$w=(A_2-m_2x)_+$. If $w=0$ we are done. If $m_2=0$ then
$x\ge A_2$ and all checks hold. Suppose $0\lt w\le x$ and
$m_2\ge1$. Fix $0\lt w'\lt w$.

### What is forced at a larger sum

Choose $\lambda_0\gt1.5$ close to the vertex of row 2, with
the genericity condition below. In both parities use $m_2$
tests starting at $\tau=w'$ and spaced by $x+\eta$ for small
$\eta\gt0$. These satisfy (4) since $w'+m_2x\lt A_2$.
They force $2m_2$ distinct class 2 families. At most one class
2 family remains unassigned. Each forced family satisfies
```math
 w'-o(1)\le c(H_2(p)-B)\le A_2+o(1),\qquad
 Y_0+nq=pQ_2/2+o(1),                                       \tag{7}
```
where $Y_0$ is the sum of its fixed entries.

In fact $q=Q_2+o(c)$ and $Y_0=hQ_2/2+o(1)$ for some integer
$h\equiv p\bmod 2$. To see this, before choosing $\lambda_0$
take limits of $(q-Q_2)/c$ and of $2Y_0/Q_2$ modulo one for
all candidate families. For a serving family the first limit
$\theta$ must be finite, and its second limit $\phi$ satisfies
```math
 \phi+(\lambda_0-\Lambda)\theta\equiv0\pmod1
```
by (7) and $cn\to(\lambda_0-\Lambda)/\sqrt2$. For nonzero
$\theta$ this excludes all but countably many $\lambda_0$,
which we avoid. Thus $\theta=0$ and $\phi=0$, giving the claim.

We only need these forced families if they can also serve
at some $\lambda\in(0.20,0.35)$, in which case $\Lambda\le0.35$.
Write $B_Y$ for the score within the fixed part and
$P_Y=\sum_{y\in Y} f(qy)$. We claim
```math
 P_Y\le h,\qquad B_Y\le H_2(h)+o(1/c).                       \tag{8}
```
The test (7) concentrates all but $o(1/c)$ mass at entries
$\sqrt2+o(1)$, hence the fixed part has $h/2+o(1/c)$ such
entries. Outside these, every entry contributing to $P_Y$
has size at least $1/q$, so there are $o(1/c)$ contributors.
Therefore
```math
 P_Y\le (1-c)qY_0+c(h/2+o(1/c))=h+o(1).
```
Use integrality. For the second bound the diagonal is at least
$h+o(1/c)$. Losses on pairs of the indicated fixed entries
are at least $c(1+o(1))$ each since $v-f(v)\ge c(v-1)$.
Their total is at least $ch^2/8+o(1/c)$, canceling the
second term of $Y_0^2/2=h^2/4+ch^2/8+o(1/c)$.
This proves (8), also if $ch\to0$.

Now $f(q^2)=2$ and
```math
 H_2(h+2n)-B(Y\cup q^{[n]})=H_2(h)-B_Y+(h-P_Y)n .
```
At the large test $h+2n=p$. A positive integral slope would
give a scaled loss at least $(1.5-0.35)/\sqrt2\gt A_2$,
contradicting (7). The slope is zero. The scaled deficit of at
least $w'-o(1)$ therefore persists at every smaller main count.

### Testing the two parities at a smaller sum

If $(m_d+1)x\lt A_d(w)$ for $d=6$ or $7$, take $w'$ close
enough to $w$ to retain strictness. Choose generic
$\lambda\in(0.20,0.35)$ and $m_d+1$ tests per residue, starting
at zero and spaced by more than $x$, satisfying
```math
 \tau+x\lt\min\{\lambda(1-L_d),\lambda(G_2-L_d)+w'\}.         \tag{9}
```
Use both parities of $\lfloor X_2\rfloor$ in separate blocks,
and take $\zeta$ sufficiently small. Only classes $d$ and 2
can serve by (1), since all other upper endpoints are at least
1. Class $d$ still has concentration and sum $pQ_d/d+o(1)$.
Bound (5) is valid as well, since $w'\le x$ implies
$\tau\lt\lambda(G_2-L_d)$ so the pair at the test beats
even the full row 2 in the limit.

For class 2, (1) forces the actual sum into
```math
 [\,\lfloor X_2\rfloor Q_2/2-o(1),\ T\,].
```
Indeed missing the lower endpoint by a fixed amount adds a
whole index to $G_2-\zeta/\sqrt2$, taking the result above 1.
For a previously forced family this requires
$h+2n=\lfloor X_2\rfloor$ and its persistent deficit gives
$I_T(B)\ge G_2-\zeta/\sqrt2+w'/\lambda+o(1)$, contradicting (9).

The single possible unassigned family of class 2 can serve
at most one parity. Its step, if used, is $mQ_2+O(c)$ for
some positive integer $m$, and $c(n-n')=o(1)$ for any two
uses at this $\lambda$. The allowed intervals have length
$(1-\zeta)Q_2/2+o(1)$, strictly less than a half step of $Q_2$.
Subtracting the two sums therefore forces the difference of
the two floor indices to be even. Retain the unserved parity.
Section 2 then forces $d(m_d+1)$ class $d$ families, contrary
to the definition of $m_d$. This proves (2) of the
[fixed-size theorem](fixed-size.md#2-one-free-multiplicity).
