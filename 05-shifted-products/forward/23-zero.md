# XXIII. Exact attainment at zero and from the right

For $`\Phi_c(x)=\sum_{i<j}\lfloor x_ix_j+c\rfloor`$ write $S_c(M)$ for
the least sum at score at least $M$, and let $e_c(M)$ be 1 if some
minimizer scores exactly $M$, 0 otherwise. Put $g=S_0$, $C(k)=\binom k2$
and $`D=\{1,2,3,5,6,7\}`$. The limit $`e_+(M)=\lim_{c\downarrow0}e_c(M)`$
exists for every fixed target. Put $`A_+(X)=\sum_{1\le M\le X}e_+(M)`$.
One has
```math
e_c(M)\le e_0(M)\qquad(0\lt c\lt 1).
```
This last assertion will follow from the permanent two-target
identity in Section 3. The global count admits a second term,
```math
\boxed{A_+(X)=K X^{3/4}+K_1\sqrt X+O_\epsilon(X^{9/20+\epsilon})},
\qquad K=1.419738867251\ldots,\quad K_1=1.286630943998\ldots .
```
Sections 5 and 6 prove the refinement. Section 7 gives its jump
analogues and a local law for individual jump heights.

## 1. A test using only ordinary data

Apply the first matching rule.

1. If $`g(M)<g(M+1)`$ or $`M\in\{11,17\}`$, return 1.
2. If $g(M)=p/\sqrt d$ with $p$ integral and $`d\in D\setminus\{1\}`$,
   take the longest partitions of $p$ into parts $1\le b_i\le d$
   with $`B(b)=\sum_{i<j}\lfloor b_ib_j/d\rfloor\ge M`$.
   Return 1 precisely when some such partition has $B(b)=M$.
3. Otherwise return 0.

Indeed $g(M)\le S_c(M)/\sqrt{1-c}\le g(M)/\sqrt{1-c}$, by
normalization and ordinary feasibility. Thus a strict inequality
in rule 1 persists near zero and forces an exact score. The
[small lists](../inverse/nearcritical/small-ties.md) give exact
scores at 11 and 17. The other three exceptions $2,8,31$ of the
[lattice continuation](../inverse/stability/infinitesimal-integers.md)
are ordinary right endpoints. In rule 2 that continuation gives
all minimizers as $(b_i-c)/\sqrt{d-c}$. Each old pair product inside
the floor increases by $`c(d-b_i)(d-b_j)/(d(d-c))`$, preserving every
score for small $c$. The [longest partition table](../inverse/sharp/longest-ties.md)
avoids enumerating partitions.

At an integer $g(M)$ the [only positive-shift winner](../inverse/stability/infinitesimal-one.md)
is the normalized all-ones list and hits just the right endpoint.
For the remaining prices the
[small table](../inverse/nearcritical/infinitesimal-small.md#3-other-singleton-plateaus)
and [rational rule](../inverse/stability/infinitesimal-one.md)
give singleton plateaus, or the
[positive-offset continuation](../inverse/stability/infinitesimal-tails.md)
gives just the top score of the ordinary plateau. This proves rule 3.

## 2. A local count with an error term

For $X\ge1$, $0\le H\le X$
and $B=1+H/\sqrt X$ one has, uniformly,
```math
A_+(X+H)-A_+(X)
=K\big((X+H)^{3/4}-X^{3/4}\big)
 +O_\epsilon\big(B+X^{1/4}B^\epsilon\big).
```
In particular the local asymptotic holds whenever $H/\sqrt X\to\infty$.
Summing dyadically gives
```math
A_+(X)=KX^{3/4}+O(\sqrt X),\qquad
K=1.419738867251\ldots,
```
with the same $K=K(0)$ as in the
[positive-shift count](../inverse/sharp/exact-density.md).

**Proof.** Write $F(t)$ for the ordinary maximum under sum bound $t$.
Put $\beta_e=(\sqrt e-1)/2$, $L_e=1/\sqrt e$ and
$`(a_2,a_3,a_5,a_6,a_7)=(1,2,3,4,4)`$.
Fix $`d>1`$ in $D$, $t=p/\sqrt d$, and set
```math
V=\min\left(\beta_d+L_d,\ \min_{e\in D,\ e\ne d}
              (\beta_e+L_e\{t\sqrt e\})\right),\qquad
\Delta=(V-\beta_d)_+ .
```
For $p=dn+r$, $`0\le r<d`$, put $H_d(p)=dC(n)+nr$.
The [ordinary estimate](../../01-bounds/frequencies-and-counting-errors.md#3-from-distinct-minimum-sums-to-targets)
gives
```math
F(t^-)=C(t)-tV+O(1),\qquad H_d(p)=C(t)-t\beta_d+O(1).
```
In particular $F(t^-)\ge H_d(p-1)$, and
$F(t)\le\max(F(t^-),H_d(p))+3$ by the six-family bound.

The targets with $g(M)=t$ are exactly $`F(t^-)<M\le F(t)`$.
Up to $O(1)$ targets per $p$, those passing rule 2 in this range are
```math
M=\frac{p(p-d)-u(u-d)}{2d}+a,\qquad
u\equiv p\bmod d,\quad u\ge20,\quad 0\le a\lt a_d ,
```
by the [block count](../inverse/sharp/exact-density.md#2-parametrizing-the-rare-targets).
The blocks are disjoint. The lower score cutoff gives upper endpoint
$\sqrt{2dt\Delta}+O(1)$ for $u$ when the range is nonempty,
by completing the square. If the range is empty then $t\Delta=O(1)$.
The count at this particular ordinary price is consequently
```math
a_d\sqrt{2t/d}\,\sqrt\Delta+O(1).           \tag{1}
```
Unlike counting at a freely chosen shift, these contributions
cannot overlap between different ordinary prices.

The relevant $p$ lie between $\sqrt{2dX}$ and $\sqrt{2d(X+H)}$,
up to bounded endpoint errors, since $g(M)=\sqrt{2M}+O(1)$.
Truncating the two ends costs $O(X^{1/4})$ by (1).
Integer and positive-offset prices contribute only $O(B)$ in all,
by the bounded number of offsets per row and the single possible
right hit per such price.

For each $`0<w<L_d`$, the condition $`\Delta>w`$ is a box in the
phases $`\{p\sqrt{e/d}\}`$, $e\ne d$. Its volume is
```math
P_d(w)=\prod_{e\ne d}[1-\sqrt e\,(\beta_d+w-\beta_e)]_0^1 ,
```
where brackets clip to $`[0,1]`$. Multiplying a putative rational
relation by $\sqrt d$ gives a relation between distinct squarefree
radicals. Thus the [algebraic box estimate](../../01-bounds/frequencies-and-counting-errors.md#2-a-box-counting-lemma)
applies on every subinterval, with count error $O_\epsilon(B^\epsilon)$.
Integrating against $dw/(2\sqrt w)$ replaces $\sqrt\Delta$ by its
mean with the same sum error. Partial summation against $\sqrt p$
costs $O_\epsilon(X^{1/4}B^\epsilon)$. Integrating the remaining
weight gives the claimed formula with
```math
K=\frac{2^{5/4}}3\sum_{d\gt 1}a_d\int_0^{L_d}P_d(w)\frac{dw}{\sqrt w}.
```

There are long consecutive losses as well. Taking $t=N$ an integer
in the ordinary left-limit formula gives
$F(N^-)\le C(N)-\beta_2 N+O(1)$. For every fixed
$`0<\eta<\beta_2`$ and all large $N$, each target $C(N)-r$,
$1\le r\le(\beta_2-\eta)N$, has ordinary price $N$ and is hit
by $r$ twos and $N-2r$ ones. Every positive shift misses all of them.
In particular a uniform relative local law fails at scale $H\asymp\sqrt X$.

## 3. The ordinary holes persist for every positive shift

The [ordinary missing-value theorem](../../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md)
identifies every $M$ with $e_0(M)=0$. These are certain
```math
M_s=s^2+17s+74,\qquad U_s=s\sqrt2+6\sqrt5,\quad s\ge233.
```
Restrict $s$ throughout to the parameters passing that theorem's
five tests. Write $`k_s=\lfloor U_s\rfloor`$ and $k=k_s$. Then
```math
\boxed{S_c(M_s)=S_c(M_s+1)
=\min\{s\sqrt{2-c}+6\sqrt{5-c},\ (k+1)\sqrt{1-c}\}.}         \tag{2}
```
The two prices meet at a unique $c_s\in(0,1)$. For $`0<c<1`$,
```math
e_c(M_s)=0,\qquad e_c(M_s+1)=\mathbf1_{c\le c_s}.
```
At and after the tie the plateau extends at least through $C(k+1)$.

**Proof.** At zero the unique optimizer for both targets consists of
$s$ copies of $\sqrt2$ and six of $\sqrt5$. The test for $d=1$ gives
$`C(k)+2<M_s`$ and $`U_s^2-2(M_s+1)>U_s`$ gives $`M_s+1<C(k+1)`$.
Thus [label 1](../inverse/all-targets.md#1-the-formula-for-m66)
offers only $k+1$ normalized ones. At $p=2s+18$ one has
$`H_2(p)=M_s-2`$ and $`H_2(p+1)=H_2(p)+s+9`$, so both targets
have the same label 2 test $A_6$. It wins for all small positive
shifts by the positive-offset continuation. By the
[descending path theorem](../inverse/sharp/all-paths.md) its only
successor is label 1, and the [switch rule](../inverse/queries.md#all-minimizers-at-a-switch)
excludes additional lists. The first price divided by $\sqrt{1-c}$
increases strictly from $U_s$ to infinity. Its cross score stays 3
since $`3<\sqrt{(2-c)(5-c)}+c<4`$. The two actual scores are therefore
$M_s+1$ and $C(k+1)$, proving all assertions including the tie.

## 4. Distribution of the last shift for the upper target

Put
```math
b=(6\sqrt{10}-17)/\sqrt2,\qquad
\theta_d=b\sqrt d-d/2\quad(d\in D\setminus\{2\}),\qquad
G=\prod_{d\ne2}(1-\theta_d),\qquad W=4(1-\theta_1).
```
Here $G=0.001539488478\ldots$ is the ordinary missing-value
coefficient, and $W=0.417629660690\ldots$. For every selected $s$,
$`0<k_sc_s<W`$. Uniformly in real $z$ one has
```math
\#\{s:M_s\le X,\ k_sc_s\le z\}
=G\sqrt X\,[z/W]_0^1+O_\epsilon(X^\epsilon).                 \tag{3}
```
Thus the limiting law conditional on a missing value is uniform.
The last crossing over the entire family belongs to $`M_{233}+1=58\,325`$,
with $`0.000818067800445<c_{233}<0.000818067800446`$.

**Proof.** Write $`\xi_d=\{\sqrt d\,U_s\}`$. The inequality
$k(k-1)\le2M_s-6$ gives
```math
2(\xi_1-\theta_1)U_s\ge 102\sqrt{10}-322+\xi_1(1+\xi_1)\gt 0 .
```
For $i\ge2$ one has
$`\sqrt{(i-c)/(1-c)}>\sqrt i(1+c/4)`$ by squaring. Hence
$`U_s c_s<4(1-\xi_1)<W`$. Expanding the normalized first price
at zero, its derivative is $U_s/4+O(1)$ and its second derivative
is $O(U_s)$ up to $c_s$. Thus
```math
k_sc_s=4(1-\xi_1)+O(1/s).                  \tag{4}
```
The ordinary five tests are $`\xi_d>\theta_d`$ up to strips of
width $O(1/s)$, by substituting $`\sqrt d\,U_s-\xi_d`$ into
$H_d$ as in the [ordinary frequency proof](../../04-computations/plateau-and-mixed-radical-frequencies.md).
All five thresholds lie in $(0,1)$. Equation (4) adds the lower
bound $\xi_1\ge1-z/4$ up to one more strip. Each coordinate has
step $\sqrt{2d}$, a quadratic irrational. Hence on $`R\le s<2R`$
its distinct values are separated by $\gg1/R$ modulo one, by
the integer norm. All strips together cost $O(\log(2X))$ points,
uniformly in $z$. The remaining box has volume $`G[z/W]_0^1`$.
The algebraic box estimate applies since division by $\sqrt2$
reduces independence to the same six squarefree radicals.
There are $\sqrt X+O(1)$ possible indices before filtering.
This proves (3).

The [ordinary test](jump_short.py) gives $2075$ as the second qualifying index.
For $s\ge2075$ the bound $`c_s<W/U_s`$ is below $0.000142$.
At the two displayed decimal endpoints for $s=233$, the quantity
$L=343^2(1-c)-233^2(2-c)-36(5-c)$ is positive and
$L^2-(12\cdot233)^2(2-c)(5-c)$ has signs $+,-$, respectively.
This certifies the claimed maximum.

Finally, for a **single** shift $c\downarrow0$ the number of
ordinary holes whose upper neighbor is still exact is
```math
\#\{s:e_c(M_s+1)=1\}
  =\frac{GW}{2\sqrt2\,c}+O_\epsilon(c^{-1/2-\epsilon}).
```
Indeed $`s<W/(\sqrt2 c)=T`$ is necessary. In (4) replace $k_sc$
by $\sqrt2 sc+O(c)$ and keep $\xi_1\le1-\sqrt2 sc/4$
up to error $O(c+1/s)$. Discard $s\le\sqrt T$ and partition the
rest into blocks of length at most $\lceil\sqrt T\rceil$.
Freezing the bound in a block changes it by $O(T^{-1/2})$,
costing $O_\epsilon(T^\epsilon)$ points there by the box estimate.
The resulting main term is
$G\sum_{s\le T}(1-s/T)=GT/2+O(1)$, as claimed.

## 5. The second term in the right-limit count

Use the [ordinary counting constants](../../04-computations/plateau-and-mixed-radical-frequencies.md).
Let $P=Z+R+M_{\rm mix}=5.258407246476\ldots$ be the coefficient
of $\sqrt X$ in the number of ordinary plateaus, and write
$`w_d=w_d(0)=\sqrt{2/d}\,P_d(0)`$ for the coefficient for a given
residue in row $`d>1`$. Then
```math
K_1=P-\tfrac32 w_2-5w_3-11w_5-11w_6-13w_7.                  \tag{5}
```

**Finite correction.** In the notation of Section 2 set
```math
B_u=\frac{p(p-d)-u(u-d)}{2d},\qquad r=p\bmod d,\qquad
m=1+\lceil13/d\rceil,\qquad u_r=r+dm.
```
For $u\ge u_r$, $u\equiv r\bmod d$, the full blocks of exact
scores in the range we need are $`B_u,\ldots,B_u+a_d-1`$.
Indeed $u-d\ge13$, so both cells used by the
[block rule](../inverse/sharp/longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
are in its stable range. Here $u=O(\sqrt p)$ so both quotients
are large. Count all higher scores $`M\ge B_{u_r}+a_d`$ for which
some longest partition qualifying at $M$ scores $M$. For
$p\ge6d+u_r$ the answer is $`a_dm+\sigma_{dr}`$, as follows.

| $d$ | $\sigma_{dr}$ in order $r=0,\ldots,d-1$ |
|---:|:---|
| 2 | $-1,0$ |
| 3 | $-3,-2,-1$ |
| 5 | $-4,-4,-3,-2,-2$ |
| 6 | $-4,-5,-4,-3,-2,-1$ |
| 7 | $-5,-5,-4,-3,-2,-1,-2$ |

Indeed earlier cells $`u>u_r`$ score at most $`B_{u_r}-u_r+3`$.
Every remaining cell has quotient at least 6, so the
[finite reduction](../inverse/sharp/longest-ties.md#2-finite-reduction-in-all-three-parameters)
stabilizes all its winning bonuses. Increasing $p$ by $d$ translates
all scores and the cutoff by $p$. The [direct check](jump_short.py) at
$p=6d+u_r$ enumerates the frequency vectors. At each score it
retains the greatest length and compares it to every higher score.

**Averaging the cutoff.** Work on any interval inside $`N\le p<2N`$
at fixed residue $r$. Put $z_p=\sqrt{2t\Delta/d}$. Section 6 proves
that among the indices with $`\Delta>0`$ the fractional parts of $z_p$
have interval count error $O_\epsilon(N^{9/10+\epsilon})$ relative
to uniform measure times their count.

First remove $`|V-\beta_d|\le N^{-1/5}`$. This costs $O(N^{4/5})$
in the sum of errors after subtracting the leading term $`a_d z_p`$,
by (1) and the box estimate. When $`V<\beta_d-N^{-1/5}`$ there is
no plateau at $t$ for large $N$. Indeed the ordinary families of
price exactly $t$ score at most $H_d(p)+3$. Distinct fixed-offset
sequences from other rows coincide with this one at most once.
When $`V>\beta_d+N^{-1/5}`$, the whole finite correction counts.
The ordinary maximum at $t$ itself is realized by a partition,
by applying the lattice continuation to that right endpoint.

For a block score $B_u+a$ the cutoff $`B_u+a>F(t^-)`$ now reads
```math
u/d\lt  z_p+1/2+O(N^{-2/5}),
```
by completing the square and using $t\Delta\gg N^{4/5}$.
Thus, except within $O(N^{-2/5})$ of an integer in the floor below,
the total count at $t$, including the finite correction, is
```math
a_d\big(1+\lfloor z_p+1/2-r/d\rfloor\big)+\sigma_{dr}.
```
The exceptional indices cost $O_\epsilon(N^{9/10+\epsilon})$ by
Section 6 and (1). Integrating the interval estimate also gives
mean fractional part $1/2$ with that same **sum** error. Hence the
correction to $`a_d z_p`$ per positive phase, after summation, is
```math
\sigma_{dr}+a_d(1-r/d).
```

Start by counting one right endpoint per ordinary plateau. This
gives $P\sqrt X+O_\epsilon(X^\epsilon)$ by the
[ordinary error estimate](../../01-bounds/frequencies-and-counting-errors.md).
By Section 1 only the five nonintegral lattices can add further
hits, up to bounded exceptions. On these subtract one from the
last correction for the endpoint already counted. In each residue
the positive phases have count $`w_d\sqrt X+O_\epsilon(X^\epsilon)`$
by the box estimate. The leading terms $`a_d z_p`$ sum to
$KX^{3/4}+O_\epsilon(X^{1/4+\epsilon})$ by the integration in
Section 2, including the bounded number of truncated terminal
indices. Summing the new errors dyadically to $p\le\sqrt{2dX}$
costs $O_\epsilon(X^{9/20+\epsilon})$. Finally
```math
\sum_{r=0}^{d-1}\big(\sigma_{dr}+a_d(1-r/d)-1\big)
                 =-\tfrac32,-5,-11,-11,-13
```
in row order, proving (5).

## 6. The rounding phase

Fix the row and residue as above. For $`e\in D\setminus\{d\}`$ let
$`x_{p,e}=\{p\sqrt{e/d}\}`$. As $p$ runs over its residue the step
vector is $\alpha=(\sqrt{de})_{e\ne d}$. With $e(v)=\exp(2\pi i v)$
we prove, for every integer $\ell\ge1$,
```math
\left|\sum_{\Delta(x_p)\gt 0} e(\ell z_p)\right|
      \ll_\epsilon N^{3/4+\epsilon}\ell^{3/2}.                \tag{6}
```
The sum uses any subinterval of the dyadic interval. It suffices
to treat $\ell\le N^{1/6}$ by the trivial bound.

Set $\lambda=\ell\sqrt{2p/(d\sqrt d)}$. The function
$f_\lambda(x)=e(\lambda\sqrt{\Delta(x)})$ on the phase cube satisfies
```math
f_\lambda(x)=1+2\pi i\lambda\int_0^{\sqrt{L_d}}
                   e(\lambda y)\mathbf1_{\Delta(x)\gt y^2}\,dy .
```
The superlevel sets are precisely the boxes from Section 2. For a
nonzero integer frequency vector $h$ set $`R(h)=\prod_j\max(1,|h_j|)`$.
We claim the Fourier coefficients satisfy
```math
|\widehat f_\lambda(h)|+
|\partial_\lambda\widehat f_\lambda(h)|
                \ll \sqrt\lambda/R(h).                       \tag{7}
```
In fact each lower face is $`u_j(y)=[\sqrt j\,(\beta_d+y^2-\beta_j)]_0^1`$.
Each factor of the box coefficient is $1-u_j$ at $h_j=0$ and
$`(e(-h_j u_j)-1)/(2\pi i h_j)`$ otherwise. Split at the finitely
many clipping points and expand. After the denominator $R(h)$
is removed, the integrals have the form
```math
\int Q(y)e(\lambda y+A y^2+B)\,dy
```
with bounded polynomials of bounded degree, also after inserting
the factor $y$ from differentiation. Each integral is
$O(\lambda^{-1/2})$ uniformly in $A,B$. For $`|A|<\lambda/4`$
the derivative is at least $\lambda/2$ since $y\le1$. Otherwise
discard the interval where the derivative has absolute value at
most $\sqrt\lambda$, of length $O(\lambda^{-1/2})$. Integrating
by parts on the remaining monotone pieces proves the bound and (7).

To sum the Fourier series use the product Fejér mean of order
$H=\lceil N^6\rceil$. The samples have each coordinate at distance
$\gg N^{-1}$ from the two seams by the quadratic irrational bound.
Within distance $N^{-4}$ the change in $f_\lambda$ is
$O(\lambda N^{-2})$ by the square-root modulus of continuity.
The kernel mass outside this cube is $O(N^4/H)$ by the usual
bound $`O(1/(H\|x\|^2))`$ in each coordinate. Thus the total
approximation error at all samples is $O(1)$.

By (7), partial summation and the geometric sum bound, the
nonconstant modes together cost at most
```math
O\left((\ell\sqrt N)^{3/2}
      \sum_{0\lt |h|_\infty\le H}
          \frac1{R(h)\|h\cdot\alpha\|}\right)
      \ll_\epsilon (\ell\sqrt N)^{3/2}N^\epsilon .
```
Here the frequency sum is $O_\epsilon(H^\epsilon)$ by
[Step 2 of the box estimate](../../01-bounds/frequencies-and-counting-errors.md#2-a-box-counting-lemma).
On each dyadic frequency box the reciprocal distances sum to at
most the product of the side scales times $O_\epsilon(H^\epsilon)$,
and $R(h)$ cancels that product.

For the constant mode the distribution of $\sqrt\Delta$ has
mass $1-P_d(0)$ at zero, possible mass at $\sqrt{L_d}$, and
piecewise polynomial density $-dP_d(y^2)/dy$ between them.
The zero atom cancels the discarded samples $\Delta=0$ up to
$O_\epsilon(N^\epsilon)$ by the box estimate. The density costs
$O(N/(\ell\sqrt N))$ by integration by parts. For the upper atom
the phase is a fixed positive multiple of $\ell\sqrt p$.
Comparing the sum to its integral along the progression costs
$O(1+\ell\sqrt N)$ by total variation, and the integral is
$O(\sqrt N/\ell)$ by substituting $\sqrt p$. This proves (6).

Finally smooth an interval from above and below by expanding and
contracting it by $\rho=N^{-1/10}$ and convolving with a smooth
probability kernel supported in $`[-\rho,\rho]`$ on the circle.
The integrals change by $O(\rho)$ and the nonconstant coefficients
are $`O(1/(|\ell|(1+\rho|\ell|)^2))`$ by two integrations by parts.
Using (6) the count error is at most
```math
O_\epsilon(N\rho+N^{3/4+\epsilon}\rho^{-3/2})
                  =O_\epsilon(N^{9/10+\epsilon}),
```
as used in Section 5.

## 7. Jump counts and individual heights from the right

Take $c\downarrow0$ first, at each fixed $N$. Over the open
normalized rows $(k,k+1)$, $1\le k\le N$, let $J(N)$ count
all strict jumps and $B(N)$ those of height at least two in
this limit. Let $A(N)$ count the right-limit exact hits at
$`C(k)<M<C(k+1)`$ in these rows. Use $X=C(N+1)$.
For weights $`v=(v_2,v_3,v_5,v_6,v_7)`$ put
```math
\mathcal K(v)=\frac{2^{5/4}}3\sum_{d\gt 1}v_d
      \int_0^{L_d}P_d(w)\frac{dw}{\sqrt w}.
```
All three counts have the expansion
```math
\mathcal K(v)X^{3/4}+C_v\sqrt X+O_\epsilon(X^{9/20+\epsilon}).
```

| Count | $v$ | $C_v$ |
|:---|:---|:---|
| $A(N)$ | $(1,2,3,4,4)$ | $K_1-\sqrt2$ |
| $J(N)$ | $(1,1,2,3,3)$ | $`P-\sqrt2-\tfrac32w_2-2w_3-6w_5-\tfrac{17}2w_6-9w_7`$ |
| $B(N)$ | $(1,1,1,1,1)$ | $`G-\tfrac12w_2+\tfrac32w_6+2w_7`$ |

**Proof.** The triangular targets account for $N$ exact hits.
Integer ordinary prices stay at the integer in normalized units.
At each nonintegral ordinary price the entire plateau stays in the
same row and different ordinary prices remain separated for all
sufficiently small positive shifts, by finiteness at fixed $N$.
On a lattice plateau each distinct winning length gives one jump,
whose height equals the number of targets using that length.
The bounded initial exceptions cost $O(1)$. Every positive-offset
plateau gives one jump, and the only such plateaus giving a jump
above one are exactly the pairs of Section 3, by the
[ordinary offset count](../../04-computations/plateau-and-mixed-radical-frequencies.md).

Write $j=(1,1,2,3,3)$ and $`\ell_d=j_d-1`$. For $u\ge13$ a full
cell contributes a jump of height $u-\ell_d$ up to $B_u$, then
$\ell_d$ unit jumps. Thus use $j_d$ or 1 in place of $a_d$ in
Section 5, respectively. Cutting by $F(t^-)$ can shorten the first
jump. A change in whether it counts as large occurs only when
$B_u-F(t^-)=1$, in the same rounding strip already allowed there.
For each new weight $v_d$ the upper correction starts at
$`B_{u_r}+v_d`$. The last two arrays in the direct check
count distinct lengths and lengths used more than once, respectively.

| $d$ | $\sigma^J_{dr}$ | $\sigma^B_{dr}$ |
|---:|:---|:---|
| 2 | $-1,0$ | $-1,-1$ |
| 3 | $-1,0,0$ | $-1,-1,0$ |
| 5 | $-2,-2,-1,-1,-1$ | $-1,-1,-1,0,0$ |
| 6 | $-3,-3,-3,-2,-1,-1$ | $-1,-1,0,0,0,0$ |
| 7 | $-3,-3,-3,-2,-1,-1,-1$ | $-1,-1,0,0,0,0,0$ |

For $J$ start with $P-\sqrt2$ and subtract the endpoint already
counted in each lattice plateau, exactly as in Section 5.
For $B$ start with $G$ and add the lattice contributions in full.
This gives the displayed coefficients.

### The local law including the small jumps

Apply [Part XX D](20-local.md) at fixed $N$ and let $c\downarrow0$.
All relevant order comparisons become fixed on some right neighborhood
by the finite analytic formulas. The remainder is uniform in $c$.
Extend $P_d(w)$ by zero for $w\ge L_d$. For every integer $h\ge3$
the right-limit number of jumps of size exactly $h$ is
```math
N\sum_{d\gt 1}\frac1{\sqrt d}\int_0^1
         P_d\left(\frac{h^2}{2dNs}\right)\,ds
                        +O_\epsilon(N^{1/2+\epsilon}),
```
uniformly in $h$. For $h=2$ add $NQ(0)$ from that theorem.
In particular every $3\le h=o(\sqrt N)$ has the same leading
count $`N\sum_{d>1}w_d/\sqrt2=(0.894166721586\ldots)N`$.
The count for $h=1$ is the difference $J(N)-B(N)$.
