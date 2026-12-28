# XX B. The distribution and number of jumps before stabilization

The notation in [Part XX A](20-hits.md) is used throughout. Write
```math
\mathcal D=(2,3,5,6,7),\quad
\beta_d=(\sqrt d-1)/2,\quad \kappa_d=(d-1)/(2d),\quad
m_d=\beta_d+\kappa_d\lambda,\quad \Lambda=6-2\sqrt2.
```
The row count $N_{w,c}(k)$ means $`J_c(k),A_c(k),B_c(k)`$ for
$w=L,A,B$, respectively. Thus $B$ counts only jumps of size
at least two and $A$ counts exact hits, which can outnumber jumps.
We keep the same positive shift in a sum over rows unless stated otherwise.

## 1. The laws

Take independent uniformly translated grids of spacings $1/\sqrt d$.
Read their points $x\in(0,1)$ from left to right. The offer at
$(d,x)$ is $h=x-m_d$. Let $\Delta$ be its increase of the
running maximum, initialized at zero. Define
```math
\mathcal J_w(\lambda)=\sum_{d,x}w_d\sqrt{2\Delta/d},\qquad
\mu_w(\lambda)=\mathbb E\,\mathcal J_w(\lambda),\quad
K_w(R)=\int_0^R\sqrt\lambda\,\mu_w(\lambda)\,d\lambda .
```
The means are continuous and vanish at and above $\Lambda$.
Thus $`K_w(R)=K_w(\min(R,\Lambda))`$.
The mean integral and certified constants appear in [Part XX C](20-mean.md).

**Row law.** For any sequence $`c_k>0`$ with $kc_k\to\lambda\ge0$,
under uniform sampling of integers $k=1,\ldots,N$, the three
counts divided by $\sqrt k$ tend jointly in distribution and in all
nonnegative integral moments to $`(\mathcal J_L,\mathcal J_A,\mathcal J_B)`$
at $\lambda$, using the same grids. One may instead take a fixed
$c$ in a moving block of consecutive rows of length tending to
infinity, if $ck\to\lambda$ uniformly there and $c\to0^+$.

**Cumulative law.** Uniformly for $`0<cN\le\Lambda`$, for every
$`\epsilon>0`$,
```math
\boxed{\quad
\sum_{1\le k\le N}N_{w,c}(k)
=c^{-3/2}K_w(cN)+O_\epsilon(N^{1+\epsilon}).
\quad}                                                       \tag{1}
```
The quantitative bound uses the algebraic discrepancy estimate of
[Part XI, Section 4](11-counting.md). Without that estimate the
same main term with error $o(N^{3/2})$ follows by equidistribution.
The error cannot generally be replaced by a fixed coefficient
times $N$ plus $o(N)$, even at fixed values of $cN$. See
[the window obstruction](20-window.md).

**Marked version.** At each internal jump record the position $u$,
the excess of the new score over $C(k)$ divided by $k$, and the jump
size divided by $\sqrt k$. Give each such triple mass $1/\sqrt k$.
For a generic limiting phase configuration this measure tends weakly
to the following sum over positive records $h=x-m_d$:
```math
\sum_{d,x}\frac1d\int_0^{\sqrt{2d\Delta}}
\left(\delta_{(x,h-v^2/(2d),v)}
      +(L_d-1)\delta_{(x,h-v^2/(2d),0)}\right)\,dv .            \tag{2}
```
Here $\delta$ with a point subscript means a unit atom.
The cluster near a record can be resolved further by retaining its
actual grid point $`x_i=Pz_d/d-k`$ and giving it the extra mark
$(u-x_i)/(c\sqrt k)$. On that cluster the limiting mark is
$- (d-1)v/(d\sqrt d)$ for **both** types of atom.
This choice retains the internal scale even if $kc\to0$.
Prices outside the large blocks can be given any extra mark and
omitted in the limit. Under row sampling the random measures have
this same limit in law, meaning joint convergence of their integrals
against any finite set of bounded continuous test functions.

**Proof of the row and marked laws.** In a subsequence with
$`\{\sqrt d\,k\}\to\xi_d`$ and $ck\to\lambda$, actual centers have limits
```math
x=(j-\xi_d)/\sqrt d+\kappa_d\lambda,\qquad j\in\mathbb Z .
```
Exclude equal centers, endpoints, zero heights and ties of heights.
These exceptional conditions are contained in finitely many affine
hyperplanes for bounded $\lambda$, using only centers in a bounded
neighborhood of the row. For generic phases each positive record
contributes a run with $n/\sqrt k$ ranging from
$\sqrt{2d\Delta}+o(1)$ down to $o(1)$ in steps of $d/\sqrt k$.
The block rule of Part XX A gives one jump of size $n-L_d+1$
and $L_d-1$ jumps of size one per complete block, at
$`u=x_i-\delta(d-1)n/(d z_d)+O(c)`$, now with $\delta=c/(1-c)$.
Partial blocks and the other offers contribute boundedly many points.
Riemann summation proves (2), including the extra mark.
The count for $A$ follows from the same blocks. On compact sets
away from the hyperplanes this convergence is uniform by subsequences.

The numbers $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are rationally
independent, as seen by averaging against their distinct sign
characters in the multiquadratic field. Geometric sums therefore
give uniform distribution of $`(\{\sqrt d\,k\})_d`$ on arbitrary
consecutive blocks of length tending to infinity. Translations by
$\kappa_d\lambda$ preserve the limiting independent uniform laws.
Part XX A bounds every normalized count by an absolute constant,
so neighborhoods of the exceptional sets can be discarded. This
proves both laws and the moment assertion. The same argument with
$k/N$ as a slow variable proves the qualitative form of (1), even
when $cN\to0$. Continuity of the means follows by bounded convergence.

## 2. A proof of the uniform remainder

Anchor the calculation at a **price** within a row.
Write $`s_d=z_d/d`$. For integers $P$ with $`1\le t=P s_d<N+1`$
put $k=\lfloor t\rfloor$, $`x=\{t\}`$, $`y_e=\{t/s_e\}`$
for $e\ne d$, and $\lambda=ck$. Away from coincidences the
increase at this center is
```math
\Delta=\left[\min\bigl(x-m_d,\ s_d,\
            \min_{e\ne d}(s_e y_e+m_e-m_d)\bigr)\right]_+ .      \tag{3}
```
The previous point of the same grid is one spacing earlier. A
previous point outside the row has negative height, so using the
full grids does not change (3).

We give the rectangle estimates explicitly. For $d$ fixed, the
rotation steps are
```math
(s_d,(s_d/s_e)_{e\ne d})
=(1/\sqrt d,(\sqrt{e/d})_{e\ne d})+O(c).
```
The static vector on the right, together with 1, is independent
over the rationals by multiplication by $\sqrt d$. On a block
of $M=\lceil\sqrt N\rceil$ consecutive numerators, or any initial
piece of it, the static rotation has absolute rectangle error
$O_\epsilon(M^\epsilon)$ by Part XI. This also holds when a fixed
positive integral multiple of the step is used. Freeze the difference
of the two rotations at the start of the block. The residual shift,
the variation of $\lambda$ and the changes of all affine thresholds
are $O(cM)$. The points in the resulting boundary strips contribute
at most $O_\epsilon(M^\epsilon+cM^2)$ in absolute count, using
outer and inner rectangles, with wrapping handled by splitting
intervals. The sums of the corresponding volumes can likewise be
unfrozen at this cost.

A bad row is one with a center within $D c\sqrt N$ of an endpoint
or a pair of centers within that distance in a neighborhood of the row.
Here $D$ is a sufficiently large absolute constant. We only need
centers in the row or within $D c\sqrt N$ of it, since all active
rising parts have this width bound. Increasing $D$ by a constant
factor if needed, every such row is detected by a coordinate $x$
or $y_e$ within $O(c\sqrt N)$ of an integer in an anchored test.
A bounded number of extra anchors covers the two outer endpoints.
Thus there are $O_\epsilon(N^{1/2+\epsilon})$ bad rows. They cost
$O_\epsilon(N^{1+\epsilon})$ in (1) even with a trivial estimate.
The other rows have the separated formula from Part XX A with
absolute error $O(1)$ each.

For every $`v>0`$, the test $`\Delta>v`$ is the rectangle
```math
x\gt m_d+v,\qquad y_e\gt (m_d+v-m_e)/s_e\quad(e\ne d)
```
when $`v<s_d`$, and empty otherwise. Integrate the test with weight
$dv/(2\sqrt v)$. This gives the stated rectangle error for
$\sqrt\Delta$ itself, without a loss from taking square roots
near a zero. In the volumes one may replace $s_e$ by $1/\sqrt e$
at cost $O(c)$ per point after integration. The endpoint $s_d$
is bounded away from zero. Multiply each summand by $\sqrt k$
using partial summation on a block and the bounds for every prefix.
This costs at most a factor $O(\sqrt N)$. Summing over the blocks
costs $O_\epsilon(N^{1+\epsilon})$.

Finally the volume integral for one anchor, as a function of $\lambda$,
is bounded and Lipschitz by the rectangle formula. The sum of these
integrals weighted by $\sqrt k$ can be replaced by an integral
in $t$, with density $1/s_d$. The error is $O(\sqrt N)$ by
total variation, including replacement of $\lfloor t\rfloor$
by $t$ and the shift of the upper endpoint by 1. Replacing the
density by $\sqrt d$ costs $O(cN^{3/2})$. With weights
$w_d\sqrt{2/d}$ the result is
$`\int_0^N\sqrt t\,\mu_w(ct)\,dt`$, which is (1).

## 3. Counting targets through an arbitrary cutoff

Let $\mathcal A_c(X)$ count positive integral targets at most $X$
attained exactly at their minimum budget. Put $N=\lfloor\sqrt{2X}\rfloor$,
$M=\min(N,\lfloor\Lambda/c\rfloor)$. As $`X\to\infty,\ c\to0^+`$
in any joint manner, we have
```math
\boxed{\quad
\mathcal A_c(X)=3N+c^{-3/2}K_A(cM)
                   +O_\epsilon(M^{1+\epsilon}) .\quad}         \tag{4}
```
Indeed each full triangular block contributes $1+A_c(k)$,
including its upper triangular number. Above $M$ this equals three
for all sufficiently small $c$ by the stable equality cases.
Replacing the initial $M$ endpoint contributions by $3M$ costs
$O(M)$. The final at most two incomplete or displaced rows together
cost $O(1+\sqrt M)$, using the stable formula when $`N>M`$.
The analogous counts of open jumps and of nonunit open jumps have
$2N$ and zero in place of $3N$, respectively, and $`K_L,K_B`$
in place of $K_A$. For those counts use exactly the first $N$ rows.

Several consequences distinguish a fixed small shift from zero.

* If $c\sqrt{2X}\to0$, the exact count is asymptotic to
  $\frac23\mu_A(0)(2X)^{3/4}=1.419738867251\ldots X^{3/4}$.
  The same constant occurs in the [individual-target
  scaling law](../inverse/sharp/exact-density.md).
  At $c=0$ the exact count is $X-O(\sqrt X)$, as shown in the
  [ordinary classification](../../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md).
* At $c\sqrt{2X}\to R\in(0,\infty)$, the main term in (4) is
  $c^{-3/2}K_A(R)$. In particular the fraction of exact hits up
  through the stabilization scale is asymptotic to
  $2K_A(\Lambda)\sqrt c/\Lambda^2$.
* At $c\sqrt{2X}\to\infty$, (4) has two contributions of sizes
  $3\sqrt{2X}$ and $1.01678528331283\ldots c^{-3/2}$, with error
  $O_\epsilon(c^{-1-\epsilon})$. They are comparable at
  $X\asymp c^{-3}$, a later scale than stabilization of individual
  rows at $X\asymp c^{-2}$. On the entire positive half-line the
  number of nonunit jumps **off the integers** is finite at every
  fixed positive shift and is asymptotic to
  $0.86328641916626\ldots c^{-3/2}$ as that shift tends to zero.
