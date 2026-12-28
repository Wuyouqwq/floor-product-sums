# XXII. The largest jump strictly inside a row

Use the normalized budget of [Part II](02-transition.md). Let
```math
H(c)=\max_{\substack{k\ge0\ {\rm integral}\\0\lt u\lt 1}}
\left(\widehat F_c(k+u)-\widehat F_c((k+u)^-)\right).
```
The exclusion of integers matters. In particular, the final point of a
row may be approached only from below. Put
```math
a=\sqrt2,\quad \alpha=3-a,\quad b=(3a-4)/2,\qquad
\epsilon=\sqrt c,\quad R=\alpha/\epsilon+b .
```
For fixed $c$ the maximum exists by stabilization and integrality.

**Theorem.** As $c\downarrow0$,
```math
\boxed{\quad \sqrt c\,H(c)\longrightarrow 3-\sqrt2 .\quad}
```
For every asymptotically maximizing sequence of jumps,
$ck\to3-\sqrt2$, $u\to1$, and the jump is supplied by the extra
numerator at the second root. For exact maximizers the sharper bounds
```math
ck=\alpha+O_\nu(c^{1/4-\nu}),\qquad 1-u=O_\nu(c^{1/2-\nu})
```
hold for every $`\nu>0`$.

The second-order results are as follows.

* Uniformly, $R-O_\nu(c^{-\nu})\le H(c)\le R+O(\sqrt c)$ for every
  $`\nu>0`$. The lower estimate uses the subspace theorem.
* On $`s<c<2s`$, apart from a set of relative measure $O(s^{1/18})$,
  **$H(c)=\lfloor R\rfloor$**. Thus the limiting distribution of
  $H(c)-\alpha/\sqrt c$ for a uniform shift in this interval is uniform
  on $`[b-1,b]`$, and its limsup over all shifts is $b$.
* Every value in $`[b-3,b]`$ is a subsequential limit. The endpoint $b-3$
  comes from a Pell equation and a two-point loss even after rounding.
* There is an arithmetic criterion for any worse loss. Define
  $`\displaystyle \mu=\liminf_{q\to\infty} q\min_{\sigma=\pm1}\{q\sqrt2+\sigma\sqrt3\},\qquad \omega=\frac{\sqrt3-3}{2}+\sqrt{2/3},\qquad g=\frac{a^{3/2}}{2\sqrt\mu}.`$
  The braces denote the ordinary one-sided fractional part. Use
  $g=\infty$ for $\mu=0$.

In fact $0\le\mu\le 1/2+1/(2\sqrt2)$, and
```math
\boxed{\quad\limsup_{c\downarrow0}(R-H(c))=\max(3,1+\omega g).\quad}
                                                              \tag{1}
```
The finite subsequential limits of $H(c)-\alpha/\sqrt c$ form exactly
$`[b-\max(3,1+\omega g),b]`$, interpreted as $`(-\infty,b]`$ if $\mu=0$.
In the latter case $-\infty$ also occurs as an extended limit.
In particular the remainder is bounded if and only if $`\mu>0`$.
The proof does not evaluate $\mu$.

The input for the score is the large-row envelope of Part II, including
its exact extra-numerator formula at $d=2$ and its three-point bound
at the other roots. We use the subspace theorem only in the form
recorded in [Part XI, §4](11-counting.md). The leading constant,
the upper estimate, and the relative-measure assertion do not use it.

## 1. The leading upper bound

Consider jumps of size $J\to\infty$ at $T=k+u$. Then $k\to\infty$
and $\lambda=ck\le6-2\sqrt2$ by stabilization. At an ordinary
numerator $P$ the left limit already has at least $H_d(P)$, in the
notation of Part II. Indeed, even at the neutral cost $Pz_d/d$, the
list with $n=P\bmod d$ labels one (use $d$ instead of zero) scores
$H_d(P)$ and costs strictly less. Thus an unbounded jump must come
from an extra numerator $P$ for $d=2,3,5,6,7$. Its score is within
three points above
```math
U_d(P,n)=\frac{P^2-dP+dn-n^2}{2d},
\qquad n\equiv P\pmod d,
```
where $n$ is the smallest affordable count of labels one. Their cost is
$`Pz_d/d-\delta(d-1)n/(dz_d)`$, $\delta=c/(1-c)$.

We have $`P=\sqrt d\,k+O(1)`$. Since the score exceeds $C(k)$, this
gives $n=O(\sqrt k)$. Hence the list with $n+d$ ones also exists and
was affordable earlier. The difference of the scores is $n$, so
$J\le n+3$. Also $`0<Pz_d/d-T=O(c\sqrt k)`$. Expanding uniformly gives
```math
U_d(P,n)-C(k)=
k\left(u-\frac{\sqrt d-1}2-\frac{d-1}{2d}\lambda\right)
-\frac{n^2}{2d}+O(\sqrt k).
```
Consequently
```math
cJ^2\le 2d\lambda\left(1-\frac{\sqrt d-1}2-
                      \frac{d-1}{2d}\lambda\right)+o(1)
\le\frac{d^2(3-\sqrt d)^2}{4(d-1)}+o(1).
```
The last constant is uniquely largest at $d=2$, where it equals
$\alpha^2$. Equality in the limit forces $u\to1$ and $\lambda\to\alpha$.
The lower constructions below attain it.

## 2. Exact coordinates at the winning root

Put
```math
K=k+1,\qquad A=2/z_2,\qquad D=\frac c{2-c},\qquad G=3/z_3 .
```
Then $A^2=2(1-D)$. An unbounded jump supplied at the second root occurs
at the exact price of some list with $P\equiv n\pmod2$,
```math
T=(P-Dn)/A,\qquad
S(P,n)=\frac{(P-1)^2-(n-1)^2}{4}.
```
The list with $n+2$ ones is present on the left, so $J\le n$.
Near optimality, $u\to1$ implies the stable score $C(k)+2$ is also
present on the left. Thus $S(P,n)\ge C(k)+2+J$.

For $x=(AK+Dn-P)/\epsilon$ the strict row cutoff is **$`x>0`$**,
and $1-u=\epsilon x/A$. Define
```math
\begin{aligned}
B(n)&=\frac{(3-A)^2}{2D}+(3A-4)n-(1-D)n^2-12,\\
K_n&=(3-A)/(2D)+An/2,\\
L(P,n,K)&=(P-1)^2-2k(k-1)-(n+1)^2-8.
\end{aligned}
```
Completing the square in $K$ gives exactly
```math
L=B(n)-2D(K-K_n)^2-2\epsilon x(AK+Dn-1)+\epsilon^2x^2.       \tag{2}
```
Here $L=4(S(P,n+2)-C(k)-2)$ and $L\ge-4(n-J)$.
Since $`B'(n)<-4`$ for large $n$, $`B(J)>0`$ follows. The positive
root of $B$ equals $R+O(\epsilon)$ by expansion at $c=0$. This
proves the uniform upper bound, since any violating sequence would
be asymptotically maximizing by §1 and the lower bound proved below.

The next form keeps the price loss and the row loss separate. Write
```math
y=\epsilon^{3/2}(K-\alpha/\epsilon^2).
```
Uniformly for bounded $x,y,n-R$,
```math
\frac{\epsilon L}{2\alpha}
  =R-n-a x-\frac{y^2}{2\alpha}+o(1).                         \tag{3}
```
In fact for $`x,|n-R|=O(\epsilon^{-\rho})`$, $`|y|=O(1)`$,
$`0\le\rho<1/2`$, the error is
$O(\epsilon^{1-2\rho}+\epsilon^{1/2-\rho})$. This follows from
$K_n=\alpha/\epsilon^2+O(1/\epsilon)$,
$A=a+O(\epsilon^2)$ and the quadratic $B$.

Conversely, for a jump with $J\ge R-O(\epsilon^{-\rho})$ in this
range, (2) gives
```math
n\le R+O(\epsilon^{1-\rho}),\qquad
x=O(\epsilon^{-\rho}),\qquad y=O(\epsilon^{-\rho/2}).          \tag{4}
```
Indeed $n\ge J$ and $`B(n)+4(n-J)>0`$ first bound $n$ by the
mean-value theorem at the positive root. The nonnegative deductions
in (2) then total $O(\epsilon^{-1-\rho})$, with the price deduction
equal to $\epsilon x(AK+Dn+P-2)$. In particular for a bounded deficit
we necessarily have $n+a x+y^2/(2\alpha)\le R+o(1)$.

**The only other competing root.** At $ck\to\alpha$ and $u\to1$,
the ordinary second-root level $P-1$ lies below $C(k)$ by a positive
multiple of $k$, because $`1-(a-1)/2-\alpha/4<1/a`$. For $d=5,6,7$
the same holds even at a neutral endpoint, since
$`(\sqrt d-1)/2+\alpha(d-1)/(2d)>1`$. An extra level can compete
only within $O(c\sqrt k)$ of its own endpoint by §1. The fourth-root
and stable offers are at most $C(k)+2$. At $d=3$ and away from
phase endpoints the ordinary gain over $C(k)$, divided by $k$, is
```math
\frac{\omega-\{G K\}}{\sqrt3}+o(1)
```
whenever $x$ is bounded, or $x=O(\epsilon^{-\rho})$ as above.
In particular a phase in a compact subinterval of $(0,\omega)$ is
impossible for an asymptotically maximizing jump, since the new
second-root score is $C(k)+o(k)$. If the phase stays in a compact
subinterval of $(\omega,1)$, then $L\ge0$ suffices for a full jump
of $n$ points. The left score is exactly $S(P,n+2)$ and the new
one is $S(P,n)$. We use this test with $`x>0`$, $n\sim\alpha/\epsilon$,
and $P\sim aK$, so the numerator is indeed the extra level at $T$
and both lists exist.

## 3. Finding simultaneous phases

We give the details since a fixed-box equidistribution statement
would miss both the integer rounding and the resonances.

For $`l,w>0`$ use the lattice
```math
\mathcal L(l,w)=
\{(lK,(AK/2-i)/w,GK-j): K,i,j\in\mathbb Z\}.
```
The dual vectors, indexed by integers $p,m,s$, are
```math
((p-mA/2-sG)/l,\ mw,\ s).                                    \tag{5}
```
For a chosen $n$ of parity $\tau$, translate the lattice by
```math
(-l\alpha/\epsilon^2,\ (Dn-\tau)/(2w),\ 0).
```
The coordinates then read
$`l(K-\alpha/\epsilon^2),\ \epsilon x/(2w),\ GK-j`$ with
$P=2i+\tau$. In particular a fixed open box about
$(0,1/2,1/2)$ can be used to choose a safe third-root phase.

We use two elementary facts about translates of lattices.

1. For any fixed open ball, a sufficiently large shortest dual
   length guarantees a point of every translate in that ball.
2. Along a sequence, suppose primitive dual vectors $v_i$ converge
   to $v\ne0$ and the shortest dual length outside their spans tends
   to infinity. If $v_i$ applied to the translation tends to $\xi$
   modulo one, every open ball meeting $v\cdot X=\xi\bmod1$ contains
   a translated lattice point eventually.

For a proof take a nonnegative smooth bump supported in the ball,
positive at the specified point. Periodize it on the lattice and
multiply by the covolume. Its Fourier series on the translate by $t$
is $`\sum_{\ell\in\mathcal L^*}\widehat f(\ell)e^{2\pi i\ell\cdot t}`$,
by integration over a fundamental domain. The tails are uniformly
small by rapid decay and packing, since the dual shortest length is
bounded below in both cases. In the first case the constant term
suffices. In the second the limit is
$\sum_j\widehat f(jv)e^{2\pi i j\xi}$, strictly positive by the
one-dimensional Fourier series of the periodized projection onto
$v\cdot X$. This proves both facts.

### A uniform lower bound

Take $l=\epsilon^{3/2}$ and $w=\epsilon^{1-\rho}$ with any fixed
$`0<\rho<1/2`$. The dual shortest length tends to infinity. Otherwise
$s$ is bounded and $`|m|\ll\epsilon^{-1+\rho}`$. Bounded frequencies
are excluded by rational independence of $1,\sqrt2,\sqrt3$. For
unbounded $m$ the estimate in Part XI, §4 gives
```math
\|m a/2+s\sqrt3\|\gg_{\eta,s}|m|^{-1-\eta}
```
for every $`\eta>0`$ (double the frequency to use that estimate).
The perturbation is $`O(\epsilon^2|m|)`$, too small for a bounded
vector in (5), by taking $`\eta<\rho`$. Here $`\|\cdot\|`$ denotes
distance to the nearest integer.

Choose $n=\lfloor R-10\epsilon^{-\rho}\rfloor$ and a ball giving
$`|y|<1`$, $`0<x<2\epsilon^{-\rho}`$ and $`.4<GK-j<.6`$. By (3) this
gives a full jump of $n$. This proves the uniform lower estimate,
hence also the location assertions via (4).

For the leading constant alone take $\rho=2/5$. The elementary
norm bound $`|m|^{-2}`$ proved below already dominates both
$`\epsilon^2 |m|`$ and $\epsilon^{3/2}$ when $`|m|\ll\epsilon^{-3/5}`$.
Thus this case of the argument needs no subspace theorem.

### The typical integer value, without the subspace theorem

For $`r^2<c<2r^2`$ take
$l=\epsilon^{13/9}$ and $w=\epsilon^{10/9}$. Except on a set of
relative measure $O(r^{1/9})$, the shortest length in (5) exceeds
any prescribed constant. To see this, a short vector has bounded
$s$, $`|m|\ll r^{-10/9}`$ and
$`\|mA/2+sG\|\ll r^{13/9}`$. For $`M\le |m|<2M`$ we need
```math
M^{-2}\ll_s\|m a/2+s\sqrt3\|\ll M r^2+r^{13/9}.
```
The lower bound follows by taking the algebraic norm after clearing
the denominator and subtracting the nearest integer. Two conjugates
are $O_s(M)$ and the third is $O_s(1)$. Thus $M\gg r^{-2/3}$.
By the quadratic irrationality of $a/2$, the unperturbed points
for fixed $s$ have spacing $\gg1/M$ on either sign block, so at
most $O(1+M^2r^2+Mr^{13/9})$ indices qualify. For each, the
derivative of $mA/2+sG$ in $c$ has magnitude comparable to $M$.
The relative measure charged per index is $O(r^{-5/9}/M)$, since
its variation on the interval is $o(1)$. Summing dyadically gives
the assertion.

A ball as above now gives $`|y|<\epsilon^{1/18}`$ and
$`0<x<2\epsilon^{1/9}`$. With $n=\lfloor R\rfloor$, (3) proves
$L\ge0$ provided $`\{R\}>10\epsilon^{1/9}`$. The upper estimate
also gives $H(c)\le n$ if $`1-\{R\}>10\epsilon^{1/9}`$.
These two discarded strips together have relative measure
$O(r^{1/9})$. Indeed the change of variable $R=\alpha/\sqrt c+b$
has density proportional to $(R-b)^{-3}$, varying by a relative
$O(r)$ over each unit interval, with $O(r)$ total relative mass
in the end intervals. This also proves uniform distribution of
$`\{R\}`$ in the limit and gives the claimed limsup.

## 4. Three points of oscillation from two Pell families

We record a useful identity. For $`A_0^2=2(1-D_0)`$ and a line
$P=A_0K+\xi$, completing the square gives
```math
(P-1)^2-2k(k-1)=
\frac{(3-A_0+A_0\xi)^2}{2D_0}-4+(1-\xi)^2
-2D_0\left(K-\frac{3-A_0+A_0\xi}{2D_0}\right)^2.             \tag{6}
```

### A loss of two points after rounding

Take positive solutions $m^2-2p^2=1$ tending to infinity. Put
$A_0=2p/m$, $D_0=1/m^2$, $N=3p-m$, and choose the shift by
$R=N+f$ for a fixed $`0<f<1`$. Here $m$ is odd, $p$ even, $N$ odd.
We prove **$H(c)=N-2$** eventually.

For $n=N+O(1)$ and $K=\alpha/\epsilon^2+O(\epsilon^{-3/2})$,
```math
m((A-A_0)K+Dn)=1+f+o(1).                                      \tag{7}
```
In fact at $A=A_0$ the corresponding
$\epsilon_0=\sqrt{2/(m^2+1)}$ satisfies $\alpha/\epsilon_0=N+O(1/m)$.
Since $A=a-a\epsilon^2/4+O(\epsilon^4)$ and $m\epsilon\to a$,
the first term in (7) tends to $f-b$ and the second to
$a\alpha/2=b+1$.

If $J\ge N-1$, (4) and integrality give $N-1\le n\le N$.
By (7) the integer $j=mP-2pK$ is at most 1, and $j\equiv n\pmod2$.
Also $j=O(1)$ by (4), (7) and $m\epsilon=O(1)$.
Thus $j\le1$ at $n=N$ and $j\le0$ at $n=N-1$. But on the line
$P=A_0K+j/m$ the first three terms of (6) simplify exactly to
$(N+j)^2+1/2$. Using the indicated upper value of $j$ in each case
gives $L\le-7.5$, impossible since $L\ge-4(n-J)\ge-4$.

For the lower bound take $n=N-2$, $j=1$. There is a residue class
of $K$ modulo $m$ making $P$ integral, automatically odd. By (7)
the price is strictly inside the row with $x$ positive and bounded.
Choose $K$ within $O(m^{5/4})$ of the center in (6), with a safe
third-root phase as justified below. This center differs from
$\alpha/\epsilon^2$ by $O(m)$. The quadratic deduction is
$O(\sqrt m)$, whereas $(N+1)^2-(n+1)^2=4N$. Thus $`L>0`$,
and the full jump follows. These shifts give the interval
$`[b-3,b-2]`$ by taking closures.

### Filling the interval between the first family and typical shifts

Take $p^2-2q^2=-1$, $A_0=p/q$, $D_0=1/(2q^2)$, $N=3q-p$
and choose $R=N+f$ for $`2a-1<f<3a-1`$. Now $p,q$ are odd
and $N$ even. The counterpart of (7) is
```math
q((A-A_0)K+Dn)=(f+1)/a+o(1)\ \in (2,3),
```
since $q\epsilon\to1$. Thus $j=qP-pK\le2$, again bounded below by (4). At $j=2$ the continuous
upper bound in (6) is $(N+2a)^2+O(1)$. For $J\ge N+2$ this is
impossible by $L\ge-4(n-J)$ and (4), since $n+1\ge N+3$.
Take $n=N+1$, $j=2$ and choose $K$ in the appropriate residue
modulo $2q$ to make $P$ odd and integral. Again $x$ is bounded and
strictly positive. Choose a safe $K$ within $O(q^{5/4})$ of the
center of (6). The deduction $O(\sqrt q)$ is negligible against
$(N+2a)^2-(N+2)^2$, so $H(c)=N+1$. This gives
$`[b-(3a-2),b-(2a-2)]`$, overlapping both intervals already obtained.

**Choosing the phase.** In either construction the modulus $Q=m$
or $2q$ has $`\|Qa\|=O(1/Q)`$. For each $`\eta>0`$ we have
$`\|Q\sqrt3\|\gg_\eta Q^{-\eta}`$ along these sequences. Indeed
apply the subspace theorem to the three independent forms
$X,aX-Y,\sqrt3 X-Z$ at the two nearest integers. A proper rational
subspace cannot contain infinitely many such triples since dividing
by $Q$ gives the independent coordinates $1,a,\sqrt3$. As
$G-\sqrt3=O(Q^{-2})$, we obtain $`\|QG\|\gg Q^{-1/8}`$.
Consecutive admissible $K$ therefore give a step of absolute size
between a constant times $Q^{-1/8}$ and $1/2$ in one direction on
the circle. Within $O(Q^{1/8})$ steps they hit $`[.25,.85]`$,
a safe interval of length greater than $1/2$. This proves the
required choices. Both Pell sequences exist by taking powers of
$1+\sqrt2$ of the appropriate parity.

## 5. The mixed-frequency criterion

This section proves (1). It separates the purely quadratic resonances
from a one-sided approximation problem involving the third root.

First, $\mu$ is finite. Take $p^2-2Q^2=-1$ with $`p,Q>0`$ and
$Q\to\infty$. Choose $\sigma=\pm1$ with
$`\{\sigma Q\sqrt3\}=\|Q\sqrt3\|`$, then $1\le q\le Q$ with
$qp+\lfloor\sigma Q\sqrt3\rfloor\equiv0\pmod Q$, using $(p,Q)=1$.
Since $aQ-p=1/(aQ+p)$, for large $Q$ we have
```math
Q\{qa+\sigma\sqrt3\}=\|Q\sqrt3\|+\frac q{aQ+p}
\le\frac12+\frac1{2a}+o(1).
```
The chosen $q$ tend to infinity by rational independence of
$1,a,\sqrt3$. As $q\le Q$, this proves the stated bound on $\mu$.

### The upper bound on the deficit

Suppose $`\mu>0`$. Take any sequence of shifts tending to zero and
use (5) with $l=\epsilon^{3/2}, w=\epsilon$. We pass to subsequences
as needed. If there is no bounded nonzero dual vector, the first
lattice fact of §3 gives $H\ge\lfloor R-\eta\rfloor$ for fixed
$`\eta>0`$, by taking $`x>0`$ and $`|y|`$ small enough in (3).

Otherwise, there is only one independent bounded dual vector.
To see this, assume two, indexed by $`(p_i,m_i,s_i)`$. Set
$`Q=m_1s_2-m_2s_1`$. If $Q=0$ and an $s_i$ is nonzero, elimination
using the bounded $s_i$ shows the integer triples are proportional.
If both $s_i$ vanish, $`p_1m_2-p_2m_1=O(\epsilon^{1/2})`$ does the
same. For $Q\ne0$, elimination gives
```math
|Q|=O(1/\epsilon),\qquad
\|Qa/2\|=O(\epsilon),\qquad
\|Q\sqrt3\|=O(\epsilon^{1/2}).
```
Quadratic irrationality forces $`|Q|\gg1/\epsilon`$, contradicting
the same subspace estimate as in §4.

Select a primitive bounded vector. Change signs to make $`m>0`$,
and pass to limits $m\epsilon\to\kappa$ and $s$ fixed. Here $m$
must tend to infinity by rational independence. For $s=0$,
quadratic irrationality gives $`\kappa>0`$, and
```math
m^2-2p^2=m^2D+O(\epsilon^{1/2})\to\kappa^2/2,
```
so $\kappa\ge\sqrt2$. In particular the limiting dual vector
is always nonzero. The second lattice fact now applies. At $y=0$
the limiting congruence for the coordinates $(0,x/2,v)$ has the form
```math
\kappa x/2+s v=\xi-m\tau/2\pmod1,                              \tag{8}
```
where $v$ is the third-root phase. The parity of $m$ is fixed on a
subsequence. The constant $\xi$ is common to all $n=R+O(1)$ since
$mD=O(\epsilon)$. Any solution with $`x>0`$, $`\omega<v<1`$ and
$`a x<\lim(R-n)`$ gives a full jump of $n$ by approximating the point
inside a sufficiently small fixed ball and using (3).

* For $s=0$, choose $n=\lfloor R-2-\eta\rfloor$. There is a
  solution with $`0<x\le2/\kappa`$, so $ax\le2$.
* For $`|s|\ge2`$, any sufficiently small positive $x$ allows a safe $v$,
  since an arc of length greater than $1/2$ contains one of the
  $`|s|`$ equally spaced choices. For $`|s|=1`$ and odd $m$ the two
  parities likewise provide choices half a turn apart. Take
  $n=\lfloor R-\eta\rfloor$ or one less.
* For $s=\pm1$ and $m=2q$, the congruence in the dual says
  $qA+sG=p+O(\epsilon^{3/2})$. The norm bound of §3 gives
  $q\gg\epsilon^{-2/3}$, since
  $q^{-2}\ll q\epsilon^2+\epsilon^{3/2}$. Thus
  $`\displaystyle q a+s\sqrt3-p=(a/4+o(1))q\epsilon^2>0,\qquad \mu\le a\kappa^2/16 .`$
  In particular $`\kappa>0`$. To reach a safe phase in (8), the
  infimum of admissible $`x>0`$ is at most $2\omega/\kappa$ since the
  excluded arc has length $\omega$. Hence the infimum price loss
  $ax$ is at most $\omega g$. Take $n=\lfloor R-\omega g-\eta\rfloor$.

Letting $\eta$ decrease to zero proves the upper bound in (1).

### Producing all intermediate losses

Take a sequence realizing $\mu$ with sign $\sigma$ fixed and put
```math
p=\lfloor qa+\sigma\sqrt3\rfloor,\qquad
\mu_q=q(qa+\sigma\sqrt3-p),\qquad
g_q=(a\mu_q)^{-1/2}.
```
Then $g_q\to g$, including $g=\infty$ if $\mu=0$. The subspace
estimate used in §3 gives $`\mu_q\gg_\eta q^{-\eta}`$ for every
$`\eta>0`$, so $g_q=q^{o(1)}$ and $g_q$ is bounded away from zero.

**Tuning the fractional part.** For each fixed positive integer $h$,
```math
\|h g_q\|\gt q^{-1/4}
```
eventually. To prove it suppose otherwise, and take the nearest
integer $r$ on a violating subsequence. Then $1\le r=q^{o(1)}$.
Writing $Z=2q^2+3-p^2$, we have
```math
Z+2\sigma\sqrt6\,q=(qa+\sigma\sqrt3+p)\mu_q/q
                  =2a\mu_q+O(1/q).
```
Apply the subspace theorem of Part XI, §4 to
```math
X=(r^2q,\ r^2p,\ r^2Z-2h^2,\ r^2)
```
and the four independent algebraic forms
```math
X_1,\qquad aX_1+\sigma\sqrt3 X_4-X_2,\qquad
X_3+2\sigma\sqrt6 X_1,\qquad X_4.
```
Their product in absolute value is $O(q^{-1/4+o(1)})$. Indeed the
second form is $r^2\mu_q/q$ and the third is
$2((r/g_q)^2-h^2)+O(r^2/q)$. The height is $q^{1+o(1)}$.
No proper rational subspace can contain infinitely many such vectors.
Dividing a rational relation by $r^2q$ and passing to the limit
forces its first three coefficients to vanish by independence of
$1,a,\sqrt6$, and the last then vanishes as well. This proves the claim.

Consequently the points $i g_q\bmod1$, $0\le i\le q^{1/3}$ integral,
are asymptotically uniform, also after an arbitrary common translation.
Indeed for each fixed nonzero Fourier frequency $h$ the normalized
geometric sum is $`O(q^{-1/3}/\|h g_q\|)=O(q^{-1/12})`$.
This includes rational limiting $g$.

Fix any finite $`0<\Delta<\omega g`$ and $`0<t<1`$. We will realize a
limiting deficit $\Delta+t$. Let $`(l_\sigma,b_\sigma)`$ be $(0,\omega)$
for $\sigma=1$ and $(-\omega,0)$ for $\sigma=-1$. Set
$`W=l_\sigma+\Delta/g_q`$, strictly in this interval for large $q$.
For $0\le i\le q^{1/3}$ tune $c_i$ by
```math
qA(c)+\sigma G(c)-p=\frac c\alpha(W+i)-q c^{3/2}/2.            \tag{9}
```
The difference of the two sides is $\mu_q/q$ at zero and has
derivative $-a q/4+O(1+i)$ up to twice $4\mu_q/(a q^2)$.
Thus the small positive solution satisfies, uniformly in this range,
```math
c_i=\frac{4\mu_q}{a q^2}\left(1+O((1+i)/q)\right),\qquad
q\sqrt{c_i}=\frac a{g_q}\left(1+O((1+i)/q)\right).
```
Allowing real $i$ for implicit differentiation gives
```math
\frac{d}{di}R(c_i)=
\frac{2}{a q\sqrt{c_i}}\left(1+O((1+i)/q)\right)
=g_q\left(1+O((1+i)/q)\right).
```
Hence $`R(c_i)=R(c_0)+i g_q+o(1)`$ uniformly, since
$g_q q^{-1/3}=o(1)$. Choose integer $i$ with
$`\{R(c_i)-\Delta\}\to t`$, by the uniform distribution just proved.
Use $c=c_i$ and $\epsilon=\sqrt c$ below.

**The forced third-root phase.** For bounded $x,y,n-R$,
multiplication of (9) by $K$ and use of $AK=P-Dn+\epsilon x$ give
```math
\begin{aligned}
\sigma GK
&\equiv (W+i)cK/\alpha+qDn-qc^{3/2}K/2-q\epsilon x\\
&\equiv l_\sigma+(\Delta-a x)/g_q+o(1/g_q)\pmod1.             \tag{10}
\end{aligned}
```
Indeed $cK=\alpha+O(\epsilon^{1/2})$ and
$qDn-qc^{3/2}K/2=O(q\epsilon^{3/2})$, while
$(1+i)\epsilon^{1/2}=o(1/g_q)$.

The phase test in §2 remains valid when $`v=\{GK\}`$ has distance
$\gg1/g_q$ from $0,\omega,1$. In fact $K-T=O(\epsilon)$, so
$\lfloor GT\rfloor=\lfloor GK\rfloor$ and the same holds just on
the left. The ordinary third-root gain over $C(k)$ divided by $k$ is
```math
\frac{\omega-v}{\sqrt3}+O(\epsilon^{1/2}),
```
by the formula for $H_3$ and $ck=\alpha+O(\epsilon^{1/2})$.
An extra third-root offer competitive with $C(k)$ would require
$1-v=O(\epsilon)$ by §1. Both second-root scores in §2 differ
from $C(k)$ by $O(k\epsilon)$ by (3). Thus
$\epsilon^{1/2}=o(1/g_q)$ suffices
for both the exclusion and the full-jump test.

Every jump of bounded deficit has bounded $x,y,n-R$ by (4).
If $a x\le\Delta-\eta$ for some fixed $`\eta>0`$, (10) forces $v$
into $(0,\omega)$ at distance $\gg1/g_q$ from both endpoints,
since $`\liminf(\omega g_q-\Delta)>0`$. This is impossible.
It follows from (3) and $L\ge-4(n-J)$ that $J\le R-\Delta+o(1)$.
In particular $H(c)\le\lfloor R-\Delta\rfloor$ eventually, as any
violating subsequence has bounded deficit and $`0<t<1`$.

**Attaining the integer bound.** Put $n=\lfloor R-\Delta\rfloor$.
Project the translated lattice of §3 with $l=\epsilon^{3/2}$,
$w=\epsilon$ onto its first two coordinates $(y,x/2)$.
Its dual consists of the first two entries of (5) with $s=0$.
Its shortest dual length tends to infinity. Indeed (9) already gives
a bounded full dual vector indexed by $(p,2q,\sigma)$, since
$(1+i)\epsilon^{1/2}+q\epsilon^{3/2}=o(1)$ and $q\epsilon=O(1)$.
Any bounded nonzero dual vector of the projection would be independent
of this one, contrary to the elimination argument above, which did
not use $`\mu>0`$.

Choose a fixed small $`\delta>0`$ with $`2\delta<t/2`$ and
$`2\delta<(1-\omega)\liminf g_q`$. The first lattice fact of §3
gives a point with
```math
\Delta+\delta\lt a x\lt \Delta+2\delta,\qquad y^2/(2\alpha)\lt t/4 .
```
Equation (10) now gives $`\omega<v<1`$ at distance $\gg1/g_q$ from
both endpoints. Also $R-n\to\Delta+t$, so (3) gives $`L>0`$.
The full jump of $n$ follows. Hence along the selected shifts
```math
H(c)=\lfloor R-\Delta\rfloor,\qquad
R-H(c)\longrightarrow\Delta+t.
```
Taking closures and using §4 gives every deficit from zero up to
$\max(3,1+\omega g)$, including arbitrarily large finite deficits
if $\mu=0$. In that case a diagonal choice also gives divergence
to $+\infty$. Together with §2 and the upper bound in this section
this proves (1) and the complete limit-set assertion.
