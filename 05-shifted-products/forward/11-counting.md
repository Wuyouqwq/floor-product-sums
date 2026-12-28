# XI. Counting the exceptional rows

Use the normalized budget of [Part I](01-stable.md). For
$`0\le v<1`$ let $E(c;v)$ count the integers $k\ge0$ with
```math
\widehat F_c(k+v)\gt C(k)+P_c(v).
```
Write $E(c;1)=E(c)$ for the number of integers where this happens for
**some** $`0\le v<1`$. The convention at 1 matters even in the leading
term.

## 1. Results and constants

Put $`\mathcal D=\{2,3,5,6,7\}`$ and, for $d\in\mathcal D$, write
```math
h_d=\sqrt d,\qquad \beta_d=(h_d-1)/2,\qquad
\kappa_d=\frac{d-1}{2d},\qquad m_d=h_d\kappa_d,\qquad
L_d=\frac{(v-\beta_d)_+}{\kappa_d}.
```
The two stable prices at zero shift and the two constant-gain prices
from the main value 2 are
```math
t_1=13/\sqrt5-5,\qquad t_2=4\sqrt5-8,\qquad b_1=2/3,\quad b_2=5/6 .
```
Define
```math
L_4=
\begin{cases}
\max\big(\{0\}\cup\{8(v-b_j)/3:\ 1\le j\le2,\ v\le t_j\}\big),
      &0\le v\lt 1,\\
8(t_1-b_1)/3,&v=1,
\end{cases}
\qquad
x=\max\big(L_4,4(v-\beta_2-1/\sqrt2)_+\big).
```
We have $x\le L_2$, strictly if $`v>\beta_2`$. On $\lambda\ge x$ put
```math
D_d(\lambda)=1-m_d(L_d-\lambda)_+ .
```
These factors lie in $`[0,1]`$. Indeed $`\beta_d+1/h_d`$ and
$\kappa_d$ increase with $d$, so the last possible saturation
$`m_d(L_d-\lambda)\ge1`$ comes from $d=2$.

**Theorem.** For each fixed $0\le v\le1$,
```math
\boxed{\quad E(c;v)=\frac{A(v)}c+O(c^{-8/9}),\qquad
A(v)=L_2-\int_x^{L_2}\prod_{d\in\mathcal D}D_d(\lambda)\,d\lambda .\quad}
\tag{1}
```
The discrepancy estimate here is elementary. The only optimization
input is [Part II](02-transition.md) and its stable baseline.
The same estimate holds uniformly for $`v<1`$ varying with $c$ if one
replaces $v\le t_j$ in $L_4$ by $`v<\tau_j(c)`$, with the exact prices
from Part I.

With Schmidt's subspace theorem the error in (1) is
$O_\epsilon(c^{-1/2-\epsilon})$ for every $`\epsilon>0`$, also with
this uniform convention. Its exponent is optimal up to $\epsilon$.
For fixed $`0<a<b`$, fixed $v$ and $N\to\infty$,
```math
\boxed{\
\int_a^b E(t/N;v)\,dt
  =NA(v)\log(b/a)
    +2\sqrt N(\sqrt b-\sqrt a)\,B(v)
    +O_{\epsilon,a,b,v}(N^{1/4+\epsilon}) .\ }
\tag{2}
```
Here empty integrals are zero and
```math
B(v)=\sum_{d\in\mathcal D}\frac{(d-1)^{3/2}}{d}
      \int_x^{L_d}\sqrt{\lambda(L_d-\lambda)}
                \prod_{e\in\mathcal D\setminus\{d\}} D_e(\lambda)\,d\lambda .
\tag{3}
```
When $`v>\beta_2`$, the $d=2$ term is strictly positive near $L_2$.
Consequently
```math
\limsup_{c\downarrow0}\sqrt c\,\big(E(c;v)-A(v)/c\big)\ge B(v)\gt 0 .
\tag{4}
```
Indeed an eventual strict upper bound below $B(v)$ contradicts (2)
upon integration. For $v\le\beta_2$ both constants vanish, and Part IX
gives $E(c;v)=0$.

In particular
```math
A(1)=1.88979312277547\ldots,\qquad B(1)=1.656736640384948\ldots .
```
By [Part III](03-onset.md) the proportion of exceptional
rows among $`0\le k<k_0(c)`$ tends to
$A(1)/(6-2\sqrt2)=0.59585360233106\ldots$. The five ordinary lattices
alone give
```math
\lim_{v\uparrow1}A(v)=1.88977642301426\ldots .
```
In fact the difference is the positive integral of
$`\prod_d D_d`$ for $v=1$ between $6-4\sqrt2$ and $`8(t_1-b_1)/3`$,
extending the displayed polynomial factors to that interval.
These endpoints are $0.34314575\ldots$ and $0.39229353\ldots$.
The extra rows come from an early one-point gain. By the end of those
rows the stable correction has already caught up.

Both coefficients are in closed form. Split the integrals at the
$L_d$ and integrate polynomials in (1). In (3) substitute
$\lambda=L_d(1+y)/2$ and use the primitives
```math
I_0=(y\sqrt{1-y^2}+\arcsin y)/2,\qquad
I_1=-(1-y^2)^{3/2}/3,\qquad
I_n=\frac{(n-1)I_{n-2}-y^{n-1}(1-y^2)^{3/2}}{n+2}
```
of $y^n\sqrt{1-y^2}$ for $n\le4$. In particular for $v\le\beta_3$
we obtain
```math
A(v)=2\sqrt2\,(v-\beta_2)_+^2,\qquad
B(v)=\pi(v-\beta_2)_+^2 .
```
In this range (1) holds with the elementary error $O(c^{-1/2})$
and (2) also has an elementary proof. Section 6 below gives a
relative asymptotic down to the first transition scale.

## 2. An individual row

Take $c$ small and $\lambda=ck\le16$. Larger $\lambda$ gives no
exceptions by Part I. Throughout the proof $v=1$ tests the whole
row. Constants implicit in this section are uniform in $v$.
Discard boundedly many initial integers so that the envelope of
Part II applies. Write
```math
\begin{aligned}
X_d&=h_d(k+\beta_d),&
y_d&=\lceil X_d\rceil-X_d=\{-X_d\},\\
\ell_d&=h_d(v-\beta_d-\kappa_d\lambda),&
r_d&=\lambda\,\frac{d-1}{h_d}
                  \sqrt{2(v-\beta_d-\kappa_d\lambda)_+}.
\end{aligned}
```
Here $X_d$ is irrational because
$2X_d=(2k-1)\sqrt d+d$. Use the exact convention $`v<\tau_j(c)`$ for
$`v<1`$. Apart from the following boundary sets, exceptionality is
equivalent to
```math
\boxed{\quad\lambda\lt L_4\qquad\text{or}\qquad
y_d\lt \ell_d+\frac{r_d}{\sqrt k}\quad
                   \text{for some }d\in\mathcal D .\quad}
\tag{5}
```
For some absolute $C$, the boundary sets are
```math
|\lambda-L_4|\le Cc,\qquad
\|X_d\|\le C/k,\qquad
\big|y_d-\ell_d-r_d/\sqrt k\big|\le C/k .
\tag{6}
```
The distance to the nearest integer is denoted by $`\|\cdot\|`$.

**The constant gains.** Their two costs are
$k+b_j+3\lambda/8+O(c)$ by Part II, Section 6, for either parity.
At a fixed budget the gain $j$ is strict precisely when feasible
and $`v<\tau_j(c)`$. Both prices $\tau_j(c)$ approach $t_j$ from
above. This explains the non-strict test $v\le t_j$ for every fixed
$`v<1`$, including the endpoints. Over an entire row the cost must be
strictly less than $k+\tau_j(c)$. The first of
$`8(t_j-b_j)/3`$ is larger, giving $L_4$ in (5).

**The five radicals.** Suppress $d$ subscripts. The ordinary phase,
numerator and score satisfy
```math
\theta=\frac{d(k+v)}{\sqrt{a_d}}=X+\ell+O(1/k),\qquad
p=\lfloor\theta\rfloor,\qquad
H_d(P)-C(k)=\frac{k(P-X)}h+O(1)
```
for $P=p,p+1$ and for $P=\lceil X\rceil$. The ordinary bonuses are
bounded by 3. At the extra numerator $P=p+1$, let $n$ be the smallest
nonnegative integer of residue $P$ modulo $d$ with
```math
n\ge \frac{(P-\theta)(d-c)}{c(d-1)} .
```
The all-ones label list is feasible exactly when $n\le P$, a
necessary condition for any list there. By the formula (2) and
Section 4 of Part II, it gives the largest score at this level to
within three points. Its gain over $C(k)$ is
```math
\frac{k(P-X)}h-\frac{n^2}{2d}+\frac n2+O(1).                    \tag{7}
```
Thus the bounded bonuses and the stable correction only affect the
constant errors in these comparisons.

Off $`\|X\|\le C/k`$, any success requires at least $P=\lceil X\rceil$,
and the ordinary construction at this numerator already beats
$C(k)+2$ if affordable. Any opportunity at a larger numerator makes
this one ordinarily affordable. It remains to test $P=\lceil X\rceil$
when $`\theta<P`$. In that case (7) requires
```math
n\le\sqrt{2dky/h}+O(1),
```
and the opposite strict margin, $`n<\sqrt{2dky/h}-C_1`$ for a large
absolute $C_1$, suffices to beat $C(k)+2$. Equivalently the necessary
upper bound, and the sufficient one with a negative constant error,
are
```math
y-\ell\le \frac{\lambda(d-1)}h\sqrt{\frac{2y}{hk}}+O(1/k).
\tag{8}
```
Indeed the sufficient inequality makes $P-\theta=O(k^{-1/2})$,
so this really is the next numerator, and yields $`n=O(\sqrt k)<P`$.
Using $(d-c)^{-1}=d^{-1}+O(c)$ costs $O(1/k)$ here. If $\theta\ge P$,
the necessary inequality follows directly from the phase expansion.

One may replace $y$ under the radical in (8) by $\ell_+$, changing
only the constants in $O(1/k)$. For the upper estimate complete the
square to get $\sqrt y\le\sqrt{\ell_+}+O(1/\sqrt k)$. For sufficiency
in the case $`\theta<P`$, we already have $y\ge\ell-O(1/k)$ and thus
$\sqrt y\ge\sqrt{\ell_+}-O(1/\sqrt k)$. This gives (5) and (6).
For a whole row necessity follows by increasing the budget to the
limiting right endpoint in the radical tests. For sufficiency use
$v=1-1/k$ there. Its change in $\ell+r/\sqrt k$ is $O(1/k)$, even
at a zero of the square root. In particular the open end of the row
has been respected.

## 3. Counting the moving intervals by elementary means

Set $N=1/c$. Up to $O(\sqrt N)$ rows we can use just $\ell_d$
in (5) and ignore (6). Indeed $k\le16N$. Discard $k\le\sqrt N$.
For a fixed radical $h$ we have $`\|jh\|\gg 1/j`$ for $`j>0`$ by
taking the nonzero integer $p^2-dj^2\ne0$.
In any block of $\lfloor\sqrt N\rfloor$ consecutive indices the
phases $y_d$ are therefore separated by $\gg N^{-1/2}$. Each endpoint
changes by $O(N^{-1/2})$ within such a block. Thus a strip of width
$w$ at either endpoint contains altogether
```math
O(Nw+\sqrt N)                                                     \tag{9}
```
indices. Here $r_d/\sqrt k\ll\sqrt k/N\ll N^{-1/2}$, and the first
set in (6) contributes $O(1)$ rows.

It remains to count the complement, consisting of simultaneous
intervals $`y_d\in[\ell_d,1]`$ for $`\lambda>L_4`$, with each endpoint
clipped to $`[0,1]`$. The product of their lengths is zero up to $x$
on this range, and is $\prod D_d$ thereafter. The product is 1 for
$`\lambda>L_2`$. Replacing a sum of these volumes by the corresponding
integral costs $O(1)$ by monotonicity. This gives precisely (1) once
we bound the discrepancy. We give the details for moving endpoints
to avoid assuming uniform distribution at a moving frequency.

**Fourier reduction.** Split the index range into boundedly many
intervals on which all clipped endpoints are affine in $k/N$.
For integer $H\ge2$ smooth each circle interval by convolution with
the nonnegative kernel of integral one proportional to
```math
\left(\frac{\sin(\pi Hs)}{\sin(\pi s)}\right)^4 .
```
Its degree is $2H-2$ by the geometric sum. Its normalization integral
before scaling is $\asymp H^3$ and the normalized first absolute
moment is $O(1/H)$, by splitting at $`\|s\|=1/H`$ and using the bound
$`\min(H,1/(2\|s\|))^4`$. The lower estimate follows on
$`\|s\|\le1/(2H)`$. Translation by $s$ changes an interval indicator
only within $`\|s\|`$ of its endpoints. Therefore (9), integration
against the kernel and telescoping the product show that the total
smoothing cost is $O(N/H+\sqrt N)$.

The constant Fourier term is the desired volume. Each nonzero
frequency vector $j=(j_d)$, $`|j_d|\le2H`$, contributes in absolute
value at most a constant times a bounded sum of terms
```math
\frac{\min(N,\|\sum_d j_d h_d+\xi\|^{-1})}
     {\prod_d\max(1,|j_d|)},\qquad
\xi=\sum_d \eta_d j_d/N,\quad |\eta_d|=O(1).
\tag{10}
```
Indeed each nonconstant interval coefficient is a difference of
endpoint exponentials divided by $2\pi i j_d$. The kernel multipliers
have modulus at most one. The zero coordinates give products of
interval lengths of bounded variation. Partial summation and the
geometric sum now give (10), with a bounded number of fixed slope
vectors $\eta$.

**Elementary estimate.** Take $H=\lfloor N^{1/9}\rfloor$. For one
nonzero coordinate the perturbation leaves the distance
$`\gg1/|j_d|`$, so summation costs $O(H)$. For larger supports group
nonzero absolute values in dyadic intervals $`[M,2M)`$, with largest
two sizes $X\ge Y$. Fix their order and the support. The algebraic
norm gives
```math
\Big\|\sum_d j_d h_d\Big\|\gg X^{-8}Y^{-7}.
\tag{11}
```
To see this subtract the nearest integer and multiply all 16 sign
conjugates in $\mathbb Q(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$. The product
is a nonzero integer by independence of the five radicals and 1.
Eight conjugates change the sign of the largest radical and are
$O(X)$. The other seven apart from the original are $O(Y)$, by
subtracting the original expression first. Here the sign of
$\sqrt6$ is the product of the signs at 2 and 3.

Fixing all but the two largest coordinates, the frequencies before
perturbation are separated modulo one by $\gg(X^2Y)^{-1}$ by the
same proof in the degree-four field of the two radicals. This
remains true after perturbation since $X^3Y\ll H^4=o(N)$.
The sorted reciprocal distances, apart from the nearest, thus
sum to $O(X^2Y\log(2X))$. After division by the weights and summation
over the fixed other coordinates, one dyadic box contributes
```math
O\left(X\log(2X)+
\begin{cases}
X^7Y^6,&X^9Y^7\le c_0N,\\
N/(XY),&X^9Y^7\gt c_0N ,
\end{cases}\right)
```
where $`c_0>0`$ is sufficiently small for (11) to survive the
perturbation in the first case. That first bound is
$O(N^{6/7})$ since $X^7Y^6\le(X^9Y^7)^{6/7}$. The logarithms from
summing these boxes are absorbed in $O(N^{8/9})$. In the second case
summing over dyadic $X\gg N^{1/9}Y^{-7/9}$ costs
$O(N^{8/9}Y^{-2/9})$. The dyadic sum over $Y$ converges even with
the $O((1+\log Y)^3)$ choices of remaining sizes. This proves (1).

If $v\le\beta_3$, only $d=2$ can have a positive length $\ell_d$.
The preceding one-coordinate argument with
$H=\lfloor c_1\sqrt N\rfloor$ for sufficiently small $`c_1>0`$ gives
the stated $O(\sqrt N)$ error.

## 4. A stronger discrepancy estimate

The only additional theorem used is [Schmidt's subspace theorem, as stated in Evertse’s Theorem 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3).
For $n\ge2$ take $n$ independent linear forms in $n$ variables with
algebraic coefficients. For every $`\epsilon>0`$, the nonzero integer
vectors $z$ satisfying
```math
\prod_{i=1}^n |L_i(z)|\le |z|_\infty^{-\epsilon}
```
are contained in a finite union of proper rational linear subspaces. No effective constants from this theorem are needed or claimed. The elementary discrepancy proof is independent of this input.

Its consequence here is
```math
\Big\|\sum_d j_d h_d\Big\|
\gg_\epsilon \frac{|j|_\infty^{-\epsilon}}
                      {\prod_d\max(1,|j_d|)}
\qquad(j\ne0).                                                   \tag{12}
```
Fix the support and adjoin an integer coordinate $p$ cancelling the
nearest integer. Apply the theorem to the form
$`p+\sum_d j_d h_d`$ and the coordinate forms $j_d$ on that support.
There are only finitely many exceptional vectors for each exponent.
Indeed on any exceptional rational subspace the first form has no
nonzero rational zero, by linear independence. Keep it and complete
it to a basis of the restricted forms with a subset of the coordinate
forms. Dropping a coordinate factor only decreases the product since
every $j_d$ in the support is nonzero. In a lattice basis of the
subspace the norm changes by a constant factor, absorbed by halving
the exponent. Reapply the theorem in smaller dimension. In dimension
one the first form alone grows linearly. This proves the finiteness
by induction, hence (12) since $`|p|\ll |j|_\infty`$.

In a dyadic frequency box of product of sizes $P$, the unperturbed
frequencies are separated from zero and one another by
$\gg_\epsilon (P H^\epsilon)^{-1}$, by (12) also for differences.
Write $F=P H^\epsilon$. There are $O_\epsilon(FH/N)$ frequencies
within a sufficiently large constant times $H/N$ of zero, using
separation from zero as well. Charge them $N$ each before division
by $P$ in (10). For the others the perturbation at most halves the
distance, so their total before division is $O_\epsilon(F\log H)$.
Taking $H=\lfloor\sqrt N\rfloor$ and absorbing logarithms by changing
$\epsilon$ proves the stronger error in (1).

For later use, on any block of at most $M$ consecutive indices,
**fixed** rectangles in the phases $y_d$ have absolute counting
error $O_\epsilon(M^\epsilon)$, uniformly in their endpoints and
the block's starting point. Use the same proof with no perturbation
and $H\asymp M$. Smoothing now costs $O(1)$ by spacing
$\gg1/M$ separately in each coordinate, and there is no near-zero
group to charge. For a single radical the elementary quadratic norm
already gives (12) and this static estimate.

## 5. The secondary term on a window

Now keep $v$ fixed. Put $c=t/N$ in (5) and integrate for $a\le t\le b$.
For sufficiently large $N$, $L_4$ is fixed throughout this interval.
The first exceptional set in (6) costs $O(1)$ after integration.
The same holds for the initial bounded set of indices. Make the
change of variables $\lambda=tk/N$ separately for each $`k>0`$.
The integral to estimate has the form
```math
\int_0^{16}\sum_{N\lambda/b\le k\le N\lambda/a}
             \frac Nk\,\mathbf1_{\{\text{row succeeds}\}}\,d\lambda ,
\tag{13}
```
where indices below the fixed starting point are omitted.
For $`\lambda<L_4`$ the volume of the success region is 1.
For $`\lambda>L_4`$ set
```math
V_k(\lambda)=
1-\prod_{d\in\mathcal D}
      \left(1-[\ell_d+r_d/\sqrt k]_0^1\right)
```
using clipping to $`[0,1]`$, and put $V_k=1$ below $L_4$.

**Replacing the indicators by volumes.** Write $M=N\lambda$ so that
$k\asymp_{a,b} M$. We may assume $M$ exceeds a fixed positive
constant $M_0$, as the omitted range costs $O(1)$ in (13). At each fixed
$\lambda$ divide the integer interval into $O(M^{1/4})$ consecutive
blocks of length $O(M^{3/4})$. All endpoints in one block move by
$O(M^{-3/4})$, since only $1/\sqrt k$ varies. Enlarge and shrink
the static rectangles by this amount and by the $O(1/M)$ margins
in (6), including the end strips $`\|X_d\|\le C/k`$. The volume
uncertainty times the block length is $O(1)$. The static estimate
in Section 4 then bounds the discrepancy against $V_k$ by
$O_\epsilon(M^\epsilon)$ per block, also on every prefix.
Partial summation with $N/k$ proves that the replacement in (13)
costs at most
```math
O_\epsilon\left(\int_{M_0}^{16N}
         N M^{-3/4+\epsilon}\,\frac{dM}N\right)
=O_\epsilon(N^{1/4+\epsilon}).
```
For $v\le\beta_3$, all radicals other than 2 have
$\ell_d\le0$ and $r_d=0$. Their possible errors lie in constant-width
multiples of the strips $`\|X_d\|\le C/k`$ and cost $O(1)$ per block by
one-dimensional spacing. The rest of this argument uses just the
single-radical estimate in that range.

**Expanding the volumes.** Let $p(\lambda)=1$ on $`[0,x]`$ and
$`p(\lambda)=1-\prod_d D_d(\lambda)`$ above $x$. Put
```math
q(\lambda)=\mathbf1_{\{\lambda\gt x\}}
              \sum_{d:\ \lambda\lt L_d} r_d
                    \prod_{e\ne d}D_e(\lambda)
```
with value zero below $x$. We can replace $V_k$ in (13) by
$p(\lambda)+q(\lambda)/\sqrt k$ at total cost $O(1)$.
Indeed $r_d/\sqrt k\ll\lambda/\sqrt M\ll N^{-1/2}$. Products of
two such terms cost $O(1/N)$ pointwise. Lower clipping is exact as
$r_d=0$ when $\ell_d\le0$. Upper clipping can affect the expansion
only within $O(N^{-1/2})$ of one of the finitely many solutions
$\ell_d=1$, with pointwise error $O(N^{-1/2})$. The total weight
$\sum_k N/k$ at fixed $\lambda$ is $O(N)$.

Finally over $M/b\le k\le M/a$ we have
```math
\sum \frac Nk=N\log(b/a)+O(N/M),\qquad
\sum\frac N{k^{3/2}}
=\frac{2N}{\sqrt M}(\sqrt b-\sqrt a)+O(N/M^{3/2}).
```
The integrated errors are $O(\log N)$ from $M\gg1$ onward.
Since $\int p=A(v)$ and $`\int q(\lambda)/\sqrt\lambda\,d\lambda=B(v)`$,
this proves (2). In the second identity the coefficient in (3)
comes from
```math
\frac{r_d}{\sqrt\lambda}
  =\frac{(d-1)^{3/2}}d\sqrt{\lambda(L_d-\lambda)}
\qquad(0\lt \lambda\lt L_d).
```

## 6. A relative count at the first transition

Write $\beta=\beta_2$, $\alpha=\sqrt2$, $z=v-\beta$. Uniformly for
$0\le z\le1/4-\beta$ one has the elementary refinement
```math
\boxed{\quad E(c;v)=\frac{2\sqrt2\,z^2}{c}
                         +O(1+z/\sqrt c).\quad}                  \tag{14}
```
In particular it is a relative asymptotic throughout
$z/\sqrt c\to\infty$ in the indicated range.

Let $N=1/c$ and choose a convergent $p/q$ of $\alpha$ with
$q\asymp\sqrt N$ and $`|\alpha-p/q|\le q^{-2}`$. Such denominators
are available by the Pell recurrence, with consecutive ratios at
most three. In every full block of $q$ consecutive $k$ the phases
$y_2$ visit a fixed interval of length $w$ exactly $qw+O(1)$ times.
Indeed the block differs from a translate of the grid of denominator
$q$ by at most $1/q$ in each point. The same estimate as an upper
bound holds in every partial block.

By the [first-quarter theorem of Part IX](09-first.md),
a successful row admits a two-value vector with numerator $P$ and
$l$ small terms. Its score is
$`((P-1)^2-(l-1)^2)/4>C(k)`$, so $`P>X_2`$. For $k\ge1$ the mass bound
gives $P\le\sqrt{a_2}(k+v)=\alpha k+O(1)$ since $ck\le16$.
Consequently $l=O(\sqrt k)$. The exact price gives
```math
\frac{P\sqrt{a_2}}2-\frac{\delta l}{2\sqrt{a_2}}
\le k+v,\qquad
0\lt y_2\le P-X_2
\le\alpha z-\eta ck+O(c\sqrt k)
```
for some absolute $`\eta>0`$, by $\sqrt{a_2}-\alpha\gg c$.
After discarding boundedly many indices this forces
$k\ll zN$ and $y_2\le\alpha z$. In particular the first block
$k\le q$ contains only $O(1+qz)$ successes.

For $k\ge q$ in this range compare with the ideal test
$`y_2<\alpha(z-k/(4N))_+`$. A successful two-value vector satisfies
the upper estimate of Section 2 for $d=2$ alone. Indeed its
numerator is $P=\lceil X_2\rceil$ since $`\alpha z<1`$, and its
price and score give (8) directly with $n$ replaced by $l$.
Conversely the ordinary $d=2$ construction suffices with a margin
$O(1/k)$ away from each endpoint. Thus the difference from the
ideal test is confined to strips of width $O(1/q)$, using
$1/k\le1/q$ and $r_2/\sqrt k\ll1/q$. The moving endpoint changes
by $O(1/q)$ in a block. Complete blocks therefore give their
integrated lengths with error $O(1)$ each. The first and last
partial blocks cost $O(1+qz)$ in total. Using a sufficiently large
constant in $k\ll zN$ includes the support of the ideal test and
leaves $O(1+zN/q)$ blocks. Integration gives
```math
\int_0^{4zN}\alpha(z-s/(4N))\,ds=2\sqrt2\,z^2 N ,
```
which proves (14).

## 7. Oscillation at a single fixed budget

There is an elementary reason for averaging in (2). Fix
$`\beta<v\le\beta_3`$, write $z=v-\beta$ and use
```math
p+q\alpha=(1+\alpha)^{2j+1},\qquad
c_q=4\left(1-\frac p{\alpha q}\right),\qquad
\phi_q=\{q\alpha v\}.
```
Here $j\to\infty$, $p^2-2q^2=-1$ and
$\rho=q\sqrt{c_q}=1+O(q^{-2})$. Then
```math
\boxed{\quad
E(c_q;v)=\frac{2\sqrt2 z^2}{c_q}
      +\frac{\Psi_z(\phi_q)}{\sqrt{c_q}}+O_v(c_q^{-1/4}),\qquad
\Psi_z(\phi)=4z(1/2-\phi)+4\sqrt{(z^2-(1-\phi)^2)_+} .\quad}      \tag{15}
```
At $v=1/4$ this simplifies to the alternating formula
```math
E(c_q;1/4)=\frac{2\sqrt2 z^2}{c_q}
       +\frac{(-1)^j z}{\sqrt{c_q}}+O(\log(1/c_q)).
\tag{16}
```
In particular no constant can replace the moving coefficient
pointwise, even at this rational budget.

**Proof.** Write $c=c_q$, $K=4z/c$. Only $d=2$ contributes except
for $O(\log q)$ rows. Indeed $L_4=0$ and nonpositive $\ell_d$
implies $r_d=0$, leaving only $`\|X_d\|\ll1/k`$ in (5)–(6).
In each dyadic block this catches $O(1)$ indices by quadratic
spacing. The same applies to $d=2$ for $`k>K`$ and to its end strips
$`\|X_2\|\ll1/k`$ at every $k$.

For $1\le k\le K$ let
```math
G(\lambda)=\sqrt{\lambda(z-\lambda/4)},\qquad
w_k=\sqrt c\,G(ck)=r_2/\sqrt k.
```
The test in (5) becomes
```math
\left\lfloor\frac{pk}q+\alpha v+w_k\right\rfloor
      -\left\lfloor \alpha k+1-\alpha/2\right\rfloor ,
\tag{17}
```
up to the boundary errors in (6). In fact $`0\le\ell_2+w_k<1`$ and
$`X_2+\ell_2+w_k=pk/q+\alpha v+w_k`$. Allow either convention on
equality, which is covered by those errors.

We first bound the remaining upper boundary errors
$`\|pk/q+\alpha v+w_k\|\ll1/k`$. For $k\le q$ this costs $O(\log q)$
by dyadic spacing for $\alpha$, as changing $p/q$ to $\alpha$
and dropping $w_k$ costs $O(1/q)$. In a block
$`iq<k\le(i+1)q`$, $i\ge1$, each such error requires
```math
\|\phi_q+\rho G(ck)\|\ll1/i.
```
There are $O(1)$ candidates per block, since multiplying the original
condition by $q$ restricts $pk$ modulo $q$ to a bounded number of
residues. For $ck\le z$ the derivative of $G$ is bounded below by a
positive constant. Thus among $`I\le i<2I`$ at most
$O_v(\min(I,1+q/I))$ blocks meet the required intervals in $ck$.
Summing over dyadic $I$ costs $O_v(\sqrt q)$. For $ck\ge z$ one has
$i\gg_v q$. The inverse image under $G$ of an interval of length
$O_v(1/q)$ consists of at most two intervals of length
$O_v(1/\sqrt q)$ by $G^2=z^2-(\lambda/2-z)^2$. These meet at most
$O_v(\sqrt q)$ blocks. This proves the required boundary bound.

First sum (17) without $w_k$. The linear terms sum to
$2\alpha z^2/c+O(1)$. For the lower floor the sum of fractional parts
differs from half the length by $O(\log q)$. Indeed the grid argument
in Section 6 gives $O(1)$ error on a block of any convergent
denominator, also for fractional parts by integration over intervals.
A greedy decomposition needs only $O(\log q)$ blocks by the Pell
recurrence. For the upper floor every complete block of $q$
fractional parts sums to $(q-1)/2+\phi_q$. On a partial block its
error from half the length is $O(\log q)$ by comparison with the
irrational rotation started at the same offset. On such a block
the change at each point is $O(1/q)$ away from the $O(1)$ possible
wraps. Thus summing without $w_k$ gives
```math
2\alpha z^2/c+\frac{4z}{qc}(1/2-\phi_q)+O(\log q).
```

Since $`0\le qw_k\le\rho z<1`$, the addition of $w_k$ increases the
upper floor by one exactly on the residue
$pk+\lfloor q\alpha v\rfloor\equiv-1\bmod q$ where
$\rho G(ck)\ge1-\phi_q$. The latter interval in $ck$ has length
$`4\sqrt{(z^2-(1-\phi_q)^2/\rho^2)_+}`$. Its count on that residue
is the length divided by $qc$, up to $O(1)$. Replacing $\rho$ by
1 in the square root costs $O(1/q)$ there, and
$1/(qc)=1/\sqrt c+O(1/q)$. This proves (15).

For $v=1/4$, $p\bmod4$ alternates between 1 and 3 by the Pell
recurrence. Thus $\phi_q$ alternates between $1/4+O(1/q)$ and
$3/4+O(1/q)$. Since $`z<1/4`$, the extra width never reaches another
grid point for large $q$. Also $`\|\phi_q+\rho G(ck)\|`$ stays bounded
away from zero, so only boundedly many blocks $i\ge1$ can meet the
upper boundary errors. This proves (16).

Finally, for almost every $v$ in this range the phases $\phi_q$
are uniformly distributed along $j$. For each nonzero integer
frequency, the squared modulus of the mean of the first $n$
exponentials integrates to $1/(\alpha n)$ on $`[0,1/\alpha]`$ by
orthogonality. Summing over square $n$ gives convergence to zero
almost everywhere along squares, and the intermediate averages
differ by $o(1)$. Apply the equidistribution criterion at all
nonzero integer frequencies. Thus the limiting distribution of
the scaled remainder along this sequence is $\Psi_z(U)$ for a
uniform $U$ on $`[0,1]`$. Its mean is $\pi z^2=B(v)$, as in (2).

## 8. An exact count and a logarithmic term at one quarter

This refinement of (16)
uses only the two-value theorem for $v=1/4$ from
[Part IX](09-first.md) and elementary Pell arithmetic.

Write $\alpha=\sqrt2$, $L=1+\alpha$, $z=3/4-\alpha/2=L^{-2}/4$,
and for $j\ge0$ put
```math
W=p_j+\alpha q_j=L^{2j+1},\qquad
c_j=4(1-p_j/(\alpha q_j))=\frac4{\alpha q_j W}.
```
Thus $`p_j^2-2q_j^2=-1`$. As $j\to\infty$,
```math
\boxed{\quad
E(c_j;1/4)=\frac{2\alpha z^2}{c_j}
    +\frac{(-1)^j z}{\sqrt{c_j}}
    -\frac74 j+\frac54-\frac{17\alpha}{64}+O(\sqrt{c_j}).
\quad}                                                    \tag{18}
```
In particular the logarithmic error in the two-term formula on this
sequence is sharp.

### An exact count for every $j\ge2$

Abbreviate $p=p_j$, $q=q_j$, $c=c_j$, $r=\sqrt{a_2}$,
$\delta=c/(1-c)$ and
```math
K=\frac{4z}{c}=\frac{L^{4j}+L^{-2}}8,\qquad
N_j=\frac{L^{4j}+L^{-4j}+6}8=q_jq_{j-1}\quad(j\ge1),\qquad N_0=1 .
```
In particular $`0<N_j-K<1`$ for $j\ge1$. We claim that for every $j\ge2$
```math
E(c;1/4)=
\sum_{k=1}^{N_j}
\left(\left\lfloor \frac{pk}{q}+\frac\alpha4\right\rfloor
      -\left\lfloor \alpha k+1-\frac\alpha2\right\rfloor\right)
-(2j-1) .                                                  \tag{19}
```

Put $X=\alpha k+1-\alpha/2$ and $Y=pk/q+\alpha/4$. Here $q\ge29$, $`W>82`$, $`cq^2=1+W^{-2}<1.001`$, $`c<.0012`$ and $`140<K<.172q^2`$. We have
```math
Y-X=\alpha(z-ck/4),\qquad q\|Y\|\ge (1-W^{-1})/4\gt .246
```
since $\alpha q=p+1/W$ and $p$ is odd. In particular the summand at $N_j$ is zero, using $`q(X-Y)<.013`$ there. All other summands count a single integer $P$ with $`X<P\le Y`$, if present.

Any gain occurs at $k\ge21$ and is attained by a two-value vector by Part IX. The bound (Q2) there implies
```math
0\le -ck^2+(4z+1.7c)k-2.875 ,
```
by squaring $2\sqrt{C(k)+1}\le (k+1/4)\sqrt{2-c}-\sqrt{1-c}$ and using $\sqrt{(2-c)(1-c)}\ge\alpha-1.1c$. This forces $`k<K`$, since the right side is already negative at $K$ and decreases thereafter.

At a gaining row take the numerator $P$ from Part IX, so $`0<P-X<1`$. With $l$ small terms, score and budget require
```math
(P-1)^2-(l-1)^2\gt 2k(k-1),\qquad
P\le\theta+\frac{cl}{2-c},\qquad \theta=2(k+1/4)/r .
```
For $k\le N_j$ we have
```math
0\le Y-\theta\le\alpha c(1/16+c(k+1/4))\lt .34c,\qquad
q(Y-\theta)\lt .012
```
by $1-c/4-c^2\le\sqrt{(1-c)/(1-c/2)}\le1-c/4$. Since the strict score gap in the integer squares is at least four, $`(l-1)^2<2\alpha k(P-X)`$. First $`l/q<.74`$, then $`P-X\le\alpha z+cl/(2-c)<.074`$, and substitution gives $`l/q<.24`$. Thus $`q(P-Y)\le qcl/(2-c)<.121`$. The grid separation forces $P\le Y$. Conversely every counted integer $P\le Y$ has $P\le\theta$ by the same separation.

It remains to test the score at a counted numerator. Put $m=P-1$,
$x=2k-1$, $`D=2m^2-x^2>0`$. The gain is
$(D+1-2(l-1)^2)/8$. The best choice uses $l=1$ if $m$ is even,
$l=2$ if $m$ is odd, both affordable since $P\le\theta$.
The respective residues of $D$ modulo 8 are 7 and 1. Thus only
$D=1$ fails. Its positive solutions are exactly $x=p_i$, $m=q_i$
for $i\ge0$, by the negative Pell equation. Thus
```math
k_i=(p_i+1)/2,\qquad P-X=L^{-(2i+1)}/\alpha.
```
The ratio $(P-X)/(\alpha z)$ is $2L^{1-2i}$. At $i=0$ it exceeds one. At $i=1$ it is $`2/L<1-4/K`$. For $2\le i\le2j-1$ it is at most $`2/L^3<.16`$, and $`k_i/K<2/L+4L^{-4j}<.84`$. Thus every $1\le i\le2j-1$ is counted. Since $`k_{2j}/K>2L/(1+L^{-4j-2})>1`$, no later one is counted. This proves (19). For $j=1$ the sum is zero and the subtraction would give a negative answer.

### The lower fractional parts

Set $`S_j=\sum_{k=1}^{N_j}(\{\alpha(k-1/2)\}-1/2)`$.
For $s\ge1$ write $U_s=A+\alpha B=L^{4s-2}$, so
$A^2-2B^2=1$. Then
```math
N_s-N_{s-1}=2B,\qquad N_s+N_{s-1}=3(A+1)/2 .
```
In this block replace $\alpha$ temporarily by $A/B$.
The fractional parts of $A(2k-1)/(2B)$ are the odd grid modulo
$2B$, each twice, with mean $1/2$. The true points shift down by
$(k-1/2)/(BU_s)$. Exactly one crosses zero.

To verify the crossing, we have $`N_{s-1}< (A+1)/2`$ since
$N_{s-1}=3(A+1)/4-B$ and $`A+1<4B`$. Also
$`N_s-1/2<3U_s/2`$, so only the smallest grid point can cross.
That point occurs at $k=(A+1)/2$ and $(A+1)/2+B$ because
$A^2\equiv1\bmod 2B$. Both belong to the block, the second since
$(A+1)/2\le B$. The crossing requires $`k-1/2>U_s/2`$, which
holds just at the second occurrence. Hence
```math
\begin{aligned}
S_s-S_{s-1}
&=1-\frac{N_s+N_{s-1}}{U_s}\\
&=\frac14-\frac{3}{2U_s}-\frac{3}{4U_s^2}.
\end{aligned}
```
As $S_0=(\alpha-1)/2$, the two geometric sums give
```math
S_j=\frac{\alpha-1}{2}+\frac j4-
\frac{3(1-L^{-4j})}{8\alpha}-\frac{1-L^{-8j}}{32\alpha}.
```

### Summation

The upper fractional parts in (19) average exactly
$`1/2+(\{q\alpha/4\}-1/2)/q`$ since $q\mid N_j$. Taking
$N=N_j$ we obtain
```math
E(c;1/4)=\alpha N(z-c(N+1)/8)
       +\frac Nq(1/2-\{q\alpha/4\})+S_j-(2j-1).
```
Together with $`\{q\alpha/4\}=1/2-(-1)^j/4+1/(4W)`$ and the exact expression for $S_j$, this eliminates the entire floor sum. The counts for $j=2,3,4,5$ are $3,137,5085,171259$. The first term is $2\alpha z^2/c-\alpha z/2+O(c)$ by
$N=4z/c+O(1)$. Since $p\bmod4$ alternates between 1 and 3,
```math
\frac Nq(1/2-\{q\alpha/4\})
  =\frac{(-1)^j z}{\sqrt c}-\frac{\alpha z}4+O(\sqrt c)
```
by $q\sqrt c=1+O(c)$ and $c q W=4/\alpha$.
The constant terms sum to
$1+(\alpha-1)/2-13/(32\alpha)-3\alpha z/4=5/4-17\alpha/64$,
as claimed.
