# XX F. A linear oscillation at the full upper limit

Use the notation and the leading constant $K_J$ of
[the phase mean](20-mean.md). Let
```math
\Lambda=6-2\sqrt2,\qquad
S(c)=\sum_{k\le\Lambda/c}J_c(k).
```

**Theorem.** For every real $B$,
```math
\limsup_{c\downarrow0}c\left|S(c)-K_Jc^{-3/2}-Bc^{-1}\right|\gt 0.
```
The same conclusion holds with any fixed leading coefficient in
place of $K_J$. This supplements the simpler two-window argument
in [the oscillation note](20-window.md). We use the uniform
row formula of [the jump calculation](20-hits.md), including
its $O(1)$ error at collisions, and the candidate theorem.

Take
```math
p+q\sqrt2=(1+\sqrt2)^{2j+1},\qquad
c_q=\frac{2}{2q^2+1},\qquad c_q(s)=c_q+s/q^3,\qquad |s|\le1 .
```
Then $p^2-2q^2=-1$ and $`2/\sqrt{a_2(c_q)}=p/q`$ exactly.
We will pass to a subsequence of $j$ and show that
```math
D(s)=\lim_{j\to\infty}
\frac{S(c_q(s))+S(c_q(-s))-2S(c_q)}{q^2}
\quad\text{satisfies}\quad
\lim_{s\downarrow0}\frac{D(s)}s
\le-\int_3^{3.1}\frac{\lambda}{2\sqrt2}\,d\lambda\lt 0.       \tag{1}
```
The same second difference of either $c^{-3/2}$ or $c^{-1}$,
divided by $q^2$, tends to zero for fixed $s$. Thus (1) suffices.

## 1. Distribution in a narrow strip

Here is the arithmetic lemma needed to ensure that other collisions
cannot cancel the endpoint effect. Let $\alpha(c)$ be real analytic
near zero, $`a=\alpha(0)>0`$ irrational with $a^2$ rational, and
$b=\alpha'(0)\ne0$ in $\mathbb Q(a)$. Let $\beta(c)$ be a real
analytic vector such that $1,a$ and all coordinates of $\beta(0)$ are
rationally independent. On
$\mathbb R^2\times\mathbb T^{\dim\beta}$ put
```math
\mu_q=\frac1q\sum_{n,m\in\mathbb Z}
\delta_{(n/q^2,\,q(n\alpha(c_q)-m),\,n\beta(c_q)\bmod1)} .
```
For any finite number of such choices there is a common subsequence
on which all these measures converge vaguely. Each limit is the
product of Haar probability in the torus and a measure $\nu$ on
the plane invariant under translations along some line. In bounded
strips of the second coordinate, the first marginal has bounded
density. In particular any graph of a real analytic function with no
affine subinterval has $\nu$-measure zero.

**Local bounds.** We have $`\|na\|\gg1/|n|`$ by the quadratic norm.
Hence in a block of $\epsilon q$ consecutive $n$ the values of
$n\alpha(c_q)$ modulo one have separation $\gg1/q$ for a fixed
sufficiently small $`\epsilon>0`$, as the perturbation of the step is
$O(q^{-2})$. A bounded strip and a first-coordinate interval $I$
therefore have measure $`O(|I|+1/q)`$. This proves local boundedness
and the marginal assertion. The projected plane lattice has
covolume $1/q$ and a nonzero vector of length $O(q^{-1/2})$ by
Dirichlet approximation with denominator at most $q^{3/2}$.
Take a subsequential limit of its direction. Integer multiples of
these vectors approximate any translation in the limiting direction,
proving invariance of the projected limit by testing against compactly
supported continuous functions. The assertion about graphs follows
by averaging along this line, since every parallel line intersects
such a graph in a set of length zero.

**Escape of nonzero torus frequencies.** Fix a nonzero integer
vector $l$, put $\eta=l\cdot\beta(0)\notin\mathbb Q(a)$, and fix
a positive constant $C$. We show that the set of indices $j$ admitting
integers $N,M$ with
```math
|N|\le Cq,\qquad
|N\alpha(c_q)+l\cdot\beta(c_q)-M|\le C/q^2                 \tag{2}
```
has upper density zero. In this proof $q=q_j$.

Suppose instead it has positive upper density. There are fixed
integers $`0<r<t`$ such that $j,j+r,j+t$ all belong to this set for
a set of $j$ of positive upper density. Indeed partition long
initial segments of high density into sufficiently long blocks of
fixed size. A positive fraction contain three hits. Choose their
offsets by pigeonhole. The same argument gives pairs at a fixed
positive gap for any set of positive upper density.

Let $u_f=(3+2\sqrt2)^f$ for $f=0,r,t$. Write $`N_f,M_f`$ for the
solutions at $j+f$. Since $`q_{j+f}=u_f q+O(q^{-1})`$, (2) yields
```math
aN_f-M_f+\eta=-bN_f/(u_f^2 q^2)+O(q^{-2}).
```
For $f=r,t$ write $`D_f=N_f-N_0`$, $`L_f=M_f-M_0`$. If $D_f=0$,
subtraction gives first $L_f=0$ and then $N_0=O(1)$, impossible
for infinitely many indices by independence. Otherwise
$`|aD_f-L_f|=O(1/q)`$, hence $`|D_f|\asymp q`$ by the quadratic norm.
The nonzero numbers $`B_f=a^2D_f^2-L_f^2`$ are bounded rationals of
bounded denominator. Restrict to a set of positive upper density
on which both are fixed. With $`x_f=D_f/q`$ and $y=N_0/q$ we get
```math
y=\frac{x_f}{u_f^2-1}
  +\frac{B_f u_f^2}{2ab(u_f^2-1)x_f}+O(1/q).             \tag{3}
```
This follows by using $`aD_f-L_f=B_f/(aD_f+L_f)`$ in the
subtracted equations.

The quotient $`(L_t+aD_t)/(L_r+aD_r)`$ has finitely many values.
It and its conjugate are bounded, and after rationalizing the
denominator its two rational coefficients in the basis $1,a$
have bounded denominators. Restrict again to a positive upper
density set with fixed quotient $\gamma\in\mathbb Q(a)$.
Thus $`x_t=\gamma x_r+O(q^{-2})`$.

If $\mathbb Q(a)\ne\mathbb Q(\sqrt2)$, then
$`\gamma\ne(u_t^2-1)/(u_r^2-1)`$, since that ratio is irrational
in $\mathbb Q(\sqrt2)$ by conjugation. Equating (3) for $r,t$
and multiplying by $x_r$ therefore forces $x_r^2$ to approach a fixed
positive constant. Fix its sign on a positive upper density subset.
Choose pairs of indices in this subset at a fixed gap $`g>0`$.
The quotient of $`L_r+aD_r`$ at the later and earlier indices has only
finitely many possible values in $\mathbb Q(a)$ by the same norm
argument. It tends to $u_g$, a contradiction.

If the fields coincide, compare $`L_r+aD_r`$ directly with
$p+q\sqrt2$ by the same quotient argument. On a subsequence,
$x_r=x+O(q^{-2})$ for a nonzero $x\in\mathbb Q(\sqrt2)$.
By (3), $`N_0=y_0 q+O(1)`$ with $y_0\in\mathbb Q(\sqrt2)$.
Since $p-q\sqrt2=O(1/q)$ and $N_0$ is integral, after a further
subsequence $N_0=Aq+Bp+C'$ with fixed rational $A,B,C'$.
Multiplication by $a$, a rational multiple of $\sqrt2$, shows that
$`aN_0-M_0`$ differs from $aC'$ by a rational of bounded denominator
plus $O(1/q)$. Its limit $-\eta$ must belong to $\mathbb Q(\sqrt2)$,
again a contradiction. This proves the density-zero assertion.

Take a diagonal subsequence avoiding (2) eventually for every $l$
and every integer $C$ and for all the finitely many systems at once.
For a smooth compactly supported test function $f$ on the plane,
Poisson summation on the plane lattice gives the $l$-th Fourier
test of $\mu_q$ as a sum of $\widehat f$ at
```math
\left(q^2(M-l\cdot\beta(c_q)-N\alpha(c_q)),\, N/q\right),
                 \qquad N,M\in\mathbb Z ,
```
using the torus character with positive sign and the Fourier
transform with negative sign. The formula also follows by
periodizing the test in the integer coordinates.
These frequencies escape every compact set by (2). They are
uniformly separated, since a difference with $`0<|N|\le\epsilon q`$
has $`\|N\alpha(c_q)\|\gg1/q`$ as above. Rapid decay now gives a
zero limit. Extracting vague limits and testing all torus characters
proves the product assertion.

## 2. Localization of the changes

Write $h_d=\sqrt d$, $`s_d(c)=\sqrt{a_d(c)}/d`$,
$`\sigma_d=1/h_d`$, $\kappa_d=(d-1)/(2d)$ and
$`m_d(\lambda)=(h_d-1)/2+\kappa_d\lambda`$ as in the phase formula.
Then $`s_d(c)=\sigma_d(1+\kappa_dc+O(c^2))`$. Use
$\lambda=k/q^2$ as the limiting row coordinate.

Replacing all three summation ranges by $k\le\Lambda q^2$ costs
$o(q^2)$. Only $O(q)$ rows change. In those rows an improving
integer numerator must have $n=O(\sqrt q)$ by the score expansion
in the jump calculation, since $x\le1+O(1/q)$ for an active
center, $ck=\Lambda+O(1/q)$ and $m_d(ck)\ge1-O(1/q)$.
The other candidates give $O(1)$ jumps there. The same bound
follows directly from stability on the stable side.

At $c=c_q$ take a fixed sufficiently large constant $C$.
There are two types of relevant strips.

* An endpoint event at $n=k+1$, with
  $`\xi=q(n/s_d(c_q)-P)`$ and $`|\xi|\le C`$.
  In §1 take $\alpha=1/s_d$ and the other four reciprocal steps
  as $\beta$. The first coordinate tends to $\lambda$.
* A pair event $`d<e`$ at the center $`P s_d(c_q)`$ lying in the row,
  with $`\xi=q(Ps_d(c_q)/s_e(c_q)-Q)`$ and $`|\xi|\le C`$.
  Take $n=P$, $`\alpha=s_d/s_e`$ and
  $`\beta=(s_d,(s_d/s_f)_{f\ne d,e})`$ in §1. The first coordinate
  times $\sigma_d$ tends to $\lambda$.

All these steps satisfy the assumptions there. In the pair case
multiply the unperturbed independence relation by $h_d$ to recover
the original independent set of radicals and 1. The normal
derivatives are $`-h_d\kappa_d`$ and $`(h_e/h_d)(\kappa_d-\kappa_e)`$,
respectively. In particular these strips contain only $O(q)$ events.
A point exactly at a row boundary can be assigned to either row in
the pair description. Such multiple events are negligible as below.

We justify using these strips even though a per-row $O(1)$ error
over *all* rows would be too large here. Compare the candidates at
$c_q(s)$ for $`|s|\le1`$. Integer lists at one center have fixed scores
and a fixed internal order, including ties. Indeed the prices relative
to that center are a common positive factor times the integer-length
parameters of the jump calculation. All individual pair scores
are constant for small positive $c$ by the finite label set.
One may include the lists at every affordable numerator since these
are actual constructions and the candidate theorem gives the optimum.
Every integer list that can exceed $C(k)$ in the row costs within
$O(c\sqrt k)=O(1/q)$ of its center. For each label $`b<d`$ the square
of its coordinate has pair loss at least $1/(2d)$ for small
$c$, since squarefreeness gives $d\nmid b^2$. The diagonal loss
identity $`T^2-2B<3k+1`$ therefore forces each low multiplicity
$N_b=O(\sqrt k)$. The advance is
$`\delta\sum_{b<d}(d-b)N_b/(dz_d)=O(c\sqrt k)`$. Centers move
by at most $O(k/q^3)=O(1/q)$, so separated groups stay in the same
order throughout the comparison. The left endpoint cannot intersect
an improving group for large $k$ since the heights there are negative.

The finitely many types of other prices in Part II add only $O(q)$
exceptional rows where their order might change. Here are details.
Each fixed tail has price $P s_d(c)+b(c)$ with a fixed analytic
offset, indexed by an integer $P=O(q^2)$, possibly in a residue
class. Include the zero offset for comparisons with integer groups.
At equal roots the order is fixed for small positive $c$, since
only bounded differences of the two indices matter and the
differences are analytic also at zero. There is no interleaving
of such a tail with an integer group at the same root, since every
noninteger tail in Part II, §1.1 has limiting offset strictly
between zero and one in numerator units. At distinct roots a proximity
$O(1/q)$ gives a strip
$`\|P s_d(c_q)/s_e(c_q)+b'\|\le C'/q`$ for a fixed row-independent
shift $b'$ at that $q$. The spacing argument in §1 applies equally
to such translates. The endpoint, stable and exceptional root-four
prices have the form $`k\,v(c)+b(c)`$ with $v=1$ or
$v=\sqrt{a_4}/2$, after fixing the parity and the finitely many
analytic branches. Comparison with a root $d$ uses the same spacing
argument with step $`v/s_d=h_d+O(q^{-2})`$. For two prices of this
last affine type their order is fixed if the slopes agree.
Otherwise their difference has slope of magnitude $\asymp q^{-2}$
in $k$, so a proximity $O(1/q)$ again affects only $O(q)$ rows.
The integer endpoint has the same treatment.

Outside all these exceptional rows and the two relevant strip types,
the exact jump count is consequently unchanged. On exceptional rows
*outside* the relevant strips, the uniform formula of the jump
calculation gives a difference $O(1)$ per row. Indeed the positive
centers are separated and away from the endpoints on their full
advance ranges, and their heights vary by $O(q^{-2})$ at most,
since
```math
\frac{d}{dc}\left(Ps_d(c)-k-m_d(ck)\right)
  = O(1)
\qquad(P=h_d k+O(1),\ ck=O(1)).
```
Complete-record square roots change by $O(1/q)$ or less. The bounded
initial rows cost $O(1)$ altogether. This proves that only the two
listed types matter after division by $q^2$.

On each listed strip the other coordinates are uniform by §1.
Thus simultaneous strip events in the same row cost $o(q)$ rows.
For clarity, at an endpoint the remaining coordinates are the
fractional distances back to the other grids, measured in their
respective spacings. At a pair the torus coordinates are the
within-row position $x$ of the distinguished center and the
fractional distances back to all other grids. Another endpoint
or coincidence therefore lies on a finite union of affine
hyperplanes of measure zero in these coordinates. Two coincidences
of the same two grids in one row are impossible in the limit by
their irrational spacing ratio. Since $J_c(k)=O(q)$ these multiple
events may be discarded. Likewise restricting to $\lambda$ away from
$0,\Lambda$ and then letting the restriction shrink loses arbitrarily
little by the first marginal bound. Choose $C$ beyond all possible
interactions and with no mass at the two strip boundaries, by
extracting the measures on the entire space before this restriction.

## 3. The limiting profiles in the strips

Use the limiting measures from §1, with the first coordinate
rescaled as in §2. Each integer group at limiting position $x$
has height $`H_d=x-m_d(\lambda)`$. At a positive height $`y<H_d`$,
the scaled earliest price relative to $x$, apart from the common
choice of origin within a pair, is
```math
X_d+\kappa_d\lambda s-A_d\sqrt{\lambda(H_d-y)},\qquad
A_d=\sqrt2(d-1)/d .                                      \tag{4}
```
Here $X_d$ is the initial displacement of its center on the
$q$ scale. Its count density in $J/q$ along the height axis is
```math
w_d(y)=\frac{L_d\sqrt\lambda}{\sqrt{2d(H_d-y)}}.
```
These are respectively the inverse curve and the length density
in the uniform row formula, since
$`q\omega_d\sqrt{2dk}\to A_d\sqrt\lambda`$ and the center moves by
$\kappa_d\lambda s/q+o(1/q)$. At a given height use the first
price, stopping at the right endpoint. Indeed on a rising curve the
test against each competitor in that formula is exactly comparison
of the first prices. Ties at isolated heights do not affect the
integrals.

All earlier groups contribute the same leading counts on the three
rows being compared. Their highest level together with zero gives
a floor $B_0$ for the event. In a pair event the outgoing top is
independent of $s$, so all later groups also cancel. For a group at
$x$ write $u_f$ for the fractional distance back to the preceding
$f$-point. This point has height $`x-\sigma_f u_f-m_f`$.
Thus $B_0$ is the maximum of zero, these values for the other roots,
and $`H_i-\sigma_i`$ for each participating root $i$. Earlier points
outside the row have negative height, so this convention is harmless.

**Endpoint.** Take $x=1$, $`X_d=-\sigma_d\xi`$, $`V=(H_d-B_0)_+`$.
The surviving count divided by $q$ tends to
```math
G(s)=L_d\sqrt{2\lambda/d}
\left(\sqrt V-\frac{(X_d+\kappa_d\lambda s)_+}
                        {A_d\sqrt\lambda}\right)_+ .       \tag{5}
```
This is Lipschitz in $s$ with a uniform bound. When $`V>0`$ the
terminal truncation at $X_d=0$ gives a right derivative minus
left derivative of $-L_d\lambda/(2\sqrt d)$. The only possible
opposite corner, $`X_d=A_d\sqrt{\lambda V}`$, has measure zero.
Indeed if an outside root supplies the floor, vary its uniform
coordinate $u_f$. Otherwise $V$ equals $\sigma_d$ or $1-m_d$,
and both right sides are nonaffine analytic functions of $\lambda$
on the positive range. Apply §1. If $V=0$ the profile vanishes.

**Pair.** Write $`d<e`$, $`H_d-H_e=m_e-m_d>0`$ and
$`X_d-X_e=\sigma_e\xi`$. If $`H_e\le B_0`$ there is no change.
Otherwise the higher root index $e$ can contribute only for
$`B_0<y<H_e`$. In $v=\sqrt{H_e-y}$ the difference of its rival's
price and its own is
```math
X_d-X_e+(\kappa_d-\kappa_e)\lambda s
+\sqrt\lambda\left(A_e v-A_d\sqrt{v^2+m_e-m_d}\right).       \tag{6}
```
It increases with derivative at least
$`\sqrt\lambda(A_e-A_d)>0`$. Thus there is at most one switch.
The densities in the $v$ coordinate are bounded by a constant
times $\sqrt\lambda$ for both roots. The integrated winning
density $G(s)$ is uniformly Lipschitz in $s$ by the derivative
bound, and differentiable at zero unless (6) vanishes there at
an end of the $v$ interval.

At $v=0$ this equality would require
$`X_d-X_e=A_d\sqrt{\lambda(m_e-m_d)}`$, a nonaffine graph.
At $y=B_0$ write $`W=H_e-B_0>0`$. It would require
```math
X_d-X_e=\sqrt\lambda
\left(A_d\sqrt{W+m_e-m_d}-A_e\sqrt W\right).
```
The right side strictly decreases with $W$. If $B_0=0$ vary
the uniform $x$ and if $B_0$ comes from another root vary its
uniform $u_f$. In the remaining case $`B_0=H_d-\sigma_d`$ since
$`m_d+\sigma_d<m_e+\sigma_e`$. The right side becomes
```math
A_d\sqrt{\lambda\sigma_d}
   -A_e\sqrt{\lambda(\sigma_d-m_e+m_d)}.
```
This is nonaffine on every positive open subinterval of its domain.
Indeed the second radicand has a simple zero at its positive
upper endpoint, where its square root has unbounded derivative.
An affine identity on any smaller open subinterval would extend
by real analyticity up to that endpoint.
All these exceptional equalities have measure zero by §1.

## 4. A noncancelling corner

For fixed $s$ the normalized second difference in (1) converges
to the sum, over the finitely many strips, of the integrals of
$G(s)+G(-s)-2G(0)$ against the limiting measures. To justify passing
to the limit, take any sequence converging to a strip configuration
off the null sets of §2 and off torus coordinate cuts. The uniform
row formula, divided by $q$, gives (4)–(6) in the limit. One can
integrate first away from the tops and shrink those omissions
since any interval of heights of length $\epsilon$ contributes
$O(\sqrt\epsilon)$ uniformly. The limiting comparison is unique
away from finitely many heights by (6). Thus the convergence holds
along every such sequence. Compact restriction away from the null
sets, followed by the uniform row bound and weak convergence, now
gives the stated integrals, with the factor $1/q$ per event from
the strip measures.

By the uniform Lipschitz bounds, division by $s$ and dominated
convergence as $s\downarrow0$ leaves only the nonpositive corners
of (5). For $d=2$ the endpoint strip contains every
$n\equiv0\bmod q$ at $\xi=0$ since $`1/s_2(c_q)=p/q`$.
The projected mass there is at least $d\lambda$ by the ordinary
Riemann sum with step $1/q$. Throughout $`3<\lambda<3.1`$ its
$V=1-m_2$ is positive for all other phases, since all other
roots and its own predecessor have negative heights. As $L_2=1$,
these points alone give the negative upper bound in (1).
This proves the theorem.

**Other weights.** The proof applies to $B_c(k)$ and $A_c(k)$
as well, replacing $L_d$ by the corresponding weight throughout.
For $A$, every new score is determined by the order of the candidate
prices, with a union at ties, by [Part XX A](20-hits.md). At isolated
integer centers the relative order and ties of the lists depend
only on their lengths. The covered targets at the right endpoint
must be included, except the triangular endpoint itself. The
same order argument of Section 2 therefore applies, including
comparison with that endpoint. The normalized estimates in the
strips follow from the same uniform formula. All three weights
at $d=2$ are one, so the same strictly negative bound in (1) holds.
