# XI, supplement. Typical counts and rare deviations

Fix $\alpha=\sqrt2$, $\beta=(\alpha-1)/2$ and $`\beta<v\le (\sqrt3-1)/2`$.
Put $z=v-\beta$. Use the normalized count
$`E(c;v)=\#\{k\ge0:\widehat F_c(k+v)>C(k)\}`$.
The stable correction is zero here. Define
```math
R(c)=\sqrt c\left(E(c;v)-\frac{2\alpha z^2}{c}\right),\qquad
B=\pi z^2,\qquad Z(c)=R(c)-B .
```

**Theorem.** Let $c$ be uniform on $`[h,2h]`$ and $h\downarrow0$.
Then $R(c)$ converges in probability to the constant $B$. More precisely,
```math
\mathbb E|Z|\ll_v h^{1/3},\qquad
\mathbb E|Z|^s\asymp_{v,s}\sqrt h\quad(s\ge2).
\tag{1}
```
For some $`\varepsilon_v>0`$ and every fixed
$`0<\varepsilon\le\varepsilon_v`$,
```math
\Pr(|Z|\gt \varepsilon)\asymp_{v,\varepsilon}\sqrt h .
\tag{2}
```
The entire constant $B$ comes from the extra numerators.
Section 2 describes **every** subsequential limit, and Section 5 gives
the limiting measures of the rare deviations. In particular, for
rational $v$ the variance divided by $\sqrt h$ has a nonconstant
periodic profile in $\log h$ along geometric sequences of windows.
The proofs below are elementary given the
[sharp two-value theorem](09-sharp.md) and the coarse stable
bound $ck\ge16$ from [Part I](01-stable.md).

## 1. A floor sum with a curved upper boundary

Write
```math
Q=c^{-1/2},\quad \omega=\alpha(1-c/4),\quad K=4z/c,\quad
G(x)=\sqrt{x(z-x/4)}\quad(0\le x\le4z).
```
For $X_k=\alpha(k-1/2)+1$ set
```math
Y_k=\omega k+\alpha v+G(ck)/Q,\qquad
S_\pm=\sum_{1\le k\le K}
          \big(\lfloor Y_k\pm Cc\rfloor-\lfloor X_k\rfloor\big).
```
For a sufficiently large constant $C$,
```math
S_- -O(\log Q)\le E(c;v)\le S_+ +O(\log Q).               \tag{3}
```

To prove this take $ck\le16$, since larger $k$ are stable.
By the two-value theorem a gain has an integer numerator $P$ and $l$ small
terms with $P-l$ nonnegative and even. The score and budget tests
are
```math
(P-1)^2-(l-1)^2\ge2k(k-1)+4,\qquad
P\le 2(k+v)/\sqrt{a_2}+\frac{cl}{2-c}.
```
For $k\ge1$ this gives $`P>X_k`$. Also
$P\le\sqrt{a_2}(k+v)=\alpha k+O(1)$, so $l=O(\sqrt k)$.
The first term on the right of the budget test is
$\omega k+\alpha v+O(c)$. Thus $`P-X_k\le\alpha z+O(\sqrt c)<1`$,
where even at the right endpoint $`\alpha z\le (\sqrt6-2)/2<1`$. Thus $P=\lceil X_k\rceil$. Put $y=P-X_k$.
Discard the $O(\log Q)$ indices with $y\le C_0/k$ for a large fixed
$C_0$. There are $O(1)$ such indices per dyadic block by $`\|m\alpha\|\gg1/m`$,
where $`\|\cdot\|`$ is distance to the nearest integer.
The largest $l$ allowed by the score and parity is now
$\sqrt{2\alpha ky}+O(1)$, by expanding the score test.
The budget test therefore becomes
```math
y\le b+c\sqrt{\alpha k y/2}+O(c),\qquad b=\alpha(z-ck/4),
```
meaning that a sufficiently large negative constant error suffices
and the positive one is necessary. One may replace $y$ under the
radical by $b_+$. For the upper estimate, completing the square gives
$\sqrt y\le\sqrt{b_+}+O(\sqrt c)$. For sufficiency the case
$`y<b-C_1c`$ is immediate for large $C_1$, and otherwise
$\sqrt y\ge\sqrt{b_+}-O(\sqrt c)$. The replacement costs $O(c)$
since $ck\le16$. This allows only $O(1)$ rows beyond $K$. Up to $K$
the square-root term becomes $G(ck)/Q$, proving (3), with a possible
negative lower summand only in the last $O(1)$ rows.

Let $`s(t)=1/2-\{t\}`$. The lower fractional parts have centered
sum $O(\log Q)$, uniformly on subintervals of the index range.
Indeed a block of any convergent denominator $q'$ of $\alpha$ differs
from a translated grid by $O(1/q')$ pointwise on the circle. This
gives $O(1)$ error for fractional parts, allowing the bounded number
of wraps. Greedy decomposition uses $O(\log Q)$ blocks since
successive Pell denominators grow geometrically with bounded ratios.
Summing the linear parts in (3) gives $2\alpha z^2/c+O(1)$, and
the curved part contributes $`Q\int_0^{4z}G(x)\,dx+O(1)=QB+O(1)`$
by bounded variation. Consequently
```math
\frac1Q\sum_{k\le K}s(Y_k-Cc)-O(\log Q/Q)
\le Z(c)\le
\frac1Q\sum_{k\le K}s(Y_k+Cc)+O(\log Q/Q).                 \tag{4}
```
Here and below sums over $k$ start at 1.

## 2. One formula for all shifts

Take a reduced $p/q$ with
```math
q\le 2Q^{3/2},\qquad |q\omega-p|\le 2Q^{-3/2}.
```
Such a choice exists by the pigeonhole principle. Put
```math
a=q/Q,\qquad \tau=(q\omega-p)/c,\qquad \phi=\{q\alpha v\}.
```
Then $a\gg1$ by $`\|q\alpha\|\gg1/q`$, and $`a,|\tau|\ll\sqrt Q`$.
Define the continuous profile, periodic in $\phi$,
```math
\mathcal P(a,\tau,\phi)=
  \frac1a\int_0^{4z}s\big(\phi+\tau x+aG(x)\big)\,dx.
```
Continuity for $`a>0`$ follows by dominated convergence, since the
phase is strictly concave and meets each integer at most twice.
Uniformly for the indicated choices,
```math
\boxed{\quad Z(c)=\mathcal P(a,\tau,\phi)+O_v(Q^{-1/2}).\quad}
\tag{5}
```

**Proof.** In either sum of (4) the argument is
$(pk+F(ck))/q$ with $F(x)=q\alpha v\pm Cqc+\tau x+aG(x)$.
On a complete block of $q$ indices, freezing $F$ at one endpoint
gives the sum $s(F)$ by the complete grid identity. The change in
the linear terms costs at most the oscillation of $F$ over the block.
For each integer crossed by $F$ there is just one possible residue
of $k\bmod q$ at which a floor can change. Across all blocks these
errors total $`O_v(1+a+|\tau|)`$ because $F$ has two monotone pieces
and total variation $`O_v(a+|\tau|)`$. The corresponding rectangle
sum of $s(F)$ differs from $`(qc)^{-1}\int_0^{4z}s(F(x))\,dx`$ by
the same bound, using bounded variation and allowing a last partial
interval.

The remaining incomplete block contributes $O_v(1+a+\log Q)$.
Split it into blocks of a Pell denominator comparable with $Q$
and one shorter block. On each, starting at the actual initial
offset, the arguments differ from a rotation by $\alpha$ by
$O(1/Q)$ since $`|\omega-\alpha|\ll Q^{-2}`$ and $G$ is bounded.
Each comparison costs $O(1)$ by spacing. Use the grid estimate
on complete blocks and the logarithmic estimate on the last one.

After division by $Q$ the errors so far are $O_v(Q^{-1/2})$.
Removing the offset $\pm Cqc$ in the integral also costs at most
this much. Indeed set $d_0=Cqc=Ca/Q$.
The difference $s(t\pm d_0)-s(t)$ has a periodic primitive
of size $O(d_0)$. Since $`|F''|\gg_v a`$, the region
$`|F'|\le\sqrt{a d_0}`$ has length $`O_v(\sqrt{d_0/a})`$.
On each remaining interval change variable to $F$ and integrate
by parts. Monotonicity of $1/F'$ gives the same bound.
This proves (5).

**Decay of the profile.** With $D=\sqrt{a^2+4\tau^2}$ and
$`J(t)=\{t\}(1-\{t\})/2`$, one has
```math
\mathcal P(a,\tau,\phi)
=\frac{4\tau}{aD^2}\big(J(\phi+4z\tau)-J(\phi)\big)
      +O_v(D^{-3/2}).                                       \tag{6}
```
Indeed set $x=2z(1+\cos t)$, $0\le t\le\pi$. The phase is
$U=\phi+2z\tau+zD\cos(t-t_0)$ with
$`(\cos t_0,\sin t_0)=(2\tau,a)/D`$.
In the weight $(2z/a)\sin t$ expand $\sin t$ about $t-t_0$.
The sine term integrates exactly using $J'=s$ almost everywhere.
The cosine term is $`(2z/D)\int_0^\pi\cos(t-t_0)s(U)\,dt`$.
Discarding $`|\sin(t-t_0)|\le D^{-1/2}`$ and integrating by parts
elsewhere gives $O_v(D^{-3/2})$, since the ratio
$\cos(t-t_0)/U'$ is monotone of size $O_v(D^{-1/2})$ on each
remaining piece.

**All subsequential limits.** If $`a+|\tau|\to\infty`$,
(5)–(6) give the constant $B$ for $R$. Otherwise pass to a
subsequence where both remain bounded. The primitive
integer norm $d=2q^2-p^2$ is eventually a fixed positive integer,
since $d=a^2+o(1)$. Thus $a\to\sqrt d$. If
$\phi\to\phi_0$ on the circle and $\tau\to\tau_0$, then
```math
R(c)\longrightarrow B+\mathcal P(\sqrt d,\tau_0,\phi_0).
```
Conversely take any sequence of such primitive solutions with
$q\to\infty$ and the indicated phase limit. Every $\tau_0\in\mathbb R$
is realized by
```math
c=\frac{c_{p,q}}{1+4\tau_0/(\alpha q)},\qquad
c_{p,q}=4(1-p/(\alpha q)).
\tag{7}
```
For $d=1,\tau_0=0$ this recovers the Pell oscillation in
[Section 7 of the counting theorem](11-counting.md).

## 3. Typical size and exceptional probability

Write $H=h^{-1/2}$, so $Q\asymp H$ throughout the window.
For any measurable choice in (5), for $1\le U,V\ll\sqrt H$,
```math
\Pr(a\le U,\ |\tau|\le V)\ll UV/H.                       \tag{8}
```
Indeed group $q\asymp MH$ dyadically with $1\ll M\ll U$.
Necessarily $`\|q\alpha\|\ll M/H`$ by the definitions. Spacing
$\gg1/(MH)$ allows $O(M^2)$ choices of $q$, each with only one
possible $p$ for large $H$. For each pair the linear condition on
$\omega$ cuts out relative length $O(V/(MH))$ in the window.
Summing the geometric series proves (8).

Group $a$ and $`1+|\tau|`$ by dyadic sizes $U,V$, allowing bounded
values in the first group. Equations (6) and (8) show that
```math
H\mathbb E|\mathcal P|^2
\ll_v \sum_{U,V}UV
      \left((U+V)^{-3/2}+\frac1{U(U+V)}\right)^2
\ll_v1 .                                                 \tag{9}
```
The sum converges by splitting at $U=V$. With (5) this gives
$`H\mathbb E|Z|^2\ll_v1`$. Boundedness gives the higher moment upper
bounds, and Chebyshev gives the probability upper bound.

To obtain matching lower bounds in **every** window, first find
a reduced fraction with $q\asymp H$ and
$`5h/4<c_{p,q}<7h/4`$. Apply Dirichlet approximation at
$\omega(3h/2)=\alpha(1-3h/8)$ with denominator at most $C_1H$.
The inequality $`\|q\alpha\|\gg1/q`$ forces $q\gg H$ independently
of large $C_1$. Thus the slope error is $O(1/(C_1H^2))$, as required.
Vary $c$ by (7) with $\tau$ in a fixed interval
$`[T,T+1/(4z)]`$ for sufficiently large $T$. These choices stay
inside the window, with $a$ bounded above and below by fixed
positive constants, and are permitted in (5).
Whatever $\phi$ is, the absolute difference of the two $J$ values
in (6) is at least $1/32$ on a subset of length $\gg_v1$,
since $J$ ranges over $`[0,1/8]`$ in a period. For large fixed $T$
the first term of (6) then dominates the remainder and is bounded
away from zero. Since $`|dc/d\tau|\asymp H^{-3}`$, this proves (2)
and the moment lower bounds of (1).

## 4. A mean estimate that isolates the variance

We prove the first bound of (1), which will also allow the
$O_v(Q^{-1/2})$ in (5) to be discarded in the limiting variance.
Write $e(t)=\exp(2\pi i t)$ and
```math
T_m=\sum_{1\le k\le K}e(mY_k).
```
For $J_0\ge2$ the elementary Fourier bound for either sum in (4)
is
```math
\left|\sum_{k\le K}s(Y_k\pm Cc)\right|
\ll K/J_0+\sum_{1\le m\le 2J_0}|T_m|/m .                  \tag{10}
```
For completeness, convolve $s$ with the kernel of integral one
proportional to $`|\sum_{j<J_0}e(jt)|^4`$, starting at $j=0$.
The nonconstant Fourier coefficients are $`O(1/|m|)`$ and vanish
for $`|m|\ge2J_0`$. The kernel is
$`O(J_0(1+J_0\|t\|)^{-4})`$ by the geometric sum, with normalization
given by integration near zero. The error at $t$ is therefore
$`O(1/J_0+(1+J_0\|t\|)^{-3})`$. For a dyadic strip
$`\|t\|\le1/L`$, $4\le L\le J_0$, majorize its indicator by a
constant times $`L^{-2}|\sum_{0\le j<L/2}e(jt)|^2`$.
The strip count is $`O(K/L+\sum_{m\le L}|T_m|/L)`$.
Summing the strips with weights $O((L/J_0)^3)$ gives (10).
Translations by $\pm Cc$ leave the moduli unchanged.

Take $J_0=\lfloor H^{5/3}\rfloor$. For $M\le 2J_0$ and
$`0<u\le1/2`$ we have
```math
\frac1M\sum_{M\le m\lt 2M}\Pr(\|m\omega\|\le u)\ll u .        \tag{11}
```
If $M$ is below a sufficiently small multiple of $H$ the spacing
of $m\alpha$ from zero and each other is $\gg1/M$, and the
perturbation $O(M/H^2)$ is smaller. For the other $M$ the number
of possible indices is $O(M(u+M/H^2))$ by spacing. Each probability
is at most $\min(1,O(uH^2/M))$ by the linear change in $c$,
giving the same result.

To estimate $T_m$, split $`0<ck<4z`$ into dyadic intervals of distance
$\asymp w$ from the nearer endpoint, down to $w\asymp H^{-2}$.
Smaller end pieces contribute $O(1)$ terms. On such an interval
the real phase $f(k)=mY_k$ has
```math
|f'-m\omega|\ll_v\Delta=\frac M{H^3\sqrt w},\qquad
|f''|\asymp_v\eta=\frac M{H^5 w^{3/2}},
```
with $f'$ decreasing. In particular $\Delta=o(1)$.
If $`\|m\omega\|`$ exceeds a large constant times $\Delta$,
the sum on this interval is $`O_v(1/\|m\omega\|)`$.
Otherwise it is $O_v(1/\sqrt\eta)$. To justify both estimates,
when a monotone derivative stays between two consecutive integers
at distance at least $r$ from them, the sum is $O(1/r)$.
Indeed telescope using
$e(f(k))=(e(f(k+1))-e(f(k)))/(e(f(k+1)-f(k))-1)$.
The reciprocal factors have size and total variation
$O(1/r)$ since the differences are monotone in the same interval.
For the second estimate discard where the derivative comes within
$\sqrt\eta$ of the nearest integer. This costs $O_v(1/\sqrt\eta)$
indices by the second derivative bound, and the first estimate
applies on the two remaining intervals.

By (11) the average absolute sum per such piece, over $m$ and $c$,
is $O_v(\log H+\Delta/\sqrt\eta)$ by dyadic summation in
$`\|m\omega\|`$. Here $`\Delta/\sqrt\eta=\sqrt{M/H}\,w^{1/4}`$.
Summing first over $w$ and then over dyadic $M$ in (10) gives
```math
\mathbb E\left|\sum_{k\le K}s(Y_k\pm Cc)\right|
\ll_v H^2/J_0+\log^3 H+\sqrt{J_0/H}
\ll_v H^{1/3}.
```
This proves $`\mathbb E|Z|\ll_v H^{-2/3}`$ by (4).

In particular, if one keeps only the ordinary numerator
$\lfloor 2(k+v)/\sqrt{a_2}\rfloor$, the upper test in (3) loses
the term $G(ck)/Q$. The same proof gives mean absolute error
$O_v(H^{-2/3})$ after subtracting the leading count and scaling
by $\sqrt c$, with limiting constant zero. In (10) the upper
exponential sums then obey the geometric bound directly, and
(11) gives $O(\log H)$ per dyadic frequency group.

## 5. A periodic law for the rare events

Here is the finer structure when $v$ is rational.
Put $U=3+2\alpha$ and choose any positive integer $P$ for which
multiplication by $U^P$ on the integer coefficients of
$`\mathbb Z[\alpha]`$ is the identity modulo the denominator of $v$.
This is possible since the matrix has determinant one.
For each fixed $`t>0`$ take
```math
h=h_j=t U^{-2Pj},\qquad j\longrightarrow\infty .
```
Index a sum by all primitive integer pairs $(p,q)$ with
$`q>0`$, $`|p|<\alpha q`$. Allow negative $p$. For each put
```math
d=2q^2-p^2,\quad \eta=p+q\alpha,\quad
l_\eta=\frac{8d}{\eta^2},\qquad r=l_\eta/t .
```
Only $1\le r\le2$ is used. Let $I_r=\mathbb R$ for $`1<r<2`$,
$`I_1=(-\infty,0]`$, and $`I_2=[0,\infty)`$.

For every bounded continuous function $f$ vanishing in a
neighborhood of zero,
```math
\boxed{\quad
\lim_{j\to\infty}\frac{\mathbb E f(Z(c))}{\sqrt{h_j}}
 =\mathcal L_t(f)
 :=\frac4\alpha\sum_{1\le r\le2}
      \frac{r^{3/2}}{\sqrt d}
      \int_{I_r} f\big(\mathcal P(\sqrt d,\tau,\{pv\})\big)\,d\tau .
\quad}                                                      \tag{12}
```
For these tests the sum is finite. The formula extends by absolute
convergence to $`f(x)=|x|^s`$ for every real $s\ge2$.
In particular along these windows
```math
\frac{\operatorname{Var}(R(c))}{\sqrt{h_j}}
    \longrightarrow \mathcal L_t(x^2).
```
Each moment profile is positive, multiplicatively periodic under
$t\mapsto U^{2P}t$, and nonconstant.

**Proof.** First take $f$ vanishing near zero. By (5)–(6) its
support in the window requires bounded $a$ and $`|\tau|`$.
Thus only reduced approximations $p'/q'$ with $q'\asymp H$
and bounded positive $d=2(q')^2-(p')^2$ matter. For fixed bounds
on $`a,|\tau|`$ the corresponding intervals (7) are disjoint for
large $H$, by separation $\gg H^{-2}$ of their rational slopes
and the interval lengths $O(H^{-3})$.
Divide $p'+q'\alpha$ by $U^{Pj}$. This gives a primitive $\eta$
as above with unchanged norm, lying in a fixed compact subinterval
of $(0,\infty)$. For bounded $d$ only finitely many indices result
since $2\alpha q=\eta+d/\eta$.

Conversely, for each fixed index take $p'+q'\alpha=\eta U^{Pj}$.
Then $p'$ is eventually positive, $p'\equiv p$ modulo the denominator
of $v$ and $\alpha q'-p'=d/(\eta U^{Pj})$. Hence the phase in
(5) tends to $`\{pv\}`$ on the circle. The rational center is
```math
c_{p',q'}=\frac{8d}{\eta^2 U^{2Pj}+d},\qquad
c_{p',q'}/h_j=r+O(h_j).
```
In the detuning variable $\tau$ of (7), for bounded $\tau$ one has
```math
q'\sqrt c\to\sqrt d,\qquad
\frac{|dc/d\tau|}{h_j^{3/2}}\longrightarrow
                 \frac4\alpha\frac{r^{3/2}}{\sqrt d}.
```
The allowable interval in $\tau$ tends to $I_r$ if $1\le r\le2$,
and is eventually absent on compact sets otherwise. At $r=1,2$
the displacement $O(h_j)$ in the ratio is negligible compared
with the relative width of order $\sqrt{h_j}$, giving the stated
half lines. Apply (5) on each interval and integrate. The same
bounds (6) truncate the limit to bounded $d,\tau$. This proves
(12) for the first tests.

For the extension we need
```math
\lim_{\delta\downarrow0}\limsup_{h\downarrow0}
 H\mathbb E\big[|Z|^2\mathbf1_{\{|Z|\le\delta\}}\big]=0.
```
For $`|Z|\le 2C_2H^{-1/2}`$, where $C_2$ bounds the remainder in (5)
on the window, the left expression before limits is at most
$`2C_2\sqrt H\,\mathbb E|Z|=O_v(H^{-1/6})`$ by Section 4.
For the other values $`|Z|\le 2|\mathcal P|`$. Thus (9) bounds the
remaining part by the same convergent dyadic series with each squared
bound truncated at a constant times $\delta^2$. This tends to zero.
Since $Z$ is uniformly bounded, continuous cutoffs now give (12)
for all the stated powers, uniformly in the phase $t$ as regards
the small-value truncation. The squared mean of $Z$ is $o(\sqrt h)$
by (1), proving the assertion for the variance.

Positivity follows from (2), periodicity by shifting $j$.
For nonconstancy, crossing $t=l_\eta$ removes one positive
contribution from the moment formula, by (6) and the choice of
large detunings used in Section 3. No other center can enter there.
In fact $l_\eta=-8\bar\eta/\eta$, where the bar changes the sign
of $\alpha$. Ratios of centers have norm one and hence cannot
equal 2. Equality of centers forces the two indices to have rational
ratio, hence to coincide by primitivity. For tests cut off near zero
there are only finitely many centers locally. The one-sided jumps
of those finite sums pass to the moments by the uniform small-value
estimate above. Thus the moment profiles have actual jumps in
$\log t$.

**Irrational budgets.** For general fixed $v$ take $P=1$,
write $`U^j=A_j+\alpha B_j`$, and pass to any subsequence on which
$`(A_jv,B_jv)\bmod1\to(u_1,u_2)`$ on the torus. The same (12)
holds with $`\{pv\}`$ replaced by $`\{p u_1+2q u_2\}`$, since the
integer coefficient of $\eta U^j$ is $`p A_j+2q B_j`$.
No arithmetic restriction on $v$ was needed for (1)–(7).
