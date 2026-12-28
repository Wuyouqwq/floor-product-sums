# XVIII B. The sharp limiting boundary for two reciprocal pairs

Use the normalization of [Part I](01-stable.md). Let
$\mathcal P_c(k,u)$ be the largest of the stable score and the
scores attainable with $`z_d=\sqrt{a_d(c)}`$ and $1/z_d$ alone,
for $d=2$ or $3$. A failure means
$`\widehat F_c(k+u)>\mathcal P_c(k,u)`$.

Put
```math
\beta_d=(\sqrt d-1)/2,\qquad q_d=(d-1)/(2d),\qquad
m_d=\beta_d+q_d\lambda,\qquad
\varepsilon_2=17\sqrt{10}/5-10,\quad \varepsilon_3=1/2,\quad \varepsilon_5=0 .
```
Define the three lines and their lower envelope by
```math
U_d(\lambda)=m_d+\varepsilon_d/\sqrt d\quad(d=2,3,5),\qquad
U(\lambda)=\min(U_2,U_3,U_5).
```

**Theorem.** For $k\to\infty$ and $`0<c=c_k<1`$ with $kc_k\to\lambda$
finite, every sequence of failures satisfies
$\liminf u_k\ge U(\lambda)$. Conversely for every fixed
$`U(\lambda)<u<1`$ the failures at that budget have positive lower
natural density in $k$, for any such sequence of shifts. The [finite bound](18-fourth.md) applies without taking a limit.
Thus the limiting boundary, capped at one, is
```math
\boxed{\ \min\left(
\frac{\sqrt5-1}{2}+\frac{2\lambda}5,\quad
\frac{2}{\sqrt3}-\frac12+\frac{\lambda}3,\quad
\frac{\sqrt2-1}{2}+\frac{17\sqrt{10}/5-10}{\sqrt2}
      +\frac{\lambda}4,\quad 1\right).\ }
```
The successive switches occur at
```math
\begin{aligned}
15(U_3(0)-U_5(0))&=.5499982444\ldots,\\
12(U_2(0)-U_3(0))&=1.0076346532\ldots,\\
4(1-U_2(0))&=1.0453196287\ldots .
\end{aligned}
```
These statements allow $u$ to vary on the necessary side. They do
not prescribe what happens at exact equality in a particular row.
Section 3 gives the exact density just above the boundary.
Section 4 obtains sharp examples with bounded gains along Pell rows.

## 1. A finite obstruction

Take $k=398$, $c=1/500$, $u=.93$. The fifth-root line there is
above $.9364$. Put $Z=\sqrt{1499/499}$ and $h=(999/499)/Z$.
The list
```math
Z^{[227]},\quad h^{[4]},\quad 1/h
```
has mass below $398.9242$. Its score is
$3C(227)+9\cdot227+6+4=79006=C(398)+3$.
The pure maximum including the stable score is precisely $79005$,
attained with 230 copies of $Z$.

To verify the upper bound, for a pure list with $n$ main terms
and $\ell$ reciprocals put $P=dn+\ell$ and
$\mu=(d-1)c/(d-c)$. Its mass $T$ and score $B'$ satisfy
```math
dT/z_d=P-\mu\ell,\qquad
8dB'=(2P-d)^2-(2\ell-d)^2. \tag{1}
```
For $B'\ge B=79006$ we need $P\ge P_0=\lceil(d+\sqrt{8dB})/2\rceil$
and
```math
dT/z_d\ge f_d(P):=P-\mu\big(d+\sqrt{(2P-d)^2-8dB}\big)/2.
```
The following strict estimates follow by squaring. The derivative
is increasing, so both rows are impossible within budget.

| $d$ | $P_0$ | $`f_d'(P_0)`$ above | $`f_d(P_0)`$ above | $d(k+u)/z_d$ below |
|---|---:|---:|---:|---:|
| 2 | 564 | .98 | 563.968 | 563.890 |
| 3 | 691 | .97 | 690.948 | 690.506 |

## 2. Necessity and the phase construction

We use the eventual envelope of [Part II](02-transition.md),
Sections 1.1–1.3. Write
```math
\Theta_d=d(k+u)/z_d,\qquad p_d=\lfloor\Theta_d\rfloor,\qquad
x_d=\{\Theta_d\}.
```
For $d=2,3$ the extra-numerator candidates are already covered by
pure lists. In the third-root case replace two labels 2 by labels
$3,1$, and a final single 2 by two ones, as in
[Part XVI](16-boundary.md), Section 1.

For an ordinary numerator the score, up to bounded bonuses, is
```math
H_d(p_d)=\frac{p_d^2-dp_d+j(d-j)}{2d},\qquad j=p_d\bmod d.
```
Uniformly for bounded $kc$ and $`0\le u<1`$,
```math
\Theta_d=\sqrt d(k+u-q_d\lambda)+o(1),\qquad
\frac{H_d(p_d)-C(k)}k=G_d+o(1),\quad
G_d=u-m_d-x_d/\sqrt d. \tag{2}
```
The ordinary base at $d=2,3$ is pure or can be replaced by a
pure list at no greater cost. Thus a failure won at one of those
numerators requires a positive bonus. From the table in Part II
the least limiting scaled offsets for $d=2$ are $\varepsilon_2$ in even
residue and $`5\sqrt{10}-15>\varepsilon_2`$ in odd residue. For $d=3$ they
are $\varepsilon_3$ in all residues. In particular $`x_d\ge \varepsilon_d-o(1)`$.
Equation (2) therefore gives $u\ge U_d-o(1)$ for either branch.
For $d=5,6,7$ it gives $`u\ge m_d-o(1)\ge U_5-o(1)`$.

For completeness, an extra numerator $P=p_d+1$ for $d=5,6,7$
cannot weaken this last bound. If the small labels are
$`b_i\in\{1,\ldots,d-1\}`$ and their count is $l$, its score $B'$
satisfies
```math
2dB'=P^2-dP+\sum_i b_i(d-b_i)
       -2\sum_{i\lt j}(b_i b_j\bmod d).
```
Equal small labels give a remainder at least one because $d$ is
squarefree. The last two terms together are at most
$O_d(l)-l^2/(d-1)$. Hence $`B'>C(k)`$ requires $l=O(\sqrt k)$
and $P/\sqrt d\ge k+\beta_d-O(1/k)$. Its price is at least
$`Pz_d/d-O(cl)\ge k+m_d-o(1)`$.
Finally the two exceptional prices at $d=4$ are
$k+2/3+3\lambda/8+o(1)$ and $k+5/6+3\lambda/8+o(1)$,
both strictly above $k+U_3$. This proves necessity.

**Positive density above the boundary.** Fix $`U<u<1`$, choose
$d$ attaining $U$ and put $`s=u-U>0`$. For either pure branch
$e=2,3$ a score above $C(k)$ needs $\ell=O(\sqrt k)$ in (1).
Indeed $\ell=O(k)$ trivially, giving $`P\le\sqrt e\,k+O(1)`$,
and the score identity then improves the count. Thus
$P\le\Theta_e+o(1)$, so $P\le p_e$ on any closed phase interval
inside $(0,1)$. Its score is then at most $`H_e(p_e)`$.
This follows either directly from (1) or by replacing $e$
reciprocals by a main term until the count is below $e$.

Choose the phase $x_d$ slightly above $\varepsilon_d$ and, when $d=2$,
take $p_2$ even. The indicated first bonus fits for $d=2,3$,
so the candidate beats its own pure branch by at least one.
At $d=5$ simply use the base. In every case the normalized gain
over $C(k)$ can be made as close to $s$ as desired.
For $`e\in\{2,3\}`$ distinct from $d$, choose $x_e$ close to one.
The limiting lower end of its normalized gain is
```math
u-m_e-1/\sqrt e \lt  u-U=s,
```
since $U\le U_e$ and $`\varepsilon_e<1`$. Thus there are nonempty open
phase intervals with closures inside $(0,1)$ giving a strict
failure, including a positive linear margin over the stable score.

All these phase choices occur with positive density. Indeed
$`\Theta_2/2,\Theta_3,\Theta_5`$ modulo one are jointly uniformly
distributed by (2) and the rational independence of
$1,\sqrt2,\sqrt3,\sqrt5$. The first half of the first coordinate
gives even $p_2$. This proves the converse.

## 3. The first density above the boundary

Fix $\lambda$ with $`U<1`$ and put
```math
\mathcal I=\{d\in\{2,3,5\}: U_d=U\},\qquad
\nu_2=1/2,\quad \nu_3=\nu_5=1.
```
For every sufficiently small fixed $`s>0`$ take $u=U+s$.
The failures have natural density exactly
```math
\boxed{\quad
\sum_{d\in\mathcal I}\nu_d\sqrt d
\int_0^s \prod_{\substack{e\in\{2,3,5\}\\e\ne d}}
\big(1-\sqrt e\, [U+y-m_e]_+\big)\,dy .
\quad} \tag{3}
```
In particular the initial slope is strictly positive, given by
the same sum with the integral replaced by its integrand at zero.
Both winning branches contribute at a switch.

To prove this, choose $s$ so small that $u$ is below one,
below all $U_e$ with $e\notin\mathcal I$ among $2,3,5$,
below the odd second-root bonus threshold
$m_2+(5\sqrt{10}-15)/\sqrt2$, and below
$`m_6,m_7,2/3+3\lambda/8`$. Also require $`u<m_e+1/\sqrt e`$ for each $e=2,3,5$. All these comparisons
are strict at $s=0$.

Away from the phase boundaries,
the winning linear gain among $`0,G_2,G_3,G_5`$ is unique,
and a positive-gain extra numerator is impossible by the same
$l=O(\sqrt k)$ bounds. A failure requires a positive winning
$G_d$ and an affordable bonus for $d=2,3$ or simply $d=5$.
Conversely these conditions suffice. For $d=2$ only even
$p_2$ qualifies. For any winning $d\in\mathcal I$ write
$`x_d=\varepsilon_d+\sqrt d\,y`$, so $`0<y<s`$ and $G_d=s-y$.
Each other phase must satisfy
$`x_e>\sqrt e\,(U+y-m_e)`$. Independence gives (3),
including the factor $1/2$ for the even choice. Formally one can
remove fixed neighborhoods of the finitely many boundary
hyperplanes and then let their widths tend to zero. Their limiting
measures tend to zero, which also handles all $o(1)$ errors.

## 4. Fixed gains at the second- and third-root boundaries

There is also a sharpness argument using only fixed score
increments. Suppose $`d\in\{2,3\}`$ attains $`U<1`$. For any sequence
of positive shifts with $kc_k\to\lambda$ there are infinitely
many $k$ and budgets $u_k\to U$ at which the bonus candidate
beats the pure maximum, and its score is $C(k)+J$ with a
**fixed** integer $J\ge3$. This assertion concerns the candidate,
and does not need a claim of global optimality for it.

Use odd positive integers $m,n$, chosen below, and put $X=2k-1$.
Two constructions give a numerator $P$ with
```math
0\lt P-\big(\sqrt d\,X/2+d/2\big)=O(1/k),\qquad
H_d(P)=C(k)+J-1 .
```

* For $d=2$, use
  $X+Z\sqrt2=(m+n\sqrt2)(3+2\sqrt2)^i$, $P=Z+1$,
  $D=2n^2-m^2\ge17$. Then $P$ is even and $J-1=(D-1)/8$.
* For $d=3$, use
  $M+X\sqrt3=(m+n\sqrt3)(7+4\sqrt3)^i$,
  $P=(M+3)/2$, $D=m^2-3n^2\ge54$.
  Now $b=2(P\bmod3)-3$ is fixed since $M\bmod6$ is fixed,
  and $J-1=(D+3-b^2)/24$.

The identities follow by expansion. In both cases take the
first one-point bonus in Part II, $M(3,1)$ or $A(4-(P\bmod3),1)$,
at its exact price $k+u_k$. This gives $`u_k\to U_d`$ and the
printed score since the fixed tail has the necessary labels and
products for all sufficiently small positive shifts. The own
pure branch cannot reach this score, since any such list needs
numerator at least $P+1$, yet (1) gives the upper bound
$P+\varepsilon_d+o(1)$.

It remains to suppress the other pure branch $`e\in\{2,3\}`$.
Its numerator for any gain above $C(k)$ must strictly exceed
$`\sqrt e\,X/2+e/2`$ by (1). The upper bound at the chosen price is
```math
\sqrt e\,X/2+e/2+\sqrt e\,(U_d-m_e)+o(1)
\le \sqrt e\,X/2+e/2+\varepsilon_e+o(1).
```
As $`\varepsilon_e<.76`$, it suffices to arrange infinitely often
```math
\{-\sqrt e\,X/2-e/2\}\in(.82,.96). \tag{4}
```

**Choosing one fixed seed.** Write
$`A_i+B_i\sqrt d`$ for the $i$-th power of the unit above.
The torus vectors below satisfy $`y_{i+1}=Ly_i`$.
```math
\begin{array}{c|cc}
 d & y_i & L\\\hline
 2&-\tfrac{\sqrt3}{2}(A_i,2B_i)^{\mathsf T}
 &\begin{pmatrix}3&2\\4&3\end{pmatrix}\\[2mm]
 3&-\tfrac{\sqrt2}{2}(B_i,A_i)^{\mathsf T}
 &\begin{pmatrix}7&4\\12&7\end{pmatrix}
\end{array}
```
Then the desired phase is $`\{(m,n)y_i-e/2\}`$.
At least one accumulation point $y$ has a coordinate of order
greater than 20, counting irrational order as infinite. Otherwise
all accumulation points are in a common finite rational grid.
The distances to that grid tend to zero. Writing the corresponding
errors as $\epsilon_i\to0$ gives
$`\epsilon_{i+1}=L\epsilon_i`$ eventually, since the discrepancy
belongs to the grid. Bounded forward iterates must lie on the
stable line of slope $-\sqrt d$. But both coordinates of every
error lie in $\mathbb Q(\sqrt e)$, forcing zero, impossible.

For $d=2$ the second seed coordinate $n$ must dominate $m$,
and for $d=3$ the first coordinate $m$ must dominate $n$.
If the corresponding coordinate of $y$ has order above 20,
fix the other seed entry at 1 and vary this one through large
odd integers. The resulting phases are dense or have spacing
at most $2/21$, so they meet the open interval in (4).
Otherwise this coordinate of $y$ is rational. Fix its multiplier
congruent to 1 modulo twice its denominator. Choose the other
odd multiplier to obtain the desired phase, then make the first
multiplier in its chosen congruence class as large as needed
for the norm inequality. These choices work for the accumulation
point and hence infinitely often along the orbit. This completes
the fixed-gain construction.

If $`U_d<m_5`$, the exhibited score is in fact the unrestricted
maximum for all sufficiently late selected rows. The other pure
branch misses its first potentially winning numerator by a fixed
positive phase margin, so even a bounded bonus there cannot win.
For the chosen branch the first bonus is separated from every
higher bonus at that residue by a positive limiting offset gap.
No larger numerator in its extra level can give a gain by (1)
and the reduction to pure lists. The remaining branches are
excluded by Section 2. Hence in this range the actual failure
has size exactly one.
