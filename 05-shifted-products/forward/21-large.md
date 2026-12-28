# XXI E. A sharp additive upper envelope for the number of nonunit jumps

Let $B_c(k)$ count the prices strictly between $k$ and $k+1$ at
which the optimal score increases by at least two. Write
$`B(c)=\max_k B_c(k)`$. Use the $B$ row of
[the phase maximum](21-max.md) and the notation of
[localization](21-local.md). In particular $`d_1=3,d_2=2`$,
$`\lambda_*=1.47792882615472\ldots`$ and
$`S_*=1.018837639054\ldots`$. Write
```math
\begin{aligned}
t_1(\lambda)&=(3-\sqrt3)/2-\lambda/3,&
t_2(\lambda)&=(\sqrt3-\sqrt2)/2+\lambda/12,\\
U_i(\lambda)&=\sqrt{2t_i(\lambda)/d_i},&
a_i(\lambda)&=1/(d_iU_i(\lambda)),\\
R(\lambda)&=\lambda\sqrt{t_2(\lambda)/2},&
f(\lambda)&=\sqrt\lambda\,(U_1(\lambda)+U_2(\lambda)).
\end{aligned}
```
Stars denote evaluation at $`\lambda_*`$, so $`S_*=f(\lambda_*)`$.
Put $`G=(a_1^*-a_2^*)R^*=.0802116084273\ldots`$.

**Theorem.** The sharp second-order upper envelope is
```math
\boxed{\quad
\limsup_{c\downarrow0}\big(B(c)-S_*/\sqrt c\big)
   =\frac43-G=1.2531217249060\ldots .
\quad}                                                        \tag{1}
```
In fact $`B(c)\le\lfloor S_*/\sqrt c+4/3-G+O(\sqrt c)\rfloor`$
uniformly. To attain the upper envelope it suffices to use
$P_1\equiv2\bmod3$ and $P_2\equiv0\bmod2$.
The two rounding gains are $5/6$ and $1/2$, while $G$ is the loss
from keeping the second staircase clear of the first.

## 1. Counting the individual starts

The visible-curve formula of [Exact hits](20-hits.md) applies to
$B_c(k)$ with unit weights. Indeed, in each full large block the
first jump has size $n-O(1)$ and all later changes are by one.
The comparison there discards only boundedly many blocks, including
the first block in a visible interval, where the margin over the
previous record might be a single point. More explicitly, in a block
strictly dominating in the comparison outside (4) of that note, the
margin over other indices exceeds one by increasing the absolute
constant there. The same conclusion holds against the baseline.
Thus the uniform error is $O(1)$ for this count as well.

To prove the upper bound we may restrict to rows with
$`B_c(k)\ge S_*/\sqrt c-1`$. Henceforth put $\lambda=kc$. Localization
gives the two relevant centers $`x_i=P_i z_{d_i}/d_i-k`$ and
```math
\begin{gathered}
|\lambda-\lambda_*|=O(c^{1/4}),\qquad x_i=1+O(\sqrt c),\qquad
x_2\le1+O(c),\\
g=x_2-x_1\ge R(\lambda)/\sqrt k-O(1/k).
\end{gathered}                                                \tag{2}
```
Put $`h_i=x_i-m_{d_i}(\lambda)`$ and
$`\Delta_1=h_1,\ \Delta_2=h_2-h_1=t_2+g`$. The previous centers and
the omitted roots are strictly below the baseline by a fixed
normalized margin. The fourth-root and stable offers contribute no
nonunit jumps here. Indeed the fourth-root prices tend above the row
by Part II, §6, and the two distinct stable jumps are by one.
The positive-price tails at the selected numerators cost more than
the end of the row by a fixed amount. At roots two and three, the
extra-level correction is zero at every $n$ by Part II, §4.
At the neutral center the ordinary base is already attained from
the left. Thus every nonunit jump comes from a start
```math
u=x_i-\omega_{d_i} n,\qquad
\omega_d=\delta(d-1)/(d z_d),\qquad n\equiv P_i\pmod{d_i},
```
with score
```math
S_i(n)=\frac{P_i^2-d_iP_i+d_i n-n^2}{2d_i}
      = C(k)+k h_i-\frac{n^2}{2d_i}+\frac n2+O(1).
```
The preceding score in its own column is exactly $S_i(n)-n$,
so $n\ge2$. A simultaneous jump is charged just once, to a column
giving its new score.

For the second column the preceding record is at least
$C(k)+kh_1-O(1)$ whenever it could contribute a jump. We justify
this even when the switch occurs before $x_1$. Write
$`q_i=\omega_{d_i}\sqrt{2d_i k}`$ and
$`G_i(u)=h_i-(x_i-u)_+^2/q_i^2`$. At $u=x_1$,
$`G_2-G_1=\Delta_2-g^2/q_2^2\le O(k^{-1/2})`$ by (2).
For $`u<x_1`$ the difference is at most this value minus
$`2g(x_1-u)/q_2^2`$, since $`q_1>q_2`$. Each actual winning start has
$n=O(\sqrt k)$. On this range the scores and one-sided competing
records are approximated by $C(k)+kG_i(u)$ within $O(\sqrt k)$,
by rounding to the next allowed count. Thus a winning start of
column two with $`u<x_1`$ requires $x_1-u=O(1/k)$. Here the first
column has a bounded count of small entries affordable strictly
earlier, giving the asserted $O(1)$ score precision. For $u\ge x_1$
this is immediate.

Solving the two quadratic inequalities for a winning start gives
```math
n\le d_i X_i+d_i/2+O(k^{-1/2}),\qquad
X_i=\sqrt{2k\Delta_i/d_i}.
```
If $r_i$ is the least integer at least two in the specified residue,
the number of these starts is at most
```math
\left\lfloor X_i+\beta_i+O(k^{-1/2})\right\rfloor,\qquad
\beta_i=3/2-r_i/d_i .
                                                              \tag{3}
```
In particular $`\beta_1+\beta_2\le5/6+1/2`$.

By concavity of the square root and $`a_1>a_2`$ locally,
```math
\begin{aligned}
X_1+X_2
&\le f(\lambda)/\sqrt c+
   \sqrt k\,a_1(x_2-1)-\sqrt k\,(a_1-a_2)g\\
&\le S_*/\sqrt c-G+O(\sqrt c).
\end{aligned}                                                \tag{4}
```
The last step uses (2) and absorbs the Lipschitz error
$`O(|\lambda-\lambda_*|)`$ in the negative quadratic
$`-\mathrm{const}\,(\lambda-\lambda_*)^2/\sqrt c`$ from $f$.
Together (3) and (4) prove the upper bound.

## 2. Sufficient conditions for sharpness

Fix a small $`\tau>0`$. Let $j=(2,0)$ be the desired residues and
$`D_1=R^*+2\tau,\ D_2=\tau`$. It suffices to realize arbitrarily
large $k$ with
```math
\begin{aligned}
|\lambda-\lambda_*|&\le\tau k^{-1/4},&
\left|\sqrt k(1-x_i)-D_i\right|&\lt \tau/100,\\
P_i&\equiv j_i\pmod{d_i},&
\{X_i+\beta_i\}&\in(\tau,2\tau)\qquad(i=1,2).
\end{aligned}                                                \tag{5}
```
Indeed $`g>(R^*+\tau/2)/\sqrt k`$. Now the second curve is strictly
below the first at $x_1$, by a positive amount depending on $\tau$,
and the difference only decreases at earlier prices. Thus up to
$x_1$ no second-root start can intervene, by the same comparison as
in §1. After $x_1$ the full ordinary top of the first column is
available. Both centers are inside the row. The strict score test
for a nonunit start is therefore simply $`S_i(n)\ge b_i+2`$ for
$n\ge2$, where $b_1=C(k)+2$ and $`b_2=H_3(P_1)`$. All qualifying
starts have $u=1-O(k^{-1/2})$, so the stable second jump has
already occurred. First and subsequent starts all follow this rule,
since their own preceding scores are $S_i(n)-n$.
Solving the quadratics now gives equality in (3) with no error
inside the floor, by the fractional-part margins. Taylor expansion
under (5) gives $`X_1+X_2=S_*/\sqrt c-G+O(\tau)`$.
This proves the lower bound in (1) on letting $\tau$ decrease to zero.

## 3. Keeping the prices fixed along a short progression

We give the simultaneous approximation argument for (5). Put
```math
u_i=1/\sqrt{d_i},\qquad
v_i=\frac{d_i-1}{2d_i\sqrt{d_i}},\qquad
\ell(z)=z_1/v_1,\qquad \pi(z)=z_2-v_2\ell(z).
```
For $K=k+1$ and $`P_i=d_i p_i+j_i`$ we have, componentwise,
```math
\left((1-x_i)/z_{d_i}\right)_i
  =K u-p-(j_i/d_i)_i-\lambda v+O(1/k).                       \tag{6}
```
Both residue classes are hence imposed by a translation.

Two approximation facts will be useful.

* For $N\to\infty$ the lattice, with integer $`K,p_1,p_2`$,
  $`\displaystyle \left(K/N,\ N^{1/4}\ell(Ku-p),\ N^{1/2}\pi(Ku-p)\right)`$
  has covering radius $o(1)$. Indeed its covolume is
  $\asymp N^{-1/4}$. Its shortest nonzero length $s_1$ satisfies
  $s_1^3\ge N^{-1/4-o(1)}$. To see this it suffices to consider
  short vectors of length at most one. Then $`|K|\to\infty`$ by
  rational independence, and
  $`|K\ell(Ku-p)\pi(Ku-p)|\gg_\eta |K|^{-\eta}`$ for every $`\eta>0`$
  by the three independent algebraic forms of the subspace theorem.
  Any recurring proper rational subspace is impossible after dividing
  through by $K$, since $`1,u_1,u_2`$ are rationally independent.
  Minkowski's second theorem now bounds the largest minimum by
  $O(N^{-1/4}/s_1^2)=o(1)$. Rounding in three independent short
  directions gives the covering assertion. These are the same
  lattice arguments as in [the phase exponents](21-rates.md), §3.
* There are unbounded positive integers $q$, vectors $p'\in\mathbb Z^2$
  and real $\sigma$ with
  $`\displaystyle q u-p'=\sigma v+O(q^{-2/3}),\qquad |\sigma|=O(q^{-1/3}).    \qquad\text{(7)}`$
  In fact take the first $M+1$ multiples of $u$ modulo one in a
  bounded square and use boxes of side lengths $C M^{-1/3}$ and
  $C M^{-2/3}$ in the $\ell,\pi$ coordinates. For a large fixed $C$
  two lie in the same box. Take their positive index difference
  $q\le M$ and use $\sigma=\ell(qu-p')$. The resulting $q$ cannot
  stay bounded.

Fix a finite length $J$ to be specified in §4, then a sufficiently
small constant $`\delta_0>0`$. Along (7) set
```math
N=\delta_0 q^{4/3},\qquad Q=q/N^{3/4}=\delta_0^{-3/4},
\qquad \sigma N^{1/4}\to A,\qquad |A|\ll\delta_0^{1/4},
```
passing to a subsequence. Let $`1<s<2`$, also to be chosen in §4.
By the covering assertion there exist $k_0/N\to s$, $`K_0=k_0+1`$,
an integral $p_0$ in two coordinates and
$`\lambda_0=\lambda_*+o(N^{-1/4})`$ such that
```math
K_0 u-p_0-(j_i/d_i)_i-\lambda_0 v
       = (D_i u_i)_i/\sqrt{sN}+o(N^{-1/2}).
```
Indeed first cover the point with first coordinate $s$ and other
coordinates given by the scaled projection of
$`(j_i/d_i)_i+\lambda_* v+(D_i u_i)_i/\sqrt{sN}`$. Absorb the
$\ell$-error by varying $\lambda_0$, leaving only the $\pi$-error.

Use the progression
```math
k_h=k_0+hq,\quad p_h=p_0+hp',\quad
\lambda_h=\lambda_0+h\sigma,\quad c_h=\lambda_h/k_h,\qquad
            0\le h\le J .
```
For fixed $J,\delta_0$, all $k_h/N$ tend to $s$.
Equations (6),(7) give
```math
k_h^{1/4}|\lambda_h-\lambda_*|\ll J\delta_0^{1/4}+o(1),
\qquad
\sqrt{k_h}(1-x_i)=D_i+O(J\delta_0^{1/2})+o(1).
```
By making $\delta_0$ small after fixing $J$ these errors can be
made smaller than any prescribed positive function of $\tau$.
For every $h$ the arguments of the two floors in (3) are consequently
within $\tau/10$ of
```math
\sqrt{k_h}\,U(\lambda_h)+
(-a_1^*D_1,\ a_2^*(D_1-D_2))+(\beta_1,\beta_2).              \tag{8}
```
All estimates here hold uniformly for $`1<s<2`$ in the choice of
$\delta_0$. The index where $o(1)$ becomes small may depend on $s$.

## 4. Rounding the two counts simultaneously

A Taylor expansion of (8) gives a vector polynomial
$`C_0+C_1h+C_2(s)h^2+o(1)`$ for $h=0,\ldots,J$. The constant and
linear coefficients may vary with $q$. The limiting quadratic
coefficient is
```math
C_2(s)=
-\frac{Q^2}{8s^{3/2}}U^*
+\frac{QA}{2\sqrt s}(U')^*
+\frac{A^2\sqrt s}{2}(U'')^*.                                \tag{9}
```
Indeed both $q/k_0$ and $\sigma$ are $`O_{\delta_0}(N^{-1/4})`$,
so terms of degree at least three give $`O_{J,\delta_0}(N^{-1/4})`$.

The ratio $`U_1^*/U_2^*`$ is irrational. If it were a rational $r$,
then $`f'(\lambda_*)=0`$ would imply
```math
(r+1)t_2^*/\lambda_*=2/(9r)-1/12.
```
Thus $`t_2^*/\lambda_*`$ and $`t_1^*/\lambda_*`$ would both be rational
since $`r^2=2t_1^*/(3t_2^*)`$. By the rational slopes of the $t_i$,
$(3-\sqrt3)/(\sqrt3-\sqrt2)$ would be rational, a contradiction.

First fix the rectangle $(1.3\tau,1.7\tau)^2$ in the two-torus.
There are a finite $J$ and a nonempty open set $\mathcal O\subset\mathbb T^2$ of
quadratic coefficients such that for every $C_2\in\mathcal O$ and
**all** $`C_0,C_1`$, some $0\le h\le J$ gives a hit in that rectangle.
To see this take a single $C_2$ with $1$ and its coordinates rationally
independent. All the sequences are equidistributed by the quadratic
Weyl criterion. For a nonzero integer character, each nonzero fixed
difference gives a linear exponential sum of irrational frequency,
hence has mean zero. Averaging the first $L$ translates and applying
Cauchy–Schwarz gives limiting squared mean at most $1/L$ for the
original character. Now use the openness of a hit and compactness
of the torus of pairs $`(C_0,C_1)`$ to obtain a finite length and
a neighborhood of $C_2$ as claimed.

Finally, for all sufficiently small $\delta_0$, the values of (9)
as $`1<s<2`$ meet $\mathcal O$, uniformly for the allowed $A$.
Indeed they tend to uniform measure modulo one under uniform $s$.
For each fixed nonzero integer vector $v'$, the derivative of
$v'\cdot C_2(s)$ has magnitude $\gg_{v'}Q^2$ by irrationality of
the ratio, and the second derivative is $O_{v'}(Q^2)$. Integration
by parts makes the character integral tend to zero. A continuous
bump supported inside $\mathcal O$ proves the assertion.

Thus the order of choices is legitimate. Fix $\tau$, then $J$ and
$\mathcal O$, take $\delta_0$ small, pass to a subsequential $A$,
choose $s$, and only then construct the progression. For every
sufficiently large selected $q$, a hit for the quadratic polynomial
survives both its $o(1)$ remainder and the $\tau/10$ error in (8).
This gives (5) and proves (1).
