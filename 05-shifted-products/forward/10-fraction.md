# X. Fractional budgets and the first transition scale

We use [Part I](01-stable.md) and write
```math
\alpha=\sqrt2,\quad \beta=(\alpha-1)/2,\quad r=\sqrt{2+\delta},
\qquad \lambda=1+\alpha,\quad L=\log\lambda,\quad V=\lambda^2 .
```
Let $k_0(c;u)$ be the least nonnegative integer from which **this one** fractional budget always obeys the stable formula. [Part IX](09-first.md) gives $k_0(c;u)=0$ for $u\le\beta$ and the exact smallest $u$ where it can be positive.

We describe three regimes. At $u=\beta+O(\sqrt c)$ only boundedly many Pell orbits matter. For $\sqrt c\ll u-\beta\ll1$ their count grows and the last exception is governed by the lattice of [Part III](03-onset.md), with a moving inner boundary. For fixed $`u>\beta`$ its leading location is $4(u-\beta)/c$. The bounded fluctuation has four distinct formulas. In the rest of this part, unqualified references to Sections 1–6 of Part III concern its two-value test, lattice and probability laws.

## A. All gains in the critical window

### A1. Exact finite rule

For $`0<c<1`$ and $`\beta<u\le1/4`$ set
```math
\omega=\frac{\sqrt\delta}{r+\alpha},\qquad
R=\frac{2\alpha\sqrt\delta}{r},\qquad
H=\frac{4\alpha}{\sqrt\delta}\left(u+\frac12-\frac1r\right).
```
The following rule produces every row with positive gain and its exact value. In particular the first stable integer is one plus the last output row, or zero for no output.

1. Use the positive integers $D$ with
```math
7\le D\le \frac{H^2}{(2-R/\alpha)^2}.
```
For each $D$ use the finite set of seeds
```math
Y_0=x_0+\alpha m_0,\quad x_0,m_0\gt 0\text{ integers},\quad x_0\ \text{odd},
\quad 2m_0^2-x_0^2=D,\quad \sqrt D\lt Y_0\lt V\sqrt D .
```
An upper endpoint cannot occur, because division by $V$ would give a zero first coefficient of odd parity.
2. Choose $Y=x+\alpha m=Y_0V^j$, $j\ge0$, and put $z=\omega Y$. Keep a nonnegative integer $b$ if
```math
\boxed{\ b\equiv m\pmod2,\quad b\le m,\quad
7+2b^2\le D,\qquad z+D/z\le H+Rb.\ } \tag{A}
```
Only finitely many powers are needed, since $z\le H+R\sqrt{D/2}$.
3. Output $k=(x+1)/2$ with gain $(D+1-2b^2)/8$, taking the largest gain for repeated rows. A witness uses $(m-b)/2$ copies of $r$ and $b+1$ of $1/r$.

**Proof.** The first-quarter theorem in Part IX identifies every least-mass maximizer giving a gain. Its price formula (P) becomes exactly (A). An option with no small entry can be replaced by one with two at the same score and lower cost. The gain is positive exactly at the stated integer norm bound. The inequality $2\sqrt D\le z+D/z\le H+R\sqrt{D/2}$ gives the cutoff because $`R<2\alpha`$. Repeated division by $V$ reduces any solution with positive odd first coefficient to a unique seed. Indeed $x=(Y-D/Y)/2$ changes sign exactly at $\sqrt D$, $m=(Y+D/Y)/(2\alpha)$ stays positive and both parities persist. The converse is direct construction.

In particular if $u=\beta+\eta\sqrt c$ for bounded $\eta\ge0$, there are only boundedly many gaining rows. For $\eta=0$ use Part IX. Otherwise $H$ is bounded and each allowed $z$ is bounded away from zero since $D\ge7$. Thus the powers to test form a bounded-length interval independent of $c$ for each fixed upper bound on $\eta$. Every gaining row is of order $c^{-1/2}$ and its gain is bounded.

### A2. Limiting phase and boundary tests

Fix $`\eta>0`$ and take $u=\beta+\eta\sqrt c$. Write $\phi=\log\omega\bmod\log V$, on a circle of circumference $2L$. Along any sequence $\phi\to\phi_0$ the limiting rule is to take
```math
z=Y_0 e^{\phi_0}V^j,\quad j\in\mathbb Z,\qquad
z+D/z\le 4\alpha\eta .
\tag{B}
```
Use the same seeds, with $7\le D\le8\eta^2$, and take the least $b\ge0$ of the required parity with $7+2b^2\le D$. The scaled row location and the gain are
```math
\sqrt c\,k\longrightarrow z/\alpha,\qquad
\widehat F_c(k+u)-C(k)=\frac{D+1-2b^2}{8}.
```
These assertions apply away from equality in (B). Take the largest accepted $z/\alpha$ for the limit of $`\sqrt c\,k_0(c;u)`$ and zero for an empty list. For a phase held exactly fixed, equality in (B) **is included**. For a phase merely converging to an endpoint, the exact comparison (A) decides.

Indeed $k=(Y-D/Y+2)/4$ and $\omega\sim\sqrt c/(2\alpha)$. Compactness in the bounded sets of A1 leaves just the prescribed finite set of phase representatives, with indices now shifted to allow all integers. Distinct representatives have distinct $z$ since $1,\alpha$ are rationally independent. The expansions
```math
H=4\alpha\eta+\sqrt c+O(c),\qquad R=2\sqrt c+O(c^{3/2})
```
prove the assertion at equality. More explicitly, if $z$ is a boundary representative and the phase displacement is $w\to0$, the exact test becomes
```math
(z-D/z)w+\tfrac12(z+D/z)w^2+O(w^3)
\le (1+2b)\sqrt c+O(c).
```
The boundary layer in log phase thus has width of order $\sqrt c$ at a transverse crossing and $c^{1/4}$ at a tangency. At a tangency $z=\sqrt D$ a displacement $w=hc^{1/4}$ is inside if $`\sqrt D\,h^2<1+2b`$ and outside for the opposite strict inequality.

### A3. A closed probability formula

Sample $\log c$ uniformly on one interval of length $4L$ tending to $-\infty$, or over growing log intervals with a fixed upper endpoint. Restrict to $u\le1/4$ before sampling and counting, removing a fixed initial range if necessary. The probability of at least one gain tends to zero if $`\eta<\sqrt{14}/4`$. Otherwise put
```math
a=\operatorname{arcosh}(2\alpha\eta/\sqrt7),\qquad
g_1=\log((11+6\alpha)/7),\qquad g_2=\log((9+4\alpha)/7).
```
Then
```math
\boxed{\quad \Pr(k_0(c;\beta+\eta\sqrt c)\gt 0)
\longrightarrow 1-\frac{(g_1-2a)_++(g_2-2a)_+}{2L} .\quad}
```
The limiting probability first reaches one at $\eta=3\sqrt2/4$. More generally the limiting mean number of gaining rows is
```math
\frac1L\sum_{\substack{7\le D\le8\eta^2\\Y_0\text{ a seed of }D}}
\operatorname{arcosh}(2\alpha\eta/\sqrt D).
```

In fact $\log\omega=\frac12\log(c/8)+O(c)$ so the phase is asymptotically uniform. Each admissible seed occupies an interval of length $2\operatorname{arcosh}(2\alpha\eta/\sqrt D)$ on the log line in (B). Every seed in the sum is admissible by the parity congruence $D\equiv7$ or $1\bmod8$ for even or odd $m$ respectively. Counting overlaps with multiplicity gives the mean by integration over one period. For existence it suffices to consider the two seeds of norm $-7$. Indeed no other $D$ is possible for $`\eta<3\sqrt2/4`$, and above this value the two arcs already cover the circle since $\cosh(g_1/2)=3/\sqrt7$. Their two center gaps are $`g_1,g_2`$ by Part IX. The remaining gaps give the formula. Finitely many equality phases do not affect these averages.

For more detail, the limiting mean number of rows of gain **at least** $h\ge1$ is given by the same sum retaining only the seeds with $D\ge8h-1+2(m_0\bmod2)^2$. This follows by using the smallest permitted $b$ at an interior representative. The same probability and mean formulas hold under averaging over $c=2^{-n}$ from any sufficiently large fixed starting index. Indeed $\log\omega=-n(\log 2)/2-(\log 8)/2+o(1)$ and $\log 2/(4L)$ is irrational. Otherwise $2^b=V^{2a}$ for some positive integers $a,b$, contrary to taking the norm in $\mathbb Q(\sqrt2)$. Equidistribution follows from the finite geometric sum at each nonzero frequency, and the finitely many boundary phases have measure zero.

## B. The moving budget above the square-root window

Use Parts I–III. Write $\alpha=\sqrt2$, $\beta=(\alpha-1)/2$, $r=\sqrt{2+\delta}$, and let
```math
u=\beta+\varepsilon,\qquad \varepsilon\longrightarrow0,\qquad
\varepsilon/\sqrt c\longrightarrow\infty,\qquad
\Lambda=4\varepsilon,\quad N=\Lambda/c .
```
In this range $P_c(u)=0$. Let $K=k_0(c;u)-1$ be the last integer with $`\widehat F_c(K+u)>C(K)`$, and set $G=N-K-1$. We allow arbitrary joint variation of $c,\varepsilon$ under these hypotheses.

**Theorem.** Define
```math
F(c,\Lambda)=\frac{\Lambda-\sqrt{\Lambda^2-14c}}{2c},\qquad
M(\theta)=\max\{(1+\lambda)/p+p/\lambda,\ \lambda/p+p\},
```
where $\lambda=1+\alpha$ and $p$ is the folded phase parameter of Part III, Section 5. Uniformly,
```math
\boxed{\quad
F(c,\Lambda)-\frac{3+\alpha}{2}-O(\Lambda+c/\Lambda^2)
\ \le G\ \le\ \frac{M(\theta(c))}{\sqrt c}+O(1/\Lambda).
\quad} \tag{1}
```
The lower estimate has a sharp constant term. One cannot in general replace $F$ by $7/(2\Lambda)$ in this assertion of sharpness, since the next term $49c/(4\Lambda^3)$ can diverge.

The full limit set of $`(\varepsilon G,\sqrt c\,G)`$ in the extended plane is
```math
[7/8,\infty]\times\{0\}\ \cup\
\{\infty\}\times[0,1+2\sqrt2].
\tag{2}
```
At fixed $c$, sampling $\varepsilon$ uniformly on any interval $`[\varepsilon_0,\varepsilon_0+J]`$ with $\varepsilon_0\to0$ and $\sqrt c\ll J\ll\varepsilon_0$ (both ratios tending to zero) gives the distribution function $H_{\theta(c)}+o(1)$ of Part III for $`\sqrt c\,G`$, uniformly in its argument. In particular, on subsequences with $\theta(c)\to\theta_0$ this local support is the full interval $`[0,M(\theta_0)]`$.

### B1. Hits and the moving triangle

Here Part IX applies directly for all sufficiently small shifts. A strict win has a least-mass optimizer consisting of $n$ copies of $r$ and $z$ copies of $1/r$. For any winning sequence $k\to\infty$ we have $ck\to0$. For instance (Q2) of Part IX has right side at least $k+\beta+ck/4-O(c+1/k)$ by expansion from below.

Put $m=2n+z-1$, $\xi=m-\alpha(k-1/2)$, $D=2m^2-(2k-1)^2$, and $s=N-k$. The score and budget conditions are
```math
D\ge7+2(z-1)^2,\qquad
T=\frac{(m+1)r}2-\frac{\delta z}{2r}\ \le\ k+u .
\tag{3}
```
Equality in the budget is allowed. In particular $`\xi>0`$. For large winning rows, $m=O(k)$ by $T\ge 2n/r+z/r$ and hence $\delta z=o(1)$ since $ck\to0$. Thus $\xi=o(1)$ by the budget. In fact $m=\lceil\sqrt{2k(k-1)+4}\rceil$. The least price in the row uses the largest admissible $z$, determined by (3) and $z\equiv m+1\bmod2$.

Use the scaled lattice coordinates of Part III
```math
Y=\frac{2\alpha\xi}{\sqrt c},\qquad X=\sqrt c\,s-Y.
```
For bounded $\xi$ and $ck=o(1)$, expansion gives
```math
\frac4c(T-k-u)=
\frac{2\alpha\xi}{c}-s+\beta-\alpha z
      +O(\xi+ck+c(1+z)).
\tag{4}
```
Since $z\le1+\sqrt{2\alpha k\xi+\xi^2}$, a hit gives
$s\ge2\alpha\xi/c-O(1+\sqrt{\xi/c})$. In particular $s$ is bounded below, and hits with $`\sqrt c\,s`$ bounded above have $\xi=O(\sqrt c)$, $z=O(1+\sqrt{k\sqrt c})$. Their limiting coordinates satisfy $X,Y\ge0$. Conversely every limiting point with $`X,Y>0`$ forces a hit. Indeed $k\sim N$ and
```math
m^2-2k(k-1)-4=(k-1/2)\sqrt c\,Y-7/2+\xi^2 .
\tag{5}
```
Here $k\sqrt c\to\infty$, enough to take $z=1$ for even $m$ and $z=2$ for odd $m$, and (4) gives the budget. The score threshold in the $Y$ coordinate is now of order $\sqrt c/\Lambda$, still vanishing.

For the quantitative upper bound in (1), select the odd index $j$ of Part III, Section 3. Binet's formula shows that the two exact scaled lattice basis vectors differ from the corresponding phase basis vectors by $O(c)$, uniformly in $1\le\tau\le\lambda^4$. Their inverse bases are uniformly bounded. The covering argument in that section gives a nonnegative point with coordinate sum at most $M(\theta(c))$ for every translate of the phase lattice. Translate the target triangle by $(10\sqrt c,10\sqrt c/\Lambda)$. The actual affine lattice therefore has a point within $O(c)$ of this triangle. To see this, reduce its translation to a bounded parallelogram first and use the same reduced translation for the phase lattice. A bounded point then uses bounded integer coefficients, so the perturbation is $O(c)$. Equation (5) is greater than one at this point, and (4) gives a hit with $z=1$ or 2. Thus $K\ge N-M(\theta(c))/\sqrt c-O(1/\Lambda)$, proving existence, $K\sim N$, and the right side of (1).

For the local distribution the lattice basis is fixed throughout each averaging interval. The change in $\varepsilon$ is horizontal translation of length $4J/\sqrt c\to\infty$ in $(X,Y)$. The limiting vertical basis components have irrational ratio, so the Fourier argument of Part III, Section 5, gives uniform area measure on the torus, irrespective of the initial shift. Equations (4)–(5) give the same closed and open triangle tests, with negligible boundary. This proves the claimed distribution. Every value in the support is attained as a subsequential limit. Maximizing $M$ over the phase gives $1+2\sqrt2$.

### B2. A sharp lower root and the smaller scale

At the last row put $H=2K(K-1)+4$, $d=z-1$. From (3),
```math
T\ge\frac r2\sqrt{H+d^2}+\frac1r-\frac{\delta d}{2r}
\ge\frac r2\sqrt H+\frac1r .
```
For the second inequality, $d\le0$ is immediate. For integer $d\ge1$ use
$(\sqrt{H+d^2}-\sqrt H)/d\ge\sqrt{H+1}-\sqrt H\asymp1/K$, while $cK\to0$. Equality requires $d=0$, $D=7$. Consequently
```math
K\le K_+=\frac{B+\sqrt{B^2-4AC}}{2A},\qquad
A=\delta/2,\quad B=r^2/2+2(u-1/r),\quad C=r^2-(u-1/r)^2 .
\tag{6}
```
The discriminant is positive since $c=o(\Lambda^2)$. In $K_+=B/A-2C/(B+\sqrt{B^2-4AC})$ use
```math
B=\Lambda/2+(1/2+\alpha/4)c+O(c^2),\qquad
C=7/4+\Lambda/4+O(\Lambda^2+c).
```
The first term is $N+1+\alpha/2+O(\Lambda+c)$ and the subtracted term is $F(c,\Lambda)+1/2+O(\Lambda+c/\Lambda^2)$. To check this expansion, at $A=c/2,B=\Lambda/2,C=7/4$ the smaller root $K_-$ is $F$. The partial derivatives in $A,B,C$ are $`K_-^2/\sqrt{\Delta},-K_-/\sqrt{\Delta},1/\sqrt{\Delta}`$ with $\Delta=B^2-4AC$. Throughout the perturbation $K_-=O(1/\Lambda)$ and $\sqrt{\Delta}=(\Lambda/2)(1+O(c/\Lambda^2))$. Thus $C-7/4$ contributes $1/2+O(\Lambda+c/\Lambda^2)$ and the other two changes cost $O(c/\Lambda^2)$. This proves the lower bound in (1).

For equality in (6) take
```math
2k-1+m\alpha=(1+2\alpha)(3+2\alpha)^i,\qquad c=k^{-7/4},
\qquad u=\frac{mr}2+\frac1r-k .
```
Then $D=7$ and $m$ is even. The row wins with $z=1$. Its $\varepsilon\sim ck/4$ is in the stated regime by direct expansion. Since $k\sim N$ it is the larger root in (6), so $K=k$ and the constant term in (1) is attained. Along this example the next term $49c/(4\Lambda^3)$ diverges.

In fact if $`\varepsilon G\to a<\infty`$, (4) gives $\xi=O(c/\Lambda)$ at $K$ and hence $D=O(1)$. On a subsequence of constant $D$ let $e$ be the first fractional budget in this row giving a strict win. Since $D=2\xi(m+\alpha(K-1/2))$ and $K\sim N$, formula (4) gives
```math
\frac{4\varepsilon(u-e)}c\ \longrightarrow\ a-D/8 .
\tag{7}
```
In particular $a\ge D/8$. Conversely fix any representable $D=2m^2-(2k-1)^2\ge7$ and use a growing positive orbit under $3+2\alpha$. Take $c=k^{-3/2}$ and let $e$ be the least price minus $k$ given by (3) at this numerator, $\varepsilon_0=e-\beta\sim ck/4$. For $a\ge D/8$ take
```math
u=e+\frac{c(a-D/8)}{4\varepsilon_0}.
```
Then $\varepsilon(N-k-1)\to a$ by (4). No later row can win. Otherwise its index $k'$ differs by $O(1/\varepsilon)$ since every hit has $N-k'$ bounded below. Both phase errors are $O(c/\varepsilon)$ by (4), whereas $`\|\alpha(k'-k)\|_{\mathbb R/\mathbb Z}\gg1/|k'-k|\gg\varepsilon`$ by the integer norm in $`\mathbb Z[\sqrt2]`$, a contradiction. This proves the finite part of (2) already with $D=7$. Positive values of $`\sqrt c\,G`$ force $\varepsilon G\to\infty$, and the common endpoint $(\infty,0)$ follows by a diagonal choice.

At any prescribed limiting phase $\theta_0$, (2) holds with $1+2\sqrt2$ replaced by $M(\theta_0)$. Indeed the finite-scale construction allows multiplying $c=k^{-3/2}$ by any factor in $`[1,\lambda^4)`$, choosing that factor to keep the phase fixed. The local distribution gives the full larger scale at this phase. These are joint limit sets, with both $c$ and $\varepsilon$ allowed to vary subject to the stated restrictions.

## C. A fixed fractional budget

Let $k_0(c;u)$ be the first nonnegative integer from which the stable formula holds at this $u$ alone. Put
```math
\beta=(\sqrt2-1)/2,\qquad u_0=\beta+1/(4\sqrt2),\qquad
t_1=13/\sqrt5-5,\qquad t_2=4\sqrt5-8 .
```
For $0\le u\le\beta$, $k_0(c;u)=0$ for every $`0<c<1`$.

**Theorem.** Fix $`\beta<u<1`$ and write
```math
\Lambda_u=4(u-\beta),\quad N_u=\Lambda_u/c,\quad
G_u=N_u-k_0(c;u),\quad \mu=1+\mathbf1_{u\gt t_1}+\mathbf1_{u\gt t_2}.
```
Then
```math
\boxed{\ \liminf_{c\downarrow0}G_u=
\beta-1+\frac{7\Lambda_u}{8}+\frac{D}{2\Lambda_u}-\alpha z,\qquad
\limsup_{c\downarrow0}\sqrt c\,G_u=1+2\alpha\ }
```
with $\alpha=\sqrt2$ and the following choices.

| Fixed $u$ | $\mu$ | $D$ | $z$ |
|---|---:|---:|---:|
| $`\beta<u\le u_0`$ | 1 | 7 | 1 |
| $`u_0<u\le t_1`$ | 1 | 9 | 2 |
| $`t_1<u\le t_2`$ | 2 | 23 | 3 |
| $`t_2<u<1`$ | 3 | 31 | 3 |

The finite limit sets are again the entire ray from the displayed lower endpoint and the interval $`[0,1+2\alpha]`$, respectively. All local and averaged distribution formulas of Section 5 hold for $`\sqrt c\,G_u`$, using $N_u$ in the sampling windows. The phase as a function of $c$ is unchanged.

### C1. Proof

The first-quarter theorem of Part IX settles $u\le\beta$.

Now fix $`u>\beta`$. For small positive $c$, $P_c(u)=\mu-1$ since both jump prices approach their limits from above. In Part III, Sections 1–3 replace $\Lambda,N$ by $`\Lambda_u,N_u`$ and replace $12$ in the definitions of $`m_k,R_k`$ by $4\mu$. Formula (A) now reads
```math
k_0(c;u)=1+\max\{k\ge K:T_k(c)\le k+u\}.
```
Here $K$ is any sufficiently large fixed cutoff. The upper endpoint is **included**. To verify the reduction, an exceptional sequence with $\liminf ck\ge\Lambda_u$ forces $ck\to\Lambda_u$ and main value tending to $\alpha$, by Part II (3). The defect upper bound is now $(1+2u)k+O(1)$, saturated to first order by the exact main copies since $\alpha+\Lambda_u/2=1+2u$. Thus the same replacement argument gives the two values, and
```math
p\le2(k+u)/r+\delta z/r^2=\alpha(k-1/2)+1+o(1)
```
forces $p=p_k$. In (C) the left side becomes $4(T_k-k-u)/c$ and the constant term is $\beta+7\Lambda_u/8$. This follows by expanding
```math
T_k=(k+\beta+\xi/\alpha)\,r/\alpha-\delta z/(2r).
```
The same open triangles therefore force hits and the same closed triangles contain their limits. This proves existence of a hit with $ck\to\Lambda_u$, completes the reduction and gives the sharp large scale and the laws by Sections 3 and 5. In particular the lattice shape depends on $c$ alone.

For the bounded scale, let $s=N_u-k$. As in Section 4, for a hit with $ck\to\Lambda_u$ and $s$ bounded above,
```math
D=2m_k^2-(2k-1)^2\ge8\mu-1+2(z-1)^2,\qquad
s\ge \beta+7\Lambda_u/8+D/(2\Lambda_u)-\alpha z+o(1).
```
Minimize the last two variable terms over positive integer $z$. When $\mu\ge2$ the quadratic lower bound has its real vertex at $1+\alpha\Lambda_u/2\in(5/2,7/2)$, giving $z=3$. When $\mu=1$, $z\ge4$ loses to $(D,z)=(9,2)$ since $`z>\alpha\Lambda_u`$. At $z=3$, $m_k$ is even and $D\equiv7\pmod8$. The formal minimum $15$ is impossible, since divisibility of $D$ by three forces both coefficients divisible by three. Thus $D\ge23$, again losing to $(9,2)$. The choices $(7,1)$ and $(9,2)$ switch at $\Lambda_u=1/\alpha$.

All four minima occur on infinite orbits. In table order take
```math
(2k-1)+m\alpha=w(3+2\alpha)^j,\qquad
w=1+2\alpha,\ 3+3\alpha,\ 3+4\alpha,\ 1+4\alpha
```
respectively. Their norms are $-D$, parity is preserved, and eventually $m=m_k$ with $z_k=z$. Taking $s$ a fixed positive amount above the lower bound and $c=\Lambda_u/(k+s)$ gives a hit. Let that amount decrease to zero. Passing from the last hit to the first stable row subtracts one. As in Section 4 the nested price tests give the full limit sets.

### C2. Statistics of the last row

Part III, Section 6 also transfers. Restrict its profile to $e+bs\le u$, including equality. Use $K=k_0(c;u)-1$, let $e$ be the earliest strict win in this row, put $g=\widehat F_c(K+u)-C(K)$ and replace $1-e$ by $u-e$ in $E$. Use $\Lambda_u$ in place of $\Lambda$ in all scaling constants. Indeed any strict win at a fractional budget at most $u$ in this row must approach $u$ by Part II (3), so the stable score there is constant for small $c$. The same joint law, profile and full limit set follow. For the boundary construction increase $c$ until the list with $z$ small entries costs **exactly** $K+u$, so $z$ is still feasible but $z-2$ is not.

The unscaled lower limits are $g=\mu$ and $\ell=1,2,1$ for $\mu=1,2,3$ respectively, attained simultaneously. Use the orbits above with seeds $1+2\alpha$, $1+3\alpha$, $3+4\alpha$ respectively, taking $s$ a sufficiently large fixed constant. As in Section 6 irrationality excludes a later hit. For $\mu=2$ the putative $\ell=1$ requires precisely the impossible norm $-15$.

### C3. Simultaneous budgets

Take fixed $`u_i>\beta`$ at the **same** random shift, sampling $1/c$ on local windows as in Section 5 along a convergent phase. Set $`\Lambda_i=4(u_i-\beta)`$ and let $d$ be the rank of these numbers over $\mathbb Q(\sqrt2)$. The joint limit of the $`\sqrt c\,G_{u_i}`$ is supported on finitely many affine subspaces of dimension $d$. Any subfamily corresponding to a basis is independent with the common law $H_\theta$. Thus full independence holds exactly at full rank. In particular two rational budgets give a limit supported on finitely many straight lines.

Indeed freeze the odd index $j$ from (B) at the start of the window, shifting it by two if necessary so that $\tau$ has a single limit at a phase endpoint. In the original Pell basis the shift for budget $i$ has exact coordinates
```math
\frac{\lambda^{-j-1}}{c}\Lambda_i(1,\lambda)
  +\frac\alpha2(Q_{j+1},-Q_j).
```
The second term tends modulo one to $b=(1/2,1/2)$ since both $`P_j,P_{j+1}`$ are odd. The scalar $\lambda^{-j-1}/c$ traverses a growing interval, with vanishing step for discrete sampling. Thus by the Fourier argument in Section 5 the limiting shifts have the joint law of uniform motion on the closure of this line, translated by $b$ in each factor. In particular every independent subfamily gives independent uniform torus points. The first-point selection is almost surely continuous by the uniform marginals.

Here is an explicit generator of the joint law. Choose an independent subfamily $`\Lambda_{i_1},\ldots,\Lambda_{i_d}`$ and clear denominators to write
```math
M\Lambda_i=\sum_{j=1}^d (a_{ij}+\lambda b_{ij})\Lambda_{i_j}
\qquad(M\gt 0,\ M,a_{ij},b_{ij}\in\mathbb Z).
```
Take independent uniform points $W_j$ on the two-dimensional unit torus. Feed the shifted torus points
```math
b+\sum_{j=1}^d
\begin{pmatrix}a_{ij}&b_{ij}\\ b_{ij}&a_{ij}+2b_{ij}\end{pmatrix}W_j
\pmod1
```
into the minimum-point rule of Part III, Section 5, using the original Pell basis before the change of basis in (D). Indeed each matrix multiplies $(1,\lambda)$ by $`a_{ij}+\lambda b_{ij}`$, and the Fourier argument applied to the independent frequencies $`\Lambda_{i_j}/M`$ proves this representation.

Lift the shifts to the bounded coefficient pairs $\zeta_i$ of the minimizing points. Then $`Z_i=(\zeta_{i1}+\lambda\zeta_{i2})/\sqrt\tau`$. Cutting $`[0,1)^{2d}`$ by the chosen integer lifts and the two rectangles of the minimum-point region gives finitely many polytopes up to null sets, since the lifts are bounded. On each piece
```math
\sqrt\tau\,Z_i=\sum_{j=1}^d(a_{ij}+\lambda b_{ij})
                  (W_{j1}+\lambda W_{j2})+\text{constant}.
```
The linear map has rank exactly $d$ by the basis rows. Thus the joint law has a density on the indicated finite union of $d$-dimensional affine subspaces, by integration over the fibers. At deficient rank it cannot be a product of its continuous marginals. For any number of rational fractional budgets $d=1$, and the density on the line segments is piecewise linear, by slicing polygons.
