# VII. When the two perturbations agree with the original problem

We compare three values at the same number $t=k+u$, with fixed $`0\le u<1`$ and $k$ running through the positive integers. Use
```math
D^+=F_c(t)-F_0(t),\qquad D^-=F_0(t)-\widehat F_c(t),\qquad
\rho_d=(\sqrt d-1)/2,\qquad \mathcal D=\{2,3,5,6,7\}.
```
Both differences are nonnegative. We use the [exact envelope of Part II](02-transition.md). Its zero-shift specialization follows by applying the envelope at a sufficiently small positive auxiliary shift with **original** budget $t$, by right-continuity in Part II, Section 5. More explicitly, the auxiliary phases $dt/\sqrt{d-c}$ approach $`\sqrt d\,t`$ from the right. Thus the ordinary numerator is exactly $`\lfloor\sqrt d\,t\rfloor`$, and the next numerator has $W\to\infty$. At equality in an ordinary price test the phase derivative $t/(2\sqrt d)$ at zero dominates the bounded derivative of the fixed price, for all sufficiently large $k$. For the exceptional main value 2 the corresponding budget derivative exceeds the price derivative by $k/8+O(1)$. Hence the limiting tests include equality, in particular at $k+2/3$ and $k+5/6$. The argument also works with $u$ depending on $k$ because the auxiliary shift can be taken separately for each budget.

## Exact equality on a set of density one

For every sequence $`c=c_k>0`$ with $kc\to0$, the difference $D^+$ is zero on a set of density one. The same holds for $D^-$ except at
```math
u=b_1=2/3\quad\text{or}\quad u=b_2=5/6.
```
At these two fractional budgets, $D^-=1$ on a set of density
```math
\prod_{d\in\mathcal D}[1-\sqrt d\,(u-\rho_d)]_0^1,
```
and $D^-=0$ on a set of the complementary density. Here $`[x]_0^1=\max(0,\min(1,x))`$. More precisely, apart from a set of density zero,
```math
D^-=\mathbf 1_{\{u=b_1\ \mathrm{or}\ b_2\}}
       \mathbf 1_{\{\{\sqrt d\,t\}\gt \sqrt d\,(u-\rho_d)\ \text{for every }d\in\mathcal D\}}.
```
When $c=O(k^{-2})$, the exceptional set for these two exact identities has only $O(\log K)$ members up to $K$.

**Proof.** In the two shifted problems the root phases are
```math
\theta^+_d=\frac{dt}{\sqrt{d-c}},\qquad
\theta^-_d=\frac{dt}{\sqrt{a_d}}.
```
Both differ from $`\sqrt d\,t`$ by $O(kc)$. All ordinary bonus prices move by $O(c)$. An extra numerator that can compete lies within $O(c\sqrt k)$ of the ordinary phase, by Part II. Thus outside strips of width $O(kc+1/k)$ around finitely many fixed phase values modulo 1, the root scores agree exactly in the three problems. We include strips around zero, all limiting ordinary bonus prices, and the linear tie values $`\sqrt d\,(u-\rho_d)`$ when in $`[0,1]`$. Choosing a large enough constant in the widths makes the winning root score, if above the baseline, greater than $C(k)+2$. Indeed the unshifted ordinary gain divided by $k$ is
```math
u-\rho_d-\{\sqrt d\,t\}/\sqrt d+O(1/k).
```
This also decides when all root scores fall below $C(k)$ outside the strips.

For the remaining branches, at zero shift the two exceptional prices $b_j$ strictly precede the respective stable prices $13/\sqrt5-5$ and $4\sqrt5-8$. At positive shift the exceptional prices become
```math
k+b_j+3kc/8+O(c+kc^2).
```
The normalized budget for $D^+$ is $k+u+kc/2+O(c+kc^2)$, so at $u=b_j$ the exceptional gain survives in the original problem and disappears in the normalized one. All other fixed $u$ give eventual agreement of the best non-root scores. This proves the identities off the strips. Equidistribution as in Part II gives the asserted densities, since the widths tend to zero. If $c=O(k^{-2})$, every strip has width $O(1/M)$ in $`M\le k<2M`$. Two distinct phases for the same $d$ there are separated by $\gg1/M$, since $`|a^2-db^2|\ge1`$ for a nearest integer $a$ to $b\sqrt d$, $`0<|b|<M`$. Thus the strips catch $O(1)$ indices per dyadic block.

**Two uniform consequences for rational $u$.** If $c=o(k^{-2})$, then $D^\pm\le3$ for all sufficiently large $k$. If $c=o(k^{-3})$ and $`u\notin\{b_1,b_2\}`$, both differences vanish for every sufficiently large $k$.

Indeed for rational $u$ the distance from $`\sqrt d\,t`$ to any integer is $\gg_u1/k$ by the same norm argument with denominators cleared. In the first case no ordinary numerator changes and no extra level competes, so (19) of Part II applies to all three values with the same lower approximation. In the second case all ordinary bonus tests also agree. At zero shift each relevant phase price is rational or of the form $A+B\sqrt r$, with $A,B\in\mathbb Q$, where $(d,r)$ is one of $(2,10),(5,10),(3,2)$. The distance from $`\sqrt d\,t-p`$ to such a price, $p$ integral, is $\gg_u k^{-2}$. To see this, clear fixed denominators and multiply the four conjugates in $\mathbb Q(\sqrt d,\sqrt r)$. The norm is a nonzero integer. When the original difference is bounded, the conjugate changing only the sign of $\sqrt r$ is bounded too, and the other two are $O(k)$. Rational prices use just the quadratic norm. This proves the claim since $kc=o(k^{-2})$.

## A complete law for rational $u$ between the first two root thresholds

Let $`\rho_2<u=r/s<\rho_3`$ be in lowest terms, and take $c=\eta/k^2$ with any fixed $`\eta>0`$. Put $N=sk+r$. Then for every sufficiently large $k$,
```math
\begin{aligned}
D^+\gt 0 &\quad\Longleftrightarrow\quad
 0\lt (sp)^2-2N^2\le s^2\eta\quad\text{for some positive integer }p,\\
D^-\gt 0 &\quad\Longleftrightarrow\quad
 0\lt 2N^2-(sp)^2\lt s^2\eta\quad\text{for some positive integer }p.
\end{aligned}
```
Each nonzero difference is exactly
```math
H_2(p)-C(k)=(u-\rho_2)k+O(1).
```
The two sets are disjoint for large $k$. The opposite endpoint conventions in these tests are essential.

**Proof.** Only $d=2$ can beat $C(k)$, by the fixed strict margins on $u$. Any competitive ordinary numerator has phase fraction at most $`\sqrt2\,(u-\rho_2)+o(1)<0.23`$, below every positive ordinary bonus price. Write
```math
R=\frac{2ct^2}{2-c}=\eta+\frac{2u\eta}{k}+O(k^{-2}).
```
The two exact squared phases are $(\theta^\pm_2)^2=2t^2\pm R$. Therefore only an integer $p$ with $`|p^2-2t^2|=O(1)`$ can be involved in a change. Such $p$ is unique for large $k$, its own score beats $C(k)$ by $(u-\rho_2)k+O(1)$, and the preceding numerator falls strictly below $C(k)$ by a linear margin.

Whenever a phase remains below $p$ with $p^2-\theta^2$ bounded away from zero, the missed level has
```math
W=\frac{(p^2-\theta^2)(2-c)}{c(p+\theta)}\gg k
```
and cannot compete. This applies to distances greater than $\eta$ for $D^+$, and to distances less than $\eta$ for $D^-$ when the normalized phase has dropped past $p$. All nonzero separations from $\eta$ are bounded below because the squared distances are multiples of $1/s^2$. At equality the original phase reaches $p$ since $`R>\eta`$. In the normalized problem the ordinary phase falls short, but $`W\to\sqrt2\,u<1`$. The extra level uses one small entry for odd $p$, two for even $p$, in each case giving the full score $H_2(p)$. This proves both tests.

**Exact logarithmic coefficient.** Write $g=3+2\sqrt2$. Let $l$ be the multiplicative order of $g$ modulo $s$ in $`\mathbb Z[\sqrt2]`$, which is finite since $g$ is a unit. For either sign let $A_\pm$ count elements $X+Y\sqrt2$ with $X,Y$ integers, satisfying
```math
1\le X+Y\sqrt2\lt g^l,\quad X\equiv0,\ Y\equiv r\pmod s
```
and with norm $X^2-2Y^2$ in $`(0,s^2\eta]`$ for $+$ or $(-s^2\eta,0)$ for $-$. Then
```math
\#\{k\le K:D^\pm\gt 0\}=\frac{A_\pm}{l\log g}\log K+O_{u,\eta}(1).
```
Only $`k>\sqrt\eta`$ enter the count, so $`c<1`$. The representative sets are finite because both the elements and their conjugates are bounded. Multiplication by $g^l$ preserves the norm and residues. Every positive element in the specified orbits has a unique representative in this interval, and each representative produces eventually positive $X,Y$ growing geometrically. Taking $X=sp$, $Y=sk+r$ proves the count by uniqueness of $p$.

**Example.** Take $u=\eta=1/3$, and write $`g^j=A_j+B_j\sqrt2`$. Then for all sufficiently large $k$,

| Difference | Exact exceptional indices | Winning numerator |
|---|---|---|
| $`D^+>0`$ | $3k+1=B_{4i+3}$ | $A_{4i+3}/3$ |
| $`D^->0`$ | $3k+1=A_{4i}$ | $2B_{4i}/3$ |

Each set has size $\log K/(4\log g)+O(1)$ up to $K$. In fact the same two index classes work whenever $`0<\eta<4/9`$, retaining the positive difference only for $\eta\ge1/9$ and the normalized loss only for $`\eta>2/9`$. Indeed the norm $(3p)^2-2(3k+1)^2$ is $1\bmod3$, leaving only $1$ or $-2$ respectively. Norm $1$ gives $`(3p,3k+1)=(A_j,B_j)`$, and norm $-2$ forces even $p$ and $`(3k+1,3p/2)=(A_j,B_j)`$. The positive solutions of norm 1 are the powers of $g$, as follows by descending with $g^{-1}$. Reducing these powers modulo 3 gives the stated classes.

## The layer of width $k^{-5/2}$

On a sequence with $(sp)^2-2N^2=+s^2\eta$ or $-s^2\eta$ fixed, set
```math
c=\frac{\eta}{k^2}+\frac{\zeta+o(1)}{k^{5/2}},\qquad B=u-\rho_2.
```
Use $\zeta_-=\max(-\zeta,0)$, $\zeta_+=\max(\zeta,0)$. Then
```math
\begin{aligned}
+s^2\eta:\quad &D^+/k\longrightarrow\big(B-\zeta_-^2/(8\eta^2)\big)_+,\\
-s^2\eta:\quad &D^-/k\longrightarrow\min\{B,\zeta_+^2/(8\eta^2)\}.
\end{aligned}
```
In fact $R=\eta+(\zeta+o(1))/\sqrt k$. Use the positive part of the displayed formula for $W$, giving $`W/\sqrt k\to\zeta_\mp/(\sqrt2\,\eta)`$ in the respective cases. The least feasible number of small entries differs from this unscaled $W$ by at most 2, and costs $(W^2/4)+O(W+1)$ in score. Comparison with $C(k)$ gives both limits.

## Sharp discrepancies in the two budgets

Write $t=k+u$, $`0\le u<1`$, and
```math
D^+=F_c(t)-F_0(t),\qquad D^-=F_0(t)-\widehat F_c(t).
```
For $k\to\infty$ assume $`ct\to\lambda\in[0,\infty)`$, with $`c>0`$. Put
```math
h=\sqrt2,\quad q=1/h,\quad \beta=(h-1)/2,\quad
g=\beta+q=\sqrt2-\tfrac12,\quad a=\lambda/2,\quad N=1+\lfloor a/h\rfloor .
```
At fixed $u$, the largest possible subsequential limits of $D^\pm/k$ over all such sequences are
```math
\boxed{\begin{aligned}
R(u,a)&=\max\{0,\ \lfloor u+a\rfloor-(u-g)_+,\
          \min(Nq,\ a/2+\min(u,g)-\beta)\},\\
L(u,a)&=\min\{Nq,(u-\beta)_+\}.
\end{aligned}}
```
Allowing $u$ to vary gives respectively
```math
\boxed{\lfloor a\rfloor+\min(1,g+\{a\}),\qquad \min(Nq,1-\beta).}
```
In particular, when $ct\to0$ both fixed-$u$ answers equal $\min(q,(u-\beta)_+)$. With variable $u$, the largest original-budget gain is instead $g=0.91421\ldots$ per unit of $k$, whereas the largest normalized loss is $q=0.70710\ldots$. At an original integer budget the linear gain is impossible until $`\lambda>2(\sqrt2-1)`$.

### Proof

Let $`d\in\mathcal D=\{2,3,5,6,7\}`$, $h_d=\sqrt d$, $`q_d=1/h_d`$, $`\rho_d=(h_d-1)/2`$, $`p_d=\lfloor h_d t\rfloor`$ and $`x_d=\{h_dt\}/h_d`$. Scores below are measured above $C(k)$ and divided by $k$. The unshifted answer is
```math
A=\max\big(\{0\}\cup\{u-\rho_d-x_d:d\in\mathcal D\}\big)+o(1)
\ \ge\ (u-g)_++o(1).
```
This follows from Part II by letting an auxiliary positive shift tend to zero at fixed original budget. For either shifted problem the ordinary score at numerator $P=p_d+O(1)$ is $`P/h_d-k-\rho_d+o(1)`$. An extra level can only reduce this estimate for that numerator up to $o(1)$, and can compete only within $O(c\sqrt k)=o(1)$ of the next phase integer, by Part II, (20). The phases divided by $h_d$ are
```math
\theta^+_d/h_d=t+a/d+o(1),\qquad
\theta^-_d/h_d=t-a(1-1/d)+o(1).
```

**Original budget.** The integer part of $t/\sqrt{1-c}$ contributes at most $\lfloor u+a\rfloor+o(1)$ along fixed-$u$ sequences. For a competing root score the numerator can rise by at most $\lfloor a/h_d\rfloor+1$ steps, and its new score is at most $u-\rho_d+a/d+o(1)$. Subtracting the old score at that root and the independent lower bound $(u-g)_+$ gives the simultaneous upper bounds
```math
(\lfloor a/h_d\rfloor+1)q_d,\qquad a/d+\min(u,g)-\rho_d
```
up to $o(1)$. Both are largest at $d=2$.

For sharpness, to attain the integer term take all $x_d$ approaching $q_d$ from below. To attain the root term take the other four $x_d$ as before and
```math
x_2\longrightarrow Nq-a/2\in(0,q].
```
Approach the latter threshold so the shifted numerator advances $N$ steps. Then the old maximum approaches $\max(0,u-g,u-\beta-Nq+a/2)$, and the shifted score at this root tends to $u-\beta+a/2$. For either construction one may first replace $a$ by $a+\epsilon$, $`\epsilon>0`$ sufficiently small, so the desired crossings are strict even at resonances. At this parameter all required phase conditions can be imposed in open boxes, by taking $x_2$ just above $Nq-(a+\epsilon)/2$ in the root construction. Choose arbitrarily large $k$ by joint equidistribution as in Part II, then let $\epsilon\downarrow0$ by a diagonal choice.

**Normalized budget.** If the unshifted winning root is $d=2$, at most $N$ steps can be lost, because the ordinary phase moves left by $a/h+o(1)$ numerator steps. Its old score is at most $u-\beta+o(1)$. All other roots have old score at most $u-\rho_3+o(1)$, where $`1-\rho_3<q`$. The normalized integer score is at least zero. This proves the upper bound.

Take $x_2\to0$ and arrange for the ordinary root at 2 to move left $N$ steps, using the same positive perturbation of $a$ and diagonal selection. For each other root arrange the fractional part of its **shifted** phase close to 1 from below. At each fixed perturbation keep all shifted phases a positive distance from the next integer before taking $k$ large, excluding extra levels. The limiting score of every other shifted root is at most
```math
u-\rho_d-q_d-a(1-1/d)\le u-g-a/2\le u-\beta-Nq.
```
Here $`\rho_d+q_d`$ is minimized at $d=2$. The unshifted winning score tends to $(u-\beta)_+$ and the normalized one to $(u-\beta-Nq)_+$, as required.

**Variable fractional budget.** For the normalized discrepancy take $u\uparrow1$. For the original discrepancy allow subsequential limits $`u\in[0,1]`$ in the upper bounds. The integer term is largest at $`u=1-\{a\}`$, using $u\uparrow1$ and a vanishing positive perturbation of $a$ when $`\{a\}=0`$. This gives the stated value. The root term is at most $`Nq\le(\lfloor a\rfloor+1)q<\lfloor a\rfloor+g`$. The equidistribution argument for the integer term applies for each approximating fixed $u$.

### Prescribing the shift exactly

If $`\lambda>0`$ and one prescribes $c=\lambda/k$ or $c=\lambda/t$, the fixed-$u$ results still hold with **one change**. In $L$ replace $N$ by $\lceil a/h\rceil$. This affects the value only when $\lambda=2\sqrt2$ and $`u>g`$.

For the normalized problem at a resonance $`a/h=j\in\mathbb Z_{>0}`$, the phase moves left $j+O(1/k)$ steps. Any loss of a further step leaves the numerator $p_2-j$ within $O(1/k)$ of the shifted phase and costs $O(1)$ small entries to recover, hence $O(1)$ points by Part II. Taking $x_2$ small but positive, then passing to the limit, gives equality. Off resonance the preceding construction already uses open boxes at the given $a$.

For the original problem the integer term remains attainable, since $`t/\sqrt{1-c}>t+a`$ for these prescriptions. The root construction only needs further consideration when $a/h=j$ is a positive integer. If $j\ge3$, then $\lfloor a\rfloor\ge j+1$, and the integer term dominates $(j+1)q$. For $j=2$ this is again true for $u\ge3-2h$, while below that threshold $`a/2+u-\beta<2`$. For $j=1$ the only interval where the root term strictly dominates is
```math
1/2\lt u\lt 2-h.
```
On this interval it suffices to find infinitely many $k$ with
```math
0\lt 1-\{h(k+u)\}=O(1/k),\qquad
\{\sqrt3(k+u)\}\ge\sqrt3(u-\rho_3).
```
Indeed $`u<\rho_5`$, so these conditions force the old linear gain to vanish. The desired new numerator is within $O(1/k)$ of the shifted phase, hence available at a cost of $O(1)$ points even if it is an extra level.

Here is an elementary simultaneous approximation argument. Write $`(1+h)^i=p_i+q_i h`$. Infinitely many $i$ have $`\|q_i\sqrt3\|\ge\epsilon`$ for some $`\epsilon>0`$, with $`\|\cdot\|`$ the distance to an integer. Otherwise the nearest integers to $q_i\sqrt3$ would eventually satisfy the same recurrence $`v_{i+2}=2v_{i+1}+v_i`$ as $q_i$, since the errors tend to zero. Their ratio to $q_i$ would have limit in $\mathbb Q(\sqrt2)$, contradicting $\sqrt3\notin\mathbb Q(\sqrt2)$.

Choose an integer $M$ with $`M\epsilon>1`$. For each such large $i$, write $k=q_i+r$ with $`0\le r<q_i`$. The phases $h(k+u)$ are within $1/q_i$ of $`h(q_i+u)+r p_i/q_i`$ by $`|h-p_i/q_i|\le q_i^{-2}`$. These approximations form a translated grid of mesh $1/q_i$ since $`\gcd(p_i,q_i)=1`$. Choose a starting $k$ with distance to the next integer between $(M+1)/q_i$ and $(M+5)/q_i$. All $k+l q_i$, $0\le l\le M$, retain positive distance $O(1/k)$ to the next integer. Their $\sqrt3$ phases cannot all stay in the forbidden arc of length $`\sqrt3(u-\rho_3)<1/2`$. Indeed a step of signed size between $\epsilon$ and $1/2$ in absolute value cannot wrap inside that arc, so $M$ steps would exceed its length. This completes sharpness for the prescribed shifts.
