# The error in counting families with one variable multiplicity

Use the model and constants of [How many families with one variable multiplicity?](../plusone/family-count.md). Write
```math
A=\sum_{d=2,3,5,6,7}m_d z_d=8.26767653998\ldots,\qquad
x=1/c,\qquad D(x)=A\sqrt x-R(1/x).
```

**Theorem.** As $x\to\infty$,
```math
-O(1)\le D(x)\le O(x^{7/18}). \tag{1}
```
The error cannot stay bounded. For $X$ sufficiently large and $`0<t\le1`$,
```math
D(x)\ge 3tX^{1/6}-O(1)\qquad (X\le x\le 2X) \tag{2}
```
outside a union of $O(X^{1/3})$ intervals of total length
$O((t+X^{-1/6})X)$. All constants in (2) are independent of $t$.
The same estimate for the exceptional proportion holds for integer $x$.

The proof of (1)–(2) uses elementary estimates for rotations in addition to the local results cited below. An independent input in the appendix, Schmidt's Subspace Theorem, improves (1) to
```math
D(x)\ll_\epsilon x^{1/6+\epsilon}\qquad(\epsilon\gt 0). \tag{3}
```
Thus for each $`\epsilon>0`$, the inequalities
$x^{1/6-\epsilon}\le D(x)\le x^{1/6+\epsilon}$ hold on a proportion tending to one in $`[X,2X]`$, for both real and integer $x$. It suffices to treat $`0<\epsilon<1/3`$. Take $t=X^{-\epsilon/2}$ in (2) and use a smaller exponent in (3).

## 1. Prices at the actual budget of a family member

Keep $`\mathcal D=\{1,2,3,5,6,7\}`$, $`L_d(\lambda)=b_d+\alpha_d\lambda`$,
$b_d=(\sqrt d-1)/2$ and $\alpha_d=(1-1/d)/2$. Put
```math
E(\lambda)=\min(1,\sqrt2-1/2+\lambda/4),\qquad
F_d(\lambda)=2d\lambda[E(\lambda)-L_d(\lambda)] .
```
For $`d>1`$ write $\lambda_d$ for the maximizing argument of $F_d$, so $`F_d(\lambda_d)=z_d^2`$. These are the maximizing arguments in the family count, distinct from the thresholds for a positive linear gain.

Use normalized entries $y_i$, $f(v)=\lfloor(1-c)v+c\rfloor$, $a_j=(j-c)/(1-c)$ and $`Q_j=\sqrt{a_j}`$. For a normalized budget $S=k+u$, $k$ integral and $`0\le u<1`$, set
```math
\lambda=ck,\qquad X_e=eS/Q_e,\qquad
I(B)=u-\frac{B-C(k)}k,\qquad C(k)=\binom k2 .
```
The ordinary scores $`H_e(\lfloor X_e\rfloor)`$, with
$`H_e(q)=[q(q-e)+r(e-r)]/(2e)`$ and $r=q\bmod e$, include $C(k)$ for $e=1$. For $ck\le4$,
```math
I(H_e(\lfloor X_e\rfloor))=
L_e(\lambda)+\frac{\{X_e\}}{\sqrt e}+O(k^{-1}). \tag{4}
```
Indeed $`X_e=\sqrt e(S-\alpha_e\lambda)+O(1/k)`$.

For each target use a maximizing construction at its minimum budget. Its actual sum equals the budget, since a saving would still meet the target.
The [uniform catalogue, Section 1](../stability/uniform-catalogue.md) and the [integer menu](../cert/integer-menu.md) allow all but $O(1)$ families to be taken from the cells of the table in [the family count, Section 1](../plusone/family-count.md). Here the stable and fixed tails, bounded label sums and targets below the absolute cutoff account for the $O(1)$. In the remaining rows $ck\le4$, $`d>1`$, and a cell has height $h$, bonus $g$, main multiplicity $n$, label sum $\nu$ and integer $p=dn+\nu$. Its score and actual sum are
```math
B=\frac{p(p-d)-\nu(\nu-d)}{2d}+g,\qquad
S=\frac{Q_d}{d}\left(p-\frac c{d-c}[(d-1)\nu-dh]\right). \tag{5}
```
In this selection $p=X_d+O(1)$, so $B\ge C(k)$ implies $\nu=O(\sqrt k)$. For any construction (5) with $\nu=O(\sqrt k)$, expansion of the cost and then the score gives
```math
p=\sqrt d(S-\alpha_d\lambda)+O(k^{-1/2}),\qquad
I(B)=L_d(\lambda)+\frac{\nu^2}{2dk}+O(k^{-1/2}). \tag{6}
```
A selected maximizer has $I(B)\le E(\lambda)+O(1/k)$ by (4), hence
```math
\nu^2/x\le F_d(\lambda)+O(x^{-1/2}).
\tag{7}
```
Here $\sqrt k/x=O(x^{-1/2})$. This recovers the upper count in the family count, since $\nu\le z_d\sqrt x+O(1)$ for each of $m_d$ cells. In particular $D(x)\ge-O(1)$.

## 2. A rotation estimate

Write $`\|s\|`$ for distance to the nearest integer. In a vector of phases designate a subset $J$ of coordinates as active. For $`0<w<1`$ put
```math
B_w(h)=\max\left(1,\max_{j\in J}w|h_j|,\max_{j\notin J}|h_j|\right)
```
with empty maxima omitted. Suppose the step $v$ satisfies
```math
\|h\cdot v\|\gg w^\sigma B_w(h)^{-q}\quad(0\ne h\in\mathbb Z^r). \tag{8}
```
Use products $\Phi$ of fixed nonnegative smooth functions of positive integral, translated and scaled to widths proportional to $w$ for active coordinates and fixed widths otherwise. The functions can be periodized from compact intervals. Uniformly in translations and the starting point $a$,
```math
\frac1N\sum_{|j|\lt N}(1-|j|/N)\Phi(a+jv)
=\left(\int_{\mathbb T^r}\Phi\right)
 \left[1+O\left((Nw^\sigma)^{-2}\right)\right]. \tag{9}
```
In fact the temporal multiplier of a Fourier mode $h$ is
$`|N^{-1}\sum_{j=0}^{N-1}\exp(2\pi i j h\cdot v)|^2`$.
For $B_w(h)\le B$ the points $h\cdot v\bmod1$, including the zero mode, have pairwise spacing $\gg w^\sigma B^{-q}$ by (8) applied to differences. Ordering by distance from zero and summing reciprocal squares bounds the sum of the nonzero multipliers by $O((Nw^\sigma)^{-2}B^{2q})$. By integration by parts the Fourier coefficients divided by the integral are $`O_l(B_w(h)^{-l})`$ for any fixed $l$. Sum over dyadic $B$ with $`l>2q`$.

We give the algebraic estimates needed in (8). In a multiquadratic field of degree $D_0$ suppose $`1,v_1,\dots,v_r`$ are rationally independent. If $a_0$ of its embeddings fix all active entries, (8) holds with
```math
\sigma=D_0-a_0,\qquad q=D_0-1. \tag{10}
```
Subtract a nearest integer from $h\cdot v$, clearing fixed denominators to make an algebraic integer. Its norm has absolute value at least one. The other embeddings fixing the active coordinates give size $O(B_w(h))$, by comparison with the original value. All remaining embeddings give size $O(B_w(h)/w)$. This proves (10).

## 3. The corner in row 6 forces a loss of families

Fix $X\le x\le2X$, $`0<t\le1`$ and put $\omega=tX^{-1/3}+X^{-1/2}$. Suppose a selected maximizer in row 6 satisfies
```math
\nu/\sqrt x\ge z_6-tX^{-1/3}.
```
By (7), $\lambda$ is within $O(\omega)$ of $`\lambda_*=\lambda_6=6-4\sqrt2`$. Indeed $F_6$ has a unique maximum there with strictly positive left derivative and strictly negative right derivative, by differentiation on the two sides. In particular $k\asymp X$. By (6), $I(B)\ge 1-O(\omega)$ since $`E(\lambda_*)=1`$. Now (4) for $e=1,2$ forces $`1-\{X_e\}=O(\omega)`$ for both. Using (6) to express $S$ in terms of $p$ gives
```math
\begin{aligned}
 |p-\sqrt6\lambda_*x|&\ll X\omega,\\
 \|p/\sqrt6+\alpha_6\lambda_*\|&\ll\omega,\\
 \|p/\sqrt3+\sqrt2(\alpha_6-\alpha_2)\lambda_*\|&\ll\omega .
\end{aligned} \tag{11}
```

There are only $O(X^{1/3})$ possible integers $p=O(X)$ in the last two conditions, even after enlarging both widths to fixed multiples of $w=X^{-1/3}$. Apply (9) to $(1/\sqrt6,1/\sqrt3)$ with both coordinates active in $\mathbb Q(\sqrt2,\sqrt3)$. Formula (10) gives $\sigma=3$. Use smooth majorants of the two intervals and $N\asymp X$ large enough that every relevant $p$ is in $`|p|<N/2`$. Then $Nw^3\asymp1$ and the count is $O(Nw^2)=O(X^{1/3})$.

Each such integer restricts $x$ to an interval of length $O(X\omega)$ by the first line of (11). This gives the claimed exceptional set, including the integer version by adding one per interval. Everywhere else the upper count trims at least $tX^{1/6}-O(1)$ label sums from **each** of the three cells of row 6. This proves (2).

## 4. Forcing a tail when the normalized margin tends to zero

We first justify the structural step for the elementary bound. Suppose $k\asymp x$, $ck\le4$ and (5) uses a cell of height $h$ in the table, with $\nu\to\infty$, $\nu=O(\sqrt k)$. Suppose for some $w\to0$ with $x^{-1/5}=o(w)$ that
```math
I(B)\le I(H_e(\lfloor X_e\rfloor))-\gamma w\quad(e\in\mathcal D),
\qquad 1-\{X_e\}\ge\gamma w\quad(e\ne d), \tag{12}
```
where $`\gamma>0`$ is fixed. Every minimum-sum maximizer at this budget has exactly the indicated $d,n,\nu,h$, and its score and sum are $B,S$.

To prove this take any minimum-sum maximizer, ignoring zeros. The [effective concentration theorem](finite-concentration.md) with $\epsilon=x^{-1/5}$ applies for large $x$. Its integer alternative and each other row contradict (12) by (4). In row $d$ there are $m\sim k/\sqrt d$ exact main entries and the remaining mass is $V=O(\epsilon k)$. On this tail put $`b_i=f(Q_d y_i)`$, $q=dm+\sum b_i$. The losses against the $m$ exact entries give $`Q_d V-\sum b_i=O(1)`$ by the total loss bound $S^2-2B\le3k+1$. Thus the tail score is at most $(\sum b_i)^2/(2d)+O(\epsilon k+1)$. Including the other pairs gives a score at most $H_d(q)+O(\epsilon k+1)$, so (12) forces $`q>\lfloor X_d\rfloor`$.

By (5), $`p-1<X_d<p`$ for large $x$. Write $`e_i=d y_i/Q_d-b_i`$. Negative $e_i$ occur only at labels $1,\ldots,d-1$, each with magnitude $O(c)$. Each such class has $O(\sqrt k)$ negative entries because its mutual pair losses are bounded below by a positive constant, using $d\nmid i^2$. Hence
```math
0\lt q-X_d\le-\sum e_i=O(c\sqrt k),
```
so $q=p$. The inequality uses that the maximizing vector may spend less than the whole budget.

At this point we use only the proof of [the joint-limit refinement, Section 4](joint-limit.md), **after** its reduction to $q=p$. Its variables $Y,N,L$ here are
```math
Y=\nu-\frac{dh}{d-1},\qquad N=\nu,\qquad L=h .
```
Indeed $0\le h\le d-2$ and $p\equiv\nu\bmod d$. Equations (17)–(20) there use only $q=p$, the pure main block, bounded $ck$, and the feasible empty-word score at $N$. They imply that all remaining entries are exact $`a_i/Q_d`$ with $`1\le i<d`$, that their label sum is $\nu$ since $\nu\to\infty$, and that their height is at most $h$. The chosen cell is a strict bonus increase or the initial height zero. Thus attaining at least $B$ forces height $h$ and exactly its bonus $g$. This gives sum $S$ by (5) and proves the assertion. In particular $S$ is the minimum budget for target $B$ and the conclusion applies to every minimizer at that target. This argument uses no fixed positive linear margin.

## 5. One common integer for a whole progression of label sums

Choose
```math
w=K x^{-1/9}
```
with $K$ sufficiently large and fixed. For every $`d>1`$, every cell in row $d$ and every integer
```math
w\le\nu/\sqrt x\le z_d-w \tag{13}
```
we will construct (5) satisfying (12). For the same cell and residue $r=\nu\bmod d$, we use a **single** $p\equiv r\bmod d$ throughout (13).

For all these choices we may restrict to
```math
|p/\sqrt d-\lambda_d x|\lt a w x, \tag{14}
```
where $`a>0`$ is a sufficiently small fixed constant. Then $k\asymp x$ and $\lambda=\lambda_d+O(aw+x^{-1})$. By (6) and (13), for some fixed $`\gamma>0`$,
```math
I(B)\le E(\lambda)-5\gamma w .
```
Indeed at $\lambda_d$ the saving relative to $E$ is at least
$`(2z_d w-w^2)/(2d\lambda_d)`$ up to $O(x^{-1/2})$. The functions in this comparison are uniformly Lipschitz near $\lambda_d$. First choose $\gamma$ small, then $a$ small. The ordinary row $d$ is already worse by at least $\gamma w$, since $`1-\{X_d\}=O(x^{-1/2})`$ by (5).

For each other $e$ the relevant phase is
```math
X_e=p\sqrt{e/d}+\sqrt e(\alpha_d-\alpha_e)\lambda_d
    +O(aw+x^{-1/2}). \tag{15}
```
Taking $p$ in an arithmetic progression with step $d$ makes the main terms a rotation by $`v=(\sqrt{de})_{e\in\mathcal D,\ e\ne d}`$. The entries together with 1 are rationally independent, since their square classes are distinct and nontrivial. Define the active coordinates to be those $e\ne d$ where $`L_e(\lambda_d)+1/\sqrt e=E(\lambda_d)`$. They are
```math
\{1\}\quad(d=2,3,5),\qquad
\{1,2\}\quad(d=6),\qquad
\{2\}\quad(d=7).
```
For each active coordinate require the fractional part of the main term in (15) to lie in $(1-3\gamma w,1-2\gamma w)$. For every other coordinate use a fixed interval strictly inside $(0,1)$ and sufficiently near 1. These conditions imply (12) after decreasing $a$, since the error in (15) is then less than $\gamma w/2$. For an inactive coordinate any fixed interval with closure inside
```math
\left(\max(0,\sqrt e[E(\lambda_d)-L_e(\lambda_d)]),\,1\right)
\tag{16}
```
suffices.

For each fixed $d$, give each pair (cell, residue) a distinct subinterval of (14), with lengths and gaps between successive subintervals all $\asymp wx$. This is possible since there are only $d m_d$ pairs. In each subinterval apply (9) with a centered block of $N\asymp wx$ steps in the prescribed residue class. For $d\ne6$ there is one active coordinate and the field $\mathbb Q(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$ gives $\sigma=8$ by (10). Since $Nw^8\gg K^9$, choosing $K$ large gives a hit in every required box.

For $d=6$ first take a product $\Phi$ of smooth nonnegative tests in coordinates $1,2,3$ as above. In (16) the left endpoints for $5,7$ are less than $0.55,0.08$, respectively, by substituting $`\lambda_*=6-4\sqrt2`$. Choose additional smooth tests $`0\le g_5,g_7\le1`$ supported in $(0.56,0.99)$ and $(0.09,0.99)$, respectively, with integrals larger than $0.4$ and $0.85$. Apply (9) separately to $`\Phi,\Phi g_5,\Phi g_7`$. For $e=5$ or $7$, the relevant field $\mathbb Q(\sqrt2,\sqrt3,\sqrt e)$ has degree eight and two embeddings fix both active coordinates, so $\sigma=6$ suffices for all three averages. Now $Nw^6\to\infty$. The average of $`\Phi(g_5+g_7-1)`$ is positive, giving a simultaneous hit.

By Section 4, each target constructed this way forces the indicated label sum and height in every minimizer. Within a common progression $n=(p-\nu)/d$ is distinct for distinct $\nu$. Across different progressions in a row, the gaps between the $p$ intervals dominate $\sqrt x$, so the main multiplicities are again distinct. The tails also differ, since each determines its label sum and height. Across rows the possible sets of coordinate values are disjoint for small $c$, as their limits are $i/\sqrt d$, $1\le i\le d$, for distinct squarefree $d$. Thus any two chosen minimizers differ at two or more distinct coordinate values. As in [the family count, Section 4](../plusone/family-count.md), one family cannot supply both. Counting (13) proves
```math
R(1/x)\ge A\sqrt x-O(w\sqrt x),
```
which completes (1).

## Appendix. The sharper exponent using Schmidt's Subspace Theorem

There are two changes. The first concerns the margin for the extremal problem and uses only the local catalogue proof. The second changes the exponent in (8) and is the only step requiring an additional theorem from Diophantine approximation.

### A. Margins larger than $x^{-1/2}$

Section 4 still holds for $x^{-1/2}=o(w)$, $w\to0$, along the budgets of Section 5. We justify this widening without any rate of convergence for a limiting support. Suppose the assertion fails and pass to a subsequence of minimum-sum maximizers violating the conclusion. Write $B'$ for their scores. Here $`ck\to\lambda_d>0`$ and (12) gives
```math
B'-H_e(\lfloor X_e\rfloor)\ge\gamma kw\longrightarrow\infty
 \qquad(e\in\mathcal D). \tag{17}
```
Use [the uniform catalogue, Sections 2–4](../stability/uniform-catalogue.md) up to its bounded-tail conclusion. We detail why those reductions apply when the gap in (17) is only known to diverge.

* The support reduction in Section 2 there uses only the ordinary scores as lower comparisons. The cases of concentration at 1 and of a mixture of 1 and 2 in Section 3 there give score at most the stable term $C(k)+O(1)$ and are excluded by (17).
* In the remaining pure case with index $`j\in\{2,3,4,5,6,7\}`$, let $m$ count the exact $Q_j$ and use the catalogue notation $`b_i=f(Q_jy_i)`$, $`E'=\sum(Q_j y_i-b_i)`$ on the other entries, $q=jm+\sum b_i$. We have $E'=O(1)$ and $X_j\ge q+E'+o(1)$, also defining $`X_4=4S/Q_4`$. For $j=4$ one has $q=2k+1$, $H_4(q)=C(k)$, and the case of just one odd $b_i$ is excluded by the stable comparison there. Pass to a limit for $E'$.
* If that limit is positive, $q\le\lfloor X_j\rfloor$ eventually. Hence $B'-H_j(q)\to\infty$ by (17) or by $H_4(q)=C(k)$. The positive-error argument of Section 4 there requires only $B'-H_j(q)\ge1$ and the minimum-sum property, in addition to the preceding reductions. It bounds the entire tail in dimension and size, so $B'-H_j(q)=O(1)$, a contradiction.
* If $E'\to0$, the splitting argument of that section leaves only exact labels. In fact a label above $j$, a positive entry of label zero or any excess over the individual threshold would strictly save cost on splitting, while the total score cannot fall. For residual labels $`i<j`$, let $n_i$ be the counts. The score difference then satisfies
```math
2j[B'-H_j(q)]\le
\sum_i i(j-i)n_i
 -2\sum_{\text{pairs of residual positions}}(i i'\bmod j).
```
For squarefree $j$ every same-label coefficient in the last sum is positive, so this difference is bounded above by an absolute constant. For $j=4$ the class 2 contributes $4n_2$, canceled by pairs with any one odd label, which exists since $q$ is odd. The odd classes again give a bounded upper contribution. Thus $j=4$ is impossible, and for the remaining indices (17) forces $`q>\lfloor X_j\rfloor`$.

In that last case $n_i=O(\sqrt k)$ by the same-label pair losses. The exact price gives $`0<q-X_j=O(c\sqrt k)=o(w)`$. By (12), $j=d$ and $q=p$. The last paragraph of Section 4 now applies unchanged. This proves the assertion by contradiction, since the argument applies to any contrary sequence regardless of how slowly its limiting support converges.

### B. The Diophantine input

For the rotation vectors in (15), the extra estimate we need is
```math
\|h\cdot v\|\gg_\eta
(1+\max_j|h_j|)^{-\eta}\prod_j(1+|h_j|)^{-1}
\qquad(0\ne h\in\mathbb Z^r,\ \eta\gt 0). \tag{18}
```
It follows from [Schmidt's Subspace Theorem, as stated by Evertse, Theorem 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3). We recall the deduction to make the dependence precise.

Let $p$ be a nearest integer to $h\cdot v$, $z=(p,h)$, $L(z)=h\cdot v-p$. On any rational subspace of dimension $s\ge2$, complete the restriction of $L$ to a basis of linear forms by selecting $s-1$ of the coordinate forms $h_j$. This is possible since $L$ is nonzero on every nonzero rational vector and $`L,h_1,\ldots,h_r`$ span the full dual space. In an integral basis of the lattice of that subspace these forms have algebraic coefficients, and the norms before and after parametrization are comparable. For all sufficiently large vectors violating (18) with constant one, the absolute product of these $s$ forms is at most the parametrizing norm to power $-\eta/2$. The theorem places all such vectors in finitely many proper rational subspaces. Starting with the full space and descending in dimension leaves only lines, on each of which $`|L|`$ grows linearly. Thus only finitely many exceptions remain, absorbed by a positive implied constant.

With $a$ active coordinates, (18) gives (8) with $\sigma=a+\eta$ and $q=r+\eta$. In Section 5 we can now use all five coordinates together even for row 6, since $a\le2$. Set
```math
w=K_\eta x^{-1/(3+\eta)} .
```
Then $Nw^{2+\eta}\gg K_\eta^{3+\eta}$, and part A applies. Taking $K_\eta$ large and counting the same progressions gives $D(x)\ll_\eta x^{1/2-1/(3+\eta)}$, proving (3) on choosing $\eta$ sufficiently small. This sharper estimate has an ineffective constant.

**Only row 6 needs this scale.** For $d=2,3,5,7$ there is just one active coordinate. We may use $w=K_\eta x^{-1/(2+\eta)}$ in all four rows, still with $w\sqrt x\to\infty$ as required both for part A and for separating the main multiplicities. Thus the lower count in each such row is $`m_d z_d\sqrt x-O_\epsilon(x^\epsilon)`$. These counts add to the row 6 count because the sets of possible entries in different rows are disjoint.

The same input sharpens the exceptional proportion in (2) to $O_\epsilon(t^3)$ for $X^{-1/6+\epsilon}\le t\le1$. In (11) use the actual width $w=tX^{-1/3}$ up to fixed factors. For the two coordinates of that rotation, (18) gives $\sigma=2+\eta$ in (9), with $Nw^{2+\eta}\to\infty$ for sufficiently small $\eta$ depending on $\epsilon$. There are $O_\epsilon(Xw^2)$ possible integers, each covering length $O(Xw)$, as claimed.
