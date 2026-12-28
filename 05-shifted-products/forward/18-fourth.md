# XVIII. When two reciprocal pairs suffice

Use [Part I](01-stable.md), $a=\sqrt2$, $H=\sqrt3$ and
$\Lambda=6-2a$. The notation $D_i$ here means the best score with
$\sqrt{a_i(c)}$ and its reciprocal, including all multiplicities.
We use the [second-root bound](17-second.md) and
[third-root transfer](17-third.md).

**Theorem.** For $k\ge200$, $`0\le c<1`$ and
```math
0\le u\lt 1,\qquad u\le 1/2+3ck/8+.06-\frac{67}{8k},
```
the maximum equals the largest of the stable score, $D_2$ and $D_3$.
These three scores suffice on the entire row as soon
as $ck\ge 88/75+67/(3k)$, in particular at $ck\ge4/3$. The estimates below will also give a necessary condition at every other budget. See [the limiting boundary](18-sharp.md) for the three competing obstructions and their densities.

## 1. Three ordinary rounding bounds

Assume a strict improvement. By Part IV, $`ck<\Lambda`$. Prescribe
the positive pair scores of a least-mass maximizing list as demands,
with total $B=C(k)+j$, $j\ge1$. Write $M$ for the mass at shift $c$.
At shift zero take the minimum realization $x_i$ of these demands,
of mass $Y=k+v$ and actual score $B_x\ge B$. Write
```math
E_d=\sum_i\{\sqrt d\,x_i\},\qquad D=Y^2-2B_x .
```
The graph minimum lies below the stable price at shift zero by
the no-crossing argument of [Part XIII](13-growth.md).
In fact $k\ge200$ suffices to apply its final-interval argument
directly to the fixed graph. Thus $E_1\ge1+v$ by Part I.
Also
```math
v\gt (H-1)/2,\qquad E_2\ge3/4,\qquad E_3\ge1/2 . \tag{1}
```
For clarity, $E_2\ge1/2$ follows from the transfer step in
[Part XIV A](14-line.md), Section 1, once the zero cap
is known. That step does not use the proposed bound on $M$. At $c=0$ use the chosen list itself as the ordinary realization.
The diagonal part of [Part XIII B](13-transfer.md),
Section 1, then gives $`v>(H-1)/2`$ as there.
For $`E_2<3/4`$ there is at most one exact one. Write $n$ for the
number of exact ones and $S$ for the mass below one.
Then $`S^2\le D<3(k+1)`$ and $t=\sqrt{a_2(c)/2}$ satisfies
$`t-1<.81/k`$. AM–GM on the tight-edge weights gives
```math
M\ge tY-(t-1)(n+2S)\gt t(Y-E_2/a).
```
Indeed the subtraction is below $.21$. Thus the two-value list
of numerator $P=aY-E_2$ with zero or one reciprocal according
to parity fits. Its score $\lfloor(P-1)^2/4\rfloor$ must be below
$B_x$, contradicting the second-root bound. The third-root
transfer gives the last assertion of (1).

**A half-integer lattice estimate.** We claim
```math
E_4\ge1/3 . \tag{2}
```
Otherwise write $`2x_i=b_i+e_i`$ with integral and fractional parts.
Since $`k+(H-1)/2<Y<k+1`$, $P=\sum b_i=2k+1$. Put
```math
r_{ij}=b_i b_j\bmod4,\qquad
g_{ij}=\lfloor x_i x_j\rfloor-\lfloor b_i b_j/4\rfloor,\qquad
q_{ij}=4g_{ij}-r_{ij}.
```
Then $`q_{ij}\le b_i e_j+b_j e_i+e_i e_j`$, and
```math
8B_x=P^2-4P+\sum b_i(4-b_i)+2\sum_{i\lt j}q_{ij}.
```
Two labels at most four cannot gain. The increment in their
scaled product is below two, and for remainder three the labels
must be $1,3$, with increment below $`3E_4<1`$.

Call labels at least five large. Let $P_h,X$ be their total label
and error and let $`L_0=E_4-X`$. On a mixed large-small pair
with positive $q_{ij}$, $i$ large, one has $`b_j\le3q_{ij}`$
(the case $b_j=4$ has $q_{ij}\ge4$). Thus
```math
\sum_{j\ {\rm small}}[q_{ij}]_+
\le\frac{(b_i+e_i)L_0}{1-3e_i}
\le b_iL_0+(3b_i+1)e_i/3.
```
On large-large pairs the positive parts sum to at most
$`P_hX-\sum_{\rm large} b_i e_i+X^2/2`$. Together this gives
at most $`P_h/3+1/6\le P_h/2`$ if there is a large label.

Retain a deduction of two in $\sum q_{ij}$ for every pair
of a label 2 and an odd label, even when it gains. To do this
one may charge twice the positive part at a gaining pair of
this type, since $q_{ij}\ge2$. Here the odd label $b_i$ is at
least seven, as $`5E_4<2`$ rules out five. The extra charge for
each such $i$ is at most $`(b_i+e_i)/3<b_i\le b_i(b_i-5)/2`$.
Hence the diagonal costs $`b_i(b_i-4)`$ of large labels pay for
all positive terms including this adjustment.
There is an odd label because $P$ is odd, so every label 2 has
been paid for. If $m$ labels are 1 or 3, their mutual remainders
are at least one each and their remaining contribution is at most
$3m-2C(m)\le4$. Thus $8B_x\le(P-2)^2=8C(k)+1$, impossible.

## 2. A mass penalty paid by the high diagonal

Use the tight-edge weights of the ordinary realization, with
incident sum $x_i$ at each vertex. A high means $`x_i>1`$ and
a low means $`x_i<1`$. Let $X_d$ be twice the weight on high-high
edges of demand $d$. Put
```math
s=\min(c,4/(3k)),\qquad z=\sqrt{a_4(s)/4},\quad
A=Y+k-3/2,\quad w=A(1-1/z),\quad L=n+2S+X_2/3+X_3/9.
```
AM–GM on coordinate ratios gives
```math
Y+(z-1)(Y-L)\le M\le k+1/2+3sk/8+\eta,\qquad \eta=.06-67/(8k) .
```
Indeed $z-\sqrt{a_d(s)/d}$ is at most $(z-1)/3$ and
$(z-1)/9$ for $d=2,3$ respectively, by rationalization.
Low edges can lose both endpoints. A high tight with a one has
demand at least two, so the allowance $n$ suffices for all edges
at the ones. Since $s\le1/150$, $`0\le w<1.01`$ by
```math
1-1/z=\frac{3s/4}{1-s/4+\sqrt{(1-s)(1-s/4)}} .
```
Use $z-1\ge3s/8$ to obtain
```math
Y-k-1/2\le (1-1/z)(L-1/2)+\eta/z.
```
Since $(Y-k-1/2)A=Y^2-2Y-2C(k)+3/4$ and $`A<2k`$, this gives
```math
F:=2Y+wL-D\ge2j+3/4+w/2-2k\eta . \tag{3}
```

We bound $F+\sigma Y$ from above, taking $`0<\sigma\le.23`$.
Let $\mathcal R$ be the sum of ordered ordinary fractional losses
on distinct highs and on high-low pairs. For $d=2,3,4$ write
```math
\eta_2=2-a+w/3,\qquad \eta_3=2-H+w/9,\qquad \eta_4=0 .
```
The low block contributes $S^2$ to $D$, and the ones contribute
$n(1+2E_1)$. Split the high diagonal among its incident weights,
each unit contributing the high coordinate itself. High endpoints
matched to lows are at least one. Highs matched to ones are at
least two, costing at most $\sigma n$ in addition to the ones.
High pairs with demand at least five have average coordinate
at least $`\sqrt5>2.23`$. Thus, writing $\lambda$ for edge weight,
```math
\begin{aligned}
F+\sigma Y\le{}&(1.5+w+\sigma)^2+n(1+w+2\sigma-2E_1)
-\mathcal R\\
&+\sum_{d=2}^4\ \sum_{\substack{xy=d\\\text{high edges}}}
\lambda\big(2(\eta_d+\sigma)+2\sqrt d-x-y\big).
\end{aligned} \tag{4}
```
Here the sums are over tight edges of positive weight. The first term completes the square in $S$.
The term in $n$ is nonpositive by (1) and $E_1\ge1+v$.

## 3. At least four equal square roots

Suppose $N\ge4$ entries are equal to
$`\alpha\in\{a,H,2\}`$. Use $\sigma=.12$. Put
```math
E'=E_{\alpha^2}-n\{\alpha\},\qquad
\tau_a=3/4,\quad \tau_H=1/2,\quad \tau_2=1/3 .
```
We have $\mathcal R\ge2NE'$ from the losses against the
$N$ copies of $\alpha$ alone.

Reserve $8E'$ to pay for every high edge in (4) on which
$\alpha x,\alpha y$ are not both integral. Indeed the two
normalized errors satisfy
```math
\frac{\{\alpha x\}}x+\frac{\{\alpha y\}}y
\ge \alpha\left(1-\frac{\lfloor\alpha x\rfloor
                \lfloor\alpha y\rfloor}{\alpha^2 d}\right)
\ge\frac1{\alpha d}.
```
Multiplication by $\lambda$ and summation uses at most $E'$,
by incident sums. Eight times this bound covers
$2(\eta_d+\sigma)$ in all cases except possibly $\alpha=d=2$,
where the product of floors is at most six, improving the
normalized bound to $1/2$.

For the integral edges, factor $\alpha^2d$ into integers strictly
above $\alpha$. Equal pairs at $\alpha$ use only the allowance
$\eta_{\alpha^2}+\sigma$ per unit of endpoint weight there.
The following table gives all other possibilities. The middle
column uses at most this same allowance at the $\alpha$ endpoint
if present, with no extra cost. The last column may need more.
```math
\begin{array}{c|l|l}
\alpha &\text{covered}&\text{additional charge}\\\hline
a &(a,3/a),\ (a,2a)&\\
H &(H,4/H),\ (2/H,2H)&(2/H,H)\\
2 &&(3/2,2)
\end{array}
```
For instance the charge on $(a,3/a)$ is covered since
$`3/a-2+w/9>.12`$. For $(2/H,2H)$ the charge is negative.

For $(2/H,H)$ the extra cost per unit of edge weight is at most
$`2-2/H+5w/9+\sigma<1.53`$. For $(3/2,2)$ it is
$`1/2+2w/9+\sigma<.85`$. If $T$ counts the smaller endpoints
of the corresponding value, total weight is at most $2T/H$
or $3T/2$. The ordered losses within those $T$ vertices have
not been used. They contribute $T(T-1)/3$ or $T(T-1)/4$.
Thus the respective net extra costs are below $3.5$ by
completing a square in $T$.

The endpoint allowance totals at most $2\tau_\alpha N$, since
$`\alpha(\eta_{\alpha^2}+.12)<2\tau_\alpha`$.
After subtracting $(2N-8)E'$ the combined cost with the
term in $n$ is below 9. For $\alpha=2$ this is immediate.
Otherwise for $n=0,1$ use $`E'\ge\tau_\alpha-n\{\alpha\}`$
and $`E_1\ge N\{\alpha\}`$, obtaining at most
$8\tau_\alpha+1+w+2\sigma$. For $n\ge2$ retain just two
ones and use $`4\{\alpha\}>2\tau_\alpha`$.
It follows from (4) that $`F+.12Y<7+9+3.5=19.5`$. But (3) gives $`F+.12Y>2.75+67/4=19.5`$.

## 4. At most three copies of each

Use $\sigma=.23$. The equal pairs are paid for by at most
$`3\sum_{d=2}^4\sqrt d\,(\eta_d+\sigma)<9.5`$.
An unequal pair $(a,2a)$ of product four can also use the same
allowance at its $a$ endpoint since $`4+2\sigma-3a<\eta_2+\sigma`$.

Retain the other unequal high pairs of products $d=2,3,4$.
Write $u_d=\sum\lambda/d$ on each class. We claim
```math
\mathcal R\ge
\sum_{d=2}^4 \big(u_d^2-(1+1/d)u_d\big). \tag{5}
```
For two disjoint edges $(x,d/x),(y,d/y)$ of the same class
with $x,y$ the smaller endpoints, group the four cross products
into two opposite pairs, each multiplying to $d^2$. For prime
$d$ the products $xy,d^2/(xy)$ cannot both be integers since
$`1<xy<d`$. For $d=4$ simultaneous integrality requires $xy=2$.
Integrality also of $4x/y,4y/x$ would then force $x=y$ since
$`1/2<x/y<2`$. This would give the excluded $(a,2a)$ type.

Hence on one opposite pair $A,B$ we have
$`\{A\}/A+\{B\}/B\ge1-\lfloor A\rfloor\lfloor B\rfloor/d^2 \ge1/d^2`$. Split each ordered loss into products of the two
incident weights times the normalized loss. Each ordered disjoint
edge pair contributes at least $\lambda\lambda'/d^2$.
This uses disjoint parts of the expansion for different classes.
For an edge $x,d/x$ the omitted edges meeting it have total
weight at most $x+d/x\le d+1$, proving (5).

Finally (4) and (5) imply
```math
F+.23Y\le (1.5+w+.23)^2+9.5+
\sum_{d=2}^4 \frac{(2d(\eta_d+.23)+1+1/d)^2}{4}\lt 36 .
```
The last comparison just substitutes $w=1.01$. This again
contradicts (3) since $`F+.23Y>19.5+.11k`$. This proves the theorem.

**A bound independent of the budget.** The upper estimates for
$F$ used only (1), (2), $E_1\ge1+v$ and $`0\le w<1.01`$.
Thus, for **any** strict win over the stable score and both pure
branches, in the ordinary realization,
```math
2Y+wL-D\lt \max(19.5-.12Y,36-.23Y)\quad(0\le w\lt 1.01).
```
For instance $w=0$ implies $`Y>k+1/2`$. More precisely, using
the same $s$ as above and $M=k+1/2+3sk/8+\eta'$,
```math
\eta'\gt .06+\frac{2j-18.75}{2k}.
```
Indeed $`\eta'>0`$ by the theorem, (3) holds with $\eta'$,
and $`Y>k\ge200`$. A strict win can only occur at $s=c$.

## 5. A finite bound with all three slopes

In this section $0\le\lambda=ck\le4/3$, $T=k+u$, $k\ge200$.
Put
```math
z=\sqrt{a_5(c)/5},\qquad R=T/z,\qquad w=2k(1-1/z),\qquad
(r_2,r_3,r_4)=(3/8,1/6,1/16),
```
```math
(\gamma_2,\gamma_3,\gamma_4)=(17\sqrt{10}/5-10,1/2,1/3),\qquad
p=\min\left(\sqrt5,\min_{2\le d\le4}
   \left(\sqrt d+\frac{2\gamma_d}{\sqrt d}-r_dw\right)\right).
```
The term at $d=4$ is redundant since $`w\le.8\lambda/(1-c)<1.076`$.
For $U$ in [the sharp boundary theorem](18-sharp.md) and
$`\mathcal P=\max(C(k)+P_c(u),D_2,D_3)`$, we have
```math
\boxed{\begin{aligned}
\widehat F_c(T)&\le\max\{\mathcal P,\lfloor(R^2-pR+36)/2\rfloor\},\\
u\le U(\lambda)-18/k&\ \Longrightarrow\ \widehat F_c(T)=\mathcal P .
\end{aligned}} \tag{6}
```
For $`\lambda>4/3`$ the first theorem already gives the full row.
In particular the upper bound on the earliest region of failure in
the next paper has a matching finite sufficient inequality, up to
$18/k$.

**Proof.** At a strict win over $\mathcal P$ the very same
argument as for (1) gives $`E_2\ge\gamma_2`$, since
$`\gamma_2<.752<2(a-1)`$.
This time let $`L=n+2S+\sum_{d=2}^4r_dX_d`$.
The demand multipliers give $Y\le R+(1-1/z)L$, since
```math
z-\sqrt{a_d(c)/d}\le r_d(z-1)\qquad(2\le d\le4)
```
by concavity in $1-1/d$. We have $`2<p\le\sqrt5`$ and
$`0<Y+R-p<2k`$. Put $`e_d=p-\sqrt d+r_dw`$. Thus
```math
2B+pR-R^2\le pY+wL-D=F_*.
```
As in (4) the right side is bounded by
```math
(p+w-1/2)^2+n(2p-3+w-2E_1)
-\mathcal R+\sum_{d=2}^4\sum_{xy=d}
\lambda_{xy}(2p+2r_dw-x-y).
```
The first term is below 8 and the coefficient of $n$ is negative.
For the case of at most three exact copies of each root, (5) still
applies. Charge $(a,2a)$ to its $a$ endpoint as before, using
$`2p+2r_4w-3a\le e_2`$. We get
```math
F_*\lt 8+\sum_{d=2}^4\big[6\gamma_d+
   (4\sqrt d\,\gamma_d+1+1/d)^2/4\big]\lt 36 .
```

If there are $N\ge4$ copies of a root $\alpha$, reserve $8E'$
as in Section 3. Indeed $`2e_d\le4\gamma_d/\sqrt d`$, less than
$8/(\alpha d)$ except possibly at $\alpha=d=2$, where again
the numerator of the loss bound at least doubles. For integral
products use the same table, with one change. The pair $(a,3/a)$
may now cost extra. After using $e_{\alpha^2}$ at the
$\alpha$ endpoint the only positive extra costs per unit of
edge weight are bounded as follows.
```math
\begin{array}{c|c|c|c}
 \alpha &\text{other endpoint }y&\text{extra cost at most}
 &\text{self loss }\{y^2\}\\\hline
 a &3/a & p-3/a-w/24 \lt .115&1/2\\
 H &2/H & p-2/H+7w/12 \lt 1.71&1/3\\
 2 &3/2 & p-3/2+13w/48 \lt 1.028&1/4
\end{array}
```
For $(2/H,2H)$ the total cost is nonpositive since
$`2\sqrt5+1.076/8<8/H`$.
For $m$ copies of the other endpoint, its total weight is
at most $my$. Subtracting $`m(m-1)\{y^2\}`$ bounds the net extra
cost by 4.1 in every row. The remaining endpoint allowance
$`\alpha N e_{\alpha^2}\le2N\gamma_{\alpha^2}`$ is handled
as in Section 3. The net charge, including the term in $n$,
is at most $`8\gamma_{\alpha^2}+2p-3+w<9`$ for $n\le1$.
For $n\ge2$ this follows by retaining two ones when $\alpha\ne2$,
and by $E'\ge1/3$ when $\alpha=2$. Thus $`F_*<36`$ again.

Finally $w\le.8\lambda+1.44/k$ gives
```math
U(\lambda)\le (p-1)/2+.4\lambda+.27/k.
```
Since $z\ge1+.4c$, a budget at most $k+U(\lambda)-18/k$
has $R\le k+(p-1)/2-17.7/k$, by multiplication and
$`(p-1)/2>17.7/k`$.
If $B\ge C(k)+1$, then
```math
2B+pR-R^2\ge
2+(p^2-1)/4+(17.7/k)(R+k-(p+1)/2)\gt 36
```
as $R\ge k-1$. This contradicts the strict-win bound and proves (6).
