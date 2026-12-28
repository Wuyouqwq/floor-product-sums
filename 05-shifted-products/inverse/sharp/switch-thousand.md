# One-way crossings from row 1000

Use the notation, fixed-tail cells and tests of
[seven rows](../seven-rows.md). Work in normalized units with
```math
k\ge1000,\qquad M=C(k)+j,\quad 1\le j\le k,\qquad
0\lt \lambda=kc\le1.91 .
```

**Proposition.** Within the stable offers, the 28 fixed tails with
arbitrary main multiplicities and all integer partitions in rows
$2,3,5,6,7$, one analytic price $T_d$ per label suffices for the
global minimum. Use the first qualifying index and first successful
test in each row exactly as in seven rows. Keep all labels at the
least price and all longest qualifying partitions at a winning
integer test. This retains **every global tie**, including lists
scoring more than the target. Row 4 is used only for $j=1,2$.

With a dot denoting differentiation in $\lambda$, these prices obey
```math
\boxed{\quad d\gt h,\quad T_d\le T_h
           \quad\Longrightarrow\quad
           \dot T_d-\dot T_h\gt 0.00006 .\quad}                 \tag{1}
```
Thus two labels can tie at most once and the higher label loses
as $\lambda$ increases past the tie. The winning labels on successive
open intervals strictly decrease, even allowing simultaneous crossings.
There is no exception to the first-index rule for global winners.
Unconditional ordering of the derivatives, even for two affordable
prices, fails at $k=1066$.

These comparisons need no assumption on optimizers outside the table.
Given coverage of all optimizers by the indicated lists, the rule
classifies all of them. For the price alone, coverage of one minimizer
suffices. The larger shifts are covered by the
[moving-boundary theorem](../nearcritical/line-ties.md).

## 1. Bounds for the integer and fixed tests

Let $Q_d=\sqrt{(d-c)/(1-c)}$, $`g_d=Q_d/\sqrt d`$, and write a price
at index $p$ as
```math
T_d=g_d Z_d,\qquad Z_d=(p+e_d(c))/\sqrt d,\qquad
u_d=-e'_d(c)/\sqrt d ,
```
with a prime denoting differentiation in $c$.
For an integer partition of length $n$, $W=dn-p$ and
```math
e_d=-D=-cW/(d-c),\qquad u_d=\frac{W}{d^{3/2}(1-c/d)^2}.
```
For a fixed tail $e_d$ is its offset in row units as in
[the row 10000 comparison](switch-small.md), §2. The stable
price $T_1$ uses $T,V$ of the stable table for gains one and two
and $k+1$ otherwise. Indeed $c\le0.00191$ lies below both stable
switches. Put $g_1=1$, $`u_1=-T'_1`$, so $`|u_1|<4`$.

For the five integer rows use the two-index proof in
[one table](one-table.md), §2. The scores are unchanged throughout
our range, and at fixed index the longest qualifying words are
precisely the cheapest ones. With $p_d$ the first index for which
$`H_d(p_d)\ge M`$, only $`p_d-1,p_d`$ are needed for global winners.
The estimates of [the earlier comparison](switch-small.md), §1, give
```math
\begin{aligned}
P&=\sqrt d(k+1)+d+1\ge p_d,\\
W&\le (d-1)U,\qquad U(U-d)\le p(p-d)-2dM+6d,\\
W&\le W_*=(d-1)(d+\sqrt{2P+6d})\qquad (p\le p_d),
\end{aligned}                                               \tag{2}
```
where $U=p-d\lfloor(p-n)/(d-1)\rfloor$ for a longest partition.
In particular the following strict bounds follow by substitution
of $`W_*`$, $k=1000$, $c=1.91/k$, since $`W_*/k`$ decreases.

| $d$ | $D$ | $`g_d u_d/k`$ |
|---:|---:|---:|
| 2 | 0.053 | 0.0197 |
| 3 | 0.080 | 0.0240 |
| 5 | 0.111 | 0.0259 |
| 6 | 0.122 | 0.0261 |
| 7 | 0.132 | 0.0261 |

For clarity, the two-index reduction also works for a row considered
in isolation. Any competitor with the baseline at $p_d$ satisfies
$p(1-c)\le p_d$, so $`p<p_d+6`$. For $`p>p_d`$, use
$`U(U-d)<14P+36+6d`$ in (2), giving $`D<0.4`$ and excluding this
competitor. For integer partitions below $p_d-1$ use the score
bound $H_d(p)+3$ and the increments of $H_d$.

The fixed scores persist by the same monomial test as in
switch-small. Products at integral thresholds when $c=0$ remain
exactly at their corresponding thresholds. Other products are more than $0.1$
from the integers, their relative change is below
$`(1-0.00191)^{-4}-1<0.008`$, and thresholds through eight move by
less than $0.014$. The fixed bonuses never exceed three.

We record tighter offset derivatives. Write
$R_2=2\sqrt{(5-c)/(2-c)}$, $R_5=5\sqrt{(2-c)/(5-c)}$.
Up to the constant label sum the offsets of $`A_s,E_{s,t}`$ are
$`sR_2+[s\le4]4/R_2`$ and $sR_5+5t(2-c)/(5-c)$.
For $`B_s,D_s`$ the derivative is
```math
-\frac{sd}{(d-c)^2}-\frac{m d(d-2)}{(d-1-c)^2},
\qquad m=1,2 \text{ respectively}.
```
For $G$, differentiate $`3\sqrt{a_2}/a_3+6/\sqrt{a_2}+3\sqrt{a_2}`$
with $`a_i=Q_i^2`$. These formulas give
```math
|e'_d|\lt 4,\qquad |g_d u_d|\lt 3
```
for all fixed tails, with $u_d\ge0$ for $d\ge4$.
In row 5 the two tails $E_{4,t}$ have $`u_5>0.84`$, since
$`-4R'_5/\sqrt5\ge 30/(\sqrt5\sqrt2\,5^{3/2})>0.84`$.

The offsets move by less than $0.00764$ from the values in
§2 of that comparison. They stay in $(0,1)$ and in the same strict cell
order. No fixed tail can beat an integer test at its own index or
come from below $p_d-1$. The row 4 test is unchanged since
$H_4(2k+1)=C(k)$ and the four tails have bonuses one or two.
If one allows integer partitions in row 4 as well, the same
exclusion as in §2 there applies with $`Q_4<2.002`$.

## 2. Intercepts and the first index

For each branch still under consideration put
```math
L=\sqrt{2M},\qquad x_d=(p-d/2)/\sqrt d-L .
```
Then $`k-1/2<L<k+1/2`$. The bonus bound $M\le H_d(p)+3$ and
$`H_d(p_d-1)<M`$ give
```math
-0.0031\lt x_d\lt 1/\sqrt d+d/(8L).
```
Indeed $(p-d/2)^2\ge d(L^2-6)$ and at the earlier index
$`x_d<\sqrt{L^2+d/4}-L<d/(8L)`$. This latter bound holds for all
fixed branches, including row 4. Since
```math
Z_d=L+\sqrt d/2+x_d+e_d/\sqrt d ,
```
we obtain $`Z_d>k`$ and $`T_d<k+4`$. For the upper bound use
$`x_d+e_d/\sqrt d<0.709`$ and $`1\le g_d<1+0.96/k`$.
Write
```math
\gamma_d=\frac{d-1}{2(1-c)(d-c)},\qquad
T'_d=\gamma_d T_d-g_d u_d .                                 \tag{3}
```
In particular $`\dot T_d>(d-1)/(2d)-0.0261`$ for $`d>1`$.

Any earlier integer test beats the next index by §1. An earlier
fixed tail in row 3 has offset below $0.900+0.00764$, leaving
more than $0.080$ before the next index. In rows 5 and 6 use
$0.650+0.00764$ and the displacement bounds in §1.
In row 2 the same comparison works except for $A_6$, since the
other offsets at zero are below $0.915$.

For $A_6$, if $\lambda\le0.5$ the offset is below
$0.97367+0.002$, and the next displacement is below
$0.053\cdot0.5/1.91$. If $\lambda\ge0.5$, the very existence of
the earlier test means that the later price starts at
```math
p_2/\sqrt2\gt  k+(\sqrt2-1)/2+1/\sqrt2-0.0031\gt k+0.91 .
```
By (3) its slope exceeds $0.22$ in $\lambda$, so it is already
above $k+1$. These strict comparisons establish the first-index rule
for all global ties. Its analytic representatives, using the longest
lengths, extend to zero.

## 3. Slope separation when the higher price is competitive

Suppose $`d>h`$ and $`T_d\le T_h`$. Put
$\delta=(d-h)/(2dh)$ and $t=\sqrt{k/1000}\ge1$.
Since $`\gamma_d-\gamma_h=(d-h)/[2(d-c)(h-c)]\ge\delta`$ and
$`\gamma_d<0.431`$, we have
```math
T'_d-T'_h\ge
\delta k-0.431(T_h-T_d)-g_d u_d+g_h u_h .                   \tag{4}
```
The required gap in this variable is $0.00006k$.
The bound $`T_h-T_d<4`$ suffices in the following cases.

* If $h\le3$, use $\delta\ge1/24$, $`g_hu_h\ge-4`$,
  $`g_du_d<0.0261k`$.
* If $h\ge4$ and $d-h\ge2$, use $\delta\ge1/35$,
  $`g_hu_h\ge0`$ and the same bound for $`g_du_d`$.
* If $h\ge4$ and $d$ is fixed-tail, use $\delta\ge1/84$,
  $`g_hu_h\ge0`$ and $`g_du_d<3`$.

It remains that $`d=h+1\in\{5,6,7\}`$ with an integer test at $d$.
By (2), completing the square in $U$ gives
```math
u_d\le\frac{d-1}{d(1-c/d)^2}
      \left(\frac{\sqrt d}{2}+\sqrt{2Lx_d+x_d^2+6}\right).
                                                              \tag{5}
```

### The lower label also uses an integer test

Here $h=5,6$. Since $`Z_d\le Z_h`$ and
$`D_d/\sqrt d=c(1-c/d)u_d<0.05`$, we have
```math
x_h\ge x_d+(\sqrt d-\sqrt h)/2-0.05\gt x_d+0.048 .
```
In particular $`x_h>0`$. Put $A=\sqrt{2Lx_h}$, so $`A<30t`$
by §2, and $`2Lx_d+x_d^2+6<A^2`$.

There is a lower bound on the length in row $h$ as well.
Use only labels $h$ and $1$ at its index $p$. The number $l$
of unit labels must satisfy
```math
l\equiv p\pmod h,\qquad
(l-h/2)^2\le h(2Lx_h+x_h^2).
```
Taking the largest such integer gives $`l>\sqrt h A-h/2`$.
Here the radius exceeds $h/2$ and the upper endpoint is below
$p$, by $`x_h>0.044`$ and the bounds in §2. The actual longest
choice therefore has $u_h\ge (h-1)(A-\sqrt h/2)/h$.
Combining with (5) yields
```math
g_d u_d-g_h u_h
\le1.003\,\frac{d-1}d(A+\sqrt d/2)
      -\frac{h-1}h(A-\sqrt h/2)\lt 4t .
```
Now (4) proves the required gap.

### The lower label uses a fixed tail

Since $u_h\ge0$ and
```math
g_h/g_d=\sqrt{(1-c/h)/(1-c/d)}\le1-\delta c ,
```
we have $`Z_d\le (1-\delta c)Z_h(0)`$. Using $`Z_h(0)>k`$ gives
```math
x_d\le\sigma+c(u_d-\delta k),\qquad
\sigma\ge\frac h{8L}+\frac{e_h(0)}{\sqrt h}
                      -\frac{\sqrt d-\sqrt h}2 .            \tag{6}
```
The table gives admissible $\sigma$ and strict bounds $`u_d<mt`$.

| $d$ | Lower tail | $\sigma$ | $m$ | $\Phi(m)$ below |
|---:|---|---:|---:|---:|
| 5 | Row 4 | 0.216 | 18 | 17.67 |
| 6 | Row 5 except $`E_{4,0},E_{4,1}`$ | 0.118 | 15 | 14.01 |
| 6 | $`E_{4,0},E_{4,1}`$ | 0.1843 | 17.3 | 17.23 |
| 7 | Row 6 | 0.066 | 11.3 | 11.22 |

To check the bounds set $v=u_d/t$,
$y=\sigma+1.91(v/1000-\delta)_+$. Then $x_d\le y$ by (6).
Using $`L<1001t^2`$ in (5) gives
```math
v\le\Phi(v):=
\frac{d-1}{d(1-0.00191/d)^2}
\left(\frac{\sqrt d}{2}+\sqrt{2002y+y^2+6}\right).
```
Indeed the expression under the original square root is increasing
in $x_d$, and $y$ is positive. The right side has slope at most
$0.15$ on both pieces, since for $y\ge0.066$ the derivative
$(1001+y)/\sqrt{2002y+y^2+6}$ decreases.
The last column follows by substitution. Thus $v\ge m$ would
give $`v>\Phi(v)`$.

The smaller gap between the prices is useful here. By (6) and
the intercept bounds used to derive it,
```math
T_h-T_d\le g_h(Z_h-Z_d)
\lt 1.001(\sigma+0.0031+0.05)\lt 0.27 .
```
Consequently (4) gives
```math
T'_d-T'_h\gt 1000\delta t^2-0.117-1.001mt+
              0.84\,\mathbf1_{\{h=5,\ E_{4,0}\text{ or }E_{4,1}\}} .
```
After division by $t^2$ the right side increases from $t=1$.
The smallest initial value is $`1000/60-0.117-1.001\cdot17.3+0.84 >0.072`$. This completes (1).

## 4. Consequences and limits of the comparisons

At any zero of $`T_d-T_h`$ with $`d>h`$, (1) makes the crossing
strictly upward. This excludes a second zero. Once a lower label
wins, no higher label can win at a larger parameter. This argument
also handles a tie of three or more labels.

At $\lambda=1.91$ the moving-boundary theorem already leaves
only stable and reciprocal winners in the original problem.
The reciprocal price there, when relevant, uses the first
integer index in row 2 by §1 of that theorem. It continues with
the same counts up to $kc=6-2\sqrt2$, where the stable price
alone suffices. The reciprocal derivative exceeds $0.22k$ in $c$
throughout this continuation by (2)–(3), using $`c<0.0032`$
in the row-2 bound. The stable formulas have derivatives below
four there. Thus the continuation preserves the order of the
main labels.

Two examples clarify why the comparisons use price information.

**An isolated row can change its cheapest index.** At $k=1001$,
$M=500559=C(k)+59$, row 2 has $p_2-1=1416$ and
$H_2(1416)=M-3$. This index selects $A_6$.
At $p_2=1417$ the largest qualifying $l$ is 53.
In row units the earlier price minus the later price is
```math
12\sqrt{(5-c)/(2-c)}-19+\frac{53c}{2-c}.
```
It is negative at zero and positive at $c=1.8/1001$.
At a crossing the later price is above $k+1$ by §2.

**The derivatives can be reversed away from crossings.**
Take $k=1066$, $M=567676=C(k)+31$. In row 6,
$H_6(2613)=M-1$. At index 2613 the only qualifying short words
of the [integer menu](../stability/uniform-catalogue.md) are
$234$ and $23334$, both with $l=0$. For a direct check, for each
word first try $l=(2613-\sum I)\bmod6$ in the seven-row quadratic,
which decreases at each further step of six. These two words give
$W=9,15$, so the winning length has $W=15$.
In row 7, $H_7(2822)=567424$ and $H_7(2823)=567827$.
At 2823 one can take 397 sevens and 44 ones, scoring 567710,
so $W\ge264$. Hence the right derivatives in $c$ at zero satisfy
```math
T'_7(0)\le\frac{3\cdot2823/7-264/7}{\sqrt7}
\lt 443.03\lt 443.45\lt
\frac{5\cdot2613/12-15/6}{\sqrt6}=T'_6(0).
```
Yet $`2613/\sqrt6<2823/\sqrt7<1067`$. By continuity both prices
remain affordable with the same reversed slope order for sufficiently
small positive shifts. The higher label is more expensive there.
