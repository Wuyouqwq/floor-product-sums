# An effective tail argument and an explicit uniform cutoff

Use the notation and the 105-value list of the
[uniform catalogue](uniform-catalogue.md). This note makes the
nonintegral rows of Sections 4–5 effective. The combined theorem in
Section 6 gives the sufficient cutoff $k\ge10^{49}$ for every
$`0<c<1`$. The proof uses the same ordinary-floor local calculations
as the catalogue, including their published search cutoffs.

## 1. Input and basic bounds

Let $S=k+u$, $`0\le u<1`$, $k\ge10^{49}$ and $`0<ck<24/7`$.
Write $\delta=c/(1-c)$, $a_j=j+(j-1)\delta$ for $j\ge1$,
$f(v)=\lfloor(1-c)v+c\rfloor$, $`Q_j=\sqrt{a_j}`$, and
$`X_j=jS/Q_j`$. We have $`\delta<4/k`$. Choose a vector of maximum
score $B$ and, subject to that, minimum sum $T\le S$. Drop zeros.

**Proposition.** Suppose that for one $`d\in\{2,3,5,6,7\}`$ there are
$n\ge(1-10^{-8})k/\sqrt d$ exact copies of $Q=Q_d$, counting all
such copies. Then the list in the uniform catalogue attains $B$.
If $ck\ge L=6-2\sqrt2$, its stable term alone suffices.

The comparison with $k$ ones gives $`k-1<T\le k+1`$. Write
$\eta=10^{-8}$ and write the following quantities for the remaining entries.
```math
V=\sum y_i\le 2\eta k,\quad t_i=Qy_i,\quad b_i=f(t_i),\quad
e_i=t_i-b_i,\quad E=\sum e_i,\quad M=dn+\sum b_i .
```
As usual $H_d(M)=(M^2-dM+r(d-r))/(2d)$, $r=M\bmod d$.
Set $\Delta=B-H_d(M)$ and $D=S^2-2B$.
Keeping the main diagonal, the losses between main entries and
the losses from these entries to the tail gives
```math
D\ge n Q^2+n(n-1)(a_d-d)+2nE.
```
The ordinary row $`H_2(\lfloor X_2\rfloor)`$ is feasible using copies
of $Q_2$ and at most one $1/Q_2$. Therefore
```math
D\le S^2(1-2/a_2)+4S/Q_2
\le k(2\sqrt2+ck/2)+20.
```
In particular,
```math
\begin{aligned}
(1-\eta)\sqrt d+(1-3\eta)ck(1-1/d)
       +\frac{2(1-\eta)E}{\sqrt d}
 &\le D/k\\
 &\le\min(3+1/k,\ 2\sqrt2+ck/2+20/k).
\end{aligned} \tag{1}
```
Since $1-1/d\ge1/2$ and $`ck<24/7`$ this implies
```math
E\le\sqrt{2d}-d/2+10^{-6}.
\tag{2}
```
Thus $E\le1.000001$, with the strict bounds $0.95,2/3,7/15,1/4$
for $d=3,5,6,7$ respectively.

Put $`g_{ij}=d f(y_i y_j)-b_i b_j`$ on tail edges. Expansion gives
```math
2d\Delta+r(d-r)=
\sum_i b_i(d-b_i)+2\sum_{i\lt j}g_{ij},\qquad
g_{ij}\le b_i e_j+b_j e_i+e_i e_j . \tag{3}
```
Consequently $2d\Delta\le E^2+(d+2E)\sum b_i$ and
$`\Delta<10^{-6}k`$ since $\sum b_i\le QV\le6\eta k$.
The exact cost gives
```math
X_d\ge M+E-\frac{c(d-1)}{d-c}\sum_i t_i \gt  M+E-10^{-6}.
\tag{4}
```
Also $`H_d(M+1)-H_d(M)=\lfloor M/d\rfloor\ge n>k/4`$.
If $`M<\lfloor X_d\rfloor`$, the ordinary integer construction at
$M+1$ would beat $B$. By (4) the only possible values are therefore
$`\lfloor X_d\rfloor,\lfloor X_d\rfloor+1`$.

## 2. Small error and the stable range

If $E\le0.01$, split a label $b=dh+r$, $`0\le r<d`$, into
$h$ copies of $Q$ and, for $`r>0`$, one $a_r/Q$. As in the
catalogue, the cost cannot increase. The new score between
two groups is $`\lfloor b_i b_j/d\rfloor`$ by the residual product
identity of Section 1 there, since $`c<4/k`$. An integer loss
$`z>0`$ on such a pair would imply
```math
z\le b_i e_j+b_j e_i+e_i e_j
```
by the gap of at least $1/d$ between $`b_i b_j/d`$ and the next
integer. No such pair has both labels at most $d$. If $`b_i\le d<b_j`$,
then $`z\le(10/9)b_j e_i`$ since $`(b_i+e_i)e_j<0.1`$.
For $`R=\sum_{b_i>d} b_i>0`$, all losses together are at most
$`(10/9)RE+RE+E^2< R/8`$. The new internal scores
$dC(h)+hr\ge b/(d+1)$ for $`b>d`$ cover them. For $R=0$ there
are no losses. The integer pruning in Section 6 of the catalogue
is exact at fixed $M$, so its retained profiles suffice.

If $ck\ge L$, (1) already forces $d=2$, $`E<0.01`$ and $`u>0.99`$.
For the last statement use $D/k\le1+2u+1/k$. The preceding split
gives a pair construction with $n'$ copies of $q=Q_2$ and $\ell$
copies of $1/q$. Set
```math
z=n'+\ell/2,\qquad X=(k+1)/q,\qquad t=c/(2(2-c)).
```
Cost implies $`z<X+t\ell`$ and the score is
$z^2-z+\ell(2-\ell)/4$. Since $z\ge n$, its excess over $C(k)$
is less than
```math
X^2-X-C(k)+\frac{(1/2+(2X-1)t)^2}{1-4t^2}.
```
The first part is at most $k(L-ck)/4\le0$. Indeed,
$1/q^2=1/2-t$, $1/\sqrt2-1/q\le t$, and $t\ge c/4$.
The last fraction is below $`1.72^2/0.999<3`$ since
$`Xc/(2-c)<1.22`$ by $`ck<24/7`$. Four copies of $Q_5$ and
$k-8$ ones attain increment 2 at $`u>0.99`$. This proves the
stable assertion for this branch.

## 3. Explicit bounds for positive error

Let $`E>0.01`$ and assume no listed construction attains $B$.
Now (4) gives $M=\lfloor X_d\rfloor$, so $\Delta\ge1$.
We prove
```math
m=\max b_i\lt 10^4,\qquad \sum_i t_i\lt 10^{10},\qquad
\#\{\text{tail entries}\}\lt 10^{11}. \tag{5}
```
Every vertex is on a positive edge, since an isolated vertex
could be deleted. Thus $`t_i\ge d/\max(a_d,m+E)`$, including
the possibility of a neighbor in the main block.
As in Section 4 of the
catalogue, nonnegative multipliers on tight edges have incident
sums equal to the actual coordinates $y_i$.

There are at most $6(m+2)$ tail entries of class $d$. Those
with $`e_i>1/(4(m+2))`$ number at most $4E(m+2)$. A remaining
entry of this class is strictly above $Q$, so every positive
tight neighbor must have $g_{ij}\ge d$. By (3),
$d\le d e_j+1/4$. By (2) at most one neighbor is possible.
The multipliers bound the number of such class-$d$ entries by
$(m+E)/d$, proving the claim.

Let $\mathcal A$ be the labels $1\le b\le d+2$ with
$d\nmid b^2$, and write $n_b$ for the tail counts. For
$b\in\mathcal A$ let $h_b$ count those with $e_i\le1/40$.
Two such entries have $g_{ij}\le-1$, by (3) and its congruence
modulo $d$. Thus
```math
0\lt E^2+\sum_b b(d+2E-b)n_b-\sum_{b\in\mathcal A}h_b(h_b-1).
```
Each $b\in\mathcal A$ contributes at most
$`21n_b-h_b(h_b-1)\le6000-n_b^2/2`$, since $`h_b\ge n_b-41`$.
The terms with $b\ge d+3$ are at most $-b^2 n_b/20$.
For squarefree $d$ the only remaining class besides $0,d$ is
label 4 when $d=2$. Write $N=n_4$ in this case and $N=0$
otherwise. Its coefficient when present is $8(E-1)\le10^{-5}$.
The class-$d$ contribution is below $100(m+2)$. Absorbing this
linear term into half of the large-class bound when $m\ge d+3$
and using $m\le9$ otherwise gives
```math
\frac12\sum_{b\in\mathcal A}n_b^2+
\frac1{40}\sum_{b\ge d+3}b^2 n_b
\lt  Z=10^6+10^{-5}N.
\tag{6}
```
For example $100(m+2)-m^2/40\le100200$.
In particular $m\le7\sqrt Z$. The total $\sum t_i$ excluding
the exceptional $N$ entries is at most $42Z$, by bounding the
large-class label sum by $40Z$, the small counts by (6), the
class-$d$ count by $6(m+2)$ and the sum of errors by (2).

If $N\ge10^9$, then $`42Z<0.043N`$. Choose a class-4 entry
with $e_i\le E/N$. No positive $g_{ij}$ occurs against another
class-4 entry with $e_j\le1/10$, by (3) and integrality.
The other partners have $`\sum t_j<0.043N+60`$. Hence the sum of
the positive parts of $`f(y_i y_j)-2b_j`$ is at most
$`2E+(E/N)(0.043N+60)/2<3`$, thus at most 2. Replacing this
entry by two copies of $Q_2$ earns two internal points and
strictly lowers cost since $`a_4>2a_2`$. This contradicts the
minimum-sum choice. Therefore $`N<10^9`$, proving the first two
bounds in (5). Positive labels are counted by their sum, and
label zero costs $`t_i\ge d/(m+E)>10^{-4}`$ out of $E$, proving
the last bound.

We also have $`E<1`$ when $d=2$. Otherwise take the smallest
integer $\ell\ge\sum t_i$ congruent to $M+1\bmod d$. Then
$`\ell<10^{11}`$ and (4) makes the construction at $M+1$ with
$\ell$ copies of $1/Q$ feasible. Its score is at least
$`H_d(M+1)-10^{22}>B`$.

## 4. Quantitative use of the ordinary local tables

Here and below the ordinary problem in $t$ coordinates uses score
$`\lfloor t_i t_j/d\rfloor`$. Since $`E<1`$, the integer parts are
$b_i$. We may append $n$ ordinary copies of $d$. The resulting
ordinary score is at least $B$ by $Q^2\ge d$. All local cutoffs
in [Section 5 of the catalogue](uniform-catalogue.md) apply by
(2) and the preceding paragraph.

Let $\varepsilon$ be the least ordinary offset for increment
at least $\Delta$ at residue $r$, with arbitrary ordinary copies of
$d$ available. We claim
```math
\varepsilon\le E\lt \varepsilon+\zeta,\qquad
\zeta=10^{-38}. \tag{7}
```
For the upper bound take an ordinary equality pattern of total
label sum $A'$ and offset $\varepsilon$ and put
$n'=(M-A')/d$. Such patterns of total $t$-sum below 100 are
listed in the cited local tables. They can be used since $n$
is large. In the shifted problem take $n'$ copies of $Q$ and
multiply the pattern in $t$ coordinates by $1+\delta$. This
meets all required demands by $(1+\delta)^2/Q^2\ge(1+\delta)/d$.
Comparing the costs after multiplication by $Q$ yields
```math
E-\varepsilon\le (n'-n)(a_d-d)+\delta(A'+\varepsilon)
\le\delta(10^{10}+100)\lt \zeta
```
by (5). This also excludes $\varepsilon=0$, so $d=7$ cannot
occur in this branch.

We now work only on the ordinary tail. First merge pairs of
product below $d$ by adding their entries until all surviving
pairs have product at least $d$. This preserves $E$ and the
sum of integer parts and cannot decrease the ordinary score.
Every merged entry is a sum of a group of original entries.
Because all original $`t_i\ge d/\max(a_d,m+E)`$, each input to a
merger is below $\max(a_d,m+E)$. Thus all group sums $T_P$
are below $3\cdot10^4$,
even before any deletions. Deletions used in the local proofs
can all be performed after these mergers, since a deletion never
creates a new low-product pair.

**Claim.** There is an ideal value $z_P$ for each group, with the
same integer part as $T_P$, such that
```math
|T_P-z_P|\le\rho=10^{-17},\qquad
\sum_P(z_P-\lfloor z_P\rfloor)=\varepsilon. \tag{8}
```
The ideal values are integers except for a small core of the
ordinary shapes in the table below. We include the details of
why the existing finite checks cover the positive slack in (7).

| $d$ | Quantitative input from the ordinary proofs | Nonintegral parts of the ideal core |
|---:|---|---|
| 2 | $`E<0.752`$ or $0.812$ for the first point, $`E<1`$ for subsequent points | $\sqrt{10}$, sometimes $4/\sqrt{10}$ |
| 3 | $`E<1/2+1/10240`$ for the first point, $`E<0.95`$ for the second | $3/2$, or $(2,3,3,6)/\sqrt2$ |
| 5 | $`E<22/84,\ 43/84`$ for the rational thresholds, $`E<1/2,\ 2/3`$ for the irrational ones | $5/4$, $5/2$ or $\sqrt{10}$ |
| 6 | A carry on $(2,5)$ is necessary below $2/5+\zeta$ | $12/5$ |

All mergers here use the ordinary floor. For $d=2$
make the deletions of even integer parts allowed by the ordinary
proof. For $d=3$ use its deletions not decreasing the quantity
$6\Delta+r(3-r)$. For $d=5$ use its deletions of class 5.
These deletions keep the required increment and preserve the
residue, except that the $d=3$ test can change residue. There
the bound $1/2$ is valid at every residue, and the second point
can occur only at residue zero. Thus the deleted entries use at
most $\zeta$ of the error. Give each of them its integer part as
ideal value. The quantitative core checks follow.

**Row 2.** The [ordinary row-2 calculation](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md)
at the displayed cutoffs, including its edge tests, gives
$h=3,4,5,6$ entries with integer part 3 and, for $h=3,4$, one
additional entry of class 1. The high products are at least 10,
except for at most one missing edge when $h=6$. The additional
entry must have product at least 4 with every high entry.
Let $R$ be the high sum and $z=\sqrt{10}$. Then $R\ge hz$
by AM-GM, using a perfect matching avoiding the missing edge
when needed. If the additional entry occurs, the total is at
least $R+4h/R$, with derivative above $1/2$ for $R\ge hz$.
Thus $R-hz\le2\zeta$. For a complete graph each excess
$x+y-2z$ is at most $2(h-1)\zeta$ by summing over pairs.
In the matching case each vertex belongs to a matched pair
with excess at most $2\zeta$. In either case
$(x-y)^2\le(x+y)^2-4z^2$ gives distance below $100\sqrt\zeta$
from $z$ for each high entry. The additional entry differs
from $4/z$ by at most $3\zeta$ by the sum and product bounds.

**Row 3.** Use the [ordinary row-3 calculation](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md)
and the [enlarged endpoint check](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md).
At the first threshold the reduction to labels at most 5 still
holds with the slack $\zeta$. In the notation of inequality (1)
of the row-3 calculation, its first check bounds
$`S_A+2C(0.95-Y)<18`$. Here $X\le0.5+\zeta-Y$,
so if $C\ge1$ the bound on $S_A+2CX$ is below $17.11$.
If $C=0$, $S_A=0$ because only labels 0 and 3 occur there and
the small error gives no positive gains. Each bracket for
$b\ge5$ is bounded by $b(4+2\zeta-b)$ using the identity after
that inequality. Thus a label at least 6 precludes the required
score. The enlarged finite check leaves only $(1,2)$ and
$(1,2,2)$ after deletions, with product at least 3 on a $(1,2)$
edge. This forces the lower label to be within $20\zeta$ of
$3/2$ and the others within $20\zeta$ of their integer parts
by the carry estimate below.

At the second threshold the full $`E<0.95`$ test leaves the
core with ideal values $q_i/\sqrt2$, $q=(2,3,3,6)$.
In the notation of that proof sum
$`t_i/(2q_i)+t_j/(2q_j)\ge1/\sqrt2`$ with weights
$1,1,2,5,5$ on $12,13,14,24,34$. The products satisfy
$`t_i t_j\ge q_iq_j/2`$ there. The weighted sum of slacks is
at most $\zeta$, so each slack is at most $\zeta$. Applying
the squared-difference estimate to $`t_i/q_i,t_j/q_j`$ on
these edges gives distance below $100\sqrt\zeta$ for each
original core entry from its indicated ideal value.

**Row 5.** The [ordinary row-5 check](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md)
for the two irrational offsets gives three or four high entries
of pairwise product at least 10 and optionally one entry of
class 2. The row-2 AM-GM argument applies, with the class-2
entry within $\zeta$ of its integer part. For the rational
offsets use the enlarged endpoint checks at $22/84,43/84$
in the cited classification. At $1/4$ one needs a carry on
$(1,4)$. At $1/2$ the patterns with three entries of class 3
belong to residues whose minimum offset is strictly smaller,
and the remaining possibilities require a carry on $(2,4)$.
Indeed in $(2,4^a)$ no other carry is possible, and in the
extra pattern $(2,4^4,7)$ absence of this carry gives at most
$`44+5<52`$. Thus the carry estimate below applies even before
excluding the extra pattern by the exact classification.

**Row 6.** For the nonzero residue and second point use
[the quadratic estimates for row 6](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md).
Their $`E<7/15`$ argument allows carries only on $(1,5)$ or
$(2,5)$. If none is on $(2,5)$, the two endpoint bounds at
$2/5$ give at most $28$ before the error-square term. Raising
the upper bound from $2/5$ to $2/5+\zeta$ changes the linear
endpoint by at most $2\zeta B_S$, where $B_S$ is the integer
sum on small labels, at most $10^{10}$ by (5). Indeed this
follows directly from the factor $2F(B_S-d-1)$ in inequality
$`(*)`$ there, with the same carry restrictions. Hence the total
is below $`28+2\zeta\,10^{10}+0.401^2<29`$, impossible.
A $(2,5)$ carry is required.

For the common **carry estimate**, write the pair as $a+x,b+y$
with errors $x,y\ge0$. Here $a+\varepsilon\le b-1/2$,
$b\le5$ and the carry requires
$(a+x)(b+y)\ge(a+\varepsilon)b$. Since $x+y\le\varepsilon+\zeta$,
```math
(a+x)(b+y)=(a+x+y)b-(b-a-x)y
\le(a+\varepsilon+\zeta)b-(1/2-\zeta)y.
```
Thus $y\le11\zeta$, $x+y\ge\varepsilon$, and the errors off
the pair sum to at most $\zeta$. The ideal values put all of
$\varepsilon$ on label $a$. This proves (8) in every case.

## 5. Projecting all children at once

We explain why (8) forces the same integer requirements as an
ordinary equality pattern, including possible reverse splits.

For a real $v\ge0$ with $v^2$ rational of denominator at most
$D_0$, any strictly larger integer $j$ satisfies
$j-v\ge1/(D_0(j+v))$, by subtracting squares. In particular,
when testing the gap to the next integer, one can use $2v+1$
in place of $j+v$. We will use this for products before dividing
by $d$.

First replace the group sums $T_P$ by $z_P$. The coordinates
and their products change by less than $10^{-12}$, by (8) and
the bound $3\cdot10^4$. Each noninteger ideal value is at most
5 with square denominator at most $5^2$. A nonintegral product
is thus at most $1.5\cdot10^5$ with square denominator at most
$5^4$. Its distance to the next integer exceeds $10^{-9}$.
An integral product has gap 1 to the next integer. Consequently
all ordinary edge scores at the ideal group values are at least
those of the actual merged entries. This gives an ordinary
equality pattern at offset $\varepsilon$, since the total
integer label sum and the required increment have been preserved.
We may now invoke the exact local classifications from Section 5
of the uniform catalogue.

Each original edge internal to a group scored zero. This follows
by induction at every merger, since the two merged sums have
product below $d$ and $Q^2\ge d$. For different groups,
```math
F_{PR}=\sum_{i\in P,\ j\in R}f(y_i y_j)
\le\lfloor T_P T_R/d\rfloor
\le\lfloor z_P z_R/d\rfloor .
```
Against the main entries the label sums agree. Therefore the
sum of all differences $`\lfloor z_P z_R/d\rfloor-F_{PR}`$
is zero, except that it may be one at $d=2$ with even $M$
and $\Delta=2$. This follows from the local tables at the
minimum offset. That exceptional ordinary shape has six
$\sqrt{10}$ entries and attains increment 3.

If $z_P$ is integral, assign each original member $i\in P$
the ideal value $`x_i=b_i`$. Then $`|t_i-x_i|\le\rho`$, since
the errors in the group sum to at most $\rho$.
If $z_P$ is nonintegral, choose a group $R$ for which
```math
z_P z_R=d m,\qquad 1\le m\le5,\qquad
1\le z_R\le5,\qquad F_{PR}=m.
```
Such a choice follows directly from the ordinary cores. For
the rational low entries use an adjacent high entry. For
$\sqrt{10}$ use another $\sqrt{10}$ and for $4/\sqrt{10}$
use $\sqrt{10}$. In the four-entry row-3 core use a weighted
edge from Section 4. For the exceptional six-entry row one can
always avoid the possible single deficient edge.

Put $`r_i=\sum_{j\in R} f(y_i y_j)`$ and
$`x_i=r_i z_P/m`$ for $i\in P$. We have $`\sum_{i\in P}r_i=m`$.
Moreover
```math
0\le t_i T_R-d r_i\le T_P T_R-dm\le12\rho
```
because the separate slacks are nonnegative and sum to the
middle upper bound. As $`t_i\le T_P<6`$, $z_R\ge1$ and
$`x_i z_R=d r_i`$, it follows that
```math
|t_i-x_i|\le18\rho\lt 2\cdot10^{-16}.
```
In particular all $x_i$ are positive by (5) and the positive-edge
lower bound. Each $x_i^2$ has denominator at most $25^2$.
Each $t_i$ is below $10^4+2$ by (5). Thus products change by
less than $5\cdot10^{-12}$ in this final projection.
A nonintegral product $`x_i x_j`$ has at least one factor at most
5, so is at most $5.1\cdot10^4$ and its square has denominator
at most $25^4$. Its gap to the next integer is greater than
$10^{-11}$. The same bound holds for single coordinates.
Hence neither ordinary labels nor ordinary edge scores can
decrease upon replacing $t_i$ by $x_i$.

Labels also cannot increase. Indeed, their sum within a group
is at most $`\lfloor\sum_{i\in P}x_i\rfloor=\lfloor z_P\rfloor`$,
which is the original label sum. The vector of all $x_i$,
with $n$ ordinary main entries appended, therefore realizes
the required ordinary score at offset exactly $\varepsilon$.

Finally apply the exact local equality classifications to this
vector before any mergers. For every pair of tail entries the
shifted requirement is at most the corresponding ordinary
score, and the labels to the main entries agree. If $x_i=d$,
the actual coordinate can be lowered to $Q$ without losing
any score, since its other ideal scores are just the labels
of its neighbors. The minimum-sum choice therefore excludes
such an extra vertex. The remaining shapes are precisely those
of Section 5 of the catalogue, with only the same possible
one-unit deficiency in the six-entry row. Its AM-GM and
multiplier comparisons now give a listed construction of cost
at most $T$. To check the small-$c$ qualification in those
comparisons, the coordinates and products in each displayed
fixed tail, including its edges to $Q$, have rational squares.
At $c=0$ all these squared quantities have denominators at most
$10^4$ and the quantities are below 20. For $`c<10^{-45}`$ their
changes are below $10^{-35}$ by the displayed formulas and
$`|a_j-j|\le 7\delta`$ for $j\le7$. Products at an integer
threshold at $c=0$ are the prescribed tight products of the
displayed construction, verified directly in Section 5 there.
All others stay in their original score intervals by the
squared-denominator gap. The triangle and derivative inequalities
in that section have strict margins already at $c=0$. This
finishes the proposition.

## 6. A combined effective theorem

**Theorem.** For every $`0<c<1`$, every integer $k\ge10^{49}$ and
every $`0\le u<1`$, the [105-value catalogue](uniform-catalogue.md)
is exact. When $ck\ge6-2\sqrt2$ one may evaluate just
$C(k)+P_c(u)$. This is a sufficient cutoff with no assertion
of minimality.

**Proof.** For $ck\ge24/7$ apply the
[explicit stabilization theorem](../maxgain/explicit-stability.md).
Otherwise apply [effective concentration](../scaling/finite-concentration.md)
with $\epsilon=10^{-11}$. Its size requirement is
$10^5\epsilon^{-4}=10^{49}$. The maximizing vector of minimum
sum meets all the comparison and multiplier assumptions there.
In the nonintegral case it has at least
$(1-5\cdot10^{-9})k/\sqrt d$ exact copies of $Q_d$,
so the proposition applies. In the integer case the outer mass
is at most $10^{-9}k$, and $k^{-2/3}\le10^{-8}/\sqrt k$.
Thus the groups allowed by the
[effective integer argument](../maxgain/integer-catalogue.md)
contain the concentration groups. That result covers every
integer case, using only the stable term for $ck\ge2$.
All the listed constructions are feasible when included by
the budget test. This proves both assertions.
