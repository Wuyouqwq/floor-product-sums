# From a tenth of the mass to the nonintegral rows

Use the [uniform catalogue](../stability/uniform-catalogue.md), including
its notation $C(k),H_d(M)$ and its ordinary local results in Section 5.
Here $a_j=j+(j-1)\delta$ for $j\ge1$, $a_0=0$, $\delta=c/(1-c)$,
$`Q_j=\sqrt{a_j}`$ and $f(v)=\lfloor(1-c)v+c\rfloor$.

**Proposition.** Let $S=k+u$, $`0\le u<1`$, $k\ge10^{12}$ and
$`0<ck<24/7`$. Choose a maximum-score vector of least mass $T\le S$,
dropping zeros. Suppose that for some $`d\in\{2,3,5,6,7\}`$ all the exact
copies of $Q=Q_d$ together have mass $nQ\ge0.1k$. The catalogue attains
the maximum $B$. For $ck\ge L=6-2\sqrt2$ its stable term alone suffices.

This handles the first alternative of [the block argument](first-anchor.md).
In the comparison with an ordinary minimum offset, only labels below
$d$ in the original tail contribute to the correction for its mass.
This avoids needing a small bound for the entire mass outside the
exact block.

## 1. Two scales and one score bound

Put $X=dS/Q$, $`\gamma=1-d/Q^2=c(d-1)/(d-c)<4/k`$. The tail consists
of all entries other than the $n$ exact copies. On it put
```math
t_i=Qy_i,\qquad b_i=f(t_i),\qquad
z_i=\begin{cases} t_i & b_i\lt d,\\ d y_i/Q & b_i\ge d,\end{cases}
\qquad e_i=z_i-b_i .
```
Then
```math
b_i\le z_i\le t_i,\qquad d f(y_i y_j)\le z_i z_j. \tag{1}
```
Indeed $f(v)\le v$ for all $v\ge0$, and
$f(v)\le(1-c)v+c\le dv/Q^2$ for $v\ge Q^2$. The second bound
applies to $t_i$ if $b_i\ge d$ and to $`y_i y_j`$ if both labels
are at least $d$. On a mixed pair $`z_i z_j=d y_i y_j`$.

Write
```math
P=\sum b_i,\quad M=dn+P,\quad E=\sum e_i,\quad
U=\sum_{b_i\lt d}z_i,\quad \beta=\gamma U .
```
The exact mass identity is
```math
M+E-\beta=dT/Q\le X . \tag{2}
```
With $`g_{ij}=d f(y_i y_j)-b_i b_j`$ on tail pairs, set
```math
\begin{aligned}
R&=2dB-M^2+dM
=\sum_i b_i(d-b_i)+2\sum_{i\lt j}g_{ij},\\
g_{ij}&\le b_i e_j+b_j e_i+e_i e_j,\\
R&\le E^2+\sum_i b_i(d+2E-b_i).
\end{aligned} \tag{3}
```

Comparison with $k$ ones gives $T\ge k-1$ and
```math
D=T^2-2B=\sum y_i^2+2\sum_{i\lt j}(y_i y_j-f(y_i y_j))\le3k+1,
```
where these sums include the exact block. Its cross losses give
$2nE\le D$, so $`E<41`$ since $`Q<2.65`$. Also $`z_i\le Q\sqrt D<5\sqrt k`$.

Two count bounds will be useful. Write $n_b$ for the tail counts and
$`\mathcal A=\{1\le b\le d+2:d\nmid b^2\}`$. For $b\in\mathcal A$
let $p_b$ count those with $e_i\le1/40$. Any two of these have
$g_{ij}\le-1$ by (3) and congruence modulo $d$, since
$`2b/40+1/40^2<1`$. Thus each such pair has loss at least
$`(1-\gamma b^2)/d>0.99/d`$, using $`y_i y_j\ge b^2/Q^2`$.
It follows that $`0.99p_b(p_b-1)\le dD`$, hence
$`n_b\le p_b+40E<6\sqrt k`$. By squarefreeness this covers
every positive label below $d$. Therefore
```math
U\le E+6\sqrt k\sum_{b=1}^{d-1}b\lt 127\sqrt k,\qquad \beta\lt 0.001. \tag{4}
```

For any $Z\ge1$ bounding all $z_i$ from above, we also have
```math
n_d\le \left(4+\frac{8}{7d}\right)EZ. \tag{5}
```
There are at most $4EZ$ entries with $`e_i>1/(4Z)`$. For any remaining
entry of class $d$ we have $`y_i>Q`$ and no tight edge to the block.
On any positive tight edge to $j$ the score exceeds $b_j$, since
$`Qy_j<y_i y_j`$ and the latter is a threshold. Thus
$`d\le g_{ij}\le d e_j+1/4`$ and $e_j\ge7/8$. There are at most
$8E/7$ such neighbors, each of mass at most $QZ/d$.
The selected class-$d$ entries have no tight edges among themselves,
so their mass is bounded by that of the neighbors by the
[tight-edge multipliers](../stable-formula.md). This proves (5).

## 2. Only two possible integer sums

Let $h=\lfloor X\rfloor-M$ and $h_+=\max(h,0)$. By (2) and (4),
$h\ge-1$ and $`E<h_++1+\beta`$. We claim
```math
R-2h_+P\lt 0.024k . \tag{6}
```
Indeed (3) bounds the left side by
$`E^2+2\beta P+\sum b_i(d+2-b_i)`$. The latter sum has at most
eight contributing classes in $\mathcal A$, with coefficient at
most 21 each, and class $d$ with coefficient $2d$. The only other
possible small class is 4 when $d=2$, with coefficient zero.
By (5) with $Z=5\sqrt k$ we have $`n_d<1100\sqrt k`$. Thus
```math
R-2h_+P
\le 41^2+0.002Q(k+1)+(8\cdot21\cdot6+14\cdot1100)\sqrt k\lt 0.024k .
```
For $h\ge1$ the available construction at $M+h=\lfloor X\rfloor$
using main entries and at most $d-1$ copies of $1/Q$ gives
$B\ge H_d(M+h)$. Hence
```math
R-2hP\ge 2hdn+h^2-dh\ge2dn-d^2/4\gt 0.2k,
```
a contradiction. Thus $h=0$ or $-1$, and (2) gives
$`E-\beta\le X-M=h+\{X\}<1`$, so $`E<1.001`$.

## 3. Small errors and the stable range

For $E\le0.01$ split each label $b=ad+r$, $`0\le r<d`$, into $a$
copies of $Q$ and, for $`r>0`$, one $a_r/Q$. This cannot increase
cost, since $`a a_d+a_r\le a_b`$ for $`b>0`$. Class zero disappears.
The cross score of two groups is $`\lfloor b_i b_j/d\rfloor`$ by
the residual identity in Section 1 of the catalogue, valid here since
$`c<4/k`$. If the old edge loses $v\ge1$ points in this replacement,
then $v\le g_{ij}$ by the integer gap. This is impossible when
both labels are at most $d$. For $`b_i\le d<b_j`$, (3) gives
$`v\le(10/9)b_j e_i`$ since $`(b_i+e_i)e_j<0.1`$.
Writing $`W=\sum_{b_i>d}b_i`$, the total loss for $`W>0`$ is at most
$`(10/9)WE+WE+E^2<W/8`$ by summing (3) on pairs with both labels above $d$.
Each $`b>d`$ gains $dC(a)+ar\ge b/(d+1)$ internally.
For $W=0$ no loss is possible. The integer pruning in Section 6 of
the catalogue is exact at fixed $M$, which is one of its two tested
values by Section 2 above. This proves the claim for small errors
when $`ck<L`$.

For completeness, the stable range also follows from these estimates.
Set $A=E-\beta$, so $`-0.001<A<1`$, and expand (2) and (3) to get
```math
D=\gamma T^2+(d+2A)T/Q-A-A^2/d-R/d. \tag{7}
```
If $ck\ge L$, using (6), $T\ge k-1$ and $Q\le\sqrt d(1+4/k)$ gives
```math
D/k\ge L(1-1/d)+(d+2A)/\sqrt d-0.024/d-10^{-8}.
```
For $d\ge3$ the right side exceeds 3.1. For $d=2$ it exceeds 2.98
and, if $`E>0.01`$, exceeds 3.0007. Thus $d=2$, $E\le0.01$ and
$`u>0.99`$ by $D\le (1+2u)k+1$.

After the split let there be $n'$ copies of $Q_2$ and $\ell$ of
$1/Q_2$. Put $w=n'+\ell/2$, $Y=(k+1)/Q_2$ and $t=c/(2(2-c))$.
Then $`w<Y+t\ell`$ and the score is $w^2-w+\ell(2-\ell)/4$.
Completing the square in $\ell$ bounds its excess over $C(k)$ by
```math
Y^2-Y-C(k)+\frac{(1/2+(2Y-1)t)^2}{1-4t^2}\lt 3 .
```
Indeed $1/Q_2^2=1/2-t$, $1/\sqrt2-1/Q_2\le t$ and $t\ge c/4$
give $Y^2-Y-C(k)\le k(L-ck)/4\le0$. The fraction is at most
$1.72^2/0.999$ since $`2Yt<1.22`$. Four $Q_5$ and $k-8$ ones
give two extra points at this $u$, as required.

## 4. Bounding the low labels without bounding the tail length

Suppose now that $`ck<L`$ and $`E>0.01`$. Then $h=0$ by (2) and (4),
so $B\ge H_d(M)$ and $R\ge0$. We claim
```math
m=\max b_i\lt 110,\qquad R\lt 13000,\qquad U\lt 1800. \tag{8}
```

Take $Z=m+2$ in (5) to obtain $n_d\le5(m+2)$. The coefficient
of class $d$ in (3) is $2dE$, so its contribution is at most
$71(m+2)$. On the exceptional class 4 when $d=2$, put $N=n_4$.
Here $`N\le Q(k+1)/4<0.36k`$, $`\gamma<2/k`$, and
```math
8(E-1)N\le8\beta N\le6U\le6n_1+7 .
```
This step avoids any bound on $N$ by an absolute constant.
For the classes in $\mathcal A$ keep the saving of at least 1
per pair counted by $p_b$ in the upper bound for $g_{ij}$.
Their coefficients in (3) are at most 21 before the possible
extra $6n_1$. We get
```math
\begin{aligned}
0\le R&\le9+71(m+2)+27\cdot40+
\sum_{b\in\mathcal A}(28p_b-p_b^2)-G,\\
G&=\sum_{b\ge d+3}b(b-d-2.002)n_b\ge0 .
\end{aligned} \tag{9}
```
Indeed $`\sum_{\mathcal A}(n_b-p_b)\le40`$ since $`E<1.001`$.
Each bracket is at most 196. For $m\ge110$ we have
$G\ge m(m-9.002)$, making the upper bound negative. Thus
$`m<110`$ and $`R<13000`$. Using $28p-p^2\le392-p^2/2$ gives
$`\sum_{\mathcal A}p_b^2<25000`$. By Cauchy–Schwarz,
```math
U\le E+6\cdot40+\sqrt{(1^2+\cdots+6^2)\,25000}\lt 1800,
```
as claimed.

Comparison at $\lfloor 2T/Q_2\rfloor$ with the row-2 construction
gives $`B\ge T^2/Q_2^2-2T/Q_2`$. Thus
```math
D\le (1-2/Q_2^2)T^2+4T/Q_2\le\gamma T^2+4T/Q_2 .
```
The quadratic terms cancel in (7), giving
```math
E\le\frac{2Q}{Q_2}-\frac d2+\beta+
\frac{Q}{2T}(A+A^2/d+R/d)
\lt \sqrt{2d}-d/2+10^{-7}. \tag{10}
```
Here $Q/Q_2\le(1+c)\sqrt{d/2}$ and $`\beta<7200/k`$.
For $d=3,5,6,7$ this is below $0.95,2/3,7/15,1/4$, respectively.

For $d=2$ we also have $`E<1`$. Otherwise take the least integer
$\ell\ge U$ congruent to $M+1$ modulo 2. The profile of $\ell$
ones in label coordinates and $(M+1-\ell)/2$ main entries is
feasible since $M+1-\gamma\ell\le M+E-\beta$.
Its score is at least $H_2(M+1)-\ell^2/4$, whereas
$B\le H_2(M)+R/4$. This is a strict improvement by
$`H_2(M+1)-H_2(M)\ge n>k/27`$, $`\ell<1802`$ and (8).

## 5. Ordinary offsets with a uniform error

Suppose the catalogue fails to attain $B$. Its empty profile at
$M=\lfloor X\rfloor$ gives at least $H_d(M)$, so
$\Delta=B-H_d(M)\ge1$. In the ordinary problem use the coordinates
$z_i$ and score $`\lfloor z_i z_j/d\rfloor`$. The integer parts are
$b_i$ since $`E<1`$. Appending $n$ ordinary entries $d$ gives at
least $B$ by (1). The ordinary local tables in Section 5 of the
catalogue apply by (10) and the strict row-2 bound.

Let $\varepsilon$ be the minimum ordinary offset for increment
at least $\Delta$ at residue $M\bmod d$, allowing arbitrary padding
by $d$. The tables supply an attaining tail of integer sum $P'$
with $`P'+\varepsilon<100`$. It can be padded to $M$ since $`n>k/27`$.
Replace its entries $x$ by $(1+\delta)x/Q$ and the padding by
copies of $Q$. All score requirements hold since
$(1+\delta)^2/Q^2\ge(1+\delta)/d$. The new mass multiplied by
$d/Q$ is $M+\varepsilon+c(P'+\varepsilon)/(d-c)$.
By minimality of $T$ and (2),
```math
0\le E-\varepsilon\le\beta+\frac{c(P'+\varepsilon)}{d-c}
\lt \zeta=10^{-8}. \tag{11}
```
In particular $`\varepsilon>0`$, excluding row 7.

Merge ordinary tail entries with product below $d$ by addition
until no such pair remains. This preserves the sum of integer parts
and $E$, and cannot lower the ordinary score. Each resulting group
$P_0$ has sum $`T_{P_0}<222`$. Indeed each original $`z_i<111`$, and
$z_i\ge d/111$ by (1) and the existence of a positive edge, allowing
the block as a neighbor. Thus both inputs of every merger are below
111.

We show that every group has an ideal value $`v_{P_0}`$ with
```math
\lfloor v_{P_0}\rfloor=\lfloor T_{P_0}\rfloor,\qquad
|T_{P_0}-v_{P_0}|\le\rho=11\zeta,\qquad
\sum_{P_0}\{v_{P_0}\}=\varepsilon. \tag{12}
```
Use the ordinary checks detailed in
[the effective tail proof, Section 4](../stability/quantitative-tails.md).
Here are the cutoff and error details for the larger $\zeta$.
Deletions in those checks may follow all mergers, since deleting
an entry creates no new pair. They preserve the required increment
and residue except for the row-3 test, which preserves the lower
bound on $6\Delta+r(3-r)$, $r=M\bmod3$. In that test the first
offset is at least $1/2$ in every residue and the second point
requires residue zero. Thus in all cases the deleted entries use
at most $\zeta$ in fractional parts. Give each its integer part
as ideal value.

**Rows 2 and 5 with $\sqrt{10}$.** The ordinary row-2 checks at
$0.752,0.812$ for the first points and 1 for the others still apply.
For row 5 the irrational offsets are below $1/2,2/3$, respectively,
even after adding $\zeta$. The checks give $a=3,4,5,6$ high entries
in row 2 and $a=3,4$ in row 5, pairwise products at least 10,
with at most one missing edge when $a=6$. In row 2 with $a=3,4$
an additional entry has product at least 4 with each high entry.
In row 5 there can be an additional entry of class 2.

Put $v=\sqrt{10}$ and let $H$ be the high sum. Then $H\ge av$
by AM-GM on all pairs or a perfect matching avoiding the missing
edge. With the additional low entry in row 2, the combined sum is
at least $H+4a/H$, of derivative above $1/2$ for $H\ge av$.
Hence $0\le H-av\le2\zeta$ in all cases. The additional entries
differ from $4/v$ or 2 by at most $2\zeta$. For the high entries
write their deviations from $v$ as $w_i$. On each required edge
$`w_i+w_j\ge0`$. In a complete graph at most one deviation is
negative, say $-s$, forcing total deviation at least $(a-2)s$.
With six vertices at most two are negative, and a most negative
deviation $-s$ has at least four neighbors of deviation at least
$s$, forcing total deviation at least $2s$. In either case the
sum of negative magnitudes is at most $2\zeta$ and
$`|w_i|\le4\zeta`$.

**Row 3 at its second point.** The $0.95$ check gives the four
entries with ideal values $q_i/\sqrt2$, $q=(2,3,3,6)$.
Writing their actual group sums as $T_i$, the slacks
$`s_{ij}=T_i/(2q_i)+T_j/(2q_j)-1/\sqrt2`$ are nonnegative on
$12,13,14,24,34$. With weights $1,1,2,5,5$ their sum is at most
$\zeta$. Every vertex lies in triangle 124 or 134, so
$`T_i/q_i-1/\sqrt2=s_{ij}+s_{ik}-s_{jk}`$ has magnitude at most
$\zeta$. This gives error at most $6\zeta$.

**The rational offsets.** In the following table a required carry
means that entries of labels $a,b$ have product at least
$(a+\varepsilon)b$.

| $d$ | $\varepsilon$ | $(a,b)$ |
|---:|---:|---:|
| 3 | $1/2$ | $(1,2)$ |
| 5 | $1/4$ | $(1,4)$ |
| 5 | $1/2$ | $(2,4)$ |
| 6 | $2/5$ | $(2,5)$ |

For row 3 the enlarged check uses $1/2+1/10240$. The prior
restriction to labels at most 5 remains valid. In inequality (1)
of the ordinary row-3 proof the small part $S_A+2CX$ is below
$17.11$ if $C\ge1$, by its first check and
$X\le1/2+\zeta-Y$. For $C=0$ it is zero. Each large bracket
is bounded by $b(4+2\zeta-b)$, so any label at least 6 would
preclude the target 6. The enlarged check then leaves $(1,2)$
and $(1,2,2)$, with the required carry by merging.

For row 5 the enlarged checks use $22/84$ and $43/84$.
At the first offset $(1,4^a)$ needs the stated carry.
At the second, patterns with three labels 3 have a smaller minimum
offset in their residues. The remaining $(2,4^a)$ need a $(2,4)$
carry, and without such a carry the extra $(2,4^4,7)$ scores
at most $`44+5<52`$.

For row 6, without a $(2,5)$ carry use the two ordinary quadratic
bounds at $2/5$ for no carry or only $(1,5)$ carries. These are the
only other possibilities below $7/15$. In the notation of inequality
$`(*)`$ there, the integer sum $B_S$ on small labels after merging is
at most $U$, since all their constituents have labels below $d$.
Increasing the endpoint from $2/5$ by $\zeta$ raises the linear
bound by at most $2\zeta B_S$. Thus the total bound is
$`28+2\zeta\cdot1800+0.401^2<29`$, which is insufficient.

For any of these carries write the actual pair as $a+x,b+y$.
Since $x+y\le\varepsilon+\zeta$ and $b-a-\varepsilon\ge1/2$,
```math
(a+\varepsilon)b\le (a+x+y)b-(b-a-x)y
\le(a+\varepsilon+\zeta)b-(1/2-\zeta)y .
```
Hence $y\le11\zeta$ and $x+y\ge\varepsilon$. All errors off
the pair sum to at most $\zeta$. Give the first label ideal value
$a+\varepsilon$ and all others their integer parts. This proves (12).

## 6. Projecting the groups and their members

For any nonnegative $w$ with $w^2$ rational of denominator at most
$D_0$, the gap to the next strictly larger integer is at least
$1/(D_0(2w+1))$ by subtraction of squares. We use this before
dividing products by $d$.

First replace the group sums by their ideal values from (12).
Every noninteger ideal value is below 5. Products of two integer
ideals have gap 1, much larger than the error $445\rho$.
If one ideal is integral and one nonintegral, their product is below
1110 and the error is at most $228\rho$. For a rational product
the gap is at least $1/5$ by the list in Section 5 above. For
an irrational one its square has denominator at most 5, so the gap
is at least $`1/(5\cdot2221)>228\rho`$. With two noninteger ideals
the squared denominator is at most $25^2$ and the gap at least
$`1/(625\cdot51)>11\rho`$, again enough. Thus no ordinary group
score decreases.

The resulting pattern realizes the required ordinary increment at
offset exactly $\varepsilon$. By the local equality classifications
it consists of the listed ordinary shapes in Section 5 of the
catalogue, possibly with extra copies of $d$. In particular every
ideal group is at most 6. Every original shifted edge internal to
a group had score zero by (1) and the mergers. For distinct groups
$I,J$ write
```math
F_{IJ}=\sum_{i\in I,j\in J} f(y_i y_j)
\le\lfloor T_I T_J/d\rfloor\le\lfloor v_I v_J/d\rfloor .
```
The labels to the main block add up exactly as before. Therefore
all these group inequalities preserve the required scores, with at
most one unit missing on one edge when $d=2$, $M$ is even and
$\Delta=2$. Indeed only then does the ordinary minimum offset also
allow a larger increment, from six copies of $\sqrt{10}$.

For an integral $v_I$ assign its members $`x_i=b_i`$, with
$`|z_i-x_i|\le\rho`$ by summing their errors. For each nonintegral
$v_I$ choose $J$ with
```math
v_I v_J=d m_0,\qquad F_{IJ}=m_0,\qquad v_J\ge1 .
```
For the rational lows use a high partner. For $\sqrt{10}$ use
another $\sqrt{10}$, avoiding the possible deficient edge, and
for $4/\sqrt{10}$ use $\sqrt{10}$. In the four-entry row-3 shape
use the first entry as partner for the last three, and a middle
entry as partner for the first. For $i\in I$ put
```math
r_i=\sum_{j\in J}f(y_i y_j),\qquad x_i=r_i v_I/m_0.
```
Then $`\sum_{i\in I}x_i=v_I`$ and $`z_i T_J\ge x_i v_J`$ by (1).
Summing the same inequality over the other members gives
```math
x_i v_J/T_J\le z_i\le T_I-(v_I-x_i)v_J/T_J .
```
Since $`v_I<5`$ and $T_J\ge1-\rho$, this yields $`|z_i-x_i|\le7\rho`$.

All children are positive since $z_i\ge d/111$. The rational
lows can only remain intact or split into halves $5/4,6/5$ from
$5/2,12/5$. In the exceptional four-entry row-3 shape only the
last entry allows a half, $3/\sqrt2$. The other nonintegral
children are integer multiples of $\sqrt{10}/5$ in row 2 or
$\sqrt{10}/2$ in row 5. Thus every $x_i^2$
has denominator at most 25. Since $x_i\le6$, the coordinate
and product errors are below $10^{-5}$, while the gap to a
strictly larger integer is at least $`1/(625\cdot73)>10^{-5}`$.
No ordinary edge score or label decreases under this projection.
No label increases either, since their sum on each group is at
most $\lfloor v_I\rfloor$, the original label sum there.

We can now use the ordinary equality classifications on the entire
projected vector before merging. The shifted scores are bounded
edge by edge by the corresponding ordinary ones, with at most
the single deficiency described above. Indeed the projected label sum
is still $M$ after including the block, and its fractional sum is
$\varepsilon$ since each group sums to $v_I$. No tail member has $x_i=d$.
Otherwise its label would be $d$, its actual coordinate strictly
above $Q$, and its projected scores against all other tail entries
just their labels. Lowering its coordinate to $Q$ would preserve
all requirements and contradict minimality.

## 7. Returning to the shifted constructions

The AM-GM and multiplier comparisons in Section 5 of the
[uniform catalogue](../stability/uniform-catalogue.md) now apply
to precisely these requirements. We record the size checks for
this cutoff. In the two rows with high entries of ideal value
$\sqrt{10}$ the shifted high products equal $a_5$ or $a_2$.
In row 2 the low-high product equals $a_2$, and in row 5 the
extra label 2 meets $Q_5$ at $a_2$. In the exceptional row-3
construction the three required products are $`1,a_2,a_3`$.
In the rational rows $`Qh_d=a_{d-1}`$ and $`l_d h_d=1`$.
These account for the products at integer thresholds at $c=0$.
The remaining products, including those against $Q$, are at
distance greater than $0.1$ from the nearest integer at $c=0$
by direct substitution. Each product is a monomial in the $a_j$
with sum of absolute exponents at most 4, so its relative change
is below $`(1+\delta)^4-1<2\cdot10^{-11}`$. Thresholds up to 7
move by less than $3\cdot10^{-11}$.

The triangle inequalities for the exceptional row-3 minimum have
slack at least $\sqrt{2/3}$ at zero. The derivative tests for the
rational rows use $`a h_d^2>1`$ or $`a h_d^2>a_2`$ with slack at
least $1/3$ at zero, where $a$ counts the highs. All these
inequalities persist by the same monomial bound. A single
two-unit low may be replaced by two unit lows since $`a_2>2`$.
The two dominated multiplicities in rows 3 and 5 can be replaced
as in that section since $`n>k/27`$. Thus a listed fixed tail with
the necessary main entries costs at most $T$ and attains $B$,
contradicting the assumed failure. This proves the proposition.
