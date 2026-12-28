# XIX F. A sharp half unit at the ordinary sixth root

Write $C(q)=q(q-1)/2$, $H=\sqrt6$, $a_b=b+(b-1)\delta$ for $b\ge1$,
$a_0=0$, $\delta=c/(1-c)$, $Z=\sqrt{a_6}$ and $z=Z/H$.
The shifted score of a product $v$ is $\lfloor(1-c)v+c\rfloor$.
Use the candidates and the functions $H_d$ of [Part II](02-transition.md).
All finite decimals denote rationals.

**Lemma.** Let $k\ge56$ be integral and $`0<c<1`$. A finite graph without isolated vertices has positive integer edge demands of sum $B\ge C(k)+1$ and a shifted realization of mass $`M\le T<k+1`$. Let $x$ minimize mass for the same demands at zero shift. Put
```math
Y=\sum_i x_i,\qquad E=\sum_i\{Hx_i\},\qquad
P=\sum_i\lfloor Hx_i\rfloor .
```
Assume $`E<1/2`$. Then $`ck<1`$. The sixth-root candidates attain at least $B$ within $T$ provided at least one of the following holds.
* $E\ge1/8$.
* $`B>H_2(\lfloor P/\sqrt3\rfloor)`$.
* $k\ge100$.

In particular the second condition holds if $`T\ge\sqrt{a_2/2}\,Y`$ and the second-root base misses $B$, because $2T/\sqrt{a_2}\ge\sqrt2Y\ge P/\sqrt3$. With the second condition the result extends down to $k=45$ by Section 5. The strict half-unit cutoff is sharp for the sixth-root family alone.

Write $`Hx_i=b_i+e_i`$, $b_i$ integral, $`0\le e_i<1`$. Denote the ordinary score by $B_x$
and the total excess over the demands by $D=B_x-B\ge0$.
The diagonal estimate of [Part I](01-stable.md) gives $`k<Y\le M`$. Put
```math
g_{ij}=6\lfloor x_ix_j\rfloor-b_ib_j,\qquad
S=12B_x-P^2+6P=\sum_i b_i(6-b_i)+2\sum_{i\lt j}g_{ij}.
```
Then $`P>2.44k`$ and, with $`A=H(k+1)-P>0`$,
```math
S-12D\gt -3.304k+20.6+4.8k A.                                      \tag{1}
```
Indeed substitute $B\ge C(k)+1$ and use $`H(k+1)+P-6>4.8k`$.

## 1. The ordinary bound and its exceptional shapes

Call labels below six low and labels above six large. Write $F$
for the total error on large labels and $`S_0,P_0`$ for the low
contributions alone. We use
```math
S\le S_0+2F(P_0-7)+1/4 .                                     \tag{2}
```
This is the ordinary product estimate with the cutoff moved to
$1/2$. Indeed pairs involving a six give zero $g$ unless the other
label $b$ exceeds twelve. In the latter case a positive $g$ is at
least six, so for the large error $e$ and the error $v$ on the six,
$g\le(b+e)v/(1-e)\le(2b+1)v$. Thus for each large label
```math
2\sum_{j:b_j=6}g_{ij}\le b_i(b_i-6-2E).
```
The slack exceeds eight for $b_i\ge8$ and exceeds sixteen for
$b_i\ge9$. On low-large and large-large pairs bound $g_{ij}$ by
$`b_i e_j+b_j e_i+e_ie_j`$. Their doubled sum is at most
$`2FP_0+2\sum_{\rm large} b_i(E-e_i)+E^2`$. Combining proves (2),
retaining all stated slack.

Among low labels only pairs $1,5$ and $2,5$ and $4,4$ can improve
on the lattice floor $`\lfloor b_i b_j/6\rfloor`$. This follows by
maximizing the product at fixed error sum below $1/2$. Their
required errors are at least $1/5,2/5,2\sqrt{18}-8$, respectively.
At most one $4,4$ improvement is possible. Two sharing an endpoint
with error $v$ require $v+2(18/(4+v)-4)\ge1/2$, and disjoint
ones cost more.

We prove $S\le33$ and describe the case $S\ge29$. Merge any two
scaled entries of product below six by addition until none remain.
The process preserves $P,E$ and cannot decrease the score.
In the merged list there is at most one label two or one, and
a one precludes labels two through four. Let $a,b,h$ count threes,
fours and fives and $i$ count twos. In (2) maximize
$`S_0+\lambda(P_0-7)`$ over the two endpoints for $\lambda=2F$.

* Without a one, before adding twelve per improving pair, this
  expression equals
  $`\displaystyle 8i+\lambda(2i-7)+(12+3\lambda)a-3a^2 +(12+4\lambda-4i)b-4b^2 +(6+5\lambda-8i-6a-4b)h-h^2 .                              \qquad\text{(3)}`$
  With no improvement take $\lambda=0,1$. For $i=0$, splitting
  into $h=0,1,\ge2$ gives at most 27 in each case by maximizing
  the separate quadratics. For $i=1$ the maxima are at most 24
  and 29 respectively, since the $h$ term is nonpositive when
  $`a+b>0`$. A seven here saves at least four in (2), since against
  the two it has $g=-2$ by $`7(2+1/2)<18`$. A larger label saves
  more. Thus $`S<29`$ in this case. With a one and no improvement
  use $S_0=5-4h-h^2$, $P_0=1+5h$, which gives the same conclusion.
* A $1,5$ improvement gives at most
  $5+8h-h^2+\lambda(5h-6)$ for $\lambda=0,.6$, hence at most
  21 and 31.4 respectively. A seven against the one has $g=-1$
  and the one has error above $.09$, so its saving against the
  product bound exceeds $2(1+7\cdot.09)$. Thus $`S<29`$ again.
* For $2,5$ add $12h$ in (3) with $i=1$, $\lambda=0,.2$.
  At $h=1$ the result is below 23. For $h\ge2$ the terms involving
  $a,b$ are nonpositive and the two bounds are $8+10h-h^2$ and
  $7+11h-h^2$, at most 33 and 37 respectively. The improving
  two has error above $.31$ since $`2.31\cdot5.19<12`$.
  A seven against this two therefore saves more than
  $`2(2+7\cdot.31)>8.25`$. An eight gives $g\le2$ and saves more
  than $2(8\cdot.31-2)$ in addition to its slack above eight.
  Hence $S\ge29$ precludes every large label.
  Now use the zero-slope bound. At $h=2$ this gives at most 24.
  For $h\ge3$ a positive $a+b$ loses at least eight, and a missing
  improvement loses twelve. Thus $S\ge29$ forces a single two
  and $3\le h\le7$ fives, all improved against the two, besides
  sixes.
* For $4,4$ add twelve in (3), with $b\ge2$ and
  $\lambda=0,.03$, since $`2\sqrt{18}-8>.485`$.
  The $h$ term is nonpositive. The $a$ term is at most $12.18$
  and the $b$ term at most $8.24-8i$. Hence $`S<33`$.

These estimates give $S\le33$ also before merging. Since
```math
S=12(B_x-H_6(P))+j(6-j),\qquad j=P\bmod6,
```
we have $`B_x\le H_6(P)+2`$. If $S\ge29$ no merge can have increased
the score. Unless $`E>.485`$, the merged list must be the $2,5$
case above and $h=8-j$.

For later use we can also undo the mergers in that case.
No split can create a zero label, which would have no scoring edge
since all labels are now at most six and $`E<1/2`$. Every split must
preserve the sum of scores against each unchanged vertex.
A split of a five or six into two positive labels loses a unit
against an unchanged five. Indeed the errors available outside
the original two total less than $.19$, too little for an
improvement against a five. The two new products divided by six
at integer labels have fractional parts summing to at least one.
This still holds after splitting the two into two ones.
Thus only that latter split is possible.

## 2. Paying for the shift

Temporarily truncate $c$ at $1/k$, preserving feasibility. Denote the truncated value by $c$ and put $\mu=ck$. Then
```math
.416\mu/k\lt z-1\lt .423\mu/k,\qquad 2-z\gt .992 .
```
These bounds follow by squaring, using $`z^2=1+5c/[6(1-c)]`$. Write $n_i$ for the original label counts and put
```math
r=n_1+2n_2,\qquad a=n_3,\qquad b=n_4,\qquad h=n_5,\qquad
W=2r+2.4a+1.6b+.4h .
```
We claim
```math
HM\ge zP+(2-z)E-(z-1)W,\qquad S+4W\lt 106.                   \tag{4}
```
For the first inequality, the ordinary minimum has nonnegative weights on tight edges summing at each vertex to $x_i$, by the multipliers in logarithmic coordinates. Apply AM–GM to the shifted-to-ordinary ratios on each such edge of demand $m$. The multiplier is at least $s_m=\sqrt{1+(1-1/m)\delta}$. For $m\ge6$ this is at least $z$. Otherwise by concavity $2(z-s_m)/(z-1)\le2(6/m-1)/5$. Charge this deficit to the smaller endpoint, whose label is at most $\lfloor\sqrt{6m}\rfloor$. For smaller-endpoint labels $1,2,3,4,5$ the respective coefficients are at most $2,2,.8,.4,.08$. After scaling by $H$ the total charge is at most $(z-1)(W+2E)$, which we subtract from $z(P+E)$.

For the second inequality let $\lambda=2F$ in (2). An improving pair of a five and an entry of label $i=1,2$ has $g=i$. If $v$ is the largest error on a five, each involved entry of label $i$ has error at least $i(1-v)/(5+v)$. Their labels sum to at most two, since $v+3(1-v)/(5+v)\ge3/5$. Thus the doubled contribution from all these pairs is at most $4h$. Use $d=4$ if such a pair occurs and $d=0$ otherwise. Let $I$ indicate a $4,4$ improvement, which cannot coexist with $d=4$.

In (2) keep the within-class losses, the losses between ones and twos, at least $2rb$ in doubled losses against fours, and $6ah$ against fives. With $t=r+b$ this gives
```math
\begin{aligned}
S+4W\le{}&.25-7\lambda+12I+(14+\lambda)t-t^2
           +(4.4+3\lambda)b-3b^2\\
         &{}+(21.6+3\lambda)a+(7.6+5\lambda+d)h
           -3a^2-6ah-h^2 .
\end{aligned}
```
Using $3a^2+6ah+h^2\ge(\sqrt3a+h)^2$, the right side is at most
```math
.25-7\lambda+12I+\frac{(14+\lambda)^2}4
+\frac{(4.4+3\lambda)^2}{12}
+\max\left\{\frac{(21.6+3\lambda)^2}{12},
                 \frac{(7.6+5\lambda+d)^2}4\right\}.
```
This expression increases with $\lambda\ge0$. For $(d,I)=(0,0),(4,0),(0,1)$ the respective upper bounds on $\lambda$ are $1,.6,.03$, giving values below $104.50,105.84,102.14$. This proves (4). When $`E<.2`$, no low pair improves and $`\lambda<.4`$. Substitution gives the stronger bound $`S+4W<96`$.

Set $w=W/k$. By (4),
```math
A\gt (z-1)(P-W)+(2-z)E\gt 1.015\mu-.423\mu w+.992E.
```
Combining with (1) gives
```math
4.87\mu+(4-2.031\mu)w+4.76E
\lt 3.304+\frac{106-20.6}{k}\le4.829.                             \tag{5}
```
Thus $`\mu<1`$, proving that no truncation was needed. If $`\mu w\ge\rho>0`$, the first two terms on the left of (5) are at least
```math
4.87\mu+4\rho/\mu-2.031\rho\ \ge\
2\sqrt{4.87\cdot4\rho}-2.031\rho .
```
For $`1/8\le E<.2`$, replace $106$ in (5) by $96$. The first two terms are then less than $`3.304+(96-20.6)/56-4.76/8<4.06`$. For $E\ge.2$, (5) already bounds them by $`4.829-4.76\cdot.2<3.88`$. At $\rho=.28$ the preceding lower bound exceeds $4.10$, so $`\mu w<.28`$ throughout $E\ge1/8$. For $`E>.485`$ the same argument at $\rho=.14$ gives $`\mu w<.14`$, since $`4.829-4.76\cdot.485<2.53`$ while the lower bound exceeds $3.01$.

Set $p=\lfloor6T/Z\rfloor$. If $E\ge1/8$, we have
```math
HM-zP\gt .992E-.423\mu w\gt 0,\qquad p\ge P.
```
The base at $p$ suffices unless $p=P$, $j=P\bmod6\ne0$ and $`B=B_x=H_6(P)+2`$, since $`H_6(P+1)-H_6(P)=\lfloor P/6\rfloor`$. In the exception, $S\ge29$ and all ordinary scores are exactly the demands.

Put $`h_*=8-j`$. The Part II star has $`h_*`$ copies of $y=a_5/Z$, two copies of $1/y$ and $`(P-5h_*-2)/6`$ copies of $Z$. Its score is $H_6(P)+2$. For $`E>.485`$,
```math
HM-zP\gt .992\cdot.485-.423\cdot.14\gt .42,
```
while the scaled cost of this star above $zP$ is $`2z(6/a_5-1)-h_*\delta/(6z)\le.4z<.41`$.

Otherwise Section 1 gives the original shape with $`h=h_*`$. If the two is unsplit, propose $2/y$ in place of the two reciprocals. Distribute its mass, or that of each reciprocal, uniformly in edge weights over the $h$ fives. Each five gives its positive remainder $y-2/(hy)$ evenly to the main vertices. There are at least $17$ of the latter by $`P>2.44k`$, so their positive equal remainders can fill the main clique. Every used product is at most the required threshold, including $2\le a_2$ for the unsplit two. In the split case each one scores one against each five, because their sum of scores is two and each score is at most one. Weighted AM–GM on the realized-to-proposed ratios proves that the star costs at most $M$.

## 3. Very small error and the extra numerator

Let $`E<1/8`$. Denote the large label sum by $P_h$.
Then $`\sum_{i<j}[g_{ij}]_+\le P_h/8`$.
Indeed there are no positive terms between labels at most six.
On a positive pair from a large $i$ to such a label $b_j$ we have
$`b_j\le5g_{ij}`$ by integrality. Thus their sum at $i$ is at most
```math
(b_i+e_i)(E-F)/(1-5e_i)
\le (b_i+e_i)(1/8-F+e_i).
```
For large-large pairs use $`\sum_{\rm large}(b_i+e_i/2)(F-e_i)`$.
The combined bound is $(P_h+F)/8$, giving the claim by integrality.

Let $N=n_6$ and $R=P-6N$. We show
```math
4R+S\le169.                                                    \tag{6}
```
In $4R+S$ the diagonal coefficient for a positive label $b\ne6$
including the positive-term allowance is
$`b(10-b+\tfrac14\mathbf1_{b>6})`$. Drop labels at least eleven
with nonpositive coefficient. On the others group residues modulo
six into $`\{1,5\},\{3\},\{2,4\}`$ with counts $u,v,w$.
Within the first group every pair loses at least one, meaning
$g_{ij}\le-1$. Indeed the opposite-residue pairs involve only
labels $1,7$ against $5$, and $`7E<1`$. Within the second group
every pair loses three.
Within the third group the loss is four for equal residues and
two for different residues. Between the first and either other
group it is at least two. In these latter tests the gap to the next
multiple is at least two and $`10E+E^2/4<2`$.
Allowing the diagonal back, the linear coefficients in the three
groups are at most $26,24,28$. Thus
```math
4R+S\le26u+24v+28w-u^2-3v^2-3w^2-4u(v+w)\le169.
```
Indeed within the third group use $4x^2+4xy+4y^2\ge3(x+y)^2$.
If $u\ge1$, the expression is at most $26t-t^2$ for $t=u+v+w$.
If $u=0$ use $28t-1.5t^2$. This proves (6).

### The room for the main clique

Put $G=P-2R-6D$. First assume $`B>H_2(\lfloor P/\sqrt3\rfloor)`$. We claim
```math
G\ge20,\qquad R/(k-1)\lt 1.12 .                                  \tag{7}
```
By $H_2(q)=\lfloor(q-1)^2/4\rfloor\ge(q^2-2q)/4$, with $`q=\lfloor P/\sqrt3\rfloor>P/\sqrt3-1`$,
```math
S-12D\ge12(H_2(q)+1)-P^2+6P\gt (6-4\sqrt3)P+21 .
```
Together with (6) this gives
```math
4R+12D\lt 148+.929P,\qquad G\gt .5355P-74 .
```
If $P\ge174$, then $`G>19`$, and $`P<2.45(k+1)`$ implies $k\ge71$. Thus $`R/(k-1)<(148+.929\cdot2.45(k+1))/(4(k-1))<1.12`$.

For $137\le P\le173$, retain the exact lower bound
```math
2G\ge8P+12H_2(q)-P^2-157 .
```
At fixed $q$ the right side decreases with $P$. Substitution of $P=\lfloor(q+1)\sqrt3\rfloor$ gives the following minima over each indicated group.

| $q$ | $79,80$ | $81$ | $82$–$84$ | $85$–$88$ | $89$–$92$ | $93$–$95$ | $96$ | $97$–$99$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Lower bound on $2G$ | 83 | 15 | 74 | 63 | 50 | 123 | 35 | 110 |

Only $P=142,168$ could give $`G<20`$, since decreasing $P$ by one in the same group of fixed $q$ increases the bound by $2P-9$. At $P=168$ we have $k\ge68$, so $S\ge6\cdot68\cdot67+12-168^2+6\cdot168=132$, impossible.

At $P=142$ we have $S-12D\ge-100$, $R\le67$ and $G\equiv-P\equiv2\pmod6$. Thus $`G<20`$ would imply $G\le14$ and $4R+S\ge156$. In the proof of (6), this forces $u\ge1$ and $10\le t=u+v+w\le16$. If $s=v+w\ge1$, the loss from $26t-t^2$ is at least $(2t-2)s-1.5s^2\ge16.5$ for $1\le s\le t-1$, too much. Thus $t=u$.

There are at most $13$ units of loss from $169$. A one loses $16$ in the linear coefficient. A seven loses $2.25$ and each mixed pair of fives and sevens loses another eight. Hence all $u$ labels are fives. Labels at least twelve have diagonal loss at least $21$. An eleven loses $8.25$ and loses two more against each five. This leaves $R=5u\equiv4\pmod6$, so $u=14$ and $R=70$, a contradiction.

If $`T\ge\sqrt{a_2/2}\,Y`$ and the third-root base also misses $B$, there is a shorter exclusion at $P=142$. Indeed
```math
3T/\sqrt{a_3}\ge(142/\sqrt2)\sqrt{(1+\delta/2)/(1+2\delta/3)}\gt 100
```
by $`\delta<1/55`$. Then $`B>H_3(100)=1617`$ forces $S\ge104$.

This proves $G\ge20$. In this range $k\le70$, and $`R/(k-1)<(2.45(k+1)-20)/(2(k-1))<1.12`$, proving (7).

### Optional branch without the second-root comparison

The construction below needs only
```math
5R\lt 6(k-1),\qquad G-\delta R\gt 18 .                              \tag{8}
```
These follow from (7) whenever the comparison holds. Otherwise $k\ge100$ by hypothesis. Use the stronger opening estimates $`P>2.444k`$ and $`H(k+1)+P-6>4.82k`$ valid in this range. By (1) with $4.82$ and (6),
```math
4R+12D\lt 3.304k+148.4-4.82kA .
```
Thus $`\delta R<(.826k+37.1)/(k-1)<1.21`$ and
```math
G-\delta R\gt .797k-72.97+(2.41k-1)A.
```
This exceeds $18$ for $k\ge115$. For $100\le k\le114$, use $`A\ge\{H(k+1)\}>.09`$. Indeed starting at $101H$ or $102H$, the fractional parts move backwards by $5-2H$ every two steps. The only wrap is between $107H$ and $109H$, and the smallest fractional part is $`107H-262>.09`$. The same bound on $A$ for $k\le102$ gives $`5R<6(k-1)`$, which holds directly from the displayed estimate for $k\ge103$.

### Distribution and splitting

Propose $Z$ at the $N$ main vertices, $a_b/Z$ at every other positive label $b$, and omit zeros. Each latter vertex has at least $N-D$ main neighbors of demand at least $b$, and at most $D$ main pairs have demand below six. In all cases (8) holds, so
```math
6(N-D)-(1+\delta)R=G-\delta R\gt 18 .
```

Distribute each proposed nonmain mass evenly on its qualifying
main edges. Every main vertex receives less than $Z$, and the
total used there is at most $(1+\delta)RZ/6$.

The remaining weights can be placed on main edges of demand at
least six. Indeed an independent set of size $q\ge1$ has at
least $N-q-(D-C(q))/q$ neighbors. The weight left at these
neighbors exceeds $qZ$ since
```math
2q+(D-C(q))/q-D\le2q-C(q)\le3 .
```
Here $D\ge C(q)$. Thus the weighted Hall condition holds on
independent sets and hence on all sets $A$ by applying it to
$A\setminus N(A)$. Symmetrize a flow in the bipartite double cover.
Every edge used has proposed product at most the demand threshold,
so weighted AM–GM again bounds $M$ below by this proposed cost.

Split $`b=6q+r>6`$ into $q$ sixes and the remainder $r$ if positive.
This does not increase the cost since $`q a_6+a_r\le a_b`$.
For labels now between one and six the canonical masses $a_i/Z$
give pair score $\lfloor ij/6\rfloor$. Indeed
```math
(1-c)\frac{a_i a_j}{a_6}+c
=\frac{ij}6+\frac{\delta(6-i)(6-j)}{6a_6},
\qquad 0\le\frac{\delta(6-i)(6-j)}{6a_6}\lt \frac16
```
since $`\delta<1/55`$.
Scores across two replacement groups therefore equal the original
lattice floors. Each large group adds $6C(q)+qr\ge b/8$ internally,
paying for every excess of the ordinary score over those floors
by the positive-term bound. This canonical list reaches $B$.

Its cost is $PZ/6-\delta w'/(6Z)$, where $w'$ sums $6-i$ on
the final labels. Since $w'\le5R$, we have
$`P-6T/Z\le 5R/(6(k-1))<1`$. Thus if $`P>p`$ this is an allowed
extra list at $p+1$. Otherwise the ordinary base suffices by
Section 1 since $`E<1/8`$. This completes the proof.

## 4. Sharpness for the sixth-root family

Take $k=205$, $c=10^{-5}$ and scaled ordinary coordinates
```math
Hx=(4.5,4,4,3,3,6^{[81]}).
```
Prescribe every ordinary score. These coordinates minimize mass.
In scaled units send $2.25$ from the first vertex to each four,
then give the remaining weights of the fours and threes evenly
to the sixes, filling their equal remainders on the clique.
All used edges are tight. Weighted AM–GM proves minimality.

Here $E=1/2$, $P=504$, $B=H_6(504)+3=C(205)+9$.
Uniform dilation by $1/\sqrt{1-c}$ realizes the demands at
mass $`T=504.5/(H\sqrt{1-c})<206`$. But
$`504.5<6T/Z<504.51`$ by squaring. At 504 the sixth-root rule
allows at most two bonus points, and at 505 it would require
$`w'>.49a_6/\delta>5\cdot505`$. Thus this family alone cannot
reach the target. No comparison with the other main values
is asserted.

## 5. Rows 45 through 55

Suppose $`45\le k\le55,\ B>H_2(\lfloor P/\sqrt3\rfloor)`$ and $`E<1/2`$. We use only the ordinary conclusion $S\le33$ of Section 1. Its proof through that estimate does not use any row restriction. We have $`P>\sqrt6 k-.5>2.435k`$, and the estimate (1) still holds since $`\sqrt6(k+1)+P-6>4.8k`$. Hence $`A<1`$, as otherwise $`S>(4.8-3.304)k+20.6>33`$. Put $P=\lfloor\sqrt6(k+1)\rfloor$, $q=\lfloor P/\sqrt3\rfloor$. Direct substitution gives
```math
S\ \ge\ 12(1+\max(C(k),H_2(q)))-P^2+6P
```
with the following lower bounds in order from row 45 through row 55.
```math
44,\ 149,\ 93,\ 204,\ 140,\ 80,\ 197,\ 129,\ 252,\ 188,\ 317 .
```
All exceed 33. This proves the required transfer in these rows as well.
