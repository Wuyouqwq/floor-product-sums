# XIX B. Two full units of error at the second root

Write $C(k)=k(k-1)/2$, $a_j=(j-c)/(1-c)$, $a=\sqrt2$,
$r=\sqrt{a_2}$, $t=r/a$, $Z=\sqrt{a_5}$ and
$I(q)=\lfloor(q-1)^2/4\rfloor$. All finite decimals denote rationals.

**Lemma.** Suppose $k\ge45$, $`0<ck\le1.91`$. Fix a graph of positive
integer demands of sum $`B>C(k)`$, without isolated vertices. Let its
shifted realization cost $`M\le T<k+1`$, and let $x_i$ be a minimum
ordinary realization, of cost $`Y>k`$. Suppose that none of these lists
reaches $B$ at budget $T$.

* Lists using only $r,1/r$.
* With $p_0=\lfloor2T/r\rfloor$, take $(p_0-3q-l)/2$ copies of $r$,
  $q$ copies of $Z$ and $l$ copies of $a_2/Z$. Use $(q,l)=(3,1),(6,0)$
  for even $p_0$ and $(5,0),(4,1)$ for odd $p_0$.
* The first stable jump in row $50$, the ordinary third-root base
  in rows $45,57,74$ and the fifth-root base in row $91$. Here the
  base for $d=3,5$ at any integer numerator $q\le dT/\sqrt{a_d}$
  scores $H_d(q)=d\binom{\lfloor q/d\rfloor}2+\lfloor q/d\rfloor(q\bmod d)$.
  Its price is at most $q\sqrt{a_d}/d$, by using $\lfloor q/d\rfloor$
  main entries and $`a_j/\sqrt{a_d}`$ in residue $`j>0`$. This score is
  nondecreasing in $q$, so the usual largest numerator suffices.

Then $`E=\sum_i\{ax_i\}\ge1/2`$ implies $E\ge2$. The proof uses only
the existing candidates and does not assume $M\ge tY$.

## 1. Weights and prices

Suppose $`1/2\le E<2`$. Write $`T_i=ax_i=b_i+e_i`$ using the integer and
fractional parts, $`P=\sum b_i=aY-E>ak-2`$, $`m=\#\{i:b_i\text{ odd}\}`$,
$h=\max b_i$. Put
```math
B_x=\sum_{i\lt j}\lfloor T_iT_j/2\rfloor,\quad
g_{ij}=\lfloor T_iT_j/2\rfloor-\lfloor b_i b_j/2\rfloor,\quad
\Delta=B_x-I(P)=\sum_{i\lt j}g_{ij}-I(m)-\sum_i I(b_i).
\tag{1}
```
The identity follows by counting odd pairs. Let $S$ be the mass
below one in $x$, and $n$ the number of exact ones. The ordinary
tight edges carry nonnegative weights $\lambda_{ij}$ with incident sums
$T_i$, by the multiplier rule in logarithmic coordinates. On each such
edge apply AM–GM to the two shifted-to-ordinary coordinate ratios.
The multiplier is at least $t$ for demands at least two, and at least
one otherwise. A tight demand-one edge either meets a low or joins two ones.
Consequently
```math
aM\ge t(P+E)-(t-1)R,\qquad R=a(2S+n)\le2(n_1+E).
\tag{2}
```
Here $n_j$ counts labels $j$, and lows and ones have labels at most
one. The diagonal of the block at least one and all low-low pairs
give $`S^2-S\le Y^2-Y-2B_x<2k-2`$. We have $n\le4$ by $n(a-1)\le E$,
and $`c/4\le t-1\le c/(4(1-c))<.499/k`$. Thus
```math
(1-1/t)R\lt \frac{.499a}{k}(5+2\sqrt{2k-1.75})\lt .4,
\qquad aM/t\gt P,\qquad P\ge62 .
```

For $0\le l\le Q$ of like parity, $(Q-l)/2$ copies of $r$ and $l$
reciprocals score $I(Q)-I(l)$ and cost $(tQ-(t-1/t)l)/a$. Taking
$Q=P$ and $l=P\bmod2$ gives
```math
1\le g:=B-I(P)\le\Delta.
\tag{3}
```

## 2. Between one and two units

Assume $`1\le E<2`$. We advance to numerator $P+1$. Put
```math
D_{ij}=T_i T_j-b_i b_j,\qquad F=\sum_{b_i\ {\rm odd}}e_i,\qquad
L=\sum_i b_i e_i,\qquad V=\sum_i e_i^2 .
```
Subscripts $o,e$ on $L,V$ indicate restriction to odd and even labels.
On every pair
```math
2g_{ij}\le D_{ij}+\mathbf1_{b_i b_j\ {\rm odd}}\min(D_{ij},1),
```
since a positive gain on an odd product requires $`D_{ij}\ge2g_{ij}-1`$.
An exact two has no gains. Total gains at an exact four equal the
number of errors at least $1/2$, which is at most three.

We use the following incidence bound. Let $\mathcal N$ consist of any
subset of vertices with label two or four and positive error. Let $h$
bound all labels from above. For $s=0$ or $1/8$,
```math
(2-4s)|\mathcal N|\le
\sum_j T_j(e_j-s)_+ +(h+s)\sum_{i\in\mathcal N}e_i . \tag{4}
```
Indeed on every oriented tight edge from $i\in\mathcal N$ we have
$`2\le D_{ij}=T_i e_j+b_j e_i`$ by strict increase and parity.
Subtract $b_i s$ to obtain
$`2-4s\le T_i(e_j-s)_++(h+s)e_i`$. Multiply by $`\lambda_{ij}/T_i`$
and sum, using the incident sums at both endpoints.

### 2.1. At most two errors at least half a unit

In this case we prove $`2\Delta<64`$. Remove exact twos and fours
in an upper bound on (1), since an exact four gains at most $I(4)=2$.
Let $`a_*`$ be the largest odd label (zero if absent), $Q$ the sum of
odd labels, $h=\max(6,\max b_i)$ and
```math
J=\begin{cases}h(h-6)/2&h\gt a_*,\\0&h=a_*.\end{cases}
\quad
B_0=2-2I(m)-J+\sum_{b_i\ {\rm odd}}(2b_i-2I(b_i)).
```
Take all nonintegral twos and fours in (4). The sum of the $D_{ij}$
on the remaining pairs is at most $2+2\sum b_i-L-V/2$ on that list.
The even terms $2b-2I(b)=b(6-b)/2$ contribute at most
$`4|\mathcal N|-J`$. In particular $J=0$ if $h$ was enlarged to six.
Put $\beta_s=4/(2-4s)$ and
```math
K_0=2h+5.5,\qquad K_{1/8}=8h/3+7.5.
```
By (4), after retaining the odd terms of $-L-V/2$ separately,
the contribution of $`4|\mathcal N|`$ and the even self terms is at
most
```math
K_s(2-F)+\beta_s\sum_{b_i\ {\rm odd}}T_i(e_i-s)_+ .
```
To check this, for a positive even error $e$ divide its bound by $e$.
The result is at most
```math
\beta_s(h+s)\mathbf1_{i\in\mathcal N}
+\max\{-b,\ \beta_s(b+1)(1-s)-b-1/2\}.
```
The second expression in the maximum follows because
$\beta_s(b+e)(1-s/e)-b-e/2$ is increasing for $e\ge s$.
Substitution for $b=2,4$ and $b\le h$ outside $\mathcal N$ gives $K_s$.

First take $s=0$. On odd pairs use $\min(D,1)\le(D+1)/2$.
As the sum of their discrepancies is $`FQ-L_o+(F^2-V_o)/2`$,
we get
```math
\begin{aligned}
2\Delta &\le C+K_0(2-F)+\rho F+F^2/4,\\
C&=B_0+m(m-1)/4,\qquad \rho=(Q+a_*)/2+1.25 .
\end{aligned} \tag{5}
```
Here the odd self terms after (4) and this pair estimate sum to
$`.5L_o+1.25V_o`$. The right side is convex in $F$. At zero it is
at most $`13+24.5+4.75^2<64`$. Indeed $2b-2I(b)=4-(b-3)^2/2$
for odd $b$. When $`h>a_*`$ we have $4h-J\le24.5$, and when
$`h=a_*`$ we have $4h-(h-3)^2/2\le20$.

For the endpoint two to give at least 64, necessarily
```math
(m-15.5)^2/4+J+\sum_{b_i\ {\rm odd}}(b_i-3)(b_i-5)/2
\le a_*+1.5625 .
```
This excludes $`a_*\ge9`$, and then excludes any even maximum at
least eight (if $`a_*=7`$, the seven itself costs four). Hence
$10\le m\le21$, $`h=\max(6,a_*)`$, and all odd labels are among
$1,3,5,7$ with $`n_1+n_7\le2`$.

The [rational certificate](root_two.py) enumerates the 1092 resulting
multiplicity vectors. For the 461 passing the endpoint-two test in
(5), the bound at $F=1$ is at most $123/2$. It remains to handle
$1\le F\le2$. Here take $s=1/8$. Within an interval $f\le F\le z$
of width $1/4$, sum the odd pair increments in each row before
applying the minimum. In the row of label $b$ and error $e$ the sum
of discrepancies against other odd labels is
$bF+(Q+F-2b)e-e^2$. Thus after dropping the negative square terms,
the row contributes at most
```math
\psi_b(e)=-be+\tfrac83(b+e)(e-1/8)_+
      +\tfrac12\min(m-1,bz+(Q+z-2b)e).
```
The factor $1/2$ counts each pair just once. For either $d=12,16$,
```math
2\Delta\le B_0+K_{1/8}(2-f)+dz+
\sum_{b_i\ {\rm odd}}\max_{0\le e\le1}(\psi_{b_i}(e)-de).
```
Each maximum is attained at an endpoint or the switch of the
minimum, by convexity on either side. Taking the better of the two
bounds, the certificate gives at most $`4471/72<64`$ in all four
intervals. This proves $2\Delta\le62$ by integrality.

### 2.2. Three errors at least half a unit

Call these three vertices large for this subsection only. Write $j$
for the number of odd labels among them, $f,g'$ for the sums of the
remaining odd and even errors, respectively. Thus $`f+g'<1/2`$.
For $h=\max b_i$ and $`d(h)=(h-3)_+(h-5)_+/2`$, we claim
```math
\begin{aligned}
2\Delta-P/2\le{}&16+f^2/2-2I(m)+jm-j(j+1)/2\\
&+(2.5+3f)(m-j)+(2h+.5)g'-d(h).
\end{aligned}
```
Again omit exact twos and fours, using $3=I(4)+4/4$. On odd pairs
meeting a large vertex, use $\min(D,1)\le1$, giving $jm-j(j+1)/2$.
On the other odd pairs use $\min(D,1)\le D$, contributing at most
$`f^2/2+\sum b_i(f-e_i)-\sum e_i^2/2`$ over the remaining odd vertices.

The main sum of discrepancies contributes at most
$2+2\sum b_i-L-V/2$ as before. The individual terms including the label
deductions are $1.5b-2I(b)$. On nonlarge even vertices these are
at most $`3|\mathcal N|`$ in total, taking only nonlarge nonintegral
twos and fours in (4). Use $`3|\mathcal N|\le1.5(L+V+hg')`$.
After combining the self terms this leaves the following bounds.

* A large vertex contributes at most
  $`2b-2I(b)+e_i^2\le4+e_i^2`$. Their squares sum to at most two.
* Each remaining odd vertex contributes at most
  $(1.5+f)b-2I(b)\le2.5+3f$, since $`-.5be_i+.5e_i^2\le0`$.
* The remaining even self terms contribute at most $(.5h+.5)g'$.

For $h\ge6$ substitution at the largest label permits the additional
deduction $d(h)$ in these estimates. This proves the claim.
Maximize at $(f,g')=(1/2,0),(0,1/2)$ by convexity and monotonicity
in $g'$. Using $h-d(h)\le5$, $-2I(m)\le m-m^2/2$ and $0\le j\le3$
gives upper bounds $30.125$ and $28.875$, respectively. Thus
$`2\Delta\le P/2+30.125<2\lfloor P/2\rfloor`$ for $P\ge62$.

### 2.3. Affording the advance

Put $Q=P+1$. If $E\ge1.4$, (2) gives $`aM/t>Q`$ and we may take
$l=Q\bmod2$. Indeed the two preceding cases give
$\Delta\le\lfloor P/2\rfloor=I(Q)-I(P)$.

Otherwise set $A=1.4$, $h=\max b_i$. We use
```math
2\Delta+2I(m)\le
\max(16.3+2.2m-.8n_1,\ 3.22+6.4m-3.6n_1). \tag{6}
```
Remove exact twos and fours again. Use $`2g_{ij}\le2D_{ij}`$ for odd
label products, $`2g_{ij}\le D_{ij}`$ otherwise.
The even terms $Ab-b(b-2)/2$ are bounded in total by $`2A|\mathcal N|`$
with all nonintegral twos and fours counted. The odd terms
$(A+F)b-(b-1)^2/2$ are at most $3(A+F)-2$, losing $2(A+F-1)$ at
$b=1$. A further deduction $`d_A(h)=(h-3)_+(h-4.6)_+/2`$ is valid
in either parity. Thus
```math
\begin{aligned}
2\Delta+2I(m)&\le A^2+[3(A+F)-2]m-2(A+F-1)n_1-d_A(h)\\
&\qquad+2A|\mathcal N|-L_e-2L_o-.5V_e-V_o .
\end{aligned}
```
By (4) at $s=0$ the second line is bounded by
$(2A-1)h(A-F)+(A-.5)A$. Take $F=0,A$ by linearity and use
$2.52h-d_A(h)\le13.0712$ to obtain (6).

Since $2\Delta+2I(m)\ge2+m(m-2)/2$, (6) forces $n_1\le8$
by comparing at $m\ge n_1\ge9$. Take $`l\in\{n_1+2,n_1+3\}`$ of the
parity of $Q$. For $n_1\le6$, maximizing the two quadratics from
(6) gives $2\Delta\le30.6$, so $`2\Delta+2I(l)\le30.6+32<64`$.
For $n_1\ge7$, use $m\ge7$ in (6) and $-2I(m)\le m-m^2/2$ to get
$2\Delta\le8.6$, so $`2\Delta+2I(l)\le8.6+50<64`$. Therefore
$\Delta+I(l)\le31\le\lfloor P/2\rfloor$. By (2),
```math
aM-tQ+(t-1/t)l
\ge(2-t)(E-1)+(t-1)(2/t-(1-1/t)n_1)\gt 0.
```
This contradicts failure of the two-value lists.

## 3. Below one unit

Suppose $`E<1`$. Denote label multiplicities by $n_j$. We first show
$n_1\le3$ on the **original** list. Among labels at most two, only
$1,1$ and $2,2$ can gain, by at most one. Two disjoint gains would
each require error at least $2a-2$. If two share an entry $w$, the
sum of the three entries would be at least $w+4/w\ge4$ for ones or
$w+12/w\ge7$ for twos ($`2\le w<3`$), again impossible.

For large labels $b_i\ge3$ put $\rho_i=1$ for odd and $1/2$ for
even. Write $X,L$ for the total errors on large and small labels.
Against a small label $j$, $`(1-e_i)g_{ij}\le\rho_i T_i e_j`$.
Indeed use $`2g_{ij}\le T_i e_j+2e_i`$ for even products and
$`2g_{ij}\le1+T_i e_j+e_i`$ for odd ones, with $g_{ij}\ge1$ if
positive. Against another large label use
$`g_{ij}\le\rho_i T_i e_j+\rho_j T_j e_i`$. The total gains involving
large labels are bounded by
```math
\sum_{i\ {\rm large}}\rho_i T_i
   \left(\frac{L}{1-e_i}+X-e_i\right)
\lt 1+\sum_{i\ {\rm large}}\rho_i b_i,
```
since the parenthesis is at most one. The final sum is integral.
By (1) and (3) we obtain $`I(m)\le2n_3+n_5\le2(m-n_1)`$.
As $I(m)-2(m-3)=\lfloor(m-5)^2/4\rfloor$, the claim follows.
Thus $`R\le2(n_1+E)<8`$.

**Reduction of the ordinary list.** Merge any pair with $`T_iT_j<2`$
by addition until no such pair remains. Since $`E<1`$, this preserves
$P,E$, and $\Delta$ cannot decrease. Next delete even-label entries
as long as this does not decrease $\Delta$. Parity is preserved and
$E$ cannot increase. Temporarily use the same notation on this
reduced list. Failure of deletion at even $b_i=j$ means
```math
\sum_{s\ne i}g_{is}\gt I(j)=j(j-2)/4. \tag{7}
```
For $j=2,4$ take a smallest error $u$ in that class. Select positive
integral portions of the incident gains totaling $K=1,3$ respectively.
If $d$ selected neighbors have label $j$, then, summing over selected
neighbors,
```math
1\gt E\ge (n_j-d)u+(2K-u\sum_s b_s)/(j+u).
```
Hence $`u>0`$ and
$`j n_j+(2K-j)/u<1+\sum_s(b_s+j\mathbf1_{b_s=j})`$.
Using $`n_j u<1`$ gives
$`2n_2<1+\max(4,h)`$ and $`6n_4<1+3\max(8,h)`$.
For $n_2=2$, $h\le3$, the neighbor must be the other label two,
so that pair scores at least three.

The pair condition gives $n_0\le1$, $`n_0n_1=0`$, $n_1\le2$.
Writing $s=n_3$ and $p=P\bmod2$, we have
```math
4\Delta\lt 3n_1+4n_2+3s-s(s-1)+6(s-2)_++2-p
                -\sum_{j\ge5}j(j-4)n_j . \tag{8}
```
Indeed expand $4\Delta$ as $`\sum b_i(2+2E-b_i)+E^2-p- 2\sum b_i e_i-\sum e_i^2`$ minus twice the sum of pair remainders
$`T_iT_j-2\lfloor T_iT_j/2\rfloor`$. On pairs of threes each remainder
is at least $`1-3(e_i+e_j)-e_i e_j`$. Use $`E<1`$.
Since $3s-s(s-1)+6(s-2)_+\le13$, the right side of (8) is at most
29, and below four for $h\ge9$. Thus $\Delta\le7$ also on the
original list. On the reduced list $`n_2,n_4\le4`$, $s\le10$, and
the final sum in (8) is below 33. The multiplicities from zero
through eight are bounded by $(1,2,4,10,4,6,2,1,1)$.

**Cutoffs at one extra point.** Returning to the original list, we
have $p_0=P$ by (2), since the score increment $\lfloor P/2\rfloor$
at numerator $P+1$ already exceeds seven. Put
$w=2Z/r=\sqrt{16-6/t^2}$. The mixed lists in the lemma cost, in
units $t/a$,
```math
P+q(w-3)+l(4/w-1).
```
Their gains over $I(P)$ are at least $1,3$ for the even choices
and $1,2$ for the odd choices, respectively. Indeed $rZ\ge a_3$,
$r a_2/Z\ge1$, and the $Z,Z$ and $Z,a_2/Z$ pairs score five and
two.

We claim
```math
g=1\quad\Longrightarrow\quad E\lt E_*,
\qquad E_*=\begin{cases}.800&P\ {\rm even},\\ .880&P\ {\rm odd}.\end{cases}
\tag{9}
```
Suppose otherwise. For $t-1\le.0037$ we have $`w<3.16926`$ and
$`3(w-3)+4/w-1+8(.0037)<.800`$, $`5(w-3)+8(.0037)<.880`$.
By (2) the first mixed list in the appropriate parity fits.
Hence $`t-1>.0037`$. As $I(P)=B-1\ge C(k)$, we get
$`P/a\ge1/a+\sqrt{k(k-1)}>k+.20`$. Then
```math
k+1\gt M\ge(P+E)/a+(t-1)(P+E-8)/a
\gt  (P+E_*+.0037(P+E_*-8))/a .
```
This excludes $k\ge69$ by the lower bound on $P/a$. The certificate
tests $`45\le k<69`$, leaving only $(k,P)=(45,64),(50,71)$.

In row $45$ the display gives $`M>45.96`$ and $`t-1<.0045`$.
Since $a_3/3=1+4(t^2-1)/3$, the third-root base at numerator 79
costs at most $`79\sqrt{a_3}/3<45.89`$ and scores $`1001>B=993`$.
In row $50$ it gives $`M>50.99`$, whereas
$`50+2r-2<50.86`$ by $`t-1<.499/50`$. This stable construction reaches
$B=1226$. Both cases contradict the hypotheses, proving (9).

**Finite check.** The [integer certificate](root_two.py) uses (7),
(8) on the reduced lists. Test one requires $\Delta\ge1$ with (9),
test two $\Delta\ge2$ with $`E<1`$. Within each label sort errors
increasingly. Bisect intervals for $\lfloor256e_i\rfloor$, whose
sum for cutoff $A/1000$ is at most $\lfloor(256A-1)/1000\rfloor$.
For integer upper endpoints $`u_i,u_j`$ and labels $`x=b_i\ge y=b_j`$
use the pair bound
```math
\min\left(
\left\lfloor\frac{(256x+u_i+1)(256y+u_j+1)-1}{2\cdot256^2}\right\rfloor,
\left\lfloor\frac{xy+x-\mathbf1_{x\ne y}}2\right\rfloor
\right).
```
The first uses open upper endpoints. For $`x>y`$ the product increase
is $`xe_j+(y+e_j)e_i<x`$, and for equal labels it is below $x+1/4$.
Prune by order, total error, the pair conditions, (7) and the
required score. Retain each pattern with any surviving box.

| Test | Count vectors | Nodes | Surviving labels |
|---|---:|---:|---|
| 1 | 2090 | 66866 | $`1\,3^3`$, $3^5$, $`1^2\,3`$ |
| 2 | 1260 | 84792 | $`1\,3^4`$, $3^6$ |

In test one a pair of threes scores at most five by (9).
In test two a six needs combined error at least $`2\sqrt{12}-6>.92`$,
so all disjoint pairs have only their base scores. Two sixes cannot
share a vertex of error $u$, as each neighbor needs error at least
$`3(1-u)/(3+u)>(3/4)(1-u)`$. A six would therefore leave at most
$38+1-3=36$ or $75+1-6=70$ points, below the required 38 or 74.

Thus pairs score the maxima $5,2,1$ for $(3,3),(3,1),(1,1)$, except
for at most one lost point in $3^6$. Indeed these maxima give
$\Delta=1,1,1,2,3$ in table order. The same total loss allowance
covers undoing all reductions and passing from ordinary scores to
the given demands.

## 4. Returning to the demands

Put $z=\sqrt{10}$. In table order the reduced errors are at least
```math
3z+4/z-10,\quad 5z-15,\quad 2a-2,\quad
4z+4/z-13,\quad 6z-18.
```
For $q\ge3$ threes their total $W$ is at least $qz$ by summing
AM–GM around a cycle of full pairs through all of them. This works
even with one missing edge when $q=6$. A single label one costs at
least $4q/W$, and $W+4q/W$ increases here. For two ones use their
product. By (9) and $`E<1`$ the total deleted error is below $.086$.

Every reduced three has value below $3.29$. For $3^5,3^6$ use the
cycle bound after omitting that vertex. For $`1\,3^q`$ the one is at
least $4/(3+1/q)$ by averaging the threes, while the remaining
$q-1$ threes total at least $(q-1)z$. For $`1^2\,3`$ use the bound
on the sum of the ones. A single one is below $`2-q(z-3)<1.58`$.
In $`1^2\,3`$ the two ones sum to less than $2.88$ with product at
least two, so both are below $1.72$.

Restore deleted entries in reverse order. Up to the first restoration
of a label other than two, all restored entries are below $2.086$.
A zero label is impossible since all pairs must have product at least
two. At an even label $j\ge6$ of error $`u<.086`$, the total gains are
below
```math
\frac{j+.086}{2-3\cdot.086}\lt  I(j)-1 ,
```
since $`2g_{is}\le(j+u)e_s+3u`$ and each positive gain is at least
one. A four cannot gain against twos or threes, and gains at most
one against any one. It cannot gain against both ones since
$`4.086\cdot2.88<12`$. The loss is therefore positive, and at least
two in the pattern $3^6$. This exceeds the allowance, so only twos
were deleted.

At the first reversal of a merge, a split creating a zero label
would leave that piece or its descendants isolated whenever its value
is below $.58$, since $`.58\cdot3.29<2`$. The only possible exception
is a split of a one in $`1^2\,3`$. Here the zero piece would need
value at least $`2/3.29>.60`$. It scores zero against the other one,
and the remaining piece and that one sum to less than $2.88-.60$,
so their product is below two. This loses the full point between
the ones. Without a zero, only a split of a two into two ones can
have product below two. Each child is then below $1.086$, scoring
at most one against each three where their parent scored at least
three. Losing at least one point per three exceeds the allowance
in every pattern. Thus no merges occurred.

The original list consists of the reduced pattern and $N'$ further
twos. From $`P>ak-1`$ we have $N'\ge23$. By the bounds above the
twos score two among themselves, three against threes and one against
ones. All demands are full subject to the same possible one-point
loss for $3^6$.

For $1^l3^q$ with $l\le1$, sum AM–GM over cycles of full demands
within the two groups of sizes $N'$ and $q$. A complete graph of
size at least four minus one edge still has a spanning cycle.
The groups cost at least $N'r$ and $qZ$, respectively. With a
single one, if the threes have shifted mass $W$, that one costs
at least $qa_2/W$. As $W+qa_2/W$ increases for $W\ge qZ$, we get
$M\ge N'r+qZ+l a_2/Z$. This is precisely the price of the indicated
mixed candidate, which reaches $B$.

Finally, in $`1^2\,3`$ we have $P=2N'+5=2d+1$, $B=d^2+1$ and
$d^2\ge C(k)$. The two ones cost at least two together. For shifted
mass $W\ge N'r$ on the twos, their common neighbor costs at least
$N'a_3/W$. Minimizing the sum gives
```math
M\ge2+N'r+a_3/r=2+d r-1/r=:L_d(c).
```
For $c\le.006$ this affords the odd candidate with five copies of $Z$,
since
```math
aL_d(c)/t-P=4/r-2+c/(2-c)\gt .827,\qquad 5(w-3)\lt .826 .
```
Here $w=2Z/r$ as above. The left expression decreases with $c$ by
differentiation, and the right increases.

If $c\ge.006$, use $`P/a>k+.20`$ and $a_3/r\ge3r/2$ to obtain
```math
M\ge2+t(P-2)/a\gt k+.20+2-a+(k-2)c/4 .
```
This exceeds $k+1$ for $k\ge145$. For $`45\le k<145`$ monotonicity
requires $`L_d(.006)<k+1`$, equivalently
$`(997d-497)^2<(k-1)^2\,997\cdot497`$. Starting at
$d=\lceil\sqrt{C(k)}\rceil$, the same certificate checks that only
$(k,d,B)=(50,35,1226),(57,40,1601),(74,52,2705),(91,64,4097)$
survive. Each is covered by an existing candidate.

* For $k=50$, $`M\ge L_{35}(.006)>50.86>50+2r-2`$.
* For $k=57$, $`L_{40}(.01)>58`$ forces $`c<.01`$. Then
  $`100\sqrt{a_3}/3<57.93<57.94<L_{40}(.006)`$, and
  $`H_3(100)=1617>1601`$.
* For $k=74$, $`L_{52}(.009)>75`$ forces $`c<.009`$. Then
  $`43\sqrt{a_3}<74.71<74.8<L_{52}(0)`$ and $`3C(43)=2709>2705`$.
* For $k=91$, at $c=.0086$ one has $`L_{64}(c)>92>41Z`$ by squaring.
  Moreover $L_{64}(c)-41Z$ decreases up to that point, since its
  derivative has the sign of $`64+1/r^2-164r/Z<0`$. Thus $`M<92`$
  forces $`c<.0086`$ and $`41Z<L_{64}(c)\le M`$, with score
  $`5C(41)=4100>4097`$.

This is the last contradiction.
