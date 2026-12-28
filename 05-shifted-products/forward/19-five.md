# XIX E. The fifth-root test from row 45

Let $k\ge45$, $`0<ck\le1.4`$. A graph without isolates has positive
integral demands totalling $`B>C(k)`$, attained at shifted mass
$`M\le T<k+1`$. Its minimum ordinary realization $x$ has mass
$`Y>k+1/2`$ and actual ordinary score $B_x\ge B$. Assume that $B$
strictly beats both fifth-root levels of [Part II](02-transition.md) at budget $T$,
and that $`B>H_2(\lfloor\sqrt2Y\rfloor)`$. This last comparison
holds if $T\ge t_2Y$ and the second-root base falls short.
Then
```math
\boxed{\sum_i\{\sqrt5\,x_i\}\ge3/4.}
```
No assumption on the number of exact main entries is needed.

Use
```math
h=\sqrt5,\quad \delta=c/(1-c),\quad
a_d=d+(d-1)\delta,\quad t_d=\sqrt{a_d/d},\quad t=t_5,\quad Z=ht,
\quad \sigma=\delta/a_5=c/(5-c).
```
Suppose $`s_i=h x_i=b_i+e_i`$ with integer and fractional parts,
$P=\sum b_i$, $`E=\sum e_i<3/4`$. Write $H=h(k+1)$, $A=H-P$,
$p=\lfloor hT/t\rfloor$, $r=P\bmod5$. Put
```math
S=10B_x-P^2+5P=10(B_x-H_5(P))+r(5-r).
```
We use the three ordinary local tests and their reverse-merge
argument in Sections 5–7 below. The tests do not involve the row or shift.
In particular $`B_x-H_5(P)\le3`$. Since $`P>hk+.36`$,
```math
-3.82k+16+4.43kA\lt S\le36,\qquad 0\lt A\lt .97.                 \tag{1}
```
Indeed $S\ge(5h-15)k+5+5h+A(H+P-5)$.
First $`H+P-5>4.41k`$, giving $`A<.97`$. Thus $`P>hk+1.26`$,
$`H+P-5>4.43k`$, and $`P(H+P-5)>10k^2`$.
We will also use $`\delta<1.45/k`$ and $`t<1.013`$.

## 1. Counting and pricing

Let $\ell$ count low labels $1,\ldots,4$, $U$ sum the errors at
large labels $b_i\ge6$, and $`b=\max(5,\max_i b_i)`$. We claim
```math
S\le
\begin{cases}
19\ell-\ell^2+8 & \text{always},\\
12.12\ell-\ell^2 & E\lt .39,\\
(7+8E)\ell-\ell^2 & E\lt .324,\\
(7+8E)\ell-\ell^2-b(b-5-2E) & E\lt 1/4.
\end{cases}                                                \tag{2}
```
Write $`g_{ij}=5\lfloor s_i s_j/5\rfloor-b_i b_j`$, so
$`S=\sum b_i(5-b_i)+2\sum g_{ij}`$. For a large $i$ use
$`g_{ij}\le s_i e_j+b_j e_i`$. Against a five this improves to
$`g_{ij}\le s_i e_j/(1-e_i)`$, since a positive value is at least
five. Charge both ends on large-large pairs. Thus the large
diagonals and incident pairs contribute at most $8\ell U$ plus
the sum over large labels of
```math
b_i(5-b_i)+2s_i\frac{E-e_i}{1-e_i}
\le b_i(5+2E-b_i),
```
using $`(b_i+1)(1-E)>1`$. Only sixes can contribute positively.
Among $n\ge1$ sixes a carry needs error at least
$`2\sqrt{40}-12>.648`$. The carrying edges intersect pairwise and
cannot form a triangle by AM–GM, since $`3(\sqrt{40}-6)>.75`$.
On other pairs of sixes $g_{ij}=-1$ in place of a nonnegative
allowance. Thus their total is at most
$3n-n(n-1)+2(n-1)\le7$. The large contribution is therefore
at most $8\ell U+8$. For $`E<.5`$ replace the final 8 by
$`-\sum_{b_i\ge6}b_i(b_i-5-2E)`$. All other pairs involving a zero
or five have $g_{ij}=0$.

On low pairs take $-1$ as baseline for $g_{ij}$. Without carries
this gives $7\ell-\ell^2$ including the diagonals. By multiplication,
a carry increases the baseline by two for $1,4$ or $2,2$ or $3,3$,
and by three for $1,3$ or $2,4$. Each needs error at least $1/4$,
and the latter two types need at least $1/2$. Hence the carry
graph has matching number at most two and the latter types
intersect pairwise. Intersecting edges number at most $\ell$
(star or triangle). With a maximum matching of size two there
are at most $2\ell$ edges. Indeed for $\ell\ge6$ each matched
pair sends at most $\ell-4$ edges to the unmatched vertices,
as two disjoint ones would enlarge the matching. For $\ell\le5$
count all pairs. Thus the total
increase in $S$ for matching numbers $0,1,2$ is at most
$0,6\ell,10\ell$ respectively, with $`U<.75,.5,.25`$ respectively.
This gives the first bound. For $`E<.39`$ any carry gives $`U<.14`$
and increase at most $4\ell$ in total. For $`E<.324`$ only
$1,4$ can carry, since $`2\sqrt{10}-6>.324`$. Each four of error
$f$ meets at most one carrying edge, as two require total error
$f+10/(4+f)-2\ge.5$. Each carrying edge thus saves two on the
diagonal of a distinct four, reducing the increase to $2\ell$,
covered by $8\ell(E-U)$. For $`E<1/4`$ there are no carries.
This proves (2).

For $`E<.6`$ we have the further bound
```math
S\le15.8\ell-\ell^2+8 .                                    \tag{2a}
```
Indeed, without two disjoint carries the coefficient is at most
$13.8$. A $2,4$ carry costs at least $.5$ and without this type
the increase is at most $4\ell$, since $1,3$ needs $2/3$.
With two disjoint carries both have type $1,4$ or $3,3$, since
$2,2$ needs more than $.47$. A $2,4$ carry would have to meet
both and cannot. Thus the increase is at most $8\ell$, with $`U<.1`$.

The ordinary tight-edge multipliers scaled to incident sums
$s_i$ give, by AM–GM on shifted to ordinary ratios,
```math
hT\ge t(P+E)-(t^2-1)(\ell+E).                               \tag{3}
```
Indeed at demand $`d<5`$ the shortfall per unit of edge weight
is $2(t-t_d)\le\delta(1/d-1/5)$. Charge at most $4\delta/(5j)$
to an incident low label $j$, or $4\delta/5$ to a zero. One
endpoint suffices against a label at least five since $d\ge j$.
On a low-low tight edge the five carry types above have demands
$1,1,2,1,2$ in the stated order, and the two allowances sum
to at least the shortfall. Summing gives (3).

## 2. Ordinary numerator

For $`P<p`$ the base suffices since $`H_5(P+1)-H_5(P)=\lfloor P/5\rfloor`$.
Let $P=p$, $v=hT/t-P$. Since $1/t=\sqrt{1-4\sigma}$, we have
```math
0\le v\lt A-2H\sigma,\qquad \sigma\lt .00472,\qquad
E\le v+4.06\sigma(\ell+E).                                 \tag{4}
```
The last bound uses (3) and $(t^2-1)/t=4t\sigma$.
We need $`K=B-H_5(P)\in\{1,2,3\}`$, with $r\ne0$ if $K=1$.
Thus $S\ge14$ and (2) gives $\ell\le18$.

Use the Part II candidates for $K=1,2$. Their scaled price
offsets are
```math
\pi(A(n,l))=l/4-\left(n+\frac{18.75l}{4-\sigma}\right)\sigma,
\qquad
\pi(M(q,l))=q(\sqrt{10-15\sigma}-3)-3l\sigma .
```
The required pair scores hold by substitution for
$`0<\sigma<.00472`$. For $K=1$ use $A(6-r,1)$, at offset at most
$.25-6.68\sigma$. For $K=2$ use $A(7-r,2)$ at $r=0,2,3$,
at offset at most $.5-13.3\sigma$, and $M(3,1),M(3,0)$ at $r=1,4$,
respectively, at offset at most $.487-7\sigma$.

Write $u-d\sigma$ for the stated upper bound on the offset.
Then $`v<u-d\sigma`$. For $L\ge4.06(\ell+E)$ with $`d<L<2H`$,
intersecting the latter bound and (4) after adding $L\sigma$
gives
```math
E\lt u+(L-d)\eta,\qquad
\eta=\max(0,(A-u)/(2H-d)).
```
To prove the cutoffs $.31,.56$ for $K=1,2$ respectively,
suppose $E$ is at least the applicable cutoff. We claim
```math
\eta\lt .00176,\ .00113\quad\text{respectively}. \tag{5}
```
For $k\ge100$ use $`A<(3.82+20/k)/4.43<.91`$. Otherwise
$P=\lfloor H\rfloor$ by (1). For cutoff $e$, require $`A>e`$,
$`B>C(k)`$ and $`B>H_2(\lfloor(P+e)\sqrt{2/5}\rfloor)`$.
The surviving rows are
```math
\begin{array}{c|l|c}
K& k&\text{largest }\eta\text{ occurs at}\\ \hline
1&47,52,57,69,74,81,86,98&57\\
2&57,74,79&79
\end{array}
```
Here is the complete check of the middle column. The last
column and (5) follow using $`2.23606<h<2.23607`$.

~~~python
from math import isqrt
for K, e in [(1,31), (2,56)]:
    rows = []
    for k in range(45,100):
        Q = 5*(k+1)**2
        P = isqrt(Q)
        r = P % 5
        if (K == 1 and not r) or (100*P+e)**2 >= 10000*Q:
            continue
        B = (P*P-5*P+r*(5-r))//10 + K
        m = isqrt(2*(100*P+e)**2//50000)
        if B > max(k*(k-1)//2, (m-1)**2//4):
            rows.append(k)
    print(K, rows)
~~~

With $L=4.06(18+.75)$, (5) gives $`E<.39`$ for $K=1$ and
$`E<.6`$ for $K=2$. In the former case (2) gives $\ell\le10$,
so $L=4.06(10+.39)$ gives $`E<.324`$. Now (2) gives $\ell\le8$,
and $L=4.06(8+.324)$ gives $`E<.31`$. For $K=2$ use (2a) and
$S\ge20$ to get $\ell\le15$. Thus $L=4.06(15+.6)$ gives
$`E<.56`$. Both contradictions prove the required cutoffs.
For $K=3$ no improvement on $`E<.75`$ is needed.

Apply the three local tests and the transfer in Sections 5–7.
We record two bounds needed in that transfer. The number
of main entries after reversing deletions exceeds 14 since the
tail label sum is at most 30. For a reduced $`2\,4^n`$ at $n=3,6$,
the reverse-merge description gives $\ell\le8$, $E\ge.5$
and $S=24$ since all scores equal the demands. Hence by (1),
$`A<(3.82+8/45)/4.43<.903`$, so
$`\sigma<.403/(2H-4.06(8+.75))<.0024`$ by (4).
Consequently
```math
\pi(A(n,2))\gt .5-(n+9.4)\sigma
\gt .487-(n+4)\sigma\gt \pi(M(3,(n-3)/3)).
```
This gives the required saving for the merged label two at $n=3,6$ and finishes the ordinary case.

## 3. An extra numerator forces zero error

Now $`hT<tP`$. By (1),(2), $`\ell<.58k`$, so $`P>(t+1)(\ell+E)`$.
For $`E>0`$ put $m=\ell+E$. By (3), $`(t^2-1)m>tE`$, whence
```math
A\gt tE+(t-1)(P-(t+1)m)\gt \frac{PE}{2m}.
```
Since $`P(H+P-5)>10k^2`$, the exact lower bound preceding (2) gives
```math
S\gt -3.82k+16+\frac{5k^2 E}{\ell+E}.                          \tag{6}
```
If $`e\le E<f`$ and $S\le u\ell-\ell^2+v$, use
$k^2/(\ell+E)\ge5k-6.25(\ell+E)$ and complete the square to get
```math
(25e-3.82)k \lt  (u+31.25e)^2/4+31.25ef+v-16.
```
For $(e,f,u,v)=(.39,.75,19,8)$ or $(.25,.39,12.12,0)$ from (2)
this fails already at $k=45$. Thus $`E<1/4`$.

Some tight edge has a positive-error endpoint. Its product
in scaled coordinates exceeds the label product by a positive
integer. Such an edge must meet a large label since no low
pair carries. Hence $b\ge6$, and $bE+E^2/4\ge1$ gives $`bE>63/64`$.
By (2),(6),
```math
7\ell-\ell^2-b(b-5)\gt
-3.82k+16+E\left(\frac{5k^2}{\ell+.25}-8\ell-2b\right).
```
The parenthesis is positive since $`b+\ell\le P<2.29k`$ and
$`\ell<.58k`$. Substitute $63/(64b)$ for $E$ and use
$`7+8\cdot63/(64b)<8.32`$. For $Q=b(\ell+.25)$ we obtain
```math
(\ell-4.16)^2+(b-2.5)^2+4.92k^2/Q\lt 3.82k+9.56 .
```
The two squares sum to at least
$(b+\ell+.25-6.91)^2/2\ge5Q/4-39.8$. Indeed
$Q\le(b+\ell+.25)^2/4$ and $`5\cdot6.91^2/6<39.8`$.
Hence $`2\sqrt{6.15}\,k<3.82k+49.36`$, impossible for $k\ge45$.

## 4. Integer labels

Now $E=0$. All labels are positive, and each tight edge meets
a multiple of five. Put $`R=\sum_{\rm low} b_i`$ and
$W=5\ell-R$. In (3) the charge at a low label $j$ improves
to $\delta(1/j-1/5)$, so
```math
hT\ge tP-\delta W/5,\qquad (t-1)W\lt 1,\qquad P=p+1.
```
Indeed the second-root comparison gives, for $D=B_x-B$,
```math
S-10D\ge10(H_2(\lfloor P\sqrt{2/5}\rfloor)+1)-P^2+5P
\gt (5-2\sqrt{10})P+17.5\gt -1.325P+17.5 .
```
Use $H_2(q)\ge(q^2-2q)/4$. Thus $S\le7\ell-\ell^2$ gives
$`\ell<3.5+\sqrt{1.325H-5.25}<2.25\sqrt k`$.
Use $W\le4\ell$, $`\delta<1.45/k`$, $`t-1<.58/k`$ to get
$`(t-1)W<1`$ and $`\delta W/(5t)<1`$.

Split labels above five into fives and any positive remainder.
This cannot decrease the ordinary score. At the new low weight
$W'\ge W$ the canonical shifted entries $a_j/Z$ have scaled
cost $tP-\delta W'/(5t)$ and score at least the split integer
score by Part II. They fit if $W'\ge tW$, in particular if
any large nonmultiple occurs. For a multiple at least ten,
every unit of incident weight improves the preceding price
bound by at least $.09\delta$. Indeed
$2(t_d-t)\ge\delta(1/5-1/d-.004)$ by rationalization.
Use $d\ge10$ against another label at least five, or add back
the charge at a low partner $j$ and use $d\ge2j$.
The improvement $.9\delta$ exceeds $\delta(t-1)W/(5t)$,
so again the list fits.

Only labels at most five remain. Put $n=(P-R)/5$.
Retain the edges incident to a five of demand equal to the
partner's label. At most $D$ such pairs are missing. Then
```math
10D-1.325P+17.5\lt S\le\sum_{\rm low} b_i(5-b_i)-\ell(\ell-1).
```
Since $j+j(5-j)/2\le6$, we have
```math
R+5D+15\lt .6625P+6.25+6.5\ell-\ell^2/2
\le.6625P+27.375\lt P .
```
Thus $`n>D+3`$.

Give each vertex weight $`a_{b_i}/a_5`$. A purely low independent
set has at least its own weight in neighbors by the ordinary
tight multipliers, since low weights only decreased from $j/5$
and main weights stayed one. For an independent set with $i\ge1$
fives and $l$ low labels, write $q$ for its neighboring fives.
Then $D\ge C(i)+i(n-i-q)+il$, giving
```math
q\ge n-(i+1)/2+l-D/i\ge i+l .
```
Indeed $(3i+1)/2+D/i-D\le i(5-i)/2\le3$ using $D\ge C(i)$.
This weighted Hall condition extends to any set $F$ by removing
its intersection with its neighbors. Symmetrizing a flow on
the bipartite double cover gives the stated incident weights.
Multiply by $Z$ to get incident sums $`a_{b_i}/Z`$. Every used
edge is tight at these proposed shifted entries, so AM–GM on
the ratios gives $`T\ge\sum_i a_{b_i}/Z`$. The extra numerator
therefore reaches $B$, the final contradiction.

## 5. The three ordinary tests

The following local classification concerns any ordinary list with $`\Delta=B_x-H_5(P)\ge K`$ and
$`E<e`$ in the indicated ranges. In test 1 require $r\ne0$.
First merge any two scaled entries with product below five
until all products reach five. Then delete labels five whenever
the score against each remaining entry is its integer label.
Merging preserves $P,E$ and cannot decrease the score.
Deletion preserves $\Delta,r$ and cannot increase $E$.
The table gives the remaining labels, using exponents for
multiplicity.

| $K$ | $e$ | Reduced labels |
|---:|---:|---|
| 1 | $.31$ | $`1\,4^n`$, $2\le n\le5$ |
| 2 | $.56$ | $`2\,4^n`$, $2\le n\le7$, or $3^3$ with an optional 2 |
| 3 | $3/4$ | $3^4$ with an optional 2 |

The certificate is justified in Section 7. In every pattern all pairs
must attain their maximum scores, respectively
$3$ on $4,4$, $1$ on $1,4$, $2$ on $2,4$, $2$ on $3,3$ and
$1$ on $2,3$. Indeed these are upper bounds by multiplication
and summing them gives exactly $H_5(P)+K$ for the reduced
numerator. In particular test 3 implies $\Delta\le3$ for every
original list with $`E<3/4`$.

In Section 2 the applicable test gives exactly the target increment, so
all reverse steps must preserve it and $B=B_x$. Every ordinary
pair score therefore equals its demand, taking unprescribed
demands as zero.

## 6. Restoring entries and transferring their demands

In a reduced $`l\,4^n`$ pattern ($l=1,2$) let $V$ be the total
error at labels four. The other entry is at least $5l/(4+V/n)$,
by its demands. Thus the reduced error is at least
```math
V+5l/(4+V/n)-l\ge l/4+(1-5l/(16n))V .
```
This gives $`V<.088`$. In a reduced pattern with $q$ labels three,
their pairwise products are at least ten. Their total error is
at least $q(\sqrt{10}-3)$ by AM–GM. Any one of them has value
below $3.27$, by applying the same bound to the other $q-1$.
An optional label two has error below $.102$. In every case
the total error deleted during the reduction is below $.102$,
by subtracting these lower bounds from the cutoffs of Section 5.

Restore first the deleted fives, all below $5.102$. They
score exactly the labels against all other entries by the
deletion rule. Next reverse the merges. No split may create a
zero label, since its value would be below $.56$ and it or any
descendant would be isolated in the original graph. All errors
in the reversed process are bounded by that of their parent,
as $`E<1`$ forbids a carry in addition.

* A five could only split as $1+4$, since $`2\cdot3>5`$.
  Against a four below $4.088$ the two pieces score at most
  $0+3$, losing a point. Against a three below $3.27$ they
  score at most $0+2$, also losing a point.
* A four splitting as $1+3$ or $2+2$ scores at most $0+2$
  or $1+1$ against another four, using the error bound $.088$.
  A three splitting as $1+2$ scores at most $0+1$ against
  another three, using $.27$. Thus no first split of a five
  or a high tail label can occur.
* In a pattern with threes an optional two cannot split into
  ones, as both would score zero against the threes. In a
  pattern with fours the label two may split into ones.
  Each then scores one against every four and every five:
  both scores must sum to two, and each is at most one by
  $`1.56\cdot5.102<10`$.

For the patterns with fours take the shifted list $A(n,l)$.
In this paragraph write $w=a_4/Z$.
If the label two had remained merged, split its shifted entry
in half for this comparison. Each half meets the needed demands
one against the highs and main entries because $`a_2>2`$.
The mass of $A(n,l)$ is a lower bound for any such realization.
Indeed distribute each weight $1/w$ uniformly over the $n$ highs.
Their remaining weight $w-l/(nw)$ is positive. Distribute it
uniformly over the main entries and their positive remaining
weights uniformly on the main clique. All used edges are tight.
Here and for the following patterns the number $N$ of main entries
is at least 15 by Section 2. This leaves positive mass on the main clique since $n\le7$ and $`w<Z`$. AM–GM proves the price bound.

For $l=1$ these are exactly the prescribed candidates. For $`l=2,\ n=2`$, use $n=7$ at the same numerator and score, saving $5\sigma$ in scaled price. For $`l=2,\ n=3,6`$, use the comparison with $M$ at the end of Section 2. The remaining cases $n=4,5,7$ use the stated $A$ candidates.

For the patterns with threes the $q$ corresponding entries cost
at least $q\sqrt{a_2}$ by pairwise AM–GM. If the $N$ mains
cost $W$, then $W\ge NZ$ and the optional single low costs
at least $Na_2/W$. Since $W+Na_2/W$ increases for $W\ge NZ$,
the applicable $M(q,l)$ is affordable. These are precisely the
ordinary candidates with the required residues. This finishes
the transfer.

## 7. Verification of the three local tests

The [integer certificate](root_five.py) implements the following calculations. Here $`t_i=s_i=h x_i`$, and $A$ below denotes a local bound.
Use $C(n)=\binom n2$, $d_e(b)=b(5+2e-b)$ and
$`R_{ij}=t_it_j-5\lfloor t_it_j/5\rfloor`$. Expansion gives
```math
10\Delta+r(5-r)\lt
e^2+\sum_i d_e(b_i)-2\sum_i b_i e_i-2\sum_{i\lt j} R_{ij}. \tag{7}
```
For a pair with labels $a\le b$ and error sum $s$ its product
is at most $ab+bs+\mathbf1_{a=b}s^2/4$. After the reductions of
Section 5 every product is at least five. Use counts
$(i,j,k',l,u,p')$ of labels $(1,2,3,4,6,7)$, respectively.
Then $i\le1$, $ij=0$, $j\le3$ since four twos would need
error at least $`4(\sqrt5-2)>3/4`$. In tests 1 and 2 also
$j\le2$ and $ik'=0$, since three twos need error above $.7$
and a one with a three needs error at least $2/3$.

Write $b=k'$ temporarily. Put $g=0$ in test 1 or whenever $j\ge2$
or $`i>0`$. Otherwise put
```math
g=\begin{cases}
\min(C(b),\max(3,b-1))&K=2,\\
C(b)&K=3,\ b\le4,\\
\lfloor7C(b)/10\rfloor&K=3,\ b\ge5 .
\end{cases}
```
This bounds the number of carries among threes. Each needs
error at least $`2\sqrt{10}-6>.324`$. A pair of twos already
needs $`2\sqrt5-4>.47`$. If a one coexists with a three, its
error exceeds $1/2$, since $`(1+.5)(3+.75-.5)<5`$ and the
product at fixed sum increases up to this point. In test 2
any two carrying edges among the threes intersect. In test 3
every five threes span at most seven carrying edges, since
a complete graph on five vertices missing at most two edges
still contains a triangle and a disjoint edge. That would
require error above $`2.5\cdot.324>3/4`$. Average over the
five-vertex subsets.

Define
```math
R=4(C(b)-g)+C(l)+C(u)+2bl+jb+iu\mathbf1_{K\lt 3}+3l(j-1)_+.
```
The terms use the residues of pairs of types $3,3$, $4,4$,
$6,6$, $3,4$, $2,3$, $1,6$ in the first two tests, and the
twos other than a largest one against all fours. Indeed if a
two of error $f$ carries against a four, and another two has
at least as much error, the three need total error at least
```math
2f+10/(2+f)-4\ge4\sqrt5-8\gt .75.
```
The only carriers still requiring correction in these terms
are pairs of sixes in test 3. Consequently an upper bound for
the retained part of (7) is
```math
\begin{aligned}
A={}&e^2+\sum_{h\in\{1,2,3,4,6,7\}}n_h d_e(h)-2R\\
&+\mathbf1_{K=3}
\left(-\frac{1.944g}{\max(1,b-1)}
       +[2(u-1)-7.776]_+\right),
\end{aligned}
```
where $n_h$ denotes the label count. Indeed, if there are $g'$
carries among threes their errors sum to at least
$.324g'/\max(1,b-1)$. The combined bound increases in $g'$,
so use $g$. Among sixes the carrying edges meet pairwise and
cannot form a triangle, as three pair products at least 40
require error at least $`3(\sqrt{40}-6)>3/4`$. Thus there are
at most $u-1$ if any. One already forces error above $.648$,
giving the subtraction $12\cdot.648=7.776$.

To bound $A$ take $p'=0$ since $`d_e(7)<0`$. It suffices to
check $b\le13$, $l\le15$, $u\le13$. Indeed after dropping
the cross penalties the individual upper bounds for these
three classes are
```math
\begin{cases}
10.5b&b\le4,\\
10.5b-2.4 C(b)&b\ge5,
\end{cases}\qquad
10l-l(l-1),\qquad
3u-u(u-1)+[2(u-1)-7.776]_+ .
```
They are at most $42,30.25,4$, respectively, and once outside
the ranges they are at most $-71,-80,-112$, respectively.
The contribution from ones and twos is at most 27, and
$e^2\le9/16$. Thus leaving any range gives $`A<8`$.

The certificate uses scale $3000^2$ for $A$, rounding the
subtraction involving $g$ downwards. The three upper bounds
on the scaled maxima are $191304900,285062400,393070500$,
respectively. Hence the maxima are below $21.257,31.674,43.675$.

If the largest label $m$ is at least eight, the omitted classes
add at most
```math
d_e(m)+[2e^2(m+1)-50/m]_+.
```
Indeed, if any fives remain, a five of least error $f$ has a
carry with some label $h\ge7$ of error $v$. Thus
$5v+f(h+v)\ge5$, $f+v\ge5/m$, and the number of fives is
at most $`(E-v)(m+v)/(5(1-v))<e(m+1)/5`$. Charge their label
sum and retain the error penalties $-10f-2hv$.
When $h=7$ this last penalty is still available, since none
was used in $A$. The displayed bound decreases for $m\ge8$.
In tests 1 and 2, at eight the augmented maxima are below
$10K$. Thus $m\le7$ and no five remains there.

In test 3, at nine the augmented maximum is below 30.
With $m\le8$ at most one five remains. Its contribution including
the above error penalties is at most $7.5-50/m$, hence below
$.358$ for $m=7$ and at most $1.25$ for $m=8$. No five can
remain for $m\le6$. Since $d_e(8)=-12$ in test 3 and
$d_e(7)\le-3.5$ throughout, at most one eight and at most five
sevens need to be included. The same bounds exclude the earlier
omitted count ranges even with the allowance $1.25$. Finally
a zero label would force every other label to be at least seven,
by the product bound. Then (7) is below ten, so no zero remains.

Retain only count vectors with $`A>10K+r(5-r)`$ after
including the charge for each eight and the possible five,
excluding $r=0$ in test 1. Sort errors within each class,
write $`q_i=\lfloor256e_i\rfloor`$, and bisect integer intervals
using the order and $`\sum q_i<256e`$. For upper endpoints
$v_i$ use the pair bound
```math
\left\lfloor
\frac{(256b_i+v_i+1)(256b_j+v_j+1)-1}{5\cdot256^2}
\right\rfloor .
```
Discard a box if any such bound is below one or if their
sum is below $H_5(P)+K$. A single surviving box retains the
whole label pattern. The three searches use $19,56,225$ count
vectors and $114,604,6132$ interval nodes, respectively.
They give the table in Section 5 and, for test 3, the additional
patterns $`2\,4^n\,6`$ with $3\le n\le8$.
The latter cannot occur. The pairwise upper scores
on $(2,4),(4,6),(2,6),(4,4)$ are $2,5,3,3$, respectively.
Their sum equals $H_5(4n+8)+3$ throughout this range, so all
must hold. Let $v\ge4$ be the smallest entry of label four.
The two exceptional entries then total at least $35/v$.
The whole sum is at least $nv+35/v\ge4n+35/4$, since $n\ge3$.
This forces $E\ge3/4$, completing the classification.

## 8. Sharpness for the fifth-root comparison

Set $c=10^{-6}$, $k=536$, $w=a_4/Z$. Take 236 copies of
$Z$, three of $w$, and one each of $a_2/w$ and $a_5/w$.
Let $T$ be their mass. Then
```math
536.9919\lt T\lt 536.9920,\qquad
1200.7499\lt 5T/Z\lt 1200.75 .
```
These bounds follow by squaring and using
$`T/Z=236+3a_4/a_5+a_2/a_4+a_5/a_4`$.
The pair scores, in the indicated block order, are
```math
\begin{pmatrix}
5&4&2&6\\
4&3&2&5\\
2&2&-&3\\
6&5&3&-
\end{pmatrix}.
```
Their sum is $`B=143403>C(536)`$. For this graph the ordinary
minimum has scaled entries $5,4,5/2,25/4$ in the same blocks.
They realize all demands. For optimality distribute the scaled
weights of the two singletons uniformly over the three fours,
their remaining positive weights uniformly over the 236 fives,
and finally use the clique of fives. All used edges are tight.
Thus $E=3/4$.

At $p=1200$ the ordinary fifth-root candidates give at most
$H_5(1200)+2=143402$. A canonical extra-level list has weight
$W\le4\cdot1201$, so its normalized price is at least
$`1201-4\cdot1201\sigma>1200.99`$. It cannot fit.
This example compares only the fifth-root candidates.
