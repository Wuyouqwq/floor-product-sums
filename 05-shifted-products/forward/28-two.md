# XXVIII A. The 32 ordinary tails over the second root

Use the setting of [the ordinary columns](26-ordinary.md), with
$d=2$, $z=z_2$, $p+v=2(k+u)/z$. Each score graph is minimized
**separately** after removing isolates. Delete all exact copies of $z$
from that minimum and write
```math
t_i=zy_i=b_i+e_i,\qquad b_i=f(zy_i),\quad
S=\sum b_i,\qquad E=\sum e_i,\qquad q_{ij}=f(y_i y_j).
```
We assume the mass limit is $\delta_{\sqrt2}$ and $2m+S=p$, where
$m$ is the number of deleted copies. Put $`g=\sum_{i<j}q_{ij}-H_2(S)`$.
The result below holds eventually on every such winning sequence
with $k\to\infty$, $`c>0`$, $ck=O(1)$.

**Theorem.** The following 32 words give all canonical tails, and
each occurs. Letters denote actual normalized coordinates $y_i$.
Use $-$ for the empty word. Set
```math
h=a_3/z,\qquad r=z_3,\qquad w=z_5,\qquad
t=\sqrt{a_2+a_4},\qquad o=1,
```
```math
\begin{array}{c|cccccccccccc}
 &A&B&C&D&F&G&J&R&L&M&V&X\\ \hline
 y&1/z&1/h&a_2/h&a_4/h&a_5/h&a_4/F&a_3/D&
  1/w&a_2/w&a_4/w&a_2/t&a_4/t
\end{array}
```

| $g$ | Words |
|---:|---|
| 0 | $-, A, Bh, AA, Ch, Dh, BAh, Bhh, CCh, ADh, Lww, GhF, Dhh, CChh, ChhF, wwww$ |
| 1 | $oo, rr, Rww, ooh, Arr, VXt, Mww, AArr, LLww, oohh, AJDh, Lwww, JDhh, wwwww$ |
| 2 | $Lwwww$ |
| 3 | $wwwwww$ |

For a fixed budget keep precisely the words with
```math
m=(p-S)/2\in\mathbb Z_{\ge0},\qquad
(2/z)\sum y_i-S\le v,\qquad H_2(p)+g=\widehat F_c(k+u).
```
Append $m$ copies of $z$. At most **five distinct coordinates** occur,
including $z$. Only $AJDh$ reaches five. Its labels are $1,2,2,3$
and its six tail demands in order $12,13,23,14,24,34$ are $1,1,3,1,3,4$.
Even the zero-increment row has 16 graphs across both parities.
For one budget the sharp counts within this column are as follows.

| $g$ | $p$ even | $p$ odd |
|---:|---:|---:|
| 0 | 11 | 5 |
| 1 | 11 | 3 |
| 2 | 0 | 1 |
| 3 | 1 | 0 |

These are the counts by label-sum parity in the word table.

## 1. A short reduction with ties retained

The bounded-tail result in Part XXVI D gives $E\le v+O(\delta)$
and $g=O(1)$. In fact $(1-v)/\delta\to\infty$. Otherwise a bounded
number of labels 1 in Part II, (2), gives $H_2(p+1)-O(1)$ and beats
this score. Hence $`E<1`$. Since $H_2(p)$ is affordable, $g\ge0$.
The explicit offers in Part II, §1.1, give the following strict upper
bounds $`1000E<r_0`$.

| $g$ | $p$ even | $p$ odd |
|---:|---:|---:|
| 0 | 752 | 812 |
| 1 | 974 | 915 |
| $\ge2$ | 1000 | 1000 |

Indeed the four next prices in the first two rows tend respectively
to $`17\sqrt{10}/5-10,\ 5\sqrt{10}-15,\ 6\sqrt{10}-18,\ 22\sqrt{10}/5-13`$. Each lies strictly between $(r_0-1)/1000$
and $r_0/1000$. The argument needs just the constructions.

Write $n_b$ for the number of labels $b$ and $`m_*`$ for the largest
label, or zero for an empty tail. Every even label $b$ needs
```math
\sum_{j\ne i}(q_{ij}-bb_j/2)\ \ge\
\begin{cases}1& b=0,2,\\ b(b-2)/4& b\ge4.\end{cases}             \tag{1}
```
At zero use nonisolation. At two the vertex lies strictly above $z$
and must have a demand above $b_j$ somewhere, or it could be lowered.
For $b=2l\ge4$ replace it by $l$ main copies. This is affordable
because $`a_{2l}\ge l a_2`$. Maximality gives (1), **including equality**.

For $b=2,4$ choose a vertex of least error $`x>0`$ in its class.
Select positive units on its row totaling $b/2$, counting a partner
only once in the set $J$. If $a$ selected partners have label $b$,
then
```math
1\gt E\ge(n_b-a)x+\frac{b-x\sum_J b_j}{b+x}.
```
Here $`t_it_j\ge2q_{ij}`$. Rearranging gives
$`b n_b<1+(b/2)\max(2b,m_*)`$. Also $`2n_0<m_*+1`$ since a zero
needs $`e_i(m_*+1)>2`$.

Put $`x=n_1,\ y=n_2,\ z'=n_3,\ P=S\bmod 2`$ and
$`U=\sum_{b\ge5} b(b-4)n_b`$. For each pair write
$`L_{ij}=t_i t_j-2q_{ij}\ge0`$. Expanding the score gives
```math
4g\lt \sum b_i(4-b_i)+1-P
      -2\sum b_i e_i-\sum e_i^2-2\sum_{i\lt j} L_{ij}.
```
On odd-odd pairs $`L_{ij}\ge1-(t_i t_j-b_i b_j)`$.
Keeping this estimate on the threes only costs at most
$6(z'-2)_++1$ beyond $-z'(z'-1)$ after including their diagonal
errors. Among ones there is at most one positive edge. Two disjoint
edges cost at least $4\sqrt2-4$ in error, and two sharing an endpoint
of error $a$ cost at least $a+2(1-a)/(1+a)\ge1$. At $g=0$ there
is no such edge since $`2\sqrt2-2>0.812`$. Thus, with
$A_0=4y+2-P-U$,
```math
4g\lt A_0+x(4-x)+3z'-z'(z'-1)+6(z'-2)_++4\,\mathbf1_{g\gt 0}.       \tag{2}
```
Alternatively apply the odd-odd estimate to the ones and threes
together. The linear errors after including the diagonal terms
are at most $2(x+3z'-2)_+$, and the quadratic errors at most 1.
This gives
```math
4g\lt A_0+(x+z')(4-x-z')+2(x+3z'-2)_+.                         \tag{3}
```

The separate terms in $x,z'$ in (2) have maxima 4 and 13.
For $`m_*\ge9`$ the right side is at most
$`23+2m_*-m_*(m_*-4)<0`$. Hence $`m_*\le8`$ and $`n_2,n_4\le4`$.
Also $4n_2-U\le8$, so (2) gives $`x\le7,\ z'\le10`$.
Finally $`U<39`$.

## 2. The integer certificate

Run [lowlist-graphs.py](lowlist-graphs.py) with
[lowlist-search.py](lowlist-search.py) in the same directory.
Both use only Python integers and the standard library.
They enumerate the preceding bounds and (2)–(3), using $g=2$
as a lower bound throughout the last bucket.

| Bucket | Label lists | After first grid | Demand lists | After second grid |
|---|---:|---:|---:|---:|
| 0 | 7836 | 16 | 47 | 18 |
| 1 | 6079 | 20 | 860 | 18 |
| $\ge2$ | 3481 | 14 | 8950 | 12 |

Here are the details justifying coverage. Sort by increasing $t_i$.
Put $`l_i\le\lfloor D e_i\rfloor\le u_i`$, using $D=128$ first
and $4096$ on a fixed demand list. The sum of the integer parts is
at most $\lfloor(Dr_0-1)/1000\rfloor$. Increase lower bounds and
decrease upper bounds by ordering within equal labels. If $s$
units remain after subtracting all lower bounds, the upper bound
at position $i$ is at most $`(s+\sum_{j=i}^r l_j)/(r-i+1)`$,
where $r$ ends that label class. Bisect any nontrivial interval
until a surviving cell is found or all branches fail.

For $`x=b_i\le y=b_j`$, the upper demand is at most
```math
\min\left(\left\lfloor
\frac{(Dx+u_i+1)(Dy+u_j+1)-1}{2D^2}\right\rfloor,
\left\lfloor\frac{xy+y-\mathbf1_{x\ne y}}2\right\rfloor\right).
```
Indeed $`t_it_j-xy<y`$ for $`x<y`$ and $`<y+1/4`$ otherwise.
The first grid rejects insufficient total scores or rows (1).
For surviving labels enumerate monotone integer demands satisfying
(1) and the score test. The lower bound $\lfloor xy/2\rfloor$
holds except that we subtract one for $x=1$, even $y\ge4$.
At odd $xy$ use continuity, and at positive even $xy$ use
$`a_x a_y-a_2 a_{xy/2}=(2-x)(2-y)\delta(1+\delta)/2`$.
On the second grid each demand also gives
```math
l_i\ \ge\ \left\lfloor\frac{2q_{ij}D^2}{Db_j+u_j+1}
                          \right\rfloor-Db_i
```
as a permissible tightening, by the open upper endpoint at $j$.
The script uses the grids only to discard impossible cases.

The certificate checks the 32 displayed words by multiplying
squared coordinates. Each comparison at $\delta=0$ is strict
or a threshold identity, verified as an identity of products
of $`2,a_2,a_3,a_4,a_5`$. It also bounds each limiting offset
strictly below $(r_0-1)/1000$ by integer square roots.

## 3. Removing the other 16 cases

Nine remaining graphs each have a last label 3 joined by demands
$2b_i$ to earlier labels with sum at least 4. If its error is $x$,
then $`E\ge x+4(1-x)/(3+x)>1`$, impossible.

For the other seven use a simple minimum certificate. At proposed
coordinates put nonnegative weights on tight demand edges and on
tight lower bounds $`y_i\ge a_{b_i}/z`$. If the incident weights
at every vertex sum to $y_i$, these coordinates minimize the sum.
Indeed multiplying the logarithmic constraints by their weights
gives $`\sum y_i\log(y'_i/y_i)\ge0`$ for any competitor, so
$`\sum y'_i\ge\sum y_i`$.

Six graphs in the next table lack the indicated demands of a
higher-scoring word, each reduced by one. The numbering is in
word order.

| Higher word | Weakened edges |
|---|---|
| $Lwww$ | $12$ |
| $wwwww$ | $12$ |
| $Lwwww$ | $12$ or $23$, separately |
| $wwwwww$ | $12$ or both $12,13$ |

Their minima are at least the higher prices. For equal $w$'s
use a cycle avoiding the weakened edges with weights $w/2$.
With $L$ and one weakened high pair, distribute $L$ equally among
the highs and complete their equal residual weights on a cycle.
If one edge from $L$ was weakened, distribute $L$ equally on the
other $n-1$ highs, $n=3,4$. Distribute the uncontacted high's
weight $w$ equally on these same highs. Their common remaining
weight $w-(L+w)/(n-1)$ is positive and can be completed on the
clique, using just the single edge for two vertices.

The seventh graph has labels $1,3,3,3,3,5$. It requires 5 on
the four-high clique and 2 and 8 from those highs to the two
outside vertices. Use $L,w,w,w,w,a_8/w$ and distribute both
outside weights equally over the four highs, completing on their
clique. The remaining outside pair scores 3. Since
$`a_2+a_8=2a_5`$, this price equals that of $wwwwww$ with the
same label sum 18. In all seven cases the higher score would
be affordable, a contradiction.

## 4. Minimum mass and sharpness

For the listed words the same weight test proves minimality.
Use lower bounds at $A,h$, the single mutual edge on $oo$ or
$rr$, and on a clique of $w$'s distribute each outside weight
equally over the clique and complete its common positive residual
weight internally. These instructions apply separately on disjoint
parts of a word, with all unused edges receiving zero weight.

* Attach $B,C,D$ to $h$ with their full weight, leaving the
  balance on its lower bound. This works also for two copies of
  $C$ since $`2C<h`$. In $ChhF$ split both $C,F$ equally between
  the two $h$'s, using $`C+F<2h`$.
* In either chain $GhF$ or $JDh$, take the path in order
  $(G,F,h)$ or $(J,D,h)$. For $(a,b,h)$ give the first edge
  weight $a$, the second $b-a$, and the last lower bound
  $h-b+a$. All are positive.
* In $VXt$ give the two edges to $t$ weights $V,X$ since
  $V+X=t$.

All strict inequalities here hold at $\delta=0$ and persist.
The main clique is fixed at $z$ in the full minimum by Part XXVI D,
§4. Uniqueness makes the 32 patterns distinct up to permutations.

Finally fix one nonempty gain and parity class. Take $v$ strictly
between the largest limiting price in that class and the next
limiting price, taking 1 as the upper endpoint for $g\ge2$.
This is possible by the strict clearance in §2.
Put $c=k^{-2}$ and choose $p$ of that parity with
$p/\sqrt2-k$ in a small interval just
above $(\sqrt2-1)/2$. Set $k+u=(p+v)z/2$. Then
$H_2(p)-C(k)\gg k$ and $`u<\sqrt2-1/2`$ with fixed clearance
if the interval is sufficiently close to its left endpoint.
For $d=3,5,6,7$ keep $`\{d(k+u)/z_d\}`$ in fixed open intervals
near one but bounded away from one. All these choices hold
simultaneously for arbitrarily large $k$ by Kronecker's theorem
on the independent frequencies $1/\sqrt2,\sqrt3,\sqrt5,\sqrt6, \sqrt7$ together with 1. Indeed the first phase fixes $p$ and
$u$ to any desired small tolerance in the indicated range,
and the others then admit open intervals. Each other ordinary
numerator loses a positive multiple of $k$ to $C(k)$, since
$`(\sqrt d-1)/2+1/\sqrt d>\sqrt2-1/2`$ for $`d>2`$.
Every extra numerator needs order $k^2$ deficit weight in
Part II, (2), and has only $O(k)$ available. The stable and
fourth-root gains are bounded. Thus Part II's exact envelope
gives precisely $H_2(p)+g$. All words in the class then occur
at that same budget.

## 5. A five-coordinate example adjacent to the first missing score

Take $c=10^{-6}$, $p=484$ and $k=342$. The word $AJDh$
has the following realization, with the displayed order on its tail
```math
z^{[238]},\qquad
1/z,\quad a_3^2/(a_4z),\quad a_4z/a_3,\quad a_3/z .
```
The six tail edges in lexicographic order have scores
$1,1,1,3,3,4$. With label sum eight the score is
$H_2(484)+1=58323$. The clique is fixed even in the free
minimum by the same twin argument, since its mass exceeds that
of the tail. The chain certificate above applies at this shift.

All three prices below are normalized. The plateau starts at the
first one. The second is the price of this graph. At the third the
score increases from 58323 directly to 58325.
```math
\begin{array}{c|r}
 237z+3z_5+a_2/z_5 &342.7713319708\ldots\\
 238z+1/z+a_3^2/(a_4z)+a_4z/a_3+a_3/z &342.8879493221\ldots\\
 233z+6z_5 &342.9282556425\ldots
\end{array}
```
Check the two endpoints with [the direct forward formula](19-main.md)
or [the exact jump table](jumps.py) in row 342. The extra check
in [graph_templates.py](graph_templates.py) tests these three prices,
both adjacent jumps and all six tail scores using exact arithmetic.
This shows concretely how a five-value canonical list enters **inside**
a plateau. The upper endpoint is the shared price of the first
unshifted miss and its successor, as in [Part XXIII](23-zero.md).
