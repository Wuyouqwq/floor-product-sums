# An exact bounded list for the joint limit

**Current scope.** The [all-target theorem](../all-targets.md)
and [two-index argument](../sharp/one-table.md) now give a direct
forward formula for every shift and every sum. This chapter retains
the independent asymptotic proof and the full list of test vectors.
For $k\ge12$ take the stable result, the 28 fixed tails and at most
ten integer evaluations. At $k=21$ include the special list for 213
if affordable. For $k\le11$ use the early tables. Section 8 records
the arithmetic and the current query interface.

Use $`0<c<1`$, $a_j=(j-c)/(1-c)$ for $j\ge1$, $a_0=0$,
$f(v)=\lfloor(1-c)v+c\rfloor$ and $C(k)=k(k-1)/2$. Write $S=k+u$
with $k$ integral and $`0\le u<1`$. The goal is to maximize
$`B=\sum_{i<j}f(y_i y_j)`$ over finite vectors of sum at most $S$.
The stable term is $C(k)+P_c(u)$ as in the
[stability-window theorem](stability-window.md).
We allow $c$ to depend arbitrarily on $k$.

**Theorem.** There exists an absolute $`k_*`$ such that, for every
$`k\ge k_*`$, all $`0<c<1`$ and all $`0\le u<1`$, the maximum is the
largest of at most **105 values** specified in Section 1.
The proof below establishes existence. The [first exact block](../maxgain/first-anchor.md)
and [mixed rescaling](../maxgain/mixed-rescaling.md) give the sufficient
bound $`k_*=10^{12}`$. An [earlier independent route](quantitative-tails.md)
gives $10^{49}$. The [integer menu](../cert/integer-menu.md)
reduces evaluation to **39 values**. The formula specifies maximizing
constructions and allows ties. For the minimum sum at a given score see
[the seven-row theorem](../seven-rows.md).

The count is one stable term, 28 fixed tails and two evaluations
of each of 38 integer profiles. The latter allow arbitrarily
many entries of size $1/\sqrt{a_d}$ just below the next lattice
point. This is where a direct translation of the 52 families
for $c=0$ would miss part of the answer. The proof uses the
computer-assisted local theorems for the ordinary floor, listed
in Section 5. The short enumeration of integer profiles is
[reproducible separately](residue_profiles.py).

The [exact-arithmetic query](query_catalogue.py) evaluates this
list for rational inputs and prints a maximizing witness. Section 8
describes the proof used for finite inputs.

## 1. The list

Always include $C(k)+P_c(u)$. If $ck\ge L=6-2\sqrt2$, it suffices
to keep this term. Otherwise set
```math
Q_d=\sqrt{a_d},\quad X_d=dS/Q_d,\qquad
H_d(M)=\frac{M^2-dM+r(d-r)}{2d},\qquad r=M\bmod d .
```
In a row indexed by $d$, abbreviate $Q_d$ to $Q$.
A superscript in square brackets denotes repetition.

### 28 fixed tails

For each tail $Y$ in the table, append
$n=\lfloor(S-\sum Y)/Q\rfloor$ copies of $Q$ whenever $n\ge0$.
Evaluate the actual score
```math
dC(n)+n\sum_{y\in Y} f(Qy)+\sum_{i\lt j}f(Y_iY_j).
```
Define $`h_d=a_{d-1}/Q_d`$ and $`l_d=1/h_d`$.

| $d$ | Tail $Y$ | Choices | Count |
|---:|---|---|---:|
| 2 | $`(Q_5^{[a]},a_2/Q_5)`$ | $a=3,4$ | 2 |
| 2 | $`(Q_5^{[a]})`$ | $a=5,6$ | 2 |
| 3 | $`(l_3,h_3^{[a]})`$ | $a=2,3,4$ | 3 |
| 3 | $`(\sqrt{a_2/a_3},\sqrt{a_3/a_2}^{[2]},\sqrt{a_2a_3})`$ | | 1 |
| 4 | $`(l_4,h_4^{[a]})`$ | $a=2,4$ | 2 |
| 4 | $`(l_4^{[2]},h_4^{[a]})`$ | $a=3,5$ | 2 |
| 5 | $`(l_5,h_5^{[a]})`$ | $a=2,3,4,5$ | 4 |
| 5 | $`(l_5^{[2]},h_5^{[a]})`$ | $a=4,5,7$ | 3 |
| 5 | $`(Q_2^{[a]},(a_2/Q_5)^{[b]})`$ | $a=3,4$, $b=0,1$ | 4 |
| 6 | $`(l_6^{[2]},h_6^{[a]})`$ | $a=3,4,5,6,7$ | 5 |

### 38 integer profiles

Each string lists its single-digit labels $b_i$. A dash is the
empty string.

| $d$ | Strings | Count |
|---:|---|---:|
| 2 | — | 1 |
| 3 | — | 1 |
| 5 | —, 23 | 2 |
| 6 | —, 23, 223, 233, 234, 2233, 2234, 22233, 2334, 22333, 22334, 222333, 23334, 223334, 2223334, 2233334, 22233334 | 17 |
| 7 | —, 24, 224, 333, 244, 335, 2244, 22244, 2444, 33333, 22444, 33335, 24444, 224444, 2224444, 3333335, 2244444 | 17 |

For each string put
```math
p=\sum b_i,\quad A=\sum(d-b_i),\quad
J=p(d-p)+2d\sum_{i\lt j}\lfloor b_i b_j/d\rfloor .
```
For $M=\lfloor X_d\rfloor$ and $M=\lfloor X_d\rfloor+1$,
choose the integer $\ell$ closest to $d/2-p$ subject to
```math
0\le\ell\le M-p,\qquad \ell\equiv M-p\pmod d,\qquad
M-\frac{c}{d-c}\big(A+(d-1)\ell\big)\le X_d .
```
Omit infeasible choices. The score is
```math
\frac{M^2-dM+J+\ell(d-2p-\ell)}{2d}. \tag{1}
```
The entries are $(M-p-\ell)/d$ copies of $Q$, $\ell$ copies of
$1/Q$, and one $`a_{b_i}/Q`$ per label. Thus the constraint is
the exact cost, and (1) is a concave quadratic on the allowed
progression. Indeed, when $`1\le i,j<d`$,
```math
f(a_i a_j/a_d)=
\left\lfloor\frac{ij}{d}+
\frac{c(d-i)(d-j)}{d(d-c)}\right\rfloor
=\lfloor ij/d\rfloor
```
for all sufficiently small $c$, as holds uniformly when $`ck<L`$.
Summing the scores proves (1).

## 2. Which main entries can occur?

We give a subsequence proof. Suppose the theorem fails with
$k\to\infty$. The listed constructions are feasible for large $k$,
including the stable term by Section 1 of the
[stability-window proof](stability-window.md). Take a maximizing
vector of minimum sum $T$. Pass to subsequences throughout, writing
$`ck\to\lambda\in[0,\infty]`$. That proof gives the tight-edge
multiplier condition and
```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt j}(y_i y_j-f(y_i y_j))
\le3k+1,\qquad T=k+O(1).
```
The probability measures assigning mass $y_i/T$ to $y_i$
converge weakly along a subsequence. Their limit is supported
on $`[1,\infty)`$, and any two support points, including a point
paired with itself, have integral product. Thus all support
points are positive integer multiples of a common squarefree
square root. When $\lambda=\infty$ the inequality
$v-f(v)\ge c(v-1)$ for $v\ge1$ excludes every support point
above 1. We handle concentration at 1 below. If $`\lambda<\infty`$
and $ck\ge L$ along the sequence, the stability-window theorem
already applies. We may therefore assume $`ck<L`$ in the
finite-$\lambda$ case.

### An inequality retaining the rounding on every row

Here we use the mass argument of
[the joint-limit proof, Section 2](../scaling/joint-limit.md)
with a strict comparison on the larger multiples.
For finite $\lambda$, choose groups with labels $s_i$ at the
support points and actual coordinates $`y_i=s_i+v_i`$ satisfying
```math
y_i\ge\sqrt{a_{s_i^2}},\quad v_i=o(1),\quad
y_i y_j\lt s_i s_j+1,\quad \max s_i=o(k).
```
Their union $G$ carries all but $o(k)$ mass. To see this, first
retain finitely many support points and shrinking neighborhoods.
In a sufficiently small neighborhood of a fixed $s$, any two
entries below $\sqrt{a_{s^2}}$ have loss at least $1/2$ on
their edge, hence there are only $O(\sqrt k)$ such entries.
Increase the finite cutoff sufficiently slowly and shrink the
neighborhoods so that the displayed conditions hold uniformly.

Put $`U=\sum_G v_i`$, $Z=U+S-T$ and $`W=\sum_{i\notin G} y_i=o(k)`$.
Internal losses in $G$ sum to at least
$`(\sum_G s_i-\max_G s_i)U`$, so $U=O(1)$ and $Z=O(1)$.
For limiting mass fractions $\pi_s$ we have
```math
\liminf\frac{Z}{ck}\ge\liminf\frac U{ck}
\ge \frac12\sum_s\pi_s(1-s^{-2}). \tag{2}
```
This follows first for any fixed finite list by expanding the
thresholds, and remains valid when $ck\to0$ since $`c>0`$.
Write $I=u-(B-C(k))/k$. Bounding the loss from row $i\in G$
to the complement by $`\{y_iW\}`$ and retaining the diagonal gives
```math
I\ge\sum_{i\in G}\frac{s_i}{k}
\left(\frac{s_i-1}{2}+Z+\frac{\{y_iW\}}{s_i}\right)-o(1).
\tag{3}
```
Indeed $I=(S^2-2B)/(2k)-1/2+O(1/k)$ and
$`\sum_G s_i=(1+o(1))k`$.
For any $b\le Z$ and $`v_iW\le s_i(Z-b)`$,
```math
Z+\frac{\{y_iW\}}{s_i}\ge b+\frac{\{s_i(S-b)\}}{s_i}.
\tag{4}
```
In fact $`y_iW\equiv s_i(S-Z)+v_iW\pmod1`$, since
$`s_i\sum_G s_j`$ is integral. The expression on the right of this
congruence is at most $s_i(S-b)$, proving (4) by comparing floors.
If $Z-b\ge\epsilon Z$ for fixed $`\epsilon>0`$, the condition
fails on at most $o(k)$ rows of each fixed label, by
$`\sum_G v_i W=UW=o(k)Z`$. If $Z=0=b$, it holds identically.

For $`d\in\{2,3,5,6,7\}`$ put
```math
b_d=S(1-\sqrt d/Q_d),\qquad
\tau_d(\lambda)=\frac{\sqrt d-1}{2}+\frac{\lambda}{2}(1-1/d).
```
The construction of $\lfloor X_d\rfloor$ units using $Q_d$ and
at most $d-1$ copies of $1/Q_d$ gives score
$`H_d(\lfloor X_d\rfloor)`$. Hence
```math
I\le\frac{\sqrt d-1}{2}+b_d+
\frac{\{X_d\}}{\sqrt d}+O(1/k).
\tag{5}
```
In particular $I\le\min(1,\sqrt2-1/2+\lambda/4)+o(1)$.
A smallest support point at least 3 is impossible, since then
(2) and (3) give $I\ge1+4\lambda/9-o(1)$, contradicting (5)
or the stable lower bound.

For nonintegral support all points are $m\sqrt d$, for one
$`d\in\{2,3,5,6,7\}`$, allowing $\sqrt8=2\sqrt2$. If any $m\ge2$
occurs, (2) gives $Z-b_d\ge\epsilon Z$ for some fixed
$`\epsilon>0`$, since $b_d/(ck)\to(1-1/d)/2$. Use (4) with
$b=b_d$ on every fixed label. Compared with the right side
of (5) without its error, the cost in (3) on a row
$s_i=m\sqrt d$ exceeds it by at least
```math
\frac{(m-1)\sqrt d}{2}
-\frac{\lfloor m\{X_d\}\rfloor}{m\sqrt d}
\ge (m-1)\left(\frac{\sqrt d}{2}-\frac1{m\sqrt d}\right).
```
This is strictly positive for $m\ge2$. A fixed positive mass
fraction on any such label contradicts (5), by first summing
over finitely many labels and then taking the cutoff to infinity.
Thus the nonintegral limit must concentrate at $\sqrt d$.
For integral support use (4) with $b=0$. The row bound for
an integer $m$ is
$u+(m-1)/2-\lfloor mu\rfloor/m$, at least $u$, with a uniform
strict gap for $m\ge3$. Thus the only possibilities are
$1,2$, and $I=u+o(1)$.

## 3. Why integer mixtures do not improve the stable term

We use a transfer observation. For the ordinary floor, suppose a
vector of integer-part sum $A$ and fractional sum $`E<1`$ has score
$C(A)+K$ with $`K>0`$. By the deletion argument in Section 1 of
[the stability-window proof](stability-window.md), one can reduce
it to $A'\le190$ with fractional sum at most $E$ and gain at least
$K$. Put $\delta=c/(1-c)$. Multiplying this reduced vector by
$1+\delta$ preserves all former integer edge requirements under
$f$, as well as the integer requirements against 1. If
$`E+191\delta\le u<1`$, these latter scores cannot increase, so
$P_c(u)\ge K$. In particular, an available margin of order $ck$
suffices whenever $c\to0$.

If the limit concentrates at 1, the multiplier condition gives
$k-o(k)$ exact ones, since entries in $(1,1.1)$ cannot meet
$`[1,1.1)`$ on tight edges. With $`b_i=f(y_i)`$ and $`e_i=y_i-b_i`$,
the losses to ones give $\sum e_i=O(1)$. Thus
$r=k-\sum b_i$ is a bounded nonnegative integer. When $r=0$ the
stable term suffices. Otherwise, writing
$`g_{ij}=f(y_i y_j)-b_i b_j`$, edges to ones have $g_{ij}=0$
and the sum of gains on other edges is at most $o(k)$, by
$`g_{ij}\le b_i e_j+b_j e_i+e_i e_j`$ and the $o(k)$ nonunit mass.
This cannot pay $C(k)-C(k-r)=rk+O(1)$.
This also treats $\lambda=\infty$.

Suppose both 1 and 2 occur in the limiting support. In (3) retain
as $G$ only labels $j=1,2$ with
$`0\le v_i=y_i-j\le k^{-2/3}`$, still requiring
$`y_i\ge\sqrt{a_{j^2}}`$. The complement has mass $W=o(k)$ since
$U$ was bounded. Redefine $U,W$ for this choice. We still have
$`U\gg ck>0`$ by the positive fraction of label 2.
Choose a coordinate $t$ from the larger half by size of the
label-1 group such that
```math
t-1=O(U/k),\qquad E_{\rm exc}=\sum_{i\notin G}(t y_i-f(t y_i))=O(1).
```
Indeed both bounds follow simultaneously by averaging
$k(t-1)/U$ plus the incident loss to the complement over this half.
Set $b_i=j$ on $G$ and $`b_i=f(t y_i)`$, $`e_i=t y_i-b_i`$ outside.
Then $r=k-\sum b_i=O(1)$, and
```math
E_{\rm exc}=T-k+r-U+(t-1)W\le u+r-(1-o(1))U .
\tag{6}
```
Thus $r\ge0$. On $G$ there are no positive gains relative to
$`b_i b_j`$. On the complement the upper bound on total gain is
$O(E_{\rm exc} W)=o(k)$ since $t\ge1$.

For a row of label $j$ in $G$, the gain against the complement
is at most $`\lfloor j E_{\rm exc}+v_i W\rfloor`$. With
$h=\min(1,U/2)$ this is bounded by
$jr+j-1+v_i W/h$ by (6). Indeed, put $x=v_iW$. For $`x<h`$
the expression inside the floor is strictly below $jr+j$.
For $x\ge h$ use $1-jU/2\le1-h\le x(1/h-1)$.
The errors sum to $UW/h=o(k)$, and $j-1=C(j)$
for $j=1,2$. But a positive fraction of label-1 entries have
$y_i\le t$, so their gain against every outside entry is
nonpositive. If $r\ge1$ this saves a positive multiple of $k$
compared with the preceding upper bound. After subtracting the
diagonal costs $\sum C(b_i)$ the gain is then strictly less
than $C(k)-C(k-r)$, a contradiction.

Hence $r=0$. Along this sequence $E_{\rm exc}$ is bounded away from 1.
This follows from $U\gg ck$ if $`\lambda>0`$, and from
$u=I+o(1)\le\sqrt2-1/2+o(1)$ if $\lambda=0$.
For an edge from $G$ to the complement the gain is at most
$`j e_s+v_i y_s=j e_s+o(1)`$, uniformly since
$\max y_s=O(\sqrt k)$. Label 1 therefore has no positive gain.
Label 2 can gain at most one unit against at most one neighbor,
because each such neighbor needs $e_s\ge1/2-o(1)$.
All these gains are covered by $C(j)$. The remaining score
improvement over $C(k)$ is at most the ordinary-floor gain on
the vector $`(t y_i)_{i\notin G}`$, whose total fractional part is
$E_{\rm exc}$. By (6) the transfer observation applies, a contradiction.

## 4. Pure limits and bounded exceptional vectors

Only concentration at $\sqrt d$ for $`d\in\{2,3,4,5,6,7\}`$
remains. There are $n=(1+o(1))k/\sqrt d$ exact copies of $Q=Q_d$.
Indeed, entries just below $Q$ number $O(\sqrt k)$ by their
mutual losses, and entries just above $Q$ have no tight edges to
$`[Q,\sqrt d+\epsilon]`$ for small fixed $`\epsilon>0`$.
Use the multiplier condition as before.

On the remaining entries, called the tail, put
```math
t_i=Qy_i,\quad b_i=f(t_i),\quad e_i=t_i-b_i,\quad
E=\sum e_i,\quad V=\sum y_i=o(k),\quad M=dn+\sum b_i .
```
Losses to the exact copies give $E=O(1)$. Since $`t_i\ge b_i`$
and $Q^2\ge d$, the tail score is at most
$(\sum b_i+E)^2/(2d)$. Hence
```math
B=H_d(M)+\Delta,\qquad \Delta\le o(k).
```
We have $`M=\sqrt d\,k+O(1)`$ and
$X_d\ge M+E+o(1)$ by the cost and $cV=o(1)$.
Expanding $H_d(M)$ and using (5) gives
```math
E\le \sqrt d\bigl(I-\tau_d(\lambda)\bigr)+o(1)
\le \sqrt{2d}-d/2+o(1). \tag{7}
```
In particular $\limsup E\le1$ for $d=2$, and the upper limits
for $d=3,4,5,6,7$ are strictly below $0.95,0.829,2/3,7/15,1/4$,
respectively.

For $d=4$, since
$2T=M+E+(Q-2)(2n-V)$, we have $M\le2k+1$.
If $M\le2k$, then $H_4(M)\le C(k)-\Omega(k)$, impossible.
Thus $M=2k+1$ and $H_4(M)=C(k)$. If exactly one $b_i$ is odd,
use the ordinary-floor vector consisting of $n$ copies of 2 and
the entries $t_i/2$. Its integer-part sum is $k$ and its score
is at least $B$ by direct comparison on each edge. Its total
fractional part is $(1+E)/2\le u-\Omega(ck)$. Thus Section 3
again applies. We may assume at least three odd $b_i$ when $d=4$.

### Vanishing error

First suppose $E\to0$. For any $d$ split each class $b=dh+r$,
$`0\le r<d`$, into $h$ copies of $Q$ and, if $`r>0`$, one $a_r/Q$.
The cost cannot increase since $`h a_d+a_r\le a_b`$. Cross scores
to original copies of $Q$ are unchanged. The new score between
two split groups is $`\lfloor b_i b_j/d\rfloor`$. Any positive loss
of $a$ units requires
```math
a/d\le y_i y_j-b_i b_j/d\le(b_i e_j+b_j e_i+e_i e_j)/d.
```
For $`b_i,b_j\le d`$ this is impossible. For $`b_i\le d<b_j`$
a loss is $`O(b_j e_i)`$ by the integer gap, since the other
terms are uniformly $o(1)$. For two classes above $d$, sum the
bound directly. Thus, if $`R=\sum_{b_i>d}b_i>0`$, all losses total
$O(RE+E^2)=o(R)$ and are paid by the internal scores
$dC(h)+hr\ge b/(d+1)$ for each $`b>d`$. When $R=0$ no loss occurs.

For $d\ne4$ the result is an integer profile, initially with
arbitrary multiplicities, treated in Section 6.
For $d=4$ we already have $M=2k+1$, and the ordinary-floor
$d=4$ bound of Section 5 excludes positive gain when $`E<1/3`$.

### Positive error forces bounded tail size

Pass to a subsequence with $`\lim E>0`$. Then $X_d\ge M$ for
large indices, so $H_d(M)$ is feasible. We may assume
$\Delta\ge1$, since the ordinary integer construction is among
the profiles before pruning for $d\ne4$, and $H_4(M)=C(k)$.

Put $r=M\bmod d$, $m=\max b_i$ and
$`g_{ij}=d f(y_i y_j)-b_i b_j`$. Then
```math
\begin{aligned}
0\lt 2d\Delta+r(d-r)
&=\sum_i b_i(d-b_i)+2\sum_{i\lt j}g_{ij},\\
g_{ij}&\le b_i e_j+b_j e_i+e_i e_j .
\end{aligned} \tag{8}
```
First, the number of tail entries of class $d$ is $O(1+m)$.
For those with $`e_i>1/(4(m+2))`$ this follows from $E=O(1)$.
The others are strictly above $Q$ and cannot meet a copy of $Q$
tightly. Any positive tight edge from such an $i$ to a tail entry
$j$ must have score at least $b_j+1$ since $`y_i>Q`$. Therefore
$`d\le g_{ij}\le d e_j+e_i t_j\le d e_j+1/4`$.
At most one $j$ can satisfy this for large indices since
$E\le1+o(1)$. The multiplier condition bounds the mass in this
part of class $d$ by that of the possible neighbor, proving the claim.

For $1\le b\le d+2$ with $d\nmid b^2$, let $h_b$ count
entries of that class with $e_i\le1/(4d+12)$. Two such entries
have $g_{ij}\le-1$ by (8) and the congruence modulo $d$.
Each $h_b$ differs from the full class size by $O(1)$. Thus
```math
0\lt E^2+\sum_i b_i(d+2E-b_i)-\sum_b h_b(h_b-1), \tag{9}
```
where the last sum uses just these classes. The classes
$b\ge d+3$ have coefficients at most $-\epsilon b^2$ for
some fixed $`\epsilon>0`$. For classes covered by the last sum,
the quadratic term bounds the class contribution above by
a constant minus a positive multiple of the squared class size.
The $O(1+m)$ term for class $d$ can be absorbed into the
large-class bound, increasing the constant. Class $6$ when
$d=4$ has a strictly negative coefficient since $`E<0.829`$.

There are only two remaining exceptional classes.

* For $d=2$, let $N$ be the number in class $4$. Its coefficient
  in (9) is at most $o(1)$. If $N\to\infty$, the preceding
  bounds force $`\sum_{b_i\ne4}t_i=o(N)`$, since the large-class
  sum of squares and the other small-class counts are $O(1)+o(N)$
  and class $0$ contributes at most $E$. Choose a class-$4$ entry
  with $e_i\le E/N$. Against other class-$4$ entries with
  $e_j\le1/10$ there is no positive gain by (8).
  The remaining partners have total $t_j$ of order $o(N)$.
  Hence the sum of the positive parts of $`f(y_i y_j)-2b_j`$
  is at most $2E+o(1)\le2+o(1)$, so at most 2 by integrality.
  Splitting $i$ into two copies of $Q$ creates an internal
  score of two and saves cost because $`a_4>2a_2`$, contradicting the
  minimum-sum choice.
* For $d=4$ consider class $2$. Entries of this class with
  $e_i\le1/(4(m+2))$ have $`g_{ij}\le2E+1/4<2`$ for every tail
  neighbor. Thus $g_{ij}\le0$ for even $b_j$ and $g_{ij}\le-2$
  for odd $b_j$. With at least three odd entries, their net
  contribution in (8) is at most $4-12=-8$ each, counting
  mutual edges just once. Remove these entries from the upper
  estimate before applying (9) to the rest. The remaining
  class-$2$ count is $O(1+m)$ and can again be absorbed.

Thus $m$ and all positive class counts are bounded. A class-$0$
entry must have a positive edge, so $`e_i=t_i\ge Q^2/(m+E)`$.
This bounds its multiplicity as well. The entire tail has
bounded dimension and bounded entries along the sequence.

We can now ensure $`E<1`$ even for $d=2$. Otherwise
$`X_d\ge M+E-(a_d-d)V/Q\ge M+1-O(c)`$ by bounded dimension.
Take the smallest integer $\ell\ge(d-c)V/((1-c)Q)$ congruent
to $M+1$ modulo $d$. This bounded number of copies of $1/Q$
ensures $M+1-c(d-1)\ell/(d-c)\le X_d$, giving an integer
profile of score $H_d(M+1)-O(1)$. This strictly beats the
current score $H_d(M)+O(1)$.

## 5. From ordinary equality cases to the shifted tails

We use the following local results for the ordinary floor, all
in the repository. The variables there are $t_i$ and the score
of a pair is $`\lfloor t_i t_j/d\rfloor`$.

* [Main entry $\sqrt2$](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md), for $`E<1`$.
* [Main entry $\sqrt3$](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md), for $`E<0.95`$.
* [Main entry 2](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md), for odd $M$ and $`E<0.829`$.
* [Main entry $\sqrt5$](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md), for $`E<2/3`$.
* [Main entries $\sqrt6,\sqrt7$](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md), for $`E<7/15,1/4`$, respectively.
* [Positive-offset equality cases](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md). We use its local arguments for each fixed $d$, including reverse splits. These arguments concern equality at a local offset threshold and do not require the corresponding row to win globally.

Append $n$ copies of $d$ to the ordinary tail $(t_i)$. Since
$`E<1`$, $`\lfloor t_i\rfloor=b_i`$, the total integer-part sum is
$M$, and the ordinary score is at least $B$ since $Q^2\ge d$.
Pass to a subsequence on which all tail labels, pair scores,
$\Delta$ and $M\bmod d$ are fixed. The local theorems apply by
(7). Let $\varepsilon$ be the ordinary minimum total fractional
part required to reach $H_d(M)+\Delta$ at this residue for
large $M$. For $d=4$ use the odd value $M=2k+1$ and fix its
residue modulo 4. We have $E\ge\varepsilon$.

In fact $\lim E=\varepsilon$. Take any ordinary equality pattern
of bounded size for the same requirement, filling the remainder
of $M$ with main entries. Their multiplicity changes by $O(1)$.
Every ordinary tail entry $x$ in the $t$ coordinates can be
replaced by $(1+\delta)x$ in the $Q y$ coordinates. This
preserves the required scores against $Q$ and within the tail,
since $(1+\delta)^2/Q^2\ge(1+\delta)/d$.
After multiplying the total cost by $Q$, the main contribution
beyond its integer labels changes by $O(c)$, while the new tail
error is at most $\varepsilon+O(c)$. A positive limiting excess
over $\varepsilon$ contradicts the minimum-sum choice. Thus
$`\varepsilon>0`$, eliminating all zero-offset cases and $d=7$.

Take a limit of the bounded tail coordinates. They stay positive
by the positive-edge condition, their integer parts remain
$b_i$ since $`\varepsilon<1`$, and they meet all limiting ordinary
edge requirements by closedness. Therefore the limit is one of
the ordinary positive-offset equality cases. Indeed, except at
$d=2$ with even $M$ and $\Delta=2$, the local tables exclude
$\Delta+1$ at that residue and $E=\varepsilon$. Thus preserving
$M,E$ forces equality at each merger in the reverse-split proofs,
providing the required maximality locally. The exceptional case
is covered directly by the ordinary $\sqrt2$ theorem.
No additional $d$
can remain in this limit. Indeed, a tail vertex tending to $d$
in the $t$ coordinates eventually scores at most $b_j$ against
each other tail entry, since the limiting $`t_j<b_j+1`$.
Replacing this vertex by $Q$ preserves the score and strictly
decreases its cost.

Here is the resulting ordinary list in $t$ coordinates, before
removing redundant choices. Put $z=\sqrt{10}$.

| $d$ | Ordinary tails | Multiplicities |
|---:|---|---|
| 2 | $`(z^{[a]},4/z)`$ or $`(z^{[b]})`$ | $a=3,4$, $b=5,6$ |
| 3 | $`(3/2,2^{[a]})`$ or $(2,3,3,6)/\sqrt2$ | $a=1,2,3,4$ |
| 4 | $`(4/3,3^{[a]})`$ or $`(8/3,3^{[b]})`$ | $a=2,4$, $b=3,5$ |
| 5 | $`(5/4,4^{[a]})`$ or $`(5/2,4^{[b]})`$ | $a=2,3,4,5$, $b=2,4,5,7$ |
| 5 | $`(z^{[a]},2^{[b]})`$ | $a=3,4$, $b=0,1$ |
| 6 | $`(12/5,5^{[a]})`$ | $a=3,4,5,6,7$ |

The entries $8/3,5/2,12/5$ may also split into equal halves.
All the limiting ordinary scores equal the required score,
except that six $z$ at $d=2$ give increment 3 at the threshold
for both 2 and 3. Consequently each limiting tail edge must
retain its ordinary score for the actual shifted vector, with
at most one unit missing on one edge in this exception. We now
minimize the shifted cost for these requirements. All the
displayed replacements have the stated main-edge labels and
tail scores for sufficiently small $c$, by substitution at the
tight products and continuity on the remaining ones.

* For $d=2$ the high entries have pairwise products at least
  $a_5$. Their sum $R$ is at least $aQ_5$ for $a$ high entries
  by summing the pairwise AM-GM bounds. For six entries with
  a possible deficient edge, take a perfect matching avoiding
  that edge. If the additional low entry occurs, it costs at
  least $a a_2/R$. The sum $R+a a_2/R$ is increasing on the
  indicated range, giving the first two rows of Section 1.
* For $d=5$ in the row involving $z$, the same AM-GM argument
  gives the high entries $Q_2$. An additional 2 requires
  $`a_2/Q_5`$, which suffices for all its edges.
* For the exceptional $d=3$ vector $(2,3,3,6)/\sqrt2$, average
  the two middle entries in logarithmic coordinates. Feasibility
  is preserved and the sum cannot increase. Calling the three
  values $x,y,z'$ in order, the required inequalities include
  $xy\ge1$, $xz'\ge a_2$ and $yz'\ge a_3$.
  Equality in these three gives the fourth row of Section 1.
  It minimizes $x+2y+z'$ under these inequalities since the
  three numbers $x,2y,z'$ there satisfy strict triangle
  inequalities at $c=0$ and hence for small $c$. Thus positive
  weights on the three tight edges have the prescribed vertex
  sums, the sufficient multiplier condition in logarithmic
  coordinates.
* In all remaining rows the $a$ high entries each cost at
  least $h_d$. The low part consists of one or two entries
  scoring 1 against each high entry, or one entry scoring 2.
  If the high sum is $R$, these alternatives cost at least
  $a/R$, $2a/R$ or $a a_2/R$. The lower bounds for total cost
  are increasing for $R\ge a h_d$, as follows at once from
  $`a h_d^2>1`$ in the single-unit case and $`a h_d^2>a_2`$ in
  the two-unit case for small $c$. Therefore the high entries
  may be set to $h_d$, and a single two-unit low is strictly
  dominated by two copies of $l_d$ because $`a_2>2`$. Finally
  the choice $a=4$ at $d=3$ dominates $a=1$ by replacing two
  copies of $Q_3$ with three additional high entries. The
  labels and total score agree, and $`3a_2-2a_3=-\delta`$.
  Similarly $a=7$ in the double-low row at $d=5$ dominates
  $a=2$ since $`5a_4-4a_5=-\delta`$. There are enough copies
  of each main entry for these replacements.

This gives exactly the 28 fixed tails in Section 1.

## 6. The integer profiles and their pruning

It remains to handle arbitrary multiplicities of the labels
$1,\ldots,d-1$ in the vanishing-error construction, for
$d=2,3,5,6,7$. Write $\ell$ for the number of labels 1.
For the other labels $i=2,\ldots,d-1$ write $m_i$ for their
multiplicities, $N=\sum m_i$, $p=\sum i m_i$, $A=dN-p$ and
$J$ as in Section 1. At fixed $M$ we can replace these other
labels by $e$ ones and $(p-e)/d$ main entries, where $e$ is
the least nonnegative integer with
```math
e\ge w=A/(d-1),\qquad e\equiv p\pmod d .
```
We have $e\le p$ and this replacement cannot increase the cost.
By (1), if $J\le e(d-e)$ it cannot decrease the score, even
in the presence of the $\ell$ old ones since $e\le p$.

Write $r_{ij}=ij\bmod d$ and $w_i=(d-i)/(d-1)$. Then
```math
J=\sum_i [i(d-i)+r_{ii}]m_i-\sum_{i,j}r_{ij}m_i m_j.
```
The linear coefficients are at most $2d$, and the quadratic
sum is at least $N^2$. The latter is immediate for prime $d$.
For $d=6$ the contribution on labels $2,3,4$ is at least
$`2(m_2+m_4)^2+3m_3^2\ge(m_2+m_3+m_4)^2`$ and the other
coefficients are at least 1.

The stronger inequality
```math
\sum_{i,j}r_{ij}m_i m_j-w^2\ge \kappa_d N^2,\qquad
(\kappa_3,\kappa_5,\kappa_6,\kappa_7)=(3/4,5/8,2/3,7/12)
```
follows by checking $`r_{ij}-w_iw_j\ge\kappa_d`$ for prime $d$.
For $d=6$ this coefficient test covers the entries involving
label 5. On the other labels use $`x=m_2+m_4`$, $y=m_3$ and
$2x^2+3y^2-(4x+3y)^2/25\ge2(x+y)^2/3$.
Since $`w\le e<w+d`$, we have $e^2-de\le w^2+dw$. Hence
```math
J-e(d-e)\le2dN+dw-\kappa_d N^2,\qquad
w\le\frac{d-2}{d-1}N.
```
For $d=3,5,6,7$ it is therefore sufficient to check $N$ up to
$10,22,26,34$ respectively. For $d=2$ only the empty string
is possible.

The remaining checks are performed by
[residue_profiles.py](residue_profiles.py) using integers only.
First discard nonempty strings dominated by the all-ones choice
above, using $J\le2dN-N^2$ as an optional early bound. For each
$p,A$ keep a largest $J$. In increasing $p$ and decreasing $A$
order, compare a new triple $(p,A,J)$ with each retained
$(q,B,K)$. Discard the new triple if there exists an integer
$0\le e\le p-q$ with
```math
e\equiv p-q\pmod d,\quad B+(d-1)e\ge A,\quad
K+e(d-e-2q)\ge J .
```
Indeed, replace the new string by the old one, $e$ ones and
$(p-q-e)/d$ main entries. The gain in the quadratic correction
is nonnegative and a further $2\ell(p-q-e)\ge0$ comes from
the old ones. The script prints exactly the strings in Section 1.

Finally, we need only the two displayed $M$ values for each
retained string. A profile of score at least $C(k)$ has
$`M\le\sqrt d\,k+O(1)`$ by the cost bound and $`ck<L`$.
Equation (1) then forces $\ell=O(\sqrt k)$.
Thus $M\le X_d+o(1)$, so $M\le\lfloor X_d\rfloor+1$.
If $`M<\lfloor X_d\rfloor`$, then $`H_d(\lfloor X_d\rfloor)`$
beats its score of at most $H_d(M)+O(1)$ for large $k$.
This ordinary construction itself uses the empty string and
at most $d-1$ ones. Together with the preceding sections,
this excludes every possible sequence of failures.


## 7. The next three changes below the third main entry

The full list simplifies near $ck=1$. Define
```math
\begin{aligned}
L_d(E)&=\frac{3-\sqrt d-2E/\sqrt d}{1-1/d},\\
U_2&=L_2(17\sqrt{10}/5-10)=1.0453196287\ldots,\\
U_3&=L_3(1/2)=1.0358983848\ldots,\\
U_5&=L_5(0)=0.9549150281\ldots .
\end{aligned}
```
For sufficiently large $k$ throughout $ck\ge0.9$, it suffices
to keep the following entries of the list.

* The stable term and the two empty-string profiles for $d=2,3$.
* The fixed $d=2$ tail $`(Q_5^{[3]},a_2/Q_5)`$.
* The three fixed $d=3$ tails $`(l_3,h_3^{[a]})`$, $a=2,3,4$.
* The two integer profiles at $d=5$.

For each of the last three bullets the whole bullet can be
discarded when $ck$ exceeds its respective $`U_2,U_3,U_5`$ by
any fixed positive margin, uniformly for large enough $k$.
Indeed, (7) requires $\lambda\le L_d(E)$ for a fixed limiting
offset $E$ on any winning row. The same conclusion follows by
direct expansion of a fixed tail. The first other offsets in
rows 2 and 4 have bounds $`L_2(5\sqrt{10}-15)<0.877`$ and
$L_4(1/3)=8/9$. All the other omitted bounds are smaller than
$0.9$ as well.

Each of $`U_2,U_3,U_5`$ is sharp as an upper accumulation point
for strict necessity of its bullet. We verify this on the
simplified list. Take $\lambda$ just below the bound in question
and put $c=\lambda/k$ along a sequence of increasing integers.
At $S_+=k+1$,
```math
X_d(S_+)=\sqrt d\,k+\sqrt d-\frac{d-1}{2\sqrt d}\lambda+o(1).
```
The phases for $d=2,3,5$ can be chosen independently, even
modulo $d$, by Kronecker's theorem since
$1,\sqrt2,\sqrt3,\sqrt5$ are rationally independent.

For the desired bullet choose respectively
$d=2,3,5$ and $E=17\sqrt{10}/5-10,1/2,0$.
Choose the phase so that
$`X_d(S_+)=M+E+\epsilon_k`$ with $M$ divisible by $d$,
$\epsilon_k\downarrow0$, $\epsilon_k\gg k^{-1/2}$.
One can require this by using successive shrinking open intervals
and taking $k$ sufficiently large at each step.
Use the fixed $d=2$ tail, the $a=4$ tail at $d=3$, or just
$M/5$ copies of $Q_5$, respectively, filling the rest of $M$
with main entries. The exact cost $S$ satisfies
$X_d(S)=M+E+O(c)$, so $`S=k+u<k+1`$ with $u\to1$.
The gain above $C(k)$ is
```math
\left(1-\tau_d(\lambda)-E/\sqrt d+o(1)\right)k ,
```
strictly positive at linear scale. For $d=2,3$ the constructed
score is $H_d(M)+1$. The empty-string profile at $M$ cannot
exceed $H_d(M)$, and the one at $M+1$ cannot achieve $C(k)$
since $`E<1`$ and the saving in $X_d$ is $o(1)$ for competitive
profiles.

For every other row $j=2,3$ choose
$`\{X_j(S_+)\}\in(0.86,0.90)`$. Then
$`\tau_j(\lambda)+0.86/\sqrt j>1`$ near each of the three bounds.
These phases stay away from the next integer at the actual cost
$S$, so no integer profile at the next point can compete.
All fixed tails of that row with nonnegative offset also fail,
since the score at or below the current point is at most
$`H_j(\lfloor X_j(S)\rfloor)+O(1)`$.
When $d=2,3$, row 5 is excluded by $`\lambda>U_5`$.
This proves the asserted strict necessity. In particular the
first two changes below the three-term region are positive
offsets of existing main entries, before a fourth main entry
is needed.

## 8. Exact arithmetic and the finite-budget distinction

With Python 3 in this directory, these commands run independently.

~~~text
python -B -X utf8 query_catalogue.py 1/65 300.99
python -B -X utf8 query_catalogue.py 1/55 55.999 --all
python -B -X utf8 query_catalogue.py 1/5 35/6 --json
python -B -X utf8 query_catalogue.py --self-test
python -B -X utf8 residue_profiles.py
~~~

The two inputs are $c$ and the **normalized** budget $S$. By default
the [query](query_catalogue.py) uses the short integer menu. The option
`--all` expands the integer profiles for inspection when using this catalogue.
The small-budget tables and the effective stability branch are separate.
All coordinates are stored as rational squares, with multiplicities.
Each sum has at most two distinct radicals up to rational factors.
The comparison $\sqrt A+\sqrt B\le S$ uses
$S^2-A-B\ge0$ and $(S^2-A-B)^2\ge4AB$.
For $c=p/q$ and a product of square $v$, the score is
$(p+\lfloor(q-p)\sqrt v\rfloor)$ divided by $q$ with downward
integer rounding. Thus even the checks at equality use only rational
arithmetic and integer square roots.

The output includes one maximizing list, its score by pairs of
groups, and a reference to the proof. The two status codes
`hand` and `finite_check` distinguish a direct argument available
at this input from use of the computer-assisted classification.
Both certify the maximum.

Here is why taking the maximum of the tested scores suffices.
At $S=k$ sampling gives $C(k)$. If the optimum at $`k<S<k+1`$
exceeds $C(k)$, take a least-sum list for that optimum. It occurs
in the [all-target theorem](../all-targets.md). Each fixed tail
can take the maximum affordable padding. At an integer test the
[two-index lemma](../sharp/one-table.md#2-two-index-choices-really-suffice)
and [short menu](../cert/integer-menu.md) recover a list with at
least this score. Include the three-group list in row 21. This
gives at most 39 tests, or 40 in row 21. When $c\ge1/8$, use
only the [moderate-shift choices](../nearcritical/moderate-shifts.md)
or the stable formula, all included in the search. The initial
rows and any reduction to the stable choices and one reciprocal
pair are justified by the same classification. A forward query
returns one witness and makes no assertion about the other
maximizers on the interior of a plateau.

The first example gives the certified value $`44\,852`$. The second
returns $`1\,488`$ from 32 copies of $\sqrt{82/27}$. This already
beats the stable term, at most $`1\,487`$, and every vector made of
$q=\sqrt{109/54}$ and $1/q$, even if the budget is raised to 56.
Indeed, writing $n,\ell$ for their counts and $m=2n+\ell$,
we have $`m+n/54\le56q<79+31/54`$.
For $m\le78$, $4B=(m-1)^2-(\ell-1)^2$ gives $`B\le1\,482`$.
For $m=79$ one has $n\le30$ and $\ell\ge19$, giving an even
smaller bound. This finite witness illustrates the need for the
third main entry independently of the asymptotic argument.
