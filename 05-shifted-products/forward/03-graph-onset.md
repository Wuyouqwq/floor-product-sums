# III B. Exact graph stabilization at every positive shift

Use the notation and normalization of [Parts I](01-stable.md),
[III A](03-graphs.md), [IV](04-last.md) and
[V](05-inversion.md). In particular $k_{\rm gr}$ requires
a stable realization for every maximizing score graph, after deleting
isolated vertices. Write $r=\sqrt{(2-c)/(1-c)}$ and let $c_{35}$
be the root of $23r+4/r=36$, approximately $.08053674846$.

**Theorem.** For $`0<c<c_{35}`$ put $K=k_0(c)-1$ as in Part IV.
Starting with $K$, take the maximum with the following integers.

* Include every $k\ge K+1$ with $`ck<7/2`$ and $`T_{2,k}<k+1`$,
  using the single price of Part III A.
* Include the following five rows whenever their indicated tests hold.

| Row | Test |
|---:|---|
|62|$`43r+2/r<63`$|
|91|$`64r+1/r<92`$|
|103|$`67r+5/r<99`$|
|190|$`130r+2/r<186`$|
|359|$`249r+3/r<355`$|

The resulting integer is exactly $k_{\rm gr}(c)-1$. All five
corrections are necessary. In particular
```math
\boxed{k_{\rm gr}(1/65)=203.}
```
The [integer checks](graph_last.py) include an evaluator for rational
shifts. The first step can equivalently test all integers from 35 up to the indicated product bound and omit $K$ from the initial maximum, since for $K\ge35$ Part V always supplies a strict win of at least two points at $K$.

For $`c_{35}\le c<1`$ use the following descending table. Read down
to the **first strict test** and return its row plus one. The final
row is unconditional. The middle column gives a witnessing pair
$(n,l)$ of counts of $r,1/r$, except in row 6.

| Row | Counts | Test |
|---:|---:|---|
|33|$(23,1)$|$`23r+1/r<34`$|
|30|$(19,5)$|$`19r+5/r<31`$|
|28|$(19,2)$|$`19r+2/r<29`$|
|23|$(15,3)$|$`15r+3/r<24`$|
|21|$(14,2)$|$`12r+2/r<19`$|
|18|$(11,4)$|$`11r+4/r<19`$|
|16|$(10,3)$|$`r<3/2`$|
|11|$(7,2)$|$`7r+2/r<12`$|
|10|$(5,5)$|$`5r+5/r<11`$|
|9|$(6,1)$|$`6r+1/r<10`$|
|8|$(4,4)$|$`4r+4/r<9`$|
|7|$(3,5)$|$`3r+5/r<8`$|
|6|binary|always|

In particular $k_{\rm gr}=7$ throughout $`7/16\le c<1`$, while
$k_0=5$ there. This finishes the theorem statement.

## 1. A graph version of the quantitative lemma

We prove the following stronger form of the late-row reduction.
Suppose $k\ge35$, $`0<c\le.1`$, $ck\ge2.59$. If a maximizing score
graph has no realization of label sum $k$ within budget, its
least-mass realization consists of copies of $r$ and $1/r$.

All decimal constants in the proof are rational. Use the proof and
notation of Part IV, Sections 1–3. Minimize mass for the particular
graph, with its scores as lower demands. All scores persist exactly
by maximality. The multiplier argument therefore applies as stated.
Write the score as $C(k)+J$, the mass as $T=k+v$. Then $J\ge0$,
$`-1<v<1`$ by the diagonal estimate, and for $J=0$ we have
$`v\le u<2r-2<.906`$. The sum of all labels is at most $k-1$ by
hypothesis. The number $n$ of ones still satisfies $`n<T/2`$.
Otherwise the incident-loss bound of Part IV would imply
$(1-v)T+v+v^2\le1/4$, impossible on this interval. Thus
$m=k-n\ge17$.

### Aggregate constants

With $d=.806$, the estimate of Part IV, (2), becomes
```math
0\le R\le dH-N,\qquad
N=\begin{cases}.438k-3,&J\ge1,\\ .452k,&J=0.\end{cases}             \tag{A}
```
Indeed the endpoint estimates through the definition of $`f_2,f_3`$
are unchanged. Replacing $W=m+v$ by $V=m+1$ in the $f_3$ term
uses at most $6(1-v)$. The resulting right side in Part IV, (3),
therefore has the extra summand
```math
(2m-5+v)(1-v)+2J-4.
```
This is at least $-2$ if $J\ge1$, giving the first bound.
For $J=0$ it exceeds $.094(2V-7)-4$ by monotonicity in $v$.
Both affine branches of $f_3(V)$ have the form $a+bV/k$, with
$(a,b)=(2,5\cdot2.59/9)$ or $(1.65,.6975\cdot2.59)$.
Completing the square in $V$ therefore gives at least
```math
\left(2-\frac{(5-a-.188)^2}{4b}\right)k+4-7\cdot.094-3.01^2
\gt  .452k
```
on either branch for $k\ge35$. In particular $`H\ge N/d>.437k`$.

### Equal endpoints

When $E\ge A$, the proof of Part IV, Section 2, gives
$E\ge N/d$, $n=0$, and every high is at least $r$.
The comparisons needed there remain valid since $\mu=.27$,
$`\mu H/2>d`$,
```math
N\gt (d-.58)(k+1)+4,\qquad N\gt (d-2\mu)(k+1)+2d.
```
If $b$ counts the copies of $r$, then
$`b\ge N/(dr)>.329k-1`$. The estimate of $2bE'$ preceding the
local comparison still works for $J=0$, since raising $T$ to $k+1$
in the upper bound saves more than two points in that case.
Indeed the derivative of
$T^2-1.376(T-S)-1.295(T-S)^2/k$ exceeds $2k-7$.
Completing the square in $S$ without rounding, with $z=1.295/k$,
gives
```math
2bE'\le .329k-4.966-z+\frac{(3.966+2z)^2}{4(1+z)}
\le .329k-4.966+\frac{3.966^2}{4}\lt .329k-1\lt b.
```
Thus $`E'<1/2`$.

Apply Part IV, (L), retaining its notation $`P,l,b_i,e_i`$.
If all $b_i\le2$, every demand off the principal copies is at most
$`\lfloor b_i b_j/2\rfloor`$. Thus a zero label would be isolated.
Replacing labels one and two by $1/r,r$ preserves every demand.
Graphwise minimality forces these exact coordinates.

If there is a label at least three, (L) is strict, since
$`b_i E'/2<b_i(b_i-2)/4`$ for each such label. The affordable parity
adjustments of Part IV now strictly improve the score unless
$l=1$ and $P$ is even. In this case the score must equal
$P(P-2)/4$, within $1/4$ of the bound (L). A label at least four
would alone give more than a unit of slack. For labels at most three,
some increment involving a three must be positive, since the penalty
of a three is $3/4$. This requires $`E'>.32`$. Indeed a positive
increment on $3,3$ costs at least $2\sqrt{10}-6$, on $3,1$ at
least $1/3$, and on $3,0$ or $3,2$ still more.

Since $(P-1)^2\ge2k(k-1)+1$, the definitions of the transformed
coordinates give
```math
T\ge Pr/2+(E'-\delta/2)/r
\gt  (k-1/2)(1+c/4)+r/2+(.32-1/18)/r\gt k+1.
```
Here $ck\ge2.59$, $c\le.1$ and $\sqrt2\le r\le\sqrt{19}/3$.
This contradiction finishes the equal case without assuming
that a different graph of the same score cannot be cheaper.

### Unequal endpoints

Suppose $A\ge E$. We have $`\mu H/4>d`$, so the argument through
Part IV, (4), gives
```math
\frac{.16}{k}M(M-4.23)\le R_*\le dM-N.
```
It follows that $`M>.46k`$ in all cases and $`M>.62k`$ when $J=0$.
Indeed $ds-.16s^2+.6768s/k$ increases up to each proposed cutoff
and is smaller there than $N/k$. The stronger bound for
$`y<z_4`$ is still impossible, since $`.0575M(M-4.23)>dM-N`$ for
$`M>.46k`$, $k\ge35$. Hence $`x<r<y`$ obey
```math
1\lt x\le a_2/z_4,\qquad z_4\le y\le a_2,\qquad
x-1\le\frac{c}{2(1-c)(4-c)}\lt .15c\le.015 .
```
Use $`i,j,p,\sigma,V_0,B_0,L_0,w`$ from Part IV, Section 3.
We retain
```math
i\gt .49M,\quad j\ge9M/38,\quad
\sigma\ge\frac{cM}{2(2-c)}\ge.6475 M/k,\qquad V_0\lt i+5j.
```
For the last inequality use $`V_0<k+1-M`$.

We also need $`S<2j`$. The endpoint averages before completing
squares give
```math
S^2+S+(1.36+1.13V/k)(V-2S)\le3k-1-5n.
```
Indeed both $f_2$ and $f_3$ dominate $1.36+1.13W/k$, and
replacing $W$ by $V$ costs at most $6(1-v)$ as before.
After adding $5n=5(k+1-V)$ the left side decreases with $V\le k+1$.
Thus $S^2+S+2.49(k+1-2S)\le3k-1$, whence
$`S<1.99+\sqrt{.51k+.48}<.2k<2j`$.

This proves all prerequisites for the score bound in Part IV, (6),
```math
w\ge0,\qquad q=k-p=L_0+w,\qquad J+iw\le B_0-C(q).              \tag{B}
```

**When $w\ge1$.** The right side of (B) exceeds $`i-1>2`$.
Maximize anew with budget $`V_0<q+1-\sigma`$ for the remainder alone,
taking a minimum-mass realization of mass $`T_0=q+v_0`$ and score
$B'\ge B_0$. Here $q\ge1$ and $`0<v_0<1-\sigma`$ by the diagonal
bound. Its label sum is at most $q-1$ by Part I.

We record the following weaker endpoint estimate for this new list.
Keep the original $k$ in $t=2.59/k$, strip the $n_0$ ones and put
$`W_0=T_0-n_0`$. Each $`f_j(W_0)`$ dominates $F(W_0)$, where
$F(w)=1.36+.75w/k$. The same endpoint argument, or just minimizing
$`S^2+S+F(W_0)(W_0-2S)`$ in the new small mass $S$, gives
```math
T_0^2-2B'-T_0\ge
(F(W_0)-1)W_0-(F(W_0)-1/2)^2+2n_0(1+v_0).
```
The last term counts losses at the stripped ones. Since
$`[(F(w)-1)w]'<2`$ for $w\le k+1$, we can replace $W_0$ by $T_0$
and drop this term. Thus
```math
i\le B'-C(q)
\le (.82-\sigma-.375q/k)q+1.34
\lt  .182k+1.34 \lt  .49M.
```
The penultimate bound uses $`\sigma>.6475\cdot.46`$ and completion
of the square in $q$. This contradicts $`i>.49M`$.

**When $w=0$.** As in Part IV, replace the cluster by $p$ ones
and raise each remaining $s$ to $s'=\max(s,a_b)$, $b=f_c(xs)$.
Since $s'\le xs$, the label of $s'$ is $b$. The extra cost is
less than $\sigma$ and the new score is at least $C(k)+J$.
Maximality forces equality throughout. In particular
```math
B_0=C(q)+J,\qquad \sum_s f_c(ys)=2q+1,
```
and no score within the remainder increases in passing from $s$ to
$s'$. There is at most one $`s<1`$ with $b=1$, since two would gain
on their mutual edge. This is the only possible negative summand
$s-b$, and it is at least $1/x-1$. Indeed $a_b/x\ge b$ for
$b\ge2$ because $x\le a_2/2$.

For $J\ge1$ the raised remainder is a positive-gain tail of label
sum $q$ and error below one. It contains a reduced core of label
sum $A_0\le8$ and error $e$ as in Part I. We have $`e>.81`$ in all
cases, and $`e>.94`$ if $A_0\ge6$. Since $s\ge s'/x$, counting
the possible deficit outside the core gives
```math
V_0-q\ge (A_0+e+1)/x-A_0-1
\gt \begin{cases}
.81-7\cdot.015,& A_0\le5,\\
.94-10\cdot.015,& A_0\ge6 .
\end{cases}
```
Adding $`\sigma>.6475\cdot.46`$ gives $`v>1`$, impossible.

For $J=0$ the $y$-row identity supplies an $s$ with
$f_c(ys)\ge2b+1$, hence $s-b\ge1/y$ since $y\le2+2\delta$.
Thus
```math
v\ge \sigma+1/y+1/x-1
\ge \frac12+\frac{(.62k-1)c}{2(2-c)}-.08c
\gt  .829+.8c\ge 2r-2 .
```
Here $`1/y+1/x-1=1/a_2-(x-1)(1/x-1/a_2)`$ and
$`.15(1-9/19)<.08`$. For the strict inequality it suffices first
to substitute $kc\ge2.59$ if $c\le.074$ or $k\ge35$ if
$c\ge.074$. The resulting difference is minimized at $.074$ by
differentiating on the two intervals. This contradicts $`v<2r-2`$
and completes the graph lemma.

## 2. The row criterion

Throughout Sections 2 and 3 assume $`0<c<c_{35}`$. Then $K\ge35$ by Part V.
The strict excess in row $K$ gives $`k_{\rm gr}>K`$. For every
$`k>K`$ Part IV gives $kc\ge2.59$ and exact stable values.

Any two-value graph of mass below $k+1$ scoring at least $C(k)$
has no stable realization here. A single positive label $k$ is
impossible since $`(k-1)\delta>1`$. With at least two positive labels
their pairwise products cannot exceed the edge scores. Thus each
is at most two and at most one two is possible. The small vertices
are independent, so at most one has a positive label. Consequently
the total label sum is at most $`n+2\le (k+1)/r+2<k`$, where $n$
is the number of main vertices.

Put $`h_1,h_2`$ equal to the clipped jump prices and $h_3=1$.
A graph exception in row $`k>K`$ is therefore equivalent to a
two-value list reaching $C(k)+j$ at mass strictly below
$k+h_{j+1}$, for some $j=0,1,2$. Indeed the graph lemma supplies
such a list with $j$ the actual gain. Conversely, at the list's
budget (or $k$ if larger than that budget), the stable value is
at most $C(k)+j$, so the list must itself maximize.

For such a list, AM–GM as in Part V gives
```math
(k+1)\sqrt{2-c}\gt \sqrt{2k(k-1)}+\sqrt{1-c}
\gt \sqrt2(k-.51)+\sqrt{1-c}.
```
It follows that $`kc<7/2`$, since
$`2\sqrt2(1.51\sqrt2-\sqrt{.9})<7/2`$.
For $j=0,1,2$ define
```math
Z=2k(k-1)+4j,\quad m=\lceil\sqrt Z\rceil,\quad
a=\max\{a\in\mathbb Z_{\ge0}:a^2\le m^2-Z,\ a\equiv m\bmod2\},
\qquad n=(m-a)/2,\quad l=1+a.
```
Part V, Section 5, shows that it suffices to use $T_{j,k}=nr+l/r$.
Its proof works verbatim at $j=0$ since $4\mid Z$ and
$m\le\lceil3k/2\rceil$ as well. Thus the three row tests are
```math
T_{j,k}\lt  k+h_{j+1}\qquad (j=0,1,2).             \tag{C}
```

For $c=1/65$ the AM–GM test fails already at 207, and then forever
by the derivative in $k$. At 207 this is just
$`\sqrt{130\cdot207\cdot206}+8>208\sqrt{129}`$.
At $k=203,204,205,206$ the pairs $(n,l)$ for target zero are
$(135,18),(139,11),(135,21),(139,14)$ respectively. Each satisfies
$`(129n+64l)^2>64\cdot129(k+1)^2`$. This rules out all later
exceptions since Part IV gives $K=202$.

For $c\le.01$ the same **at most 68 candidate rows** as in
Part V, Section 6, suffice for the two-point test. Indeed
$`k>K`$ implies the same lower cutoff there. At a two-point hit,
the AM–GM estimate in its upper-cutoff argument has 8 in place
of 12 under the radical, giving
```math
ck^2\lt F(k+1)-11\le \Lambda k+.13ck+F-11\lt \Lambda k
```
since $`ck<7/2`$ and $`F<3.18`$. Thus $`k<\Lambda/c`$. The bound
$`0<\xi=m-\sqrt2(k-1/2)<4\sqrt c`$ and the ensuing residue
argument there use only this interval, the price inequality and
the bound $(l/r)^2\le3T$ on the small block. Each holds unchanged
at gain two. The script reuses the candidate row indices and
recomputes their counts for the new target.

## 3. Reduction to the five tests

Only the case of an exact gain $j=0$ or $1$ in (C) needs attention,
since an overshoot passes a higher test. For $35\le k\le301$
use the lower grid point of the threshold $\gamma_k$ in Part V.
The hypothesis $`k>K`$ implies $c\ge\gamma_k$. The necessary tests
at that grid point are
```math
\begin{array}{ll}
j=0:& (n-2)r+l/r\lt k-2,\\
j=1:& nr+l/r\lt k+1,\qquad(n-4)r+(l+1)/r\lt k-4 .
\end{array}
```
Indeed $h_1\le2r-2$, $h_2\le U=4r-1/r-4$, and all left sides
are increasing. The [integer check](graph_last.py) verifies this
monotonicity and uses the squared price test of Part V.
Only $(k,n,l)=(62,43,2),(91,64,1),(103,71,4),(190,134,1)$
remain, all of gain one.

For $k\ge302$ set $R=m^2-2k(k-1)$. If $R\ge8$, replace $l$ by
$l-2$ and $n$ by $n+1$. In fact $l\ge4$ at gain zero and $l\ge3$
at gain one, since $R=(l-1)^2+4j$. This raises the gain by $l-2$,
so the new gain is at least two. The extra cost $\delta/r$ is covered
by $`U+\delta/r<1`$ for $`c<3.5/302`$, proving the desired test in
the same row.

If $`R<8`$, then $R=0,1,4,5$, $l\le3$ and
$m=\lceil\sqrt{2k(k-1)}\rceil$. Through 527 the only such
$(k,m,R)$ is $(359,507,5)$ by integer squaring. For $k\ge528$
take $k'=k+12$ and $m'=m+17$. Then
```math
R'=R+34m-48k+25\gt 44
```
using $`m>\sqrt2(k-.51)`$. Take $l'=5$ or 6 of the required parity
and $n'=(m'+1-l')/2$. Then $l'-l\ge3$ since $l=3$ forces $m$
even, $m'$ odd and $l'=6$. This gives a gain of at least two. The price
relative to the new row is strictly below
```math
U+17r/2-12-3\delta/(2r)=11r+2/r-16\lt 1,
```
where $`c<3.5/528<.00663`$. This proves a two-point hit in a later
row.

Finally the first two corrections in the theorem have price below
$k+.94$ at $c=.031$ and use $h_2=1$ thereafter. The other three
are below $k+.94$ at $c=.003$ and their displayed tests
$`T_{1,k}<k+U`$ expire below $.030761$.
Since $`h_2>.94`$ always and $h_2=U$ on $`[.003,.030761]`$,
the displayed tests are exactly (C) for the five witnesses.

To see that none can be removed, take respectively $c=a/10^6$
with $a=49870,33850,30389,15955,8388$. The integer check verifies
$`K<k`$, the stated correction, failure of the higher corrections,
and absence of every two-point hit from this row up to $`ck<7/2`$.
This completes the finite criterion.

## 4. Reducing the second table to one shift per row

The right endpoints in the second table increase strictly downwards.
For a row with test $`Nr+L/r<B`$, use
$`r_*=(B+\sqrt{B^2-4NL})/(2N)`$ and $`c_*=(r_*^2-2)/(r_*^2-1)`$.
For $7\le k\le34$ let $e_k$ be the upper endpoint of the
smallest tabulated row at least $k$, adjoining the row 35 with
endpoint $c_{35}$. For $k\ge35$ let $`e_k=c_{35}`$.
Part IV and the records in Part V give stable **values** at row $k$
for every $c\ge e_k$. In particular for $k=7,8$ use
$`e_k>.4`$, for $9\le k\le 11$ the endpoints are at least the
upper endpoint of row 11, and for $12\le k\le16$ we have $e_k=.2$.

Here is a direct lower bound for the claimed graph onset.
At a selected row the witnesses in the table either beat the stable
score or attain it. For rows 21 and 16 the score is $C(k)$ and the
displayed test is equivalent to $`nr+l/r<k+2r-2`$, using
$`8r+3/r<14`$ exactly up to $r=3/2$ in row 16. The remaining rows at or above 11 have at least one extra point. The entries in rows 10
to 7 give $C(k)$ on the zero plateau. The label argument of Section 2
works in every case since $`(k-1)\delta>1`$ and $`n+2<k`$.
If a witness is beaten, this itself implies failure of stable values
at its budget, hence a graph exception. In row 6 use three copies
of $2/\sqrt3$ and four of $\sqrt3/2$. Their distance from the row
boundary is positive since $`4\sqrt3<7`$. The first three form a clique
of ones and every cross edge scores one, giving $15=C(6)$.
When this row is selected, $c\ge7/16$ and the stable formula holds.
All positive labels would have to be ones on a clique of size at
most four, again excluding a stable realization.

It remains to prove graph stability in every row $k\ge7$ for
$c\ge e_k$. We first show it suffices to do so at $c=e_k$.

### Permanence of a stable realization

Suppose a maximizing graph at a shift $c\ge e_k$ has a stable
realization. It has at least $(k+1)/2$ interchangeable unit anchors
in some such realization. To check this use the catalogues of
[Part I A](01-zero.md) and [Part I B](01-one.md),
turning inactive unit labels into ones. At $c\ge.08$ the one-point
types have active label sum at most five. Indeed B, C, D, E, G,
the two-point bases and all extensions of F already cost at least one.
The A family has at most one extra two, since $`5/6+2\delta>1`$.
On the zero plateau the active label sum is at most nine.
The prices of $`Z_5,O_5`$ exceed $2\sqrt{2+\delta}-2$ at
$\delta=2/23$ and grow faster thereafter. For $D_r$ in that
catalogue, the price is at least $.7+r\delta$, so $r\le3$.
These bounds suffice for $k\ge19$.

For $17\le k\le18$ we have $`\delta>.19`$, so $`Z_3,O_3,D_2`$
already cost more than one and the active label sum is at most six.
For $9\le k\le16$, $\delta\ge1/4$ leaves only the empty graph,
$`Z_1,Z_2,O_1`$ in the tail catalogue, of label sum at most four.
For $k=7,8$, $`\delta>2/3`$ leaves just the empty tail.
The inequalities follow by substitution in the increasing prices.

Take the same graph at a later shift in a minimum-mass realization
of mass below $k+1$. The $a$ anchors have a common coordinate
$x\ge1$, by uniqueness of the strictly convex minimization in
logarithms and symmetry of their edge demands. If $`x>1`$, setting
these coordinates to one and multiplying the rest by $x$ preserves
every demand and saves mass since $2a\ge k+1$. Thus $x=1$.
The labels read off from these edges sum to at least $k$, hence
exactly $k$. In particular a graph failing to be stable later
cannot have a stable maximizing realization earlier.

### Propagation

When $c\ge.2$ the value in the rows under consideration is $C(k)$.
A later exceptional maximizing graph could be moved back to
$\max(.2,e_k)$ at no greater mass, still maximizing, and would
remain exceptional by permanence. Thus only the interval
$e_k\le c\le.2$ requires attention when $`e_k<.2`$. Here $k\ge17$.
A graph scoring $C(k)+1$ also moves back to $e_k$ since no higher
value is possible anywhere in the row.

For a later exception of score $C(k)$, write $M(z)$ for the minimum
mass of its demands at the shift with $r=z$. The function is continuous
by uniform scaling. Consider the open condition $`M(z)<k+2z-2`$
on the interval from the initial to the later shift.
Where it holds the graph is maximizing on the zero plateau. Its
label sum in a minimum is at most $k-1$ by permanence.
Write $M(z)=k+v$, let $n$ be the number of ones and let $Q,S$
be the masses above and below one. As before $`-1<v<1`$, $`n<M(z)/2`$.
The incident losses give
```math
S^2-S\le2(k-n)v+v^2-v-2n,
```
and therefore
```math
Q-S\ge k+v-n-1-2\sqrt{2(k-n)v+v^2-v-2n+1/4}
\ge k/2-65/16\gt 3 .
```
Indeed the middle expression decreases up to $v=1$ wherever
defined. Set $v=1$ and minimize in $n$.
As in the propagation proof of Part IV, the tight demands of
at least two carry weight at least $(Q-S)/2\ge z$.
Their multipliers and AM–GM imply $M(z')\ge M(z)+2(z'-z)$
for $z'\ge z$. Thus $M(z)-2z$ is nondecreasing within each
interval of the open condition. By continuity such an interval
cannot first start after the initial point, so the exception
already occurs there.

### The endpoint tests

For $16\le k\le43$ the verifier checks that no two-value list
can reach either of the targets at $c=e_k$,
```math
\begin{array}{c|c}
\text{score at least}&\text{mass strictly below}\\ \hline
C(k)&k+2r-2\\
C(k)+1&k+1 .
\end{array}                                                       \tag{D}
```
For each $1\le n\le k$ take just the least nonnegative $l$
reaching the target. Each price comparison is a sign in a real
quadratic field, by $Nr^2=Br-L$ at the endpoint. Both lines apply
even at $e_k=.2$. They exclude all graph exceptions for $35\le k\le43$
by Section 1. For $k\ge44$, $`kc_{35}>7/2`$, so the same conclusion
follows directly from Section 2 and its AM–GM estimate.

## 5. The nineteen middle endpoints

We use the [finite appendix to Part IV](04-windows.md),
Section A, with its notation and rational estimates. For $16\le k\le34$ suppose an exceptional graph occurs at $c=e_k$. Minimize
its mass, stripping the $n$ ones. Its score and mass meet one of
(D). Use $j=0,1$ and upper mass bounds $`T_*=k+2r_+-2,k+1`$,
respectively, where $r_+$ bounds $r$ from above.
The graph hypothesis gives $A_0\le m-1$, $m=k-n$, and $n\le k/2$.
Nothing in the dual bounds of A1 requires a strict excess once
these facts hold. In particular the lower score parameter is
$`B_*=m(m-1)+2j+2n`$.

Use the enclosing adjacent millionths of $e_k$ from the strict
quadratic price test, taking $.2$ exactly for $k=16$. For the
remaining 523 count triples the verifier checks (4), the
stripped-one test and (5) of A1–A2. In the equal case the local
comparison there supplies a two-value list meeting (D), already
excluded. No claim about uniqueness in a tie is needed here.

Apply the selection argument of A3, including the internal, mixed
and cross losses. Initially allow every group, including large ones.
For the selected group the count test is the same comparison of
$N(q_{\rm mix})$ with $G$ (or $\max(G,2G-2)$ when the minimum
multiplicity is one). Write $i,j$ now for the multiplicities, and
$q=k-i-2j$. The only surviving comparisons have $\ell=4$ and
```math
q\lt \min(i,2j)\quad\text{or}\quad(k,i,j)=(24,8,4).
```
Here $`q<0`$ is impossible by the budget. For the remaining 140
possibilities write $`x,y,\sigma,V_0,B_0,L_0`$ as in Section 1,
so $y\ge\sqrt{a_4}$ and $xy=a_2$.

In the first case the large-group argument of A3 gives
$L_0\le q$, $\sum f_c(ys)\le2q+1$. If $`L_0<q`$, (B) gives
$B_0\ge C(q)+i$, impossible since $`V_0<q+1`$ and
$`B_0\le C(V_0)+1/8<C(q)+i`$. For the single extra case $q=i=2j=8$,
$`\sigma\ge8(\sqrt{2a_2}-2)>.44`$ and $`V_0<8.56`$.
Here $`(x-1)V_0<\sigma`$ by $`x\le a_2/\sqrt{a_4}<1.02`$,
and $`S<8`$ since $`S^2-S<2k`$. This gives the same two score bounds
by the proof of (B). Also $`C(8.56)+1/8<C(8)+8`$, again forcing
$L_0=q$.

We are left with the equality argument at $w=0$ from Section 1.
Raising the remainder after replacement costs less than $\sigma$
also in the first case, since $`V_0<i`$. Write
```math
s_0=\min(i,2j)(\sqrt{2a_2}-2),\qquad X=a_2/\sqrt{a_4}.
```
By AM–GM $\sigma\ge s_0$ since
$x+y/2\ge\sqrt{2a_2}$. The verifier checks
```math
s_0+1/X+X/a_2-1\gt 2r-2,\qquad s_0+.81-10(X-1)\gt 1 .
```
It uses the lower endpoint for $s_0$ and the upper endpoint for
$a_2,X,r$, with outward square root rounding as in A4.
The first inequality rules out $J=0$ since $1/x+x/a_2$ decreases
on $`[1,X]`$. The second rules out $J=1$ by the positive core of
the raised remainder. This proves the middle endpoints.

## 6. The nine smallest endpoints

For $7\le k\le15$, the endpoint $e_k$ is at least $.2$, so the
only target is $C(k)$ at mass strictly below $k+1$.
We use the notation and box bounds of Section B of the same finite
appendix. If the graph is exceptional, strip the $m\le k/2$ ones
in a least-mass realization. Put $p=k-m$, with $h$ highs left
and $b$ their label sum. Then $b\le p-1$ and the remaining score
is at least $C(p)+m(p-b)$. Thus in the notation of the appendix
the new goal beyond the high clique is
```math
G=C(p)+m\max(1,p-b^*)-C(h).
```
We have $p\ge4$ and $`2\le h<p`$. Indeed a single high scores
less than $`(p+1)^2/4<C(p)+m`$.

There are two further tests. A suffix of highs whose two largest
members have product below $a_2$ has no tight edge internally or
to a stripped one. Its mass cannot exceed the mass of the rest
after stripping, by the multipliers. Hence discard a box when the
suffix lower bounds already total at least $(p+1)/2$.
If this suffix is the entire high set, then $h\le\lfloor p/2\rfloor$
and the score after stripping is strictly below
```math
C(\lfloor p/2\rfloor)+(p+1)^2/4\le C(p)+m .
```
The final comparison holds for $p\ge7$ and follows from $m\ge7-p$
for $4\le p\le6$.

Keep the threshold rounding, both quadratic bounds and the low cost
recursion of B with $D=1024$. The exact terminal test uses $m=0$
and
```math
(k,h,l)=(7,3,5),(8,4,4),(9,6,1),(10,5,5),
            (11,7,2),(12,6,6),(13,8,3).
```
As in B, the two strict tests $`U_1^2<Z+2A`$ and
$`(T-\sum L_i)U_1<(l+1)Z`$ guarantee high scores at most two,
mixed scores at most one and at most $l$ lows. All $l$ lows are
required. Relative to the full score $h(h+l-1)$ at most one
point may be missing at 11 and two at 13, with none elsewhere.

Let $Q$ be the mass of the highs. There is a cycle through them
using only double edges. Indeed at most two edges have to be avoided
in a complete graph on at least seven vertices when there is a
deficit. A uniform cyclic ordering uses each forbidden edge with
probability $2/(h-1)$, so some ordering avoids both.
Thus $Q\ge hr$ by AM–GM.
Each complete low costs at least the reciprocal of the smallest
high. At 11 or 13, order the lows by decreasing number of missing
edges. The $j$-th low misses at most $l-j$ edges, since $l$ is
respectively two or three. In decreasing order of the highs its
cost is therefore at least $1/x_{h-l+j}$. Their combined cost is
at least $lh/Q$ in all cases. Hence the full mass is at least
```math
Q+lh/Q\ge hr+l/r=k+1
```
by $`hr^2>l`$ and the endpoint equations. This contradicts the
strict budget.

Both endpoint computations run together with the earlier tests
by calling `python -B graph_last.py`. There are 58,344 boxes and
36 applications of the exact terminal test, with no remaining box.
Together with propagation this proves the entire second table.
