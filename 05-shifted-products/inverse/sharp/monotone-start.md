# Monotonicity and the sparse range of the stabilization index

Write $\delta=c/(1-c)$, $a_m=m+(m-1)\delta$ for $m\ge1$,
$q=\sqrt{a_2}$, $C(k)=k(k-1)/2$, and $f(v)=\lfloor(1-c)v+c\rfloor$.
Let $k_0(c)$ be the least nonnegative integer from which
$`\widehat F_c(k+u)=C(k)+P_c(u)`$ for every integer $k$ and every $`0\le u<1`$.

**Theorem.** If $`0<c<c'<1`$, then $`k_0(c)\ge k_0(c')`$.
The function is right-continuous. Consecutive large values it takes are
separated by gaps of order $\sqrt{k_0}$. Sections 4–7 count its distinct
values, including a multiplicatively periodic factor in the main term
and a positive second term.

The two tail theorems give the following clipped jump locations. Write $h_j=1$
if the $j$-th jump is absent. Then
```math
\begin{aligned}
h_1&=\min\{1,2q-2,(13+10\delta)/\sqrt{5+4\delta}-5\},\\
h_2&=\min\{1,(7+4\delta)/q-4,4\sqrt{5+4\delta}-8\},\\
h_j&=1\quad(j\ge3).
\end{aligned}
```
For every $k\ge8$ the stable value is attainable. Failure in such a row
is equivalent to the existence of integer edge demands of sum $C(k)+j$,
$j\ge1$, whose minimum total cost $T(\delta)$ satisfies
```math
T(\delta)\lt k+h_j(\delta). \tag{1}
```
Indeed, $`T>k`$ for such a score, as proved below. A witness to (1) beats
the stable value at $u=T-k$. Conversely a strict improvement supplies
its own demands. Isolated vertices may be omitted.

## 1. Price variation for a fixed demand graph

In logarithmic coordinates $`v_i=\log y_i`$, the cost is $\sum e^{v_i}$
and the constraints are $`v_i+v_l\ge\log a_m`$ on edges of demand $m\ge1$.
The minimum exists by restricting to a finite cost sublevel set. Strict feasibility
gives nonnegative multipliers $\lambda_e$ supported on tight edges, with sum
$y_i$ at each vertex. For $`\delta'>\delta`$, the tangent inequality for the
objective at the minimizer gives
```math
T(\delta')-T(\delta)
\ge\sum_e\lambda_e\log\frac{a_{m_e}(\delta')}{a_{m_e}(\delta)}
\ge W\log\frac{2+\delta'}{2+\delta},
\qquad W=\sum_{m_e\ge2}\lambda_e.
\tag{2}
```
The last inequality uses $`(m-1)/a_m\ge1/a_2`$ for $m\ge2$.
The cost is continuous, since scaling by $\sqrt{(1+\delta')/(1+\delta)}$
preserves feasibility at the higher shift.

Write $Q,S$ for the masses of entries above and below one, respectively,
and $N$ for the number of ones. A tight unit edge from an entry above one
must end below one. Summing the weights at entries above one gives
```math
W\ge(Q-S)/2. \tag{3}
```

## 2. At a strict improvement most mass is above one

Suppose (1) holds with $k\ge8$. Put $`B=\sum_{i<l}f(y_i y_l)`$,
$`A=\sum_i f(y_i)`$, $E=T-A$, and $`H=\sum_{y_i>1}y_i(y_i-1)`$.
The square terms, all pairs below one, and losses on pairs incident to ones give
```math
T^2-2B\ \ge\ T+S^2-S+H+2NE. \tag{4}
```
In particular $T^2-2B\ge T-1/4$, proving $`T>k`$ whenever
$B\ge C(k)+1$. Set $u=T-k\in(0,1)$. Necessarily $A\le k-1$,
since $A=k$ would make this vector itself a tail of error $u$
and gain at least $j$, contrary to (1). Thus $E\ge1+u$.

Using $2B\ge k(k-1)+2$ in (4), eliminating $N$ from
$Q-S=k+u-N-2S$, and completing a square gives
```math
\begin{aligned}
2(1+u)(Q-S)&\ge 2k+2-\tfrac{25}{4}-7u-3u^2+H+J,\\
J&=\left(S-\tfrac52-2u\right)^2+2N(E-1-u)\ge0 .
\end{aligned} \tag{5}
```
In particular, for $k\ge12$,
```math
Q-S\gt k/2-57/16 . \tag{6}
```
When $N\ge1$, use $E\ge S$ and $E\ge1+u$ to obtain
$J\ge (S-5/2-2u)^2+2(S-1-u)\ge 2+2u$, improving (6) by one.

We need the sharper bound
```math
Q-S\gt 2q\qquad(k\ge12,\quad 0\le\delta\le1/4). \tag{7}
```
By (6) and its improvement this only needs checking for $N=0$ and $k=12,13$.
Suppose $Q-S\le2q\le3$. Then $`Q<(k+4)/2`$, so the number $h$ of
entries above one is at most seven or eight, respectively.
Their extra points $w$ above one on each internal pair satisfy
```math
w\ge C(k)+1-C(h)-QS\gt C(k)+1-C(h)-(k+1)^2/4.
```
Thus $w\ge4$ at $k=12$ and $w\ge2$ at $k=13$.
One extra edge alone gives $`H\ge2q(q-1)>1`$, proving (7) at $k=13$ by (5).

At $k=12$ we show $H\ge 2a_2-9/4$. A high vertex of size at least $a_2$
suffices since $`a_2(a_2-1)-(2a_2-9/4)=(a_2-3/2)^2`$.
An internal pair scoring at least three gives $`H\ge 2\sqrt3(\sqrt3-1)>9/4`$.
Two disjoint extra edges give $`H\ge4q(q-1)>9/4`$.
Otherwise at least four distinct, pairwise intersecting extra edges form a star.
For its center $x$ and $y=a_2/x$, four leaves are at least $y\ge1$, so
```math
H\ge x^2-x+4(y^2-y)
\ge 4a_2-2(x+y)-1/4\ge 2a_2-9/4.
```
The middle step uses $(x-1/2)^2+4(y-1/2)^2\ge4(x-1/2)(y-1/2)$,
and $x+y\le xy+1$. By (5) we obtain
```math
Q-S\gt 12/2-57/16+(2q^2-9/4)/4\ge 2q,
```
since $q\le3/2$ and $(q-3/2)(q-5/2)\ge0$. This proves (7).

## 3. A failure can only disappear as the shift increases

For a fixed graph let $G=T-k-h_j$. Wherever $`G<0`$, inequalities (2)
and (3) bound the lower right derivative of $T$ below by $(Q-S)/(2a_2)$.

* If $`0<\delta<1/16`$ and $k\ge41$, (6) gives a lower bound strictly
  greater than four, since $`41/2-57/16>8(2+1/16)`$.
  Every branch of every $h_j$ has derivative less than four there.
* For $`1/16\le\delta<1/4`$, the only moving jump is $h_1=2q-2$,
  whose derivative is $1/q$. For $k\ge12$, (7) gives a strictly
  larger lower bound for the cost derivative.
* For $\delta\ge1/4$ all jumps are fixed and the cost is nondecreasing.

Thus for $k\ge41$ any strict failure persists at all smaller shifts, and
for $k\ge12$ it persists down to $\delta=1/16$. Indeed, on each open
component of $`G<0`$ in the moving ranges, $G$ is increasing. If two
points contradicted this, a maximum on their closed interval would occur
before the right endpoint, contrary to the positive lower right derivative.
Continuity now excludes a left endpoint with $G=0$.

Two explicit witnesses cover the rows below these cutoffs. Use $n$ copies
of $q$ and $\ell$ copies of $1/q$, scoring $n(n+\ell-1)$.
For $`0<\delta\le1/16`$, the choice $(27,3)$ gives
$783=C(40)+3$ and $`27q+3/q<41`$, even at $q=\sqrt{33}/4$.
Thus $k_0\ge41$. For $1/16\le\delta\le1/4$, the choice $(7,2)$
gives $56=C(11)+1$ and $`7q+2/q<11+h_1`$, since
$`5q+2/q\le 15/2+4/3<9`$. Thus $k_0\ge12$.

For two ordered shifts, if the larger shift's index exceeds the applicable
lower bound at the smaller shift, its last failing row therefore persists.
If both shifts are at least $1/5$ in $c$, monotonicity is immediate from
$P_c=0$ and the feasible baseline. This proves the theorem's monotonicity.
Finally every last failure persists for a small increase of the shift by
continuity and the strict inequality (1). In the range $c\ge1/5$ the same
argument applies even for $`k<8`$, since only the feasible baseline is needed.
This proves right-continuity.

## 4. The time at which a row starts to fail

Use the variable $X=L/c$, where $L=6-2\sqrt2$, and put $K(X)=k_0(L/X)$.
For large integers $k$, let $\tau_k$ be the infimum of $X$ at which row
$k$ fails, with $\inf\varnothing=\infty$. By Section 3 the row fails
exactly when $`X>\tau_k`$. We use two consequences of the
[stability window](../stability/stability-window.md).

* $K(X)\le X$ eventually. In particular $\tau_k\ge k$ for large $k$,
  since $\tau_k\to\infty$ by monotonicity and finite stabilization.
* In any fixed window $`|X-k|=O(\sqrt{k})`$, for all sufficiently large $k$
  the precise failure test is the existence of nonnegative integers $n,\ell$ with
  $`\displaystyle nq+\ell/q<k+1,\qquad n(n+\ell-1)\ge C(k)+3. \qquad\text{(8)}`$
  Indeed $ck\to L$, so any strict improvement has $u\to1$ by the
  limiting deficit $D/T\to3$ there. Thus $P_c(u)=2$, and the two-value
  reduction applies. The converse uses the global bound $P_c\le2$.

Define
```math
\alpha=\sqrt2,\quad a=2\sqrt2/L,\quad
\xi_k=\alpha(k-1/2),\quad d_k=\lceil\xi_k\rceil-\xi_k.
```
The following two local estimates hold uniformly for every fixed $`B>0`$.

1. If $\tau_k\le k+B\sqrt{k}$, then $`d_k=O_B(k^{-1/2})`$.
2. If $d_k\le B/\sqrt{k}$, set $M=\lceil\xi_k\rceil$.
   Provided some integer $\ell\ge0$ satisfies
   $`\displaystyle \ell\equiv M+1\pmod2,\qquad (\ell-1)^2\le M^2-\xi_k^2-23/2, \qquad\text{(9)}`$
   one has
   $`\displaystyle \tau_k=k+a k d_k-2^{5/4}\sqrt{k d_k}+O_B(1). \qquad\text{(10)}`$
   Condition (9) is automatic for $d_k\ge10/k$. If it fails, $\tau_k$
   lies outside every fixed window above.

To verify this, first allow $M=2n+\ell-1$ to vary. The score test is
exactly (9), since $4n(n+\ell-1)=M^2-(\ell-1)^2$. Thus $`M>\xi_k`$.
The cost is
```math
\frac q2(M+1)-\frac{\delta\ell}{2q}.
```
In the window, (8) first gives $\ell=O(k)$, then $M=\xi_k+O(1)$.
Now (9) gives $\ell=O(\sqrt{k})$, so the cost forces
$M-\xi_k=O(k^{-1/2})$ and $M=\lceil\xi_k\rceil$.
For this $M$, the largest admissible $\ell$ minimizes the cost, is
$\sqrt{2\alpha k d_k}+O(1)$, and leaves $n\ge0$.
Uniformly in the window,
```math
\frac{4X}{L}\left(\frac q2(M+1)-\frac{\delta\ell}{2q}-k-1\right)
=k-X+a k d_k-\sqrt2\,\ell+O(1).
```
This follows by expanding $q=\sqrt2(1+L/(4X)+O(X^{-2}))$.
Testing $X$ a sufficiently large constant on either side of the
predicted crossing proves (10), taking the fixed window wide enough.
In this case the exact time follows by solving the cost equality for the
larger quadratic root, since $nq+\ell/q$ is increasing near $\sqrt2$.
With the maximizing $\ell$ just chosen,
```math
q_*=\frac{k+1+\sqrt{(k+1)^2-4n\ell}}{2n},\qquad
\tau_k=L\,\frac{q_*^2-1}{q_*^2-2}.
```

We use three elementary properties of the rotation by $\alpha$.
The distance $`\|t\alpha\|`$ to an integer is at least $1/(4t)$ for
integers $t\ge1$, by factoring $`|2t^2-p^2|\ge1`$ at the nearest integer $p$.
In any $m$ consecutive terms of $d_k$ the longest circular gap is
$O(1/m)$, and the count in an interval $I$ is $`m|I|+O(\log(2m))`$,
uniformly in the starting index and interval. To see both, write
$\lambda=1+\sqrt2$, $`\lambda^i=P_i+Q_i\sqrt2`$ for $i\ge1$.
The $Q_i$ grow geometrically with successive ratio at most three.
A block of $Q_i$ terms differs from a translated uniform grid by at most
$`\lambda^{-i}<1/Q_i`$, since $`P_i,Q_i`$ are coprime and
$`|Q_i\alpha-P_i|=\lambda^{-i}`$. Use the largest fitting grid for the gap
bound and greedily divide a block into $O(\log(2m))$ grids for the count.

## 5. Gaps and a criterion for the values attained

Call $k$ a record if $K(X)=k+1$ for some $X$. For large $k$ this is
equivalent to $`\tau_k<\inf_{t\ge1}\tau_{k+t}`$, since the times tend to infinity.
First,
```math
X-O(\sqrt X)\le K(X)\le X. \tag{11}
```
Indeed, in a block of $\lfloor\sqrt X\rfloor$ indices immediately below
$X-D\sqrt X$, the gap bound gives some $`d_k\in[1/\sqrt X,B/\sqrt X]`$
with $B$ absolute. Taking $`D>aB+2`$ makes $`\tau_k<X`$ by (10).
Consequently all records have $d_k=O(k^{-1/2})$ by the first local estimate.
For consecutive recorded indices $k,k+t$, (11) gives $t=O(\sqrt k)$
by taking $X=k+D'\sqrt k$ with $D'$ sufficiently large. The rotation
bound $`1/(4t)\le\|t\alpha\|\le |d_{k+t}-d_k|`$ gives the reverse bound.
Thus **every consecutive gap is $\Theta(\sqrt{k})$**.

To locate the records more precisely, set
```math
\mu=\lambda^2,\quad H=L/8,\quad
b_j=H(\mu^j+1),\qquad
r_j=\lambda^{-j}\begin{cases}1&j\text{ odd},\\
                            \sqrt2&j\text{ even}.\end{cases}
\qquad(j\ge1).
```
For large $j$, on the block $`b_j\le k<b_{j+1}`$ one has
```math
k\text{ is a record}\quad\Longleftrightarrow\quad d_k\lt r_j
\tag{12}
```
except possibly within $D k^{3/4}$ of the block endpoints or when
$d_k\le10/k$ or $`|d_k-r_j|\le10/k`$. Here $D$ is an absolute constant.

The arithmetic behind (12) is simple. Define $`p_j+t_j\sqrt2`$ to be
$\lambda^j$ for odd $j$ and $`\sqrt2\,\lambda^j`$ for even $j$.
Conjugation gives $`\alpha t_j-p_j=r_j`$ and $`t_j/r_j=a b_j`$.
Consecutive fractions $`p_j/t_j`$ increase to $\alpha$ and have determinant
of absolute value one, directly from the formulas. For $`r=\{\alpha t\}`$,
```math
0\lt r\lt r_j\quad\Longrightarrow\quad t/r\ge a b_{j+1}.
\tag{13}
```
Indeed a fraction $\lfloor\alpha t\rfloor/t$ lying strictly between two
consecutive fractions has its numerator-denominator vector equal to a positive
integer combination of theirs, by the determinant identity. Its error $r$
is at least the sum of those two errors. Endpoints give integer multiples.
As the first fraction is $1/1$, this proves (13).

Suppose first $`d_k>r_j+10/k`$. If $k$ is a record, $d_k=O(k^{-1/2})$.
For $t=t_j=\Theta(\sqrt k)$ we have $`d_{k+t}=d_k-r_j>10/(k+t)`$.
Equation (10) yields
```math
\tau_{k+t}-\tau_k=t_j-a k r_j+O(k^{1/4})
                   =a r_j(b_j-k)+O(k^{1/4})\lt 0
```
away from the specified endpoints, since $r_j\asymp k^{-1/2}$.
This is impossible. Conversely if $`10/k<d_k<r_j`$, (10) gives
$\tau_k=k+O(\sqrt k)$. Any $t\ge1$ with $`\tau_{k+t}\le\tau_k`$
has $t=O(\sqrt k)$ and $d_{k+t}=O(k^{-1/2})$.
Thus $t\gg\sqrt k$ by separation. The case $`d_{k+t}\ge d_k`$
is impossible by (10). Otherwise $`r=d_k-d_{k+t}=\{\alpha t\}<r_j`$,
and $r\gg k^{-1/2}$. By (13),
```math
\tau_{k+t}-\tau_k=t-a k r+O(k^{1/4})
\ge a r(b_{j+1}-k)+O(k^{1/4})\gt 0
```
for a sufficiently large fixed $D$. This proves (12).

## 6. Counting records and averaging plateau lengths

Let $R(Y)$ count distinct values of $k_0(c)$ at most $Y$ as $`0<c<1`$.
Then
```math
\boxed{\quad R(Y)=M(Y)+O(Y^{1/4}),\qquad
M(Y)=\sum_{j\ge1}r_j\bigl(\min(Y,b_{j+1})-b_j\bigr)_+.\quad} \tag{14}
```
Indeed, on a block with $b_j\asymp Y'$, both records and all indices
with $`d_k<r_j`$ are separated by $\gg\sqrt{Y'}$. Thus the exceptional
endpoint regions in (12) affect $O((Y')^{1/4})$ terms. The exceptional
rotation intervals of length $O(1/Y')$ affect $O(1)$ terms by separation.
The rotation count on a full or partial block has error $O(\log(2Y'))$.
Summing the geometric blocks, and shifting record indices by one, gives (14).

The main term is of order $\sqrt Y$ with a nonconstant periodic modulation.
Indeed extend the same definitions to all integer $j$, replace $b_j$
by $H\mu^j$, and sum over all $j\in\mathbb Z$ to obtain $`M_*(Y)`$.
This changes $M(Y)$ by $O(1)$, and
```math
M_*(\mu^2Y)=\mu M_*(Y).
```
The ratio $`M_*(Y)/\sqrt Y`$ cannot be constant on a linear segment.
Thus the count has no constant leading coefficient after division by $\sqrt Y$.

**The two usual gaps in each block.** For consecutive records whose first
index lies in $`[b_j,b_{j+1})`$, put $`u_j=t_{j+1}-t_j`$. The counts are
```math
\begin{array}{c|c}
 \text{gap}&\text{number of occurrences}\\ \hline
 u_j &(b_{j+1}-b_j)r_{j+1}+O(b_j^{1/4})\\
 t_{j+1}&(b_{j+1}-b_j)(r_j-r_{j+1})+O(b_j^{1/4})\\
 \text{all others together}&O(b_j^{1/4}).
\end{array}
```
Here $t_j=1,3,5,17,29,99,\ldots$. The relative frequency of the shorter
gap tends along odd blocks to $\sqrt2/\lambda$ and along even blocks to
$1/(\sqrt2\lambda)$.

Indeed the ideal indices $`d_k<r_j`$ and the records in the block differ
by $O(b_j^{1/4})$ insertions or deletions, each changing at most three gaps.
Consider a return of the rotation to $`[0,r_j)`$. The integer vector giving
the displacement is a combination of the unimodular basis
```math
(p_{j+1},t_{j+1}),\quad (p_{j+1}-p_j,u_j).
```
Their signed errors $\alpha t-p$ are $r_{j+1}$ and $`-(r_j-r_{j+1})`$.
The coefficients must be nonnegative, since opposite nonzero signs give
absolute error at least $r_j$, and the return time is positive.
If $`d_k<r_{j+1}`$, time $u_j$ gives a return and is the smallest possible.
Otherwise no positive multiple of the second vector alone gives a return,
and time $t_{j+1}$ works. Applying the interval counts to the two subintervals
proves the table, with at most one terminal gap crossing a block boundary.

As $\varepsilon\downarrow0$, the mean length in $c$ of the plateaus
intersecting $`[\varepsilon,2\varepsilon]`$, truncated to this interval, is
```math
\frac{\varepsilon}{M(L/\varepsilon)-M(L/(2\varepsilon))}
\bigl(1+O(\varepsilon^{1/4})\bigr)=\Theta(\varepsilon^{3/2}).
```
In fact (11) and the gap bound change the number of values in this interval
by only $O(1)$ compared with the difference of range counts, and the
difference of main terms is of order $\varepsilon^{-1/2}$.

## 7. The second term counts the delayed changes of gap length

The error order in (14) is sharp. Put
```math
F_j(d)=\frac{2^{5/4}\sqrt{b_j}}{a(\sqrt d+\sqrt{d-r_j})},\qquad
E_j(Y)=\int_{r_j}^{r_{j-1}}\min\bigl((Y-b_j)_+,F_j(d)\bigr)\,{\rm d}d
\quad(j\ge2).
```
Then
```math
\boxed{\displaystyle R(Y)=M(Y)+\sum_{j\ge2}E_j(Y)+O(Y^{1/8}).} \tag{15}
```
The sum is $\Theta(Y^{1/4})$. In fact $`F_j(d)\asymp b_j^{3/4}`$
on an interval of length $\asymp b_j^{-1/2}$, and at least one complete
such contribution has $b_j\asymp Y$.

Fix $b=b_j$ large and consider $`|k-b|\le D' b^{3/4}`$, enlarging the
constant from (12) to include the full range of $F_j$. Discard the
$O(1)$ indices with $d_k$ within $10/k$ of $`0,r_j,r_{j-1}`$.
The argument for (12) still gives a record below $r_j$, by (13) for $j$,
and no record above $r_{j-1}$, using the competitor $t_{j-1}$.
Write $d=d_k$ in the remaining interval $`(r_j,r_{j-1})`$.

A competitor with $`\tau_{k+t}\le\tau_k`$ must have $t=O(\sqrt b)$ and
$`r=d-d_{k+t}=\{\alpha t\}>0`$, as before. By (13) for $j-1$,
$t-a b r\ge0$. Unless $`t r_j-t_j r=0`$, this determinant is a positive
integer and $t-a b r\ge1/r_j\gg\sqrt b$, contradicting (10).
Thus $`t=m t_j,\ r=m r_j`$ for a positive integer $m$ bounded by
$`r_{j-1}/r_j`$. For each such candidate admitted by (9), (10) gives
```math
\frac{\tau_{k+t}-\tau_k}{a m r_j}
=b-k+\frac{2^{5/4}\sqrt b}{a(\sqrt d+\sqrt{d-m r_j})}
    +O(\sqrt b).
```
Here replacing $\sqrt k$ by $\sqrt b$ costs $O(\sqrt b)$ after
division. The displayed fraction increases with $m$, and $m=1$
is available since $`d-r_j>10/k`$. Consequently $k$ is a record
if $`k-b<F_j(d)-C\sqrt b`$ and is not one if $`k-b>F_j(d)+C\sqrt b`$
for some fixed $C$. Relative to (12), this adds the region
$`0\le k-b<F_j(d)`$ up to the stated uncertainty.

For completeness, its area after truncation at $Y$ is $E_j(Y)$, and
its count differs by $O(b^{1/8})$ even with either horizontal shift
$\pm C\sqrt b$ of the curved boundary. Those shifts cost only $O(1)$
in area. Partition the $k$-range into consecutive blocks of a Pell
denominator $Q_i\asymp b^{5/8}$ from Section 4. The accepted $d$'s
form nested intervals because $F_j$ decreases. On each full block use
the smallest and largest intervals, each with grid error $O(1)$.
There are $O(b^{1/8})$ blocks, and the differences in interval lengths
telescope to at most $r_{j-1}$. Thus the additional error is
$`O(Q_i r_{j-1})=O(b^{1/8})`$, also enough for a partial block by separation.
Outside these neighborhoods the count in (12) has only logarithmic error
per block. Summing the geometric scales proves (15).

**Very short plateaus.** Each sufficiently large transition region contains
a plateau of length $\Theta(c^{15/8})$, much shorter than the mean.
To see this take $`d_*=5r_j/4<\min(2r_j,r_{j-1})`$. In a block of
$\lfloor b^{5/8}\rfloor$ consecutive integers starting at
$`\lceil b+F_j(d_*)-D'' b^{5/8}\rceil`$, the rotation gap bound gives
$`|d_k-d_*|=O(b^{-5/8})`$. Here $F_j'=O(b^{5/4})$, so for a sufficiently
large fixed $D''$ one has $`b+F_j(d_k)-k\asymp b^{5/8}`$.
Thus $k$ is a record and $`\tau_{k+t_j}-\tau_k\asymp b^{1/8}`$.
No later row can enter sooner. Indeed the same separation and determinant
estimates above apply even to $`\tau_{k+t}\le\tau_k+O(b^{1/8})`$, forcing
$t=m t_j$ and $`0<m r_j<d_k<2r_j`$. Hence $m=1$.
The plateau length in $c$ is therefore
$`L(1/\tau_k-1/\tau_{k+t_j})\asymp b^{-15/8}`$, as claimed.
