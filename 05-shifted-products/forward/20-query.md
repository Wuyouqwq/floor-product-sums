# XX G. Exact jump counts and a compressed jump table

Put $T=k+u$, $`0\le u<1`$, and write $B(T)=\widehat F_c(T)$ in the normalization of [Part I](01-stable.md). A jump has the triple
```math
(u,\ B(T^-),\ B(T)),\qquad 0\lt u\lt 1,\quad B(T)\gt B(T^-).
```
Let $J_c(k)$ count these triples. A simultaneous increase of several offers counts once, even if the maximum skips many integers.

**Theorem.** For every integral $k\ge0$ and $`0<c<1`$, the jump table is a concatenation of an absolutely bounded number of single jumps and consecutive runs from the five explicit sequences below. The number $J_c(k)$ and the compressed table take $O(1)$ arithmetic operations, comparisons, square roots and floors on exact reals. With comparisons and binary search in place of integer rounding on algebraic expressions, the large-row part takes $O(\log(k+2))$ operations. For rational input, all algebraic degrees are bounded independently of $k,c$. The operation count treats arithmetic on arbitrary-sized integers as a single operation.

From the table one can obtain any indexed jump in bounded work, or emit the whole table in $O(1+J_c(k))$ work. The constants are uniform even when the prices of different roots coincide. More precisely, on each interval where the ordinary numerators are fixed, a pair of distinct roots can require an explicit merge in at most two intervals of combined length less than $257\delta$, with $\delta=c/(1-c)$. Only $O(1)$ events lie in these intervals.

The [rational-input program](jumps.py) also reports the largest jump, the count of nonunit jumps and, optionally, the count of distinct exact targets. See Section 6 for its discrete implementation.

## 1. Prices to consider

The value inputs are [Part XIX A](19-main.md), [Part II, Sections 1 and 4](02-transition.md), and the all-row statement in [Part VIII, Section 8](08-effective.md). The compression argument begins in Section 2.

For $k\ge45$ and $ck\ge6-2\sqrt2$, [Part IV](04-last.md) leaves just the stable prices. Otherwise for $k\ge45$ we have
```math
0\lt k\delta\lt 3.42,\qquad \delta\lt .076 .
```
Write $a_i=i+(i-1)\delta$, $`z_i=\sqrt{a_i}`$, $`t_i=z_i/\sqrt i`$, $C(k)=k(k-1)/2$, and $`\mathcal D=\{2,3,5,6,7\}`$. Use the following fixed cuts in $`[k,k+1]`$.

* Include both endpoints and the stable prices $`k+\tau_1,k+\tau_2`$ of Part I that fall in the row.
* Include every change of the maximal padding of each of the 28 fixed tails in Part XIX A. If a tail costs $w$ and its main entry costs $z$, these are the points $w+mz$ for integral $m\ge0$. At most one occurs in a half-open row since $`z>1`$. This includes the first time the tail fits.
* Include the lattice prices $p z_d/d$ for each $d\in\mathcal D$. There are at most three in a half-open row for each $d$.

Between consecutive lattice prices for all roots, each $`p_d=\lfloor dT/z_d\rfloor`$ is fixed. Call such a half-open interval a cell, including its left endpoint. The integer profiles at numerator $p_d$ have constant maximum there because each label $i\le d$ costs $`a_i/z_d\le i z_d/d`$, so all these profiles fit. Their maximum is computed by the ordinary base in Part II. Every other variable integer profile in the forward theorem is at $P=p_d+1$. In particular there is at most one such numerator per root in a cell.

### The exact event list at one extra numerator

Fix $d,P$ in a cell. Put
```math
x=\frac{Pz_d}{d},\qquad \rho_d=\frac{d-1}{d z_d},\qquad
U(n)=\frac{P^2-dP+dn-n^2}{2d}.
```
For $1\le n\le P$, $n\equiv P\pmod d$ and $0\le s\le\min(n-1,d-2)$, the price and height are
```math
\tau(n,s)=x-\delta\rho_d n+\frac{\delta s}{z_d},\qquad
L(n,s)=U(n)+F_0(s,n)+I_d(s,n,P).                              \tag{1}
```
The last two terms are exactly the correction in Part II, Section 4, including its cap on $P$. For $n\le10$ simply add every such price in the cell as a fixed cut. These are a bounded number of individual tests.

To check (1), let $`W=(P-dT/z_d)a_d/\delta>0`$. The smallest nonnegative $n\equiv P\pmod d$ with $(d-1)n\ge W$ must be positive. If $`n>P`$ there is no offer. Otherwise the slack is $s=\lfloor((d-1)n-W)/d\rfloor$. At the price in (1), $W=(d-1)n-ds$ is positive and greater than $(d-1)(n-d)$, hence the indicated $n,s$ are exact. Between prices the discrete maximum is unchanged. A price before the start of a cell requires no new event. Take the true value at the left endpoint.

For $n\ge11$, the table of Part II gives $I_d=0$ and $F_0$ increases at most twice. In order of increasing price keep the following stages $s_{d,j}$, indexed from $j=0$.

| $d$ | $2$ | $3$ | $5$ | $6$ | $7$ |
|---|---|---|---|---|---|
| stages | $0$ | $0$ | $0,3$ | $0,3,4$ | $0,4,5$ |

At stage $j$ the price is $\tau(n,s_{d,j})$ and the height is $U(n)+j$. The corresponding lists use ones, replacing some by $(2,e)$ or $(2,2,e)$ of the same total label sum at stages one and two, with $e=\max(3,d-3)$, and filling with mains. Read $n$ in descending steps of $d$, reading each block from left to right. Prices and heights are both strictly increasing. Indeed the price difference between consecutive blocks after the last stage is at least $\delta/z_d$, and $U(n-d)-U(n)=n-d$. Every price gap within one sequence is at least $\delta/z_d$.

Retain only prices strictly inside the cell and heights above $C(k)$. These filters give a single consecutive range of event indices. Its endpoints can be found without enumerating the range, as described in Section 4. Include its first and last prices as cuts. A singleton needs just one cut. Between cuts a sequence is called active when the open interval is inside this first-to-last span. Before the span there are no retained events and after it the last height is covered by the running maximum.

## 2. Continuous comparison with a one-step error

Use $y=T/\delta$. For an active sequence write
```math
v=\frac{x-T}{\delta\rho_d},\quad
b_d=\frac{x}{\delta}-\frac{d\rho_d}{2},\quad
G_d=\frac{(P-d/2)^2}{2d},\quad
\alpha_d=\frac{d a_d}{2(d-1)^2}.
```
The continuous extension of the base height is
```math
Q_d(y)=U(v)=G_d-\alpha_d(y-b_d)^2 .                            \tag{2}
```
Let $V_d(T)$ be the most recent event height of the sequence within its span. Its index $n$ is the first integer at least $v$ in the residue class of $P$, so $`0\le n-v<d`$ and
```math
-2\le Q_d(y)-V_d(T)
=\frac{(n-v)(n+v-d)}{2d}-j\le v\le n .                       \tag{3}
```
Here $n\ge11$ gives $`n+v>d`$. The same relation holds between two consecutive blocks.

Uniformly over retained events,
```math
n\lt 3.5\sqrt k.                                                 \tag{4}
```
Indeed $`P<d(k+1)/z_d+1`$. With $r_d=1+1/\sqrt d-\sqrt d/2$ this gives $`\sqrt{2G_d}\le k+r_d`$. Since $`G_d-(n-d/2)^2/(2d)+2>C(k)`$,
```math
\frac n{\sqrt k}
\lt \frac d{2\sqrt k}+
\sqrt{d\left(1+2r_d+\frac{r_d^2+4}k\right)}.
```
At $k=45$ the right sides in increasing order of $d$ are below $2.65,2.98,3.34,3.41,3.42$, and each decreases with $k$.

By (3)–(4), whenever two active curves differ by more than $4\sqrt k$, the larger curve strictly wins the discrete comparison. We now bound the total length on which this test is inconclusive.

## 3. Uniform bound at collisions

Fix $`d<e`$ in $\mathcal D$, each with its own numerator. The difference
```math
D(y)=Q_d(y)-Q_e(y)=M-\gamma(y-y_*)^2,\qquad
\gamma=\alpha_d-\alpha_e\gt .039
```
is strictly concave. Indeed $`\alpha_d=\tfrac12(d/(d-1))^2+\tfrac\delta2\,d/(d-1)`$, and the smallest adjacent gap at $\delta=0$ is $36/50-49/72$. We claim
```math
M\gt .05k .                              \tag{5}
```
This estimate is useful when the two anchor prices are very close and also when their order reverses.

Put $`u_j=\sqrt{2G_j}`$ for $j=d,e$, $`L=(u_d+u_e)/2`$ and $`X=b_d-b_e`$. Since the next numerator satisfies $`P>dk/z_d`$, we have
```math
.93 k\lt L\le k+1,\qquad
u_j=\frac{\delta b_j}{t_j}-\frac{\sqrt j}{2t_j^2}.
```
For the lower bound use $`k/\sqrt{1+.076}-\sqrt7/2>.93k`$. Since $`t_e>t_d`$ and $`b_e>0`$,
```math
u_d-u_e\ge\delta X/t_d+.4(\sqrt e-\sqrt d).
```
In fact $`w(s)=s/[2(1+\delta-\delta/s^2)]`$ has derivative
$`(1+\delta-3\delta/s^2)/[2(1+\delta-\delta/s^2)^2]>.4`$ for $s\ge\sqrt2$. Also
```math
0\lt \frac1{\alpha_e}-\frac1{\alpha_d}\le1.5(\sqrt e-\sqrt d).
```
For this, write $1/\alpha_j=2r^2/(1+\delta r)$, $r=1-1/s^2$, $s=\sqrt j$. Its derivative in $s$ is at most $8r/s^3\le\sqrt2$.

Completing the square first in $y$ and then in $X$ gives
```math
\begin{aligned}
M&=G_d-G_e+\frac{X^2}{1/\alpha_e-1/\alpha_d}\\
 &\ge L(\sqrt e-\sqrt d)
     \left(.4-\frac{1.5\,\delta^2 L}{4t_d^2}\right)
  \gt .3 L(\sqrt e-\sqrt d)\gt .05k.
\end{aligned}
```
Indeed $1.5(3.42)^2\cdot46/(4\cdot45^2)=.099636$, and $`\sqrt7-\sqrt6>.196`$. In particular exact coincidence of anchor prices causes no degeneracy.

Take $R=4\sqrt k$. The set $`|D|\le R`$ has at most two components, with total length in $y$ equal to
```math
\frac2{\sqrt\gamma}\left(\sqrt{M+R}-\sqrt{(M-R)_+}\right)
\le\frac{2\sqrt2\,R}{\sqrt{\gamma M}}\lt 257.                   \tag{6}
```
The inequality follows by rationalizing when $M\ge R$ and using $`M<R`$ otherwise. Every active sequence has spacing at least $`1/z_j>1/3`$ in $y$. Thus each contributes fewer than $774$ events to the two components combined, including endpoints. There are at most ten root pairs in any cell and an absolutely bounded number of cells.

For a shorter practical merge, replace $`|D|\le R`$ by
```math
-(v_e+2)\le D\le v_d+2 .
```
By (3) this still contains every ambiguous comparison. Both boundaries remain quadratic equations, and the set on the active span is contained in the region bounded in (6).

## 4. Sweep and inverse formulas

Add all endpoints of the comparison regions, intersected with the active spans, as cuts. All cuts in the same location are one cut. Start with $B(k)=C(k)$ and an empty table. Visit the open intervals and the individual cut points in price order.

1. At an internal cut $T$, compute the exact maximum by the forward rule. Emit a single jump with this new value if it strictly increases the running height. All equal-price offers are included in this comparison. A cut from a quadratic equation need not be an event.
2. On an open interval inside any comparison region, extract the events in that interval from **all** active sequences. Sort the bounded list by price, group equal prices, and use only the highest value of each group. Emit strict records.
3. On every other open interval the ordering of the active sequences is fixed by (2)–(3). If there are any, find the largest curve at the midpoint. Append the consecutive events of this one sequence lying in the interval and strictly above the incoming record. Store just their index range and that incoming record. Set the new record to the last retained height if there is one.

At the right endpoint $k+1$ stop without evaluating a jump. Subtract $k$ from stored prices to report the $u$ coordinates.

For correctness, every price of a varying offer is included as a cut or belongs to a listed sequence. All discarded earlier offers remain feasible, so their contribution is covered by the incoming record. On an interval of type 3 the winning sequence has the highest current discrete value at every time. Even when it has no events on a subinterval, its preceding height was already available and no other sequence can increase the record there. Thus the sweep loses no jumps and counts a simultaneous jump exactly once.

Here are explicit index operations. Set $m_d$ equal to the number of stages. The full sequence $n=P,P-d,\ldots\ge11$ has zero-based index
```math
i=m_d(P-n)/d+j .
```
Both price and height are strictly increasing functions of $i$. A price interval and a strict lower bound on the height select consecutive indices. For an open interval $(A,B)$ and incoming score $b$, solve at each of the at most three stages $s=s_{d,j}$ by using
```math
\frac{x+\delta s/z_d-B}{\delta\rho_d}\lt n\lt
\frac{x+\delta s/z_d-A}{\delta\rho_d},\qquad
n\lt d/2+\sqrt{2d(G_d+j-b)}.                                   \tag{7}
```
An empty or nonpositive radicand gives no indices at that stage. Intersect with $11\le n\le P$, $n\equiv P\pmod d$. For a strict upper bound $`n<q`$ the largest possible representative is $P+d(\lceil(q-P)/d\rceil-1)$; for $`n>q`$ the least is $P+d(\lfloor(q-P)/d\rfloor+1)$. Taking the outermost surviving indices gives the entire range by monotonicity. Equivalently use binary search. Sum the range lengths and singleton counts to get $J_c(k)$. At an indexed event the preceding height comes from the previous index, except at the first index of a stored run, where the incoming record is used.

### Small rows and the unshifted endpoint

For $`k<45`$ the finite all-row menu in [Part VIII, Section 8](08-effective.md) can be swept directly. Take the row-specific offers in [the evaluator](shifted.py), including the continuation at $213$, and all affordable padding counts for its fixed tails. For the integer profiles use every possible $p$ in the row and $P=p+1$, with $1\le n\le P$ and every allowed $s$. One may instead enumerate the actual candidate words produced by the correction table, including the base words. For the two-value offers include every allowed low count. Reprice each resulting list by its actual mass and pair scores and take the strict records in the open row. The numerator in these rows is at most $\lceil45\sqrt7\rceil=120$ for the integer profiles. All other counts are bounded as well. This finite sweep also works in the moderate-shift cases where the small-row offers are needed. Using actual prices and scores for a superset of feasible lists is safe because the all-row menu contains a maximizer at every budget.

If $c=0$ is desired, use the 52 ordinary padded families and the isolated fixed list in the ordinary evaluator. Each family again has at most one padding change in the half-open row. No division by $\delta$ is used at this endpoint.

## 5. A collision with more than one change of leader

Take $k=62$ and $c=6/23765$. The two lattice prices coincide at
```math
x=\frac{89z_2}{2}=\frac{109z_3}{3}=\sqrt{\frac{94109401}{23759}} .
```
At $T_0=62.935$ the value is $1901$ from the sixth-root base. The complete jump list on $`(T_0,x]`$ is as follows. Every price is given by (1) with $s=0$.

| Root $d$ | 3 | 2 | 3 | 2 | 3 | 2 | 2 | 2 | 2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| $n$ | 13 | 11 | 10 | 9 | 7 | 7 | 5 | 3 | 1 |
| New value | 1904 | 1911 | 1914 | 1920 | 1921 | 1927 | 1932 | 1935 | 1936 |

Here are short checks of completeness. For $d=5,6,7$ the ordinary numerators throughout are $140,154,166$. Even at $x$, the extra levels require $n=1406,4061,2330$ respectively, all too large. At $x$ the 28 padded tails reach at most $1895$, attained by the second-root tail $M(6,0)$ with 35 mains. This last finite check amounts to comparing each tail with its maximal padding at squared budget $94109401/23759$. The stable offers are at most $1893$. For $d=2,3$ the ordinary numerators before $x$ are $88,108$; the extra counts at $T_0$ are $17,16$. Sort (1) for these two decreasing progressions down to one and retain the strict records above $1901$. The ordinary bases at $x$ score $1936,1926$, so the common lattice price itself adds no jump.

For an endpoint check, $`k=45,\ c=1/5`$ is stable and the first stable price is exactly $k+1$. Here $J_c(k)=0$.

## 6. Using only rational comparisons on the event prices

[The program](jumps.py) uses the following variant of the sweep.
It treats $n\le12$ individually, and also expands the bounded rows
$`k<128`$ directly. At $k\ge128$ it uses a stream per numerator
$`P=\lfloor dk/z_d\rfloor+1,\ldots,\lfloor d(k+1)/z_d\rfloor+1`$.
The inequality in (4) implies that every relevant long event lies
less than one grid spacing before its center, since
```math
\frac{c(d-1)n}{d-c}\lt 3.5\,\Lambda/\sqrt k\lt 1 .
```
Thus distinct streams of the same root have disjoint spans.
In (4) a weak upper bound on $P$ suffices also for an exact
lattice price at $k+1$. The fixed ordinary offers can be posted
at the neutral prices, since any earlier improvement is included
by the extra-numerator rule. At small rows all constructed lists
are priced at their actual sums. A sum of at most two rational
square roots can be compared with another by squaring and comparing
a difference of square roots with a rational, keeping track of signs.

Here is how to avoid storing algebraic cuts that are not event
prices. Cut at every individual offer and at the first and last
retained prices of each stream. For each pair of overlapping streams
restrict to their common span, and sample the two tests
```math
Q_d-Q_e\gt v_d+2,\qquad Q_e-Q_d\gt v_e+2
```
on **each** stream. Each test comes from a quadratic in time.
On one stream its values are of the form $`a+b\sqrt{a_e/a_d}`$
with rational $a,b$. To split the samples into monotone parts
use bisection on the sign of the consecutive differences. The
divided differences of a quadratic are affine in the midpoint.
Their signs therefore turn at most once even on this nonuniform
mesh. A second bisection on each part gives the constant truth
intervals of the tests. Cut at both ends of each strict sample
range and at every ambiguous sample. The bound (6) applies.

Consider the events strictly inside a gap of these calendar cuts.
If two streams both have events there, the comparison has one
strict sign at **all** of their events in that gap. In fact on
each stream those interior events are bracketed by two more
samples of the same sign, one on or before the left cut, the other
on or after the right cut. If the two signs were opposite, there
would be at least three sign changes of the same quadratic
$`Q_d-Q_e`$. Both signs would occur strictly between occurrences
of the opposite sign. This is impossible. By (3), including its
left-limit version, a strict comparison puts the losing value
below even the winning stream's value just before the event.
The left-limit statement follows by continuity of $`Q_d,v_d`$ and
taking the weak bounds of (3) from below.

It follows that if any interior event beats the incoming record,
the stream with the largest final interior value supplies every
new record in the gap. Indeed a rival dominating this stream at
that last event would have to exceed the final maximum or have
already supplied a larger incoming record. A stream with no
interior event cannot raise the incoming record. Append the
corresponding suffix, then handle all offers at the next cut
together. This proves the implementation with $O(\log(k+2))$
exact comparison and arithmetic operations, independently of
the length of the output runs.

**Other statistics.** For each stored run count its first jump
by subtraction. Every subsequent start of a block has height
$n-L_d+1$, decreasing by $d$ at consecutive starts, and all
its other jumps have height one. This gives the number of jumps
of size at least two and the largest jump without expansion.

For the optional statistic $A_c(k)$ of [Part XX A](20-hits.md)
we use the [all-target classifier](../inverse/all-targets.md).
If the previous value is $b$, all lists scoring more than $b$
at the next jump are exactly the minimum-sum lists for $b+1$.
Use one such query, keeping all tied lists, at each singleton
and at the first price of each run. Inside a run the preceding
price is from the same stream. No different stream can add
another score there by the strict comparisons just proved.
Indeed the all-target rule and its [two-index bound](../inverse/sharp/one-table.md)
place every competitive integer price in the inspected range.
An earlier index already available at $k$ cannot improve on
$C(k)$. Every possible new fixed-tail price is an individual
cut. At positive slack or at root two there is one distinct new
score, and at a block start of every other root there are two,
by Part XX A. Count these by index division. Make one last query
for the target following the final score if it is less than
$C(k+1)$, and always omit $C(k+1)$ itself. This last step includes
ties at the integer endpoint. The inverse work is a bounded
number of calls, also on rows with very long runs.
