# All jump prices in rows 9, 10 and 11

Use the normalization of the [preceding two rows](early-jumps.md).
Let $`0<c<1`$ and $e=c/(1-c)$. A pair earns its $j$-th point when
its product reaches $a_j=j+(j-1)e$. Write

```math
a=a_2,\quad b=a_3,\quad g=a_4,\quad f=a_6,\qquad
s=\sqrt a,\quad q=\sqrt b,\quad r=\sqrt g,\quad z=\sqrt f,
\quad C(k)=\binom{k}{2}.
```

Four of the prices will be denoted by

```math
U=3r+2b/r+r/b,\qquad J_k=k-2+2s,\qquad
V=\frac{24+18e}{z},\qquad H=5q+2a/q+q/a .
```

## Result

**Theorem.** For a budget $`k\le T<k+1`$, start with $C(k)$ points.
Add one point for each target $M$ in row $k$ whose price is at most $T$,
counting targets in the same cell separately. Equivalently, the minimum
sum for a score of at least $M$ is the smaller of the listed price and
$k+1$. Every unlisted target $`C(k)<M\le C(k+1)`$ costs $k+1$.

| $k$ | Target $M$ | Price |
|---:|:---|:---|
| 9 | 37 | $\min(U,J_9)$ |
| 9 | 38 | $\min(V,4q+5/q)$ |
| 9 | 39, 40 | $\min(5q+2/q,5s+4/s)$ |
| 9 | 41, 42 | $6s+2/s$ |
| 10 | 46, 47, 48 | $6s+3/s$ |
| 10 | 49 | $7s+1/s$ |
| 10 | 50 | $5q+4/q$ |
| 10 | 51 | $6q+1/q$ |
| 11 | 56 | $7s+2/s$ |
| 11 | 57 | $6q+2/q$ |
| 11 | 58 | $H$ |

Every price increases with $e$. For $e\ge1/4$, only the price for 56
can still be below the end of its row. The result and equality cases
there follow from the [theorem for shifts of at least one fifth](../nearcritical/finite-window.md).
It remains to consider $`0<e\le1/4`$.

Each of the three minima in row 9 switches once from its left term to
its right term. In table order the three values of $1000e$ lie in
$(73,74)$, $(8,9)$ and $(59,60)$. In each case the difference of the
squares, left minus right, increases strictly and has opposite signs
at the stated endpoints. Indeed the derivative of $V^2$ is at least
$64$, while that of $(4q+5/q)^2$ is less than $32$. For the other
two comparisons use the expansion of $U^2$ below and the identity
$(5q+2/q)^2-(5s+4/s)^2=5+25e+4/b-16/a$.

### All minimizers strictly below the end of a row

Ignore permutations and zeros. Brackets indicate multiplicities.
For a price $mp+\ell/p$ use
$`R_p(m,\ell)=(p^{[m]},(1/p)^{[\ell]})`$ with $p=s$ or $q$.
Its score is $jC(m)+m\ell$, with $j=2$ or $3$ respectively.
The other four prices have the following lists.

| Price | List | Actual score |
|:---|:---|---:|
| $U$ | $`(r^{[3]},(b/r)^{[2]},r/b)`$ | 37 |
| $J_k$ | $`(s^{[2]},1^{[k-2]})`$ | $C(k)+1$ |
| $V$ | $`(z^{[2]},g/z,(b/z)^{[2]},a/z)`$ | 38 |
| $H$ | $`(q^{[5]},(a/q)^{[2]},q/a)`$ | 58 |

Keep every option attaining the least price for the target. At a switch
take the union of both sets of minimizers. There are two additions.

* Whenever the price for 39 is $5q+2/q$, also include
  $`D_3=(q^{[3]},(a/q)^{[4]})`$ and
  $`D_4=(q^{[4]},(a/q)^{[2]},1/q)`$.
  Each scores 39. The equally costly $R_q(5,2)$ scores 40.
  At the switch, $R_s(5,4)$ also scores 40 at this price, so four
  lists minimize the cost of reaching 39 and two minimize it for 40.
* For 51 also include $`D_5=(q^{[5]},(a/q)^{[2]})`$.
  It and $R_q(6,1)$ both score 51.

The cost identities follow from $2a=b+1$. The scores follow from
pairwise multiplication. For example, in the list for $V$ the two
copies of $z$ earn six together and each earns $4,3,3,2$ against
the remaining entries. Among those four entries the scores are
$2,2,1,1,1,1$. In particular $gb-af=e+e^2$ and $ab-f=2e+2e^2$.

The distinct prices in each row increase strictly in table order
before truncation. In row 9,
$`U^2\le841/9+57e<96+64e\le V^2`$, while
$(4q+5/q)^2\ge289/3+26e$. The latter lower bound exceeds
$841/9+57e$ for $e\le0.073$ and $70+40a/3\ge J_9^2$ for
$e\ge0.073$. The rest follows from
```math
(5s+4/s)^2-(4q+5/q)^2=(2-7e)(1-1/(ab))\gt 0
```
and $`5q+2/q>4q+5/q`$. In row 10 use
$`(5q+4/q)^2-(7s+1/s)^2=3+e+16/b-1/a>0`$.
In row 11 use $`(6q+2/q)^2-(7s+2/s)^2=6+23e+4/b-4/a>0`$
and $H-(6q+2/q)=(b/a-1)/q$.

## Finite verification

The checker [verify_ninth.py](verify_ninth.py) combines
[box subdivision](../nearcritical/finite-window.md) with
[two-endpoint certificates](early-jumps.md). It needs only the
Python standard library and the local [verify_window.py](../nearcritical/verify_window.py).
Run `python -B verify_ninth.py` in this directory for all three rows,
or append a row number to check just that row. Counts are summed
over the number of high entries after removing duplicate patterns
for each such number.

| $k$ | Boxes | Demand patterns | Left for hand proof |
|---:|---:|---:|---:|
| 9 | 76,691 | 7,240 | 16 |
| 10 | 193,481 | 15,468 | 13 |
| 11 | 495,198 | 29,838 | 3 |

### Covering every possible score table

Suppose the sum is below $k+1$ and the score is $B=C(k)+d$ with $d\ge1$.
Discard entries with no positive edge and sort in decreasing order.
Call the $h$ entries $x_i\ge1$ high. Let $Q$ be their sum and $S$
the sum of the remaining low entries. Low pairs score zero. Thus
```math
2B\le (Q+S)^2-\sum_i x_i^2-S^2 \lt  (k+1)^2h/(h+1).
```
This gives $3\le h\le9$ in row 9 and $4\le h\le k$ in the other two rows.
The [binary bound](../nearcritical/all-budgets.md#the-binary-bound)
forces at least two points on the leading pair.

Set $D=2^{13}$. Cover the high entries by half-open intervals
$`L_i\le D(x_i-1)<R_i`$, initially $`[0,(k+1-h)D)`$.
Numbering from one, the ordering lets us reduce $R_i$ to
$`\lceil((k+1-h)D-\sum_{j>i}L_j)/i\rceil`$ if smaller.
Bisect a widest interval, propagating the lower bound to earlier
entries and the upper bound to later ones. The stopping widths
affect only the running time.

Put $`U_i=D+R_i`$. The excess over one point on a high pair is at most
$`H_{ij}=\lfloor(U_iU_j-1)/D^2\rfloor-1`$. Write $W$ for the sum of
these upper bounds. With $`Q_0=\max(h+\sum L_i/D,(k+1)/2)`$,
the cross score is strictly below $`Q_0(k+1-Q_0)`$ since it is at most $QS$.
For a low entry to earn its $j$-th point against $x_i$ it must cost
at least $jD/U_i$, with $`jD<U_i`$. Round these prices down to
multiples of $1/D$ and sort the combined list. A low entry earning
$t$ points costs at least the $t$-th price $P_t$. For any number of
low entries a lower bound on their cost is given by
```math
F(0)=0,\qquad F(m)=\min_{1\le t\le m}(F(m-t)+P_t),
```
using only defined prices. Deleting one point cannot raise the cost,
so $F$ is nondecreasing. Keep the largest $m=M$ satisfying both the
cross-score bound and $`F(m)<k+1-h-\sum L_i/D`$.

The gain is at most $G_0=C(h)+W+M-C(k)$. Prune if this is nonpositive.
At a leaf delete at most $G_0-1$ units from the array $H$, each time
subtracting one at a corner that preserves the nonincreasing order
along rows and columns. This reaches every eligible array $A\le H$
of high extras. Indeed, if a cell still above target has an equal
neighbor to its right or below it, that neighbor is also above target.
After $j$ deletions consider each $1\le d\le G_0-j$ with required
cross score $m=M-G_0+j+d$. For the remaining budget only, each
high edge $`x_i x_l\ge1+A_{il}`$ also lets us raise $L_i$ to at least
$`\lfloor(1+A_{il})D^2/U_l\rfloor-D`$.

The cross scores $(b_i)$ of one low entry are nonincreasing,
componentwise at most those of the previous low entry, and satisfy
$`b_iD<U_i`$. Enumerate all sequences of nonzero rows with total $m$.
Charge each row $`\max_i b_iD/U_i`$ rounded down to a multiple of $1/D$
and prune using $F$ for the remaining score. This covers every actual
demand pattern.

### One certificate for a whole interval

For an edge requiring product at least $1+w+we$, allocate nonnegative
fractions $\alpha,\beta$ at its two endpoints. The fractions at a
vertex sum to at most one. AM–GM gives the lower bound on total sum
```math
L(e)=\sum_{\rm edges}2\sqrt{\alpha\beta(1+w+we)}
      +\sum_{\rm high}\text{unused fraction}.
```
The last term is valid because high entries are at least one. On
squaring, cross terms are multiples of geometric means of nonnegative
affine functions, so $L(e)^2$ is concave. The squared upper bounds
used for comparison are convex. It therefore suffices to test both
endpoints. The checker uses $P=10^8$ integer units per vertex, clips
allocations to the remaining supply and rounds square roots down.
Floating point only suggests fractions and the multiplicities below.

To certify an exact tie at $e=0$ with squared target $L_0$, take
positive integer multiplicities $v_i$ and put $K=\sum v_i$. Form two
copies of this multiset and match only edges satisfying
$`L_0v_iv_j=K^2(1+w)`$. A high vertex may match itself with $w=0$.
For a perfect matching assign $1/(2v_i)$ per incidence at $i$.
The resulting bound is
```math
\frac{\sqrt{L_0}}K\sum_{\rm matched}\sqrt{1+\frac{we}{1+w}} .
```
The checker verifies every multiplicity and matched edge. A tie at
the left endpoint requires strict improvement over the comparison
price at the right, unless the left bound already reaches $k+1$.
A bound of $k+1$ remains valid for all larger $e$.

The table gives the price used to construct the squared upper bound
on each interval. Endpoints are in units of $1000e$. Either candidate
can be used near a switch since it suffices to beat the smaller price.
When the final test ends before $250$, its right endpoint already
gives a lower bound of at least $k+1$. Monotonicity covers the rest.

| Actual score | Interval and comparison price |
|:---|:---|
| 37 | $`[0,73]`$ with $U$, $`[73,250]`$ with $J_9$ |
| 38 | $`[0,10]`$ with $V$, $`[10,150]`$ with $4q+5/q$ |
| 39, 40 | $`[0,60]`$ with $5q+2/q$, $`[60,100]`$ with $5s+4/s$ |
| 41, 42 | $`[0,65]`$ with the listed price |
| 46 to 48, 56 | $`[0,250]`$ with the listed price |
| 49 | $`[0,180]`$ with the listed price |
| 50, 51 | $`[0,20]`$ with the listed price |
| 57 | $`[0,160]`$ with the listed price |
| 58 | $`[0,60]`$ with $H$ |
| All other positive gains | Compare with $k+1$ at $e=0$ alone |

Except for $U,J_9,H$, use the squared price itself, the square of an
affine function divided by a positive affine function. For the three
exceptions use $`841/9+57e,\ 70+40a/3,\ 1681/12+75e`$, respectively.
The middle bound follows from $\sqrt a\le(a+9/4)/3$.
For the other two, differentiate
```math
\begin{aligned}
U^2&=9g+(16g+16+4/g)/9+12b+13-3/(2b)-1/(2b^2),\\
H^2&=26b+20a+26+1/b-8/a-1/a^2
\end{aligned}
```
with respect to $e$. The derivatives are less than $57$ and $75$,
respectively.

## Hand proof for the 32 remaining demand patterns

The checker prints the score, the array of high extras and the low
cross rows. The table uses each construction's full score table to
denote its demands. The complete graph for $J_k$ has two possible
markings, either $k$ high entries or $k-1$ high entries and one low.
In $R^-$ one point is missing on the last high pair or on the last
cross edge. The four ordered ways to lose two points in $R^{--}$
are treated below.

| Score | Remaining patterns | Count |
|---:|:---|---:|
| 37 | $J_9,U$ | 3 |
| 38 | $V,R_q(4,5)$ | 2 |
| 39 | $`D_3,D_4,R_q^-(5,2),R_s^-(5,4)`$ | 6 |
| 40 | $`R_q(5,2),R_s(5,4)`$ | 2 |
| 41, 42 | $`R_s^-(6,2),R_s(6,2)`$ | 3 |
| 46 | $`J_{10},R_s^{--}(6,3)`$ | 6 |
| 47, 48 | $`R_s^-(6,3),R_s(6,3)`$ | 3 |
| 49, 50 | $`R_s(7,1),R_q(5,4)`$ | 2 |
| 51 | $`D_5,R_q(6,1)`$ | 2 |
| 56, 57, 58 | $`R_s(7,2),R_q(6,2),H`$ | 3 |

**Full patterns.** In $R_p(m,\ell)$ the first $m$ entries have mean
$u\ge p$ by pairwise AM–GM. Equality requires all leaders to coincide.
Each low entry costs at least $1/u$, so the total is at least
$mu+\ell/u$, strictly increasing for $u\ge p$. For $J_k$ the leading
pair costs at least $2s$ and all products among the other $k-2$ entries
are at least one. Thus the total is at least $J_k$, with equality
only for the listed vector. In row 10,
$J_{10}-(6s+3/s)=8-4s-3/s$ is strictly positive for
$`\sqrt2<s<3/2`$. At $s=3/2$ both prices reach the end of the row.

**Missing points.** If one or two points are missing only among high
pairs, take a cycle through all high entries avoiding the deficient
edges. With two such edges $(4,6),(5,6)$ the cycle
$1,6,2,3,4,5,1$ works. AM–GM along the cycle still gives $u\ge p$,
with equality only for equal entries. If only one cross edge is
missing, use the mean $u\ge p$ of the first $m-1$ entries. The total
is at least $(m-1)u+(p^2+\ell)/u$, again strictly increasing.
In $R_s^{--}(6,3)$ the three other possibilities are one missing
point on the last high pair and one missing cross edge, two missing
cross edges at the same high entry, or two at the same low entry.
The first four high entries meet all remaining entries with the full
demands. Their mean $u$ gives the lower bound $4u+(2a+3)/u$,
strictly increasing for $u\ge s$. Thus equality in every deficient
pattern restores the complete scores. This accounts for the skipped
scores.

**Other patterns.** Take the mean $u$ of the leading group in each
pattern. Its internal demands bound $u$ from below. For $V$ we have
$u\ge z$. The demands from the other four entries to the leading
pair give $T\ge2u+(g+2b+a)/u$. Since $`2f-(g+2b+a)=2e>0`$,
the minimum occurs at $z$. For $`D_3,D_4,D_5`$ the respective bounds
are $`3u+4a/u,\ 4u+(2a+1)/u,\ 5u+2a/u`$, all strictly increasing
for $u\ge q$.

For $U,H$ put $(m,p,A)=(3,r,b),(5,q,a)$ respectively.
The middle pair has mean $v\ge A/u$ and the smallest entry is at least
$1/v$. Since $`T<k+1`$, in both cases $`A/u>1/\sqrt2`$. Thus
```math
T\ge mu+2v+1/v\ge mu+2A/u+u/A\ge mp+2A/p+p/A.
```
The last step uses $u\ge p$ and $`m>2A/p^2`$. In each bound equality
forces every leader to equal the square root of its internal demand
threshold and every remaining entry to attain its individual lower
bound. This proves the asserted list of all minimizers.
