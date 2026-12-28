# The small-shift continuations of 213 and 381

Let $S_c(M)$ be the minimum sum of any finite nonnegative list with
$`\sum_{i<j}\lfloor x_i x_j+c\rfloor\ge M`$. Use original coordinates
and disregard permutations and zero padding. Exponents in brackets
denote multiplicities.

**Theorem.** Throughout $0\le c\le 1/1000$ each of the following
lists is the unique minimizer and scores exactly its target. Its sum
therefore also gives the minimum for equality.

```math
\begin{aligned}
213:\quad &\frac{((pq)^{[7]},(pr)^{[4]},qr)}{\sqrt{pqr}},
&p=3-c,\quad q=5-c,\quad r=7-c,\\
381:\quad &(a^{[15]},b^{[3]},z),
&a=\sqrt{2-c},\quad b=\sqrt{5-c},\quad z=(2-c)/b.
\end{aligned}
```

Both targets are $C(k)+3$ with $k=21,28$ respectively. At 381
this is exactly the [seven-row construction](../seven-rows.md)
$d=2$, index $40$, tail $A_3$, with score $H_2(40)+1$. At 213
**no coordinate has the form $\sqrt{d-c}$ for any integer $d$**.
In fact the three values of $x^2+c$ are
```math
2+\frac{1+c}{7-c},\qquad 4+\frac{1-c}{5-c},\qquad
11+\frac{2+2c}{3-c}.
```
Thus even the value cannot always be obtained by extending the
large-$k$ main-value constructions to small $k$.

There is also an arithmetic distinction. For rational shifts all
coordinates at 213 are rational multiples of one radical. At 381
this happens exactly when $(5-c)/(2-c)$ is a rational square.
Rational shifts of both kinds are dense in the stated interval,
since the inverse map $t\mapsto(2t-5)/(t-1)$ preserves rationality
and rational squares and rational nonsquares are both dense.

## 1. Solving the two demand records by hand

Use the edge scores of the [unique unshifted lists](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md)
as demands. A positive demand $j$ requires product at least $j-c$.
At 213 the three crossing products are $p,q,r$, and the two repeated
groups have internal scores 2 and 4 per edge. At 381 the internal
scores in the two repeated groups are 2 and 5, the low entry scores
2 against each $b$, and $`3<ab+c<4`$, $`1<az+c<2`$. These give the
claimed scores.

For either proposed list $x$ assign nonnegative weights to tight
edges so that the incident weights at $i$ sum to $x_i$.

* At 213 let $X,Y,Z$ be the group sums. Put total weight
  $(X+Y-Z)/2$ on the edges between the first two groups and use
  cyclic permutations for the other two pairs. These totals are
  positive by substitution. Distribute each uniformly.
* At 381 put $a/14$ on each $aa$ edge, $z/3$ on each $zb$ edge
  and $(b-z/3)/2$ on each $bb$ edge.

For any list $v$ satisfying that record, $`t_i=v_i/x_i`$ has
$`t_it_j\ge1`$ on the weighted edges. Thus
```math
\sum v_i-\sum x_i
 =\sum_{i\lt j}\lambda_{ij}(t_i+t_j-2)\ge0. \tag{1}
```
Equality forces every $t_i=1$. This proves unique optimality for
the record.

For **some** positive interval global optimality now follows at once.
Take integer demands totaling $M$ from any minimizing list. There are
no isolated positive entries in such a record by minimality, hence
at most $2M$ entries. Along any sequence $c\downarrow0$ pass to a
fixed record and a convergent subsequence, using the old minimum as
a budget bound. The limit must be the unique unshifted optimizer.
It scores exactly $M$, so the record must be its full score table.
This [finite-record argument](../finite-method.md) works for any
unique exact unshifted optimum. The next steps give the explicit interval.

## 2. A quantitative neighborhood of the old optimum

Write $`y_i=x_i/\sqrt{1-c}`$ for the normalized entries of any
minimizer. Its unshifted score $`\Phi(y)=\sum\lfloor y_i y_j\rfloor`$
is at least $M$. The normalized costs of the displayed candidates
increase weakly with $c$ by Section 1, since their normalized demand
thresholds $(j-c)/(1-c)$ increase weakly. At $1/1000$ direct squaring
gives upper bounds $U=21.868$ and $28.824$ respectively.

Merge entries of product below one until none remain. This preserves
the sum and never decreases $\Phi$. We use only the **unshifted**
score in this operation. The [old interval argument, Sections 4–5](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md)
with these enlarged $U$ still puts every merged list into its region
(A) or (B). For reproducibility these are the complete inputs and
counts of the unchanged [interval checker](../../../lab/native/ScoreBoxes.cs).
Here $B=10^5 U$, $J=B^2-2\cdot10^{10}M$.

| $M$ | $B$ | $J$ | First dimension | Initial boxes | Nodes | Region hits | Unresolved |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 213 | 2186800 | 522094240000 | 10 | 844760 | 13277468 | 711 | 0 |
| 381 | 2882400 | 688229760000 | 13 | 11425025 | 123074099 | 200 | 0 |

From the project root in PowerShell 7 run

~~~powershell
Add-Type -Path 'lab/native/ScoreBoxes.cs' -CompilerOptions @('/optimize','/checked')
[ScoreBoxes]::Run(213,2186800,522094240000,10,1)
[ScoreBoxes]::Run(381,2882400,688229760000,13,1)
~~~

For a smaller interval $0\le c\le3\cdot10^{-14}$ even the original
checks suffice. With $g=S_0(M)$ use $U=g/\sqrt{1-c}$ instead.
For both values $`g^2=7168/15,\ 2539/5+102\sqrt{10}`$ one has
$`10^{10}U^2<\lfloor10^{10}g^2\rfloor+1`$ by squaring, so all rounded
inputs stay unchanged.

The edge upper bounds in (A) and (B) sum to $M$, so the merged
list $v$ has exactly the old score table and every merge preserved
$\Phi$. If there were no merges, the shifted scores, bounded above
entrywise by these floors, must equal them too. Section 1 then finishes
the proof.

## 3. Ruling out a last merge

Apply (1) to $v$ at $c=0$. Its left side is at most $`U-g<0.0082`$.
For any **one specified tight edge** the weights can be chosen to
put at least $2/3$ on it at 213, or $4/5$ at 381.

* At 213 the three totals are $77,28,7$ divided by $\sqrt{105}$.
  Reserve $2/3$ on that edge and subtract it from both endpoint
  capacities and the corresponding total. The remainders are
  nonnegative. Within each group divide every remaining capacity
  proportionally between the two other groups according to the
  remaining totals. Each group pair can realize its prescribed row
  and column sums by their outer product divided by their common total.
* At 381 a specified $aa$ edge can use the entire mass of its two
  endpoints, leaving a regular clique on thirteen entries. The
  original $bb$ weights already suffice. For a $zb$ edge give it
  all of $z$ and balance the remaining triangle with vertex masses
  $b-z,b,b$.

Consequently on every old tight edge,
```math
t_i+t_j-2\lt 0.0123,\qquad 1\le t_it_j\lt 1.013 .
```
At 381 the first bound improves to $0.01025$, hence $`t_i<1.11`$
for every entry by $`t_i+1/t_i\le t_i+t_j`$. At 213 the same reasoning
gives $`t_i<1.12`$. In particular every merged entry is below four.

Reverse the last merge, splitting one entry in proportions
$\theta,1-\theta$ with $`0<\theta\le1/2`$. A merged group contains no
original scoring pair, by induction on merges of product below one.
Every original positive entry had a scoring neighbor by minimality.
Thus each part has some external product at least one and
$`\theta>1/16`$. On a tight edge of old score $h$ the
merged product lies in $`[h,1.013h)`$. Losslessness on this edge forces
the smaller part's floor $l$ to satisfy
```math
|\theta-l/h|\lt 0.013,\qquad 0\lt l\lt h.
```
Two coprime incident scores $h,h'$ would give distinct fractions
at distance at least $`1/(hh')\ge1/35>0.026`$. This excludes every
entry at 213 and every $b$ at 381.

For the remaining entries at 381 there is a tight edge of score two.
The smaller part scores one there,
so $`\theta>1/(2\cdot1.013)>0.493`$. A split of an $a$ loses against
a $b$, since $`0.507\cdot1.11^2\sqrt{10}<2`$ and the old score is
three. A split of $z$ loses against an $a$, since
$`0.507\cdot1.11^2\cdot2\sqrt{2/5}<1`$ and the old score is one.
This excludes the last merge and proves the theorem.
