# Recovering a whole plateau in one pass

Given an integer $M\ge1$ and a rational $0\le c\lt1$, the
[compact formula](../inverse/compact.md) returns $t=S_c(M)$
and $J=F_c(t)$. There can be many targets **before** $M$ at
this same minimum. Write $L$ for the first.

**Proposition.** The [calculator](../inverse/compact.py) obtains
$L,J$ and the minimum $t$ together with at most **five integer
square roots** at $c=0$ and **sixteen** at $c\gt0$, plus a bounded
number of rational operations and comparisons. A different
[choice of precision](four-roots.md) reduces sixteen to **ten**.
Neither method searches the target interval. Both use
```math
 [L,J]=[1+F_c(t^-),F_c(t)].
```
Indeed all these targets can be attained or exceeded at $t$.
None can be reached at a smaller sum. The left limit exists
since the score is integer valued and nondecreasing.

**Which scores are attained exactly here?** For $c\gt0$, query
all minimizing lists just once at $L$. Their scores and counts
give the complete answer for the plateau. To recover the lists
for any $L\le m\le J$ simply retain scores at least $m$.
There are [at most four scores](../inverse/sharp/four-hits.md)
and [eleven lists](../inverse/ties.md). This extra decoding
step is separate from the operation count for the endpoints.
At zero shift the [ordinary counting problem](../../03-unrestricted-dimension/README.md)
can have much larger answers.

~~~powershell
python -B -X utf8 inverse/compact.py 80 1/5 --plateau --ties
python -B -X utf8 inverse/compact.py 58324 --plateau
~~~

The first gives $[79,91]$ with scores $79,80,91$, each once.
The lists for the specified target 80 have scores 80 and 91.
The second gives $[58324,58325]$ and returns a list scoring 58,325.
See the [separate proof of the missing score](../../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md).

## 1. Strict floors

Define $\lfloor x\rfloor_-=\lceil x\rceil-1$.
Use the [forward computation](six-roots.md) with strict comparisons
to $t$ at every cost threshold. All derived quantities then take
their left-limit values. In particular for $C(k)\lt M\le C(k+1)$
the strict floor of $t/\sqrt{1-c}$ is already $k$ by the
[triangular thresholds](20-hits.md#1-counting-at-an-individual-price).
For this query we may omit labels $d\gt k$ since any score
above $C(k)$ at a smaller sum lies in the same triangular interval
and has a representative among the retained inverse labels.

Write $c=a/b$ and express the winning price as
```math
 t\sqrt b=(\sqrt A+\sqrt B)/\sqrt D,\qquad A,B,D\in\mathbb Z,
 \quad A,B\ge0,\quad D\gt0 .
```
For $d=2,3,5,6,7$ with $d\le k$ set $h_d=d^2(db-a)$.
We need
$w_d=\lfloor dbt\sqrt{d-c}\rfloor_-$.
For positive shift take $Z$ a common multiple of the $h_d$.
Use a single shared cross term
```math
 G=\lfloor 2Z\sqrt{AB}\rfloor_-=
 \begin{cases}
   \lfloor\sqrt{4Z^2AB-1}\rfloor & AB\gt0,\\
   -1 & AB=0 .
 \end{cases}
```
Then compute
```math
 w_d=\left\lfloor\sqrt{
 \left\lfloor\frac{h_d(A+B)+\lfloor G/(Z/h_d)\rfloor}{D}\right\rfloor
 }\right\rfloor.
```
In fact $w_d$ is the largest nonnegative integer with
$Dw_d^2\lt h_d(A+B+2\sqrt{AB})$. For positive integer $m$,
$\lfloor\lfloor x\rfloor_-/m\rfloor=\lfloor x/m\rfloor_-$.
Applying this identity to the cross term proves the formula
including exact equality. The remaining floors in the forward
rule follow by ordinary integer division of $w_d$. All explicit
price tests use [exact comparisons](../inverse/compact.md#6-how-often-must-the-corrections-be-tried)
with strict inequality. Thus the [initial ten roots](../inverse/roots.md) are followed
by at most six more, or five if $AB=0$.

## 2. No extra roots at zero

When $a=0$ only the strict index
$p=\lfloor t\sqrt d\rfloor_-$ is needed. As in the
[three-column formula](six-rows.md#4-why-one-index-per-row-is-enough),
write $q$ for the first index with $H_d(q)\ge M$.
The index $I_d$ equals $q$ or $q-1$. If the
[initial scan](../inverse/prepare.md) stopped early, complete
its missing indices here. Each is computed only once, including
row 6 which needs no root. Since $I_d/\sqrt d$
is itself an offer, $p\le I_d-1$. Also
$q-1-t\sqrt d\lt5$, so $p\ge q-6\ge I_d-6$.
Test $I_d-1$ through $I_d-6$ in decreasing order until the
strict comparison holds. All other comparisons use the same
squaring rule. The initial prices and $J$ use only five roots
at zero because no lengths are needed. This proves the bound.
