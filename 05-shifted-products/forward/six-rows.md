# The original problem in six rows and three columns

Let $x_i\ge0$ and allow any finite number of entries. Write
```math
 \Phi(x)=\sum_{i\lt j}\lfloor x_i x_j\rfloor,\qquad
 F(t)=\max_{\sum x_i=t}\Phi(x),\qquad
 g(M)=\min_{\Phi(x)\ge M}\sum x_i .
```
One table gives **both** functions at all input sizes, including
the first few scores. Use $g(0)=0$. The older
[53-family formula](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
gives the classification behind the table.
The [positive-shift formula](six-roots.md) uses the same six labels.

## 1. The table

Use $d\in\{1,2,3,5,6,7\}$. For an integer $p\ge0$ put
```math
 r=p\bmod d,\qquad H=H_d(p)=\left\lfloor\frac{(2p-d)^2}{8d}\right\rfloor,
 \qquad z=\sqrt{10}.
```
The three entries $\delta_1,\delta_2,\delta_3$ in row $d$ tell us
when we can add one, two or three points to $H$. **Read every
missing entry as 1**, including a failed condition or any column
past the third. A bracket is 1 when its condition holds and 0 otherwise.

| $d$ | $\delta_1$ | $\delta_2$ | $\delta_3$ |
|---:|:---|:---|:---|
| 1 | $2/3$ | $5/6$ | $224/\sqrt{105}-21$ only at $p=21$ |
| 2 | $17z/5-10$ if even, $5z-15$ if odd | $6z-18$ if even, $22z/5-13$ if odd | $6z-18$ if even |
| 3 | $1/2$ | $7\sqrt2-9$ if $r=0$ | |
| 5 | $[r\ne0]/4$ | $3z-9$ if $r=1,4$, otherwise $1/2$ | $4z-12$ if $r=2,4$ |
| 6 | 0 | $2[r\ne0]/5$ | |
| 7 | 0 | 0 if $r=0$ | |

Even and odd refer to $p$. Apply two small-score conventions
**within the row**. Use entries equal to zero only when $H\ge6$.
Use entries strictly between zero and one from $H=36$ in rows
1 and 3, and from $H=66$ elsewhere. Replace any disabled
entry by 1. Each resulting row is nondecreasing.

**Fixed sum.** In each row put $p=\lfloor t\sqrt d\rfloor$.
```math
 \boxed{\displaystyle F(t)=\max_d\left(
 H_d(p)+\sum_{j=1}^3[\{t\sqrt d\}\ge\delta_j]\right).}         \tag{1}
```

**Fixed target.** For $M\ge1$ put
```math
 p=\left\lfloor\frac{d+\sqrt{8dM-1}}2\right\rfloor,\qquad
 j=M-H_d(p),\qquad
 \boxed{\displaystyle g(M)=\min_d\frac{p+\delta_j}{\sqrt d}.}   \tag{2}
```
In particular one floor per label suffices in either direction.
The two uses of $p$ refer to different inputs. No search over
multiplicities is required. The [exact query](../inverse/compact.py)
uses the equivalent digit and tail construction to return a vector.

## 2. Three checks by hand

* Take $M=8$. In row 6, $p=12$ and $H=6$. The two zero
  thresholds are active together. This gives $12/\sqrt6=2\sqrt6$.
  All other rows cost more.
* Take $M=213$. The first row has $p=21,H=210$.
  The third threshold gives $224/\sqrt{105}$. The nearby row 2
  candidate has $p=30$ and gives $6\sqrt2+6\sqrt5$, slightly larger.
* Take $M=58\,324$. In row 2, $p=484,H=58\,322$. Columns two
  and three coincide. The minimum $233\sqrt2+6\sqrt5$ therefore
  suffices for **58,325** as well. The separate
  [optimizer calculation](../../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md)
  shows that no list of this minimum sum scores exactly 58,324.

## 3. Why the small conventions suffice

The [reference table](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md#expressing-the-candidates-in-terms-of-the-reference-function-h_d)
writes each ordinary candidate as $(p+\delta)/\sqrt d$ with
score $H_d(p)+j$. Fill in every lower score at the same sum.
For example a jump directly from $H+1$ to $H+3$ gives identical
entries in columns two and three. The positive offsets in row 1
come from main value 2, folded into the two parities of $p$.
The fixed 213-point vector is included once, as the third column
of row 1 at $p=21$. These are exactly the entries of Section 1
when there are enough copies of the main value.

We must check two things at short lengths. First, replacing the
small-score entries by 1 cannot remove the minimum. At $M\ge69$
every candidate from a bonus of at most three has $H\ge66$.
For $M\le68$ the [initial minima](../../04-computations/exact-results-through-381.md)
are recovered as follows. The six ordinary pair scores $H_d$
alone suffice except at $8,31,37,38,58,67$. At those targets use

| $M$ | $d$ | $p$ | $H$ | Column used | Minimum |
|---:|---:|---:|---:|---:|:---|
| 8 | 6 | 12 | 6 | 2 | $12/\sqrt6$ |
| 31 | 5 | 20 | 30 | 1 | $20/\sqrt5$ |
| 37 | 1 | 9 | 36 | 1 | $29/3$ |
| 38 | 6 | 24 | 36 | 2 | $24/\sqrt6$ |
| 58 | 3 | 20 | 57 | 1 | $41/(2\sqrt3)$ |
| 67 | 1 | 11 | 66 | 1 | $38/3$ |

Second, every entry we keep has enough copies of its main value.
At zero offset the condition $H\ge6$ gives $p\ge11,12,13$ for
$d=5,6,7$. The words of the original table fit in every required
residue. In row 5 at $r=0$ use the word `23` and append 5's.
In rows 6 and 7, for instance, $p=12$ and $14$ respectively
already allow the two-point words `2334` and `2444`.

For a strictly positive offset below 1, the conditions on $H$
give $p\ge9,18,17,29,32$ in rows $1,2,3,5,6$ respectively.
Here are the count checks in the notation of the
[short corrections](../inverse/compact.md#2-one-index-below).

* In row 1 use the label 4 construction at $2p+1$.
  The larger of the two required tails has three high entries
  at odd $p$ and five at even $p$. Both fit from $p=9$ on.
  The third column is precisely the exceptional list.
* In row 2 the largest base count $B$ of fifth roots is six,
  so $3B\le p$. In row 5 at most four second roots are needed
  before the exchange, leaving at least one fifth root to exchange.
* Write $p=dn+r$. The reciprocal construction requires
  $n\ge d+j-r-1$. For row 3 only $j=1$ is needed and
  the other triangle at $r=0$ requires $n\ge3$. For row 5
  at $p=29$ the residue is 4 and from $p=30$ on $n\ge6$.
  For row 6 use $r\ge2$ at $32\le p\le35$. From $p=36$
  on $n\ge6$ and only $r\ge1$ needs a positive offset.

## 4. Why one index per row is enough

At $p=dn+r$ write $H_d(p)=dC(n)+nr$, where $C(n)=n(n-1)/2$.
The increment from $p$ to $p+1$ is $n$. Every active bonus in
the table is at most $n$ by the two small-score conventions and
the column conditions. Thus all gains at a given index are
covered by the next ordinary score. Earlier indices can be
ignored in (1), proving the forward formula.

In (2) the prescribed $p$ is precisely the last integer with
$H_d(p)\lt M$. Solve $(2p-d)^2\lt8dM$ on the increasing branch.
Within this index the first affordable way to gain at least $j$
is the $j$-th column, or the next ordinary index if this column
is missing. This proves (2), with ties preserved at the level
of the value.

One can even get the entire interval $[L,R]$ of targets with
the same minimum sum from these six integer square roots.
[Reusing three of them](../inverse/roots.md) reduces the count to
five. For $k\ge6$ use $X=12M$ in the Newton step there
and subtract one from the resulting ceiling index. Smaller rows
can be handled by direct comparisons.
Let $t=g(M)$. For the right endpoint, evaluate (1) at $t$ in
each winning row of (2). Its index is $p$ or $p+1$ according
as the selected offset is below 1 or equal to 1. A nonwinning
row cannot reach $M$ yet. For the left endpoint use
$L=1+F(t^-)$, taking a strict comparison in (1) and the last
index **strictly** below $t\sqrt d$ in every row.
No further square root is required. If $C(k)\lt M\le C(k+1)$
then $k\lt t\le k+1$ by sampling. In the notation of (2),
```math
 p-t\sqrt d\lt(d+\sqrt d)/2\lt5,\qquad t\sqrt d\le p+1 .
```
Hence comparing $p,p-1,\ldots,p-5$ with $t\sqrt d$ suffices,
and the three column comparisons at the selected index are
comparisons between sums of at most two square roots on each
side. They reduce to integer arithmetic by
[squaring twice](../inverse/compact.md#6-how-often-must-the-corrections-be-tried).
