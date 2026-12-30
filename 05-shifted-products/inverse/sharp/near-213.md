# Why allowing one point of loss still leaves 213 exceptional

Suppose a finite nonnegative list $x$ satisfies
```math
\sum x_i\le t_*=\frac{224}{\sqrt{105}},\qquad
\sum_{i\lt j}\lfloor x_i x_j\rfloor\ge212 .
```
Thus it is within one point of the maximum at $t_*$.
For each $d$ erase any number of copies of **one** value $v$.
The following lower bounds hold for the remaining entries.

| $d$ | 1 | 2 | 3 | 5 | 6 | 7 |
|---:|---:|---:|---:|---:|---:|---:|
| Strict lower bound for $\sum_{x_i\ne v}\{\sqrt d\,x_i\}$ | 0 | .974 | .900 | .650 | .400 | 0 |

Without erasing anything, $\sum_i\{x_i\}\gt5/6$.
Braces denote fractional parts. In particular no family with one
or two free multiplicities can serve this sum and one of the
[repeated tests](additive-lower.md) assigned to it there. The test
would force $\sqrt d$ to be free and give a smaller upper bound
on the fractional parts in the fixed multiset. Copies of $\sqrt d$
contribute zero, so erasing the other free value gives a contradiction.

## 1. Two possible shapes after merging

Merge two entries with product below one into their sum until
all remaining products are at least one. Delete zeros. No merge
loses score, and every pair of original entries inside a merged
block scores zero. Increase the smallest block by any unused
amount, at most $t_*-131/6\lt.027$ by
[the minimum at 212](../../../04-computations/exact-results-through-381.md).
The following table bounds the enlarged blocks. An interval
$[l,h)$ specifies $l\le256x^2\lt h$.

| Case | Group | Number | Interval |
|:---|:---|---:|:---|
| A | Large | 8 | $[1020,1152)$, at least seven in $[1024,1152)$ |
| A | Middle | 3 | $[573,608)$ |
| A | Small | 1 | $[447,480)$ |
| B | Small | 7 | $[540,560)$ |
| B | Middle | 4 | $[1070,1120)$ |
| B | Large | 1 | $[2984,3030)$ |

The gap between successive groups exceeds $.027$, so the added
amount went into the smallest group. Section 4 reproduces the
interval check. In descending group order the upper bounds on
pair scores are

```math
A:\ \begin{pmatrix}4&3&2\\3&2&2\\2&2&-\end{pmatrix},
\qquad
B:\ \begin{pmatrix}-&7&5\\7&4&3\\5&3&2\end{pmatrix}.
```

The entries add to 212 and 213 respectively, counting all unordered
pairs of blocks. Thus all the bounds in A are saturated by the
original contributions. In B at most one pair of blocks can fall
short by one.

## 2. Locating single entries before merging

Suppose one block of size at most $L$ has two saturated edges to
blocks of sizes at most $B,C$ with scores $u,v'$. Assign the
score contributed to these blocks by each original entry of the
first block. If one entry receives $(i,j)$ with $0\lt i+j\lt u+v'$,
then
```math
L\ \ge\ \max(i/B,j/C)+\max((u-i)/B,(v'-j)/C).
```
The following minima over $0\le i\le u,0\le j\le v'$ subject to
the strict restriction contradict this. The last column is rounded
down. Consequently a single original entry carries both scores
and is at least $\max(u/B,v'/C)$. Call it the main entry of this block.

| Block | $L$ | $(u,v')$ | $(B,C)$ | Minimum at least |
|:---|---:|:---|:---|---:|
| A large | 2.122 | $(4,3)$ | $(2.02,1.52)$ | 2.143 |
| A middle | 1.542 | $(3,2)$ | $(2.02,1.37)$ | 1.720 |
| B small | 1.480 | $(2,3)$ | $(1.48,2.092)$ | 1.631 |
| B middle | 2.092 | $(3,4)$ | $(1.48,2.092)$ | 2.109 |
| B large | 3.441 | $(5,7)$ | $(1.48,2.092)$ | 3.461 |

In A there are at least two large blocks of size at most 2.02
and a middle one at most 1.52. These follow by summing the lower
bounds on the other blocks and comparing with $t_*$. In B the one
possible short edge still leaves a choice of saturated neighbors
in each indicated group.

## 3. The fractional parts

The total contribution of a block before erasure is at least
the fractional part of its scaled sum, since
$\sum\{u_i\}\ge\{\sum u_i\}$.

**Case A.** Choose a large block of size at most 2.007, which
exists by subtracting the lower bounds on the smaller groups
from $t_*$. Its main entry is between $4/2.02$ and 2.007.
If this entry is erased, all three middle blocks and the small
block remain untouched. They contribute more than the required
bounds. For example at $d=2$ their contribution exceeds
$3\cdot.115+.868-\sqrt2\cdot.027$. At $d=7$ the small block
alone has positive fractional part.

If this entry remains, it suffices alone at $d=6,7$.
For $d=2,3,5$ use all eight large main entries whenever the
erased value is below $4/2.02$. Their range is
$[4/2.02,\sqrt{1152}/16)$, giving fractional parts above
$.79,.42,.42$ respectively. For an erased value at least
$4/2.02$ the smaller groups again suffice. At $d=1$ a middle
main entry has nonzero fractional part. Erasing it cannot affect
the small block, whose sum is strictly between one and two.

**Case B.** If none of the seven small main entries is erased,
their range $[3/2.092,1.48]$ suffices for $d=1,3,5,6,7$.
For $d=2$ also keep the four middle main entries, each in
$[3/1.48,2.092]$, unless one is erased. In that case all seven
small blocks and the large block are untouched, since its main
entry is at least $5/1.48$ and the remainder is below $.07$.
Their contribution exceeds $7\cdot.053+.828-\sqrt2\cdot.027$.

If any small main entry is erased, the four middle blocks and
the large block are untouched by the main-entry bounds. At
$d=1,2,3,5,7$ the four middle blocks suffice. At $d=6$ write
$Y$ for the total of the four middle blocks and $z$ for the large
block. Their contribution is at least $\sqrt6(Y+z)-28$.
If $Y+z\le w=28.4/\sqrt6\lt11.595$, then
```math
w\ge Y+z\ge z+5/\sqrt6+21/z ,
```
since three middle blocks score seven against the large block.
This forces $z\gt3.42$ by monotonicity. Three middle blocks meet
all seven small blocks at score three. The least of those middle
blocks is at most $(Y-5/\sqrt6)/3$. Hence the total sum is at least
```math
Y+z+\frac{63}{Y-5/\sqrt6}
\ \ge\ w+\frac{63}{w-3.42-5/\sqrt6}\ \gt\ 21.866\ \gt\ t_* .
```
The first inequality uses that the expression decreases in $Y$
in this range. This proves the last bound. Without any erasure
the three middle blocks of A or the seven small blocks of B
already give the assertion at $d=1$.

## 4. Reproducing the two boxes

Use the [ordinary interval proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md)
at target 212 with squared sum $7168/15$. It gives minimum merged
length nine and the bounds below at the scales $10^5,10^{10}$.
The original program treats target 212 by the general branch. The
code only adds the interval test inside the reporting function.
The arrays of lower and upper endpoints there are in descending
coordinate order. Run in PowerShell 7 from `05-shifted-products`.
The source file stays unchanged.

~~~powershell
$ErrorActionPreference='Stop'
$src = Get-Content -Raw -LiteralPath ..\lab\native\ScoreBoxes.cs
$part = @'
bool A=N==12 && l[6]>=1024 && l[7]>=1020 && h[0]<=1152 &&
 l[10]>=573 && h[8]<=608 && l[11]>=447 && h[11]<=480;
bool B0=N==12 && l[0]>=2984 && h[0]<=3030 && l[4]>=1070 &&
 h[1]<=1120 && l[11]>=540 && h[5]<=560;
if(A) countA++; else if(B0) countB++; else throw new Exception("outside");
seen.Add(val);
'@
$src = $src.Replace('static int Width;', 'static int Width; public static int countA,countB;')
$src = $src.Replace('if(seen.Add(val)) Console.WriteLine($"{M} {N} {val}");', $part)
Add-Type -TypeDefinition $src -CompilerOptions @('/optimize','/checked')
[ScoreBoxes]::Run(212,2186016,538666666666,9,1)
if ([ScoreBoxes]::countA -ne 62748 -or [ScoreBoxes]::countB -ne 5238) {throw 'counts'}
[ScoreBoxes]::countA
[ScoreBoxes]::countB
~~~

The calculation visits 20,941,652 nodes. Its 67,986 remaining
boxes have just 908 different pairs of tables of floor bounds.
Checking the coordinate intervals before grouping by floor bounds
gives 62,748 boxes of A and 5,238 of B.
