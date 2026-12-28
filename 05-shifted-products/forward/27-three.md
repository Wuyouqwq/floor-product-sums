# XXVII D. Ordinary third-root ties at the graph-count peak

Use normalized budgets and count graphs up to permutation after
removing isolated vertices. Suppose $k\to\infty$, $`c>0`$,
$`ck\to\lambda_0=8(t_1-1/2)/3`$, $u\to t_1=13/\sqrt5-5$, and
the optimal score is $C(k)$. Put $z=z_3$,
$p=\lfloor3(k+u)/z\rfloor$ and $v=3(k+u)/z-p$.

**Result.** The ordinary third-root column contributes no graph
unless $H_3(p)=C(k)$. At equality the number of graphs is **5, 2, 2**
in residue order. Their tails, after all exact copies of $z$ have
been removed in a graphwise minimum-mass realization, are as follows.

| $p\bmod3$ | Tail labels |
|---:|---|
| 0 | empty, $111$, $222$, $12$, $42$ |
| 1 | $1$, $22$ |
| 2 | $2$, $11$ |

For label sum $S$ use $(p-S)/3$ main copies. Each digit is the
demand to every main copy. The main clique has demand 3.
Among labels 1 and 2 only the $22$ edges score, with demand 1.
The edge in $42$ has demand 3. Every tail digit $b$ has coordinate
$a_b/z$ except the 2 in $42$, which has coordinate $`a_3z/a_4`$.

## 1. The offset

Always $H_3(p)\le C(k)$ by the affordable reference. On an ordinary
third-root sequence with limiting mass at $\sqrt3$, let $m\sim k/\sqrt3$
be the number of exact copies of $z$ in a realization of minimum mass
for its graph. This uses the demand-preserving pure-support argument
of Part II, §2. Write
```math
t_i=zy_i=b_i+e_i,\qquad b_i=f_c(zy_i),\qquad
S=\sum b_i,\quad E=\sum e_i,\qquad 3m+S=p
```
on the tail. Since $S=o(k)$, the score is at most $H_3(p)+o(k)$
by Part II, (12) and the following estimate. Hence
$H_3(p)=C(k)+o(k)$ and
$p/\sqrt3-k=(\sqrt3-1)/2+o(1)$. The same conclusion holds
immediately if $H_3(p)=C(k)$ is assumed. In either case
```math
v\longrightarrow v_*=\sqrt3\left(t_1-\frac{\sqrt3-1}2-
              \frac{\lambda_0}3\right)=.29243716962559\ldots .
```
The budget implies
$`E\le (a_3/3)v+2\delta S/3<.3`$ eventually.

## 2. A short bound for every tail

Let $q_{ij}$ be the actual tail edge scores and put
$`g_{ij}=3q_{ij}-b_i b_j`$. Subtracting $H_3(p)$ from the score gives
```math
F=\sum b_i(3-b_i)+2\sum_{i\lt j}g_{ij}
  =6(C(k)-H_3(p))+r(3-r),\qquad r=p\bmod3 .                  \tag{1}
```
In particular $F\ge0$. We have
$`g_{ij}\le b_j e_i+(b_i+e_i)e_j`$, since $z^2\ge3$.
Call labels at most 3 low. All low-low scores are bounded by
$`\lfloor b_i b_j/3\rfloor`$, since $`3E+E^2/4<1`$.
For $a$ ones and $b$ twos, $n=a+b$, the low part of $F$ is at most
```math
3n-n^2-2ab\le2 .                       \tag{2}
```

For a high vertex $i$ put $h=b_i\ge4$. Each positive $g_{ij}$
to a low vertex satisfies $`g_{ij}(1-3e_i)\le(h+e_i)e_j`$ by
integrality. For high-high edges use the ordinary product bound
and sum the two endpoint contributions. Thus the sum of positive
$g_{ij}$ over all edges touching the high set is at most
```math
\sum_{i\ {\rm high}}(b_i+e_i)\frac{E-e_i}{1-3e_i}
      \le E\sum_{i\ {\rm high}}b_i .
```
The last inequality follows from
$`(3E-1)b_i+E-e_i<0`$. Consequently
```math
F\le 2+\sum_{i\ {\rm high}}b_i(3-b_i+2E).
```
Every high vertex costs more than $1.6$, and every label at least
5 costs more than 7. Thus $F\le2$, which proves $H_3(p)=C(k)$ by
(1). There is at most one high vertex, necessarily a 4.
Zero labels are now isolated, since $`.3(4+.3)<3`$.

If a 4 occurs, the total positive $g$ incident to it is at most
$`4E<1.2`$, hence at most one. Its contribution to $F$ is therefore
at most $-2$, forcing equality in (2) at 2 and $F=0$.
Exactly one edge must give $g=1$, and none may give a negative
value. The positive edge must go to a 2 by reduction modulo 3.
Every other 1 or 2 would force a nonzero $g$, so the only such
tail is $42$ apart from main labels. In the absence of a 4,
nonnegativity of (2) allows just $n=0,1,2$ or $n=3$ with $ab=0$.
Substitution gives exactly the other entries of the table and
equality in (2). In each case all label-3 entries have exactly
the main edge pattern. Lowering them to $z$ would preserve all
demands, so there are none off the main clique.

## 3. Realizations and row arithmetic

For labels 1 and 2 the stated coordinates clearly attain the
scores for small positive $c$. For $42$ the larger entry $x$
must be at least $`a_4/z>z`$ and its partner at least $a_3/x$.
The sum $x+a_3/x$ increases for $`x>z`$. At $x=a_4/z$ the other
coordinate is $`a_3z/a_4`$ and its scaled value $`a_3^2/a_4\to9/4`$
lies strictly within label 2. Thus this is the minimum tail with
fixed clique. All these lists minimize also with the clique free:
if its smallest coordinate is $`x<z`$, its cost is at least
$`x+(m-1)z^2/x>mz`$ and the tail costs at least the fixed-clique
minimum $Q$. For $x\ge z$ the total is at least $mx+zQ/x$ by
scaling the tail to fit the fixed clique. This increases since
$Q=O(1)$.

The excess cost over $pz/3$, multiplied by $z$, tends to zero
for the ordinary tails and $1/4$ for $42$. Both are strictly less
than the available $`(a_3/3)v\to v_*`$. Hence every listed graph
really occurs at equality. Their label multisets are recoverable
from the graphs, since each vertex has its own label as the most
frequent incident score.

For reference the equality test reduces to $X^2-3Y^2=-2$.
For $3\mid p$ use $X=2k-1$, $Y=2p/3-1$. For $3\nmid p$
use $X=2p-3$, $Y=2k-1$. Conversely, for large positive solutions
the corresponding integer $p$ is the ordinary index at the stated
scales by $`0<v_*<1`$. The optimal-score assumption is still required
to exclude winning offers from the other roots.
