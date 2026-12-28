# Four possible graphs on the zero-gain plateau

Use normalized coordinates, $t=k+u$, $k$ integral, $`0\le u<1`$.
Write $C(k)=k(k-1)/2$, $d=1/(1-c)$, $a_j=1+(j-1)d$, $a=a_2$,
$b=a_3=2a-1$, and $f(v)=\lfloor(1-c)v+c\rfloor$.
The graph of a vector has edge weights $`f(x_i x_j)`$. Omit isolated
vertices. The plateau in question is $\widehat F_c(t)=C(k)$.

**Theorem.** For $c\ge1/5$ and $k\ge11$, at every budget on this
plateau the following table gives **all** optimizer graphs. A row is
present exactly when its threshold is at most $u$. Each row has a clique
of $m$ anchors with mutual weight one. The next columns give the least-cost
extra coordinates, their weights to each anchor, and their internal
weights in pair order $12,13,23$ as applicable.

| Graph | $m$ | Extra coordinates | To anchors | Internal | Threshold |
|:---|---:|:---|:---|:---|:---|
| I | $k$ | — | — | — | $0$ |
| II | $k-2$ | $a,1/a$ | $2,0$ | $1$ | $a+1/a-2$ |
| III | $k-3$ | $a,b/a$ | $2,1$ | $3$ | $a-1-1/a$ |
| IV | $k-4$ | $a,a,1/a$ | $2,2,0$ | $4,1,1$ | $2a+1/a-4$ |

The displayed realizations take the anchors equal to one. To describe
all vectors, impose just the positive edge lower bounds on some subset
of coordinates and the total budget. They suffice by counting scores.
Coordinates left over can be arbitrary within that budget.

The thresholds are strictly increasing in table order. Rows IV, III,
II respectively become unavailable for every $`u<1`$ at

```math
\boxed{\quad c=\frac{5-\sqrt{17}}4,\qquad
 c=1-\frac1{\sqrt2},\qquad c=\frac{3-\sqrt5}2.\quad}
```

Thus the last constant is the sharp shift for eventual uniqueness of
the graph at **every** fractional budget. The value already stabilizes
at $c=1/5$. For $k\ge12$ all budgets in this parameter region are on
the plateau by [the all-budget table](finite-window.md).

The proof for $k\ge23$ is elementary apart from the usual convex
multiplier equations. A finite check lowers 23 to the sharp uniform
cutoff 11. At $k=10,c=1/5$ five copies of $3/2$ and five reciprocals
give $45=C(10)$ at $t=65/6$ and are optimal by the all-budget table.
Their graph has ten weight-two edges and no edge of weight three or
four, distinguishing it from the four rows.

There is also a sharper **computer-free** result in the range
$`c\ge c_*=(2\sqrt2-1)/(2\sqrt2+1)`$ where the binary value formula
holds at every budget. There, graph I is the only possibility for
all $k\ge7$, and 7 is sharp. The last section proves this independently.

## 1. Equality in the tail bound

For any finite list with $`b_i=f(y_i)`$, $`e_i=y_i-b_i`$, assume
$`E=\sum e_i<1`$. Then $`b_i=\lfloor y_i\rfloor`$ and
$`e_i\ge (b_i-1)/4`$ for $b_i\ge1$. Write $A=\sum b_i$ and
$`g_{ij}=f(y_i y_j)-b_i b_j`$. All these gains are nonnegative since
$`a_s a_t-a_{st}=(s-1)(t-1)d(d-1)\ge0`$ for $s,t\ge1$. The score minus
$C(A)$ is

```math
\sum_{i\lt j} g_{ij}-\sum_i C(b_i).
```

We characterize equality to zero, refining the estimates of Appendix C3
of the problem collection. Call classes zero and one small. Two small
entries give no gain, since class-one pairs have sum below three and
any product involving a class-zero entry here is below one.
The nonsmall classes, if present, are exactly one of
$2,3,4,22,23,222$ as lists of possibilities.

For a nonsmall entry $j+e$ a small neighbor $v$ or $1+v$ produces at
most one gain. Indeed the products are below $(j+e)(1-e)$ and
$(j+e)(2-e)$ respectively. Both upper bounds decrease with $e$ and
at $e=(j-1)/4$ are below $9/4$ and $1+5(j+1)/4$ respectively.
A gain needs

```math
v\ge\frac{\min(1,1+j/4-e)}{j+e}\gt \frac{1-e}{2}.
```

For the strict inequality, $`(j+e)(1-e)<2`$ on the stated ranges, and
$`2(1+j/4-e)-(j+e)(1-e)=2-j/2+(j-3)e+e^2>0`$.
Thus each nonsmall entry gains from at most one small neighbor.

In $22$ and $23$ the high pair has sum below five or six, respectively,
hence gains at most one. This precludes $23$, and the single classes
$3,4$ are also impossible by their diagonal costs. In $222$ each pair
has sum below $19/4$, hence product below six. No small neighbor can
give a gain either, since $`e<1/2`$, $`v<1/4`$.

For $22$, a high-pair gain requires product at least six. This leaves
less than $`5-2\sqrt6<1/6`$ for small neighbors, whereas their required
error is greater than $1/6$. So equality requires both high entries to
gain from the same small neighbor, by monotonicity and the one-neighbor
bound. For the lesser high value $x\ge a$ a class-one neighbor would
give $`E\ge2x+b/x-5\ge2a-3-1/a>1`$. A class-zero neighbor gives IV.
With one class-two entry its single required gain gives II or III.
With none we obtain I. All unused class-one entries act as anchors,
and unused class-zero entries are isolated.

The costs in the table follow by minimizing $x+1/x$, $x+b/x$ and
$2x+1/x$ on $x\ge a$. These are increasing since $`a^2>b`$. They also
give the actual graph minima whenever the graph is feasible and
$k\ge11$. Indeed the anchors alone cost at least $m$. If the least
anchor is at most one, every requirement against a unit anchor is met.
If the least anchor is $`z>1`$, replace all anchors by one and multiply
all other active entries by $z$. This preserves the requirements and
strictly reduces the total because the extra entries cost less than
$`k+1-m\le5<m`$. This also shows that no threshold can be lowered by
moving the anchors. Subtracting consecutive thresholds and solving
each strict inequality against one gives the three shifts above.

For sorted vectors padded by zeros, each available row is one
contractible connected component. Weighted degrees determine the
nonincreasing vertex order up to ties, since increasing a coordinate
can only increase its scores to the other vertices. Tied degrees imply
identical scores to all third vertices. Each graph set is relatively
closed by its positive lower bounds. It contracts by shrinking isolated
entries and then interpolating the positive entries geometrically to
their least-cost realization. This preserves the order, the product
bounds and the budget. The finitely many different graph sets are
therefore precisely the components.

## 2. A uniform hand bound

Start from any optimizer and minimize the sum for its own positive
edge requirements. No edge can improve, by optimality. The minimizer
has nonnegative weights on tight edges whose incident sums are the
coordinates, as in [the finite-window proof](finite-window.md).
Remove its $m$ ones, writing $Y$ for the remaining list, $p=k-m$,
$A=\sum_{y\in Y} f(y)$, and $g=B_Y-C(p)$ for its gain.
Then $A\le p$ and

```math
g=m(p-A).
```

If $p=A$ then $E=\sum Y-A\le u$ and Section 1 applies after restoring
the ones. Suppose $`p>A`$. Then $m\le g$.

Binary graphs of score $C(k)$ already reduce to I for $k\ge7$.
In the binary proof of [all-budgets.md](all-budgets.md), a nonempty
group above one and $p=2j$ require $j(3-j)/2-jm\ge0$.
For $p=2j+1$ one needs $-j(j-1)/2-(j+1)m\ge0$. Both force $k\le6$.

Let $h$ be the number of entries above one in $Y$. For $h=0$ there
is no nonbinary graph. For $h=1$ we have
$`0\le g<(p+1)^2/4-C(p)`$, whence $p\le4$, $m\le1$.
For $h\ge2$ a nonbinary edge forces some pair above one to earn at
least two, even if the original edge met a removed one. Let $h+r$
be the sum of these high entries and put $n=p+1-h$. Then
$`1\le r<n`$. By the cross-score and tight-weight estimates (2)–(3)
of [finite-window.md](finite-window.md), with $v=n-r-3/2$,

```math
\begin{aligned}
 h&\lt n+8r/5,\\
 0\le g&\lt h(1-r/5)+7r/10-r^2/10+1/8-2r^2/(5h)-v^2/2.
\end{aligned}
```

These two estimates use no finite computation. The second forces
$`r<8`$. Its uncompleted form gives
$`0<h+8n-C(n-1)<9n+64/5-C(n-1)`$, so $n\le22$ and $h\le34$.
Now $k\le h+n-1+g$. Substituting $`h<n+8r/5`$ in the positive linear
term $(2-r/5)h$ and completing the square in $v$ gives

```math
k\lt \frac{185}{8}-\frac35(r-5)^2-\frac{2r^2}{5h}
 -\frac12(v-3+r/5)^2\lt 23 .
```

For the last step use the first square when $`r<9/2`$ and $h\le34$
in the second loss otherwise. This proves the hand bound.

## 3. Verification of the sharp uniform cutoff

It remains to check $11\le k\le22$ with $`p>A`$. If $`m>0`$, the reduced
gain $g$ is positive. The 13-pattern table of
[finite-window.md](finite-window.md) applies to $Y$, since that
enumeration allows tight weights involving removed ones and only
requires $g\ge1$. There $A=h$, $g\le p-h$. Thus $m=1$ and $g=p-h$,
which occurs only at $p=3,4,5$. This is outside the range.

For $m=0$, repeat the finite verification with target $C(k)$ in place
of $C(k)+1$. Explicitly, these commands run the variant in memory
from the directory containing [verify_window.py](verify_window.py).
The integer variable named `gain` now represents $1+g$.

```python
from pathlib import Path
src = Path("verify_window.py").read_text(encoding="utf-8")
changes = [
    ("5 * h * (h - 1 - C(n - 1))", "5 * h * (h - C(n - 1))"),
    ("need = C(h + n - 1) - C(h)", "need = C(h + n - 1) - C(h) - 1"),
    ("!= C(k) + gain:", "!= C(k) + gain - 1:"),
    ("range(2, 27)", "range(2, 22)"),
    ("for n in range(2, 18):",
     "for n in range(2, 22):\n            if not 11 <= h + n - 1 <= 22: continue"),
]
for old, new in changes:
    assert src.count(old) == 1
    src = src.replace(old, new)
exec(compile(src, "baseline-in-memory", "exec"))
```

There are 32 cases, 326,554 boxes, 12,543 patterns and four survivors,
all at $k=11$. Three have seven high entries and two lows. Relative to
the pattern of two points per high pair and one per cross pair, at
most one point is missing. The high sum $Q$ is at least $7\sqrt a$
by a disjoint triangle and two disjoint edges avoiding the missing
edge. The lows cost at least $14/Q$ since they meet at least seven
and six high entries respectively. Hence the total is at least
$7\sqrt a+2/\sqrt a$, where the full pattern already earns $C(11)+1$.
These cannot occur on the baseline.

The fourth pattern has eight high entries. The first two earn four
together and two with each of the other six, who form a one-point
clique. The two low rows are $(2,2,1,1,1,1,1,1)$ and
$(1,1,0,0,0,0,0,0)$. The first low is a seventh anchor, giving
exactly IV. Section 1 supplies its threshold.

## 4. A sharp hand proof throughout the binary range

It suffices to work at $`c=c_*`$ by monotonicity and the binary value
formula for $k\ge7$. We show directly that every vector of score
at least $C(k)$ then has only single-point edges. Now
$d=\sqrt2+1/2$, $a=1+d$, $s=\sqrt a=1+1/\sqrt2$.
Count **all** entries at least one as high, including ones. Write
$Q=h+r$ for their total, $S$ for the low total, $n=k+1-h$. If a pair
earns at least two, $h=1$ is excluded by $`B<(k+1)^2/4<C(k)`$.
For $h\ge2$ let $w$ be the high-pair score above $C(h)$. Then
$w\ge1$, $r\ge\sqrt2$, $`S<n-r`$ and

```math
0\le B-C(k)\lt F=h(1-r)+nr-r^2-C(n-1)+w .
```

Inequality (2) of [all-budgets.md](all-budgets.md) bounds the gain by
$h(1-cr)+(c+1/2)r-cr^2/2+1/8-(1-c)r^2/(2h)$.
For $r\ge5/2$ this decreases and is below
$`-19h/100+11/10-8/(5h)<0`$ by AM-GM. Thus $`r<5/2`$.

Two disjoint extra edges cost at least $2\sqrt2$ in excess. A repeated
extra edge together with another costs at least $`2\sqrt{a_3+a}-3>5/2`$
by optimizing the common endpoint. A lone pair cannot earn four,
since $`2\sqrt{a_4}-2>5/2`$. Thus the extra edges form a simple star, a
triangle, or a single doubled edge. A triangle or doubled edge requires
$r\ge2$. In that range the integer maximum of $nr-C(n-1)$ is at
$n=4$. For $w\le h-1$ this gives $F\le h(2-r)-(r-2)^2\le0$.
The remaining possibilities are a triangle on $h=3$ or a double edge
on $h=2$. Then $n\ge5$ or $6$ respectively, giving
$F\le2r-r^2$ or $F\le4r-r^2-6$, both nonpositive.

Suppose $`\sqrt2\le r<2`$. The extra edges form a star and the integer
maximum in $n$ is at three, subject to $n\ge8-h$.

* With two extra edges, $r\ge2\sqrt{2a}-3=2\sqrt2-1$. For $h\ge4$
  we have $`F\le5-r-r^2<0`$, and for $h=3$, $F\le-(r-1)^2$.
* With one extra edge, $h\ge6$ gives $`F\le6-3r-r^2<0`$.
  For $h=2,3,4$ substitute $n=8-h$ to get nonpositive bounds.
  For $h=5$, $n\ge4$ gives $`F\le3-r-r^2<0`$.
  At $h=5,n=3$ positivity needs $`r<\sqrt6-1`$. Each of the three
  unmarked high vertices is at most $1+r-\sqrt2$, so its cross score
  is at most one. The marked pair together earn at most five cross
  points since $`(2+r)(3-r)<6`$. Ten cross points would be required.
* For at least three edges, the center $x$ and three leaves cost at
  least $a+3$, since $x+3a/x\ge a+3$ for $x\le a$ and the claim is
  immediate for $x\ge a$. Thus $r\ge d$. The separate integer bound
  on cross scores from [all-budgets.md](all-budgets.md) gives
  $`M<h(n-2)+2(n-d)/(d-1)`$, whereas $w\le h-1$ requires
  $M\ge h(n-2)+C(n-1)+1$. Only $n=3,4$ remain.

In the last case every noncentral high vertex is below
$L=6-2\sqrt{2a}=4-2\sqrt2$ by reserving the center and two other
leaves. As $`x<3`$ and $`S<n-d`$, the center earns at most three or six
cross points for $n=3$ or $4$, respectively. Each other high vertex
earns at most $n-2$. All these bounds must be equalities. In particular
at least $n-2$ distinct lows cost at least $1/L$ each. Each earns at
most two against the center. The remaining lows together cost below
$n-d-(n-2)/L$, which is below $1/3$ for $n=3$ and below $2/3$ for
$n=4$. They can add at most zero or one center points respectively,
a contradiction.

The binary argument in Section 2 now gives I. At $k=6$, three copies
of $\sqrt{4/3}$ and four reciprocals score $15$ at $`2\sqrt{12}<7`$,
with a graph distinct from I. This proves sharpness.
