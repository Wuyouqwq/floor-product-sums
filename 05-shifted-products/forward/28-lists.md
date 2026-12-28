# XXVIII. How many different values are needed to keep a given graph?

For an optimizer at normalized budget $k+u$, keep its integer
edge scores and minimize the sum for this graph. Delete isolates
and call the resulting list canonical as in [Part XXVI A](26-graphs.md).

**Theorem.** For all sufficiently large $k$, uniformly over
$`0<c<1`$ and $`0\le u<1`$, **every canonical list has at most five
distinct positive values**. The bound is sharp. Five are possible
only in the following three ordinary columns, with exactly one
five-value tail pattern in each. A digit is the score to a main copy.

| Main value | Tail labels | Distinguishing condition | Example or proof |
|---|---|---|---|
| $z_2$ | $1223$ | $AJDh$, bonus 1 | [A, §§1–5](28-two.md) |
| $z_3$ | $1224$ | only the larger 2 gains on the 4, bonus 1 | [B, §1](28-three.md) |
| $z_7$ | $2445$ | only the larger 4 gains on the 5, bonus 1 | [E, §1](28-high.md) |

The five-value phenomenon is confined to **plateau interiors**.
For example take $c=10^{-6}$. The second-root graph in the table
has canonical mass $342.8879493221\ldots$ and attains the actual
maximum 58323 there. The score was already attainable at
$342.7713319708\ldots$. At $342.9282556425\ldots$ it jumps
directly to 58325. The [exact expressions](28-two.md) are checked
in [graph_templates.py](graph_templates.py).

There are three different quantifiers here.

* To realize the value one may choose **some** optimizer using
  at most four values for every budget with positive score. For
  the inequality budget take a least-cost optimizer. For equality
  scale it up. This follows from the [inverse coordinate theorem](../inverse/sharp/coordinates.md).
  At the budget of a positive jump every forward optimizer already
  minimizes mass for the actual new score. That same theorem shows
  every one then has at most four values. By [the endpoint count](../inverse/ties.md)
  there are at most six graphs there, sharply.
* Keeping a **specified** maximizing graph can require five values
  in its minimum-mass list, and in particular at its entry price.
  The uniform five-value upper bound above is asymptotic in $k$.
* Without minimizing for the given graph, there is no bound on
  the number of different values in an optimizer. In any positive
  slack interval one can spend a little unused mass on arbitrarily
  many distinct isolated vertices. Even without isolates, take
  $k$ different coordinates just above one on the initial plateau
  at a fixed shift and sufficiently large $k$.

The companion result permitting five values among inverse minimizers
concerns a target that may be overshot at the same price. At a jump
one uses the **highest** score there. The distinction is necessary
both for the coordinate bound and for the count of graphs.

## The complete finite parts of the graph rule

Here a template specifies the entire tail, including all its edge
demands. Only the number of main copies is free. In a nonsquare
ordinary column the numerator is $p=\lfloor d(k+u)/z_d\rfloor$.
The bonus is relative to $H_d(p)$, whereas the fourth-root gain is
relative to $C(k)$. Counts in a column do not sum to a count at
one budget. Every listed template occurs on an unbounded sequence.

| Column | Templates | Largest count at one budget in this column | Distinct values including main | Certificate |
|---|---:|---:|---:|---|
| [2](28-two.md) | 32 | 11 | 5 | [graph test](lowlist-graphs.py) with [grid](lowlist-search.py) |
| [3](28-three.md) | 39 | 12 | 5 | [grid and dual bounds](threelist_search.py) |
| [5](28-five.md) | 63 | 9 | 4 | [grid](fivelist.py) |
| [6](28-high.md) | 41 | 8 | 4 | [integer and interval bounds](highlist.py) |
| [7](28-high.md) | 47 | 11 | 5 | [same check](highlist.py) |
| [4 with three or more odd labels](28-four.md) | 11 | 3 | 3 | [interval bounds](fourlist.py) |

The five ordinary nonsquare columns have **222** templates in total.
For the third-root count take the maximum price in its bonus-one,
residue-zero group. It is still strictly below the bonus-two price
for all small shifts by [Part B, §4](28-three.md). The same
phase construction realizes the twelve graphs together. At the
fourth root the three simultaneous graphs occur at gain one on
odd rows near the next price. Use the price of $1^2 3^7$ in
[Part C](28-four.md), below the next offer by exactly $\delta/z_4$.
The other two prices have strictly smaller limiting intercepts.
These small price differences explain why setting the shift equal
to zero before comparing templates would lose rows.

## Proof of the coordinate bound and scope

Argue by subsequences using [Part XXVI A, §4](26-graphs.md).
For a pure limit at one, graphwise minimality gives a stable tail
and exact unit anchors. Inactive labels are units or isolates, and
any saving on the active tail at fixed labels would preserve the
graph. The price lists of [Part I A](01-zero.md), [Part I B, §5](01-one.md)
and [Part I, Theorem 2](01-stable.md) use at most four values with
the unit included. The same argument works if $ck\to\infty$.
The [five mixed families](26-mixed.md) have at most four classes
of coordinates. Their one-odd end cases at the fourth root use
the lists of [Part XXVI C](26-four.md). All remaining fourth-root
graphs are in the last table row.

For the [extra numerators](26-extra.md), the number of different
digits, including the main one, is bounded by $2,3,4,4,4$ for
$d=2,3,5,6,7$. This is checked for every one of the 220
$(d,n,s)$ cases of [graph_templates.py](graph_templates.py).
Beyond $n=14$ the nonunit words are unchanged and all have a
unit digit. For ordinary numerators the five proofs in the table
give the asserted bounds. All three extremal patterns above have
five distinct limiting values, so the bound is sharp.

A subsequence violating any of these exhaustive statements would
have one of the limiting types just treated. This proves uniformity
for sufficiently large rows. These short tables use strict
asymptotic exclusions. No finite threshold is claimed for their
simultaneous validity. For an explicit sufficient cutoff with a
larger search use [Part XXVI A, §§2–3](26-graphs.md). The
unrestricted value formula has its own separate range.
