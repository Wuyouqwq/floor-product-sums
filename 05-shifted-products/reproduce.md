# Reproducing the results · 复算入口

[Home](README.md) · [Joint account](results.md) · [Proof guide](proofs.md)

Run the commands **from the directory containing this page**. They use
Python 3.11 or later and the standard library. The examples use PowerShell.
Keep assertions enabled. No precomputed optimization table is needed.
Some of the optional finite proof checks use C# as indicated in the
individual proofs.

在 `05-shifted-products` 目录打开 PowerShell，逐行粘贴下面的命令。
`original` 后接原始总和，`row` 后接归一化总和的整数部分、小数部分。
平移量放在最后。分数和有限小数都按精确有理数处理。不要用四舍五入的
小数代替无理分界点来找并列解。输出的 `hand` 和 `finite_check`
说明证明方法，两者给出的极值都是精确值。

## Direct formulas and plateaus

Try the [six-root formula](forward/six-roots.md) for the maximum,
or [one table for both directions](forward/six-rows.md) when the shift
is zero. Use `--squared` when giving $t^2$ instead of $t$.

~~~powershell
python -B -X utf8 inverse/compact.py 28.72 1/65 --forward
python -B -X utf8 inverse/compact.py 14 1/5 --forward --normalized
python -B -X utf8 inverse/compact.py 79 1/5 --ties
python -B -X utf8 inverse/compact.py 1899 1/1000 --ties
python -B -X utf8 inverse/compact.py 79 0
python -B -X utf8 inverse/compact.py 237067609/59990 1/1000 --forward --squared
python -B -X utf8 inverse/compact.py 80 1/5 --plateau --ties
python -B -X utf8 inverse/compact.py 58324 --plateau
~~~

1. The [six pairs](inverse/six-pairs.md) give **380**, the full maximum **381**.
2. At normalized sum 14 both give **91**.
3. At target 79 and shift $1/5$, the three lists score **79, 80, 91**.
4. The unique list for 1,899 has multiplicities **22, 1, 4, 3** in
   decreasing order of value. See [why three values lose two points](forward/few-values.md).
5. With no shift the minimum for 79 is $19/\sqrt2$ and the last
   target at this sum is **81**. Listing all ties requires positive shift.
6. The six pairs give **1,896** and the maximum is **1,899**.
7. The full interval is **[79, 91]**. Its exact scores are 79, 80 and 91,
   each once. Only the last two lists qualify at the specified target 80.
8. At zero shift the interval is **[58,324, 58,325]**. The example
   returned attains 58,325.

In Python, `compact.solve(M,c)` returns an object `s`. Its minimum
is the sum of the square roots of the two fractions in `s.cost`.
The integer `s.points` is the last target at this sum. A list attaining
it is available as `s.vector`, and all lists for $c\gt0$ as `s.ties`.
Each list gives pairs of normalized coordinate square and multiplicity.
The command line converts them to original units.
The [whole interval](forward/plateau.md) runs from `s.first` to
`s.points`. At positive shifts `s.hits` gives every exact score on
the interval with its number of lists. For the forward value alone
use `compact.forward(t,c)` or `compact.forward(t2,c,squared=True)`.
See the [arithmetic and proof](inverse/compact.md).

## Repeated queries and exact path frequencies

Run Python examples in [the preparation rule](inverse/prepare.md)
and [the tangent check](inverse/sharp/tangent.md) from `inverse`.
For command-line use, stay in `05-shifted-products`.

~~~powershell
python -B -X utf8 inverse/curves.py 484415 --shared
python -B -X utf8 inverse/curves.py 23103005
python -B -X utf8 inverse/sharp/path_law.py
python -B -X utf8 inverse/sharp/path_law.py --offset 1
python -B -X utf8 inverse/sharp/path_law.py --offset 2
python -B -X utf8 inverse/sharp/path_law.py --position 1/5
~~~

The first common interval is **484,413 to 484,415**, the second
of the [fourteen odd lengths](inverse/sharp/square-steps.md).
At 23,103,005 the labels run $7,2,1$, with three formulas within
label 1. The [path calculator](inverse/sharp/path-law.md) then
prints **32, 15, 61, 16** positive probabilities respectively.
Use `--exact` for rational coefficients of square roots.
The two [early-switch examples](inverse/sharp/seven-window.md)
include exact integer comparisons at their boundary points.

## Tiny shifts and consecutive targets

~~~powershell
python -B -X utf8 inverse/early.py 10 1/8 --power --ranges
python -B -X utf8 inverse/early.py 100 1/8 --power
python -B -X utf8 inverse/early.py 100000 1/2
~~~

For $66\lt M\le X$ the program counts first changes of winning
label by $c=h/M$. The second argument is $h$. The switch `--power`
makes the first argument the exponent in $X=10^r$.
The first command gives four targets in three runs, starting at
313,237, 1,063,993 and 4,892,932,552. The next two give **21 in 20**
and **31 in 12**, respectively. See the
[counting algorithm](inverse/sharp/critical-count.md) and
[the two checks of the 703-digit length](inverse/sharp/critical.md#5-verifying-the-long-run).
The endpoint check is quick. The optional full count goes to
$10^{1409}$ and is slower. A separate
[six-recurrence experiment](inverse/sharp/critical-thresholds.md#4-six-recurrences-below-one-half)
checks 6,000 fractional-part predictions against the ordinary formula.
Its optional [longer version](inverse/sharp/critical-thresholds.md#5-a-longer-finite-experiment)
uses integer remainders to check 100,000 steps of each recurrence.


## When the whole function repeats

~~~powershell
python -B -X utf8 inverse/curves.py 79 --shared
python -B -X utf8 inverse/curves.py 15765 --shared
python -B -X utf8 inverse/curves.py 2940013377868499602 --shared
~~~

The common intervals run from **79 to 80**, **15,765 to 15,768**
and **2,940,013,377,868,492,853 to 2,940,013,377,868,509,352**.
The first interval is shorter than the one at shift $1/5$ alone.
The second misses 15,767 at every positive shift. The third contains
16,500 targets and only its endpoints admit exact hits at positive
shifts. To compute a whole range at once use
[`curves.shared_blocks`](inverse/common.md#1-one-pass-gives-the-last-target).
For both endpoints only one calculation of the whole function
is needed. The [three-shift examples](inverse/sharp/three-shifts.md)
show why a rule based on the winning labels alone can need all
three positions among zero and the switches.
The [counting proof](inverse/sharp/common-count.md#4-recomputing-the-constants)
includes commands for the first two coefficients.

## Same question in two directions

~~~powershell
python -B -X utf8 forward/shifted.py original 28.72 1/65
python -B -X utf8 inverse/inverse.py 28.72 1/65 --forward
python -B -X utf8 inverse/inverse.py 381 1/65 --ties
~~~

Both forward queries give **381**. The least original sum for this
target is $15\sqrt{2-c}+(17-4c)/\sqrt{5-c}=28.7182479485\ldots$
at $c=1/65$. The forward query supplies a witness within the bound.
Add the unused sum to one entry to attain the prescribed total.

[Direct evaluation](forward/shifted.py) prints **normalized squares**
and multiplicities. The [inverse calculation](inverse/inverse.py)
displays **original entries**. For example a normalized square
$129/64$ at $c=1/65$ gives the original entry $\sqrt{129/65}$.

## Ties and exact hits

~~~powershell
python -B -X utf8 inverse/curves.py 79 --ties --exact
python -B -X utf8 inverse/inverse.py 15263 1e-6 --ties
python -B -X utf8 inverse/family_count.py 1/1000000 1/12500 1/65 1/33 1/5
~~~

- At 79 the two open pieces score 80 and 91. The exact crossing
  $c=1/5$ adds a third list scoring 79.
- At 15,263 the nine minimum-sum lists score 15,263, 15,264 and
  15,265 with multiplicities five, three and one.
- The five counts of [families](inverse/closure.md) are
  **36, 34, 13, 10, 5**. Here two multiplicities may vary.

Use [curves.py](inverse/curves.py) to recover the actual algebraic
crossings and their isolating intervals. See the
[query guide](inverse/queries.md) for the distinction between a change
of formula and an additional list at a single shift.

## Leading error at a fixed number of families

~~~powershell
python -B -X utf8 inverse/scaling/family_limit.py 149 --places 22
python -B -X utf8 inverse/scaling/family_limit.py 0.04548 --count
python -B -X utf8 inverse/scaling/family_limit.py 0.04543 --count
python -B -X utf8 inverse/scaling/family_limit.py 5 --free 2
python -B -X utf8 inverse/scaling/family_limit.py 6 --free 2
~~~

The [first degree-eight coefficient](inverse/scaling/family-staircase.md)
lies between $0.01828642272988067218198397$ and
$0.01828642272988067218198398$. The next two commands give 55
and 57 families respectively. With two free multiplicities,
the last two commands enclose $0.01167965851648\ldots$ and 0.
At six families the unscaled loss stays bounded by three.

These are coefficients in the [small-shift limit](inverse/scaling/fixed-size.md).
For the exact problem at fixed $c$ use the commands above.
The [program](inverse/scaling/family_limit.py) uses rational
intervals. It increases the precision until the ordering and
floors are certain. Distinct base points and the irrationality
of every positive coefficient ensure termination for rational
inputs. In Python, `bounds(K, places=12, free=1)` returns a
pair of fractions. `minimum("0.04543")` inverts the coefficient.

## Four different scores and 120 orders

~~~powershell
python -B -X utf8 inverse/four_hits.py
~~~

The [four-score check](inverse/four_hits.py) covers the finite
exceptions, the first four consecutive scores starting at 3,831,673,120,
the first repeated shift, and the [overlap examples](inverse/sharp/four-hits-overlap.md).
The [short progression check](inverse/sharp/score-windows.md#3-a-finite-example)
uses just `compact.solve` to realize all 120 orders of the first five
scores at six fixed rational shifts. Run that snippet from `inverse`.

## First occurrences of the three tie records

~~~powershell
python -B -X utf8 inverse/records.py
~~~

This [finite search](inverse/sharp/first-records.md) prints five
lines. The first three give the first elevenfold tie of each type,
the earliest at **2,254,595,376,659**. The last two give the first
eight exact hits at **4,356,482,679,491,024,543,660** and the first
sixfold tie at a right endpoint at **115,649,366,528,476**.
The decimal shifts in the output are for display only. The script
compares the two sides of each crossing exactly.

## One length parameter and the last target at a given sum

~~~powershell
python -B -X utf8 inverse/by_length.py 381 1/65
python -B -X utf8 inverse/by_length.py 79 1/5 --endpoint
python -B -X utf8 inverse/by_length.py 2250002453880 1e-6
python -B -X utf8 inverse/length_constants.py
~~~

The first calculation gives family 23, length 19 and counts $(15,3)$
with one fixed entry. At 79 the last target with the same minimum
is 91. In the third example the two counts are $(1499262,1479)$.
The last command certifies the leading constants for rules indexed
only by length and by a prescribed multiplicity.

The [length calculation](inverse/by_length.py) includes zero shift.
It returns one representative at the highest possible score.
Use [the complete inverse query](inverse/queries.md) for other ties
at a positive shift. See [the formulas](inverse/by-length.md) and
[the two counting limits](inverse/length-limits.md).

For a direct cross-check, run the following Python from the **inverse**
subdirectory. This compares the shortcut and the general quadratic rule
with the highest score among all ties from the earlier calculation.

~~~python
from fractions import Fraction
from by_length import solve
from inverse import score, tie_lists

targets = list(range(1, 131)) + [213, 381, 1894, 1895, 15263, 48891,
                                193171, 76952194972, 2250002453880]
for text in ("1e-6", "0.0027", "1/65", "1/5", "1/3"):
    c = Fraction(text)
    for M in targets:
        result = solve(M, c)
        complete, lists = tie_lists(M, c)
        assert complete and result.vector in lists
        assert result.points == max(score(c, v) for v in lists)
        assert result.points == solve(M, c, shortcut=False).points
assert solve(79, 0).points == 81
~~~

## Endpoints, graph counts and jumps

~~~powershell
python -B -X utf8 forward/shifted.py onset 0.04987
python -B -X utf8 forward/shifted.py onset 1/65
python -B -X utf8 forward/shifted.py row 202 999/1000 1/65
python -B -X utf8 forward/jumps.py 58614 1/3435600996 --hits
python -B -X utf8 forward/jumps.py 1000000000000 1/1000000000000 --at 123
~~~

The two onset indices are 58 and 63 in the first case, both 203
in the second. In row 202 the value is 20,304. The 58,614th row has
245 jumps, including 242 of height at least two. Its greatest jump
has height 433. There are 389 distinct targets with an exact minimum.
The final command locates jump 123 in a row with 657,869 jumps
using ten compressed runs. See [the compressed algorithm](forward/20-query.md).

The next two queries check the scores in the
[741,335-graph example](inverse/sharp/coordinates.md#one-extra-point-eliminates-741335-graphs).
The **count** follows from the component tables. A value query
reports one witness.

~~~powershell
python -B -X utf8 forward/shifted.py row 4000000 0.81377888 1e-6
python -B -X utf8 forward/shifted.py row 4000000 0.81377889 1e-6
~~~

The maxima are 7,999,998,000,000 and 7,999,998,000,001. The following
calculation checks the interval and the multiplicities using fractions.
Run the whole block together in PowerShell.

~~~powershell
@'
from fractions import Fraction as Q
d = Q(1, 999999)
a, b, p, q = 2+d, 3+2*d, 5+4*d, 6+5*d
s, t = Q("0.81377888"), Q("0.81377889")
assert p*(5+s)**2 < (2*p+b)**2 < p*(5+t)**2
assert 9*p < (6+s)**2
counts = [(s-z)//d for z in (1/a, b/a-1, p/a+a*b/p-3)]
assert counts == [313778, 313778, 113777]
assert (2+t)**2 < 4*a and (4+t)**2 < 8*b
assert p*(4+t)**2 < (2*p+1)**2 and q*(6+t)**2 < (2*q+p)**2
assert t < min(b/a+a*a/b-2+d, p/a+2*a*b/p-4+d)
assert (8+t)**2 < 16*p and a*(4+t)**2 < (2*a+b)**2
print(2+sum(counts), 1)
'@ | python -B -X utf8 -
~~~

## Checking the arguments

~~~powershell
python -B -X utf8 forward/crosscheck.py
python -B -X utf8 forward/graph_templates.py
~~~

The [cross-check](forward/crosscheck.py) compares 448 fixed-tail
queries, 60,143 integer-label queries and 1,218 inverse thresholds.
It tests both sides of a threshold and allows overshoots. Two
low-index integer examples at labels 6 and 7 are explicitly recorded
by the local comparison. Neither changes a global maximum. At their
sum, two normalized ones already suffice for one point.

The [graph check](forward/graph_templates.py) also verifies the
five-value graph inside the 58,323 plateau and its two neighboring
jumps. To compare the minimum sums at these scores run

~~~powershell
python -B -X utf8 inverse/inverse.py 58323 1e-6 --ties
python -B -X utf8 inverse/inverse.py 58324 1e-6 --ties
python -B -X utf8 inverse/inverse.py 58325 1e-6 --ties
~~~

The last two answers coincide. The unique minimizer at that sum
scores 58,325. The five-value graph has a larger minimum sum than
the first answer and a smaller one than the last two.

~~~powershell
python -B -X utf8 forward/graph_peak.py 1/1000000
python -B -X utf8 forward/graph_peak.py verify
~~~

The [peak search](forward/graph_peak.py) gives a certified **lower bound**
of 950,521 graphs for this shift, witnessed at rows 836,742 and 836,745.
The [proof of eventual equality](forward/27-peak.md) applies for sufficiently
small shifts without an explicit threshold. The verification also checks
the two stated fractions on those rows.

A successful comparison checks consistency. The mathematical coverage
of all real lists relies on the proofs. See [the dependency guide](proofs.md)
for the hand arguments and the finite reductions. For a targeted replay,
use the commands and working directory given inside the relevant proof,
including the [C# example at 381](inverse/nearcritical/at381.md).
The scripts in the two proof directories are also used by the companion
proofs. Keep both directories adjacent.

## Reading and rebuilding

Open [reader.html](reader.html) in a current desktop browser. The
articles, mathematical typesetting, navigation and search work offline.
The original unshifted references are relative links into the other chapters of this repository. To update the book after a change to the sources
use [the builder](reader/build.py). Only rebuilding requires Pandoc.
The `--check` command compares the current source files with the book
and checks the embedded contents without starting Pandoc.

~~~powershell
python -B -X utf8 reader/build.py
python -B -X utf8 reader/build.py --check
~~~

The question index in [proofs.md](proofs.md) determines the chapter
order. List a new proof once there. The build writes only `reader.html` in this directory.
