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
