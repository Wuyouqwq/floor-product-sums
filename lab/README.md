# Reproducing the minimum sums, counts and finite enumerations

Choose a question from the [research guide](../README.md) or use the [offline reader](../reader.html#score/2713). We start with a calculation by hand, then describe how to check counts, lower bounds over the reals and large-scale statistics. **The examples and topic-specific calculations require none of `lab/data/`, `存档/` or a precompiled `lab/build/`.** For early results, the old table and archive checks, see [Historical data](historical-data.md).

In `lab/`, run `python -B -X utf8 -m math_ai` to see six examples with full commands that work without the historical table. Use `list KEYWORD` to search other tools by name or description. Use `list --all` for the full list, including earlier experiments.

For products shifted by $c$ before rounding, use the [separate reproduction guide](../05-shifted-products/reproduce.md). From the repository root, run `python -B -X utf8 05-shifted-products/inverse/by_length.py 381 1/65`. The minimum is attained by a list of length 19, with multiplicities 15 and 3 and one additional entry.

For products of three or more coordinates, see the [higher-order examples and verification guide](../06-higher-products/reproduce.md). From the repository root, run `python -B -X utf8 06-higher-products/orders.py 3 4.99999` for the exact answer 7. The same code labels unproved scores as lower bounds.

## Start with target 2,713

Open PowerShell in the project root and paste the following lines in order. Run the first line once. All subsequent commands assume you are in `lab/`. In another shell you can replace the first line with `cd lab`. Substitute `python3` if that is the command for Python on your system.

~~~powershell
Set-Location -LiteralPath ./lab
python --version
python -B -X utf8 -m unittest tests.test_highlights
python -B -X utf8 -m math_ai.theory.prices 2712 2713 2714 --three --count
~~~

Use **Python 3.11 or later**. These commands use only the standard library. They run offline without installation or compilation. Keep assertions enabled. Omit `-O` and `-OO` and leave `PYTHONOPTIMIZE` unset. The [example tests](tests/test_highlights.py) on the third line should finish with `OK`. The last command queries three targets on the same plateau $2{,}711\le M\le2{,}756$. Each has minimum sum $53\sqrt2$.

| Target $M$ | Exact optimizers $N(M)$ | With at most three distinct positive values $K_3(M)$ |
|---:|---:|---:|
| 2,712 | 1,480 | 56 |
| 2,713 | 1,125 | 1 |
| 2,714 | 1,227 | 68 |

**Check the unique solution with three distinct positive values at $M=2{,}713$ by hand.** Take 13 ones, 45 twos and one three, each divided by $\sqrt2$. The numerators sum to 106 and the coordinates sum to $T(x)=106/\sqrt2=53\sqrt2$. A pair with numerators $a,b$ contributes $\lfloor ab/2\rfloor$ to $\Phi(x)$. A pair of ones contributes zero. The other four types of pair contribute a total of

```math
13\times45+13+2\binom{45}{2}+3\times45=2{,}713.
```

This verifies a vector with $\Phi(x)=2{,}713$. To see why $T(x)$ is minimal, read the [general formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) and the [proof excluding smaller sums over the reals](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md). To verify $N=1{,}125$ and $K_3=1$, see the [count of all exact optimizers](../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) and the [count with at most three distinct positive values](../03-unrestricted-dimension/proofs/06-restricted-counts/counting-with-at-most-three-values.md). The example tests cover only selected inputs and expected results.

## Looking up minimum sums, vectors and counts

The minimum sum subject to $\Phi(x)\ge M$ is $g(M)$. The count $N(M)$ includes only exact optimizers, which satisfy both $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. A plateau is a maximal interval on which $g$ is constant. Counting and searching with a bound on the number of distinct positive values usually require more time and memory farther from the right endpoint. Start with the minimum sum, then add options as needed.

~~~powershell
python -B -X utf8 -m math_ai.theory.prices 17 31 213 381 58324 --count
python -B -X utf8 -m math_ai.theory.prices 1003 1379 19338 --count --minmax --kinds
python -B -X utf8 -m math_ai.theory.prices 39 967 1003 499999450000 --exceptions --kinds
python -B -X utf8 -m math_ai.theory.prices 514 842 499999450000 --choices --three
python -B -X utf8 -m math_ai.theory.inverse 13 29 54 1024
~~~

| Calculation | How to read the result |
|---|---|
| [Minimum sum and construction](math_ai/theory/prices.py) | We have $g(31)=4\sqrt5$ and $N(31)=2$. At $M=58{,}324$ every optimizer has $\Phi=58{,}325$, so $N(58{,}324)=0$. |
| [All exact optimizers](math_ai/theory/counts.py) | The option `--count` gives $N(1003)=105$, $N(1379)=7$ and $N(19338)=257{,}899$. Use `--minmax` to minimize the largest coordinate and `--kinds` to minimize the number of distinct positive values. The two minima may require different vectors. |
| [Fewest exceptions](math_ai/theory/exceptions.py) | Remove all copies of a most frequent positive value. The remaining positive entries are exceptions. Use `--exceptions` to minimize the number of exceptions first, then the number of distinct values. Two values suffice at $M=39$, but attaining two exceptions requires three values. |
| [Bounding the number of distinct values](math_ai/theory/choices.py) | The option `--choices` lists all exact optimizers with at most two positive values and computes the minimum number of exceptions for limits of one through four distinct values. At $M=514$ the results are no solution, 5, 4 and 3. At $M=842$ they are no solution, 4, 4 and 3. |
| [Counts with at most three distinct positive values](math_ai/theory/three_counts.py) | Use `--three` to compute $K_3(M)$ directly without listing every optimizer. The command line can continue searches that the reader skips for large deficits. |
| [Finding targets from a count](math_ai/theory/inverse.py) | Enter a count from 0 to 5,000. The only occurrence of $N=13$ is at $M=241$. The count $N=29$ occurs at targets 158, 611 and 684. No target has $N=54$. The first occurrence of $N=1{,}024$ is at $M=22{,}954{,}231$. |

Run `prices` with `--json` for one result per line. A triple `[q, d, k]` means $k$ copies of $q/\sqrt d$. The field `groups` represents the plateau, while `exact` gives one exact optimizer or, if $N(M)=0$, `null`. For example, at $M=2{,}713$ the field `exact` is `[[3,2,1],[2,2,45],[1,2,13]]`.

## Checking the finite steps in the proofs

**Python alone.** The [article on 31 ≤ M ≤ 36](../03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md) ends with a short standalone program that generates three small tables. It also covers $M=36$ with at most six terms. At $M=31$ two solutions survive out of 9,956 candidate tables. For smaller targets, see the [lower bounds and reverse splitting for M ≤ 30](../03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md).

**With PowerShell 7.** The following commands use a [Python driver](math_ai/theory/verify_unrestricted.py) to call `pwsh` and compile [ScoreBoxes.cs](native/ScoreBoxes.cs) or [PivotEqual.cs](native/PivotEqual.cs) in memory. Try the first line before starting a long computation. The last two lines are independent.

~~~powershell
python -B -X utf8 math_ai/theory/verify_unrestricted.py 17 31 381 --vectors
python -B -X utf8 math_ai/theory/verify_unrestricted.py
python -B -X utf8 math_ai/theory/verify_unrestricted.py --critical
~~~

| Range | Expected checks | Reading the output |
|---|---|---|
| Entire plateaus containing the specified targets | $N(17)=N(18)=4$, $N(31)=2$ and $N(381)=1$. The last line reports 3 plateaus and 11 exact optimizers. | The option `--vectors` lists the coordinates. For a single radical divide the numerators by the square root associated with the minimum sum in that row. With mixed radicals each term has its own numerator and radicand. |
| [1 ≤ M ≤ 381](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md) | About 434 million interval nodes, 91 plateaus and 1,454 exact optimizers | Targets 213 and 381 require [separate arguments by hand](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md) for 713 and 200 intervals, respectively. |
| [Five critical sums](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/five-critical-values.md) | All five rows for 382, 444, 535, 786 and 787 should show `exceptions=0`. Reverse splitting yields 1,879 optimizers across the four plateaus other than 786. | At $M=786$ the output `mixed=183` refers to 183 regions handled by hand. The entry `roots=0` means no table of single-radical numerators was printed. The article proves uniqueness of the mixed-radical optimizer. |

The scripts take a candidate minimum sum and its interval of targets, check boxes of real coordinates and reconstruct the equality cases by reverse splitting. To verify the scope of a conclusion, check the reduction from an infinite problem to finite tests in the [main proof](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md).

**A fixed-dimension example.** The [three-dimensional scan](math_ai/core/fixed_n3_scan.py) recomputes $1\le M\le40$ in memory. Expect `counterexample_count` to be 0 and `nonunique_weight_minimum_count` to be 1, with two optimal edge-weight assignments at $M=2$. This conclusion applies within the scanned ranges of integer edge weights and targets.

~~~powershell
python -B -X utf8 -c "from math_ai.core.fixed_n3_scan import scan; print(scan(40))"
~~~

The [proof of the equality cases for seven terms](../02-fixed-dimension/adjacent-equalities-in-dimension-7.md) covers all parameters by hand. To reproduce the earlier calculations in batches, see [Historical data](historical-data.md). For missing values of $\Phi$ there are also checks for [two groups of integer partitions](math_ai/theory/a6_fixed_cost_gap.py) and a [refinement using four selected terms](math_ai/certificates/a6_simultaneous_l4_exact_closure.py). Keep the separate hypotheses in view.

To reproduce the four-term refinement without historical data, run these two lines in order in `lab/`. The [first step](math_ai/certificates/a6_simultaneous_finite_reduction.py) generates 41 candidates. The second reads the input from the same directory and should report 0 for `exceptions_after_incident_pair_lemma`. Both steps use `runs/manual/verify/`. Repeating them updates the same files.

~~~powershell
python -B -X utf8 -m math_ai.certificates.a6_simultaneous_finite_reduction
python -B -X utf8 -m math_ai.certificates.a6_simultaneous_l4_exact_closure
~~~

## Plateau statistics and individual calculations

The next three commands [generate plateaus directly from the formula](math_ai/frontier/compare_unrestricted.py). They require no old table. The range $M\le10^{12}$ contains about 5.26 million plateaus, so run the commands separately. For a first check with $M\le10^5$, replace `1000000000000` by `100000` in the first two lines and omit `1000000000000` in the third. The counts $N=12,13,14,1024$ then occur 215, 1, 121 and 0 times, respectively, and $N=0$ occurs once.

~~~powershell
python -B -X utf8 -m math_ai.theory.inverse 12 13 14 1024 --through 1000000000000
python -B -X utf8 -m math_ai.theory.exception_counts 1000000000000 --changes
python -B -X utf8 -m math_ai.theory.joint_counts 100000 1000000000000 --changes --table
~~~

- In $1\le M\le10^{12}$ the count $N(M)=1{,}024$ should occur 1,004 times.
- In the [distribution of exceptions](../04-computations/two-versus-three-exceptions.md), 75 targets require eight exceptions, and a further 1,565 targets have $N(M)=0$.
- In the [comparison of the two minima for distinct values and exceptions](../04-computations/simultaneous-minima.md), a conflict means that no optimizer attains both. The statement that conflicts strictly outnumber nonconflicts changes truth value nine times.

The [comparison of sampling schemes](../03-unrestricted-dimension/06-random-sampling/sampling-targets-or-optimizers.md) uses `sampler_histograms` to tabulate counts by target. For $M\le10^6$ there are 185,142,154 exact optimizers with at most three distinct positive values, including 1,282,606 with at most two. See the [comparison of probabilities](../03-unrestricted-dimension/proofs/06-restricted-counts/comparing-two-sampling-laws.md) for verification. The [study of medians](../03-unrestricted-dimension/06-random-sampling/effect-of-a-count-cutoff.md) uses [`pooled_medians`](math_ai/theory/three_shapes.py) to compute the number of exceptions and the largest coordinate of each optimizer. It takes the lower median and compares largest coordinates by their exact squares. An alternative count uses `sampler_histograms(..., by_class=True)`. Rebuilding the offline reader checks both statistics.

The [overview of increases and decreases](../03-unrestricted-dimension/02-counts-and-inverse-questions/largest-one-step-drop.md) includes the code for its statistics. Follow each article's instructions for its examples. Some require NumPy.

### At most three distinct positive values

~~~powershell
python -B -X utf8 -m math_ai.theory.prices 2713 1703087 3924523 --three --count
python -B -X utf8 native/joint/k3others.py
~~~

The first line gives the cases [K₃ = 1](../03-unrestricted-dimension/05-few-distinct-values/one-optimizer-with-at-most-three-values.md), [K₃ = 2](../03-unrestricted-dimension/05-few-distinct-values/two-optimizers-with-at-most-three-values.md) and [K₃ = 3](../03-unrestricted-dimension/05-few-distinct-values/three-optimizers-with-at-most-three-values.md) in order. The second uses a [standard-library script](native/joint/k3others.py) to check the [sieve for five radicals](../03-unrestricted-dimension/proofs/06-restricted-counts/small-restricted-counts-on-five-lattices.md). One run under Python 3.13 took about four minutes. Expect `OK` on the last line. For the three statistical tables see the [frequency proof](../03-unrestricted-dimension/proofs/06-restricted-counts/fixed-restricted-counts.md). The numerator bounds 33 and 85 on the $1/\sqrt2$ lattice have an [independent proof](../03-unrestricted-dimension/proofs/06-restricted-counts/root-2-unique-restricted-optimizer.md).

### Four distinct positive values and eight exceptions

The [classification by denominator and residue](../03-unrestricted-dimension/proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) lists the lemmas, scripts and expected output for each row. Start with a single row. The following command should end with `OK 43 284699055`.

~~~powershell
python -B -X utf8 native/joint/d603four.py
~~~

Use g++ with support for C++17 and 128-bit integers. Some programs also use OpenMP. Keep the entire `native/joint/` directory together. The scripts compile in temporary directories. A few create them beside the source files and need write permission there. The shared header [cones.hpp](native/joint/cones.hpp) handles integer matrices and directions, and [direction.hpp](native/joint/direction.hpp) handles oriented transformations. Keep assertions enabled and check the earlier lemmas cited in each row.

| Denominator | Programs in [native/joint](native/joint) |
|---|---|
| 3 | `d34verify.py`, with `--three` for additional checks of three-term constructions |
| 5 | `d50four.py`, `d514three.py` and `d523three.py`. The earlier four-term constructions for the last two cases are also included. |
| 6 | `d603four.py`, `d615four.py`, `d624four.py` |
| 7 | `d70four.py`, `d716four.py`, `d716three.py`, `d725four.py`, `d725aux.py`, `d725more.py`, `d734four.py` |

The correction to the count on integer plateaus uses [qbridge.cpp](native/qbridge.cpp). Compile with the [specified floating-point rounding options](../03-unrestricted-dimension/proofs/02-counts-on-a-plateau/the-only-repeated-correction.md) and leave fast-math optimizations disabled.

## Recording new results and evidence

| New result | Where it belongs | Information needed for verification |
|---|---|---|
| A counterexample or a previously unlisted optimizer | Update the relevant article first. If a claim fails, mark it as disproved in the [results table](../conjectures-and-results.md) and specify where it still holds. | Give the target, sum, distinct positive values and multiplicities, and each pair's contribution to $\Phi$. When a central formula changes, add a regression test to the [representative examples](tests/test_highlights.py). |
| An extended computational range | Update the article linked from the [results table](../04-computations/corrections-through-one-trillion.md). Specify the upper limit and whether the units counted are targets or plateaus. | Record the procedure, key boundary cases and totals. Omit duplicate row-by-row output that is quick to regenerate. |
| A new or improved bound | State the strongest result at the start of the article. Group longer proofs in unrestricted dimension by [proof method](../03-unrestricted-dimension/proofs/README.md). | Specify hypotheses, lemmas, finite steps assigned to programs and the argument for completeness. If a later proof cites a lemma in an early draft, retain its derivation and link to the new result. |
| A new conjecture | Give all quantifiers, supporting evidence and a falsification criterion in the results table. | Keep a minimal test case and the range checked. Distinguish a search that found no counterexample, a proof ruling out one class of counterexamples and a complete proof. |

**Recording an experiment.** For a simple query, run a module directly without saving output. To record parameters and versions, the command below enumerates integer edge weights for three terms from scratch. All six modules in the menu support this mode without a historical database.

~~~powershell
python -B -X utf8 -m math_ai run core.fixed_n3_scan -- --max 40
~~~

Expect `counterexample_count` to be 0. By default each run creates a directory under `runs/`. The file `run.json` records the module, parameters, program fingerprint and completion status. The three-dimensional scan saves its results to `results/fixed_n3_scan.json` in the same directory. Programs that print to the terminal still only print results. Experiment directories stay outside the reading package. Once a result is confirmed, add the necessary parameters, key output and proof to the relevant article.

## Checking, building and exporting

To add an article, link to it from an existing article, then add a neighboring row to `PAGES` in the [builder](docs/build_reader.py). Give its stable page ID, group ID and path relative to the project root, in that order. Keep IDs when renaming articles. For a merger, record the old ID, new ID and destination section number in `MERGED`. For a direct link to a second-level heading in another article, use words and spaces in the heading and replace the spaces with hyphens in the link. The check covers Markdown in the project root, the four research areas and the top level of `lab/`.

Begin a complete Python example with `~~~python` and end it with three tildes on their own line. For a fragment that replaces lines in a program, begin with `~~~{.python .fragment}` and say where it belongs. The checker compiles complete examples to check syntax without running them. If several examples share a session, specify their order before the first one.

Run the following in `lab/`. The first line uses only the standard library to check for missing articles, broken links, historical report assignments, the results table and pages unreachable from the home page. The second runs code tests requiring NumPy and the relevant local compilers. Without the historical database, only tests that read original data directly are skipped. See [Historical data](historical-data.md) for full archive checks.

~~~sh
python -B -X utf8 docs/build_reader.py --check
python -B -X utf8 -m math_ai check --tests-only
~~~

Either of the first two commands below, run in `lab/`, regenerates `reader.html` in the project root. Pandoc is required. Pass its executable with `--pandoc` or use an installed copy of `pypandoc-binary`. If Node.js is available, the builder checks the syntax of the embedded scripts.

~~~powershell
python -B -X utf8 docs/build_reader.py --text
python -B -X utf8 docs/build_reader.py
python -B -X utf8 docs/build_reader.py --proof
~~~

- Use the first line for edits to the text or contents. It reads only numerical tables from the existing reader and verifies the code and data fingerprints before reuse. If no valid tables exist it recomputes them, so no separate intermediate files are needed.
- Use the second line to compute everything from scratch. It reconstructs all exact optimizers for $M\le381$ from known seeds and recomputes the inverse statistics and both sampling summaries for $M\le10^{12}$.
- The third line also runs the real-variable checks for $M\le381$ and the five critical sums using PowerShell 7. With [historical data](historical-data.md), add `--full` to compare the old table row by row.

The [mathematical introduction](../floor-product-sums.pdf) has its own layout. Its [source](docs/handbook.tex) uses XeLaTeX. After editing the handbook, compile it, check the formulas and pagination, then update the PDF in the project root. The offline reader build leaves the handbook unchanged.

When renaming an article, update its links and the topic paths in `report-index.json`. The mapping `LEGACY_TITLES` supports searches by previous filenames. When a historical topic changes title, update the `topic` fields for its `topic_id` in the index, retaining the original summaries and evidence paths.

The short GitHub home page is `.github/README.md`. The package includes it and checks its links separately. The offline reader starts from `README.md` in the project root. Check both entry points when changing a featured example.

The shifted problem has its own [proof index](../05-shifted-products/proofs.md) and [reader](../05-shifted-products/reader.html). From `lab/` run `python -B -X utf8 ../05-shifted-products/reader/build.py` after editing that chapter. The main source check verifies the shifted reader as well. The [higher-order reader](../06-higher-products/reader.html) combines the English articles with the full [Chinese proof collection](../06-higher-products/proof-guide.md). To update it from `lab/`, run `python -B -X utf8 ../06-higher-products/reader/build.py`. The main check validates its source digest. All three readers and their sources are in the reading package.

Finally run `python -B -X utf8 docs/build_reader.py --pack` to create or replace the reading package under `发布/` in the project root. The builder checks the reader against the current articles and programs, then verifies the resulting archive. It includes the articles, reader, PDF, source code and historical summaries. It excludes `存档/`, `lab/data/`, build caches and experiment output. Packaging writes local files only. When adding a file type, check the inclusion rules in `publication_files`.

The source tree also includes [fixed-dimension algorithms](math_ai/core), [checks of mathematical claims](math_ai/theory), [early enumeration certificates](math_ai/certificates), [large-table construction](math_ai/frontier) and [pattern searches](math_ai/patterns). For inputs and purposes of earlier experiments see [Historical data](historical-data.md).

If a command fails, record the Python version, working directory, full command and last 15 or so lines of output. For a long calculation include the first target or plateau with unexpected behavior.
