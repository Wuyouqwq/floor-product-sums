# Reproducing scores and checking the proofs

[Higher products](README.md) · [Offline reader](reader.html) · [Proof guide](proof-guide.md) · [Verification notes in Chinese](zh/verification.md)

Run the commands below from the **repository root**, the directory containing `06-higher-products` and `lab`. In PowerShell, paste one command at a time. The score calculator and proof checks use the Python standard library and files in this repository. The examples were checked with Python 3.13. Keep assertions enabled throughout. Omit `-O` and `-OO` and leave `PYTHONOPTIMIZE` unset.

## Calculate a score

[orders.py](orders.py) takes an integer order $`r\ge3`$ and a nonnegative total $`t`$ written as an integer, decimal or fraction. It searches for a finite list with sum at most $`t`$ that maximizes the sum of the individually floored $`r`$-fold products. The first construction has the highest score found. Add `--all` to see the other candidates retained by the program.

```powershell
python -B -X utf8 06-higher-products/orders.py 3 4.95 --all
python -B -X utf8 06-higher-products/orders.py 3 4.99999
python -B -X utf8 06-higher-products/orders.py 3 5
```

The exact answers are **6, 7 and 10**. For the first input the top row gives two copies each of $`a`$ and $`a/2`$, with $`a^3=4`$. Their total is $`3a<4.95`$. Two triples have product two and two have product one. This verifies the six points directly. The [initial interval formulas](zh/proofs/finite.md) rule out a seventh. At total five, five ones give all ten triples.

| Chinese output | Meaning |
|---|---|
| `精确` | The leading score is the proven maximum. The rest of the first line states why. |
| `初始两段的精确公式` / `整数总和` | The first two intervals apply, or the total is an integer. |
| `构造下界，未证明该输入达到最大值` | A feasible score is known. A higher score may be possible. |
| `第 2 支` / `固定表` / `额外进位` | Branch two, a fixed table entry, or a construction with an additional carry. |
| `同步升阶` / `整数基线` | A construction for growing order and total, or the baseline using ones. |
| `分` / `个` / `各项再乘` | Points, number of copies, or a multiplier to apply to every listed entry. |

Any remaining amount can be added to one coordinate without lowering the score. In the output key, $`u=\sqrt[3]9`$, $`w=\sqrt[3]{32}`$ and $`\theta=32/(\sqrt{10})^3`$.

## Check a large lower bound without printing the integer

Paste the entire block into PowerShell. The last line sends the Python code to the interpreter. Supplying a `Fraction` preserves the intended rational total.

```powershell
@'
import sys
from fractions import Fraction
from math import comb
sys.path.insert(0, "06-higher-products")
import orders

result = orders.solve(1000, Fraction(5600, 3))
score = result["rows"][0]["score"]
print(result["exact"], score == comb(1866, 1000) + comb(1862, 1000))
'@ | python -B -X utf8 -
```

Expect `False True`. The first field says the calculator has no proof of optimality for this input. The second confirms the [growing-order construction](zh/proofs/dense_order.md) gives the displayed sum. The table branches alone attain only the first term.

A second check uses `orders.solve(1000, Fraction("23099.92"), all_branches=True)`. The first row has `q` equal to 2 and `extra` equal to 10. Its [ten-entry carry](zh/proofs/outside_barrier.md) gives the lower bound

```math
 2\binom{23083}{1000}+\binom{23083}{999}+\binom{23073}{990}.
```

### Where exactness comes from

For $`r\ge3`$ the calculator recognizes integer totals, the initial range through $`(r+1)2^{1/r}`$, equality with a rigorous integer upper bound and the [explicit sufficient threshold](zh/proofs/all_orders.md) $`t\ge 2^{10^7r^6}`$. The [linear threshold theorem](linear.md) proves that some absolute $`C`$ suffices for $`t\ge Cr`$. Its proof supplies no usable numerical value for $`C`$. The value $`23.08017\ldots`$ is a **lower bound** on the threshold ratio for the table. Passing it cannot certify an answer. The general real algebraic elimination algorithm in the finite theory is outside the calculator's scope.

[triple.py](triple.py) provides the fixed table and integer-root routines. Fixed tail labels have rational twelfth powers. [orders.py](orders.py) uses integer roots for the scores, tests possible equalities and refines dyadic bounds for costs involving radicals. This precision certifies individual comparisons. Global optimality additionally requires one of the proofs above.

For $`r=2`$ use the [reader](reader.html). Its calculator uses the [52 families and the exceptional construction for score 213](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md). The browser limits input size and precision.

## Run the proof checks

```powershell
python -B -X utf8 06-higher-products/verify.py
python -B -X utf8 06-higher-products/verify.py --certificates
```

The second command includes the first and takes longer. The default checks in [verify.py](verify.py) cover the following cases.

| Check | Scope |
|---|---|
| Fixed tails and changes of order | 429 direct score evaluations for 59 constructions |
| Moving thresholds | 147 multiplicity counts and the strict boundary at 359 and 360 |
| Fourth branch | 3,108 searches over half-entry counts |
| Pair inequalities | 34,650 target pairs and seven covering endpoints using the [exact comparator](../lab/math_ai/theory/prices.py) |
| Ten-entry carry | Rational comparisons at $`r=10^{16}`$ against 16 competitors, plus two root brackets |

With `--certificates`, the verifier extracts **46 Python blocks from 38 Chinese proof files**. It checks the SHA-256 digest of each file's joined blocks against the registered value before running the code. It combines dependent blocks in the required order. Look for `通过` as groups pass and `已复核 38 篇的 46 段 Python。` at the end. A digest mismatch identifies a changed group of blocks. Review the indicated source before trusting the changed calculation.

These checks cover finite classifications and bounds used in the proofs, including [star returns](zh/proofs/star_return.md), [independence of the two phases](zh/proofs/quadratic_edges.md) and [power moments](zh/proofs/power_low.md). Matching digests establish which code was checked. The arguments that reduce an infinite range to those cases, justify limiting distributions or give uniform errors are in the [proof guide](proof-guide.md) and the linked proofs.

## Check or rebuild the offline reader

Open the local [reader.html](reader.html) in a browser with MathML support. The book, search and experiments are embedded. Links to other repository files require the surrounding directories. The fifth experiment plots limiting score differences. Use the [finite tables](zh/proofs/star_fixed_second.md) for exact decisions close to a jump.

Choose the check that answers your question. Run each command from the repository root.

```powershell
python -B -X utf8 06-higher-products/reader/build.py --sources
python -B -X utf8 06-higher-products/reader/build.py --check
python -B -X utf8 06-higher-products/reader/check.py --current
```

- `--sources` checks source digests without rendering the book.
- `--check` uses Pandoc to render the book and compares the bytes with the existing HTML. The [builder](reader/build.py) accepts a Pandoc executable path in `PANDOC`. It also checks for the repository copy and `pandoc` on the search path.
- `--current` runs the full rendering comparison and the [interactive checks](reader/check.py), which require `node` on the search path. Omitting `--current` runs the reader checks against the existing book without the full Pandoc comparison.

The interactive tests cover 378 totals, 926 higher-order candidate rows, 245 minimum-cost targets, 999 finite sample sizes, 4,500 eight-layer examples and 120,000 phase points. To regenerate the file, run `python -B -X utf8 06-higher-products/reader/build.py` without flags. This writes `06-higher-products/reader.html`. The optional [browser check](reader/browser_check.py) runs headless Chrome in a temporary profile with `python -B -X utf8 06-higher-products/reader/browser_check.py`. Set `CHROME` to the executable path if needed.

If a check fails, save the command, the Python version and the last few error lines containing the file name, line number and failed assertion. For a rendering mismatch also record the Pandoc version.
