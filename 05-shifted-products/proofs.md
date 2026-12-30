# Proofs by question · 按问题查证明

[Home](README.md) · [Joint account](results.md) · [Reproduction](reproduce.md)

**To evaluate one input**, start in Section 1. **To check completeness**, read
Sections 2–5 for a fixed sum or Sections 6–8 for a fixed target. The later sections
study how optimizers change, first at a fixed target and then across
many targets. All links lead to the underlying arguments.

**读法**　先看第 1 节的两个定理。固定总和求最大值，读第 2 至 5 节。
固定目标求最小总和及全部解，读第 6 至 8 节。只想看并列、最少族数、
跳点或恰好取到目标的规律，可直接跳到后面的对应主题。

## Where the arguments meet · 两条证明如何衔接

- The forward proof from row 45 (XIX) uses the local unshifted
  estimates and the integer calculation in II and VIII Sections 5–6.
  Its independent conclusion is the **value and a witness**.
- The inverse completeness argument prescribes pair scores and
  transfers an auxiliary unshifted realization. It uses the
  inequalities on growth and transfer in XIII and the moving boundary
  in XIV. It does not assume the all-row forward result of VIII Section 8.
- VIII Section 8 then uses inverse completeness for **all** rows. Likewise
  the jump and exact-hit counts use the full inverse tie classification.
  Cross-checking the two programs is a consistency test.
- In the large-row route, $10^{12}$, $10^4$, 1,000 and 300 are successive
  sufficient bounds for intermediate lemmas. The all-target theorem
  has no such cutoff. Separate estimates for **all graphs** need their
  own hypotheses, even after the maximum has been found.

**Notation.** $t$ is the original sum, $T=t/\sqrt{1-c}=k+u$ its
normalized value in the joint account. Some proofs call $T$ the
budget, and use “price” or “mass” for a sum. $z_d$ and $Q_d$ denote
$\sqrt{(d-c)/(1-c)}$ in the forward and inverse formulas. A *row*
can mean a unit interval indexed by $k$, or a candidate labeled by
$d$. The section headings below use *row* for $k$ and *label* for $d$.
A *tail* is the short list left after the repeated main entries are
removed. Local letters in an individual proof are defined there.

## 1. The two formulas · 正向与反向公式

The real optimization variable is a finite list of unrestricted length. Keep the sum units fixed within a comparison.

- **Problem and algorithms**　[Forward overview](forward/README.md) · [Inverse overview](inverse/README.md) · [Evaluating a target or switch](inverse/queries.md)
- **One table for the original problem**　[Six rows, three columns, both directions](forward/six-rows.md)
- **Direct evaluation with a shift**　[Six roots for the maximum](forward/six-roots.md) · [Six costs and a short correction rule](inverse/compact.md) · [Both endpoints of a plateau](forward/plateau.md)
- **Reusing the roots**　[Five initial roots and the price filter](inverse/roots.md) · [Four fixed radicals and repeated queries](forward/four-roots.md)
- **From one target to all shifts**　[Shared indices and lengths](inverse/prepare.md) · [Bracketing the switches by tangents](inverse/sharp/tangent.md)
- **A short alternative**　[Six pairs and two inverse comparisons](inverse/six-pairs.md)
- **Error in the minimum**　[Sharp constant and two transitions](inverse/pair-error.md) · [Two scales in the distribution](inverse/pair-frequencies.md)
- **Restricting the number of values**　[Sharp losses](forward/few-values.md) · [First example](forward/first-four-values.md) · [Frequencies](forward/few-values-density.md) · [Values required at a given target](inverse/required-values.md)
- **Existence and inversion**　[Finite construction](inverse/finite-method.md) · [All targets and all minimizers](inverse/all-targets.md) · [Exact equality and perturbation](inverse/tailopt/exact-targets.md)
- **The value at fixed sum**　[Direct theorem from row 45](forward/19-main.md) · [Extension to every row](forward/08-effective.md) · [Uniform catalogue and exact arithmetic](inverse/stability/uniform-catalogue.md)
- **Integer labels**　[Two forward evaluations](inverse/cert/integer-menu.md) · [One inverse word](inverse/cert/inverse-menu.md) · [All longest partitions](inverse/sharp/longest-ties.md)

## 2. The last two extra points · 两个临界值

The strict inequality for a jump inside a row and the weak inequality for an exact tie at its endpoint appear together in the joint account.

- **Stable formula**　[Construction and proof](inverse/stable-formula.md) · [Two jumps and equality cases](forward/01-stable.md) · [Independent second-threshold proof](forward/00-second.md)
- **Exclusions by comparison**　[The first point](inverse/plusone/first-jump.md) · [The second point](inverse/sharp/two-points.md) · [Arbitrary finite tails](inverse/maxgain/two-point-bound.md)
- **Effective range**　[Initial estimate](inverse/maxgain/explicit-stability.md) · [Sharp leading constant](inverse/nearcritical/sharp-uniform-bound.md) · [Small rows by inequalities](inverse/sharp/small-stability.md) · [Sharp additive improvement](inverse/nearcritical/refined-bound.md)
- **Every maximizing graph in stable rows**　[Zero extra points](forward/01-zero.md) · [One-point tails, including nonwinners](forward/01-one.md) · [Two points and connected components](inverse/tailopt/three-cores.md)
- **Counting graphs**　[Exact stable catalogue](inverse/tailopt/stable-components.md) · [Stable peak](inverse/tailopt/component-peaks.md) · [Four graphs for large shifts](inverse/nearcritical/baseline-graphs.md)

## 3. When stability starts · 稳定起点

The first row after the last exception is a function of the shift. The graph criterion also has to retain ties.

- **Value onset**　[Criterion at every shift](forward/04-last.md) · [Finite inequalities](forward/04-windows.md) · [Computing the first stable row](forward/05-inversion.md)
- **Graph onset**　[Difference between the two indices](forward/03-graphs.md) · [Criterion for every graph](forward/03-graph-onset.md)
- **Final competing lists**　[Last competitors](inverse/stability/stability-window.md) · [Two-value margins](inverse/two-value-cutoff.md) · [Strip through row 200](inverse/last-strip.md) · [A billion jumps in one row](inverse/last-staircase.md)
- **Last two-value witness**　[Lower bounds and failures](inverse/cert/pair-lower-bounds.md) · [Integer search](inverse/cert/pair_witness.md)
- **Fluctuations**　[Two scales](forward/03-onset.md) · [Last exceptional row](inverse/last-exception.md) · [Record times](inverse/sharp/monotone-start.md) · [Moments of the shortfall](inverse/sharp/shortfall-moments.md)

## 4. Before stability · 稳定前的竞争

The reciprocal construction for label 2 suffices on a sharp initial interval. Add label 3 to move the boundary farther.

- **Moving shift**　[Limiting and finite candidates](forward/02-transition.md) · [Limiting support](inverse/scaling/joint-limit.md) · [Winning probabilities](inverse/scaling/winning-rates.md)
- **First improvements**　[Earliest gain across all rows](forward/09-first.md) · [Sharp initial interval](forward/09-sharp.md) · [Fixed and shrinking fractions](forward/10-fraction.md)
- **Price inequalities**　[Growth in the shift](forward/13-growth.md) · [Excluding omitted scores](forward/13-middle.md) · [Transfer from a demand graph](forward/13-transfer.md)
- **First moving boundary**　[Asymptotic threshold](forward/14-front.md) · [Bound from row 12](forward/14-line.md) · [Small rows and larger shifts](forward/14-small.md) · [All ties on this range](inverse/nearcritical/line-ties.md)
- **Entry of label 3**　[Sharp onset](forward/15-line.md) · [Replacement lemma](forward/15-replacement.md) · [Second-order boundary](forward/16-boundary.md) · [Interior phases](forward/16-interior.md)
- **Two reciprocal pairs**　[Finite guarantee](forward/18-fourth.md) · [Three limiting lines](forward/18-sharp.md)

## 5. The forward exclusions · 正向公式的排除证明

Read XIX A in Section 1 before the local cases. The estimates below bound both the original score and the shifted sum of a proposed competitor.

- **Ordinary rounding**　[First two offsets at 2](forward/17-second.md) · [Graph transfer at 3](forward/17-third.md) · [Label deficit](forward/17-rounding.md) · [Forbidden unit of error](forward/17-gap.md)
- **Local estimates for XIX**　[Label 2](forward/19-two.md) · [Label 3](forward/19-three.md) · [Even labels](forward/19-even.md) · [Label 5](forward/19-five.md) · [Label 6](forward/19-six.md) · [Label 7](forward/19-seven.md)
- **A transfer using only the unshifted formula**　[A separate test for label 2](inverse/stability/transfer.md)

## 6. Small targets and large shifts · 小目标与较大平移

For the first 66 targets read all four short tables, including the endpoint lists. Some apparent exceptions are additional partitions at an existing minimum.

- **Short tables**　[First seven unit intervals](inverse/nearcritical/small-budgets.md) · [Targets 1–21](inverse/nearcritical/small-ties.md) · [Targets 22–36](inverse/plusone/early-jumps.md) · [Targets 37–66](inverse/plusone/ninth-row.md) · [Integer endpoints](inverse/plusone/integer-endpoints.md)
- **Large shifts**　[Exact binary threshold](inverse/nearcritical/all-budgets.md) · [From one fifth](inverse/nearcritical/finite-window.md) · [From one eighth](inverse/nearcritical/moderate-shifts.md) · [Ties in the finite range](inverse/nearcritical/moderate-ties.md)
- **Moderate shifts**　[Main list from one twentieth](inverse/nearcritical/thirteen.md) · [Reciprocal offers](inverse/nearcritical/thirteen-offers.md) · [Two reciprocal values](inverse/nearcritical/thirteen-upper.md) · [Excluding seven high entries](inverse/nearcritical/thirteen-cuts.md)
- **Finite ranges**　[Rows from 35](inverse/nearcritical/upper20.md) · [Rows from 68](inverse/nearcritical/upper33.md) · [Last exceptions](inverse/nearcritical/twenty-cutoff.md) · [Ties at 125](inverse/nearcritical/nine.md) · [Uniqueness at 381](inverse/nearcritical/at381.md)

## 7. Transfer to the inverse formula · 反向公式的完备性

The core of the inverse proof is Section 4 of the all-target theorem. First transfer the **actual** score of any minimizer, then select the tests at the **requested** target. The finite and large-row arguments overlap.

- **Ordinary auxiliary realization**　[Reduction to integer profiles](inverse/stability/finite-reduction.md) · [Error estimates](inverse/stability/finite-tight.md) · [Unit case](inverse/stability/unit-small.md) · [Endpoint weights](inverse/stability/edge-weight.md)
- **Residual scores**　[Reduction to ten](inverse/stability/edge-filter.md) · [Final ten and 213](inverse/stability/edge-graphs.md) · [Rows 40 and 62](inverse/stability/edge-large.md) · [Row 43](inverse/stability/edge-small.md)
- **Transferring each label**　[Label 2](inverse/stability/transfer-two.md) · [Label 2 in small rows](inverse/stability/transfer-two-small.md) · [Label 3](inverse/stability/transfer-three.md) · [Label 4](inverse/stability/transfer-four.md) · [Label 5](inverse/stability/transfer-five.md) · [Labels 6 and 7](inverse/stability/transfer-six-seven.md)
- **Selecting the winning tests**　[Rows 12–999](inverse/sharp/selection-middle.md) · [Remaining shifts and 93](inverse/sharp/selection-rest.md) · [Rows from 1,000](inverse/sharp/switch-thousand.md) · [Feasibility at every shift](inverse/sharp/extend-prices.md)
- **Additional reductions**　[Oversized labels](inverse/nearcritical/label-splitting.md) · [Nearly pure noninteger lists](inverse/plusone/explicit-pure-row.md) · [Near-unit lists](inverse/stability/near-one-strip.md)

## 8. Bounds for large rows · 大行的结构归约

These lemmas reduce a large list to many exact copies of one value and a residual list. Read the strongest applicable statement first. Earlier versions are kept where they supply separate estimates or proofs.

- **Concentration**　[Every phase](inverse/scaling/finite-concentration.md) · [Last transition](inverse/scaling/critical-concentration.md) · [Explicit tail bound](inverse/stability/quantitative-tails.md)
- **First exact block**　[Locating repeated values](inverse/maxgain/first-anchor.md) · [Integer mixtures](inverse/maxgain/integer-catalogue.md) · [Mixed rescaling](inverse/maxgain/mixed-rescaling.md) · [Integer branch](inverse/maxgain/all-integer.md) · [Nonintegral branch](inverse/maxgain/all-nonintegral.md)
- **Rows from 10,000**　[Seven tests](inverse/ten-thousand.md) · [Block estimate](inverse/maxgain/anchor-upgrade.md) · [Integer case](inverse/maxgain/integer-upgrade.md) · [Noninteger case](inverse/maxgain/rescale-upgrade.md) · [Slope separation](inverse/sharp/switch-small.md)
- **Rows from 1,000**　[Seven tests](inverse/thousand.md) · [Block estimate](inverse/maxgain/anchor-refined.md) · [Integer case](inverse/maxgain/integer-refined.md) · [Noninteger case](inverse/maxgain/rescale-refined.md)
- **Rows from 300**　[Seven tests](inverse/three-hundred.md) · [Block estimate](inverse/maxgain/anchor-further.md) · [Integer case](inverse/maxgain/integer-further.md) · [Noninteger case](inverse/maxgain/rescale-further.md)

## 9. How a winning formula changes · 分段与切换

A switch of analytic formula can occur without a change of main label. The 32 typical paths and 64 possible descending paths concern different sets of targets.

- **Label order**　[All targets above 66](inverse/sharp/all-paths.md) · [Seven labels and their occurrence](inverse/seven-rows.md) · [A path through every label](inverse/seven-example.md) · [The density-one result](inverse/plusone/inverse-switches.md)
- **Where each path occurs**　[Three positions suffice](inverse/sharp/positions.md) · [One probability formula for every path](inverse/sharp/path-law.md)
- **Timing of switches**　[How early can the labels change?](inverse/sharp/early-switches.md) · [The shortest span of six changes](inverse/sharp/seven-window.md)
- **Very early first changes**　[Five equations and the first long run](inverse/sharp/critical.md) · [An exact count in logarithmically many steps](inverse/sharp/critical-count.md) · [Gaps between runs](inverse/sharp/critical-gaps.md) · [Five possible thresholds for growth](inverse/sharp/critical-thresholds.md)
- **Shape of the minimum**　[Nine pieces and first example](inverse/sharp/pieces.md) · [Degree 16](inverse/sharp/degrees.md) · [Strict concavity and its sharp power](inverse/sharp/curvature.md)
- **Other statistics can reverse**　[Eight actual scores](inverse/sharp/score-range.md) · [Largest individual pair score](inverse/maxgain/edge-reversal.md)
- **The two roundings**　[Joint distribution of the scores](inverse/sharp/score-law.md) · [Independence of the phases](inverse/sharp/joint-rounding.md) · [Residues and common divisors](inverse/sharp/score-arithmetic.md)
- **As the target moves**　[All 120 orders in short intervals](inverse/sharp/score-windows.md) · [How the crossings fluctuate](inverse/sharp/switch-fluctuations.md) · [Left and right moves](inverse/sharp/switch-motion.md)
- **One function for many targets**　[Common plateaus](inverse/common.md) · [Counting distinct functions](inverse/sharp/common-count.md) · [Three exact scores](inverse/sharp/common-three.md)
- **Finding its endpoints**　[At most three shifts, with three examples forcing the bound](inverse/sharp/three-shifts.md)
- **How long can a common plateau be?**　[Odd and even lengths](inverse/sharp/square-steps.md) · [Two length scales](inverse/sharp/common-widths.md) · [The record and its error](inverse/sharp/common-records.md)

## 10. Ties and coordinates · 并列解与坐标数

A count of lists at one minimum, a count of scores and a count of graphs on a plateau answer separate questions.

- **Sharp bounds**　[The bounds 11, 8, 6](inverse/ties.md) · [Length, distinct values and 36 examples](inverse/sharp/coordinates.md) · [Rows 12–999](inverse/sharp/ties-middle.md)
- **Distinct scores at one minimum**　[Four is sharp](inverse/sharp/four-hits.md) · [Which shifts and how often they repeat](inverse/sharp/four-hits-shifts.md) · [Counting the plateaus](inverse/sharp/four-hits-density.md)
- **Four scores in detail**　[Gap patterns](inverse/sharp/four-hits-gaps.md) · [When the fourth repeats a score](inverse/sharp/four-hits-collisions.md) · [Overlapping plateaus](inverse/sharp/four-hits-overlap.md)
- **Ties over an interval of shifts**　[The 19 progressions](inverse/sharp/persistent-ties.md) · [Frequencies at every threshold](inverse/sharp/tie-frequencies.md)
- **When the bounds are attained**　[Rational shifts](inverse/sharp/rational-records.md) · [First occurrences](inverse/sharp/first-records.md) · [Their frequencies](inverse/sharp/record-density.md) · [Nonsquare terms](inverse/sharp/nonsquare-count.md)
- **Examples attaining the bounds**　[Labels 7 and 6](inverse/sharp/seven-six.md) · [Labels 6 and 3](inverse/sharp/eleven-three.md) · [Six at a jump](inverse/sharp/endpoint-ties.md)
- **Excluding a triple price**　[Large targets](inverse/sharp/row-ties.md) · [Rational shifts](inverse/sharp/rational-bounds.md) · [Irrational shifts](inverse/sharp/irrational-bounds.md)
- **Finite improvements**　[Rational from 10,000](inverse/sharp/rational-small.md) · [Irrational from 10,000](inverse/sharp/irrational-small.md) · [Rational from 1,000](inverse/sharp/rational-thousand.md) · [Irrational from 1,000](inverse/sharp/irrational-thousand.md)

## 11. Fewest families · 最少族数

Count one representative per target. Specify how many multiplicities may vary. The exact all-shift count uses inverse completeness, while several lower bounds need only the displayed witnesses.

- **Results**　[Why 53 and 19 are both sharp](inverse/zero-shift.md) · [Full two-multiplicity count](inverse/closure.md) · [First target forcing all 36](inverse/sharp/first-thirty-six.md)
- **Allowing a few points of loss**　[Sharp counts and constructions](inverse/additive.md) · [Lower bounds](inverse/sharp/additive-lower.md) · [The obstruction at 213](inverse/sharp/near-213.md) · [Allowances growing with the shift scale](inverse/scaling/additive-families.md)
- **A fixed number of families**　[Least leading error](inverse/scaling/fixed-size.md) · [Lower bounds for arbitrary families](inverse/scaling/fixed-size-lower.md) · [Eleven points and nested radicals](inverse/scaling/family-staircase.md) · [Plateau lengths, degrees and limiting law](inverse/scaling/family-statistics.md)
- **One integer parameter**　[Both counts from the length](inverse/by-length.md) · [How many rules without a target?](inverse/length-limits.md)
- **One free multiplicity**　[Leading asymptotic](inverse/plusone/family-count.md) · [Counting error](inverse/scaling/family-error.md)
- **Two free multiplicities**　[Common table](inverse/sharp/one-table.md) · [Thirty for a late range](inverse/sharp/two-multiplicities.md) · [Necessity at 34 targets](inverse/sharp/forced.md) · [Rotation argument](inverse/sharp/effective-lower.md)
- **Small positive shifts**　[Upper endpoint](inverse/sharp/thirty-cutoff.md) · [Final family at the test targets](inverse/sharp/thirtieth.md) · [All changes through 1/80](inverse/sharp/count-below.md)
- **Other shifts**　[Initial intervals](inverse/sharp/small-families.md) · [Initial and stable ranges](inverse/sharp/intermediate-families.md) · [The case 1/65](inverse/sharp/sixty-five.md) · [Thirteen families and nearby switches](inverse/sharp/thirteen-range.md)

## 12. Approaching zero · 回到原题

Keeping the original sum fixed, keeping its normalized value fixed and keeping the target fixed give distinct limits.

- **Two sum conventions**　[First improvement at a fixed integer](forward/06-original.md) · [Comparing perturbations](forward/07-discrepancy.md)
- **Which lists persist?**　[Integer and rational minima](inverse/stability/infinitesimal-one.md) · [Integer labels](inverse/stability/infinitesimal-integers.md) · [Positive offsets](inverse/stability/infinitesimal-tails.md)
- **Uniform control**　[Separation of ordinary graphs](inverse/stability/ordinary-gap.md) · [Continuation interval](inverse/stability/explicit-continuation.md) · [Targets through 381](inverse/nearcritical/infinitesimal-small.md) · [Targets 213 and 381](inverse/tailopt/small-shift-continuation.md)

## 13. How far above the baseline? · 最大增量与位置

The largest gain above the triangular baseline and the largest single jump need not occur in the same row.

- **Exceptional rows**　[Counting and means](forward/11-counting.md) · [Typical counts and deviations](forward/11-typical.md)
- **Peak excess**　[Size and location](forward/12-peak.md) · [Cube-root scale](forward/12-law.md) · [Limiting law](forward/12-distribution.md) · [Critical moment](forward/12-critical.md) · [Rare losses](forward/12-rare.md)

## 14. The distribution of jumps · 跳数与跳幅

The statistics distinguish every rise of the maximum, a rise by more than one, and an exact hit at a minimum.

- **Counting**　[Compressed query](forward/20-query.md) · [Exact hits versus jumps](forward/20-hits.md) · [Joint distribution](forward/20-law.md) · [Certified constants](forward/20-mean.md) · [Fixed heights](forward/20-local.md)
- **Fluctuations**　[Second-label window](forward/20-window.md) · [Full interval](forward/20-full.md)
- **Extremal rows**　[Collisions](forward/21-collisions.md) · [Three maximum counts](forward/21-max.md) · [Location of extremizers](forward/21-local.md) · [Convergence rates](forward/21-rates.md) · [Additive envelope](forward/21-large.md)
- **Single rise**　[Maximum height inside a row](forward/22-height.md)

## 15. Exact attainment · 恰取与漏值

For a fixed target, vary the positive shift and ask whether a minimizing list scores exactly the target. A single shift can form an entire connected component.

- **Exact set**　[At most three components](inverse/sharp/exact-components.md) · [Leading count](inverse/sharp/exact-density.md) · [Original holes persist](forward/23-zero.md)
- **Double counting**　[Logarithmic correction](forward/24-count.md) · [Overlap of winning labels](forward/24-pairs.md) · [Certified integrals](forward/24-constants.md)
- **Three components**　[Lower bound](forward/25-products.md) · [Determinant estimate](forward/25-determinant.md) · [Improved upper bound](forward/25-grouped.md) · [First two targets in each row](forward/25-two.md) · [Equal offsets](forward/25-equal.md)

## 16. All maximizing graphs · 全部最优图

Minimize the sum separately for each prescribed graph. The finite rule applies in every row. The effective large-row reduction and the eventual tables have different hypotheses.

- **General rule**　[Components, generation and limits](forward/26-graphs.md) · [Five families with mixed limits](forward/26-mixed.md) · [Pure mass at 2](forward/26-four.md)
- **Two possible numerators**　[Ordinary columns](forward/26-ordinary.md) · [Extra columns](forward/26-extra.md)
- **All columns together**　[Sharp five-value bound and scope of the finite lists](forward/28-lists.md)
- **Eventual ordinary lists**　[Label 2 and a five-value example](forward/28-two.md) · [Label 3](forward/28-three.md) · [Label 5](forward/28-five.md) · [Labels 6 and 7](forward/28-high.md)
- **Separate fourth-root case**　[Three or more odd labels](forward/28-four.md)

## 17. Global peak in the graph count · 图数的全局峰值

The stable peak in §2 fixes a late row. The global peak optimizes the row as well. The leading term has a bounded correction whose full upper limit remains open.

- **Locating the peak**　[Leading term and 26-row window](forward/27-peak.md) · [Gap of seven between safe rows](forward/27-returns.md) · [Ties at label 2](forward/27-two.md) · [Ties at label 3](forward/27-three.md)
- **Exceptional counts**　[Sparse ties](forward/27-sparse.md) · [Pell sequences](forward/27-pell.md) · [Limit points](forward/27-cluster.md) · [Power saving](forward/27-determinant.md)

[Questions still open](results.md#open-questions) · [Checks and source files](reproduce.md) · [Home](README.md)
