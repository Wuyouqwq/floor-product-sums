# A guide to the Chinese proofs

The [chapter overview](README.md) introduces the problems in English. This guide covers all 112 documents in the Chinese collection, following the [original proof index](zh/guide.md). Each section opens with an English reading suggestion. The lists link directly to the Chinese texts.

## From the first point to the next jump

Start with [waiting times and jump sizes](gaps.md). For a particular total, see the [finite algorithm and exact ranges](higher-orders.md).

- [The Chinese overview](zh/README.md) introduces the score, the first point and the range of the formulas.
- [The path from products to probability](zh/discovery.md) follows two competing constructions through independent sampling, returning stars and power moments.
- [The longest wait](zh/proofs/gaps.md) proves the shifted addition inequality for every order and identifies all equality cases.
- [The four-atom law for pair products](zh/proofs/pair_duality.md) relates the jump at an integer to the wait for three more points.
- [Covering balls in the integer metric](zh/proofs/metric.md) recovers the product order from covering numbers and lists five exceptions to the scaling formula.
- [A finite algorithm](zh/proofs/finite.md) uses convex optimization in logarithmic coordinates and solves the first two intervals and a critical window.
- [The proof for small targets](zh/proofs/low_gaps.md) distributes a single budget increase over many products to prove strict gains.
- [Adding one unit](zh/proofs/one_gaps.md) proves a second addition inequality and a lower bound on the jump at an integer.
- [The last plateau before an integer](zh/proofs/left_gap.md) shows when all scoring tuples must contain the same designated coordinates.

## From integer jumps to sharp probability bounds

Read [the IID tail theorem](probability.md) for the two laws and their equality cases. The [chapter on complete stars](stars.md) explains how integer rounding can reverse their ranking.

- [One crossing for arbitrary support](zh/proofs/iid_small.md) reduces the tail problem for three or more draws to one parameter value.
- [The proof for two draws](zh/proofs/iid_pair.md) ranks absolute values and uses monotone projection to identify all maximizers.
- [The binomial comparison](zh/proofs/iid_binomial.md) eliminates intermediate hit counts and proves that the crossing decreases with the sample size.
- [The case of a small upper endpoint](zh/proofs/iid_low.md) uses integral bounds to isolate the negative Bernoulli law at the crossing.
- [Exponential tilting](zh/proofs/iid_tilt.md) bounds the third moment and separates two integrals by a single linear function.
- [The case of a large upper endpoint](zh/proofs/iid_high.md) proves uniqueness of the positive Bernoulli law and supplies a common cutoff for both ranges.
- [Local stability](zh/proofs/iid_local.md) estimates the loss near each candidate for a fixed sample size.
- [Uniform stability](zh/proofs/iid_uniform.md) gives a sharp exponent and a common constant across sample sizes, thresholds and the infinitely divisible limit.
- [The theorem for three or more thresholds](zh/proofs/iid_multiple.md) shows when the best strategy aligns all thresholds or concentrates failure on one.
- [The proof for two thresholds and two draws](zh/proofs/iid_two_pair.md) combines independent samples and then counts on a half-integer lattice.
- [The general two-threshold proof](zh/proofs/iid_two_focus.md) separates large draws and bounds the contribution from the remaining draws.
- [The analysis for fixed omissions](zh/proofs/fixed_window.md) computes the shift in the critical window and the exact steps at its right edge.
- [The first transition away from a complete star](zh/proofs/star_fixed.md) is located by solving a hypergraph problem with a quadratic budget for fixed omissions.
- [The exact table after the transition](zh/proofs/star_fixed_second.md) resolves the last point by a finite comparison for each fixed omission count.
- [The case of two omissions](zh/proofs/star_pair_second.md) identifies the small steps between large jumps and the possibility of an immediate return.
- [The return theorem](zh/proofs/star_return.md) proves there is at most one return and explains changes at six, eight and ten omissions.
- [The hypergraph theorem for a quadratic budget](zh/proofs/quadratic_edges.md) gives edge counts, winning frequencies and the rational independence behind the rounding phases.
- [The argument for growing omission counts](zh/proofs/star_transfer.md) transfers the Poisson limit to exact finite scores for complete stars.
- [The next staircase](zh/proofs/star_secondary.md) compares mixed center sizes, identifies four candidate layers and finds the distribution of the offset.

## From a quadratic budget to a power moment

[The power moment problem](moments.md) summarizes the proven ranges and the remaining question for exponents between one and two.

- [The power moment theorem for two draws](zh/proofs/power_pair.md) solves every exponent above one and gives a strictly convex cost that needs three support points.
- [The analysis of two-point laws](zh/proofs/power_binomial.md) compares every possible hit count and tracks the crossing as the exponent varies.
- [The reduction for arbitrary support](zh/proofs/power_tail.md) proves the result near two and for large powers, then derives necessary conditions for a counterexample at the crossing.
- [The proof for powers just above one](zh/proofs/power_near_one.md) finds an interval valid for all sample sizes by conditioning on a single hit.
- [A moment comparison under negative tilting](zh/proofs/power_low.md) uses variance under a weighted law to exclude competitors at the crossing.
- [The argument for three to five draws](zh/proofs/power_high.md) varies the mean and largest value together to close the remaining small-sample cases for powers at least two.

## Infinitely divisible limits

The [chapter on the two Poisson laws](limits.md) gives the limiting theorem. The first three proofs below establish the single-threshold result.

- [The variational proof](zh/proofs/id_variation.md) derives contact conditions at the jump sizes and gathers the equality cases in Section 7.
- [Poisson tilting in both directions](zh/proofs/id_tilt.md) controls the third moment for laws with positive and negative jumps.
- [The bound on excess above the threshold](zh/proofs/id_tensor.md) uses tensorization to bound the overshoot and gives a criterion that avoids enumeration.
- [The general threshold formula](zh/proofs/id_multiple.md) finds the exact optimum and the single switch between sharing and concentrating the risk.
- [The proof for two free thresholds](zh/proofs/id_two.md) isolates large positive jumps and uses two independent blocks to exclude intermediate allocations.
- [The one-sided argument](zh/proofs/id_oneside.md) proves the negative-jump bound and gives a finite verification for mixed jumps.
- [An alternative single-threshold proof](zh/proofs/id_single.md) compares the two Poisson curves using tangent bounds and optimality conditions.
- [The case of two jump sizes of opposite signs](zh/proofs/id_mixed.md) directly compares mixed laws with the better Poisson candidate.
- [The analysis of four integer jump sizes](zh/proofs/id_lattice.md) computes the exact transition on a lattice and approximates general laws by finite models.

## The formula for arbitrary order

The [chapter on products of arbitrary order](higher-orders.md) explains the table and how to use it. The last three proofs give an explicit sufficient starting point.

- [The full table](zh/proofs/all_orders.md) gives the evaluation rule and four infinite sequences of thresholds.
- [The table for triple products](zh/proofs/triple_exact.md) lists 59 fixed constructions and two rows with equal splitting.
- [The structure theorem](zh/proofs/higher.md) derives the continuous upper bound, concentration of most coordinates and the exceptional fourth branch.
- [Reflection of jumps and plateaus](zh/proofs/higher_jumps.md) describes the local process and the first two terms in the jump frequency.
- [Taking the order to infinity afterward](zh/proofs/order_limit.md) describes clustering and slow drift when the total grows first.
- [A counterexample for simultaneous growth](zh/proofs/dense_order.md) shows how a plateau can end earlier than the fixed-order prediction.
- [The explicit estimate for the main group](zh/proofs/effective_bulk.md) sorts coordinates by mass and uses integer spacing to find a common unit.
- [The explicit estimate for the remaining coordinates](zh/proofs/effective_tail.md) retains deviations that can change a rounded product and handles branch 4.
- [Explicit comparison of candidates](zh/proofs/effective_compare.md) proves when lexicographic ranking agrees with actual scores.

## Why a total proportional to the order suffices

[The onset of exactness](linear.md) separates the existence of a linear upper bound from the numerical lower bounds. The [chapter on complete stars](stars.md) covers the regime close to full order.

- [The linear onset theorem](zh/proofs/linear.md) assembles the proof that a single constant times the order suffices for the five-branch formula.
- [The table’s last decline](zh/proofs/linear_barrier.md) finds the final obstruction explained by a higher score at a smaller total.
- [A ten-coordinate carry](zh/proofs/outside_barrier.md) beats even the running maximum of the table and improves the lower bound on the onset.
- [Branch 4 at a fixed ratio](zh/proofs/dense_half.md) compares two families of arbitrarily long tails containing half-sized or rescaled coordinates.
- [The proof for odd rows of branch 2](zh/proofs/odd_barrier.md) determines when the ten-coordinate construction is optimal under a constraint on the pair score.
- [A finite bound on carries](zh/proofs/signed_finite.md) allows ordinary coordinates below their reference value at a fixed ratio of length to order.
- [The extent of the complete-star plateaus](zh/proofs/star_scale.md) identifies the relevant scale and the critical proportion for two omissions.
- [The staircase near full order](zh/proofs/dense_edge.md) treats both sides of an integer as the number of omitted coordinates grows.
- [The variational formula at a fixed ratio](zh/proofs/dense_variation.md) distinguishes two possible limits when total and order grow together.
- [The exclusion of a Gaussian remainder](zh/proofs/dense_attainment.md) uses lattice approximation to concentrate the diffuse part of a candidate.
- [The passage from limiting values to exact scores](zh/proofs/dense_transfer.md) gives two criteria for finite comparisons, including reversals near tangency.
- [Concentration of typical products](zh/proofs/linear_bulk.md) uses sampling without replacement and exponential clocks to recover a common unit.
- [A saddle-point proof of sharp stability](zh/proofs/linear_saddle.md) computes the smallest loss compatible with a prescribed limiting score distribution.
- [The use of integer labels](zh/proofs/linear_labels.md) controls the number of exceptional and half-sized coordinates while allowing deviations of both signs.
- [The truncation argument](zh/proofs/linear_tail.md) retains a bounded number of exceptional coordinates while preserving lower-order scores.
- [The comparison of double and half-sized coordinates](zh/proofs/linear_half.md) traces cancellation under splitting and isolates the equal-split exception.
- [Comparing all five branches](zh/proofs/linear_compare.md) shows how lower-order constraints restrict higher-order scores.
- [The count of carries with signed deviations](zh/proofs/linear_signed.md) counts missing points in the complement of a tuple that earns an extra point.

## Triple products, branch by branch

Use [the shared table](higher-orders.md) to identify a branch. The reduction below also handles branch 6.

- [The reduction from triples to pairs](zh/proofs/triple.md) determines the linear term from pair scores, bounds the finite search and settles branch 6.
- [Branch 1](zh/proofs/triple_one.md) compares an exceptional triple with a pair of square roots of two and describes the integer plateaus.
- [Branch 2](zh/proofs/triple_two.md) ranks thirteen constructions, including two thresholds separated by about one ten-thousandth.
- [Branch 3](zh/proofs/triple_three.md) treats three residue classes and locates the final jump as the budget increases.
- [Branch 4 on odd rows](zh/proofs/triple_four.md) gives the linear and constant terms where equal splitting fails.
- [Branch 5](zh/proofs/triple_five.md) simplifies the integer parts of the coordinates and counts carries from triples.

## From fourth order to all higher orders

[The general formula](higher-orders.md) explains which thresholds persist. The last five proofs below all concern branch 2.

- [Branches 1 and 4](zh/proofs/quartic_14.md) yield fourth-order constants, formulas for higher orders and the longest plateaus.
- [The fourth-order table for branch 2](zh/proofs/quartic_2.md) traces three new thresholds to a single coordinate.
- [Rigidity in branch 3](zh/proofs/quartic_3.md) proves that a tie at third order persists at every higher order.
- [The proof for branches 5 and 6](zh/proofs/quartic_56.md) uses a removal lemma and resolves a tie that survives through third order.
- [The first new jump at order 360](zh/proofs/high_order.md) explains how an odd row can gain a point while the pair score stays fixed.
- [Three large coordinates on even rows](zh/proofs/all_two_even.md) generate an infinite sequence of thresholds through intersecting families.
- [Six large coordinates on even rows](zh/proofs/all_two_six.md) produce two kinds of simultaneous carries and new global jumps at every order from four onward.
- [The middle of an odd row](zh/proofs/all_two_middle.md) rules out further carries from five large coordinates.
- [The end of an odd row](zh/proofs/all_two_odd.md) yields two new thresholds at fifth order and proves that no more occur on this segment.

## Changing the price of a point

Read [deductions per pair](deductions.md) for the optimization problem and [the arithmetic of the loss](arithmetic.md) for the effect of rational parameters.

- [A deduction of half a point](zh/shift.md) explains why the optimal number of coordinates grows at a different rate.
- [General scoring thresholds](zh/scale.md) reduce to a one-variable optimization by sampling coordinates in proportion to their mass.
- [The first departure from ones](zh/critical.md) identifies the critical scale for shifts in either direction.
- [The fourteen exceptional parameters](zh/proofs/critical_law.md) give atoms in the limiting law for deductions inversely proportional to the total.
- [An independent check of the atoms](zh/proofs/atom_checks.md) uses a different truncation and recomputes the probabilities.
- [Rigidity for a fixed deduction](zh/rigidity.md) uses four-point differences and integer labels to reduce the search to one integer.
- [The three rational cases](zh/arithmetic.md) depend on the parity of the denominator and a divisibility test.
- [The fourfold range for a half-point deduction](zh/half.md) comes from competition between two real roots.
- [The bounded-loss case](zh/proofs/bounded.md) gives the local staircase, sharp constants and optimal graphs near exceptional rows.
- [The square-root case](zh/proofs/odd_square.md) distinguishes the support of the limiting law from the set of all subsequential limits.
- [Even denominators](zh/proofs/even_law.md) lead to explicit limiting laws, drift for large denominators and exceptional limit points of zero density.

## Fixed and randomly sampled irrational deductions

[The arithmetic chapter](arithmetic.md) distinguishes random choices of the deduction from density statements for one fixed parameter.

- [The typical loss exponent of 14/23](zh/proofs/irrational.md) comes from two integer approximations and the size of a secondary group of coordinates.
- [A three-stage variational problem](zh/proofs/secondary.md) identifies the dominant displacement and two finer corrections.
- [Sampling the deduction](zh/proofs/parameter_law.md) constrains every limiting law through absolute continuity and a left-tail exponent of 23/10.
- [Bounds for each fixed irrational](zh/proofs/exponent_bounds.md) use finite denominators and averaging to restrict the typical loss exponent.
- [The irrationality exponent](zh/proofs/diophantine.md) gives sharper intervals for specific classes, including quadratic irrationals.
- [The uniform bound with exponent 8/11](zh/proofs/universal.md) combines lattice points, moving averages and differences.
- [The improvement to 5/7](zh/proofs/tangent.md) controls oscillations in both directions simultaneously.

## Sampling real totals

[The discussion of sampling](deductions.md) and [the arithmetic chapter](arithmetic.md) explain why the choice of observation window matters.

- [Continuous sampling](zh/proofs/real_metric.md) matches the first three moments of a Poisson process but gives logarithmic divergence at the fourth.
- [Fourth moments under weak convergence](zh/proofs/fourth.md) explain how the limiting fourth moment can be finite while the original moments diverge.
- [Rare clusters in a window](zh/proofs/window.md) trace a parabola and account for an extra contribution to the fourth moment.
- [One full turn of the common phase](zh/proofs/local_poisson.md) suffices for a Poisson point process limit on a short interval.
- [Shorter windows](zh/proofs/zoom.md) reveal when an equally spaced sequence of points appears against a Poisson background.
- [Worst losses over real totals](zh/proofs/uniform.md) admit a uniform upper bound while the loss on the usual normalization can grow without bound.

## Calculations and verification

For commands, expected outputs and the scope of the checks, see [reproducing the calculations](reproduce.md).

- [Finite examples with deductions](zh/checks.md) compare direct scoring with the one-dimensional model.
- [The verification guide](zh/verification.md) distinguishes exact answers from constructive lower bounds and lists the certificates and open questions.
