"""Build the offline reader with the articles, exact formulas and all optimizers for small targets."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import posixpath
import re
import shutil
import subprocess
import sys
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from urllib.parse import unquote
from zipfile import ZIP_DEFLATED, ZipFile

DOCS = Path(__file__).resolve().parent
LAB = DOCS.parent
ROOT = LAB.parent
sys.path.insert(0, str(LAB))
from math_ai import workspace as ws
from math_ai.theory import prices as P
from math_ai.theory.counts import count, stable_series, half_series
from math_ai.theory.exceptions import exceptions, fewest_exceptions
from math_ai.theory.choices import choices
from math_ai.theory.three_counts import three_count, sampler_histograms
from math_ai.theory.three_shapes import pooled_medians
from math_ai.theory.inverse import catalogue, frequencies, DEPTH, MAX_GROUPS
from math_ai.theory.verify_unrestricted import Stage, RANGES, prove, critical

TARGET = ROOT / "reader.html"
SHIFTED = "05-shifted-products"
HIGHER = "06-higher-products"
GITHUB_INTRO = ".github/README.md"
BUNDLE = ROOT / "发布" / "floor-product-sums.zip"
STATES = ("Open", "Conjecture", "Proved", "Computer-assisted", "Finite check", "Conditional", "Disproved")


def require(ok, why):
    if not ok:
        raise ValueError(why)


def score_rows(full_proof):
    """Recover vectors from the published seeds. Use --proof to repeat the exhaustive interval checks."""
    if full_proof:
        yield from prove()
        return
    for m, last, a, d in RANGES:
        if m != 381:
            yield Stage(m,a,d).finish()
        else:
            yield dict(M=381, end=381, solutions=[dict(score=381,parts=
                       [(2,2)]*15+[(5,5)]*3+[(2,5)])])


def small_table(full_proof=False):
    """Check the formula, independent recurrence, coordinate sum, objective and largest coordinate at each target."""
    table = {}
    for row in score_rows(full_proof):
        start, end = row["M"], row["end"]
        reps = {m: [] for m in range(start,end+1)}
        for sol in row["solutions"]:
            m = sol["score"]
            if "q" in sol:
                terms = list(map(Fraction,sol["q"]))
                unit = math.lcm(*(a.denominator for a in terms))
                d = row["d"]*unit**2
                q = sorted((int(a*unit) for a in terms), reverse=True)
                factor = math.gcd(*q)
                while factor > 1:
                    if d%(factor*factor) == 0:
                        q,d = [a//factor for a in q],d//(factor*factor)
                        break
                    factor -= 1
                    while factor>1 and any(a%factor for a in q):
                        factor -= 1
                reps[m].append([q,d])
            else:
                require(m == 381, "Only M=381 should use two square classes in this table")
                reps[m].append([sol["parts"],0])
        for m, vectors in reps.items():
            info = P.query(m)
            require(info[:2] == (start,end), ("inconsistent plateau",m))
            require(len(vectors) == count(m, info), ("inconsistent count",m,len(vectors),count(m, info)))
            seen, peaks, kinds, extras = set(), [], [], []
            for q,d in vectors:
                parts = [(a,d) for a in q] if d else q
                cost = P.price(Counter(parts).items())
                require(cost == info[2] and all(a>0 for a,b in parts), ("coordinate sum",m))
                require(sum(P.pair(a,b) for a,b in combinations(parts,2)) == m, ("sum of floored products",m))
                key = tuple(sorted(Fraction(a*a,b) for a,b in parts))
                peaks.append(max(key))
                kinds.append(len(set(key)))
                extras.append(len(key)-max(Counter(key).values()))
                seen.add(key)
            witness = P.witness(m,info,True)
            require(min(peaks)==max(Fraction(a*a,b) for a,b,n in witness),("largest coordinate",m))
            require(P.score_of(witness)==m and P.price([((a,b),n) for a,b,n in witness])==info[2],
                    ("witness vector", m))
            require(min(kinds)==len(P.simple_witness(m,info))<=4 and min(extras)<=5, ("distinct values or exceptions",m))
            sparse = fewest_exceptions(m, info)
            require((exceptions(sparse), len(sparse)) == min(zip(extras, kinds)) and len(sparse)<=4,
                    ("minimum exceptions and distinct values at that minimum",m))
            pairs, picks = choices(m, info)
            sig = lambda g: tuple(sorted(Fraction(a*a,d) for a,d,n in g for _ in range(n)))
            want = {v for v in seen if len(set(v)) <= 2}
            require(len(pairs)==len(want) and set(map(sig,pairs))==want, ("all optimizers with at most two distinct positive values",m))
            require(sum(k<=3 for k in kinds)==three_count(m,info), ("count with at most three distinct positive values",m))
            for i,g in enumerate(picks,1):
                e = min((x for x,y in zip(extras,kinds) if y<=i),default=None)
                require((not g and e is None) or
                        (g and len(g)<=i and sig(g) in seen and exceptions(g)==e), ("minimum exceptions with a bound on distinct values",m,i))
            require(len(seen)==len(vectors),("duplicate optimizer",m))
            table[m] = [P.label(info[2]), len(vectors), vectors]
    require(sorted(table) == list(range(1,382)), "range of the small table")
    require(sum(r[1] for r in table.values())==1454, "total number of exact optimizers in the small table")
    require(sum(table[m][1] for m in range(1,101))==197, "first 100 targets")
    for m in range(382,1002):
        info = P.query(m)
        table[m] = [P.label(info[2]), count(m,info), []]
    for m,expected in [(2712,56),(2713,1),(2714,68),(58324,0),(2699452,1769),
                       (499999450000,65825),(408811900901,133)]:
        require(three_count(m)==expected, ("examples with at most three distinct positive values",m))
    return table


def half_counts():
    # J(2h-k) applies to all k≥12. Consecutive entries in one plateau differ by two indices.
    a = half_series(1024)
    require(a[:6] == (2, 5, 4, 6, 12, 10) and a[-1] == 18414592354681, "half-integer sequence")
    require(all(y > x for x, y in zip(a, a[2:])), "the half-integer branch must be strictly increasing")
    return list(map(str, a))


def coefficients():
    # Nonnegative integer coefficients for fast queries at small distances from an endpoint.
    # For multiples of √6, compute through deficit 260 to cover the entire 754√6 plateau.
    def column(d, j, limit):
        bound = max(limit, 260) if (d, j) == (6, 0) else limit
        return list(map(str, stable_series(d, j, bound)))

    return {d: [column(d, j, n) for j in range(d)] for d, n in DEPTH.items()}


PAGES = [
    ("read", 0, "README.md"),
    ("method", 0, "00-problem-and-methods.md"),
    ("audit", 0, "03-unrestricted-dimension/proofs/README.md"),
    ("progress", 0, "conjectures-and-results.md"),
    ("bound", 1, "01-bounds/bounds-in-unrestricted-dimension.md"),
    ("limits", 1, "01-bounds/error-distribution.md"),
    ("speed", 1, "01-bounds/frequencies-and-counting-errors.md"),
    ("fbound", 1, "01-bounds/upper-bounds-and-equality.md"),
    ("general", 2, "02-fixed-dimension/when-dimension-matters.md"),
    ("low", 2, "02-fixed-dimension/dimensions-2-to-4.md"),
    ("mid", 2, "02-fixed-dimension/dimensions-5-to-7.md"),
    ("seven", 2, "02-fixed-dimension/adjacent-equalities-in-dimension-7.md"),
    ("integer", 2, "02-fixed-dimension/integral-sums-and-integer-optimizers.md"),
    ("map3", 3, "03-unrestricted-dimension/README.md"),
    ("formula", 3, "03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md"),
    ("gap", 3, "03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md"),
    ("rare", 3, "03-unrestricted-dimension/01-minimum-sum/singleton-plateaus-with-six-root-5-entries.md"),
    ("first", 3, "03-unrestricted-dimension/01-minimum-sum/targets-1-to-30.md"),
    ("case", 3, "03-unrestricted-dimension/01-minimum-sum/targets-31-to-36.md"),
    ("pell", 3, "03-unrestricted-dimension/01-minimum-sum/near-triangular-numbers.md"),
    ("grid", 3, "03-unrestricted-dimension/01-minimum-sum/fixed-lattices.md"),
    ("count", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/counting-exact-optimizers.md"),
    ("countall", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md"),
    ("steps", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/largest-one-step-drop.md"),
    ("stable", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/recurring-counts.md"),
    ("inv", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/why-54-never-occurs.md"),
    ("near", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/two-targets-with-97-exact-optimizers.md"),
    ("repeatGuide", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/why-counts-repeat.md"),
    ("kintro", 3, "03-unrestricted-dimension/02-counts-and-inverse-questions/54-with-at-most-two-values.md"),
    ("individual", 3, "03-unrestricted-dimension/03-growth-and-records/pointwise-bounds.md"),
    ("record", 3, "03-unrestricted-dimension/03-growth-and-records/adjacent-ratios-and-records.md"),
    ("peak", 3, "03-unrestricted-dimension/03-growth-and-records/three-term-asymptotic-for-the-log-maximum.md"),
    ("space", 3, "03-unrestricted-dimension/03-growth-and-records/frequency-of-records.md"),
    ("shape", 3, "03-unrestricted-dimension/04-structure/positive-coordinate-values.md"),
    ("kinds", 3, "03-unrestricted-dimension/04-structure/minimum-number-of-distinct-values.md"),
    ("minmax", 3, "03-unrestricted-dimension/04-structure/smallest-possible-largest-coordinate.md"),
    ("both", 3, "03-unrestricted-dimension/04-structure/fewest-values-at-minimum-exceptions.md"),
    ("joint", 3, "03-unrestricted-dimension/04-structure/simultaneous-constraints.md"),
    ("one3", 3, "03-unrestricted-dimension/05-few-distinct-values/one-optimizer-with-at-most-three-values.md"),
    ("two3", 3, "03-unrestricted-dimension/05-few-distinct-values/two-optimizers-with-at-most-three-values.md"),
    ("three3", 3, "03-unrestricted-dimension/05-few-distinct-values/three-optimizers-with-at-most-three-values.md"),
    ("k3jump", 3, "03-unrestricted-dimension/05-few-distinct-values/ratios-at-adjacent-targets.md"),
    ("spikes", 3, "03-unrestricted-dimension/05-few-distinct-values/spikes-in-minimum-exceptions.md"),
    ("guide", 3, "03-unrestricted-dimension/06-random-sampling/extremal-and-random-optimizers.md"),
    ("draw", 3, "03-unrestricted-dimension/06-random-sampling/sampling-targets-or-optimizers.md"),
    ("turnover", 3, "03-unrestricted-dimension/06-random-sampling/effect-of-a-count-cutoff.md"),
    ("largest", 3, "03-unrestricted-dimension/06-random-sampling/largest-coordinate-of-a-random-optimizer.md"),
    ("table", 4, "04-computations/exact-results-through-381.md"),
    ("big", 4, "04-computations/corrections-through-one-trillion.md"),
    ("rates", 4, "04-computations/plateau-and-mixed-radical-frequencies.md"),
    ("typical", 4, "04-computations/limiting-distribution-of-counts.md"),
    ("phase", 4, "04-computations/proportions-on-integer-plateaus.md"),
    ("crossover", 4, "04-computations/two-versus-three-exceptions.md"),
    ("jointTable", 4, "04-computations/simultaneous-minima.md"),
    ("r128", 4, "04-computations/from-128-exceptions-to-2.md"),
    ("th", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md"),
    ("small", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md"),
    ("mix", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/uniqueness-at-213-and-381.md"),
    ("pivot", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/five-critical-values.md"),
    ("ld1", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md"),
    ("ld2", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md"),
    ("ld3", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md"),
    ("ld5", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md"),
    ("ld6", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md"),
    ("types", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md"),
    ("struct", 5, "03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md"),
    ("injections", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/injections-and-step-sizes.md"),
    ("halfstep", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/monotonicity-on-integer-plateaus.md"),
    ("qstrict", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/two-step-differences.md"),
    ("qbridge", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/the-only-repeated-correction.md"),
    ("qtotal", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/eventual-strict-increase.md"),
    ("evenstep", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-2-last-drop.md"),
    ("oddstep", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-2-fixed-odd-count.md"),
    ("thirdstep", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-3-two-drops.md"),
    ("fifthstep", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-5-only-drop.md"),
    ("sixthstep", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-6-only-tie.md"),
    ("sixthaux", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-6-shifted-differences.md"),
    ("sixthprim", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-6-large-residue-classes.md"),
    ("sixthpair", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-6-two-large-multiplicities.md"),
    ("primestep", 6, "03-unrestricted-dimension/proofs/02-counts-on-a-plateau/root-7-strict-increase.md"),
    ("distinctCounts", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/sparsity-of-attainable-counts.md"),
    ("twice", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/counts-that-occur-twice.md"),
    ("gridPair", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/two-square-roots-and-five-triples.md"),
    ("pairWindow", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/seventeen-consecutive-deficits.md"),
    ("pairEight", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/a-gap-of-eight.md"),
    ("pellFour", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/four-consecutive-pell-indices.md"),
    ("nearproof", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/gaps-after-triangular-partition-counts.md"),
    ("pairNearby", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/neighbors-of-a-standard-pair.md"),
    ("largerGaps", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/when-five-is-not-enough.md"),
    ("mult", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/upper-bounds-on-finite-multiplicities.md"),
    ("tripleSpan", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/where-three-targets-can-lie.md"),
    ("newmult", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/a-double-logarithmic-bound.md"),
    ("shortMult", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/multiplicity-in-short-intervals.md"),
    ("extraTwo", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/two-extra-optimizers.md"),
    ("repeats", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/almost-all-finite-repetitions.md"),
    ("differencePoints", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/integer-points-near-partition-differences.md"),
    ("gapSizes", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/gaps-and-the-curved-cutoff.md"),
    ("mirror", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/comparing-mirror-sequences.md"),
    ("mirrorcheck", 7, "03-unrestricted-dimension/proofs/03-inverse-counts/constants-for-the-mirror-comparison.md"),
    ("saddle", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/relative-error-bounds.md"),
    ("growthSeries", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md"),
    ("curve", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/log-concavity-and-local-convexity.md"),
    ("qcurve", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/sign-changes-on-integer-plateaus.md"),
    ("parity", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/monotonicity-by-parity.md"),
    ("moments", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/pooled-counts-and-limit-laws.md"),
    ("recordlaw", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/record-frequency-and-spacing.md"),
    ("diversity", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/distinct-values-in-random-optimizers.md"),
    ("mode", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/multiplicity-of-the-mode.md"),
    ("limitshape", 8, "03-unrestricted-dimension/proofs/04-asymptotics-and-sampling/ordered-exceptions-and-their-weights.md"),
    ("cap2", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/largest-coordinate-2-on-integer-plateaus.md"),
    ("dominance", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/modes-and-maximum-multiplicity.md"),
    ("oneexception", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-one-exception.md"),
    ("twoexceptions", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-two-exceptions.md"),
    ("exactE", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-eight-exceptions.md"),
    ("twolimit", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/two-values-limit-law.md"),
    ("twosparse", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/two-values-coverage.md"),
    ("threebound", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/three-values-coverage-increments.md"),
    ("simultaneous", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/simultaneous-minima.md"),
    ("pareto", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/tradeoffs-between-values-and-exceptions.md"),
    ("threegrow", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/growing-exception-bounds.md"),
    ("threeupper", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/median-and-coverage-bounds.md"),
    ("threecritical", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/critical-distribution.md"),
    ("threerecord", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/maximum-exception-count.md"),
    ("exceptionPowers", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/improving-the-exponent.md"),
    ("joint8", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md"),
    ("fourtypes", 9, "03-unrestricted-dimension/proofs/05-values-and-exceptions/three-exceptional-values-and-denominator-7.md"),
    ("twomany", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/counting-with-at-most-two-values.md"),
    ("tworecord", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/records-with-at-most-two-values.md"),
    ("threemany", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/counting-with-at-most-three-values.md"),
    ("threemany-detail", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/three-values-estimates-and-limit-laws.md"),
    ("k3record", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/three-values-records-and-neighboring-counts.md"),
    ("k3low", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/three-values-square-root-lower-bound.md"),
    ("k3upper", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/two-nonmultiple-numerators.md"),
    ("threemany-sparse", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/fixed-restricted-counts.md"),
    ("draw-proof", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/comparing-two-sampling-laws.md"),
    ("turnover-proof", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/two-median-jumps.md"),
    ("k3root2", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/root-2-unique-restricted-optimizer.md"),
    ("k3others", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/small-restricted-counts-on-five-lattices.md"),
    ("e_many", 10, "03-unrestricted-dimension/proofs/06-restricted-counts/counting-optimizers-with-minimum-exceptions.md"),
    ("d34", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-3-four-term-construction.md"),
    ("d3triple", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-3-square-factor-criterion.md"),
    ("threeparts", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-3-positive-root-criterion.md"),
    ("d50four", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-5-residue-0-four-terms.md"),
    ("d50obstacle", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-5-residue-0-three-term-test.md"),
    ("d514three", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-5-residues-1-and-4.md"),
    ("d523three", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-5-residues-2-and-3.md"),
    ("d603four", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-6-residues-0-and-3.md"),
    ("d6tripleF", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-6-three-term-congruences.md"),
    ("d6triple0", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-6-residue-0-explicit-threshold.md"),
    ("d6triple", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/effective-three-term-threshold.md"),
    ("d615four", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-6-residues-1-and-5.md"),
    ("d624four", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-6-residues-2-and-4.md"),
    ("d70four", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-7-residue-0.md"),
    ("d716", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-7-residues-1-and-6.md"),
    ("d725", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-7-residues-2-and-5.md"),
    ("d734four", 11, "03-unrestricted-dimension/proofs/07-three-and-four-term-constructions/root-7-residues-3-and-4.md"),
    ("sevenparts", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md"),
    ("d3complete", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-3-five-terms-and-a-finite-graph.md"),
    ("fiveparts", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-5-spherical-representation.md"),
    ("d5full", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md"),
    ("d514history", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-5-residues-1-and-4-from-eight-to-four.md"),
    ("d523history", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-5-residues-2-and-3-from-six-to-four.md"),
    ("sixparts", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-6-positive-numerators.md"),
    ("d6complete", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-6-residues-2-and-4-eight-terms.md"),
    ("d6more", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-6-residues-0-and-3-six-terms.md"),
    ("d6odd", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-6-residues-1-and-5-seven-terms.md"),
    ("d7full", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-7-residue-0-seven-terms.md"),
    ("d7more", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-7-residues-1-and-6-six-terms.md"),
    ("d725six", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-7-residues-2-and-5-six-terms.md"),
    ("d734", 12, "03-unrestricted-dimension/proofs/08-earlier-constructions-and-lemmas/root-7-residues-3-and-4-seven-terms.md"),
    ("lab", 13, "lab/README.md"),
    ("history", 13, "lab/historical-data.md"),
]

# Earlier filenames are search terms only. Page titles and links come from the current text.
LEGACY_TITLES = {
    "read": "取整乘积极值问题.md",
    "method": "00 题目与基本方法.md",
    "audit": "证明路线.md",
    "progress": "conjectures-and-results.md",
    "bound": "不限维数时取整乘积和与最小和的界.md 不限份数的预算上下界.md",
    "limits": "最小和的误差分布与六类上界.md 最低预算的误差分布.md",
    "speed": "最小和的取值频率与计数误差.md 价格频率能算多准.md",
    "fbound": "固定维数的上界与取等条件.md 限制份数的界与取等条件.md",
    "general": "维数限制何时改变最小和.md 限制份数从哪一分开始有影响.md",
    "low": "二至四维的最小和与最优解.md 二至四维的最低预算.md",
    "mid": "五至七维的已知结果.md",
    "seven": "七维的相邻等值点与取等条件.md 七份的同价与取等条件.md",
    "integer": "总和为整数时的极值与整数向量.md 预算是整数时怎样分.md",
    "map3": "",
    "formula": "最小和的统一公式.md 最低预算的统一公式.md",
    "gap": "精确最优解何时不存在.md 预算内会缺分吗.md",
    "rare": "含六个根号5的混合根式与单点平台.md 六个根号5也会不缺分.md",
    "first": "前30个目标的最小和与精确最优解.md 前30分为什么不能更便宜.md",
    "case": "目标值31至36的最小和与全部最优解.md 31至36分的最低预算与全部解.md",
    "pell": "三角数附近的最小和与两类最优解.md 三角数附近的两种最低预算.md",
    "grid": "固定网格上的极值与解数.md 限定每份为某个单位的整数倍.md",
    "count": "给定目标值时的精确最优解数.md 同一分数有几组最优解.md",
    "countall": "由最小和计算精确最优解数.md 从最低预算数出全部解.md",
    "steps": "同一平台内相邻目标的解数降幅.md 少要一分会少掉多少组解.md",
    "stable": "不同平台上重复出现的解数.md 同价段里的解数规律.md",
    "inv": "为什么精确最优解数取不到54.md 为什么没有恰好54组的分数.md",
    "near": "解数为97的两个目标.md 从九十七组看相邻的解数.md",
    "kintro": "至多两种正值时恰有54个精确最优解的目标.md 只用两种大小能否恰好有54组解.md",
    "individual": "平台内解数的逐点估计.md 段内解数的逐分估计.md",
    "record": "相邻目标的解数之比与纪录位置.md 解数怎样变化与纪录落在哪一分.md",
    "peak": "最大解数的对数的三项渐近式.md 最高解数的三项估计.md",
    "space": "解数纪录的出现频率.md 多久刷新一次最高解数.md",
    "shape": "最优解的正坐标值.md 最优解长什么样.md",
    "kinds": "精确最优解的最少正值种数.md 最少需要几种大小.md",
    "minmax": "精确最优解的最大项最小值与统一上界.md 最大的一份最少要多大.md",
    "both": "达到最少例外数所需的最少正值种数.md 想把例外减到最少要几种大小.md",
    "joint": "最大项、正值种数与例外数的联合限制.md 种数和例外项能否同时压低.md",
    "one3": "至多三种正值的解唯一时的总解数.md 只许三种大小恰好剩一组.md",
    "two3": "至多三种正值的解有两个时的最大总解数.md 只许三种大小恰好剩两组.md",
    "three3": "至多三种正值的解有三个时的最少例外数.md 只许三种大小恰好剩三组.md",
    "k3jump": "至多三种正值时相邻目标的解数比.md 三种大小的解数为何隔一分就差几千倍.md",
    "spikes": "至多三种正值时连续三个目标的最少例外数突变.md 相邻三分的例外数能跳多高.md",
    "guide": "最优选择与随机抽样的差异.md 挑一组和随机抽一组有多不同.md",
    "draw": "按目标均匀抽样与按解均匀抽样.md 抽分数和抽分法为什么不同.md",
    "turnover": "解数上限对随机解结构的影响.md 放宽组数上限后抽到的解反而更整齐.md",
    "largest": "随机解与全部解的最大项.md",
    "table": "前381个目标的最小和与精确最优解数.md 前381分逐分查.md",
    "big": "一万亿以内的最小和表与候选修正.md 万亿分表的修正与计算发现.md",
    "rates": "平台数、混合平方类与无精确最优解的目标.md 涨价与混合根号出现多频繁.md",
    "typical": "精确最优解数的极限分布.md 随机一分有多少组最优解.md",
    "phase": "整数平台上两类解的占比.md 两类解差不多多时有多常见.md",
    "crossover": "最少例外数为三与为二的目标数比较.md 三个例外何时超过两个.md",
    "jointTable": "正值种数与例外数同时最小的条件.md 两种简洁要求何时开始冲突.md",
    "r128": "至多三种正值时最少例外数从128降至2.md 三种大小时最少例外数从128降到2.md",
    "th": "最小和的52族公式与平台右端点的全部解.md 为什么这些分法已经足够.md",
    "small": "前381个目标的实数区间证明.md 前381分的全体实数证明.md",
    "mix": "目标值213与381的唯一最优解.md 213分和381分.md",
    "pivot": "五个临界值的下界与全部最优解.md 五个临界预算的证明.md",
    "ld1": "主项为1或2时的最小偏移与取等条件.md 主项为1或2.md",
    "ld2": "主项为根号2时的增量上界与最小偏移.md 主项为根号2.md",
    "ld3": "主项为根号3时的最小偏移.md 主项为根号3.md",
    "ld5": "主项为根号5时各余数类的最小偏移.md 主项为根号5.md",
    "ld6": "主项为根号6或根号7时的增量上界与最小偏移.md 主项为根号6或7.md",
    "types": "平台右端点的全部最优解.md 段末的全部解.md",
    "struct": "从实数最优解到整数分拆.md 实数解如何化为整数分拆.md",
    "injections": "同一平台内解数随步长的变化.md 同价段里哪些步长一定增解.md",
    "halfstep": "整数平台上的解数单调性.md 整数价档为何逐分不降.md",
    "qstrict": "整数平台的计数修正量与两步差分.md 整数预算的计数修正隔两步只持平一次.md",
    "qbridge": "整数平台的计数修正量的唯一重复值.md 整数预算的修正量只有五重复.md",
    "qtotal": "整数平台的计数修正量从下标两百万起严格递增.md 整数预算的计数修正从两百万起逐步增加.md",
    "evenstep": "根号2网格上解数的最后一次下降.md 根号2价档的最后一次下降.md",
    "oddstep": "根号2网格上固定奇分子个数后的解数变化.md 固定奇分子个数后解数怎样变化.md",
    "thirdstep": "根号3网格上解数的两次下降.md 根号3价档只在两处下降.md",
    "fifthstep": "根号5网格上解数的唯一一次下降.md 根号5价档的五列合起来只下降一次.md",
    "sixthstep": "根号6网格上相邻解数相等的唯一情形.md 根号6价档只持平一次.md",
    "sixthaux": "根号6网格的单类配对与移位差分下界.md 根号6价档的单类、配对与移位差分下界.md",
    "sixthprim": "根号6网格上余1或余5的某一类分子至少有13个时的负项总量.md 根号6价档中余1或余5达到13个时的负项总量.md",
    "sixthpair": "根号6网格上两类重数均至少为17时的最大降幅.md 根号6价档里两类都达到17项时的最大跌幅.md",
    "primestep": "根号7网格上解数的严格单调性.md 根号7价档的每一步都增加.md",
    "distinctCounts": "可取解数的稀疏性与精确渐近式.md 可取组数的稀疏性与精确渐近式.md",
    "twice": "恰好出现两次的解数.md 哪些组数恰好出现两次.md",
    "nearproof": "三角数分拆数与下一个可取解数的间距.md 三角数分拆数之后的十二个位置.md",
    "mult": "解数只出现有限次时的次数上界.md 组数只出现有限次时最多几次.md",
    "newmult": "有限出现次数的双对数上界.md",
    "mirror": "两列镜像解数的大小关系.md 两列镜像解数何时分出高下.md",
    "mirrorcheck": "镜像解数的常数核验.md",
    "saddle": "解数的相对误差估计.md",
    "growthSeries": "网格解数的渐近展开与纪录波动.md",
    "curve": "平台内解数的对数凹性与局部凸性.md 解数的增长率为什么会反转.md",
    "qcurve": "整数平台上解数的增长与差分变号.md 增长最快和减速最快的位置.md",
    "parity": "半整数解数奇偶两列的单调性.md 半整数解的奇偶两列怎样比较.md",
    "moments": "合并抽样的总解数与极限分布.md 所有目标的最优解加起来有多少.md",
    "recordlaw": "纪录的平方根尺度、Pell相位与算术损失.md 纪录次数的波动与间隔分布.md",
    "diversity": "随机解中不同正值的个数.md 随机解里有几种大小.md",
    "mode": "随机解的主项重数与例外数.md 随机解有多少个例外项.md",
    "limitshape": "随机解中例外项的排序与权重分布.md 随机解的预算和分差落在哪些项上.md",
    "cap2": "整数平台上最大项为2时的最少例外数.md 整数预算后段的最少例外数.md",
    "dominance": "精确最优解的众数集合与最大重数.md 哪一种大小能出现最多次.md",
    "oneexception": "最少例外数为1的目标值计数.md 只留一个例外的分数有多少.md",
    "twoexceptions": "最少例外数为2的目标值计数.md 只留两个例外的分数有多少.md",
    "exactE": "最少例外数为8的目标值.md 哪些分数必须留下八个例外.md",
    "twolimit": "至多两种正值时最少例外数的极限分布.md 两种大小时例外数的极限分布.md",
    "twosparse": "至多两种正值时例外数上限与覆盖数.md 两种大小时限制例外个数的精确估计.md",
    "threebound": "至多三种正值时例外数上限与覆盖数的增量.md 三种大小且例外个数受限的分数有多少.md",
    "simultaneous": "同时达到最少种数与最少例外数的目标值计数.md 种数与例外数同时最少的目标有多少.md",
    "pareto": "正值种数与例外数的极小点.md 最少种数和最少例外数之间的选择.md",
    "threegrow": "至多三种正值时例外数上限的增长与覆盖率.md 只用三种大小时例外上限能随分数增长多快.md",
    "threeupper": "至多三种正值时最少例外数的中位数与覆盖数.md 三种大小时例外数的中位数和覆盖数.md",
    "threecritical": "至多三种正值时最少例外数的临界分布界.md 三种大小时例外数的临界分布界.md",
    "threerecord": "至多三种正值时最少例外数的极大值.md 三种大小时例外数的极大值.md",
    "exceptionPowers": "至多三种正值时最少例外数上界的指数改进.md 三种大小时怎样降低例外数的幂次.md",
    "joint8": "用至多四种正值达到最少例外数.md 四种大小与八个例外能否同时做到.md",
    "fourtypes": "三种例外值的构造与分母7的覆盖率.md 四个分母共用的三项构造.md",
    "twomany": "至多两种正值时的精确最优解计数.md 两种大小能有几组同价解.md",
    "tworecord": "至多两种正值时的解数纪录与增长率.md 两种大小的解数纪录能有多高.md",
    "threemany": "至多三种正值时的解数及其典型量级.md 三种大小能有几组同价解.md",
    "threemany-detail": "至多三种正值时的解数估计与极限分布.md 三种大小的组数和极限分布.md",
    "k3record": "至多三种正值时的解数纪录与下一目标的解数.md 三种大小的最高解数与下一分.md",
    "k3low": "至多三种正值时解数的逐点平方根下界.md 三种大小时的逐分平方根下界.md",
    "k3upper": "两种非整倍分子的逐点上界.md 两种非整倍分子的逐分上界.md",
    "threemany-sparse": "限制至多三种正值的解数时总解数与最少例外数的上界.md 三种大小时只有固定几组解的目标有多少.md",
    "draw-proof": "两种均匀抽样方式的概率比较.md 两种抽法何时交换优势.md",
    "turnover-proof": "合并抽样时中位数的两次跳变.md 合在一起抽时的两次中位数跳变.md",
    "k3root2": "根号2网格上至多三种正值时的唯一解与分子上界.md 根号2档的唯一解与第二组解.md",
    "k3others": "五个非整数网格上至多三种正值的解有一至三个的条件.md 五种根号价里何时只剩一至三组.md",
    "e_many": "达到最少例外数的精确最优解计数.md 最少例外的解有几组.md",
    "d34": "根号3网格的四项构造与分子种数上界.md 根号3网格的四项构造.md",
    "d3triple": "根号3网格三项构造的平方因子判据.md",
    "threeparts": "根号3网格上三项构造的正根判据.md 根号3网格的三项构造.md",
    "d50four": "根号5网格余0时的四项构造.md 根号5分子余0的四项构造.md",
    "d50obstacle": "根号5网格余0时的三项判据与有限筛法的局限.md 根号5分子余0的三项构造与有限筛法的障碍.md",
    "d514three": "根号5网格余1或4时的三项构造.md 根号5分子余1和4只需三项.md",
    "d523three": "根号5网格余2或3时的三项构造.md 根号5分子余2和3只需三项.md",
    "d603four": "根号6网格余0或3时的四项构造.md 根号6分子余0和3只需四个例外.md",
    "d6tripleF": "根号6网格余0或3时的三项同余判据.md 根号6余0和3的三项同余判据.md",
    "d6triple0": "根号6网格余0时三项构造的显式起点.md 根号6余0的三项构造从哪里开始.md",
    "d6triple": "充分大差值的三项构造与统一起点.md 三项构造的大分差起点可以计算.md",
    "d615four": "根号6网格余1或5时的四项构造.md 根号6分子余1和5的四项构造.md",
    "d624four": "根号6网格余2或4时的四项构造.md 根号6分子余2和4的四项构造.md",
    "d70four": "根号7网格余0时的四项构造.md 根号7分子余0的四项构造.md",
    "d716": "根号7网格余1或6时的四项构造与三项判据.md 根号7余1和6的四项构造与三项进展.md",
    "d725": "根号7网格余2或5时的四项构造与三项判据.md 根号7余2和5的四项构造与三项进展.md",
    "d734four": "根号7网格余3或4时的四项构造.md 根号7分子余3和4的四项构造.md",
    "sevenparts": "四项构造中各分子与均分值的偏差.md 四个例外可以怎样等分.md",
    "d3complete": "根号3网格上的五项构造与有限图.md 根号3网格至多五个例外.md",
    "fiveparts": "根号5网格三项构造的球面表示与有效下界.md 根号5网格的三项估计.md",
    "d5full": "根号5网格余0时的六项构造与双向反射.md 根号5分子余0的全部分差.md",
    "d514history": "根号5网格余1或4时从八项到四项的筛法.md 根号5余1和4从八项到四项的筛法.md",
    "d523history": "根号5网格余2或3时从六项到四项的筛法.md 根号5余2和3从六项到四项的筛法.md",
    "sixparts": "根号6网格的正分子构造.md 根号6网格的三种构造.md",
    "d6complete": "根号6网格余2或4时的八项构造与本原化引理.md 根号6分子余2和4的全部分差.md",
    "d6more": "根号6网格余0或3时的六项构造与本原性.md 根号6分子余0和3的全部分差.md",
    "d6odd": "根号6网格余1或5时的七项构造.md 根号6分子余1和5的全部分差.md",
    "d7full": "根号7网格余0时的七项构造与周期核验.md 根号7分子余0的全部分差.md",
    "d7more": "根号7网格余1或6时的六项构造.md 根号7分子余1和6的全部分差.md",
    "d725six": "根号7网格余2或5时的六项构造.md 根号7分子余2和5的全部分差.md",
    "d734": "根号7网格余3或4时的七项构造与两步变换的换序.md 根号7分子余3和4的全部分差.md",
    "lab": "复算与维护.md",
    "history": "历史数据.md"
}

# Historical report numbers stay fixed. Each report links to a primary article.
# Map bookmarks predating mergers to sections, retaining the old subsection numbers.
MERGED = {
    "d5more": ("d514history", 1), "d5six": ("d514history", 2), "d514four": ("d514history", 3),
    "d523": ("d523history", 1), "d5four": ("d523history", 2), "d523four": ("d523history", 3),
    "sixthcalc": ("sixthstep", 6), "seventhcalc": ("primestep", 7),
    "invproof": ("distinctCounts", 1), "invsharp": ("distinctCounts", 2),
    "correction": ("growthSeries", 1), "twicesaddle": ("growthSeries", 2),
    "threerecordpowers": ("exceptionPowers", 1), "k3thin": ("exceptionPowers", 2),
    "d716four": ("d716", 1), "d716three": ("d716", 2),
    "d725four": ("d725", 1), "d725aux": ("d725", 2), "d725more": ("d725", 3),
}

REPORTS = [
    ("Overview and archive notes", "read", [1, 2, 3]),
    ("Integer demands, optimization on a fixed graph and radical coefficients", "method", [21, 59, 87, 143]),
    ("Fractional matchings and graph classification", "method", [57]),
    ("General bounds, fixed-dimension asymptotics and near equality", "bound", [44, 47, 88]),
    ("Two equal groups in even dimension, lower bounds and plateaus", "fbound", [20, 89]),
    ("Sharp error bounds in dimension four", "fbound", [26]),
    ("Errors for a construction and sums at adjacent targets", "big", [60, 64, 65]),
    ("The effect of removing one dimension", "general", [121]),
    ("Jumps in the minimum sum and existence of exact optimizers", "general", [41, 49, 50, 51, 52, 54, 55, 130, 131]),
    ("Residue tests after changing a few coordinates in dimensions including six and eight", "general", [42, 43, 48, 53, 56]),
    ("Formulas and checks in dimensions two and three", "low", [22, 142]),
    ("Four-dimensional formulas, optimizer counts and early enumeration", "low", [23, 24, 25, 94, 95, 96, 97, 98]),
    ("General constructions and limitations in dimension five", "mid", [27, 28, 29, 30, 31, 32, 101, 118]),
    ("The 45 nontrivial plateaus in dimension five and proofs at key targets", "mid", [99, 100, 102, 103, 104, 105, 106, 107, 108, 109, 110, 111, 112, 113, 114, 115, 116, 117, 119, 120]),
    ("Small targets and three-target plateaus in dimension six", "mid", [33, 122]),
    ("Early conjectures and computations for targets congruent to 2 modulo 3 in dimension seven", "seven", [34, 35, 36, 37, 38, 39, 40]),
    ("Fixed integer sums, early enumeration in dimension nine and grouping methods", "integer", [45, 46, 123, 124, 125, 126, 127, 128, 129]),
    ("Structure of optimizers under additional constraints", "shape", [13, 18]),
    ("Extrema and counts on a lattice from one square class", "grid", [12, 90, 155]),
    ("Constructions and comparisons using several square classes", "shape", [15, 62, 63, 148]),
    ("Attainable values under a sum bound and the value one below the maximum", "gap", [19, 58, 61, 69, 81, 85, 86, 91, 144, 145, 146, 147]),
    ("Changing a few coordinates and the minimum sum at M=58,324", "gap", [66, 67, 68, 70, 71, 72, 73, 74, 75, 76, 77, 78, 79, 80, 82, 83, 84]),
    ("Vectors, lattice refinements and splitting for the first 100 targets", "table", [151, 152, 153, 154]),
    ("Versions of the large table, candidate ranges and corrections", "big", [5, 6, 7, 8, 9, 10, 11, 14]),
    ("Search ranges for optimizers and differences of consecutive minimum sums", "big", [16, 92, 93, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 149, 156]),
    ("Earlier tools and verification procedures", "lab", [4, 17, 150]),
]


def archive():
    entries = json.loads((DOCS / "report-index.json").read_text("utf8"))["entries"]
    mapping = {}
    for group, (subject, page, ids) in enumerate(REPORTS):
        for n in ids:
            require(n not in mapping, ("duplicate historical report", n))
            mapping[n] = group
    require(sorted(mapping) == list(range(1, len(entries)+1)), "invalid historical report numbers")
    return [[mapping[i], x["status"], x["path"], x["core_proposition_scope"]]
            for i, x in enumerate(entries, 1)]


def publication_files():
    """Include the research, reader and code. Omit archives, experiments, private settings and build caches."""
    yield from (p for _, _, p in PAGES)
    # The shifted problem has its own index, proof dependencies and offline book.
    for name in ("README.md", "results.md", "proofs.md", "reproduce.md",
                 "reader.html", "reader/build.py", "reader/book.html"):
        yield f"{SHIFTED}/{name}"
    for section in ("forward", "inverse"):
        for path in sorted((ROOT / SHIFTED / section).rglob("*")):
            if path.is_file() and path.suffix in {".md", ".py", ".cs"}:
                yield path.relative_to(ROOT).as_posix()
    for name in ("orders.py", "triple.py", "verify.py", "reader.html", "reader/app.js",
                 "reader/book.html", "reader/browser_check.py", "reader/build.py",
                 "reader/calculator.js", "reader/check.py"):
        yield f"{HIGHER}/{name}"
    for path in sorted((ROOT / HIGHER).rglob("*.md")):
        yield path.relative_to(ROOT).as_posix()
    yield from (
        ".gitignore", GITHUB_INTRO, TARGET.name, "floor-product-sums.pdf", "lab/.gitignore", "lab/pyproject.toml",
        "lab/docs/build_reader.py", "lab/docs/reader.html", "lab/docs/handbook.tex",
        "lab/docs/report-index.json", "lab/math_ai/aliases.json", "lab/math_ai/source_map.json",
    )
    for folder, suffixes in (
        ("math_ai", {".py"}), ("tests", {".py", ".json"}),
        ("native", {".py", ".cpp", ".hpp", ".cs", ".rs", ".toml", ".lock"}),
    ):
        for path in sorted((LAB / folder).rglob("*")):
            rel = path.relative_to(ROOT)
            if not any(s.startswith(".") or s in {"target", "__pycache__", "build", "runs"}
                       for s in rel.parts) and path.is_file() and path.suffix in suffixes:
                yield rel.as_posix()


def valid_route(route, sections):
    if route in ("", "home", "goals", "goals/open", "archive", "compare", "compare/lead",
                 "compare/drops"):
        return True
    if re.fullmatch(r"score/[0-9]{1,100}(/more)?", route):
        return True
    if match := re.fullmatch(r"inverse/([0-9]{1,5})", route):
        return int(match[1]) <= MAX_GROUPS
    if match := re.fullmatch(r"page/([\w-]+)(?:/s([1-9][0-9]*))?", route):
        return match[1] in sections and int(match[2] or 0) <= sections[match[1]]
    return False


def article_suffix(path, fragment):
    """Resolve a level-two heading, including GitHub slugs such as '2-first-example'."""
    if not fragment:
        return ""
    headings = re.findall(r"^## (.+)$", path.read_text("utf8"), re.M)
    anchors = [s.lower().replace(" ", "-") for s in headings]
    if fragment not in anchors:
        anchors = [re.sub(r"^(\d+)\.-", r"\1-", s) for s in anchors]
    require(anchors.count(fragment) == 1, ("section does not exist or is ambiguous", path.name, fragment))
    return f"/s{anchors.index(fragment)+1}"


def check_examples(path, body):
    """Compile complete Python examples. Never run commands or examples from the text."""
    blocks = fragments = 0
    fence = None
    for line_no, line in enumerate(body.splitlines(), 1):
        if fence is None:
            if marker := re.match(r"^ {0,3}([~]{3,}|[`]{3,})(.*)$", line):
                fence, lang = marker[1], marker[2].strip()
                code, start = [], line_no
        elif line.strip().startswith(fence) and not line.strip().strip(fence[0]):
            if lang in ("python", "py", "{.python}"):
                try:
                    compile("\n".join(code), "<example>", "exec", dont_inherit=True)
                except SyntaxError as error:
                    raise ValueError(
                        f"{path}, line {start + (error.lineno or 1)}. Python syntax error. {error.msg}"
                    ) from error
                blocks += 1
            elif lang == "{.python .fragment}":
                fragments += 1
            fence = None
        else:
            code.append(line)
    require(fence is None, (path, "missing closing code fence"))
    return blocks, fragments


def check_sources():
    """Check the contents, links, routes, results and archive boundaries using only the standard library."""
    listed = {p for _, _, p in PAGES}
    actual = {p.relative_to(ROOT).as_posix()
              for pattern in ("*.md", "0[1-4]-*/**/*.md", "lab/*.md") for p in ROOT.glob(pattern)}
    require(listed == actual, ("update PAGES to match the articles", sorted(actual - listed), sorted(listed - actual)))
    require(len(listed) == len({k for k, _, _ in PAGES}) == len(PAGES), "duplicate article path or page ID")
    files = sorted(publication_files())
    require(len(files) == len(set(files)), "duplicate file in package")
    available = {TARGET.name}
    for name in files:
        path = ROOT / name
        require(path.resolve().is_relative_to(ROOT) and not path.is_symlink(), ("file outside the project", name))
        require(path == TARGET or path.is_file(), ("missing file", name))
        available.add(name)
        available.update(p.as_posix() for p in Path(name).parents)
    sources = {p: (ROOT / p).read_text("utf8") for p in listed}
    sections = {k: len(re.findall("^## ", sources[p], re.M)) for k, _, p in PAGES}
    require(set(LEGACY_TITLES) <= sections.keys(), "unknown page ID in legacy names")
    for old, (key, number) in MERGED.items():
        require(old not in sections and 0 < number <= sections.get(key, 0),
                ("bookmark points outside its merged article", old, key, number))
    # Check the short introduction separately so it cannot hide an orphan in the main guide.
    sources[GITHUB_INTRO] = (ROOT / GITHUB_INTRO).read_text("utf8")
    references = {name: set() for name in sources}
    states, total, intro_links = Counter(), 0, 0
    blocks = fragments = 0
    for p, body in sources.items():
        require(body.startswith("# "), ("missing level-one heading", p))
        complete, snippets = check_examples(p, body)
        blocks += complete
        fragments += snippets
        for line_no, line in enumerate(body.splitlines(), 1):
            # A formula can contain ](1-x). Require angle brackets or a recognizable path.
            for match in re.finditer(r"\]\((?:<([^>\n]+)>|([^\s<>()]+))\)", line):
                link = match[1] or match[2]
                if link.startswith(("https://", "http://", "mailto:")):
                    continue
                if not match[1] and not any(c in link for c in "/.#"):
                    continue
                href, _, anchor = unquote(link).partition("#")
                dest = posixpath.normpath(posixpath.join(posixpath.dirname(p), href)) if href else p
                require(dest in available, (p, line_no, "broken or unpackaged link", link))
                if dest == TARGET.name:
                    require(valid_route(anchor, sections), (p, line_no, "invalid reader route", link))
                if dest in sources:
                    article_suffix(ROOT / dest, anchor)
                    if dest in listed:
                        references[p].add(dest)
                if p == GITHUB_INTRO:
                    intro_links += 1
                else:
                    total += 1
            if p == "conjectures-and-results.md" and line.startswith("| "):
                columns = re.split(r"(?<!\\)\s+\|\s+", line.strip("| "))
                if columns[0] != "Status":
                    require(len(columns) == 5 and columns[0] in STATES,
                            (p, line_no, "expected five fields and a recognized status in the results table"))
                    states[columns[0]] += 1
    visited, todo = set(), ["README.md"]
    while todo:
        p = todo.pop()
        if p not in visited:
            visited.add(p)
            todo.extend(references[p] - visited)
    require(visited == listed, ("unreachable from the main guide", sorted(listed - visited)))
    require("README.md" in references[GITHUB_INTRO], "the GitHub introduction must link to the full guide")
    catalog = json.loads((DOCS / "report-index.json").read_text("utf8"))
    titles = {t["id"]: t["title"] for t in catalog["topics"]}
    for entry in catalog["entries"]:
        require(entry["topic"] == titles.get(entry["topic_id"]), ("historical topic title mismatch", entry["path"]))
    for topic in catalog["topics"]:
        require(posixpath.normpath("lab/" + topic["document"]) in listed, ("broken historical topic link", topic))
    require(all(page in sections for _, page, _ in REPORTS), "historical category points to an unknown article")
    subprocess.run([sys.executable, "-B", "-X", "utf8", str(ROOT / SHIFTED / "reader/build.py"),
                    "--check"], check=True)
    subprocess.run([sys.executable, "-B", "-X", "utf8", str(ROOT / HIGHER / "reader/build.py"),
                    "--sources"], check=True)
    print(f"All {len(listed)} articles reachable from the main guide. Checked {total:,} local links and {len(archive())} historical summaries.")
    print(f"Checked {intro_links} additional local links in the short GitHub introduction.")
    print(f"Checked syntax in {blocks} complete Python examples. Found {fragments} fragments. No code executed.")
    print(f"Results table, {states.total()} entries. " + ", ".join(f"{k} {states[k]}" for k in STATES))
    return files


def source_digest(files):
    """Check that the reader matches its sources and template, ignoring platform line endings."""
    digest = hashlib.sha256()
    for name in files:
        # The companion book checks its own digest. Its pages open in a separate book.
        if name.startswith((SHIFTED + "/", HIGHER + "/")):
            continue
        if name != TARGET.name and name.endswith((".md", ".py", ".json", ".html", ".cs")):
            digest.update(name.encode() + b"\0")
            digest.update((ROOT / name).read_bytes().replace(b"\r\n", b"\n") + b"\0")
    return digest.hexdigest()


def pack(files, digest):
    require(TARGET.is_file() and digest in TARGET.read_text("utf8")[:1024],
            "The text or code has changed. Rebuild the reader with build_reader.py first.")
    BUNDLE.parent.mkdir(exist_ok=True)
    require(BUNDLE.parent.resolve() == BUNDLE.parent, "the output directory cannot be an external link")
    pending = BUNDLE.with_suffix(".zip.new")
    with ZipFile(pending, "x", ZIP_DEFLATED, compresslevel=7) as z:
        for name in files:
            z.write(ROOT / name, "floor-product-sums/" + name)
    with ZipFile(pending) as z:
        require(len(z.infolist()) == len(files), "unexpected number of files in package")
        for name in files:
            require(z.read("floor-product-sums/" + name) == (ROOT / name).read_bytes(),
                    ("package mismatch or a file changed during packaging", name))
    require(source_digest(files) == digest, "source changed during packaging, please rebuild")
    pending.replace(BUNDLE)
    print(f"Created {BUNDLE.name} with {len(files)} files, {BUNDLE.stat().st_size:,} bytes.")


def pandoc_markdown(text):
    """Translate GitHub's protected math delimiters for Pandoc's Markdown reader."""
    def convert(match):
        # GitHub only recognizes inline math inside a list item.
        if match["display"] is not None:
            return match["pad"] + "$$" + match["display"] + "$$"
        if match["inline"] is not None:
            return "$" + match["inline"] + "$"
        if match["language"].strip() != "math":
            return match[0]
        indent = match["indent"]
        return indent + "$$\n" + match["body"] + indent + "$$"

    # Match other fences in full so their code examples remain untouched.
    return re.sub(
        r"(?ms)^(?P<indent> {0,3})(?P<fence>`{3,}|~{3,})(?P<language>[^\n]*)\n"
        r"(?P<body>.*?)^(?P=indent)(?P=fence)[ \t]*$"
        r"|^(?P<pad> {2,3})\$`\\displaystyle (?P<display>[^`\n]+)`\$$"
        r"|\$`(?P<inline>[^`\n]+)`\$",
        convert, text,
    )


def render(path, by_path, pandoc):
    """Pandoc emits native MathML. All links within the book stay in the same page."""
    from urllib.parse import quote, unquote

    result = subprocess.run(
        [pandoc, "--from=markdown+tex_math_dollars+pipe_tables-smart-raw_html",
         "--to=html5", "--mathml", "--wrap=none", "--syntax-highlighting=none"],
        input=pandoc_markdown(path.read_text("utf8")).encode("utf8"), capture_output=True, check=True,
    )
    warnings = result.stderr.decode("utf8", errors="replace").strip()
    if warnings:
        print(path.name, warnings[:600])
    body = result.stdout.decode("utf8").replace("\r\n", "\n")
    require('class="math inline"' not in body and 'class="math display"' not in body,
            ("unrendered formula", path))
    # A stray dollar sign can make Pandoc silently drop inline TeX such as \frac.
    prose = re.sub(r"<(code|pre|math)\b[^>]*>.*?</\1>", "", body, flags=re.S)
    prose = re.sub(r"<[^>]+>", "", prose)
    require(not re.search(r"\$[^$\n]*\$", prose), ("unconverted dollar-delimited math in the text", path))
    require("<script" not in body.lower(), path)

    def local(match):
        if match[1].startswith(("https://", "http://")):
            return 'target="_blank" rel="noopener noreferrer" ' + match[0]
        dest, marker, fragment = unquote(match[1]).partition("#")
        if not dest:
            if fragment:
                return 'href="#page/' + by_path[path.resolve()] + article_suffix(path, fragment) + '"'
            return match[0]
        target = (path.parent/dest).resolve()
        require(target.is_relative_to(ROOT) and (target == TARGET or target.exists()), (path, dest))
        if target in by_path:
            return 'href="#page/' + by_path[target] + article_suffix(target, fragment) + '"'
        if target == TARGET:
            return 'href="#' + (fragment or "home") + '"'
        url = quote(target.relative_to(ROOT).as_posix()) + marker + quote(fragment)
        return 'target="_blank" rel="noopener" href="' + url + '"'

    return re.sub(r'href="([^"]+)"', local, body)


def encode(data):
    return json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("<", r"\u003c")


def compute_tables(full_proof):
    print("Checking vectors and counts.", flush=True)
    layers = coefficients()
    scores = small_table(full_proof)
    print("Computing count frequencies through M≤10¹².", flush=True)
    answers = catalogue(layers)
    observed = frequencies(10**12, layers)
    require(observed.keys() == answers.keys(), "statistics through 10¹² disagree with first occurrences")
    require(all(a.recurring or len(a.targets) == observed[r] for r,a in answers.items()),
            "mismatch in counts of finite multiplicity")
    require(all(count(m) == r for r, a in answers.items() for m in a.targets),
            "inverse results disagree with individual targets")
    inverse = {r:[a.recurring, a.targets, a.pattern, a.rate, observed[r]]
               for r, a in answers.items()}
    print("Checking the distributions under both sampling schemes.", flush=True)
    raw = sampler_histograms((43,1000,10000,19672,100000,1000000), by_class=True)
    draws = {x: [r[:4] for r in raw[x]] for x in (1000,10000,100000,1000000)}
    for limit, rows in draws.items():
        require(sum(t for _, t, _, _ in rows) == limit, ("sample does not cover all targets", limit))
    large = draws[10**6]
    require([row[:2] for row in large[:4]] == [[0,25],[1,9346],[2,14074],[3,12251]],
            "plateau counts disagree with the first three classifications")
    require(sum(k*t for k,t,_,_ in large) == 185142154
            and sum(p for _,_,_,p in large) == 1282606
            and sum(y for _,_,y,_ in large) == 635514, "inconsistent totals for target sampling")
    print("Checking pooled weights and three medians.", flush=True)
    pools = pooled_medians(scores,raw)
    require([r[7:] for r in pools[43][:2]] == [[4,1],[3,1]], "medians for M≤43")
    require([(sum(r[1:5]),r[6]) for r in pools[19672] if r[0] in (67,68)] ==
            [(327156,12),(329808,11)], "medians for M≤19,672")
    require(pools[10**6][-1] == [2018,166382084,17399889,1359089,1092,417,95,25,1],
            "medians for M≤10⁶")
    return dict(scores=scores, draws=draws, pools=pools, inverse=inverse, groupLimit=MAX_GROUPS,
                families=[[f.a, f.b, f.c, f.main, f.tail] for f in P.FAMILIES],
                layers=layers, half=half_counts())


def table_inputs(files):
    # Changes to articles, the template or the historical index alone allow reuse of verified tables.
    from inspect import getsource
    modules = [p for p in files if p.startswith("lab/math_ai/") or (p.startswith("lab/") and p.endswith(".cs"))]
    digest = hashlib.sha256(source_digest(modules).encode())
    for func in (score_rows, small_table, half_counts, coefficients, compute_tables):
        digest.update(getsource(func).encode())
    return digest.hexdigest()


def cached_tables(table_id):
    if TARGET.is_file():
        try:
            raw = TARGET.read_text("utf8").split('id="book">', 1)[1].split("</script>", 1)[0]
            old = json.loads(raw)
            keys = ("scores", "draws", "pools", "inverse", "groupLimit", "families", "layers", "half")
            tables = {k: old[k] for k in keys}
            identity = hashlib.sha256(encode(tables).encode()).hexdigest()
            if old["tableInputs"] == table_id and old["tableDigest"] == identity:
                print("Numerical sources and table data verified. Reusing existing tables.")
                return tables
        except (IndexError, KeyError, ValueError, TypeError):
            pass
    print("No compatible tables found. Recomputing.")
    return None


def navigation_title(path):
    """Take the plain-text title from the first line. PAGES supplies paths and stable IDs separately."""
    heading = (ROOT / path).read_text("utf8").splitlines()[0].removeprefix("# ").strip()
    symbols = {r"\sqrt": "√", r"\le": "≤", r"\ge": "≥", r"\Phi": "Φ",
               r"\mu": "μ", r"\,": " ", "_3": "₃", "_2": "₂", "_7": "₇"}

    def readable(match):
        value = match[1]
        for tex, symbol in symbols.items():
            value = value.replace(tex, symbol)
        return value

    title = re.sub(r"\$([^$]+)\$", readable, heading)
    require(title and not any(s in title for s in ("\\", "$", "{", "}")),
            ("unconverted mathematics in navigation title", path, title))
    return title


def build(refresh=False, pandoc=None, full_proof=False, text_only=False):
    require(ws.project_root().resolve() == LAB, "use the lab directory in this project")
    files = check_sources()
    digest = source_digest(files)
    if pandoc is None:
        pandoc = shutil.which("pandoc")
    if not pandoc:
        try:
            from pypandoc import get_pandoc_path
            pandoc = get_pandoc_path()
        except (ImportError, OSError):
            raise SystemExit("Rebuilding the text requires Pandoc. The pypandoc-binary package includes it.")
    if refresh:
        from math_ai.frontier.compare_unrestricted import main
        main()
    if full_proof:
        critical()
    by_path = {(ROOT / p).resolve(): k for k, _, p in PAGES}
    names = {"read": "Introduction", "map3": "Unrestricted dimension", "audit": "Guide to the proofs", "lab": "Reproducing the results"}
    pages = [[k, kind, names.get(k) or navigation_title(p), p, render(ROOT / p, by_path, pandoc)]
             for k, kind, p in PAGES]
    progress = next(entry[4] for entry in pages if entry[0] == "progress")
    rows = re.findall(r"<tr\b[^>]*>(.*?)</tr>", progress, re.S)
    require(all(len(re.findall(r"<td\b", row)) == 5 for row in rows if "<td" in row),
            "unexpected column count after rendering the results table")
    require(sum("<td" in row for row in rows) == sum(
        line.startswith("| ") and not line.startswith("| Status ") for line in
        (ROOT / "conjectures-and-results.md").read_text("utf8").splitlines()), "missing entries in the results table")
    table_id = table_inputs(files)
    tables = cached_tables(table_id) if text_only else None
    if tables is None:
        tables = compute_tables(full_proof)
    data = dict(pages=pages, states=STATES, merged=MERGED, archive=archive(), **tables,
                legacyTitles=LEGACY_TITLES,
                tableInputs=table_id, tableDigest=hashlib.sha256(encode(tables).encode()).hexdigest(),
                topics=[[t, k] for t, k, _ in REPORTS])
    source = (DOCS / "reader.html").read_text("utf8")
    require(source_digest(files) == digest, "sources changed during the build, please run again")
    html = source.replace("@@DIGEST@@", digest).replace("@@BOOK@@", encode(data))
    require(digest in html[:1024], "missing source checksum")
    require("@@ATLAS@@" not in html and "@@BOOK@@" not in html, "missing embedded data")
    require(len(pages) == len(PAGES) and html.count('id="book"') == 1, "incomplete contents or tables")
    # Check the embedded script before release. Reading the result requires no Node.js installation.
    if node := shutil.which("node"):
        script = html.rsplit("<script>", 1)[1].split("</script>", 1)[0]
        subprocess.run([node, "--check", "-"], input=script.encode("utf8"), check=True)
    else:
        print("Node.js unavailable. Skipped embedded script syntax check.")
    pending = TARGET.with_suffix(".html.new")
    with pending.open("x", encoding="utf8", newline="\n") as f:
        f.write(html)
    pending.replace(TARGET)
    math_count = sum(body.count('<math ') for *_, body in pages)
    print(f"{len(pages)} articles, {len(data['archive'])} historical reports, 1,454 exact optimizers for the first 381 targets, "
          f"{math_count:,} formulas, {TARGET.stat().st_size:,} bytes.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Rebuild the offline reader from the articles and research data")
    parser.add_argument("--full", action="store_true", help="check the historical table through 10¹² again")
    parser.add_argument("--pandoc", help="path to the Pandoc executable")
    parser.add_argument("--proof", action="store_true", help="repeat the real-variable checks for the first 381 targets and five critical sums")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check", action="store_true", help="check articles, links and results without Pandoc")
    modes.add_argument("--pack", action="store_true", help="package the reader, articles and reproduction code in the local release directory")
    modes.add_argument("--text", action="store_true", help="rebuild the text and recompute tables only if data or numerical code changed")
    args = parser.parse_args()
    if args.text and (args.full or args.proof):
        parser.error("--text cannot be combined with --proof or --full")
    if args.check or args.pack:
        if args.full or args.proof or args.pandoc:
            parser.error("run source checks, packaging and rebuilding separately")
        files = check_sources()
        digest = source_digest(files)
        if args.pack:
            pack(files, digest)
        else:
            current = TARGET.exists() and digest in TARGET.read_text("utf8")[:1024]
            print("The reader is up to date." if current else "The reader needs rebuilding.")
    else:
        build(args.full, args.pandoc, args.proof, args.text)
