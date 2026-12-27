"""Audit recurrent mixed-family platforms and their fixed-cost holes.

This script deliberately separates three evidence levels:

* exact visibility against the six homogeneous-plus-tail backbones;
* visibility in the recorded cost-3000 candidate union;
* visibility in the compact candidate frontier, which stops at M=10^6.

It also derives the limiting density of the A6 visibility sequence from its
five Beatty-window conditions and records the two most conspicuous Pell return
times.  None of the finite candidate envelopes is advertised as global
optimality for the original real-variable problem.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
import re
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, getcontext
from pathlib import Path

from math_ai.patterns.io import iter_csv_rows

getcontext().prec = 120
DS = (1, 3, 5, 6, 7)
SQRT2 = Decimal(2).sqrt()
SQRT5 = Decimal(5).sqrt()
TIE = Decimal("1e-70")


@dataclass(frozen=True, slots=True)
class Candidate:
    cost: Decimal
    score: int
    family: str
    parameters: str
    source: str


@dataclass(frozen=True, slots=True)
class Platform:
    start: int
    end: int
    score: int
    cost: Decimal
    families: tuple[str, ...]
    parameters: tuple[str, ...]
    sources: tuple[str, ...]


def rational_sqrt_cost(text: str) -> Decimal:
    numerator, denominator = text.split("/")
    return Decimal(int(numerator)) / Decimal(int(denominator)).sqrt()


def load_rich_candidates(base: Path, t_max: Decimal) -> list[Candidate]:
    rows: list[Candidate] = []
    backbone = base / "backbone_stream_t100k_events.csv"
    for row in iter_csv_rows(
        backbone, required_fields=("cost_squared", "score", "d", "parameters")
    ):
        cost = rational_sqrt_cost(row["cost_squared"])
        if cost > t_max:
            break
        rows.append(
            Candidate(
                cost,
                int(row["score"]),
                "backbone_d" + row["d"],
                row["parameters"],
                backbone.name,
            )
        )

    defect = base / "defect_tail_t3000.csv"
    for row in iter_csv_rows(defect, required_fields=("cost", "score", "family", "parameters")):
        cost = Decimal(row["cost"])
        if cost <= t_max:
            rows.append(
                Candidate(
                    cost,
                    int(row["score"]),
                    row["family"],
                    row["parameters"],
                    defect.name,
                )
            )

    mixed = base / "mixed_family_t3000.csv"
    for row in iter_csv_rows(mixed, required_fields=("cost", "score", "family", "parameters")):
        cost = Decimal(row["cost"])
        if cost <= t_max:
            rows.append(
                Candidate(
                    cost,
                    int(row["score"]),
                    row["family"],
                    row["parameters"],
                    mixed.name,
                )
            )
    return rows


def record_envelope(candidates: list[Candidate]) -> list[Platform]:
    ordered = sorted(candidates, key=lambda row: (row.cost, -row.score, row.family))
    result: list[Platform] = []
    best = 0
    index = 0
    while index < len(ordered):
        anchor = ordered[index].cost
        tied: list[Candidate] = []
        while index < len(ordered) and abs(ordered[index].cost - anchor) <= TIE:
            tied.append(ordered[index])
            index += 1
        group_score = max(row.score for row in tied)
        if group_score <= best:
            continue
        winners = [row for row in tied if row.score == group_score]
        result.append(
            Platform(
                best + 1,
                group_score,
                group_score,
                min(row.cost for row in winners),
                tuple(sorted({row.family for row in winners})),
                tuple(sorted({row.parameters for row in winners})),
                tuple(sorted({row.source for row in winners})),
            )
        )
        best = group_score
    return result


def a6_s_from_expression(expression: str) -> int | None:
    for pattern in (
        r"6\*sqrt\(5\)\+(\d+)\*sqrt\(2\)",
        r"\((\d+)\)\*sqrt\(2\)\+6\*sqrt\(5\)",
    ):
        match = re.fullmatch(pattern, expression)
        if match:
            return int(match.group(1))
    return None


def load_compact_a6(path: Path) -> dict[int, dict[str, str]]:
    result: dict[int, dict[str, str]] = {}
    for row in iter_csv_rows(path, required_fields=("cost_expression",)):
        s = a6_s_from_expression(row["cost_expression"])
        if s is not None:
            result[s] = row
    return result


def thresholds() -> dict[int, Decimal]:
    # If theta_d={s*sqrt(2d)+6sqrt(5d)}, the coefficient of s in
    # H_d-S_A6 is sqrt(2/d)*(tau_d-theta_d).
    return {
        d: Decimal(6) * Decimal(5 * d).sqrt()
        - Decimal(17) * (Decimal(d) / Decimal(2)).sqrt()
        - Decimal(d) / Decimal(2)
        for d in DS
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    root = Path("research")
    parser.add_argument("--hits", type=Path, default=root / "patterns" / "mixed_r6_s1m.csv")
    parser.add_argument(
        "--compact",
        type=Path,
        default=root
        / "frontier"
        / "merged_m100000000"
        / "final_compact"
        / "stats"
        / "platform_catalog.csv",
    )
    parser.add_argument("--t-max", type=Decimal, default=Decimal(3000))
    parser.add_argument("--out", type=Path, default=root / "patterns" / "a6_visibility_s1m.csv")
    args = parser.parse_args()
    if args.t_max < 0 or args.t_max > Decimal(3000):
        raise SystemExit("the cached parametric and mixed event tables cover costs 0 through 3000")

    hit_rows = list(
        iter_csv_rows(
            args.hits,
            required_fields=("s", "score", "cost"),
        )
    )
    hit_s = [int(row["s"]) for row in hit_rows]
    hit_set = set(hit_s)
    if len(hit_s) != 1568 or hit_s[-1] != 1_000_000:
        raise AssertionError("unexpected A6 six-backbone checkpoint")

    compact = load_compact_a6(args.compact)
    rich = record_envelope(load_rich_candidates(args.out.parent, args.t_max))
    rich_a6: dict[int, Platform] = {}
    for platform in rich:
        for parameters in platform.parameters:
            match = re.fullmatch(r"r=6,s=(\d+),tail=0", parameters)
            if match and "sqrt5_sqrt2" in platform.families:
                rich_a6[int(match.group(1))] = platform

    tau = thresholds()
    density = Decimal(1)
    for value in tau.values():
        density *= Decimal(1) - value

    checkpoints = (1_000, 10_000, 100_000, 1_000_000)
    counts = {str(n): sum(s <= n for s in hit_s) for n in checkpoints}
    gaps = [right - left for left, right in zip(hit_s, hit_s[1:])]
    common_gaps = Counter(gaps).most_common(30)

    fields = list(hit_rows[0]) + (
        ["compact_status", "compact_range_start", "compact_range_end"]
        + ["rich_t3000_status", "rich_range_start", "rich_range_end"]
    )
    output: list[dict[str, object]] = []
    for row in hit_rows:
        s = int(row["s"])
        item: dict[str, object] = dict(row)
        compact_row = compact.get(s)
        if compact_row:
            item.update(
                {
                    "compact_status": "visible_in_M_le_1e8_candidate_frontier",
                    "compact_range_start": compact_row["range_start"],
                    "compact_range_end": compact_row["range_end"],
                }
            )
        else:
            item.update(
                {
                    "compact_status": (
                        "outside_M_le_1e8"
                        if int(row["score"]) > 100_000_000
                        else "not_visible_in_compact_frontier"
                    ),
                    "compact_range_start": "",
                    "compact_range_end": "",
                }
            )
        rich_row = rich_a6.get(s)
        if rich_row:
            item.update(
                {
                    "rich_t3000_status": "visible_in_recorded_t3000_union",
                    "rich_range_start": rich_row.start,
                    "rich_range_end": rich_row.end,
                }
            )
        else:
            item.update(
                {
                    "rich_t3000_status": (
                        "outside_cost_3000"
                        if Decimal(row["cost"]) > args.t_max
                        else "not_visible_in_recorded_t3000_union"
                    ),
                    "rich_range_start": "",
                    "rich_range_end": "",
                }
            )
        output.append(item)

    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(output)

    summary = {
        "sequence_scope": "A6(s) exact visibility against d in {1,2,3,5,6,7}",
        "s_max": hit_s[-1],
        "hit_count": len(hit_s),
        "first_50_hits": hit_s[:50],
        "checkpoint_counts": counts,
        "checkpoint_densities": {
            str(n): str(Decimal(counts[str(n)]) / Decimal(n)) for n in checkpoints
        },
        "beatty_window_thresholds": {str(d): str(tau[d]) for d in DS},
        "asymptotic_density": str(density),
        "asymptotic_count_at_1m": str(density * Decimal(1_000_000)),
        "density_derivation": (
            "theta_d={s sqrt(2d)+6 sqrt(5d)}; away from O(1/s) boundaries, "
            "A6 beats backbone d iff theta_d>tau_d. The five square-root "
            "frequencies are rationally independent, so Kronecker-Weyl gives "
            "density product_d(1-tau_d)."
        ),
        "most_common_successive_gaps": common_gaps,
        "pell_returns": [
            {
                "gap": 29,
                "identity": "41^2-2*29^2=-1",
                "occurrences_as_successive_gap": gaps.count(29),
            },
            {
                "gap": 198,
                "identity": "485^2-6*198^2=1",
                "occurrences_as_successive_gap": gaps.count(198),
            },
            {
                "gap": 227,
                "identity": "227=198+29",
                "occurrences_as_successive_gap": gaps.count(227),
            },
        ],
        "compact_A6": {
            str(s): {
                "range": [int(row["range_start"]), int(row["range_end"])],
                "score": int(row["candidate_score"]),
            }
            for s, row in compact.items()
        },
        "rich_t3000_A6": {
            str(s): {
                "range": [row.start, row.end],
                "score": row.score,
                "cost": str(row.cost),
            }
            for s, row in sorted(rich_a6.items())
        },
        "a6_s2075": {
            "score": 2075 * 2075 + 17 * 2075 + 75,
            "fixed_grid_missing_score": 2075 * 2075 + 17 * 2075 + 74,
            "recorded_union_platform": (
                [rich_a6[2075].start, rich_a6[2075].end] if 2075 in rich_a6 else None
            ),
            "interpretation": (
                "A length-two candidate platform in the recorded t<=3000 union; "
                "the fixed two-grid theorem excludes its lower score, but neither "
                "statement proves global optimality over all real constructions."
            ),
        },
        "warnings": [
            "The six-backbone sequence is exact only inside that family comparison.",
            "The t<=3000 and M<=1e8 unions are broad candidate envelopes, not global proofs.",
        ],
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
