"""Cross-check broad two-homogeneous-radical probes against the rich envelope.

The upstream probe compares against a common-denominator frontier.  This script
adds the exact six-d backbone, all visible recorded parametric-template events,
and the recurrent sqrt(5)/sqrt(2) mixed events through cost 3000.  It is meant
to separate genuinely new square-class pairs from candidates merely filling a
known common-grid gap.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from bisect import bisect_right
from decimal import Decimal, getcontext
from pathlib import Path

from math_ai.patterns.io import iter_csv_rows

getcontext().prec = 100
TOLERANCE = Decimal("1e-10")  # upstream probe stores binary-float display costs


def load_envelope_events(
    backbone: Path, parametric: Path, mixed: Path, t_max: Decimal
) -> list[tuple[Decimal, int, str, str]]:
    events: list[tuple[Decimal, int, str, str]] = []
    for row in iter_csv_rows(backbone, required_fields=("q", "d", "score", "parameters")):
        q, d = int(row["q"]), int(row["d"])
        cost = Decimal(q) / Decimal(d).sqrt()
        if cost > t_max:
            break
        events.append((cost, int(row["score"]), "six_d_backbone", row["parameters"]))
    for row in iter_csv_rows(parametric, required_fields=("cost", "score", "family", "parameters")):
        cost = Decimal(row["cost"])
        if cost <= t_max:
            events.append((cost, int(row["score"]), row["family"], row["parameters"]))
    for row in iter_csv_rows(mixed, required_fields=("cost", "score", "family", "parameters")):
        cost = Decimal(row["cost"])
        if cost <= t_max:
            events.append((cost, int(row["score"]), row["family"], row["parameters"]))
    events.sort()
    return events


def prefix_envelope(
    events: list[tuple[Decimal, int, str, str]],
) -> tuple[list[Decimal], list[tuple[int, str, str, Decimal]]]:
    costs: list[Decimal] = []
    prefix: list[tuple[int, str, str, Decimal]] = []
    best = (-1, "", "", Decimal(0))
    for cost, score, family, parameters in events:
        if score > best[0]:
            best = (score, family, parameters, cost)
        costs.append(cost)
        prefix.append(best)
    return costs, prefix


FIELDS = (
    "score",
    "cost",
    "family",
    "parameters",
    "status",
    "a",
    "b",
    "r",
    "s",
    "cross_floor",
    "formal_limit_gap",
    "common_baseline_score",
    "rich_envelope_score",
    "rich_envelope_family",
    "rich_envelope_parameters",
    "rich_envelope_cost",
    "surplus_over_rich_envelope",
    "evidence_scope",
)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--probe",
        type=Path,
        default=Path("research/results/mixed_homogeneous_probe_allr_d2000_common_m100000.json"),
    )
    parser.add_argument(
        "--backbone",
        type=Path,
        default=Path("research/patterns/backbone_stream_t100k_events.csv"),
    )
    parser.add_argument(
        "--parametric",
        type=Path,
        default=Path("research/patterns/defect_tail_t3000.csv"),
    )
    parser.add_argument(
        "--mixed",
        type=Path,
        default=Path("research/patterns/mixed_family_t3000.csv"),
    )
    parser.add_argument(
        "--out",
        type=Path,
        default=Path("research/patterns/mixed_homogeneous_rich_crosscheck.csv"),
    )
    args = parser.parse_args()
    probe = json.loads(_ws.read_text(args.probe, encoding="utf-8"))
    candidates = probe["mixed_visible_events"]
    t_max = max(Decimal(str(row["cost"])) for row in candidates) + TOLERANCE
    if t_max > Decimal(3000) + TOLERANCE:
        raise ValueError("recorded parametric/mixed tables are complete only through cost 3000")
    events = load_envelope_events(args.backbone, args.parametric, args.mixed, t_max)
    costs, prefix = prefix_envelope(events)
    rows: list[dict[str, object]] = []
    for candidate in candidates:
        cost = Decimal(str(candidate["cost"]))
        index = bisect_right(costs, cost + TOLERANCE) - 1
        rich_score, rich_family, rich_parameters, rich_cost = prefix[index]
        surplus = int(candidate["score"]) - rich_score
        exact_known = (
            surplus == 0
            and int(candidate["a"]) == 5
            and int(candidate["b"]) == 2
            and int(candidate["r"]) in (5, 6)
        )
        status = (
            "new_vs_recorded_rich_envelope"
            if surplus > 0
            else (
                "already_recorded_mixed_event"
                if exact_known
                else "dominated_by_recorded_rich_envelope"
            )
        )
        rows.append(
            {
                "score": candidate["score"],
                "cost": str(cost),
                "family": "two_homogeneous_square_classes",
                "parameters": (
                    f"a={candidate['a']},b={candidate['b']},"
                    f"r={candidate['r']},s={candidate['s']}"
                ),
                "status": status,
                "a": candidate["a"],
                "b": candidate["b"],
                "r": candidate["r"],
                "s": candidate["s"],
                "cross_floor": candidate["cross_floor"],
                "formal_limit_gap": candidate["formal_limit_gap"],
                "common_baseline_score": candidate["baseline_score"],
                "rich_envelope_score": rich_score,
                "rich_envelope_family": rich_family,
                "rich_envelope_parameters": rich_parameters,
                "rich_envelope_cost": str(rich_cost),
                "surplus_over_rich_envelope": surplus,
                "evidence_scope": (
                    "six-d backbone + recorded parametric envelope + recurrent sqrt5/sqrt2 "
                    "mixed envelope through cost 3000"
                ),
            }
        )
    with _ws.output_path(args.out).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)
    summary = {
        "candidate_count": len(rows),
        "new_count": sum(row["status"] == "new_vs_recorded_rich_envelope" for row in rows),
        "already_recorded_count": sum(
            row["status"] == "already_recorded_mixed_event" for row in rows
        ),
        "dominated_count": sum(
            row["status"] == "dominated_by_recorded_rich_envelope" for row in rows
        ),
        "max_candidate_cost": str(t_max),
        "warning": "zero new events is finite-range evidence, not an exclusion theorem",
    }
    _ws.output_path(args.out.with_suffix(".json")).write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
