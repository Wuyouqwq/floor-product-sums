"""Probe a candidate frontier with two-square-class homogeneous templates.

This is an aggressive discovery pass.  Scores are exact integers; costs are
double precision sums of radicals and must be rechecked algebraically before a
candidate is promoted to the verified list.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import argparse
import bisect
import csv
import json
import math
from pathlib import Path


def read_baseline(path: Path, maximum: int) -> list[dict[str, object]]:
    rows = []
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            score = int(row.get("score", row.get("step_m", 0)))
            if score <= 0:
                continue
            rows.append(
                {
                    "score": score,
                    "cost": float(row["cost"]),
                    "source": "baseline",
                    "description": f"d={row.get('d')},L={row.get('l')}",
                }
            )
    rows.sort(key=lambda item: int(item["score"]))
    # Keep the first terminal event beyond maximum because it may cover the
    # final truncated thresholds.
    terminal = next((row for row in rows if int(row["score"]) >= maximum), None)
    return [row for row in rows if int(row["score"]) <= maximum] + (
        [terminal] if terminal and int(terminal["score"]) > maximum else []
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("baseline", type=Path)
    parser.add_argument("templates", type=Path)
    parser.add_argument("--m-max", type=int, default=100_000)
    parser.add_argument("--out", type=Path, default=Path("mixed_homogeneous_probe.json"))
    args = parser.parse_args()

    baseline = read_baseline(args.baseline, args.m_max)
    baseline_scores = [int(row["score"]) for row in baseline]
    candidates = []
    with _ws.open_input(args.templates, newline="", encoding="utf-8") as handle:
        for template in csv.DictReader(handle):
            a = int(template["a"])
            b = int(template["b"])
            c = int(template["cross_floor"])
            r = int(template["r"])
            fixed_score = a * r * (r - 1) // 2
            for s in range(2, args.m_max + 1):
                score = b * s * (s - 1) // 2 + c * r * s + fixed_score
                if score > args.m_max:
                    break
                cost = r * math.sqrt(a) + s * math.sqrt(b)
                position = bisect.bisect_left(baseline_scores, score)
                if position == len(baseline):
                    continue
                old = baseline[position]
                if cost + 2e-11 < float(old["cost"]):
                    candidates.append(
                        {
                            "score": score,
                            "cost": cost,
                            "a": a,
                            "b": b,
                            "r": r,
                            "s": s,
                            "cross_floor": c,
                            "formal_limit_gap": float(template["formal_limit_gap"]),
                            "baseline_score": int(old["score"]),
                            "baseline_cost": float(old["cost"]),
                            "improvement": float(old["cost"]) - cost,
                            "source": "two_homogeneous_square_classes",
                            "description": f"sqrt({a})^{r},sqrt({b})^{s}",
                        }
                    )

    # Recompute the exposed envelope of baseline events plus every improving
    # mixed event.  Equal floating costs are grouped conservatively.
    events = baseline + candidates
    events.sort(key=lambda item: (float(item["cost"]), -int(item["score"])))
    visible = []
    best_score = -1
    index = 0
    while index < len(events):
        cost = float(events[index]["cost"])
        end = index + 1
        while end < len(events) and abs(float(events[end]["cost"]) - cost) <= 2e-12 * max(
            1.0, abs(cost)
        ):
            end += 1
        group = events[index:end]
        winner_score = max(int(item["score"]) for item in group)
        if winner_score > best_score:
            winners = [item for item in group if int(item["score"]) == winner_score]
            visible.extend(winners)
            best_score = winner_score
        index = end

    mixed_visible = [item for item in visible if item.get("source") != "baseline"]
    result = {
        "m_max": args.m_max,
        "baseline_events": len(baseline),
        "raw_improvements": len(candidates),
        "combined_visible_events": len(visible),
        "mixed_visible_events": mixed_visible,
        "warning": "discovery only: radical costs use double precision and the baseline is itself heuristic",
    }
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    write_json(args.out, result, indent=2)
    print(
        json.dumps(
            {
                "raw_improvements": len(candidates),
                "mixed_visible": len(mixed_visible),
                "first": mixed_visible[:20],
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
