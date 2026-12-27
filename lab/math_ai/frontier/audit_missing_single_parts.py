#!/usr/bin/env python3
"""Directional audit for one missing integer part in every known alphabet.

For each denominator d and each u in 1..max(alphabet) not already present,
enumerate exactly the usual modal-main bounded-defect slice on alphabet U {u},
but require u to occur.  Only candidates that beat the baseline score envelope
at their exact squared cost are checkpointed.  The union is then merged with
the baseline to report affected threshold ranges.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import bisect
import csv
import json
import math
import os
import time
from fractions import Fraction
from pathlib import Path

from math_ai.frontier.bounded_defect_compact import (
    Candidate,
    KNOWN_ALPHABETS,
    better_values,
    complete_core,
    count_vectors,
    score_levels,
)
from math_ai.frontier.bounded_defect_streaming import (
    candidate_from_payload,
    candidate_payload,
    merge_records,
    sha256,
    write_outputs,
)


def load_baseline(path: Path) -> list[Candidate]:
    candidates = []
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            levels = tuple(
                (int(item.split(":")[0]), int(item.split(":")[1])) for item in row["levels"].split()
            )
            candidates.append(
                Candidate(
                    d=int(row["d"]),
                    l=int(row["l"]),
                    score=int(row["candidate_score"]),
                    levels=levels,
                    main_part=int(row["main_part"]),
                    main_count=int(row["main_count"]),
                    defect_count=int(row["defect_count"]),
                )
            )
    return candidates


def search_directed(
    d: int, base: tuple[int, ...], new_part: int, tail_cap: int, cost_max: int
) -> tuple[list[Candidate], int]:
    alphabet = tuple(sorted((*base, new_part)))
    l_max = math.floor(cost_max * math.sqrt(d))
    best_by_l: list[Candidate | None] = [None] * (l_max + 1)
    states = 0
    for main in alphabet:
        defects = tuple(value for value in alphabet if value != main)
        new_index = defects.index(new_part) if main != new_part else None
        for counts in count_vectors(len(defects), tail_cap):
            if main != new_part and counts[new_index] == 0:
                continue
            defect_count = sum(counts)
            tail_levels = tuple(
                (part, count) for part, count in zip(defects, counts, strict=True) if count
            )
            tail_l = sum(part * count for part, count in tail_levels)
            max_main = min(cost_max, (l_max - tail_l) // main)
            min_main = 2 if defect_count == 0 else 1
            if max_main < min_main:
                continue
            tail_score = score_levels(d, tail_levels)
            main_self = main * main // d
            main_cross = sum((main * part // d) * count for part, count in tail_levels)
            core_one = complete_core(d, tuple(sorted(((main, 1), *tail_levels), reverse=True)))
            core_two = complete_core(d, tuple(sorted(((main, 2), *tail_levels), reverse=True)))
            max_tail_multiplicity = max(counts, default=0)
            for main_count in range(min_main, max_main + 1):
                if main_count < max_tail_multiplicity:
                    continue
                if not (core_one if main_count == 1 else core_two):
                    continue
                score = (
                    tail_score
                    + main_cross * main_count
                    + main_self * main_count * (main_count - 1) // 2
                )
                if score <= 0:
                    continue
                states += 1
                l = tail_l + main * main_count
                levels = tuple(sorted(((main, main_count), *tail_levels), reverse=True))
                old = best_by_l[l]
                if better_values(d, l, score, levels, defect_count, old):
                    best_by_l[l] = Candidate(d, l, score, levels, main, main_count, defect_count)
    records = []
    maximum_score = 0
    for candidate in best_by_l:
        if candidate is not None and candidate.score > maximum_score:
            records.append(candidate)
            maximum_score = candidate.score
    return records, states


def filter_improvements(records: list[Candidate], baseline: list[Candidate]) -> list[Candidate]:
    costs = [Fraction(candidate.l * candidate.l, candidate.d) for candidate in baseline]
    scores = [candidate.score for candidate in baseline]
    improvements = []
    for candidate in records:
        cost = Fraction(candidate.l * candidate.l, candidate.d)
        index = bisect.bisect_right(costs, cost) - 1
        baseline_score = scores[index] if index >= 0 else 0
        if candidate.score > baseline_score:
            improvements.append(candidate)
    return improvements


def checkpoint_paths(parts_dir: Path, d: int, new_part: int) -> tuple[Path, Path]:
    stem = f"d{d}_u{new_part}"
    return parts_dir / f"{stem}.jsonl", parts_dir / f"{stem}.summary.json"


def write_checkpoint(
    parts_dir: Path,
    d: int,
    base: tuple[int, ...],
    new_part: int,
    m_max: int,
    tail_cap: int,
    cost_max: int,
    states: int,
    local_count: int,
    improvements: list[Candidate],
    elapsed: float,
) -> dict[str, object]:
    data_path, summary_path = checkpoint_paths(parts_dir, d, new_part)
    temporary = data_path.with_suffix(".jsonl.tmp")
    with _ws.output_path(temporary).open("w", encoding="utf-8", newline="\n") as handle:
        for candidate in improvements:
            handle.write(json.dumps(candidate_payload(candidate), separators=(",", ":")) + "\n")
    os.replace(temporary, data_path)
    summary = {
        "d": d,
        "base_alphabet": list(base),
        "new_part": new_part,
        "m_max": m_max,
        "tail_cap": tail_cap,
        "cost_max": cost_max,
        "states_scored_with_new_part": states,
        "local_record_count": local_count,
        "baseline_improving_record_count": len(improvements),
        "elapsed_seconds": elapsed,
        "sha256": sha256(data_path),
    }
    _ws.output_path(summary_path).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def load_checkpoint(
    parts_dir: Path,
    d: int,
    base: tuple[int, ...],
    new_part: int,
    m_max: int,
    tail_cap: int,
    cost_max: int,
) -> tuple[list[Candidate], dict[str, object]] | None:
    data_path, summary_path = checkpoint_paths(parts_dir, d, new_part)
    if not _ws.data_exists(data_path) or not _ws.data_exists(summary_path):
        return None
    try:
        summary = json.loads(_ws.read_text(summary_path, encoding="utf-8"))
        expected = {
            "d": d,
            "base_alphabet": list(base),
            "new_part": new_part,
            "m_max": m_max,
            "tail_cap": tail_cap,
            "cost_max": cost_max,
        }
        if any(summary.get(key) != value for key, value in expected.items()):
            return None
        if summary["sha256"] != sha256(data_path):
            return None
        rows = []
        with _ws.open_input(data_path, encoding="utf-8") as handle:
            for line in handle:
                if line.strip():
                    rows.append(candidate_from_payload(json.loads(line)))
        return rows, summary
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        return None


def compare_envelopes(
    old: list[tuple[int, int, Candidate]], new: list[tuple[int, int, Candidate]], m_max: int
) -> dict[str, object]:
    i = j = 0
    changed_intervals = []
    changed_thresholds = 0
    maximum_squared_saving = Fraction(0)
    first_changed = None
    last_changed = None
    while i < len(old) and j < len(new):
        os_, oe, oc = old[i]
        ns, ne, nc = new[j]
        start, end = max(os_, ns), min(oe, ne, m_max)
        if start <= end:
            old_cost = Fraction(oc.l * oc.l, oc.d)
            new_cost = Fraction(nc.l * nc.l, nc.d)
            if old_cost != new_cost:
                changed_thresholds += end - start + 1
                first_changed = start if first_changed is None else first_changed
                last_changed = end
                maximum_squared_saving = max(maximum_squared_saving, old_cost - new_cost)
                if len(changed_intervals) < 100:
                    changed_intervals.append(
                        {
                            "range": [start, end],
                            "old_cost_squared": f"{old_cost.numerator}/{old_cost.denominator}",
                            "new_cost_squared": f"{new_cost.numerator}/{new_cost.denominator}",
                            "new_d": nc.d,
                            "new_l": nc.l,
                            "new_levels": [list(row) for row in nc.levels],
                        }
                    )
        if oe <= ne:
            i += 1
        else:
            j += 1
    return {
        "changed_threshold_count": changed_thresholds,
        "first_changed_threshold": first_changed,
        "last_changed_threshold": last_changed,
        "maximum_squared_cost_saving": f"{maximum_squared_saving.numerator}/{maximum_squared_saving.denominator}",
        "first_changed_intervals": changed_intervals,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--tail-cap", type=int, default=6)
    parser.add_argument("--cost-max", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)
    parts_dir = args.out / "parts"
    _ws.output_path(parts_dir).mkdir(parents=True, exist_ok=True)
    baseline = load_baseline(args.baseline)
    baseline_envelope = merge_records(list(baseline), args.m_max)
    all_improvements = []
    summaries = []
    for d, base_raw in KNOWN_ALPHABETS.items():
        base = tuple(base_raw)
        for new_part in (value for value in range(1, max(base) + 1) if value not in base):
            loaded = load_checkpoint(
                parts_dir, d, base, new_part, args.m_max, args.tail_cap, args.cost_max
            )
            if loaded is not None:
                improvements, summary = loaded
            else:
                started = time.perf_counter()
                records, states = search_directed(d, base, new_part, args.tail_cap, args.cost_max)
                improvements = filter_improvements(records, baseline)
                summary = write_checkpoint(
                    parts_dir,
                    d,
                    base,
                    new_part,
                    args.m_max,
                    args.tail_cap,
                    args.cost_max,
                    states,
                    len(records),
                    improvements,
                    time.perf_counter() - started,
                )
                print(
                    f"checkpoint d={d} u={new_part}: states={states} local={len(records)} improving={len(improvements)}",
                    flush=True,
                )
            all_improvements.extend(improvements)
            summaries.append(summary)

    augmented = merge_records([*baseline, *all_improvements], args.m_max)
    write_outputs(
        args.out / "augmented_common",
        augmented,
        {
            "m_max": args.m_max,
            "cost_max": args.cost_max,
            "tail_cap": args.tail_cap,
            "known_alphabets": KNOWN_ALPHABETS,
            "baseline": str(args.baseline.resolve()),
            "directional_improving_records": len(all_improvements),
        },
    )
    comparison = compare_envelopes(baseline_envelope, augmented, args.m_max)
    selected_keys = {(candidate.d, candidate.l, candidate.levels) for _, _, candidate in augmented}
    affected = []
    for summary in summaries:
        data_path, _ = checkpoint_paths(parts_dir, int(summary["d"]), int(summary["new_part"]))
        selected = 0
        with _ws.open_input(data_path, encoding="utf-8") as handle:
            for line in handle:
                if line.strip():
                    candidate = candidate_from_payload(json.loads(line))
                    selected += (candidate.d, candidate.l, candidate.levels) in selected_keys
        if int(summary["baseline_improving_record_count"]) or selected:
            affected.append({**summary, "selected_augmented_platform_count": selected})
    result = {
        "m_max": args.m_max,
        "tail_cap": args.tail_cap,
        "parts_tested": len(summaries),
        "states_scored_with_missing_parts": sum(
            int(row["states_scored_with_new_part"]) for row in summaries
        ),
        "directional_improving_records": len(all_improvements),
        "baseline_platform_count": len(baseline_envelope),
        "augmented_platform_count": len(augmented),
        "affected_denominator_part_pairs": affected,
        **comparison,
        "warning": "One-new-part-at-a-time audit through max(base alphabet); combinations of two missing parts and parts above max are not covered.",
    }
    _ws.output_path(args.out / "summary.json").write_text(
        json.dumps(result, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                key: value
                for key, value in result.items()
                if key not in ("affected_denominator_part_pairs", "first_changed_intervals")
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
