#!/usr/bin/env python3
"""Checkpointed bounded-defect compact search without an O(M) array.

For a fixed denominator d, candidate cost is l/sqrt(d), so all candidates can
first be compressed by the integer numerator l.  A scan in increasing l then
keeps only local score records.  Each denominator is written as an independent
checkpoint.  Finally the small local record streams are merged by the exact
rational squared cost l^2/d.

This enumerates exactly the same known-alphabet/modal-main slice as
``bounded_defect_compact.py`` but uses O(max_d sqrt(d*M)) rather than O(M)
memory and can resume after any completed denominator.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import heapq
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
    level_text,
    score_levels,
    triangular_budget,
)
from math_ai.frontier.schemas import COMMON_STEPS_FIELDS, write_common_frontier_record


def candidate_payload(candidate: Candidate) -> dict[str, object]:
    return {
        "d": candidate.d,
        "l": candidate.l,
        "score": candidate.score,
        "levels": [list(row) for row in candidate.levels],
        "main_part": candidate.main_part,
        "main_count": candidate.main_count,
        "defect_count": candidate.defect_count,
    }


def candidate_from_payload(row: dict[str, object]) -> Candidate:
    return Candidate(
        d=int(row["d"]),
        l=int(row["l"]),
        score=int(row["score"]),
        levels=tuple((int(part), int(count)) for part, count in row["levels"]),
        main_part=int(row["main_part"]),
        main_count=int(row["main_count"]),
        defect_count=int(row["defect_count"]),
    )


def search_denominator(
    d: int, alphabet: tuple[int, ...] | list[int], tail_cap: int, cost_max: int
) -> tuple[list[Candidate], int]:
    l_max = math.floor(cost_max * math.sqrt(d))
    best_by_l: list[Candidate | None] = [None] * (l_max + 1)
    states = 0
    for main in alphabet:
        defects = tuple(value for value in alphabet if value != main)
        for counts in count_vectors(len(defects), tail_cap):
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


def checkpoint_paths(parts_dir: Path, d: int) -> tuple[Path, Path]:
    return parts_dir / f"d{d}.jsonl", parts_dir / f"d{d}.summary.json"


def load_valid_checkpoint(
    parts_dir: Path,
    d: int,
    alphabet: tuple[int, ...] | list[int],
    m_max: int,
    tail_cap: int,
    cost_max: int,
) -> tuple[list[Candidate], dict[str, object]] | None:
    data_path, summary_path = checkpoint_paths(parts_dir, d)
    if not _ws.data_exists(data_path) or not _ws.data_exists(summary_path):
        return None
    try:
        summary = json.loads(_ws.read_text(summary_path, encoding="utf-8"))
        expected = {"d": d, "m_max": m_max, "tail_cap": tail_cap, "cost_max": cost_max}
        if any(int(summary[key]) != value for key, value in expected.items()):
            return None
        # Checkpoints created before alphabet signatures existed used the
        # legacy table.  Accept those only when the current alphabet is
        # unchanged; in particular this invalidates old d=80 parts that omit 10.
        legacy_alphabet = (5, 16, 20) if d == 80 else tuple(alphabet)
        stored_alphabet = tuple(int(value) for value in summary.get("alphabet", legacy_alphabet))
        if stored_alphabet != tuple(alphabet):
            return None
        if summary["sha256"] != sha256(data_path):
            return None
        records = []
        with _ws.open_input(data_path, encoding="utf-8") as handle:
            for line in handle:
                if line.strip():
                    records.append(candidate_from_payload(json.loads(line)))
        if len(records) != int(summary["local_record_count"]):
            return None
        return records, summary
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        return None


def load_valid_checkpoint_summary(
    parts_dir: Path,
    d: int,
    alphabet: tuple[int, ...] | list[int],
    m_max: int,
    tail_cap: int,
    cost_max: int,
) -> dict[str, object] | None:
    """Validate a checkpoint without materializing its candidate objects."""
    data_path, summary_path = checkpoint_paths(parts_dir, d)
    if not _ws.data_exists(data_path) or not _ws.data_exists(summary_path):
        return None
    try:
        summary = json.loads(_ws.read_text(summary_path, encoding="utf-8"))
        expected = {"d": d, "m_max": m_max, "tail_cap": tail_cap, "cost_max": cost_max}
        if any(int(summary[key]) != value for key, value in expected.items()):
            return None
        legacy_alphabet = (5, 16, 20) if d == 80 else tuple(alphabet)
        stored_alphabet = tuple(int(value) for value in summary.get("alphabet", legacy_alphabet))
        if stored_alphabet != tuple(alphabet):
            return None
        if summary["sha256"] != sha256(data_path):
            return None
        if int(summary["local_record_count"]) < 1:
            return None
        return summary
    except (OSError, ValueError, KeyError, json.JSONDecodeError):
        return None


def write_checkpoint(
    parts_dir: Path,
    d: int,
    alphabet: tuple[int, ...] | list[int],
    m_max: int,
    tail_cap: int,
    cost_max: int,
    records: list[Candidate],
    states: int,
    elapsed: float,
) -> dict[str, object]:
    _ws.output_path(parts_dir).mkdir(parents=True, exist_ok=True)
    data_path, summary_path = checkpoint_paths(parts_dir, d)
    temporary = data_path.with_suffix(".jsonl.tmp")
    with _ws.output_path(temporary).open("w", encoding="utf-8", newline="\n") as handle:
        for candidate in records:
            handle.write(json.dumps(candidate_payload(candidate), separators=(",", ":")) + "\n")
    os.replace(temporary, data_path)
    summary = {
        "d": d,
        "m_max": m_max,
        "tail_cap": tail_cap,
        "cost_max": cost_max,
        "alphabet": list(alphabet),
        "states_scored": states,
        "local_record_count": len(records),
        "elapsed_seconds": elapsed,
        "sha256": sha256(data_path),
    }
    _ws.output_path(summary_path).write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    return summary


def same_cost(left: Candidate, right: Candidate) -> bool:
    return left.l * left.l * right.d == right.l * right.l * left.d


def representative_key(candidate: Candidate) -> tuple[object, ...]:
    return (
        -candidate.score,
        candidate.support,
        candidate.defect_count,
        candidate.d,
        candidate.levels,
    )


def merge_records(records: list[Candidate], m_max: int) -> list[tuple[int, int, Candidate]]:
    records.sort(
        key=lambda candidate: (
            Fraction(candidate.l * candidate.l, candidate.d),
            representative_key(candidate),
        )
    )
    grouped = []
    index = 0
    while index < len(records):
        end = index + 1
        while end < len(records) and same_cost(records[index], records[end]):
            end += 1
        grouped.append(min(records[index:end], key=representative_key))
        index = end

    platforms = []
    maximum_score = 0
    for candidate in grouped:
        if candidate.score <= maximum_score:
            continue
        start = maximum_score + 1
        finish = min(candidate.score, m_max)
        platforms.append((start, finish, candidate))
        maximum_score = candidate.score
        if finish >= m_max:
            break
    if not platforms or platforms[0][0] != 1 or platforms[-1][1] != m_max:
        raise RuntimeError(
            (
                "unresolved streaming range",
                platforms[0][:2] if platforms else None,
                platforms[-1][:2] if platforms else None,
            )
        )
    return platforms


def write_outputs(
    out: Path, platforms: list[tuple[int, int, Candidate]], summary: dict[str, object]
) -> None:
    _ws.output_path(out).mkdir(parents=True, exist_ok=True)
    csv_path = out / "frontier_steps_compact.csv"
    jsonl_path = out / "frontier_states_compact.jsonl"
    fields = COMMON_STEPS_FIELDS
    with (
        _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(jsonl_path).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        for start, end, candidate in platforms:
            method = f"bounded_defect_streaming_cap_{summary['tail_cap']}"
            write_common_frontier_record(
                writer,
                json_handle,
                start=start,
                end=end,
                candidate=candidate,
                method=method,
            )
    summary.update(
        {
            "frontier_step_count": len(platforms),
            "max_defect_count_on_frontier": max(
                candidate.defect_count for _, _, candidate in platforms
            ),
            "csv_sha256": sha256(csv_path),
            "jsonl_sha256": sha256(jsonl_path),
            "coverage": "Same known-alphabet modal-main slice as bounded_defect_compact, checkpointed by denominator.",
        }
    )
    _ws.output_path(out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )


def checkpoint_candidates(path: Path):
    with _ws.open_input(path, "r", encoding="utf-8") as handle:
        for line in handle:
            if line.strip():
                yield candidate_from_payload(json.loads(line))


def write_outputs_kway(
    out: Path, parts_dir: Path, denominators: list[int], m_max: int, summary: dict[str, object]
) -> int:
    """Exact 17-way merge with O(number of denominators) candidate memory."""
    _ws.output_path(out).mkdir(parents=True, exist_ok=True)
    csv_path = out / "frontier_steps_compact.csv"
    jsonl_path = out / "frontier_states_compact.jsonl"
    fields = COMMON_STEPS_FIELDS
    streams = []
    heap = []
    for order, d in enumerate(denominators):
        stream = checkpoint_candidates(checkpoint_paths(parts_dir, d)[0])
        streams.append(stream)
        candidate = next(stream, None)
        if candidate is not None:
            heapq.heappush(
                heap, (Fraction(candidate.l * candidate.l, candidate.d), order, candidate, stream)
            )

    maximum_score = 0
    platform_count = 0
    maximum_defect = 0
    try:
        with (
            _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
            _ws.output_path(jsonl_path).open("w", encoding="utf-8", newline="\n") as json_handle,
        ):
            writer = csv.DictWriter(csv_handle, fieldnames=fields)
            writer.writeheader()
            while heap and maximum_score < m_max:
                cost_squared, order, candidate, stream = heapq.heappop(heap)
                same_cost_candidates = [candidate]
                following = next(stream, None)
                if following is not None:
                    heapq.heappush(
                        heap,
                        (
                            Fraction(following.l * following.l, following.d),
                            order,
                            following,
                            stream,
                        ),
                    )
                while heap and heap[0][0] == cost_squared:
                    _, tied_order, tied, tied_stream = heapq.heappop(heap)
                    same_cost_candidates.append(tied)
                    following = next(tied_stream, None)
                    if following is not None:
                        heapq.heappush(
                            heap,
                            (
                                Fraction(following.l * following.l, following.d),
                                tied_order,
                                following,
                                tied_stream,
                            ),
                        )
                candidate = min(same_cost_candidates, key=representative_key)
                if candidate.score <= maximum_score:
                    continue
                start = maximum_score + 1
                finish = min(candidate.score, m_max)
                maximum_score = candidate.score
                platform_count += 1
                maximum_defect = max(maximum_defect, candidate.defect_count)
                method = f"bounded_defect_streaming_cap_{summary['tail_cap']}"
                write_common_frontier_record(
                    writer,
                    json_handle,
                    start=start,
                    end=finish,
                    candidate=candidate,
                    method=method,
                )
    finally:
        for stream in streams:
            stream.close()

    if platform_count == 0 or maximum_score < m_max:
        raise RuntimeError(("unresolved streaming range", platform_count, maximum_score, m_max))
    summary.update(
        {
            "frontier_step_count": platform_count,
            "max_defect_count_on_frontier": maximum_defect,
            "csv_sha256": sha256(csv_path),
            "jsonl_sha256": sha256(jsonl_path),
            "merge_algorithm": "exact k-way checkpoint stream",
            "coverage": "Same known-alphabet modal-main slice as bounded_defect_compact, checkpointed by denominator.",
        }
    )
    _ws.output_path(out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    return platform_count


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--tail-cap", type=int, required=True)
    parser.add_argument("--cost-max", type=int)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--force", action="store_true", help="ignore valid per-denominator checkpoints"
    )
    parser.add_argument(
        "--legacy-in-memory-merge",
        action="store_true",
        help="materialize all local records before the final merge",
    )
    args = parser.parse_args()
    cost_max = args.cost_max or triangular_budget(args.m_max)
    parts_dir = args.out / "parts"
    started = time.perf_counter()
    all_records = [] if args.legacy_in_memory_merge else None
    states_by_d = {}
    checkpoint_summaries = {}
    resumed = []
    for d, alphabet in KNOWN_ALPHABETS.items():
        records = None
        loaded = (
            None
            if args.force
            else load_valid_checkpoint_summary(
                parts_dir, d, alphabet, args.m_max, args.tail_cap, cost_max
            )
        )
        if loaded is not None:
            checkpoint = loaded
            resumed.append(d)
        else:
            local_started = time.perf_counter()
            records, states = search_denominator(d, alphabet, args.tail_cap, cost_max)
            checkpoint = write_checkpoint(
                parts_dir,
                d,
                alphabet,
                args.m_max,
                args.tail_cap,
                cost_max,
                records,
                states,
                time.perf_counter() - local_started,
            )
            print(f"checkpoint d={d}: {states} states, {len(records)} local records", flush=True)
        if args.legacy_in_memory_merge:
            records = []
            with _ws.open_input(checkpoint_paths(parts_dir, d)[0], encoding="utf-8") as handle:
                for line in handle:
                    if line.strip():
                        records.append(candidate_from_payload(json.loads(line)))
            all_records.extend(records)
        else:
            # Do not retain the last freshly generated denominator while the
            # checkpoint streams are merged.  This also lets CPython release
            # its candidate graph before output generation.
            records = None
        states_by_d[str(d)] = int(checkpoint["states_scored"])
        checkpoint_summaries[str(d)] = checkpoint

    summary = {
        "m_max": args.m_max,
        "cost_max": cost_max,
        "tail_cap": args.tail_cap,
        "known_alphabets": KNOWN_ALPHABETS,
        "elapsed_seconds_this_run": time.perf_counter() - started,
        "states_scored": sum(states_by_d.values()),
        "states_by_denominator": states_by_d,
        "local_records_loaded": sum(
            int(checkpoint["local_record_count"]) for checkpoint in checkpoint_summaries.values()
        ),
        "resumed_denominators": resumed,
        "checkpoint_count": len(checkpoint_summaries),
        "checkpoint_summaries": checkpoint_summaries,
    }
    if args.legacy_in_memory_merge:
        platforms = merge_records(all_records, args.m_max)
        write_outputs(args.out, platforms, summary)
        platform_count = len(platforms)
    else:
        platform_count = write_outputs_kway(
            args.out, parts_dir, list(KNOWN_ALPHABETS), args.m_max, summary
        )
    print(
        f"done: {platform_count} compact platforms; resumed {len(resumed)}/{len(KNOWN_ALPHABETS)} denominators",
        flush=True,
    )


if __name__ == "__main__":
    main()
