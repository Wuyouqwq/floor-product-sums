#!/usr/bin/env python3
"""Merge compact common platforms with exact external radical candidates.

Candidates are sorted by high-precision cost.  Whenever a candidate raises the
maximum score reached by all cheaper candidates it creates the next threshold
range.  Thus no million-row per-M table is needed.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import hashlib
import heapq
import json
import math
from collections import Counter
from dataclasses import dataclass
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path

from math_ai.frontier.schemas import (
    MERGED_CSV_FIELDS,
    common_score as exact_common_score,
    parse_common_levels,
    write_merged_frontier_record,
)


@dataclass(frozen=True)
class Candidate:
    score: int
    cost: Decimal
    expression: str
    construction: dict[str, object]
    kind: str
    method: str
    source: str
    key: tuple[object, ...]


def parse_levels(text: str) -> list[dict[str, int]]:
    return [{"part": part, "multiplicity": count} for part, count in parse_common_levels(text)]


def common_score(d: int, levels: list[dict[str, int]]) -> int:
    return exact_common_score(
        d,
        tuple((row["part"], row["multiplicity"]) for row in levels),
    )


def load_common(path: Path) -> list[Candidate]:
    return list(iter_common(path))


def iter_common(path: Path):
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for index, row in enumerate(csv.DictReader(handle)):
            d, l, score = int(row["d"]), int(row["l"]), int(row["candidate_score"])
            levels = parse_levels(row["levels"])
            computed = common_score(d, levels)
            if computed != score:
                raise ValueError(("common score mismatch", index, computed, score))
            construction = {
                "kind": "common_denominator_levels",
                "denominator": d,
                "levels": levels,
            }
            yield Candidate(
                score=score,
                cost=Decimal(l) / Decimal(d).sqrt(),
                expression=f"{l}/sqrt({d})",
                construction=construction,
                kind="common_denominator_levels",
                method=row["method"],
                source=path.parent.name,
                key=("common", d, l, row["levels"]),
            )


def iter_external(path: Path):
    previous_cost = None
    with _ws.open_input(path, encoding="utf-8") as handle:
        for index, line in enumerate(handle):
            if not line.strip():
                continue
            row = json.loads(line)
            candidate = external_candidate(row, path, index)
            if previous_cost is not None and candidate.cost < previous_cost:
                raise ValueError(
                    (
                        "external stream is not cost sorted",
                        path,
                        index,
                        previous_cost,
                        candidate.cost,
                    )
                )
            previous_cost = candidate.cost
            yield candidate


def load_external(paths: list[Path]) -> tuple[list[Candidate], list[dict[str, object]]]:
    candidates = []
    metadata = []
    for path in paths:
        loaded = 0
        with _ws.open_input(path, encoding="utf-8") as handle:
            for index, line in enumerate(handle):
                if not line.strip():
                    continue
                row = json.loads(line)
                candidates.append(external_candidate(row, path, index))
                loaded += 1
        metadata.append({"path": str(path.resolve()), "sha256": sha256(path), "rows": loaded})
    return candidates, metadata


def external_candidate(row: dict[str, object], path: Path, index: int) -> Candidate:
    """Decode the shared external candidate schema used by both merge modes."""
    construction = row["construction"]
    return Candidate(
        score=int(row["score"]),
        cost=Decimal(str(row["cost_decimal"])),
        expression=str(row["cost_expression"]),
        construction=construction,
        kind=str(construction.get("kind", "external")),
        method=str(row.get("method", "external")),
        source=str(row.get("source", path.name)),
        key=("external", str(path.resolve()), index),
    )


def file_metadata(path: Path, header_rows: int = 0) -> dict[str, object]:
    digest = hashlib.sha256()
    rows = 0
    with _ws.open_input(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
            rows += chunk.count(b"\n")
    return {
        "path": str(path.resolve()),
        "sha256": digest.hexdigest(),
        "rows": max(0, rows - header_rows),
    }


def streaming_merge(args: argparse.Namespace) -> None:
    fields = MERGED_CSV_FIELDS
    csv_path = args.out / "final_frontier_steps_compact.csv"
    jsonl_path = args.out / "final_frontier_states_compact.jsonl"
    inputs = [("common", args.common, iter_common(args.common))]
    inputs.extend(("external", path, iter_external(path)) for path in args.external)
    heap = []
    streams = []
    for order, (_, _, stream) in enumerate(inputs):
        streams.append(stream)
        candidate = next(stream, None)
        if candidate is not None:
            heapq.heappush(heap, (candidate.cost, candidate.key, order, candidate, stream))

    by_kind = Counter()
    by_source = Counter()
    max_score = 0
    platform_count = 0
    candidates_processed = 0
    forced = []
    forced_visible = []
    forced_ranges = []
    try:
        with (
            _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
            _ws.output_path(jsonl_path).open("w", encoding="utf-8", newline="\n") as json_handle,
        ):
            writer = csv.DictWriter(csv_handle, fieldnames=fields)
            writer.writeheader()
            while heap and max_score < args.m_max:
                _, _, order, candidate, stream = heapq.heappop(heap)
                candidates_processed += 1
                is_forced = candidate.score == 4_340_975 and "2075" in candidate.expression
                if is_forced:
                    forced.append(candidate)
                following = next(stream, None)
                if following is not None:
                    heapq.heappush(heap, (following.cost, following.key, order, following, stream))
                if candidate.score <= max_score:
                    continue
                start = max_score + 1
                end = min(candidate.score, args.m_max)
                max_score = candidate.score
                platform_count += 1
                if is_forced:
                    forced_visible.append(candidate)
                    forced_ranges.append([start, end])
                write_merged_frontier_record(
                    writer,
                    json_handle,
                    start=start,
                    end=end,
                    candidate=candidate,
                    precision_digits=args.precision,
                )
                by_kind[candidate.kind] += 1
                by_source[candidate.source] += 1
    finally:
        for stream in streams:
            stream.close()

    if max_score < args.m_max:
        raise RuntimeError(f"compact union reaches only {max_score}")
    common_meta = file_metadata(args.common, header_rows=1)
    external_meta = [file_metadata(path) for path in args.external]
    candidates_available = int(common_meta["rows"]) + sum(
        int(item["rows"]) for item in external_meta
    )
    summary = {
        "m_max": args.m_max,
        "comparison_precision_digits": args.precision,
        "common": common_meta,
        "external_sources": external_meta,
        "candidates_loaded": candidates_available,
        "candidates_processed_until_m_max": candidates_processed,
        "frontier_platform_count": platform_count,
        "platforms_by_kind": dict(by_kind),
        "platforms_by_source": dict(by_source),
        "forced_A6_s2075_regression_loaded": bool(forced),
        "forced_A6_s2075_duplicate_source_count": len(forced),
        "forced_A6_s2075_score": forced[0].score if forced else None,
        "forced_A6_s2075_cost": format(forced[0].cost, "f") if forced else None,
        "forced_A6_s2075_visible_below_m_max": bool(forced_visible),
        "forced_A6_s2075_visible_ranges": forced_ranges,
        "algorithm": "exact k-way cost stream; maximum-score record envelope; no per-target expansion",
        "warning": "Union of bounded-defect common slice and supplied external candidates, not a global optimum proof.",
        "csv_sha256": sha256(csv_path),
        "jsonl_sha256": sha256(jsonl_path),
    }
    _ws.output_path(args.out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(
        f"stream-merged {candidates_available} available candidates into {platform_count} compact platforms"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--common", type=Path, required=True)
    parser.add_argument("--external", type=Path, action="append", default=[])
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--precision", type=int, default=120)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument(
        "--streaming",
        action="store_true",
        help="merge already cost-sorted inputs with bounded memory",
    )
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)

    if args.streaming:
        streaming_merge(args)
        return

    candidates = load_common(args.common)
    external, external_meta = load_external(args.external)
    candidates.extend(external)
    candidates.sort(key=lambda candidate: (candidate.cost, candidate.key))

    platforms = []
    max_score = 0
    candidates_processed = 0
    for candidate in candidates:
        candidates_processed += 1
        if candidate.score <= max_score:
            continue
        start = max_score + 1
        end = min(candidate.score, args.m_max)
        platforms.append((start, end, candidate))
        max_score = candidate.score
        if end >= args.m_max:
            break
    if not platforms or platforms[-1][1] < args.m_max:
        raise RuntimeError(f"compact union reaches only {platforms[-1][1] if platforms else 0}")

    fields = MERGED_CSV_FIELDS
    csv_path = args.out / "final_frontier_steps_compact.csv"
    jsonl_path = args.out / "final_frontier_states_compact.jsonl"
    by_kind = Counter()
    by_source = Counter()
    with (
        _ws.output_path(csv_path).open("w", newline="", encoding="utf-8") as csv_handle,
        _ws.output_path(jsonl_path).open("w", encoding="utf-8", newline="\n") as json_handle,
    ):
        writer = csv.DictWriter(csv_handle, fieldnames=fields)
        writer.writeheader()
        for start, end, candidate in platforms:
            write_merged_frontier_record(
                writer,
                json_handle,
                start=start,
                end=end,
                candidate=candidate,
                precision_digits=args.precision,
            )
            by_kind[candidate.kind] += 1
            by_source[candidate.source] += 1

    forced = [
        candidate
        for candidate in external
        if candidate.score == 4_340_975 and "2075" in candidate.expression
    ]
    visible_keys = {candidate.key for _, _, candidate in platforms}
    forced_visible = [candidate for candidate in forced if candidate.key in visible_keys]
    forced_ranges = [
        [start, end]
        for start, end, candidate in platforms
        if candidate.key in {item.key for item in forced}
    ]
    common_meta = file_metadata(args.common, header_rows=1)
    candidates_available = int(common_meta["rows"]) + sum(
        int(item["rows"]) for item in external_meta
    )
    if candidates_available != len(candidates):
        raise RuntimeError(
            (
                "input row count changed during non-streaming merge",
                candidates_available,
                len(candidates),
            )
        )
    summary = {
        "m_max": args.m_max,
        "comparison_precision_digits": args.precision,
        "common": common_meta,
        "external_sources": external_meta,
        "candidates_loaded": candidates_available,
        "candidates_processed_until_m_max": candidates_processed,
        "frontier_platform_count": len(platforms),
        "platforms_by_kind": dict(by_kind),
        "platforms_by_source": dict(by_source),
        "forced_A6_s2075_regression_loaded": bool(forced),
        "forced_A6_s2075_duplicate_source_count": len(forced),
        "forced_A6_s2075_score": forced[0].score if forced else None,
        "forced_A6_s2075_cost": format(forced[0].cost, "f") if forced else None,
        "forced_A6_s2075_visible_below_m_max": bool(forced_visible),
        "forced_A6_s2075_visible_ranges": forced_ranges,
        "algorithm": "cost-sorted maximum-score record envelope; no per-target expansion",
        "warning": "Union of bounded-defect common slice and supplied external candidates, not a global optimum proof.",
        "csv_sha256": sha256(csv_path),
        "jsonl_sha256": sha256(jsonl_path),
    }
    _ws.output_path(args.out / "summary.json").write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    print(f"merged {len(candidates)} candidates into {len(platforms)} compact platforms")


if __name__ == "__main__":
    main()
