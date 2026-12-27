#!/usr/bin/env python3
"""Produce structural and numerical diagnostics for a generalized frontier.

Inputs are the CSV files emitted by ``mixed_radical_search.py``.  This script
does no optimization; it audits platform provenance, modal-tail structure,
new denominator/alphabet events, adjacent cost separations, the rigorous lower
bound (1+sqrt(1+8M))/2, and changes from an older prefix.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import json
import math
from collections import Counter, defaultdict
from decimal import Decimal, getcontext
from pathlib import Path


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--steps", type=Path, required=True)
    parser.add_argument("--candidates", type=Path, required=True)
    parser.add_argument("--old-prefix", type=Path)
    parser.add_argument("--prefix-max", type=int, default=10_000)
    parser.add_argument("--precision", type=int, default=100)
    parser.add_argument("--out", type=Path, required=True)
    return parser.parse_args()


def canonical_common(d: int, parts: list[int]) -> tuple[int, list[int]]:
    if not parts:
        return d, parts
    common = math.gcd(*parts)
    scale = 1
    for candidate in range(2, math.isqrt(d) + 1):
        if common % candidate == 0 and d % (candidate * candidate) == 0:
            scale = candidate
    if scale > 1:
        return d // (scale * scale), [part // scale for part in parts]
    return d, parts


def coordinate_signature(type_row: dict[str, object]) -> str:
    if "coordinate_square" in type_row:
        square = type_row["coordinate_square"]
        return f"{square['numerator']}/{square['denominator']}"
    coordinate = type_row["coordinate"]
    if coordinate["kind"] == "sqrt":
        return f"{coordinate['radicand']}/1"
    if coordinate["kind"] == "rational_over_sqrt":
        return f"{int(coordinate['numerator'])**2}/{coordinate['radicand']}"
    return json.dumps(coordinate, sort_keys=True, separators=(",", ":"))


def classify(construction: dict[str, object]) -> dict[str, object]:
    kind = str(construction.get("kind", "common_denominator"))
    if kind == "common_denominator":
        d = int(construction["denominator"])
        parts = list(map(int, construction["parts"]))
        canonical_d, canonical_parts = canonical_common(d, parts)
        counts = Counter(canonical_parts)
        main_count = max(counts.values(), default=0)
        tail = len(canonical_parts) - main_count
        alphabet = tuple(sorted(counts))
        return {
            "family": f"common_d{canonical_d}",
            "canonical_denominator": canonical_d,
            "alphabet": f"d{canonical_d}:" + ",".join(map(str, alphabet)),
            "support": len(parts),
            "distinct_types": len(counts),
            "main_multiplicity": main_count,
            "tail_count": tail,
        }

    types = list(construction.get("types", []))
    counts = [int(row["multiplicity"]) for row in types]
    signatures = [coordinate_signature(row) for row in types]
    main_count = max(counts, default=0)
    support = sum(counts)
    if kind == "mixed_radical_types":
        radicands = []
        for row in types:
            coordinate = row.get("coordinate", {})
            if coordinate.get("kind") == "sqrt":
                radicands.append(int(coordinate["radicand"]))
        roots = "_".join(map(str, sorted(set(radicands))))
        family = f"mixed_sqrt_{roots}" if roots else "mixed_radical"
    elif kind == "recognized_polished_graph":
        family = "polished_exact_" + "_".join(signatures)
    else:
        family = kind
    return {
        "family": family,
        "canonical_denominator": "",
        "alphabet": kind + ":" + ",".join(sorted(signatures)),
        "support": support,
        "distinct_types": len(types),
        "main_multiplicity": main_count,
        "tail_count": support - main_count,
    }


def load_steps(path: Path) -> list[dict[str, object]]:
    rows: list[dict[str, object]] = []
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for raw in csv.DictReader(handle):
            construction = json.loads(raw["construction_json"])
            structural = classify(construction)
            rows.append(
                {
                    "range_start": int(raw["range_start"]),
                    "range_end": int(raw["range_end_observed"]),
                    "score": int(raw["candidate_score"]),
                    "cost": Decimal(raw["cost_decimal"]),
                    "cost_expression": raw["cost_expression"],
                    "kind": raw["kind"],
                    "method": raw["method"],
                    "source": raw["source"],
                    "construction": construction,
                    **structural,
                }
            )
    return rows


def write_platform_catalog(path: Path, rows: list[dict[str, object]]) -> None:
    fields = [
        "platform_index",
        "range_start",
        "range_end",
        "score",
        "cost_decimal",
        "previous_cost_gap",
        "family",
        "kind",
        "method",
        "source",
        "canonical_denominator",
        "alphabet",
        "support",
        "distinct_types",
        "main_multiplicity",
        "tail_count",
        "cost_expression",
    ]
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        previous: Decimal | None = None
        for index, row in enumerate(rows, 1):
            gap = "" if previous is None else format(row["cost"] - previous, "f")
            writer.writerow(
                {
                    "platform_index": index,
                    **{key: row[key] for key in fields if key in row},
                    "cost_decimal": format(row["cost"], "f"),
                    "previous_cost_gap": gap,
                }
            )
            previous = row["cost"]


def write_narrow_gaps(path: Path, rows: list[dict[str, object]]) -> dict[str, object]:
    gaps = []
    for index in range(1, len(rows)):
        previous, current = rows[index - 1], rows[index]
        gaps.append(
            {
                "gap": current["cost"] - previous["cost"],
                "previous_range_start": previous["range_start"],
                "previous_range_end": previous["range_end"],
                "previous_cost": previous["cost"],
                "previous_expression": previous["cost_expression"],
                "current_range_start": current["range_start"],
                "current_range_end": current["range_end"],
                "current_cost": current["cost"],
                "current_expression": current["cost_expression"],
            }
        )
    gaps.sort(key=lambda row: row["gap"])
    fields = list(gaps[0]) if gaps else []
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in gaps:
            writer.writerow(
                {
                    key: format(value, "f") if isinstance(value, Decimal) else value
                    for key, value in row.items()
                }
            )
    if not gaps:
        return {}
    return {
        "gap_decimal": format(gaps[0]["gap"], "f"),
        "previous_range": [gaps[0]["previous_range_start"], gaps[0]["previous_range_end"]],
        "current_range": [gaps[0]["current_range_start"], gaps[0]["current_range_end"]],
        "previous_expression": gaps[0]["previous_expression"],
        "current_expression": gaps[0]["current_expression"],
    }


def write_lower_bound_gaps(path: Path, rows: list[dict[str, object]]) -> dict[str, object]:
    fields = [
        "m",
        "candidate_cost",
        "lower_bound",
        "gap",
        "platform_range_start",
        "platform_range_end",
        "family",
    ]
    minimum: tuple[Decimal, int] | None = None
    maximum: tuple[Decimal, int] | None = None
    total = Decimal(0)
    count = 0
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in rows:
            for m in range(int(row["range_start"]), int(row["range_end"]) + 1):
                lower = (Decimal(1) + Decimal(1 + 8 * m).sqrt()) / Decimal(2)
                gap = row["cost"] - lower
                writer.writerow(
                    {
                        "m": m,
                        "candidate_cost": format(row["cost"], "f"),
                        "lower_bound": format(lower, "f"),
                        "gap": format(gap, "f"),
                        "platform_range_start": row["range_start"],
                        "platform_range_end": row["range_end"],
                        "family": row["family"],
                    }
                )
                if minimum is None or gap < minimum[0]:
                    minimum = (gap, m)
                if maximum is None or gap > maximum[0]:
                    maximum = (gap, m)
                total += gap
                count += 1
    return {
        "formula": "(1+sqrt(1+8M))/2",
        "minimum_gap_decimal": format(minimum[0], "f") if minimum else None,
        "minimum_gap_m": minimum[1] if minimum else None,
        "maximum_gap_decimal": format(maximum[0], "f") if maximum else None,
        "maximum_gap_m": maximum[1] if maximum else None,
        "mean_gap_decimal": format(total / count, "f") if count else None,
        "target_count": count,
    }


def write_candidate_score_gaps(path: Path, rows: list[dict[str, object]]) -> dict[str, object]:
    """Gap at the construction's *actual score*, distinct from threshold gap."""
    fields = [
        "range_start",
        "range_end",
        "candidate_score",
        "candidate_cost",
        "lower_bound_at_candidate_score",
        "gap",
        "family",
        "cost_expression",
    ]
    emitted = []
    for row in rows:
        score = int(row["score"])
        lower = (Decimal(1) + Decimal(1 + 8 * score).sqrt()) / Decimal(2)
        emitted.append(
            {
                "range_start": row["range_start"],
                "range_end": row["range_end"],
                "candidate_score": score,
                "candidate_cost": row["cost"],
                "lower_bound_at_candidate_score": lower,
                "gap": row["cost"] - lower,
                "family": row["family"],
                "cost_expression": row["cost_expression"],
            }
        )
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for row in sorted(emitted, key=lambda item: item["gap"], reverse=True):
            writer.writerow(
                {
                    key: format(value, "f") if isinstance(value, Decimal) else value
                    for key, value in row.items()
                }
            )
    if not emitted:
        return {}
    maximum = max(emitted, key=lambda item: item["gap"])
    minimum = min(emitted, key=lambda item: item["gap"])
    return {
        "maximum_gap_decimal": format(maximum["gap"], "f"),
        "maximum_gap_candidate_score": maximum["candidate_score"],
        "maximum_gap_range": [maximum["range_start"], maximum["range_end"]],
        "maximum_gap_family": maximum["family"],
        "maximum_gap_expression": maximum["cost_expression"],
        "minimum_gap_decimal": format(minimum["gap"], "f"),
        "minimum_gap_candidate_score": minimum["candidate_score"],
    }


def prefix_rows(path: Path, prefix_max: int) -> dict[int, dict[str, str]]:
    rows: dict[int, dict[str, str]] = {}
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            m = int(row["m"])
            if m > prefix_max:
                break
            rows[m] = row
    return rows


def write_prefix_changes(
    path: Path,
    old_path: Path | None,
    new_path: Path,
    prefix_max: int,
) -> dict[str, object]:
    fields = [
        "m",
        "change",
        "old_cost",
        "new_cost",
        "old_expression",
        "new_expression",
        "old_method",
        "new_method",
    ]
    if old_path is None:
        with _ws.output_path(path).open("w", newline="", encoding="utf-8") as handle:
            csv.DictWriter(handle, fieldnames=fields).writeheader()
        range_path = path.with_name("prefix_change_ranges.csv")
        with _ws.output_path(range_path).open("w", newline="", encoding="utf-8") as handle:
            csv.writer(handle).writerow(["range_start", "range_end", *fields[1:]])
        return {"compared": False}
    old, new = prefix_rows(old_path, prefix_max), prefix_rows(new_path, prefix_max)
    changes = []
    cost_changes = 0
    representation_changes = 0
    comparison_tolerance = Decimal("1e-70")
    for m in range(prefix_max + 1):
        before, after = old[m], new[m]
        old_cost, new_cost = Decimal(before["cost_decimal"]), Decimal(after["cost_decimal"])
        delta = new_cost - old_cost
        if delta < -comparison_tolerance:
            change = "cost_improved"
            cost_changes += 1
        elif delta > comparison_tolerance:
            change = "cost_regressed"
            cost_changes += 1
        elif (
            before["cost_expression"] != after["cost_expression"]
            or before["method"] != after["method"]
        ):
            change = "equal_cost_representative_changed"
            representation_changes += 1
        else:
            continue
        changes.append(
            {
                "m": m,
                "change": change,
                "old_cost": before["cost_decimal"],
                "new_cost": after["cost_decimal"],
                "old_expression": before["cost_expression"],
                "new_expression": after["cost_expression"],
                "old_method": before["method"],
                "new_method": after["method"],
            }
        )
    with _ws.output_path(path).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(changes)
    grouped = []
    for change in changes:
        signature = tuple(change[field] for field in fields[1:])
        if (
            grouped
            and change["m"] == grouped[-1]["range_end"] + 1
            and signature == grouped[-1]["signature"]
        ):
            grouped[-1]["range_end"] = change["m"]
        else:
            grouped.append(
                {
                    "range_start": change["m"],
                    "range_end": change["m"],
                    "signature": signature,
                    "row": change,
                }
            )
    range_fields = ["range_start", "range_end", *fields[1:]]
    with _ws.output_path(path.with_name("prefix_change_ranges.csv")).open(
        "w", newline="", encoding="utf-8"
    ) as handle:
        writer = csv.DictWriter(handle, fieldnames=range_fields)
        writer.writeheader()
        for group in grouped:
            writer.writerow(
                {
                    "range_start": group["range_start"],
                    "range_end": group["range_end"],
                    **{key: group["row"][key] for key in fields[1:]},
                }
            )
    return {
        "compared": True,
        "prefix_max": prefix_max,
        "cost_change_target_count": cost_changes,
        "equal_cost_representative_change_target_count": representation_changes,
        "rows_in_change_file": len(changes),
        "grouped_change_range_count": len(grouped),
    }


def main() -> None:
    args = parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out).mkdir(parents=True, exist_ok=True)
    rows = load_steps(args.steps)
    write_platform_catalog(args.out / "platform_catalog.csv", rows)
    narrowest = write_narrow_gaps(args.out / "narrowest_adjacent_cost_gaps.csv", rows)
    bound_summary = write_lower_bound_gaps(args.out / "lower_bound_gaps.csv", rows)
    candidate_score_gap_summary = write_candidate_score_gaps(
        args.out / "candidate_score_gaps.csv", rows
    )
    prefix_summary = write_prefix_changes(
        args.out / "prefix_changes.csv",
        args.old_prefix,
        args.candidates,
        args.prefix_max,
    )

    by_family = Counter(str(row["family"]) for row in rows)
    by_kind = Counter(str(row["kind"]) for row in rows)
    by_method = Counter(str(row["method"]) for row in rows)
    by_source = Counter(str(row["source"]) for row in rows)
    denominators: dict[str, dict[str, object]] = {}
    alphabets: dict[str, dict[str, object]] = {}
    tail_by_family: dict[str, int] = defaultdict(int)
    first_tail_above_six = None
    max_tail = 0
    max_distinct = 0
    for row in rows:
        family = str(row["family"])
        tail = int(row["tail_count"])
        tail_by_family[family] = max(tail_by_family[family], tail)
        max_tail = max(max_tail, tail)
        max_distinct = max(max_distinct, int(row["distinct_types"]))
        if tail > 6 and first_tail_above_six is None:
            first_tail_above_six = {
                "range_start": row["range_start"],
                "range_end": row["range_end"],
                "family": family,
                "tail_count": tail,
            }
        denominator = row["canonical_denominator"]
        if denominator != "":
            key = str(denominator)
            if key not in denominators:
                denominators[key] = {
                    "first_range_start": row["range_start"],
                    "first_range_end": row["range_end"],
                    "source": row["source"],
                }
        alphabet = str(row["alphabet"])
        if alphabet not in alphabets:
            alphabets[alphabet] = {
                "first_range_start": row["range_start"],
                "first_range_end": row["range_end"],
                "family": family,
                "source": row["source"],
            }

    summary = {
        "m_max": rows[-1]["range_end"] if rows else 0,
        "platform_count": len(rows),
        "input_sha256": {
            "steps": sha256(args.steps),
            "candidates": sha256(args.candidates),
            **({"old_prefix": sha256(args.old_prefix)} if args.old_prefix else {}),
        },
        "platforms_by_family": dict(sorted(by_family.items())),
        "platforms_by_kind": dict(sorted(by_kind.items())),
        "platforms_by_method": dict(sorted(by_method.items())),
        "platforms_by_source": dict(sorted(by_source.items())),
        "first_denominator_events": denominators,
        "first_alphabet_events": alphabets,
        "modal_tail_structure": {
            "maximum_tail_count": max_tail,
            "maximum_distinct_types": max_distinct,
            "first_tail_above_six": first_tail_above_six,
            "maximum_tail_by_family": dict(sorted(tail_by_family.items())),
        },
        "narrowest_adjacent_cost_gap": narrowest,
        "rigorous_lower_bound_gap": bound_summary,
        "candidate_actual_score_lower_bound_gap": candidate_score_gap_summary,
        "prefix_comparison": prefix_summary,
        "caveat": "Structural statistics describe the candidate envelope, not a proof of global optimality.",
    }
    _ws.output_path(args.out / "frontier_stats.json").write_text(
        json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
