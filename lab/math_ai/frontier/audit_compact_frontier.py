#!/usr/bin/env python3
"""Independent exact audit for compact floor-pair candidate frontiers.

The merger deliberately trusts scores supplied by external streams.  This
script does not: it recomputes every common-denominator and mixed-radical
score from the construction, verifies every stored mixed type weight by exact
integer arithmetic, recomputes costs at high Decimal precision, and checks the
compact interval envelope.  It can additionally compare bounded-defect caps
after removing the method label and compare two compact frontier prefixes.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.workspace import input_sha256 as sha256

import argparse
import csv
import hashlib
import json
import math
from decimal import Decimal, getcontext
from fractions import Fraction
from pathlib import Path


def coordinate_form(coordinate: dict[str, object]) -> tuple[Fraction, int]:
    """Return c,r for the positive coordinate c*sqrt(r)."""
    kind = coordinate["kind"]
    radicand = int(coordinate["radicand"])
    if kind == "sqrt":
        return Fraction(1), radicand
    if kind == "rational_over_sqrt":
        return Fraction(int(coordinate["numerator"]), radicand), radicand
    raise ValueError(("unknown coordinate kind", kind))


def exact_product_floor(left: dict[str, object], right: dict[str, object]) -> int:
    lc, lr = coordinate_form(left)
    rc, rr = coordinate_form(right)
    square = lc * lc * rc * rc * lr * rr
    return math.isqrt(square.numerator // square.denominator)


def coordinate_decimal(coordinate: dict[str, object]) -> Decimal:
    coefficient, radicand = coordinate_form(coordinate)
    return (
        Decimal(coefficient.numerator) / Decimal(coefficient.denominator) * Decimal(radicand).sqrt()
    )


def audit_common(construction: dict[str, object]) -> tuple[int, Decimal]:
    denominator = int(construction["denominator"])
    levels = construction["levels"]
    score = 0
    total = 0
    for index, row in enumerate(levels):
        part = int(row["part"])
        count = int(row["multiplicity"])
        if part <= 0 or count <= 0:
            raise ValueError(("nonpositive common level", row))
        total += part * count
        score += (part * part // denominator) * count * (count - 1) // 2
        for other in levels[index + 1 :]:
            score += (part * int(other["part"]) // denominator) * count * int(other["multiplicity"])
    return score, Decimal(total) / Decimal(denominator).sqrt()


def audit_mixed(construction: dict[str, object]) -> tuple[int, Decimal]:
    types = construction["types"]
    counts = [int(row["multiplicity"]) for row in types]
    coordinates = [row["coordinate"] for row in types]
    supplied: dict[tuple[int, int], int] = {}
    for edge in construction["type_floor_weights"]:
        i, j, weight = map(int, edge)
        key = (min(i, j), max(i, j))
        if key in supplied:
            raise ValueError(("duplicate mixed weight", key))
        supplied[key] = weight

    for (i, j), actual in supplied.items():
        if not (0 <= i <= j < len(types)):
            raise ValueError(("mixed weight index out of range", i, j))
        expected = exact_product_floor(coordinates[i], coordinates[j])
        if actual != expected:
            raise ValueError(("mixed weight mismatch", i, j, actual, expected))

    score = 0
    for i in range(len(types)):
        if counts[i] <= 0:
            raise ValueError(("nonpositive mixed multiplicity", types[i]))
        for j in range(i, len(types)):
            expected = exact_product_floor(coordinates[i], coordinates[j])
            actual = supplied.get((i, j))
            factor = counts[i] * (counts[i] - 1) // 2 if i == j else counts[i] * counts[j]
            # Streams may omit a diagonal edge when its multiplicity is one;
            # then the coefficient is zero and it cannot affect the score.
            if factor and actual != expected:
                raise ValueError(("mixed weight mismatch", i, j, actual, expected))
            score += expected * factor

    cost = sum(
        (
            Decimal(count) * coordinate_decimal(coordinate)
            for count, coordinate in zip(counts, coordinates, strict=True)
        ),
        Decimal(0),
    )
    return score, cost


def audit_construction(construction: dict[str, object]) -> tuple[int, Decimal]:
    kind = construction["kind"]
    if kind == "common_denominator_levels":
        return audit_common(construction)
    if kind == "mixed_radical_types":
        return audit_mixed(construction)
    raise ValueError(("unknown construction kind", kind))


def load_compact(path: Path) -> list[dict[str, object]]:
    rows = []
    with _ws.open_input(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            row = json.loads(line)
            row["_line"] = line_number
            rows.append(row)
    return rows


def iter_compact(path: Path):
    """Yield compact rows without retaining the multi-million-row file."""
    with _ws.open_input(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            if not line.strip():
                continue
            row = json.loads(line)
            row["_line"] = line_number
            yield row


def audit_merged(
    path: Path, tolerance: Decimal
) -> tuple[list[dict[str, object]], dict[str, object]]:
    rows = load_compact(path)
    if not rows:
        raise ValueError("empty compact frontier")
    expected_start = 1
    previous_cost: Decimal | None = None
    common_count = 0
    mixed_count = 0
    a6_rows = []
    for row in rows:
        start, end = int(row["range_start"]), int(row["range_end"])
        if start != expected_start or end < start:
            raise ValueError(("range discontinuity", row["_line"], expected_start, start, end))
        expected_start = end + 1
        claimed_score = int(row["candidate_score"])
        if claimed_score < end:
            raise ValueError(("candidate undershoots range", row["_line"], claimed_score, end))
        exact_score, exact_cost = audit_construction(row["construction"])
        if exact_score != claimed_score:
            raise ValueError(("score mismatch", row["_line"], exact_score, claimed_score))
        stored_cost = Decimal(row["cost_decimal"])
        if abs(exact_cost - stored_cost) > tolerance:
            raise ValueError(("cost mismatch", row["_line"], exact_cost, stored_cost))
        if previous_cost is not None and not stored_cost > previous_cost:
            raise ValueError(
                ("non-increasing platform cost", row["_line"], previous_cost, stored_cost)
            )
        previous_cost = stored_cost
        if row["construction"]["kind"] == "common_denominator_levels":
            common_count += 1
        else:
            mixed_count += 1
        if claimed_score == 4_340_975:
            a6_rows.append(
                {
                    "range_start": start,
                    "range_end": end,
                    "range_length": end - start + 1,
                    "cost_expression": row["cost_expression"],
                    "source": row["source"],
                    "score_exact": exact_score,
                }
            )
    return rows, {
        "path": str(path.resolve()),
        "sha256": sha256(path),
        "platform_count": len(rows),
        "m_max": int(rows[-1]["range_end"]),
        "construction_counts": {"common": common_count, "mixed": mixed_count},
        "range_partition_exact": True,
        "strict_cost_order": True,
        "all_scores_exact": True,
        "all_mixed_floor_weights_exact": True,
        "all_costs_match_within": format(tolerance, "E"),
        "A6_s2075_rows": a6_rows,
    }


def audit_merged_streaming(path: Path, tolerance: Decimal) -> dict[str, object]:
    """Audit a compact frontier in constant memory and hash it in the same pass."""
    expected_start = 1
    previous_cost: Decimal | None = None
    common_count = 0
    mixed_count = 0
    platform_count = 0
    a6_rows = []
    digest = hashlib.sha256()
    with _ws.open_input(path, "rb") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            digest.update(raw_line)
            if not raw_line.strip():
                continue
            row = json.loads(raw_line)
            platform_count += 1
            start, end = int(row["range_start"]), int(row["range_end"])
            if start != expected_start or end < start:
                raise ValueError(("range discontinuity", line_number, expected_start, start, end))
            expected_start = end + 1
            claimed_score = int(row["candidate_score"])
            if claimed_score < end:
                raise ValueError(("candidate undershoots range", line_number, claimed_score, end))
            exact_score, exact_cost = audit_construction(row["construction"])
            if exact_score != claimed_score:
                raise ValueError(("score mismatch", line_number, exact_score, claimed_score))
            stored_cost = Decimal(row["cost_decimal"])
            if abs(exact_cost - stored_cost) > tolerance:
                raise ValueError(("cost mismatch", line_number, exact_cost, stored_cost))
            if previous_cost is not None and not stored_cost > previous_cost:
                raise ValueError(
                    ("non-increasing platform cost", line_number, previous_cost, stored_cost)
                )
            previous_cost = stored_cost
            if row["construction"]["kind"] == "common_denominator_levels":
                common_count += 1
            else:
                mixed_count += 1
            if claimed_score == 4_340_975:
                a6_rows.append(
                    {
                        "range_start": start,
                        "range_end": end,
                        "range_length": end - start + 1,
                        "cost_expression": row["cost_expression"],
                        "source": row["source"],
                        "score_exact": exact_score,
                    }
                )
    if not platform_count:
        raise ValueError("empty compact frontier")
    return {
        "path": str(path.resolve()),
        "sha256": digest.hexdigest(),
        "platform_count": platform_count,
        "m_max": expected_start - 1,
        "construction_counts": {"common": common_count, "mixed": mixed_count},
        "range_partition_exact": True,
        "strict_cost_order": True,
        "all_scores_exact": True,
        "all_mixed_floor_weights_exact": True,
        "all_costs_match_within": format(tolerance, "E"),
        "A6_s2075_rows": a6_rows,
    }


def normalized_common_rows(path: Path) -> list[tuple[object, ...]]:
    result = []
    with _ws.open_input(path, newline="", encoding="utf-8") as handle:
        for row in csv.DictReader(handle):
            result.append(
                tuple(
                    row[key]
                    for key in (
                        "range_start",
                        "range_end",
                        "candidate_score",
                        "d",
                        "l",
                        "levels",
                        "support",
                        "main_part",
                        "main_count",
                        "defect_count",
                    )
                )
            )
    return result


def compare_caps(paths: list[Path]) -> dict[str, object]:
    if not paths:
        return {"compared": False}
    baseline = normalized_common_rows(paths[0])
    comparisons = []
    all_identical = True
    for path in paths[1:]:
        current = normalized_common_rows(path)
        first_difference = None
        for index, (left, right) in enumerate(zip(baseline, current, strict=False)):
            if left != right:
                first_difference = {"index": index, "baseline": left, "current": right}
                break
        identical = len(baseline) == len(current) and first_difference is None
        all_identical &= identical
        comparisons.append(
            {
                "path": str(path.resolve()),
                "rows": len(current),
                "identical_to_baseline_ignoring_method_and_float_cost": identical,
                "first_difference": first_difference,
            }
        )
    return {
        "compared": True,
        "baseline": str(paths[0].resolve()),
        "baseline_rows": len(baseline),
        "all_identical": all_identical,
        "comparisons": comparisons,
    }


def compare_prefix(
    old_rows: list[dict[str, object]], new_rows: list[dict[str, object]], tolerance: Decimal
) -> dict[str, object]:
    limit = int(old_rows[-1]["range_end"])
    i = j = 0
    differences = []
    intervals_checked = 0
    while i < len(old_rows) and j < len(new_rows) and int(old_rows[i]["range_start"]) <= limit:
        left, right = old_rows[i], new_rows[j]
        start = max(int(left["range_start"]), int(right["range_start"]))
        end = min(int(left["range_end"]), int(right["range_end"]), limit)
        if start <= end:
            intervals_checked += 1
            delta = Decimal(left["cost_decimal"]) - Decimal(right["cost_decimal"])
            if abs(delta) > tolerance:
                differences.append({"range": [start, end], "cost_delta": format(delta, "f")})
                if len(differences) >= 20:
                    break
        if int(left["range_end"]) <= int(right["range_end"]):
            i += 1
        else:
            j += 1
    return {
        "prefix_max": limit,
        "overlap_intervals_checked": intervals_checked,
        "costs_identical_within_tolerance": not differences,
        "tolerance": format(tolerance, "E"),
        "first_differences": differences,
    }


def compare_prefix_streaming(
    old_path: Path, new_path: Path, tolerance: Decimal
) -> dict[str, object]:
    """Compare compact interval costs without materializing either frontier."""
    old_iter = iter_compact(old_path)
    new_iter = iter_compact(new_path)
    try:
        left = next(old_iter)
        right = next(new_iter)
    except StopIteration as exc:
        raise ValueError("empty compact frontier in prefix comparison") from exc
    differences = []
    intervals_checked = 0
    prefix_max = 0
    while True:
        left_start, left_end = int(left["range_start"]), int(left["range_end"])
        right_start, right_end = int(right["range_start"]), int(right["range_end"])
        start = max(left_start, right_start)
        end = min(left_end, right_end)
        if start <= end:
            intervals_checked += 1
            prefix_max = max(prefix_max, end)
            delta = Decimal(left["cost_decimal"]) - Decimal(right["cost_decimal"])
            if abs(delta) > tolerance and len(differences) < 20:
                differences.append({"range": [start, end], "cost_delta": format(delta, "f")})
        if left_end <= right_end:
            try:
                left = next(old_iter)
            except StopIteration:
                break
        else:
            try:
                right = next(new_iter)
            except StopIteration as exc:
                raise ValueError(("new frontier ends before old prefix", prefix_max)) from exc
    return {
        "prefix_max": prefix_max,
        "overlap_intervals_checked": intervals_checked,
        "costs_identical_within_tolerance": not differences,
        "tolerance": format(tolerance, "E"),
        "first_differences": differences,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--merged", type=Path, required=True)
    parser.add_argument("--common-cap", type=Path, action="append", default=[])
    parser.add_argument("--old-prefix", type=Path)
    parser.add_argument("--precision", type=int, default=180)
    parser.add_argument("--tolerance", default="1e-110")
    parser.add_argument(
        "--streaming", action="store_true", help="audit and compare in constant memory"
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = args.precision
    tolerance = Decimal(args.tolerance)

    if args.streaming:
        new_rows = None
        merged_summary = audit_merged_streaming(args.merged, tolerance)
    else:
        new_rows, merged_summary = audit_merged(args.merged, tolerance)
    result = {
        "precision_digits": args.precision,
        "merged_audit": merged_summary,
        "bounded_cap_comparison": compare_caps(args.common_cap),
    }
    if args.old_prefix:
        if args.streaming:
            old_summary = audit_merged_streaming(args.old_prefix, tolerance)
            prefix_comparison = compare_prefix_streaming(args.old_prefix, args.merged, tolerance)
        else:
            old_rows, old_summary = audit_merged(args.old_prefix, tolerance)
            prefix_comparison = compare_prefix(old_rows, new_rows, tolerance)
        result["old_prefix_audit"] = old_summary
        result["prefix_comparison"] = prefix_comparison
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
