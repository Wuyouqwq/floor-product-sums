"""Versioned row schemas and exact serializers for frontier artifacts.

The compact common CSV contains a decimal display cost, so the JSONL form also
stores ``l**2/d`` as an integer ratio.  The merged JSONL keeps the Decimal cost
string and construction object; its CSV is a projection of that JSONL.
"""

from __future__ import annotations

import json
import math
from typing import Any, Mapping, Sequence, TextIO

COMMON_STEPS_FIELDS = (
    "range_start",
    "range_end",
    "candidate_score",
    "cost",
    "d",
    "l",
    "levels",
    "support",
    "main_part",
    "main_count",
    "defect_count",
    "method",
)
COMMON_JSONL_FIELDS = (
    "range_start",
    "range_end",
    "score",
    "cost_squared",
    "construction",
    "search",
)
MERGED_CSV_FIELDS = (
    "range_start",
    "range_end",
    "candidate_score",
    "cost_decimal",
    "cost_expression",
    "kind",
    "method",
    "source",
    "construction_json",
)
PLATFORM_CATALOG_FIELDS = (
    "range_start",
    "range_end",
    "candidate_score",
    "cost_decimal",
    "family",
    "source",
    "tail",
    "types",
    "denominator",
    "alphabet",
    "cost_expression",
)


def type_floor_weights(denominator: int, levels: Sequence[tuple[int, int]]) -> list[list[int]]:
    """Return the ordered type-pair floor weights for compressed common levels."""
    weights: list[list[int]] = []
    for i, (part, count) in enumerate(levels):
        if count >= 2:
            weights.append([i, i, part * part // denominator])
        for j, (other, _) in enumerate(levels[i + 1 :], i + 1):
            weights.append([i, j, part * other // denominator])
    return weights


def parse_common_levels(value: str) -> tuple[tuple[int, int], ...]:
    """Parse the compact ``part:multiplicity`` CSV cell without losing integers."""
    levels: list[tuple[int, int]] = []
    previous_part: int | None = None
    for item in value.split():
        parts = item.split(":")
        if len(parts) != 2:
            raise ValueError(f"invalid common levels cell: {value!r}")
        part, count = map(int, parts)
        if part <= 0 or count <= 0 or (previous_part is not None and part >= previous_part):
            raise ValueError(f"common levels must be positive and strictly descending: {value!r}")
        levels.append((part, count))
        previous_part = part
    if not levels:
        raise ValueError("common levels cell is empty")
    return tuple(levels)


def common_score(denominator: int, levels: Sequence[tuple[int, int]]) -> int:
    """Compute the integer floor-pair score using Python's unbounded integers."""
    score = 0
    for i, (part, count) in enumerate(levels):
        score += (part * part // denominator) * count * (count - 1) // 2
        for other, other_count in levels[i + 1 :]:
            score += (part * other // denominator) * count * other_count
    return score


def common_frontier_record(
    *,
    start: int,
    end: int,
    denominator: int,
    numerator: int,
    score: int,
    levels: Sequence[tuple[int, int]],
    method: str,
    main_part: int,
    main_count: int,
    defect_count: int,
) -> dict[str, Any]:
    """Build the canonical common-frontier JSONL object from exact integers."""
    levels = tuple(levels)
    if denominator <= 0 or numerator <= 0 or score <= 0 or start <= 0 or end < start or end > score:
        raise ValueError("invalid common frontier interval or cost parameters")
    support = sum(count for _, count in levels)
    if defect_count < 0 or main_count <= 0 or main_part <= 0:
        raise ValueError("invalid common frontier search metadata")
    return {
        "range_start": start,
        "range_end": end,
        "score": score,
        "cost_squared": f"{numerator * numerator}/{denominator}",
        "construction": {
            "kind": "common_denominator_levels",
            "denominator": denominator,
            "levels": [{"part": part, "multiplicity": count} for part, count in levels],
            "type_floor_weights": type_floor_weights(denominator, levels),
        },
        "search": {
            "method": method,
            "main_part": main_part,
            "main_count": main_count,
            "defect_count": defect_count,
            "support": support,
        },
    }


def common_step_row(
    *,
    start: int,
    end: int,
    denominator: int,
    numerator: int,
    score: int,
    levels: Sequence[tuple[int, int]],
    method: str,
    main_part: int,
    main_count: int,
    defect_count: int,
) -> dict[str, Any]:
    """Build the stable 12-column human-readable common steps CSV row."""
    levels = tuple(levels)
    return {
        "range_start": start,
        "range_end": end,
        "candidate_score": score,
        "cost": f"{numerator / math.sqrt(denominator):.15f}",
        "d": denominator,
        "l": numerator,
        "levels": " ".join(f"{part}:{count}" for part, count in levels),
        "support": sum(count for _, count in levels),
        "main_part": main_part,
        "main_count": main_count,
        "defect_count": defect_count,
        "method": method,
    }


def common_jsonl_record_from_csv(row: Mapping[str, str]) -> dict[str, Any]:
    """Validate and convert one canonical common steps CSV row to JSONL."""
    denominator, numerator = int(row["d"]), int(row["l"])
    levels = parse_common_levels(row["levels"])
    score = int(row["candidate_score"])
    support = sum(count for _, count in levels)
    if sum(part * count for part, count in levels) != numerator:
        raise ValueError("common numerator does not match levels")
    if int(row["support"]) != support:
        raise ValueError("common support does not match levels")
    defect_count = int(row["defect_count"])
    main_part, main_count = int(row["main_part"]), int(row["main_count"])
    counts = dict(levels)
    if main_part not in counts or counts[main_part] != main_count or main_count <= 0:
        raise ValueError("common main-part metadata is inconsistent")
    if any(count > main_count for part, count in levels if part != main_part):
        raise ValueError("common main part is not modal")
    if support - main_count != defect_count:
        raise ValueError("common defect count does not match levels")
    if common_score(denominator, levels) != score:
        raise ValueError("common score does not match levels")
    return common_frontier_record(
        start=int(row["range_start"]),
        end=int(row["range_end"]),
        denominator=denominator,
        numerator=numerator,
        score=score,
        levels=levels,
        method=row["method"],
        main_part=main_part,
        main_count=main_count,
        defect_count=defect_count,
    )


def merged_csv_row(row: Mapping[str, Any]) -> dict[str, Any]:
    """Project one merged JSONL record to its exact stable CSV representation."""
    result = {field: row[field] for field in MERGED_CSV_FIELDS[:-1]}
    result["construction_json"] = json.dumps(row["construction"], separators=(",", ":"))
    return result


def merged_frontier_records(
    *,
    start: int,
    end: int,
    candidate: Any,
    precision_digits: int,
) -> tuple[dict[str, Any], dict[str, Any]]:
    """Build the shared merged CSV/JSONL representations without float costs."""
    construction = candidate.construction
    csv_row = {
        "range_start": start,
        "range_end": end,
        "candidate_score": candidate.score,
        "cost_decimal": format(candidate.cost, "f"),
        "cost_expression": candidate.expression,
        "kind": candidate.kind,
        "method": candidate.method,
        "source": candidate.source,
        "construction_json": json.dumps(construction, separators=(",", ":")),
    }
    json_row = {
        **{key: value for key, value in csv_row.items() if key != "construction_json"},
        "construction": construction,
        "comparison_precision_digits": precision_digits,
    }
    return csv_row, json_row


def write_merged_frontier_record(
    csv_writer: Any,
    jsonl_handle: TextIO,
    *,
    start: int,
    end: int,
    candidate: Any,
    precision_digits: int,
) -> None:
    csv_row, json_row = merged_frontier_records(
        start=start,
        end=end,
        candidate=candidate,
        precision_digits=precision_digits,
    )
    csv_writer.writerow(csv_row)
    jsonl_handle.write(json.dumps(json_row, separators=(",", ":")) + "\n")


def write_common_frontier_record(
    csv_writer: Any,
    jsonl_handle: TextIO,
    *,
    start: int,
    end: int,
    candidate: Any,
    method: str,
) -> None:
    """Serialize one common platform consistently for in-memory and k-way paths."""
    csv_writer.writerow(
        common_step_row(
            start=start,
            end=end,
            denominator=candidate.d,
            numerator=candidate.l,
            score=candidate.score,
            levels=candidate.levels,
            method=method,
            main_part=candidate.main_part,
            main_count=candidate.main_count,
            defect_count=candidate.defect_count,
        )
    )
    payload = common_frontier_record(
        start=start,
        end=end,
        denominator=candidate.d,
        numerator=candidate.l,
        score=candidate.score,
        levels=candidate.levels,
        method=method,
        main_part=candidate.main_part,
        main_count=candidate.main_count,
        defect_count=candidate.defect_count,
    )
    jsonl_handle.write(json.dumps(payload, separators=(",", ":")) + "\n")


def canonical_denominator(denominator: int, values: Sequence[int]) -> tuple[int, list[int]]:
    """Normalize a common construction by a shared integer scale and square."""
    common = math.gcd(*values) if values else 1
    scale = 1
    for candidate in range(2, math.isqrt(denominator) + 1):
        if common % candidate == 0 and denominator % (candidate * candidate) == 0:
            scale = candidate
    if scale > 1:
        return denominator // (scale * scale), [value // scale for value in values]
    return denominator, list(values)


def frontier_structure(construction: Mapping[str, Any]) -> dict[str, Any]:
    """Return the family fields used by compact_frontier_stats' catalog."""
    kind = construction["kind"]
    if kind == "common_denominator_levels":
        denominator = int(construction["denominator"])
        levels = construction["levels"]
        values = [int(row["part"]) for row in levels]
        counts = [int(row["multiplicity"]) for row in levels]
        denominator, values = canonical_denominator(denominator, values)
        support = sum(counts)
        return {
            "family": f"common_d{denominator}",
            "denominator": denominator,
            "alphabet": f"d{denominator}:" + ",".join(map(str, sorted(values))),
            "support": support,
            "types": len(levels),
            "tail": support - max(counts),
        }
    types = construction["types"]
    counts = [int(row["multiplicity"]) for row in types]
    roots = sorted(
        {
            int(row["coordinate"]["radicand"])
            for row in types
            if row.get("coordinate", {}).get("kind") == "sqrt"
        }
    )
    support = sum(counts)
    return {
        "family": "mixed_sqrt_" + "_".join(map(str, roots)),
        "denominator": "",
        "alphabet": "mixed:" + ",".join(map(str, roots)),
        "support": support,
        "types": len(types),
        "tail": support - max(counts),
    }
