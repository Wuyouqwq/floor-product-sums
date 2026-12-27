"""Audit known M<=1000 witnesses against the triple-core/two-tail alphabet.

This is a representation audit, not a completeness or global-optimality proof.
It normalizes common-denominator witnesses exactly and checks that every
recognized triple-core witness is present in the independently generated
restricted product+triple envelope.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_report_io import write_json_report

from collections import Counter
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import math
from pathlib import Path
import re

HERE = _ws.data_dir("results")
SOURCE = HERE / "fixed_n5_candidates_m1000_d4000_k28.csv"
RESTRICTED = HERE / "fixed_n5_product_triple_m100000.csv"
OUTPUT = HERE / "fixed_n5_triple_known_witness_audit.json"


def normalize_common(description: str) -> list[tuple[int, int, int, int, int]]:
    """Return all exact (a,s,k,u,v) triple normalizations of a common row."""
    match = re.fullmatch(r"common:d=(\d+):q=([0-9,]+)", description)
    if not match:
        return []
    d = int(match.group(1))
    parts = [int(item) for item in match.group(2).split(",")]
    results: set[tuple[int, int, int, int, int]] = set()
    for p in set(parts):
        if parts.count(p) < 3 or p * p % d:
            continue
        a = p * p // d
        remaining = list(parts)
        for _ in range(3):
            remaining.remove(p)
        if len(remaining) != 2:
            raise AssertionError(remaining)
        if any(t * p % d for t in remaining):
            continue
        b, c = (t * p // d for t in remaining)
        u, v = sorted((b - a, c - a))
        s = u + v
        k = (u * v) // a
        results.add((a, s, k, u, v))
    return sorted(results)


def exact_score(parameters: tuple[int, int, int, int, int]) -> int:
    a, s, k, u, v = parameters
    assert a > 0 and a + u >= 0 and a + v >= 0
    assert s == u + v and k == (u * v) // a
    return 10 * a + 4 * s + k


def squared_cost(parameters: tuple[int, int, int, int, int]) -> tuple[int, int]:
    a, s, _, _, _ = parameters
    return (5 * a + s) ** 2, a


def parse_restricted(description: str) -> tuple[int, int] | None:
    match = re.fullmatch(
        r"triple_core:a=(-?\d+):s=(-?\d+):k=(-?\d+):u=(-?\d+):v=(-?\d+)", description
    )
    if match:
        return squared_cost(tuple(map(int, match.groups())))
    match = re.fullmatch(r"product4\+1:a=(\d+):c=(\d+)", description)
    if match:
        a, c = map(int, match.groups())
        # H=(5a+N)/(2sqrt(a)), N=3a+2c.
        return (8 * a + 2 * c) ** 2, 4 * a
    raise ValueError(description)


def main() -> None:
    source_rows = list(csv.DictReader(_ws.open_input(SOURCE, encoding="utf-8", newline="")))
    restricted_rows = {
        int(row["M"]): row
        for row in csv.DictReader(_ws.open_input(RESTRICTED, encoding="utf-8", newline=""))
        if int(row["M"]) <= 1000
    }
    recognized = []
    failures = []
    k_counts: Counter[int] = Counter()
    envelope_relations: Counter[str] = Counter()
    restricted_kinds: Counter[str] = Counter()
    for row in source_rows:
        m = int(row["M"])
        if m % 2 == 0:
            continue
        normalizations = normalize_common(row["construction"])
        if not normalizations:
            continue
        exact = int(row["construction_score"])
        valid = []
        for parameters in normalizations:
            score = exact_score(parameters)
            if score != exact:
                failures.append(
                    {"M": m, "parameters": parameters, "error": f"score {score}!={exact}"}
                )
                continue
            valid.append(parameters)
            k_counts[parameters[2]] += 1
        if not valid:
            continue
        target_cost = squared_cost(valid[0])
        if any(
            squared_cost(parameters)[0] * target_cost[1]
            != target_cost[0] * squared_cost(parameters)[1]
            for parameters in valid
        ):
            failures.append({"M": m, "error": "multiple normalizations have different costs"})
        restricted = restricted_rows[m]
        restricted_cost = parse_restricted(restricted["construction"])
        cross = target_cost[0] * restricted_cost[1] - restricted_cost[0] * target_cost[1]
        relation = "equal" if cross == 0 else ("known_better" if cross < 0 else "restricted_better")
        envelope_relations[relation] += 1
        restricted_kinds[restricted["kind"]] += 1
        recognized.append(
            {
                "M": m,
                "score": exact,
                "parameters": valid[0],
                "known_k": valid[0][2],
                "restricted_kind": restricted["kind"],
                "restricted_exact_score": int(restricted["exact_score"]),
                "relation": relation,
            }
        )

    result = {
        "scope": "odd rows of fixed_n5_candidates_m1000_d4000_k28.csv representable as triple-core/two-tail",
        "recognized_rows": len(recognized),
        "recognized_range": [recognized[0]["M"], recognized[-1]["M"]],
        "known_k_histogram": {str(key): value for key, value in sorted(k_counts.items())},
        "relation_to_restricted_envelope": dict(sorted(envelope_relations.items())),
        "restricted_threshold_kind_on_recognized_rows": dict(sorted(restricted_kinds.items())),
        "failures": failures,
        "all_exactly_reconstructed": not failures,
        "recognized": recognized,
        "source_sha256": hashlib.sha256(_ws.read_bytes(SOURCE)).hexdigest(),
        "restricted_sha256": hashlib.sha256(_ws.read_bytes(RESTRICTED)).hexdigest(),
        "evidence_boundary": "Representation and exact cost comparison only; neither source table nor restricted envelope is certified globally optimal.",
    }
    write_json_report(OUTPUT, result)
    print(
        json.dumps(
            {key: value for key, value in result.items() if key != "recognized"},
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
