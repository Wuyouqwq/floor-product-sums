#!/usr/bin/env python3
"""Enumerate exact same-cost/same-score tail equivalence classes.

This is a reusable, integer-only implementation of the general tail-signature
criterion.  It enumerates every partition with letters 1..p-1 in a requested
core-shift window and groups types either by an identity valid for all base
core counts n, or by equality at one specified n.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from collections import defaultdict
from pathlib import Path
from math_ai.certificates.exact import partitions_desc
from math_ai.certificates.tail_multiplicity_identities import general_tail_signature


def enumerate_classes(
    d: int,
    p: int,
    residue: int,
    max_shift: int,
    base_core_count: int | None = None,
    keep_singletons: bool = False,
) -> dict[str, object]:
    if d <= 0 or p <= 0 or not 0 <= residue < p or max_shift < 0:
        raise ValueError("require d,p>0, 0<=residue<p, max_shift>=0")
    if base_core_count is not None and base_core_count < max_shift:
        raise ValueError("base core count must be at least max_shift")
    groups: dict[tuple[int, ...], list[dict[str, object]]] = defaultdict(list)
    enumerated = 0
    for k in range(max_shift + 1):
        tail_sum = residue + k * p
        for tail in partitions_desc(tail_sum, p - 1):
            enumerated += 1
            signature = general_tail_signature(d, p, k, tail)
            if signature["residue"] != residue:
                raise AssertionError("residue mismatch")
            if base_core_count is None:
                key = (residue, signature["U"], signature["V"])
                score_key: int | None = None
            else:
                score_key = base_core_count * signature["U"] + signature["V"]
                key = (residue, score_key)
            groups[key].append(
                {
                    "core_shift": k,
                    "tail": list(tail),
                    "tail_sum": tail_sum,
                    "B": signature["B"],
                    "C": signature["C"],
                    "U": signature["U"],
                    "V": signature["V"],
                    "fixed_n_linear_score_key": score_key,
                }
            )
    classes = []
    for key, types in groups.items():
        if len(types) == 1 and not keep_singletons:
            continue
        classes.append(
            {
                "class_key": list(key),
                "multiplicity": len(types),
                "types": types,
            }
        )
    classes.sort(key=lambda item: (-item["multiplicity"], item["class_key"]))
    A = (p * p) // d
    return {
        "parameters": {
            "denominator": d,
            "core_numerator": p,
            "A_floor_p_squared_over_d": A,
            "residue": residue,
            "max_core_shift": max_shift,
            "base_core_count": base_core_count,
            "tail_alphabet": list(range(1, p)),
        },
        "enumerated_partition_count": enumerated,
        "nontrivial_class_count": sum(len(v) >= 2 for v in groups.values()),
        "maximum_class_multiplicity": max((len(v) for v in groups.values()), default=0),
        "classes": classes,
        "scope": (
            "complete for every tail partition over 1..p-1 with sum residue+k*p, "
            "0<=k<=max_core_shift; uniform classes use key (residue,U,V), while "
            "fixed-n classes use (residue,n*U+V)"
        ),
    }


def self_test() -> dict[str, object]:
    # The two main sixfold d=5 families must be rediscovered without supplying
    # their tails.  Their residues are 4 and 1 respectively.
    r4 = enumerate_classes(5, 5, 4, 1)
    r1 = enumerate_classes(5, 5, 1, 3)
    class4 = next(c for c in r4["classes"] if c["class_key"] == [4, 4, 0])
    class1 = next(c for c in r1["classes"] if c["class_key"] == [1, 1, 0])
    if class4["multiplicity"] != 6 or class1["multiplicity"] != 6:
        raise AssertionError("known d=5 sixfold classes not recovered")
    # Compare direct score-polynomial evaluation on all members.
    for result, cls in ((r4, class4), (r1, class1)):
        A = result["parameters"]["A_floor_p_squared_over_d"]
        for n in range(5, 11):
            scores = [A * n * (n - 1) // 2 + n * t["U"] + t["V"] for t in cls["types"]]
            if len(set(scores)) != 1:
                raise AssertionError("signature class failed polynomial score check")
    return {
        "d5_residue4_sixfold_recovered": True,
        "d5_residue1_sixfold_recovered": True,
        "uniform_polynomial_checks": True,
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--d", type=int)
    parser.add_argument("--p", type=int)
    parser.add_argument("--residue", type=int)
    parser.add_argument("--max-shift", type=int)
    parser.add_argument("--base-core-count", type=int)
    parser.add_argument("--keep-singletons", action="store_true")
    parser.add_argument("--output", type=Path)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        payload: dict[str, object] = {"self_test": self_test()}
    else:
        missing = [
            name
            for name in ("d", "p", "residue", "max_shift")
            if getattr(args, name.replace("-", "_"), None) is None
        ]
        if missing:
            parser.error(
                "--d, --p, --residue and --max-shift are required unless --self-test is used"
            )
        payload = enumerate_classes(
            args.d,
            args.p,
            args.residue,
            args.max_shift,
            args.base_core_count,
            args.keep_singletons,
        )
    rendered = json.dumps(payload, ensure_ascii=False, indent=2)
    if args.output:
        _ws.output_path(args.output).write_text(rendered, encoding="utf-8")
    print(rendered)


if __name__ == "__main__":
    main()
