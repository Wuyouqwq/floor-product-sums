"""Exact probe of nonnegative rational tail-floor templates.

For a denominator D and sorted positive integers b_i, the normalized tail
offsets are z_i=b_i/sqrt(D).  The floor-cell weight and squared sum are

    K=sum floor(b_i*b_j/D),  R=(sum b_i)^2/D.

The strict template criterion in dimension n is R < [2n/(n-1)](K+1).
This probe discovers templates only; the accompanying report supplies the
open-cell-to-eventual-residue argument and states the finite search boundary.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from ._io import write_json

import argparse
from collections import defaultdict
import hashlib
import json
import math
from pathlib import Path

DEFAULT_OUTPUT = _ws.data_dir("results") / "fixed_n_tail_floor_template_probe.json"


def partitions_with_length_and_sum(max_length: int, sum_max: int):
    values: list[int] = []

    def rec(minimum: int, remaining: int) -> None:
        if values:
            yield_value = tuple(values)
            yield_buffer.append(yield_value)
        if len(values) == max_length:
            return
        for value in range(minimum, remaining + 1):
            values.append(value)
            rec(value, remaining - value)
            values.pop()

    # A callback buffer avoids making the recursive function itself a deeply
    # nested generator; the tested bounds keep this list modest.
    yield_buffer: list[tuple[int, ...]] = []
    rec(1, sum_max)
    return yield_buffer


def clique_baseline(n: int, d: int) -> set[int]:
    valid_q = [q for q in range(1, n + 1) if q * q - n * q + 2 * n > 0]
    return {math.comb(q, 2) % d for q in valid_q}


def signed_variants(parts: tuple[int, ...]):
    """Unique signed multisets modulo simultaneous sign reversal."""
    seen: set[tuple[int, ...]] = set()
    q = len(parts)
    for mask in range(1 << q):
        values = tuple(
            sorted(-value if mask & (1 << index) else value for index, value in enumerate(parts))
        )
        if sum(values) < 0:
            values = tuple(sorted(-value for value in values))
        if values not in seen:
            seen.add(values)
            yield values


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--d-max", type=int, default=60)
    parser.add_argument("--sum-max", type=int, default=45)
    parser.add_argument("--n-max", type=int, default=30)
    parser.add_argument("--q-max", type=int)
    parser.add_argument("--signed", action="store_true")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()

    q_max = args.q_max or args.n_max
    parts = partitions_with_length_and_sum(q_max, args.sum_max)
    tested_states = 0
    successful_templates = 0
    residues: dict[int, set[int]] = defaultdict(set)
    best: dict[tuple[int, int], tuple[int, int, int, tuple[int, ...]]] = {}
    signed_template_count = 0
    for positive_parts in parts:
        variants = signed_variants(positive_parts) if args.signed else (positive_parts,)
        for b in variants:
            signed_template_count += 1
            q = len(b)
            if q > args.n_max:
                continue
            total = sum(b)
            products = [b[i] * b[j] for i in range(q) for j in range(i + 1, q)]
            for denominator in range(1, args.d_max + 1):
                tested_states += 1
                k = sum(product // denominator for product in products)
                if k < 0:
                    continue
                hit = False
                for n in range(max(3, q), args.n_max + 1):
                    if (n - 1) * total * total >= 2 * n * denominator * (k + 1):
                        continue
                    hit = True
                    c_n = n * (n - 1) // 2
                    d_n = math.gcd(c_n, n - 1)
                    residue = k % d_n
                    residues[n].add(residue)
                    slack_numerator = 2 * n * denominator * (k + 1) - (n - 1) * total * total
                    key = (n, residue)
                    old = best.get(key)
                    candidate = (slack_numerator, denominator, k, b)
                    # Compare the actual strict slack, whose denominator is D.
                    if old is None or candidate[0] * old[1] > old[0] * candidate[1]:
                        best[key] = candidate
                successful_templates += hit

    rows = []
    unexpected = []
    for n in range(3, args.n_max + 1):
        c_n = n * (n - 1) // 2
        d_n = math.gcd(c_n, n - 1)
        found = sorted(residues[n])
        baseline = sorted(clique_baseline(n, d_n))
        extra = sorted(set(found) - set(baseline))
        if extra:
            unexpected.append({"n": n, "d_n": d_n, "extra_residues": extra})
        witnesses = []
        for residue in found:
            slack, denominator, k, b = best[(n, residue)]
            witnesses.append(
                {
                    "residue": residue,
                    "D": denominator,
                    "b": list(b),
                    "K": k,
                    "strict_slack_numerator": slack,
                }
            )
        rows.append(
            {
                "n": n,
                "d_n": d_n,
                "clique_baseline_residues": baseline,
                "found_residues": found,
                "extra_residues": extra,
                "best_witnesses": witnesses,
            }
        )

    result = {
        "bounds": {
            "D_max": args.d_max,
            "sum_abs_b_max": args.sum_max,
            "q_max": q_max,
            "n_max": args.n_max,
            "signed_offsets": args.signed,
        },
        "partition_count": len(parts),
        "signed_template_count": signed_template_count,
        "tested_D_template_states": tested_states,
        "successful_D_templates": successful_templates,
        "unexpected_beyond_clique_baseline": unexpected,
        "rows": rows,
        "evidence_boundary": (
            "Finite exact probe of nonnegative rational templates. It does not enumerate mixed-sign offsets, "
            "unbounded denominators/numerators, or prove absence beyond the stated bounds."
        ),
    }
    payload = write_json(args.output, result, ensure_ascii=False, indent=2)
    print(
        json.dumps(
            {
                "bounds": result["bounds"],
                "partition_count": len(parts),
                "tested_states": tested_states,
                "successful_templates": successful_templates,
                "unexpected": unexpected,
                "sha256": hashlib.sha256(payload.encode()).hexdigest(),
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
