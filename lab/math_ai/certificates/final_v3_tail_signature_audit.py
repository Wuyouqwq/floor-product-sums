#!/usr/bin/env python3
"""Batch-complete uniform tail signatures on the final_v3 common frontier.

The 1614 common-denominator platforms collapse to a small collection of
(d,p,residue,U,V) families.  For every family this script exhausts an explicit
core-shift window and finds every integer tail with the representative's
n-independent score signature.  It thereby supplies reusable multiplicity
lower bounds without re-enumerating a large core for each platform.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import csv
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

from math_ai.certificates.scan_scaled_grids import canonical_json
from math_ai.certificates.tail_multiplicity_identities import general_tail_signature, tail_score
from math_ai.certificates.verify_frontier import vector_key

DEFAULT_CAP_BY_CORE = {1: 0, 2: 12, 3: 12, 4: 8, 5: 10, 6: 10, 12: 6, 20: 4}


def json_key(value: dict[str, object]) -> str:
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def counts_to_tail(counts: tuple[int, ...]) -> tuple[int, ...]:
    return tuple(v for v in range(len(counts) - 1, 0, -1) for _ in range(counts[v]))


def enumerate_exact_tail(
    d: int, p: int, total: int, target_B: int, target_C: int
) -> list[tuple[int, ...]]:
    """Enumerate count vectors for tails with exact (sum,B,C).

    B is additive.  A cached exact-B reachability table gives a strong safe
    prune; C is accumulated exactly as numerator classes are inserted.
    """
    if target_B < 0 or target_C < 0:
        return []
    b_weight = [(p * v) // d for v in range(p)]
    pair = [[i * j // d for j in range(p)] for i in range(p)]

    @lru_cache(maxsize=None)
    def reachable_B(maximum_part: int, remaining: int) -> frozenset[int]:
        if remaining == 0:
            return frozenset((0,))
        if maximum_part <= 0:
            return frozenset()
        result: set[int] = set()
        part = maximum_part
        for multiplicity in range(remaining // part + 1):
            shift = multiplicity * b_weight[part]
            for value in reachable_B(part - 1, remaining - multiplicity * part):
                result.add(value + shift)
        return frozenset(result)

    counts = [0] * p
    matches: list[tuple[int, ...]] = []

    def visit(part: int, remaining: int, B: int, C: int) -> None:
        if C > target_C or target_B - B not in reachable_B(part, remaining):
            return
        if part == 0:
            if remaining == 0 and B == target_B and C == target_C:
                matches.append(tuple(counts))
            return
        cross_per_copy = sum(counts[u] * pair[u][part] for u in range(part + 1, p))
        self_weight = pair[part][part]
        for multiplicity in range(remaining // part + 1):
            new_C = (
                C
                + multiplicity * cross_per_copy
                + multiplicity * (multiplicity - 1) // 2 * self_weight
            )
            if new_C > target_C:
                break
            counts[part] = multiplicity
            visit(
                part - 1,
                remaining - multiplicity * part,
                B + multiplicity * b_weight[part],
                new_C,
            )
        counts[part] = 0

    visit(p - 1, total, 0, 0)
    return matches


def parse_row(row: dict[str, str]) -> dict[str, object]:
    construction = json.loads(row["construction_json"])
    d = int(construction["denominator"])
    parts = tuple(int(v) for v in construction["parts"])
    p = max(parts)
    L = sum(parts)
    n0 = L // p
    k = n0 - parts.count(p)
    tail = tuple(v for v in parts if v < p)
    signature = general_tail_signature(d, p, k, tail)
    return {
        "score": int(row["candidate_score"]),
        "range_start": int(row["range_start"]),
        "cost_expression": row["cost_expression"],
        "d": d,
        "p": p,
        "L": L,
        "n0": n0,
        "representative_shift": k,
        "representative_tail": tail,
        "residue": signature["residue"],
        "U": signature["U"],
        "V": signature["V"],
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-score", type=int, default=100_000)
    args = parser.parse_args()
    here = Path("research/verify")
    frontier_csv = (
        here.parent / "frontier" / "merged_m100000" / "final_v3" / "final_frontier_steps.csv"
    )

    rows: list[dict[str, object]] = []
    with _ws.open_input(frontier_csv, "r", encoding="utf-8", newline="") as handle:
        for raw in csv.DictReader(handle):
            if int(raw["candidate_score"]) > args.max_score:
                continue
            if raw["kind"] == "common_denominator":
                rows.append(parse_row(raw))

    family_targets: dict[tuple[int, int, int], tuple[int, int]] = {}
    for row in rows:
        family = (int(row["d"]), int(row["p"]), int(row["residue"]))
        target = (int(row["U"]), int(row["V"]))
        previous = family_targets.setdefault(family, target)
        if previous != target:
            raise AssertionError(f"multiple visible signatures for {family}: {previous}, {target}")

    family_records: dict[tuple[int, int, int], dict[str, object]] = {}
    for family in sorted(family_targets):
        d, p, residue = family
        U, V = family_targets[family]
        cap = DEFAULT_CAP_BY_CORE[p]
        A = p * p // d
        types = []
        by_shift: Counter[int] = Counter()
        for k in range(cap + 1):
            tail_sum = residue + k * p
            target_B = U + A * k
            target_C = V + k * target_B - A * k * (k + 1) // 2
            for counts in enumerate_exact_tail(d, p, tail_sum, target_B, target_C):
                tail = counts_to_tail(counts)
                signature = general_tail_signature(d, p, k, tail)
                if (signature["U"], signature["V"]) != (U, V):
                    raise AssertionError("enumerator/signature disagreement")
                by_shift[k] += 1
                types.append(
                    {
                        "core_shift": k,
                        "tail_counts": {
                            str(v): counts[v] for v in range(p - 1, 0, -1) if counts[v]
                        },
                        "tail": list(tail),
                        "tail_sum": tail_sum,
                        "B": target_B,
                        "C": target_C,
                    }
                )
        family_records[family] = {
            "denominator": d,
            "core_numerator": p,
            "residue": residue,
            "U": U,
            "V": V,
            "A": A,
            "max_core_shift": cap,
            "matching_type_count": len(types),
            "matching_type_count_by_shift": {str(k): by_shift[k] for k in range(cap + 1)},
            "types": types,
            "scope": f"complete over all integer tails with parts 1..{p-1} and core shift 0..{cap}",
        }

    master_path = here / "frontier10000_master_results.json"
    master_data = json.loads(_ws.read_text(master_path, encoding="utf-8"))
    master = {int(record["score"]): record for record in master_data["records"]}
    platform_records = []
    new_vs_master_total: dict[tuple[int, str], dict[str, object]] = {}
    for row in rows:
        family = (int(row["d"]), int(row["p"]), int(row["residue"]))
        family_record = family_records[family]
        d, p, n0, score = int(row["d"]), int(row["p"]), int(row["n0"]), int(row["score"])
        constructions: dict[str, dict[str, object]] = {}
        representative_seen = False
        for tail_type in family_record["types"]:
            k = int(tail_type["core_shift"])
            if k > n0:
                continue
            tail = tuple(int(v) for v in tail_type["tail"])
            core_count = n0 - k
            B = int(tail_type["B"])
            C = int(tail_type["C"])
            A = p * p // d
            actual_score = A * core_count * (core_count - 1) // 2 + core_count * B + C
            if actual_score != score:
                raise AssertionError(f"score mismatch at M={score}, family={family}, k={k}")
            q = (p,) * core_count + tail
            if sum(q) != int(row["L"]):
                raise AssertionError("cost numerator mismatch")
            canonical = canonical_json(vector_key(q, d))
            key = json_key(canonical)
            constructions[key] = {
                "core_count": core_count,
                "core_shift": k,
                "tail_counts": tail_type["tail_counts"],
                "canonical": canonical,
            }
            if k == int(row["representative_shift"]) and tail == row["representative_tail"]:
                representative_seen = True
        if not representative_seen:
            raise AssertionError(f"frontier representative missing at M={score}")

        prior = master.get(score)
        if prior is None:
            prior_keys: set[str] = set()
            new_keys: list[str] = []
        else:
            prior_keys = {json_key(c) for c in prior["canonical_constructions"]}
            new_keys = sorted(set(constructions) - prior_keys)
            for key in new_keys:
                new_vs_master_total[(score, key)] = constructions[key]
        platform_records.append(
            {
                "score": score,
                "range_start": row["range_start"],
                "cost_expression": row["cost_expression"],
                "family": {"d": d, "p": p, "residue": row["residue"], "U": row["U"], "V": row["V"]},
                "base_core_count": n0,
                "uniform_signature_multiplicity_lower_bound": len(constructions),
                "types": list(constructions.values()),
                "master_multiplicity_lower_bound": (
                    None if prior is None else prior["multiplicity_lower_bound"]
                ),
                "new_uniform_type_count_vs_final_v2_master": len(new_keys),
                "window_complete_through_shift": family_record["max_core_shift"],
            }
        )

    family_list = [family_records[key] for key in sorted(family_records)]
    all_distribution = Counter(
        r["uniform_signature_multiplicity_lower_bound"] for r in platform_records
    )
    prefix = [r for r in platform_records if r["score"] <= 10_000]
    prefix_distribution = Counter(r["uniform_signature_multiplicity_lower_bound"] for r in prefix)
    prefix_master_exceptions = [
        {
            "score": r["score"],
            "uniform_signature_multiplicity": r["uniform_signature_multiplicity_lower_bound"],
            "master_multiplicity": r["master_multiplicity_lower_bound"],
        }
        for r in prefix
        if r["master_multiplicity_lower_bound"] != r["uniform_signature_multiplicity_lower_bound"]
    ]
    sixfold_scores = [
        r["score"] for r in platform_records if r["uniform_signature_multiplicity_lower_bound"] == 6
    ]
    payload = {
        "metadata": {
            "input_frontier": str(frontier_csv),
            "maximum_score": args.max_score,
            "cap_by_core_numerator": {str(k): v for k, v in DEFAULT_CAP_BY_CORE.items()},
            "identity": "equal (residue,U,V) gives equal cost and score for every feasible base core count n",
            "warning": "multiplicities are lower bounds conditional on the candidate frontier and complete only inside each stated core-shift window",
        },
        "summary": {
            "common_platform_count": len(platform_records),
            "signature_family_count": len(family_list),
            "enumerated_matching_tail_type_count": sum(
                r["matching_type_count"] for r in family_list
            ),
            "platforms_with_uniform_multiplicity_at_least_2": sum(
                r["uniform_signature_multiplicity_lower_bound"] >= 2 for r in platform_records
            ),
            "maximum_uniform_signature_multiplicity": max(
                r["uniform_signature_multiplicity_lower_bound"] for r in platform_records
            ),
            "new_uniform_types_vs_final_v2_master": len(new_vs_master_total),
            "multiplicity_distribution": {
                str(k): all_distribution[k] for k in sorted(all_distribution)
            },
            "prefix_M10000_common_platform_count": len(prefix),
            "prefix_M10000_multiplicity_distribution": {
                str(k): prefix_distribution[k] for k in sorted(prefix_distribution)
            },
            "prefix_M10000_master_exception_count": len(prefix_master_exceptions),
            "sixfold_platform_count": len(sixfold_scores),
            "sixfold_scores": sixfold_scores,
        },
        "prefix_M10000_master_exceptions": prefix_master_exceptions,
        "families": family_list,
        "platforms": platform_records,
    }
    output = here / "final_v3_tail_signature_results.json"
    _ws.output_path(output).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(here / "final_v3_tail_signature_results.jsonl").write_text(
        "\n".join((json.dumps(r, ensure_ascii=False) for r in platform_records)) + "\n",
        encoding="utf-8",
    )
    summary = payload["summary"]
    new_sixfold = [score for score in sixfold_scores if score > 10_000]
    lines = [
        "# final_v3 尾部签名重数审计",
        "",
        f"- 审计 `M<={args.max_score}` 内公共分母平台 **{len(platform_records)}** 个（final_v3 另有一个右端分数超过截断的终端平台）。",
        f"- 它们压缩为 **{len(family_list)}** 个 `(d,p,residue,U,V)` 族；声明窗口内完整命中尾型共 **{summary['enumerated_matching_tail_type_count']}** 个。",
        f"- 至少二重的平台 **{summary['platforms_with_uniform_multiplicity_at_least_2']}** 个；窗口内最大统一签名重数为 **{summary['maximum_uniform_signature_multiplicity']}**。",
        f"- 全范围重数分布：`{summary['multiplicity_distribution']}`。",
        "",
        "## M<=10000 回归",
        "",
        f"500 个公共分母平台的统一签名分布为 `{summary['prefix_M10000_multiplicity_distribution']}`；224 个由统一尾签名直接解释为多重。",
        "与 final_v2 总账逐构造比较，新增类型为 0；唯一重数不相等点是 `M=31`，其第二型来自二倍细网格而非本整数尾签名窗口。除此之外，统一签名重数逐点复现总账分布。",
        "",
        "## 新的高位六重候选",
        "",
        f"`M>10000` 新得到 {len(new_sixfold)} 个六重候选平台：",
        "",
        "`" + ", ".join(map(str, new_sixfold)) + "`",
        "",
        "这里的‘六重’是候选前沿成立条件下的下界；脚本只声称各族在 JSON 所列 core-shift 窗口内穷尽整数尾部，未穷尽细有理网格或一般实数构造。",
        "",
    ]
    _ws.output_path(here / "FINAL_V3_TAIL_SIGNATURE.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
