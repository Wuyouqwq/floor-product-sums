#!/usr/bin/env python3
"""Independent exact local fixed-cost audit of the B4(r=18949) platform.

The audited integer two-grid slice consists of partitions P of 5r over
sqrt(5) and Q of 8 over sqrt(2).  Every right partition is enumerated.  The
left side is covered through exact extracted-core strata K<=12: remove K
standard numerator-5 blocks and repartition their total 5K with no remaining
5 in the core.  This representation is unique but is not a global K audit.
"""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.native import build_source

import json
import subprocess
from pathlib import Path

from math_ai.certificates._checkpoint import load_json_checkpoint, write_json_checkpoint

R = 18_949
K_MAX = 12


def main() -> None:
    executable = build_source(
        _ws.source_path("verify/b4_fixed_cost_local.cpp"), extra_flags=("-march=native",)
    )

    checkpoint_dir = Path("verify/b4_r18949_fixed_cost_parts")
    _ws.output_path(checkpoint_dir).mkdir(parents=True, exist_ok=True)
    records: list[dict[str, object]] = []
    for K in range(K_MAX + 1):
        checkpoint = checkpoint_dir / f"K{K:02d}.json"
        record: dict[str, object] | None = None
        candidate = load_json_checkpoint(checkpoint)
        if isinstance(candidate, dict):
            try:
                if int(candidate["r"]) == R and int(candidate["exact_K"]) == K:
                    record = candidate
            except (KeyError, TypeError, ValueError):
                pass
        if record is None:
            process = subprocess.run(
                [str(executable), str(R), str(K)], check=True, capture_output=True, text=True
            )
            record = json.loads(process.stdout)
            write_json_checkpoint(checkpoint, record)
        records.append(record)

    top = (5 * R * R + 19 * R + 24) // 2
    assert top == 897_841_530
    assert all(int(record["top"]) == top for record in records)
    assert all(int(record["target_count"]) == 0 for record in records)
    assert sum(int(record["top_count"]) for record in records) == 1

    spectrum: dict[int, int] = {}
    witnesses: dict[int, dict[str, object]] = {}
    for record in records:
        for row in record["nearby"]:
            deficit = int(row["deficit"])
            spectrum[deficit] = spectrum.get(deficit, 0) + int(row["count"])
            witnesses.setdefault(
                deficit,
                {
                    "K": int(record["exact_K"]),
                    "left_counts": row["left_counts"],
                    "right_counts": row["right_counts"],
                },
            )

    # Exact structural check of the complete Q|-8 side.  For each Q, the
    # contribution of one untouched numerator-5 block is
    # G(Q)=sum floor(5q/sqrt(10)); direct enumeration above shows that only
    # the displayed six Q-types enter within 30 points when K=0.
    k0_nearby = records[0]["nearby"]
    assert [int(row["deficit"]) for row in k0_nearby] == [0, 2, 4, 6, 9, 12]

    payload = {
        "metadata": {
            "family": "B4(r): (sqrt(5))^r union (sqrt(2))^4",
            "r": R,
            "fixed_cost": "18949*sqrt(5)+4*sqrt(2)",
            "integer_grid": "P_i/sqrt(5), sum P_i=5r; Q_j/sqrt(2), sum Q_j=8",
            "left_strata": f"unique extracted core with exact 0<=K<={K_MAX}; core partitions 5K and contains no 5",
            "right_coverage": "all 22 positive integer partitions of 8 in every K stratum",
            "scope_warning": "complete only for K<=12 in the fixed two-integer-grid slice; K>=13, extra radicals and arbitrary real coordinates are not excluded",
        },
        "formulae": {
            "standard_score": "5*C(r,2)+12r+12=(5r^2+19r+24)/2",
            "left_core_within_difference": "A(P)-5*C(r,2)=A(core)-5*K*(K+1)/2",
            "cross_decomposition": "cross(P,Q)=(r-K)*G(Q)+H(core,Q), G(Q)=sum_q floor(5q/sqrt(10))",
            "splitting_observation": "splitting p into 5 and p-5 leaves all left-external floors unchanged, gains p-5 internally, and loses at most len(Q)<=8 cross-floor units; hence any p>=14 can be split with strict score gain",
        },
        "summary": {
            "top_score": top,
            "platform_candidate_hole": top - 1,
            "job_count": len(records),
            "left_variant_count": sum(int(record["left_variant_count"]) for record in records),
            "combination_count": sum(int(record["combination_count"]) for record in records),
            "target_count": sum(int(record["target_count"]) for record in records),
            "top_count": sum(int(record["top_count"]) for record in records),
            "best_nonstandard_score": max(int(record["maximum_score"]) for record in records[1:]),
            "best_nonstandard_deficit": top
            - max(int(record["maximum_score"]) for record in records[1:]),
            "top_spectrum_deficit_counts_through_30": {
                str(key): spectrum[key] for key in sorted(spectrum)
            },
        },
        "global_envelope_correction": {
            "common_d80_parts": {"20": R - 2, "16": 5, "10": 1},
            "cost": "379030/sqrt(80)",
            "score": top - 1,
            "strictly_cheaper_than_B4": "50<16*sqrt(10), certified by 2500<2560",
            "warning": "S-1 is absent only from the fixed B4 two-grid cost slice; it is filled in the broader candidate envelope",
        },
        "first_witness_by_deficit": {str(key): witnesses[key] for key in sorted(witnesses)},
        "jobs": records,
    }
    output = Path("verify/b4_r18949_fixed_cost_audit.json")
    _ws.output_path(output).write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    lines = [
        "# B4(r=18949) 固定成本谱独立审计",
        "",
        "平台顶点为 `(sqrt(5))^18949 ∪ (sqrt(2))^4`，成本" " `18949*sqrt(5)+4*sqrt(2)`，精确得分",
        "",
        "`S=(5r^2+19r+24)/2=897,841,530`。",
        "",
        f"在固定双整数网格中，右侧完整枚举 8 的全部22个分拆；左侧按唯一抽芯层完整枚举"
        f" `0<=K<={K_MAX}`。共 {payload['summary']['left_variant_count']:,} 个左型、"
        f"{payload['summary']['combination_count']:,} 个左右组合。结果：",
        "",
        "- 顶分只有标准型一次；",
        "- `S-1=897,841,529` 计数为0；",
        "- 最高非标准分是 `S-2`；在这些层中 `S-2` 共有3型（K=0,2,4）。",
        "",
        "前30层的非零亏损谱为：",
        "",
        "`" + ", ".join(f"{d}:{spectrum[d]}" for d in sorted(spectrum)) + "`",
        "",
        "这里的零结果严格只覆盖 `K<=12`。分裂观察表明任意左块 `p>=14` 都可拆出5并严格提分，"
        "为后续把全局固定网格压到有限字母表 `{1,...,13}` 提供了一步；但尚未完成 K>=13 的全局排除。",
        "",
        "全候选包络中的 `d=80` 构造 `20^(r-2),16^5,10` 以更低成本精确得到 `S-1`；"
        "所以本报告的缺一只属于固定B4成本切片，不是全前沿洞。完整全K证明见 `B4_R18949_FULL_GRID_PROOF.md`。",
        "",
    ]
    _ws.output_path("verify/B4_R18949_FIXED_COST_AUDIT.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
