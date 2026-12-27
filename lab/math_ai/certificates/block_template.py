#!/usr/bin/env python3
"""Closed-form KKT criterion for (sqrt(a)^r, (c/sqrt(a))^s) blocks."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import json
from dataclasses import asdict, dataclass
from fractions import Fraction
from pathlib import Path

from math_ai.certificates.kkt_audit import audit_vector
from math_ai.certificates.verify_frontier import floor_score


@dataclass(frozen=True)
class TemplateCertificate:
    a: int
    r: int
    c: int
    s: int
    score: int
    cost_numerator_over_sqrt_a: int
    cost_square: Fraction
    bb_product: Fraction
    bb_tight: bool
    kkt: bool
    case: str
    lambda_aa_coeff_sqrt_a: Fraction | None
    lambda_ab_coeff_sqrt_a: Fraction
    lambda_bb_coeff_sqrt_a: Fraction | None


def template_score(a: int, r: int, c: int, s: int) -> int:
    return a * r * (r - 1) // 2 + c * r * s + (c * c // a) * s * (s - 1) // 2


def template_certificate(a: int, r: int, c: int, s: int) -> TemplateCertificate:
    if min(a, r, c, s) <= 0:
        raise ValueError("a,r,c,s must all be positive integers")

    bb_product = Fraction(c * c, a)
    bb_tight = bb_product.denominator == 1
    u: Fraction | None = None  # lambda_AA = u*sqrt(a)
    v = Fraction(0)  # lambda_AB = v*sqrt(a)
    w: Fraction | None = None  # lambda_BB = w*sqrt(a)
    kkt = False
    case = ""

    if r == 1 and s == 1:
        kkt = c == a
        v = Fraction(1) if kkt else Fraction(0)
        case = "single_cross_edge"
    elif r == 1:
        v = Fraction(1, s)
        if bb_tight:
            w = (Fraction(c, a) - v) / (s - 1)
            kkt = w >= 0
            case = "no_AA_BB_tight"
        else:
            w = None
            kkt = Fraction(c, a) == v
            case = "no_AA_BB_slack"
    elif s == 1:
        v = Fraction(c, a * r)
        u = (Fraction(1) - v) / (r - 1)
        kkt = u >= 0
        case = "no_BB"
    elif bb_tight:
        # Cross edges may be assigned zero multiplier.  Each homogeneous clique
        # then supports its own vertices.
        v = Fraction(0)
        u = Fraction(1, r - 1)
        w = Fraction(c, a * (s - 1))
        kkt = True
        case = "BB_tight_disconnected_multiplier_support"
    else:
        # BB constraints are slack, so lambda_BB=0 and stationarity determines
        # the cross multiplier uniquely.
        v = Fraction(c, a * r)
        u = (Fraction(1) - s * v) / (r - 1)
        w = None
        kkt = u >= 0
        case = "BB_slack"

    numerator = a * r + c * s
    return TemplateCertificate(
        a=a,
        r=r,
        c=c,
        s=s,
        score=template_score(a, r, c, s),
        cost_numerator_over_sqrt_a=numerator,
        cost_square=Fraction(numerator * numerator, a),
        bb_product=bb_product,
        bb_tight=bb_tight,
        kkt=kkt,
        case=case,
        lambda_aa_coeff_sqrt_a=u,
        lambda_ab_coeff_sqrt_a=v,
        lambda_bb_coeff_sqrt_a=w,
    )


def condition_text() -> list[str]:
    return [
        "r>=2,s>=2,a|c^2: always KKT (take lambda_AB=0)",
        "r>=2,s>=2,a does not divide c^2: KKT iff a*r >= s*c",
        "r>=2,s=1: KKT iff a*r >= c",
        "r=1,s>=2,a|c^2: KKT iff c*s >= a",
        "r=1,s>=2,a does not divide c^2: KKT iff c*s = a",
        "r=s=1: KKT iff c=a",
    ]


def exhaustive_crosscheck(
    limit_a: int, limit_r: int, limit_c: int, limit_s: int
) -> dict[str, object]:
    checked = 0
    mismatches = []
    for a in range(1, limit_a + 1):
        for r in range(1, limit_r + 1):
            for c in range(1, limit_c + 1):
                for s in range(1, limit_s + 1):
                    cert = template_certificate(a, r, c, s)
                    q = tuple(sorted((a,) * r + (c,) * s, reverse=True))
                    numeric = audit_vector(floor_score(q, a), q, a, "template_crosscheck")
                    observed = bool(numeric["exact_rational_kkt_certificate"])
                    checked += 1
                    if cert.kkt != observed:
                        mismatches.append(
                            {
                                "a": a,
                                "r": r,
                                "c": c,
                                "s": s,
                                "formula": cert.kkt,
                                "incidence_certificate": observed,
                            }
                        )
    return {"checked": checked, "mismatch_count": len(mismatches), "mismatches": mismatches}


def json_certificate(cert: TemplateCertificate) -> dict[str, object]:
    data = asdict(cert)
    for key, value in list(data.items()):
        if isinstance(value, Fraction):
            data[key] = str(value)
    return data


def render_markdown(crosscheck: dict[str, object]) -> str:
    lines = [
        "# 两层单根号块的固定图 KKT 判据",
        "",
        "考虑",
        "",
        "```text",
        "x = ((sqrt(a))^r, (c/sqrt(a))^s),  a,r,c,s positive integers.",
        "```",
        "",
        "闭式量为",
        "",
        "```text",
        "score = a*C(r,2) + c*r*s + floor(c^2/a)*C(s,2)",
        "cost  = (a*r+c*s)/sqrt(a)",
        "cost^2 = (a*r+c*s)^2/a.",
        "```",
        "",
        "## 必要且充分的固定图 KKT 条件",
        "",
    ]
    lines.extend(f"- {item}" for item in condition_text())
    lines.extend(
        [
            "",
            "这里的必要性来自：任意 KKT 乘子可在 `S_r x S_s` 下平均，得到三个对称乘子 `u,v,w`；若 `c^2/a` 非整数，BB 边在候选点松弛，故 `w=0`。充分性由表中显式非负乘子直接给出。",
            "",
            "令 `lambda_AA=u*sqrt(a)`, `lambda_AB=v*sqrt(a)`, `lambda_BB=w*sqrt(a)`。当 `r,s>=2`：",
            "",
            "- BB 松弛：`v=c/(a*r)`, `u=(a*r-s*c)/(a*r*(r-1))`, `w=0`；",
            "- BB 紧：可取 `v=0`, `u=1/(r-1)`, `w=c/(a*(s-1))`。",
            "",
            "## 分量组合搜索",
            "",
            "每个通过判据的块都能用内部边乘子独立支撑所有顶点。组合若干块后，把所有跨块约束的乘子设为 0，原 KKT 等式不变；所以组合向量仍是其完整 floor 需求图的全局最小点。跨块 floor 边只需用于累加得分，不影响证书。",
            "",
            "快速搜索可据此：枚举 `(a,r,c,s)` → O(1) 计算 score/cost → 用上述判据过滤 → 按精确代数成本做 beam/knapsack 组合 → 累加跨块 floor 得分。固定 `a` 时，同成本条件只是 `a*r+c*s` 相同，适合直接哈希寻找多重构造。",
            "",
            f"有限交叉检查：`a<=12,r<=5,c<=12,s<=5` 共 **{crosscheck['checked']}** 项，与通用精确 incidence-KKT 求解器不一致数为 **{crosscheck['mismatch_count']}**。",
            "",
        ]
    )
    return "\n".join(lines)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--limit-a", type=int, default=12)
    parser.add_argument("--limit-r", type=int, default=5)
    parser.add_argument("--limit-c", type=int, default=12)
    parser.add_argument("--limit-s", type=int, default=5)
    args = parser.parse_args()
    crosscheck = exhaustive_crosscheck(args.limit_a, args.limit_r, args.limit_c, args.limit_s)
    payload = {
        "formula": {
            "score": "a*C(r,2)+c*r*s+floor(c^2/a)*C(s,2)",
            "cost": "(a*r+c*s)/sqrt(a)",
            "cost_square": "(a*r+c*s)^2/a",
        },
        "kkt_conditions": condition_text(),
        "crosscheck": crosscheck,
        "scope": "positive integer a,r,c,s; fixed floor-demand graph",
    }
    out_dir = Path("research/verify")
    _ws.output_path(out_dir / "block_template_results.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    _ws.output_path(out_dir / "BLOCK_TEMPLATE.md").write_text(
        render_markdown(crosscheck), encoding="utf-8"
    )
    print(
        json.dumps({"checked": crosscheck["checked"], "mismatches": crosscheck["mismatch_count"]})
    )
    if crosscheck["mismatch_count"]:
        raise SystemExit("template criterion mismatch")


if __name__ == "__main__":
    main()
