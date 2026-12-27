#!/usr/bin/env python3
"""Exact, scale-free closure of the 41 residual left-L=4 A6 skeletons.

No floating-point comparisons are used.  The only irrationality is sqrt(10),
represented by a+b*sqrt(10) with rational a,b.
"""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
import json


@dataclass(frozen=True)
class Q10:
    a: Fraction = Fraction(0)
    b: Fraction = Fraction(0)

    def __add__(self, other: object) -> "Q10":
        other = q10(other)
        return Q10(self.a + other.a, self.b + other.b)

    __radd__ = __add__

    def __neg__(self) -> "Q10":
        return Q10(-self.a, -self.b)

    def __sub__(self, other: object) -> "Q10":
        return self + (-q10(other))

    def __rsub__(self, other: object) -> "Q10":
        return q10(other) - self

    def __mul__(self, value: int) -> "Q10":
        return Q10(value * self.a, value * self.b)

    __rmul__ = __mul__

    def __truediv__(self, value: int) -> "Q10":
        return Q10(self.a / value, self.b / value)

    def sign(self) -> int:
        if self.b == 0:
            return (self.a > 0) - (self.a < 0)
        if self.a >= 0 and self.b > 0:
            return 1
        if self.a <= 0 and self.b < 0:
            return -1
        left = self.a * self.a
        right = 10 * self.b * self.b
        if left == right:
            return 0
        if self.a > 0:  # a-|b|sqrt(10)
            return 1 if left > right else -1
        return 1 if right > left else -1

    def __lt__(self, other: object) -> bool:
        return (self - other).sign() < 0

    def __le__(self, other: object) -> bool:
        return (self - other).sign() <= 0

    def text(self) -> str:
        return f"({self.a})+({self.b})*sqrt(10)"


def q10(value: object) -> Q10:
    if isinstance(value, Q10):
        return value
    return Q10(Fraction(value))


ROOT10 = Q10(Fraction(0), Fraction(1))
RHO = 4 * ROOT10 - 12
RHO_UPPER = Fraction(13, 20)


def floor_2m_over_root10(m: int) -> int:
    h = 0
    while 10 * (h + 1) * (h + 1) <= 4 * m * m:
        h += 1
    return h


def theta_bounds(m: int, h: int) -> tuple[Q10, Q10]:
    lower = h * ROOT10 / 2 - m
    upper = (h + 1) * ROOT10 / 2 - m
    if lower < 0:
        lower = q10(0)
    if q10(1) < upper:
        upper = q10(1)
    return lower, upper


def h_configurations(parts: list[int], delta: int) -> list[dict[str, object]]:
    groups = [(m, n, floor_2m_over_root10(m)) for m, n in Counter(parts).items()]
    configurations = []
    for upgrades in product(*(range(n + 1) for _, n, _ in groups)):
        if sum(upgrades) != 12 - sum(n * h for _, n, h in groups):
            continue
        coordinates: list[tuple[int, int]] = []
        for (m, n, h), upgraded in zip(groups, upgrades):
            coordinates += [(m, h + 1)] * upgraded
            coordinates += [(m, h)] * (n - upgraded)
        bounds = [theta_bounds(m, h) for m, h in coordinates]
        lower_sum = sum((lo for lo, _ in bounds), q10(0))
        upper_sum = sum((hi for _, hi in bounds), q10(0))
        # Using <= at the upper endpoint only enlarges the domain, hence is
        # safe for an exclusion proof.  In fact none of the retained cases
        # sits on an upper equality.
        if lower_sum <= delta and q10(delta) <= upper_sum:
            configurations.append(
                {
                    "coordinates_m_h": [list(item) for item in coordinates],
                    "upgrade_counts": list(upgrades),
                    "theta_lower_sum": lower_sum.text(),
                    "theta_upper_sum": upper_sum.text(),
                }
            )
    return configurations


def pair_floor_envelope(h: int, k: int) -> int:
    """Upper-bound floor((h+f)(k+g)/2), f+g<13/20."""
    r = RHO_UPPER
    # For fixed f+g=r the product is concave in f.  Clamp its vertex.
    f = (Fraction(k) + r - Fraction(h)) / 2
    f = max(Fraction(0), min(r, f))
    g = r - f
    value = (Fraction(h) + f) * (Fraction(k) + g) / 2
    return value.numerator // value.denominator


def B_envelope(hs: list[int]) -> int:
    return sum(
        pair_floor_envelope(hs[i], hs[j]) for i in range(len(hs)) for j in range(i + 1, len(hs))
    )


def J_envelope(right: list[int], hs: list[int]) -> tuple[int, str]:
    base = sum(sum(q * h // 2 for h in hs) for q in right)
    # rho<13/20<2/3.  Thus q=4 has at most one f>=1/2 bonus;
    # q=3 only an odd-h coordinate can get its f>=1/3 bonus.
    if 4 in right:
        return base + right.count(4), "q=4: at most one f>=1/2 coordinate"
    if 3 in right and any(h % 2 for h in hs):
        return base + right.count(3), "q=3: at most one odd-h f>=1/3 coordinate"
    return base, "no fractional cross bonus"


def main() -> None:
    source = json.loads(
        _ws.read_text("verify/a6_simultaneous_finite_reduction.json", encoding="utf-8")
    )
    cells_out = []
    exceptional = []
    total_skeletons = 0
    total_feasible_h = 0

    assert RHO < q10(RHO_UPPER)  # 4sqrt(10)-12 < 13/20
    # This comparison is equivalently sqrt(10)<253/80, certified by
    # 253^2=64009>64000=10*80^2.

    for cell_index, cell in enumerate(source["L4_remaining_cells"], 1):
        target = cell["target_B_plus_J"]
        best = -1
        records = []
        for skeleton_index, skeleton in enumerate(cell["integer_skeletons"]):
            total_skeletons += 1
            configs = h_configurations(skeleton["integer_skeleton"], cell["delta_left"])
            for config in configs:
                total_feasible_h += 1
                hs = [pair[1] for pair in config["coordinates_m_h"]]
                b_up = B_envelope(hs)
                j_up, j_reason = J_envelope(cell["right_core"], hs)
                combined = b_up + j_up
                best = max(best, combined)
                record = {
                    "cell": cell_index,
                    "skeleton": skeleton_index,
                    "parts": skeleton["integer_skeleton"],
                    **config,
                    "B_pair_envelope": b_up,
                    "J_envelope": j_up,
                    "J_reason": j_reason,
                    "combined_envelope": combined,
                }
                records.append(record)
                if combined >= target:
                    exceptional.append(record)
        cells_out.append(
            {
                "cell": cell_index,
                "right_core": cell["right_core"],
                "delta_left": cell["delta_left"],
                "target_B_plus_J": target,
                "feasible_h_configurations": len(records),
                "best_pair_envelope": best,
            }
        )

    # Only these three h-configurations survive the rational pair envelope.
    signatures = sorted(tuple(tuple(x) for x in row["coordinates_m_h"]) for row in exceptional)
    expected = sorted(
        [
            ((6, 4), (4, 2), (3, 2), (3, 2), (3, 2)),
            ((6, 4), (3, 2), (3, 2), (3, 2), (3, 2), (1, 0)),
            ((6, 4), (3, 2), (3, 2), (3, 2), (2, 1), (2, 1)),
        ]
    )
    assert signatures == expected
    assert all(row["cell"] == 3 for row in exceptional)

    # In all three, the baseline B is 28.  The only possible increments are
    # pairs incident with h=4.  Put its fractional part equal to a.
    # A 4--2 increment costs f >= t2(a)=2(1-a)/(4+a), and a 4--1 increment
    # costs f >= t1(a)=(2-a)/(4+a).  A 4--0 increment costs still more than
    # t1(a), so t1 is also a valid relaxation for that edge.  Four increments would require one of
    # F40=a+4t2, F31=a+3t2+t1, F22=a+2t2+2t1.
    # Each is decreasing on [0,13/20], and its value at 13/20 exceeds 13/20.
    a = RHO_UPPER
    t2 = 2 * (1 - a) / (4 + a)
    t1 = (2 - a) / (4 + a)
    endpoint_values = {
        "four_4x2": a + 4 * t2,
        "three_4x2_one_4x1": a + 3 * t2 + t1,
        "two_4x2_two_4x1": a + 2 * t2 + 2 * t1,
    }
    assert all(value > RHO_UPPER for value in endpoint_values.values())
    # Hence at most three increments: B<=31 and J<=25, strictly below 57.

    payload = {
        "metadata": {
            "scope": "all 41 L=4 integer skeletons left after a6_simultaneous_finite_reduction",
            "arithmetic": "exact Fraction plus exact a+b*sqrt(10) sign comparisons; no floating point",
        },
        "rational_root_bound": {
            "statement": "rho=4sqrt(10)-12 < 13/20",
            "certificate": "sqrt(10)<253/80 because 253^2=64009>64000=10*80^2",
        },
        "counts": {
            "integer_skeletons": total_skeletons,
            "feasible_h_configurations_after_exact_theta_intervals": total_feasible_h,
            "pair_envelope_exceptions": len(exceptional),
            "exceptions_after_incident_pair_lemma": 0,
        },
        "cells": cells_out,
        "three_pair_envelope_exceptions": exceptional,
        "incident_pair_endpoint_certificate": {
            key: str(value) for key, value in endpoint_values.items()
        },
        "conclusion": "all L=4 residual simultaneous fine-grid cases have B+J below their target; none gives D=-1",
    }
    _ws.output_path("verify/a6_simultaneous_l4_exact_closure.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )

    lines = [
        "# A6 同时细化：左侧 L=4 的尺度无关封口",
        "",
        "对上一轮留下的 10 个单元、41 个整数骨架，令 `x_i=2u_i/sqrt(10)=h_i+f_i`。",
        "精确恒等式给出 `sum h_i=12`、`sum f_i=rho=4sqrt(10)-12`，且",
        "`rho<13/20`；后者由 `sqrt(10)<253/80`（`253^2=64009>64000`）认证。",
        "",
        "对每个骨架枚举每种整数层 `h_i`。坐标的可行区间是",
        "`max(0,h_i sqrt(10)/2-m_i) <= theta_i < min(1,(h_i+1)sqrt(10)/2-m_i)`。",
        "全程以 `a+b sqrt(10)` 精确比较，41 个骨架只产生 47 个可行整数层配置。",
        "",
        "对任意一对，使用 `f_i+f_j<13/20` 在有理区间上精确最大化",
        "`(h_i+f_i)(h_j+f_j)/2`；交叉项利用 `rho<2/3`：`q=4` 至多一个",
        "`f>=1/2` 奖励，`q=3` 至多一个奇 `h` 的 `f>=1/3` 奖励。此包络直接排除",
        "47 个配置中的 44 个。",
        "",
        "剩余 3 个都在右核心 `(4)`、`delta=1` 单元。三者的左内部基线均为 `B=28`，",
        "可能提分只来自与唯一 `h=4` 坐标相连的边。若该坐标小数为 `a`，则 `4--2`",
        "边提分至少耗 `t2(a)=2(1-a)/(4+a)`，`4--1` 边至少耗",
        "`t1(a)=(2-a)/(4+a)`；`4--0` 边耗量更大，故也可用 `t1` 松弛。",
        "得到四次提分所需质量的三种最小式：",
        "",
        "- `a+4t2(a)`；",
        "- `a+3t2(a)+t1(a)`；",
        "- `a+2t2(a)+2t1(a)`。",
        "",
        "它们在 `0<=a<=13/20` 上均递减，而右端点值分别为",
        f"`{endpoint_values['four_4x2']}`、`{endpoint_values['three_4x2_one_4x1']}`、",
        f"`{endpoint_values['two_4x2_two_4x1']}`，全部大于总质量 `rho<13/20`。",
        "所以至多三条边提分，`B<=31`；同时 `J<=25`，故 `B+J<=56<57`。",
        "",
        "结论：左 `L=4` 的 41 个残余骨架全部排除；结合先前 `L<=3` 结果，",
        "在当前大 `s` 归约（右侧被迫粗化）和左 `L<=4`、右 `K<=10` 范围内，不存在 `D=-1`。",
    ]
    _ws.output_path("verify/A6_SIMULTANEOUS_L4_EXACT_CLOSURE.md").write_text(
        "\n".join(lines), encoding="utf-8"
    )
    print(json.dumps(payload["counts"], ensure_ascii=False))


if __name__ == "__main__":
    main()
