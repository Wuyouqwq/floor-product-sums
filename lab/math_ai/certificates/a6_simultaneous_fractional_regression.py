#!/usr/bin/env python3
"""Independent exact grid regression of the 41 residual A6 skeletons."""

from __future__ import annotations

from math_ai import workspace as _ws

import json

from math_ai.certificates.mixed_hole_full_integer_proof import partitions_desc
from math_ai.certificates._mixed_exact import floor_ratio_sqrt, pairwise_floor_sum


def main() -> None:
    reduction = json.loads(
        _ws.read_text("verify/a6_simultaneous_finite_reduction.json", encoding="utf-8")
    )
    cells = reduction["L4_remaining_cells"]
    allowed: dict[tuple[int, tuple[int, ...], int], set[tuple[int, ...]]] = {}
    for cell in cells:
        key = (int(cell["right_K"]), tuple(cell["right_core"]), int(cell["delta_left"]))
        allowed[key] = {tuple(item["integer_skeleton"]) for item in cell["integer_skeletons"]}

    scale_rows = []
    total_target = 0
    global_best = -(10**9)
    for k in (2, 3):
        core_total = 20 * k
        core_count = 0
        matched_skeleton_count = 0
        evaluated_cell_count = 0
        target_count = 0
        best_D = -(10**9)
        best = None
        for core in partitions_desc(core_total):
            if 5 * k in core:
                continue
            core_count += 1
            H = sum(floor_ratio_sqrt(2 * p, 10 * k * k) for p in core)
            if H != 12:
                continue
            residue_sum = sum(p % k for p in core)
            if residue_sum % k:
                raise AssertionError("residue sum must be divisible by scale")
            delta = residue_sum // k
            if delta <= 0:
                continue
            skeleton = tuple(sorted((p // k for p in core if p // k), reverse=True))
            matching = [
                (key, skeletons)
                for key, skeletons in allowed.items()
                if key[2] == delta and skeleton in skeletons
            ]
            if not matching:
                continue
            matched_skeleton_count += 1
            B_left = pairwise_floor_sum(core, 5 * k * k)
            for (K, right, _), _ in matching:
                B_right = pairwise_floor_sum(right, 2)
                G_right = sum(floor_ratio_sqrt(5 * q, 10) for q in right)
                J = sum(floor_ratio_sqrt(p * q, 10 * k * k) for p in core for q in right)
                D = -30 - 2 * delta + B_left + B_right + 2 * G_right + J - K * K - 17 * K
                evaluated_cell_count += 1
                target_count += D == -1
                if D > best_D:
                    best_D = D
                    best = {
                        "left_core": list(core),
                        "integer_skeleton": list(skeleton),
                        "delta": delta,
                        "right_K": K,
                        "right_core": list(right),
                        "B_left": B_left,
                        "J": J,
                        "score_difference": D,
                    }
        assert target_count == 0
        assert best_D <= -2
        total_target += target_count
        global_best = max(global_best, best_D)
        scale_rows.append(
            {
                "left_scale_k": k,
                "exact_K4_core_count": core_count,
                "cores_matching_one_of_41_skeleton_slots": matched_skeleton_count,
                "evaluated_residual_cell_count": evaluated_cell_count,
                "target_count": target_count,
                "best_score_difference": best_D,
                "best_witness": best,
            }
        )

    payload = {
        "metadata": {
            "method": "pure-Python exact floors; generated independently from the C++ fine-grid checkpoint engine",
            "coverage": "all exact left-K4 cores at scales k=2,3 that enter the 41 residual skeleton slots; all 10 residual right coarse cells",
            "s_values": [233, 2075],
            "s_independence": "after F_left=18 and delta_right=0, the score difference is independent of s; both requested s values are therefore checked simultaneously",
            "scope_warning": "finite-scale regression only; rational scales k>=4 remain covered only by the necessary finite reduction, not this enumeration",
        },
        "summary": {
            "scale_count": len(scale_rows),
            "exact_K4_core_count": sum(row["exact_K4_core_count"] for row in scale_rows),
            "evaluated_residual_cell_count": sum(
                row["evaluated_residual_cell_count"] for row in scale_rows
            ),
            "target_count": total_target,
            "closest_score_difference": global_best,
        },
        "scales": scale_rows,
    }
    _ws.output_path("verify/a6_simultaneous_fractional_regression.json").write_text(
        json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
    )
    print(json.dumps(payload["summary"], ensure_ascii=False))


if __name__ == "__main__":
    main()
