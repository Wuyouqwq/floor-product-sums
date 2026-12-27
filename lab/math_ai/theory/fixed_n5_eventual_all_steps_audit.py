from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.theory.fixed_n5_integer_score import integer_floor_pair_score
from math_ai.theory.fixed_n5_report_io import write_json_report

import hashlib
import json
import math
from pathlib import Path

HERE = _ws.data_dir("verify")


def main() -> None:
    bound = 1_000_000
    witness: dict[int, tuple[int, int, int, int]] = {}
    digest = hashlib.sha256()
    pair_rows = 0
    # M=10a+4s+1, with |s| in [2sqrt(a), sqrt(5a)).
    for a in range(1, bound // 10 + 2_000):
        lo = math.isqrt(4 * a)
        if lo * lo < 4 * a:
            lo += 1
        hi = math.isqrt(5 * a)
        if hi * hi == 5 * a:
            hi -= 1
        for z in range(lo, hi + 1):
            for s in (-z, z):
                u, v = s // 2, s - s // 2
                if a + u < 0 or a + v < 0:
                    continue
                if not (a <= u * v < 2 * a):
                    raise AssertionError((a, s, u, v))
                m = 10 * a + 4 * s + 1
                if not 1 <= m <= bound:
                    continue
                # Exact strict comparison T^2 < (5/2)(M+1).
                if not 2 * (5 * a + s) ** 2 < 5 * (m + 1) * a:
                    raise AssertionError((m, a, s))
                pair_rows += 1
                if m not in witness:
                    witness[m] = (a, s, u, v)
                    digest.update(f"{m},{a},{s},{u},{v};".encode())
    odd_missing = [m for m in range(1, bound + 1, 2) if m not in witness]
    last_missing = max(odd_missing)
    assert last_missing == 4047
    checks = {}
    for m in (4049, 4171, 4181, 4589, 4599, 999_999):
        checks[str(m)] = witness[m]
    exceptional_4047 = (369, 369, 369, 387, 388)
    exceptional_score = integer_floor_pair_score(exceptional_4047, 350)
    exceptional_sum = sum(exceptional_4047)
    assert exceptional_score == 4047
    assert exceptional_sum * exceptional_sum < 10120 * 350
    missing_after_exception = [m for m in odd_missing if m != 4047]
    assert max(missing_after_exception) == 3197
    common3_path = HERE / "fixed_n5_tail_common3_D5000.json"
    common3 = json.loads(_ws.read_text(common3_path, encoding="utf-8"))
    common3_found = set()
    for row in common3["rows"]:
        if not row["found"]:
            continue
        m = int(row["M"])
        D = int(row["D"])
        q = tuple(map(int, row["numerators"]))
        assert integer_floor_pair_score(q, D) >= m
        assert 2 * sum(q) ** 2 < 5 * (m + 1) * D
        common3_found.add(m)
    combined_missing = [m for m in odd_missing if m not in common3_found]
    assert max(combined_missing) == 1247
    common221_path = HERE / "fixed_n5_tail_common221_D5000.json"
    common221 = json.loads(_ws.read_text(common221_path, encoding="utf-8"))
    common221_found = set()
    for row in common221["rows"]:
        if not row["found"]:
            continue
        m = int(row["M"])
        D = int(row["D"])
        q = tuple(map(int, row["numerators"]))
        assert integer_floor_pair_score(q, D) >= m
        assert 2 * sum(q) ** 2 < 5 * (m + 1) * D
        common221_found.add(m)
    combined_two_shape_missing = [
        m for m in odd_missing if m not in common3_found and m not in common221_found
    ]
    assert max(combined_two_shape_missing) == 717
    remaining_after_stability_717 = [m for m in combined_two_shape_missing if m != 717]
    assert max(remaining_after_stability_717) == 687
    remaining_after_stability_687 = [m for m in remaining_after_stability_717 if m != 687]
    assert max(remaining_after_stability_687) == 575
    remaining_after_stability_575 = [m for m in remaining_after_stability_687 if m != 575]
    assert max(remaining_after_stability_575) == 565
    remaining_after_cycle_565 = [m for m in remaining_after_stability_575 if m != 565]
    assert max(remaining_after_cycle_565) == 555
    result = {
        "M_bound": bound,
        "admissible_parameter_rows": pair_rows,
        "distinct_odd_scores_certified": len(witness),
        "last_uncertified_odd_score": last_missing,
        "first_contiguous_certified_odd_score": last_missing + 2,
        "last_uncertified_after_exceptional_4047": max(missing_after_exception),
        "first_contiguous_all_step_threshold_after_exceptional_4047": 3198,
        "common3_D5000_filled_old_gaps": len(common3_found),
        "last_unfilled_after_common3_D5000": max(combined_missing),
        "first_contiguous_all_step_threshold_after_common3_D5000": 1248,
        "common221_D5000_filled_remaining_gaps": len(common221_found),
        "last_unfilled_after_two_common_shapes_D5000": max(combined_two_shape_missing),
        "first_contiguous_all_step_threshold_after_two_common_shapes_D5000": 718,
        "M717_stability_certificate": "fixed_n5_m717_step_certificate.json",
        "last_unfilled_after_M717_stability": max(remaining_after_stability_717),
        "first_contiguous_all_step_threshold_after_M717_stability": 688,
        "M687_stability_certificate": "fixed_n5_m687_step_certificate.json",
        "last_unfilled_after_M687_stability": max(remaining_after_stability_687),
        "first_contiguous_all_step_threshold_after_M687_stability": 576,
        "M575_stability_certificate": "fixed_n5_m575_step_certificate.json",
        "last_unfilled_after_M575_stability": max(remaining_after_stability_575),
        "first_contiguous_all_step_threshold_after_M575_stability": 566,
        "M565_cycle_certificate": "fixed_n5_m565_step_certificate.json",
        "last_unfilled_after_M565_cycle": max(remaining_after_cycle_565),
        "first_contiguous_all_step_threshold_after_M565_cycle": 565,
        "selected_witnesses_a_s_u_v": checks,
        "digest_sha256": digest.hexdigest(),
        "all_even_scores": "actual by FIXED_ODD_N_ARITHMETIC_STEPS.md plus finite low-range proof",
        "exceptional_M4047_certificate": {
            "numerators_over_sqrt_350": list(exceptional_4047),
            "actual_score": exceptional_score,
            "cost_square_unsimplified": f"{exceptional_sum * exceptional_sum}/350",
            "strict_gap_below_10120": "38/175",
        },
        "conclusion": "every integer M>=565 is an actual step of fixed n=5",
        "proof_role": "exact finite bridge through 1e6; analytic interval overlap proves the positive branch beyond its uniform threshold",
    }
    write_json_report(HERE / "fixed_n5_eventual_all_steps_audit.json", result)
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
