"""Exact audit of the finite q=4 n=9 cut/quotient budgets k=40 and 41."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
from pathlib import Path

import numpy as np

from math_ai.certificates.fixed_n9_integer_budget_core import (
    Q4_K40,
    Q4_K41,
    audit_witnesses,
    pair_cell_checks,
    parse_q4_generator_log,
    shifted_matrix_count,
)
from math_ai.certificates.fixed_graph_runner_support import sha256_file

HERE = _ws.data_dir("verify")


def main() -> None:
    profiles = (Q4_K40, Q4_K41)
    for profile in profiles:
        profile.check_definition()
        pair_cell_checks(profile)
        assert shifted_matrix_count(profile.height, profile.target) == profile.shifted_matrices

    log_text = _ws.read_text(HERE / Q4_K40.generator_log, encoding="utf-8-sig")
    log = parse_q4_generator_log(log_text, Q4_K40)
    residual_path = HERE / Q4_K40.residual_file
    digest = sha256_file(residual_path)
    assert digest == Q4_K40.residual_sha256
    assert _ws.data_stat(residual_path).st_size == Q4_K40.residual_rows * 36
    residual = np.memmap(
        _ws.input_path(residual_path),
        dtype=np.uint8,
        mode="r",
        shape=(Q4_K40.residual_rows, 36),
    )
    rows = []
    for profile in profiles:
        witness_path = HERE / profile.witness_file
        witness = np.load(_ws.input_path(witness_path), mmap_mode="r")
        audit = audit_witnesses(residual, witness, profile, batch_size=8192)
        rows.append(
            {
                "budget": profile.budget,
                "witness_partition_count": audit["unique_partition_count"],
                "minimum_integer_square_delta": audit["minimum_integer_square_delta"],
                "witness_file": witness_path.name,
            }
        )

    result = {
        "theorem": {"F(9,40)": 710, "F(9,41)": 746},
        "shared_normal_form": "a_ij=base+b_ij, 0<=b<=4, sum(b)=63",
        "generator": {
            **log,
            "residual_sha256": digest,
            "source": "fixed_n9_q4_shifted_cut_generator.cpp",
        },
        "quotient_audits": rows,
        "status": "PASS",
    }
    output = HERE / "fixed_n9_fourth_unresolved_integer_budgets.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                "status": result["status"],
                "theorem": result["theorem"],
                "matrices": log["matrix_count"],
                "residual": log["residual_count"],
                "quotient_audits": rows,
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
