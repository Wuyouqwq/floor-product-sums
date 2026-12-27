"""Exact audit for the finite n=9, k=49 balanced-integer certificate."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
import re

import numpy as np

from math_ai.certificates.fixed_graph_runner_support import sha256_file
from math_ai.certificates.fixed_n9_integer_budget_core import (
    Q5_K49,
    audit_witnesses,
    pair_cell_checks,
    parse_q5_generator_log,
    shifted_matrix_count,
)

HERE = _ws.data_dir("verify")
TOTAL = Q5_K49.shifted_matrices
SURVIVORS = Q5_K49.residual_rows
RESIDUAL = HERE / Q5_K49.residual_file
WITNESS = HERE / Q5_K49.witness_file
LOG = HERE / Q5_K49.generator_log
RESIDUAL_SHA = Q5_K49.residual_sha256
WITNESS_SHA = Q5_K49.witness_sha256


def main() -> None:
    profile = Q5_K49
    pair_cell_checks(profile)
    assert shifted_matrix_count(profile.height, profile.target) == TOTAL

    log = parse_q5_generator_log(_ws.read_text(LOG, encoding="utf-8-sig"), profile)
    assert sha256_file(RESIDUAL) == RESIDUAL_SHA
    assert sha256_file(WITNESS) == WITNESS_SHA
    assert _ws.data_stat(RESIDUAL).st_size == SURVIVORS * 36

    residual = np.memmap(
        _ws.input_path(RESIDUAL),
        dtype=np.uint8,
        mode="r",
        shape=(SURVIVORS, 36),
    )
    witness = np.load(_ws.input_path(WITNESS), mmap_mode="r")
    audit = audit_witnesses(residual, witness, profile)

    result = {
        "theorem": {"F(9,49)": 1066},
        "balanced_witness": "(6^4,5^5)",
        "shifted_matrix_count": TOTAL,
        "closed_by_incremental_4x5_cut": TOTAL - SURVIVORS,
        "three_block_residual_count": SURVIVORS,
        "unique_three_block_templates": audit["unique_partition_count"],
        "minimum_integer_square_delta": audit["minimum_integer_square_delta"],
        "generator": {"nodes": log["nodes"], "cut_prunes": log["cut_prunes"]},
        "sha256": {"residual": RESIDUAL_SHA, "witness": WITNESS_SHA},
        "status": "PASS",
    }
    output = HERE / "fixed_n9_fifth_k49_integer_budget.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
