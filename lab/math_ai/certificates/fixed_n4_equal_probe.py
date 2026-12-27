#!/usr/bin/env python3
"""Inspect the symmetric exact structure of M=55..100 equality candidates."""

from __future__ import annotations

from math_ai import workspace as _ws

import json

from math_ai.theory.fixed_n4_symmetric_polish import EDGES, reduced_value, symmetric_reductions


def main() -> None:
    data = json.loads(
        _ws.read_text(
            _ws.data_dir("verify") / "fixed_n4_cut_survivor_solve_55_100.json",
            encoding="utf-8",
        )
    )
    for row in data["rows"]:
        print("M", row["M"], row["branch"])
        for candidate in row["equal_cost_candidates"]:
            weights = candidate["weights"]
            matrix = [[0] * 4 for _ in range(4)]
            for weight, (i, j) in zip(weights, EDGES):
                matrix[i][j] = matrix[j][i] = weight
            choices = []
            for vertices, parameters in symmetric_reductions(matrix):
                value, A, C, D = reduced_value(*parameters, precision=60)
                choices.append((value, vertices, parameters, A, C, D))
            print(weights, min(choices, default=None))


if __name__ == "__main__":
    main()
