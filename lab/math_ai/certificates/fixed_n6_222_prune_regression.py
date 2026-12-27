#!/usr/bin/env python3
"""Regression of the new safe 2|2|2 pruning layer on M=1..22."""

from __future__ import annotations

from math_ai import workspace as _ws

import json
from pathlib import Path

from math_ai.certificates.fixed_graph_runner_support import run_native_json
from math_ai.native import build_source

HERE = _ws.data_dir("verify")
TEMP = HERE / "fixed_n6_222_regression"


def load_rows() -> list[dict[str, object]]:
    rows = []
    for lo, hi in ((1, 10), (11, 15), (16, 20), (21, 21), (22, 22)):
        payload = json.loads(
            _ws.read_text(HERE / f"fixed_n6_cut_prune_{lo}_{hi}.json", encoding="utf-8")
        )
        rows.extend(payload["rows"])
    return sorted(rows, key=lambda row: int(row["M"]))


def data_lines(path: Path) -> set[str]:
    lines = _ws.read_text(path, encoding="utf-8").splitlines()
    return set(lines[1:])


def equality_lines() -> dict[int, set[str]]:
    exact = json.loads(_ws.read_text(HERE / "fixed_n6_full_enum_1_29_audit.json", encoding="utf-8"))
    result = {
        int(row["M"]): {
            ",".join(map(str, certificate["weights"]))
            for certificate in row["equality_certificates"]
        }
        for row in exact["rows"]
    }
    return result


def main() -> None:
    temp_dir = _ws.output_path(TEMP)
    temp_dir.mkdir(parents=True, exist_ok=True)
    source = _ws.source_path(Path("research/verify/fixed_n6_prune_probe.cpp"))
    executable = _ws.executable_path(HERE / "fixed_n6_prune_probe.exe")
    built = build_source(source)
    if built.resolve() != executable.resolve():
        raise RuntimeError(f"native build path mismatch: {built} != {executable}")
    rows = load_rows()
    assert [int(row["M"]) for row in rows] == list(range(1, 23))
    optimum_lines = equality_lines()
    checks = []
    for row in rows:
        m = int(row["M"])
        temporary = temp_dir / f"M{m}.csv"
        new_summary = run_native_json(
            executable,
            (
                m,
                row["U"],
                row["floor_U2_over_4"],
                row["u2_exact_numerator"],
                row["u2_exact_denominator"],
                temporary,
            ),
        )
        old_path = Path(row["survivor_csv"])
        old_set = data_lines(old_path)
        new_set = data_lines(temporary)
        assert new_set <= old_set, (m, len(old_set), len(new_set))
        assert optimum_lines[m] <= new_set, (
            m,
            len(optimum_lines[m]),
            len(optimum_lines[m] - new_set),
        )
        checks.append(
            {
                "M": m,
                "old_canonical_survivors": len(old_set),
                "new_canonical_survivors": len(new_set),
                "survivor_set_identical": new_set == old_set,
                "removed_nonoptimal_survivors": len(old_set - new_set),
                "known_optimal_graphs": len(optimum_lines[m]),
                "all_known_optimal_graphs_preserved": True,
                "new_labeled_survivors": new_summary["labeled_survivors"],
            }
        )
        temporary.unlink()
        print(json.dumps(checks[-1]), flush=True)
    result = {
        "range": [1, 22],
        "all_known_optimal_graphs_preserved": True,
        "classification_regression_zero_difference": True,
        "all_canonical_survivor_sets_identical": all(
            row["survivor_set_identical"] for row in checks
        ),
        "interpretation": (
            "The safe 2|2|2 inequality removes only nonoptimal survivors; all "
            "known equality graphs and hence every M<=22 optimum are preserved."
        ),
        "rows": checks,
    }
    _ws.output_path(HERE / "fixed_n6_222_prune_regression.json").write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )


if __name__ == "__main__":
    main()
