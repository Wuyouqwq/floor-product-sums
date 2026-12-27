"""Workspace-aware CLI for the native mixed-gap skeleton scan."""

from __future__ import annotations

import argparse
import subprocess
from pathlib import Path

from math_ai import workspace as _ws
from math_ai.native import build_source

DEFAULT_INPUT = Path("research/results/mixed_homogeneous_gap_templates_allr_d200_m100000.csv")
DEFAULT_OUTPUT = Path("research/patterns/mixed_gap_skeleton_s1m.csv")


def run(input_path: Path, output_path: Path, s_max: int) -> None:
    if s_max < 1:
        raise ValueError("s-max must be positive")
    source = _ws.source_path("research/patterns/mixed_gap_skeleton_scan.cpp")
    executable = build_source(source)
    stored_input = _ws.input_path(input_path)
    routed_output = _ws.output_path(output_path)
    subprocess.run(
        [
            str(executable),
            "--input",
            str(stored_input),
            "--out",
            str(routed_output),
            "--s-max",
            str(s_max),
        ],
        check=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=DEFAULT_INPUT)
    parser.add_argument("--out", "--output", dest="out", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--s-max", type=int, default=1_000_000)
    args = parser.parse_args()
    run(args.input, args.out, args.s_max)


if __name__ == "__main__":
    main()
