from __future__ import annotations

from math_ai import workspace as _ws

import csv
from fractions import Fraction
import itertools
from pathlib import Path
import subprocess
import shutil
import tempfile
import unittest

HERE = _ws.data_dir("common")
from math_ai.native import build_source


class FixedN4CommonParallelTest(unittest.TestCase):
    @unittest.skipUnless(shutil.which("g++"), "g++ is unavailable")
    def test_small_scan_matches_direct_enumeration(self) -> None:
        executable = build_source(HERE / "fixed_n4_common_parallel.cpp")
        m_max, d_max, defect = 60, 12, 4
        score_max = m_max + 64
        expected: dict[int, Fraction] = {}
        for d in range(1, d_max + 1):
            base_max = int(((m_max + 64) * d / 6.0) ** 0.5) + defect + 8
            for base in range(1, base_max + 1):
                for z, y, x in itertools.combinations_with_replacement(range(defect + 1), 3):
                    q = (base + x, base + y, base + z, base)
                    score = sum(q[i] * q[j] // d for i in range(4) for j in range(i + 1, 4))
                    if not 0 < score <= score_max:
                        continue
                    cost_squared = Fraction(sum(q) ** 2, d)
                    if score not in expected or cost_squared < expected[score]:
                        expected[score] = cost_squared

        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "scan.csv"
            subprocess.run(
                [str(executable), str(m_max), str(d_max), str(defect), str(output)],
                check=True,
                capture_output=True,
                text=True,
            )
            with _ws.open_input(output, encoding="utf-8", newline="") as stream:
                rows = list(csv.DictReader(stream))

        actual = {
            int(row["score"]): Fraction(
                sum(int(row[f"q{i}"]) for i in range(4)) ** 2,
                int(row["d"]),
            )
            for row in rows
        }
        self.assertEqual(expected, actual)


if __name__ == "__main__":
    unittest.main()
