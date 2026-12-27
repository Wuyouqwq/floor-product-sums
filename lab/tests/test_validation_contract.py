"""Archive checks bind to archived bytes, and proof assertions stay enabled."""

import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

from math_ai import workspace as ws
from math_ai.checks import check_archive


class RuntimeSafetyTests(unittest.TestCase):
    def test_optimized_python_cannot_silently_remove_certificate_checks(self):
        root = Path(__file__).resolve().parents[1]
        for flags, environment_value in ((["-O"], None), (["-OO"], None), ([], "1")):
            with self.subTest(flags=flags, environment=environment_value):
                environment = {**os.environ, "PYTHONPATH": str(root)}
                environment.pop("PYTHONOPTIMIZE", None)
                if environment_value is not None:
                    environment["PYTHONOPTIMIZE"] = environment_value
                process = subprocess.run(
                    [
                        sys.executable,
                        "-X",
                        "utf8",
                        "-B",
                        *flags,
                        "-c",
                        "import math_ai; print('loaded')",
                    ],
                    cwd=root,
                    env=environment,
                    capture_output=True,
                    text=True,
                    encoding="utf8",
                    timeout=20,
                )
                self.assertNotEqual(process.returncode, 0)
                self.assertIn("-O/-OO", process.stderr)
                self.assertNotIn("loaded", process.stdout)


class ArchiveValidationTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory()
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        environment = patch.dict(
            os.environ,
            {
                "MATH_AI_PROJECT_ROOT": str(self.root),
                "MATH_AI_RUN_DIR": str(self.root / "runs/current"),
            },
        )
        environment.start()
        self.addCleanup(environment.stop)
        self.prefix = "frontier/merged_m1000000000000/final_compact/"
        self.source = self.prefix + "final_frontier_states_compact.jsonl"
        self.external = "frontier/external_t3000_candidates.jsonl"
        rows, previous = [], 0
        for count in range(2, 32):
            score = count * (count - 1) // 2
            rows.append(
                {
                    "range_start": previous + 1,
                    "range_end": score,
                    "candidate_score": score,
                    "cost_decimal": str(count),
                    "construction": {
                        "kind": "common_denominator_levels",
                        "denominator": 1,
                        "levels": [{"part": 1, "multiplicity": count}],
                    },
                }
            )
            previous = score
        external = [
            {
                "score": row["candidate_score"],
                "cost_decimal": row["cost_decimal"],
                "construction": row["construction"],
            }
            for row in rows[:2]
        ]
        payloads = {
            self.prefix
            + "summary.json": json.dumps(
                {
                    "m_max": previous,
                    "frontier_platform_count": 30,
                    "platforms_by_kind": {"common": 30},
                }
            ),
            self.prefix
            + "independent_exact_audit.json": json.dumps(
                {"merged_audit": {"m_max": previous, "platform_count": 30}}
            ),
            self.source: "".join(json.dumps(row) + "\n" for row in rows),
            self.external: "".join(json.dumps(row) + "\n" for row in external),
        }
        self.entries = {
            key: {
                "storage": "inline",
                "text": value,
                "bytes": len(value.encode()),
                "mtime_ns": 1,
                "sha256": hashlib.sha256(value.encode()).hexdigest(),
            }
            for key, value in payloads.items()
        }
        self.fixture = {
            "source": self.source,
            "source_sha256": self.entries[self.source]["sha256"],
            "rows": rows,
            "external_source": self.external,
            "external_source_sha256": self.entries[self.external]["sha256"],
            "external_row_count": len(external),
        }
        (self.root / "data").mkdir()
        (self.root / "tests/fixtures").mkdir(parents=True)
        self.save()

    def save(self):
        (self.root / "data/catalog.json").write_text(
            json.dumps({"version": 1, "entries": self.entries}), encoding="utf8"
        )
        (self.root / "tests/fixtures/frontier_samples.json").write_text(
            json.dumps(self.fixture), encoding="utf8"
        )

    def test_current_run_cannot_shadow_archive_regression_inputs(self):
        for key in self.entries:
            ws.output_path(key).write_text("not an archive", encoding="utf8")
        result = check_archive()
        self.assertEqual(result["status"], "PASS")
        self.assertEqual(result["external_rows"], 2)
        self.assertEqual(result["live_prefix_rows"], 20)

    def test_source_identity_is_required_even_when_a_physical_file_exists(self):
        payload = self.entries.pop(self.source)["text"]
        destination = self.root / "data" / self.source
        destination.parent.mkdir(parents=True)
        destination.write_text(payload, encoding="utf8")
        self.save()
        with self.assertRaisesRegex(ValueError, "different frontier"):
            check_archive()

    def test_truncated_external_stream_is_rejected(self):
        self.entries[self.external]["text"] = ""
        self.save()
        with self.assertRaisesRegex(ValueError, "SHA-256"):
            check_archive()

    def test_external_row_count_is_bound_to_the_fixture(self):
        self.fixture["external_row_count"] = 3
        self.save()
        with self.assertRaisesRegex(ValueError, "unexpected row count"):
            check_archive()

    def test_truncated_frontier_prefix_is_rejected_explicitly(self):
        self.entries[self.source]["text"] = json.dumps(self.fixture["rows"][0]) + "\n"
        self.save()
        with self.assertRaisesRegex(ValueError, "20-row prefix"):
            check_archive()


if __name__ == "__main__":
    unittest.main()
