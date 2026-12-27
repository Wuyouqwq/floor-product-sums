from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stdout
from io import StringIO
from pathlib import Path
from unittest.mock import patch

from math_ai import workspace
from math_ai.frontier import compact_envelope_merge
from math_ai.frontier import compact_frontier_stats
from math_ai.frontier.exports import export_recipe
from math_ai.frontier.schemas import common_frontier_record, common_step_row


class FrontierExportTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name)
        self.original_cwd = Path.cwd()
        (self.root / "research/frontier").mkdir(parents=True)
        self.env_patch = patch.dict(
            os.environ,
            {
                "MATH_AI_PROJECT_ROOT": str(self.root),
                "MATH_AI_RUN_DIR": str(self.root / "runs"),
            },
        )
        self.env_patch.start()

    def tearDown(self) -> None:
        os.chdir(self.original_cwd)
        self.env_patch.stop()
        self.temporary.cleanup()

    def test_common_csv_to_exact_jsonl_schema(self) -> None:
        row = common_step_row(
            start=1,
            end=3,
            denominator=5,
            numerator=8,
            score=3,
            levels=((3, 2), (2, 1)),
            method="bounded_defect_streaming_cap_1",
            main_part=3,
            main_count=2,
            defect_count=1,
        )
        source = self.root / "research/frontier/common.csv"
        with source.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=row.keys())
            writer.writeheader()
            writer.writerow(row)

        output = io.StringIO(newline="")
        result = export_recipe("common_jsonl", "frontier/common.csv", output)
        payload = json.loads(output.getvalue())
        self.assertEqual(result["rows"], 1)
        self.assertEqual(
            payload,
            common_frontier_record(
                start=1,
                end=3,
                denominator=5,
                numerator=8,
                score=3,
                levels=((3, 2), (2, 1)),
                method="bounded_defect_streaming_cap_1",
                main_part=3,
                main_count=2,
                defect_count=1,
            ),
        )
        self.assertEqual(payload["cost_squared"], "64/5")

    def test_common_export_reads_catalogued_gzip_as_a_stream(self) -> None:
        row = common_step_row(
            start=1,
            end=3,
            denominator=5,
            numerator=8,
            score=3,
            levels=((3, 2), (2, 1)),
            method="bounded_defect_streaming_cap_1",
            main_part=3,
            main_count=2,
            defect_count=1,
        )
        text = io.StringIO(newline="")
        writer = csv.DictWriter(text, fieldnames=row.keys())
        writer.writeheader()
        writer.writerow(row)
        raw = text.getvalue().encode("utf-8")
        object_path = self.root / "data/objects/common.csv.gz"
        object_path.parent.mkdir(parents=True)
        object_path.write_bytes(gzip.compress(raw))
        catalog_path = self.root / "data/catalog.json"
        catalog_path.parent.mkdir(parents=True, exist_ok=True)
        catalog_path.write_text(
            json.dumps(
                {
                    "version": 1,
                    "entries": {
                        "frontier/common.csv": {
                            "storage": "gzip",
                            "object": "objects/common.csv.gz",
                            "sha256": hashlib.sha256(raw).hexdigest(),
                            "bytes": len(raw),
                            "mtime_ns": 0,
                        }
                    },
                }
            ),
            encoding="utf-8",
        )

        output = io.StringIO(newline="")
        result = export_recipe("common_jsonl", "frontier/common.csv", output)
        self.assertEqual(result["rows"], 1)
        self.assertEqual(json.loads(output.getvalue())["cost_squared"], "64/5")

    def test_merged_jsonl_to_csv_preserves_decimal_and_construction(self) -> None:
        construction = {
            "kind": "mixed",
            "types": [{"multiplicity": 2, "coordinate": {"kind": "sqrt", "radicand": 3}}],
        }
        row = {
            "range_start": 9,
            "range_end": 11,
            "candidate_score": 11,
            "cost_decimal": "123.450000",
            "cost_expression": "123.45*sqrt(1)",
            "kind": "mixed",
            "method": "fixture",
            "source": "fixture.jsonl",
            "construction": construction,
            "comparison_precision_digits": 180,
        }
        source = self.root / "research/frontier/merged.jsonl"
        source.write_text(json.dumps(row, separators=(",", ":")) + "\n", encoding="utf-8")
        output = io.StringIO(newline="")
        result = export_recipe("frontier_csv", "frontier/merged.jsonl", output)
        parsed = list(csv.DictReader(io.StringIO(output.getvalue(), newline="")))
        self.assertEqual(result["rows"], 1)
        self.assertEqual(parsed[0]["cost_decimal"], "123.450000")
        self.assertEqual(json.loads(parsed[0]["construction_json"]), construction)
        self.assertEqual(parsed[0]["range_start"], "9")

    def test_merged_jsonl_to_platform_catalog_uses_shared_structure(self) -> None:
        row = {
            "range_start": 1,
            "range_end": 3,
            "candidate_score": 3,
            "cost_decimal": "3.000",
            "cost_expression": "6/sqrt(4)",
            "source": "common.csv",
            "construction": {
                "kind": "common_denominator_levels",
                "denominator": 4,
                "levels": [{"part": 4, "multiplicity": 2}, {"part": 2, "multiplicity": 1}],
            },
        }
        source = self.root / "research/frontier/merged.jsonl"
        source.write_text(json.dumps(row) + "\n", encoding="utf-8")
        output = io.StringIO(newline="")
        result = export_recipe("platform_catalog", "frontier/merged.jsonl", output)
        parsed = next(csv.DictReader(io.StringIO(output.getvalue(), newline="")))
        self.assertEqual(result["rows"], 1)
        self.assertEqual(parsed["family"], "common_d1")
        self.assertEqual(parsed["alphabet"], "d1:1,2")
        self.assertEqual(parsed["denominator"], "1")
        self.assertEqual(parsed["tail"], "1")
        self.assertEqual(parsed["cost_decimal"], "3.000")

    def test_malformed_common_row_and_unknown_recipe_fail_closed(self) -> None:
        source = self.root / "research/frontier/common.csv"
        source.write_text(
            "range_start,range_end,candidate_score,cost,d,l,levels,support,main_part,main_count,defect_count,method\n"
            "1,2,99,1.000,5,8,3:2 2:1,3,3,2,1,test\n",
            encoding="utf-8",
        )
        with self.assertRaisesRegex(ValueError, "score does not match"):
            export_recipe("common_jsonl", "frontier/common.csv", io.StringIO())
        with self.assertRaisesRegex(ValueError, "unknown frontier export recipe"):
            export_recipe("not-a-recipe", "frontier/common.csv", io.StringIO())

    def test_path_destination_is_routed_to_run_directory(self) -> None:
        source = self.root / "research/frontier/merged.jsonl"
        row = {
            "range_start": 1,
            "range_end": 1,
            "candidate_score": 1,
            "cost_decimal": "1",
            "cost_expression": "1",
            "kind": "common",
            "method": "fixture",
            "source": "fixture",
            "construction": {
                "kind": "common_denominator_levels",
                "denominator": 1,
                "levels": [{"part": 1, "multiplicity": 2}],
            },
        }
        source.write_text(json.dumps(row) + "\n", encoding="utf-8")
        result = export_recipe(
            "frontier_csv", "frontier/merged.jsonl", Path("frontier/derived.csv")
        )
        target = workspace.run_directory() / "frontier/derived.csv"
        self.assertEqual(result["rows"], 1)
        self.assertTrue(target.is_file())
        with target.open(encoding="utf-8", newline="") as handle:
            self.assertEqual(len(list(csv.DictReader(handle))), 1)

    def test_streaming_and_materialized_merge_share_output_serialization(self) -> None:
        common_row = common_step_row(
            start=1,
            end=3,
            denominator=5,
            numerator=8,
            score=3,
            levels=((3, 2), (2, 1)),
            method="bounded_defect_streaming_cap_1",
            main_part=3,
            main_count=2,
            defect_count=1,
        )
        common_path = self.root / "research/frontier/common.csv"
        with common_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=common_row.keys())
            writer.writeheader()
            writer.writerow(common_row)
        external_path = self.root / "research/frontier/external.jsonl"
        external_path.write_text(
            json.dumps(
                {
                    "score": 5,
                    "cost_decimal": "4.000",
                    "cost_expression": "4",
                    "construction": {
                        "kind": "mixed_fixture",
                        "types": [
                            {"multiplicity": 2, "coordinate": {"kind": "sqrt", "radicand": 2}}
                        ],
                    },
                    "method": "fixture",
                    "source": "external_fixture",
                }
            )
            + "\n",
            encoding="utf-8",
        )

        workspace.run_directory().mkdir(parents=True, exist_ok=True)
        os.chdir(workspace.run_directory())
        try:
            for streaming in (False, True):
                out_name = "stream" if streaming else "materialized"
                argv = [
                    "compact_envelope_merge.py",
                    "--common",
                    "research/frontier/common.csv",
                    "--external",
                    "research/frontier/external.jsonl",
                    "--m-max",
                    "5",
                    "--precision",
                    "80",
                    "--out",
                    out_name,
                ]
                if streaming:
                    argv.append("--streaming")
                with patch.object(sys, "argv", argv), redirect_stdout(StringIO()):
                    compact_envelope_merge.main()
        finally:
            os.chdir(self.original_cwd)

        materialized = self.root / "runs/materialized"
        streamed = self.root / "runs/stream"
        for filename in ("final_frontier_steps_compact.csv", "final_frontier_states_compact.jsonl"):
            self.assertEqual(
                (materialized / filename).read_bytes(), (streamed / filename).read_bytes()
            )
        rows = (
            (streamed / "final_frontier_states_compact.jsonl")
            .read_text(encoding="utf-8")
            .splitlines()
        )
        self.assertEqual([json.loads(line)["range_end"] for line in rows], [3, 5])

    def test_compact_stats_streams_rows_and_prefix_comparison(self) -> None:
        steps_path = self.root / "research/frontier/steps.csv"
        rows = [
            {
                "range_start": 1,
                "range_end": 3,
                "candidate_score": 3,
                "cost_decimal": "2.000",
                "cost_expression": "2/sqrt(1)",
                "kind": "common_denominator_levels",
                "method": "fixture",
                "source": "common",
                "construction_json": json.dumps(
                    {
                        "kind": "common_denominator_levels",
                        "denominator": 1,
                        "levels": [{"part": 1, "multiplicity": 2}],
                    }
                ),
            },
            {
                "range_start": 4,
                "range_end": 6,
                "candidate_score": 6,
                "cost_decimal": "2.500",
                "cost_expression": "5/sqrt(4)",
                "kind": "common_denominator_levels",
                "method": "fixture",
                "source": "common",
                "construction_json": json.dumps(
                    {
                        "kind": "common_denominator_levels",
                        "denominator": 4,
                        "levels": [{"part": 4, "multiplicity": 2}],
                    }
                ),
            },
        ]
        fields = list(rows[0])
        with steps_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=fields)
            writer.writeheader()
            writer.writerows(rows)
        old_path = self.root / "research/frontier/old.csv"
        with old_path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=["range_start", "range_end", "cost_decimal"])
            writer.writeheader()
            writer.writerow({"range_start": 1, "range_end": 3, "cost_decimal": "2.000"})
            writer.writerow({"range_start": 4, "range_end": 6, "cost_decimal": "2.500"})

        argv = [
            "compact_frontier_stats.py",
            "--steps",
            "research/frontier/steps.csv",
            "--old-prefix",
            "research/frontier/old.csv",
            "--out",
            "frontier/stats",
        ]
        with patch.object(sys, "argv", argv), redirect_stdout(StringIO()):
            compact_frontier_stats.main()
        output = self.root / "runs/frontier/stats"
        summary = json.loads((output / "stats.json").read_text(encoding="utf-8"))
        with (output / "platform_catalog.csv").open(encoding="utf-8", newline="") as handle:
            catalog_rows = list(csv.DictReader(handle))
        self.assertEqual(summary["platform_count"], 2)
        self.assertEqual(summary["m_max"], 6)
        self.assertEqual(summary["prefix_comparison"]["rows_or_points_checked"], 2)
        self.assertEqual(summary["prefix_comparison"]["cost_difference_count"], 0)
        self.assertEqual([row["range_start"] for row in catalog_rows], ["1", "4"])


if __name__ == "__main__":
    unittest.main()
