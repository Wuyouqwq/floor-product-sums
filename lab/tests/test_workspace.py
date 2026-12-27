"""Storage migration contracts: byte identity, isolation, and corruption checks."""

import gzip
import hashlib
import json
import lzma
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from math_ai import workspace as ws


class WorkspaceTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        self.environment = patch.dict(
            os.environ,
            {
                "MATH_AI_PROJECT_ROOT": str(self.root),
                "MATH_AI_RUN_DIR": str(self.root / "runs/test"),
            },
        )
        self.environment.start()
        self.addCleanup(self.environment.stop)
        (self.root / "data/objects").mkdir(parents=True)
        self.payload = "可复现\r\nsecond line\n".encode("utf8")
        identity = {
            "sha256": hashlib.sha256(self.payload).hexdigest(),
            "bytes": len(self.payload),
            "mtime_ns": 1,
        }
        self.entries = {
            "verify/inline.txt": {
                **identity,
                "storage": "inline",
                "text": self.payload.decode("utf8"),
            },
            "verify/compressed.txt": {**identity, "storage": "gzip", "object": "objects/text.gz"},
            "verify/raw.bin": {**identity, "storage": "file", "object": "objects/raw.bin"},
            "verify/nested/alias.txt": {
                **identity,
                "storage": "alias",
                "source": "verify/inline.txt",
            },
        }
        (self.root / "data/objects/text.gz").write_bytes(gzip.compress(self.payload, mtime=0))
        (self.root / "data/objects/raw.bin").write_bytes(self.payload)
        self.save()

    def save(self):
        (self.root / "data/catalog.json").write_text(
            json.dumps({"version": 1, "entries": self.entries}), encoding="utf8"
        )

    def test_storage_forms_preserve_bytes_without_text_cache(self):
        for key in self.entries:
            with self.subTest(key=key):
                self.assertEqual(ws.read_bytes(key), self.payload)
                self.assertEqual(ws.read_text(key, newline=""), self.payload.decode())
                self.assertEqual(ws.data_stat(key).st_size, len(self.payload))
        self.assertFalse((self.root / ".cache").exists())

    def test_report_projections_preserve_original_bytes_without_cache_files(self):
        from math_ai import data

        def add(key, original, **extra):
            self.entries[key] = dict(
                storage="report", source="verify/master.json", field="rows",
                bytes=len(original), sha256=hashlib.sha256(original).hexdigest(), **extra
            )

        self.entries["verify/master.json"] = {
            "storage": "inline", "text": '{"rows":[{"M":1},{"M":2}]}'
        }
        add("verify/view-1", b'{\r\n  "M": 2\r\n}', projection="one", index=1)
        add("verify/view-2", b'{"M": 1}\r\n{"M": 2}\r\n', projection="lines")
        add("verify/view-3",
            b'{\r\n  "rows": [\r\n    {\r\n      "M": 1\r\n    }\r\n  ],\r\n  "end": 1\r\n}\r\n',
            projection="prefix", count=1, header='{"rows":null,"end":1}', final_newline=True)
        add("verify/view-4",
            b'{\r\n  "start": 1,\r\n  "rows": [\r\n    {\r\n      "M": 1\r\n    }\r\n  ]\r\n}',
            projection="prefix", count=1, header='{"start":1,"rows":null}', final_newline=False)
        self.save()
        ws.output_path("verify/master.json").write_text("not the archive", encoding="utf8")
        self.assertEqual(data.verify("verify/view-*")["logical_entries"], 4)
        self.assertFalse((self.root / ".cache").exists())
        self.entries["verify/view-1"]["index"] = 0
        self.entries["verify/view-2"]["field"] = "other"
        self.entries["verify/view-3"]["header"] = '{"rows":null,"end":2}'
        self.entries["verify/master.json"]["text"] = '{"rows":[{"M":1},{"M":2}],"other":[]}'
        self.save()
        for key in ("verify/view-1", "verify/view-2", "verify/view-3"):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, "recorded identity"):
                ws.read_bytes(key)
        self.assertFalse((self.root / ".cache").exists())

    def test_four_vertex_cut_csv_keeps_order_and_rejects_wrong_inputs(self):
        key = "verify/fixed_n4_cut_survivors_M2.csv"
        original = (b"w01,w02,w03,w12,w13,w23\r\n0,0,0,0,0,2\r\n"
                    b"0,0,0,0,1,1\r\n0,0,1,1,0,0\r\n")
        self.entries[key] = dict(
            storage="cut4", score=2, limit=2, bytes=len(original),
            sha256=hashlib.sha256(original).hexdigest(), mtime_ns=1
        )
        self.save()
        self.assertEqual(ws.read_bytes(key), original)
        self.assertEqual(ws.read_text(key, newline=""), original.decode("ascii"))
        self.assertFalse((self.root / ".cache").exists())
        self.entries[key].update(score=3)
        self.save()
        with self.assertRaisesRegex(ValueError, "recorded identity"):
            ws.read_bytes(key)
        self.entries[key].update(limit=3)
        self.save()
        with self.assertRaisesRegex(ValueError, "cut parameters"):
            ws.read_bytes(key)

    def test_archive_reconstruction_ignores_running_experiment(self):
        from math_ai import data

        def add(key, raw, **fields):
            self.entries[key] = dict(
                bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest(), **fields
            )

        objects = self.root / "data/objects"
        (objects / "old.xz").write_bytes(lzma.compress(self.payload))
        add("verify/old.bin", self.payload, storage="xz", object="objects/old.xz")
        jobs = '{"jobs":[{"s":1},{"s":2}]}'
        add("verify/jobs.json", jobs.encode(), storage="inline", text=jobs)
        add("verify/part.json", b'{"s": 2}', storage="job", source="verify/jobs.json", index=1)
        ws.output_path("verify/jobs.json").write_text("invalid", encoding="utf8")
        big = '{"source":"big.jsonl"}\r\n{}\n'
        add("frontier/big.jsonl", big.encode(), storage="inline", text=big)
        add("frontier/small.jsonl", b'{"source":"small.jsonl"}\r\n',
            storage="derived", source="frontier/big.jsonl", recipe="mixed_prefix",
            filename="small.jsonl", rows=1)
        add("frontier/head.jsonl", big.splitlines(keepends=True)[0].encode(),
            storage="derived", source="frontier/big.jsonl", recipe="parts_prefix")
        row = b'{"cost":2.000,"construction":{"parts":[2,1,1],"denominator":2,"floor_edges":null}}\n'
        (objects / "edges.gz").write_bytes(gzip.compress(row))
        expanded = row.replace(b"null", b"[[0,1,1],[0,2,1]]")
        add("frontier/full.jsonl", expanded, storage="derived",
            recipe="floor_edges", object="objects/edges.gz")
        self.save()
        self.assertEqual(data.verify()["logical_entries"], len(self.entries))
        self.assertFalse((self.root / ".cache").exists())
        self.assertEqual(ws.input_path("verify/old.bin").read_bytes(), self.payload)
        self.assertEqual(ws.read_bytes("verify/part.json"), b'{"s": 2}')
        self.assertEqual(ws.read_bytes("frontier/full.jsonl"), expanded)
        data.export("frontier/small.jsonl", self.root / "copy")
        self.assertEqual((self.root / "copy").read_bytes(), b'{"source":"small.jsonl"}\r\n')

    def test_materialization_checks_identity_and_reuses_verified_file(self):
        path = ws.input_path("verify/compressed.txt")
        self.assertEqual(path.read_bytes(), self.payload)
        first_time = path.stat().st_mtime_ns
        self.assertEqual(ws.input_path("verify/compressed.txt").stat().st_mtime_ns, first_time)
        path.write_bytes(b"corrupt")
        self.assertEqual(ws.input_path("verify/compressed.txt").read_bytes(), self.payload)
        self.entries["verify/compressed.txt"]["sha256"] = "0" * 64
        self.save()
        with self.assertRaises(ValueError):
            ws.input_path("verify/compressed.txt")

    def test_output_shadows_input_only_in_current_run(self):
        output = ws.output_path(ws.data_dir("verify") / "inline.txt")
        output.write_text("new result", encoding="utf8")
        self.assertEqual(output, self.root / "runs/test/verify/inline.txt")
        self.assertEqual(ws.read_text("verify/inline.txt"), "new result")
        self.assertEqual(ws.read_bytes("verify/inline.txt", archived=True), self.payload)
        self.assertEqual(
            ws.catalog()["entries"]["verify/inline.txt"]["text"], self.payload.decode()
        )
        with patch.dict(os.environ, {"MATH_AI_RUN_DIR": str(self.root / "runs/another")}):
            self.assertEqual(ws.read_bytes("verify/inline.txt"), self.payload)

    def test_directories_globs_and_alias_cycles(self):
        directory = ws.data_dir("verify")
        self.assertTrue(ws.data_exists(directory))
        self.assertFalse(ws.data_is_file(directory))
        self.assertEqual(len(list(ws.data_glob(directory, "*.txt"))), 2)
        self.assertEqual(len(list(ws.data_glob(directory, "*.txt", recursive=True))), 3)
        self.entries["verify/inline.txt"] = {
            "storage": "alias",
            "source": "verify/nested/alias.txt",
        }
        self.save()
        with self.assertRaisesRegex(ValueError, "cycle"):
            ws.read_bytes("verify/inline.txt")

    def test_read_only_and_object_path_boundary(self):
        with self.assertRaises(ValueError):
            ws.open_input("verify/raw.bin", "wb")
        self.entries["verify/raw.bin"]["object"] = "../outside.bin"
        self.save()
        with self.assertRaises(ValueError):
            ws.input_path("verify/raw.bin")

    def test_failed_checkpoint_publication_preserves_previous_result(self):
        from math_ai.artifacts import write_text

        target = write_text("verify/checkpoint.json", '{"step":1}')
        with patch.object(Path, "replace", side_effect=OSError("publication failed")):
            with self.assertRaises(OSError):
                write_text("verify/checkpoint.json", '{"step":2}')
        self.assertEqual(target.read_text(), '{"step":1}')
        self.assertEqual(list(target.parent.glob("*.tmp")), [])

    def test_derived_export_uses_canonical_archive_source_and_checks_hash(self):
        from math_ai import data

        row = {
            "range_start": 1,
            "range_end": 1,
            "candidate_score": 1,
            "cost_decimal": "2",
            "cost_expression": "2",
            "kind": "common",
            "method": "fixture",
            "source": "fixture",
            "construction": {"x": 1},
        }
        raw = (json.dumps(row) + "\n").encode()
        expected = (
            "range_start,range_end,candidate_score,cost_decimal,cost_expression,kind,method,source,construction_json\r\n"
            '1,1,1,2,2,common,fixture,fixture,"{""x"":1}"\r\n'
        ).encode()
        self.entries["frontier/input.jsonl"] = {
            "storage": "inline",
            "text": raw.decode(),
            "bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "mtime_ns": 1,
        }
        self.entries["frontier/derived.csv"] = {
            "storage": "derived",
            "source": "frontier/input.jsonl",
            "recipe": "frontier_csv",
            "bytes": len(expected),
            "sha256": hashlib.sha256(expected).hexdigest(),
            "mtime_ns": 1,
        }
        self.save()
        ws.output_path("frontier/input.jsonl").write_text("invalid run output", encoding="utf8")
        result = data.verify("frontier/derived.csv")
        self.assertEqual(result["uncompressed_bytes_checked"], len(expected))
        self.assertFalse((self.root / ".cache").exists())
        destination = self.root / "export.csv"
        data.export("frontier/derived.csv", destination)
        self.assertEqual(destination.read_bytes(), expected)
        self.assertEqual(ws.input_path("frontier/derived.csv").read_bytes(), expected)
        with self.assertRaises(FileExistsError):
            data.export("frontier/derived.csv", destination)


if __name__ == "__main__":
    unittest.main()
