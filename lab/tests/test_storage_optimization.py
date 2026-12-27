"""Regression tests for streamed data verification and atomic export publication."""

import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

from math_ai import data, workspace as ws


class StorageOptimizationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        environment = patch.dict(
            os.environ,
            {
                "MATH_AI_PROJECT_ROOT": str(self.root),
                "MATH_AI_RUN_DIR": str(self.root / "runs/test"),
            },
        )
        environment.start()
        self.addCleanup(environment.stop)
        (self.root / "data/objects").mkdir(parents=True)
        self.payload = b"expected archive bytes\n"
        self.object = self.root / "data/objects/payload.bin"
        self.object.write_bytes(self.payload)
        self.entries = {
            "verify/payload.bin": {
                "storage": "file",
                "object": "objects/payload.bin",
                "bytes": len(self.payload),
                "sha256": hashlib.sha256(self.payload).hexdigest(),
                "mtime_ns": 1,
            }
        }
        self.save()

    def save(self):
        (self.root / "data/catalog.json").write_text(
            json.dumps({"version": 1, "entries": self.entries}), encoding="utf8"
        )

    def test_materialization_hashes_multiple_stream_chunks(self):
        payload = bytes(range(256)) * 8192
        compressed = gzip.compress(payload, mtime=0)
        (self.root / "data/objects/chunked.gz").write_bytes(compressed)
        self.entries["verify/chunked.bin"] = {
            "storage": "gzip",
            "object": "objects/chunked.gz",
            "bytes": len(payload),
            "sha256": hashlib.sha256(payload).hexdigest(),
            "mtime_ns": 1,
        }
        self.save()

        materialized = ws.input_path("verify/chunked.bin")

        self.assertEqual(materialized.stat().st_size, len(payload))
        materialized_hash = hashlib.sha256(materialized.read_bytes()).hexdigest()
        expected_hash = hashlib.sha256(payload).hexdigest()
        self.assertEqual(materialized_hash, expected_hash)

    def test_corrupt_source_does_not_publish_export(self):
        self.object.write_bytes(b"corrupt archive bytes\n")
        destination = self.root / "exports/result.bin"

        with self.assertRaisesRegex(ValueError, "recorded identity"):
            data.export("verify/payload.bin", destination)

        self.assertFalse(destination.exists())
        self.assertEqual(list(destination.parent.glob("*.tmp")), [])

    def test_corrupted_temporary_is_rejected_before_replacing_export(self):
        destination = self.root / "exports/result.bin"
        destination.parent.mkdir(parents=True)
        destination.write_bytes(b"previous result")
        original_open = Path.open
        changed = False

        def corrupt_before_hash(path, mode="r", *args, **kwargs):
            nonlocal changed
            if (
                not changed
                and mode == "rb"
                and path.parent == destination.parent
                and path.name.startswith(destination.name + ".")
                and path.suffix == ".tmp"
            ):
                with original_open(path, "r+b") as handle:
                    handle.write(b"X")
                changed = True
            return original_open(path, mode, *args, **kwargs)

        with patch.object(Path, "open", new=corrupt_before_hash):
            with self.assertRaisesRegex(ValueError, "recorded identity"):
                data.export("verify/payload.bin", destination, overwrite=True)

        self.assertTrue(changed)
        self.assertEqual(destination.read_bytes(), b"previous result")
        self.assertEqual(list(destination.parent.glob("*.tmp")), [])

    def test_corrupted_materialization_is_rejected_before_publish(self):
        payload = b"materialized archive bytes\n"
        compressed = gzip.compress(payload, mtime=0)
        (self.root / "data/objects/materialized.gz").write_bytes(compressed)
        self.entries["verify/materialized.bin"] = {
            "storage": "gzip",
            "object": "objects/materialized.gz",
            "bytes": len(payload),
            "sha256": hashlib.sha256(payload).hexdigest(),
            "mtime_ns": 1,
        }
        self.save()
        cache_dir = self.root / ".cache/data"
        target = cache_dir / (hashlib.sha256(payload).hexdigest() + ".bin")
        original_open = Path.open
        changed = False

        def corrupt_before_hash(path, mode="r", *args, **kwargs):
            nonlocal changed
            if not changed and mode == "rb" and path.parent == cache_dir and path.suffix == ".tmp":
                with original_open(path, "r+b") as handle:
                    handle.write(b"X")
                changed = True
            return original_open(path, mode, *args, **kwargs)

        with patch.object(Path, "open", new=corrupt_before_hash):
            with self.assertRaisesRegex(ValueError, "recorded identity"):
                ws.input_path("verify/materialized.bin")

        self.assertTrue(changed)
        self.assertFalse(target.exists())
        self.assertEqual(list(cache_dir.glob("*.tmp")), [])

    def test_invalid_text_wrapper_closes_the_open_archive_stream(self):
        raw = io.BytesIO(self.payload)

        with patch.object(ws, "_open_stored_binary", return_value=raw):
            with self.assertRaises(LookupError):
                ws.open_input("verify/payload.bin", encoding="missing-codec-name")

        self.assertTrue(raw.closed)

    def test_no_overwrite_does_not_clobber_a_target_created_during_publish(self):
        destination = self.root / "exports/result.bin"
        method = "rename" if os.name == "nt" else "link"
        publish = getattr(os, method)

        def race_to_publish(source, target, *args, **kwargs):
            Path(target).write_bytes(b"concurrent export")
            return publish(source, target, *args, **kwargs)

        with patch.object(os, method, side_effect=race_to_publish):
            with self.assertRaises(FileExistsError):
                data.export("verify/payload.bin", destination)

        self.assertEqual(destination.read_bytes(), b"concurrent export")
        self.assertEqual(list(destination.parent.glob("*.tmp")), [])


if __name__ == "__main__":
    unittest.main()
