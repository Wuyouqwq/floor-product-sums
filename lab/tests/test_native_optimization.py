from __future__ import annotations

import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import threading
import time
import unittest
from concurrent.futures import ThreadPoolExecutor
from types import SimpleNamespace
from unittest import mock

from math_ai import native


class NativeOptimizationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="研究 native-test-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        (self.root / "native/common").mkdir(parents=True)
        self.source = self.root / "native/common/tiny.cpp"
        self.header = self.root / "native/common/shared.hpp"
        self.source.write_text(
            '#include "shared.hpp"\nint main() { return value(); }\n', encoding="utf8"
        )
        self.header.write_text("inline int value() { return 0; }\n", encoding="utf8")
        extension = ".exe" if sys.platform == "win32" else ""
        self.executable = self.root / "build/native/common" / f"tiny{extension}"
        self._patch(native.workspace, "project_root", return_value=self.root)
        self._patch(native.workspace, "source_path", side_effect=self._source_path)
        self._patch(native.workspace, "executable_path", return_value=self.executable)
        self._patch(native.shutil, "which", return_value=sys.executable)
        self.compile_calls = 0
        self.run_patch = mock.patch.object(native.subprocess, "run", side_effect=self._compile)
        self.run_patch.start()
        self.addCleanup(self.run_patch.stop)

    def _patch(self, target, name, **kwargs):
        patcher = mock.patch.object(target, name, **kwargs)
        patcher.start()
        self.addCleanup(patcher.stop)

    def _source_path(self, source):
        path = Path(source)
        return path if path.is_absolute() else self.root / "native/common" / path

    def _compile(self, arguments, *, cwd, check):
        self.assertTrue(check)
        self.compile_calls += 1
        self.assertEqual(cwd, self.root)
        source = Path(arguments[arguments.index("-o") - 1])
        output = Path(arguments[arguments.index("-o") + 1])
        self.assertEqual(source, self.source.relative_to(cwd))
        self.assertEqual(output.parent, self.executable.parent.relative_to(cwd))
        (cwd / output).write_bytes(f"fake-native-{self.compile_calls}".encode("ascii"))
        return SimpleNamespace(returncode=0)

    def test_cache_tracks_headers_flags_force_and_corrupt_metadata(self):
        executable = native.build_source("tiny.cpp")
        self.assertEqual(self.compile_calls, 1)
        self.assertEqual(native.build_source("tiny.cpp"), executable)
        self.assertEqual(self.compile_calls, 1)

        extra_header = self.root / "native/common/extra.hpp"
        extra_header.write_text("// newly tracked native input\n", encoding="utf8")
        native.build_source("tiny.cpp")
        self.header.write_text("inline int value() { return 1; }\n", encoding="utf8")
        native.build_source("tiny.cpp")
        native.build_source("tiny.cpp", extra_flags=("-DVALUE=1",))
        native.build_source("tiny.cpp", openmp=True)
        native.build_source("tiny.cpp", force=True)
        self.assertEqual(self.compile_calls, 6)

        metadata = executable.with_suffix(executable.suffix + ".build.json")
        metadata.write_text("{broken", encoding="utf8")
        native.build_source("tiny.cpp")
        self.assertEqual(self.compile_calls, 7)
        self.assertEqual(json.loads(metadata.read_text(encoding="utf8"))["format"], 2)

    def test_failed_force_build_preserves_previous_binary_and_cache_record(self):
        native.build_source("tiny.cpp")
        old_binary = self.executable.read_bytes()
        metadata = self.executable.with_suffix(self.executable.suffix + ".build.json")
        old_record = metadata.read_bytes()
        with mock.patch.object(
            native.subprocess,
            "run",
            side_effect=subprocess.CalledProcessError(9, ["fake-compiler"]),
        ):
            with self.assertRaises(subprocess.CalledProcessError):
                native.build_source("tiny.cpp", force=True)
        self.assertEqual(self.executable.read_bytes(), old_binary)
        self.assertEqual(metadata.read_bytes(), old_record)
        temporary_names = [
            path.name
            for path in self.executable.parent.iterdir()
            if re.fullmatch(r"tiny\.[0-9a-f]{32}(?:\.exe)?", path.name)
        ]
        self.assertEqual(temporary_names, [])

    def test_concurrent_requests_for_one_output_compile_only_once(self):
        calls = 0
        calls_lock = threading.Lock()

        def slow_compile(arguments, *, cwd, check):
            nonlocal calls
            self.assertTrue(check)
            with calls_lock:
                calls += 1
            time.sleep(0.1)
            (cwd / arguments[arguments.index("-o") + 1]).write_bytes(b"one build")
            return SimpleNamespace(returncode=0)

        with mock.patch.object(native.subprocess, "run", side_effect=slow_compile):
            with ThreadPoolExecutor(max_workers=5) as pool:
                outputs = list(pool.map(lambda _: native.build_source("tiny.cpp"), range(5)))
        self.assertEqual(calls, 1)
        expected = str(self.executable).replace("\\", "/").casefold()
        self.assertTrue(
            all(
                str(output).replace("\\", "/").casefold().removeprefix("//?/") == expected
                for output in outputs
            )
        )
        self.assertTrue(self.executable.is_file())

    def test_build_lock_serializes_separate_processes(self):
        lock_path = self.root / "build/process.lock"
        marker = self.root / "build/active.marker"
        first_ready = self.root / "build/first.ready"
        second_ready = self.root / "build/second.ready"
        lock_path.parent.mkdir(parents=True)
        code = "\n".join(
            (
                "import os, sys, time",
                "from pathlib import Path",
                "from math_ai.native import _file_lock",
                "lock_path, marker, ready = map(Path, sys.argv[1:])",
                "ready.write_text('ready', encoding='utf8')",
                "with _file_lock(lock_path):",
                "    try:",
                "        handle = os.open(marker, os.O_CREAT | os.O_EXCL | os.O_WRONLY)",
                "    except FileExistsError:",
                "        raise SystemExit(17)",
                "    try:",
                "        time.sleep(0.75)",
                "    finally:",
                "        os.close(handle)",
                "        marker.unlink(missing_ok=True)",
            )
        )
        project_root = Path(__file__).resolve().parents[1]
        processes = []
        try:
            first = subprocess.Popen(
                [
                    sys.executable,
                    "-B",
                    "-c",
                    code,
                    str(lock_path),
                    str(marker),
                    str(first_ready),
                ],
                cwd=project_root,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            processes.append(first)
            deadline = time.monotonic() + 10
            while not marker.exists() and first.poll() is None and time.monotonic() < deadline:
                time.sleep(0.01)
            self.assertTrue(marker.exists(), "first process did not enter its critical section")
            processes.append(
                subprocess.Popen(
                    [
                        sys.executable,
                        "-B",
                        "-c",
                        code,
                        str(lock_path),
                        str(marker),
                        str(second_ready),
                    ],
                    cwd=project_root,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
            )
            deadline = time.monotonic() + 10
            while not second_ready.exists() and processes[-1].poll() is None:
                if time.monotonic() >= deadline:
                    self.fail("second process did not become ready")
                time.sleep(0.01)
            results = [process.communicate(timeout=15) for process in processes]
        finally:
            for process in processes:
                if process.poll() is None:
                    process.kill()
                    process.communicate()
        self.assertEqual([process.returncode for process in processes], [0, 0], results)
        self.assertFalse(marker.exists())

    def test_source_change_during_compilation_retries_before_publish(self):
        calls = 0

        def mutate_once(arguments, *, cwd, check):
            nonlocal calls
            calls += 1
            if calls == 1:
                self.header.write_text("inline int value() { return 2; }\n", encoding="utf8")
            (cwd / arguments[arguments.index("-o") + 1]).write_bytes(f"attempt-{calls}".encode())
            return SimpleNamespace(returncode=0)

        with mock.patch.object(native.subprocess, "run", side_effect=mutate_once):
            native.build_source("tiny.cpp")
        self.assertEqual(calls, 2)
        self.assertEqual(self.executable.read_bytes(), b"attempt-2")


if __name__ == "__main__":
    unittest.main()
