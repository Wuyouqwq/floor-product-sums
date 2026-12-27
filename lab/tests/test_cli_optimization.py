from __future__ import annotations

import contextlib
import io
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from math_ai import __main__ as cli
from math_ai import workspace


class CliOptimizationTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="cli-test-")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name)
        for relative in (
            "math_ai/core",
            "math_ai",
            "data",
            "native",
            "tests",
        ):
            (self.root / relative).mkdir(parents=True, exist_ok=True)
        (self.root / "data/catalog.json").write_text('{"version":1,"entries":{}}', encoding="utf8")
        (self.root / "math_ai/source_map.json").write_text("{}", encoding="utf8")
        (self.root / "math_ai/aliases.json").write_text(
            json.dumps({"sample-alias": {"module": "math_ai.core.sample", "args": ["--preset"]}}),
            encoding="utf8",
        )
        self.marker = self.root / "imported.txt"
        self.module = self.root / "math_ai/core/sample.py"
        self._write_module(self.module)
        self.root_patch = mock.patch.object(workspace, "project_root", return_value=self.root)
        self.root_patch.start()
        self.addCleanup(self.root_patch.stop)

    def _write_module(self, path):
        path.write_text(
            "\n".join(
                (
                    '"""A small command used by CLI tests."""',
                    "from pathlib import Path",
                    f"Path({str(self.marker)!r}).write_text('imported', encoding='utf8')",
                    'if __name__ == "__main__":',
                    "    pass",
                    "",
                )
            ),
            encoding="utf8",
        )

    def test_command_registry_caches_ast_without_import_and_invalidates_on_change(self):
        with mock.patch.object(cli.ast, "parse", wraps=cli.ast.parse) as parse:
            first = cli.commands()
            first["core.sample"]["description"] = "caller mutation"
            second = cli.commands()
            self.assertEqual(parse.call_count, 1)
        self.assertEqual(second["core.sample"]["description"], "A small command used by CLI tests.")
        self.assertFalse(self.marker.exists())

        added = self.root / "math_ai/core/added.py"
        added.write_text(
            '"""new command"""\nif "__main__" == __name__:\n    pass\n', encoding="utf8"
        )
        self.assertIn("core.added", cli.commands())

    def test_alias_and_ambiguous_stem_resolution(self):
        self.assertEqual(cli.resolve_command("sample-alias"), ("math_ai.core.sample", ["--preset"]))
        duplicate = self.root / "math_ai/theory/sample.py"
        duplicate.parent.mkdir(parents=True)
        duplicate.write_text('if __name__ == "__main__":\n    pass\n', encoding="utf8")
        with self.assertRaisesRegex(ValueError, "Unknown or ambiguous"):
            cli.resolve_command("sample")

    def test_short_menu_and_full_search_are_separate(self):
        for args in ([], ["list"]):
            with contextlib.redirect_stdout(io.StringIO()) as output:
                self.assertEqual(cli.main(args), 0)
            menu = output.getvalue()
            for command in cli.EXAMPLES:
                self.assertIn(command, menu)
            self.assertNotIn("core.sample", menu)
            self.assertIn("list --all", menu)
        for args in (["list", "--all"], ["list", "sample"]):
            with contextlib.redirect_stdout(io.StringIO()) as output:
                self.assertEqual(cli.main(args), 0)
            self.assertIn("core.sample", output.getvalue())
        self.assertFalse(self.marker.exists())

    def test_examples_can_record_an_offline_run_without_unlocking_archive_commands(self):
        (self.root / "data/catalog.json").unlink()
        self._write_module(self.root / "math_ai/core/fixed_n3_scan.py")
        run_dir = self.root / "runs/offline"
        with (
            mock.patch.object(cli, "_require_matching_code_root"),
            mock.patch.object(cli.runpy, "run_module") as run,
            contextlib.redirect_stderr(io.StringIO()),
        ):
            self.assertEqual(cli.main(["run", "--run-dir", str(run_dir),
                                       "fixed_n3_scan", "--", "--max", "40"]), 0)
            self.assertEqual(cli.main(["run", "sample"]), 1)
            run.assert_called_once_with("math_ai.core.fixed_n3_scan", run_name="__main__")
        record = json.loads((run_dir / "run.json").read_text(encoding="utf8"))
        self.assertIsNone(record["catalog_sha256"])
        self.assertEqual(record["arguments"], ["--max", "40"])
        self.assertEqual(record["status"], "complete")

    def test_build_all_leaves_independent_proofs_to_their_own_launchers(self):
        for path in ("native/common/example.cpp", "native/joint/proof.cpp",
                     "native/qbridge.cpp", "native/frontier/rust/Cargo.toml"):
            (self.root / path).parent.mkdir(exist_ok=True, parents=True)
            (self.root / path).touch()
        (self.root / "math_ai/source_map.json").write_text(
            json.dumps({"research/common/example.cpp": "native/common/example.cpp"}), "utf8"
        )
        with (
            mock.patch.object(cli, "_require_matching_code_root"),
            mock.patch("math_ai.native.build_source") as cpp,
            mock.patch("math_ai.native.build_rust") as rust,
            contextlib.redirect_stdout(io.StringIO()),
        ):
            self.assertEqual(cli.main(["build", "all"]), 0)
            cpp.assert_called_once_with(self.root / "native/common/example.cpp", force=False)
            rust.assert_called_once_with(force=False)

    def test_data_wheel_boundary_is_a_clear_error_instead_of_an_empty_summary(self):
        (self.root / "data/catalog.json").unlink()
        error_output = io.StringIO()
        with contextlib.redirect_stderr(error_output):
            status = cli.main(["data", "summary"])
        self.assertEqual(status, 1)
        self.assertIn("The standard wheel omits the data", error_output.getvalue())

    def test_cli_rejects_negative_limit_and_malformed_results_shape(self):
        error_output = io.StringIO()
        with contextlib.redirect_stderr(error_output):
            status = cli.main(["data", "list", "--limit", "-1"])
        self.assertEqual(status, 1)
        self.assertIn("zero or greater", error_output.getvalue())

        (self.root / "docs").mkdir()
        (self.root / "docs/report-index.json").write_text('{"entries":{}}', encoding="utf8")
        error_output = io.StringIO()
        with contextlib.redirect_stderr(error_output):
            status = cli.main(["results", "--json"])
        self.assertEqual(status, 1)
        self.assertIn("a list of objects", error_output.getvalue())

    def test_executing_a_different_workspace_root_is_rejected(self):
        error_output = io.StringIO()
        with contextlib.redirect_stderr(error_output):
            status = cli.main(["run", "sample"])
        self.assertEqual(status, 1)
        self.assertIn("MATH_AI_PROJECT_ROOT", error_output.getvalue())
        self.assertFalse((self.root / "runs").exists())

    def test_run_failure_records_state_and_restores_process_globals(self):
        run_dir = self.root / "runs/failure"
        original_argv = sys.argv
        original_directory = Path.cwd()

        def fail(module, run_name):
            self.assertEqual(module, "math_ai.core.sample")
            self.assertEqual(run_name, "__main__")
            self.assertEqual(sys.argv, [module, "--preset", "--extra"])
            self.assertEqual(Path.cwd(), run_dir.resolve())
            self.assertEqual(os.environ["MATH_AI_RUN_DIR"], str(run_dir.resolve()))
            raise ValueError("research failed")

        error_output = io.StringIO()
        with mock.patch.dict(
            os.environ,
            {
                "MATH_AI_RUN_DIR": "preexisting-run-dir",
                "MATH_AI_PROJECT_ROOT": str(self.root),
            },
        ):
            with (
                mock.patch.object(cli, "_require_matching_code_root"),
                mock.patch.object(cli.runpy, "run_module", side_effect=fail),
                contextlib.redirect_stderr(error_output),
            ):
                status = cli.main(["run", "--run-dir", str(run_dir), "sample-alias", "--extra"])
            self.assertEqual(status, 1)
            self.assertIn("research failed", error_output.getvalue())
            self.assertIs(sys.argv, original_argv)
            self.assertEqual(Path.cwd(), original_directory)
            self.assertEqual(os.environ["MATH_AI_RUN_DIR"], "preexisting-run-dir")
            self.assertEqual(os.environ["MATH_AI_PROJECT_ROOT"], str(self.root))
        record = json.loads((run_dir / "run.json").read_text(encoding="utf8"))
        self.assertEqual(record["status"], "failed")
        self.assertEqual(record["exception"]["type"], "ValueError")
        self.assertEqual(record["exception"]["message"], "research failed")

    def test_nonzero_system_exit_is_recorded_and_propagated(self):
        run_dir = self.root / "runs/system-exit"
        with (
            mock.patch.object(cli, "_require_matching_code_root"),
            mock.patch.object(cli.runpy, "run_module", side_effect=SystemExit(7)),
            contextlib.redirect_stderr(io.StringIO()),
            self.assertRaises(SystemExit) as raised,
        ):
            cli.main(["run", "--run-dir", str(run_dir), "sample"])
        self.assertEqual(raised.exception.code, 7)
        record = json.loads((run_dir / "run.json").read_text(encoding="utf8"))
        self.assertEqual(record["status"], "failed")
        self.assertEqual(record["exception"]["exit_code"], 7)


if __name__ == "__main__":
    unittest.main()
