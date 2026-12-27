"""Reproduce computations for sums of floored pairwise products. Run without arguments for examples."""

from __future__ import annotations

import argparse
import ast
from datetime import datetime
import hashlib
import importlib
import inspect
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import unittest
import uuid

from math_ai import workspace as ws

_COMMAND_CACHE = {}

# Keep the default menu short. These modules can also record a run without an archive.
EXAMPLES = {
    "theory.prices": (
        "For each target M, compute the minimum sum g(M), the number N(M) of exact optimizers "
        "and the number K₃(M) of those with at most three distinct positive values.",
        "2712 2713 2714 --count --three",
    ),
    "theory.inverse": ("Given a count r of exact optimizers, find all targets M with N(M) = r.", "13 29 54 55"),
    "theory.exception_counts": (
        "Compute the distribution of the minimum number of exceptions E(M) by plateau.",
        "100000 --changes",
    ),
    "theory.joint_counts": (
        "Compute the joint distribution of the minimum number of distinct positive values D(M) "
        "and the minimum number of exceptions E(M).",
        "100000 --changes --table",
    ),
    "theory.verify_unrestricted": (
        "Verify the minimum sum over real vectors by interval arithmetic. Requires PowerShell 7.",
        "17 31 381 --vectors",
    ),
    "core.fixed_n3_scan": ("Enumerate integer edge weights in dimension three and record the run.", "--max 40"),
}


def show_examples():
    print("Run these examples from lab with Python assertions enabled. No archived tables are needed.")
    for name, (label, arguments) in EXAMPLES.items():
        action = f"math_ai.{name}" if name.startswith("theory.") else f"math_ai run {name} --"
        print(f"\n{label}\n  python -B -X utf8 -m {action} {arguments}")
    print("\nUse python -m math_ai list KEYWORD to search or python -m math_ai list --all to list all tools.")
    print("See lab/README.md for the scope of the proofs and the expected output.")


def _is_main_guard(expression):
    if (
        not isinstance(expression, ast.Compare)
        or len(expression.ops) != 1
        or not isinstance(expression.ops[0], ast.Eq)
        or len(expression.comparators) != 1
    ):
        return False
    pairs = ((expression.left, expression.comparators[0]),)
    pairs += ((expression.comparators[0], expression.left),)
    return any(
        isinstance(name, ast.Name)
        and name.id == "__name__"
        and isinstance(value, ast.Constant)
        and value.value == "__main__"
        for name, value in pairs
    )


def commands():
    """Discover guarded modules without importing or executing research code."""
    root = ws.project_root().resolve()
    package = root / "math_ai"
    files = []
    for path in sorted(package.rglob("*.py")):
        relative = path.relative_to(root).with_suffix("")
        if len(relative.parts) != 3 or path.stem.startswith("_"):
            continue
        state = path.stat()
        files.append(
            (
                relative.as_posix() + ".py",
                state.st_size,
                state.st_mtime_ns,
                state.st_ctime_ns,
                state.st_ino,
            )
        )
    snapshot = tuple(files)
    cache_key = str(root)
    cached = _COMMAND_CACHE.get(cache_key)
    if cached and cached[0] == snapshot:
        return {name: dict(entry) for name, entry in cached[1].items()}

    entries = {}
    for filename, *_ in snapshot:
        path = root / filename
        tree = ast.parse(path.read_text(encoding="utf8"), filename=str(path))
        if any(isinstance(node, ast.If) and _is_main_guard(node.test) for node in tree.body):
            relative = path.relative_to(root).with_suffix("")
            name = ".".join(relative.parts[1:])
            entries[name] = {
                "module": ".".join(relative.parts),
                "description": (ast.get_docstring(tree) or path.stem).splitlines()[0],
            }
    if len(_COMMAND_CACHE) >= 4 and cache_key not in _COMMAND_CACHE:
        _COMMAND_CACHE.clear()
    _COMMAND_CACHE[cache_key] = (snapshot, entries)
    return {name: dict(entry) for name, entry in entries.items()}


def resolve_command(name):
    """Resolve an alias, full module path, registered name, or unique file stem."""
    aliases = ws.project_root() / "math_ai/aliases.json"
    if aliases.is_file():
        document = json.loads(aliases.read_text(encoding="utf8"))
        if not isinstance(document, dict):
            raise ValueError("The command alias file must contain a JSON object")
        if name in document:
            entry = document[name]
            if not isinstance(entry, dict) or not isinstance(entry.get("module"), str):
                raise ValueError(f"Invalid configuration for command alias {name!r}")
            arguments = entry.get("args", [])
            if not isinstance(arguments, list) or not all(
                isinstance(argument, str) for argument in arguments
            ):
                raise ValueError(f"Arguments for command alias {name!r} must be a list of strings")
            return entry["module"], arguments
    registry = commands()
    if name.startswith("math_ai."):
        name = name[len("math_ai.") :]
    if name in registry:
        return registry[name]["module"], []
    matches = [
        entry["module"]
        for key, entry in registry.items()
        if key.rsplit(".", 1)[-1] == name.removesuffix(".py")
    ]
    if len(matches) == 1:
        return matches[0], []
    raise ValueError(f"Unknown or ambiguous command {name!r}. Use python -m math_ai list to find a command.")


def run_tests(pattern="test_*.py"):
    suite = unittest.TestSuite()
    for path in sorted((ws.project_root() / "tests").rglob(pattern)):
        module = importlib.import_module(
            ".".join(path.relative_to(ws.project_root()).with_suffix("").parts)
        )
        suite.addTests(unittest.defaultTestLoader.loadTestsFromModule(module))
        for name, function in inspect.getmembers(module, inspect.isfunction):
            if name.startswith("test_") and function.__module__ == module.__name__:
                if inspect.signature(function).parameters:
                    raise ValueError(
                        f"Standalone test requires unsupported fixtures: {module.__name__}.{name}"
                    )
                suite.addTest(
                    unittest.FunctionTestCase(function, description=f"{module.__name__}.{name}")
                )
    result = unittest.TextTestRunner(verbosity=1).run(suite)
    if not result.wasSuccessful():
        raise RuntimeError(
            f"Verification failed with {len(result.failures)} failures and {len(result.errors)} errors"
        )
    return {"tests": result.testsRun, "skipped": len(result.skipped)}


def _print(value):
    print(json.dumps(value, ensure_ascii=False, indent=2))


def code_identity():
    """Hash the current workspace's Python and native source inputs."""
    digest = hashlib.sha256()
    root = ws.project_root()
    paths = [
        path
        for folder in ("math_ai", "native")
        for path in (root / folder).rglob("*")
        if path.suffix in {".py", ".cpp", ".h", ".hpp", ".rs", ".toml", ".lock", ".json"}
    ]
    for path in sorted(paths):
        digest.update(path.relative_to(root).as_posix().encode("utf8"))
        digest.update(b"\0")
        digest.update(path.read_bytes())
    return digest.hexdigest()


def _require_matching_code_root():
    package_root = Path(__file__).resolve().parents[1]
    workspace_root = ws.project_root().resolve()
    if package_root != workspace_root:
        raise RuntimeError(
            f"The CLI is running from {package_root} and MATH_AI_PROJECT_ROOT points to {workspace_root}. "
            "For run, check or build, both paths must refer to the same source checkout."
        )


def _require_workspace_files(action, required):
    root = ws.project_root()
    missing = [name for name in required if not (root / name).exists()]
    if missing:
        if "data/catalog.json" in missing:
            raise RuntimeError(
                f"{action} requires the local archive at lab/data/catalog.json and its compressed objects. "
                "The standard wheel omits the data. The lightweight research package also omits the archive. "
                "To check examples of the current results, run python -B -m unittest tests.test_highlights from lab."
            )
        raise RuntimeError(
            f"{action} requires a full Math AI source checkout. This workspace is missing {', '.join(missing)}. "
            "The standard wheel omits the data, native sources, tests and documentation. "
            "Run `python -B -m math_ai ...` from the source checkout "
            "or run `pip install -e .` there and use `math-ai`."
        )


def _write_json(path, value):
    temporary = path.with_name(f".{path.name}.{uuid.uuid4().hex}.tmp")
    try:
        temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2), encoding="utf8")
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)


def _exception_record(error):
    result = {"type": type(error).__name__, "message": str(error)}
    if isinstance(error, SystemExit):
        code = error.code
        result["exit_code"] = (
            code if code is None or isinstance(code, (str, int, float, bool)) else repr(code)
        )
    return result


def _run(args):
    _require_matching_code_root()
    _require_workspace_files("run", ("math_ai/source_map.json", "native"))
    module, preset = resolve_command(args.command)
    if module.removeprefix("math_ai.") not in EXAMPLES:
        _require_workspace_files("run", ("data/catalog.json",))
    run_dir = (
        args.run_dir
        or ws.project_root()
        / "runs"
        / (datetime.now().strftime("%Y%m%d-%H%M%S-%f") + "-" + module.rsplit(".", 1)[-1])
    ).resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    arguments = args.arguments[1:] if args.arguments[:1] == ["--"] else args.arguments
    catalog_path = ws.project_root() / "data/catalog.json"
    record = {
        "module": module,
        "arguments": [*preset, *arguments],
        "run_directory": str(run_dir),
        "status": "running",
        "started": datetime.now().astimezone().isoformat(),
        "python": sys.version,
        "code_sha256": code_identity(),
        "catalog_sha256": (
            hashlib.sha256(catalog_path.read_bytes()).hexdigest() if catalog_path.is_file() else None
        ),
    }
    manifest = run_dir / "run.json"
    _write_json(manifest, record)
    print(f"Run output: {run_dir}", file=sys.stderr)

    original_directory = Path.cwd()
    original_argv = sys.argv
    environment_names = ("MATH_AI_RUN_DIR", "MATH_AI_PROJECT_ROOT")
    original_environment = {name: os.environ.get(name) for name in environment_names}
    failure = None
    failure_traceback = None
    try:
        os.environ["MATH_AI_RUN_DIR"] = str(run_dir)
        os.environ["MATH_AI_PROJECT_ROOT"] = str(ws.project_root())
        sys.argv = [module, *preset, *arguments]
        os.chdir(run_dir)
        runpy.run_module(module, run_name="__main__")
        record["status"] = "complete"
    except BaseException as error:
        record["status"] = (
            "complete" if isinstance(error, SystemExit) and error.code in (None, 0) else "failed"
        )
        record["exception"] = _exception_record(error)
        failure = error
        failure_traceback = error.__traceback__

    restore_error = None
    try:
        os.chdir(original_directory)
    except BaseException as error:
        restore_error = error
    sys.argv = original_argv
    for name, value in original_environment.items():
        if value is None:
            os.environ.pop(name, None)
        else:
            os.environ[name] = value
    if restore_error is not None:
        record["status"] = "failed"
        record["cleanup_exception"] = _exception_record(restore_error)
        if failure is None:
            failure = restore_error
            failure_traceback = restore_error.__traceback__
    record["finished"] = datetime.now().astimezone().isoformat()
    try:
        _write_json(manifest, record)
    except BaseException as error:
        if failure is not None:
            raise error from failure
        raise
    if failure is not None:
        raise failure.with_traceback(failure_traceback)


def _dispatch(args):
    if args.action == "list":
        if not args.filter and not args.all:
            show_examples()
            return 0
        for name, entry in commands().items():
            match = (
                name.startswith(args.filter + ".")
                if args.filter in {"core", "frontier", "theory", "certificates", "patterns"}
                else args.filter.lower() in (name + entry["description"]).lower()
            )
            if match:
                print(f"{name}\n  {entry['description']}")
    elif args.action == "run":
        _run(args)
    elif args.action == "check":
        _require_matching_code_root()
        required = ("tests",) if args.tests_only else ("tests", "data/catalog.json")
        _require_workspace_files("check", required)
        result = {"status": "PASS", **run_tests(args.pattern)}
        if not args.tests_only:
            from math_ai.checks import check_archive

            result["archive_smoke"] = check_archive()
        _print(result)
    elif args.action == "data":
        _require_workspace_files("data", ("data/catalog.json",))
        from math_ai import data as archive

        if args.data_action == "summary":
            _print(archive.summary())
        elif args.data_action == "list":
            if args.limit < 0:
                raise ValueError("--limit must be zero or greater")
            entries = archive.select(args.pattern)
            _print(
                {
                    "matched": len(entries),
                    "entries": [
                        {"key": key, "storage": entry["storage"], "bytes": entry["bytes"]}
                        for key, entry in list(entries.items())[: args.limit]
                    ],
                }
            )
        elif args.data_action == "verify":
            _print(archive.verify(args.pattern))
        else:
            _print(archive.export(args.key, args.destination, overwrite=args.overwrite))
    elif args.action == "build":
        _require_matching_code_root()
        from math_ai.native import build_source, build_rust

        required = ["math_ai/source_map.json", "native"]
        if args.source == "rust":
            required.append("native/frontier/rust/Cargo.toml")
        elif args.source == "all":
            required.append("native/frontier/rust/Cargo.toml")
        _require_workspace_files("build", required)
        if args.source == "rust":
            print(build_rust(force=args.force))
        elif args.source == "all":
            # Independent proofs in native/joint and qbridge have their own flags
            # and launchers. Only the archive programs have registered output paths.
            root = ws.project_root()
            paths = json.loads((root / "math_ai/source_map.json").read_text("utf8")).values()
            registered = set(paths)
            for path in sorted((root / "native").rglob("*.cpp")):
                if path.relative_to(root).as_posix() in registered:
                    print(build_source(path, force=args.force), flush=True)
            print(build_rust(force=args.force))
        else:
            print(build_source(args.source, force=args.force))
    elif args.action == "results":
        _require_workspace_files("results", ("docs/report-index.json",))
        directory = ws.project_root() / "docs/report-index.json"
        document = json.loads(directory.read_text(encoding="utf8"))
        if isinstance(document, list):
            entries = document
        elif isinstance(document, dict):
            entries = document.get("entries", document.get("reports", []))
        else:
            raise ValueError("The report index must be a list of records or a JSON object")
        if not isinstance(entries, list) or not all(isinstance(entry, dict) for entry in entries):
            raise ValueError("The entries or reports field of the report index must be a list of objects")
        matches = [
            entry
            for entry in entries
            if args.query.lower() in json.dumps(entry, ensure_ascii=False).lower()
        ]
        if args.json:
            _print(matches)
        elif not args.query and isinstance(document, dict):
            print("Index of archived reports. See ../README.md for current theorems, revisions and open problems.")
            topics = document.get("topics", [])
            if not isinstance(topics, list) or not all(isinstance(topic, dict) for topic in topics):
                raise ValueError("The topics field of the report index must be a list of objects")
            for topic in topics:
                if "title" not in topic or "document" not in topic:
                    raise ValueError("Each topic in the report index requires title and document fields")
                print(f"{topic['title']}\n  {topic['document']}")
            print(
                f"\nThe index contains {len(entries)} original reports. "
                "Use results KEYWORD to search and --json to see all evidence paths."
            )
        else:
            print("These records reflect the findings at the time. See ../README.md for current results.")
            for entry in matches:
                print(
                    f"{entry.get('evidence_id', entry.get('path'))} "
                    f"[{entry.get('status')}; {entry.get('evidence_level', 'see scope')}]\n"
                    f"  {entry.get('core_proposition_scope', '')}\n"
                    f"  Topic: {entry.get('topic', '')}"
                )
            print(f"\nMatches: {len(matches)}")
    return 0


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m math_ai", description=__doc__)
    sub = parser.add_subparsers(dest="action", required=True)
    listing = sub.add_parser("list", help="show examples or search all research tools by keyword")
    listing.add_argument("filter", nargs="?", default="", help="module name, category or keyword")
    listing.add_argument("--all", action="store_true", help="list all commands, including historical experiments")
    run = sub.add_parser("run", help="run a command and record its arguments and version in runs")
    run.add_argument("--run-dir", type=Path)
    run.add_argument("command")
    run.add_argument("arguments", nargs=argparse.REMAINDER)
    check = sub.add_parser("check", help="check arithmetic, certificate bounds and storage, and run small regression tests")
    check.add_argument("--tests-only", action="store_true",
                       help="run tests only, skipping tests that read archived files when the archive is absent")
    check.add_argument("--pattern", default="test_*.py")
    data = sub.add_parser("data", help="query, verify or restore the original data")
    data_sub = data.add_subparsers(dest="data_action", required=True)
    data_sub.add_parser("summary")
    find = data_sub.add_parser("list")
    find.add_argument("pattern", nargs="?", default="*")
    find.add_argument("--limit", type=int, default=50)
    verify = data_sub.add_parser("verify")
    verify.add_argument("pattern", nargs="?", default="*")
    export = data_sub.add_parser("export")
    export.add_argument("key")
    export.add_argument("destination", type=Path)
    export.add_argument("--overwrite", action="store_true")
    native = sub.add_parser("build", help="build registered historical programs by specifying a C++ file, rust or all")
    native.add_argument("source")
    native.add_argument("--force", action="store_true")
    results = sub.add_parser("results", help="search the original reports archived in September 2026")
    results.add_argument("query", nargs="?", default="")
    results.add_argument("--json", action="store_true", help="print complete machine-readable records")
    if argv is None:
        argv = sys.argv[1:]
    args = parser.parse_args(argv or ["list"])
    try:
        return _dispatch(args)
    except (OSError, ValueError, KeyError, RuntimeError, subprocess.CalledProcessError) as error:
        print(f"Error: {error}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
