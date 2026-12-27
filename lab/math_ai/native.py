"""Build native research programs into build/, with content-based reuse."""

from __future__ import annotations

from contextlib import contextmanager
import errno
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import threading
import time
import uuid

from math_ai import workspace

_THREAD_LOCKS = {}
_THREAD_LOCKS_GUARD = threading.Lock()


def _digest(paths, configuration):
    digest = hashlib.sha256()
    digest.update(
        json.dumps(configuration, sort_keys=True, ensure_ascii=False, separators=(",", ":")).encode(
            "utf8"
        )
    )
    digest.update(b"\0")
    for path in sorted(paths, key=lambda item: str(item.resolve())):
        content = path.read_bytes()
        digest.update(str(path.resolve()).encode("utf8"))
        digest.update(b"\0")
        digest.update(len(content).to_bytes(8, "big"))
        digest.update(content)
    return digest.hexdigest()


def _thread_lock(path):
    key = os.path.normcase(str(path.resolve()))
    with _THREAD_LOCKS_GUARD:
        return _THREAD_LOCKS.setdefault(key, threading.Lock())


@contextmanager
def _file_lock(path):
    """Serialize builds for one output across threads and processes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with _thread_lock(path):
        with path.open("a+b") as handle:
            if os.name == "nt":
                import msvcrt

                handle.seek(0, os.SEEK_END)
                if handle.tell() == 0:
                    handle.write(b"\0")
                    handle.flush()
                while True:
                    handle.seek(0)
                    try:
                        msvcrt.locking(handle.fileno(), msvcrt.LK_NBLCK, 1)
                        break
                    except OSError as error:
                        if (
                            error.errno not in (errno.EACCES, errno.EAGAIN, errno.EDEADLK)
                            and getattr(error, "winerror", None) != 33
                        ):
                            raise
                        time.sleep(0.05)
                try:
                    yield
                finally:
                    handle.seek(0)
                    msvcrt.locking(handle.fileno(), msvcrt.LK_UNLCK, 1)
            else:
                import fcntl

                fcntl.flock(handle.fileno(), fcntl.LOCK_EX)
                try:
                    yield
                finally:
                    fcntl.flock(handle.fileno(), fcntl.LOCK_UN)


def _compiler_state(compiler):
    path = Path(compiler).resolve()
    state = path.stat()
    return {
        "path": str(path),
        "size": state.st_size,
        "mtime_ns": state.st_mtime_ns,
        "ctime_ns": state.st_ctime_ns,
        "file_id": state.st_ino,
    }


def _metadata_is_current(metadata, signature):
    try:
        record = json.loads(metadata.read_text(encoding="utf8"))
        return isinstance(record, dict) and record.get("signature") == signature
    except (OSError, ValueError, TypeError):
        return False


def _write_metadata(metadata, record):
    temporary = metadata.with_name(f".{metadata.name}.{uuid.uuid4().hex}.tmp")
    try:
        temporary.write_text(json.dumps(record, indent=2), encoding="utf8")
        temporary.replace(metadata)
    finally:
        temporary.unlink(missing_ok=True)


def _build_inputs(source, root):
    headers = [path for path in (root / "native").rglob("*") if path.suffix in {".h", ".hpp"}]
    return [source, *headers]


def _build_signature(source, root, compiler, flags):
    configuration = {
        "format": 2,
        "compiler": _compiler_state(compiler),
        "flags": flags,
    }
    return _digest(_build_inputs(source, root), configuration), configuration


def build_source(source, *, force=False, openmp=None, extra_flags=()) -> Path:
    """Compile one C++ source; reuse only when every tracked input matches."""
    source = workspace.source_path(source).resolve()
    if source.suffix != ".cpp":
        raise ValueError(f"Expected a C++ source: {source}")
    compiler = shutil.which(os.environ.get("CXX", "g++"))
    if compiler is None:
        raise FileNotFoundError("C++ compiler unavailable; set CXX or install g++")
    compiler = str(Path(compiler).resolve())
    text = source.read_text(encoding="utf8")
    if openmp is None:
        openmp = "omp.h" in text or "#pragma omp" in text
    flags = ["-O3", "-std=c++20", *(["-fopenmp"] if openmp else [])]
    flags.extend(os.fsdecode(flag) for flag in extra_flags)
    executable = workspace.executable_path(source).resolve()
    executable.parent.mkdir(parents=True, exist_ok=True)
    metadata = executable.with_suffix(executable.suffix + ".build.json")
    lock_path = metadata.with_suffix(metadata.suffix + ".lock")
    with _file_lock(lock_path):
        root = workspace.project_root()
        signature, configuration = _build_signature(source, root, compiler, flags)
        if not force and executable.is_file() and _metadata_is_current(metadata, signature):
            return executable

        for attempt in range(2):
            temporary = executable.with_name(
                f"{executable.stem}.{uuid.uuid4().hex}{executable.suffix}"
            )
            try:
                # Some Windows linkers misread non-ASCII paths on the command line.
                # Let Python set the working directory and pass just the local names.
                src = source.relative_to(root) if source.is_relative_to(root) else source
                out = temporary.relative_to(root) if temporary.is_relative_to(root) else temporary
                subprocess.run(
                    [compiler, *flags, str(src), "-o", str(out)], cwd=root, check=True
                )
                current_signature, current_configuration = _build_signature(
                    source, root, compiler, flags
                )
                if current_signature != signature:
                    if attempt == 0:
                        signature = current_signature
                        configuration = current_configuration
                        continue
                    raise RuntimeError(f"Native source or headers changed during build: {source}")
                metadata.unlink(missing_ok=True)
                temporary.replace(executable)
                _write_metadata(
                    metadata,
                    {
                        "format": 2,
                        "signature": signature,
                        "source": str(source),
                        "compiler": configuration["compiler"],
                        "flags": flags,
                    },
                )
                return executable
            finally:
                temporary.unlink(missing_ok=True)
    raise RuntimeError(f"Native source or headers changed during build: {source}")


def build_rust(*, force=False) -> Path:
    """Build the Rust research program using Cargo's input fingerprints."""
    cargo = shutil.which("cargo")
    if cargo is None:
        raise FileNotFoundError("cargo is unavailable")
    root = workspace.project_root()
    manifest = root / "native/frontier/rust/Cargo.toml"
    target = root / "build/rust"
    executable = workspace.executable_path("floor_frontier_search")
    with _file_lock(root / "build/.math-ai-rust-build.lock"):
        if force:
            subprocess.run(
                [cargo, "clean", "--manifest-path", str(manifest), "--target-dir", str(target)],
                check=True,
            )
        subprocess.run(
            [
                cargo,
                "build",
                "--release",
                "--locked",
                "--manifest-path",
                str(manifest),
                "--target-dir",
                str(target),
            ],
            check=True,
        )
    if not executable.is_file():
        raise FileNotFoundError(f"Cargo succeeded but did not produce {executable}")
    return executable
