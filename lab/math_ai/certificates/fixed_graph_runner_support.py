"""Small shared I/O helpers for fixed-graph certificate runners."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import subprocess
from typing import Any

from math_ai import workspace as _ws
from math_ai.artifacts import write_text


def sha256_file(path: Path, *, chunk_size: int = 16 << 20) -> str:
    """Hash an input in bounded chunks instead of loading the entire file."""

    if chunk_size <= 0:
        raise ValueError("chunk_size must be positive")
    digest = hashlib.sha256()
    with _ws.open_input(path, "rb") as stream:
        while block := stream.read(chunk_size):
            digest.update(block)
    return digest.hexdigest()


def load_range_checkpoint(
    path: Path,
    *,
    minimum: int,
    maximum: int,
    initial: dict[str, Any],
) -> dict[str, Any]:
    """Load only a regular checkpoint matching the requested finite range."""

    if not _ws.data_is_file(path):
        return initial
    stored = json.loads(_ws.read_text(path, encoding="utf-8"))
    if stored.get("minimum_M") == minimum and stored.get("maximum_M") == maximum:
        return stored
    return initial


def write_json_checkpoint(
    path: Path,
    payload: dict[str, Any],
    *,
    temporary_suffix: str = ".json.tmp",
    trailing_newline: bool = True,
) -> Path:
    """Atomically write through workspace output routing, including the rename."""

    serialized = json.dumps(payload, ensure_ascii=False, indent=2)
    if trailing_newline:
        serialized += "\n"
    return write_text(path, serialized, temporary_suffix=temporary_suffix)


def run_native_json(executable: Path, arguments: tuple[object, ...]) -> dict[str, Any]:
    """Run one native probe and parse its single JSON object from stdout."""

    completed = subprocess.run(
        [str(executable), *(str(argument) for argument in arguments)],
        check=True,
        capture_output=True,
        text=True,
    )
    value = json.loads(completed.stdout)
    if not isinstance(value, dict):
        raise ValueError("native probe stdout must contain one JSON object")
    return value
