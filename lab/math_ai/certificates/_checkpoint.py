"""Workspace-aware JSON checkpoints shared by mixed/A6 certificate runners."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from math_ai import workspace as _ws
from math_ai.artifacts import write_text


def load_json_checkpoint(path: str | Path) -> Any | None:
    """Read an existing run/data checkpoint, ignoring incomplete JSON files."""
    if not _ws.data_is_file(path):
        return None
    try:
        return json.loads(_ws.read_text(path, encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError):
        return None


def write_json_checkpoint(
    path: str | Path,
    value: Any,
    *,
    ensure_ascii: bool = False,
    indent: int | None = None,
) -> Path:
    """Atomically write a JSON artifact into the active run directory."""
    text = json.dumps(value, ensure_ascii=ensure_ascii, indent=indent) + "\n"
    return write_text(path, text, newline="", durable=True)
