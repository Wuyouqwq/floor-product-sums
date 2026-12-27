"""Workspace-routed JSON output helpers for fixed-n=5 audit scripts."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from math_ai.artifacts import write_text


def write_json_report(
    path: str | Path,
    payload: Any,
    *,
    indent: int = 2,
    trailing_newline: bool = True,
    atomic: bool = False,
) -> Path:
    """Write one JSON report through the run-aware workspace output router."""

    text = json.dumps(payload, ensure_ascii=False, indent=indent)
    if trailing_newline:
        text += "\n"
    return write_text(path, text, atomic=atomic)
