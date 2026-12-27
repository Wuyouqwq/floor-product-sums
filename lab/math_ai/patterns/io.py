"""Streaming readers for research tables routed through the workspace catalog."""

from __future__ import annotations

import csv
import json
from collections.abc import Iterator
from pathlib import Path
from typing import Any

from math_ai import workspace as _ws


def iter_csv_rows(
    path: str | Path,
    *,
    required_fields: tuple[str, ...] = (),
    encoding: str = "utf-8",
    delimiter: str = ",",
) -> Iterator[dict[str, str]]:
    """Yield CSV rows from plain, gzip, or inline workspace inputs.

    Header validation happens before the first row is yielded so callers fail
    clearly on the wrong table instead of raising a distant ``KeyError``.
    """
    with _ws.open_input(path, mode="r", encoding=encoding, newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        fields = reader.fieldnames
        if not fields:
            raise ValueError(f"CSV input has no header: {path}")
        if len(fields) != len(set(fields)):
            raise ValueError(f"CSV input has duplicate header names: {path}")
        missing = set(required_fields) - set(fields)
        if missing:
            raise ValueError(f"CSV input {path} is missing columns: {sorted(missing)}")
        for row in reader:
            if None in row:
                raise ValueError(f"CSV row has more fields than its header: {path}")
            if any(value is None for value in row.values()):
                raise ValueError(f"CSV row has fewer fields than its header: {path}")
            yield row


def iter_jsonl_rows(
    path: str | Path, *, encoding: str = "utf-8", skip_blank: bool = True
) -> Iterator[dict[str, Any]]:
    """Yield JSON objects one line at a time from a workspace input."""
    with _ws.open_input(path, mode="r", encoding=encoding) as handle:
        for line_number, line in enumerate(handle, 1):
            if skip_blank and not line.strip():
                continue
            try:
                row = json.loads(line)
            except json.JSONDecodeError as exc:
                raise ValueError(f"invalid JSONL at {path}:{line_number}: {exc.msg}") from exc
            if not isinstance(row, dict):
                raise ValueError(f"JSONL row is not an object at {path}:{line_number}")
            yield row
