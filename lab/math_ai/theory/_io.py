"""Small JSON helpers for theory scripts, routed through workspace paths."""

from __future__ import annotations

import json
from typing import Any, Iterable, Iterator

from math_ai import workspace as _ws
from math_ai.artifacts import write_text


def read_json(path, *, encoding: str = "utf-8") -> Any:
    """Read one JSON value from a logical or explicit workspace input path."""
    with _ws.open_input(path, encoding=encoding) as handle:
        return json.load(handle)


def iter_jsonl(path, *, encoding: str = "utf-8") -> Iterator[Any]:
    """Stream nonblank JSON Lines records from a workspace input path."""
    with _ws.open_input(path, encoding=encoding) as handle:
        for line_number, line in enumerate(handle, start=1):
            if not line.strip():
                continue
            try:
                yield json.loads(line)
            except json.JSONDecodeError as exc:
                raise ValueError(
                    f"invalid JSON Lines record at {path}, line {line_number}: {exc.msg}"
                ) from exc


def write_json(
    path,
    value: Any,
    *,
    ensure_ascii: bool = True,
    indent: int | None = 2,
    sort_keys: bool = False,
    trailing_newline: bool = False,
) -> str:
    """Serialize JSON once and write it through ``workspace.output_path``.

    Returns the exact serialized payload (excluding an optional final newline)
    so callers can hash or print precisely the bytes written.
    """
    payload = json.dumps(
        value,
        ensure_ascii=ensure_ascii,
        indent=indent,
        sort_keys=sort_keys,
    )
    write_text(path, payload + ("\n" if trailing_newline else ""))
    return payload


def write_jsonl(
    path,
    rows: Iterable[Any],
    *,
    ensure_ascii: bool = True,
    separators: tuple[str, str] = (",", ":"),
) -> int:
    """Stream compact JSON Lines output through ``workspace.output_path``."""
    output = _ws.output_path(path)
    count = 0
    with output.open("w", encoding="utf-8", newline="") as handle:
        for row in rows:
            if count:
                handle.write("\n")
            handle.write(json.dumps(row, ensure_ascii=ensure_ascii, separators=separators))
            count += 1
        if count:
            handle.write("\n")
    return count
