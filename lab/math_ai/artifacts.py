"""One file-writing primitive for reports and resumable checkpoints."""

from __future__ import annotations

import os
from pathlib import Path
import uuid

from math_ai import workspace


def write_text(
    path, text: str, *, atomic=True, newline=None, durable=False, temporary_suffix=".tmp"
) -> Path:
    """Route writes to the current run and publish complete text atomically."""
    destination = workspace.output_path(path)
    temporary = (
        destination.with_name(destination.name + "." + uuid.uuid4().hex + temporary_suffix)
        if atomic
        else destination
    )
    try:
        with temporary.open("w", encoding="utf8", newline=newline) as handle:
            handle.write(text)
            if durable:
                handle.flush()
                os.fsync(handle.fileno())
        if atomic:
            temporary.replace(destination)
    finally:
        if atomic:
            temporary.unlink(missing_ok=True)
    return destination
