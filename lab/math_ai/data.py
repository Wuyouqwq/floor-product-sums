"""Inspect, verify and export the content-addressed research data catalog."""

from __future__ import annotations

import fnmatch
import hashlib
import json
import os
from pathlib import Path
import shutil
import uuid

from math_ai import workspace as ws


class _HashSink:
    def __init__(self):
        self.digest = hashlib.sha256()
        self.size = 0

    def write(self, text):
        encoded = text.encode("utf8")
        self.digest.update(encoded)
        self.size += len(encoded)
        return len(text)


def select(pattern="*"):
    return {
        key: value
        for key, value in sorted(ws.catalog()["entries"].items())
        if fnmatch.fnmatchcase(key, pattern)
    }


def verify(pattern="*"):
    """Stream each selected unique content once and compare recorded identity."""
    checked = {}
    selected = select(pattern)
    if not selected:
        raise ValueError(f"No catalog entries match {pattern!r}")
    for key, entry in selected.items():
        canonical, stored = ws._lookup(key)
        identity = (
            stored["storage"],
            stored.get("object", canonical),
            entry["sha256"],
            entry["bytes"],
        )
        if identity in checked:
            continue
        digest, size = hashlib.sha256(), 0
        # Derived tables are hashed as streams, without creating gigabyte caches.
        if stored["storage"] == "derived":
            from math_ai.frontier.exports import restore_archive

            sink = _HashSink()
            restore_archive(stored, sink)
            digest, size = sink.digest, sink.size
        else:
            with ws._open_stored_binary(canonical, stored) as source:
                for block in iter(lambda: source.read(1024 * 1024), b""):
                    digest.update(block)
                    size += len(block)
        if digest.hexdigest() != entry["sha256"] or size != entry["bytes"]:
            raise ValueError(f"Data identity mismatch: {key}")
        checked[identity] = size
    return {
        "status": "PASS",
        "logical_entries": len(selected),
        "unique_contents_checked": len(checked),
        "uncompressed_bytes_checked": sum(checked.values()),
    }


def _publish_export(temporary: Path, destination: Path, *, overwrite: bool) -> None:
    if overwrite:
        temporary.replace(destination)
    elif os.name == "nt":
        # Windows rename is atomic on the same volume and refuses an existing target.
        os.rename(temporary, destination)
    else:
        # POSIX rename replaces an existing target; a hard link provides no-clobber
        # publication, and both paths share the destination directory.
        os.link(temporary, destination)
        temporary.unlink()


def export(key, destination, *, overwrite=False):
    """Export verified original bytes atomically; failed exports leave no result."""
    if key not in ws.catalog()["entries"]:
        raise KeyError(f"Unknown catalog entry: {key}")
    destination = Path(destination).resolve()
    data_root = (ws.project_root() / "data").resolve()
    if destination.is_relative_to(data_root):
        raise ValueError("Exports belong outside the immutable data directory")
    if destination.exists() and not overwrite:
        raise FileExistsError(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    temporary = destination.with_name(destination.name + "." + uuid.uuid4().hex + ".tmp")
    canonical, entry = ws._lookup(key)
    try:
        if entry["storage"] == "derived":
            from math_ai.frontier.exports import restore_archive

            with temporary.open("w", encoding="utf8", newline="") as handle:
                restore_archive(entry, handle)
        else:
            with ws._open_stored_binary(canonical, entry) as source, temporary.open("wb") as output:
                shutil.copyfileobj(source, output, length=1024 * 1024)
        with temporary.open("rb") as source:
            digest = hashlib.file_digest(source, "sha256")
        size = temporary.stat().st_size
        if digest.hexdigest() != entry["sha256"] or size != entry["bytes"]:
            raise ValueError(f"Export failed its recorded identity: {key}")
        _publish_export(temporary, destination, overwrite=overwrite)
    finally:
        temporary.unlink(missing_ok=True)
    return {"path": str(destination), "bytes": size, "sha256": digest.hexdigest()}


def summary():
    entries = ws.catalog()["entries"]
    forms = {}
    for entry in entries.values():
        forms[entry["storage"]] = forms.get(entry["storage"], 0) + 1
    objects = {value["object"] for value in entries.values() if "object" in value}
    return {
        "entries": len(entries),
        "storage_forms": forms,
        "logical_bytes": sum(e["bytes"] for e in entries.values()),
        "object_bytes": sum((ws.project_root() / "data" / name).stat().st_size for name in objects),
    }
