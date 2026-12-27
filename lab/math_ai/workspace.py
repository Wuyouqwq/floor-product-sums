"""Explicit access to immutable research inputs and separate experiment outputs.

The catalog keeps logical names stable while deduplicating or compressing storage.
Text readers stream compressed inputs; NumPy/native callers may request a real path.
"""

from __future__ import annotations

import fnmatch
import gzip
import hashlib
import io
import json
import lzma
import os
import shutil
import stat
import uuid
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace

AREAS = {"common", "frontier", "patterns", "results", "verify"}
_catalog_cache = None
_catalog_identity = None


def project_root() -> Path:
    override = os.environ.get("MATH_AI_PROJECT_ROOT")
    return Path(override).resolve() if override else Path(__file__).resolve().parents[1]


def data_dir(area: str) -> Path:
    if area not in AREAS:
        raise ValueError(f"Unknown research area: {area}")
    return project_root() / "data" / area


def catalog() -> dict:
    global _catalog_cache, _catalog_identity
    path = project_root() / "data/catalog.json"
    if not path.exists():
        return {"version": 1, "entries": {}}
    state = path.stat()
    identity = (str(path), state.st_mtime_ns, state.st_size)
    if identity != _catalog_identity:
        document = json.loads(path.read_text(encoding="utf8"))
        if document.get("version") != 1 or not isinstance(document.get("entries"), dict):
            raise ValueError(f"Unsupported data catalog: {path}")
        _catalog_cache, _catalog_identity = document, identity
    return _catalog_cache


def logical_key(path) -> str | None:
    path = Path(path)
    if not path.is_absolute():
        parts = path.parts
        if parts and parts[0] in {"data", "research"}:
            parts = parts[1:]
        if parts and parts[0] in AREAS and ".." not in parts:
            return Path(*parts).as_posix()
        path = path.resolve()
    roots = [project_root() / "data", project_root() / "research", Path("D:/Math AI/research")]
    for root in roots:
        try:
            relative = path.relative_to(root)
        except ValueError:
            continue
        if relative.parts and relative.parts[0] in AREAS and ".." not in relative.parts:
            return relative.as_posix()
    return None


def run_directory() -> Path:
    value = os.environ.get("MATH_AI_RUN_DIR")
    return Path(value).resolve() if value else project_root() / "runs/manual"


def _run_candidate(path) -> Path | None:
    key = logical_key(path)
    return run_directory() / key if key else None


def _lookup(path):
    key = logical_key(path)
    if key is None:
        return None, None
    entries = catalog()["entries"]
    seen = set()
    current = key
    while current in entries:
        if current in seen:
            raise ValueError(f"Data alias cycle at {current}")
        seen.add(current)
        entry = entries[current]
        if entry["storage"] != "alias":
            return current, entry
        current = entry["source"]
    if seen:
        raise FileNotFoundError(f"Broken data alias: {key} -> {current}")
    return key, None


def _object_path(entry) -> Path:
    root = (project_root() / "data").resolve()
    path = (root / entry["object"]).resolve()
    if not path.is_relative_to(root):
        raise ValueError("Catalog object escapes the data directory")
    return path


def _legacy_path(path) -> Path:
    key = logical_key(path)
    return project_root() / "research" / key if key else Path(path)


@lru_cache(maxsize=2)
def _archived_jobs(catalog_identity, source):
    # Thousands of small A6 checkpoints are already present in ten reports.
    return json.loads(read_text(source, archived=True))["jobs"]


@lru_cache(maxsize=1)
def _archived_records(catalog_identity, source, field):
    # The per-score files share one immutable search report.
    return json.loads(read_text(source, archived=True))[field]


def _report_bytes(key, entry):
    """Restore legacy certificate views, retaining the original order and CRLFs."""
    source, field = entry["source"], entry["field"]
    kind = entry["projection"]
    if kind == "one":
        record = _archived_records(_catalog_identity, source, field)[entry["index"]]
        text = json.dumps(record, indent=2)
    elif kind == "lines":
        rows = json.loads(read_text(source, archived=True))[field]
        text = "".join(json.dumps(row) + "\n" for row in rows)
    elif kind == "prefix":
        # The older run's own totals and proof boundary must not be recomputed.
        report = json.loads(entry["header"])
        rows = json.loads(read_text(source, archived=True))[field]
        report[field] = rows[:entry["count"]]
        text = json.dumps(report, indent=2) + ("\n" if entry["final_newline"] else "")
    else:
        raise ValueError(f"Unknown report projection: {kind}")
    return text.replace("\n", "\r\n").encode("utf8")


def _four_cut_csv(total, limit):
    """Regenerate a four-vertex cut table in the historical lexicographic order."""
    from itertools import combinations, permutations
    from operator import itemgetter

    if not 1 <= total <= 100 or limit != (2 * total + 2) // 3:
        raise ValueError("Unexpected four-vertex cut parameters")
    edges = list(combinations(range(4), 2))
    orders = [itemgetter(*(edges.index(tuple(sorted((p[i], p[j])))) for i, j in edges))
              for p in permutations(range(4))]
    # Opposite pairs (a,f), (b,e), (c,d) each weigh at least total-limit.
    # Distribute their small surplus first, then impose the four vertex cuts.
    low = total - limit
    rows = []
    for af in range(low, total - 2 * low + 1):
        for be in range(low, total - af - low + 1):
            cd = total - af - be
            for a in range(af // 2 + 1):
                f = af - a
                # A lexicographic representative has a minimal first edge;
                # its second edge b is minimal among the four adjacent edges.
                for b in range(a, be // 2 + 1):
                    e = be - b
                    for c in range(b, cd - b + 1):
                        d = cd - c
                        if max(a + b + c, a + d + e, b + d + f, c + e + f) > limit:
                            continue
                        row = (a, b, c, d, e, f)
                        if all(row <= transform(row) for transform in orders):
                            rows.append(row)
    lines = ["w01,w02,w03,w12,w13,w23"]
    lines.extend(",".join(map(str, row)) for row in sorted(rows))
    return ("\r\n".join(lines) + "\r\n").encode("ascii")


def _verified_input(key, entry, result):
    if len(result) != entry["bytes"] or hashlib.sha256(result).hexdigest() != entry["sha256"]:
        raise ValueError(f"Reconstructed input failed its recorded identity: {key}")
    return io.BytesIO(result)


def _open_stored_binary(key, entry):
    storage = entry["storage"]
    if storage == "inline":
        return io.BytesIO(entry["text"].encode("utf8"))
    if storage == "gzip":
        return gzip.open(_object_path(entry), "rb")
    if storage == "xz":
        return lzma.open(_object_path(entry), "rb")
    if storage == "job":
        job = _archived_jobs(_catalog_identity, entry["source"])[entry["index"]]
        return io.BytesIO(json.dumps(job, ensure_ascii=False).encode("utf8"))
    if storage == "report":
        return _verified_input(key, entry, _report_bytes(key, entry))
    if storage == "cut4":
        return _verified_input(key, entry, _four_cut_csv(entry["score"], entry["limit"]))
    if storage == "file":
        return _object_path(entry).open("rb")
    if storage == "derived":
        return _materialize(key, entry).open("rb")
    raise ValueError(f"Unsupported data storage: {storage}")


def open_input(
    path, mode="r", buffering=-1, encoding=None, errors=None, newline=None, *, archived=False
):
    if any(flag in mode for flag in "wax+"):
        raise ValueError("open_input accepts read-only modes; use output_path for writes")
    runtime = None if archived else _run_candidate(path)
    if runtime is not None and runtime.is_file():
        return runtime.open(
            mode, buffering=buffering, encoding=encoding, errors=errors, newline=newline
        )
    key, entry = _lookup(path)
    if entry is None:
        actual = Path(path)
        if not actual.exists():
            actual = _legacy_path(path)
        return actual.open(
            mode, buffering=buffering, encoding=encoding, errors=errors, newline=newline
        )
    raw = _open_stored_binary(key, entry)
    if "b" in mode:
        if encoding or errors or newline is not None:
            raw.close()
            raise ValueError("Binary mode does not take text decoding options")
        return raw
    try:
        return io.TextIOWrapper(raw, encoding=encoding or "utf8", errors=errors, newline=newline)
    except BaseException:
        raw.close()
        raise


def input_sha256(path: Path) -> str:
    """Hash the same input as open_input, including any active run output."""
    digest = hashlib.sha256()
    with open_input(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_text(path, encoding=None, errors=None, newline=None, *, archived=False) -> str:
    with open_input(
        path, encoding=encoding, errors=errors, newline=newline, archived=archived
    ) as handle:
        return handle.read()


def read_bytes(path, *, archived=False) -> bytes:
    with open_input(path, "rb", archived=archived) as handle:
        return handle.read()


def _materialize(key, entry) -> Path:
    suffix = Path(key).suffix or ".data"
    target = project_root() / ".cache/data" / (entry["sha256"] + suffix)
    marker = target.with_name(target.name + ".verified.json")
    if target.is_file() and marker.is_file():
        try:
            record = json.loads(marker.read_text(encoding="utf8"))
            state = target.stat()
            if (
                record
                == {
                    "sha256": entry["sha256"],
                    "bytes": state.st_size,
                    "mtime_ns": state.st_mtime_ns,
                }
                and state.st_size == entry["bytes"]
            ):
                return target
        except (OSError, ValueError):
            pass
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary = target.with_name(target.name + "." + uuid.uuid4().hex + ".tmp")
    try:
        if entry["storage"] == "derived":
            from math_ai.frontier.exports import restore_archive

            with temporary.open("w", encoding="utf8", newline="") as handle:
                restore_archive(entry, handle)
        else:
            with _open_stored_binary(key, entry) as source, temporary.open("wb") as destination:
                shutil.copyfileobj(source, destination, length=1024 * 1024)
        with temporary.open("rb") as handle:
            digest = hashlib.file_digest(handle, "sha256")
        size = temporary.stat().st_size
        if digest.hexdigest() != entry["sha256"] or size != entry["bytes"]:
            raise ValueError(f"Reconstructed input failed its recorded identity: {key}")
        temporary.replace(target)
        state = target.stat()
        marker.write_text(
            json.dumps({"sha256": entry["sha256"], "bytes": size, "mtime_ns": state.st_mtime_ns}),
            encoding="utf8",
        )
    finally:
        temporary.unlink(missing_ok=True)
    return target


def input_path(path) -> Path:
    runtime = _run_candidate(path)
    if runtime is not None and runtime.is_file():
        return runtime
    key, entry = _lookup(path)
    if entry is not None:
        return _object_path(entry) if entry["storage"] == "file" else _materialize(key, entry)
    actual = Path(path)
    if actual.exists():
        return actual
    actual = _legacy_path(path)
    if actual.exists():
        return actual
    raise FileNotFoundError(f"Research input is unavailable: {key or path}")


def output_path(path) -> Path:
    path = Path(path)
    key = logical_key(path)
    if key is not None:
        destination = run_directory() / key
    elif not path.is_absolute():
        destination = run_directory() / path
    else:
        destination = path
    destination.parent.mkdir(parents=True, exist_ok=True)
    return destination


def data_exists(path) -> bool:
    runtime = _run_candidate(path)
    if runtime is not None and runtime.exists():
        return True
    key, entry = _lookup(path)
    if entry is not None:
        return True
    if key is not None and any(
        name.startswith(key.rstrip("/") + "/") for name in catalog()["entries"]
    ):
        return True
    return Path(path).exists() or _legacy_path(path).exists()


def data_is_file(path) -> bool:
    key, entry = _lookup(path)
    return entry is not None or any(
        candidate is not None and candidate.is_file()
        for candidate in (_run_candidate(path), Path(path), _legacy_path(path))
    )


def data_stat(path):
    runtime = _run_candidate(path)
    if runtime is not None and runtime.exists():
        return runtime.stat()
    key, entry = _lookup(path)
    if entry is not None:
        return SimpleNamespace(
            st_size=entry["bytes"],
            st_mtime_ns=entry["mtime_ns"],
            st_mtime=entry["mtime_ns"] / 1e9,
            st_mode=stat.S_IFREG | 0o444,
            st_nlink=1,
        )
    return input_path(path).stat()


def data_glob(path, pattern, recursive=False):
    key = logical_key(path)
    if key is None:
        yield from (Path(path).rglob(pattern) if recursive else Path(path).glob(pattern))
        return
    prefix = key.rstrip("/") + "/"
    found = {}
    for name in catalog()["entries"]:
        if not name.startswith(prefix):
            continue
        tail = name[len(prefix) :]
        if (recursive or "/" not in tail or "/" in pattern) and Path(tail).match(pattern):
            found[tail] = project_root() / "data" / name
    legacy = _legacy_path(path)
    if not catalog()["entries"] and legacy.is_dir():
        for item in (legacy.rglob(pattern) if recursive else legacy.glob(pattern)):
            found[item.relative_to(legacy).as_posix()] = item
    runtime = run_directory() / key
    if runtime.is_dir():
        for item in (runtime.rglob(pattern) if recursive else runtime.glob(pattern)):
            found[item.relative_to(runtime).as_posix()] = item
    yield from (found[name] for name in sorted(found))


@lru_cache(maxsize=8)
def _source_map(root: str):
    path = Path(root) / "math_ai/source_map.json"
    return json.loads(path.read_text(encoding="utf8"))


def source_path(path) -> Path:
    mapping = _source_map(str(project_root()))
    key = logical_key(path)
    if key is not None and "research/" + key in mapping:
        return project_root() / mapping["research/" + key]
    actual = Path(path)
    if actual.is_file():
        return actual
    matches = [value for original, value in mapping.items() if Path(original).name == actual.name]
    if len(matches) == 1:
        return project_root() / matches[0]
    raise FileNotFoundError(f"Source file is unavailable or ambiguous: {path}")


def executable_path(path) -> Path:
    path = Path(path)
    if path.name in {"floor_frontier_search", "floor_frontier_search.exe"}:
        return (
            project_root()
            / "build/rust/release"
            / ("floor_frontier_search.exe" if os.name == "nt" else "floor_frontier_search")
        )
    key = logical_key(path)
    area = key.split("/", 1)[0] if key else None
    if area is None:
        matches = [
            Path(original).parts[1]
            for original in _source_map(str(project_root()))
            if Path(original).suffix == ".cpp" and Path(original).stem == path.stem
        ]
        if len(matches) != 1:
            raise FileNotFoundError(f"Unknown native program: {path}")
        area = matches[0]
    name = path.stem + (".exe" if os.name == "nt" else "")
    return project_root() / "build/native" / area / name
