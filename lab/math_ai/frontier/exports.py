"""Streaming, deterministic projections for large frontier data files.

Workspace imports this module lazily when a catalogued derived artifact is
requested.  Consequently this module intentionally does not import
``math_ai.workspace`` at module import time.
"""

from __future__ import annotations

import csv
import gzip
from itertools import islice
import json
from contextlib import ExitStack
from pathlib import Path
from typing import Any, TextIO

from math_ai.frontier.schemas import (
    MERGED_CSV_FIELDS,
    PLATFORM_CATALOG_FIELDS,
    common_jsonl_record_from_csv,
    frontier_structure,
    merged_csv_row,
)

_RECIPES = {"frontier_csv", "common_jsonl", "platform_catalog"}


def _workspace():
    """Import the workspace only at call time to avoid the catalog cycle."""
    from math_ai import workspace

    return workspace


def restore_archive(entry, output):
    """Reconstruct an archived text file. Callers check its original SHA-256."""
    recipe = entry["recipe"]
    ws = _workspace()
    if recipe == "floor_edges":
        # Keep the original cost spelling and JSON field order, including Rust output.
        from math_ai.frontier.merge_runs import edges

        marker = '"floor_edges":null'
        with gzip.open(ws._object_path(entry), "rt", encoding="utf8", newline="") as rows:
            for row in rows:
                c = json.loads(row)["construction"]
                values = edges(c["parts"], c["denominator"])
                field = '"floor_edges":' + json.dumps(values, separators=(",", ":"))
                output.write(row.replace(marker, field, 1))
    elif recipe == "parts_prefix":
        # The archived streaming search writes ASCII JSONL, one part per denominator.
        remaining = entry["bytes"]
        with ws.open_input(entry["source"], "rb", archived=True) as source:
            while remaining:
                block = source.read(min(remaining, 1024 * 1024))
                if not block:
                    raise ValueError("Incomplete search prefix")
                output.write(block.decode("ascii"))
                remaining -= len(block)
    elif recipe == "mixed_prefix":
        old = f'"source":"{Path(entry["source"]).name}"'
        new = f'"source":"{entry["filename"]}"'
        with ws.open_input(entry["source"], encoding="utf8", newline="", archived=True) as src:
            for line in islice(src, entry["rows"]):
                output.write(line.replace(old, new))
    else:
        export_recipe(recipe, entry["source"], output, archived=True)


def _iter_jsonl(source):
    for line_number, line in enumerate(source, 1):
        if not line.strip():
            continue
        try:
            row = json.loads(line)
        except json.JSONDecodeError as error:
            raise ValueError(f"invalid JSONL at line {line_number}: {error.msg}") from error
        if not isinstance(row, dict):
            raise ValueError(f"JSONL line {line_number} is not an object")
        yield row


def _open_input(workspace, source_logical_path, *, encoding, newline=None, archived=False):
    options = {"encoding": encoding}
    if newline is not None:
        options["newline"] = newline
    if archived:
        options["archived"] = True
    return workspace.open_input(source_logical_path, **options)


def export_recipe(
    recipe: str,
    source_logical_path: str | Path,
    destination: TextIO | str | Path,
    *,
    archived: bool = False,
) -> dict[str, Any]:
    """Stream one known projection to a text stream or a workspace-routed path.

    Recipes:
      * ``frontier_csv``: merged JSONL -> the 9-column merged CSV.
      * ``common_jsonl``: common compact steps CSV -> canonical common JSONL.
      * ``platform_catalog``: merged JSONL -> derived platform catalog CSV.

    The returned metadata reports row count and schema without retaining rows.
    ``destination`` streams remain owned by the caller; paths are routed through
    ``workspace.output_path`` and this function opens/closes them.
    """
    if recipe not in _RECIPES:
        raise ValueError(
            f"unknown frontier export recipe {recipe!r}; expected one of {sorted(_RECIPES)}"
        )

    workspace = _workspace()
    result: dict[str, Any] = {"recipe": recipe, "source": str(source_logical_path), "rows": 0}

    with ExitStack() as stack:
        if isinstance(destination, (str, Path)):
            target = workspace.output_path(Path(destination))
            target.parent.mkdir(parents=True, exist_ok=True)
            output = stack.enter_context(target.open("w", encoding="utf-8", newline=""))
        else:
            output = destination

        if recipe == "frontier_csv":
            writer = csv.DictWriter(output, fieldnames=MERGED_CSV_FIELDS)
            writer.writeheader()
            with _open_input(
                workspace, source_logical_path, encoding="utf-8", archived=archived
            ) as source:
                for row in _iter_jsonl(source):
                    writer.writerow(merged_csv_row(row))
                    result["rows"] += 1
            result["schema"] = "merged-frontier-csv-v1"
        elif recipe == "common_jsonl":
            with _open_input(
                workspace, source_logical_path, newline="", encoding="utf-8", archived=archived
            ) as source:
                reader = csv.DictReader(source)
                missing = set(
                    (
                        "range_start",
                        "range_end",
                        "candidate_score",
                        "d",
                        "l",
                        "levels",
                        "support",
                        "main_part",
                        "main_count",
                        "defect_count",
                        "method",
                    )
                ) - set(reader.fieldnames or ())
                if missing:
                    raise ValueError(f"common steps CSV missing columns: {sorted(missing)}")
                for line_number, row in enumerate(reader, 2):
                    try:
                        payload = common_jsonl_record_from_csv(row)
                    except (TypeError, ValueError, KeyError) as error:
                        raise ValueError(
                            f"invalid common steps row {line_number}: {error}"
                        ) from error
                    output.write(json.dumps(payload, separators=(",", ":")) + "\n")
                    result["rows"] += 1
            result["schema"] = "common-frontier-jsonl-v1"
        else:
            writer = csv.DictWriter(output, fieldnames=PLATFORM_CATALOG_FIELDS)
            writer.writeheader()
            with _open_input(
                workspace, source_logical_path, encoding="utf-8", archived=archived
            ) as source:
                for row in _iter_jsonl(source):
                    structure = frontier_structure(row["construction"])
                    payload = {
                        **{
                            key: row[key]
                            for key in (
                                "range_start",
                                "range_end",
                                "candidate_score",
                                "cost_decimal",
                                "source",
                                "cost_expression",
                            )
                        },
                        **{
                            key: structure[key]
                            for key in ("family", "tail", "types", "denominator", "alphabet")
                        },
                    }
                    writer.writerow(payload)
                    result["rows"] += 1
            result["schema"] = "platform-catalog-csv-v1"

    return result
