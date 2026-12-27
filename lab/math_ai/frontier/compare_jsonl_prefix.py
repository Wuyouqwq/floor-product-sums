#!/usr/bin/env python3
"""Streaming semantic prefix comparison for line-delimited JSON records."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import hashlib
import json
from pathlib import Path


def canonical(payload: dict, ignored: set[str]) -> bytes:
    normalized = {key: value for key, value in payload.items() if key not in ignored}
    return json.dumps(normalized, sort_keys=True, separators=(",", ":"), ensure_ascii=False).encode(
        "utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--old", type=Path, required=True)
    parser.add_argument("--new", type=Path, required=True)
    parser.add_argument("--ignore-key", action="append", default=[])
    parser.add_argument(
        "--allow-terminal-range-extension",
        action="store_true",
        help="accept a larger range_end only on the final old-prefix record",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    ignored = set(args.ignore_key)
    digest = hashlib.sha256()
    rows = 0
    mismatch = None
    trailing_new = False
    with (
        _ws.open_input(args.old, "r", encoding="utf-8") as old_handle,
        _ws.open_input(args.new, "r", encoding="utf-8") as new_handle,
    ):
        while True:
            old_line = old_handle.readline()
            if not old_line:
                trailing_new = bool(new_handle.readline())
                break
            new_line = new_handle.readline()
            rows += 1
            if not new_line:
                mismatch = {"row": rows, "reason": "new_prefix_ended_early"}
                break
            old_payload = json.loads(old_line)
            new_payload = json.loads(new_line)
            old_record = canonical(old_payload, ignored)
            new_record = canonical(new_payload, ignored)
            if old_record != new_record:
                if (
                    args.allow_terminal_range_extension
                    and "range_end" in old_payload
                    and "range_end" in new_payload
                ):
                    clipped = dict(new_payload)
                    clipped["range_end"] = old_payload["range_end"]
                    if (
                        canonical(old_payload, ignored) == canonical(clipped, ignored)
                        and int(new_payload["range_end"]) >= int(old_payload["range_end"])
                        and not old_handle.readline()
                    ):
                        digest.update(canonical(clipped, ignored))
                        digest.update(b"\n")
                        trailing_new = True
                        break
                mismatch = {
                    "row": rows,
                    "reason": "semantic_difference",
                    "old": json.loads(old_line),
                    "new": json.loads(new_line),
                }
                break
            digest.update(new_record)
            digest.update(b"\n")

    result = {
        "old": str(args.old),
        "new": str(args.new),
        "ignored_top_level_keys": sorted(ignored),
        "allowed_terminal_range_extension": args.allow_terminal_range_extension,
        "rows_compared": rows,
        "identical": mismatch is None,
        "new_has_rows_after_old_prefix": trailing_new,
        "normalized_new_prefix_sha256": digest.hexdigest(),
        "first_mismatch": mismatch,
    }
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    _ws.output_path(args.out).write_text(
        json.dumps(result, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, ensure_ascii=False))
    if mismatch is not None:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
