"""Checkpointed generic three-block quotient scan for an n=9 residual file."""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
from collections import Counter
import json
from pathlib import Path
import time

import numpy as np

from math_ai.certificates.fixed_graph_runner_support import write_json_checkpoint
from math_ai.certificates.fixed_n9_integer_budget_core import three_block_partitions
from math_ai.certificates.fixed_n9_witness_io import open_resumable_witness

HERE = _ws.data_dir("verify")
EDGES = tuple((i, j) for i in range(9) for j in range(i + 1, 9))


def template_order() -> list[int]:
    atlas = HERE / "fixed_n9_three_block_template_atlas.json"
    if _ws.data_exists(atlas):
        order = json.loads(_ws.read_text(atlas, encoding="utf-8"))["recommended_order"]
        assert len(order) == 3025 == len(set(order))
        return list(map(int, order))
    frequency: Counter[int] = Counter()
    for path in (
        HERE / "fixed_n9_q4_witness_40.npy",
        HERE / "fixed_n9_q4_witness_41.npy",
        HERE / "fixed_n9_q5_k49_witness.npy",
    ):
        if _ws.data_exists(path):
            frequency.update(map(int, np.load(_ws.input_path(path), mmap_mode="r")))
    ranked = [index for index, _ in frequency.most_common()]
    return ranked + [index for index in range(3025) if index not in frequency]


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--residual", type=Path, required=True)
    parser.add_argument("--witness", type=Path, required=True)
    parser.add_argument("--progress", type=Path, required=True)
    parser.add_argument("--base", type=int, required=True)
    parser.add_argument("--budget", type=int, required=True)
    parser.add_argument("--batch", type=int, default=65_536)
    args = parser.parse_args()

    size = _ws.data_stat(args.residual).st_size
    assert size % 36 == 0
    rows = size // 36
    residual = np.memmap(_ws.input_path(args.residual), dtype=np.uint8, mode="r").reshape(rows, 36)
    labels = three_block_partitions()
    pair_edges: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    pair_counts: list[tuple[int, int, int]] = []
    for label in labels:
        indices = []
        counts = []
        for pair in ((0, 1), (0, 2), (1, 2)):
            selected = np.asarray(
                [
                    edge_index
                    for edge_index, (i, j) in enumerate(EDGES)
                    if tuple(sorted((label[i], label[j]))) == pair
                ],
                dtype=np.intp,
            )
            indices.append(selected)
            counts.append(len(selected))
        pair_edges.append(tuple(indices))  # type: ignore[arg-type]
        pair_counts.append(tuple(counts))  # type: ignore[arg-type]

    order = template_order()
    witness = open_resumable_witness(args.witness, rows)

    started = time.time()
    for start in range(0, rows, args.batch):
        stop = min(start + args.batch, rows)
        if np.all(witness[start:stop] != -2):
            continue
        matrix = np.asarray(residual[start:stop], dtype=np.int64)
        local = np.full(stop - start, -1, dtype=np.int16)
        active = np.arange(stop - start, dtype=np.intp)
        templates_tried = 0
        for template in order:
            if active.size == 0:
                break
            ids = pair_edges[template]
            counts = pair_counts[template]
            current = matrix[active]
            p = args.base * counts[0] + current[:, ids[0]].sum(axis=1)
            q = args.base * counts[1] + current[:, ids[1]].sum(axis=1)
            r = args.base * counts[2] + current[:, ids[2]].sum(axis=1)
            pq, pr, qr = p * q, p * r, q * r
            valid = (pq + pr >= qr) & (pq + qr >= pr) & (pr + qr >= pq)
            numerator = pq + pr + qr
            delta = numerator * numerator - args.budget**2 * p * q * r
            closed = valid & (delta > 0)
            if np.any(closed):
                local[active[closed]] = template
                active = active[~closed]
            templates_tried += 1
        witness[start:stop] = local
        witness.flush()
        progress = {
            "processed_rows": stop,
            "total_rows": rows,
            "current_batch_closed": int(np.count_nonzero(local >= 0)),
            "current_batch_open": int(np.count_nonzero(local < 0)),
            "templates_tried": templates_tried,
            "elapsed_seconds": time.time() - started,
        }
        write_json_checkpoint(args.progress, progress, temporary_suffix=".tmp")
        print(json.dumps(progress), flush=True)

    final = np.asarray(witness)
    summary = {
        "total_rows": rows,
        "closed": int(np.count_nonzero(final >= 0)),
        "open": int(np.count_nonzero(final == -1)),
        "unprocessed": int(np.count_nonzero(final == -2)),
        "unique_witness_templates": int(np.unique(final[final >= 0]).size),
        "elapsed_seconds": time.time() - started,
    }
    write_json_checkpoint(args.progress, summary, temporary_suffix=".tmp")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
