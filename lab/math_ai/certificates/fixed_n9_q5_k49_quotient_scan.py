"""Checkpointed three-block scan for the n=9, k=49 residual matrices."""

from __future__ import annotations

from math_ai import workspace as _ws

from collections import Counter
import json
import time

import numpy as np

from math_ai.certificates.fixed_graph_runner_support import write_json_checkpoint
from math_ai.certificates.fixed_n9_integer_budget_core import three_block_partitions
from math_ai.certificates.fixed_n9_witness_io import open_resumable_witness

HERE = _ws.data_dir("verify")
RESIDUAL = HERE / "fixed_n9_q5_k49_cut_residual.bin"
WITNESS = HERE / "fixed_n9_q5_k49_witness.npy"
PROGRESS = HERE / "fixed_n9_q5_k49_quotient_progress.json"
NROWS = 9_217_950
BATCH = 65_536
BASE = 27
BUDGET = 49
EDGES = tuple((i, j) for i in range(9) for j in range(i + 1, 9))


def template_order() -> list[int]:
    frequency: Counter[int] = Counter()
    for budget in (40, 41):
        path = HERE / f"fixed_n9_q4_witness_{budget}.npy"
        frequency.update(map(int, np.load(_ws.input_path(path), mmap_mode="r")))
    ranked = [index for index, _ in frequency.most_common()]
    ranked.extend(index for index in range(3025) if index not in frequency)
    assert len(ranked) == 3025 == len(set(ranked))
    return ranked


def main() -> None:
    residual = np.memmap(_ws.input_path(RESIDUAL), dtype=np.uint8, mode="r").reshape(-1, 36)
    assert residual.shape == (NROWS, 36)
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

    witness = open_resumable_witness(WITNESS, NROWS)

    started = time.time()
    for start in range(0, NROWS, BATCH):
        stop = min(start + BATCH, NROWS)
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
            p = BASE * counts[0] + current[:, ids[0]].sum(axis=1)
            q = BASE * counts[1] + current[:, ids[1]].sum(axis=1)
            r = BASE * counts[2] + current[:, ids[2]].sum(axis=1)
            pq, pr, qr = p * q, p * r, q * r
            valid = (pq + pr >= qr) & (pq + qr >= pr) & (pr + qr >= pq)
            numerator = pq + pr + qr
            delta = numerator * numerator - BUDGET * BUDGET * p * q * r
            closed = valid & (delta > 0)
            if np.any(closed):
                local[active[closed]] = template
                active = active[~closed]
            templates_tried += 1
        witness[start:stop] = local
        witness.flush()
        progress = {
            "processed_rows": stop,
            "total_rows": NROWS,
            "current_batch_closed": int(np.count_nonzero(local >= 0)),
            "current_batch_open": int(np.count_nonzero(local < 0)),
            "templates_tried": templates_tried,
            "elapsed_seconds": time.time() - started,
        }
        write_json_checkpoint(PROGRESS, progress, temporary_suffix=".tmp")
        print(json.dumps(progress), flush=True)

    final = np.asarray(witness)
    summary = {
        "total_rows": NROWS,
        "closed": int(np.count_nonzero(final >= 0)),
        "open": int(np.count_nonzero(final == -1)),
        "unprocessed": int(np.count_nonzero(final == -2)),
        "unique_witness_templates": int(np.unique(final[final >= 0]).size),
        "elapsed_seconds": time.time() - started,
    }
    write_json_checkpoint(PROGRESS, summary, temporary_suffix=".tmp")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
