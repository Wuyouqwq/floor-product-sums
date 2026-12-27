"""Summarize the successful three-block quotient templates for n=9."""

from __future__ import annotations

from math_ai import workspace as _ws
from math_ai.certificates.fixed_n9_integer_budget_core import three_block_partitions

from collections import Counter, defaultdict
import json

import numpy as np

EDGES = tuple((i, j) for i in range(9) for j in range(i + 1, 9))


HERE = _ws.data_dir("verify")


def main() -> None:
    labels = three_block_partitions()
    sources = {
        "q4_k40": HERE / "fixed_n9_q4_witness_40.npy",
        "q4_k41": HERE / "fixed_n9_q4_witness_41.npy",
        "q5_k49": HERE / "fixed_n9_q5_k49_witness.npy",
        "q5_k50": HERE / "fixed_n9_q5_k50_witness.npy",
    }
    frequency: dict[str, Counter[int]] = {}
    used_sets: dict[str, set[int]] = {}
    for name, path in sources.items():
        values = np.load(_ws.input_path(path), mmap_mode="r")
        assert np.all((0 <= values) & (values < len(labels)))
        counts = np.bincount(values, minlength=len(labels))
        frequency[name] = Counter(
            {index: int(count) for index, count in enumerate(counts) if count}
        )
        used_sets[name] = set(frequency[name])

    combined: Counter[int] = Counter()
    for counter in frequency.values():
        combined.update(counter)

    by_size: dict[str, dict[str, int]] = {}
    for name, counter in frequency.items():
        rows: defaultdict[str, int] = defaultdict(int)
        for template, count in counter.items():
            sizes = tuple(sorted(Counter(labels[template]).values()))
            rows["+".join(map(str, sizes))] += count
        by_size[name] = dict(sorted(rows.items()))

    overlap = {
        "q4_union": len(used_sets["q4_k40"] | used_sets["q4_k41"]),
        "q5": len(used_sets["q5_k49"]),
        "q5_already_in_q4_union": len(
            used_sets["q5_k49"] & (used_sets["q4_k40"] | used_sets["q4_k41"])
        ),
        "combined_union": len(set(combined)),
    }

    # Check whether the few witnesses selected outside the dominant 1+4+4
    # class genuinely need another block-size pattern, or merely appeared
    # earlier in the frequency order.
    one_four_four = [
        template
        for template, label in enumerate(labels)
        if tuple(sorted(Counter(label).values())) == (1, 4, 4)
    ]
    source_parameters = {
        "q4_k40": (HERE / "fixed_n9_q4_cut_residual.bin", 18, 40),
        "q4_k41": (HERE / "fixed_n9_q4_cut_residual.bin", 19, 41),
        "q5_k49": (HERE / "fixed_n9_q5_k49_cut_residual.bin", 27, 49),
        "q5_k50": (HERE / "fixed_n9_q5_k50_cut_residual.bin", 28, 50),
    }
    edges_by_template = []
    counts_by_template = []
    for template in one_four_four:
        label = labels[template]
        local_edges = []
        local_counts = []
        for pair in ((0, 1), (0, 2), (1, 2)):
            selected = np.asarray(
                [
                    edge_index
                    for edge_index, (i, j) in enumerate(EDGES)
                    if tuple(sorted((label[i], label[j]))) == pair
                ],
                dtype=np.intp,
            )
            local_edges.append(selected)
            local_counts.append(len(selected))
        edges_by_template.append(tuple(local_edges))
        counts_by_template.append(tuple(local_counts))

    dominant_class_audit = {}
    is_one_four_four = np.asarray(
        [tuple(sorted(Counter(label).values())) == (1, 4, 4) for label in labels], dtype=bool
    )
    for name, (residual_path, base, budget) in source_parameters.items():
        chosen = np.load(_ws.input_path(sources[name]), mmap_mode="r")
        exceptional_indices = np.flatnonzero(~is_one_four_four[chosen])
        residual = np.memmap(_ws.input_path(residual_path), dtype=np.uint8, mode="r").reshape(
            -1, 36
        )
        matrix = np.asarray(residual[exceptional_indices], dtype=np.int64)
        still_open = np.ones(len(exceptional_indices), dtype=bool)
        for ids, counts in zip(edges_by_template, counts_by_template):
            if not np.any(still_open):
                break
            active = np.flatnonzero(still_open)
            current = matrix[active]
            p = base * counts[0] + current[:, ids[0]].sum(axis=1)
            q = base * counts[1] + current[:, ids[1]].sum(axis=1)
            r = base * counts[2] + current[:, ids[2]].sum(axis=1)
            pq, pr, qr = p * q, p * r, q * r
            valid = (pq + pr >= qr) & (pq + qr >= pr) & (pr + qr >= pq)
            numerator = pq + pr + qr
            closed = valid & (numerator * numerator > budget**2 * p * q * r)
            still_open[active[closed]] = False
        dominant_class_audit[name] = {
            "selected_outside_1+4+4": int(len(exceptional_indices)),
            "also_closable_by_some_1+4+4": int(np.count_nonzero(~still_open)),
            "genuinely_needs_other_block_size": int(np.count_nonzero(still_open)),
        }
    top = []
    for template, count in combined.most_common(100):
        label = labels[template]
        top.append(
            {
                "template": template,
                "labels": "".join(map(str, label)),
                "block_sizes": sorted(Counter(label).values()),
                "combined_frequency": count,
                "by_source": {name: frequency[name][template] for name in sources},
            }
        )

    result = {
        "source_rows": {name: int(sum(counter.values())) for name, counter in frequency.items()},
        "source_unique_templates": {name: len(counter) for name, counter in frequency.items()},
        "overlap": overlap,
        "rows_by_block_size": by_size,
        "dominant_1+4+4_audit": dominant_class_audit,
        "top_templates": top,
        "recommended_order": [template for template, _ in combined.most_common()]
        + [template for template in range(len(labels)) if template not in combined],
        "status": "PASS",
    }
    assert len(result["recommended_order"]) == 3025
    assert len(set(result["recommended_order"])) == 3025
    output = HERE / "fixed_n9_three_block_template_atlas.json"
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    print(
        json.dumps(
            {
                key: result[key]
                for key in (
                    "source_rows",
                    "source_unique_templates",
                    "overlap",
                    "rows_by_block_size",
                    "status",
                )
            },
            ensure_ascii=False,
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
