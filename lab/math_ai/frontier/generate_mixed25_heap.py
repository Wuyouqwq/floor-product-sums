#!/usr/bin/env python3
"""Low-memory, resumable generator for the sqrt(2)/sqrt(5) candidate stream.

For fixed (p,q,k,r), candidates form a cost-sorted sequence as s increases.
The union is therefore generated with a heap instead of materializing and
sorting every admissible state.  Periodic pickle checkpoints contain the heap
and output offset, allowing an interrupted run to resume exactly.
"""

from __future__ import annotations

from math_ai import workspace as _ws

import argparse
import heapq
import json
import math
import os
import pickle
from decimal import Decimal, getcontext
from pathlib import Path

from math_ai.frontier.generate_mixed25_compact import Candidate, construction, floor_k_sqrt_ratio


def score_of(p: int, q: int, r: int, s: int, k: int) -> int:
    score = p * r * (r - 1) // 2 + q * s * (s - 1) // 2 + math.isqrt(p * q) * r * s
    if k:
        score += k * r + floor_k_sqrt_ratio(k, q, p) * s
    return score


def checkpoint_signature(args: argparse.Namespace) -> dict[str, object]:
    return {
        "m_max": args.m_max,
        "cost_max": str(args.cost_max),
        "tail_coordinate_max": str(args.tail_coordinate_max),
        "tail_minority_cap": args.tail_minority_cap,
        "precision": args.precision,
    }


def save_checkpoint(path: Path, state: dict[str, object]) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with _ws.output_path(temporary).open("wb") as handle:
        pickle.dump(state, handle, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(temporary, path)


def build_heap(
    args: argparse.Namespace, roots: dict[int, Decimal]
) -> tuple[list[tuple[Decimal, tuple[int, ...], Candidate, int]], dict[str, object]]:
    heap = []
    states = 0
    pure_pruned = 0
    tail_pruned = 0
    bounds = {}
    for p, q in ((5, 2), (2, 5)):
        root_p, root_q = roots[p], roots[q]
        delta = root_p * root_q - Decimal(math.isqrt(p * q))
        pure_bound = (
            int(
                (Decimal(3) * (root_p + root_q) / (Decimal(2) * delta)).to_integral_value(
                    rounding="ROUND_FLOOR"
                )
            )
            + 1
        )
        bounds[f"{p}:{q}"] = pure_bound
        max_k = min(
            p - 1,
            int((args.tail_coordinate_max * root_p).to_integral_value(rounding="ROUND_FLOOR")),
        )
        for k in range(max_k + 1):
            tail_cost = Decimal(k) / root_p
            max_r = int(
                ((args.cost_max - tail_cost) / root_p).to_integral_value(rounding="ROUND_FLOOR")
            )
            for r in range(1, max_r + 1):
                remaining = args.cost_max - tail_cost - Decimal(r) * root_p
                raw_max_s = int((remaining / root_q).to_integral_value(rounding="ROUND_FLOOR"))
                minority_cap = pure_bound if k == 0 else args.tail_minority_cap
                max_s = raw_max_s if r <= minority_cap else min(raw_max_s, minority_cap)
                skipped = raw_max_s - max_s
                if k == 0:
                    pure_pruned += skipped
                else:
                    tail_pruned += skipped
                if max_s <= 0:
                    continue
                states += max_s
                s = 1
                cost = Decimal(r) * root_p + root_q + tail_cost
                candidate = Candidate(p, q, r, s, k, score_of(p, q, r, s, k), cost)
                heap.append((candidate.cost, candidate.key, candidate, max_s))
    heapq.heapify(heap)
    return heap, {
        "states_scored": states,
        "pure_states_pruned": pure_pruned,
        "tail_states_pruned": tail_pruned,
        "pure_minority_bounds": bounds,
    }


def output_payload(
    candidate: Candidate, source_name: str, pure_bound: int, args: argparse.Namespace
) -> dict[str, object]:
    coefficient = (
        f"{candidate.r}" if not candidate.k else f"{candidate.r}+{candidate.k}/{candidate.p}"
    )
    return {
        "score": candidate.score,
        "cost_decimal": format(candidate.cost, "f"),
        "cost_expression": f"({coefficient})*sqrt({candidate.p})+{candidate.s}*sqrt({candidate.q})",
        "construction": construction(candidate),
        "method": "mixed25_compact_exact_score",
        "source": source_name,
        "search_scope": {
            "pure_minority_bound_with_integer_guard": pure_bound,
            "tail_minority_cap": args.tail_minority_cap,
            "tail_coordinate_max": str(args.tail_coordinate_max),
        },
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--m-max", type=int, required=True)
    parser.add_argument("--cost-max", type=Decimal, required=True)
    parser.add_argument("--tail-coordinate-max", type=Decimal, default=Decimal(2))
    parser.add_argument("--tail-minority-cap", type=int, default=50)
    parser.add_argument("--precision", type=int, default=120)
    parser.add_argument("--checkpoint-every", type=int, default=2_000_000)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    getcontext().prec = args.precision
    _ws.output_path(args.out.parent).mkdir(parents=True, exist_ok=True)
    temporary_output = args.out.with_suffix(args.out.suffix + ".tmp")
    checkpoint_path = args.out.with_suffix(args.out.suffix + ".checkpoint.pkl")
    progress_path = args.out.with_suffix(args.out.suffix + ".progress.json")
    signature = checkpoint_signature(args)
    roots = {2: Decimal(2).sqrt(), 5: Decimal(5).sqrt()}

    state = None
    if _ws.data_exists(checkpoint_path):
        try:
            with _ws.open_input(checkpoint_path, "rb") as handle:
                candidate_state = pickle.load(handle)
            if candidate_state["signature"] == signature and _ws.data_exists(temporary_output):
                state = candidate_state
        except (OSError, ValueError, KeyError, pickle.PickleError, EOFError):
            state = None

    if state is None:
        heap, counters = build_heap(args, roots)
        state = {
            "signature": signature,
            "heap": heap,
            "counters": counters,
            "popped": 0,
            "visible_count": 0,
            "max_score": 0,
            "forced_A6": None,
            "output_position": 0,
        }
        _ws.output_path(temporary_output).write_bytes(b"")
        save_checkpoint(checkpoint_path, state)
        print(
            f"initialized {len(heap)} monotone sequences for {counters['states_scored']} states",
            flush=True,
        )
    else:
        heap = state["heap"]
        with _ws.output_path(temporary_output).open("r+b") as handle:
            handle.truncate(int(state["output_position"]))
        print(
            f"resumed after {state['popped']} popped states and {state['visible_count']} records",
            flush=True,
        )

    pure_bound = max(int(value) for value in state["counters"]["pure_minority_bounds"].values())
    with _ws.output_path(temporary_output).open("a", encoding="utf-8", newline="\n") as output:
        while state["heap"]:
            _, _, candidate, max_s = heapq.heappop(state["heap"])
            state["popped"] += 1
            if (
                candidate.p == 5
                and candidate.q == 2
                and candidate.r == 6
                and candidate.s == 2075
                and candidate.k == 0
            ):
                state["forced_A6"] = candidate
            if candidate.score > state["max_score"]:
                output.write(
                    json.dumps(
                        output_payload(candidate, args.out.name, pure_bound, args),
                        separators=(",", ":"),
                    )
                    + "\n"
                )
                state["visible_count"] += 1
                state["max_score"] = candidate.score
                if candidate.score >= args.m_max:
                    break
            if candidate.s < max_s:
                s = candidate.s + 1
                # Re-evaluate from integer coefficients instead of repeatedly
                # adding sqrt(q); this matches the reference generator's
                # 120-digit rounding exactly and avoids cumulative ulp drift.
                cost = (
                    Decimal(candidate.r) * roots[candidate.p]
                    + Decimal(s) * roots[candidate.q]
                    + Decimal(candidate.k) / roots[candidate.p]
                )
                next_candidate = Candidate(
                    candidate.p,
                    candidate.q,
                    candidate.r,
                    s,
                    candidate.k,
                    score_of(candidate.p, candidate.q, candidate.r, s, candidate.k),
                    cost,
                )
                heapq.heappush(
                    state["heap"], (next_candidate.cost, next_candidate.key, next_candidate, max_s)
                )

            if state["popped"] % args.checkpoint_every == 0:
                output.flush()
                state["output_position"] = output.tell()
                save_checkpoint(checkpoint_path, state)
                progress = {
                    **signature,
                    "popped": state["popped"],
                    "total_admissible_states": state["counters"]["states_scored"],
                    "visible_count": state["visible_count"],
                    "max_score": state["max_score"],
                    "heap_sequences": len(state["heap"]),
                    "resumable": True,
                }
                _ws.output_path(progress_path).write_text(
                    json.dumps(progress, indent=2) + "\n", encoding="utf-8"
                )
                print(
                    f"checkpoint: popped={state['popped']} visible={state['visible_count']} max_score={state['max_score']}",
                    flush=True,
                )

        output.flush()
        state["output_position"] = output.tell()

    os.replace(temporary_output, args.out)
    forced = state["forced_A6"]
    summary = {
        "m_max": args.m_max,
        "cost_max": str(args.cost_max),
        **state["counters"],
        "states_popped_before_reaching_m_max": state["popped"],
        "tail_minority_cap": args.tail_minority_cap,
        "visible_candidate_count": state["visible_count"],
        "max_score_reached": state["max_score"],
        "forced_A6_s2075_present": forced is not None,
        "forced_A6_s2075_score": forced.score if forced else None,
        "forced_A6_s2075_cost": format(forced.cost, "f") if forced else None,
        "algorithm": "checkpointed heap merge of monotone fixed-(p,q,k,r) sequences",
        "warning": "Pure two-class slice uses a rigorous minority bound; tail slice is heuristic outside the declared minority cap.",
    }
    _ws.output_path(args.out.with_suffix(".summary.json")).write_text(
        json.dumps(summary, indent=2) + "\n", encoding="utf-8"
    )
    _ws.output_path(progress_path).write_text(
        json.dumps(
            {
                **signature,
                "complete": True,
                "popped": state["popped"],
                "visible_count": state["visible_count"],
                "max_score": state["max_score"],
            },
            indent=2,
        )
        + "\n",
        encoding="utf-8",
    )
    if _ws.data_exists(checkpoint_path):
        checkpoint_path.unlink()
    print(
        f"popped {state['popped']} states; emitted {state['visible_count']} cost-score records",
        flush=True,
    )


if __name__ == "__main__":
    main()
