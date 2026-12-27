"""Exact state-count forecast for the unresolved n=9 integer-budget layers."""

from __future__ import annotations

from math_ai import workspace as _ws

from functools import lru_cache
import json
from pathlib import Path


def lower_ge(k: int, integer: int) -> bool:
    """Return ((k-sqrt(7))/9)^2 >= integer using integer arithmetic."""
    gap = k * k + 7 - 81 * integer
    return gap >= 0 and gap * gap >= 28 * k * k


def upper_ge(k: int, integer: int) -> bool:
    """Return ((k+sqrt(7))/9)^2 >= integer using integer arithmetic."""
    gap = 81 * integer - k * k - 7
    return gap <= 0 or gap * gap <= 28 * k * k


def endpoint_floors(k: int) -> tuple[int, int]:
    low = 0
    while lower_ge(k, low + 1):
        low += 1
    high = 0
    while upper_ge(k, high + 1):
        high += 1
    return low, high


def shifted_count(height: int, total: int) -> int:
    @lru_cache(None)
    def visit(length: int, remaining: int, bounds: tuple[int, ...]) -> int:
        if length == 0:
            return int(remaining == 0)
        answer = 0
        row = [0] * length

        def generate(position: int, previous: int, used: int) -> None:
            nonlocal answer
            if position == length:
                if used <= remaining:
                    answer += visit(length - 1, remaining - used, tuple(row[1:]))
                return
            maximum = min(previous, bounds[position], remaining - used)
            for value in range(maximum, -1, -1):
                row[position] = value
                generate(position + 1, value, used + value)

        generate(0, height, 0)
        return answer

    return visit(8, total, (height,) * 8)


def balanced_score(q: int, residue: int) -> int:
    return (
        (residue * (residue - 1) // 2) * (q + 1) ** 2
        + ((9 - residue) * (8 - residue) // 2) * q**2
        + residue * (9 - residue) * q * (q + 1)
    )


def main() -> None:
    rows = []
    for q in range(1, 11):
        for residue in (4, 5):
            budget = 9 * q + residue
            target = balanced_score(q, residue) + 1
            low, high = endpoint_floors(budget)
            height = high - low
            extra = target - 36 * low
            cut_limit = budget * budget // 4 - 20 * low
            count = shifted_count(height, extra)
            rows.append(
                {
                    "q": q,
                    "residue": residue,
                    "budget": budget,
                    "balanced_score": target - 1,
                    "hypothetical_score": target,
                    "floor_low": low,
                    "floor_high": high,
                    "height": height,
                    "extra_total": extra,
                    "extra_4x5_cut_limit": cut_limit,
                    "shifted_matrix_count": count,
                }
            )
    result = {"rows": rows, "status": "PASS"}
    output = Path("research/patterns/fixed_n9_layer_growth_forecast.json")
    _ws.output_path(output).write_text(
        json.dumps(result, ensure_ascii=False, indent=2) + "\n", encoding="utf-8"
    )
    for row in rows:
        print(
            f"q={row['q']:2d} r={row['residue']} k={row['budget']:3d} "
            f"range={row['floor_low']}..{row['floor_high']} "
            f"extra={row['extra_total']:3d} cut={row['extra_4x5_cut_limit']:3d} "
            f"count={row['shifted_matrix_count']:,}"
        )


if __name__ == "__main__":
    main()
