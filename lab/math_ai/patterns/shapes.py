"""Shared support and modal-multiplicity summaries for integer constructions."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping


@dataclass(frozen=True, slots=True)
class IntegerShape:
    support: int
    distinct_types: int
    main_part: int
    main_multiplicity: int
    defect_count: int
    signature: str


def summarize_integer_multiplicities(counts: Mapping[int, int]) -> IntegerShape:
    """Summarize a nonempty numerator histogram with a stable mode tie-break.

    If multiple numerators share the maximum multiplicity, the larger numerator
    is selected as the main part. This is a bookkeeping convention, not a claim
    that it is the mathematically canonical bulk component.
    """
    if not counts or any(part <= 0 or count <= 0 for part, count in counts.items()):
        raise ValueError("a construction shape requires positive parts and counts")
    main_part, main_count = max(counts.items(), key=lambda item: (item[1], item[0]))
    support = sum(counts.values())
    signature = ";".join(f"{part}^{count}" for part, count in sorted(counts.items(), reverse=True))
    return IntegerShape(
        support=support,
        distinct_types=len(counts),
        main_part=main_part,
        main_multiplicity=main_count,
        defect_count=support - main_count,
        signature=signature,
    )
