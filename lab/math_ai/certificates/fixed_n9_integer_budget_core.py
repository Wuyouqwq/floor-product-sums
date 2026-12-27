"""Shared exact checks for the finite n=9 integer-budget certificates.

The profiles below describe only the four processed q=4/q=5 budgets.  They
are data for replaying those finite certificates, not a range theorem.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import itertools
import re

import numpy as np

N = 9
EDGES = tuple((i, j) for i in range(N) for j in range(i + 1, N))
EDGE_INDEX = {edge: index for index, edge in enumerate(EDGES)}
FOUR_CUTS = tuple(itertools.combinations(range(N), 4))
CUT_MATRIX = np.asarray(
    [
        [int((i in subset) != (j in subset)) for i, j in EDGES]
        for chosen in FOUR_CUTS
        for subset in [frozenset(chosen)]
    ],
    dtype=np.int64,
)
CUT_VALIDATION_BATCH_SIZE = 8_192


@dataclass(frozen=True, slots=True)
class IntegerBudgetProfile:
    """One finite q=4 or q=5 certificate, with its own input shape."""

    name: str
    budget: int
    target: int
    low: int
    high: int
    base: int
    height: int
    shifted_matrices: int
    residual_rows: int
    cut_limit: int
    residual_file: str
    witness_file: str
    generator_log: str
    residual_sha256: str
    witness_sha256: str | None = None
    generator_kind: str = "q5"

    def check_definition(self) -> None:
        if min(self.budget, self.shifted_matrices, self.residual_rows) <= 0 or self.target < 0:
            raise ValueError(
                f"{self.name}: positive budget/counts and nonnegative target are required"
            )
        if self.low < 0 or self.high < self.low or self.base < 0 or self.height < 0:
            raise ValueError(f"{self.name}: invalid floor-weight bounds")
        expected_cut_limit = (self.budget * self.budget - 80 * self.base) // 4
        if self.cut_limit != expected_cut_limit:
            raise ValueError(
                f"{self.name}: cut limit {self.cut_limit} does not match "
                f"the exact 4|5-cut profile value {expected_cut_limit}"
            )


Q4_K40 = IntegerBudgetProfile(
    name="q4_k40",
    budget=40,
    target=63,
    low=18,
    high=22,
    base=18,
    height=4,
    shifted_matrices=883_241,
    residual_rows=331_666,
    cut_limit=40,
    residual_file="fixed_n9_q4_cut_residual.bin",
    witness_file="fixed_n9_q4_witness_40.npy",
    generator_log="fixed_n9_q4_cut_generator.log",
    residual_sha256="05ea7328fc31e04510037362c729352309b05bf9e63b4a2757878b70d0eca6e3",
    generator_kind="q4-shared",
)
Q4_K41 = IntegerBudgetProfile(
    name="q4_k41",
    budget=41,
    target=63,
    low=19,
    high=23,
    base=19,
    height=4,
    shifted_matrices=883_241,
    residual_rows=331_666,
    cut_limit=40,
    residual_file="fixed_n9_q4_cut_residual.bin",
    witness_file="fixed_n9_q4_witness_41.npy",
    generator_log="fixed_n9_q4_cut_generator.log",
    residual_sha256="05ea7328fc31e04510037362c729352309b05bf9e63b4a2757878b70d0eca6e3",
    generator_kind="q4-shared",
)
Q5_K49 = IntegerBudgetProfile(
    name="q5_k49",
    budget=49,
    target=95,
    low=27,
    high=32,
    base=27,
    height=5,
    shifted_matrices=20_318_381,
    residual_rows=9_217_950,
    cut_limit=60,
    residual_file="fixed_n9_q5_k49_cut_residual.bin",
    witness_file="fixed_n9_q5_k49_witness.npy",
    generator_log="fixed_n9_q5_k49_cut_generator.log",
    residual_sha256="61e56d53c909b0208fe7c2a48cc0bda45991a7aad34d838ca1ea97dba5b3910e",
    witness_sha256="15c72891ae202ecba9d4695fb6eb21bdf797240c4ca9c000d621c75cb92934a1",
)
Q5_K50 = IntegerBudgetProfile(
    name="q5_k50",
    budget=50,
    target=103,
    low=28,
    high=34,
    base=28,
    height=6,
    shifted_matrices=323_054_927,
    residual_rows=147_038_369,
    cut_limit=65,
    residual_file="fixed_n9_q5_k50_cut_residual.bin",
    witness_file="fixed_n9_q5_k50_witness.npy",
    generator_log="fixed_n9_q5_k50_cut_generator.log",
    residual_sha256="e9a8c016a008491d168f92c8ace925291665d228146ee47b083f5d9c2823691b",
    witness_sha256="cb01a15f729cdd901d25da658b5e35ea0d67cf4e3529d48c0f18fce3d43fb34e",
)
PROFILES = {profile.name: profile for profile in (Q4_K40, Q4_K41, Q5_K49, Q5_K50)}
for _profile in PROFILES.values():
    _profile.check_definition()


def shifted_matrix_count(height: int, total: int, n: int = N) -> int:
    """Count n-vertex shifted arrays independently of their stored witnesses."""

    if n < 2 or height < 0 or total < 0:
        raise ValueError("n must be at least 2; height and total must be nonnegative")

    @lru_cache(maxsize=None)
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
            upper = min(previous, bounds[position], remaining - used)
            for value in range(upper, -1, -1):
                row[position] = value
                generate(position + 1, value, used + value)

        generate(0, height, 0)
        return answer

    return visit(n - 1, total, (height,) * (n - 1))


def three_block_partitions() -> list[tuple[int, ...]]:
    """Return the 3025 restricted-growth labels for all 3-block partitions."""

    labels: list[int] = []
    result: list[tuple[int, ...]] = []

    def visit(position: int, maximum: int) -> None:
        if position == N:
            if maximum == 2:
                result.append(tuple(labels))
            return
        for label in range(min(maximum + 1, 2) + 1):
            if position == 0 and label != 0:
                continue
            labels.append(label)
            visit(position + 1, max(maximum, label))
            labels.pop()

    visit(0, -1)
    if len(result) != 3025:
        raise RuntimeError(f"expected S(9,3)=3025 partitions, got {len(result)}")
    return result


def three_block_edge_matrix(
    labels: list[tuple[int, ...]] | None = None,
) -> tuple[list[tuple[int, ...]], np.ndarray, np.ndarray]:
    """Return labels, 3025x3x36 quotient indicators, and block-edge counts."""

    labels = three_block_partitions() if labels is None else labels
    pair_order = ((0, 1), (0, 2), (1, 2))
    matrix = np.asarray(
        [
            [
                [int(tuple(sorted((label[i], label[j]))) == pair) for i, j in EDGES]
                for pair in pair_order
            ]
            for label in labels
        ],
        dtype=np.int64,
    )
    if matrix.shape != (len(labels), 3, len(EDGES)):
        raise ValueError("partition labels must describe three blocks on nine vertices")
    return labels, matrix, matrix.sum(axis=2)


def pair_cell_checks(profile: IntegerBudgetProfile) -> dict[str, int]:
    """Certify the stated floor-weight interval using integer square tests."""

    profile.check_definition()
    k, low, high = profile.budget, profile.low, profile.high
    lower_gap = k * k + 7 - 9 * (9 * (low - 1) + 1)
    upper_gap = 81 * (high + 1) - (k * k + 7)
    radical_bound = 7 * (2 * k) ** 2
    if lower_gap <= 0 or lower_gap * lower_gap <= radical_bound:
        raise ValueError(f"{profile.name}: lower pair-cell endpoint is not strictly above low-1")
    if upper_gap <= 0 or upper_gap * upper_gap <= radical_bound:
        raise ValueError(f"{profile.name}: upper pair-cell endpoint is not strictly below high+1")
    return {
        "lower_gap": lower_gap,
        "upper_gap": upper_gap,
        "radical_square_bound": radical_bound,
    }


def parse_q4_generator_log(text: str, profile: IntegerBudgetProfile) -> dict[str, object]:
    """Validate the common q=4 generator report and its retained cut histogram."""

    if profile.generator_kind != "q4-shared":
        raise ValueError(f"{profile.name}: not a q=4 shared-residual profile")
    count_match = re.search(r"matrices=(\d+) residual=(\d+)", text)
    histogram_match = re.search(r"histogram=([^\r\n]+)", text)
    if not count_match or not histogram_match:
        raise ValueError("q=4 generator log is missing counts or cut histogram")
    histogram: dict[int, int] = {}
    for entry in histogram_match.group(1).split(","):
        parts = entry.split(":", maxsplit=1)
        if len(parts) != 2:
            raise ValueError(f"invalid q=4 histogram entry: {entry!r}")
        key, value = map(int, parts)
        if key in histogram or value < 0:
            raise ValueError(f"invalid or duplicate q=4 histogram bucket: {entry!r}")
        histogram[key] = value
    matrices, residual = map(int, count_match.groups())
    if matrices != profile.shifted_matrices or residual != profile.residual_rows:
        raise ValueError("q=4 generator counts differ from the selected profile")
    if sum(histogram.values()) != matrices:
        raise ValueError("q=4 cut histogram does not account for every shifted matrix")
    if sum(value for key, value in histogram.items() if key <= profile.cut_limit) != residual:
        raise ValueError("q=4 residual count does not match the profile cut limit")
    return {
        "matrix_count": matrices,
        "residual_count": residual,
        "histogram": dict(sorted(histogram.items())),
    }


def parse_q5_generator_log(text: str, profile: IntegerBudgetProfile) -> dict[str, int]:
    """Validate q=5's per-budget generator shape, cut bound and row count."""

    if profile.generator_kind != "q5":
        raise ValueError(f"{profile.name}: not a q=5 per-budget profile")
    match = re.search(
        r"height=(\d+) target=(\d+) cut_limit=(\d+) nodes=(\d+) "
        r"completed_residual_leaves=(\d+) cut_prunes=(\d+)",
        text,
    )
    if not match:
        raise ValueError("q=5 generator log is missing required counters")
    height, target, cut_limit, nodes, residual, cut_prunes = map(int, match.groups())
    if (height, target, cut_limit, residual) != (
        profile.height,
        profile.target,
        profile.cut_limit,
        profile.residual_rows,
    ):
        raise ValueError("q=5 generator log differs from the selected budget profile")
    return {
        "height": height,
        "target": target,
        "cut_limit": cut_limit,
        "nodes": nodes,
        "residual_rows": residual,
        "cut_prunes": cut_prunes,
    }


def _validated_residual_batch_as_int64(
    residual: np.ndarray,
    profile: IntegerBudgetProfile,
) -> np.ndarray:
    """Validate one batch and return its exact int64 view or conversion."""
    rows = np.asarray(residual)
    if rows.ndim != 2 or rows.shape[1] != len(EDGES):
        raise ValueError(f"{profile.name}: residual batch must have shape (rows, 36)")
    if not np.issubdtype(rows.dtype, np.integer) or np.issubdtype(rows.dtype, np.bool_):
        raise ValueError(f"{profile.name}: residual entries must be integers")
    if rows.size == 0:
        return rows.astype(np.int64, copy=False)
    if np.any(rows < 0):
        raise ValueError(f"{profile.name}: residual entries must be nonnegative")
    if np.any(rows > np.iinfo(np.int64).max):
        raise OverflowError(f"{profile.name}: residual entries exceed signed int64")
    if np.any(rows > profile.height):
        raise ValueError(f"{profile.name}: an entry is outside the profile's [0,height] bounds")
    exact = rows.astype(np.int64, copy=False)
    if profile.target < 0 or profile.target > np.iinfo(np.int64).max:
        raise OverflowError(f"{profile.name}: target cannot be validated with signed int64")
    if np.any(exact > profile.target):
        raise ValueError(f"{profile.name}: a residual row has the wrong total")
    if profile.target <= np.iinfo(np.int64).max // len(EDGES):
        correct_total = exact.sum(axis=1) == profile.target
    else:
        # For unusually large targets, add only when the partial sum stays at
        # or below the target. This keeps the check exact without int64 wrap.
        totals = np.zeros(exact.shape[0], dtype=np.int64)
        for column in range(exact.shape[1]):
            values = exact[:, column]
            if np.any(totals > profile.target - values):
                raise ValueError(f"{profile.name}: a residual row has the wrong total")
            totals += values
        correct_total = totals == profile.target
    if not np.all(correct_total):
        raise ValueError(f"{profile.name}: a residual row has the wrong total")
    for (i, j), index in EDGE_INDEX.items():
        column = exact[:, index]
        if j > i + 1 and np.any(column > exact[:, EDGE_INDEX[(i, j - 1)]]):
            raise ValueError(f"{profile.name}: residual row violates row monotonicity")
        if i > 0 and np.any(column > exact[:, EDGE_INDEX[(i - 1, j)]]):
            raise ValueError(f"{profile.name}: residual row violates column monotonicity")
    for start in range(0, exact.shape[0], CUT_VALIDATION_BATCH_SIZE):
        stop = min(start + CUT_VALIDATION_BATCH_SIZE, exact.shape[0])
        maximum_cut = (exact[start:stop] @ CUT_MATRIX.T).max(axis=1)
        if np.any(maximum_cut > profile.cut_limit):
            raise ValueError(f"{profile.name}: a residual row exceeds its exact 4|5-cut limit")
    return exact


def validate_residual_batch(
    residual: np.ndarray,
    profile: IntegerBudgetProfile,
) -> None:
    """Check shape, bounds, shiftedness, total, and every 4|5-cut exactly."""

    _validated_residual_batch_as_int64(residual, profile)


def validate_residual_file(
    residual: np.ndarray,
    profile: IntegerBudgetProfile,
    *,
    batch_size: int = 65_536,
    expected_rows: int | None = None,
) -> None:
    """Validate a raw mmap in bounded batches, without materializing the file."""

    if batch_size <= 0:
        raise ValueError("batch_size must be positive")
    expected = profile.residual_rows if expected_rows is None else expected_rows
    if residual.ndim != 2 or residual.shape != (expected, len(EDGES)):
        raise ValueError(
            f"{profile.name}: expected residual shape {(expected, len(EDGES))}, "
            f"got {residual.shape}"
        )
    for start in range(0, expected, batch_size):
        validate_residual_batch(residual[start : start + batch_size], profile)


def integer_triangle_delta(weights: tuple[int, int, int], budget: int) -> tuple[bool, int]:
    """Return exact all-tight KKT validity and the integer square delta."""

    if len(weights) != 3 or budget < 0:
        raise ValueError("three quotient weights and a nonnegative budget are required")
    p, q, r = map(int, weights)
    pq, pr, qr = p * q, p * r, q * r
    kkt = p > 0 and q > 0 and r > 0 and pq + pr >= qr and pq + qr >= pr and pr + qr >= pq
    numerator = pq + pr + qr
    delta = numerator * numerator - budget * budget * p * q * r
    return kkt, delta


def check_int64_witness_bound(profile: IntegerBudgetProfile) -> int:
    """Prove the vectorized exact witness arithmetic cannot overflow int64.

    A quotient edge weight is at most ``base * 36 + target``: a three-block
    quotient has at most 36 original edges, while all residual entries sum to
    ``target``.  This bounds both the squared numerator and the budget product
    computed by NumPy below.  Python integers keep this preflight itself exact.
    """

    profile.check_definition()
    maximum_weight = profile.base * len(EDGES) + profile.target
    limit = int(np.iinfo(np.int64).max)
    numerator_square_bound = (3 * maximum_weight * maximum_weight) ** 2
    budget_product_bound = profile.budget**2 * maximum_weight**3
    if max(numerator_square_bound, budget_product_bound) > limit:
        raise OverflowError(
            f"{profile.name}: exact witness bounds exceed signed int64; "
            "use arbitrary-precision arithmetic"
        )
    return maximum_weight


def _integer_triangle_arrays(
    p: np.ndarray, q: np.ndarray, r: np.ndarray, budget: int
) -> tuple[np.ndarray, np.ndarray]:
    p = np.asarray(p, dtype=np.int64)
    q = np.asarray(q, dtype=np.int64)
    r = np.asarray(r, dtype=np.int64)
    pq, pr, qr = p * q, p * r, q * r
    valid = (p > 0) & (q > 0) & (r > 0) & (pq + pr >= qr) & (pq + qr >= pr) & (pr + qr >= pq)
    numerator = pq + pr + qr
    delta = numerator * numerator - budget * budget * p * q * r
    return valid, delta


def audit_witnesses(
    residual: np.ndarray,
    witness: np.ndarray,
    profile: IntegerBudgetProfile,
    *,
    batch_size: int = 65_536,
    expected_rows: int | None = None,
) -> dict[str, int]:
    """Validate residual batches and each stored witness with exact integer tests."""

    expected = profile.residual_rows if expected_rows is None else expected_rows
    if batch_size <= 0:
        raise ValueError("batch_size must be positive")
    if residual.shape != (expected, len(EDGES)) or witness.shape != (expected,):
        raise ValueError("residual and witness lengths/shapes do not match the profile")
    if not np.issubdtype(residual.dtype, np.integer) or np.issubdtype(residual.dtype, np.bool_):
        raise ValueError("residual entries must be integers")
    if not np.issubdtype(witness.dtype, np.integer):
        raise ValueError("witness indices must be integers")
    if expected == 0:
        raise ValueError("a witness audit needs at least one row")
    maximum_weight = check_int64_witness_bound(profile)
    _, indicators, edge_counts = three_block_edge_matrix()
    minimum_delta: int | None = None
    used: set[int] = set()
    for start in range(0, expected, batch_size):
        stop = min(start + batch_size, expected)
        rows = _validated_residual_batch_as_int64(residual[start:stop], profile)
        witness_batch = np.asarray(witness[start:stop])
        if np.any(witness_batch < 0) or np.any(witness_batch >= 3025):
            raise ValueError("witness index is outside the 3025 three-block partitions")
        chosen = witness_batch.astype(np.intp, copy=False)
        used.update(map(int, np.unique(chosen)))
        selected = indicators[chosen]
        extra = np.sum(selected * rows[:, None, :], axis=2, dtype=np.int64)
        weights = extra + profile.base * edge_counts[chosen]
        if weights.size and int(weights.max()) > maximum_weight:
            raise AssertionError(f"{profile.name}: quotient weight exceeded the proven bound")
        p, q, r = weights[:, 0], weights[:, 1], weights[:, 2]
        valid, delta = _integer_triangle_arrays(p, q, r, profile.budget)
        if not np.all(valid):
            raise AssertionError(
                f"{profile.name}: a quotient lacks nonnegative exact KKT multipliers"
            )
        if not np.all(delta > 0):
            raise AssertionError(f"{profile.name}: a quotient does not strictly exceed the budget")
        local_minimum = int(delta.min())
        minimum_delta = (
            local_minimum if minimum_delta is None else min(minimum_delta, local_minimum)
        )
    assert minimum_delta is not None
    return {
        "rows": expected,
        "unique_partition_count": len(used),
        "minimum_integer_square_delta": minimum_delta,
    }
