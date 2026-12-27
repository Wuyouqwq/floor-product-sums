try:
    from .fixed_n4_scan import canonical, permute_weights, weak_compositions
except ImportError:
    from math_ai.core.fixed_n4_scan import canonical, permute_weights, weak_compositions


def test_weak_compositions_count_and_sum() -> None:
    rows = list(weak_compositions(5))
    assert len(rows) == 252  # C(10,5)
    assert all(len(row) == 6 and sum(row) == 5 for row in rows)


def test_canonical_is_permutation_invariant() -> None:
    weights = (5, 3, 2, 4, 1, 6)
    representative = canonical(weights)
    try:
        from .fixed_n4_scan import PERMUTATIONS
    except ImportError:
        from math_ai.core.fixed_n4_scan import PERMUTATIONS

    assert all(
        canonical(permute_weights(weights, permutation)) == representative
        for permutation in PERMUTATIONS
    )
