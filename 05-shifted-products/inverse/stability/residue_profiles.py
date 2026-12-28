"""Exact residue-profile pruning for shifted floor scores. Standard library only."""
from itertools import combinations_with_replacement as multisets


# Digits label the residual groups in uniform-catalogue.md. The empty
# string allows only copies of Q and 1/Q. Queries need no enumeration.
TABLE = {
    2: ("",),
    3: ("",),
    5: ("", "23"),
    6: ("", "23", "223", "233", "234", "2233", "2234", "22233", "2334",
        "22333", "22334", "222333", "23334", "223334", "2223334",
        "2233334", "22233334"),
    7: ("", "24", "224", "333", "244", "335", "2244", "22244", "2444",
        "33333", "22444", "33335", "24444", "224444", "2224444",
        "3333335", "2244444"),
}


def profiles(d):
    """Return (sum of labels, saving, quadratic correction, labels)."""
    # All larger multisets are dominated analytically.
    bound = {2: 0, 3: 10, 5: 22, 6: 26, 7: 34}[d]
    best = {}
    for size in range(bound + 1):
        for labels in multisets(range(2, d), size):
            p = sum(labels)
            a = d * size - p
            lower = (a + d - 2) // (d - 1)
            e = lower + (p - lower) % d
            assert 0 <= e <= p
            if size and 2 * d * size - size**2 <= e * (d - e):
                continue
            j = sum(i * (d - i) + (i * i) % d for i in labels)
            j -= sum(i * h % d for i in labels for h in labels)
            if size and j <= e * (d - e):
                continue
            if (p, a) not in best or j > best[p, a][0]:
                best[p, a] = (j, labels)

    keep = []
    for p, a in sorted(best, key=lambda pair: (pair[0], -pair[1])):
        j, labels = best[p, a]
        for q, b, k, _ in keep:
            if any(b + (d - 1) * e >= a and k + e * (d - e - 2 * q) >= j
                   for e in range((p - q) % d, p - q + 1, d)):
                break
        else:
            keep.append((p, a, j, labels))
    return keep


if __name__ == "__main__":
    for d, expected in [(2, 1), (3, 1), (5, 2), (6, 17), (7, 17)]:
        rows = profiles(d)
        assert len(rows) == expected
        strings = tuple("".join(map(str, row[-1])) for row in rows)
        assert strings == TABLE[d]
        print(d, len(rows), [s or "-" for s in strings])
