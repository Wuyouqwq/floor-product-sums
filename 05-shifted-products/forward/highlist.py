"""Integer certificates for the ordinary columns d=6,7. Python 3.10+."""
from itertools import combinations, product
from math import comb

Q = 120                         # error units
E = {6: 56, 7: 30}              # Q times the strict error cutoff
N = 37                          # from XXVI D
CARRIES = {                      # (boosted low label, multiplicity, high partner)
    6: [(0, 0, 0), (1, 1, 5), (1, 2, 5), (2, 1, 5)],
    7: [(0, 0, 0), (1, 1, 6), (4, 1, 5)],
}


def increment(d, word):
    n, j = divmod(sum(word), d)
    return sum(i*k//d for i, k in combinations(word, 2)) - d*comb(n, 2) - n*j


def small_words(d, case, slope):
    """Yield words and Q times C_low+2*slope/Q*(B_low-d-1)."""
    x, m, y = case
    boost = d - (x*y % d)

    def column(i, n):
        # Reserve all positive interactions with the m boosted entries.
        return n*(Q*(i*(d-i) - (n-1)*(i*i % d) + 2*m*boost*(i == y))
                  + 2*slope*i)

    # All unassigned off-diagonal terms are nonpositive after this reservation.
    cap = [0]
    for i in range(1, d):
        cap.append(cap[-1] + max(column(i, n) for n in range(N+1)))

    def walk(i, word, score):
        if Q*(score + cap[i]) + E[d]**2 < (3*d-1)*Q**2:
            return
        if not i:
            j = sum(word) % d
            gain = increment(d, word) + m*word.count(y)
            assert score == (Q*(2*d*gain + j*(d-j))
                             + 2*slope*(sum(word)-d-1))
            yield word, score
            return
        minimum = m if i == x else int(i == y)
        interaction = sum(i*b % d for b in word)
        cancel = m*(x*y % d)*word.count(y) if i == x else 0
        for n in range(minimum, N-len(word)+1):
            new_score = score + column(i, n) - 2*Q*(n*interaction - cancel)
            yield from walk(i-1, (i,)*n + word, new_score)

    yield from walk(d-1, (), -2*slope*(d+1))


def possible(d, word):
    """Upper test only. Variables are Q times the original real errors."""
    required = 1 + (sum(word) % d == 0) - increment(d, word)
    if required <= 0:
        return True
    n, e = len(word), E[d]
    pairs = [(i, j, d*(1 + word[i]*word[j]//d)*Q**2)
             for i, j in combinations(range(n), 2)]
    # Every pair has at most one extra unit of score.
    assert 4*Q*max(word)*e + e**2 < 4*d*Q**2

    def visit(lo, hi):
        # Equal labels may be ordered by error.
        for i in range(1, n):
            if word[i] == word[i-1]:
                lo[i] = max(lo[i], lo[i-1])
        rest = e - sum(lo)
        if rest < 0:
            return False
        for i in reversed(range(n)):
            if i+1 < n and word[i] == word[i+1]:
                hi[i] = min(hi[i], hi[i+1])
            hi[i] = min(hi[i], lo[i] + rest)
            if hi[i] < lo[i]:
                return False

        sure = maybe = 0
        degree = [0]*n
        for i, j, target in pairs:
            if (word[i]*Q + hi[i])*(word[j]*Q + hi[j]) < target:
                continue
            a, b = word[i]*Q + lo[i], word[j]*Q + lo[j]
            if a*b >= target:
                sure += 1
            else:
                if 4*(a*b + max(a, b)*rest) + rest**2 < 4*target:
                    continue
                degree[i] += 1
                degree[j] += 1
            maybe += 1
        if maybe < required:
            return False
        if sure >= required:
            return True

        i = max(range(n), key=lambda j: (hi[j]-lo[j])*degree[j])
        if hi[i]-lo[i] <= 1:
            return True                 # leave this box unresolved
        mid = (hi[i]+lo[i])//2
        lower, upper = lo.copy(), hi.copy()
        lower[i] = upper[i] = mid
        return visit(lo.copy(), upper) or visit(lower, hi.copy())

    return visit([0]*n, [e]*n)


def large_labels(d):
    bound = {}
    for case in CARRIES[d]:
        x, m, y = case
        used = m*(d - x*y % d)*Q//y if y else 0
        assert not y or m*(d - x*y % d)*Q % y == 0
        for slope in (0, E[d]-used):
            for word, score in small_words(d, case, slope):
                bound[word] = max(bound.get(word, 0), score*Q + E[d]**2)

    ceiling = max(bound.values())
    assert ceiling == {6: 107*Q**2//3 + E[6]**2, 7: 31*Q**2 + E[7]**2}[d]

    def cost(h):
        return Q*(h*(Q*(h-d)-2*E[d]) - (2*h+1)*Q*(h > 2*d))

    slack = ceiling - (3*d-1)*Q**2
    assert all(cost(h) > 0 for h in range(d+1, 34))
    labels = [h for h in range(d+1, 34) if cost(h) <= slack]
    assert labels == {6: [7, 8, 9], 7: [8]}[d]
    ranges = [range(1+min(N, slack//cost(h))) for h in labels]
    tested, survivors = 0, []
    for counts in product(*ranges):
        if not any(counts):
            continue
        large = tuple(i for i, a in zip(labels, counts) for _ in range(a))
        penalty = sum(cost(i) for i in large) + 2*comb(counts[0], 2)*Q**2
        if penalty > slack:
            continue
        for small, upper in bound.items():
            word = small + large
            j = sum(word) % d
            if len(word) > N or upper-penalty < Q**2*(2*d*(1+(j == 0)) + j*(d-j)):
                continue
            tested += 1
            if possible(d, word):
                survivors.append(word)
    expected = [(1,) + (5,)*r + (7,) for r in range(3, 8)] if d == 6 else []
    assert sorted(survivors) == sorted(expected)
    print('d', d, 'large-label interval tests', tested, 'survivors', len(survivors))


def low_table(d):
    rows = [[] for _ in range(d)]
    max_coordinates = 0
    for case in CARRIES[d]:
        x, m, y = case
        for word, score in small_words(d, case, 0):
            j = sum(word) % d
            gain = increment(d, word) + m*word.count(y)
            if gain < 1 + (j == 0):
                continue
            if d == 6 and gain == 1 and (x*m == 2):
                # Price comparison against A(8-j,2).
                excess = sum(d-b for b in word) - m*(d-x) - (8-j)
                if x == 2:
                    assert excess <= 6
                    continue
                if excess <= 0:
                    continue
                assert word == (1, 1) + (5,)*9 and j == 5
            assert gain <= 2 and (d != 7 or gain == (1+(j == 0)))
            plain = list(word)
            for _ in range(m):
                plain.remove(x)
            signature = str(x)+'*' if m else ''
            text = signature*m + ''.join(map(str, plain))
            rows[j].append((gain, text))
            max_coordinates = max(max_coordinates, 1+len(set(plain))+int(m > 0))

    print('d', d, 'templates', sum(map(len, rows)), 'coordinates', max_coordinates)
    assert (sum(map(len, rows)), max_coordinates) == {6: (41, 4), 7: (47, 5)}[d]
    counts = []
    for j, row in enumerate(rows):
        blocks = [[w for v, w in sorted(row) if v == gain] for gain in (1, 2)]
        counts.append(max(map(len, blocks)))
        print(j, *(' '.join(a) or '-' for a in blocks), sep=' | ')
    assert counts == {6: [5,7,4,3,4,8], 7: [3,11,7,4,4,7,11]}[d]
    print('simultaneous maxima', counts)


if __name__ == '__main__':
    for label in (6, 7):
        allowed = {(x,y) for x,m,y in CARRIES[label] if x}
        e = E[label]
        for x in range(1, label):
            for y in range(x, label):
                gap = label - x*y % label
                if 4*y*e*Q + int(x == y)*e**2 > 4*gap*Q**2:
                    assert (x, y) in allowed
        large_labels(label)
        low_table(label)
