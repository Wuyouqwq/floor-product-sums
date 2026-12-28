"""Integer certificate for 19-three.md. Run with the Python standard library."""

from itertools import combinations_with_replacement, count
from math import isqrt


def verify(cap, r, h, allowed=()):
    """Test S + 2 r C (cap/10000 - E) >= h on merged labels 0 through 5.

    Only threes with no improving edge have been removed. The counters record
    prefixes, initial boxes, examined boxes and boxes left for hand analysis.
    """
    D = 10000 * 2**7
    A, step = cap * D // 10000, D // 10
    cost = (0, 1, 2, 0, 4, 5)
    stats = [0, 0, 0, 0]

    def check(box):
        # (b,l,u) means l <= D*t < u.
        left = A - sum(l - b*D for b, l, u in box)
        if left <= 0:
            return
        stats[2] += 1
        if tuple(sorted(b for b, _, _ in box)) in allowed:
            stats[3] += 1
            return
        score = sum(b*(3-b)*D + 2*r*cost[b]*left for b, _, _ in box)
        split = []
        active = set()
        for i, (b, l, u) in enumerate(box):
            for j, (c, v, w) in enumerate(box[:i]):
                L = min(l + v + left, u + w)
                x = max(2*l, 2*(L-w), min(L, 2*u, 2*(L-v)))
                z = (x*(2*L-x) - 1) // (12*D*D)
                if z == 0:
                    return
                score += 2*D*(3*z - b*c)
                if 3*z > b*c:
                    active.update((i, j))
                if z > l*v // (3*D*D):
                    split.extend(((u-l, i), (w-v, j)))
        if score < h*D:
            return
        if any(b == 3 and i not in active for i, (b, _, _) in enumerate(box)):
            return
        if not split or max(split)[0] <= 1:
            raise AssertionError(("unresolved", box))
        _, i = max(split)
        b, l, u = box[i]
        m = (l+u) // 2
        for v, w in ((l, m), (m, u)):
            check(box[:i] + ((b, v, w),) + box[i+1:])

    def edge(b, p, c, q):
        return 3*(((10*b+p+1)*(10*c+q+1)-1) // 300) - b*c

    def head(prefix, left, s):
        stats[0] += 1
        small = any(b <= 1 for b, _ in prefix)
        f = sum(b == 3 for b, _ in prefix)
        w = 2*r*left
        v = s*D + w*sum(cost[b] for b, _ in prefix)
        q = [D*(b*(3-b) + 2*sum(edge(b, 0, c, p) for c, p in prefix))
             + w*cost[b] for b in range(6)]
        v += (2-f)*max(0, q[3])
        labels = [b for b in (1, 2, 4, 5) if b != 1 or not small]
        M = max([0] + [q[b] for b in labels])
        for k in count():
            if v + k*(M-(k-1)*D) < h*D:
                if 2*k*D >= M:  # The bound is now nonincreasing.
                    break
                continue
            choices = [b for b in labels if v+q[b]+(k-1)*(M-k*D) >= h*D]
            for tail in combinations_with_replacement(choices, k):
                if tail.count(1) > 1:
                    continue
                if v + sum(q[b] for b in tail) - k*(k-1)*D < h*D:
                    continue
                for g in range(3-f if q[3] > 0 else 1):
                    stats[1] += 1
                    J = prefix + tuple((b, 0) for b in tail + (3,)*g)
                    check(tuple((b, b*D+p*step, b*D+(p+1)*step) for b, p in J))
        last = prefix[-1][1] if prefix else 9
        for p in range(1, min((left-1)//step, last) + 1):
            for b in range(6):
                if prefix and p == last and b > prefix[-1][0]:
                    continue
                if (b <= 1 and small) or (b == 3 and f >= 2):
                    continue
                gains = [edge(b, p, c, t) for c, t in prefix]
                if any(z + b*c == 0 for z, (c, _) in zip(gains, prefix)):
                    continue
                head(prefix + ((b, p),), left-p*step, s+b*(3-b)+2*sum(gains))

    head((), A, 0)
    print(cap, r, h, *stats)


if __name__ == "__main__":
    verify(10000, 1, 16)
    verify(7250, 0, 6, {(1,) + (2,)*i for i in range(1, 5)})
    verify(9705, 0, 12, {(1, 2, 2, 4)})
    verify(10000, 0, 15)
    for P in range(98, 175):
        q = isqrt(2*(10000*P + 9705)**2 // (3*10000**2))
        if (q-1)**2 // 4 < (P*P - 3*P + 14) // 6:
            raise AssertionError(("second-root comparison", P, q))
    print("77 second-root comparisons passed")
