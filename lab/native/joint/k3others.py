"""限三种大小，核对五种根号价中恰剩一组、两组、三组的分类。

用 Python 3 默认模式运行。不读大表，不建缓存。证明和各变量含义见《五种根号价里何时只剩一至三组》。
"""
from collections import Counter, defaultdict
from math import isqrt

CUT = 20_000_000
PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
INF = 10**25  # 所有使用的分子不超过 480。这个数严格大于每个有效上界。


def special(d):
    """用单种分子拼上 2d，未能得到三组的 (j,h mod d)。"""
    if d != 6:
        return {0: tuple(range(1, d))}
    return {0: (1, 4), 3: (1, 4), 2: (1, 3, 5), 4: (1, 3, 5)}


def seeds(d):
    rows = defaultdict(list)
    rows[0, 0].append(0)
    for b in range(1, 2*d*d):
        if b % d == 0:
            continue
        for u in range(1, 2*d*d):
            j = b*u % d
            h = (u*(b*(b-d)+(b*b%d)*(u-1))+j*(d-j))//(2*d)
            rows[j, h%d].append(h)
    missing = {(j, r) for j in range(d) for r in range(d) if len(rows[j, r]) < 3}
    assert missing == {(j, r) for j, rs in special(d).items() for r in rs}
    return max(sorted(values)[2] for values in rows.values() if len(values) >= 3)


def small(d, top):
    """枚举至多两种余项。这一处要数全，不能只找见证。"""
    a = 1+d*d//4
    B = 2*d*top+a*a//4
    M = (d+isqrt(d*d+4*B))//2
    R = max((a+isqrt(a*a+4*B))//2, B//(2*d*d))
    rows = [(0, 0, 0)]  # 不用较小分子
    cnt = Counter({(0, 0): 1})  # 两种都不用
    for b in range(1, M+1):
        if b == d:
            continue
        for v in range(1, R+1):
            y = v*(b*(b-d)+(v-1)*(b*b%d))
            if y > B:
                continue
            for t, u, x in rows:
                if t == b:
                    continue
                j = (t*u+b*v) % d
                h, r = divmod(x+y+2*(t*b%d)*u*v+j*(d-j), 2*d)
                assert not r
                cnt[j, h] += 1
            rows.append((b, v, y))
    return cnt


def pairs(d, cap):
    """b,c 同余于 1 或 −1。返回余数 e、较小代价 A 和代价差 D。"""
    for c in range(d+1, cap+1):
        e = c%d
        if e not in (1, d-1):
            continue
        for b in range(e, c, d):
            if (b, c) != (1, d+1):
                yield e, (b*(b-d)+d-1)//(2*d), (c-b)*(c+b-d)//(2*d)


def dense(d, j, mods):
    """用等差数列累计附加解的组数，计到 3 即止。"""
    inc = bytes([1,2]+[3]*254)
    marks = bytearray(CUT+1)
    for e, A, D in pairs(d, 90):
        J = e*j%d
        for n in range(isqrt(2*CUT//d)+3):
            s = d*n+J
            if s < 2:
                continue
            h = d*n*(n-1)//2+J*n+s*A+D
            if h > CUT:
                break
            end = h+(s-1)*D
            marks[h:end:D] = marks[h:end:D].translate(inc)
    return [h for h in range(81, CUT+1) if marks[h] < 3 and h%d in mods]


def direct(d, j, h):
    """允许任意两个非整倍分子，固定一个重数解二次方程。只找三组。"""
    w = 2*d*h-j*(d-j)
    found = 0
    for b in range(2, 56):
        q = b*b%d
        if not q:
            continue
        for a in range(1, b):
            if a%d == 0 or (a, b) == (1, d+1):
                continue
            for u in range(1, 1+isqrt(w)+d*d):
                r = w-u*(a*(a-d)+(u-1)*(a*a%d))
                L = b*(b-d)-q+2*(a*b%d)*u
                z = L*L+4*q*r
                if z < 0:
                    continue
                v = (isqrt(z)-L)//(2*q)
                if v > 0 and (a*u+b*v)%d == j and v*(q*v+L) == r:
                    found += 1
                    if found >= 3:
                        return True
    return False


def tables(d, primes):
    """依 D 的最大素因子分批制表。每格给出阈值和至少能保证的额外组数。"""
    for e, A, D in pairs(d, 480):
        if D <= 1:
            continue
        parts = []
        r, t = 1, D
        for p in primes:
            if t%p:
                continue
            r *= p
            pk = 1
            while t%p == 0:
                pk *= p
                t //= p
            m = D//pk
            gap = [-1]*p
            for i in range(0 if pk == p else 1, p//2+1):
                z = ((d*m*i)**2-(2*d*A-d)**2)*pow(4, -1, p)%p
                gap[z] = m*i
            parts.append((p, gap))
        if t != 1 or r > 30000:
            continue
        tab = [(INF, 0)]*r
        for n in range(r):
            gs = [gap[n%p] for p, gap in parts]
            if min(gs) < 0 or not max(gs):
                continue
            B = (d*D*(2*A+D-1))**2//(2*max(gs))**2+1
            assert B < INF
            tab[n] = (B, min(3,sum(g > 0 for g in gs)))
        yield parts[-1][0], (min(tab)[0], r, tab)


def narrow(d):
    """保留最小的三项阈值 a,b,c。候选 w 在等差数列 [s,c) 中。"""
    base, res = (2*d, [0])
    if d == 2:
        base, res = 8, [4]
    if d == 6:
        base, res = 72, [3, 4, 12, 28, 39, 48, 52]
    primes = [p for p in PRIMES if base%p]
    byprime = defaultdict(list)
    for p, entry in tables(d, primes):
        byprime[p].append(entry)
    lower = 2*d*CUT
    live = ((lower+(n-lower)%base, INF, INF, INF) for n in res)
    batches = [sorted(byprime[p],key=lambda x:x[0]) for p in primes]

    def descend(s, a0, b0, c0, m, level):
        # 即使还有素数可筛，一旦只剩一个候选，也可立即交给 finish。
        if level == len(primes) or s+m >= c0:
            assert c0<INF
            yield from range(s,c0,m)
            return
        step = m*primes[level]
        batch = batches[level]
        for x in range(s, min(s+step, c0), m):
            a, b, c = a0, b0, c0
            for start, r, tab in batch:
                if c <= start:
                    break
                B, n = tab[x%r]
                if B >= c:
                    continue
                # 插入 B，保留前三项。第二、三次插入时前面的格子已不大于 B。
                if B < a:
                    a, b, c = B, a, b
                elif B < b:
                    b, c = B, b
                else:
                    c = B
                if n >= 2:
                    if B < b:
                        b, c = B, b
                    elif B < c:
                        c = B
                    if n >= 3:
                        c = B
                if c <= x:
                    break
            if x < c:
                yield from descend(x, a, b, c, step, level+1)

    for s, a, b, c in live:
        yield from descend(s, a, b, c, base, 0)


def finish(d, j, h):
    """零散的分差只查 s 的准确开区间。"""
    w = 2*d*h-j*(d-j)
    count = 0
    for e, A, D in pairs(d, 90):
        L = 2*d*A-d
        R = L+2*d*D
        lo = (isqrt(R*R+4*w)-R)//2
        hi = (isqrt(L*L+4*w-1)-L)//2
        for s in range(hi-(hi-e*j)%d, lo, -d):
            if (w-s*(s+L))%(R-L) == 0:
                count += 1
                if count >= 3:
                    return True
    return False


def check():
    for d in (2, 3, 5, 6, 7):
        threshold = seeds(d)
        assert threshold <= 107
        mids = 0
        rest = []
        for j, mods in special(d).items():
            sparse = dense(d, j, mods)
            mids += len(sparse)
            rest.extend((j, h) for h in sparse if not direct(d, j, h))
        top = max([80, threshold]+[h for j, h in rest])
        cnt = small(d, top)
        assert all(cnt[j,h] for j in range(d) for h in range(top+1))
        assert all(cnt[j,h] for j,h in rest)
        few = {k: sorted(key for key, v in cnt.items() if v == k and key[1] <= top)
               for k in (1, 2, 3)}
        tail = 0
        for w in narrow(d):
            for j, mods in special(d).items():
                h, r = divmod(w+j*(d-j), 2*d)
                if r or h <= CUT or h%d not in mods:
                    continue
                assert finish(d, j, h), (d, j, h)
                tail += 1
        print('d,第三个起始分差上界,中段补查,小表上限,末段补查', d, threshold, mids, top, tail)
        print('仅一组', few[1])
        print('仅两组', few[2])
        print('仅三组', few[3], flush=True)
    print('OK')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('请保留断言。')
    check()
