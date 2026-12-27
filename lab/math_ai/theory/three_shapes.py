"""Compute medians by upper bound on K₃ under uniform sampling of exact optimizers with at most three distinct positive values.

E counts exceptions in the sampled optimizer and can exceed the target's minimum E(M). Order largest coordinates by their exact squares.
Reuse lattice numerator templates in memory, keeping one final row of statistics for each bound.
Each eligible optimizer for a given target counts once, so the target contributes K₃(M) observations.
"""
from bisect import bisect_left
from collections import Counter, defaultdict
from fractions import Fraction
from math import isqrt, lcm

from math_ai.frontier.compare_unrestricted import records

from .prices import FAMILIES, H, grid, representative
from .three_counts import three_count


# The squares have a common denominator and can be indexed by integers. The cases M≤381 were checked separately.
_SCALE = lcm(1, 2, 3, 4, 5, 6, 7, 8, 12, 36, 80, 105, 150)


def _square(b, d):
    y, rem = divmod(_SCALE*b*b, d)
    if rem:
        raise ValueError((b, d))
    return y


def _small(vectors):
    for parts, d in vectors:
        v = [_square(b,d) for b in parts] if d else [_square(b,e) for b,e in parts]
        histogram = Counter(v)
        if len(histogram) <= 3:
            yield len(v) - max(histogram.values()), max(v)


def _special(m, info):
    """On positive-offset plateaus some splittings of the remaining entries preserve T and Φ."""
    groups = representative(info[3])
    k = three_count(m, info)
    if not k:
        return
    e = sum(v for b,d,v in groups) - max(v for b,d,v in groups)
    peak = max(_square(b,d) for b,d,v in groups)
    yield e, peak
    if k == 1:
        return
    (f,n), = info[3]
    d = f.main[1]
    if d == 12:
        # Replace one 4 by four copies of 4 and remove two copies of 6.
        yield n+3-max(n-2,4), peak
    elif d in (36,80,150):
        # An 8, 10 or 12 can also be split into equal halves.
        yield e+1, peak
        if k == 4:
            # For main term √5 replace two copies of numerator 16 by seven and remove four copies of 20.
            for v in (1,2):
                yield n-4+7+v-max(n-4,7), peak
    else:
        raise ValueError((m, info))


def _templates(d, budget, top):
    """Besides the main term d/√d enumerate at most two distinct numerators and their multiplicities. Group by total numerator residue and loss."""
    by_loss = defaultdict(list)
    by_loss[0,0].append((0,0,0,_square(d,d)))
    bound = top + (1+d*d//4)**2//4
    singles = []
    for b in range(1, d+isqrt(bound)+1):
        if b == d:
            continue
        peak = _square(max(b,d),d)
        q = b*b % d
        current = []
        for u in range(1, (budget-d)//b+1):
            cost = u*(b*(b-d)+(u-1)*q)
            if cost > bound:
                break
            # With denominator 2 the numerator 2 denotes 1 and must be paired with at least two odd numerators.
            one = d == 4 and b == 2
            if one and 4*u > bound:
                break
            current.append((b,u,cost))
            r = b*u
            if not one and cost <= top:
                by_loss[r%d,cost].append((r,r+d*u,u,peak))
            for c,v,g in singles:
                if d == 4 and c == 2 and not b%2:
                    continue
                z = cost + g + 2*(b*c%d)*u*v
                t = r+c*v
                if z <= top and t <= budget-d:
                    by_loss[t%d,z].append((t,t+d*max(u,v),u+v,peak))
        # Insert b only after this round so every pair satisfies c<b.
        singles.extend(current)
    return by_loss


def _plate(d, p, lo, hi, templates):
    # For integral g(M) separate all-integer solutions containing 1 from the remaining solutions filled with twos.
    grids = [(d,p),(4,2*p)] if d == 1 else [(d,p)]
    edge = H(2,p-1)+3 if d == 2 and not p%4 else None
    for m in range(lo, hi+1):
        extra, peaks = [], []
        for a,b in grids:
            z = b*b-a*b-2*a*m
            for t,cut,n,peak in templates[a].get((b%a,z),()):
                if b <= t:
                    continue
                # Once the total numerator reaches cut, the added main term is a mode.
                extra.append(n if b >= cut else n-(cut-b)//a)
                peaks.append(peak)
        if m == edge:
            for i in (3,5):
                extra.append(min(p//4-i,8))
                peaks.append(8*_SCALE)
        yield m, extra, peaks


def _median(hist, n):
    rank = (n+1)//2
    for x,f in sorted(hist.items()):
        rank -= f
        if rank <= 0:
            return x
    raise ValueError("Insufficient sample size")


def pooled_medians(scores, histograms):
    """Use individual results for 1≤M≤381 as scores and the output of sampler_histograms(by_class=True) as histograms."""
    limits = sorted(histograms)
    limit = limits[-1]
    buckets = [defaultdict(lambda: [0, Counter(), Counter()]) for _ in limits]

    def add(m, extra, peaks):
        row = buckets[bisect_left(limits,m)][len(extra)]
        row[0] += 1
        row[1].update(extra)
        row[2].update(peaks)

    def add_pairs(m, pairs):
        pairs = list(pairs)
        add(m, [e for e,y in pairs], [y for e,y in pairs])

    for m in range(1,min(381,limit)+1):
        add_pairs(m, _small(scores[m][2]))
    plates = defaultdict(list)
    lo = 1
    for _,_,i,n,hi in records(limit):
        if hi > 381:
            f = FAMILIES[i]
            price = f.cost(n)
            unit = grid(price)
            start, end = max(382,lo), min(hi,limit)
            if unit is None:
                info = (lo,hi,price,[(f,n)])
                for m in range(start,end+1):
                    add_pairs(m, _special(m,info))
            else:
                d,p = unit
                plates[d].append((p,start,end))
        lo = hi+1
    for d, ranges in plates.items():
        templates = {}
        for a,scale in ([(1,1),(4,2)] if d == 1 else [(d,1)]):
            high = max(p*scale for p,_,_ in ranges)
            top = max([0]+[(p*scale)**2-a*p*scale-2*a*m for p,m,_ in ranges])
            templates[a] = _templates(a, high, top)
        for p,lo,hi in ranges:
            for m, extra, peaks in _plate(d,p,lo,hi,templates):
                add(m,extra,peaks)
        templates.clear()

    seen, out = defaultdict(lambda: [0, Counter(), Counter()]), {}
    for x, batch in zip(limits, buckets):
        for k,(n,extras,peaks) in batch.items():
            seen[k][0] += n
            seen[k][1].update(extras)
            seen[k][2].update(peaks)
        targets = histograms[x]
        if [(k,seen[k][0]) for k in sorted(seen)] != [tuple(row[:2]) for row in targets]:
            raise ValueError(("The two methods disagree on target counts by K₃",x))
        n = 0
        by_k, extra, peak = Counter(), Counter(), Counter()
        counts = [0]*4
        rows = []
        for k,f,_,_,*classes in targets:
            if not k:
                continue
            _,es,ps = seen[k]
            if sum(es.values()) != k*f or sum(ps.values()) != k*f or sum(classes) != f:
                raise ValueError(("Incomplete classification",x,k))
            n += k*f
            by_k[k] = k*f
            extra.update(es)
            peak.update(ps)
            counts = [u+k*v for u,v in zip(counts, classes, strict=True)]
            y = Fraction(_median(peak,n),_SCALE)
            rows.append([k,*counts,_median(by_k,n),_median(extra,n),y.numerator,y.denominator])
            if x==19672 and k in (67,68):
                expected = {67:163575,68:164917}
                if sum(v for e,v in extra.items() if e<=11) != expected[k]:
                    raise ValueError(("Unexpected number of solutions with at most 11 exceptions",x,k))
        out[x] = rows
    return out
