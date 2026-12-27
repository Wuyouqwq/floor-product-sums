"""Compare archived candidate sums with the minimum g(M) from the general formula for 1 ≤ M ≤ 10^12.

Compare one interval at a time, reading gzip directly without writing intermediate files.
From lab run python -B -X utf8 -m math_ai.frontier.compare_unrestricted
"""
from __future__ import annotations

import base64
import gzip
import hashlib
import itertools
import json
import math
from collections import Counter
from functools import lru_cache
from heapq import merge
from math import isqrt

from math_ai import workspace as ws
from math_ai.theory.prices import FAMILIES, Family, compare

FRONT = "frontier/merged_m1000000000000/final_compact/final_frontier_states_compact.jsonl"
STRIDE = 1024
LIMIT = 10**12
UNIT = 10**24
MAIN = {1: 1, 2: 2, 3: 3, 5: 5, 6: 6, 7: 7, 12: 6, 36: 12, 80: 20}


def require(ok, why):
    if not ok:
        raise ValueError(why)


def split_construction(c):
    """Write each entry as p/√d and return the main term, its multiplicity and the remaining terms."""
    if c["kind"] == "common_denominator_levels":
        d = c["denominator"]
        factor = 2 if d == 20 else 1
        d *= factor**2
        main = MAIN[d]
        n, tail = 0, []
        for group in c["levels"]:
            p = group["part"] * factor
            if p == main:
                n += group["multiplicity"]
            else:
                tail.extend([(p, d)] * group["multiplicity"])
        return (main, d), n, tuple(sorted(tail, reverse=True))
    require(c["kind"] == "mixed_radical_types", c["kind"])
    counts = Counter()
    for group in c["types"]:
        x = group["coordinate"]
        d = x["radicand"]
        require(x["kind"] in ("sqrt", "rational_over_sqrt"), x)
        p = d if x["kind"] == "sqrt" else x["numerator"]
        counts[p, d] += group["multiplicity"]
    main = max(((2, 2), (5, 5)), key=counts.__getitem__)
    n = counts.pop(main)
    return main, n, tuple(sorted(counts.elements(), reverse=True))


@lru_cache(maxsize=256)
def polynomial(main, tail):
    def pair(x, y):
        return math.isqrt((x[0] * y[0])**2 // (x[1] * y[1]))

    def lower(x):
        return math.isqrt((x[0] * UNIT)**2 // x[1])

    a = pair(main, main)
    b = sum(pair(main, t) for t in tail)
    c = sum(pair(t, u) for t, u in itertools.combinations(tail, 2))
    return a, b, c, lower(main), sum(map(lower, tail))


def frontier():
    """Check each archived row, encoding it in one byte. Also store the preceding plateau's right endpoint per block."""
    entry = ws.catalog()["entries"][FRONT]
    require(entry["storage"] == "gzip", "The table must be read directly from gzip-compressed JSONL")
    summary = json.loads(ws.read_text(FRONT.rsplit("/", 1)[0] + "/summary.json", archived=True))
    digest = hashlib.sha256()
    codes, recipes, starts, packed = {}, [], [], bytearray()
    hist = Counter()
    previous = upper = 0
    with ws.open_input(FRONT, "rb", archived=True) as handle:
        for i, line in enumerate(handle):
            digest.update(line)
            row = json.loads(line)
            main, n, tail = split_construction(row["construction"])
            a, b, c, real, rest = polynomial(main, tail)
            value = a * n * (n - 1) // 2 + b * n + c
            require(row["range_start"] == previous + 1 and previous < LIMIT, i + 1)
            require(value == row["candidate_score"] and value > previous, i + 1)
            require(row["range_end"] == min(LIMIT, value), (i + 1, row["range_end"], value))
            # Fixed-point intervals verify strict increase of candidate sums without floating-point arithmetic.
            lo = real * n + rest
            require(lo > upper, ("Candidate sum intervals for adjacent plateaus overlap", i + 1))
            upper = lo + n + len(tail)
            whole, _, frac = row["cost_decimal"].partition(".")
            quoted = int(whole) * UNIT + int(frac[:24].ljust(24, "0"))
            require(lo <= quoted <= upper, ("Candidate sum differs from the archived value", i + 1))

            # Given the previous right endpoint, a small integer suffices to recover the main term's multiplicity.
            if i % STRIDE == 0:
                starts.append(previous)
            offset = n - math.isqrt(2 * previous // a)
            key = main, tail, offset
            if key not in codes:
                codes[key] = len(recipes)
                recipes.append([a, b, c, offset, main, tail])
            packed.append(codes[key])
            hist[main, tail] += 1
            previous = value
            if (i + 1) % 1000000 == 0:
                print(f"Checked {i+1:,} plateaus in the archived table", flush=True)
    require(previous >= LIMIT and len(packed) == summary["frontier_platform_count"], "Archived table coverage mismatch")
    require(digest.hexdigest() == entry["sha256"] == summary["jsonl_sha256"], "Original table checksum mismatch")
    require(len(hist) == 46, ("Update the classification of representative solutions", len(hist)))
    block = gzip.compress(packed, compresslevel=6, mtime=0)
    print(f"The archived table has {len(packed):,} plateaus, {len(hist)} construction types, {len(recipes)} encodings and {len(block):,} compressed bytes")
    return dict(stride=STRIDE, limit=LIMIT, starts=starts, recipes=recipes,
                count=len(packed), source=entry["sha256"],
                stream=base64.b64encode(block).decode("ascii"))


H = UNIT


def scale(t):
    p, d = t
    return isqrt((p*H)**2//d)


def stream(index, limit):
    f = FAMILIES[index]
    unit = scale(f.main)
    c = sum(map(scale, f.tail))
    n = 0
    while True:
        m = f.a*n*(n-1)//2 + f.b*n + f.c
        lo = n*unit+c
        yield lo, lo+n+len(f.tail), index, n, m
        if m >= limit or not unit:
            break
        n += 1


def records(limit):
    """Merge families in increasing order of T(x). For overlapping intervals, verify exact equality and keep a maximum-Φ representative."""
    winner = best = 0
    edge = 0
    for x in merge(*(stream(i, limit) for i in range(len(FAMILIES)))):
        if edge and x[0] <= edge:
            if FAMILIES[x[2]].cost(x[3]) != FAMILIES[winner[2]].cost(winner[3]):
                raise ValueError("Adjacent candidate sum intervals overlap. Increase H and try again.")
            edge = max(edge,x[1])
            if x[4] > winner[4]:
                winner = x
            continue
        if winner and winner[4] > best:
            yield winner
            best = winner[4]
            if best >= limit:
                return
        winner, edge = x, x[1]
    if winner and winner[4] > best:
        yield winner


def historical(idx):
    entries = []
    for a,b,c,off,x,tail in idx['recipes']:
        f = Family.make(tuple(x), tuple(map(tuple, tail)))
        if (a,b,c) != (f.a,f.b,f.c):
            raise ArithmeticError("Incorrect formula for Φ in the archived table")
        entries.append((a,b,c,off,FAMILIES.index(f),scale(f.main),sum(map(scale,f.tail)),len(f.tail)))
    data = gzip.decompress(base64.b64decode(idx['stream'],validate=True))
    if len(data) != idx['count']:
        raise ValueError("Incorrect archived index length")
    prev = last = 0
    for i,v in enumerate(data):
        if i % idx['stride'] == 0 and prev != idx['starts'][i//idx['stride']]:
            raise ValueError("Incorrect starting point in the archived index")
        a,b,c,off,j,u,z,k = entries[v]
        n = isqrt(2*prev//a) + off
        lo = n*u+z
        m = a*n*(n-1)//2+b*n+c
        if m <= prev or lo <= last:
            raise ValueError("Plateau right endpoints and candidate sums must both increase strictly in the archived table")
        prev, last = m, lo+n+k
        yield lo,last,j,n,m


def crosscheck(idx):
    limit = idx["limit"]
    old = iter(historical(idx))
    r = next(old)
    n_old = 1
    changes, forms, size, starts, mixed, single = Counter(), Counter(), Counter(), {}, Counter(), Counter()
    new_end = last = 0
    first, closest, second, prev = {}, None, None, None
    checkpoints = (100,1000,10**4,10**6,10**8,10**9,10**10,10**11,10**12)
    count, stage = 0, 0
    for lo,hi,i,n,m in records(limit):
        new_end = min(m,limit)
        if new_end <= last:
            raise ArithmeticError("The new plateau right endpoints do not increase strictly")
        count += 1
        forms[i] += 1
        first.setdefault(i+1, (last+1, m, n))
        if prev is not None:
            diff = (lo-prev[1], hi-prev[0], prev[2], m)
            if closest is None or diff[0] < closest[0]:
                second, closest = closest, diff
            elif second is None or diff[0] < second[0]:
                second = diff
        prev = lo,hi,m
        if i+1 in (4,5,6,7,30,31,32,33,52):
            mixed[i+1]+=1
            single[i+1]+=new_end-last
        while last < new_end:
            if last >= r[4]:
                r = next(old)
                n_old += 1
            k = min(r[4],new_end)
            if hi < r[0]:
                changes[i+1] += k-last
                size[(i+1,k-last)] += 1
                starts.setdefault(i+1,(last+1,k,n,r[2]+1,r[3]))
            elif lo > r[1] or ((i,n)!=(r[2],r[3]) and
                            compare(FAMILIES[i].cost(n), FAMILIES[r[2]].cost(r[3]))):
                raise ArithmeticError(("Unexpected comparison between the general formula and the archived candidate sum",last+1,i,n,r))
            last = k
        while stage < len(checkpoints) and new_end >= checkpoints[stage]:
            print(checkpoints[stage], count, n_old, sum(changes.values()),flush=True)
            stage += 1
    if new_end != limit or n_old != idx["count"] or next(old,None) is not None:
        raise ArithmeticError("The comparison did not cover the entire table")
    print('Plateaus from the general formula', count, 'targets with a minimum sum below the archived candidate sum',sum(changes.values()), 'counts by construction family', sorted(changes.items()))
    print('First improved interval and new and old construction parameters by family',starts,'counts by family and interval length',size)
    print('Mixed radicals, total plateaus and targets followed by counts by family',sum(mixed.values()),sum(single.values()),mixed,single)
    print('Plateau counts by family',sorted((k+1,v) for k,v in forms.items()))
    print('First plateau of each family (L,R,multiplicity of the main term)',sorted(first.items()))
    require(closest[1] < second[0], "Increase precision to distinguish gaps between minimum sums on adjacent plateaus")
    print("For the smallest gap in g between adjacent plateaus, divide the first two values by", H, "to obtain the lower and upper bounds. The last two values are the right endpoints", closest)
    require(count == 5258430 and changes == {47:83, 48:73, 49:60, 50:83, 51:75, 52:766, 53:1},
            "Check the new constructions or the range of minimum sums")
    require(sum(mixed.values()) == 111389 and sum(single.values()) == 112954,
            "Check the plateau statistics for minimum sums with mixed radicals")
    return count,changes,mixed,single


def main():
    print("Check the archived table row by row, then compare candidate sums with g(M). The progress columns give the target limit, new and archived plateau counts, and the number of targets with a smaller sum.", flush=True)
    crosscheck(frontier())


if __name__ == "__main__":
    main()
