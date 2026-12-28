"""Maximum at a fixed normalized sum. Run python -B query_catalogue.py --help."""

import argparse
import json
from fractions import Fraction as F
from functools import lru_cache
from math import isqrt

if __package__:
    from .residue_profiles import TABLE
else:
    from residue_profiles import TABLE


def rational(value):
    if isinstance(value, (float, bool)):
        raise TypeError("Use an integer, Fraction or rational string to avoid floating-point rounding.")
    return F(value)


def root_floor(r):
    """Exact floor of the nonnegative square root of a Fraction."""
    return isqrt(r.numerator // r.denominator)


def sharp_stable(c, k):
    """ck >= L = 6 - 2 sqrt(2)."""
    x = 6-c*k
    return k >= 5 and (x <= 0 or x*x <= 8)


def refined_stable(c, k):
    """c(k + (113-44 sqrt(2))/14) >= L in the small-shift range."""
    if c > F(1, 65):
        return False
    x = 84 - c*(14*k+113)
    return x <= 0 or x*x <= 2*(28-44*c)**2


def two_value_strip(c, k):
    return c <= F(1, 65) and 100*c*k >= 307 and 7*c*k <= 24


def line_price(c, k):
    """Rational pair A,B with sqrt(A)+sqrt(B) = k+L_k for k >= 12."""
    b = F(k-5, 2*k)
    a = k + c*k/3 + F(20, 9*k) - b
    return a*a, 3*b*b


def on_line(c, k, S):
    """Test S <= k+L_k by squaring only a positive difference."""
    if k < 12:
        return False
    b = F(k-5, 2*k)
    r = S-k-c*k/3-F(20, 9*k)+b
    return r <= 0 or r*r <= 3*b*b


def reciprocal_region(c, k):
    """Whole rows needing only the stable choices and the reciprocal pair."""
    return ((c >= F(1, 20) and k >= 35)
            or (c >= F(1, 33) and k >= 68) or two_value_strip(c, k)
            or (c < F(1, 8) and on_line(c, k, F(k+1))))


LARGE_ROW = 300
INTEGER_ROWS = (2, 3, 5, 6, 7)


def continued(c, k):
    """The ordinary gap test in ../closure.md, equation (1)."""
    return c <= F(1, 10**42) and 10**42 * (k+2)**8 * c.numerator <= c.denominator


def triangular(k):
    return k*(k-1)//2


def baseline(d, p):
    n, r = divmod(p, d)
    return d*triangular(n) + r*n


def main_index(M, d):
    """Least p with H_d(p) >= M."""
    n = (1 + isqrt(1 + 8*(M//d)))//2
    return d*n + (M - d*triangular(n) + n-1)//n


def transfer(c, M):
    """The two explicit row-2 tests in transfer.md, Sections 2 and 4."""
    p = main_index(M, 2)
    ell = 1 + isqrt((p-1)**2 - 4*M)
    ell -= (ell-p) % 2
    n = (p-ell)//2
    j = n*(n+ell-1)-M
    if not (n >= 128 and 1 <= ell and 4*ell*ell <= n and 0 <= j < ell
            and (n >= 400 or j == 0) and c*(5*n+1) <= 1):
        return False
    m = isqrt(p*p//2)
    return (10*m+4)**2 <= 50*p*p <= (10*m+9)**2


def finite_lattice(c, M, k):
    """Sufficient test in finite-reduction.md, including the direct row bound."""
    if k < 50 or 4*c*k > 1 or M < triangular(k)+3:
        return False
    indices = [(d, main_index(M, d)) for d in INTEGER_ROWS]
    if any(M - baseline(d, p-1) <= 3 for d, p in indices):
        return False
    y2 = min([F((k+1)**2)] + [(d-c)*p*p / ((1-c)*d*d) for d, p in indices])
    D = y2-2*M
    if (D+F(151, 10))**2 >= 8*y2 or 16*c*c*y2 > 1:
        return False
    if 10000*c*c*y2 <= 1:
        return True
    # In Section 4 we may omit all deletions if (5) suffices by itself.
    # Here e_* < 0.4, so mE <= 0.95 gives mE + E^2/4 < 1.
    for d, p in indices:
        if p*p > d*y2:
            continue
        a = (d-1)*c/(d*(1-c))
        L = 1+2*d*(d-1)
        K2 = sum(F(i*i, i*i % d) for i in range(1, d))
        if (a*d*D)**2*K2 > (F(19, 10)*(1-a*L))**2:
            return False
    return True


def group(*blocks):
    """A coordinate is represented by its rational square, with multiplicity."""
    counts = {}
    for square, n in blocks:
        if square <= 0 or not isinstance(n, int) or n < 0:
            raise ValueError("Squares must be positive and multiplicities must be nonnegative integers.")
        if n:
            counts[square] = counts.get(square, 0) + n
    return tuple(sorted(counts.items(), reverse=True))


def cost_squares(vector):
    """Combine like radicals, returning A,B for the exact cost sqrt(A)+sqrt(B)."""
    terms = {}
    for square, n in vector:
        for base in terms:
            ratio = F(square) / base
            z = isqrt(ratio.numerator * ratio.denominator)
            if z * z == ratio.numerator * ratio.denominator:
                terms[base] += n * F(z, ratio.denominator)
                break
        else:
            terms[square] = F(n)
    if len(terms) > 2:
        raise ValueError("Expected at most two radical classes.")
    values = [s * h * h for s, h in terms.items()]
    return tuple(values + [F(0)] * (2 - len(values)))


def fits(vector, S):
    a, b = cost_squares(vector)
    gap = S * S - a - b
    return S >= 0 and gap >= 0 and gap * gap >= 4 * a * b


def pair_score(c, product_square):
    p, q = c.numerator, c.denominator
    return (p + root_floor((q - p) ** 2 * product_square)) // q


def contributions(c, vector):
    for i, (a, m) in enumerate(vector):
        for j in range(i, len(vector)):
            b, n = vector[j]
            count = m * n if i != j else n * (n - 1) // 2
            if count:
                value = pair_score(c, a * b)
                yield {"groups": [i + 1, j + 1], "pairs": count,
                       "each": value, "subtotal": count * value}


def score(c, vector):
    return sum(row["subtotal"] for row in contributions(c, vector))


def stable_candidates(a, k, S):
    # The four positive jump witnesses. A tail can be padded only when k >= A.
    yield "all ones", group((F(1), k))
    for label, A, blocks in (
        ("first jump, two terms", 2, [(a[2], 2)]),
        ("first jump, three terms", 5, [(a[5], 2), (a[3]**2 / a[5], 1)]),
        ("second jump, three terms", 4, [(a[2], 2), (a[3]**2 / a[2], 1)]),
        ("second jump, four terms", 8, [(a[5], 4)]),
    ):
        if k >= A:
            vector = group((F(1), k - A), *blocks)
            if fits(vector, S):
                yield label, vector


def continuation_213(a):
    """The three tight group products are a3, a5 and a7."""
    p, q, r = a[3], a[5], a[7]
    return group((p*q/r, 7), (p*r/q, 4), (q*r/p, 1))


def fixed_tails(a):
    """The 28 fixed tails in Section 1, in their printed order."""
    for count in (3, 4, 5, 6):
        yield 2, group((a[5], count), (a[2]**2 / a[5], int(count < 5)))
    for d, short, double in (
        (3, (2, 3, 4), ()),
        (4, (2, 4), (3, 5)),
        (5, (2, 3, 4, 5), (4, 5, 7)),
        (6, (), (3, 4, 5, 6, 7)),
    ):
        h2 = a[d-1]**2 / a[d]
        for m, options in ((1, short), (2, double)):
            for count in options:
                yield d, group((1/h2, m), (h2, count))
        if d == 3:
            yield d, group((a[2]/a[3], 1), (a[3]/a[2], 2), (a[2]*a[3], 1))
        if d == 5:
            for count in (3, 4):
                for extra in (0, 1):
                    yield d, group((a[2], count), (a[2]**2/a[5], extra))


def pad_tail(square, tail, S):
    # Upper bound from rounding down every contribution separately.
    n = root_floor(S*S / square) - sum(
        count * root_floor(t / square) for t, count in tail)
    while n >= 0:
        vector = group((square, n), *tail)
        if fits(vector, S):
            return vector
        n -= 1
    return None


def profile_vector(a, d, digits, M, S):
    """Smallest feasible ell maximizes the progression quadratic.

    Its vertex d/2-p is at most half a progression step from zero.
    The cost decreases by exactly (d-1) delta / Q per progression step.
    """
    labels = tuple(map(int, digits))
    p = sum(labels)
    if p > M:
        return None
    n, ell = divmod(M - p, d)
    cost_times_Q = n * a[d] + ell + sum(a[i] for i in labels)
    step = a[d] - d
    # ceil(x - sqrt(y)) = -floor((sqrt(v^2*y) - u) / v) for x=u/v.
    x = cost_times_Q / step
    floor_radical = root_floor(a[d] * (S * x.denominator / step)**2)
    jumps = max(0, -((floor_radical - x.numerator) // x.denominator))
    if jumps > n:
        return None
    n -= jumps
    ell += jumps * d
    return group((a[d], n), (1/a[d], ell),
                 *((a[i]**2 / a[d], 1) for i in labels))


def _fixed_candidates(a, S):
    for index, (d, tail) in enumerate(fixed_tails(a), 1):
        vector = pad_tail(a[d], tail, S)
        if vector is not None:
            yield f"fixed tail {index}, d={d}", vector


def catalogue(a, S):
    """Full reference list, also used by --all."""
    yield from _fixed_candidates(a, S)
    for d, strings in TABLE.items():
        M0 = root_floor((d * S)**2 / a[d])
        for digits in strings:
            for M in (M0, M0 + 1):
                vector = profile_vector(a, d, digits, M, S)
                if vector is not None:
                    yield f"integer template d={d}, labels {digits or 'none'}, M={M}", vector


# Rows N=0,...,10 of ../cert/integer-menu.md. Prefer the original TABLE
# order on ties, including the m=0 alternatives at N=d-1 and N=d+1.
_MENU = {
    6: ("2334 23", "223", "233", "234 23334", "2233", "23 2234 223334",
        "2334 22233", "223 22333 2223334", "22334 2233334", "222333", "22233334"),
    7: ("2444 24", "224", "333", "244 33335", "335 24444", "2244",
        "24 224444", "2444 22244", "224 33333 2224444", "22444 3333335", "2244444"),
}


def _menu_word(d, N, L, R):
    """Return the digits and number of main entries replaced."""
    if d == 5:
        if N == 0 and R:
            return "23", 1
        if N >= 5 and L == 3:
            return "23", 0
    if d in _MENU:
        if N <= 10:
            for digits in _MENU[d][N].split():
                p = sum(map(int, digits))
                m = (p-N+d-1)//d
                if m <= R and p-len(digits) <= L+m*(d-1):
                    return digits, m
        if N >= d+1 and L == d-2:
            return "22"+str(d-3), 0
        if N >= d-1 and L >= d-3:
            return "2"+str(d-3), 0
    return "", 0


def compact_catalogue(a, S):
    """One integer witness per (d,M), plus the unchanged fixed tails."""
    delta = a[2]-2
    if delta >= 2:  # Beyond the proven range of the ordinary label scores.
        yield from catalogue(a, S)
        return
    yield from _fixed_candidates(a, S)
    for d, strings in TABLE.items():
        M0 = root_floor((d*S)**2 / a[d])
        scaled = root_floor(a[d]*(S*delta.denominator)**2)
        choices = []
        for M in (M0, M0+1):
            # Cost times Q is M + delta*((d-1)*n + sum(i-1)).
            # Cap the slack at its value for X=M, where every word fits.
            slack = (scaled-M*delta.denominator)//delta.numerator
            if slack < 0:
                continue
            R, L = divmod(min(slack, (d-1)*M//d), d-1)
            N = M-d*R
            digits, m = _menu_word(d, N, L, R)
            labels = tuple(map(int, digits))
            ell = N+m*d-sum(labels)
            vector = group((a[d], R-m), (1/a[d], ell),
                           *((a[i]**2/a[d], 1) for i in labels))
            choices.append((strings.index(digits), M, digits, vector))
        for _, M, digits, vector in sorted(choices):
            yield f"integer template d={d}, labels {digits or 'none'}, M={M}", vector


def finite_window(a, k, S):
    """Exact tables in ../nearcritical/ and ../plusone/early-jumps.md."""
    y2 = (a[2] + 2) / 2
    h2 = (2*a[2] + 1) / 4
    rows = {
        2: [[(F(2), 1), (F(1, 2), 2)]],
        3: [[(a[2], 2), (1/a[2], 1)]],
        4: [[(F(3, 2), 2), (F(2, 3), 3)], [(a[3], 2), (1/a[3], 2)]],
        5: [[(a[2]**2/y2, 1), (y2, 2), (1/y2, 2)], [(a[2], 3), (1/a[2], 2)]],
        6: [[(a[2], 4), (1/a[2], 1)]],
        7: [[(a[3], 4), (1/a[3], 1)], [(a[3], 3), (a[2]**2/a[3], 2)],
            [(a[2], 4), (1/a[2], 3)], [(a[2], 5), (1/a[2], 1)]],
        8: [[(a[2], 5), (1/a[2], 2)], [(a[2]**2/h2, 2), (h2, 4), (1/h2, 1)]],
        11: [[(a[2], 7), (1/a[2], 2)]],
    }
    if k == 4:
        z = (a[2] + 1) / 2
        rows[k].extend([[(a[2]**2/z, 1), (z, 2), (1/z, 1)],
                        [(a[2], 2), (1/a[2], 3)], [(a[2], 3), (1/a[2], 1)]])
    if k == 6:
        z = (a[2] + 2) / 3
        rows[k].extend([[(a[2]**2/z, 1), (z, 3), (1/z, 2)],
                        [(a[3], 3), (1/a[3], 3)]])
    for index, blocks in enumerate(rows.get(k, []), 1):
        vector = group(*blocks)
        if fits(vector, S):
            yield f"small table k={k}, construction {index}", vector


@lru_cache(maxsize=128)
def ordinary_maximum(k, S):
    """Exact ordinary maximum at S in [k,k+1], taking the left limit at k+1.

    Only called for k>=12. At zero shift the integer rows attain their
    largest allowed index, and all nonbaseline prices avoid k+1.
    """
    if not (k >= 12 and k <= S <= k+1):
        raise ValueError("Unshifted comparison requires k≥12 and k≤S≤k+1.")
    a = {j: F(j) for j in range(1, 8)}
    best = triangular(k) + int(3*(S-k) >= 2) + int(6*(S-k) >= 5)
    for d in INTEGER_ROWS:
        p = root_floor(d*S*S)
        best = max(best, baseline(d, p) + int(d >= 6) + int(d >= 5 and p % d == 0))
    for d, tail in fixed_tails(a):
        if d == 4:
            continue
        v = pad_tail(a[d], tail, S)
        if v is not None:
            best = max(best, score(F(0), v))
    if k == 21 and 15*S*S >= 7168:
        best = max(best, 213)
    return best


def query(c, S, *, all_scores=False):
    """Return a JSON-compatible witness. Use strings or Fraction, never floats."""
    c, S = rational(c), rational(S)
    if not 0 < c < 1 or S < 0:
        raise ValueError("Use 0 < c < 1 and normalized sum S ≥ 0.")
    a = {j: (j - c)/(1 - c) for j in range(1, 8)}
    k = S.numerator // S.denominator
    stable = max(stable_candidates(a, k, S), key=lambda item: score(c, item[1]))
    options = [stable]
    if sharp_stable(c, k):
        status = "hand"
        proof = "k≥5 and ck≥6−2√2, see ../nearcritical/sharp-uniform-bound.md"
    elif refined_stable(c, k):
        status = "hand"
        proof = "refined stability bound at small shifts, see ../nearcritical/refined-bound.md"
    elif c >= F(1, 5) or k < 9:
        options.extend(finite_window(a, k, S))
        if k <= 4:
            status = "hand"
            proof = "normalized sum below 5, see ../nearcritical/small-budgets.md"
        elif (1+c)**2 >= 8*(1-c)**2:
            status = "hand"
            proof = "two-value formula for all sums, see ../nearcritical/all-budgets.md"
        elif k < 7:
            status = "finite_check"
            proof = "normalized sum below 7, see ../nearcritical/small-budgets.md"
        elif k <= 8:
            status = "finite_check"
            proof = "normalized sum in [7,9), see ../plusone/early-jumps.md"
        else:
            status = "finite_check"
            proof = "computer-assisted proof for c≥1/5, see ../nearcritical/finite-window.md"
    elif reciprocal_region(c, k) or (c < F(1, 8) and on_line(c, k, S)):
        status = "hand"
        if c >= F(1, 20) and k >= 35:
            proof = "classification from row 35 for c≥1/20, see ../nearcritical/upper20.md"
        elif c >= F(1, 33) and k >= 68:
            proof = "classification from row 68 for c≥1/33, see ../nearcritical/upper33.md"
        elif two_value_strip(c, k):
            proof = "stable and reciprocal constructions, see ../last-strip.md"
        else:
            proof = "sum below the moving boundary, see ../nearcritical/line-ties.md"
        if all_scores:
            options.extend(catalogue(a, S))
        else:
            m0 = root_floor((2*S)**2/a[2])
            for m in (m0, m0+1):
                v = profile_vector(a, 2, "", m, S)
                if v is not None:
                    options.append((f"integer template d=2, labels none, M={m}", v))
    else:
        options.extend(catalogue(a, S) if all_scores else compact_catalogue(a, S))
        if k == 21:
            v213 = continuation_213(a)
            if fits(v213, S):
                options.append(("three products a₃, a₅, a₇", v213))
        if k <= 11:
            status = "finite_check"
            proof = "thresholds in rows 9 to 11, see ../plusone/ninth-row.md"
        elif c >= F(1, 8):
            status = "finite_check"
            proof = "all rows for c≥1/8, see ../nearcritical/moderate-shifts.md"
        elif c >= F(1, 20):
            status = "finite_check"
            proof = "classification for 1/20≤c<1/8, see ../nearcritical/thirteen.md"
        elif k >= LARGE_ROW:
            status = "finite_check"
            proof = "uniform theorem from row 300, see ../three-hundred.md"
        else:
            status = "finite_check"
            proof = "all shifts, see ../all-targets.md and edge-graphs.md"

    # Recheck costs and count actual pair scores, including at small budgets.
    totals = []
    for label, vector in options:
        if not fits(vector, S):
            raise ArithmeticError(f"Sum check failed for {label}")
        totals.append(score(c, vector))
    best = max(range(len(totals)), key=totals.__getitem__)
    label, vector = options[best]
    if status == "finite_check" and k >= 12 and totals[best] == (S*(S-1))//2:
        status = "hand"
        proof = "integer upper bound in the sampling inequality attained, see ../finite-method.md"
    result = {
        "c": str(c), "S": str(S), "k": k, "status": status, "proof": proof,
        "score": totals[best], "above_Ck": totals[best] - k*(k-1)//2,
        "family": label, "count_checked": len(options),
        "coordinates": [{"square": str(x), "count": n} for x, n in vector],
        "cost_squares": [str(x) for x in cost_squares(vector)],
        "contributions": list(contributions(c, vector)),
    }
    if all_scores:
        result["candidates"] = [{"family": name, "score": total}
                                for (name, _), total in zip(options, totals)]
    return result


def radical(value):
    square = F(value)
    z = isqrt(square.numerator * square.denominator)
    if z*z == square.numerator * square.denominator:
        return str(F(z, square.denominator))
    return f"√({square})"


def explain(result):
    title = {"hand": "Maximum (analytic proof)", "finite_check": "Maximum (computer-assisted proof)"}[result["status"]]
    print(f"{title}  {result['score']}  (gain over C(k) = {result['above_Ck']})")
    print(result["proof"])
    print(f"c={result['c']}, normalized sum bound S={result['S']}, k={result['k']}")
    print(f"Construction {result['family']}, feasible candidates checked = {result['count_checked']}")
    terms = [radical(s) for s in result["cost_squares"] if s != "0"]
    print(f"Actual sum {' + '.join(terms) or '0'} ≤ {result['S']}")
    for i, item in enumerate(result["coordinates"], 1):
        print(f"  Group {i}, {item['count']} copies of {radical(item['square'])}")
    for item in result["contributions"]:
        i, j = item["groups"]
        print(f"  Groups {i} and {j}, {item['pairs']} pairs × {item['each']} = {item['subtotal']}")
    if "candidates" in result:
        print("Scores of feasible candidates")
        for row in result["candidates"]:
            print(f"  {row['score']}  {row['family']}")


def self_test():
    from itertools import combinations_with_replacement
    for c, S, status, value in [
        ("1/2", "29/10", "hand", 2),
        ("1/2", "49/10", "hand", 7),
        ("1/5", "37/10", "hand", 4),
        ("1/65", "4.912", "hand", 8),
        ("1/65", "5.6678921", "finite_check", 11),
        ("1/65", "6.9417217", "finite_check", 17),
        ("1/5", "5.832", "finite_check", 11),
        ("1/5", "35/6", "finite_check", 12),
        ("1/5", "53/6", "finite_check", 30),
        ("1/5", "71/6", "finite_check", 56),
        ("1/65", "7.8", "finite_check", 24),
        ("1/65", "7.81", "finite_check", 25),
        ("1/65", "8.97217", "finite_check", 30),
        ("1/65", "8.97218", "finite_check", 31),
        ("1/20", "14.92602", "finite_check", 92),
        ("1/20", "14.92605", "finite_check", 93),
        ("1/20", "16.99453", "finite_check", 124),
        ("1/20", "16.99456", "finite_check", 126),
        ("1/65", "21.94122", "finite_check", 211),
        ("1/65", "202.9989620", "hand", 20303),
        ("1/65", "202.9989621", "hand", 20304),
        ("1/65", "203.99", "hand", 203*202//2 + 2),
        ("1/55", "55", "hand", 55*54//2),
        ("1/55", "55.999", "finite_check", 1488),
        ("1/65", "300.99", "hand", 300*299//2 + 2),
        ("1/70", "240", "hand", 240*239//2),
        ("1/100", "0", "hand", 0),
        (F(1, 10**49), 10**49, "hand", 10**49*(10**49-1)//2),
        (F(32, 10**50), 10**49, "hand", 10**49*(10**49-1)//2),
    ]:
        item = query(c, S)
        assert (item["status"], item["score"]) == (status, value), (c, S, item)
        assert sum(x["subtotal"] for x in item["contributions"]) == value
        vector = tuple((F(x["square"]), x["count"]) for x in item["coordinates"])
        assert fits(vector, F(S)) and score(F(c), vector) == value
    # Every tested fixed tail must retain its complete ordinary score pattern.
    def patterns(c):
        a = {j: (j-c)/(1-c) for j in range(1, 8)}
        for d, tail in fixed_tails(a):
            xs = [x for x, n in tail for _ in range(n)]
            yield (d, tuple(pair_score(c, x*a[d]) for x in xs),
                   tuple(pair_score(c, x*y) for i, x in enumerate(xs) for y in xs[:i]))
    plain = list(patterns(F(0)))
    assert len(plain) == 28 and sum(map(len, TABLE.values())) == 38
    # Group order may change in general. Here it is fixed in the small-c regime.
    assert plain == list(patterns(F(1, 1000))) == list(patterns(F(1, 10**30)))
    # Both integer rows fit for every main value, including all 38 words.
    fast = query("1/55", "55.999")
    full = query("1/55", "55.999", all_scores=True)
    assert (fast["count_checked"], len(full["candidates"])) == (39, 105)
    assert fast["score"] == full["score"] == 1488
    assert fast["coordinates"] == full["coordinates"]
    # Independently enumerate every admissible multiplicity for small budgets.
    for c in (F(1, 10), F(1, 10**20)):
        a = {j: (j-c)/(1-c) for j in range(1, 8)}
        for S in (F(11, 3), F(283, 10), F(129, 2)):
            full = list(catalogue(a, S))
            fast = list(compact_catalogue(a, S))
            assert len(fast) <= 38 and len(full) <= 104 and set(fast) <= set(full)
            assert max(fast, key=lambda x: score(c, x[1])) == max(
                full, key=lambda x: score(c, x[1]))
            for d, strings in TABLE.items():
                for i, j in combinations_with_replacement(range(1, d+1), 2):
                    assert pair_score(c, (a[i]*a[j]/a[d])**2) >= i*j//d
                floor_x = root_floor((d*S)**2/a[d])
                for digits in strings:
                    labels = tuple(map(int, digits))
                    for M in (floor_x, floor_x+1):
                        got = profile_vector(a, d, digits, M, S)
                        possible = []
                        for n in range((M-sum(labels))//d+1):
                            ell = M-sum(labels)-d*n
                            price = n*a[d]+ell+sum(a[i] for i in labels)
                            if price**2 <= a[d]*S**2:
                                internal = sum(pair_score(c, (a[i]*a[j]/a[d])**2)
                                               for h, i in enumerate(labels) for j in labels[:h])
                                possible.append(d*n*(n-1)//2+n*(ell+sum(labels))+internal)
                        assert (got is None) == (not possible)
                        if got is not None:
                            assert fits(got, S) and score(c, got) == max(possible)
    # Straddle the budget of a known near-boundary improvement by 10^-55.
    c, n, ell = F(1, 10**12), 2242640239149, 1386
    a2, scale = (2-c)/(1-c), 10**55
    lo = F(root_floor((n*a2+ell)**2 * scale**2 / a2), scale)
    assert query(c, lo)["above_Ck"] == 2
    got = query(c, lo + F(1, scale), all_scores=True)
    assert got["above_Ck"] == 288 and got["count_checked"] <= 105
    fast = query(c, lo + F(1, scale))
    assert fast["count_checked"] <= 3
    assert all(fast[key] == got[key] for key in ("score", "coordinates"))
    assert [row["count"] for row in got["coordinates"]] == [n, ell]
    assert got["status"] == fast["status"] == "hand"
    print("Verified small exceptions, pair scores, 28 fixed tails, 38 integer templates, the comparisons with 39 and 105 terms and large boundary cases.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("c", nargs="?", help="shift as a fraction or finite decimal")
    parser.add_argument("S", nargs="?", help="normalized sum as a fraction or finite decimal")
    parser.add_argument("--all", action="store_true", help="list scores of all feasible candidates")
    parser.add_argument("--json", action="store_true", help="print exact results as JSON")
    parser.add_argument("--self-test", action="store_true", help="run the in-memory checks")
    args = parser.parse_args()
    if args.self_test:
        if not __debug__:
            parser.error("Run the checks with assertions enabled.")
        self_test()
        return
    if args.c is None or args.S is None:
        parser.error("Provide c and normalized sum S.")
    try:
        result = query(args.c, args.S, all_scores=args.all)
    except (ValueError, ZeroDivisionError) as error:
        parser.error(f"Invalid input. {error}")
    if args.json:
        print(json.dumps(result, ensure_ascii=False, indent=2))
    else:
        explain(result)


if __name__ == "__main__":
    main()
