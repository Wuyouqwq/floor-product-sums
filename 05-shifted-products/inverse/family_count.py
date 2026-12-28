"""Exact R_2(c) for rational 0 < c < 1. See closure.md and sharp/count-below.md."""

import argparse
from fractions import Fraction as F

from inverse import compare, rational
from sharp.count_below import offers, terms


def prices(left, right):
    """Compare the two price formulas from the certificate without rounding."""
    x, y = terms(*left), terms(*right)

    def pair(expr, c):
        # The price is sqrt(L/D) + sqrt(R/D), with polynomials in c.
        def evaluate(poly):
            value = F(0)
            for a in reversed(poly):
                value = value*c + a
            return value

        L, D, R = map(evaluate, expr)
        return L/D, R/D

    return lambda c: compare(pair(x, c), pair(y, c))


def at(target, left, right):
    # Row 1 uses the certificate's names P (ones), a, b, T, V.
    rows = {x[2] if x[0] == 1 else x[0]: x for x in offers(target)}
    return prices(rows[left], rows[right])


# Each switch t has L < 10^12 t < L+1. Columns are L, count immediately
# after t, and a function with the sign of c-t inside this tiny interval.
# The isolating intervals matter because the comparisons are local.
SCALE = 10**12
SWITCHES = (
    (3463989, 35, at(211470054, 6, 2)),
    (75338468, 34, at(335885, 7, 2)),
    (91959111, 33, at(1483630, 7, 2)),
    (99187561, 32, at(3446640, 7, 2)),
    (141821939, 31, at(2088035, 5, 'P')),
    (160582719, 30, at(1009023, 7, 'P')),
    (409364062, 29, at(19325, 3, 'P')),
    (430521558, 28, at(193171, 7, 'P')),
    (431133949, 27, at(193170, 7, 'P')),
    (434222219, 26, at(193167, 7, 'P')),
    (1016377889, 25, at(33708, 6, 2)),
    (2358034038, 24, at(7400, 6, 'P')),
    (2449085218, 23, at(15764, 6, 2)),
    (2750303122, 24, prices((1, 8, 'V', 0), (1, 8, 'b', 0))),  # c_B
    (2979346586, 23, at(7397, 2, 'P')),
    (4257446657, 24, at(8650, 3, 2)),
    (4669804511, 23, at(1899, 6, 2)),
    (4817206613, 22, at(1897, 6, 2)),
    (5321039681, 21, at(1896, 6, 2)),
    (5629166420, 20, at(8650, 2, 'P')),
    (7839481219, 19, at(534, 6, 2)),
    (8804653703, 18, at(4101, 5, 'P')),
    (10096269261, 17, prices((1, 5, 'T', 0), (1, 5, 'a', 0))),  # c_A
    (10813902528, 16, at(785, 6, 'P')),
    (12479450317, 15, at(213, 0, 2)),
    (12800830528, 14, at(632, 5, 2)),
    (15322933315, 13, at(157, 5, 'P')),
    (21440504486, 12, at(212, 4, 'b')),
    (22367158817, 11, at(381, 2, 'P')),
    (30303030303, 10, lambda c: 33*c - 1),
    (30761837901, 9, lambda c: 1025 - (33 - 32*c)**2),  # c_2
    # At 93 compare W to eight Q_2 and five reciprocals (score 96).
    (62004701412, 8, prices((3, 25, 'B3', 0), (2, 21, 'I', 13))),
    (68578126597, 7, prices((4, 19, 'B2', 0), (1, 9, 'a', 0))),  # c_U
    (75049408851, 6, lambda c: 40 - (7 - 9*c)**2),
    (76923076923, 5, lambda c: 13*c - 1),
    (333333333333, 4, lambda c: 3*c - 1),
    (477592250072, 3, lambda c: (1+c)**2 - 8*(1-c)**2),
)


def family_count(c):
    """Return the minimum family count. Supply a Fraction or exact text."""
    c = rational(c)
    if not 0 < c < 1:
        raise ValueError("Expected 0 < c < 1.")
    scaled = c*SCALE
    before = 36
    for lower, after, side in SWITCHES:
        if scaled <= lower:
            return before
        if scaled < lower+1:
            sign = side(c)
            if sign == 0:
                return min(before, after)
            return before if sign < 0 else after
        before = after
    return before


def self_check():
    """Check all isolating intervals and both sides of every switch."""
    expected = [*range(35, 22, -1), 24, 23, 24, *range(23, 2, -1)]
    previous, before = 0, 36
    for (lower, after, side), n in zip(SWITCHES, expected, strict=True):
        # Strictly inside, so both queries exercise the exact comparison.
        lo = F(10000*lower+1, 10000*SCALE)
        hi = F(10000*lower+9999, 10000*SCALE)
        if not (previous < lo < hi < 1 and side(lo) < 0 < side(hi) and after == n):
            raise ArithmeticError(f"Invalid switch at {lo} .. {hi}")
        if (family_count(lo), family_count(hi)) != (before, after):
            raise ArithmeticError(f"Incorrect counts at {lo} .. {hi}")
        previous, before = hi, after
    for c, n in [('1e-100', 36), ('1/12500', 34), ('1/80', 15), ('1/65', 13),
                 ('1/33', 10), ('1/13', 5), ('1/3', 4), ('0.99', 3)]:
        if family_count(c) != n:
            raise ArithmeticError(f"Incorrect R_2({c})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("c", nargs="*", help="exact shifts, e.g. 1/65 0.125 3.46e-6")
    parser.add_argument("--self-check", action="store_true", help="check all 37 switches")
    args = parser.parse_args()
    if args.self_check:
        self_check()
        print("Verified 37 changes (35 drops, 2 rises) and rational endpoints.")
    elif not args.c:
        parser.error("Supply a shift or --self-check.")
    for c in args.c:
        try:
            print(f"R_2({c}) = {family_count(c)}")
        except (ValueError, ZeroDivisionError) as exc:
            parser.error(f"{c}: {exc}")


if __name__ == "__main__":
    main()
