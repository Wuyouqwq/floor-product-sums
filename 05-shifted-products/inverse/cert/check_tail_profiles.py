"""Independent integer check for the first two jumps of the shifted floor.

Run with Python 3. No dependencies. Costs and shifts are rational bounds.
For each irreducible tail this lists the only possible (b, g), with g in
lower triangular order 21, 31, 32, 41, 42, 43, ... . A listed possibility
still requires a separate existence and minimum-cost argument.
"""

from itertools import product


def vectors(h):
    # Delete vertices with sum_j g_ij <= C(b_i). We then have
    # 2h <= 2K < 1 + sum b_i(3-b_i). Set m=max b, s=n1+n2.
    # In the union of classes 1,2 take the least e=t, at b=p.
    # Select p positive gain units from neighbors, allowing
    # repetition (J is their support). If a neighbors are in the union,
    # 1 > E >= (s-a)t + (p - t sum_J b_j)/(p+t).
    # Thus t>0, ps<1+p max(m,4), s<=max(m,4). Then m>=5 is impossible.
    # The same argument for class 3 alone, selecting three units, gives
    # n3<=6. Also n0 < (1-u)(m+u)<=m where m+u is the largest coordinate.
    for n1, n2, n3, n4 in product(range(5), range(5), range(7), range(2)):
        if n1+n2 > 4 or 2*h >= 1 + 2*(n1+n2) - 4*n4:
            continue
        b = (1,)*n1 + (2,)*n2 + (3,)*n3 + (4,)*n4
        for n0 in range(max(b)):
            yield (0,)*n0 + b


def check(h, cost_num, cost_den, shift_num, shift_den, D=256):
    # Seek K>=h, E<cost_num/cost_den, delta>=shift_num/shift_den.
    budget = (D*cost_num-1)//cost_den
    cases, nodes, left = 0, 0, set()
    for b in vectors(h):
        cases += 1
        n = len(b)
        I = range(n)
        # end[i] is the exclusive upper index of the class containing i.
        end = [b.index(x) + b.count(x) for x in b]
        loss = [x*(x-1)//2 for x in b]
        target = h + sum(loss)
        # If x>y, the increase of the product is <x since e_i+e_j<1.
        # If x=y, it is <x+1/4. The last column bounds the integer gain.
        pairs = [(i, j, x*y, x-(x!=y))
                 for i, x in enumerate(b) for j, y in enumerate(b[:i])]

        def visit(lo, hi):
            nonlocal nodes
            nodes += 1
            # Intervals for q_i=floor(D e_i), sorted within each class.
            for i in range(1, n):
                if b[i-1] == b[i]:
                    lo[i] = max(lo[i], lo[i-1])
            free = budget - sum(lo)
            if free < 0:
                return
            for i in reversed(I):
                if i+1 == end[i]:
                    room = free
                else:
                    hi[i] = min(hi[i], hi[i+1])
                room += lo[i]
                hi[i] = min(hi[i], room//(end[i]-i))
                if hi[i] < lo[i]:
                    return

            # D*y_i < Y_i. A positive score k entails
            # y_i*y_j >= k + (k-1)*shift_num/shift_den.
            Y = [D*b[i]+hi[i]+1 for i in I]
            gains, degree = [], [0]*n
            for i, j, base, cap in pairs:
                num = shift_den*Y[i]*Y[j] + shift_num*D*D
                score = (num-1)//((shift_den+shift_num)*D*D)
                g = min(cap, score-base)
                gains.append(g)
                degree[i] += g
                degree[j] += g
            spare = sum(gains)-target
            extra = [degree[i]-loss[i]-1 for i in I]
            if spare < 0 or min(extra) < 0:
                return

            # If spare=0 all edge upper bounds must be attained.
            if spare == 0:
                profile = (b, tuple(gains))
                if profile in allowed[h]:
                    left.add(profile)
                    return

            # For each center y_i=x use the forced positive incident gains.
            # Their neighbors satisfy y_j >= (b_i*b_j + forced)/x.
            # Other later vertices of the same class satisfy y_j>=x.
            # All remaining y_j>=b_j, so E-1 >= r*x + p/x - s.
            r = [end[i]-i for i in I]
            s = [1+r[i]*b[i] for i in I]
            p = [0]*n
            for (i,j,base,_), upper in zip(pairs, gains):
                forced = upper - min(spare, extra[i], extra[j])
                if forced <= 0:
                    continue
                if b[i] == b[j]:
                    r[j] -= 1
                    s[j] -= b[i]
                s[i] += b[j]
                s[j] += b[i]
                p[i] += base + forced
                p[j] += base + forced
            for a, R, P, S in zip(b, r, p, s):
                # Minimum of R*x^2 - S*x + P on [a,a+1] is nonnegative.
                if (4*R*P >= S*S or
                    (2*R*a >= S and R*a*a + P >= S*a) or
                    (2*R*(a+1) <= S and R*(a+1)**2 + P >= S*(a+1))):
                    return

            i = max(I, key=lambda k: hi[k]-lo[k])
            if hi[i] == lo[i]:
                raise ArithmeticError("Unresolved box", b, lo, gains)
            mid = (lo[i]+hi[i])//2
            lower_hi = hi.copy()
            lower_hi[i] = mid
            visit(lo.copy(), lower_hi)
            lo[i] = mid+1
            visit(lo, hi)

        # Zero-class entries must score with some coordinate < max(b)+1.
        visit([0 if x else D//(max(b)+1) for x in b], [budget]*n)
    print(f"h={h}, E<{cost_num}/{cost_den}, delta>={shift_num}/{shift_den},"
          f" D={D}, vectors={cases}, nodes={nodes}")
    for b, gains in sorted(left):
        print("   ", b, gains)
    if left != allowed[h]:
        raise ArithmeticError("Unexpected list of remaining profiles", left)


allowed = {
    1: {((1,1), (1,)), ((1,2,2), (1,1,1))},
    2: {((1,1,2), (1,1,1)), ((2,2,2,2), (1,1,1,1,1,1)),
        ((2,2,2,2), (0,1,1,1,1,2))},
}

if __name__ == "__main__":
    # Up to delta=2/25 the two sqrt(a_2) entries cost <89/100.
    check(1, 89, 100, 0, 1)
    check(1, 1, 1, 2, 25)
    check(2, 1, 1, 0, 1)
