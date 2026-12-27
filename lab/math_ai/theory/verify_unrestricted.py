"""Verify the minimum sum g(M) and exact optimizer count N(M) for 1≤M≤381 by real interval bounds. Requires Python 3.10+ and PowerShell 7 to compile ScoreBoxes.cs in memory.

With no targets, verify all plateaus. For specified targets, verify each entire plateau containing them. From lab, run
python -B -X utf8 -m math_ai.theory.verify_unrestricted 17 31 381 --vectors
to list the coordinate numerators. For mixed radicals, (p,d) denotes p/√d.
Use --json to write the results to standard output as JSON.

First exhaust the possible intervals for squared coordinates, then verify each region using integer weights and matchings on tight edges.
Initial vectors only accelerate equality checks. Any unresolved interval raises an error. Reverse the merges to recover all exact optimizers.
For M=213 and M=381 some regions require additional hand calculations using the inequalities in the proof.
"""
from argparse import ArgumentParser
from base64 import b64decode
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
import json
import os
import subprocess

# (Plateau left endpoint L, numerator A, radicand d). Only the candidate minimum sum A/√d is given. No solution count is assumed.
# Different forms of the same sum, e.g. 12=24/√4, help in finding certificates of equality.
FIRST = [
    (1, 2, 1), (2, 4, 2), (3, 3, 1), (4, 5, 2), (5, 4, 1),
    (7, 8, 3), (8, 12, 6), (9, 7, 2), (10, 5, 1), (11, 8, 2),
    (13, 6, 1), (16, 9, 2), (17, 24, 12), (19, 7, 1), (22, 13, 3),
    (23, 11, 2), (26, 8, 1), (29, 12, 2), (31, 40, 20), (32, 18, 4),
    (37, 58, 36), (38, 24, 6), (39, 17, 3), (41, 14, 2), (43, 10, 1),
    (46, 15, 2), (50, 19, 3), (52, 11, 1), (56, 16, 2), (57, 20, 3),
    (58, 41, 12), (59, 24, 4), (67, 76, 36), (68, 22, 3), (71, 18, 2),
    (73, 13, 1), (79, 19, 2), (82, 24, 3), (85, 14, 1), (92, 25, 3),
    (93, 51, 12), (94, 21, 2),
]

# (L, R, A, d) denotes a plateau [L,R] with candidate minimum sum A/√d. Handle mixed radicals for M=381 separately.
RANGES = [(m, FIRST[i+1][0]-1 if i+1 < len(FIRST) else 100, a, d)
          for i, (m, a, d) in enumerate(FIRST)] + [
    (101, 105, 15, 1), (106, 110, 22, 2), (111, 120, 16, 1),
    (121, 121, 23, 2), (122, 126, 29, 3), (127, 132, 24, 2),
    (133, 136, 17, 1), (137, 137, 106, 36), (138, 144, 25, 2),
    (145, 145, 31, 3), (146, 153, 18, 1), (154, 156, 26, 2),
    (157, 157, 169, 80), (158, 171, 19, 1), (172, 176, 34, 3),
    (177, 182, 28, 2), (183, 190, 20, 1), (191, 196, 29, 2),
    (197, 198, 36, 3), (199, 210, 21, 1), (211, 211, 75, 12),
    (212, 212, 131, 36), (213, 213, 224, 105), (214, 216, 49, 5),
    (217, 225, 31, 2), (226, 231, 22, 1), (232, 234, 39, 3),
    (235, 240, 32, 2), (241, 253, 23, 1), (254, 256, 33, 2),
    (257, 260, 41, 3), (261, 261, 83, 12), (262, 276, 24, 1),
    (277, 277, 148, 36), (278, 289, 35, 2), (290, 300, 25, 1),
    (301, 301, 44, 3), (302, 306, 36, 2), (307, 308, 58, 5),
    (309, 315, 45, 3), (316, 325, 26, 1), (326, 330, 46, 3),
    (331, 331, 60, 5), (332, 342, 38, 2), (343, 351, 27, 1),
    (352, 361, 39, 2), (362, 378, 28, 1), (379, 380, 40, 2),
    (381, 381, 0, 0),
]


def command(m, num, d, width=1):
    H = 10**10
    # For M=381 the square of the candidate minimum sum is 2539/5+102√10.
    c = 2539*H//5 + isqrt(10*(102*H)**2) if m==381 else num*num*H//d
    q = c-2*m*H
    n = (c+q+1)//(q+1)  # Round (c+1)/(q+1) up to relax the bound safely.
    return f"[ScoreBoxes]::Run({m},{isqrt(c)},{q},{n},{width})"


def real_boxes(cases, width=1):
    src=Path(__file__).resolve().parents[2]/'native'/'ScoreBoxes.cs'
    cmd="$ErrorActionPreference='Stop'; Add-Type -Path $env:PROOF_BOX_SOURCE -CompilerOptions @('/optimize','/checked'); "
    cmd+=';'.join(command(m,num,d,width) for m,last,num,d in cases)
    env=dict(os.environ,PROOF_BOX_SOURCE=str(src))
    done=0
    seen=0
    with subprocess.Popen(['pwsh','-NoProfile','-NonInteractive','-Command',cmd],
                           stdout=subprocess.PIPE,env=env) as proc:
        try:
            for line in proc.stdout:
                if line.startswith(b'#'):
                    m,roots,nodes,hits,count=map(int,line[1:].split())
                    if m!=cases[done][0] or count!=seen:
                        raise ValueError("Group totals disagree with the number of rows transferred")
                    yield m,0,(roots,nodes,hits,count),None
                    done+=1
                    seen=0
                else:
                    m,n,row=line.split()
                    n=int(n);m=int(m)
                    a=b64decode(row,validate=True)
                    z=n*(n-1)//2
                    if m!=cases[done][0] or len(a)!=2*z:
                        raise ValueError("Incomplete interval table")
                    yield m,n,a[z:],a[:z]
                    seen+=1
        except BaseException:
            proc.terminate()
            raise
        if proc.wait()!=0 or done!=len(cases):raise RuntimeError("Interval coverage is incomplete")


def score(q, d):
    """The actual coordinates are q_i/√d. Numerators may be rational."""
    return sum(i*j//d for i, j in combinations(q, 2))


def equality(n, edges, a, q, d):
    """Make q_i copies of position i on each side. Match only along edges with q_i*q_j=d*a_ij.

    Each pair contributes x_i/q_i+x_j/q_j≥2/√d. A perfect matching gives 2T≥2∑q_i/√d.
    If T=∑q_i/√d then every pair gives equality and all x_i=q_i/√d. Finally verify the matching directly.
    """
    adj = [[] for _ in q]
    for (i, j), v in zip(edges, a):
        if q[i]*q[j] < d*v:
            return False
        if q[i]*q[j] == d*v:
            adj[i].append(j)
            adj[j].append(i)

    slots = [[] for _ in q]

    def augment(i, seen):
        for j in adj[i]:
            if j in seen:
                continue
            seen.add(j)
            if len(slots[j]) < q[j]:
                slots[j].append(i)
                return True
            for u, old in enumerate(slots[j]):
                if augment(old, seen):
                    slots[j][u] = i
                    return True
        return False

    if not all(augment(i, set()) for i in range(n) for _ in range(q[i])):
        return False
    out = Counter(i for sources in slots for i in sources)
    if any(out[i] != q[i] or len(slots[i]) != q[i] for i in range(n)):
        raise ArithmeticError("Incorrect numbers of copies on the two sides")
    if any(j not in adj[i] for j, sources in enumerate(slots) for i in sources):
        raise ArithmeticError("The matching used a nontight edge")
    return True


def unmerge(roots, M, d):
    """Every positive coordinate in an optimizer has a positive integer product with another coordinate. Otherwise it could be decreased on its own.

    Split numerator w into u≤v with uv<d. The two have no tight edge between them, so some other numerator z satisfies
    uz=d*h. It suffices to enumerate 1≤h≤wz/(2d). Keep only vectors with Φ≥M and remove duplicates at each step.
    """
    found = set(roots)
    queue = list(found)
    while queue:
        x = queue.pop()
        for i, w in enumerate(x):
            rest = x[:i] + x[i+1:]
            for u in {d*h/z for z in rest for h in range(1, w*z//(2*d)+1)}:
                v = w-u
                if u*v >= d:
                    continue
                q = tuple(sorted(rest+(u, v), reverse=True))
                if q not in found and score(q, d) >= M:
                    found.add(q)
                    queue.append(q)
    return found


@lru_cache(maxsize=48)
def edges(n):
    return tuple(combinations(range(n), 2))


def integer_seeds(M, A, d):
    """Quickly seek lattice solutions with T=A/√d and Φ≥M. Failure still allows other denominators and off-lattice solutions.

    If the integer numerators sum to A and Φ≥M then
    ∑q_i² + 2∑(q_i q_j mod d) ≤ A²−2Md.
    The sum of squares bounds each entry, and each must have a neighbor giving an integer product.
    """
    limit = A*A-2*M*d
    for n in range(2, isqrt(A*A//d)+1):
        if n*limit < A*A:
            continue
        high = (A+isqrt((n-1)*(n*limit-A*A)))//n
        choices = tuple(z for z in range(1, high+1) if d//gcd(z, d) <= high)

        def visit(y, r, s, R):
            low = max(y[-1], (d+y[0]-1)//y[0]) if y else 1
            if low*r > s or r*R < s*s:
                return
            if r == 1:
                if s not in choices or s*s+2*sum(s*z % d for z in y) > R:
                    return
                q = (s,) + y[::-1]
                E = edges(n)
                a = tuple(q[i]*q[j]//d for i, j in E)
                if equality(n, E, a, q, d):
                    yield q
                return
            for z in choices:
                if z < low:
                    continue
                if z*r > s:
                    break
                left = R-z*z-2*sum(z*x % d for x in y)
                if (r-1)*left >= (s-z)**2:
                    yield from visit(y+(z,), r-1, s-z, left)

        yield from visit((), n, A, limit)


@lru_cache(maxsize=20)
def cones(n):
    """Lowering a cell caps the entire rectangle to its lower right at the new value. Reverse the rule when raising a cell."""
    E = edges(n)
    below = tuple(tuple(t for t, (r, s) in enumerate(E) if r >= i and s >= j)
                  for i, j in E)
    above = tuple(tuple(t for t, (r, s) in enumerate(E) if r <= i and s <= j)
                  for i, j in E)
    return below, above


def forced(n, hi, lo, gap):
    """The upper-bound table sums to M+gap. Raise a cell's lower bound if reducing that cell would take the sum below M."""
    below, _ = cones(n)
    out = list(lo)
    for i, u in enumerate(hi):
        if u == lo[i]:
            continue
        left, right = max(lo[i], u-gap), u
        while left < right:
            mid = (left+right)//2
            loss = 0
            for t in below[i]:
                if hi[t] > mid:
                    loss += hi[t]-mid
                    if loss > gap:
                        break
            if loss > gap:
                left = mid+1
            else:
                right = mid
        out[i] = left
    return tuple(out)


class Stage:
    def __init__(self, M, A, d):
        if min(M, A, d) < 1:
            raise ValueError("M, A and d must be positive integers")
        self.M, self.A, self.d = M, A, d
        self.stats = Counter()
        self.roots = set()
        self.min_degree_margin = None
        self.certificates = defaultdict(list)
        self._cached = lru_cache(maxsize=1024)(self._terminal)
        k = 2 if d == 1 else 1
        if M == 213:
            self._remember((35,)+(21,)*4+(15,)*7, 1)
        else:
            for q in integer_seeds(M, A*k, d*k*k):
                self._remember(q, k)
        n = isqrt(A*A//d)
        if n*n*d == A*A and n*(n-1)//2 >= M:
            self._remember((A,)*n, n)

    def _remember(self, q, k):
        """Use a common scale for rational numerators and store the edges available for matching copies."""
        if sum(q) != self.A*k or min(q) < 1:
            raise ArithmeticError("The numerators do not sum to the candidate minimum after scaling")
        x = tuple(sorted((F(z, k) for z in q), reverse=True))
        if x in self.roots or score(x, self.d) < self.M:
            return
        self.roots.add(x)
        q = tuple(sorted(q, reverse=True))
        n, d = len(q), self.d*k*k
        active = tuple((t, i, j, q[i]*q[j]//d) for t, (i, j) in enumerate(edges(n))
                       if q[i]*q[j] % d == 0)
        # If the interval cover handles T=U only, scale any vector with T<U and Φ≥M uniformly to T=U.
        # Scaling back reduces each positive integral edge contribution to Φ by at least 1. Check the stronger condition at each vertex.
        degree = [0]*n
        for _, i, j, _ in active:
            degree[i] += 1
            degree[j] += 1
        margin = min(degree) - (score(q, d)-self.M)
        if margin <= 0:
            raise ArithmeticError(f"Target M={self.M} admits a smaller feasible sum by slightly reducing a coordinate of {x}.")
        if self.min_degree_margin is None or self.min_degree_margin > margin:
            self.min_degree_margin = margin
        self.certificates[n].append((q, d, active))

    def _known(self, n, a):
        """Stop once a subset of the tight edges forces equality."""
        for q, d, active in self.certificates[n]:
            E, b = [], []
            for t, i, j, w in active:
                if a[t] >= w:
                    E.append((i, j))
                    b.append(w)
            if len(E)*2 >= n and equality(n, E, b, q, d):
                self.stats["matched"] += 1
                return True
        return False

    def _terminal(self, n, a):
        if self._known(n, a):
            return True
        return self._dual(n, a, 160)

    def _dual(self, n, a, rounds):
        """Update nonnegative integer weights row by row. Prove the bound or infer numerators from an approximate limit and verify the matching exactly."""
        D = 10**10
        E, A, d = edges(n), self.A, self.d
        b = [[0]*n for _ in range(n)]
        for (i, j), z in zip(E, a):
            b[i][j] = b[j][i] = z
        p = [[0 if i == j else D//(n-1) for j in range(n)] for i in range(n)]
        for step in range(1, rounds+1):
            for i in range(n):
                w = [u*p[j][i] for j, u in enumerate(b[i])]
                den = max(1, sum(w))
                p[i] = [D*u//den for u in w]
            if step not in (2, 8, 32, 80, 160):
                continue
            H = 2*sum(isqrt(z*p[i][j]*p[j][i]) for (i, j), z in zip(E, a))
            if H*H*d > A*A*D*D:
                if any(min(row) < 0 or sum(row) > D for row in p):
                    raise ArithmeticError("Unexpected row sum of integer weights")
                self.stats["strict"] += 1
                return True
            if step < 8:
                continue
            approx = [d*sum(u*p[j][i] for j, u in enumerate(b[i])) for i in range(n)]
            for k in (1, 2, 3, 4, 5, 6, 8, 10, 12):
                q = tuple((1+isqrt(4*k*k*t//D))//2 for t in approx)
                if min(q) < 1 or sum(q) != A*k:
                    continue
                if equality(n, E, a, q, d*k*k):
                    self._remember(q, k)
                    self.stats["recovered"] += 1
                    return True
        return False

    def _branch(self, n, hi, lo):
        self.stats["nodes"] += 1
        self._remaining -= 1
        if self._remaining < 0:
            return False
        gap = sum(hi) - self.M
        if gap < 0:
            return True
        if gap == 0:
            return self._cached(n, hi)
        if sum(lo) >= self.M:
            return self._cached(n, lo)
        lo = forced(n, hi, lo, gap)
        if sum(lo) >= self.M:
            return self._cached(n, lo)
        if self._known(n, lo):
            return True
        below, above = cones(n)
        # Branch on a cell being ≤t or ≥t+1. Propagate monotonicity through the entire table in each branch.
        uncertain = [i for i, u in enumerate(hi) if u > lo[i]]
        if len(uncertain) > 6 and self._dual(n, lo, 2):
            return True
        i = max(uncertain, key=lambda z: min(len(below[z]), len(above[z])))
        t = (hi[i]+lo[i])//2
        smaller, larger = list(hi), list(lo)
        for j in below[i]:
            smaller[j] = min(smaller[j], t)
        for j in above[i]:
            larger[j] = max(larger[j], t+1)
        return self._branch(n, tuple(smaller), lo) and self._branch(n, hi, tuple(larger))

    def add(self, n, upper, lower=None):
        """Process one pair of integer lower- and upper-bound tables. Return True if the region is resolved."""
        self.stats["regions"] += 1
        if n < 2 or 2*n*self.M*self.d > (n-1)*self.A*self.A or n*n*self.d > self.A*self.A:
            return True
        if n*n*self.d == self.A*self.A:
            # For n=U the only merged feasible vector is all ones, already included at initialization.
            return True
        hi = tuple(upper)
        lo = (1,)*len(hi) if lower is None else tuple(max(1, t) for t in lower)
        if len(hi) != n*(n-1)//2 or len(lo) != len(hi):
            raise ValueError("Bound lengths disagree with the coordinate count")
        if any(x > y for x, y in zip(lo, hi)) or sum(hi) < self.M:
            return True
        self._remaining = 50000
        ok = self._branch(n, hi, lo)
        if not ok:
            raise ArithmeticError(f"Unresolved region for M={self.M} with {n} coordinates, upper bounds {hi}, lower bounds {lo}")
        return True

    def finish(self):
        solutions = unmerge(self.roots, self.M, self.d)
        pairs = sorted((score(q, self.d), len(q), q) for q in solutions)
        counts = Counter(s for s, _, _ in pairs)
        end = max(counts, default=self.M-1)
        return dict(M=self.M, A=self.A, d=self.d, end=end, roots=len(self.roots),
                    counts=[counts[s] for s in range(self.M, end+1)],
                    min_degree_margin=self.min_degree_margin,
                    stats=dict(self.stats),
                    solutions=[dict(score=s, merged=q in self.roots, q=list(map(str, q)))
                               for s, _, q in pairs])



def prove(selected=()):
    """Verify each plateau, checking the intervals, merged solutions, Φ(x) and T(x) for consistency."""
    if any(m < 1 or m > 381 for m in selected):
        raise ValueError("Only positive integer targets 1≤M≤381 are supported")
    cases = [r for r in RANGES if not selected or any(r[0] <= m <= r[1] for m in selected)]
    for (m, end, a, d), (p, _, b, e) in zip(RANGES, RANGES[1:]):
        if p != end+1 or (p != 381 and a*a*e >= b*b*d):
            raise ArithmeticError("Plateaus are not contiguous or candidate minimum sums do not increase strictly")
    if RANGES[-2][2:] != (40, 2) or (4000-2539)**2 >= 10*510**2:
        raise ArithmeticError("Incorrect order of the candidate minimum sums for M=380 and M=381")
    stage = None
    for m, n, hi, lo in real_boxes(cases):
        expected, last, a, d = cases[0]
        if m != expected:
            raise ValueError("Inconsistent left endpoint of the plateau")
        if m != 381 and stage is None:
            stage = Stage(m, a, d)
        if n:
            if m in (213, 381):
                raise ArithmeticError("Unresolved interval outside the special regions")
            stage.add(n, hi, lo)
            continue
        total, visits, hand, rows = hi
        if total < 1 or visits < 1 or (m in (213, 381)) != (hand > 0):
            raise ArithmeticError("Unexpected number of initial regions or cases requiring a hand calculation")
        if m == 381:
            parts = [(2, 2)]*15 + [(5, 5)]*3 + [(2, 5)]
            actual = sum(isqrt((u*v)**2//(b*c))
                         for (u, b), (v, c) in combinations(parts, 2))
            if actual != 381 or rows:
                raise ArithmeticError("Mixed-radical verification failed")
            r = dict(M=m, end=m, price="15√2 + 17/√5", roots=1, counts=[1],
                     solutions=[dict(score=m, merged=True, parts=parts)])
        else:
            if stage.stats["regions"] != rows:
                raise ArithmeticError("Some interval tables were not processed individually")
            r = stage.finish()
        if r["end"] != last or not r["counts"] or min(r["counts"]) < 1:
            raise ArithmeticError(f"Actual coverage starting at M={m} differs from the candidate plateau")
        r.update(initial=total, visits=visits, hand=hand, regions=rows)
        stage = None
        cases = cases[1:]
        yield r
    if cases:
        raise ArithmeticError("Some plateaus remain unverified")


def critical():
    """Verify five critical values. Use the closed-interval proof and reverse the merges for all root vectors returned by C#."""
    src = Path(__file__).resolve().parents[2]/"native"/"PivotEqual.cs"
    cmd = ("$ErrorActionPreference='Stop'; "
           "Add-Type -Path $env:PROOF_PIVOT_SRC -CompilerOptions '/checked','/optimize+'; "
           "foreach ($m in 382,444,535,786,787) { "
           "[PivotEqual]::Run($m); if ($m -ne 786) {[PivotEqual]::Roots()} }")
    out = subprocess.run(["pwsh","-NoProfile","-NonInteractive","-Command",cmd],
                         env=dict(os.environ,PROOF_PIVOT_SRC=str(src)),
                         check=True, stdout=subprocess.PIPE).stdout.decode("ascii")
    rows = iter(out.splitlines())
    total = 0
    for M,A,d,amount,end in [(382,50,3,83,392), (444,62,4,269,465), (535,48,2,177,552),
                             (786,0,0,0,786), (787,71,3,443,805)]:
        status = next(rows)
        current = dict(u.split("=") for u in status.split())
        if (int(current["M"]) != M or int(current["grid"]) != d or
                int(current["roots"]) != amount or int(current["exceptions"]) != 0):
            raise ArithmeticError(status)
        if M == 786:
            if int(current["mixed"]) < 1:
                raise ArithmeticError("The mixed-radical region requiring a hand calculation was not covered")
            print(status)
            continue
        roots = set()
        for _ in range(amount):
            q = tuple(F(u) for u in next(rows).split(","))
            if (sum(q) != A or min(q)<=0 or q[-1]*q[-2]<d or score(q,d)<M
                    or tuple(sorted(q,reverse=True)) != q):
                raise ArithmeticError(q)
            roots.add(q)
        if len(roots)!=amount:
            raise ArithmeticError("Duplicate root vectors for a critical value")
        result = unmerge(roots,M,d)
        cnt = Counter()
        for q in result:
            u = score(q,d)
            if not M <= u <= end or any(x.denominator!=1 for x in q) or sum(q)!=A:
                raise ArithmeticError((M,q,u))
            cnt[u] += 1
        if min(cnt[k] for k in range(M,end+1))<1:
            raise ArithmeticError("At least one target has no exact optimizer")
        total += len(result)
        print(status, "Exact optimizers after reversing the merges",len(result), "N(M) in increasing order of M", [cnt[k] for k in range(M,end+1)])
    if next(rows,None) is not None:
        raise ArithmeticError("Unexpected additional proof output")
    print(f"Reversing the merges gives {total} exact optimizers across four plateaus.")


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("scores", nargs="*", type=int)
    parser.add_argument("--json", action="store_true")
    parser.add_argument("--vectors", action="store_true")
    parser.add_argument("--critical", action="store_true", help="verify the five additional critical values separately, starting at targets M=382, 444, 535, 786 and 787")
    args = parser.parse_args()
    if args.critical:
        if args.scores or args.json or args.vectors:
            parser.error("Use --critical on its own")
        return critical()
    results = []
    for r in prove(args.scores):
        results.append(r)
        if args.json:
            continue
        price = r["price"] if "price" in r else f"{r['A']}/√{r['d']}"
        print(f"Plateau [L,R]=[{r['M']},{r['end']}], minimum sum g(M)={price}, counts in increasing order of M given by N(M)={r['counts']}, "
              f"with {r['regions']} interval tables and {r['hand']} regions requiring hand calculation", flush=True)
        if args.vectors:
            for sol in r["solutions"]:
                print("  Φ(x) =", sol["score"], "merged root vector (numerators or (p,d))" if sol["merged"] else "vector after reversing the merges (numerators)",
                      " ".join(sol["q"]) if "q" in sol else sol["parts"])
    if args.json:
        print(json.dumps(results, ensure_ascii=False))
    else:
        print(f"Across {len(results)} plateaus there are {sum(len(r['solutions']) for r in results)} exact optimizers.")


if __name__ == "__main__":
    main()
