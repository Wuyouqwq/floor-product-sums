"""Exact finite checks in Part XXVI. Run with Python 3.10+, assertions enabled."""

from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement


def ordinary():
    E = Q(1001,1000)
    for d,N,P in [(2,34,15),(3,28,17),(5,28,23),(6,33,28),(7,37,33)]:
        tau = min(d*(1-E/2), d-(1 if d==2 else 2)*E)
        g = Q(d,2)+E
        G = g+E
        h = ((2 if d==6 else 1)+G**2-g**2)/2
        F = h*h+2*E*E
        cases = [(E/tau,1,1)] if d!=2 else [
            (E/tau+Q(1,2),1,3), (E/tau,Q(3,2),3+3*E/4)]
        for a,b,c in cases:
            R = a*a+b*b
            U = a*(G+E)+b*h+c
            t = N+1
            assert 2*(t-U)>R*g*g and (t-U)**2>R*(g*g*t+F)
        assert (P+1-G)**2>g*g*N+F


def four():
    e = Q(829, 1000)
    g, G, a = 2+e, 2+2*e, e/2
    h = (1+G**2-g**2)/2
    F = h*h-3-4*e-2*e*e
    U = 2+h+a*G
    assert (21-U)**2 > (1+a*a)*(21*g*g+F)
    assert 2*(21-U) > (1+a*a)*g*g
    assert (14-G)**2 > g*g*(14*a+2+h+g*g/4)+F
    assert 2*(14-G) > g*g*a

    for B in range(1,14):
        for N in range(3,21):
            for o in range(3,N+1,2):
                if B%2 == 0 and N == o:
                    continue
                n = max(0,N-o-2)
                if 2*n > e*(B+e):
                    continue
                f = e-2*n*(1-e)/(B+e-2*n)
                def w(b):
                    return b*(4+2*e+2*f*(b%2)-b)
                total = (N-o)*w(2)+o*w(3)+w(B)-w(2+B%2)
                if total >= o*(o-1)+3-e*e-f*f:
                    assert N <= 17 and B <= 11 and o <= 13
                    for b in range(19-B,B+1):
                        if 2-B%2-b%2 <= N-o:
                            assert total+w(b)-w(2+b%2) < o*(o-1)+3-e*e-f*f
    assert (18+e)**2 < 16*23


def rows(d,s):
    C=[[] for _ in range(15)]
    for q in range(2*d-1):
        z=s+(d-1)*q
        for m in range(1+(z if q<=s else 2*d-1)):
            for I in combinations_with_replacement(range(2,d),m):
                b=sum(I)
                if b-m>z:
                    continue
                F=sum(x*y//d for x,y in combinations(I,2))
                lo=max(s+1,b-d*q)
                hi=(F-d*q*(q-1)//2)//q if q else 14
                if hi<lo:
                    continue
                assert hi<=14-(q>0)
                for n in range(lo,hi+1):
                    C[n].append((F-n*q-d*q*(q-1)//2,q,I,n+d*q-b))
    for n in range(s+1,15):
        gain=max(x[0] for x in C[n])
        yield [x for x in C[n] if x[0]==gain]


def extra():
    expected = (
        "11111111111111", "21111111111111", "2322222222222",
        "62111111111111", "5322222222222", "555444444444",
        "61111111111", "63141111111111", "3221422222222",
        "234316444444", "36121411111", "6151213111",
        "64141111111111", "4213222222222", "223274444444",
        "24311877777", "4623152222", "624112111",
    )
    index = 0
    places = []
    nr = 0
    for d in (2, 3, 5, 6, 7):
        for s in range(d - 1):
            answers = list(rows(d, s))
            nr += len(answers)
            assert ''.join(str(len(t)) for t in answers) == expected[index]
            index += 1
            for n, hits in enumerate(answers, start=s+1):
                for _, _, word, ones in hits:
                    values = 1+len(set(word))+int(ones>0 or n==14)
                    assert values <= {2:2,3:3,5:4,6:4,7:4}[d]
                if len(hits) == 8:
                    places.append((d, n, s))
                    assert {x[2] for x in hits} == {
                        (), (2,), (2,2), (2,2,2), (2,3), (3,), (4,), (2,2,2,4,4,4,4,4,4)}
                    assert hits[0][0] == 0
            assert len(answers[-1]) <= {2:1,3:2,5:4,6:4,7:7}[d]
    assert index == len(expected)
    assert places == [(7, 9, 3)]
    return nr


def five_values():
    """Part XXVIII A, Section 5. All comparisons include the open endpoints."""
    import shifted as sh
    from jumps import build, Mass

    c = Q(1, 10**6)
    a, b, d, p = [(i-c)/(1-c) for i in (2, 3, 4, 5)]
    squared = (1/a, b**4/(d*d*a), d*d*a/(b*b), b*b/a)

    def edge(x, y):
        return sh.floor_sqrt((1-c)**2*x*y) + int(
            (sh.floor_sqrt((1-c)**2*x*y)+1-c)**2 <= (1-c)**2*x*y)

    assert tuple(edge(a, y) for y in squared) == (1, 2, 2, 3)
    assert tuple(edge(x, y) for x, y in combinations(squared, 2)) == (1, 1, 1, 3, 3, 4)
    assert len(set(squared+(a,))) == 5
    assert 238*sh.floor_sqrt(a) > 4*3 and max(squared) < 9
    assert squared[1] < squared[2] < squared[3]
    witness = sh.pack((238, a), *((1, y) for y in squared))
    left = sh.pack((237, a), (3, p), (1, a*a/p))
    right = sh.pack((233, a), (6, p))
    L, X, R = map(Mass.of, (left, witness, right))
    assert L < X < R and not X.y
    assert sh.score(witness, c) == sh.evaluate(X.x, c)[0] == 58323
    table = build(342, c)
    previous = {ev.score: (pr,ev.price)
                for i in range(1,table.J+1) for pr,ev in [table.jump(i)]}
    assert previous[58323] == (58322, L) and previous[58325] == (58323, R)
    print('Five distinct values verified inside the 58323 plateau.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions for the certificate')
    ordinary()
    four()
    print('Five ordinary cutoffs and fourth-root bounds passed.')
    print('Extra columns:', extra(), 'triples. Only (7, 9, 3) is eightfold.')
    five_values()
