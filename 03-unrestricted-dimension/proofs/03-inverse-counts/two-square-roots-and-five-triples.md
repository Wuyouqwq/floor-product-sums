# Two square roots and five counts that occur three times

Fix the sum $k$ at a positive integer. A vector of $k$ ones gives $\binom{k}{2}$. If the target is smaller by $h$, can we also reduce the sum? Write
```math
M=\binom{k}{2}-h,\qquad
g(M)=\min_{\Phi(x)\ge M}\sum_i x_i,\qquad
\Phi(x)=\sum_{i\lt j}\lfloor x_i x_j\rfloor .
```
Allow any finite number of nonnegative real coordinates. To disprove $g(M)=k$, one vector of sum less than $k$ suffices. Usually proving equality requires more work. Here two explicit vectors decide the question throughout a sharp range.

## 1. When two comparisons suffice

For $`d\in\{2,3,5,6,7\}`$ put
```math
p_d=\lfloor k\sqrt d\rfloor=dn+j,\quad 0\le j\lt d,\qquad
H_d(p_d)=d\binom n2+nj .
```
Take $n$ copies of $\sqrt d$ and one entry $j/\sqrt d$. Their sum is $p_d/\sqrt d\lt k$ and their objective is $H_d(p_d)$. Define $S(k)=\max(H_2(p_2),H_3(p_3))$.

**Theorem 1.** For integers $k\ge12$ and $0\le h\le\lfloor ck\rfloor-1$, where $c=(\sqrt5-1)/2$,
```math
\boxed{g(M)=k\quad\Longleftrightarrow\quad M>S(k).}
```
The conclusion also holds at $h=k/2$ and $h=k/2+1$ for every even $k\ge12$. The implication from left to right holds at every positive target.

**The last integer matters.** Take $k=161$ and $h=\lfloor ck\rfloor=99$. Then $`M=12\,781`$ and $`S(k)=12\,769`$. Even the simple vector of 72 copies of $\sqrt5$ falls one short. Split one of those entries into $3/\sqrt5$ and $2/\sqrt5$. Products with the other 71 entries still contribute the same total, and the new pair contributes $\lfloor6/5\rfloor=1$. Thus
```math
g(12\,781)\le72\sqrt5\lt161.
```
The loss of one unit from $\lfloor ck\rfloor$ cannot be removed uniformly.

**Proof.** We have already exhibited the two competitors. The $k$ ones give $g(M)\le k$. For the converse, assume $M>S(k)$. Write $F(k^-)$ for the largest objective at any sum strictly below $k$. We must show $F(k^-)\lt M$.

Suppose first that $k\ge32$. Write $p=p_5$. Our choice of $h$ gives
```math
2M\ge k^2-p+2.
```
Use the [table of increments in the minimum-sum formula](../../01-minimum-sum/minimum-sum-formula.md). In class $d$ the numerator is at most $p_d$. A representative at this numerator gives $H_d(p_d)+K$ with $K\le3$. A positive offset $\delta$ is available only when $`y=\{k\sqrt d\}>\delta`$. Smaller numerators give at most $H_d(p_d)$ since $H_d(p_d)-H_d(p_d-1)=\lfloor(p_d-1)/d\rfloor\ge3$. For the reference value,
```math
2H_d(p_d)=k^2-k(\sqrt d+2y/\sqrt d)+C_d,\qquad
C_d=y+y^2/d+j(d-j)/d .
```
We have $C_d\le2$ for $d=2,3$ and $C_d\lt3$ for the other three classes.

- For $d=2,3$ the zero-offset values lose by hypothesis. A positive increment for $d=2$ requires $y>3/4$. The additional loss $k(\sqrt2+3/(2\sqrt2)-\sqrt5)$ exceeds 7, whereas $C_2+2K\le8$.
- For $d=3$ a positive increment requires $y>1/2$. At $y=1/2$ and $K=1$ the bound after subtracting $k^2-k\sqrt5$ is at most $5/4+2-32(4/\sqrt3-\sqrt5)\lt1$. This bound decreases with $y$. For $K=2$ we have $y>7\sqrt2-9>4/5$, which gives an even smaller upper bound.
- For $d=6,7$ the table gives $K\le2$ and $k(\sqrt d-\sqrt5)>6$.
- For $d=5$ and $y\ge1/4$, the bound is largest at $y=1/4$ if we replace $K$ by 3 and $j(5-j)$ by 6. After subtracting $k^2-k\sqrt5$ it is at most $1/4+1/80+6/5+6-16/\sqrt5\lt1$.

In each of these comparisons an upper bound below $k^2-k\sqrt5+1$ for twice the objective suffices. For $d=5$ and $y\lt1/4$ only the zero offset is available. Its increment is 1 for $j=0$ and 0 otherwise. The positive integer $A=5k^2-p^2$ is at least 5, 4 or 1 according as $j=0$, $j=1,4$ or $j=2,3$. Hence
```math
2(H_5(p)+K)=k^2-p+\frac{j(5-j)-A}{5}+2K\le k^2-p+1 .
```
The integer class gives at most $\binom{k-1}{2}+3$, and the exceptional vector gives 213. Both fall below $M$.

For $12\le k\le31$, compare the true width $D(k)=\binom k2-1-F(k^-)$ and the width predicted by the two tests $D'(k)=\binom k2-1-S(k)$. Direct substitution in the 52 families gives the following successive values.

~~~text
 k     12 13 14 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31
 D      7  5  6  4  9  3  7 13  7 11  5 12 14 10  9  8 16  5 14 21
 D'     8  5  6  4  9  3  7 14  7 11  5 12 15 10  9  8 16  5 14 22
~~~

Where the rows differ, $D(k)\ge\lfloor ck\rfloor-1$. For even $k\ge18$ the two additional deficits are already in the stated range. The table checks $12,14,16$ separately. This proves the theorem.

## 2. How often do the two tests miss a competitor?

There is a stronger sense in which $c$ is sharp. Fix $1/2\le x\lt\sqrt2-1/2$ and put $h=\lfloor xk\rfloor$. Among all integer $k$, the natural density of the cases $M>S(k)$ but $g(M)\lt k$ is
```math
q_2(x)q_3(x)\big(1-q_5(x)q_6(x)q_7(x)\big),\qquad
q_d(x)=[1+d/2-\sqrt d(x+1/2)]_0^1,
```
where the brackets truncate to $[0,1]$. This density is positive for every $x>c$ in the stated interval.

Indeed the expansion of $2H_d$ shows that the test with $d$ passes, up to boundary strips of width $O(1/k)$, when $`\{k\sqrt d\}>\sqrt d(x+1/2)-d/2`$. The [box estimate for algebraic rotations](../../../01-bounds/frequencies-and-counting-errors.md) gives density $q_2q_3$ for the two tests. The same estimate for the full plateau gives $\prod_d q_d$ for $g(M)=k$. Rounding $h$ changes only the boundary strips, which have density zero. The second event is contained in the first. Subtracting proves the formula.

## 3. Which triples survive?

Write $N(M)$ for the number of vectors with sum $g(M)$ and objective **exactly** $M$, up to permutation and zeros. Put $`\mu(r)=\#\{M\ge1:N(M)=r\}`$. On an integer plateau with $k\ge12$, the [partition formula](counts-that-occur-twice.md) gives
```math
N(M)=P(h)+Q(L),\qquad L=2h-k .
```
Here $P(h)$ counts partitions into $1,3,6,10,\ldots$ and $Q$ is the correction for the sum constraint and half-integer coordinates. For $L\ge-1$ the [only repeated correction](../02-counts-on-a-plateau/the-only-repeated-correction.md) is $Q(0)=Q(2)=5$. Theorem 1 therefore decides both proposed targets for $P(h)+5$ at that deficit. [Seventeen consecutive deficits](seventeen-consecutive-deficits.md) explains how often the two tests succeed together.

Now start from the formal possibilities for finite multiplicity in [the complete finite search](upper-bounds-on-finite-multiplicities.md). A formal representation must still pass a minimum-sum test. We retain the extra column with denominator $\sqrt2$ and correction 2 without testing it. We test each integer candidate against just the specified simple vectors, even outside the range where those tests suffice.

| Comparisons used | Counts with at least three candidates | Counts with at least four |
|---|---:|---:|
| None | 240 | 92 |
| Only $\sqrt2$ | 25 | 6 |
| Only $\sqrt3$ | 52 | 12 |
| Both | 7 | 1 |

This table covers $`1\le r\le29\,217`$. The earlier merge shows that no larger $r\le P(2000)$ has three formal candidates. The seven survivors are $9,29,55,68,94,337,874$. The count 9 still has five candidates and 68 has three, but both occur infinitely often. The other five rows below each give **all** targets. Each entry $(h,L)$ means $k=2h-L$ and $M=\binom{k}{2}-h$.

| $r$ | First $(h,L)$ | Second | Third | Number with correction 5 |
|---:|---:|---:|---:|---:|
| 29 | $(13,7)$ | $(19,2)$ | $(19,0)$ | 2 |
| 55 | $(20,9)$ | $(24,3)$ | $(26,2)$ | 1 |
| 94 | $(31,2)$ | $(31,0)$ | $(32,-1)$ | 2 |
| 337 | $(45,11)$ | $(46,6)$ | $(47,0)$ | 1 |
| 874 | $(59,15)$ | $(60,2)$ | $(60,0)$ | 2 |

The example $55$ explains why a triple need not contain a pair at the same deficit. Its row includes $(26,2)$. The missing partner $(26,0)$ would require $k=52$ at $M=1300$. But 30 copies of $\sqrt3$ have sum below 52 and objective 1,305. Likewise the missing partner $(47,2)$ for 337 would require $k=92$ at $M=4139$. There 65 copies of $\sqrt2$ give 4,160.

**Conjecture.** If $\mu(r)=3$, then at least one of the three targets lies on an integer plateau with $k\ge12$ and $L=0$ or $2$.

This asks for an actual target. The numerical identity $r=P(h)+5$ by itself is weaker. Requiring both targets would fail for 55 and 337. Deleting the candidates with correction 5 from the last line of the sieve leaves only 68 with at least three candidates. These are finite observations. The conjecture does not rule out a finite multiplicity of four.

## 4. Where to look for an extra occurrence

Suppose $h$ tends to infinity and $P(h)+5=P(h')+Q(L')$ on another integer plateau with $h'\ne h$. Then
```math
h'\lt h,\qquad 4L'\sim2h,\qquad
\frac{h'}{2h'-L'}\ge\frac23-o(1).
```
Indeed, the [adjacent and pointwise estimates](sparsity-of-attainable-counts.md) give $P(h)-P(h-1)\asymp P(h)h^{-2/3}$ and $\log Q(L')\sim C(4L')^{1/3}$, with $\log P(h)\sim C(2h)^{1/3}$. The next increment of $P$ exceeds 5, forcing $h'\lt h$. Hence $Q(L')$ lies between $P(h)-P(h-1)+5$ and $P(h)+5$. Taking logarithms proves the second claim. Since $h'\lt h$ we obtain the last inequality.

Thus the two original candidates always lie where two square roots suffice. Any extra occurrence from a different integer deficit eventually lies beyond that range, since $2/3>c$. An efficient search can reject failures of the two tests immediately, but it must check the remaining competitors before accepting a new triple. The separate column with correction 2 must also be considered.

## 5. Reproducing the small sieve

Run the following from [lab](../../../lab/README.md). All comparisons use integers. The first loop also reproduces the width check in Section 1.

~~~python
from collections import defaultdict
from itertools import accumulate
from math import isqrt
from math_ai.theory.counts import half_series, sqrt2_count
from math_ai.theory.prices import H, query

def score(k, d):
    return H(d, isqrt(d*k*k))

for k in range(12, 32):
    top = H(1, k)
    width = top - query(top)[0]
    two = top - 1 - max(score(k, 2), score(k, 3))
    limit = (isqrt(5*k*k) - k)//2 - 1
    assert width >= min(limit, two)
    print(k, width, two)

def partitions(cost):
    a = [1] + [0]*200
    for j in range(2, 202):
        w = cost(j)
        if w > 200:
            break
        if w:
            for i in range(w, 201):
                a[i] += a[i-w]
    return a

P = partitions(lambda j: j*(j-1)//2)
bad = [0, 0] + list(accumulate(partitions(lambda j: j*(j-2))))
Q = [a-b for a, b in zip(half_series(200), bad)]
assert min(P[200], sqrt2_count(0, 200)+2) > 29217

rows = defaultdict(list)
for h in range(6, 201):
    for L in range(-1, h-1):
        k = 2*h-L
        r = P[h] + Q[L+1]
        if k >= 12 and r <= 29217:
            rows[r].append((k, H(1,k)-h, L in (0,2)))
    if h % 2 == 0:
        r = sqrt2_count(0, h)+2
        if r <= 29217:
            rows[r].append((0, 0, False))

for tests in ((), (2,), (3,), (2,3)):
    kept = {r: [plus5 for k,m,plus5 in row
                if not k or all(m > score(k,d) for d in tests)]
            for r,row in rows.items()}
    print(tests, *(sum(len(a) >= n for a in kept.values()) for n in (3,4)))
print(sorted(r for r,a in kept.items() if len(a) >= 3))
print(sorted(r for r,a in kept.items() if a.count(False) >= 3))
~~~

For the final classification run `python -B -X utf8 -m math_ai.theory.inverse 9 29 55 68 94 337 874`. The independent truncation at 200 uses monotonicity of $P$ and strict increase on the even subsequence of the corrected column. The bound beyond 29,217 comes from the earlier merge, not from truncating this small program.
