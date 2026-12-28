# Four consecutive Pell indices give gaps of eight

A gap of eight can occur only at an exponentially sparse list of candidate deficits. How many consecutive candidates can work?

**Theorem 1.** The maximum is **four**. Number the candidates by
```math
v_0=1,\qquad v_1=13,\qquad v_{n+2}=14v_{n+1}-v_n,\qquad
h_n=\frac{3v_n+1}{2}.
```
The first runs of lengths one through four begin at the following indices.

| Length | First starting index $n$ |
|---:|---:|
| 1 | 8 |
| 2 | 431 |
| 3 | 18,305 |
| 4 | **3,471,757** |

Here a deficit $h\ge7$ is **marked** when both targets $\binom{2h+z}{2}-h$, for $z=0,-2$, have minimum sum $2h+z$. A **hit** at $n$ means that $h_n$ and $h_n+8$ are consecutive marks. The four hits in the last row are consecutive in $n$. Their starting deficits grow by a factor close to $7+4\sqrt3$ at each step. The first of the four has 3,971,326 decimal digits.

We prove the upper bound in Section 1 and certify the table with integer arithmetic in Section 4. In between we ask how much of the pattern is forced by the recurrence. For arbitrary initial phases, **every binary pattern avoiding five consecutive hits is possible**. This remains true after a short initial segment even if we keep the integers $v_n$ and vary just one real multiplier. Whether the specific multiplier in the optimization problem gives infinitely many hits remains open.

## 1. Why five cannot work

Write $a=\sqrt2-1$ and $`s_n=\{3\sqrt2\,v_n\}`$, where braces denote fractional parts. The [Pell criterion for a gap of eight](a-gap-of-eight.md) asks whether $`7-15a\lt\{2h_n\sqrt2\}\lt2a`$. Subtracting $a$ modulo one gives
```math
\text{hit at }n\quad\Longleftrightarrow\quad s_n\in I=(7-16a,a).
\tag{1}
```
The initial term $h_0=2$ is outside the range $h\ge7$ and $s_0\notin I$, so (1) works from $n=0$.

The phases satisfy
```math
s_{i+1}\equiv 14s_i-s_{i-1}\pmod1.
\tag{2}
```
The constant $5/12$ is a fixed point of (2). Measure from it by taking $`r_i=\{5/12-s_i\}`$. A hit is now equivalent to
```math
r_i\in J=(u,w),\qquad
u=\frac5{12}-a,\qquad w=\frac5{12}-7+16a,
```
where $0.00245\lt u\lt0.002454$ and $0.04408\lt w\lt0.04409$. Since $12\cdot 5/12$ is an integer, so is $14r_i-r_{i-1}-r_{i+1}$. On three successive hits this integer lies strictly between $-1$ and $1$. Thus
```math
r_i=\frac{r_{i-1}+r_{i+1}}{14}.
\tag{3}
```
On five successive hits the three interior values are at most $w/7$. Applying (3) again at the center gives $r_i\le w/49\lt u$, a contradiction.

Consequently any $N$ successive candidates give at most $\lceil4N/5\rceil$ hits. The number $E(H)$ of gaps of eight starting at a marked deficit at most $H$ therefore satisfies
```math
E(H)\le \frac{4\log H}{5\log(7+4\sqrt3)}+O(1),
```
since $`v_n=((2+\sqrt3)^{2n+1}+(2-\sqrt3)^{2n+1})/4`$. Substituting $n=3{,}471{,}757$ into this expression gives $3{,}971{,}325.94\lt\log_{10}h_n\lt3{,}971{,}325.96$, which accounts for the digit count above.

The factor $4/5$ is sharp for (2) with arbitrary initial phases. For example, repeating
```math
\frac1{418}(159,173,173,159,381)
```
gives an orbit with four hits followed by one miss in each period.

## 2. The only forbidden pattern for arbitrary initial phases

**Theorem 2.** Given any doubly infinite sequence of zeros and ones, there is an orbit of (2) with $s_i\in I$ exactly at the ones if and only if the sequence contains no $11111$. A periodic sequence can be realized by an orbit with the same period.

We have proved necessity. For sufficiency, the task is to assign values of $r_i$ in $[0,1)$ so that
```math
14r_i=r_{i-1}+r_{i+1}+c_i,\qquad c_i\in\mathbb Z,
\tag{4}
```
with $r_i\in J$ precisely on the ones. Call a maximal run of ones a **run**. A one is isolated if both its neighbors are zeros. Call a run of length two, three or four a long run.

**First choose ranges for the zeros.** Give each zero a variable in the indicated closed interval and use the specified integer in (4). The left column describes what immediately precedes the zero. All decimals in the construction are exact rationals.

| Preceding position | Following bit | Interval for $r_i$ | $c_i$ |
|---|---:|---:|---:|
| Isolated one | 1 | $[0.535,0.576]$ | 8 |
| Isolated one | 0 | $[0.535,0.576]$ | 7 |
| End of a long run | 1 | $[0.50,0.51]$ | 7 |
| End of a long run | 0 | $[0.45,0.51]$ | 6 |
| Zero | 1 | $[0.50,0.55]$ | 7 |
| Zero | 0 | $[0.50,0.59]$ | 7 |

**Solve on the runs.** Fix any choice within those intervals. Each run has two neighboring zeros with values $L$ on its left and $R$ on its right. The table gives
```math
0.50\le L\le0.576,\qquad 0.45\le R\le0.576 .
```
Set $c_i=-1$ on isolated ones and $c_i=0$ on long runs.

* For length one, $R\ge0.535$ and the solution $(L+R-1)/14$ lies in $[0.0025,0.011]$.
* For length two, $R\le0.51$. The solution $(14L+R,L+14R)/195$ has both entries between $0.45/13$ and $(14\cdot0.576+0.51)/195\lt0.044$.
* For lengths three and four, set both outside values equal to $m$. The two solutions are
```math
\frac{m}{97}(7,1,7),\qquad
\frac{m}{181}(13,1,1,13).
```
Taking $m=0.45$ and $m=0.576$ gives lower and upper bounds coordinate by coordinate. Indeed, for the difference of two solutions with ordered boundary values, a negative minimum in the interior would contradict (3). This also proves uniqueness, and the finite linear systems are square, so they are solvable.

In particular all the ones have values strictly between $0.00248$ and $0.044$. These bounds leave a margin greater than $0.000026$ at each endpoint of $J$.

**Make the zeros consistent.** Simultaneously replace each value at a zero by $(r_{i-1}+r_{i+1}+c_i)/14$, using the solved runs and the old values at zeros. In the order of the six rows above, the numerator lies in the following intervals.
```math
\begin{array}{lll}
[8,8.055],&[7.50,7.601],&[7,7.088],\\[0pt]
{}[6.50,6.634],&[7.45,7.634],&[7.90,8.18].
\end{array}
```
For example, in row two the isolated hit contributes at most $0.011$ and the next zero contributes between $0.50$ and $0.59$. Dividing all six bounds by $14$ puts the new values in their prescribed intervals.

If all zero values change by at most $\varepsilon$, each solved value on a run changes by at most $\varepsilon$. This follows from (3) for the difference, since the integers in (4) cancel. Thus the update on the zeros contracts the supremum distance by a factor at most $2/14$. The product of the closed intervals is complete in this distance, so the update has a unique fixed point. At that point (4) holds everywhere and $`s_i=\{5/12-r_i\}`$ realizes the required sequence. If the bits are periodic, translating the fixed point by a period gives another fixed point and hence the same one. This proves Theorem 2.

## 3. Keeping the Pell integers fixed

One can also realize any prescribed one-sided pattern without $11111$ as the hits of $`\{v_n\theta\}`$ for $n\ge3$, choosing a single real number $\theta$. Place the first symbol at $n=3$, extend to the left by zeros and construct an orbit as in Section 2. Use representatives $s_0,s_1\in[0,1)$. Put $\lambda=7-4\sqrt3$ and choose an integer $m$ so that
```math
\theta=\frac{s_1-\lambda s_0+m}{13-\lambda},\qquad
|\theta-s_0|\le\frac{1}{2(13-\lambda)}\lt0.039 .
```
This is possible by taking $m$ nearest to $13s_0-s_1$. The initial values $v_0=1$, $v_1=13$ and the identity $\lambda^2-14\lambda+1=0$ give
```math
v_n\theta\equiv s_n+\lambda^n(\theta-s_0)\pmod1.
```
For $n\ge3$ the perturbation has magnitude at most $0.039\lambda^3\lt0.000015$, less than the margin proved for the ones. The zeros have $r_i\ge0.45$ and $r_i\le0.59$, even farther from the endpoints. All prescribed tests therefore survive.

This explains the distinction between the two theorems. The recurrence alone permits both an all-zero tail and a tail of density $4/5$. The particular orbit in Theorem 1 has $\theta=3\sqrt2$ throughout.

## 4. Certifying the first occurrence

At the first run of four, the six successive phases including the two neighbors are as follows. Each displayed value is rounded down to twelve decimal places.

| $n$ | $s_n$ | Result |
|---:|---:|---|
| 3,471,756 | 0.860504828890 | Miss |
| 3,471,757 | 0.376722686134 | Hit |
| 3,471,758 | 0.413612776995 | Hit |
| 3,471,759 | 0.413856191802 | Hit |
| 3,471,760 | 0.380373908246 | Hit |
| 3,471,761 | 0.911378523645 | Miss |

To check that no earlier run works, we test the entire prefix $0\le n\lt2^{22}$. To save work, reduce the precision as the number of remaining steps decreases. A block of length $n$ stores the two initial phases as integers with scale $Q\,16^n$, where $Q=2^{64}$. At a split into two blocks of length $m=n/2$, advance by $m$ steps to get the second initial pair. Then discard the low $4m$ bits of both pairs.

For the jump put $F_0=0$, $F_1=1$, $F_{j+2}=14F_{j+1}-F_j$. With $(f,g)=(F_m,F_{m-1})$,
```math
\begin{pmatrix}0&1\\-1&14\end{pmatrix}^{m}
=\begin{pmatrix}-g&f\\-f&14f-g\end{pmatrix}.
```
Squaring gives $(F_{2m},F_{2m-1})=(f(14f-2g),f^2-g^2)$. For the integer pair called $(a,b)$ in the code, the three products apply the matrix, giving $(p-q,15p+q-r)$. The mask reduces modulo the new scale.

**Error bound.** Use the larger of the two circular distances as the error of a pair. One step multiplies this error by at most $15$. The starting square root is rounded down, so the initial error in the pair is at most $13/(Q\,16^N)$. For any output its contribution is at most $13/Q$. Each truncation at the start of a block of length $m$ contributes at most $15^m/(Q\,16^m)\le1/Q$ to a value in that block. There are $17$ splits along a path from $2^{22}$ to $32$. The final shift costs at most another $1/Q$, so the integer $x$ is within $32$ of $Qs_j$ on the circle of circumference $Q$.

The integer endpoints $L,U$ differ from the scaled true endpoints by at most $16$ and $1$, respectively. Both are far from the cut at zero. Testing that $x$ is more than $64$ from each endpoint therefore certifies the classification. The two integer divisions for each displayed phase check that both ends of its error interval give the same twelve digits.

The following standalone Python program uses only integer arithmetic. Keep assertions enabled. A run on 64-bit CPython 3.13 took about 95 seconds with a peak working set of 67 MiB. It found 175,001 hits in the tested prefix.

```python
from functools import cache
from math import isqrt

N = 1 << 22
Q = 1 << 64
U = isqrt(2*Q*Q) - Q
L = 7*Q - 16*U
hits = bytearray(N)

@cache
def pair(m):
    if m == 1:
        return 1, 0
    f, g = pair(m//2)
    return f*(14*f-2*g), (f+g)*(f-g)

def scan(i, n, a, b):
    if n <= 32:
        mask = (Q << (4*n)) - 1
        for j in range(i, i+n):
            x = a >> (4*n)
            assert min(abs(x-L), abs(x-U)) > 64
            hits[j] = L < x < U
            if 3471756 <= j <= 3471761:
                y = (x-32)*10**12 // Q
                assert y == (x+32)*10**12 // Q
                print(j, y)
            a, b = b, (14*b-a) & mask
        return
    m = n//2
    f, g = pair(m)
    p, q = f*b, g*a
    r = (f+g)*(a+b)
    mask = (Q << (4*m)) - 1
    scan(i, m, a >> (4*m), b >> (4*m))
    scan(i+m, m, ((p-q) >> (4*m)) & mask,
         ((15*p+q-r) >> (4*m)) & mask)

M = Q << (4*N)
A = isqrt(18 << (2*(4*N+64)))
scan(0, N, A % M, (13*A) % M)
assert [hits.find(bytes([1])*j) for j in range(1, 6)] == [
    8, 431, 18305, 3471757, -1]
assert sum(hits) == 175001
```
