# When five is not enough on an integer plateau

Let $P(h)$ count partitions of $h$ into $1,3,6,10,\ldots$, and let $N(M)$ count the exact optimizers at target $M$ in unrestricted dimension, up to permutation and zeros. Write
```math
g_+(h)=\min\{N(M)-P(h):M\ge1,\ N(M)>P(h)\}.
```
The [bound of twelve](gaps-after-triangular-partition-counts.md) uses integer minimum sums $k$ and targets $M=\binom k2-h$. How far apart must two exceptions to the smaller bound of five be?

**For any two indices $h\lt h'$ with $g_+(h),g_+(h')>5$,**
```math
\boxed{\frac{h'}h\ge
\frac{20\,057\,446\,674\,355\,970\,889}{11\,749\,380\,235\,262\,596\,086}
=1.70710678118\ldots .}
```
If both gaps exceed 8, the lower bound increases to $5.82842712474\ldots$. We obtain these bounds by classifying exactly when the construction at deficit $h$ needs more than five.

For $h\ge6$ define $G(h)$ by the same minimum as $g_+(h)$, restricted to targets with $g(M)=k$ an integer at least 12 and $\binom k2-M=h$. Here $g(M)$ is the minimum sum at target $M$. Thus $g_+(h)\le G(h)$. The ratio bounds are sharp for $G$. **Whether $g_+(h)>5$ ever occurs remains open.** A different deficit or a noninteger minimum sum could give a closer count at any one of the exceptional indices.

## 1. Three sequences and one fractional part

Put $a=\sqrt2-1$, $b=\sqrt3-3/2$ and $`y=\{2h\sqrt3\}`$, where braces denote fractional parts. Define
```math
\begin{aligned}
(w_0,c_0)&=(1,1),&
(w_{n+1},c_{n+1})&=(7w_n-2c_n,\ 4w_n-c_n),\\[0pt]
A_n&=(w_n+1)/2,& B_n&=(c_n+1)/2,\qquad C_n=w_n+1 .
\end{aligned}
```
The first five $w_n$ are $1,5,29,169,985$ and the first five $c_n$ are $1,3,17,99,577$. Both satisfy $t_{n+2}=6t_{n+1}-t_n$.

**Theorem 1.** For $h\ge6$ the table gives necessary and sufficient conditions. Outside these three rows $G(h)$ is 2, 3 or 5.

| $G(h)$ | Required index, $n\ge0$ | Required interval for $y$ | First $h$ |
|---:|---|---|---:|
| 8 | $A_n$ or $B_n$ | $(2b,1/2)$ | $2\,584\,123\,765\,442$ |
| 11 | $C_n$ | $(0,3b-1/2)$ | $1\,311\,738\,122$ |
| 12 | $C_n$ | $(3b-1/2,b)$ | $15\,646\,814\,150\,613\,670\,132\,332\,870$ |

For example, to improve the uniform **global** upper bound from 12 to 11, it suffices to find a count between $P(h)+1$ and $P(h)+11$ at every index in the last row. At those indices the prescribed integer plateaus give none of these counts. For $0\le h\lt6$ the known [initial interval of attainable counts](../../02-counts-and-inverse-questions/why-54-never-occurs.md) gives $g_+(h)=1$.

## 2. Two ways for the first four choices to fail

Set $k=2h+z$ and $M=\binom k2-h$. By the [partition formula](counts-that-occur-twice.md) and [ordering of the corrections](../02-counts-on-a-plateau/the-only-repeated-correction.md), the positive corrections through 12, in increasing order, are exactly

| $z$ | 1 | $-1$ | 0 | $-2$ | $-4$ | $-3$ | $-5$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $N(M)-P(h)$ if $g(M)=k$ | 2 | 3 | 5 | 5 | 8 | 11 | 12 |

Assume $h\ge200$ until Section 5. Then $k\ge395$ and $h\le\lfloor k(\sqrt5-1)/2\rfloor-1$ throughout the table. By the [two comparisons theorem](two-square-roots-and-five-triples.md) we need exactly $M>H_m(p_m)$ for $m=2,3$, where
```math
p_m=\lfloor k\sqrt m\rfloor,\qquad r_m=p_m\bmod m,\qquad
2H_m(p_m)=\frac{p_m(p_m-m)+r_m(m-r_m)}m.
```
Write $`v_m=\{k\sqrt m\}`$, $a_2=a$, $a_3=b$ and $\eta=1/50$. A comparison fails if $v_m\lt a_m$ and passes if $v_m>a_m+\eta$. Indeed
```math
2(M-H_m(p_m))=z+\frac{2k(v_m-a_m)}{\sqrt m}
-v_m-\frac{v_m^2}m-\frac{r_m(m-r_m)}m .
```
The last three terms together lie between $-2$ and 0. A value less than 1 on the right cannot be a positive even integer.

For the boundary cases put $t=k-1$, $u=p_2-1$, $U=2p_3-3$ and $r=r_3$. Completing squares gives
```math
\begin{aligned}
D_2&=2t^2-u^2,& 2(M-H_2(p_2))&=\lceil D_2/2\rceil+z-1,\\[0pt]
D_3&=12t^2-U^2,&24(M-H_3(p_3))&=D_3-3+12z-4r(3-r).
\end{aligned}\tag{1}
```
In fact $t\sqrt2-u=v_2-a$ and $2t\sqrt3-U=2(v_3-b)$. Thus $D_m>0$ exactly when $v_m>a_m$. For $z=1$ this alone suffices to pass each comparison, since $9-4r(3-r)\ge1$.

Set $`x=\{2h\sqrt2\}`$. In the first four columns the failure intervals for the second comparison and the guaranteed successes for the first are as follows.

| $z$ | Failure for $\sqrt3$ requires $y$ in |
|---:|---|
| 1 | $(1/2-b,1/2)$ |
| $-1$ | $(1/2+b,1/2+2b+\eta)$ |
| 0 | $(0,b+\eta)$ |
| $-2$ | $(2b,3b+\eta)$ |

| Range of $x$ | Values of $z$ guaranteed to pass for $\sqrt2$ |
|---|---|
| $(0,a)$ | $1,-1$ |
| $(a,1-a)$ | $1,-2$ |
| $(1-a,2a)$ | $0,-2$ |
| $(2a,1)$ | $0$ |

Both tables follow by adding $z\sqrt m$ modulo 1. For example, in the middle two ranges $`v_2=\{x-2a\}=1+x-2a>1-a>a+\eta`$ at $z=-2$. Irrationality excludes all endpoints. The only overlapping failure intervals are those for $1,-2$, with intersection $(2b,1/2)$. In that intersection both comparisons for $\sqrt3$ do fail, since $1/2-2b\lt b$.

Consequently all four choices can fail only in the following two cases.

1. $a\lt x\lt1-a$ and $2b\lt y\lt1/2$. At $z=0$ the $\sqrt3$ comparison passes, so the $\sqrt2$ comparison must fail despite $x>a$. By (1) this requires $D_2=1$ or 2 at $t=2h-1$.
2. $2a\lt x\lt1$ and $0\lt y\lt b+\eta$. At $z=-1$ the $\sqrt3$ comparison passes, so the $\sqrt2$ comparison must fail despite $x-a>a$. Thus $1\le D_2\le4$ at $t=2h-2$. As $t$ is even, reduction modulo 8 leaves only $D_2=4$.

## 3. Why no extra interval survives rounding

The [Pell recurrences for the three equations](gaps-after-triangular-partition-counts.md#4-first-examples-where-all-four-initial-candidates-fail) give exactly $t=w_n,c_n,2w_n$ for $D_2=1,2,4$ respectively. Indeed $(u,t)$ starts at $(1,1),(0,1),(2,2)$ and advances to $(3u+4t,2u+3t)$. The second coordinates have the stated initial terms and recurrence. Thus case 1 requires $h=A_n$ or $B_n$, and case 2 requires $h=C_n$.

The only unsettled endpoint in case 2 is $b$. Suppose $y>b$ yet $z=0$ fails the $\sqrt3$ comparison. Here $t=2h-1=2w_n+1$. By (1),
```math
0\lt D_3\le3+4r(3-r),\qquad
D_3\equiv3+4r(3-r)\pmod{24}.
```
Hence $D_3$ is 3 or 11. Each is impossible.

- If $D_3=3$, then $3\mid U$. Writing $U=3v$ gives $(2t)^2-3v^2=1$. As in the [Pell equation for a gap of eight](a-gap-of-eight.md#3-a-necessary-and-sufficient-pell-condition), $2t+v\sqrt3$ is an odd power of $2+\sqrt3$ since the first coordinate is even. Thus $t$ starts at $1,13$ and satisfies $t_{j+2}=14t_{j+1}-t_j$. Every such $t$ is 1 modulo 4, whereas $2w_n+1$ is 3 modulo 4.
- If $D_3=11$, the recurrence for $w_n$ gives the repeating residues $1,5,1$ modulo 7. Thus $t\equiv3,4\pmod7$ and $U^2=12t^2-11\equiv6\pmod7$, impossible.

This proves that case 2 requires $0\lt y\lt b$. It remains to prove the converse and determine the smallest available correction. Take any of the stated Pell solutions with $u\ge0$. Then
```math
0\lt\delta=t\sqrt2-u=\frac{D_2}{t\sqrt2+u}\lt\eta .
```
In case 1 this gives $x=a+\delta$, and in case 2 it gives $x=2a+\delta$. In particular $p_2=u+1$ for the comparison at $k=t+1$, so (1) makes that comparison fail.

**Case 1.** Let $2b\lt y\lt1/2$. The choices $1,-2$ fail for $\sqrt3$, $0$ fails by the Pell equation and $-1$ has $v_2=\delta$. At $z=-4$ the phases are $2-3a+\delta$ and $1+y-4b$, each more than $\eta$ above its threshold. This gives $G(h)=8$.

**Case 2.** Let $0\lt y\lt b$. The choice $0$ fails for $\sqrt3$ and $-1$ fails by the Pell equation. At $z=1,-2,-4$ the first phases are $3a-1+\delta,\delta,1-2a+\delta$, all below $a$. At $z=-3$ the first phase is $1-a+\delta$ and the second is
```math
\{y-(3b-1/2)\}.
```
It exceeds $b+\eta$ for $y\lt3b-1/2$ and is less than $b$ for $y>3b-1/2$. Finally $z=-5$ always passes, with phases $2-3a+\delta$ and $3/2+y-5b$. This gives exactly the two remaining rows of Theorem 1.

## 4. Separation between exceptions

**Theorem 2.** For each threshold $s$ in the table let $h\lt h'$ be two indices at which $G$ exceeds $s$. The table gives the minimum possible ratio $h'/h$ and a pair attaining it.

| $s$ | Minimizing pair $(h,h')$ | Minimum ratio |
|---:|---|---|
| 5 | $(C_{25},B_{26})$ | $B_{26}/C_{25}$ |
| 8 | $(C_{33},C_{34})$ | $C_{34}/C_{33}$ |
| 11 | $(C_{302},C_{303})$ | $C_{303}/C_{302}$ |

Each ratio is therefore a lower bound when $g_+$ exceeds the same threshold at both indices.

For the first row put $R=1+1/\sqrt2$ and write $w_n=c_n+v_n$. The recurrence gives $c_n+v_n\sqrt2=(3+2\sqrt2)^n$, so $v_n>(c_n-1)/\sqrt2$ for $n\ge1$. From $n=2$ onwards,
```math
\frac{A_n-2}{B_n-2}=1+\frac{v_n}{c_n-3}>R,\qquad
\frac{C_n-2}{A_n-2}>2,\qquad
\frac{B_{n+1}-2}{C_n-2}
=2-\frac{c_n-1}{2(w_n-1)}>2-\frac1{2R}=R .
```
The last inequality also holds for $n=1$. Thus the candidates from $C_1=6$ onwards are ordered as written, and for every pair of exceptions
```math
\frac{h'}h>R-\frac{\sqrt2}{h}.
```
Up to $B_{26}$ the exceptions in order are $C_{12},C_{14},B_{17},C_{23},C_{25},B_{26}$. The last pair has the smallest ratio. For $h\ge B_{26}$ the lower bound just proved is already greater than $B_{26}/C_{25}$. Section 5 checks both comparisons using integers.

For the last two rows of the table only $C_n$ can occur. Write $\lambda=1+\sqrt2$. Then
```math
C_n=1+\frac{\lambda^{2n+1}+\lambda^{-2n-1}}{2\sqrt2}.
```
This positive sum of exponentials is strictly log-convex by Cauchy–Schwarz. Hence $C_{n+1}/C_n$ increases from 3 to the limit $3+2\sqrt2$. Skipping even one index gives a ratio at least 9. It suffices to find the first consecutive pair above each threshold, checked below.

**A bound on the number of exceptions.** The three sequences interact. In any two consecutive rows $n,n+1$ of the array $(A_n,B_n,C_n)$ at most three entries can have $G>5$. In particular
```math
\#\{0\le h\le H:g_+(h)>5\}
\le \frac{3\log H}{2\log(3+2\sqrt2)}+O(1).
```
To prove this let $\alpha,\beta,\gamma$ be the fractional parts of $2h\sqrt3$ at $A_n,B_n,C_n$ respectively, using primes for row $n+1$. As $`\gamma=\{2\alpha\}`$, an exception at $A_n$ requires $\gamma\in(4b,1)$, excluding $C_n$. Thus four exceptions would require both $B_n,B_{n+1}$ to be exceptional. The identities $c_n+c_{n+1}=4w_n$ and $w_n+w_{n+1}=2c_{n+1}$ give
```math
2\gamma\equiv\beta+\beta'+2b,\qquad
\gamma+\gamma'\equiv4\beta'\pmod1.
```
With $\beta,\beta'\in(2b,1/2)$ the first relation forces $\gamma\in(3b-1/2,b)\cup(3b,b+1/2)$, excluding $A_n$. To get four exceptions we need $C_n$, hence the first interval. The second relation now gives $\gamma'\in(7b-1,3/2-3b)\subset(b,4b)$, excluding both $A_{n+1}$ and $C_{n+1}$. Grouping the rows in pairs proves the bound, since each sequence grows as a positive constant times $(3+2\sqrt2)^n$.

## 5. Integer checks

Run the following from [lab](../../../lab/README.md). For $6\le h\lt200$ it checks that the first four choices always suffice and that the table of exceptional indices contributes nothing. Above that range it checks the first examples and the separation bounds. It evaluates the phase tests by comparing floors. For instance, with $p=\lfloor2h\sqrt3\rfloor$, the inequality $y\lt b$ is equivalent to $\lfloor2(2h-1)\sqrt3\rfloor=2p-4$.

~~~python
from math import isqrt
from math_ai.theory.prices import H, grid, query

def good(h,z):
    k = 2*h+z
    if k < 12:
        return False
    m = H(1,k)-h
    if h < 200:
        return grid(query(m)[2]) == (1,k)
    return all(m > H(d,isqrt(d*k*k)) for d in (2,3))

def gap(h):
    return next(a for a,z in [(2,1),(3,-1),(5,0),(5,-2),(8,-4),(11,-3),(12,-5)]
                if good(h,z))

def exceptional(h, column):
    p = isqrt(12*h*h)
    if column in "AB":
        return 8 if (isqrt(3*(2*h-2)**2) == p-3 and isqrt(48*h*h) == 2*p) else 0
    if isqrt(12*(2*h-1)**2) != 2*p-4:
        return 0
    return 11 if isqrt(3*(2*h-3)**2) == p-6 else 12

assert all(gap(h) <= 5 for h in range(6,200))
w,c = 5,3
hits = []
C = [0]
for n in range(1,304):
    row = [(w+1)//2, (c+1)//2, w+1]
    for h,column in zip(row, "ABC"):
        if h < 6:
            continue
        g = gap(h)
        assert exceptional(h,column) == (g if g > 5 else 0)
        if g > 5:
            hits.append((h,column,n,g))
    C.append(g)
    w,c = 7*w-2*c, 4*w-c

hits.sort()
for value in (8,11,12):
    print(value, next(h for h,j,n,g in hits if g == value))
assert [(j,n,g) for h,j,n,g in hits if n <= 26] == [
    ("C",12,11), ("C",14,11), ("B",17,8),
    ("C",23,11), ("C",25,11), ("B",26,8)]
x,y = hits[4][0],hits[5][0]
assert (x,y) == (11749380235262596086,20057446674355970889)
assert all(b[0]*x >= a[0]*y for a,b in zip(hits[:5], hits[1:6]))
assert (x*(y-2))**2 > 2*(y*(y-x))**2
for threshold in (8,11):
    print(next(i for i in range(303) if min(C[i:i+2]) > threshold))
~~~
