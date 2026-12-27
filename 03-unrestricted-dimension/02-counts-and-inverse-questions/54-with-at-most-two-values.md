# Can there be 54 exact optimizers with at most two distinct positive values?

**Yes. The first example is [M = 1,360,159,208,100](../../reader.html#score/1360159208100), with minimum sum 1,649,340.** Each of these 54 optimizers has exactly two distinct positive values. Of the 50 integral solutions, 22 have least positive value 1 and 28 have least positive value 2. In the other four solutions the two values are 2 and a nonintegral half-integer.

First minimize the sum subject to $\Phi(x)\ge M$ over all finite-dimensional nonnegative real vectors, obtaining $g(M)$. Let $N$ count the exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, and let $K_r$ count those with at most $r$ distinct positive values. Ignore permutations and zeros. The table compares the first target giving 54 under each counting rule.

| Solutions counted | Least target $M$ giving 54 |
|---|---:|
| All exact optimizers, $N$ | [None](why-54-never-occurs.md) |
| At most three distinct positive values, $K_3$ | [2,038](../../reader.html#score/2038) |
| At most two distinct positive values, $K_2$ | [1,360,159,208,100](../../reader.html#score/1360159208100) |

More generally, $N=13$ occurs only once, whereas **every fixed nonnegative integer occurs as $K_2$ for a positive proportion of targets**. The [general proof](../proofs/06-restricted-counts/counting-with-at-most-two-values.md) uses divisibility relations among triangular numbers.

## Why does $K_2=58$ occur before $K_2=54$?

Over $1\le M\le10^6$ the count $K_2$ takes every value from 0 through 16, skips 17 and 18, and attains 19 only at [M = 403,920](../../reader.html#score/403920). Extending the range to $M\le10^{12}$ reveals another gap. Both 53 and 58 occur, but none of the four integers between them do.

The table lists all values $K_2\ge49$ attained from target 1 through the first occurrence of $K_2=54$. Each count is the sum of two divisibility counts and a small number of half-integral solutions with nonintegral entries. All three terms can fluctuate with $M$.

| $K_2$ | First $M$ | $g(M)$ | Number of targets through the first occurrence of $K_2=54$ |
|---:|---:|---:|---:|
| 49 | [148,599,079,860](../../reader.html#score/148599079860) | 545,160 | 21 |
| 50 | [185,951,636,640](../../reader.html#score/185951636640) | 609,840 | 21 |
| 51 | [369,214,461,000](../../reader.html#score/369214461000) | 859,320 | 13 |
| 52 | [369,214,294,680](../../reader.html#score/369214294680) | 859,320 | 3 |
| 53 | [677,725,836,480](../../reader.html#score/677725836480) | 1,164,240 | 3 |
| **54** | **[1,360,159,208,100](../../reader.html#score/1360159208100)** | **1,649,340** | **1** |
| 58 | [677,725,864,200](../../reader.html#score/677725864200) | 1,164,240 | 1 |

## Counting the 54 solutions in the first example by hand

Put $`k=1\,649\,340`$ and $`M=1\,360\,159\,208\,100`$. By the [unified formula](../01-minimum-sum/minimum-sum-formula.md) the plateau with $g(M)=k$ runs from $`1\,360\,159\,142\,899`$ to $`1\,360\,160\,393\,130`$. Set
```math
h=\binom k2-M=1\,185\,030,\qquad L=2h-k=720\,720 .
```

Using only 1 and 2 would require $h$ twos, but $2h>k$. If all entries were integers at least 3, the loss would be at least $k>h$. Thus an integral solution must contain 1 or 2. By the [criterion for at most two distinct positive values](../04-structure/minimum-number-of-distinct-values.md), every half-integral solution with nonintegral entries under the present restrictions must contain 2. These three classes are disjoint.

**1. Using 1 and $b$.** Merging $b$ ones into a single entry $b$ incurs a loss of $\binom b2$. Thus we need $h/\binom b2$ copies of $b$. Exactly 22 values $b\ge3$ satisfy the divisibility condition.
```math
\begin{gathered}
3,4,5,6,7,10,11,12,15,19,20,\\[0pt]
21,22,28,36,45,55,77,133,190,210,1540.
\end{gathered}
```
The largest corresponds to $`1\,185\,030=\binom{1540}2`$. Taking **one 1540 and all other entries equal to 1** gives exactly $\Phi=M$. This solution also has the fewest exceptional entries among the 54.

**2. Using 2 and an integer $b\ge3$.** With $u$ twos and $v$ copies of $b$ we have $2u+bv=k$ and $u+\binom b2v=h$. Eliminating $u$ gives $b(b-2)v=2h-k=L$. There are 28 values satisfying the divisibility condition.
```math
\begin{gathered}
3,4,5,6,7,8,9,10,11,12,13,14,15,20,\\[0pt]
22,24,26,28,30,35,42,44,65,72,90,132,156,182.
\end{gathered}
```

**3. Using 2 and a nonintegral half-integer $a+1/2$.** The latter must have even multiplicity, say $2v$. We require
```math
 L=v(v-2)+2va(a-1),\qquad
 (v,a)=(72,71),(198,42),(440,25),(728,12).
```
Enumerate only positive divisors $v\mid L$ with $v\le1+\sqrt{1+L}$ and check whether $(L/v-v+2)/2$ has the form $a(a-1)$. For example, the first solution has 144 copies of $71.5$ and 819,522 twos to complete the sum. Omitting this class would give only 50 solutions.

## Excluding every smaller target

Put $`K=1\,649\,340`$. By monotonicity of $g$, all targets up to and including the first example satisfy $g(M)\le K$.

1. The [small table for M ≤ 381](../../04-computations/exact-results-through-381.md) shows that the maximum of $N$ is just 29, attained at $M=158$. Beyond this range, for positive offsets or mixed radicals the [list of all optimizers at right endpoints](../proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) suffices. There are at most six.
2. For a minimum sum $p/\sqrt d$ with $d=2,3,5,6,7$ we have $h=H_d(p)-M\ge-2$. Also $M>H_d(p-1)$ gives $h\le\lfloor K/\sqrt d\rfloor+1$. Use the [criterion for at most two distinct positive values](../04-structure/minimum-number-of-distinct-values.md) to enumerate the multiplicity $v$ of the other numerator $b$. Temporarily ignoring whether the main numerator can complete the sum only enlarges the count. For the five denominators the respective upper bounds on the lattice counts are 30, 26, 28, 30 and 29. For $d=2$ there are at most two further solutions off the lattice, leaving the count below 49.
3. For an integral minimum sum $k$ we have $0\le h\le k-2$. The count in the first class depends only on $h$. Precompute it as $A(h)$, omitting $b=2$ for now. The second and third classes depend only on $L$. For $L>0$ write their combined count as $B(L)$. Over $1\le h,L\le K$ the two maxima are 29 and 35. For $L\le0$ there is at most one additional solution using 1 and 2 and at most two with nonintegral half-integers outside the first class. For $h=0$ there is only the all-ones vector. None of these cases can reach 49.
4. Hence only pairs of positive integers with $A(h)+B(L)\ge49$ need be considered. Recover $k=2h-L$ and $m=\binom k2-h$, then check $g(m)=k$. Each target has a unique minimum sum, so there is no double counting.

Even when all divisibility conditions hold, another lattice may admit a feasible vector of smaller sum. The final check is therefore essential. The first occurrences of the two counts have the same $L$, namely 720,720, giving 32 solutions containing 2. The first occurrence of $K_2=58$ has $`h=942\,480`$ and admits 26 further solutions by triangular divisibility, whereas the first occurrence of $K_2=54$ admits only 22.

### Reproducing the first occurrence

Run the code with Python in the project root. It prints the frequency of each count and $(m,k,h,L,A,B)$ for its first occurrence. The last five lines give upper bounds on the counts for the radical lattices.

~~~python
import sys
sys.path.insert(0,"lab")
from math import isqrt
from math_ai.theory.prices import grid, query, H
K=1649340
M=1360159208100
assert grid(query(M)[2])==(1,K)
assert query(M)[:2]==(1360159142899,1360160393130)
A,B=bytearray(K+1),bytearray(K+1)
for b in range(3,2+isqrt(2*K)):
    for col,q in ((A,b*(b-1)//2),(B,b*(b-2))):
        for h in range(q,K+1,q):
            col[h]+=1
for v in range(1,2+isqrt(K+1)):
    a=0
    while (L:=v*(v-2)+2*v*a*(a-1))<=K:
        if L>0:B[L]+=1
        a+=1
print("max A,B",max(A),max(B))
assert max(A)+3<49
# Check only pairs whose two column entries sum to at least 49.
from collections import defaultdict
V=defaultdict(list)
amax,bmax=max(A),max(B)
for L,b in enumerate(B):
    if b+amax>=49: V[b].append(L)
hits=defaultdict(list)
for h,a in enumerate(A):
    if a+bmax<49:continue
    for b,ls in V.items():
        if a+b<49:continue
        for L in ls:
            k=2*h-L
            if L>=h:break
            if k>K:continue
            m=k*(k-1)//2-h
            if m<=M and grid(query(m)[2])==(1,k):
                hits[a+b].append((m,k,h,L,a,b))
for r in sorted(hits):
    print(r,len(hits[r]),min(hits[r]))
assert hits[54]==[(M,K,1185030,720720,22,32)]
# Nonintegral minimum sum p/√d. Index h+2 counts lattice solutions with at most two distinct positive values.
for d in (2,3,5,6,7):
    N=isqrt(K*K//d)+1
    R=[bytearray(N+3) for j in range(d)]
    R[0][2]=1
    for b in range(2,2+isqrt(2*N//d)):
        q=d*b*(b-1)//2
        for h in range(q,N+1,q):
            R[0][h+2]+=1
    for r in range(1,d):
        for v in range(1,3+d*d//4+isqrt(2*d*N)):
            row=R[(r*v)%d]
            h=H(d,r*v)-v*(v-1)//2*(r*r//d)
            inc=v*r
            while h<=N:
                assert h>=-2
                row[h+2]+=1
                h+=inc
                inc+=v*d
    print(d,max(map(max,R)))
    assert max(map(max,R))+2<49
~~~

The reader can [expand the 54 solutions and check them individually](../../reader.html#score/1360159208100). To verify at the command line, run the following in the project root.

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 403920 677725864200 1360159208100 --choices
~~~

We have $K_3(2038)=54$. [Exactly 3 of these 54 solutions have at most two distinct positive values](../06-random-sampling/sampling-targets-or-optimizers.md). Thus a solution sampled uniformly from the 54 has at most two distinct positive values with probability $3/54=1/18$.
