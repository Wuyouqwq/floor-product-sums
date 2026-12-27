# A drop from 128 exceptions to 2 at adjacent targets with at most three distinct positive values

**For $1\le M\le10^{12}$, with at most three distinct positive values, the largest finite minimum number of exceptions is 128.** Exactly 21,358 targets attain this bound, beginning at $M=408{,}811{,}900{,}901$. The preceding and following targets on the same plateau require only 3 and 2 exceptions, respectively.

Consider only exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, ignoring permutations and zeros. Let $K_3(M)$ count those with at most three distinct positive values. In each such optimizer choose a most frequent positive value and delete all its occurrences. The number of positive entries left is the number of exceptions. Write $R_3(M)$ for its minimum over these optimizers. If $K_3(M)=0$, put $R_3(M)=\infty$. Thus in seeking the largest finite value we exclude targets without an exact optimizer and those requiring at least four distinct positive values.

The following three targets all have minimum sum $`639\,385\sqrt2`$.

| Target $M$ | Count $K_3$ with at most three distinct positive values | Minimum exceptions $R_3$ | A minimizing vector, with every listed entry divided by $\sqrt2$ |
|---:|---:|---:|---|
| [408,811,900,900](../reader.html#score/408811900900) | 489,598 | **3** | 638,100 copies of 2, plus 370, 1100 and 1100 |
| [408,811,900,901](../reader.html#score/408811900901) | 133 | **128** | 630,530 copies of 2, 73 of 165 and 55 of 103 |
| [408,811,900,902](../reader.html#score/408811900902) | 654,292 | **2** | 638,265 copies of 2, plus 966 and 1274 |

Only one of the 133 solutions in the middle row has 128 exceptions. Increasing the target by 1 raises the count to more than 4,919 times its previous value. See the [relation between counts and minimum exceptions](../03-unrestricted-dimension/05-few-distinct-values/ratios-at-adjacent-targets.md).

Allowing four distinct positive values reduces the minimum for the middle target to just three exceptions. One exact optimizer has 638,002 copies of 2 and one each of 881, 895 and 990 as numerators, again with denominator $\sqrt2$. It has exactly four distinct positive values, and the minimum number of exceptions has decreased by 125.

**The proof has three steps.** We first give the lower bound for the middle row and prove uniqueness at equality. We then use six deficit tables to exclude any larger finite value for $M\le10^{12}$, and finally identify all targets attaining 128. For each such $M$, the targets $M-1,M,M+1$ lie on a single plateau and their respective values of $R_3$ are 3, 128 and 2. As the target limit increases without restriction, the [largest finite value grows without bound](../03-unrestricted-dimension/proofs/05-values-and-exceptions/maximum-exception-count.md).

## Parity restrictions at the middle target

Let $T=n\sqrt2$. A vector of $n$ copies of $\sqrt2$ gives $\Phi=n(n-1)$. Write the deficit as $h=n(n-1)-M$. From top to bottom the values of $h$ in the table are 637,940, 637,939 and 637,938.

By the [lattice partition formula](../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) every exact optimizer for these three targets lies on the $1/\sqrt2$ lattice, so each coordinate can be written as $b/\sqrt2$. The main numerator is 2. The number of odd numerators is even, say $2q$. The deficit $h$ has three contributions.

- Each even numerator $2a$ contributes $a(a-1)$.
- Each odd numerator $2a+1$ contributes $a^2$.
- Interactions among odd numerators contribute an additional $q(q-1)$.

First suppose the mode has numerator 2. We exclude other modes below. Both the contributions of even numerators and $q(q-1)$ are even. If there is only one distinct odd numerator, it occurs an even number of times and again contributes an even amount. **If $h$ is odd, the cap of three distinct positive values forces exactly two different odd numerators besides 2, each with odd multiplicity.** Denote them by $2a+1,2b+1$ with respective multiplicities $v,u$, where $u\le v$. Thus

```math
 h=q(q-1)+v a^2+u b^2,\qquad
 u+v=2q,\quad u,v\text{ are positive odd integers}.\tag{1}
```

Substitute $`h=637\,939`$. For $1\le q\le64$, up to interchanging the two numerators the only solution is
```math
(q,u,v,a,b)=(64,55,73,82,51).
```
Thus at least $2q=128$ exceptions are necessary, and the bound is attained. For given $q$ enumerate $u,a$ in turn and test whether the remainder divided by $u$ is an integer square. The program below performs the complete check.

### Excluding other modes

Suppose a solution for one of the three targets has only $e\le128$ entries remaining after removal of all copies of a mode $x$. Write the sum as $T=n\sqrt2$ and put
```math
\Delta=T^2-2M=2n+2h=\sum x_i^2+2\sum_{i \lt k}\{x_ix_k\}.
```
The exceptions sum to at most $\sqrt{128\Delta}<T/2$, so the entries equal to the mode sum to more than $T/2$. If $x^2$ were nonintegral, we could shrink every copy of $x$ slightly and scale the remaining entries by the reciprocal factor, decreasing $T$ without decreasing $\Phi$. See the [mode criterion](simultaneous-minima.md). Thus $x$ is an integral multiple of $\sqrt2$. If $x\ge\sqrt8$, applying $y^2-\sqrt8 y\ge-2$ to each exception $y$ gives
```math
 \Delta\ge\sqrt8 T-2e\ge4n-256 .
```
This contradicts $`n\ge639\,385`$ and $`h\le637\,940`$. Hence with at most 128 exceptions the mode must be $2/\sqrt2$. The argument also applies to the other targets with the same deficits considered below.

The [two-exception criterion](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-two-exceptions.md) gives the lower bounds at both neighbors directly. The number $`637\,938`$ lies strictly between $799\cdot798$ and $800\cdot799$, so one exception does not suffice. The factor 167 occurs exactly once in $`637\,940`$, and 67 exactly once in $`2\cdot637\,940+1`$. Both primes are congruent to 3 modulo 4, so neither number is a sum of two squares. Thus two exceptions cannot suffice at the left target. For the middle target, two exceptions would give at most three distinct positive values including the mode, contradicting the lower bound just proved. Hence even without a cap on distinct positive values at least three exceptions are needed.

## A uniform upper bound of 128 in the stated range

To bound the minimum number of exceptions from above, prescribe a main numerator and choose at most two other numerator values. If the actual mode differs from the prescribed value, counting relative to the actual mode can only lower the number of exceptions.

For $M\le381$, combining the [table of exact optimizers](exact-results-through-381.md) with the [selection program for individual targets](../lab/math_ai/theory/choices.py) gives a largest finite value of 6. For a positive offset of the minimum sum or a negative deficit, the [classification by minimum number of distinct positive values](../03-unrestricted-dimension/04-structure/minimum-number-of-distinct-values.md) and the [table of remaining entries](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-eight-exceptions.md) show that whenever an exact optimizer with at most three distinct positive values exists, one can attain at most eight exceptions under that restriction.

In the remaining cases the minimum sum is $T=p/\sqrt d$ with $p=dn+j$. The reference value is $H_d(p)=d\binom n2+nj$ and we put $h=H_d(p)-M\ge0$. For $M\le10^{12}$ a vector of $`1\,414\,215`$ ones is feasible, so $`T\le1\,414\,215`$. Also $\Delta\le\sqrt8 T-7/2$, hence
```math
2h=\Delta-\sqrt d\,T+j(d-j)/d
\le(\sqrt8-\sqrt d)T+d/4-7/2 .
```

The table rounds each upper limit on the deficit upward and allows some extra margin. Take main numerator $d$ and at most two other numerator values, temporarily ignoring their sum. For each $(d,j,h)$ first minimize the number of remaining entries, then maximize over all residues and deficits in the row.

| $d$ | Largest $h$ checked consecutively | Bound on remaining entries |
|---:|---:|---:|
| 1 | 1,292,900 | 31 |
| 2 | 1,000,020 | **128** |
| 3 | 775,300 | 39 |
| 5 | 419,000 | 31 |
| 6 | 268,000 | 80 |
| 7 | 129,300 | 18 |

Only $`(d,j,h)=(2,0,637\,939)`$ requires 128 remaining entries. The table includes parameters that do not occur at actual minimum sums. The bound of 128 is attained in an example, while the other rows are used only as upper bounds.

**Why is the sum of the remaining entries at most $T$?** The [theorem on completing partitions](../03-unrestricted-dimension/02-counts-and-inverse-questions/recurring-counts.md) and the [separate proof for the square-root-of-two lattice](../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) guarantee that copies of the main numerator can complete the sum. For integral minimum sums this can also be checked directly. When $T=k\ge128$, the sum $W$ of $e\le31$ exceptions satisfies $W^2\le e(2h+W)$. Since $h\le k-2$, the assumption $W\ge k$ would imply $W\le93$, a contradiction. For smaller integral sums use the [construction with coordinates 1, 2 and 3](../03-unrestricted-dimension/04-structure/minimum-number-of-distinct-values.md) directly. The total number of positive entries is then itself less than 128.

**Enumeration formula.** Besides the main numerator take at most two other numerators $a,b$ with respective multiplicities $v,u$ satisfying $v\ge u\ge0$. When $u=0$ use only the first. Put $j=(va+ub)\bmod d$. Then
```math
\begin{aligned}
2dh={}&v a(a-d)+u b(b-d)+j(d-j)\\[0pt]
 &+v(v-1)(a^2\bmod d)+u(u-1)(b^2\bmod d)\\[0pt]
 &+2uv(ab\bmod d).
\end{aligned}
```
Enumerate in order of $v+u=1,\ldots,128$. First fix the residues. Start each numerator at the smallest corresponding positive integer and skip the main numerator. For $u>0$ replacing $b$ by $b+d$ strictly increases the corresponding $h$ on the right by $ub$, so stop as soon as it exceeds the upper limit. When $u=0$ there is no need to enumerate $b$. The same reasoning applies to $a$. Each parameter combination first appears with the fewest remaining entries. Record $j=h=0$ separately with zero entries. The [full source code](../lab/native/joint/three_limits.cpp) requires no external data and stores no intermediate tables on disk.

## All targets attaining the bound

By the table we need only test $`M=n(n-1)-637\,939`$. The estimate from the preceding plateau on the square-root-of-two lattice gives $M\ge(n-1)^2+3$, so $`n\ge637\,943`$. Also $M\le10^{12}$ gives $n\le10^6$. Checking $g(M)=n\sqrt2$ individually yields 21,358 admissible values of $n$, with minimum 639,385 and maximum 999,998. The last example is [M = 999,994,362,067](../reader.html#score/999994362067).

For every such $M$ the plateau also contains $M-1$ and $M+1$. Even the smallest $n$ exceeds $h$ by 1,446, so the two extra solutions off the lattice that are possible only at $h=n-4$ cannot occur. As $n$ increases we need only increase the multiplicity of numerator 2 in each row of the table. The minimality proof still applies.

**This family occurs infinitely often.** Fix $h$. Requiring a plateau of minimum sum $n\sqrt2$ to cover the prescribed deficit as well shifts the comparison boundaries by only $O_h(1/n)$. By the spacing estimate for quadratic irrationals in the [proof of plateau frequencies](../01-bounds/frequencies-and-counting-errors.md), at most $O_h(\log X)$ targets are affected. For denominator parameter 2, residue 0 and zero offset, the [frequency formula](plateau-and-mixed-radical-frequencies.md) gives the following count up to $X$ of occurrences where the prescribed deficit and both neighboring targets lie on one plateau.
```math
 \left(1-\frac{\sqrt2-1}{2}\right)\sqrt X+O_\epsilon(X^\epsilon).
```
The error constant depends on $h$, so the leading term cannot be used directly to approximate the count at $X=10^{12}$. Beyond this range other deficits may also give $R_3=128$. This formula counts only the family studied here.

## Verification

**Checking the opening three targets.** Run the following in the project root. The option `--three` computes $K_3$, and `--choices` computes the minimum number of exceptions for caps of 1 through 4 distinct positive values. There is no need to list all solutions without a cap.

~~~powershell
python -B -X utf8 lab/math_ai/theory/prices.py 408811900900 408811900901 408811900902 --three --choices
~~~

**Checking uniqueness and frequency.** Run the Python code below in the project root. It first checks (1), then filters $n$. Let `best` be the maximum of $\Phi$ attainable by the six basic constructions under $T<n\sqrt2$. We know that [the maximum over all vectors exceeds this by at most 3](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md). If `best` already reaches $M$, reject the parameter. If `best` plus 3 is still less than $M-1$, all three targets must lie on one plateau. Use the full formula for the remaining boundary cases. There should be 21,358 admissible parameters. The program also prints the smallest and largest parameters and the exception counts for the three adjacent targets corresponding to each.

~~~python
import sys
sys.path.insert(0,'lab')
from math import isqrt
from math_ai.theory.prices import H,query,grid
from math_ai.theory.choices import choices,exceptions
h=637939
roots=[]
for t in range(1,65):
    z=h-t*(t-1)
    for u in range(1,t+1,2):
        v=2*t-u
        for a in range(1+isqrt(z//v)):
            b=isqrt((z-v*a*a)//u)
            if v*a*a+u*b*b==z and (v>u or a<b):
                roots.append((t,u,v,a,b))
assert roots==[(64,55,73,82,51)]
win=[]
for n in range(h+4,1000001):
    m=n*(n-1)-h
    best=max([(n-1)**2]+[H(d,isqrt(2*d*n*n)) for d in (1,3,5,6,7)])
    if best>=m:continue
    if best+4>=m:
        start,end,cost,reps=query(m)
        if grid(cost)!=(2,2*n):continue
        assert start<m
    win.append(n)
print(len(win),win[0],win[-1])
assert (len(win),win[0],win[-1])==(21358,639385,999998)
for n in (win[0],win[-1]):
    m=n*(n-1)-h
    result=[exceptions(choices(i)[1][2]) for i in (m-1,m,m+1)]
    print(m,result)
    assert result==[3,128,2]
~~~

**Checking the upper bound over the entire range.** The preceding code filters only a specific deficit. To rule out finite values above 128 at other deficits, verify the uniform bounds for all six denominators. Run these two lines in PowerShell in the project root with g++ available and assertions enabled. Each output line gives the range for one denominator, the maximum and the number of parameter combinations attaining 128. Only $d=2$ has `hits_at_128` equal to 1. None of these checks requires the historical archive.

~~~powershell
g++ -O3 -std=c++17 lab/native/joint/three_limits.cpp -o "$env:TEMP\math-ai-three-limits.exe"
& "$env:TEMP\math-ai-three-limits.exe"
~~~

[Abrupt changes in minimum exceptions at three consecutive targets](../03-unrestricted-dimension/05-few-distinct-values/spikes-in-minimum-exceptions.md) · [Distinct positive values and exceptions at M = 514](../03-unrestricted-dimension/04-structure/fewest-values-at-minimum-exceptions.md)
