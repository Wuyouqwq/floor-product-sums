# How often does the exact optimizer count set a record?

Order the positive integer targets $M$ increasingly. Let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$ and $N(M)$ the number of exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. If [no exact optimizer exists](../01-minimum-sum/when-exact-optimizers-do-not-exist.md), $N(M)=0$. We count a record only when $N(M)$ **strictly exceeds every previous count**.

For example, $N(17)=N(18)=4$, and only $M=17$ sets a record. The number of records for targets up to $X$ is $\Theta(X^{1/4})$, but dividing this number by $X^{1/4}$ does not give a constant limit. For record heights see the [three-term expansion of the logarithm of the maximal count](three-term-asymptotic-for-the-log-maximum.md).

## All records up to 10,000

There are 24 records. Each row lists targets $M$ from left to right, with $N(M)$ in parentheses.

| Record numbers | First | Second | Third | Fourth |
|---|---:|---:|---:|---:|
| 1 to 4 | 1 (1) | 2 (2) | 17 (4) | 59 (9) |
| 5 to 8 | 111 (11) | 158 (29) | 382 (42) | 444 (74) |
| 9 to 12 | 677 (115) | 787 (176) | 1,192 (194) | 1,227 (241) |
| 13 to 16 | 1,337 (602) | 2,503 (1,161) | **2,711 (1,357)** | **2,712 (1,480)** |
| 17 to 20 | **3,489 (2,327)** | **3,490 (2,495)** | 4,567 (4,053) | 4,972 (6,155) |
| 21 to 24 | 6,242 (8,760) | 7,402 (10,754) | 7,758 (11,485) | 8,934 (40,265) |

[2,711](../../reader.html#score/2711) and [2,712](../../reader.html#score/2712) both have minimum sum $53\sqrt2$ and set records at consecutive targets. The second such pair is 3,489 and 3,490, both with minimum sum $60\sqrt2$. These examples show that a record target need not be the left endpoint of a plateau of $g$.

## Number and spacing of records

**For sufficiently large targets, every record occurs at the left endpoint of a plateau with integral minimum sum.** Write $M_i$ for the target setting record number $i$ and $k_i=g(M_i)$ for its minimum sum. Then
```math
\boxed{\begin{aligned}
k_{i+1}-k_i&=k_i^{1/2+o(1)},\\[0pt]
M_{i+1}-M_i&=M_i^{3/4+o(1)},\\[0pt]
\#\{i:M_i\le X\}&=X^{1/4+o(1)} .
\end{aligned}} \tag{1}
```
Here $o(1)$ occurs in the exponent. For instance, the first line says that for any $\epsilon>0$ every sufficiently late gap lies between $k_i^{1/2-\epsilon}$ and $k_i^{1/2+\epsilon}$. Section 2 proves all three lines. A [sharper count](../proofs/04-asymptotics-and-sampling/record-frequency-and-spacing.md) strengthens the third to the two-sided constant bounds stated above and shows that the empirical distribution of gaps scaled by $M_i^{3/4}$ also varies with the cutoff.

**An open question about individual gaps.** The two-sided constant bounds for the total number of records do not yet show that consecutive record minimum sums always differ by an amount between two fixed positive multiples of $\sqrt{k_i}$.

**Records become rarer and their relative gains tend to zero.** Write $R_i=N(M_{i+1})/N(M_i)-1$ for the relative gain. Every gain satisfies $0<R_i\le M_i^{-1/12+o(1)}$. Moreover, outside a vanishing fraction of records,
```math
R_i=M_i^{-1/12+o(1)}. \tag{2}
```
More precisely, for each fixed $\epsilon>0$ the proportion of gains below $M_i^{-1/12-\epsilon}$ tends to zero. The theorem gives no threshold beyond which it always applies, so the table above still requires computation at every target.

## 1. Locating a record by a single integer

Write $F(k^-)$ for the maximum, under $T(x)<k$, of $\Phi(x)$. For each positive integer $k$ define
```math
m_k=F(k^-)+1,\qquad L_k=k(k-2)-2m_k,\qquad c=2\sqrt2-2 .
```
Consider only $k$ with $g(m_k)=k$. Then $m_k$ is the left endpoint of the plateau with minimum sum $k$. All sufficiently large integers satisfy this condition, by the [error distribution for the minimum sum](../../01-bounds/error-distribution.md). Distinguish the plateau endpoint $m_k$ from the target $M_i$ setting record number $i$.

Why use $L_k$? If $\ell_k=\binom k2-m_k$, then $L_k=2\ell_k-k$, precisely the [counting parameter for half-integral solutions](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). The plateau length varies with $k$. The farther apart its endpoints, the more likely half-integral solutions with a nonintegral entry are to predominate at the left endpoint. For the last record up to 10,000, for instance, $k=135$, $m_k=8{,}934$, $\ell_k=111$ and $L_k=87$. It has 13,782 integral solutions and 26,483 half-integral solutions with a nonintegral entry.

For a cutoff $X$ maximize $L_k$ over all $m_k\le X$, breaking ties by the largest $k$. **For sufficiently large $X$ the resulting $m_k$ is the unique target attaining the global maximum count.** Thus we need only maximize $\Phi(x)$ subject to $T(x)<k$, avoiding comparisons of enormous partition counts. The cutoff must be $m_k\le X$. Using $k\le\sqrt{2X}$ would miss boundary candidates. For example, when $X=8{,}934$, $135>\sqrt{2X}$.

Write $Y=\sqrt{2X}$. For sufficiently large $X$, the [record location theorem](adjacent-ratios-and-records.md) places every record target at the left endpoint of a plateau with integral minimum sum. By the [half-integral count](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md),
```math
N(m_k)=P_k((k+L_k)/2)+H(L_k).
```
The first term counts integral solutions, the second half-integral solutions with a nonintegral entry. By the [proof of the global maximum theorem](three-term-asymptotic-for-the-log-maximum.md), $k\le Y+O(1)$, $L_k\le ck+O(1)$ and some candidate satisfies $L_k=cY-o(Y)$. The logarithm of the integral count is at most $C(2Y)^{1/3}+O(\log Y)$, with $C=3(A/2)^{2/3}$ and $`A=\sqrt\pi\,\zeta(3/2)/2`$. At maximal $L$ the half-integral count has logarithm $C(4cY)^{1/3}+o(Y^{1/3})$. Since $4c>2$, every integral count is exponentially smaller.

By the [successive ratio theorem combining both parities](../proofs/04-asymptotics-and-sampling/monotonicity-by-parity.md),
```math
\frac{H(L+1)}{H(L)}-1\sim 4\left(\frac{A}{8L}\right)^{2/3}.
```
Thus even a lead of 1 in the maximal $L$ gives a surplus of half-integral solutions exceeding the entire integral count of any candidate. For equal $L$, larger $k$ increases $(k+L)/2$. Truncating the numerator sum in the integral partitions costs only an exponentially small relative error on both sides. [Equation (10) of the successive ratio theorem](adjacent-ratios-and-records.md) or its untruncated version gives strict growth. Thus even a tie in $L$ yields a unique maximizing target.

## 2. Why consecutive record minimum sums differ on the square-root scale

Let $`\{x\}`$ denote the fractional part and $`\|x\|`$ distance to the nearest integer. Write
```math
u_k=1-\{k\sqrt2\},\qquad a_j=\sqrt{2j}-j/2 .
```
The maximum from the six types of baseline vectors differs from $F(k^-)$ by at most 3. For vectors of sum strictly below $k$, using denominator $\sqrt j$ for each $j=2,3,5,6,7$ gives
```math
L_k\le ck-\frac{2k}{\sqrt j}(a_j-\{k\sqrt j\})+O(1). \tag{3}
```
In particular $`L_k\le ck-\sqrt2\,k u_k+O(1)`$. Taking the minimum of these five right sides and the candidate $k+O(1)$ for $j=1$ gives accuracy $O(1)$. These formulas use only $`2H_j(\lfloor k\sqrt j\rfloor)=k^2-(\sqrt j+2\{k\sqrt j\}/\sqrt j)k+O(1)`$.

**Every short interval contains a suitable candidate.** The short-interval lemma in [Section 2 of the maximum proof](three-term-asymptotic-for-the-log-maximum.md) allows $\rho$ to be replaced by any fixed $1<\rho<2$. In that proof a distance below $|n|^{-\rho}$ gives a product of three linear forms below $|n|^{1-\rho}$, still satisfying the hypotheses of [Schmidt's subspace theorem](https://pub.math.leidenuniv.nl/~evertsejh/dio12-7.pdf#page=2). In the frequency sum $R\log R$ is still $O_\rho(R^\rho)$.

Given a sufficiently small constant $\eta>0$ take interval length $B=Y^{1/2+\eta}$ and window width $b=Y^{-1/2+\eta}$, and choose $\rho>1$ close enough to 1 that $Bb^\rho\to\infty$. Then $[Y-B,Y]$ contains an integer $k$ satisfying $u_k<b$, with each of the other four fractional parts exceeding its respective $a_j$. Thus $m_k\le\binom k2\le X$ and $L_k\ge cY-O_\eta(Y^{1/2+\eta})$. By Section 1 and (3), at cutoff $X$ the minimum sum $k$ attaining the current record must satisfy
```math
|k-Y|\ll_\eta Y^{1/2+\eta},\qquad u_k\ll_\eta Y^{-1/2+\eta}. \tag{4}
```

**Upper bound.** Applying (4) at $X=M_{i+1}-1$ and $X=M_{i+1}$ gives a difference of $O_\eta(k_i^{1/2+\eta})$ between consecutive record minimum sums.

**Lower bound.** Write $r=k_{i+1}-k_i>0$. Both $k_i\sqrt2$ and $k_{i+1}\sqrt2$ have fractional parts close to 1, so $`\|r\sqrt2\|\ll_\eta k_i^{-1/2+\eta}`$. With $s$ the nearest integer, taking a difference of squares gives $|2r^2-s^2|\ge1$, hence $`\|r\sqrt2\|\gg1/r`$. This yields $r\gg_\eta k_i^{1/2-\eta}$.

Now $m_k=k^2/2+O(k)$ gives $M_{i+1}-M_i\sim k_i r$. Bound the number of records in each $[U,2U]$ using the upper and lower gap estimates, then sum over dyadic intervals to obtain (1).

## 3. Upper bound and typical size of the relative gain

For two successive records let the earlier minimum sum be $k=k_i\in[U,2U]$ and the later one $k'=k+r$. The ordering from Section 1 and (4) give
```math
0\le L_{k'}-L_k\ll_\eta U^{1/2+\eta}.
```
If the difference is positive, multiply successive ratios of $H$. The exponentially small error from the integral branch is negligible, so
```math
R_i\sim4\left(\frac{A}{8ck}\right)^{2/3}(L_{k'}-L_k). \tag{5}
```
If the difference is zero, the relative gain itself is exponentially small. This proves the upper bound for all relative gains.

We show that for any small constant $0<\delta<1/4$ only a vanishing fraction of consecutive record pairs have $L_{k'}-L_k<U^{1/2-\delta}$. Take $0<\eta<\delta/12$.

**Removing the few candidates constrained by other denominators.** By (3) and (4), if the record parameter $k$ satisfies (4) and $j=2$ does not attain the maximum among baseline vectors, some $j=3,5,6,7$ satisfies
```math
|\{k\sqrt j\}-a_j|\ll_\eta U^{-1/2+\eta}.
```
The linear coefficient for $j=1$ has a fixed gap from the optimum, ruling out that case. For two candidates constrained by the same $j$ their difference $q>0$ makes both $`\|q\sqrt2\|`$ and $`\|q\sqrt j\|`$ of order at most $O_\eta(U^{-1/2+\eta})$. By the subspace theorem,
```math
\max(\|q\sqrt2\|,\|q\sqrt j\|)\gg_\eta q^{-1/2-\eta}.
```
Indeed, apply the forms $x,\sqrt2x-y,\sqrt jx-z$ to $q$ and the two nearest integers. Infinitely many violations would put infinitely many points in a rational plane. Dividing by $q$ and passing to the limit contradicts rational linear independence of $1,\sqrt2,\sqrt j$. Thus $q\gg_\eta U^{(1-2\eta)/(1+2\eta)}$, and each $j$ excludes at most $O_\eta(U^{4\eta})$ candidates. Removing all consecutive pairs with one of these endpoints has the same order of cost.

**Counting pairs whose relative gain is too small.** Both remaining endpoints satisfy $`L_k=ck-\sqrt2\,k u_k+O(1)`$. Put $z=u_{k'}-u_k$. Then $z$ equals an integer minus $r\sqrt2$, $|z|\ll U^{-1/2+\eta}$, and
```math
L_{k'}-L_k=cr-\sqrt2\,kz+O_\eta(U^{2\eta}).
```
We know $U^{1/2-\eta}\ll r\ll U^{1/2+\eta}$. The fractional parts for distinct $r$ are separated by at least a constant times $U^{-1/2-\eta}$. Thus only $O_\eta(U^{2\eta})$ values of $r$ need checking, each $r$ determining $z$ uniquely.

If the difference is below $U^{1/2-\delta}$, then $|cr-\sqrt2 kz|\ll U^{1/2-\delta}$, so $z\gg U^{-1/2-\eta}$ and is positive. For fixed $r$, $k$ must lie in an interval of length $O_\eta(U^{1-\delta+\eta})$. The lower bound on the spacing of consecutive record minimum sums allows at most $O_\eta(U^{1/2-\delta+2\eta})$ starting points. Including all $r$ and the pairs removed above gives a total of
```math
O_\eta\bigl(U^{1/2-\delta+4\eta}+U^{4\eta}\bigr)
=o\bigl(U^{1/2-\eta}\bigr).
```
This is a vanishing fraction of the records in the same interval. Summing over dyadic intervals and substituting into (5) proves (2).

## 4. When are records especially close to the theoretical upper bound?

Write $\Delta(X)=4cY-4\max_{m_k\le X,\ g(m_k)=k} L_k$. For every $\epsilon>0$ infinitely many $X$ satisfy $|\Delta(X)|=O_\epsilon(Y^\epsilon)$. Indeed, apply the short-interval lemma of Section 2 on $[U/2,U]$ with window $U^{-1+\epsilon}$ and $\rho$ again sufficiently close to 1. This makes the fractional part of $k\sqrt2$ extremely close to 1 while meeting the other four conditions. For this $k$ take $X=m_k$. Then $Y=k+O(1)$ and (3) gives the claim. The frequency sum in the lemma works equally well at length $U/2$.

Conversely, for $Y\in[U,2U]$, if $\Delta(X)\le b\sqrt U$ then $|Y-k|\ll b\sqrt U+1$ and $u_k\ll b/\sqrt U+1/U$. Spacing of $`\{k\sqrt2\}`$ allows only $O(b\sqrt U+1)$ such values of $k$. Each covers a $Y$ interval of length $O(b\sqrt U+1)$. For sufficiently small fixed $b>0$ their total length is less than $U/2$, insufficient even to cover all $Y=\sqrt{2X}$ arising from integer targets since successive samples are spaced by $O(1/U)$. Hence
```math
\liminf_{X\to\infty}\frac{\Delta(X)}{\sqrt Y}=0,\qquad
\limsup_{X\to\infty}\frac{\Delta(X)}{\sqrt Y}>0.
```
Combining these two statements with the [next term of the count](../proofs/04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations) shows that the arithmetic fluctuations in the logarithm of the peak cannot be replaced by a fixed constant times $Y^{-1/6}$.

## Recomputing records up to 10,000

Run this Python code from the project root. It computes the minimum sum once per plateau but evaluates $N(M)$ at every target, so it detects records set at the second target on a plateau as well.

~~~python
import sys
sys.path.insert(0, "lab")
from math_ai.theory.prices import query, label
from math_ai.theory.counts import count

records = []
m = 1
while m <= 10000:
    info = query(m)
    for t in range(m, min(info[1], 10000)+1):
        n = count(t, info)
        if not records or n > records[-1][1]:
            records.append((t, n, label(info[2]), m))
    m = info[1]+1
print(len(records), records)
~~~

[Exact optimizer count at a given target](../02-counts-and-inverse-questions/counting-exact-optimizers.md) · [Record location theorem](adjacent-ratios-and-records.md) · [Conjectures and progress](../../conjectures-and-results.md)
