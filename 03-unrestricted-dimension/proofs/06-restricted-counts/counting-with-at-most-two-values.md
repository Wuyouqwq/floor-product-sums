# Counting exact optimizers with at most two distinct positive values

Let $K_2(M)$ count exact optimizers with at most two distinct positive values. The coordinate sum $T(x)$ of such a vector equals the minimum sum $g(M)$, and the sum of the floored pairwise products $\Phi(x)$ equals the target $M$. Ignore permutations and zeros. Include optimizers with just one positive value and set the count to 0 if none qualify.

**Choose a target uniformly from the first $X$ targets and let $X\to\infty$.** The following intervals enclose the limiting proportions, with bounds rounded outward.

| $K_2(M)$ | All targets | Only targets with $K_2(M)>0$ |
|---|---:|---:|
| 0 | 42.808815% to 42.809028% | — |
| 1 | 31.158% to 31.166% | 54.48% to 54.50% |
| 2 | 11.309% to 11.338% | 19.77% to 19.83% |
| At least 3 | 14.68% to 14.73% | 25.68% to 25.75% |

**Both medians are one.** Among targets admitting such optimizers, more than half have exactly one, and the mean count is **2.03846**. Over all targets the mean is **1.165817538618**, and the variance lies between $2.7024$ and $2.7480$.

For every fixed nonnegative integer $r$, the targets satisfying $K_2(M)=r$ have positive density. More precisely, given $r\ge1$, there is a fixed deficit $h_r$ such that for **every sufficiently large integer $k$**, the maximal interval on which the minimum sum equals this integer (the plateau) has exactly $r$ such optimizers at that deficit,
```math
g\left(\binom k2-h_r\right)=k,\qquad K_2\left(\binom k2-h_r\right)=r.
```
The limiting distribution has finite moments of every fixed positive order, but all positive exponential moments diverge. An integer with many pairs of consecutive divisors yields a construction with many optimizers. See [records and tail probabilities](records-with-at-most-two-values.md) for stronger tail estimates.

## 1. Five examples with minimum sum 60

All five targets below have minimum sum 60. Under $T(x)<60$ the six basic constructions give maximum values of $\Phi(x)$ equal to $1711,1722,1717,1729,1704,1705$, respectively. By the [error bound for the minimum sum](../../../01-bounds/error-distribution.md), the maximum of $\Phi(x)$ over all vectors exceeds the largest of these six numbers by at most 3. At $T(x)=60$, sixty ones give an objective value of exactly $1770$.

The second column gives $h=1770-M$. Write $a^{[u]}$ for $u$ copies of $a$.

| $M$ | $h$ | Count | All qualifying optimizers |
|---:|---:|---:|---|
| 1739 | 31 | 0 | None |
| 1769 | 1 | 1 | $(1^{[58]},2)$ |
| 1737 | 33 | 2 | $(1^{[27]},3^{[11]})$, $(2^{[27]},3^{[2]})$ |
| 1764 | 6 | 3 | $(1^{[48]},2^{[6]})$, $(1^{[54]},3^{[2]})$, $(1^{[56]},4)$ |
| 1734 | 36 | 4 | $(1^{[24]},3^{[12]})$, $(1^{[36]},4^{[6]})$, $(1^{[51]},9)$, $(2^{[24]},3^{[4]})$ |

The 0 in the first row means $K_2=0$. For [M = 1739](../../../reader.html#score/1739), allowing up to three distinct positive values gives 29 optimizers. For example, 48 ones, one 5 and one 7 give deficit $\binom52+\binom72=31$.

To check the rows by hand, first list two sequences,
```math
T_b=\binom b2=3,6,10,15,21,28,36,\ldots,\quad
S_b=b(b-2)=3,8,15,24,\ldots,\qquad b\ge3.
```
Suppose the minimum sum is an integer $k$ and put $h=\binom k2-M$ and $L=2h-k$. For $h=0$ use only ones. For $h>0$ count integer optimizers in the following three cases.

- If $2h\le k$, take $h$ copies of 2 and fill the remaining sum with ones. This gives one optimizer, consisting entirely of 2s in the equality case.
- Each $T_b$ dividing $h$ gives one optimizer. Use $h/T_b$ copies of $b$ and fill the remaining sum with ones.
- If $L>0$, each $S_b$ dividing $L$ gives another optimizer. Use $L/S_b$ copies of $b$ and fill the remaining sum with 2s.

Indeed, integer optimizers satisfy $h=\sum_i\binom{x_i}2$. A minimum sum of $k$ implies $M>\binom{k-1}2$ and hence $h<k-1$. If every positive entry were at least 3, we would have $h\ge\sum_i x_i=k$, a contradiction. Thus 1 or 2 must occur. If 1 occurs, count using $h$. Otherwise use $L=\sum_i x_i(x_i-2)$, in which each 2 contributes zero.

For instance, at $M=1737$ both $h=33$ and $L=6$ are divisible by 3, the first term of each sequence, giving two distinct optimizers. At $M=1734$ the terms dividing $h=36$ are $3,6,36$, whereas only 3 divides $L=12$ in the second sequence. We must also use the [pointwise criterion](../../04-structure/minimum-number-of-distinct-values.md) to rule out half-integer optimizers with nonintegral entries. These would require $L=v(v-2)+2va(a-1)$ with $v\ge1,a\ge0$. Both negative examples lie below $-1$. For the other three, $L=2,6,12$, and checking $v=1,2,3,4$ gives no solutions.

## 2. Two divisibility counts determine the full distribution

Write $J_d(y)$ for the lattice proportions in the [distribution of the minimum sum error](../../../01-bounds/error-distribution.md) and put $`D=\{1,2,3,5,6,7\}`$. Take
```math
B=J_1(1/2)\approx0.059441557056,\qquad
A=\sum_{d\in D}J_d(0)/d^2-B\approx0.530897406885 .
```

First restrict the indices to $3\le b\le m$. Take the least common multiple of these $T_b,S_b$ and sample two residues $H,L$ independently and uniformly modulo that number. Letting $m$ tend to infinity gives the joint distribution of the two random counts
```math
U=\#\{b\ge3:T_b\mid H\},\qquad V=\#\{b\ge3:S_b\mid L\}.
```
These counts are independent of one another. Within either sequence the events for different indices can be dependent. For instance, $6\mid H$ implies $3\mid H$. The two reciprocal sums are 1 and $3/4$, respectively, so $U,V$ are almost surely finite.

Choose a row with the probability shown below to obtain a random variable $K$ describing the limiting distribution of the count.

| Probability | Count | Corresponding targets |
|---:|---:|---|
| $A$ | $1+U$ | Integer plateaus with $2h\le k$, or other lattices satisfying both residue conditions below |
| $B$ | $U+V$ | Integer plateaus with $2h>k$ |
| $1-A-B$ | 0 | Remaining targets |

Write $u_j=\Pr(U=j)$ and $v_j=\Pr(V=j)$, with the convention $u_{-1}=0$. Then for all $r\ge0$,
```math
\boxed{\lim_{X\to\infty}\frac{\#\{M\le X:K_2(M)=r\}}X
=(1-A-B)\mathbf1_{r=0}+A u_{r-1}+B\sum_{i=0}^r u_i v_{r-i}.}
\tag{1}
```
A zero count also occurs in the second row when $U=V=0$. Thus $\Pr(K=0)=1-A-B+B u_0v_0$, exactly the value $1-P$ from the [limiting distribution of the minimum number of exceptions with at most two distinct positive values](../05-values-and-exceptions/two-values-limit-law.md).

**Why the divisibility conditions can be counted separately.** On an integer plateau each index from Section 1 determines two positive values and their multiplicities. Even when both divisibility tests hold at the same index, the resulting optimizers differ, since their main entries are 1 and 2, respectively. For a nonintegral minimum sum $p/\sqrt d$, write $p=dn+j$ and $h=d\binom n2+nj-M$. If $j=0,d\mid h$, optimizers using $\sqrt d,b\sqrt d$ correspond exactly to $T_b\mid h/d$, and $b=2$ is always available. We temporarily omit boundary cases such as $h=0$, so both multiplicities are positive.

By the [same lattice and congruence calculation](../05-values-and-exceptions/two-values-limit-law.md), the two conditions for a nonintegral lattice contribute a factor $1/d^2$. In this case $h/d$ is uniform modulo every fixed modulus. On integer plateaus $(k,h)\mapsto(h,2h-k)$ is bijective modulo every integer, so the two sequences in the second row are independent. Other types of optimizers affect only $O(X^{7/8})$ targets, even when they coexist with these optimizers. The two reciprocal tails bound the total truncation error at $b\le m$ by $O(1/m)$. This proves (1) and gives a way to compute any of its terms.

## 3. Every nonnegative integer occurs with positive density

It suffices to show $u_j>0$ for each $j\ge0$. The key is to make the number of triangular divisors **increase by exactly one at a time**.

Start with the positive integer $H=1$, divisible by no $T_c$ with $c\ge3$. Given the current $H$, we seek a sufficiently large $b$ such that the only triangular divisors of $HT_b$ in the sequence are the old ones and $T_b$. For indices with $T_c\nmid H$ put
```math
d_c=T_c/\gcd(T_c,H)>1 .
```
An additional divisor occurs precisely when $d_c\mid T_b$. Since $d_c\gg_H c^2$, we can fix $C\ge4$ such that $\sum_{c>C}\tau(d_c)/d_c<1/3$, where $\tau$ counts divisors. Here and below we use the elementary divisor bound $\tau(n)\ll_\epsilon n^\epsilon$.

**Avoiding small indices.** Among $R\le b<2R$ restrict attention to
```math
b\equiv2\pmod{Q},\quad Q=2\prod_{c=3}^C T_c.
```
We have $T_b\equiv1\pmod{Q/2}$, so no new index $c\le C$ occurs. Moreover, if $d_c$ shares a factor with $Q$ it cannot divide $T_b$. The remaining $d_c$ are odd, and $T_b\equiv0\pmod{d_c}$ has at most $\tau(d_c)$ roots. If there are $J$ candidates $b$, then the range $C<c\le R^{3/4}$ eliminates at most
```math
\sum_{C \lt c\le R^{3/4}}\tau(d_c)(J/d_c+1)
\le J/3+O_H(R^{7/8}).
```
Here $Q$ is fixed and $J\asymp_Q R$.

**Excluding unintended large divisors.** Suppose $c>R^{3/4}$, $c\ne b$ and $T_c\mid HT_b$. Put $n=HT_b/T_c$, so $n\ll_H\sqrt R$ and $n\ne H$. With $s=2c-1,t=2b-1$ we have
```math
ns^2-Ht^2=n-H,\qquad
\left|\frac st-\sqrt{H/n}\right|\le\frac{1+H}{st}\ll_H R^{-7/4}.
```
For fixed $n$ the first equation uniquely determines the positive pair $s,t$ from the ratio. Distinct rational numbers with denominators below $4R$ are at least $1/(16R^2)$ apart. Hence each $n$ gives only $O_H(R^{1/4})$ pairs. Altogether this eliminates only $O_H(R^{3/4})$ candidates. Taking $R$ sufficiently large yields the desired $b$, and $T_b>H$ is indeed a new divisor.

**From one integer to positive density.** Multiply the constructed $H$ by a random integer $Z$. To preserve the set of triangular divisors, we need only exclude all events $d_c\mid Z$. Choose a finite initial segment leaving $\sum 1/d_c<1/2$ in the tail. Require $Z$ to be coprime to the product of the initial moduli, a positive-density condition. Each remaining event then has conditional probability either 0 or $1/d_c$. Thus the conditional probability of preserving the original set is at least one half. Multiplication by the fixed $H$ only divides the density by $H$, so $u_j>0$.

By (1) each prescribed positive count occurs on a set of targets of positive density. The event of count zero also includes the third class of targets, of weight $1-A-B>0$. Choose $H=h_r$ divisible by exactly $r-1$ triangular numbers in the sequence. By the [length of integer plateaus](../../../01-bounds/error-distribution.md), $D(k)>k(\sqrt2-1)/2-11/2$. Thus for all sufficiently large integers the plateau includes deficit $h_r$, and $2h_r-k<-1$ rules out nonintegral half-integer optimizers. The count is therefore exactly $1+(r-1)=r$. For example, $h_1=1,h_2=3,h_3=6,h_4=36$ give counts one through four, respectively. The examples with minimum sum 60 in Section 1 give the same four counts, possibly with different deficits.

## 4. Tail probabilities and moments of the count

### Convergence of every fixed moment

First take just one sequence, $q_b=T_b$ or $S_b$. Conditional on a random integer being divisible by $m$, the probability that it is also divisible by $q_b$ is $\gcd(q_b,m)/q_b$. Denoting Euler's totient by $\varphi$, we have
```math
\sum_{b\ge3}\frac{\gcd(q_b,m)}{q_b}
=\sum_{d\mid m}\varphi(d)\sum_{\substack{b\ge3\\d\mid q_b}}\frac1{q_b}
\ll\sum_{d\mid m}\tau(d)\le\tau(m)^2.
\tag{2}
```
Indeed, $d\mid q_b$ requires $b\ge\sqrt d$ and restricts the index to at most $4\tau(d)$ residue classes modulo $2d$. Summing $1/b^2$ over each class gives $O(1/d)$. The root bound follows directly from the two roots modulo odd prime powers and at most four roots modulo powers of 2.

Expand the $s$-th power of the count. Each term is the probability of simultaneous divisibility by $s$ moduli. Fix the largest index $b$ first, contributing a factor $1/q_b$. The other indices are at most $b$. In the successive conditional probabilities, the least common multiple of the moduli already imposed satisfies $m\le b^{2s}$. For fixed $s$, (2) and the divisor bound show that summing over all remaining indices successively costs at most a factor $O_s(b^{1/2})$. After multiplication by $1/q_b$ the series converges. Thus all positive integer moments are finite.

The distribution over the first $X$ targets has the same limiting moments. Expand a power of one divisibility count on each plateau. The number of positive multiples is at most $O(\sqrt X)$ divided by the corresponding least common multiple. Multiplying by $O(\sqrt X)$ plateaus and dividing by $X$ still gives a bound by the convergent series above. For the sum of the two counts use $(u+v)^s\le2^{s-1}(u^s+v^s)$. This gives uniform bounds for every moment, and the next higher moment controls the truncation error, allowing passage to the limit.

We must also check that the omitted, infrequent optimizers contribute negligibly to the limiting moments. In the [two other quadratic criteria](../../04-structure/minimum-number-of-distinct-values.md), the multiplicity parameter $v$ divides $L$ or $2dh-j(d-j)$. Once $v$ and the numerator residue are fixed, the quadratic has at most two roots. When the right-hand side vanishes, the original equation directly forces $v=O(1)$. When an ordinary divisibility condition has right-hand side zero, count the corresponding equal-coordinate optimizer just once. The [positive-offset cases at the ends of the intervals](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) and the exceptions off the lattice each have only a bounded number of candidates. Thus pointwise $K_2(M)\ll_\epsilon X^\epsilon$, so the contribution of those $O(X^{7/8})$ targets tends to zero for every fixed moment.

In particular, put
```math
R(q)=\sum_{3\le i \lt b}\frac{\gcd(q_i,q_b)}{q_iq_b},\qquad
\mu=2A+\tfrac74B .
```
Since $\mathbb E U=1,\mathbb E V=3/4$ and the variables are independent,
```math
\mathbb E K=\mu,\qquad
\operatorname{Var}K=A(4+2R(T))+B\left(\tfrac{13}4+2R(T)+2R(S)\right)-\mu^2.
\tag{3}
```

### Every positive exponential moment diverges

Take any $e^{-1/2}<\alpha<1$. Put $y=\lfloor n^\alpha\rfloor$ and $D_y=\operatorname{lcm}(1,\ldots,y)$. Among $1,\ldots,n$, every number failing to divide $D_y$ has a prime power factor exceeding $y$. The proportion of such numbers is at most
```math
\sum_{y \lt p\le n}\frac1p+\sum_{\substack{j\ge2\\p^j>y}}\frac1{p^j}
=-\log\alpha+o(1)<1/2,
```
where $p$ runs over primes in both sums. Thus at least $c_\alpha n$ pairs of consecutive integers both divide $D_y$, for some $c_\alpha>0$. Consecutive integers are coprime, so their product also divides $D_y$. Whenever $D_y\mid H$, all the corresponding triangular numbers divide the sampled integer simultaneously. Hence
```math
\boxed{\Pr(K\ge c_\alpha n)\ge A/D_y\ge\exp(-O_\alpha(n^\alpha)).}
```
Together with finiteness of all fixed moments, this shows that the tail decays faster than any fixed inverse power, yet for every $\beta>e^{-1/2}$ and $t>0$ we have $\mathbb E\exp(tK^\beta)=\infty$. It suffices to take $\alpha<\beta$ above. [Equation (2) in the analysis of records and tail probabilities](records-with-at-most-two-values.md) extends this conclusion to every $\beta>0$.

The prime estimates admit elementary proofs. Every prime $m<p\le2m$ divides $\binom{2m}m$, so dyadic summation gives $\sum_{p\le x}\log p=O(x)$. Including higher powers gives $\log D_y=O(y)$. Expand $\log(\lfloor x\rfloor!)$. The rounding error for primes to the first power is $O(x)$ and higher powers contribute at most $x\sum_p(\log p)/(p(p-1))=O(x)$. Thus $\sum_{p\le x}(\log p)/p=\log x+O(1)$, and partial summation yields the required sum of reciprocals over the interval. The reciprocal sum over higher powers converges, so its tail is $o(1)$.

## 5. Reproducing the proportions and the variance

The bounds on the probability of a zero count come from the [limiting distribution of the minimum number of exceptions with at most two distinct positive values](../05-values-and-exceptions/two-values-limit-law.md). The same piecewise polynomial integration gives $A,B$, exceeding $0.530897406884$ and $0.059441557056$ respectively by less than $10^{-12}$. The program distinguishes the sequences by $r=1,2$ and writes $Q_b=b(b-r)$ and $q_b=Q_b/(3-r)$. Its output gives
```math
\begin{aligned}
0.3115825&<\Pr(K=1)<0.3116573,\\[0pt]
0.1130984&<\Pr(K=2)<0.1133718,\\[0pt]
1.400996& \lt R(T)<1.437408,\qquad
0.762524 \lt R(S)<0.783826.
\end{aligned}
```

### Probabilities of zero, one and two divisors

Start with $3\le b\le320$. Choose a prime factor $p$. If the random integer is not divisible by it, delete all multiples of $p$. Otherwise replace every modulus $q$ by $q/\gcd(q,p)$. Keep duplicates in the recursion. Each 1 is a guaranteed success. If we need probabilities only for at most $j$ successes, we may discard a modulus divisible by $j+1$ retained terms, since its occurrence already puts the count above the desired range.

Let the prefix through $b$ consist of all terms of index at most $b$, and let $F_j(b)$ be the probability of at most $j$ successes in the prefix through $b$. Then
```math
F_j(b-1)-F_j(b)=\frac1{q_b}\Pr(\text{exactly }j\text{ successes through }b-1\mid q_b\text{ divides the integer}).
```
For $321\le b\le9000$, condition on divisibility by $q_b$ and compute the distribution $p_i$ of the count through index 110 by replacing each modulus by $q/\gcd(q,q_b)$. Among $110<k<b$ suppose $h$ moduli divide $q_b$. Count these $h$ guaranteed successes first. Truncate the sum of the remaining conditional probabilities at 1 and write
```math
w=\min\left(1,\sum_{110 \lt k \lt b}\frac{\gcd(Q_b,Q_k)}{Q_k}-h\right).
```
Put $i=j-h$ and $P_i=\sum_{\ell\le i}p_\ell$, using 0 for negative indices. The conditional probability on the right-hand side above lies in
```math
\left[\max(0,p_i-wP_i),\,p_i+wP_{i-1}\right]
```
Indeed, imposing another divisibility condition replaces the sampled integer $q_b Z$ by $\operatorname{lcm}(q_b,q_k)Z$. The count in the initial segment can only increase. Thus at most $wP_i$ of the probability is lost, while at most $wP_{i-1}$ can enter from smaller counts. For $9001\le b\le200000$ we use only the conditional cumulative probability through index 30 as an upper bound. Beyond that range the reciprocal tail bounds the error.

### Truncating the variance calculation

To compute $R(q)$, first sum through $N=32768$, accumulating contributions by divisor using $`\gcd(s,t)=\sum_{d\mid s,\,d\mid t}\varphi(d)`$. For the remaining pairs fix the smaller index $b$ and put $J=\max(b,N)$ and $z=\tau(Q_b)$. Since $Q_i\equiv0\pmod d$ has at most $\tau(d)$ roots, bounding each progression by its first term plus an integral gives
```math
\sum_{i>J}\frac{\gcd(Q_b,Q_i)}{Q_bQ_i}
\le\frac z{(J-1)^2}+\frac{z^2}{Q_b(J-1)}.
```
More precisely, for each root the sum of $1/Q_i$ is at most $(J-1)^{-2}+1/(d(J-1))$. Then use $\sum_{d\mid Q_b}\varphi(d)=Q_b$. For $b\le N$ sum these bounds term by term. For $b>N$ use $\tau(n)\le4n^{1/3}$ to obtain $z\le b/8$, so the bound is at most $1.13z/b^2$. The divisor estimate follows by comparing $(a+1)/p^{a/3}$ for each prime power. Only $2,3,5,7$ have maxima exceeding 1, and the product of the maxima is less than 4.

Finally,
```math
\sum_{3\le b\le x}\tau(Q_b)
\le x\left(4+\frac{r+3}{4}(2+\log x)^2\right).
```
To see this, bound $\tau(Q_b)$ by $\tau(b)\tau(b-r)$ and pair complementary divisors in both factors, counting only divisors up to $\sqrt x$. For fixed divisors $u,v$, compatibility requires $\gcd(u,v)\mid r$, giving at most $x\gcd(u,v)/(uv)+1$ solutions. When $r=2$, only two even divisors can contribute one extra $x/(uv)$, adding at most one quarter to the sum. Integrate against $2/x^3$ and use $\log N<11$ to obtain the program's tail bound. Returning to $q$ multiplies the whole expression by $3-r$.

In the recursion the program multiplies probabilities by $10^{15}$ and rounds down. Each step loses less than one unit, and the product of the moduli decreases by at least a factor of two. Thus the error on each path is less than $17\cdot320<6000$ units. The remaining calculations use outward rounding or rational arithmetic. When accumulating by divisor, the rounding error is below one unit per divisor per term. The upper bound on the variance adds back the corresponding number of units. Conversion to floating point occurs only for display.

~~~python
from fractions import Fraction as F
from math import gcd,isqrt,lcm
from functools import cache
K=10**15
def q(b,r):return b*(b-r)//(3-r)
def reduce(s,h):
    a=[]
    for t in sorted(s):
        if sum(t%x==0 for x in a)<=h: a.append(t)
    return tuple(a)
@cache
def pgf(a,h):
    j=0
    while j<len(a) and a[j]==1:
        j+=1
        if j>h:return (0,)*(h+1)
    if j:return (0,)*j+pgf(reduce(a[j:],h-j),h-j)
    if not a:return (K,)+(0,)*h
    p=next((d for d in range(2,isqrt(a[0])+1) if a[0]%d==0),a[0])
    x=pgf(tuple(t for t in a if t%p),h)
    y=pgf(reduce((t//gcd(p,t) for t in a),h),h)
    return tuple(((p-1)*u+v)//p for u,v in zip(x,y))
N=32768
def facpairs(b,r):
    t=b*(b-r)
    x=[(1,1)]
    for i in range(2,isqrt(b)+1):
        if t%i==0:
            y=[]
            j=1
            while t%i==0:
                t//=i
                j*=i
                y.extend((d*j,v*(j-j//i))for d,v in x)
            x+=y
    u=gcd(b,t)
    for j in (u,t//u):
        if j>1:x+=[(d*j,v*(j-1))for d,v in x]
    return x
H=6000
def bounds(r):
    def prefix(b):return reduce((q(i,r) for i in range(3,b+1)),2)
    base=pgf(prefix(320),2)
    pgf.cache_clear()
    lo=[sum(base[:j+1]) for j in range(3)]
    hi=[x+3*H for x in lo]
    fees={}
    prior=set()
    for A,start,B in [(110,111,9000),(30,9001,200000)]:
        a=prefix(A)
        Q=lcm(*a)
        @cache
        def w(g):return pgf(reduce((n//gcd(n,g) for n in a),2),2)
        for b in range(start,B+1):
            t=q(b,r)
            if b>320:
                p=w(gcd(t,Q))
                tail=[sum(p[:i+1])+(i+1)*H for i in range(3)]
                if b>9000:
                    for j in range(3):lo[j]-=(tail[j]+t-1)//t
                    continue
            u=b*(b-r)
            d=facpairs(b,r)
            if b>320:
                h=sum(n in prior for n,v in d)
                wgt=min(K,sum(fees.get(n,0) for n,v in d)-K*h)
                for j in range(h,3):
                    i=j-h
                    inc=max(0,p[i]-(wgt*tail[i]+K-1)//K)
                    dec=p[i]+H+((wgt*tail[i-1]+K-1)//K if i else 0)
                    lo[j]-=(dec+t-1)//t
                    hi[j]-=inc//t
            prior.add(u)
            for n,v in d:
                fees[n]=fees.get(n,0)+(K*v+u-1)//u
        w.cache_clear()
        pgf.cache_clear()
    lo=[x-((3-r)*K+199998)//199999 for x in lo]
    return [(lo[j]-(hi[j-1] if j else 0),hi[j]-(lo[j-1] if j else 0)) for j in range(3)]
T=bounds(1)
S=bounds(2)
print(T,S)
def pair(r):
    a={}
    lower=upper=error=0
    for b in range(3,N+1):
        t=b*(b-r)
        D=facpairs(b,r)
        g=sum(a.get(d,0) for d,v in D)
        z=len(D)
        lower+=g//t
        upper+=(g+z*(b-3)+t-1)//t
        error+=(K*z*z+t*(N-1)-1)//(t*(N-1))+(K*z+(N-1)**2-1)//(N-1)**2
        for d,v in D:a[d]=a.get(d,0)+(K*v)//t
    tail=F(113,100)*2*(4+F(r+3,4)*(13**2+2*13+2))/N
    return (3-r)*F(lower,K),(3-r)*(F(upper+error,K)+tail)
u,v=pair(1),pair(2)
print('pairT,S',list(map(float,u)),list(map(float,v)))
def a(i):return F(530897406884+i,10**12)
def b(i):return F(59441557056+i,10**12)
def mean(i):return 2*a(i)+7*b(i)/4
for i in [0,1]:
    t=[F(x[i],K) for x in T]
    s=[F(x[i],K) for x in S]
    p1=a(i)*t[0]+b(i)*(t[0]*s[1]+t[1]*s[0])
    p2=a(i)*t[1]+b(i)*sum(t[k]*s[2-k] for k in range(3))
    var=a(i)*(4+2*u[i])+b(i)*(F(13,4)+2*u[i]+2*v[i])-mean(1-i)**2
    print(*map(float,(p1,p2,mean(i),var)))
~~~
