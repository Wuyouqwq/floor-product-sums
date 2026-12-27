# Targets for which the minimum number of exceptions is exactly 8

Suppose a target $M$ admits an exact optimizer, so that $T(x)=g(M)$ and $\Phi(x)=M$. From each such vector remove the zeros and then all occurrences of a mode. Call the remaining positive entries **exceptions**. Let $E(M)$ be the minimum number of exceptions over all exact optimizers.

**The smallest target with $E(M)=8$ is $`1\,984\,658\,083`$.** The test consists of a perfect-square condition followed by five integer comparisons. Every target requiring eight exceptions has exactly two exact optimizers, one with eight exceptions and the other with nine.

Write $`N_e(X)=\#\{1\le M\le X:E(M)=e\}`$. For each $e$ in the table below and every fixed $\epsilon>0$,
```math
N_e(X)=C_e\sqrt X+O_\epsilon(X^\epsilon).
```

| Minimum number of exceptions $e$ | First target | Approximate value of $C_e$ |
|---:|---:|---:|
| 4 | 38 | At least $0.19802723208085$. Section 5 gives a formula with finitely many parameters. |
| 5 | 157 | $0.16398243481007$ |
| 6 | 3,488 | $0.02482136914614$ |
| 7 | [211,470,054](../../../reader.html#score/211470054) | $0.00007517864489$ |
| 8 | [1,984,658,083](../../../reader.html#score/1984658083) | $0.00007517864489$ |

Thus the leading coefficient for targets requiring at least five exceptions is approximately $0.18895416124599$. The first occurrences of seven and eight exceptions differ by a factor of nearly ten, yet their counts have the same leading term. The difference between the counts is $O_\epsilon(X^\epsilon)$.

The coefficients for $e=5,6,7,8$ in the table are known. For $e=4$ we must add to the known contribution the parameters for which no three-entry construction exists for one of four denominators. Section 5 proves that there are only finitely many such parameters. Whether there are any at all remains open.

With fewer exceptions the order of growth changes. There are $\asymp X/\sqrt{\log X}$ targets for which [the minimum number of exceptions is 2](minimum-two-exceptions.md), whereas the proportion for which it is 3 tends to one. [Comparing the counts for minima of 3 and 2 exceptions](../../../04-computations/two-versus-three-exceptions.md) gives exact counts for targets up to one trillion. For the initial range see [The cumulative distribution of the minimum number of exceptions](../../../reader.html#compare/lead).

## 1. Complete criteria for eight and seven exceptions

For eight exceptions, first check whether $M$ has the form
```math
\boxed{ M=3n^2+34n+98,\quad n\in\mathbb Z,\quad n\ge25\,715. }
```
An integer square root suffices. The number $3M-5$ must be a perfect square whose nonnegative square root $r$ satisfies $r\equiv2\pmod3$ and $`r\ge3\cdot25\,715+17`$. Then $n=(r-17)/3$. Failure rules out a minimum of eight. If the test succeeds, set $R=30n+187$. For seven exceptions use instead
```math
M=3n^2+29n+72,\qquad n\in\mathbb Z,\quad n\ge8391,\qquad R=30n+162 .
```
The corresponding test for seven exceptions is $12M-23=(6n+29)^2$, again with the residue and lower bound checked. After these preliminary tests, the same five comparisons suffice in both cases. Write
```math
p_d=\left\lfloor\sqrt{dR^2/150}\right\rfloor,\qquad
H_d(du+j)=d\binom u2+uj,\quad 0\le j \lt d .
```

| $d$ | 1 | 2 | 3 | 5 | 7 |
|---:|---:|---:|---:|---:|---:|
| $b_d$ | 2 | $1+[2\nmid p_2]$ | $1+[3\mid p_3]$ | 2 | $1+[7\mid p_7]$ |

**The candidate has the stated minimum number of exceptions if and only if all five inequalities $H_d(p_d)+b_d<M$ hold.** Brackets denote 1 when the enclosed condition holds and 0 otherwise. Compute $p_d$ by integer square root. When all five tests succeed, the minimum sum is $R/\sqrt{150}$.

In particular, when eight exceptions are required, the complete list of exact optimizers is
```math
\frac{(30^{[n]},25^{[7]},12)}{\sqrt{150}},
\qquad
\frac{(30^{[n]},25^{[7]},6,6)}{\sqrt{150}} .
```
For seven exceptions replace both superscripts 7 by 6. Superscripts denote multiplicities. Both cases occur at the right endpoints of the corresponding plateaus.

## 2. Why do five comparisons suffice?

For main value $\sqrt6$ and positive offset $2/5$, [All optimizers at the right endpoint](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) gives exactly two exact optimizers. With common denominator $\sqrt{150}$, the first has $n$ copies of 30, $m$ copies of 25 and one 12 in the numerator, and the second splits 12 into two copies of 6. Here $3\le m\le7$. The sum and the sum of the floored pairwise products are
```math
\begin{aligned}
T&=\frac{R}{\sqrt{150}}=\frac{p+2/5}{\sqrt6},\qquad
R=30n+25m+12,\quad p=6n+5m+2,\\[0pt]
S_m(n)&=3n^2+(5m-1)n+2m^2=H_6(p)+2.
\end{aligned}
```
For example, two numerators of 25 contribute 4, and a 25 paired with a 12 contributes 2. Thus the pairs among the remaining entries contribute $4\binom m2+2m=2m^2$ in total. The residues $p\bmod6$ in this family are $5,4,3,2,1$, respectively. For the same denominator, any strictly smaller sum gives an objective of at most $H_6(p)+1$. If this family attains the minimum sum, the plateau consists of the single target $S_m(n)$.

### Comparison with the other five lattices

First suppose $n\ge8391$. For $d=1,2,3,5,7$ put $u_d=T\sqrt d-p_d$. The square classes are distinct, so $0<u_d<1$. With sum strictly below $T$, the simple vector for this denominator attains $H_d(p_d)$. By [A uniform formula for the minimum sum](../../01-minimum-sum/minimum-sum-formula.md) the increment for this denominator is at most 3. At a smaller numerator even the baseline plus 3 falls short of $H_d(p_d)$. Thus we need only determine which offsets at numerator $p_d$ are strictly below $u_d$. The special case of target 213 does not affect this argument.

If $S_m(n)-H_d(p_d)\le0$, a vector of strictly smaller sum already attains the target. If the difference is at least 4, no vector of smaller sum for this denominator can attain the target. Only differences of 1, 2 or 3 require an offset test. Put
```math
\tau_d=\frac{17}{5}\sqrt{d/6}-\frac d2,\quad
j=p\bmod6,\quad i=p_d\bmod d.
```
From $H_d(p_d)=(p_d^2-dp_d+i(d-i))/(2d)$ we obtain the identity
```math
S_m(n)-H_d(p_d)=\frac T{\sqrt d}(u_d-\tau_d)
 +2+\frac{16}{75}+\frac{j(6-j)}{12}
 -\left(\frac{u_d^2}{2d}+\frac{u_d}2+\frac{i(d-i)}{2d}\right).
```
Here $2+16/75+j(6-j)/12$ lies between $2.63$ and $2.97$, and the expression in parentheses lies between 0 and $1.5$. Hence for a difference of 1, 2 or 3,
```math
|u_d-\tau_d|\le 2\sqrt d/T<0.001 .
```
The five values of $\tau_d$ are approximately $0.888044,\ 0.962991,\ 0.904163,\ 0.603761,\ 0.172420$, respectively. Each is more than $0.004$ away from every offset for its denominator. Substituting these values in the increment table gives the $b_d$ of Section 1. For example, for denominator 2 and an even numerator the last offset is $6(\sqrt{10}-3)>0.973$, so an increment of 3 is impossible and the maximum is 1. For an odd numerator the last offset is below $0.915$, allowing an increment of 2. The other four rows follow in exactly the same way. This proves the necessity and sufficiency of the five comparisons.

### A short check of the first occurrences

The table gives the first occurrence in each of the five families. The five types of simple vectors rule out all earlier candidates except $m=4,n=13$. That candidate has objective 786 and sum $502/\sqrt{150}$. A vector with strictly smaller sum $22\sqrt2+22/\sqrt5$ consists of 22 copies of $\sqrt2$, four of $\sqrt5$ and one of $2/\sqrt5$. Its objective is also 786.

| $m$ | Exceptions | First $n$ attaining the minimum sum in this family | $S_m(n)$ | $R$ |
|---:|---:|---:|---:|---:|
| 3 | 4 | 24,850 | 1,852,915,418 | 745,587 |
| 4 | 5 | 33,008 | 3,269,211,376 | 990,352 |
| 5 | 6 | 27,949 | 2,344,110,629 | 838,607 |
| 6 | 7 | 8,391 | 211,470,054 | 251,892 |
| 7 | 8 | 25,715 | 1,984,658,083 | 771,637 |

For each first occurrence in the table, the objective exceeds those of the simple vectors of smaller sum in each of the other five families by at least 4. The candidate sum is therefore minimal. For example, in the row with eight exceptions the differences are $580,133,1708,11083,11224$, respectively. The following check uses only integers and loops over the multiplicity of the main value.

~~~python
from math import isqrt

def H(d,p):
    t,j=divmod(p,d)
    return d*t*(t-1)//2+t*j

for m,first in zip(range(3,8),[24850,33008,27949,8391,25715]):
    left=[]
    for n in range(first+1):
        R=30*n+25*m+12
        M=3*n*n+(5*m-1)*n+2*m*m
        gap=min(M-H(d,isqrt(d*R*R//150)) for d in (1,2,3,5,7))
        if gap>0:
            left.append(n)
    assert left==([13,first] if m==4 else [first])
    assert gap>=4
    print(m,first,M,R)
~~~

Whenever a candidate sum above is minimal, $n>m$. The first optimizer therefore has $m+1$ exceptions and the second has $m+2$. We verify next that no other plateaus have a minimum of 7 or 8 exceptions.

## 3. Minimum numbers of exceptions on positive-offset plateaus

Write
```math
a=\sqrt{10}-3,\qquad b=7\sqrt2-9,\qquad
T=(p+x)/\sqrt d,\quad 0 \lt x<1 .
```
Choose $d,p,x$ according to the convention in [A uniform formula for the minimum sum](../../01-minimum-sum/minimum-sum-formula.md), assigning main value 2 to $d=1$. Use the table only when the candidate sum is minimal and an exact optimizer exists. For $M\ge381$, the numbers of exceptions in each row correspond in order to the listed residues.

| $d$ | Offset $x$ | Residues of $p$ | $E(M)$ |
|---:|---|---|---|
| 1 | $2/3$ | Odd, even | 3, 5 |
| 1 | $5/6$ | Odd, even | 4, 6 |
| 2 | $(17a+1)/5$ | 0 | 4 |
| 2 | $6a$ | 0 | 6 |
| 2 | $5a$ | 1 | 5 |
| 2 | $(22a+1)/5$ | 1 | 5 |
| 3 | $1/2$ | 0, 1, 2 | 2, 4, 3 |
| 3 | $b$ | 0 | 4 |
| 5 | $1/4$ | 1, 2, 3, 4 | 6, 5, 4, 3 |
| 5 | $1/2$ | 0, 2, 3 | 3, 6, 5 |
| 5 | $3a$ | 1, 4 | 4, 3 |
| 5 | $4a$ | 2, 4 | 4, 5 |
| 6 | $2/5$ | 1, 2, 3, 4, 5 | 8, 7, 6, 5, 4 |

**How are the minima verified?** On a positive-offset plateau only the right endpoint admits an exact optimizer. Compute the number of exceptions in each vector from [All optimizers at the right endpoint](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) and take the minimum.

- In the two rows with main value 2, the remaining numerators over denominator 6 are $(9^{[m]},4)$ and $(9^{[m]},8)$, respectively. For odd and even numerators, $m$ is 2 and 4 in the first row, and 3 and 5 in the second. Splitting 8 into two copies of 4 adds one entry.
- Each row with mixed radicals has only one optimizer, so count the remaining entries directly. The six copies of $\sqrt5$ in [Cases without an exact optimizer](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md) may give a plateau containing two targets. Even then, only the larger target admits an exact optimizer.
- For main value $\sqrt3$ and offset $1/2$, the remaining entries after scaling are $(3/2,2^{[m]})$, with $p\equiv1+2m\bmod3$. For residue 0 both $m=1,4$ work, and taking $m=1$ leaves only two exceptions.
- For main value $\sqrt5$ and offset $1/4$, the remaining entries after scaling are $(5/4,4^{[m]})$, with $m=2,3,4,5$ and residue $1-m\bmod5$. For offset $1/2$ they become $(5/2,4^{[m]})$ with residue $2-m\bmod5$. Residue 0 allows both $m=7$ and $m=2$. The latter has only three exceptions. Thus although the former has eight exceptions, the minimum is at most 3. Bisecting $5/2$ cannot reduce the number any further.
- Section 2 treats each case with main value $\sqrt6$.

For the first four cases, subtract the sum of the fixed remaining entries from the bound $T>\sqrt{2M}\ge\sqrt{762}$ and divide by the main value. This verifies that the main value occurs at least as often as any other value. In the fifth case the table of first occurrences gives the same guarantee. Thus counting the remaining entries indeed gives the number left after removing a mode.

**Zero-offset plateaus are fully accounted for.** [Classification of optimizers](../../04-structure/positive-coordinate-values.md) and [A nearly equal construction with four exceptions](../08-earlier-constructions-and-lemmas/deviations-from-equal-splitting.md) show that the minimum number of exceptions is at most 3 when the minimum sum is an integer or $p/\sqrt2$. When the minimum sum is $p/\sqrt d$ with $d=3,5,6,7$, the minimum number of exceptions is at most 4. Thus the table covers every case of $E\ge5$ for $M\ge381$.

**Small targets.** For $M\le380$ the [pointwise table and complete lists of optimizers for the first 381 targets](../../../04-computations/exact-results-through-381.md) give the following exhaustive list of targets requiring at least four exceptions.
```math
\begin{array}{c|l}
E=4 &38,\ 67,\ 93,\ 211,\ 212\\[0pt]
E=5 &157,\ 213,\ 277 .
\end{array}
```
For example, target 67 admits a vector with three copies of 2, four of $3/2$ and one of $2/3$. Removing the four copies of $3/2$ leaves only four entries. The unique optimizer for target 157 is $(20^{[5]},16^{[4]},5)/\sqrt{80}$, with exactly five exceptions. The unique optimizer for target 213 is $(15^{[7]},21^{[4]},35)/\sqrt{105}$, also with exactly five exceptions.

### The first target requiring six exceptions is 3,488

Only five types of plateaus in the table can require six exceptions. For $381\le M\le3488$ we need only check these five rows with $M=H_d(p)+K$. Since 85 ones give objective 3,570, we have $T\le85$ and may take $p<240$. We rule out candidates using simple vectors of strictly smaller sum. The fourth and fifth parameters specify a rational lower bound $u/v$ for the offset. Only the row $d=2$ rounds the actual offset $6a$ down to $973/1000$.

~~~python
from math import isqrt

def H(d,p):
    t,j=divmod(p,d)
    return d*t*(t-1)//2+t*j

for d,j,K,u,v in [(1,0,2,5,6),(2,0,3,973,1000),(5,1,1,1,4),
                  (5,2,2,1,2),(6,3,2,2,5)]:
    for p in range(j,240,max(2,d)):
        M=H(d,p)+K
        if not 381<=M<=3488:
            continue
        gap=min(M-H(e,isqrt(e*(v*p+u)**2//(d*v*v)))
                for e in (1,2,3,5,6,7) if e!=d)
        if gap>0:
            print(d,p,M,gap)
~~~

The only outputs are $(1,62,1893,1)$ and $(1,84,3488,7)$. The former is ruled out by a vector of smaller sum $39\sqrt2+17/\sqrt5$ and objective 1,893. For the latter, none of the offsets for the other denominators can attain the target with a smaller sum, and the preceding offset for denominator 1 has increment only 1. The minimum sum is $509/6$. One optimizer consists of 38 copies of 2, five of $3/2$ and one of $4/3$. The only possible split replaces the last entry by two copies of $2/3$. Thus at least six exceptions are necessary.

## 4. Leading coefficients for the individual rows

Use the weights from [Frequencies of minimum sums and the case of mixed radicals](../../../04-computations/plateau-and-mixed-radical-frequencies.md). Let $`D=\{1,2,3,5,6,7\}`$ and put
```math
w_d(x)=\sqrt{\frac2d}
\prod_{s\in D\setminus\{d\}}
\left[1+\frac s2-\sqrt s\left(\frac{\sqrt d}2+\frac{x}{\sqrt d}\right)\right]_0^1,
\qquad [z]_0^1=\min(1,\max(0,z)).
```
For a fixed residue and offset, the number of plateaus on which the candidate sum is minimal is $w_d(x)\sqrt X+O_\epsilon(X^\epsilon)$. For the error term see [Error estimates for the frequencies of minimum sums](../../../01-bounds/frequencies-and-counting-errors.md). We count only the right endpoint, which admits an exact optimizer, so even the type with two targets contributes once per plateau. For denominator 1 with main value 2, split $p$ by parity and assign each parity weight $w_1(x)/2$. This amounts to replacing the numerator sequence in the original proof by $2n+j$. Doubling the step preserves the equidistribution and error arguments and halves the candidate count.

Put $w=w_6(2/5)$. Grouping the rows as in Section 3 gives
```math
\boxed{\begin{aligned}
C_5={}&\tfrac12w_1(2/3)+w_2(5a)+w_2((22a+1)/5)\\[0pt]
 &+w_5(1/4)+w_5(1/2)+w_5(4a)+w,\\[0pt]
C_6={}&\tfrac12w_1(5/6)+w_2(6a)+w_5(1/4)+w_5(1/2)+w,\\[0pt]
C_7={}&C_8=w .
\end{aligned}} \tag{1}
```
The same count gives the following coefficient for positive-offset plateaus requiring exactly four exceptions.
```math
\begin{aligned}
C_4^+={}&\tfrac12w_1(5/6)+w_2((17a+1)/5)+w_3(1/2)+w_3(b)\\[0pt]
 &+w_5(1/4)+w_5(3a)+w_5(4a)+w\\[0pt]
={}&0.18469906013929\ldots .
\end{aligned}
```
Finitely many adjustments at small targets have no effect on these formulas.

## 5. What remains open for four exceptions?

We can prove unconditionally that $N_4(X)$ has a leading term with error $O_\epsilon(X^\epsilon)$ and isolate the unknown contribution in four nonnegative integers.

Fix $`d\in\{3,5,6,7\}`$. Let $m_d$ count the integer pairs $(j,h)$ with $0\le j<d,\ h>10^6$ for which **there are no** three nonnegative integers $b_1,b_2,b_3$ satisfying
```math
B=b_1+b_2+b_3\equiv j\bmod d,\qquad
H_d(B)-\sum_{i \lt k}\left\lfloor b_i b_k/d\right\rfloor=h . \tag{2}
```
Equation (2) permits zero numerators, so parameters for which one or two exceptions suffice are excluded from the gaps. Sections 3 and 4 of [Attaining the minimum number of exceptions with at most four distinct positive values](four-values-suffice-for-minimum-exceptions.md) establish three-entry coverage for $0\le h\le10^6$ and existence for all sufficiently large deficits, respectively. Thus all $m_d$ are finite. [A subsequent proof of effectivity](../07-three-and-four-term-constructions/effective-three-term-threshold.md) restricts the search to a finite interval computable in principle, although a uniform upper bound has yet to be evaluated. For [residue 0 with square root 6](../07-three-and-four-term-constructions/root-6-residue-0-explicit-threshold.md) the search need only go up to but excluding $10^{250}$, and for odd deficits only up to but excluding $10^{169}$. For square root 5 there are no gaps in [residues 1 and 4](../07-three-and-four-term-constructions/root-5-residues-1-and-4.md) or [residues 2 and 3](../07-three-and-four-term-constructions/root-5-residues-2-and-3.md), so only residue 0 matters for $m_5$.

**Formula for the coefficient.** We have
```math
\boxed{\displaystyle
C_4=C_4^++w_6(0)+w_7(0)+
\sum_{d\in\{3,5,6,7\}}m_d w_d(0).
} \tag{3}
```
The known contribution is $0.1980272320808524\ldots$. If (2) is always solvable, this is the entire coefficient. A single gap would add at least $\min_d w_d(0)=w_7(0)=0.001050817393728\ldots$. The established four-entry construction requires only a repetition among the four numerators. This guarantees at most three distinct exceptional values but may still require four exceptional entries. Thus we cannot yet set $m_d=0$.

### Two parameter choices that require four entries

For a zero-offset plateau $p/\sqrt d$ the deficit is $h=H_d(p)-M$. Within the verified admissible range $-2\le h\le10^6$, the only cases with no three-numerator representation are $(j,h)=(0,-2)$ for each of $d=6,7$. Omitting the main value, all their right-endpoint optimizers have the following numerators, respectively.
```math
\begin{array}{c|l}
6 &(4,3,3,2)\\[0pt]
7 &(4,4,4,2),\quad(5,3,3,3).
\end{array}
```
Divide the listed numerators by $\sqrt d$ and append $p/d-2$ copies of the main value $\sqrt d$. For denominator 6 there are exactly four exceptions when $p/d-2\ge2$, and for denominator 7 when $p/d-2\ge3$. In particular, the vector for target 8 consists only of the four remaining entries. Removing the two copies of 3 among the numerators leaves two entries. Four exceptions first become necessary at target 38. For every other covered parameter, the slack theorem for plateaus allows us to restore the main entries, giving at most three exceptions.

### Why does a gap in three-numerator coverage require exactly four exceptions?

When (2) fails, we must still rule out a different positive value becoming a mode whose removal leaves just three entries. Consider an actual zero-offset plateau with $d=3,5,6,7$. If $h>10^6$, then $M>H_d(p-1)$ gives
```math
2dh-j(d-j)=p(p-d)-2dM<2p,
```
so $p>10^4$. All optimizers now lie on the corresponding numerator lattice. For any such vector with numerators $a_i$ we have
```math
\sum_i a_i^2+2\sum_{i \lt k}(a_i a_k\bmod d)=p^2-2dM<(d+2)p .
```
Suppose removal of $s$ copies of a modal numerator $a$ leaves at most three entries. Their numerators sum to at most $\sqrt{3(d+2)p}<0.06p$. Thus $sa>0.94p$, while $sa^2<(d+2)p$. Hence $a<(d+2)/0.94<d+3$, giving $a\le d+2$ and $s>p/10$. If $d\nmid a^2$, the product remainders among the modal entries contribute at least $s(s-1)>(d+2)p$, a contradiction. All four values of $d$ are squarefree, so $d\mid a$. Together with $a\le d+2$ this gives $a=d$. The at most three remaining entries must therefore satisfy (2).

Conversely, when (2) holds, discard $0,d$ from the three numerators and complete the numerator sum with copies of the main value. This gives an optimizer with at most three exceptions. When (2) fails, the four-entry construction applies throughout the range, so $E(M)=4$. This proves the equivalence for large deficits.

For each fixed gap $(j,h)$, the criterion for the target to occur is that $H_d(p)-h$ still exceed the objective of every vector of strictly smaller sum. Compared with the condition for the zero offset in this row to give the minimum sum, this widens the critical band by only $O_h(1/p)$. The spacing bound for quadratic irrationals in the frequency proof shows that only $O_h(\log X)$ terms are affected. Each gap therefore has leading coefficient exactly $w_d(0)$. Summing over the finitely many gaps gives (3).

In particular, within the proved coverage range $M\le10^{12}$, the criterion for four exceptions involves no undetermined parameters. The positive-offset table and small-target list in Section 3 and the two negative-deficit cases in this section suffice.

## 6. Recomputing the coefficients

The code below uses only the standard library. It prints, in order, $C_4^+$, the known part of $C_4$, $C_5,C_6,C_7=C_8$ and the coefficient for at least five exceptions. Equations (1) and (3) give the exact values. The code checks only the decimals.

~~~python
from decimal import Decimal as D, getcontext
from math import prod

getcontext().prec=40
def w(d,x=0):
    t=D(d).sqrt()/2+D(x)/D(d).sqrt()
    return (D(2)/d).sqrt()*prod(
        min(1,max(0,1+D(s)/2-D(s).sqrt()*t))
        for s in (1,2,3,5,6,7) if s!=d)

a,b=D(10).sqrt()-3,7*D(2).sqrt()-9
f=D(1)/2
m=w(6,D(2)/5)
c4=(w(1,D(5)/6)/2+w(2,(17*a+1)/5)+w(3,f)+w(3,b)
    +w(5,f/2)+w(5,3*a)+w(5,4*a)+m)
c5=(w(1,D(2)/3)/2+w(2,5*a)+w(2,(22*a+1)/5)
    +w(5,f/2)+w(5,f)+w(5,4*a)+m)
c6=w(1,D(5)/6)/2+w(2,6*a)+w(5,f/2)+w(5,f)+m
for value in [c4,c4+w(6)+w(7),c5,c6,m,c5+c6+2*m]:
    print(value)
~~~
