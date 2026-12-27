# Record counts with at most three distinct positive values and the count at the next target

Count only exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, ignoring permutations and zeros. Write $N$ for the total count and $K_2,K_3$ for the counts with at most 2 and 3 distinct positive values, respectively. Here we study records only for $K_3$. A target sets a record if its count strictly exceeds the counts at all smaller targets.

| Target cutoff | First $M$ attaining the maximum | Minimum sum | $K_3$ at $M-1$ | $K_3$ at $M$ | $K_3$ at $M+1$ | $K_2$ at $M$ |
|---:|---:|---:|---:|---:|---:|---:|
| 1,000 | [963](../../../reader.html#score/963) | 45 | 29 | **33** | 24 | 2 |
| 10,000 | [8,934](../../../reader.html#score/8934) | 135 | 1 | **176** | 80 | 2 |
| 100,000 | [82,728](../../../reader.html#score/82728) | 408 | 232 | **557** | 219 | 9 |
| 1,000,000 | [762,240](../../../reader.html#score/762240) | 1,236 | 643 | **2,018** | 602 | 11 |

In the second row $g(M-1)<g(M)$. In the other three rows all three targets lie on the same plateau. In the last row the ratio of the count at $M+1$ to the record is $`602/2018\approx29.83\%`$. The bound $`21.5\%`$ below applies to the limiting ratio. Earlier records may exceed it.

**Result 1.** As the record targets $M$ tend to infinity, the minimum sum is eventually always an integer, and $M$ and $M+1$ lie on the same plateau. Along this sequence,
```math
 \boxed{\frac{N(M+1)}{N(M)}\longrightarrow1,\qquad
 \frac{K_3(M+1)}{K_3(M)}\longrightarrow\gamma_1<0.215.}
```
Thus the relative change in the total number of exact optimizers tends to zero, while the count with at most three distinct positive values eventually falls by more than 78.5%. For each fixed $t\ge2$, the ratio $K_3(M+t)/K_3(M)$ also has a limit $\gamma_t$, and
```math
 \gamma_1<\gamma_t<1 .
```
Consequently, **in any fixed-length interval following a record, the largest drop from the record eventually occurs at the very next target**. The threshold for this conclusion may depend on the interval length.

**Result 2.** Write $B(X)=\max_{M\le X}K_3(M)$ for the largest count among the first $X$ targets. There is an exact constant $\kappa>3.10$ such that
```math
 \boxed{B(X)=\kappa\sqrt X-
       \frac{\sqrt X}{(\log X)^{2+o(1)}}.} \tag{1}
```
The minus sign means that the records eventually approach this curve from below. Convergence can be slow, and the four rows of the table do not suffice to estimate $\kappa$.

**Result 3.** The count with at most two distinct positive values also tends to infinity along record targets. For every fixed $\epsilon>0$, all sufficiently late records satisfy
```math
 K_2(M)\ge(\log M)^{\sqrt{\mathrm e}-\epsilon}.
```
The gap between successive record targets is at least $\exp((\log M)^{1-\epsilon})$. Here $\mathrm e$ is the base of natural logarithms.

## 1. Divisibility conditions on integer plateaus

An integer plateau is a maximal interval on which the minimum sum is a constant integer $k$. On this plateau write
```math
 h=\binom k2-M,\qquad L=2h-k,\qquad
 T_b=b(b-1)/2\ (b\ge2),\qquad S_b=b(b-2)\ (b\ge3).
```
For instance, $`M=762\,240`$ gives $k=1236,h=990,L=744$. Merging ones into 2, 3 and so on results in losses $1,3,6,\ldots$, the first sequence $T_b$. For optimizers using only 2 and two larger integers use the second sequence $S_b$.

For $P=T$ or $S$ define
```math
 U_P(x)=\sum_{b \lt c}\frac{g}{P_bP_c}\,\mathbf1_{g\mid x},
 \qquad g=\gcd(P_b,P_c),\qquad U=U_T(0),\quad V=U_S(0).
```
For each index pair the term is nonzero only if the corresponding greatest common divisor divides the argument. Indeed, when the positive integer equation $P_bu+P_cv=x$ has solutions, $u$ varies in steps of $P_c/g$. Here $x=0$ simply means that all summands are retained.

Section 4 of the [pointwise count estimates for at most three distinct positive values](three-values-estimates-and-limit-laws.md) bounds the tails of both series after truncation at $c\le R$ by $O_\epsilon(R^{-1+\epsilon})$. On integer plateaus,
```math
 K_3(M)=hU_T(h)+L_+\big(U_S(L)-3/4\big)+O_\epsilon((1+h)^{3/4+\epsilon}),
 \tag{2}
```
where $L_+=\max(L,0)$. Put
```math
 \alpha=\sqrt2-\tfrac12,\qquad
 F(z)=zU+(2z-1)_+(V-3/4).
```
The function $F$ is strictly increasing. Indeed, replacing $g$ in the numerator of each series by $g=1$ gives the lower bounds $U\ge8-4\zeta(2)$ and $V\ge5/8-\zeta(2)/4$, so the slope on the second segment satisfies $U+2V-3/2>0$.

By the [error bound for the minimum sum](../../../01-bounds/error-distribution.md), $k=\sqrt{2M}+O(1)$ and $h/k\le\alpha+O(1/k)$. Put
```math
 \kappa=\sqrt2\,F(\alpha).
```
Equation (2) gives $K_3(M)\le\kappa\sqrt M+O_\epsilon(M^{3/8+\epsilon})$. For nonintegral minimum sums, the leading coefficient in the upper bound is strictly smaller. Counts are uniformly bounded for positive offsets or negative deficits. If $g(M)=p/\sqrt d,\ d>1$, the standard deficit satisfies $h\le(\sqrt2-\sqrt d/2)g(M)+O(1)$. By the [pointwise estimates](three-values-estimates-and-limit-laws.md),
```math
 K_3(M)\le hU/d+o(\sqrt M)
 \le \left(\frac{\sqrt2}{4}U+o(1)\right)g(M).
```
This coefficient is less than $F(1/2)=U/2$.

## 2. The minimum sum at record targets

First we prove only $B(X)\sim\kappa\sqrt X$. Fix a large integer $R$ and take $k,h$ both divisible by the square of the least common multiple of the first $R$ positive integers. Then $L$ has the same divisibility property. Both series retain all terms with $c\le R$, since each $P_c$ is the product of two integers at most $R$ or half such a product.

Given sufficiently small $\delta>0$, we can choose $k$ as required in $(1-\delta)\sqrt{2X}\le k\le\sqrt{2X}$ with $`\{k\sqrt d\}>1-\delta`$ simultaneously for $d=2,3,5,6,7$. This follows from joint equidistribution of the five fractional parts. Take $h$ to be the largest admissible multiple at most $(\alpha-2\delta)k$. The minimum sum is indeed $k$. In fact, for $T(x)<k$ the baseline on each nonintegral lattice falls short of $\binom k2$ by at least
```math
 k\left(\frac{\sqrt d-1}2+\frac{1-\delta}{\sqrt d}\right)+O(1)
 \ge k(\alpha-\delta)+O(1)\quad(d>1).
```
On the integer lattice the shortfall is $k-1$. By the [global error bound of 3 for the maximum](../../01-minimum-sum/minimum-sum-formula.md), even the other constructions cannot bring the objective up to the target. First let $X$ tend to infinity, then increase $R$ and decrease $\delta$. This proves the desired asymptotic equivalence.

Thus along record targets $M$ the minimum sum is eventually always an integer. Strict monotonicity and the nonnegative losses in the terms of (2) force
```math
 h/k\to\alpha,\qquad U_T(h)\to U,\qquad U_S(L)\to V. \tag{3}
```
Every divisibility condition associated with a positive weight in the series of (2) must eventually hold. In particular, for each fixed $r$ we eventually have $r\mid h$ and $r\mid L$. For the former, take $b=2r,c=2r+1$. The two triangular numbers have greatest common divisor exactly $r$. For the latter, take $b=r,c=r+2$. The greatest common divisor contains the factor $r$. For small $r$ apply the argument to a large multiple first.

### The largest drop occurs at the next target

Fix $t\ge1$. Since $h\to\infty$, increasing the target by $t$ eventually stays on the same plateau. The deficit becomes $h-t$ and $L$ becomes $L-2t$. For each fixed greatest common divisor $g$ the divisibility conditions eventually become $g\mid t$ and $g\mid2t$, respectively. By uniform convergence of the series,
```math
 \boxed{\gamma_t=
 \frac{\alpha U_T(t)+(2\alpha-1)(U_S(2t)-3/4)}{F(\alpha)}.}
 \tag{4}
```
For every $t>1$ both parts retain all contributions satisfying $g\mid1$ or $g\mid2$, respectively. The first part also gains a pair with greatest common divisor exactly $t$, obtained by taking $b=2t,c=2t+1$. Taking the greatest common divisor to be $t+1$ shows that a positive term is still missing. Hence $\gamma_1<\gamma_t<1$. Along $t=1!,2!,3!,\ldots$ these limits in turn tend to 1.

Both endpoints here eventually belong to Class A on an integer plateau. The drop in the count comes from changing divisibility conditions. Even for $t=210$, equation (4) gives the limiting ratio only when starting from a record target. The [maximum ratio for two targets on one plateau](../../05-few-distinct-values/ratios-at-adjacent-targets.md) also requires analysis of Class C.

For the total count $N$ the integer and nonintegral half-integer parts use the deficit parameters $2h$ and $4L$, respectively. Both tend to infinity. By the [pointwise asymptotics with explicit constants](../04-asymptotics-and-sampling/relative-error-bounds.md), changing the argument by a fixed amount gives a ratio tending to 1 for each part and hence also for the total.

### Verifying the bound of 21.5%

Truncation only decreases the two series in the denominator. In the numerator we need only terms with $g=1$ or $g\mid 2$. After truncating at $c\le B$ the tails are at most $4/B$ and $3/(2(B-1))$, respectively, by $\sum 1/T_b=2,\sum 1/S_b=3/4$. The program uses fixed-point integer arithmetic with outward rounding. It gives an upper bound of approximately 0.21445 on $\gamma_1$ and a lower bound of approximately 3.1014 on $\kappa$.

~~~python
from math import gcd,isqrt
from fractions import Fraction as F
B=1500
scale=10**14
def series(P,t):
    top=adj=0
    for i,b in enumerate(P):
        for c in P[i+1:]:
            g=gcd(b,c)
            y=g*scale//(b*c)
            top+=y
            if t%g==0:adj+=y+1
    return F(top,scale),F(adj,scale)
U,u=series([b*(b-1)//2 for b in range(2,B+1)],1)
V,v=series([b*(b-2) for b in range(3,B+1)],2)
u+=F(4,B)
v+=F(3,2*(B-1))
t=F(isqrt(2*scale*scale),scale)-F(1,2)
def score(t,U,V):
    return t*U+(2*t-1)*(V-F(3,4))
den=min(score(a,U,V) for a in (t,t+F(1,scale)))
num=max(score(a,u,v) for a in (t,t+F(1,scale)))
assert num*200<den*43
print(float(U),float(V),float(u),float(v))
print(float(num/den),float((t+F(1,2))*den))
~~~

## 3. The gap between the record and the limiting curve

Write $Y=\log X$. We prove that for every $\epsilon>0$,
```math
 \frac{\sqrt X}{Y^2\log Y}\ll\kappa\sqrt X-B(X)
 \ll_\epsilon\frac{\sqrt X}{Y^{2-\epsilon}} . \tag{5}
```

### The contributions of all primes cannot simultaneously attain their upper bounds

It suffices to consider a target attaining $B(X)$. By the preceding two sections it satisfies $M\sim X$ and (3). For each odd prime $p\nmid h$ take $b=p,c=p+1$. The two triangular numbers have greatest common divisor $p$, so the loss is at least $c_0/p^3$ for some $c_0>0$. In the range $Y<p\le4Y$ we have $\sum_p\log p\sim3Y$, while $\log h\le Y/2+O(1)$. Hence at least a constant multiple of $Y/\log Y$ primes fail to divide $h$. Multiplying the losses by $h\asymp\sqrt X$ already exceeds the error in (2), giving the left-hand inequality of (5). We used the prime number theorem here. Chebyshev's upper and lower bounds also suffice if we enlarge the right endpoint of the interval.

### Realizing the contributions of many primes simultaneously

The truncation $c\le R$ from Section 2 alone would lose one power of the logarithm in the remainder. The key is that many larger pairs $b,c$ still have greatest common divisors dividing the same small common multiple. Write
```math
 Q=\operatorname{lcm}(1,2,\ldots,R)^3 .
```
We prove for both sequences that whenever $Q\mid x$,
```math
 U_P(0)-U_P(x)\ll_\epsilon R^{-2+\epsilon}. \tag{6}
```

First use the tail estimate of Section 1 to discard $c>R^2$. If $g=\gcd(P_b,P_c)\nmid Q$, some prime power $q\mid g$ satisfies $q\nmid Q$, so $q>R$. For sufficiently large $R$, $q$ cannot be a power of 2. Indeed, $Q$ contains a power of 2 larger than $(R/2)^3$. Since at most one of $b,b-2$ is divisible by 4, the power of 2 in $P_b$ is at most $2R^2$ for either sequence.

Fix an odd prime power $q$ and write $r=1$ or 2 to handle both products $b(b-r)$ at once. Since $q$ divides this product and is coprime to $r$, we have
```math
 b=qu\ \text{or}\ qu+r,\qquad
 c=qv\ \text{or}\ qv+r,\qquad 1\le u\le v\le R^2/q .
```
Hence $q\le R^2$, and
```math
 g\le qD,\quad
 D=\gcd\big(u(qu+\sigma r),v(qv+\tau r)\big),
 \qquad \sigma,\tau\in\{-1,1\}.
```
The greatest common divisor of the two parenthesized factors divides $r(\sigma v-\tau u)$, which is nonzero since otherwise $b=c$. Hence $D\le ruv(u+v)$.

Group $u,v$ into dyadic intervals $u\asymp A,v\asymp B$ with $A\le B$. For fixed $u$, $D$ divides $u(qu+\sigma r)$, giving only $O_\epsilon(R^\epsilon)$ possibilities, and $D\ll AB^2$. For each possibility the congruence
```math
 v(qv+\tau r)\equiv0\bmod D
```
has at most $O_\epsilon(R^\epsilon(1+B/D))$ solutions $v$ in the interval. A prime not dividing $2q$ cannot divide both factors. Primes dividing $q$ can occur only in the first factor. When $r=2$ the common divisor of the two factors is at most 2, so there are only a bounded number of residue classes at powers of 2. This proves the congruence count.

Absorbing the arbitrarily small powers into the error gives $\sum_{u,v}D\ll_\epsilon R^\epsilon A^2 B^2$ in this block. Since the denominator satisfies $P_bP_c\gg q^4 A^2B^2$, the block contributes at most $O_\epsilon(R^\epsilon/q^3)$ to (6). Sum first over dyadic blocks and then over $q>R$ to obtain (6).

### Existence of an integer plateau satisfying all the conditions

Take $R=\lfloor c\log X\rfloor$. Since $\log Q=O(R)$, choose a small positive constant $c$ with $Q\le X^{1/1000}$. Take $\delta=Y^{-2}$. We now require both $k,h$ in Section 2 to be multiples of $Q$. An admissible plateau still exists.

Specifically, in $(1-\delta)\sqrt{2X}\le k\le\sqrt{2X}$ take $k=Qm$, giving $J\asymp\delta\sqrt X/Q$ consecutive values of $m$. To place all five fractional parts in $(1-\delta,1)$, use for each coordinate a periodic triangular function centered at $1-\delta/2$ with base width $\delta$ and height 1, then multiply the five functions. Each function has Fourier coefficients with absolute sum 1, constant term $\delta/2$ and absolute tail sum $O(1/(\delta H))$ above frequency $H$. This follows by convolving two interval indicators of equal width, translating and normalizing the height.

Take $H=\lceil Y^{20}\rceil$. For $0<\max|a_d|\le H$,
```math
 \left\|Q\sum_{d=2,3,5,6,7}a_d\sqrt d\right\|
 \gg (QH)^{-15}.
```
Subtract the nearest integer and take the norm in $\mathbb Q(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$. The other fifteen factors of the resulting nonzero integer are all $O(QH)$, proving the estimate. Summing geometric series shows that the average of the product of the five functions is
```math
 (\delta/2)^5+O\big((QH)^{15}/J+1/(\delta H)\big)>0 .
```
Thus such a $k$ exists. Take $h$ as in Section 2. Rounding it down to a multiple of $Q$ costs less than $Q$, which is below $\delta k$. The minimum sum comparison still holds. Substituting (6) into (2) gives the right-hand inequality of (5).

## 4. A lower bound for the count with at most two distinct positive values at record targets

Now let $M$ itself be a record target and take $X=M$ and $Y=\log M$ in the preceding section. By (2), (3), (5) and monotonicity of $F$,
```math
 U-U_T(h)+V-U_S(L)\ll_\eta Y^{-2+\eta} \quad(\eta>0).
 \tag{7}
```
Fix any small $\delta>0$ and take $Z=Y^{1-\delta}$. Let $\mathcal E$ consist of the positive integers $m\le Z$ that fail to divide both $h,L$ simultaneously. For $m\ge3$ use the pairs $b=2m,c=2m+1$ and $b=m,c=m+2$ from Section 2. If $m\in\mathcal E$ at least one term loses $\gg m^{-3}$, and distinct $m$ never count the same pair in the same sequence twice. Eventually 1 and 2 do not belong to $\mathcal E$. Thus
```math
 \sum_{m\in\mathcal E}\frac1m
 \le Z^2\sum_{m\in\mathcal E}\frac1{m^3}
 \ll_\eta Z^2Y^{-2+\eta}=o(1)
 \quad(0<\eta<2\delta). \tag{8}
```
Moreover, $|\mathcal E|\ll_\eta Z^3Y^{-2+\eta}=o(Z/\log Z)$.

**A lower bound on gaps between successive records.** If the next record occurs at $M'\le2M$, use the same $Z$ for both records. Outside the two exceptional sets, almost all odd primes up to $Z$ divide both $h,L$ at both records. They therefore divide $k=2h-L$ and the target $\binom k2-h$, and likewise divide $M'$. Their product is at least $\exp(c_1 Z)$. Thus the gap $M'-M$ is at least this product. If $M'>2M$ the claim is immediate. Taking $\delta$ smaller than $\epsilon$ gives the stated lower bound on the gap.

**A lower bound for the count with at most two distinct positive values.** Fix $1<\beta<\sqrt{\mathrm e}$ and put $B=\lfloor Z^\beta\rfloor$. We count integers $3\le b\le B$ for which both $b,b-1$ divide $h$. First remove the following three types.

1. Either $b$ or $b-1$ has a prime factor exceeding $Z$. By the reciprocal prime sum formula this removes at most
```math
 2B\sum_{Z \lt p\le B}\frac1p
 =(2\log\beta+o(1))B .
```
2. Either $b$ or $b-1$ has a prime power factor $p^a$ exceeding $Z$ with $a\ge2$. Convergence of $\sum_p\sum_{a\ge2}p^{-a}$ shows that this removes $o(B)$ integers.
3. One of the two numbers has a divisor in $\mathcal E$. By (8) this removes $o(B)$ integers.

Since $2\log\beta<1$ a positive proportion remains. All prime power factors of both numbers divide $h$, and $b,b-1$ are coprime, so $T_b\mid h$. Each $b$ gives a distinct optimizer with $h/T_b$ copies of $b$ and the rest ones. There is room for the ones since $b\ge3$ and $h<k$. Taking $\beta$ sufficiently close to $\sqrt{\mathrm e}$ and $\delta$ sufficiently small proves Result 3.

The reciprocal prime sum formula used here also follows directly from the prime number theorem. Partial summation on $[Z,Z^\beta]$ gives two endpoint terms of size $o(1)$ and a middle integral $(1+o(1))\int_Z^{Z^\beta}dt/(t\log t)=\log\beta+o(1)$.

## 5. Reproducing the results for the first million targets

Run the Python code below from the project root. Process one plateau at a time and reuse the result for identical denominators, residues and deficits. On integer plateaus also distinguish $L$, and use an extra bit for the boundary case on the square-root-of-2 lattice. See [Section 6 of the counting method](counting-with-at-most-three-values.md). Each output row gives the cutoff, the first target attaining the maximum, the counts there and at both neighbors, and the count there with at most two distinct positive values.

~~~python
import sys
sys.path.insert(0,"lab")
from math_ai.frontier.compare_unrestricted import records
from math_ai.theory.prices import FAMILIES, grid, H
from math_ai.theory.three_counts import three_count
from math_ai.theory.choices import two_solutions

memo={}
best=pos=0
start=1
for _,_,i,n,end in records(10**6):
    f=FAMILIES[i]
    info=(start,end,f.cost(n),[(f,n)])
    unit=grid(info[2])
    for m in range(start,min(end,10**6)+1):
        if not unit or m<=381:
            val=three_count(m,info)
        else:
            d,p=unit
            h=H(d,p)-m
            if d==1:
                extra=max(-2,2*h-p)
            else:
                extra=(d==2 and p%4==0 and m==H(2,p-1)+3)
            key=d,p%d,h,extra
            if key not in memo:memo[key]=three_count(m,info)
            val=memo[key]
        if val>best:pos,best=m,val
        if m in (1000,10000,100000,1000000):
            print(m,pos,three_count(pos-1),best,three_count(pos+1),len(two_solutions(pos)))
    start=end+1
~~~

[How the three growth rates alternate](../../05-few-distinct-values/ratios-at-adjacent-targets.md) · [Record counts for at most two distinct positive values](records-with-at-most-two-values.md) · [Where unrestricted records occur](../../03-growth-and-records/adjacent-ratios-and-records.md)
