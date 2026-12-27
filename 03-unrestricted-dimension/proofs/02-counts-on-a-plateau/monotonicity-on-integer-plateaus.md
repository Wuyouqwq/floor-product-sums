# On an integer plateau the number of exact optimizers cannot decrease as the target decreases

If $g(M)=k$ is an integer, the plateau has right endpoint $\binom k2$. Write $h=\binom k2-M$, $L=2h-k$ and $N_k(h)=N(M)$. For $k\ge12$ the exact optimizer count splits into two parts,
```math
N_k(h)=I_k(h)+J(L).
```
where $I_k$ counts integral solutions and $J$ counts half-integral solutions with at least one nonintegral coordinate. See [equation (3)](injections-and-step-sizes.md) for the corresponding partitions. For $L<-1$ set $J(L)=0$. With $k$ fixed, decreasing $M$ by 1 increases $h$ by 1 and $L$ by 2. We prove that $J(L+2)-J(L)$ always offsets any decrease in the integral count.

**Theorem.** For every integer $L\ge-3$,
```math
J(L+2)-J(L)\ge1.
```
with equality only at $L=0$. More strongly, let $\Delta_d f(L)=f(L+d)-f(L)$. Take any finite set of distinct integers $b_i\ge6$ and put $d_i=4b_i(b_i-1)$ and $T=L+\sum_i d_i$. For every integer $L$,
```math
 \Delta_2\prod_i\Delta_{d_i}J(L)
 \begin{cases}
 =0,&T<-3,\\[0pt]
 =1,&T=0,\\[0pt]
 \ge2,&T\ge-3,\ T\ne0 .
 \end{cases}
```
The empty set gives the assertion for $J(L+2)-J(L)$. The appendix supplies the necessary integer and rational checks. The higher differences concern the entire sequence $J$. To apply them to targets, all targets must lie on one plateau with $k\ge12$. Steps $2,d_i$ in $L$ then correspond to steps $1,2b_i(b_i-1)$ in $h$, respectively.

The [net correction](two-step-differences.md) $Q(L)$ also subtracts from $J(L)$ the triangular partitions whose corresponding coordinate sum exceeds $k$. For instance $J(0)=5,J(2)=6$, yet $Q(0)=Q(2)=5$. Here it suffices to prove that $J$ strictly increases over two levels.

**Corollary for the original problem.** Within any plateau of integer minimum sum, the exact optimizer count is nondecreasing as $M$ decreases. If the targets corresponding to $h$ and $h-1$ both lie on that plateau, the adjacent counts are equal if and only if
```math
h\in\{1,2,4,5,7,8,11,14,17\},\quad h<\lfloor k/2\rfloor,
\qquad\text{or}\qquad(k,h)=(12,7).
```
When $2h-k<-1$ both half-integral counts vanish. Thereafter the half-integral count increases by at least one per step. The [classification of the integral branch](injections-and-step-sizes.md) gives three decreases, each by one. Only $(12,7)$ corresponds to $J(2)-J(0)=1$. Thus $N(60)=N(59)=9$, and at the other two positions the total still increases. Section 3 of the same paper checks the plateaus with $k<12$ separately.

## 1. A common generating function for all integer plateaus

Set $q=x^2$ and $w_i^\pm=i(2i\pm1)$ for $i\ge0$. Let $H_d^\pm(q)$ generate unordered sums of exactly $d$ terms of the corresponding sequence, with repetitions allowed. Since $w_0^\pm=0$, this amounts to taking at most $d$ positive terms. Abbreviate $E_r=H_r^-$ and $O_s=H_s^+$. Retaining only four types of even integers, write
```math
 W(q)=\prod_{a\in\{4,12,24,40\}}(1-q^a)^{-1},
 \qquad D_d^\pm(q)=(1-q)W(q)H_d^\pm(q).
```
Let $D_d^\pm(n)$ denote coefficient number $n$, indexed from zero. Coefficients at negative indices are always zero.

Multiply $x\sum_LJ(L)x^L$ by $1-x^2$. Fix the multiset of all $b\ge6$, then the multiset of all $a\ge2$, whose cardinality we denote by $y$. From [the counting formula (3)](injections-and-step-sizes.md) extract the common factor
```math
 x^{4\sum_{b\ge6} b(b-1)+4\sum_{a\ge2}a^2+y},
```
The remaining series is exactly
```math
 \begin{aligned}
 F_y(x)&=\sum_{v\ge1}x^{(v-1)(v-1+2y)} G_v(x),\\[0pt]
 G_v(x)&=\sum_{r+s=2v}
 \frac{x^{rs}(1-q)W(q)E_r(q)O_s(q)}
 {(1-x^p)(1-x^{p+4})},\qquad p=2v-1 .
 \end{aligned} \tag{1}
```
The two denominators come from the unrestricted choices $a=0,1$. Even and odd $n$ have the forms $2i$ and $2i+1$, respectively, giving $n(n-1)=2w_i^-$ or $2w_i^+$.

We will prove $[x^m]F_y\ge2$ for all $y,m\ge0$ with the single exception $[x^3]F_0=1$. This suffices for the result on higher differences. Indeed,
```math
 \Delta_2\prod_i\Delta_{d_i}J(L)
 =[x^{T+3}]\left(\prod_i(1-x^{d_i})\right)
 (1-x^2)\,x\sum_{u\in\mathbb Z}J(u)x^u .
```
Each factor $1-x^{d_i}$ cancels precisely the geometric series of part $b_i$. Thus we need only forbid these $b_i$ in the sum above, leaving every $F_y$ unchanged. The pair of empty multisets is always retained. Any nonempty multiset gives a common factor of degree greater than $3$, so the value $1$ occurs precisely at $T=0$.

## 2. Why checking four thousand levels suffices

The contribution of $v=1$ in (1) is large. To show that it dominates the other levels, first bound their total possible decrease, then compare the two growth rates as functions of $m$. Write $\nu(P)$ for the sum of the absolute values of all negative coefficients of a series $P$. Sections 3 to 5 prove the following two bounds.

1. For fixed $v$, among the terms with $r+s=2v$ and $\max(r,s)\ge8$,
```math
 \sum_{r,s}\nu\big((1-q)WE_rO_s\big)\le553904. \tag{2}
```
2. For all terms with $0\le r,s\le7$ and $r+s$ even and at least $4$, put $p=r+s-1$. Then
```math
 \sum_{r,s}\nu\left(\frac{(1-q)WE_rO_s}{(1-q^p)(1-q^{p+4})}\right)=47. \tag{3}
```

Only $v\ge4$ occurs in (2). Since $\gcd(p,p+4)=1$, any given integer at most $m$ has at most $1+m/(p(p+4))$ representations using these two parts. Multiplying (3) by $(1+x^p)(1+x^{p+4})$ restores the required denominators. Thus the absolute value of the total negative contribution from $v\ge2$ to coefficient $m$ is at most
```math
188+554000\left(\sqrt m+\frac m4\left(\frac17+\frac19\right)\right).
```
Here we used $v\le1+\sqrt m$ and $1/[p(p+4)]=(1/p-1/(p+4))/4$. For $m\ge4000$ this bound is less than $45000m$.

All coefficients of $G_1$ are nonnegative since $(1-x^2)/(1-x)=1+x$. For the two nonintegral entries let both values of $n$ range over $0,\ldots,13$. This gives $\binom{15}2=105$ multisets, with exponent $rs+\sum n(n-1)$ at most $312$. Choose either term of $1+x$, then the unique number from $0$ to $7$ of copies of $5$ that makes the remainder of the form $8T$. Then $T\ge(m-348)/8$. Completing the sum with $8,24,48,80$ and blocks of eight copies of $5$ amounts to partitioning $T$ into parts $1,3,6,10,5$. After eliminating the part $1$, the volume of the four-dimensional simplex bounds the lattice point count from below, since rounding every coordinate down stays inside the simplex. Hence
```math
 [x^m]G_1\ \ge
\  \frac{210(m-348)^4}{8^4\cdot 4!\cdot3\cdot6\cdot10\cdot5}
 >100000m\qquad(m\ge4000).
```
This proves the infinite tail. For $m\le4000$ we need only $v\le64$ and $0\le y\le2000$. Larger $y$ leave only $G_1$, just as for $y=2000$. The last step of the appendix expands (1) directly, giving the lower bound and unique exception stated in Section 1.

## 3. A uniform lower bound for one partition class

Fix one sign and suppress its superscript. Put $A=69120$ and define
```math
 f(n)=
 \begin{cases}
 \min_{8\le i\le60}D_i(n),&0\le n<5000,\\[0pt]
 \lceil 0.06n^4/A\rceil,&n\ge5000 .
 \end{cases}
```

**Lemma.** For every $r\ge8$ we have $D_r(n)\ge f(n)$. Moreover $f(n)\ge0$ for $n\ge870$, and $\nu(f)\le500000$. In the minus class, for $r\ge17$ the sequence $D_r^-(n)$ is everywhere nonnegative.

The key is to reduce infinitely many possible slot counts to nine. Let $B_i(n)=\max_{0\le t\le n}\max(0,-D_i(t))$. Section 4 will show that for $n\ge10000$,
```math
 A\sum_{i=0}^7 B_i(n)\le0.006n^4,\qquad
 A D_8(n)\ge0.06n^4. \tag{4}
```
Taking the logarithmic derivative of $\sum_{r\ge0}H_r(q)z^r=\prod_{\ell\ge0}(1-zq^{w_\ell})^{-1}$ with respect to $z$ gives Newton's recurrence
```math
 rD_r(n)=\sum_{j=1}^r\sum_{\ell\ge0}D_{r-j}(n-jw_\ell). \tag{5}
```

**First consider $n<10000$.** For $n<870$ there are at most $869$ positive terms, so a direct check for $r\le869$ suffices, including the claim for $r\ge17$ in the minus class. The computation also gives $f(n)\ge0$ for $870\le n<10000$, verifies $\nu(f)\le500000$, and establishes the lower bound for $8\le r\le60$.

For $870\le n<10000$ and $r\ge61$, induct on $r$. In (5) the terms with $r-j\ge8$ and $\ell=0$ first give at least $(r-8) f(n)$. The remaining terms are bounded below by
```math
\begin{aligned}
 g(n)={}&\sum_{j=1}^{53}\sum_{\ell\ge1} f_+(n-jw_\ell)
 -\sum_{\ell\ge1}\sum_{j\ge1} f_-(n-jw_\ell)\\[0pt]
 &-\sum_{i=0}^7 B_i(n)\#\{\ell\ge0:(61-i)w_\ell\le n\},
 \qquad f_\pm=\max(0,\pm f).
\end{aligned}
```
We retain only the $53$ guaranteed columns of positive terms and subtract every negative term. Here $g$ is entirely determined by the finite table. The appendix checks $g(n)\ge8f(n)$, completing the induction.

**Next consider $n\ge10000$.** Again induct on $r$. For $r=8$ we already have (4). Set $X=\sqrt{n/2}\ge70$ and $C=0.06n^4/A$. For $r\ge9$ the terms with $r-j\ge8$ and $\ell=0$ contribute at least $(r-8)C$. Among the remaining positive terms keep only $j=1$. For $1\le\ell\le X/4-1/4$ we have $w_\ell\le n/16$. Extending to $\ell\le X/2-1/4$ gives $w_\ell\le n/4$. Since $n-w_\ell\ge5000$, the induction hypothesis gives a combined contribution of at least
```math
 C\left[(15/16)^4(X/4-5/4)+(3/4)^4X/4\right]>(0.27X-1)C .
```
We first count the entire second range at the lower rate, then add the difference for the first range.

At most $X+1.5$ nonnegative indices $\ell$ satisfy $w_\ell\le n$. By (4) the terms with $r-j<8$ subtract at most $0.1(X+1.5)C$. For the terms with $r-j\ge8$, fixing $\ell\ge1$ makes the indices $n-jw_\ell$ distinct, so the subtraction is at most $\nu(f)\le500000$. Together the two classes subtract at most $0.101(X+1.5)C$. Since $0.27X-1>8+0.101(X+1.5)$ we obtain $D_r(n)\ge C$, and integrality suffices. Only (4) remains to prove the lemma.

## 4. Controlling the nine fixed slot counts

To keep the verification finite, we use explicit inequalities for $n\ge N=350^2$. Set
```math
 \mathcal C_i=(1,1,4,4,40,1,1,1)_i,\qquad 0\le i\le7 .
```
For $10000\le n\le N$ check (4) directly and verify $AB_i(N)\le\mathcal C_i N^4/10000$. We now prove that for $n\ge N$,
```math
 A D_i(n)\ge-\mathcal C_i n^4/10000 \ (i\le4),\qquad
 D_i(n)\ge0 \ (5\le i\le7),\qquad A D_8(n)\ge0.06 n^4 .
```
Equation (4) then follows from $\sum_i\mathcal C_i=53<60$.

### Four parts with unrestricted multiplicities

Put $P(t)=t_+^3+120t_+^2+4000t_+$, where $t_+=\max(0,t)$. For $t\ge0$,
```math
 A[q^t]W(q)=\mathbf1_{4\mid t}P(t)+R(t),\qquad
 |R(t)|\le608t+83000 .
```
Indeed $W$ is a proper rational function. Its poles are roots of unity of exponent $120$ and have multiplicity at most four. Partial fractions show that on each residue class modulo $120$ the coefficients are polynomial of degree at most three. It is enough to check the first four terms of each class. On multiples of four, after subtracting $t^3+120t^2$ the result is $ct+d$ with $|c-4000|\le608,\ |d|\le83000$. Since $R$ is also supported on multiples of four, the same bound holds for $|R(t)-R(t-1)|$.

### Finitely many cycles and integral bounds

Write $S_j(q)=\sum_{\ell\ge0}q^{jw_\ell}$. Express the bivariate generating function of the preceding section as $\exp(\sum_{j\ge1}z^j S_j/j)$ and expand it,
```math
 H_i(q)=\sum_{J\vdash i}a_J\prod_{j\in J} S_j(q),\qquad
 a_J=\prod_j\frac1{j^{m_j}m_j!},
```
where $m_j$ is the multiplicity of part $j$. Label the occurrences in $J$ individually.

We bound the convolution of $\prod_{j\in J}S_j$ with $t_+^d$ from above. For $d=0$ take $t_+^0=\mathbf1_{t\ge0}$. Put
```math
 V(J,d;n)=
 \frac{d!\,n^d}{\Gamma(1+d+|J|/2)}
 \prod_{j\in J}\sqrt{\frac{\pi n}{8j}},
 \qquad
 U(J,d;n)=\sum_{I\subseteq J}(3/2)^{|J|-|I|}V(I,d;n).
```
Give each atom of $S_j$ mass one. Its total mass on $[0,t]$ lies between $\sqrt{t/(2j)}-1/4$ and $\sqrt{t/(2j)}+3/2$ by solving a quadratic inequality. Since the test function is nonincreasing in each atom location, for an upper bound we may replace each measure by the continuous distribution $d\sqrt{t/(2j)}$ plus mass $3/2$ at the origin. Successive integrations give $U$. The purely continuous integral is $V$. The only integration formula needed is
```math
 \int_0^n(n-t)^a t^{-1/2}\,dt
 =n^{a+1/2}\frac{\Gamma(a+1)\sqrt\pi}{\Gamma(a+3/2)} .
```
For a lower bound remove mass $1/4$ from the left end of each continuous distribution. A union bound on the losses in individual coordinates gives, for $J=1^i$, a convolution of at least $V(1^i,d;n)-(i/4)V(1^{i-1},d;n)$.

### Cancellation at fourth roots of unity

Write $\mathbf1_{4\mid t}$ as $\tfrac14\sum_{\omega^4=1}\omega^t$. In the adjacent difference, $\omega=1$ gives $[P(t)-P(t-1)]/4\ge3t_+^2/4$. Thus this part of $AD_i(n)$ is nonnegative, and keeping only $J=1^i$ gives at least
```math
 M_i(n)=\frac3{4i!}\left[V(1^i,2;n)-\frac i4 V(1^{i-1},2;n)\right]\qquad(i\ge1).
```

The other three roots require cancellation. If $\omega$ has order $a=2,4$ and $a\nmid j$, then $w_\ell^-\equiv\ell$ and $w_\ell^+\equiv-\ell\pmod4$. Hence the partial sums of the phases $\omega^{-jw_\ell}$ have absolute value at most $b_{aj}$, with $b_{aj}=\sqrt2$ when $a=4$ and $j$ is odd, and $b_{aj}=1$ otherwise.

In $J$ select up to $d$ parts satisfying $a\nmid j$, taking as many as possible in descending order. Denote the selection by $K=K(J,a,d)$. For $t_+^d$, summation by parts in these coordinates successively bounds the absolute value by
```math
 \left(\prod_{j\in K}b_{aj}\right) U(J\setminus K,d;n).
```
More precisely, fix the unselected coordinates and write $u$ for the remainder. The kernel is $`(u-\sum_{j\in K}jw_{\ell_j})_+^d`$. Applying the product of the preceding-minus-following difference operators in the individual coordinates gives a nonnegative mixed difference, since the first $`d`$ derivatives of $`t_+^d`$ are nonnegative, using a step function under the integral for the final derivative. The mixed differences telescope to $u_+^d$. For summation by parts, multiply by the partial sum bounds for the phases and then treat the unselected coordinates. The same bound applies to $P(t-1)$.

Thus the absolute remainder is at most $\sum_{J\vdash i}a_J e(J;n)$, where $c_1=4000,c_2=120,c_3=1$ and
```math
\begin{aligned}
 e(J;n)={}&608U(J,1;n)+83000U(J,0;n)\\[0pt]
 &+\sum_{a=2,4}\sum_{d=1}^3
 \lambda_a c_d\left(\prod_{j\in K(J,a,d)}b_{aj}\right)
 U(J\setminus K(J,a,d),d;n),\\[0pt]
 &\lambda_2=1/2,\qquad\lambda_4=1 .
\end{aligned}
```
The factor $\lambda_a$ accounts for both terms of the difference and the number of corresponding roots of unity.

Only one rational comparison at $n=N$ is needed. For $i\le4$ every error exponent is at most $4$. For $5\le i\le8$ every exponent is at most $2+i/2$. Indeed, when $d=3$, either at least two parts have been removed or every remaining part is at least $2$ and $i\ge3$. For $d=1,2$ and the remainder the degree bounds are immediate. Dividing by the corresponding power makes the error bound nonincreasing, while $M_i(n)/n^{2+i/2}$ is nondecreasing. The appendix uses rational bounds to verify that the error for $i\le4$ is at most $\mathcal C_iN^4/10000$ and checks a lower bound on $M_i$ minus the error for $5\le i\le8$. This proves (4) and the lemma.

## 5. From the lower bound for one class to the negative mass for two classes

First consider an argument that applies to both products. Suppose the first factor has coefficient lower bound $f(t)$, negative only at $t<T$. The second counts multisets of at most $d$ parts, possibly split into two classes with separate cardinality bounds. Choose a threshold $a$ and suppose $f(t)\ge70000$ for $t\ge a$.

Treat each partition in the second factor separately. If a negative contribution involves a part of weight at least $a$, remove a largest part and transfer its weight back to the first factor. This gives a positive contribution at index $t'\ge a$. For a fixed receiving partition and index $t'$, the removed weight lies in $[t'-T+1,t']$. If the absolute negative contributions from all possible sources sum to at most $70000$, the entire product is bounded coefficientwise below by
```math
 \left(\sum_{t\ge0}(f(t)-70000\mathbf1_{t\ge a})q^t\right)
 \cdot\{\text{partitions in the second factor using only weights below }a\}. \tag{6}
```
If the receiving partition still contains a large part, retain only nonnegativity after cancellation. If all its parts are small, subtract the reserve of $70000$. The right side is automatically nonnegative from degree $d(a-1)+T$ onward.

### At least one class has eight or more terms

If $r\ge17$, the lemma gives coefficientwise nonnegativity of $D_r^-O_s$. Of the remaining terms, first take those with $8\le r\le16$ and $s\le16$, using $D_r^-O_s$. The rest with $\max(r,s)\ge8$ necessarily have $s\ge8$ and $r\le16$, so use $D_s^+E_r$.

For each class use the corresponding $f$ of Section 3 with $T=870$, $a=1500$ and $d=16$. The appendix checks $f\ge-6475$ and, for $t\ge1500$, $f(t)\ge70000$. Within one class, consecutive weights above the threshold $1500$ differ by more than $100$, so an interval of $870$ integers contains at most nine choices. Thus the total required is at most $9\cdot6475<70000$.

Summing the absolute values of the negative coefficients in (6) over $0\le n<24870$ gives the following table. In each row $i$ is the number of slots in the second factor.

| Lower bound for the first factor | $i=0$ | $1$ | $2$ | $3$ | $4$ | $5$ to $16$ |
|---|---:|---:|---:|---:|---:|---:|
| $D_r^-$ | 94490 | 8 | 3 | 0 | 0 | 0 |
| $D_s^+$ | 459098 | 176 | 101 | 12 | 16 | 0 |

For fixed $v$ each $i$ in a given row corresponds to at most one pair $(r,s)$. Summing gives (2).

### Both classes have fewer than eight terms

For the possible values $p=3,5,7,9,11,13$ let
```math
 C_p(q)=\frac{(1-q)W(q)}{(1-q^p)(1-q^{p+4})},\qquad
 f(t)=\min_p[q^t]C_p(q).
```
Each $C_p$ is a proper rational function with poles of multiplicity at most five. Put $P_p=\operatorname{lcm}(120,p,p+4)$. On each residue class modulo $P_p$ the coefficients are a polynomial of degree at most four. Starting at $2500$, the first term of each class is at least $70000$, with forward differences of orders one to four nonnegative at that term. Expansion in the binomial basis gives $f(t)\ge70000$ for all $t\ge2500$. Direct checks at smaller indices give $f\ge-1185$, with negative values possible only for $t<1240$.

In (6) take $T=1240$, $a=2500$ and $d=14$, with second factor $E_r O_s$. Together the two classes of positive weights are precisely the triangular numbers, without repetitions. From $2500$ onward adjacent weights differ by more than $70$, giving at most $18$ possible sources, and $18\cdot1185<70000$. The coefficients in (6) are verified to be nonnegative throughout $1704\le n<36240$ and are automatically nonnegative at higher degrees. Finally compute the actual $C_{r+s-1}E_r O_s$ for $0\le n<1704$ over all $(r,s)$ in (3), obtaining total negative mass $47$. This proves the theorem.

## Appendix. Complete finite verification

Run the following code with the Python 3 standard library, leaving assertions enabled. The final output should be `OK`. All finite comparisons use integers or rationals. Square roots are bounded by rounding outward using integer square roots, with $3.14<\pi<22/7$ and $1.772<\sqrt\pi<1.773$.

The last step accelerates convolution by packing coefficients into integers with $192$ bits per slot. Here the degree in $q$ is at most $2000$ and weight number $j$ in either class is at least $j^2$. Taking $t=1/64$, the sum of the truncated coefficients involved in the multiplication is at most
```math
 e^{2000t}\prod_{j\ge1}(1-e^{-tj^2})^{-2}
 \le \exp(2000t+\sqrt{\pi/t}\textstyle\sum_{u\ge1}u^{-3/2})<2^{192}.
```
Here we used $\sum_{j\ge1}e^{-utj^2}\le\sqrt\pi/(2\sqrt{ut})$ and $\sum_{u\ge1}u^{-3/2}<3$. Hence carries cannot cross between retained slots.

~~~python
from math import factorial, isqrt, lcm, prod
from fractions import Fraction as Q
from itertools import accumulate

A, N = 69120, 350**2
caps = [1,1,4,4,40,1,1,1]   # Units of one ten-thousandth

def repeat(f,w):
    f=f.copy()
    for n in range(w,len(f)):
        f[n]+=f[n-w]
    return f

def W(M):
    f=[1]+[0]*M
    for w in (4,12,24,40):
        f=repeat(f,w)
    return f

def base(M):
    w=W(M)
    return [a-b for a,b in zip(w,[0]+w)]

def check_W():
    w=W(479)
    for t in range(0,120,4):
        y=[A*w[i]-i**3-120*i**2 for i in range(t,480,120)]
        c=Q(y[1]-y[0],120)
        d=y[0]-c*t
        assert abs(c-4000)<=608 and abs(d)<=83000
        assert all(z==c*(t+120*i)+d for i,z in enumerate(y))

def cycles(r,m=8,J=(),p=Q(1)):
    if r==0:
        yield J,p
    for j in range(1,min(r,m)+1):
        yield from cycles(r-j,j,J+(j,),p/j/(1+J.count(j)))

def gamma2(k,upper):
    if k%2==0:
        return Q(factorial(k//2-1))
    if k==1:
        return Q(1773 if upper else 1772,1000)
    return Q(k-2,2)*gamma2(k-2,upper)

def V(J,d,mode=0):
    # mode 0 gives U, modes 1 and -1 the upper and lower bounds for the purely continuous integral
    pi=Q(314,100) if mode<0 else Q(22,7)
    atom=Q(0) if mode else Q(3,2)
    coef=[Q(1)]
    for j in J:
        z=isqrt(pi.numerator*N*10**8//(pi.denominator*8*j))
        b=Q(z+int(mode>=0),10**4)
        coef=[atom*x+b*y for x,y in zip(coef+[0],[0]+coef)]
    return factorial(d)*N**d*sum(c/gamma2(2*d+2+i,mode<0)
                                for i,c in enumerate(coef))

def err(J):
    z=608*V(J,1)+83000*V(J,0)
    for order in (2,4):
        for d,c in enumerate((0,4000,120,1)):
            if not c:continue
            rem=list(J)
            a=Q(1,2) if order==2 else Q(1)
            k=0
            for j in J:
                if j%order and k<d:
                    rem.remove(j)
                    k+=1
                    if order==4 and j%2:
                        a*=Q(1415,1000)
            z+=a*c*V(rem,d)
    return z

def check_far():
    check_W()
    for r in range(9):
        e=sum(p*err(J) for J,p in cycles(r))
        if r<5:
            assert 10000*e<=caps[r]*N**4
        else:
            b=Q(3,4)/factorial(r)*(V([1]*r,2,-1)
                                  -Q(r,4)*V([1]*(r-1),2,1))
            assert b-e>=(Q(6,100) if r==8 else 0)*N**4

def slots(f,R,b,limit=None):
    M=len(f)-1
    if limit is None:limit=M
    H=[f.copy() for _ in range(R+1)]
    i=1
    while (w:=i*(2*i+b))<=min(M,limit):
        for t in range(1,R+1):
            h=H[t]
            h[w:]=map(int.__add__,h[w:],H[t-1])
        i+=1
    return H

def floor_bound(n):
    return (6*n**4+100*A-1)//(100*A)

def check_mid(b):
    H=slots(base(N),8,b)
    B=[0]*8
    for t in range(N+1):
        for i in range(8):
            B[i]=max(B[i],-H[i][t])
        if t>=10000:
            assert 1000*A*sum(B)<=6*t**4
            assert H[8][t]>=floor_bound(t)
    for i,x in enumerate(B):
        assert 10000*A*x<=caps[i]*N**4

def check_near(b):
    M=9999
    H=slots(base(M),60,b)
    f=list(map(min,zip(*H[8:])))
    small=slots(base(869),869,b)
    assert f[:870]==list(map(min,zip(*small[8:])))
    if b==-1: assert min(map(min,small[17:]))>=0
    assert min(f[870:])>=0 and sum(-x for x in f if x<0)<=500000
    for n in range(5000,M+1):
        assert f[n]>=floor_bound(n)
        f[n]=floor_bound(n)
    g=[0]*(M+1)
    weights=[i*(2*i+b) for i in range(1,101) if i*(2*i+b)<=M]
    for j in range(1,54):
        for w in weights:
            if j*w>M:break
            for n in range(j*w,M+1):
                g[n]+=max(0,f[n-j*w])
    for w in weights:
        z=[0]*(M+1)
        for n in range(w,M+1):
            z[n]=z[n-w]+min(f[n-w],0)
            g[n]+=z[n]
    for t in range(8):
        m=1
        for n,z in enumerate(accumulate(H[t],min)):
            if (61-t)*m*(2*m+b)<=n:m+=1
            g[n]+=m*min(0,z)
    assert all(g[n]>=8*f[n] for n in range(870,M+1))
    return f[:5000]

def negsum(f):
    return sum(-x for x in f if x<0)

def check_large(b,f):
    f=f+[floor_bound(n) for n in range(5000,24870)]
    assert min(f)>=-6475 and min(f[1500:])>=70000
    f=[x-70000*(n>=1500) for n,x in enumerate(f)]
    out=[negsum(h) for h in slots(f,16,-b,1499)]
    if b==-1:assert out==[94490,8,3]+[0]*14
    if b==1:assert out==[459098,176,101,12,16]+[0]*12

def paired(f,p):
    return repeat(repeat(f,p),p+4)

def check_small():
    P=range(3,14,2)
    for p in P:
        T=lcm(120,p,p+4)
        f=paired(base(2499+5*T),p)
        assert min(f)>=-1185 and min(f[1240:])>=0
        f=f[2500:]
        assert min(f)>=70000
        for j in range(4):
            f=[a-b for a,b in zip(f[T:],f)]
            assert min(f)>=0
    f=list(map(min,zip(*(paired(base(36239),p) for p in P))))
    f=[x-70000*(n>=2500) for n,x in enumerate(f)]
    for r,h in enumerate(slots(f,7,-1,2499)):
        for s,g in enumerate(slots(h,7,1,2499)):
            if (r+s)%2==0 and r+s>=4:assert min(g[1704:])>=0
    z=0
    for r,h in enumerate(slots(base(1703),7,-1)):
        for s,g in enumerate(slots(h,7,1)):
            if (r+s)%2==0 and r+s>=4:
                z+=negsum(paired(g,r+s-1))
    assert z==47

def check_shifts(M=4000):
    V=1+isqrt(M)
    B=24
    def pack(f):
        return int.from_bytes(b''.join(t.to_bytes(B,'little') for t in f),'little')
    seed=[1]+[0]*(M//2)
    E=list(map(pack,slots(seed,2*V,-1)))
    O=list(map(pack,slots(seed,2*V,1)))
    G=[None]
    for v in range(1,V+1):
        D=M-(v-1)**2
        a=[0]*(D+1)
        for r in range(2*v+1):
            s=2*v-r
            if r*s>D:continue
            z=(D-r*s)//2+1
            mask=(1<<(8*B*z))-1
            p=((E[r]&mask)*(O[s]&mask)&mask).to_bytes(B*z,'little')
            for j in range(z):
                a[r*s+2*j]+=int.from_bytes(p[j*B:(j+1)*B],'little')
        for w in (8,24,48,80,2*v-1,2*v+3):a=repeat(a,w)
        for i in range(D,1,-1):a[i]-=a[i-2]
        G.append(a)
    for y in range(M//2+1):
        a=G[1].copy()
        for v in range(2,len(G)):
            d=(v-1)*(v-1+2*y)
            if d>M:break
            a[d:]=map(int.__add__,a[d:],G[v])
        if y==0:
            assert a[3]==1
            a[3]+=1
        assert min(a)>=2

check_far()
for b in (-1,1):
    check_mid(b)
    check_large(b,check_near(b))
check_small()
check_shifts()
print('OK')
~~~
