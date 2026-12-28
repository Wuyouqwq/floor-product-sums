# Where three targets with the same count can lie

Let $g(M)$ be the minimum sum of the coordinates of a nonnegative vector with $`\sum_{i\lt j}\lfloor x_i x_j\rfloor\ge M`$, allowing any finite dimension. Let $N(M)$ count the vectors attaining this sum and giving **exactly** $M$, up to permutation and zeros. Write $`\mu(r)`$ for the number of positive integer targets with $N(M)=r$.

The [five known finite triples](two-square-roots-and-five-triples.md) all have at least one target with correction 5. Must every finite triple have one? We give restrictions on any further example, including one that would violate this conjecture.

**Theorem 1.** Choose any three distinct targets with the same count $r$ and $`\mu(r)\lt\infty`$. Write $S$ for the largest of their minimum sums minus the smallest. As $`r\to\infty`$,
```math
\boxed{S\ge(\kappa-o(1))(\log r)^{2/3},\qquad
\kappa=1.253349\ldots .}
```
If one of the chosen targets has correction 5, or a nonintegral minimum sum, the lower bound has order $`(\log r)^3`$. In particular, three occurrences whose minimum sums are within $`o((\log r)^3)`$ of each other would have to come from **three different integer deficits**, all with deficit divided by minimum sum tending to $2/3$.

Section 2 gives a stronger bound in terms of the common divisor of two gaps. Section 4 gives an exact minimum-sum test near the ratio $2/3$. It uses three square roots, with a sharp limit on its range. The first failure at the next deficit occurs at $k=881$.

## 1. The position of the middle target

Put
```math
C=3\left(\frac{\sqrt\pi\,\zeta(3/2)}4\right)^{2/3},\qquad
U=(\log r/C)^3,\qquad T=(\log r)^2 .
```
By the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md), for large $r$ of finite multiplicity there are just two sources.

**Integer minimum sums.** An integer minimum sum $`k\ge12`$ gives
```math
h=\binom k2-M,\qquad L=2h-k,\qquad
-1\le L\le h-2,\qquad r=P(h)+Q(L).
```
Here $P$ counts partitions into positive triangular numbers and $Q$ is the [correction for the sum constraint and half-integer entries](counts-that-occur-twice.md). The [only equality at distinct indices](../02-counts-on-a-plateau/the-only-repeated-correction.md) is $Q(0)=Q(2)=5$.

**An extra occurrence.** At most one target comes from the additional two solutions off the lattice with denominator $`\sqrt2`$. It has count $A_{2,0}(h)+2$ and minimum sum $`(2h+8)/\sqrt2`$, where $h$ is the even deficit on this lattice. The [leading term of the lattice expansion](sparsity-of-attainable-counts.md) gives $`\log A_{2,0}(h)\sim C(4h)^{1/3}`$. Its minimum sum is therefore asymptotic to $`U/(2\sqrt2)`$.

**Two different deficits already constrain both positions.** Suppose $`h_i\lt h_j`$ are integer-plateau deficits giving the same count. Both deficits tend to infinity since $`L\le h-2`$. We claim that $`L_i>L_j`$ and
```math
2h_j=U+O(U^{2/3}\log U),\qquad
4L_i=U+a_4 U^{8/9}+O(U^{7/9}),\qquad a_4>0. \tag{1}
```
Here $a_4$ is the coefficient in [the expansion of the column cutoffs](sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts).

Indeed, for $B=P,Q$ respectively the [expansion to arbitrary order](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) and the [exponentially small subtraction in the correction](counts-that-occur-twice.md) give
```math
\log B(n)=C(w n)^{1/3}-\lambda_B(w n)^{2/9}+O(n^{1/9}),
\qquad w=2,4,\qquad \lambda_P=0,\quad \lambda_Q>0 .
```
For $P$ the error here is $`O(\log n)`$. Consecutive logarithms differ by $`\sim Cw^{1/3}n^{-2/3}/3`$, so both columns eventually increase and their increments tend to infinity. The equality
```math
P(h_j)-P(h_i)=Q(L_i)-Q(L_j)
```
forces $`L_i\to\infty`$ and $`L_i>L_j`$. At least one of $`P(h_j),Q(L_i)`$ is at least $r/2$. Its index has order $U$, so the difference from any smaller term is $`\gg r/T`$ by the last step alone. Hence **both** terms are between a constant times $r/T$ and $r$. Their logarithms differ from $`\log r`$ by $`O(\log U)`$. Inverting the expansions gives (1), with $`a_4=3\lambda_Q/C`$.

For three integer occurrences with $`h_1\lt h_2\lt h_3`$ we have $`L_1>L_2>L_3`$, hence $`k_1\lt k_2\lt k_3`$. Applying (1) to both successive pairs gives
```math
\boxed{
k_2=\frac34 U-\frac{a_4}4 U^{8/9}+O(U^{7/9}),\qquad
\frac{h_2}{k_2}=\frac23+\frac{2a_4}9 U^{-1/9}+O(U^{-2/9}).
} \tag{2}
```
In particular the ratio approaches $2/3$ from above. If $S=o(U)$, the identities $`k_i=2h_i-L_i`$ and the opposite orderings of $`h_i,L_i`$ give $`2h_i\sim4L_i\sim U`$ for all three.

The remaining cases give much larger spans. For any pair in (1), $`k_i\le (3/4+o(1))U`$ and $`k_j\ge(3/4-o(1))U`$ by the two orderings. An occurrence with $Q=5$ has $`k\sim U`$ and can share its deficit with at most one other target. Thus three integer occurrences including one with correction 5 have $`S\ge(1/4-o(1))U`$. If the additional $`\sqrt2`$ occurrence is present, at least one of the two integer minimum sums is at least $(3/4-o(1))U$, even when they share their deficit. In this case
```math
S\ge\left(\frac34-\frac1{2\sqrt2}-o(1)\right)U .
```

## 2. The spacing of three distinct deficits

Keep the ordering in (2) and put
```math
\begin{aligned}
a&=h_2-h_1,& b&=h_3-h_2,&
c&=L_1-L_2,& d&=L_2-L_3,\\[0pt]
u&=k_2-k_1=2a+c,& v&=k_3-k_2=2b+d,&
S&=u+v,& t&=(a+b)/S.
\end{aligned}
```
All four differences are positive integers. Write
```math
f(t)=t(1-2t)(2-3t),\qquad
f_*=\max_{0\le t\le1/2}f(t)=f\left(\frac{7-\sqrt{13}}{18}\right).
```
We will prove
```math
\boxed{
S\ge(\kappa-o(1))\gcd(u,v)^{1/3}(\log r)^{2/3},\qquad
\kappa=\left(\frac{12}{C^3 f_*}\right)^{1/3}.
} \tag{3}
```
For example, three minimum sums in arithmetic progression require $`S\ge(\sqrt{6/(C^3 f_*)}-o(1))\log r`$.

It suffices to work with $`S\le T^{3/4}`$, since otherwise $`\gcd(u,v)\le S`$ makes (3) immediate. We derive the following more precise formula whenever $S=o(T)$,
```math
ad-bc=av-bu=\left(\frac{C^3}3+o(1)\right)
\frac{uvS}{T}f(t). \tag{4}
```
The key is to compare **averages of increments** on two adjacent intervals. For either column $B$ let $`\Delta B(n)=B(n+1)-B(n)`$. Throughout the intervals between the three indices we have
```math
\Delta\log\Delta P(n)=\frac{2C^3/3+o(1)}T,\qquad
\Delta\log\Delta Q(n)=\frac{4C^3/3+o(1)}T . \tag{5}
```
Indeed $`wn\sim U`$ by Section 1. Write $F(n)$ for a finite smooth expansion of $`\log B(n)`$ with error $O(n^{-5})$. Then
```math
\log\Delta B(n)=F(n)+\log(e^{F(n+1)-F(n)}-1)+O(n^{-5+2/3}).
```
The extra logarithm has first and second derivatives $O(n^{-1})$ and $O(n^{-2})$. This follows by writing it as $`\log z+\log((e^z-1)/z)`$ with $`z=F(n+1)-F(n)\asymp n^{-2/3}`$ and $z^{(j)}=O(n^{-2/3-j})$ for $j=1,2$. Taking differences gives (5).

Suppose the two adjacent intervals have lengths $p,q$ and the logarithm of the increment increases by $`(\alpha+o(1))/T`$ per step, uniformly. For $p+q=o(T)$ the logarithm of the ratio of the second average to the first equals
```math
(\alpha+o(1))\frac{p+q}{2T}.
```
To see this, divide every increment by the first. At offset $j$ the result is $`1+(\alpha+o(1))j/T`$. The two mean offsets differ by $(p+q)/2$, and the quadratic error from taking logarithms is $O((p+q)^2/T^2)$.

Use the intervals of lengths $a,b$ for $P$ and $d,c$ for $Q$, in increasing index order. Since the two increases of $P$ equal the two decreases of $Q$, multiplying the two ratios of averages gives exactly $ad/(bc)$. Thus
```math
\log\frac{ad}{bc}=\left(\frac{C^3}3+o(1)\right)
\frac{a+b+2c+2d}{T}.
```
In particular $`ad/bc\to1`$. The ratios $a/u$ and $b/v$ are each asymptotic to their weighted mean $t$, since $(a/u)/(b/v)=(2ab+ad)/(2ab+bc)$. Likewise $c/u,d/v$ are each asymptotic to $1-2t$. These are relative estimates even near the endpoints. Use $`bc\sim uv\,t(1-2t)`$ and $a+b+2c+2d=S(2-3t)$ to obtain (4).

Now $av-bu$ is a **positive multiple** of $`\gcd(u,v)`$. Combining (4) with $`uv\le S^2/4`$ proves (3), and Section 1 covers the other cases of Theorem 1. No estimate here asserts that the constant is attained.

## 3. The four differences determine at most one large triple

There is a further restriction even without any small-span hypothesis. Among triples with distinct integer deficits and sufficiently large $r$, a specified $(a,b,c,d)$ can occur at most once over **all** counts.

For $B=P,Q$ the calculation leading to (5) also gives
```math
\Delta^2\log\Delta B(n)\sim-\frac{2Cw^{1/3}}9n^{-5/3}.
```
Thus the positive increments eventually increase strictly and their successive ratios decrease strictly. For two adjacent blocks of fixed positive lengths in this range, the sum of the later block divided by the sum of the earlier block decreases strictly on translation to the right. Indeed the factor by which either sum changes is a weighted mean of the successive ratios in that block.

Set $h=h_1$ and $`\ell=L_3`$. The first equality
```math
P(h+a)-P(h)=Q(\ell+d+c)-Q(\ell+d)
```
forces $h$ and $`\ell`$ to increase together between any two triples, since $`h_1,L_2`$ are large. But the second equality divided by the first reads
```math
\frac{P(h+a+b)-P(h+a)}{P(h+a)-P(h)}
=\frac{Q(\ell+d)-Q(\ell)}{Q(\ell+d+c)-Q(\ell+d)} .
```
The left side decreases strictly with $h$, and the right side increases strictly with $`\ell`$ when both blocks lie in the eventual range.

Only the start of the earlier $Q$ block can fall below the fixed threshold. For bounded $`\ell`$ and $`n=\ell+d\to\infty`$, translating its sum one step multiplies it by $Q(n+1)/Q(n)+O(1/Q(n))$. The factor for the later block is at most $`\Delta Q(n+1)/\Delta Q(n)`$. The difference
```math
\frac{Q(n+1)}{Q(n)}-\frac{\Delta Q(n+1)}{\Delta Q(n)}
\sim\frac{2}{3n}
```
follows from the same extra logarithm as in (5), whose derivative is $`\sim-2/(3n)`$ since $`z'/z\sim-2/(3n)`$. This proves the required strict increase also in these initial steps. The two sides can agree at most once.

**Counting triples in short intervals.** For $`e^Z\le r\le e^{2Z}`$ and $`1\le X=o(Z^2)`$ the total number of unordered triples of targets with $`\mu(r)\lt\infty`$ and $`S\le X`$ is
```math
O(X^5/Z^2).
```
Indeed Section 1 excludes the other sources. Fix $u,v$ and put $`g=\gcd(u,v)`$. By (4) there are $O(uv(u+v)/(gZ^2))$ positive multiples of $g$ available for $av-bu$. For each one there are at most $g$ solutions with $`0\lt a\lt u/2,\ 0\lt b\lt v/2`$, since successive possible $a$ differ by $u/g$. The values of $a,b$ then fix $c,d$ as well. Apply uniqueness and sum over $`u+v\le X`$.

## 4. Three square roots suffice at the middle target

The [two-square-root criterion](two-square-roots-and-five-triples.md) stops short of the ratio in (2). Here we extend the comparison to a range containing that ratio. For $d=2,3,5,6,7$ write
```math
p_d=\lfloor k\sqrt d\rfloor=dn+j,\quad
y_d=k\sqrt d-p_d,\quad
H_d(p_d)=d\binom n2+nj .
```
In the next formula brackets denote indicators. Put
```math
\begin{aligned}
S_3(k)&=\max\bigl(H_2(p_2),
H_3(p_3)+[y_3>1/2],
H_5(p_5)+[5\mid p_5]\bigr),\\[0pt]
F&=\left\lfloor\frac{\sqrt6-1}{2}k\right\rfloor,\qquad
A=6k^2-p_6^2 .
\end{aligned}
```

**Theorem 2.** Let $`k\ge12`$ and $`M=\binom k2-h`$ with integer $`0\le h\le F-2`$. Then
```math
\boxed{g(M)=k\quad\Longleftrightarrow\quad M>S_3(k).} \tag{6}
```
For the last two deficits through $F$ use the same test and reject the following cases as well.

| Deficit | Values of $A$ forcing rejection |
|---|---|
| $F-1$ | $2,5,6,8$ |
| $F$ | $2,5,6,8,15,18,20,24$ |

Whenever $`h\ge(2/\sqrt3-1/2)k`$, the indicator in the $`\sqrt3`$ term can be replaced by 1. In particular this simpler test applies to the middle occurrence in (2) for all sufficiently large $r$, and to all three occurrences if $S=o(U)$.

**Why the endpoint matters.** At $k=881$ we have $F=638$ and $A=2$. Taking $h=637$ gives $`M=387\,003>S_3(k)=386\,884`$. Yet 358 copies of $`\sqrt6`$ together with $`(4,3,3)/\sqrt6`$ give sum $`2158/\sqrt6\lt881`$ and objective exactly $`387\,003`$.

### Proof for $`k\ge350`$

The $k$ ones give $`g(M)\le k`$. Use the [table of offsets and increments](../../01-minimum-sum/minimum-sum-formula.md) to test sums strictly below $k$. At numerator $p_d$ the objective is $`H_d(p_d)+K`$ with $`K\le3`$, and a positive offset $`\delta`$ is available exactly when $`y_d>\delta`$. In particular the candidates defining $S_3$ are available. Smaller numerators give at most $`H_d(p_d)`$ since $`H_d(p_d)-H_d(p_d-1)=\lfloor(p_d-1)/d\rfloor\ge3`$. The integer class gives at most $`\binom{k-1}2+3`$, and the exceptional vector gives 213. Both fall below $M$.

For all $`h\le F`$ we have $`2M\ge k^2-p_6>k^2-k\sqrt6`$. Write $y=y_d$ and $`j=p_d\bmod d`$. Then
```math
2(H_d(p_d)+K)=k^2-k(\sqrt d+2y/\sqrt d)+E_d+2K,\qquad
E_d=y+y^2/d+j(d-j)/d.
```
Here $`E_d\le2`$ for $d=2,3$ and $`E_d\lt3`$ otherwise. For the following entries the lower bound on $y$ gives
$`350(\sqrt d+2y/\sqrt d-\sqrt6)>E_d+2K`$.

| Class | Increments to discard | Lower bound on $y$ |
|---|---|---:|
| $2$ | All positive increments | $3/4$ |
| $3$ | $K=2$ | $4/5$ |
| $5$ | $`K\ge2`$ | $0.48$ |
| $6$ | Positive offsets | $2/5$ |
| $7$ | All | $0$ |

In class 5 a positive offset with $K=1$ requires $y>1/4$. The upper bound on twice the objective decreases with $y$. At $1/4$ we have
```math
350\left(\frac{11}{2\sqrt5}-\sqrt6\right)
>\frac14+\frac1{80}+\frac65+2\ge E_5(1/4)+2 .
```
This leaves precisely the three tests and the zero offset in class 6. Also, if $`y_3\le1/2`$ and $`h\ge(2/\sqrt3-1/2)k`$, then $`2H_3(p_3)\ge k^2-4k/\sqrt3\ge2M`$. This proves the simplification of the $`\sqrt3`$ test.

For class 6 write $`p=p_6,\ j=p\bmod6`$. Its zero-offset increment is $1+[j=0]$, so twice its objective is $k^2-p+B$ with
```math
B=\frac{j(6-j)-A}6+2+2[j=0].
```
At $h=F-m$, twice the target is $`k^2-p+2m+\epsilon`$ with $`\epsilon=(p-k)\bmod2`$. Since $`B\equiv\epsilon\bmod2`$, the competitor succeeds exactly when $`B\ge2m`$.

By $A>0$ and $`A\equiv-j^2\bmod6`$, we have $`B\le3`$. For $m=0$, the possible values before further congruence checks are

| $j$ | $A$ |
|---|---|
| $0$ | $6,12,18,24$ |
| $1,5$ | $5,11,17$ |
| $2,4$ | $2,8,14,20$ |
| $3$ | $3,9,15,21$ |

For $A=12$, dividing by 6 would give $`k^2\equiv2\bmod3`$. For $A=3,9$, put $p=3q$ and divide by 3. In the first case $`2k^2\equiv1\bmod3`$ is impossible. In the second $`3\mid k`$, and dividing once more gives $`-q^2\equiv1\bmod3`$. The values 11 and 17 are impossible modulo 8 for odd $p$. For 14 and 21, reduction modulo 7 forces $`7\mid p,k`$ since 6 is a nonsquare, contradicting $`49\nmid A`$. This gives the row for $F$ in Theorem 2. Keeping only $`B\ge2`$ gives the row for $F-1$.

For either endpoint at most $`O(\log K)`$ integers $`k\le K`$ can require these extra rejections. Indeed for each listed $A$, the equation $p^2-6k^2=-A$ has only finitely many starting pairs under multiplication of $`p+k\sqrt6`$ by $`5+2\sqrt6`$. Multiplying by $`5-2\sqrt6`$ until the result lies in $`[1,5+2\sqrt6)`$ bounds both it and its conjugate, hence both integer coefficients. Each starting pair gives only $`O(\log K)`$ powers in range.

### Finite verification and the first failure

Run the following in [lab](../../../lab/README.md). The query at the top of the integer plateau gives its first target, so comparing the largest deficits verifies all deficits at once. The check continues through 881 to establish the first failure of the three tests alone through $F$.

~~~python
from math import isqrt
from math_ai.theory.prices import H, query

missed = []
for k in range(12, 882):
    p2, p3, p5, p6 = [isqrt(d*k*k) for d in (2, 3, 5, 6)]
    score = max(H(2, p2), H(3, p3) + (12*k*k > (2*p3+1)**2),
                H(5, p5) + (p5 % 5 == 0))
    top = H(1, k)
    F, A = (p6-k)//2, 6*k*k-p6*p6
    actual = top - query(top)[0]
    predicted = top - 1 - score
    limit = F - (A in (2,5,6,8,15,18,20,24)) - (A in (2,5,6,8))
    assert min(actual, F) == min(predicted, limit)
    if min(actual, F) != min(predicted, F):
        missed.append((k, actual, predicted, F, A))
assert missed == [(881, 636, 755, 638, 2)]
~~~
