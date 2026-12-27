# Across three consecutive targets the minimum number of exceptions can rise from 2 to an arbitrarily large value and then fall to 1

Suppose each of three consecutive targets on the same plateau admits an exact optimizer with at most three distinct positive values. If the two outer targets require only one or two exceptions, how many can the middle target require?

At each target $M$, consider only vectors satisfying $T(x)=g(M)$ and $\Phi(x)=M$ with **at most three distinct positive values**. Delete all occurrences of a most frequent positive value. The number of remaining positive entries is the number of exceptions. Write $R_3(M)$ for the minimum over these vectors. We compare only targets where $R_3$ is defined.

Consider first the neighbors of [target 335](../../reader.html#score/335).

| Target $M$ | Minimum sum $g(M)$ | Minimum exceptions $R_3(M)$ |
|---:|---:|---:|
| [334](../../reader.html#score/334) | $19\sqrt2$ | 2 |
| [335](../../reader.html#score/335) | $19\sqrt2$ | **6** |
| [336](../../reader.html#score/336) | $19\sqrt2$ | 1 |

The next table uses $M$ for the middle target. Each row satisfies $g(M-1)=g(M)=g(M+1)$.

| Middle target $M$ | $R_3(M-1)$ | $R_3(M)$ | $R_3(M+1)$ |
|---:|---:|---:|---:|
| [2,713](../../reader.html#score/2713) | 2 | **14** | 1 |
| [628,939](../../reader.html#score/628939) | 2 | **32** | 1 |
| [72,812,431](../../reader.html#score/72812431) | 2 | **44** | 1 |
| [623,596,082,009](../../reader.html#score/623596082009) | 2 | **68** | 1 |
| [4,748,173](../../reader.html#score/4748173) | 2 | **60** | 2 |
| [47,707,296,713](../../reader.html#score/47707296713) | 2 | **114** | 2 |
| [408,811,900,901](../../reader.html#score/408811900901) | 3 | **128** | 2 |

Counting only exact optimizers with at most three distinct positive values, the counts in the penultimate row are **157,513, 97, 230,962** and those in the last row are **489,598, 133, 654,292**. In both examples the count falls sharply and the minimum number of exceptions rises sharply at the middle target. [Both effects can grow simultaneously](ratios-at-adjacent-targets.md).

The value $128$ in the last row is the [maximum among the first trillion targets](../../04-computations/from-128-exceptions-to-2.md). How large can $R_3$ grow as the target increases?

**Theorem.** For every constant $B$, each of the following three patterns occurs on infinitely many distinct plateaus. In each pattern all the consecutive targets lie on one plateau.

1. $R_3(M-1)=2$ and $R_3(M+1)=1$, while $R_3(M)>B$.
2. $R_3(M-1)=R_3(M+1)=2$, while $R_3(M)>B$.
3. For any positive integer $L$, index $2L+1$ consecutive targets in increasing order by $0,1,\ldots,2L$. At odd positions $R_3$ exceeds $B$, and at even positions $R_3$ is at most $9L+1$.

In the construction we may first increase $B$ beyond $\max(3,9L+1)$. At every position where we require $R_3>B$, allowing a fourth distinct positive value reduces the minimum number of exceptions to exactly 3. Sections 1 and 2 prove the first assertion, Section 3 proves the third, and Section 4 proves the second and estimates its frequency.

## 1. The parity of the deficit determines the form of the exceptional entries

Suppose $g(M)=n\sqrt2$, put $h=n(n-1)-M$ and assume $0<h<n/10$. We first analyze the optimizers under this assumption. At the end of the section we show how to ensure that the minimum sum really is $n\sqrt2$.

By the [partition formula for the square root of 2](../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), optimizers off the lattice can occur only when $n$ is even and $h=n-4$. Here $n$ is sufficiently large, so every positive entry has the form $b/\sqrt2$. The numerators other than 2 sum to at most $2h+2$. There are at least $n-h-1$ copies of numerator 2, more than all the other numerators combined. Thus 2 is the most frequent numerator in every optimizer.

**Even $h$.** Take one numerator $2m$ and all remaining numerators equal to 2. This gives deficit $m(m-1)$. Conversely, since the numerator sum is even, a single exceptional numerator must be even. Thus $R_3(M)=1$ if and only if $h$ is the product of consecutive integers. Two even exceptional numerators can represent a sum of two such products.

**Odd $h$.** The [parity criterion](one-optimizer-with-at-most-three-values.md) shows that the exceptional numerators must be two distinct odd numbers $2a+1,2b+1$, each with odd multiplicity. If their respective multiplicities are $v,u$, write $v+u=2q$. Then
```math
 h-q(q-1)=v a^2+u b^2.\tag{1}
```

For $M=335$ we have $n=19,h=7$. Although the sufficient condition $h<n/10$ fails, the [list of unique optimizers](one-optimizer-with-at-most-three-values.md) still shows that 2 is the modal numerator. Two exceptions would require 7 to be a sum of two squares. Four would require $5=a^2+3b^2$. Neither equation has integer solutions. Taking five 1s, one 3 and fifteen 2s and dividing each by $\sqrt2$ gives an optimizer with six exceptions.

### Ruling out integer solutions of (1)

Let $p$ be an odd prime not dividing $uv$, and suppose $-uv$ is a nonsquare modulo $p$. If the right-hand side is divisible by $p$, it must be divisible by $p^2$. Indeed, if $p$ did not divide $b$, we would have $(va/b)^2\equiv-uv\bmod p$, a contradiction. Thus $p$ divides both $a,b$.

We can therefore rule out (1) by making such a prime $p$ **divide the left-hand side exactly once**. Choose an integer $C\ge2$ with $2C\ge B$. For each $1\le q\le C$, rule out (1) for every pair of positive odd multiplicities $u,v$. This forces $R_3>2C$. The [general construction with at most three distinct positive values](../04-structure/minimum-number-of-distinct-values.md) still guarantees existence. Allowing four distinct positive values, the [three-entry construction for the square root of 2](../proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) gives at most three exceptions. Two exceptions would imply at most three distinct positive values, contradicting $R_3>2C$.

### Keeping all targets on a single plateau

Take any sufficiently large $n$ for which the fractional part of $n\sqrt2$ is at least $1/2$, and require all deficits to lie in $(0,n/10)$. If $T<n\sqrt2$, the standard vector on the $1/\sqrt2$ lattice satisfies $\Phi\le(n-1)^2$, and the standard integer vector satisfies $\Phi\le n^2-\sqrt2 n+1$. On the other lattices the standard vectors satisfy
```math
 \Phi\le n^2-\sqrt{d/2}\,n+d/8,\qquad d=3,5,6,7.
```
Even after adding 3, each upper bound is below the target. The [minimum sum formula](../01-minimum-sum/minimum-sum-formula.md) therefore gives $g(M)=n\sqrt2$ for all these targets. By equidistribution of irrational rotations, the integers $n$ satisfying the fractional-part condition have density $1/2$.

## 2. The two neighbors require 2 and 1 exceptions, respectively

Let $m\ge3$ and choose the deficit of the middle target $M$ to be
```math
 h=m(m-1)+1 .
```
The deficit at $M+1$ is $m(m-1)$, requiring exactly one exception. At $M-1$ the deficit is $m(m-1)+2$, so we can use $2m$ and 4 as exceptional numerators. This deficit lies strictly between $m(m-1)$ and $m(m+1)$, so exactly two exceptions are needed.

It remains to choose $m$ so that (1) fails at the middle target for all $q\le C$.

- For $q=1$ impose $m\equiv3\bmod49$. Then $h\equiv7\bmod49$, and $-1$ is a nonsquare modulo 7.
- For $q\ge2$ put $D_q=4q(q-1)-3>0$. For each $q$ choose a distinct prime satisfying
```math
 p_q\equiv -1\pmod{8D_q\operatorname{lcm}(1,\ldots,2q)} .
```
The prime number theorem for arithmetic progressions ensures their existence. By quadratic reciprocity, $D_q$ and all of $1,\ldots,2q$ are nonzero squares modulo $p_q$, whereas $-1$ is a nonsquare. Thus one prime $p_q$ rules out all multiplicity pairs with $u+v=2q$ simultaneously.
- The discriminant of $m(m-1)+1-q(q-1)$ is $D_q$, so the polynomial has a simple root modulo $p_q$. Lift $m$ modulo $p_q^2$, avoiding the unique lift at which the polynomial still vanishes. This ensures that $p_q$ divides the polynomial value exactly once.

By the Chinese remainder theorem these conditions specify a single residue class for $m$. Take a sufficiently large member and then choose $n$. This proves the first assertion. If both neighbors required just one exception, their positive deficits would be products of consecutive integers differing by 2. This is impossible for large deficits. Thus both neighbors cannot drop to 1 in this construction with $g(M)=n\sqrt2$.

## 3. Arbitrarily long alternations of high and low values

Consider $2L+1$ positions. Fix a common $m$ and take the successive deficits
```math
 h_i=A m(m-1)+i,\qquad A=8L+1,\qquad 0\le i\le2L .
```
For even $i$ use $A$ copies of numerator $2m$ and $i/2$ copies of 4, with all other numerators equal to 2. There are at most $A+L=9L+1$ exceptions.

For odd $i$ rule out each pair $(i,q)$ as in the previous section. This time the discriminant with respect to $m$ is
```math
 D_{i,q}=A(A+4q(q-1)-4i)>0 .
```
Choose a different prime for each $(i,q)$, replacing $D_q$ by $A D_{i,q}$ in the modulus. Repeating the preceding argument gives a single pair $m,n$ for which $R_3$ exceeds $2C$ at every odd position. Reversing the order of the deficits puts the targets in increasing order and preserves the parity of the positions.

### A quantitative lower bound for the high values

For fixed $L$, among the first $X$ targets the high values in the first and third assertions can exceed $c_L\sqrt{\log X}$ for some $c_L>0$. The proof uses only the weak form of [Linnik's theorem](https://www.impan.pl/shop/en/publication/transaction/download/product/83078#page=1) that the least prime in a reduced residue class is bounded by a constant times a fixed power of the modulus.

Indeed, each modulus above has logarithm $O_L(C)$, since $\log\operatorname{lcm}(1,\ldots,2C)=O(C)$. The latter is Chebyshev's estimate and also follows from the central binomial coefficient. To give different pairs $(i,q)$ distinct primes, choose an auxiliary prime $P\asymp_L C^4$ larger than every prescribed factor, meaning only $A,D_{i,q}$ and $1,\ldots,2C$ here. Require the primes to have distinct nonzero residues modulo $P$. The new moduli still have logarithm $O_L(C)$. Linnik's theorem gives $\log p_q=O_L(C)$, so the final modulus for $m$ is at most $\exp(O_L(C^2))$.

Take $C=\lfloor c\sqrt{\log X}\rfloor$ with $c$ small enough that the modulus is below $X^{1/8}$. Choose $3\le m\le2X^{1/8}$ in the prescribed residue class and take $\sqrt X/2\le n\le\sqrt X$ with the required fractional part of $n\sqrt2$. Then $0<h_i<n/10$, and all the targets lie between $1$ and $X$.

## 4. Both neighbors require exactly 2 exceptions

In this case we have a stronger counting result. **For each fixed $\epsilon>0$ and all sufficiently large $X$, the first $X$ targets contain at least $X^{1-\epsilon}$ values of $M$** for which $M-1,M,M+1$ lie on the same plateau, $R_3(M-1)=R_3(M+1)=2$ and
```math
 R_3(M)\gg_\epsilon \frac{\log X}{(\log\log X)^2} .
```
This lower bound does not establish a positive proportion. We impose two conditions involving sums of squares to control the neighbors and rule out all representations of the middle target with few exceptions.

### Step 1. Choosing primes for each possible number of exceptions

Take $C=\lfloor c_\epsilon\log X/(\log\log X)^2\rfloor$. For $1\le q\le C$ use the construction for $s=2q$ in [Section 2 of the proof for the worst case](../proofs/05-values-and-exceptions/maximum-exception-count.md). We can choose disjoint sets of primes $\mathcal P_q$, each containing only $O(\log C)$ primes between $(2C)^3$ and $(2C)^{O(1)}$. For every pair with $u+v=2q$, at least one prime $p$ in the corresponding set makes $-uv$ a nonsquare modulo $p$. The proof uses the [fundamental lemma of sieve theory](https://dms.umontreal.ca/~andrew/PDF/Book.To1.4.pdf#page=42) and is independent of the choice of $h$.

For each $p\in\mathcal P_q$ require
```math
 h\equiv q(q-1)+p\pmod {p^2}.
```
Also require $4h\equiv1\bmod7$. Put $Q=14\prod_p p^2$, so $\log Q\ll C(\log C)^2$. By taking $c_\epsilon$ sufficiently small we can arrange $Q\le X^\eta$ for any desired small $\eta>0$.

### Step 2. Satisfying two conditions on sums of squares simultaneously

Let $r,s\in\mathbb Z^2$ have all coordinates odd. Provided that
```math
 |r|^2=4h-2,\qquad |s|^2=4h+6 ,
```
both neighboring deficits $h-1,h+1$ are sums of two products of consecutive integers. Indeed, write the absolute value of each coordinate as $2a-1$ and use $(2a-1)^2=4a(a-1)+1$. Also, $4h-3,4h+5$ are congruent to 5 and 6 modulo 7, respectively, both nonsquares. Neither neighbor can therefore have just one exception. Both require exactly 2.

Put $U=(s-r)/2,\ V=(s+r)/2$. Then
```math
 U\cdot V=2,\qquad 4h=|U|^2+|V|^2-2 .\tag{2}
```
First choose $U,V$ modulo $Q$. Modulo 2 take $U\equiv(1,0),V\equiv(0,1)$. At each odd prime power, use the residue of $h$ from Step 1 to construct $r,s$ separately and recover $U,V$. Both required sums of squares are nonzero modulo each $p\in\mathcal P_q$, since $4q(q-1)-2$ and $4q(q-1)+6$ are nonzero and have absolute value less than $p$. Modulo 7, $4h+6\equiv0\bmod7$, so we may take $s=(0,0)$ directly. Only the condition modulo 7 is needed there.

Over a field of odd prime order every nonzero element is a sum of two squares, since the set of squares and its translated reflection each contain $(p+1)/2$ elements. At least one coordinate is nonzero, and adjusting it lifts the solution modulo $p^2$. Thus there are solutions at every prime power. Since $U\cdot V\equiv2$, the two components of $U$ cannot both be divisible by any prime factor of the modulus. The separate choice modulo 2 also has this property.

### Step 3. Obtaining many integer solutions from the congruences

Take $R=\lfloor X^{1/4}/100\rfloor$ and $S=\lfloor R/(4Q)\rfloor$. Inside $1\le a,b\le S$ choose $U=(a,b)$ in the prescribed residue class with $\gcd(a,b)=1$. The number of such $U$ is $\gg S^2/Q^2$. By Möbius inversion the main term is
```math
 \frac{S^2}{Q^2}\prod_{\ell\nmid Q,\ \ell\ \mathrm{prime}}(1-\ell^{-2}),
```
The error is $O((S/Q)\log S+S)$. Since $Q^3=o(R)$, the error is smaller than the main term.

For each $U$ first solve $ac+bd=2$. All solutions differ by integer multiples of $(b,-a)$. Modulo $Q$, the solutions with dot product 2 also differ precisely by multiples of this vector because $\gcd(a,b)=1$. Hence we can choose $V$ in the prescribed residue class. Among solutions spaced $Q$ steps apart choose the one closest to the origin. Then
```math
 |V|\le 2/|U|+Q|U|/2 \lt R .
```
Recover $r=V-U,s=V+U$. Both vectors have odd coordinates, hence $|r|^2\equiv2\bmod8$. Thus $h$ given by (2) is a positive odd integer, automatically satisfies the congruences in Step 1 and also satisfies $h<R^2$.

For fixed $h$, distinct $U$ give distinct pairs $(r,s)$. The number of representations as a sum of two squares is at most four times the divisor count of the integer in question, so each $h$ occurs at most $X^{o(1)}$ times. The number of distinct admissible $h$ is at least
```math
 S^2 Q^{-2} X^{-o(1)}\gg X^{1/2-4\eta-o(1)} .
```
Independently choose any of the $\gg\sqrt X$ integers in $\sqrt X/2\le n\le\sqrt X$ satisfying the fractional-part condition. Each $h$ is below $n/10-1$, so the three targets lie on one plateau. Distinct $n$ yield different minimum sums, and for fixed $n$ distinct $h$ yield different targets. Taking $\eta<\min(1/13,\epsilon/8)$ gives the claimed lower bound on the count.

## 5. The minimum can also be large at many consecutive targets

The construction above makes $R_3$ alternate between high and low values. A different phenomenon is also possible. **A single plateau can contain arbitrarily long runs of consecutive targets, each admitting an exact optimizer with at most two distinct positive values but requiring many exceptions under this restriction.**

Given $0<\epsilon<1$, put $\delta=\min(\epsilon,1/8)$. Among the first $X$ targets we can select at least $X^{1-\epsilon}$ pairwise disjoint intervals of consecutive targets, each containing
```math
 C=\left\lfloor c_\delta\frac{\log X}{(\log\log X)^2}\right\rfloor
```
targets, with $g$ constant throughout each interval. For every target in a selected interval, the bounds under the different restrictions are as follows. Here $c_\delta>0$ is sufficiently small and $X$ sufficiently large.

| Restriction on distinct positive values | Minimum number of exceptions at every target in the interval |
|---|---|
| At most two | Greater than $X^{1/2-\delta}$ |
| At most three | Greater than $C$ and at most a constant times $X^{1/4}$ |
| At most four | Exactly 3, even without the restriction |

Only one change to [Section 2 of the proof for the maximum](../proofs/05-values-and-exceptions/maximum-exception-count.md) is needed. Take an integer $k\in[\sqrt X/2,\sqrt X]$ and let $0<h<k/7$. Consider targets $M_i=\binom k2-(h+i)$ with $0\le i<C$. All deficits are below $k/6$, so $g(M_i)=k$. Ones and twos alone give an exact optimizer, and every optimizer has mode 1. If any target admits an optimizer with at most three distinct positive values and at most $C$ exceptions, then necessarily
```math
 8h+r=u(2a-1)^2+v(2b-1)^2,\quad
 r=8i+u+v,\quad u,v\ge1,\quad 2\le u+v\le C .
```
Here $a=b$ is allowed, as is padding with a 1. The key observation is that although we must rule out $O(C^3)$ triples $(i,u,v)$, **there are fewer than $9C$ distinct left-hand sides**.

Group the triples by $r$ and, as in the original proof, draw $\lceil10\log C\rceil$ integers without small prime factors for each group. The probability that a given triple survives is at most $(2/3)^{10\log C}$. Multiplication by $O(C^3)$ still gives $o(1)$. The total number of draws remains $O(C\log C)$, so all sampled integers can also be made pairwise coprime. For each prime $p$ assigned to $r$ impose $8h+r\equiv p\bmod p^2$. This rules out all short representations at once, and the final modulus $Q$ still satisfies $\log Q\ll C(\log C)^2$.

Choose $c_\delta$ so that $Q\le X^{\delta/4}$, giving $\gg X^{1-\delta/4}$ starting points. There are [only](../proofs/05-values-and-exceptions/two-values-coverage.md) $O(X^{1-\delta/2})$ targets admitting an optimizer with at most two distinct positive values and at most $X^{1/2-\delta}$ exceptions. Each target eliminates at most $C$ starting points, so the remaining count has the same order. Next choose intervals from left to right, discarding all intersecting intervals after each choice. Each choice removes at most $2C-1$ starting points, leaving at least $X^{1-\epsilon}$ selected intervals. The upper bound for three distinct positive values and the exact minimum for four follow as before from the spacing of consecutive triangular numbers and the three triangular numbers theorem.

Thus throughout this interval the minimum number of exceptions with at most three distinct positive values is $O(X^{1/4})$. Allowing a fourth distinct positive value reduces the minimum to 3 at every target. Whether all targets where $R_3$ is defined admit the uniform bound $O(X^{1/4-\eta})$ for some fixed $\eta>0$ remains an [open problem](../proofs/05-values-and-exceptions/maximum-exception-count.md).
