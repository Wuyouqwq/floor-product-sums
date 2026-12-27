# How many more targets does each increase in the exception cap cover with at most three distinct positive values?

Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, consider only those with at most three distinct positive values. Choose a most frequent positive value and remove all its occurrences. The remaining positive entries are called exceptions. Let $R_3(M)$ denote the minimum number of exceptions, setting it to $\infty$ if no such optimizer exists. For $1\le M\le X$ the number of targets requiring at most $C$ exceptions is $`F_C(X)=\#\{1\le M\le X:R_3(M)\le C\}`$. Each target is counted once.

**Increasing the cap from 2 to 3 multiplies coverage by about 2.17. Increasing it from 2 to 8 multiplies coverage by about 11.46.** Here we fix the cap first and then let $X$ tend to infinity. For each fixed cap the proportion of targets covered still tends to zero.

| Exception cap $C$ | Limit $A_C$ of $F_C(X)$ divided by $X/\sqrt{\log X}$ | Relative to cap 2 | Leading coefficient for targets admitting an optimizer with exactly $C$ exceptions |
|---:|---:|---:|---:|
| 2 | 2.887435 | 1× | 2.887435 |
| 3 | 6.256552 | 2.16682× | 3.369117 |
| 4 | 10.160379 | 3.51883× | 4.083601 |
| 8 | 33.093277 | 11.46113× | 5.307530 |

An optimizer with two exceptions has at most three distinct positive values, so the first row agrees exactly with the leading term for [a minimum of 2 exceptions](minimum-two-exceptions.md). Requiring exactly three distinct positive values would leave all the limits in the table unchanged.

**The last column requires only the existence of an optimizer with exactly $C$ exceptions.** The targets newly covered when the cap reaches $C$ must satisfy $R_3(M)=C$, and their count is $F_C(X)-F_{C-1}(X)$. For example, the count of targets admitting an optimizer with four exceptions has leading coefficient about $4.083601$. The part also attainable with two exceptions has coefficient about $0.179775$. The increment has coefficient about $3.903827$. Section 2 gives a formula converting between the two types of optimizers.

**Theorem.** For any fixed integer $C\ge2$,
```math
 F_C(X)=(A_C+o_C(1))\frac X{\sqrt{\log X}} .
```
Section 1 gives a formula for $A_C$ in which all finite weights can be computed as rational numbers. Set $A_1=0$ and $D_C=A_C-A_{C-1}$. Each $D_C$ is strictly positive, and as $C\to\infty$,
```math
 \boxed{\displaystyle
 \frac{C}{(\log C)^2}\ll D_C
 \ll C\sqrt{\frac{\log\log C}{\log C}} .} \tag{1}
```
Thus under the restriction to at most three distinct positive values, the number of newly covered targets at each step has order $X/\sqrt{\log X}$. The coefficients satisfy $D_C=C^{1+o(1)}$ and $A_C=C^{2+o(1)}$, while $D_C/C$ and $A_C/C^2$ both tend to zero. Equation (1) compares coefficients after taking the limit in $X$. It gives no uniform asymptotic formula for $C$ growing with $X$.

When $C$ varies with $X$, the [uniform upper bound](growing-exception-bounds.md) also gives the sharper growth estimate $A_C\asymp C^2/\log(2C)$ for the total coefficient. [The median and the coverage count](median-and-coverage-bounds.md) supplies a matching lower bound for coverage, showing that the cap needed to cover any fixed proportion $0<\theta<1$ has order $(\log X)^{1/4}\sqrt{\log\log X}$.

**The minimum number of exceptions without a restriction on distinct values.** For each fixed $C\ge4$, almost all targets with $R_3=C$ have $E=3$. Thus three exceptions suffice once the restriction on distinct values is lifted. Targets requiring at most two exceptions are already included in the earlier counts, and there are only $O(\sqrt X)$ [targets requiring at least four exceptions](minimum-eight-exceptions.md) with $M\le X$.

## 1. Grouping by a quadratic equation

### Which optimizers affect the leading term?

Write $M$ for the target and $T=g(M)$ for the minimum sum. The estimate for sums strictly below $T$ in [Section 1 of the article on two exceptions](minimum-two-exceptions.md) gives
```math
 \Delta=T^2-2M=\sum_i x_i^2+2\sum_{i \lt j}\{x_ix_j\}
 \le\sqrt8\,T-7/2 .
```
Positive offsets in the classification of minimum sums and off-lattice optimizers on square-root-of-2 plateaus together affect only $O(\sqrt X)$ targets. By the [classification of real optimizers](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) the remaining optimizers lie on the half-integer lattice for integer plateaus or on a lattice with denominator $\sqrt d$ for $d=2,3,5,6,7$.

For fixed $C$ the exceptional entries sum to at most $\sqrt{C\Delta}=O_C(\sqrt T)$. If the main value is $x$, its copies alone contribute $x(T-O_C(\sqrt T))$ to the sum of squares, so $x$ is bounded and its multiplicity is comparable to $T$. The number of pairs among the main entries is comparable to $T^2$, so on a fixed lattice $x^2$ must be an integer. Moreover, if $x\ge\sqrt8$, each exceptional entry $y$ satisfies $`y^2-\sqrt8\,y\ge-2`$, giving $\Delta\ge\sqrt8 T-2C$. There are at most $O_C(1)$ such targets per plateau, which we may neglect. On an integer plateau, if the main value is 1 and there are noninteger entries, at least two are nonintegral half-integers. Each 1 then adds at least 2 to $\Delta$ through cross pairs, giving $\Delta\ge3T-9C/4$, impossible for large $T$.

Thus we need only consider the seven main values $\sqrt d$ with $1\le d\le7$. Both $d=1,4$ correspond to integer plateaus. The first gives all-integer optimizers with main value 1, and the second gives half-integer lattice optimizers with main value 2, including all-integer cases. Write uniformly
```math
 p=T\sqrt d=dn+j,\quad 0\le j \lt d,\qquad H_d(p)=d\binom n2+nj,\qquad h=H_d(p)-M .
```
For $d=4$ use only $j=0,2$. When the minimum sum is an integer $T=k$, we have $H_4(2k)=H_1(k)-\lfloor k/2\rfloor$, so main value 2 contributes to the leading term only on the large-deficit part of an integer plateau.

If there is only one exceptional value, its numerator is $O(\sqrt p)$, giving at most $O_C(\sqrt p)$ targets per plateau and $O_C(X^{3/4})$ in all. Hence we may take two exceptional numerators $u,v$ with multiplicities $b,c$, where $1\le b\le c$ and $b+c\le C$. Fix their residues $r,s\bmod d$ and require $br+cs\equiv j\pmod d$. Set
```math
\begin{aligned}
 R&=\binom b2(r^2\bmod d)+bc(rs\bmod d)+\binom c2(s^2\bmod d),\\[0pt]
 T_0&=(b+c)d^2-4j(d-j)-8R,\qquad t=\operatorname{sf}(bc).
\end{aligned}
```
Here $\operatorname{sf}$ denotes the squarefree part obtained by removing the largest square divisor. Complete the numerator sum with copies of the main numerator $d$, compute the objective and complete the squares to get
```math
 \boxed{\quad m=8dh+T_0=bU^2+cV^2,\qquad
 (U,V)\equiv(2r-d,2s-d)\pmod{2d} .\quad} \tag{2}
```
Here $U=2u-d,\ V=2v-d$. Indeed, before completing the squares we have
$b u(u-d)+c v(v-d)+2R=2dh-j(d-j)$. Conversely, positive coordinates on the right satisfying the congruences recover positive numerators. Since $h=O(p)$ on an actual plateau, both numerators are $O_C(\sqrt p)$. For large $p$ we can always complete the sum with main numerators, and the main value is indeed a mode. Cases in which one of $U,V$ is nonpositive but gives an admissible numerator, $u=v$, or one numerator equals $d$ affect only $O_C(\sqrt p)$ values per plateau.

### Counting each target once

Fix $d,j$ and call each tuple $(b,c,r,s)$ a row. Group the rows by $(T_0,t)$.

- If the shifts $T_0$ differ or the squarefree parts $t$ differ, the number of values covered by both groups is of lower order.
- If both agree, first take the union over the entire group. The following formula accounts for both the congruences and the different pairs of multiplicities.

Let $\Delta_t$ be the fundamental discriminant of $\mathbb Q(\sqrt{-t})$, equal to $-t$ when $t\equiv3\bmod4$ and $-4t$ otherwise. Write $\chi_t=(\Delta_t/\cdot)$ for the Kronecker character and define
```math
 K_t^2=\frac{L(1,\chi_t)}{\pi}
 \prod_{\ell\mid\Delta_t}(1-\ell^{-1})^{-1}
 \prod_{\chi_t(\ell)=-1}(1-\ell^{-2})^{-1}. \tag{3}
```
The products run over primes $\ell$. We take the positive root for $K_t$, and $K_1$ is the Landau–Ramanujan constant.

For a group $\mathcal R$ let $S$ be the set of prime divisors of $2d\prod_{\mathcal R}bc$. For each row $i\in\mathcal R$ and $\ell\in S$, write $E_{i,\ell}\subseteq\mathbb Z_\ell$ for the set of $\ell$-adic integers attained by the right-hand side of (2) subject to the indicated congruences. Let $\mu$ be the product of the uniform probability measures on the $\mathbb Z_\ell$, each residue class modulo $\ell^a$ having mass $\ell^{-a}$. Define the rational weight
```math
 W(\mathcal R)=16d\prod_{\substack{\ell\in S\\\chi_t(\ell)=-1}}(1+1/\ell)
 \ \mu\!\left(\bigcup_{i\in\mathcal R}\prod_{\ell\in S}E_{i,\ell}\right). \tag{4}
```
**A single row must pass the tests at all primes simultaneously.** For example, if only the first row is allowed at 2 and only the second at 3, the value cannot be counted. Section 4 explains how to compute the measure exactly using finitely many congruence tables.

Take $`I_d=\{0,\ldots,d-1\}`$ except that $`I_4=\{0,2\}`$. Define
```math
 w_{d,t}(C)=\frac1{|I_d|}\sum_{j\in I_d}\ \sum_{\mathcal R\,:\,\operatorname{sf}(bc)=t} W(\mathcal R).
```
Using the [plateau length integrals in the article on two exceptions](minimum-two-exceptions.md), put $`J_d^*=J_d(0)`$ for $`d\ne4`$ and $`J_4^*=J_1(1/2)`$. The desired leading coefficient is
```math
 \boxed{A_C=\sqrt2\sum_{d=1}^7 J_d^*\sum_t w_{d,t}(C) K_t .} \tag{5}
```
To count targets admitting an optimizer with exactly $C$ exceptions, simply replace $b+c\le C$ by $b+c=C$ in the initial enumeration of rows.

## 2. Counts for exception caps of 2, 3 and 4

Raising the cap from 2 to 3 adds only the multiplicity pair $(1,2)$, so the increment comes entirely from $K_2$. Raising it to 4 adds $(2,2)$ and $(1,3)$. The former returns to sums of two squares and the latter introduces $K_3$. The entries below are rational coefficients of $K_t$. Multiply each row by $`\sqrt2 J_d^*`$ at the end.

| $d$ for the main value | $K_1$ at $C=2$ | Added $K_2$ at 3 | Added $K_1$ at 4 | Added $K_3$ at 4 |
|---:|---:|---:|---:|---:|
| 1 | 2 | 2 | 1 | $3/2$ |
| 2 | 2 | 2 | $1/2$ | $19/8$ |
| 3 | $14/3$ | $44/9$ | $7/3$ | $13/2$ |
| 4 | 3 | 2 | $5/2$ | $5/2$ |
| 5 | $142/25$ | $266/25$ | $71/25$ | $363/50$ |
| 6 | $14/3$ | $44/9$ | $25/9$ | $193/24$ |
| 7 | $62/7$ | $94/7$ | $31/7$ | $411/49$ |

Consider one overlap. When $d=2,j=0$ the two types of optimizers are as follows.

1. Both exceptional numerators are even, each used once. Dividing (2) by 4 gives $4h+2=a^2+b^2$ with $a,b$ both odd.
2. One numerator is even and one odd, each used twice. Dividing (2) by 8 gives $2h+1=u^2+v^2$ with $u,v$ of opposite parity.

The transformation $(a,b)=(u+v,u-v)$ converts between the two equations, taking absolute values and interchanging coordinates as needed. Only a few boundary cases, such as a zero coordinate or a value equal to the main value, require separate treatment. Combining the two cases by (4), the difference in leading coefficients between admitting an optimizer with four exceptions and requiring a minimum of four exceptions is
```math
 \frac{\sqrt2}{2}J_2(0)K_1\ \approx\ 0.179775 .
```
The factor $1/2$ occurs because only one of the two numerator residue classes is involved. Enumerating (2) shows that for $C\le4$ this is the only positive-measure intersection between different total numbers of exceptional entries in the same $(d,j,T_0,t)$ group.

## 3. Why (4) gives the leading term for a group

Fix a group $\mathcal R$ and write $\chi=\chi_t$ and $K=K_t$. We prove that for $0\le h<Y$ the number of distinct $h$ covered by this group is
```math
 (K W(\mathcal R)+o(1))Y/\sqrt{\log Y}.
```
Discard the bounded number of boundary values with $m\le0$. We first count using only local conditions, then show that most integers satisfying them admit representations with the prescribed residues and direction.

### 1. From prime exponents to local measures

Call primes with $\chi(\ell)=-1$ inert and those with $\chi(\ell)=1$ split. For $\ell\notin S$ there is just one criterion for representability of $m$ at $\ell$. If the prime is inert its exponent in $m$ must be even. Indeed, $b,c,2$ are all units. In the split case the form factors as a product of two independent linear forms. In the inert case only the zero vector represents zero modulo $\ell$, so we may divide both coordinates by $\ell$ and descend. Every nonzero residue is attained by the norm from the quadratic extension of the finite field and then lifted by Hensel's lemma.

Let $a(n)$ indicate that all inert primes occur to even exponents. Set $e_\ell=2$ at inert primes and use 1 elsewhere. Fix $q$ divisible by $|\Delta_t|$ with prime divisors exactly $S$. For a residue class coprime to $q$ with $\chi(v)=1$,
```math
 \sum_{\substack{n\le Z\\n\equiv v\ (q)}} a(n)
 \sim \frac{2K}{\varphi(q)}
 \prod_{\ell\in S}(1-\ell^{-e_\ell})\,\frac Z{\sqrt{\log Z}} . \tag{6}
```
Classes with $\chi(v)=-1$ have count zero. We need only replace the character modulo 4 in the [arithmetic progression proof for sums of two squares](minimum-two-exceptions.md) by $\chi$. To check the constant, put $B(Z)=\sum_{n\le Z,(n,q)=1}a(n)$ and $U(Z)=\sum_{n\le Z,(n,q)=1}a(n)/n$. In the logarithmic derivative expansion the coefficient at $\ell^j$ is $e_\ell\log\ell$ if $e_\ell\mid j$ and zero otherwise. For each reduced residue class with $\chi=1$, first powers of primes give a weighted main term of $Z/\varphi(q)$. Sum the error from the [prime number theorem for a fixed modulus](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2) over dyadic intervals and absorb higher prime powers into the error as well. The left-hand side of (6) times $\log Z$ is therefore $ZU(Z)/\varphi(q)+O_q(Z)$. Summing over $\varphi(q)/2$ classes gives $B(Z)\log Z=ZU(Z)/2+O_q(Z)$.

Write $`V(u)=\int_1^{e^u} B(y)y^{-2}\,dy`$. Then $U(e^u)=V(u)+O(1)$ and $V'(u)=V(u)/(2u)+O_q(1/u)$ almost everywhere. Integration yields $U(e^u)=c_q\sqrt u+O_q(1)$. Squaring the Euler product gives
```math
 \left(\sum_n a(n)n^{-s}\right)^2
 =\zeta(s)L(s,\chi)
 \prod_{\ell\mid\Delta_t}(1-\ell^{-s})^{-1}
 \prod_{\chi(\ell)=-1}(1-\ell^{-2s})^{-1}.
```
At $s=1+z$ remove the Euler factors in $S$ and compare the leading terms using
$`z\int_0^\infty U(e^u)e^{-zu}\,du`$. This gives $c_q=2K\prod_{\ell\in S}(1-\ell^{-e_\ell})$ and proves (6).

Write the integer to be counted as $m=w n$, where $w$ has prime factors only in $S$ and $(n,q)=1$. First fix $w$. The local conditions depend only on the residue of $n$ modulo a sufficiently divisible fixed $q$, as shown in Section 4. **Local admissibility automatically implies $\chi(n)=1$.** To see this, take a prime $P\equiv n\bmod q$ and consider the ternary form for the same row,
```math
 bU^2+cV^2-wP Z^2.
```
It has the prescribed local solutions at $S$ and a nonzero real solution. Away from $S$ and $P$, representability of units gives a nonzero solution. By [Corollary 11.5 of the product formula for ternary forms](https://math.mit.edu/classes/18.782/2023sp/LectureNotes11.pdf#page=2), there is a nonzero solution at $P$ too. If $P$ were inert, the sum of the first two terms would have even valuation when nonzero, while the last term would have odd valuation when nonzero. This is impossible. Thus $\chi(n)=\chi(P)=1$.

Now sum over valuations at the primes in $S$. For fixed $w=\prod\ell^{a_\ell}$, letting $n$ vary uniformly over reduced residue classes makes the $m/\ell^{a_\ell}$ independent and uniform in their respective unit groups. In (6) a bound on $m$ introduces a scaling factor $1/w$, whereas the measure of elements of $\ell$-adic valuation exactly $a_\ell$ is $(1-1/\ell)\ell^{-a_\ell}$. Thus the conversion to full local measure introduces the factor
```math
 \prod_{\ell\in S}\frac{1-\ell^{-e_\ell}}{1-\ell^{-1}}
 =\prod_{\substack{\ell\in S\\\chi(\ell)=-1}}(1+1/\ell).
```
We may interchange the sum and the limit. For $m\le Z$ the total-count bound from (6) controls the tail with $w\le\sqrt Z$ since $\sum_w1/w<\infty$. The part with $w>\sqrt Z$ is at most $Z^{3/4}\sum_w w^{-1/2}=O_S(Z^{3/4})$.

Finally, satisfying one row at the primes in $S$ already ensures $m\equiv T_0\bmod 8d$. Expand (2) for integer numerators of the given residues, use
$(br+cs)(br+cs-d)\equiv j(j-d)\pmod{2d}$ and then take limits prime by prime. Thus converting a bound on $m$ back to one on $h$ simply scales the interval length by $8d$. Combined with the 2 in (6), this gives the factor $16d$ in (4).

### 2. The obstructions from direction and integrality have lower order

The following argument applies to every fixed row. Write
```math
 \alpha=bU+V\sqrt{-bc}\in F=\mathbb Q(\sqrt{-t}),\qquad
 \operatorname{Norm}(\alpha)=bm .
```
At the primes in $S$ choose solutions satisfying the required congruences. At other primes the inert exponent condition gives solvability, and real solvability is clear. By the [Hasse–Minkowski theorem, Theorem 11.12](https://math.mit.edu/classes/18.782/2023sp/LectureNotes11.pdf#page=4), this conic has a rational point. Parametrize by lines of rational slope through that point. By [weak approximation, Theorem 11.7](https://math.mit.edu/classes/18.782/2023sp/LectureNotes11.pdf#page=2), we can choose a rational point sufficiently close to the selected local points at all places in $S$ to preserve integrality and residues. If the parametrization omits a point, first perturb the local points slightly on the smooth curve, staying within the same open conditions.

We must still clear the denominators outside $S$. Let $\mathcal O$ be the ring of integers of $F$. Outside $S$ the local ring of integers has basis $b,\sqrt{-bc}$, since the index of the lattice they span in the ring of integers has prime factors only among those of $2bc$. Choose a modulus $\mathfrak m=q_0\mathcal O$ where $q_0$ has prime factors exactly $S$, with exponents large enough that at every prime in $S$,
```math
 \mathfrak m_\ell\subseteq 2d\,(b\mathbb Z_\ell+\sqrt{-bc}\,\mathbb Z_\ell).
```
Multiplication by any element congruent at $S$ to $1\bmod\mathfrak m$ now preserves the residues in (2). The modulus depends on the row and is independent of $m$.

Remove from $(\alpha)$ the factors above $S$, leaving a fractional ideal $I$. Outside $S$ the ideal exponents at inert primes are already nonnegative. At a split prime $\ell$ the two exponents sum to $v_\ell(m)$, but one may be negative and the other positive. First choose an integral ideal $J$ by distributing the total exponent at each split prime arbitrarily into two nonnegative parts and retaining the original exponents at inert primes. Then the class of $IJ^{-1}$ in the ray class group modulo $\mathfrak m$ belongs to the subgroup generated by
```math
 [\mathfrak p/\overline{\mathfrak p}],\qquad
 \mathfrak p\ \text{above a split prime outside }S\text{.}
```
This finite group requires only finitely many generators.

For each class $[\mathfrak p]$ used in a generator, the [density theorem for prime ideals in ray classes, Proposition 28.10](https://math.mit.edu/classes/18.785/2018fa/LectureNotes28.pdf#page=6) shows that the sum of reciprocal norms of prime ideals in the class diverges. Inert prime ideals contribute only a convergent sum, so the available split rational primes also have divergent reciprocal sum. Complex conjugation preserves the modulus, so all prime ideals in the same ray class yield the same generator. If $m$ has enough distinct prime divisors of this kind, then in constructing $J$ first put at least one copy on the conjugate side for each reserved prime. Each transfer of one copy to the other side multiplies the class by the desired generator. Reserving as many copies as the order of each generator suffices to put $J$ in the same ray class as $I$. If the sets overlap, require each set to contain more primes than the total number needed. We can then choose the primes without repetition.

Thus $JI^{-1}=(\beta)$ with $\beta\equiv1\bmod\mathfrak m$, and the element has norm 1 because the two ideals have equal norm. Now $\alpha\beta$ is integral outside $S$ as well and retains the original conditions at $S$, so it gives integer coordinates.

**We can also require both coordinates to be positive.** Reserve seven more split primes with generators $\varpi\equiv1\bmod\mathfrak m$ satisfying $|\arg\varpi-\pi/8|<\pi/200$. By [Mitsui's prime element theorem, Kai, Theorem 1.2.1](https://arxiv.org/pdf/2209.11816#page=2), the reciprocal sum of these primes also diverges. Prime elements in a fixed sector have a positive main term proportional to area, and each prime has only a bounded number of generators. Again put one copy on the conjugate side first, then multiply successively by $\varpi/\overline\varpi$, preserving integrality, norm and residues. Including the starting point gives eight directions within $14\pi/200$ of eight points spaced $\pi/4$ apart, so at least one lies in the first quadrant.

Finally check the requirement on reserved primes. From any set of split primes with divergent reciprocal sum take a finite subset $P$. Among integers $m\le Z$ whose inert prime exponents outside $S$ are all even, the divisibility events for primes in $P$ are independent in the limit, each with probability $1/\ell$. Indeed, we may divide out any prescribed split prime factors without changing the other conditions and then use (6), summing over the valuations in $S$. Thus in the limit the number of prime divisors from this set has mean $\sum_{\ell\in P}1/\ell$ and variance at most the mean. First let $Z\to\infty$ and then enlarge $P$. By Chebyshev's inequality only $o(Z/\sqrt{\log Z})$ integers have fewer than the prescribed constant number of prime factors. We use only finitely many prime sets, so taking the union over the rows preserves this error bound.

This step establishes sufficiency only at the level of the leading term. Individual targets still require checks of direction and integrality. For example, the [obstruction modulo 7 in the count for two exceptions](minimum-two-exceptions.md) affects the second term as well.

### 3. Combining different groups and using the actual plateau lengths

For groups with different shifts, sieve modulo $\ell^2$ to remove cases where an inert prime occurs to exponent exactly one on either side. Apart from finitely many bad primes, on each side with $\chi(\ell)=-1$ the forbidden proportion is $(\ell-1)/\ell^2$, and when the prime is inert on both sides the forbidden sets are disjoint. The [large sieve proof for overlaps of shifted sums of two squares](minimum-two-exceptions.md) gives the upper bound $O(Y/\log Y)$ since the density of inert primes on either side is $1/2$. For equal shifts but different fields, the two distinct primitive quadratic characters are independent. The density of primes inert on at least one side is $3/4$, giving $O(Y/(\log Y)^{3/4})$ by the same method. As in the original proof, take sieving primes up to $Y^{1/16}$. After normalization the expectation of $\log d$ is at most $(\log Y)/16+O(1)$, so truncating to $d\le Y^{1/4}$ retains a positive proportion. Thus all intersections of distinct groups have lower order than the leading term.

Different minimum sums give disjoint target sets. Only $d=1,4$ on integer plateaus still require removal of duplicates. For $M\le X$ there are at most $O_C(\sqrt X/\sqrt{\log X})$ representable deficits on each side. The two deficits determine $\lfloor k/2\rfloor$ and hence at most two integers $k$. The intersection therefore has size at most $O_C(X/\log X)$.

Finally, sum over plateau lengths as in [Section 5 of the count for two exceptions](minimum-two-exceptions.md). For fixed $d$ the admissible numerator residue classes share the total plateau length $`J_d^* X+o(X)`$ equally. For $d=4$ the same proof along the even and odd subsequences of integers $k$ divides $J_1(1/2)X$ equally. Bounded negative deficits affect only $O_C(1)$ targets per plateau. Since the plateau length is $Y=O(\sqrt X)$, replacing $Y/\sqrt{\log Y}$ by $\sqrt2 Y/\sqrt{\log X}$ gives total error $o(X/\sqrt{\log X})$. A crude bound suffices for short plateaus of length below $X^{1/4}$. This gives (5).

## 4. Reducing infinitely many congruence checks to finitely many

We explain how to compute each local measure in (4) exactly. Fix a prime $\ell$ and put
```math
 h_0=v_\ell(2d),\quad a=\max_{i\in\mathcal R}\{v_\ell(2b),v_\ell(2c)\},\qquad
 H=\max(2a+1,h_0+a,v_\ell(8d)).
```
If at least one coordinate is a unit, enumerate both coordinates modulo $\ell^H$ and compute $bU^2+cV^2$. Some partial derivative then has valuation at most $a$. By Hensel's lemma every residue attained covers its entire residue class, with both coordinates unchanged modulo $\ell^{h_0}$ throughout the lift. More explicitly, if the chosen partial derivative has valuation $a'\le a$, to lift from modulus $\ell^j$ to $\ell^{j+1}$ add $k\ell^{j-a'}$ to the corresponding coordinate. Since $j\ge H>2a'$, the quadratic error is divisible by $\ell^{j+1}$, the linear term uniquely determines $k\bmod\ell$, and the valuation of the partial derivative stays the same.

In general let the exact common power of $\ell$ dividing the coordinates be $\ell^i$. Divide both prescribed coordinate residues by $\ell^i$, reducing the modulus to $\ell^{(h_0-i)_+}$. If division is impossible, the row is inadmissible. For $i\ge h_0$, if both original residues are zero, no further coordinate constraints remain. Denote by $P_i$ the set of values obtained after removing the common factor from the coordinates, requiring at least one of the resulting coordinates to be a unit. For $m=\ell^e u$ with $\ell\nmid u$, the row passes precisely when
```math
 \text{there exists }0\le2i\le e,\qquad
 \ell^{e-2i}u\bmod\ell^H\in P_i .
```
The set $P_i$ is constant from $i=h_0$ onwards and may be empty. We need only enumerate $u\bmod\ell^H$. Starting at $e=2h_0+H$, increasing $e$ by 2 does not change whether a row passes. Indeed, for $i<h_0$ the left-hand side is always zero. For $i\ge h_0$ we can increase $i$ by 1 as well. The only extra initial test has zero on the left, already tested at $i=h_0$. Thus it suffices to compute one additional even and one additional odd layer, then sum geometric series with ratio $\ell^{-2}$.

Record the mass of each local case by its set of admissible rows. To combine two primes intersect the two sets and multiply their masses, discarding the empty set when aggregating. This computes the union measure in (4) entirely in rational arithmetic.

## 5. How much does each increase in the cap add?

Take just $d=1$. Equation (2) becomes
```math
 8h+b+c=bU^2+cV^2,\qquad U,V\ \text{both odd}.
```
Raising the cap from $C-1$ to $C$ introduces precisely the new shift $C$, with only lower-order overlap with every earlier group. Even $b=1,c=C-1$ alone has positive local measure. At each bad prime take $U=V=1$. The derivative is nonzero, so small perturbations of the right-hand side are still soluble. Hence $D_C>0$. We now give two-sided bounds in terms of $C$.

### A subset of the integer plateaus suffices for the lower bound

Consider $b+c=C$ with $b,c$ coprime and both squarefree. The number of such unordered pairs is $\gg\varphi(C)$. Indeed, first take $1\le b<C$ with $(b,C)=1$. For $\ell\nmid C$, inclusion–exclusion gives at most $\varphi(C)/\ell^2+O(2^{\omega(C)})$ candidates with $\ell^2\mid b$, and the same holds for $c$. Here $\omega$ counts distinct prime factors. Summing up to $\sqrt C$ gives an error of $o(\varphi(C))$, and
```math
 2\sum_{\ell\ \mathrm{prime}}\ell^{-2}
 \le 2(1/4+\pi^2/8-1)<1 .
```
Passing to unordered pairs costs only a constant factor.

We may also require $\omega(bc)\le2.1\log\log C$ at a cost of only $o(\varphi(C))$ pairs. To see this, sample uniformly among the candidates with $(b,C)=1$ and initially count only prime divisors with $\ell\le C^{1/3}$ and $\ell\nmid C$. Each divisibility probability is $1/\ell+O(2^{\omega(C)}/\varphi(C))$. For divisibility by two distinct primes replace the main term by $1/(\ell_1\ell_2)$ with the same error. Thus the truncated count has mean at most $\log\log C+O(1)$ and variance $O(\log\log C)$, since the errors sum to $O(C^{2/3}2^{\omega(C)}/\varphi(C))=o(1)$. There are at most two larger prime factors. Apply Chebyshev's inequality separately to $b,c$.

These pairs all have distinct $t=bc$ since the sum and product recover the unordered pair. Each weight contributes to the leading term. At 2 every $m\equiv C\bmod8$ is representable. Set the coordinate of the even coefficient, or either coordinate if both coefficients are odd, equal to 1. The required square for the other, odd coefficient is then $1\bmod8$. At an odd prime $\ell\mid bc$ set the coordinate whose coefficient is divisible by $\ell$ to zero and take the other to be a unit, giving measure at least $(1-1/\ell)/2$. By (4) the rational weight of each pair is at least
```math
 2\prod_{\substack{\ell\mid bc\\\ell>2}}\frac{1-1/\ell}{2}
 \gg \frac{(\log C)^{-2.1\log2}}{\log\log C} .
```
Here and below we use $\prod_{\ell\mid n}(1-1/\ell)^{-1}\ll\log\log n$, obtained by splitting the prime factors at $\log n$ and applying Mertens' estimate.

The conductors $|\Delta_t|$ of these distinct quadratic characters lie between $C-1$ and $C^2$. Apply [Tatuzawa's Theorem 2](https://www.jstage.jst.go.jp/article/jjm1924/21/0/21_0_163/_pdf/-char/en#page=2) with $\epsilon=2/\log C$. For sufficiently large $C$ all but at most one satisfy $L(1,\chi_t)\gg1/\log C$, so $K_t\gg1/\sqrt{\log C}$. Using $\varphi(C)\gg C/\log\log C$ and $2.1\log 2+1/2<2$ gives the lower bound in (1).

### An upper bound from the proportions surviving at each prime

It suffices to bound the contributions of all rows with $b+c=C$. For each pair the number of choices of denominator, numerator residues and other parameters is bounded by an absolute constant. Summing by periods gives $L(1,\chi_t)\ll\log C$. The inert product in (3) is uniformly bounded. For any odd prime $\ell\mid bc$ at least one coefficient vanishes modulo $\ell$, so the right-hand side takes at most $(\ell+1)/2$ residue classes. Including the corrections in (3) and (4), each row contributes at most a constant times
```math
 \sqrt{\log C}\prod_{\substack{\ell\mid bc\\\ell\ge5}}\rho_\ell,\qquad
 \rho_\ell=\frac{(1+1/\ell)^2}{2\sqrt{1-1/\ell}}<1 .
```
We may bound even a merged group row by row. If a row considered alone omits a prime introduced by another row, the measure of the representable set there is $1/(1+1/\ell)$ in the inert case and 1 in the split case. This cancels the extra factor in (4) exactly.

Let $z=C^{1/32}$. Select each prime $5\le\ell\le z$ independently with probability $1-\rho_\ell$. For fixed $b$ the probability that none of the selected primes divides $b(C-b)$ is the preceding product truncated at $z$, an upper bound for the original product. Reverse the order by first fixing the selected set $\mathcal P$ and then counting $1\le b<C$. Each $\ell\in\mathcal P$ forbids the two classes $0,C\bmod\ell$, with forbidden proportion $\eta_\ell$ equal to $1/\ell$ when $\ell\mid C$ and $2/\ell$ otherwise.

By the [large sieve in Section 3 of the article on two exceptions](minimum-two-exceptions.md), the number of admissible $b$ satisfies the uniform bound
```math
 \ll C\prod_{\ell\in\mathcal P}(1-\eta_\ell).
```
Here the local modulus is $\ell$ and the frequency denominators are truncated at $\sqrt C$. After normalizing $\prod_{\ell\in\mathcal P}(1+\eta_\ell/(1-\eta_\ell))$ the expected logarithm of the denominator is at most $2\log z+O(1)$, so the truncation retains a positive proportion. Averaging over the prime selections gives the bound
```math
 \ll C\prod_{5\le\ell\le z}(1-(1-\rho_\ell)\eta_\ell)
 \ll \frac{C}{\log C}\sqrt{\log\log C}.
```
For the last step use $\rho_\ell=1/2+O(1/\ell)$. The usual factor is $1-1/\ell+O(1/\ell^2)$, with an extra multiplier $1+1/(2\ell)+O(1/\ell^2)$ when $\ell\mid C$. Multiplication by $\sqrt{\log C}$ gives the upper bound in (1).

## 6. Recomputing the tables with the standard library

The program first computes the rational local weights of all groups exactly. For the decimal display of $K_t$ it uses the partial fraction formula for odd characters,
```math
 L(1,\chi_t)/\pi=\frac1{2q}\sum_{a=1}^{q-1}\chi_t(a)\cot(\pi a/q),\qquad q=|\Delta_t|.
```
This follows by pairing positive and negative integers and using the cotangent expansion in each residue class. To accelerate the inert product, put $R(s)=\prod_{\chi_t(\ell)=-1}(1-\ell^{-s})^{-1}$. Comparing factors prime by prime gives
```math
 R(2)^2=\frac{\zeta(2)\prod_{\ell\mid q}(1-\ell^{-2})}{L(2,\chi_t)}R(4).
```
Truncate $L(2,\chi_t)$ at 200,000. Partial summation bounds the absolute value of the tail by $q/200000^2$. For $R(4)$ use only primes up to 5,000. The decimals in the table are approximate. Equations (3)–(5) define the exact constants. At the end the program also prints, for $C=8$, a dictionary for each $d$ with keys $t$ and values $w_{d,t}(8)$.

~~~python
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from math import prod, sqrt, fsum, pi, tan, isqrt

def fac(n):
    a=2
    while a*a<=n:
        if n%a==0:
            yield a
            while n%a==0:n//=a
        a+=1
    if n>1:yield n
def val(n,p):
    v=0
    while n%p==0:
        v+=1
        n//=p
    return v
def sf(n):return prod(p for p in fac(n) if val(n,p)%2)
def disc(t):return -t if t%4==3 else -4*t
def chi(t,p):
    D=disc(t)
    if D%p==0:return 0
    if p==2:return 1 if D%8==1 else -1
    return 1 if pow(D,(p-1)//2,p)==1 else -1

@lru_cache(None)
def primitive(p,H,b,c,q,r,s):
    P=p**H
    def squares(a,u,z):
        return {a*x*x%P for x in range(u%q,P,q) if bool(x%p)==z}
    A,B=squares(b,r,True),squares(b,r,False)
    C,D=squares(c,s,True),squares(c,s,False)
    return {(x+y)%P for x in A for y in C|D}|{(x+y)%P for x in B for y in C}

@lru_cache(None)
def tests(d,p,H,b,c,r,s):
    h=val(2*d,p)
    x,y=2*r-d,2*s-d
    T=[]
    for i in range(h+1):
        q=p**(h-i)
        T.append(primitive(p,H,b,c,q,x%q,y%q))
        if x%p or y%p:break
        x//=p
        y//=p
    return T

def local(d,rows,p):
    h=val(2*d,p)
    a=max(val(2*k,p) for b,c,r,s in rows for k in (b,c))
    H=max(2*a+1,h+a,val(8*d,p))
    P=p**H
    T=[tests(d,p,H,*row) for row in rows]
    dist=defaultdict(F)
    M=2*h+H
    for e in range(M+2):
        cnt=defaultdict(int)
        for u in range(1,P):
            if u%p==0:continue
            mask=0
            for no,t in enumerate(T):
                if any(min(i,h)<len(t) and (u*p**(e-2*i))%P in t[min(i,h)]
                       for i in range(e//2+1)):
                    mask|=1<<no
            if mask:cnt[mask]+=1
        for mask,v in cnt.items():
            dist[mask]+=F(v,P*p**e)*(F(p*p,p*p-1) if e>=M else 1)
    return dist
def weight(d,t,rows):
    S=sorted(set(fac(2*d*prod(b*c for b,c,r,s in rows))))
    dist={(1<<len(rows))-1:F(1)}
    for p in S:
        z=local(d,rows,p)
        nxt=defaultdict(F)
        for l,a in dist.items():
            for r,b in z.items():
                if l&r:nxt[l&r]+=a*b
        dist=nxt
    return 16*d*sum(dist.values())*prod(F(p+1,p) for p in S if chi(t,p)==-1)

def weights(d,C,exact=False):
    js=[0,2] if d==4 else range(d)
    W=defaultdict(F)
    for j in js:
        groups=defaultdict(list)
        for b in range(1,C//2+1):
            for c in range(C-b if exact else b,C-b+1):
                for r in range(d):
                    for s in range(r if b==c else 0,d):
                        if (b*r+c*s)%d!=j:continue
                        R=b*(b-1)//2*(r*r%d)+b*c*(r*s%d)+c*(c-1)//2*(s*s%d)
                        T=(b+c)*d*d-4*j*(d-j)-8*R
                        groups[T,sf(b*c)].append((b,c,r,s))
        for (T,t),rows in groups.items():
            W[t]+=weight(d,t,rows)/len(js)
    return dict(sorted(W.items()))
def J(d):
    D=(1,2,3,5,6,7)
    a={e:(sqrt(e)-1)/2 for e in range(1,8)}
    c=sqrt(2)-.5
    g=1 if d==4 else d
    cuts=sorted({a[d],c}|{v for v in a.values() if v>a[d]})
    tot=0.
    for l,r in zip(cuts,cuts[1:]):
        P=[1.]
        for e in D:
            if e!=g and a[e]<=l:
                u,v=1+sqrt(e)*a[e],-sqrt(e)
                P=[x*u+y*v for x,y in zip(P+[0],[0]+P)]
        tot+=fsum(q*(r**(i+1)-l**(i+1))/(i+1) for i,q in enumerate(P))
    return tot*sqrt(g)

limit=5000
sieve=bytearray(b'\1')*(limit+1)
for p in range(2,isqrt(limit)+1):
    if sieve[p]:sieve[p*p::p]=bytes((limit-p*p)//p+1)
primes=[p for p in range(2,limit+1) if sieve[p]]
@lru_cache(None)
def K(t):
    Q=-disc(t)
    def symbol(n):
        return prod(chi(t,p)**val(n,p) for p in fac(n))
    C=[0]+[symbol(a) for a in range(1,Q)]
    L=fsum(C[a]/tan(pi*a/Q) for a in range(1,Q))/(2*Q)
    L2=fsum(C[n%Q]/(n*n) for n in range(1,200001))
    Z2=pi**2/6*prod(1-1/p**2 for p in fac(Q))
    R4=prod(1/(1-1/p**4) for p in primes if chi(t,p)<0)
    return sqrt(L*prod(p/(p-1) for p in fac(Q))*sqrt(Z2/L2*R4))
def result(C,exact=False):
    return sqrt(2)*fsum(float(y)*K(t)*J(d) for d in range(1,8)
                        for t,y in weights(d,C,exact).items())
assert [weights(d,2)[1] for d in range(1,8)]==[2,2,F(14,3),3,F(142,25),F(14,3),F(62,7)]
base=result(2)
for C in (2,3,4,8):
    A=result(C)
    print(C,round(A,7),round(A/base,6),round(result(C,True),7))
for d in range(1,8):
    print(d,{t:str(v) for t,v in weights(d,8).items()})
~~~
