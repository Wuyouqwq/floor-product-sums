# Three-term constructions for sufficiently large deficits and a computable uniform threshold

The [summary table of four-term constructions](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) gives a solution with at most four terms and at most three distinct numerators for every residue and every nonnegative deficit for four denominators. Section 4 of that article also proves that for sufficiently large deficits there are $h^{1/2+o(1)}$ three-term solutions. Here we give a computable threshold and require the three terms to be pairwise distinct.

The key is to choose two candidate three-square norms for each deficit. For example, for $d=6$ and numerator sum of residue $0$ we use $12h+17$ and $12h+9$. An effective lower bound for class numbers may fail for one imaginary quadratic field. The two candidate norms differ by $8$ and cannot lie in the same square class once they are sufficiently large. Thus even if we cannot identify the exceptional field, at least one candidate satisfies the lower bound.

**Result.** Let $`d\in\{3,5,6,7\}`$ and $0\le j<d$. Write
```math
H_d(dn+j)=d\binom n2+nj.
```
There exists a uniform, effectively computable integer $H$ such that for each integer $h\ge H$ at least $10^{-38} h^{31/64}$ unordered triples of positive integers satisfy
```math
\begin{aligned}
W&=b_1+b_2+b_3\equiv j\pmod d,\\[0pt]
h&=H_d(W)-\sum_{i \lt k}\left\lfloor\frac{b_i b_k}{d}\right\rfloor .
\end{aligned}\tag{1}
```
We can simultaneously require that the three numerators be pairwise distinct, all greater than $d$, and satisfy
```math
b_i-\frac d2\ \ge\ \frac{\sqrt h}{400}.
```

Section 5 gives the choice $H=(10^{38}C)^{64}$. The error estimates determine the constant $C$, but we do not evaluate it numerically term by term. The program in Section 6 verifies only residues and reflections. It does not compute a numerical value for $H$.

**Which deficits remain to be checked?** Suppose we ask only for at most three terms, allowing repeated numerators and padding with $d$. Of the 21 columns for the four denominators, the four nonzero residue columns for denominator 5 have proofs covering the full range. For the other 17 columns [individual checks](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) cover $0\le h\le10^6$. At most the part of $10^6<h<H$ not covered by the sufficient conditions in the respective columns remains to be checked. The residue-class counts in the table include only classes for which the cited constructions directly give three terms.

| Denominator $d$ | Residue $j$ | Known range for three terms |
|---:|---|---|
| 3 | 0, 1, 2 | The [positive-root construction](root-3-positive-root-criterion.md), [square-factor conditions](root-3-square-factor-criterion.md) and [small-prime criteria](root-3-four-term-construction.md) give several families of sufficient conditions. For sufficiently large deficits in residue 0 we can also use the joint result with $(6,3)$ |
| 5 | 1 and 4, 2 and 3 | Both [residues 1 and 4](root-5-residues-1-and-4.md) and [residues 2 and 3](root-5-residues-2-and-3.md) cover all $h\ge0$. Within each pair of residues the terms can be paired coordinate by coordinate |
| 5 | 0 | The [explicit conditions](root-5-residue-0-three-term-test.md) give coverage of lower density exceeding $`99.45\%`$ |
| 6 | 0 | The [explicit threshold](root-6-residue-0-explicit-threshold.md) is $10^{250}$, reduced to $10^{169}$ for odd deficits |
| 6 | 3 | Together with $(3,0)$ there is [at most one exception](root-6-residue-0-explicit-threshold.md) for $h\ge10^{169}$. Both columns also have [small-modulus criteria](root-6-three-term-congruences.md) |
| 6 | 1 and 5, 2 and 4 | In the four-term tables for [residues 1 and 5](root-6-residues-1-and-5.md) and [residues 2 and 4](root-6-residues-2-and-4.md), rows of multiplicity pattern $111$ cover 332 classes modulo 665 and 9 classes modulo 70 respectively |
| 7 | 0 | The [four-term table](root-7-residue-0.md) directly gives three terms in 61 classes modulo 165 |
| 7 | 1, 6 | The [two sieves together](root-7-residues-1-and-6.md#part-two-adding-192-classes-with-three-terms) cover 411 classes modulo 495 |
| 7 | 2, 5 | The [three tables together](root-7-residues-2-and-5.md#part-three-full-coverage-with-four-terms-and-275-classes-with-three) cover 275 classes modulo 495 |
| 7 | 3, 4 | The [old and new row selections together](root-7-residues-3-and-4.md) cover 63 classes modulo 165 |

The [construction common to the four denominators](../05-values-and-exceptions/three-exceptional-values-and-denominator-7.md) gives further arithmetic progressions. We restrict to $h\ge0$ because for each of $d=6,7$ the case $(j,h)=(0,-2)$ [actually requires four exceptional lattice numerators](../05-values-and-exceptions/minimum-eight-exceptions.md).

## 1. Two candidate expressions

For $d=6$ take $g=2$, and otherwise take $g=1$. Set
```math
t_i=\frac{2b_i-d}{g},\qquad a=\frac{2d}{g},\qquad B=\frac{8d}{g^2}.
```
The $t_i$ must be odd when $g=1$. Given a triple $\nu$ modulo $a$, define $r_i=(g\nu_i+d)/2\bmod d$, always taking least nonnegative representatives. If
```math
\sum_i r_i\equiv j\pmod d,\qquad
c=\frac{3d^2-4j(d-j)-8\sum_{i \lt k}(r_i r_k\bmod d)}{g^2},\tag{2}
```
call $\nu$ an admissible residue triple for $(d,j,c)$. Expanding by $2dH_d(W)=W^2-dW+j(d-j)$ shows that (1) is equivalent to
```math
\|t\|^2=N=Bh+c,\qquad t\bmod a\ \text{admissible},\tag{3}
```
with the additional requirement that the numerators recovered from $b_i=(g t_i+d)/2$ be positive. We use only solutions with $t_i>0$.

Use $j_0=\min(j,d-j)$ to look up the table below. When replacing $j$ by $d-j$, simply negate all residue triples. The value of $c$ is unchanged.

| $d$ | $j_0$ | $c_1$ | $c_2$ |
|---:|---:|---:|---:|
| 3 | 0 | 11 | 3 |
| 3 | 1 | 11 | 19 |
| 5 | 0, 1 | 11 | 19 |
| 5 | 2 | $-29$ | $-21$ |
| 6 | 0 | 17 | 9 |
| 6 | 1 | 14 | 22 |
| 6 | 2 | 13 | $9$ if $h\equiv1\pmod3$, otherwise $-3$ |
| 6 | 3 | 14 | $-6$ |
| 7 | 0 | 19 | 59 |
| 7 | 1 | 11 | 19 |
| 7 | 2 | 3 | 11 |
| 7 | 3 | 3 | 19 |

The following properties hold in each case. The short program in the last section enumerates all residues using (2) to verify them.

1. Each candidate expression admits a residue triple. For odd denominators $N\equiv3\pmod8$ and the three roots are automatically odd. For $d=6$ we have $N\equiv1,2\pmod4$. Thus $v_2(N)\le1$ always holds.
2. For $d=5,7$ the number $N$ is coprime to $2d$.
3. For $d=3,6$ any primitive three-square representation can be put in an admissible residue class by sign changes and permutations. Primitive means that the three coordinates have greatest common divisor $1$. It suffices to test modulo $6$, since the square of an odd integer modulo $24$ and that of an arbitrary integer modulo $12$ are determined by the original integer modulo $6$. Exclude only the case where every coordinate is divisible by $3$.
4. For $d=3,6$ only the following triples
   $`\displaystyle (d,j,c)=(3,0,3),\ (6,0,9),\ (6,3,-6)\tag{4}`$
   can satisfy $9\mid N$. In these three rows it suffices that the three roots modulo $3$ are all $1$ or all $-1$. Together with the parities determined modulo $4$ or $8$, the respective sorted residue patterns modulo $6$ are $(1,1,1)$ or $(5,5,5)$, $(1,4,4)$ or $(2,2,5)$, and $(1,1,4)$ or $(2,5,5)$.

Note that property 3 compares counts only over **all directions** at this stage. We will obtain positivity and the prescribed residues simultaneously later.

## 2. Avoiding the single possible exception

For a positive integer $m\equiv1,2\pmod4$ or $m\equiv3\pmod8$ let $`R^*(m)`$ be the number of ordered signed primitive three-square representations. Write
```math
\Delta=\begin{cases}
-4m,&m\equiv1,2\pmod4,\\[0pt]
-m,&m\equiv3\pmod8,
\end{cases}
\qquad \Delta=D f^2,
```
where $D$ is the fundamental discriminant of $\mathbb Q(\sqrt{-m})$ and $\chi_D$ is the corresponding primitive quadratic character.

[Gauss's primitive three-square formula and Dirichlet's class number formula, lecture notes, pp. 23–24](https://www.epfl.ch/labs/tan/wp-content/uploads/2018/10/SPE-Chap1.pdf#page=17) give respectively
```math
R^*(m)=
\begin{cases}
(24/w)h(\Delta),&\Delta=-4m,\\[0pt]
(48/w)h(\Delta),&\Delta=-m,
\end{cases}
\qquad
h(\Delta)=\frac{w\sqrt{|\Delta|}}{2\pi}L(1,\chi_\Delta).
```
Here $w$ denotes the number of units in the order and $h(\Delta)$ its class number. Multiplying directly gives in both cases
```math
R^*(m)=\frac{24}{\pi}\sqrt m\,L(1,\chi_D)
      \prod_{p\mid f}\left(1-\frac{\chi_D(p)}p\right).\tag{5}
```
The combined formula below the two theorems in the notes omits a factor of $2$. For instance, $m=1$ has six representations. Even the smaller factor $12/\pi$ as a lower bound suffices for the numerical estimates below.

[Tatuzawa, “On a Theorem of Siegel,” Theorem 2, p. 164](https://www.jstage.jst.go.jp/article/jjm1924/21/0/21_0_163/_pdf/-char/en#page=2) states that for fixed $0<\epsilon<1/2$, in the range $|D|\ge\max(e^{11.2},e^{1/\epsilon})$ and with at most one exceptional fundamental discriminant,
```math
L(1,\chi_D)>0.655\,\epsilon |D|^{-\epsilon}.
```
Take $\epsilon=1/128$. For smaller $|D|$ the class number is at least $1$, and $w\le6$ gives $L(1,\chi_D)\ge\pi/(3\sqrt{|D|})\ge e^{-64}$. Thus except for at most one $D$, for every $m$ we have
```math
L(1,\chi_D)\ge e^{-64}|D|^{-1/128}.
```
Moreover,
```math
\begin{aligned}
\prod_{p\mid f}(1-1/p)^{-1}
&\le\zeta(2)\prod_{p\mid f}(1+1/p)\\[0pt]
&\le 2\sum_{k\le f}1/k
 \le 2(1+\log f)\le260 m^{1/128},
\end{aligned}
```
where $f\le2\sqrt m$. Using $|D|\le4m$ gives
```math
\boxed{R^*(m)\ge10^{-30} m^{31/64}}\tag{6}
```
for all candidates outside the same exceptional field.

Return to Section 1. For $h\ge100$ the two numbers $N_i=Bh+c_i$ lie in $[12h-29,60h]$ and differ by between $1$ and $40$. If a single squarefree positive integer $s$ gave $N_i=s u_i^2$, their absolute difference would be at least $2\sqrt{\min N_i}+1>40$, a contradiction. Thus the two fundamental discriminants differ. **Choose a nonexceptional $N$.** In an actual search try both expressions. There is no need to identify the exceptional field. Removing any square factor from the chosen $N$ also preserves the fundamental discriminant.

## 3. High powers of 3

If $v_3(N)\ge6$ and $d=3,6$ we must be in (4). Take $m=N/729$. The residue modulo $8$ is unchanged and (6) still holds. We now send each primitive triple $u$ to an admissible positive triple $t$ satisfying
```math
\|t\|^2=N,\qquad t_i\ge\frac{\sqrt N}{200}.\tag{7}
```

Take absolute values of the original coordinates and sort them as $x_1\ge x_2\ge x_3\ge0$. For $e=(1,\pm1,\pm1)^{\mathsf T}$ put
```math
D_e=3I-2ee^{\mathsf T}.
```
We have $D_e^{\mathsf T}D_e=9I$. A product $M$ of any three such matrices multiplies the squared norm by $729$. Let $\lambda=x\bmod3$, with $26$ possible nonzero values. Reduce each entry of $M\lambda$ modulo $3$ to $`p_i\in\{-1,0,1\}`$ and discard matrices giving any zero entry. For $s=\pm1$ put
```math
U=\operatorname{diag}(s p_1,s p_2,s p_3)M .
```
This makes all three coordinates of $Ux$ congruent to $s\bmod3$.

Only positivity remains. The vector $x/x_1$ lies in the closed triangle with vertices $(1,0,0),(1,1,0),(1,1,1)$. For each $\lambda$ seek a matrix $U$ sending all three vertices to strictly positive vectors. If none exists, join the midpoints of the sides and search separately on the four smaller triangles. For the $26$ cases the program uses at most two subdivisions in depth, giving $38$ terminal triangles in all. The vertex coordinates have denominators at most $4$. By linearity every image coordinate is at least $1/4$ throughout the small triangle. Thus $t=Ux$ satisfies
```math
t_i\ge x_1/4\ge\sqrt m/(4\sqrt3)=\sqrt N/(108\sqrt3)>\sqrt N/200.
```

Given an unordered output, recover its ordering in at most $6$ ways. There are at most $8\cdot4^3$ choices of signs and $M$. For each, invertibility recovers $x$ uniquely, and there are at most $48$ ways to recover the original roots. Hence the number of unordered outputs is at least
```math
\frac{10^{-30}(N/729)^{31/64}}{6\cdot8\cdot64\cdot48}
>10^{-37} N^{31/64}.\tag{8}
```

## 4. Counting three-square representations in residue classes in the remaining cases

It remains to treat $v_2(N)\le1$ with $v_3(N)\le5$ when $a=6$ and $\gcd(N,a)=1$ when $a=10,14$. We need an **upper bound** to control two errors.

Let $P_\ell$ be a fixed homogeneous harmonic polynomial of degree $\ell$, so $\sum_i\partial_i^2P_\ell=0$. Write
```math
\theta_{\nu,P_\ell}(z)=
\sum_{x\in\mathbb Z^3,\ x\equiv\nu\bmod a}
P_\ell(x)q^{\|x\|^2},\qquad q=e^{2\pi i z}.
```
Put $R_\nu(N)=[q^N]\theta_{\nu,1}$. The constants in the next two estimates admit effective upper bounds.

- For $\ell\ge1$,
  $`\displaystyle \left|\sum_{\substack{\|x\|^2=N\\x\equiv\nu\bmod a}} P_\ell(x/\sqrt N)\right|\le C_{a,P_\ell} N^{15/32}.\tag{9}`$
- For $a=2p$ with $p=5,7$, if all coordinates of $\nu,\mu$ are odd and $`\|\nu\|^2\equiv\|\mu\|^2\equiv N\not\equiv0\pmod p`$, then
  $`\displaystyle |R_\nu(N)-R_\mu(N)|\le C_{a,0} N^{15/32}.\tag{10}`$

### Why cusp form estimates apply

Put $L=4a^2$ and $k=3+2\ell$. By [Shimura's transformation formula, see Kane and Kim, Proposition 2.2](https://arxiv.org/pdf/2211.03987#page=7), these series are modular forms on $\Gamma_1(L)$ of weight $k/2$. In their notation take matrix $2a^2 I$, modulus $2a^2$, residue $2a\nu$ and polynomial $P_\ell(x/(2a))$, then change variables. The proposition requires an even upper-right entry. Since the series here has integral exponents, right multiplication by a translation matrix removes this requirement.

To check the constant term at every cusp, place the series back in the family of all dual cosets of the lattice $a\mathbb Z^3$. The indexing finite group is
```math
A=(\mathbb Z/(2a^2))^3,\qquad Q(m)=\frac{m\cdot m}{4a^2}\bmod1
```
and the summation lattice for index $m$ is $a\mathbb Z^3+m/(2a)$. Our original $\nu$ corresponds to $m=2a\nu$. Translation $z\mapsto z+1$ acts by the diagonal matrix with entries $e^{2\pi iQ(m)}$. After removing the weight factor, inversion $z\mapsto-1/z$ acts by the normalized finite Fourier transform for the polar pairing $m\cdot m'/(2a^2)$, up to a common scalar of modulus $1$. This also follows directly from Poisson summation. To Fourier transform the product of a harmonic polynomial and a Gaussian, apply the corresponding constant-coefficient differential operator to the transform of the Gaussian. Every contraction term contains the Laplacian of the polynomial and vanishes, leaving the original polynomial and the weight factor. Thus both matrices are unitary and commute with all group automorphisms of $A$ preserving $Q$.

For $\ell>0$ we have $P_\ell(0)=0$, so the constant term vanishes after every transformation. For (10) there is an automorphism preserving $Q$ that sends $2a\nu$ to $2a\mu$. Indeed, at least one vector $w$ among $\nu-\mu,\nu+\mu$ has squared norm nonzero modulo $p$, since their squared norms sum modulo $p$ to $4N$. Use the reflection
```math
I-2ww^{\mathsf T}/(w\cdot w)\pmod {p^2},
```
followed if necessary by simultaneous negation, to send $\nu$ modulo $p$ to $\mu$. Combining with the identity modulo $16$ by the Chinese remainder theorem gives an orthogonal matrix modulo $16p^2=4a^2$. It sends one label to the other modulo $2a^2=8p^2$ because $2a=4p$ and both triples have odd coordinates throughout. The automorphism fixes the zero label. Thus the two constant terms agree at every cusp and the difference is a cusp form.

### The error exponent and the constants

Decompose each cusp form $F$ above orthogonally according to the characters of $\Gamma_0(L)/\Gamma_1(L)$. If $k=3$, first project each component onto the orthogonal complement of the unary theta space. By [Kane and Kim, (2.3)](https://arxiv.org/pdf/2211.03987#page=7) the support of these unary series is confined to $u r^2$ with $u$ squarefree and $4u\mid L$. Only (10) uses $k=3$. Since $\gcd(N,2p)=1$, the only possibility is $u=1$, but $N\equiv3\pmod8$ rules out a square. Thus the coefficient of interest is unchanged.

Write $N=t v^2 w^2$ with $t$ squarefree, all prime factors of $v$ dividing $L$, and $\gcd(w,L)=1$. Throughout this section $v\le9$. For any character component take a Petersson orthonormal basis of the corresponding cusp space, using the orthogonal complement just described when $k=3$. Denote the basis coefficients by $a_i(N)$. [Waibel, Theorem 1, p. 2](https://arxiv.org/pdf/1706.09320#page=2) gives, at fixed level $L$ and for arbitrary character,
```math
\sum_i |a_i(N)|^2
\le C_{k,L,\eta}
N^{k/2-1+\eta}\bigl(t^{3/7}v^{6/7}
+t^{3/8}v^{3/4}+v+1\bigr).
```
In the cited paper $N$ denotes the level and $n$ the coefficient index. The extra conductor factor for general characters is bounded in terms of the level. After Cauchy–Schwarz and division by $N^{\ell/2}$, the exponent on the right is at most
```math
\frac{k}{4}-\frac12+\frac{3}{14}
+\frac\eta2-\frac\ell2=\frac{13}{28}+\frac\eta2
<\frac{15}{32}\qquad(\eta=1/224).
```
This proves (9) and (10).

We explain the effectiveness of the upper bounds in two parts, to distinguish an unevaluated upper bound from a lower bound depending on an unknown exceptional field.

1. **Norm of the given series.** The two unitary matrices above generate the transformations needed at any cusp. In a transformed series every coset coefficient has absolute value at most $2$ and the constant term vanishes. Let $B_\ell$ denote the sum of the absolute values of the polynomial coefficients, with $B_0=1$ for the constant polynomial. Write $z=x+iy$. On the standard fundamental domain, where $y\ge\sqrt3/2$, the absolute value of the transformed series is at most
   $`\displaystyle 2B_\ell\sum_{r\ge1}(2r+1)^3r^\ell e^{-2\pi yr/L} \le K_\ell e^{-\pi y/L}.`$
   Here we group dual lattice points $m/(2a)$ by $`r=\|m\|^2`$. To obtain $K_\ell$ evaluate the remaining half of the exponential decay at $y=\sqrt3/2$ and use finitely many derivatives of a geometric series. The index satisfies $`[\mathrm{SL}_2(\mathbb Z):\Gamma_1(L)]\le L^4`$. Thus the squared norm is at most
   $`\displaystyle L^4K_\ell^2\int_{\sqrt3/2}^\infty e^{-2\pi y/L}y^{k/2-2}\,dy .`$
   Each orthogonal projection is norm nonincreasing, and integrating over a fundamental domain for $\Gamma_0(L)$ can only decrease the norm. There are at most $L$ characters at each level.
2. **Sum of squared basis coefficients.** The cited theorem uses an implicit constant. Its [proof in Sections 2 and 3, especially (4), (8), (19) and p. 9](https://arxiv.org/pdf/1706.09320#page=3) provides a way to obtain effective upper bounds. First use the Shimura lift and Deligne's bound to remove $w^2$, introducing a factor $w^{k/2-1}\tau(w)^2$. Apply the Petersson formula to the remaining index $t v^2$, using the Kuznetsov formula with its explicit Bessel kernel in weight $3/2$. Positivity permits omission of unwanted spectral terms. Next use finite decompositions, absolute value bounds and partial summation for the Kloosterman sums. No class number lower bound from the application in Section 4 of that paper is needed. The level and weight are fixed. The kernels can be bounded as in the original proof, and half-integral order Bessel functions can also be bounded directly using sine, cosine and recurrence relations. Losses from $\tau(m)^A$ and logarithms can all be absorbed effectively into prescribed small powers. For example, to bound $\tau(m)$ use $e+1\le2^e\le p^{\delta e}$ for $p\ge2^{1/\delta}$ and take the maximum of $(e+1)p^{-\delta e}$ for the finitely many remaining primes. Averaging over $(P,2P]$ in that proof needs only ordinary primes, excluding those dividing $2tv^2 L$. No lower bound for primes in arithmetic progressions is required. At fixed level one can take $P$ of order $(tv^2)^{1/7}$. An effective lower bound for ordinary primes also follows from $\binom{2m}m$, as shown next.

Specifically, $\vartheta(x)=\sum_{p\le x}\log p$ satisfies $\vartheta(x)\le2x\log2+O(\log^2(2x))$ by successive halving using $\vartheta(2m)-\vartheta(m)\le2m\log2$, adding $\log(2m+1)$ for an odd endpoint. Consider $\log\binom{2m}m\ge2m\log2-\log(2m+1)$. The contribution of primes $\le\sqrt{2m}$ is at most $\sqrt{2m}\log(2m)$. The remaining primes up to $m$ contribute at most $\vartheta(2m/3)$ since those in $(2m/3,m]$ contribute nothing. Thus the lower bound for $\vartheta(2m)-\vartheta(m)$ has a positive linear main term and every error term can be bounded explicitly. At most $\log_2(2tv^2 L)$ primes are removed. After removing $w^2$ by (4) of the cited paper, if the remaining index $r=tv^2$ is small and bounded, take any cusp form of norm $1$ and restrict its norm integral to $|x|\le1/2,1\le y\le2$. Fourier orthogonality gives $|a(r)|^2\le\sqrt2 e^{8\pi r}$. Taking the supremum over unit vectors in this space gives exactly the sum of squared coefficients of an orthonormal basis on the left. Thus the constants needed here can be extracted step by step. We have not carried out this numerical evaluation.

### Removing the square part coprime to the level

In the [discussion around Waibel's (4)](https://arxiv.org/pdf/1706.09320#page=3) the squarefree integer $t$ is initially coprime to the level. Here $t$ need not be coprime to the level, and our index is $tv^2w^2$. We derive the required bound directly from the lifting formula.

In the cusp space above take a simultaneous Hecke eigenbasis for the primes away from the level, first restricting to the orthogonal complement of the unary theta space in weight $3/2$. Write $a(n)$ for the coefficients of a basis element and $A_t(n)$ for the coefficients of its Shimura lift of index $t$. By [Purkait, Theorem 3.1 and Proposition 3.2](https://www.numdam.org/article/JTNB_2014__26_1_233_0.pdf#page=6), any positive squarefree integer $t$ is allowed. A nonzero lift is a cusp form with the corresponding integral-weight eigenvalues away from the level. Suppose all prime factors of $v$ divide the level $L$ and $\gcd(w,L)=1$. The convolution formula for the lift and the integral-weight Hecke relations give
```math
A_t(v)=a(tv^2),\qquad
A_t(vw)=\lambda_w A_t(v)
  =\sum_{d\mid w}\psi_t(d)d^{(k-3)/2}a\bigl(tv^2(w/d)^2\bigr).
```
Here $\psi_t$ includes a character modulo $L$, so convolution terms whose divisor shares a factor with $v$ vanish automatically. Möbius inversion and Deligne's bound $|\lambda_u|\le\tau(u)u^{(k-2)/2}$ give
```math
|a(tv^2w^2)|\le |a(tv^2)|w^{k/2-1}\tau(w)^2 .
```
If the lift vanishes, invert the zero convolution directly to see that all coefficients involved also vanish. The sum of squared absolute values of the basis coefficients is independent of the orthonormal basis.

### Infinitely many holomorphic spectral terms in weight $3/2$

The last term on the right of [Waibel's (20)](https://arxiv.org/pdf/1706.09320#page=8) runs over weights $3/2+2j$ for $j\ge1$. Effectiveness at each fixed weight alone does not justify summing over infinitely many weights. With the kernel in the paper only two terms actually require upper bounds.

Let $e(z)=\exp(2\pi iz)$. In the normalization of [Duke, (3.1) and (3.5)](https://www.math.ucla.edu/~wdduke/preprints/hyperbolic.pdf#page=7) the factor determining the sign of the holomorphic spectral term of index $j$ is $e(3/8+j/2)\widetilde\varphi(3/2+2j)$. Substitute Waibel's $\varphi(x)=c_0x^{-7/2}J_{13/2}(x)$, where $c_0$ is $-e(-3/8)$ times a positive real number. For the remaining integral the [Weber–Schafheitlin formula, DLMF 10.22.57](https://dlmf.nist.gov/10.22.E57) gives
```math
\int_0^\infty J_{1/2+2j}(x)J_{13/2}(x)x^{-9/2}\,dx
=\frac{\Gamma(9/2)\Gamma(j+7/4)}
{2^{9/2}\Gamma(23/4-j)\Gamma(j-1/4)\Gamma(j+25/4)} .
```
The sign of the full factor is therefore that of $(-1)^{j+1}/\Gamma(23/4-j)$. It is positive for every $j\ge5$. Among $1\le j\le4$ only $j=2,4$ give negative signs. To bound the diagonal spectral contribution at eigenvalue $3/16$ from above, discard the nonnegative holomorphic terms and treat only the two weights $11/2,19/2$. Apply the Petersson formula at each of the same raised levels $Q=pL$ and then bound the sum of absolute values as in [Waibel, (8) and (19)](https://arxiv.org/pdf/1706.09320#page=4). Both weights are fixed, so no uniform constant over infinitely many weights is needed.

## 5. Selecting positive roots with a polynomial

First count all directions. For $d=3,6$ take the set $\mathcal V$ of all admissible residue triples. There are at most $48$ sign changes and permutations in Section 1, so
```math
\sum_{\nu\in\mathcal V}R_\nu(N)\ge R^*(N)/48.
```
For $`d=5,7`$ choose any admissible triple and take $`\mathcal V`$ to be the singleton containing it. All representations lie in at most $`a^3\le2744`$ all-odd residue triples with the same norm modulo $`d`$. Averaging (10) over these triples gives
```math
\sum_{\nu\in\mathcal V}R_\nu(N)
\ge R^*(N)/2744-C_{a,0}N^{15/32}.
```

On the unit sphere take $e=(1,1,1)/\sqrt3$ and put
```math
P(u)=\left(\frac{1+e\cdot u}{2}\right)^{64}
       -\left(\frac{11}{12}\right)^{64}.
```
If any coordinate is $\le1/50$, then $e\cdot u\le(\sqrt2+1/50)/\sqrt3<5/6$, so $P(u)\le0$. Everywhere $P(u)\le1$. The spherical mean is
```math
\alpha=\frac1{65}-\left(\frac{11}{12}\right)^{64}>\frac1{100},
```
since $e\cdot u$ is uniformly distributed on $[-1,1]$ under uniform spherical measure.

On the sphere write $P=\alpha+\sum_{\ell=1}^{64}P_\ell$, where $P_\ell$ is a homogeneous harmonic polynomial of degree $\ell$. Repeatedly decompose a homogeneous polynomial into a harmonic term and $`\|u\|^2`$ times a term of degree two less, solving finite linear systems for the coefficients. The mean value property on the sphere determines the constant term. Apply (9) to terms of positive degree and then substitute (6). The number of admissible ordered triples of roots satisfying (7) is at least
```math
\sum_{\nu\in\mathcal V}\sum_{\substack{\|x\|^2=N\\ x\equiv\nu\bmod a}}P(x/\sqrt N)
\ \ge\ 10^{-36}N^{31/64}-C N^{30/64}.\tag{11}
```
For instance, take an integer $C\ge1$ exceeding an effective upper bound for $C_{a,0}+2744\sum_{\ell=1}^{64} C_{a,P_\ell}$ over all three levels, with $C_{6,0}$ set to $0$. Now take
```math
\boxed{H=(10^{38}C)^{64}} .
```
For $h\ge H$ we have $N\ge h$. Even after dividing (11) by $6$ to forget the ordering, at least $10^{-37}N^{31/64}$ triples remain. Equation (8) in Section 3 gives the same lower bound.

Finally remove triples with repeated roots. A repetition gives $x^2+2y^2=N$, with at most $2\tau(N)$ solutions. Indeed, the norm on $\mathbb Z[\sqrt{-2}]$ is Euclidean, since rounding both coordinates to the nearest integers gives an error of norm at most $3/4$. By unique factorization the exponent $e$ of a split prime can be distributed in $e+1$ ways. A nonsplit prime permits at most one choice and the only units are $\pm1$. Also $\tau(N)\le3^6 N^{1/4}$, using $e+1\le p^{e/4}$ for $p\ge16$ and $e+1\le3\cdot2^{e/4}$ for the six smaller primes. Beyond the chosen threshold at least $10^{-38}h^{31/64}$ triples remain after subtraction. Equation (7) gives the required initial lower bound on the numerators. This proves the result.

To bring the exponent closer to $1/2$, fix any positive rational $\delta<1/32$. In Section 2 set both the Tatuzawa parameter and the exponent absorbing $\log f$ equal to $\delta/2$. This changes the main lower bound to an effective constant times $h^{1/2-\delta}$. The error exponent $15/32$ stays unchanged and the threshold increases accordingly.

## 6. Scope of the computation

The [accompanying program d6triple.py](../../../lab/native/joint/d6triple.py) checks only the residue enumeration in Section 1 and the linear inequalities in Section 3. No search over $h$ is needed. Use Python 3.9 or later with assertions enabled. The two expected output lines are

~~~text
offsets 44
reflections 26 2 38
~~~

Here $44$ counts the actual values of $j$, with three constants for each of the columns of residues $2,4$ at $d=6$. The second line gives the number of nonzero residue vectors, maximum subdivision depth and total number of terminal triangles. The program does not compute the constants in the analytic upper bounds of Section 4.
