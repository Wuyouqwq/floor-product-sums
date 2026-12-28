# Infinitely many counts occur exactly twice over all targets

This article counts repetitions arising from a prescribed pair. The [global theorem](almost-all-finite-repetitions.md) shows that these pairs account for almost all counts of finite multiplicity greater than one. For a concrete example see [the two occurrences of 97](../../02-counts-and-inverse-questions/two-targets-with-97-exact-optimizers.md).

Let $N(M)$ be the number of exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. Let $P(h)$ count unordered partitions of $h$ into $1,3,6,10,\ldots$, with $P(0)=1$. For a positive integer $v$ write
```math
 \mu(v)=\#\{M\ge1:N(M)=v\}.
```
We count all positive integer targets, allowing $\mu(v)=\infty$. By the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md), $\mu(P(h))=\infty$. We study the frequency of $P(h)+5$.

Take $h=32$, so $P(32)=92$. Setting $k=64,62$ and taking $M=\binom k2-32$ gives both targets with count [97](../../../reader.html#inverse/97). Take $h=60$, so $P(60)=869$. Again $k=120,118$ both give the count [874](../../../reader.html#inverse/874), but $k=103$ with $h=59$ gives the same count. To prove that a count occurs exactly twice we must both verify that the first two candidates are minimum sums and rule out a third source.

**Theorem.** Let $\rho=(\sqrt2-1)(4-2\sqrt3)>0$. For every $\epsilon>0$,
```math
 \boxed{\#\{1\le h\le H:\mu(P(h)+5)=2\}
 =\rho H+O_\epsilon(H^{7/9+\epsilon}).}
```
For all such $h$ outside a set of density zero, the two targets are precisely
```math
 M_0=\binom{2h}2-h,\qquad M_2=\binom{2h-2}2-h .
```
More precisely, outside a set of $h$ of density zero, $P(h)+5$ can occur only at these two targets. Writing
$`A=\sqrt\pi\,\zeta(3/2)/2,\ C=3(A/2)^{2/3}`$, the number of **distinct counts** up to $Y$ of the form $P(h)+5$ that occur exactly twice is
```math
 \left(\frac{\rho}{2C^3}+o(1)\right)(\log Y)^3
```
This gives a lower bound for the number of counts occurring exactly twice. The proportion of approximately $`22.20\%`$ is taken over **deficits $h$**. If we instead choose uniformly among all attainable nonzero counts up to $Y$, the [proportion corresponding to a single target](sparsity-of-attainable-counts.md#part-one-basic-estimates-and-two-sampling-schemes) tends to 1. The result above also allows [examples of different deficits giving the same count](upper-bounds-on-finite-multiplicities.md).

The difficult part is to exclude the same count arising on another plateau or at another deficit. We prove a stronger simultaneous exclusion result. For every $\epsilon>0$, with at most $O_\epsilon(H^{7/9+\epsilon})$ exceptions among $1\le h\le H$, all integers in the range
```math
 0<|a|\le P(h)\exp\big(-(\log h)^2\big)
```
satisfy the following identity simultaneously as $a$ varies,
```math
 \mu(P(h)+a)=
 \#\left\{L\ge-1:
 \begin{array}{l}
 Q(L)=a,\quad k=2h-L\ge12,\\[0pt]
 M=\binom k2-h\ge1,\quad g(M)=k
 \end{array}\right\}. \tag{1}
```
Section 1 defines $Q$. Formula (1) must hold **for the same $h$ simultaneously for every nonzero offset in the window**. Thus each of these values occurs only finitely often, possibly never. We can widen the window to $0<|a|\le P(h)/h^{21}$ at the cost of $O(H^{53/54}\log^2(2H))$ exceptions. Sections 2 and 3 rule out additional sources from other deficits or lattices in a single argument. Section 4 checks whether both candidates are minimum sums.

## 1. Why there are two candidates

Suppose the minimum sum is an integer $k\ge12$ and the deficit is $h=\binom k2-M$. Put $L=2h-k$. Following the [partition formula on a plateau](../02-counts-on-a-plateau/injections-and-step-sizes.md), write $J(L)$ for the number of half-integer solutions with at least one nonintegral entry and $S(u)$ for the number of partitions of $u$ into $j(j-2)$ with $j\ge3$. Set
```math
 B(L)=\sum_{0\le u \lt L}S(u),\qquad Q(L)=J(L)-B(L).
```
Then $N(M)=P(h)+Q(L)$. Indeed, in a triangular partition, combining $\binom j2$ copies of $1$ into a single triangular number $\binom j2$ reduces the sum needed by the corresponding vector by $j(j-2)$. There are $B(L)$ partitions with reduction strictly less than $L$, since $h<k$ and the parts other than $1$ in such a partition sum to at most $u<L<h$. When $L<-1$ we have $Q(L)=0$.

By the [strict two-step increase of the correction](../02-counts-on-a-plateau/two-step-differences.md),
```math
(Q(-1),Q(0),Q(1),Q(2),Q(3),Q(4))=(2,5,3,5,11,8).
```
The even and odd subsequences are each strictly increasing with the sole exception $Q(0)=Q(2)$. Hence $Q(L)$ is always positive for $L\ge-1$, and the only solutions of $Q(L)=5$ are $0,2$. This determines the two candidate minimum sums in the theorem. For example, at $h=32$ we have $B(0)=0,B(2)=1$ and $J(0)=5,J(2)=6$. For $M=1{,}984$ the count is $92+5$, and for $M=1{,}859$ it is $(92-1)+6$.

The [proof for all adjacent differences](../02-counts-on-a-plateau/the-only-repeated-correction.md) further excludes coincidences between the even and odd subsequences. Thus for $h$ satisfying (1), no negative offset in the window occurs, and every positive offset except $a=5$ occurs at most once. The [gaps near triangular partition numbers](gaps-after-triangular-partition-counts.md) are determined on both sides using this result.

## 2. Necessary conditions for another choice of parameters to give the same count

The [expansion to arbitrary order](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) gives a smooth approximation to the unrestricted lattice count $B_{e,j}(W)$. We write $e$ for the lattice parameter. For any fixed large integer $D$,
```math
 \log B_{e,j}(W)=F_e(W)+O_D(W^{-D}),
```
where $F_e$ is a finite sum of powers, logarithms and constants, beginning with
```math
 F_e(W)=CW^{1/3}-L_e(2W/A)^{2/9}+O(W^{1/9}).
```
We have $L_1=0$ and $L_e>0$ for $e>1$. Both the displayed terms of $F_e$ and the finitely many omitted terms can be differentiated directly. We never differentiate the discrete error.

We have $P(h)=B_{1,0}(2h)$. By the [definition of the two half-integer columns](../04-asymptotics-and-sampling/monotonicity-by-parity.md), $`J(L)=B_{4,\,2L\bmod4}(4L)`$, with all-even numerators already excluded. Since $j(j-2)\ge(j-2)^2$, for $s>0$ we have
```math
 B(L)\le e^{sL}\prod_{i\ge1}(1-e^{-s i^2})^{-1}
 \le \exp(sL+A/\sqrt s).
```
The second step uses $\sum_{i\ge1} e^{-ks i^2}\le\sqrt\pi/(2\sqrt{ks})$. Minimizing over $s$ gives $B(L)\le\exp(C L^{1/3})$. Thus $B(L)/J(L)$ is exponentially small, and
```math
 \log Q(L)=F_4(4L)+O_D(L^{-D})\qquad(L\to\infty). \tag{2}
```

Consider $P(h)+a$ on $H\le h\le2H$, first with the narrower exponential window. All estimates are uniform in the allowed $a$. By the preceding formula and the expansion of $P$,
```math
 P(h)-P(h-1)\asymp P(h) H^{-2/3}.
```
Thus $P$ is eventually strictly increasing, and $P(h)+a$ cannot equal another uncorrected triangular partition number. If another integer plateau gives this count, let its deficit be $h'$. Since $Q\ge0$, we cannot have $h'>h$. The case $h'=h$ is precisely what the right side of (1) counts.

Suppose $h'=h-d<h$. If $d>H^{2/3}\log^2 H$ then
```math
 P(h-d)/P(h)=O_D(H^{-D})
```
for every $D$. This follows from the monotonicity of $P$ and the lower bound in $F_1'(W)\asymp H^{-2/3}$ on the same scale. Otherwise we need consider only
```math
 1\le d\le H^{2/3}\log^2H . \tag{3}
```
A coincidence requires $Q(L')=P(h)-P(h-d)+a$, whose right side lies between a constant times $H^{-2/3}P(h)$ and $2P(h)$. Thus $L'\to\infty$, and (2) gives $W=4L'\sim2h$.

For other plateaus the mixed and positive-offset counts in the [classification of all optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) and the [table of endpoint equality cases](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) are bounded. The zero-offset cases with $e=2,3,5,6,7$ correspond to $B_{e,j}(W)$, with at most a bounded correction to the count. After omitting numerator $e$, the remaining allowance is automatically sufficient, as shown by the [formula for counts on a plateau](../../02-counts-and-inverse-questions/recurring-counts.md). A coincidence again requires $W\sim2h$. Finitely many small targets have no effect for sufficiently large $H$.

Thus all cases to be excluded take the common form
```math
 F_e(W)=F_1(2h)+G(h)+O_D(H^{-D+1}),\qquad e\in\{2,3,4,5,6,7\}. \tag{4}
```
For widely separated deficits or nonintegral minimum sums we have $G=0$. Only for nearby deficits with $e=4$ do we need a separate choice for each $d$ in (3), namely
```math
 G(h)=\log\left(1-\exp\big(F_1(2h-2d)-F_1(2h)\big)\right).
```
Taking a logarithm after subtraction amplifies the error by at most a factor $O(H^{2/3})$, so the one extra power reserved in (4) suffices. Here $W$ is integral, and in what follows we may drop its original residue condition.

## 3. Bounding the number of integer points for a fixed difference of deficits

Let $x=h/H\in[1,2]$. For every fixed $r$, uniformly over (3),
```math
 \|G(Hx)\|_{C^r[1,2]}\ll_r\log H .
```
Indeed, $u(x)=F_1(2Hx)-F_1(2Hx-2d)\asymp d H^{-2/3}$ and its derivatives satisfy $u^{(i)}(x)=O_i(u(x))$, as follows by integrating $F_1'$ over an interval of length $2d$. The function $g(u)=\log(1-e^{-u})$ satisfies $\sup_{u>0}u^i|g^{(i)}(u)|<\infty$ for $i\ge1$, so the chain rule gives the required bound.

Substitute $W=2h+H^{8/9}y$ in (4). First $W\sim2h$, $F_e'(W)\asymp H^{-2/3}$ and the second terms of the two branches give $y=O(1)$. For $x\in[1,2]$ and any fixed bounded interval of $y$,
```math
 H^{-2/9}\big[F_e(2Hx+H^{8/9}y)-F_1(2Hx)-G(Hx)\big]
 \longrightarrow \frac{C}{3(2x)^{2/3}}y-L_e(4x/A)^{2/9}. \tag{5}
```
This is an expansion of finitely many explicit functions, so for each fixed $r$ the convergence is uniform in $C^r$, also uniformly over all $d$ in (3). The derivative of the limit with respect to $y$ has a positive lower bound. Take a sufficiently large fixed interval for $y$ so that the limit has opposite signs at the endpoints. Setting the left side of (5) exactly equal to zero gives a unique root $y=f_H(x)$ for every $x$. Implicit differentiation gives
```math
 f_H(x)\ \longrightarrow\ c_e x^{8/9}\quad\text{in every fixed } C^r,\qquad
 c_e=\frac{3L_e}C\,2^{2/3}(4/A)^{2/9}>0 .
```
The function $f_H$ also depends on $d,e$ but is independent of the possible small correction $a$. Each actual coincidence produces an integer pair $(h,z)$ with $z=W-2h$ satisfying
```math
 \left|z/H^{8/9}-f_H(h/H)\right|=O_D(H^{-D+1-2/9}). \tag{6}
```

### An integer determinant

Choose $m\ge2$ pairs $(i,j)$ of nonnegative integers such that the $\lambda_{ij}=i+8j/9$ are pairwise distinct. Write
```math
 U=\sum_{(i,j)}\lambda_{ij},\qquad V=m(m-1)/2.
```
If the error in (6) is $o(H^{1-m})$, then for fixed $e,G$ at most $O(H^{U/V})$ distinct integers $h$ satisfy (6). We now prove this.

If an interval of $x$ of length $\delta=\eta H^{-U/V}$ contains the scaled positions of $m$ distinct integers $h_l$, choose a corresponding $z_l$ for each. Form the integer determinant
```math
 \mathscr D=\det(h_l^i z_l^j)_{l,(i,j)}.
```
After dividing each column by $`H^{\lambda_{ij}}`$, its entries are the function values $x_l^i f_H(x_l)^j$ at $x_l=h_l/H$ with errors $o(H^{1-m})$. Replacing each column in the same order by successive divided differences on the nodes $x_1,\ldots,x_l$ divides the determinant by a further factor $\prod_{u<v}(x_v-x_u)$. This follows directly from the lower triangular matrix of Newton interpolation.

Distinct nodes are separated by at least $1/H$, so the error in the divided difference of order $l-1$ is at most $O_m(H^{l-1})o(H^{1-m})=o(1)$. By the mean value theorem for divided differences and convergence of the derivatives in (5), the error-free part differs from the matrix
```math
 \left(c_e^j\binom{\lambda_{ij}}{l-1}
 x_1^{\lambda_{ij}-l+1}\right)_{l,(i,j)}
```
by $o(1)$. Factoring nonzero terms out of the rows and columns leaves a Vandermonde determinant in the binomial polynomial basis. Since the exponents are distinct, its absolute value has a positive lower bound and a finite upper bound on $1\le x_1\le2$. Hence
```math
 0<|\mathscr D|\le C_m H^U\delta^V=C_m\eta^V .
```
Choosing a sufficiently small fixed $\eta$ contradicts integrality. Each interval therefore contains at most $m-1$ values of $h$. Covering $[1,2]$ proves the claim.

### Counting the exceptions

Use all $9b$ monomials with $0\le i<b,\ 0\le j\le8$. Since $8,9$ are coprime, the $\lambda_{ij}$ are distinct. Direct summation gives
```math
 \frac UV=\frac{9b+55}{9(9b-1)}\ \longrightarrow\ \frac19 .
```
First fix a sufficiently large $b$, then take $D>9b+2$. For each $e$ there is just one case with $G=0$ and at most $H^{2/3}\log^2 H$ nearby differences of deficits. The constants in the determinant argument are uniform in these cases, so the total number of exceptions is $O_\epsilon(H^{7/9+\epsilon})$. This counts the $h$ that might admit a coincidence from another source. We need no further factor for the number of integers in the window. Summing over successive dyadic intervals gives (1).

The wider window can also be checked directly. With the $21$ monomials satisfying $i+j\le5$ we have $U/V=17/54$. Taking logarithms amplifies the correction $|a|/P(h)\le h^{-21}$ by at most $O(H^{2/3})$. Multiplying by $H^{-2/9}$ in (5) then gives error $O(H^{-21+4/9})=o(H^{-20})$ in (6). Thus the number of exceptions is $O(H^{2/3+17/54}\log^2 H)$, the bound stated at the beginning.

## 4. Proportion for which both candidates are minimum sums

Take $a=5$. Section 1 gives the two candidates $k=2h,2h-2$. Their respective targets $M=\binom k2-h$ satisfy
```math
 2M=k^2-2k-L,\qquad L=0,2.
```
Since the vector of $k$ ones already satisfies $\Phi(x)\ge M$, the condition $g(M)=k$ is equivalent to $M>F(k^-)$. By the [error bound of 3 for simple vectors](../../01-minimum-sum/minimum-sum-formula.md),
```math
 2F(k^-)=k^2-k\min\left(3,\min_{e=2,3,5,6,7}
 \left(\sqrt e+2\{k\sqrt e\}/\sqrt e\right)\right)+O(1).
```
Thus except within $O(1/k)$ of the critical values, the condition for $g(M)=k$ is
```math
 \{k\sqrt2\}>a_2=\sqrt2-1,\qquad
 \{k\sqrt3\}>a_3=\sqrt3-3/2 .
```
We now estimate the equidistribution error. Take $H\le h<2H$ and write $`x_e=\{2h\sqrt e\}`$. For any axis-parallel rectangle $\mathcal R$ in the unit square,
```math
 \#\{H\le h<2H:(x_2,x_3)\in\mathcal R\}
 = H\,\mathrm{area}(\mathcal R)+O(H^{3/4}\log(2H)).\tag{7}
```
Indeed, integers $m,n$ that are not both zero satisfy
```math
 \|2m\sqrt2+2n\sqrt3\|_{\mathbb R/\mathbb Z}
 \gg (|m|+|n|)^{-3}.
```
Subtract the nearest integer from the real number on the left. The product of the four expressions obtained by choosing the signs of the two radicals independently is a nonzero integer. The other three factors are each $O(|m|+|n|)$, proving the bound. Thus the geometric sum for frequency $(m,n)$ is $O(|m|^3+|n|^3)$.

Let $\delta=H^{-1/4}$. On the circle enlarge or shrink each interval of the rectangle by $\delta$ at both ends, then convolve four times with the uniform probability density on $[-\delta/4,\delta/4]$. Use the whole circle or the empty set if the interval becomes too long or too short respectively. This gives upper and lower bounds for the original indicator, changing the integral by only $O(\delta)$. In each dimension the Fourier coefficients at $m\ne0$ are
```math
 O\big(|m|^{-1}\min(1,(\delta |m|)^{-4})\big).
```
Thus the sum of absolute coefficients is $O(\log(2H))$, and the sum after weighting by $|m|^3$ is $O(\delta^{-3})$. Taking the product over the two dimensions gives a contribution of at most $O(\delta^{-3}\log(2H))$ from nonzero frequencies and a zero-frequency error $O(H\delta)$, proving (7). The critical strips of width $O(1/k)$ can also be estimated by (7), with their index counts absorbed in the same error.

Ignoring the critical strips, both candidates are minimum sums precisely when $x_e>a_e$ and $`\{x_e-2a_e\}>a_e`$, since $`\{2\sqrt e\}=2a_e`$. For $e=2$ the allowed interval is $(a_2,2a_2)$. For $e=3$ the allowed intervals are $(a_3,2a_3)$ and $(3a_3,1)$. The product of their lengths, using the total length in each coordinate, is
```math
 a_2(1-2a_3)=(\sqrt2-1)(4-2\sqrt3).
```
Sum (7) over successive dyadic intervals and use (1) to exclude further sources. This gives the counting formula in the theorem. Write $p=(1-a_2)(1-a_3)$ for the density with which either specified candidate is a minimum sum. The density for both is $\rho$, so inclusion-exclusion gives

| $\mu(P(h)+5)$ | Natural density over $h$ |
|---:|---:|
| 0 | $1-2p+\rho\approx0.322268$ |
| 1 | $2(p-\rho)\approx0.455756$ |
| 2 | $\rho\approx0.221976$ |
| At least 3, including infinitely often | $0$ |

The last row allows exceptions, including $h=60$ from the opening example. Here we fix the offset at 5 and then count occurrences. [Finding the next larger attainable count](gaps-after-triangular-partition-counts.md) also requires first excluding smaller positive offsets.

Finally, $P(h)$ is eventually strictly increasing and $\log P(h)\sim C(2h)^{1/3}$. Replacing the upper index for $P(h)+5\le Y$ by $(1+o(1))(\log Y)^3/(2C^3)$ gives the result on distinct counts stated at the beginning.
