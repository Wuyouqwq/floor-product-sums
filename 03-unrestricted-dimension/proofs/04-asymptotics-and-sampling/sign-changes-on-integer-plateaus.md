# Peaks, troughs and sign changes of higher differences in count growth on integral plateaus

Suppose $g(M)=k$ is integral. Index by the deficit $h=\binom k2-M$ and write $S_k(h)=N(M)$ for the exact optimizer count up to permutation and insertion or deletion of zeros. To study changes in successive ratios put $H_h=\log S_k(h)$, label the three terms $h-1,h,h+1$ by their middle index $h$ and compare
```math
 K_h=H_{h+1}-2H_h+H_{h-1},\qquad
 T_h=\frac{S_k(h+1)}{S_k(h)}-\frac{S_k(h)}{S_k(h-1)}.
```
The statistic $K_h$ measures the **difference of logarithms** of successive growth factors and $T_h$ the **difference of the factors**. They have the same sign. The condition $K_h>0$ means exactly that the triple is strictly log-convex. Peaks and troughs of these statistics describe changes in the growth rate and cannot by themselves locate the maximum count.

The [proof of growth rate reversal](log-concavity-and-local-convexity.md) gives a full interval of strict log-convexity and its length. We now locate the greatest rise and fall of the growth factor and explain why the peak indices of the two statistics often differ by 1.

**Main results.** Write
```math
 A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad
 u=\left(\frac{3A}{8k}\right)^{1/9},\qquad s=\frac{1}{6u^6}.
```
The two branches count integral solutions and half-integral solutions with at least one nonintegral entry respectively. Let $c$ be the point where their smooth approximations agree. It lies within $1+o(1)$ of the first index where the second branch exceeds the first in the extended sequence. We first extend $S_k$ to $0\le h\le k-2$ by the counting formula in Section 1. For an actual integral plateau retain only $0\le h\le D(k)$, where $D(k)=\binom k2-F(k^-)-1$ and $F(k^-)$ is the maximum, among vectors with $T(x)<k$, of $\Phi(x)$. Computing $K_h,T_h$ also requires both adjacent indices to lie on the plateau.

The following turning point results hold for the extended sequence for sufficiently large $k$ after omitting a fixed finite initial set of $h$. Section 4 determines which turns lie on actual integral plateaus.

- Both $K_h,T_h$ first rise, then fall, then rise again, each with one local peak followed by one local trough. Adjacent values may tie at a turn. Both peak values are $9u^{12}(1+o(1))$ and both trough values are $-\frac{256}{3A}u^{15}(1+o(1))$.
- The peak of $K_h$ precedes the point of equal counts by $\frac{20}{9A}u^{-3}(1+o(1))$, of order $k^{1/3}$. The trough follows that point by about $u^{-6}\log(1/u)$.
- Before rounding, the peak of $T_h$ lies $\frac12+o(1)$ beyond that of $K_h$ and the trough $\frac8{15}+o(1)$ earlier. Among integral plateaus containing all these turns, the rounded peak indices agree or the former exceeds the latter by 1, each with limiting proportion one half. The trough indices agree with limiting proportion $7/15$, and the former is smaller by 1 with limiting proportion $8/15$. The two rounding outcomes are asymptotically independent.
- More generally, on the extended count sequence the difference of $\log S_k$ of every fixed order $m\ge2$ changes sign exactly $2\lfloor m/2\rfloor$ times after removal of a fixed initial segment. Count sign changes after dropping zeros. Among integers $k\le B$ there are $O_m(B^{17/27})$ values of $k$ for which a difference vanishes exactly near one of these turns.

Throughout, order refers to increasing $h$. The corresponding target is $\binom{k}{2}-h$.

## 1. Smooth approximations of the two branches

Write $P(h)=B_{1,0}(2h)$ for the triangular-number partition count and $P_k(h)$ for the integral count after imposing the numerator sum limit $k$. Let $L=2h-k$ and write $`J(L)=B_{4,\,2L\bmod4}(4L)`$ for the half-integral branch with a nonintegral entry, taking zero for $L<-1$. By the [two-branch formula for integral plateaus](../../03-growth-and-records/adjacent-ratios-and-records.md) and the [definition of the correction](../02-counts-on-a-plateau/two-step-differences.md) we have
```math
 S_k(h)=P_k(h)+J(2h-k)=P(h)+Q(2h-k),\qquad 0\le h\le k-2.
```
Indeed, once the multiplicities $n_a$ for all $a\ge3$ are fixed, $h$ determines the multiplicity of 2. The required numerator sum exceeds $k$ precisely when $\sum a(a-2)n_a<L$, which automatically implies $\sum\binom a2 n_a\le h$. Thus we subtract exactly $J(L)-Q(L)$. Outside the actual plateau the preceding formula simply defines the sequence.

**The correction itself.** Put $t=(A/(8L))^{1/9}$ and define
```math
 \lambda_m=\left(\frac2A\right)^{m-1}
   \prod_{j=1}^{m-1}(j-1/3),\qquad m\ge1.
```
For fixed positive integers $m,d$ let $\Delta$ denote the unit forward difference in the index. Then
```math
 \begin{aligned}
 \Delta^m\log Q(L)&\sim(-1)^{m-1}4^m\lambda_m t^{9m-3},\\[0pt]
 \Delta^m\left(\frac{Q(L+d)}{Q(L)}\right)
   &\sim (-1)^m d\,4^{m+1}\lambda_{m+1} t^{9m+6}.
 \end{aligned} \tag{1}
```
In particular, $Q$ is eventually strictly log-concave, and $Q(L+2)/Q(L)$ is eventually strictly decreasing, strictly convex and strictly log-convex.

To see this, write $C=3(A/2)^{2/3}$. The subtracted term $J(L)-Q(L)$ is at most $\exp(CL^{1/3})$. Indeed, replacing parts $a(a-2)$ by $(a-2)^2$ leaves a sum at most $L$, so the square-partition bound for the integral branch cited above applies. Meanwhile $\log J(L)\sim C(4L)^{1/3}$. Thus $Q$ inherits the arbitrary-order logarithmic expansion of $J$ with only an exponentially small additional error.

Below $f_d(W)$ denotes the finite sum from Part II, (1) of the [arbitrary-order expansion of lattice counts](lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) with sufficiently many terms. Its coefficients are residue-independent, so we may difference directly across the two parities of $J$. For fixed $j\ge1$,
```math
 f_d^{(j)}(W)=(-1)^{j-1}\lambda_j
 (A/(2W))^{(9j-3)/9}\bigl(1+O(W^{-1/9})\bigr).
 \tag{2}
```
Differentiating the finite sum and using the integral representation of differences gives the first line of (1). For the second, first write the log ratio as $f_4(4L+4d)-f_4(4L)$, exponentiate and differentiate $m$ times. The term with just one derivative factor gives the leading term. Terms with two or more factors are smaller by at least a factor of order $O(t^6)$. The difference of order $m$ of the log ratio itself has the same leading term, proving log-convexity as well.

**Crossover region.** Let $I_k=[3k/5,3k/4]$ and use the real variable $x$. Define
```math
 F(x)=f_1(2x),\quad G(x)=f_4(8x-4k),\quad
 D=G-F,\quad g=D',\quad p=\frac{e^D}{1+e^D},\qquad
 H=F+\log(1+e^D).
```
For the highest order $m\ge3$ under study, retain terms in both expansions at least through $t^{9(m+8)}$. Throughout $I_k$ and a neighborhood of fixed width, $H_h=H(h)+O_m(k^{-m-8})$. Differentiate only finite sums. The truncation of the integral branch and the subtraction in the correction both have exponentially small relative effect here.

Throughout the interval $g\asymp u^6$. At its endpoints $D$ is respectively a negative and a positive constant multiple of $k^{1/3}$. Thus define $c$ as the unique real solution of $D(c)=0$. When $|D|=O(\log k)$,
```math
 x=\frac{2k}3+O(k^{8/9}),\qquad
 \begin{cases}
 F^{(j)}(x)=(-1)^{j-1}2^j\lambda_j u^{9j-3}(1+O_j(u)),\\[0pt]
 G^{(j)}(x)=(-1)^{j-1}8^j\lambda_j u^{9j-3}(1+O_j(u)).
 \end{cases} \tag{3}
```
In particular $g=6u^6(1+O(u))$. By the mean value theorem,
```math
 x=c+s\bigl(D(x)+O(u|D(x)|)\bigr).
 \tag{4}
```
The log ratio of the actual branches differs from $D$ by less than any error required here. Thus the first crossover in the extended interval lies within $1+o(1)$ of $c$.

To the left of $I_k$, for sufficiently large $h$ the half-integral branch is only $\exp(-\Omega(h^{1/3}))$ times the dominant branch. The same holds for the integral branch on the right. This follows by comparing the two leading terms in $W^{1/3}$. Thus outside $I_k$ it suffices to use (2) for the dominant branch. Fixed-order log differences have sign $(-1)^{m-1}$. Near the endpoints of $I_k$ simply extend the comparison by a fixed number of steps on each side.

## 2. Sign changes of differences of every order

Use the centered difference
```math
 \nabla^m H(x)=\sum_{j=0}^m(-1)^{m-j}\binom mj H(x+j-m/2).
```
On the original sequence the centers lie in $\mathbb Z+m/2$. Define
```math
 \Phi_1(p)=p,\qquad \Phi_{m+1}(p)=p(1-p)\Phi_m'(p).
```
We have $\Phi_2=p(1-p)$ and $\Phi_3=p(1-p)(1-2p)$. For $m\ge2$ the polynomial $\Phi_m$ has precisely $m-2$ simple roots in $(0,1)$. Together with 0 and 1 these are all its $m$ roots, by induction on degree using Rolle's theorem.

**Location of every turn.** Fix $m\ge2$ and put
```math
 l_m=\frac{\lambda_m}{3^m},\qquad
 r_m=\frac{(3/4)^m}{\lambda_m}.
```
For sufficiently large $k$ the following table lists all zeros of the real function $\nabla^m H$ in $I_k$. Each is simple.

| Source | Real location |
|---|---|
| Left end, only for even $m$ | $c+s\big((3m-3)\log u+\log l_m+o(1)\big)$ |
| Each $\Phi_m(\rho)=0$ with $0<\rho<1$ | $c+s\big(\log(\rho/(1-\rho))+o(1)\big)$ |
| Right end, every order | $c+s\big(-(3m-3)\log u+\log r_m+o(1)\big)$ |

**Proof.** Put $q=p(1-p)$. On $I_k$,
```math
 \nabla^m H=(1-p)F^{(m)}+pG^{(m)}+g^m\Phi_m(p)
 +O_m(q u^{6m+3}+u^{9m+6}).\tag{5}
```
The same formula holds for $(\nabla^m H)'$ on the left upon replacing $m$ by $m+1$ on the right.

First compute ordinary derivatives. In repeated differentiation of $\log(1+e^D)$ the term with a single derivative of $D$ is $pD^{(m)}$. Terms with $j\ge2$ derivative factors have coefficient $\Phi_j(p)=O_j(q)$ and total derivative order $m$, so their size is at most $O_m(q u^{9m-3j})$. The case $j=m$ gives the third term of (5). Now use
```math
 \nabla^m H(x)=\int_{[-1/2,1/2]^m}H^{(m)}(x+y_1+\cdots+y_m)\,dy .
```
Over any interval of fixed length the relative change in $q$ is $O_m(u^6)$. Thus the next ordinary derivative controls the difference between the integral average and the central value. Applying the same averaging formula to $H'$ gives the derivative version.

When $p$ stays in a compact subinterval of $(0,1)$, the leading term is $g^m\Phi_m(p)$. Near each interior root the leading term in the derivative version stays nonzero since $\Phi_{m+1}(\rho)\ne0$, giving exactly one crossing.

At the two ends,
```math
 \Phi_m(p)=p+O_m(p^2)\quad(p\to0),\qquad
 \Phi_m(p)=(-1)^m(1-p)+O_m((1-p)^2)\quad(p\to1).
```
The first two terms have the same sign and their sum has magnitude of order $u^{9m-3}$. Cancellation with the third requires $q\asymp u^{3m-3}$, where (3) applies. At the left end cancellation is possible only for even orders and requires $e^D\sim l_m u^{3m-3}$. At the right it occurs for every order and requires $e^D\sim r_m u^{-(3m-3)}$. Multiplying the respective equivalents by $1/2$ and 2 gives opposite signs on either side. Throughout each window the third term in the derivative version has fixed sign and order $u^{9m+3}$, dominating the single-branch derivatives of order $u^{9m+6}$. Thus each such window contains precisely one zero. Equation (4) gives the locations in the table.

**Returning from real zeros to the original sequence.** The absolute slopes have order $u^{6m+6}$ at interior roots and $u^{9m+3}$ at outer roots. These lower bounds hold within a sufficiently small fixed multiple of $s$ on each side of every zero. At lattice points farther than $k^{-2}$ from every real zero, (5) and the monotonicity above ensure that the $O_m(k^{-m-8})$ error in the original sequence cannot affect the sign. Each zero leaves at most one undecided point with opposite signs on either side. Dropping zeros still gives exactly one sign change there, for a total of
```math
 (m-2)+1+\mathbf 1_{2\mid m}=2\lfloor m/2\rfloor .
```

## 3. Refined estimates for the peak and trough

Denote the two real zeros of the second difference by $a<b$ and those of the third by $z<d$. The points $a,b$ bound the log-convex interval. The points $z,d$ determine the peak and trough of $K_h$ since
```math
 K_{h+1}-K_h=\nabla^3 H(h+1/2)+O(k^{-11}).
```
From now on retain the expansion at least through $t^{108}$. The third difference is first positive, then negative, then positive. By the preceding section,
```math
 \begin{aligned}
 a&=c+s\left(3\log u+\log\frac4{27A}+o(1)\right),\\[0pt]
 b&=c+s\left(-3\log u+\log\frac{27A}{64}+o(1)\right),\\[0pt]
 d&=c+s\left(-6\log u+\log\frac{243A^2}{2560}+o(1)\right).
 \end{aligned}\tag{6}
```
The successive growth factor first falls to a local minimum near $a$, rises to a local maximum near $b$, then falls again. The respective factors are $1+2u^6(1+o(1))$ and $1+8u^6(1+o(1))$. The distance from $a$ to $b$ recovers the earlier formula for the length of the log-convex interval. The distance from $b$ to $d$ shows that the steepest deceleration occurs about half a log-convex interval after deceleration begins.

### Why the second class still accounts for less than half at peak acceleration

The interior root for order three corresponds to $p=1/2$. Since $\Phi_3(1/2)=0$ we need the next term in the mixed derivative. Write $K(x)=\nabla^2 H(x)$ and $L(x)=\nabla^3 H(x)$. At $x=c$ we have
```math
 g=6u^6(1+O(u)),\qquad g'=-\frac{80}{A}u^{15}(1+O(u)).
```
Also
```math
 H'''=(1-p)F'''+pG'''+3qgg'+q(1-2p)g^3.
```
Integral averaging gives $L(c)-H'''(c)=O(u^{24})$. For $x-c=o(s)$ we have $L'(x)\sim-162u^{24}$ since $\Phi_4(1/2)=-1/8$. Hence
```math
 L(c)\sim-\frac{360}{A}u^{21},\qquad
 \boxed{z=c-\frac{20}{9A}u^{-3}(1+o(1)).}\tag{7}
```
At the integer lattice point nearest this peak the share of the second class is
```math
 \frac12-\frac{10}{3A}u^3+o(u^3).
```
The difference in proportions tends to zero, yet the distance between the locations tends to infinity.

The leading peak value is $9u^{12}$. With $h_c$ the nearest integer to $c$ and $h_z$ the actual peak index we can even measure the small difference in height between these two points
```math
 \boxed{K_{h_z}-K_{h_c}\sim\frac{400}{A^2}u^{18}.}\tag{8}
```
Indeed $K'(c)\sim-360u^{21}/A$, and $K''(x)\sim-162u^{24}$ holds uniformly between these two points. Substitute (7) into a second-order Taylor expansion. Rounding $h_z$ and $h_c$ moves each position by only $O(1)$.

Near the trough $d$ we have $1-p\sim u^6/r_3$, where $r_3=243A^2/2560$. The mixed term in the second difference is only $O(u^{18})$, so the trough value is
```math
 -\frac{256}{3A}u^{15}(1+o(1)).
```

### Differences of consecutive growth factors

Set $R(x)=\exp(H(x+1/2)-H(x-1/2))$. Up to the small error from the arbitrary-order expansion, $T_{h+1}-T_h$ in the original sequence equals the expression below at $x=h+1/2$ times the positive factor $R(x)$
```math
 U(x)=\frac{\nabla^2 R(x)}{R(x)}
     =e^{K(x+1/2)}+e^{-K(x-1/2)}-2.
```
Let $K_\pm=K(x\pm1/2)$. Then
```math
 U=L+\tfrac12(K_+^2+K_-^2)+O(|K_+|^3+|K_-|^3). \tag{9}
```

Again there are exactly two turns. By (5), $K=O(u^{15}+qu^{12})$ and $K'=O(u^{24}+qu^{18})$. Thus $U-L=O(u^{30}+q^2u^{24})$, smaller than the scale $u^{24}+qu^{18}$ governing the third-order sign by a factor $O(u^6)$. Differentiating (9) in the two small windows near $z,d$ bounds the derivative of the correction by $O((u^{15}+qu^{12})(u^{24}+qu^{18}))$, smaller than the respective leading slopes. Outside $I_k$ use the single-branch estimates again. The leading third-order term has order $h^{-8/3}$ while the squared second difference is only $O(h^{-10/3})$.

Denote the two real roots of $U$ by $\widetilde z,\widetilde d$. At $z$ we have $U(z)\sim81u^{24}$ and $U'(z)\sim-162u^{24}$. At $d$,
```math
 U(d)\sim \left(\frac{256}{3A}\right)^2u^{30},
 \qquad U'(d)\sim\frac{6^4}{r_3}u^{30}.
```
The latter slope follows from $\Phi_4(p)\sim1-p$ and the derivative version of (5). These slope equivalents hold uniformly within a fixed number of steps of each root. Thus
```math
 \boxed{\widetilde z=z+\frac12+o(1),\qquad
        \widetilde d=d-\frac8{15}+o(1).}\tag{10}
```
The shifts have opposite signs. The leading peak and trough values of $T_h$ agree with those of $K_h$ because
$T_h=e^{H_h-H_{h-1}}(e^{K_h}-1)$.

## 4. Rounding the locations and restricting to actual plateaus

An $o(1)$ inside parentheses in a real-root formula may exceed one lattice step after multiplication by $s$. We therefore always round the **actual real roots defined by the finite sums**. This convention applies to $a,b,c,z,d$ in the preceding section. Using a longer expansion changes them by less than any prescribed power provided the original truncation order is sufficiently high.

### Smooth dependence of the real roots on $k$

Temporarily regard $k$ as a positive real variable and put $y=x/k$ and $w=u^3\log u$. The finite sums above give
```math
 u^3 D(x)=\mathcal D(y,u,w)
```
as a real analytic function of three variables near $(2/3,0,0)$. The factor $u^3$ cancels the leading negative power, and $\log u$ occurs only together with $u^3$. The function $\mathcal D(y,0,0)$ has a simple zero at $y=2/3$ with positive derivative. Also $\mathcal D_u(2/3,0,0)<0$ since $L_4>0$ and $L_1=0$. Thus we may write the real center as
```math
 c=k\,Y_c(u,w)=\frac{2k}3+\tau k^{8/9}+O(k^{7/9}),\qquad \tau>0. \tag{11}
```

**The other real roots likewise have the form $kY(u,w)$ with $Y$ analytic at zero and the same first three displayed terms in (11).** We explain why derivatives with respect to $k$ can be controlled. Following the table in Section 2 take $\gamma=0$ at an interior root, and $\gamma=3m-3$ and $-(3m-3)$ at the left and right ends respectively. First put
```math
 D(x)=\gamma\log u+\beta,\qquad
 \mathcal D(y,u,w)=\gamma w+u^3\beta .
```
By the implicit function theorem $y$ is analytic in $u,w,\beta$, with $\beta$ near the respective constants in the table. Then $p$ equals $u^\gamma e^\beta/(1+u^\gamma e^\beta)$. For $\gamma<0$ first divide numerator and denominator by $u^\gamma$. Under any fixed bounded shift $x+\xi$, the change in $D$ is $u^6$ times an analytic function. Indeed, incrementing $y$ by $\xi/k=O(u^9)$ and taking a difference yields a result divisible by $u^9$. Along $w=u^3\log u$ these analytic representations recover the original expressions.

In the integral representation of the centered difference, each $F^{(j)},G^{(j)}$ is $u^{9j-3}$ times an analytic function. In the endpoint windows $q$ contains an additional factor $u^{3m-3}$. Thus $\nabla^m H$ can be divided by $u^{6m}$ at interior roots and by $u^{9m-3}$ at the endpoints with an analytic quotient. The bounded integration variables admit a common small neighborhood of analyticity. At the origin the quotient as a function of $\beta$ has a simple root, exactly the leading-term check of Section 2. Another application of the implicit function theorem proves the claim. The correction terms of (9) also have sufficiently high powers at both locations, giving the same result for $\widetilde z,\widetilde d$.

These representations allow termwise differentiation with respect to $k$. In particular, for any such real location $`b_*(k)`$,
```math
 b_*''(k)\sim-\frac{8\tau}{81}k^{-10/9}. \tag{12}
```

### Frequency of exact ties between adjacent terms

For $B\le k\le2B$, equality at a point of the original sequence requires the corresponding real root to be within $O(B^{-2})$ of the integer or half-integer lattice. Divide the interval into pieces of length at most $\varepsilon B^{10/27}$. Each piece contains at most two such integers $k$.

Otherwise take three corresponding lattice points $(k,h)$, translating the half-integer lattice uniformly by half a unit first. By (12) the triangle has area at most a constant times
```math
 B^{-10/9}(\varepsilon B^{10/27})^3+B^{-2}\varepsilon B^{10/27}.
```
Fix $\varepsilon$ sufficiently small and then take $B$ sufficiently large. The area is below $1/2$, forcing the three integer points to be collinear. But by the lower bound on the second derivative the middle curve value differs vertically from the chord joining the other two curve values by at least a constant times $B^{-10/9}$, exceeding the total error at all three points. This contradiction gives $O_m(B^{17/27})$ after subdivision and dyadic summation. The argument also covers exact equality of the branch counts and adjacent ties at either peak or trough.

### Joint equidistribution of the fractional parts of five real locations

Consider the vector
```math
 (a,b,c,z,d,\ k\sqrt2,k\sqrt3,k\sqrt5,k\sqrt6,k\sqrt7)\pmod1 . \tag{13}
```
As $k$ runs through positive integers this vector is equidistributed in the ten-dimensional unit cube.

By Weyl's criterion consider any nonzero integer linear combination. If the last five coefficients are not all zero, the linear coefficient is irrational by rational linear independence of 1 and the squarefree radicals. The derivative of the remainder tends to zero. Partial summation with the geometric sum of the linear part gives an exponential sum of $o(B)$.

Suppose now that only the first five coefficients, denoted $n_a,n_b,n_c,n_z,n_d$, may be nonzero. If their sum is nonzero, removing the rational linear term leaves a nonzero leading term of order $k^{8/9}$ by (11). If the sum vanishes, inspect the terms multiplying $s$ in (6).

- For $n_a-n_b-2n_d\ne0$ the leading term is a nonzero constant times $k^{2/3}\log k$.
- For $n_a=n_b+2n_d$ the constant terms combine to
```math
 n_b\log(l_2r_2)+n_d\log(l_2^2 r_3)
 =-n_b\log16-n_d\log480.
```
By prime factorization this gives a nonzero leading term of order $k^{2/3}$ unless $n_b=n_d=0$.
- Finally only a nonzero multiple of $z-c$ remains. Equation (7) gives a nonzero leading term of order $k^{1/3}$.

The analytic representations above allow termwise differentiation of the remainder in each case. Fix the rational linear term modulo 1 by fixing $k\bmod3$. The remaining phase has leading term $C_0 k^\theta(\log k)^j$ with $C_0\ne0$, $0<\theta<1$ and $j=0$ or 1. On $[B,2B]$ the phase derivative is eventually monotone with magnitude of order $B^{\theta-1}(\log B)^j$. Replacing the step-3 exponential sum by an integral costs $O(1+B^\theta(\log B)^j)$, and one integration by parts bounds the integral by $O(B^{1-\theta}(\log B)^{-j})$. Both are $o(B)$, as required.

### Restricting the extended sequence to actual plateaus

Retain only central indices $1\le h\le D(k)-1$. By the [error distribution for the minimum sum](../../../01-bounds/error-distribution.md),
```math
 \frac{D(k)}k=
 \min_{j=2,3,5,6,7}\left(\frac{\sqrt j-1}{2}+\frac{\{k\sqrt j\}}{\sqrt j}\right)
 +O(k^{-1}).
```
Every turning point divided by $k$ tends to $2/3$. Thus the set of integers $k$ whose plateaus contain all the turns differs by a set of density zero from the set where the minimum on the right exceeds $2/3$. The former set has density
```math
 \prod_{j=2,3,5,6,7}
 \left[1+\frac j2-\frac76\sqrt j\right]_0^1
 =0.14954018\ldots ,
```
Here brackets denote truncation to $[0,1]$. The limiting proportion of about $`14.95\%`$ **weights integral plateaus equally**, counting each plateau once regardless of length. By (13), even on sampling only plateaus covering every turn the first five fractional parts remain asymptotically independent uniforms.

Apart from a density-zero exception, there are $\lfloor b\rfloor-\lfloor a\rfloor$ strictly log-convex central indices. Subtracting the real length $b-a$ from this integer gives a limiting distribution equal to the difference of two independent uniforms, with density $(1-|x|)_+$. The peak and trough of $K_h$ are the nearest integers to $z,d$ respectively. For $T_h$ take the nearest integers to $\widetilde z,\widetilde d$. Equation (10) and joint equidistribution give

| Compared with the position for $K_h$ | Index for $T_h$ smaller by 1 | Same index | Index for $T_h$ larger by 1 |
|---|---:|---:|---:|
| Peak | 0 | $1/2$ | $1/2$ |
| Trough | $8/15$ | $7/15$ | 0 |

The table compares values of $h$. A peak index larger by 1 means a target smaller by 1. The $o(1)$ shifts in (10) can only affect integers $k$ whose fractional parts lie arbitrarily close to a rounding boundary. Their proportion tends to zero. The two rows are asymptotically independent of each other and of the rounding error in the number of log-convex indices.
