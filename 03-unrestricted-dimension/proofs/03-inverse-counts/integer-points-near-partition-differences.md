# Integer points near differences of partition counts

This is the analytic part of [the theorem on finite repetitions](almost-all-finite-repetitions.md). Its purpose is to save a power in counting solutions of
```math
P(h)-P(h')=Q(l)-Q(l').
```
Here $P$ counts triangular partitions and $Q$ is the [correction on integer plateaus](counts-that-occur-twice.md). If both differences of indices are small, each can have roughly $H^{2/3}$ possible values at scale $H$. Even a constant bound for each pair of differences would give $H^{4/3}$, too large to distinguish the exceptional coincidences from the order $H$ pairs produced by $Q(0)=Q(2)$. We fix just **one** difference. The exponent we need for the remaining three integers is strictly less than $1/3$.

## 1. The estimates we will prove

Use the common integer argument $W$ for the seven types of column. For type 1 use $W=2h$ and the count $P(h)$, for type 4 use $W=4l$ and $Q(l)$, and otherwise use $W=2dh-j(d-j)$ and $B_{d,j}(W)$. We work only at large arguments where the counts are positive. By the [expansion to arbitrary fixed order](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) and the [exponentially small subtraction for Q](counts-that-occur-twice.md), the logarithms admit smooth approximations
```math
F_i(W)=CW^{1/3}-\lambda_i W^{2/9}+O(W^{1/9}),\qquad
C=3(A/2)^{2/3},\quad A=\sqrt\pi\,\zeta(3/2)/2,\quad
\lambda_i=L_i(2/A)^{2/9}.
```
We take a finite truncation of the explicit series. Its error on admissible integers is $O_D(W^{-D})$ for any preassigned fixed $D$, by taking enough terms. All derivatives below concern the explicit functions only. They are finite sums of powers, logarithms and constants. The $\lambda_i$ are distinct by [Part II, Section 2 of the column comparison](sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts).

Fix $K\ge1$ and use $H$ large, $S=H^{2/3}$ and $s=H^{-1/9}$. Define
```math
g_0(t)=\log(1-e^{-t}),\qquad
F_i^{[u]}(n)=
\begin{cases}
F_i(n)+g_0(F_i(n)-F_i(n-u)) & u>0,\\[0pt]
F_i(n) & u=0.
\end{cases} \tag{1}
```
Thus a positive shift means the logarithm of a difference. The symbol 0 means a single term. Put $H\le n\le2H$ and $H/2\le m\le4H$. All indices and shifts counted below are integers. Every shift lies between 0 and $KS\log H$.

**Proposition.** There are constants $B>1000$ and $\eta>0$, depending only on $K$ and the seven expansions, for which the following estimates hold. They apply to sufficiently long fixed truncations.

**Fixed shifts.** For distinct $i,j$ and **fixed** shifts $u,v$, there are $O(H^\gamma)$ pairs $(n,m)$ satisfying the comparison below, with $\gamma=505/4041\lt1/6$.
```math
\left|F_i^{[u]}(n)-F_j^{[v]}(m)\right|\le H^{-900}. \tag{2}
```

**One variable shift.** For $(i,j)=(1,4)$ or $(4,1)$, fix $u$, allowing $u=0$. The number of triples $(n,v,m)$ with **variable** $v\ge1$ satisfying
```math
\left|F_i^{[u]}(n)-F_j^{[v]}(m)\right|\le H^{-B} \tag{3}
```
is $O(H^{1/3-\eta})$.

All estimates are uniform in the fixed shifts. We may drop all residue restrictions, since we count integer points close to smooth graphs. Section 8 explains the order of the choices of constants.

## 2. The common limiting curve and fixed shifts

Set $\alpha(x)=C/(3x^{2/3})$. On compact positive $x$ intervals, for $1\le u\le KS\log H$,
```math
F_i(Hx)-F_i(Hx-u)=\frac uS\big(\alpha(x)+O(s)\big). \tag{4}
```
This follows by integrating $F_i'$ and holds in every fixed $C^r$ norm in $x$, since $u/H=O(H^{-1/3}\log H)$. The logarithmic correction is $O(\log H)$ with all positive-order $x$ derivatives bounded. Indeed $t^r g_0^{(r)}(t)$ is bounded for $r\ge1$.

In (2) or (3) the leading terms first give $m/n\to1$, then $m-n=O(H^{8/9})$. Set $`x=n/H,\ z=m-n,\ y=z/H^{8/9}`$. On bounded $y$ intervals,
```math
H^{-2/9}\big(F_j^{[v]}(Hx+H^{8/9}y)-F_i^{[u]}(Hx)\big)
=\alpha(x)y-(\lambda_j-\lambda_i)x^{2/9}+O(s).
```
For fixed shifts the estimate holds in every fixed $C^r$ norm in $(x,y)$. It still holds with derivatives in $t$ when we let $v$ run through either of the following real intervals,
```math
\begin{array}{lll}
v=Et,&1\le t\le2,&1\le E\le S,\\[0pt]
v=S(p+t),&0\le t\le1,&1\le p\le K\log H.
\end{array} \tag{5}
```
Use powers of two for $E$ and integers for $p$. Overlaps cost nothing. These bounds follow by differentiating the integral in (4). In the second row any fixed powers of $\log H$ arising from differentiation are absorbed by $H^{-2/9}$ in the scaled equation. In the first row the factor $E/S$ cancels in derivatives of the logarithm. The intervals can be enlarged slightly.

The derivative in $y$ is bounded away from zero. Hence the equation with zero error defines a unique smooth graph on this range,
```math
y=Z_H(x,t)=c x^{8/9}+O_{C^r}(s),\qquad
c=3(\lambda_j-\lambda_i)/C\ne0. \tag{6}
```
Here and below the variables absent in a fixed-shift comparison are omitted. The error in $y$ made by using (2) is $O(H^{-900-2/9})$, and an error $H^{-B}$ in (3) moves $m$ by $O(S H^{-B})$.

For (2) apply the [fixed-difference determinant argument](counts-that-occur-twice.md) to the integer points $(n,z)$ with the 450 monomials $n^i z^j$ for $`0\le i\lt50,\ 0\le j\le8`$. The limiting functions are nonzero multiples of $x^{i+8j/9}$ with distinct exponents. Their derivative determinant never vanishes, and normalized nodes are separated by at least $1/H$. The error is $o(H^{-449})$, enough for all the divided differences. The ratio of the sum of the weights $i+8j/9$ to $\binom{450}{2}$ is $505/4041$. There is at most one $m$ for each $n$ by the derivative bound. This proves (2).

## 3. Covering points close to a graph by algebraic curves

We give the details because our integer points are only close to the smooth graph. A theorem for rational points lying exactly on it would not suffice.

We use the real field with exponentiation, which is o-minimal. The external inputs are the discussion of Wilkie's theorem on [page 595 of Pila and Wilkie, The rational points of a definable set](https://www.math.ens.psl.eu/~chatzidakis/papiers/o-min-21/Pila-WIlkie.pdf#page=5) and their [uniform parametrization, Corollary 5.2](https://www.math.ens.psl.eu/~chatzidakis/papiers/o-min-21/Pila-WIlkie.pdf#page=19). In particular a fixed definable family of bounded sets of dimension at most $k$ in a fixed box is covered, after rescaling, by a uniformly bounded number of maps of at most $k$ variables with bounded derivatives through any prescribed fixed order. Sets in a definable family on a line have uniformly bounded numbers of components. All functions used here are built from real field operations, real powers on positive arguments, exponentials, logarithms and unique implicit roots. Order bounds and real quantifiers also give definable sets. All real parameters, including polynomial coefficients, can vary. No discrete partition function enters these families.

### 3.1. A derivative estimate

Suppose a family of functions on a fixed compact interval has the property that every sequence as $H\to\infty$ has a subsequence converging in all fixed $C^r$ norms to an analytic function, extending across the interval, which satisfies no polynomial relation with its argument. For fixed degree $D$ let $P$ run over polynomials of degree at most $D$ with maximum absolute coefficient 1. There exist $J\ge1$ and $c_0>0$ such that $R(t)=P(t,f(t))$ satisfies
```math
\max_{0\le j\le J}|R^{(j)}(t)|\ge c_0 . \tag{7}
```
Otherwise a sequence of points, functions and normalized coefficients would give an analytic limit with all derivatives zero at one point, hence a polynomial relation. Derivatives through $J+1$ are also uniformly bounded.

Consequently the set $`|R|\le\delta`$ is covered by $O_D(1)$ intervals of length $O_D(\delta^{1/J})$. Split into a bounded number of short intervals, each with some fixed derivative of order $j\le J$ bounded away from zero, using the next derivative bound. If $j=0$ the set is empty for small $\delta$. Otherwise $j+1$ points separated by $L\delta^{1/j}$ would contradict the mean value theorem for divided differences for sufficiently large $L$. A maximal separated set gives the covering. In particular each connected component has this same length bound. The argument also works for any compact family of analytic limits with no polynomial relation.

### 3.2. The determinant estimate

For $N$ fixed monomials on integer points, divide the coordinates by their box widths after any integer translation. Let the product of the column scale factors be $\le H^U$ times a constant. Suppose the normalized points lie within $O(H^{-A_0})$ of a parametrized set of dimension $k=1$ or 2 as above. On a parameter cube of side $\Delta$ the determinant of any $N$ rows has absolute value at most
```math
O\left(H^U\big(\Delta^{V_k(N)}+H^{-A_0}\big)\right).
```
Here $V_k(N)$ is the sum of the $N$ smallest total degrees of distinct monomials in $k$ variables. Indeed Taylor-expand the normalized rows at a common parameter point. Two terms using the same multi-index are proportional, so only distinct multi-indices contribute. Expanding through order $V_k(N)$ more than suffices. Changing the entries by $O(H^{-A_0})$ costs the second term by multilinearity. In particular $V_1(N)=\binom N2$ and $V_2(N)\gg N^{3/2}$. If the bound is below 1 the integer determinant vanishes. The columns on the whole cube then satisfy a nonzero rational linear relation, also when there are fewer than $N$ points.

### 3.3. Two applications of the determinant

Use real coordinates $(n,b,m)$ in a box of side $O(H)$, with $x=n/H$. At each $x$ suppose the smooth graph has the form
```math
b=\beta(x)+E(x)t,\qquad m=\gamma_0(x)+V(x) f_H(x,t) . \tag{8}
```
The interval for $t$ is fixed and compact. Assume that the functions are definable in fixed families, that the centers and both positive scales and their reciprocals where applicable are bounded by fixed powers of $H$, and that the functions $f_H(x,\cdot)$ in (8) satisfy the limit hypothesis in Section 3.1 uniformly as $x$ and the other parameters vary. In particular the normalized vertical derivative is bounded. Assume the integer triples have exactly these $n,b$, with the last coordinate accurate to any required fixed power $H^{-A_0}$. Only one sufficiently large fixed exponent will be used.

**Covering claim.** Given any $\xi>0$, these triples are covered by $O_\xi(H^\xi)$ intersections of two coprime polynomials in three variables of bounded degree. In particular, each intersection satisfies a nonzero polynomial relation of bounded degree in each chosen pair of coordinates. The same holds after any invertible integer linear change of coordinates with fixed coefficients.

To prove it, take all monomials up to degree $D$ in three variables. Then $`N\asymp D^3,\ U\le DN`$ under a common $O(H)$ rescaling. Use Section 3.2 with $k=2$ and $\Delta=H^{-\xi/10}$. For $D$ sufficiently large depending on $\xi$ the determinant vanishes, since $V_2(N)/(DN)\to\infty$. Uniform parametrization yields $O(H^{\xi/5})$ such parameter squares. Factor the resulting polynomials over the rationals. Consider one irreducible factor $P$.

For real $n=Hx$ with $P(n,\cdot,\cdot)$ nonzero, substitute the affine coordinates in (8), treating the final normalized coordinate as an independent variable. Normalize the resulting polynomial in $(t,y)$ by its maximum coefficient. This gives $P_x(t,y)$ with coefficient norm 1. At a point of $P=0$ close to the graph, $`|P_x(t,f_H(x,t))|`$ is smaller than any required fixed $H^{-A_1}$ by choosing the original accuracy large enough. This follows from bounded normalized coefficients and at most a fixed power loss from $1/V(x)$. The normalization depends on $x$ but is constant in $t$.

Consider the endpoints of the connected components of the closed set
```math
\{t:|P_x(t,f_H(x,t))|\le H^{-A_1}\}.
```
The endpoints, including singleton components, form a definable family with finite fibers over $x$. Include also the entire graph over each real $x$ with $P(Hx,\cdot,\cdot)$ identically zero. There are at most $D$ such values by considering one nonzero polynomial coefficient in $Hx$. The union of these sections and the points on (8) over the component endpoints therefore has dimension at most one. By (7), moving to an endpoint costs $O(H^{-A_1/J})$ in $t$, hence as little as any preassigned power of $H^{-1}$ in the original coordinates. This is why approximate coincidences admit a second determinant argument.

Use all monomials of degree at most $L$ not divisible by the leading monomial of $P$ in a graded order. Now $N=\binom{L+3}3-\binom{L-\deg P+3}3\gg L^2$ and $U\le LN$. Take $L$ sufficiently large and use $`k=1,\ \Delta=H^{-\xi/10}`$. The determinant vanishes again. The second rational polynomial cannot be a multiple of $P$ by its monomials. The two are therefore coprime. Eliminating a coordinate by the resultant gives the asserted bounded-degree relation. If a polynomial already omits that coordinate use it directly.

### 3.4. Integer points on a plane curve

We record two consequences of the same determinant. In a box of side $U_0\ge2$, a real irreducible plane curve of fixed degree $r$ contains $O_{r,\epsilon}(U_0^{1/r+\epsilon})$ integer points, uniformly in its coefficients. Translate the box by integers. Use the monomials of degree at most $L$ not divisible by the leading monomial of the equation. Their number is $rL+O_r(1)$ and their total degree is $rL^2/2+O_r(L)$. Applying Section 3.2 to the exact parametrized curve with $k=1$ gives the exponent $1/r+\epsilon$ for sufficiently large $L$. Each new polynomial has only boundedly many common points with the curve, by elimination or Bézout's theorem.

For an irreducible conic in $(b,n)$ containing $n^2$, suppose $b$ ranges over an interval of length $O(H^\theta)$ with $\theta\ge0$ and $`|n|=O(H)`$. Use $b^i,n b^i$ for $0\le i\lt L$ after integer translation of $b$. These monomials are independent modulo the equation by degree in $n$. Now $U\le\theta L(L-1)+L$ and $V_1(2L)=L(2L-1)$. Thus the bound is $O_\epsilon(H^{\theta/2+\epsilon})$. The same holds with $z$ in place of $n$.

## 4. The curve seen when only the right shift varies

Use one of the intervals (5) and keep $x=n/H$ fixed. Put $b=v$ in (8). We verify the limit hypothesis of Section 3.1 for the solution $m=m(t)$ of the equation in (3) with zero error. Write
```math
B(t)=F_j(m(t))-F_j(m(t)-v),\qquad \alpha=\alpha(x).
```
By (4) and (6),
```math
B(t)=(v/S)\big(\alpha+O_{C^r}(s)\big),\qquad
S F_j'(m(t))=\alpha+O_{C^r}(s).
```
These estimates and the next limits are taken in $t$, not in $x$. They are uniform as $x$ varies. We may always take a subsequence on which $x$ converges and use the limiting $\alpha$ in the formulas for the limits.

**When $v=Et$**, use $m(1)$ as center and $V=S$. Set $a=E/S$. Along a subsequence with $a\to a_0\in[0,1]$,
```math
\frac{m(t)-m(1)}{S}\longrightarrow
\begin{cases}
\big(g_0(\alpha a_0)-g_0(\alpha a_0t)\big)/\alpha & a_0>0,\\[0pt]
-(\log t)/\alpha & a_0=0 .
\end{cases} \tag{9}
```
Indeed subtract the equations at $1,t$, writing the difference of the $F_j$ terms as the difference in $m$ times the integral of $F_j'$ along the intervening segment. The integral times $S$ tends to $\alpha$ with all fixed derivatives. When $a$ tends to zero, separate $g_0(b)=\log b+\log((1-e^{-b})/b)$. The singular constant cancels.

**When $v=S(p+t)$**, take the center $m_0$ solving $F_j(m_0)=F_i^{[u]}(n)$ and $V=S Z$ with $Z=\exp(-\alpha(x)p)$. We have $Z\ge H^{-C_0}$ for a constant $C_0$ depending only on $K$. Now $B(t)=\alpha(x)(p+t)+O_{C^r}(s\log H)$. Subtract the equation for $m_0$ as before. On a subsequence with $Z\to Z_0$ the limit of $(m(t)-m_0)/V$ is
```math
-\frac{\log(1-Z_0e^{-\alpha t})}{\alpha Z_0},
\qquad\text{with value } e^{-\alpha t}/\alpha\text{ when } Z_0=0. \tag{10}
```
Convergence in every fixed derivative follows from the smooth extension at $Z=0$ of $-\log(1-Zu)/Z$ on the indicated compact ranges. In particular no error of fixed absolute size was divided by a possibly tiny $Z$.

All these limit functions satisfy the hypothesis of Section 3.1. For the logarithm use the independence of $t^i(\log t)^k$ by growth at infinity. For the others subtract the constant at infinity. The remainder is nonzero and decreases exponentially. A polynomial relation would give, after division by the lowest power of the remainder, a nonzero polynomial in $t$ tending to zero at infinity. Analytic continuation along the positive real axis justifies testing the relation there.

We can now apply Section 3.3 to $(n,v,m)$, also using the change $z=m-n$. For each of $O_\xi(H^\xi)$ pieces there are two nonzero polynomial relations of bounded degree,
```math
P(v,n)=0,\qquad Q(v,z)=0. \tag{11}
```
The implicit constants may depend on $\xi$. Factor both over the rationals and handle each pair of factors separately. A factor depending only on $v$ fixes $v$ in a bounded set of possibilities. Apply (2) in this case. In all other cases fixing $v$ leaves boundedly many $n,z$, since the polynomials are irreducible and no specialization at a rational $v$ vanishes identically.

## 5. Two projections and a shorter interval for the large index

The box for $(v,n)$ has side $O(H)$, and the one for $(v,z)$ has side $O(H^{8/9})$. By Section 3.4, if $\deg P\ge4$ or $\deg Q\ge3$ the corresponding bound per piece is
```math
O_\epsilon(H^{1/4+\epsilon}+H^{8/27+\epsilon}).
```
Here the plane-curve estimate also holds for irreducibility over the rationals. A coprime auxiliary polynomial has only boundedly many common points, and the normalized real zero set has dimension at most one.

We are left with $`\deg P\le3,\ \deg Q\le2`$. This absolute degree bound, independent of $\xi$, is crucial. Eliminate $v$. The result is a nonzero polynomial in $(n,z)$ of degree at most 6 **in each variable**. Indeed each term of the resultant uses at most two coefficients of $P$ and three of $Q$. There is no common factor involving $v$ alone. If one equation is already independent of $v$, simply use that equation.

Substitute $`n=Hx,\ z=H^{8/9}y`$ and normalize the coefficients again. By (6), at all the points the resulting polynomial on $y=c x^{8/9}$ has magnitude $O(H^{-1/9})$. Write $x=t^9$. The powers $9i+8j$ for $0\le i,j\le6$ are distinct, so the polynomial in $t$ has degree at most 102 and one coefficient bounded away from zero. Interpolation at 103 separated points in this fixed compact interval shows that $x$ is confined to boundedly many intervals of length $O(H^{-\delta})$, with
```math
\delta=1/1000 .
```
Indeed, 103 points with separation at least $H^{-\delta}$ would make every coefficient $O(H^{-1/9+102\delta})=o(1)$. Passing between $x$ and $t$ costs bounded factors.

Within such an interval the range of $m/H$ also has width $O(H^{-\delta})$ by (6). We now have a square of side $O(H^{1-\delta})$ containing $(v,n)$ up to translation. If $P$ is cubic, Section 3.4 gives $O_\epsilon(H^{(1-\delta)/3+\epsilon})$ points, the required strict improvement. Henceforth both polynomial degrees in (11) are at most 2.

## 6. A shorter interval for the shift

Fix one of the intervals for $x$ just obtained. We show that $v$ lies in boundedly many intervals of length at most $O(H^{2/3-\kappa})$ for some absolute $\kappa>0$ depending on $K$. The argument uses the exponential variation on the right of (3).

Take a point $x_*$ in this interval, write $\alpha_*=\alpha(x_*)$, and use the polynomial approximation to
```math
W=F_i^{[u]}(n)-F_j(m)
```
obtained by Taylor expansion in $n/H,m/H$ at the center of their box. On fixed positive compact ranges, derivatives of any fixed order are $O_r(H^{1/3}+\log H)$ by (4). We can therefore take a fixed degree $R$ for which the polynomial $W_0(n,m)$ differs from $W$ by $O(H^{-C_0-3})$, with $C_0$ as in Section 4, enlarged if necessary. At every point counted in (3),
```math
W_0(n,m)=g_0\left((v/S)(\alpha_*+O(H^{-\delta}))\right)+O(H^{-C_0-2}).
```
We used $m/H=x_*+O(H^{-\delta})$ and (4).

For $v=Et$ subtract $g_0(\alpha_* E/S)$ from $W_0$. For $v=S(p+t)$ divide $W_0$ by $\exp(-\alpha_* p)$. Call the result $W_1$. Each is within $O(H^{-\delta/2})$ of a member of a fixed compact family of analytic functions of $t$. These families are
```math
g_0(\alpha_* a t)-g_0(\alpha_* a),\quad a=E/S,
\qquad
\frac{\log(1-Z e^{-\alpha_* t})}{Z},\quad Z=e^{-\alpha_* p}.
```
At $a=0$ or $Z=0$ use their continuous limits. In the first case $b g_0'(b)$ is bounded. In the second case $g_0'(b)\ll e^{-b}$ away from zero, so the loss before division is at most $O(Z H^{-\delta}\log H)$. Section 4 proves the required absence of polynomial relations for every limit.

On the other hand $(t,W_1)$ satisfies a nonzero polynomial equation of bounded degree depending only on $R$. To see this, regard $n$ and $z$ in (11) as algebraic over the field of rational functions of $v$, each of degree at most two. Take the product of $Y-W_1(n,n+z)$ over every pairing of their roots and clear denominators. The coefficients are symmetric in each set of roots. The leading coefficients in (11) have bounded degree, so the cleared product has bounded degree and is nonzero. If a leading coefficient vanishes, there are just boundedly many such $v$. The change from $v$ to $t$ is affine and invertible.

Normalize the coefficients of this last polynomial. By (7) the resulting small-value condition confines $t$ to boundedly many intervals of length $O(H^{-\delta/(2J)})$. This proves the assertion with some $\kappa>0$. In particular, if either conic contains the square of its second variable, Section 3.4 with $\theta=2/3-\kappa$ now gives $O_\epsilon(H^{1/3-\kappa/2+\epsilon})$ points per piece. We may decrease $\kappa$ so that $0\lt\kappa\lt1/3$.

## 7. Lines, rational functions and quadratics

Suppose a remaining conic has a nonzero mixed term and no square of the second variable $b$, where $b=n$ or $z$. Its equation is
```math
(Av+B)b=Cv^2+Dv+E,\qquad A\ne0 .
```
If there are at least five distinct integer points, the coefficients may be chosen integral and bounded by a fixed power of $H$. Indeed the five monomials give a matrix of rank four. A second independent relation in those monomials would contradict the bound of four intersections of distinct conics with no common component. Take four-row minors. Now $Av+B$ divides $CB^2-DAB+EA^2$, a fixed nonzero integer of size $H^{O(1)}$ for this piece. Nonvanishing follows from irreducibility. Hence there are $O_\epsilon(H^\epsilon)$ possibilities by the elementary divisor bound. This bound follows by majorizing $a+1$ by $p^{a\epsilon}$ for all sufficiently large primes and absorbing the finitely many remaining primes in a constant, with $\epsilon$ adjusted to the fixed power of $H$.

Thus we need only treat the case where **both $n$ and $z$ are polynomials in $v$ of degree at most two**, including constants. We give a uniform proof even if the coefficients in the scaled variables are large. On an interval (5) write $x=n/H,y=z/H^{8/9}$ as polynomials in $t$. At each point $t_0$ choose the largest $`0<\ell\le1`$ for which the nonconstant coefficients of $x(t_0+\ell r)$ and $y(t_0+\ell r)$ have absolute value at most 1. Use only $r$ near zero, so $x$ stays in a fixed compact positive interval. Set
```math
D(r)=y(t_0+\ell r)^9-c^9x(t_0+\ell r)^8 .
```

**Case 1.** Some coefficient of $D$ has absolute value at least $H^{-1/10}$. By (6) the function
```math
R_1(t)=y(t)^9-Z_H(x(t),t)^9
```
differs from $D(r)$ in the scaled variable by $O_{C^{18}}(H^{-1/9})$. At $t_0$, a derivative of $R_1$ of order at most 18 has absolute value at least $H^{-1/10}/2$ since $\ell\le1$.

**Case 2.** All coefficients are smaller. Let $\rho$ be the maximum of the absolute linear coefficients and the square roots of the absolute quadratic coefficients of the two scaled polynomials. If $\rho>0$, substitute $r/\rho$ for $r$. Now one nonconstant coefficient has modulus 1 and all are bounded. The resulting polynomial $D(r/\rho)$ has some coefficient bounded away from zero by compactness. Indeed an identity $y^9=c^9x^8$ for two nonzero polynomials of degree at most two forces both to be constant by coprimality of 8 and 9. Since $\deg D\le18$, this gives $\rho\ll H^{-1/180}$. The same estimate holds if $\rho=0$. The maximal choice of $\ell$ forces $\ell=1$. The linear and quadratic coefficients of $x,y$ about $t_0$ are now respectively $O(H^{-1/180})$ and $O(H^{-2/180})$.

Use the residual
```math
R_2(t)=F_j(m(t))-F_i^{[u]}(n(t))
       +g_0(F_j(m(t))-F_j(m(t)-v(t))).
```
Here $m=n+z$ is given by the two polynomials, not by the implicit graph. The derivative of order $j_0$ of the first two terms is $O_{j_0}((H^{1/3}+\log H)H^{-j_0/180})$ at $t_0$, by the chain rule. For the last term write the inner difference as $(v/S)A(t)$. By (4), $A(t_0)$ is bounded between two positive constants and $A^{(l)}(t_0)=O_l(H^{-l/180})$ for each $l\ge1$. This last estimate follows also by integrating $S F_j'$ along the segment from $m$ to $m-v$, whose normalized endpoints have the stated derivative bounds.

In the first interval of (5) the last term has derivative of every fixed positive order bounded away from zero in absolute value for large $H$. Along subsequences its derivatives converge to those of $g_0(a\alpha t)$ for $a>0$, or $\log t$ at $a=0$, evaluated at the limiting point. For the second interval the inner difference has first derivative bounded away from zero and all higher derivatives tend to zero. All its values are bounded below by a positive constant and above by $C_0\log H$, increasing $C_0$ once for all at the outset. The series
```math
g_0(b)=-\sum_{l\ge1}\frac{e^{-lb}}l
```
shows that the absolute derivative of each positive order is comparable to $e^{-b}$ away from zero, with the sign fixed for each order. In the second interval, writing $b=(p+t)A(t)$ gives $b'=A+o(1)$ and $b^{(l)}=o(1)$ for $l\ge2$ at the point. The composite derivative is $g_0^{(j_0)}(b)(b')^{j_0}+o(e^{-b})$, so the remaining terms cannot cancel the leading one. Hence the derivative of order $j_0$ of the composite is bounded below in absolute value by a constant times $H^{-C_0}$. Choose $j_0>180(C_0+2)$. It follows that $`|R_2^{(j_0)}(t_0)|\ge H^{-C_0-1}`$ for large $H$.

**Counting the points in either case.** For the finitely many orders and either residual the regions where the indicated derivative lower bounds hold form definable families on the $t$ axis, restricted to fixed compact ranges for $x,y$ and to the domain of the graph. There are uniformly boundedly many intervals and isolated points. At solutions $R_1$ and $R_2$ are $O(H^{-B})$. On an interval where a derivative of order $r$ has the lower bound, $r+1$ distinct solutions contradict divided differences, because their $t$ spacing is at least $1/S$ and $H^{-B}S^r=o(H^{-C_0-1})$. The order zero case excludes the point directly. This gives $O(1)$ solutions in the polynomial case.

## 8. Order of choices and conclusion

First fix $K$ and the constant $C_0$ bounding the exponents in Sections 4 and 7. The absolute degree cutoffs 3 and 2 give $\delta$ in Section 5. Choose $R$ for the local Taylor approximation in Section 6 with $(R+1)\delta>C_0+4$. Its fixed degree and the compact limits there determine a positive $\kappa$. The improvements over $1/3$ in Sections 5 and 6 are therefore fixed before $\xi$ is chosen.

Choose $\eta,\xi$ and the losses $\epsilon$ of the plane-curve estimates sufficiently small compared with all these improvements. The $O(\log H)$ intervals in (5) and $O(H^\xi)$ pieces in Section 4 are then absorbed. For the covering claim take $D,L$ large depending on $\xi$, with $L\ge D$. Fix an exponent $T_0$ greater than $D\binom{D+3}3$ and $L\binom{L+3}3$. If all coordinate scales and reciprocal scales in Section 3.3 are bounded by $H^M$, take $A_1>J(T_0+M+2)$ for the first polynomial, followed by $A_0>A_1+M+2$. This ensures the error terms of both determinants are small enough. Take $`B>\max\{1000,A_0+1,C_0+1+2\max(18,j_0)/3\}`$ to cover the factor $S$ in passing to the graph and the fixed derivative orders in Section 7.

Only now choose the truncation of each column expansion. The compact limits that determine the derivative orders in (7) are independent of that truncation. Higher terms change the threshold for $H$ but no exponent chosen earlier. This proves (3). The power saving is qualitative. It gives no numerical threshold at which the exceptional values disappear, nor does it imply that only finitely many exist.
