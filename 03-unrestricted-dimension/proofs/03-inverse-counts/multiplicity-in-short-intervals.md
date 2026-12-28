# Multiplicity in short intervals

Let $N(M)$ count the exact optimizers at the positive integer target $M$, up to permutation and insertion or deletion of zeros. Write $g(M)$ for the minimum sum and $`\mu(r)=\#\{M\ge1:N(M)=r\}`$. How close together can the occurrences of one count be?

**Theorem.** For a sufficiently large integer $r$ put
```math
T=(\log r)^2,\qquad 1\le D\le T,\qquad
\Lambda=\frac{1+\log T}{1+\log(T/D)} .
```
Suppose $\mu(r)$ is finite. For any real intervals $I,J$ of lengths $D$ and $D(\log r)^3$ respectively, we have
```math
\boxed{\begin{aligned}
\#\{M\ge1:N(M)=r,\ g(M)\in I\}&\ll\Lambda^2,\\[0pt]
\#\{M\in J:M\ge1,\ N(M)=r\}&\ll\Lambda^2 .
\end{aligned}} \tag{1}
```
The constants are absolute. In particular, for $0\lt\epsilon\le1$, at most $O(\epsilon^{-2})$ occurrences fit in any interval of length $(\log r)^{2-2\epsilon}$ in the minimum sum, or of length $(\log r)^{5-2\epsilon}$ in the target.

The [global bound](a-double-logarithmic-bound.md) is $O(b^2\log(2b))$ with $b=\lceil\log T\rceil$. Here a short interval in the minimum sum puts all relevant points in a bounded interval on the logarithmic scale. Its length also allows a smaller degree in the integer determinant. When that degree is small, the points can lie too far along the curve for the two-period estimate used in the global proof. A rescaling of the second coordinate gives a separate estimate there.

## 1. A result for near equalities

Let $P(h)$ count partitions into positive triangular numbers, with $P(0)=1$, and let $Q(L)$ be the [correction on an integer plateau](counts-that-occur-twice.md#1-why-there-are-two-candidates). Given integers $h\ge0$, $L\ge-1$, define
```math
k=2h-L,\qquad M=\binom k2-h .
```
For now we impose no minimum-sum test.

**Proposition.** There is an absolute $K>0$ such that for any sufficiently large real $r$, the number of pairs $(h,L)$ satisfying
```math
 k\in I,\qquad
 \min(P(h),Q(L))\ge r/T^2,\qquad
 |P(h)+Q(L)-r|\le rT^{-K\Lambda^2} \tag{2}
```
is $O(\Lambda^2)$. The same conclusion holds with $M\in J$ in place of $k\in I$. For the exact equation $P(h)+Q(L)=r$ we may drop the lower bound on the smaller summand.

The lower bound is useful for near equalities. For instance, take $r=P(h)$, $D=T^{1/2}$ and all integers $0\le L\le D$. Then $k\in[2h-D,2h]$, and $\log Q(L)\ll 1+D^{1/3}=o(\log r)$. Since $\Lambda\le2$, these pairs all satisfy the error bound in (2) for any fixed $K$ once $h$ is large. The number of pairs tends to infinity.

**Reduction to (2) with $k\in I$.** We use [Sections 1 and 2 of the global proof](a-double-logarithmic-bound.md#1-restricting-attention-to-indices-near-the-two-endpoints). Split $L\ge0$ by parity and use the columns
```math
 P(n),\qquad Q(2n+\sigma),\quad \sigma\in\{0,1\}.
```
Each is eventually strictly increasing. In the range $r/T^2\le S(n)\le r$ the logarithmic increment of either column $S$ is comparable to $1/T$. Also, uniformly when both summands are in this range,
```math
 2h\sim4L\sim(\log r/C)^3,\qquad
 C=3\left(\sqrt\pi\,\zeta(3/2)/4\right)^{2/3}.
```
These estimates follow from the leading terms of the logarithms and the adjacent ratios. We always take $K\ge4$, so (2) puts both summands in this range and excludes $L=-1$ for large $r$.

In particular $k\asymp(\log r)^3$ and $h\ll(\log r)^3$. For two such pairs with $M,M'\in J$ we have
```math
 |k-k'|\frac{k+k'-1}{2}
 \le |M-M'|+|h-h'|\ll D(\log r)^3 .
```
Hence the $k$ values are covered by $O(1)$ intervals of length $D$.

For exact equality, if the smaller term is below $r/T^2$, the larger is in $[r-r/T^2,r]$. Its spacing there is $\gg r/T$, so there is at most one choice in each column. Once it is fixed, the other term has bounded multiplicity by eventual strict increase, with $L=-1$ adding at most one more index. This costs $O(1)$ pairs altogether.

Finally the [classification of sources of finite multiplicity](upper-bounds-on-finite-multiplicities.md#1-reduction-to-counting-integer-solutions-of-an-additive-equation) gives (1) from the proposition. On integer plateaus with $k\ge12$, every occurrence of a count of finite multiplicity gives a pair as above with $k=g(M)$ and $P(h)+Q(L)=r$. The remaining sources contribute $O(1)$ occurrences in total, including at most one from the extra column with denominator $\sqrt2$.

## 2. The length of the interval on the curve

Write $E=T^{-K\Lambda^2}$. Fix the parity and order the summands as $S_1(n_1)\le S_2(n_2)$, treating each ordering separately. Each column has spacing $\gg r/T^3$ in the range under consideration. This exceeds $2rE$. Consequently distinct pairs have distinct first indices, and the second indices run in the opposite order. As $k=\pm2(n_1-n_2)-\sigma$ with fixed sign, we have
```math
 2|n_1-n'_1|\le |k-k'|\le D . \tag{3}
```

For each column choose $N_i$ with $S_i(N_i)\le r\lt S_i(N_i+1)$. Put
```math
 x=(n_1-N_1)/T,\qquad y=(n_2-N_2)/T .
```
Recall the [analytic interpolation, formulas (4) and (5)](a-double-logarithmic-bound.md#2-interpolation-with-exponentially-small-error-on-a-large-complex-disk). At these indices $|x|+|y|\ll b$, and the analytic functions $U_1(x),U_2(y)$ agree with $\log(S_i(n_i)/r)$ to within $O(\exp(-cT^{1/6}))$. This is $o(E)$ uniformly in $D$ for each fixed $K$, since $\Lambda\ll b$. Their respective inverses $X,Y$ are analytic on $|w|\le b^3$, real on the real axis, and satisfy
```math
 |X(0)|+|Y(0)|=o(1),\qquad
 |X(w)-X(w')|\asymp |w-w'|,\qquad
 |Y(w)-Y(w')|\asymp |w-w'|.
 \tag{4}
```
All the distance comparisons hold also for complex arguments in the disk.

Set $w=U_1(x)$ and use $Z(w)=\log(1-e^w)$ given by its power series in $e^w$ on $\Re w\lt0$. The first summand is at most $(1+E)r/2$ and the second at least $(1-E)r/2$. Thus (2) gives $e^{U_2(y)}=1-e^w+O(E)$, so taking a logarithm and using (4) yields
```math
 -3b\le w\le-1/2,\qquad x=X(w),\qquad
 y=Y(Z(w))+O(E). \tag{5}
```
By (3) and (4) these real nodes have separation $\gg1/T$ and span $O(D/T)$. Write $v=\log(T/D)$. We can cover the nodes by $O(1)$ intervals of length at most $e^{-v}/1000$. Fix one such group of nodes and let $w_0$ be the midpoint of its extreme nodes.

## 3. Choosing the degree

Take
```math
 d=\lceil8\Lambda\rceil,\qquad m=(d+1)(d+2)/2,\qquad
 U_*=\frac{d(d+1)(d+2)}3,\qquad V_*=\frac{m(m-1)}2 .
```
If the group contains fewer than $m$ nodes its size is already $O(\Lambda^2)$. Otherwise take any $m$ nodes and form the integer determinant with one row per pair and columns indexed by $p,q\ge0$, $p+q\le d$,
```math
 \mathcal D=\det\big((n_1-N_1)^p(n_2-N_2)^q\big)
 =T^{U_*}\det(x^p y^q).
```
On each disk of radius $1/8$ centered on the real interval spanned by the group, $Z$ is bounded and $X(w)=O(b)$. Hence $X(w)^pY(Z(w))^q$ is bounded by $\exp(O(d\log b))$. Cauchy's estimate and the mean value theorem for real divided differences bound its divided differences of order $j$ by $8^j\exp(O(d\log b))$.

By (5) each actual entry on the right differs from this analytic value by at most $E\exp(O(d\log b))$. Since nodes are separated by $\gg1/T$, the formula for a divided difference of order $j$ bounds the resulting change by
```math
 E\exp(O(d\log b))(j+1)(C_1T)^j .
```
For $j\lt m$ this is at most 1 once $K$ is sufficiently large, since $m\ll\Lambda^2$. Factoring the product of node differences from the determinant by successive divided differences, we obtain
```math
 |\mathcal D|\le T^{U_*}(8e^{-v}/1000)^{V_*}
 \exp(O(md\log b)).
```
Here the exponential factor includes the $m!$ terms in the determinant expansion. The logarithm of the right side divided by $V_*$ is at most
```math
 \frac{8\log T}{3(d+3)}-v-\log125+O\left(\frac{\log b}{d}\right)
 \le \frac{1+v}{3}-v-\log125+o(1+v)\lt0 .
```
The last error is uniform because $d(1+v)\ge8(1+\log T)$. Every such determinant vanishes. Thus one nonzero polynomial $F(x,y)$ of total degree at most $d$ vanishes at all actual pairs in the group.

## 4. Interpolation at the nodes and at the periods

Suppose the group contains $N=\lceil H d^2\rceil$ nodes or more, with $H$ a large absolute constant. Choose $N$ of them. We will use two different affine changes of the arguments of $F$, according to the location of $w_0$. In each case divide the transformed polynomial by the largest absolute coefficient and call the result $F_0$. It still vanishes at the transformed actual pairs.

**Correcting the values at the nodes.** If an analytic function $G$ on the curve has values of modulus at most $E\exp(O(b+d^2))$ at the chosen points $(w_i,Z(w_i))$, interpolate those values by a polynomial $J_0(w)$ of degree below $N$. In each Lagrange factor the denominator has modulus $\gg1/T$ and the numerator is $O(b)$ on any disk $|w|\le C_2 b$ with $C_2$ fixed. Thus
```math
 \max_{|w|\le C_2b}|J_0(w)|
 \le E\exp(O(b+d^2+N\log T))\le E^{1/2}. \tag{6}
```
We choose $K$ sufficiently large **after** fixing $C_2,H$. This is possible because $N\ll H\Lambda^2$. The difference $G-J_0$ now has $N$ exact zeros. The same argument applies to a function of $w$ alone.

**Recovering the coefficients.** Suppose $F_0$ has modulus at most $\eta$ at points $(u_{jl},v_l)$ for $0\le j,l\le d$. Assume all coordinates are bounded by a fixed constant, with
```math
 |u_{jl}-u_{j'l}|\gg |j-j'|/d,\qquad
 |v_l-v_{l'}|\gg |l-l'|/d .
```
Then all coefficients of $F_0$ are at most $\eta\exp(O(d))$ in modulus. Indeed, for fixed $l$ the denominator of the $`j`$th Lagrange polynomial has modulus at least $(c_1/d)^d j!(d-j)!\ge(c_1/(2e))^d$. The sum of absolute coefficients of its numerator is at most $\exp(O(d))$. Interpolate first in the horizontal variable and then apply the same estimate to each coefficient in the vertical variable.

### When $-w_0\le200d$

Use the coordinates $(x/d,y/d)$ and set
```math
 G(w,z)=F_0(X(w)/d,Y(z)/d),\qquad R=A d ,
```
where $A$ is a large fixed constant. On the surface $e^w+e^z=1$ inside $|w|^2+|z|^2\le R^2$ this function is analytic in a neighborhood and bounded by $\exp(O_A(d))$, by (4). Formula (5) bounds its values at the chosen points by $E\exp(O_A(d))$. Apply (6) with $C_2 b\ge R$.

By the [two-period lemma, formula (13)](a-double-logarithmic-bound.md#5-a-stronger-result-using-two-complex-periods), for at least $cR^2$ distinct integer pairs $(j,l)$ with $|j|,|l|\le C_3R$, we have
```math
 \left|F_0\left(\frac{X(-\log2+2\pi i j)}d,
                   \frac{Y(-\log2+2\pi i l)}d\right)\right|
 \le \exp(O_A(d)-cN/R)+E^{1/2}. \tag{7}
```
Indeed, we apply the lemma to $G-J_0$ and add back (6). Its zeros have $-201d\le w_i\le-1/2$. We fix $A$ large enough that $R$ exceeds the lemma's threshold even for the smallest $d$, and $201d\le\kappa R$ with the lemma's constant $\kappa$.

Increase $A$ if necessary so that $cR^2>2(2C_3R+1)d$. At least $d+1$ different $l$ then have at least $d+1$ different $j$ each, by counting the pairs. Choose these indices in increasing order in each interpolation. The coordinates in (7) are bounded in terms of $A$, with the required separations by (4). The second interpolation estimate now contradicts the normalization of $F_0$ once $H$ is sufficiently large compared with the fixed $A$.

### When $-w_0>200d$

Use the coordinates $((x-X(w_0))/d,e^{-w_0}(y-Y(0)))$. On the disk $|w-w_0|\le100d$ set
```math
 u(w)=\frac{X(w)-X(w_0)}d,\qquad
 t(w)=e^{-w_0}\big(Y(Z(w))-Y(0)\big),\qquad
 G(w)=F_0(u(w),t(w)).
```
This disk stays in $\Re w\le-100d$. There $|u|\ll1$ and $|t|\ll e^{100d}$ by (4) and $|Z(w)|\ll e^{\Re w}$. Hence $|G|\le\exp(O(d^2))$. At the chosen real nodes the coordinates are bounded, and (5) introduces an error $O(Ee^{-w_0})$ in the second coordinate. As $-w_0\le3b$, the node values are bounded by $E\exp(O(b+d))$. We may use (6) on this disk as well, increasing $C_2$ by a fixed amount if needed.

All the zeros $w_i$ of $G-J_0$ imposed above lie within distance 1 of $w_0$. On $|w-w_0|\le8d$ the disk factor for each such zero has modulus at most
```math
 \frac{100d(8d+1)}{(100d)^2-8d}\lt\frac1{10}.
```
Indeed, in the unit disk coordinate $\xi=(w-w_0)/(100d)$ the factor is $(\xi-\xi_i)/(1-\overline{\xi_i}\xi)$, of modulus 1 on the boundary. Divide out all $N$ factors and apply the maximum modulus principle. At the points
```math
 w=w_0-l/d+2\pi i j,\qquad 0\le j,l\le d ,
```
which lie in the smaller disk, this gives
```math
 |G(w)|\le \exp(O(d^2))10^{-N}+E^{1/2}.
```
For fixed $l$ the second coordinate is independent of $j$ by periodicity of $Z$. The first coordinates are bounded and separated as required by (4). The second coordinates are bounded as well, and the real function $a\mapsto Z(w_0-a)$ has derivative $1/(e^{-w_0+a}-1)\asymp e^{w_0}$ for $0\le a\le1$. By (4) the factor $e^{-w_0}$ in $t$ therefore gives separation $\gg|l-l'|/d$. The second interpolation estimate again contradicts the normalization for sufficiently large $H$.

We can fix $A,C_2$ first, then $H$ for both cases and finally $K$ for the determinant and (6). With these choices $E^{1/2}\exp(O_A(d))=o(1)$ uniformly in $D$. All disks used above lie within the interpolation domains for large $r$ since $d=O(b)$. Each group thus contains $O(d^2)=O(\Lambda^2)$ nodes. There are only a bounded number of groups, parities and orderings, proving (2) and hence (1).
