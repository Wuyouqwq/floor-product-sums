# Comparing two mirror columns of counts on the same lattice

The targets [172](../../../reader.html#score/172) and [122](../../../reader.html#score/122) have minimum sums $34/\sqrt3$ and $29/\sqrt3$ respectively, with numerator residues 1 and 2 modulo 3. Each target is 4 below its reference value. Their numbers of exact optimizers are 9 and 8 respectively. We fix the denominator and deficit below, allowing the minimum sums to differ.

Take $`d\in\{3,5,6,7\}`$. On the $1/\sqrt d$ lattice write the sum of the numerators as $p=dn+j$, the reference value as $H_d(p)=d\binom n2+nj$, and the deficit as $h=H_d(p)-M$. By the [counting formula on a plateau](../../02-counts-and-inverse-questions/recurring-counts.md), if $p/\sqrt d$ is indeed the minimum sum, the number of exact optimizers on the lattice depends only on $(d,j,h)$. Denote this count by $A_{d,j}(h)$. Fixing $(d,j)$ and varying $h$ gives one stable column in the inverse counting problem.

After removing the copies of numerator $d$ used to bring the numerator sum up to $p$, the energy parameter is $W=2dh-j(d-j)$. Take $1\le j<d/2$. The residues $j$ and $d-j$ have the same $W$ at any given $h$. We call these the mirror columns. Residue $0$ and, for denominator parameter $6$, residue $3$ each stand alone. Both examples in the opening pair have $W$ equal to 22.

**Why compute the difference separately?** Formula (2) of the [interpolation across residues](../04-asymptotics-and-sampling/monotonicity-by-parity.md) shows that when the columns share $W$ their relative difference is smaller than every fixed power of $W^{-1}$. Adding any finite number of terms to the asymptotic expansion for an individual column still cannot determine their ordering. We first subtract their generating functions to cancel the common terms, then identify the contribution governing the sign.

**For each pair of mirror columns, the indices of equality have density zero.** The sign of $A_{d,j}(h)-A_{d,d-j}(h)$ follows one of two patterns.

| $d$ | $j$ | Sign of the difference |
|---:|---:|---|
| 3 | 1 | Eventually positive, positive, negative for $h\bmod3=0,1,2$ respectively |
| 6 | 1 | Eventually positive, negative, positive in the same order |
| 6 | 2 | Eventually negative, negative, positive in the same order |
| 5 | 1, 2 | Each sign has density one half on every fixed arithmetic progression |
| 7 | 1, 2, 3 | Each sign has density one half on every fixed arithmetic progression |

For each denominator the first $H$ levels together give $dH+o(H)$ distinct counts, with remainder $O(1)$ for $d=3,6$. The first five sections give a complete proof for denominator parameter three. Section 6 treats five and seven, and Section 7 treats six. The [interval verification of the finite set of constants](constants-for-the-mirror-comparison.md) lists the constants and signs for reproduction in the order of the proof.

For $d=5,7$ density zero still allows equality at infinitely many indices. [Part II, Section 3 of the count of distinct values](sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts) quantifies the error in (13) further, proving that through level $H$ there are at most $O(H^{2/3})$ such indices. When counting distinct nonzero values up to $Y$ that occur infinitely often, this bound suffices to retain the fourth term of the expansion of $D_\infty(Y)$. For coincidences across denominators see Part II, Section 2 of the same article.

### The three-step cycle for the lattice with denominator √3

In the stable columns for $d=3$, numerator sums of residues $1$ and $2$ allow the same $W=6h-2$. Let
```math
D(h)=A_{3,1}(h)-A_{3,2}(h)=B_{3,1}(6h-2)-B_{3,2}(6h-2).
```
The former counts exact optimizers on a plateau at deficit $H_3(p)-M=h$. The latter counts multisets after removal of numerator 3. We consider only stable columns below.

**Theorem.** For sufficiently large integers $h$,
```math
\boxed{\quad D(h)>0\quad(h\equiv0,1\bmod3),\qquad
D(h)<0\quad(h\equiv2\bmod3).\quad} \tag{1}
```
Thus the two columns agree at the same $h$ only finitely often. Set $`A=\sqrt\pi\,\zeta(3/2)/2`$ and let
```math
P=A\sqrt{2/3}\left(1+\frac{1/\sqrt3-1}{3^{3/2}}\right)
=1.7365615378\ldots,\qquad \omega=e^{2\pi\mathrm i/3}.
```
More precisely, there exist $K>0$ and a complex number $L$, given explicitly below, such that
```math
\boxed{\displaystyle
D(h)\sim K\Re(\omega^{-h}L)\,h^{-3/2}
\exp\!\left(3(P/2)^{2/3}h^{1/3}\right).
} \tag{2}
```
In the order $h\bmod3=0,1,2$, the three real parts are approximately $0.0391365,\ 0.4289255,\ -0.4680620$. The coefficient in the exponent is $2.7304111\ldots$. The two columns themselves have identical leading terms, yet their difference still grows exponentially in magnitude. The decisive contribution comes from the generating function near $\omega,\overline\omega$.

As a check, the finite truncation in Section 1 gives equality for $0,1,2,3,6,22$ in the range $0\le h\le1000$. The theorem gives no effective starting index, so this check does not establish that these are all the exceptions.

## 1. The signed generating function

Use the [calculation by levels for plateaus with denominator √3](../02-counts-on-a-plateau/root-3-two-drops.md). Let $u,v$ be the numbers of numerators with residues 1 and 2 modulo 3, write $m=u+v,\ n=u-v$ and set
```math
C(u,v)=\frac{u^2+v^2+4uv-3u-3v+2}{6}
=\frac{m^2}{4}-\frac{n^2}{12}-\frac m2+\frac13 .
```
For $n\equiv\pm1\bmod3$ the quantity $C$ is a nonnegative integer. Let $\chi(n)$ take the respective values $0,1,-1$ for residues $0,1,2$ modulo 3. Also write
```math
g_r(b)=3\binom b2+rb,\quad
E(q)=\prod_{b\ge2}(1-q^{g_0(b)})^{-1},\quad
Z_r(z,q)=\prod_{b\ge0}(1-zq^{g_r(b)})^{-1},\quad
S_{r,u}(q)=[z^u]Z_r(z,q)\quad(r=1,2).
```
Then
```math
F(q)=\sum_{h\ge0}D(h)q^h
=E(q)\sum_{\substack{u,v\ge0\\3\nmid u-v}}
\chi(u-v)\,q^{C(u,v)}S_{1,u}(q)S_{2,v}(q). \tag{3}
```
For nonzero residues the part with $b=0$ can occur with arbitrary multiplicity. However $C\ge m^2/6-m/2+1/3$, so only finitely many pairs $u,v$ contribute to each coefficient. For numerical verification take $C\le1000$ and $g_r(b)\le1000$, update in increasing order of multiplicity when multiplying by each geometric factor, and multiply by $E$ last.

Consider a rational angle $a/k$ in lowest terms and write
```math
q=e^{2\pi\mathrm i a/k-w},\qquad w=s(1-\mathrm i\tau),\quad s>0.
```
First let $s\downarrow0$ with $\tau$ bounded. Define $\chi(u-v)e^{2\pi\mathrm i a C(u,v)/k}$ to be zero when $3\mid u-v$. It is a finite linear combination of terms $z_1^u z_2^v$, with each pair of phases satisfying
```math
z_1^k=(-1)^{k-1}\omega^\epsilon,\qquad
z_2^k=(-1)^{k-1}\omega^{-\epsilon},\qquad \epsilon=\pm1. \tag{4}
```

- When $3\nmid k$, choose $3c\equiv1\bmod k$ and replace $C$ in the exponent by $c(3C)$. Then use $\chi(n)=(\omega^n-\omega^{-n})/(\mathrm i\sqrt3)$. Increasing $u$ or $v$ by $k$ gives a factor $(-1)^{k-1}$ from $3C$. Each of the two character terms gives a pair of mutually inverse cube roots.
- When $3\mid k$, fix each of $n\equiv j=\pm1\bmod3$ separately. Increasing $u$ or $v$ by $k$ gives factors $(-1)^{k-1}\omega^{aj}$ and $(-1)^{k-1}\omega^{-aj}$ respectively.

After removing a base phase in each variable the function has period $k$ in both indices, so finite Fourier expansion gives the claim. In particular $z_r e^{2\pi\mathrm i a g_r(b)/k}$ never equals 1. This ensures smoothness of the two products for nonzero residues at the required parameters.

## 2. Reducing an indefinite quadratic form to two independent products

For any pair of phases in (4) write
```math
T(z_1,z_2)=\sum_{u,v\ge0} e^{-w C(u,v)}
z_1^u z_2^v S_{1,u}(q)S_{2,v}(q).
```
With real parameters $X,Y$ write
```math
y=(1-\mathrm i\tau)Y,\qquad x=X+\mathrm i(|Y|+s).
```
We have the exact representation
```math
T(z_1,z_2)=\frac{\sqrt3\,e^{-w/3}}{\pi w}
\iint e^{-(x^2+3y^2)/w}
Z_1(z_1e^{w/2+\mathrm i x+y},q)
Z_2(z_2e^{w/2+\mathrm i x-y},q)\,dx\,dy . \tag{5}
```
Here we integrate first over $X\in\mathbb R$ and then over $Y\in\mathbb R$. The first arguments of both products have modulus at most $e^{-s/2}$. Writing $l=|Y|+s$, the logarithm of the modulus of the Gaussian factor is
```math
-\frac{(X-\tau l)^2}{(1+\tau^2)s}+\frac{l^2-3Y^2}s
\le -\frac{(X-\tau l)^2}{(1+\tau^2)s}-\frac{Y^2}s+2s .
```
We may therefore expand the two products and interchange summation and integration. Integrating each term first in $x$ gives $e^{-wm^2/4}$ and then in $y$ gives $e^{wn^2/12}$, each with the normalization constant. Combining gives (5). This tilted contour handles both signs of the quadratic form while preserving convergence of the geometric series.

For the product asymptotics write $B=\sqrt{\pi/6}$, $p=2k$ and $\alpha_r=r/3-1/2$,
```math
\lambda_{r,b}=z_r e^{2\pi\mathrm i a g_r(b)/k},\quad
J_r(z_r)=\frac Bp\sum_{b=0}^{p-1}\operatorname{Li}_{3/2}(\lambda_{r,b}),\qquad
H_r(z_r)=\prod_{b=0}^{p-1}
(1-\lambda_{r,b})^{-1/2+(b+\alpha_r)/p}.
```
All complex powers use the principal logarithm. Write $`J'_r`$ for the derivative with respect to $`\log z_r`$, obtained by replacing $`\operatorname{Li}_{3/2}`$ by $\operatorname{Li}_{1/2}$. At roots of unity other than 1 the former is defined by an absolutely convergent series and the latter by a convergent series or a radial limit. If $k$ itself is a period of $e^{2\pi\mathrm i a g_r(b)/k}$, we may replace $p$ by $k$ in the definitions.

Uniformly for sufficiently small complex $\xi$ with $\Re\xi\le0$,
```math
\log Z_r(z_r e^\xi,q)
=w^{-1/2}J_r(z_r e^\xi)+\log H_r(z_r e^\xi)+O(\sqrt s). \tag{6}
```
Indeed, split according to $b\bmod p$ and use $g_r(b)=3((b+\alpha_r)^2-\alpha_r^2)/2$. Removing the constant shift changes the sum by $O(s\cdot s^{-1/2})$. Apply the trapezoidal rule with an endpoint term on each arithmetic progression to the function
$-\log(1-\lambda_{r,b}e^\xi e^{-3(1-\mathrm i\tau)x^2/2})$. Since $\lambda_{r,b}\ne1$, the denominator has a fixed positive lower bound in modulus near the origin. Farther out the derivatives decay exponentially, and the absolute integral of the second derivative is bounded. The step is $p\sqrt s$ and the endpoint correction is exactly $\log H_r$. Termwise integration gives $J_r$. The same integral has a smooth extension in $\xi$ near zero, so it admits a linear expansion with a uniform remainder.

For $|X|+|Y|$ larger than any fixed small constant, the Gaussian bound and the upper bound $\exp(O(s^{-1/2}))$ for the product of absolute values give a contribution $O(e^{-c/s})$ to (5). In the remaining region rescale by dividing both $X,Y$ by $\sqrt s$ and factor out $\exp((J_1+J_2)/\sqrt w)$. By (6) the remaining integrand has a bound of the form $C\exp(-c(X^2+Y^2)/s+C'(|X|+|Y|)/\sqrt s)$. Thus we may retain the linear terms in $\xi$ and integrate. Replacing $u,v$ in the original Gaussian integral by $`J'_1/\sqrt w,J'_2/\sqrt w`$ gives
```math
T(z_1,z_2)=e^{(J_1+J_2)/\sqrt w}H_1(z_1)H_2(z_2)
\exp\!\left(-\frac{(J'_1)^2+(J'_2)^2+4J'_1J'_2}6\right)(1+o(1)). \tag{7}
```
All estimates are uniform for a fixed rational angle and bounded $\tau$. In particular we cannot simply drop the quadratic terms of $C$, as this would change the leading coefficient.

## 3. Why are there only two major arcs?

Define
```math
G_r(l)=\frac1{2k}\sum_{b=0}^{2k-1}e^{2\pi\mathrm i a l g_r(b)/k},
\qquad J_0=B\sum_{l\ge1}\frac{G_0(l)}{l^{3/2}} .
```
At the same rational angle $\log E(q)=J_0/\sqrt w+o(s^{-1/2})$. Expand the logarithm and take Riemann sums by periods for each fixed $l$. The tail is controlled by $\sum_{b\ge2}e^{-slg_0(b)}\ll(sl)^{-1/2}$. Since $g_2(b)=g_1(-b)$ we have $G_2(l)=G_1(l)$. We therefore need to compare
```math
\mathcal J=J_0+J_1+J_2
=B\sum_{l\ge1}\frac{G_0(l)+(z_1^l+z_2^l)G_1(l)}{l^{3/2}} . \tag{8}
```

### 1. A uniform gap at rational angles

Use $3B\zeta(3/2)$ as the unit. When $k=3$ we have $G_0=1$ and $G_1(l)=\mathbf1_{3\mid l}$. Equation (4) gives $\mathcal J=P$, with normalized value
```math
\frac{1+(1/\sqrt3-1)/3^{3/2}}3=0.30622034\ldots .
```
We show that for $k\ne3$ the normalized modulus is strictly less than $0.294$.

Write $k=2^\alpha3^\beta m$ with $(m,6)=1$ and let
```math
U(m)=\frac1{\sqrt m}\prod_{p^e\parallel m}
\left(1+(1-p^{-1/2})\sum_{i=1}^e p^{-i}\right).
```
Then
```math
\frac{|\mathcal J|}{3B\zeta(3/2)}
\le \frac{2^{-3\alpha/2}}3
\left(V_3(\beta)+2\cdot3^{-3\beta/2}\right)U(m). \tag{9}
```
where
```math
V_3(\beta)=
3^{-(\beta-1)_+/2}
\left(1+(1-3^{-1/2})\sum_{i=1}^{(\beta-1)_+}3^{-i}\right).
```
To prove this, write $k'$ for the denominator of $l/k$ in lowest terms.

- If $k'$ is even, the shift $b\mapsto b+k'$ reverses the sign of the phase, so both values of $G$ vanish.
- If $k'$ is odd and $3\mid k'$, shifting by $k'/3$ gives zero for $G_1$. For $G_0$ first cancel a factor of 3. The leading coefficient of the remaining quadratic sum is coprime to its denominator.
- For odd denominator $K$ and invertible quadratic coefficient the normalized quadratic sum has modulus $K^{-1/2}$. Expand the squared modulus and fix the difference of the two indices. Summation over the linear phase leaves a contribution only for difference zero.

Thus both $G_0,G_1$ require at least $2^\alpha\mid l$. In the normalized average with weights $l^{-3/2}$ the remaining factors separate by prime. For a prime power $p^e$ the modulus factor of the quadratic sum is $p^{-e/2}\sqrt{(p^e,l)}$. Using
$\sqrt{(p^e,l)}=1+\sum_{i=1}^e(p^{i/2}-p^{(i-1)/2})\mathbf1_{p^i\mid l}$ gives the product for $U$. For the power of 3 in $G_0$ first cancel a factor of 3 and then average by the same rule to obtain $V_3(\beta)$. For $G_1$ we must have $3^\beta\mid l$, giving the factor $3^{-3\beta/2}$.

We have $U(1)=1$. For $m\ge5$ we have $U(m)<0.5$, and for $m\ge13$ we have $U(m)<0.293$. Indeed each prime-power factor decreases with the exponent, the value at a prime decreases with the prime, and $U(13)<0.293$. Two prime factors or a square factor both give an upper bound below $0.25$. For $\beta\ge2$ we have $V_3(\beta)\le V_3(2)<0.659$ and the full bound is at most $(0.659+2/27)/3<0.245$. For $\beta=1$ either $\alpha\ge1$ or $m\ge5$ also suffices immediately. For $\beta=0$ this treats all cases except $k=1,2,5,7,11$.

For these five small denominators truncate (8) directly. The following table gives upper bounds for
```math
\max_{a,z_1,z_2}\left|
\frac13\sum_{l=1}^{256}
\frac{G_0(l)+(z_1^l+z_2^l)G_1(l)}{l^{3/2}}\right|
```
rounded upward, before division by $\zeta(3/2)$.

| $k$ | 1 | 2 | 5 | 7 | 11 |
|---|---:|---:|---:|---:|---:|
| Upper bound | 0.47 | 0.34 | 0.57 | 0.49 | 0.46 |

Each tail sum is at most $2/\sqrt{256}=1/8$. Since $\zeta(3/2)>2.6$, all resulting normalized values are less than $0.27$. The following finite loop checks the table, with $e(x)=\exp(2\pi\mathrm i x)$.

~~~text
For a = 1,...,k with gcd(a,k)=1
    For l = 1,...,256 and r = 0,1
        G[r,l] = sum(e(a*l*g_r(b)/k) for b=0,...,2*k-1)/(2*k)
    For c,d = 0,...,k-1
        δ = 0 if k is odd, otherwise δ = 1/2
        Z(l) = e(l*(c+δ+1/3)/k) + e(l*(d+δ-1/3)/k)
        Record abs(sum((G[0,l]+Z(l)*G[1,l])/(3*l*sqrt(l)) for l=1,...,256))
Take the maximum
~~~

The two phases can be interchanged, so we need only take $\epsilon$ equal to 1. For a rational interval verification first reduce the argument of $e(x)$ by whole periods until $|x|\le1/2$. Use $3.14159265358979<\pi<3.14159265358980$ and a Taylor polynomial of degree 32 with truncation error at most $3.142^{33}/33!$. Enclose positive square roots to $10^{-12}$ by rational bisection. The total error these approximations induce in each modulus in the table is less than $10^{-8}$.

### 2. Away from fixed rational angles

Take any $s\downarrow0$ and $q=e^{-s+2\pi\mathrm i x_s}$, passing to a subsequence with $x_s\to x_0$. If $x_0$ is irrational, or if $x_0$ is rational but $|x_s-x_0|/s\to\infty$, then
```math
\log|F(q)|\le o(s^{-1/2}). \tag{10}
```
In (3) apply the Cauchy bound to $S_{r,u}$ on $|z|=e^{-s}$. The sum over multiplicities adds at most a factor $\sum_{u,v}e^{-s C(u,v)+s(u+v)}=O(s^{-1})$, so we need only bound the logarithms of the moduli of the three products from above by $o(s^{-1/2})$ uniformly in the argument of $z$.

After expanding the logarithm, each term indexed by $l$ is a quadratic phase sum times a factor of modulus at most 1, divided by $l$. For $r=1,2$ the terms with $b=0$ contribute $O(\log(1/s))$ in total. The remaining tail for $l>N$ is $O(s^{-1/2}N^{-1/2})$, so it suffices to treat fixed $l$. Using $s^{-1/2}$ as the unit of length, truncate the Gaussian tail beyond a large fixed multiple, then remove the monotone weights by partial summation.

If $x_0$ is irrational, differencing the quadratic phase with any fixed nonzero step gives a linear sum uniformly bounded by the geometric series formula. Average the original sum over shifts $1,\dots,H$ and apply Cauchy–Schwarz. After division by the length scale, the upper limit of the squared modulus is $O(1/H)$. Let $H\to\infty$. If $x_0=a/k$, first split modulo $2k$ and write $\delta=|x_s-x_0|$. The quadratic sum over a length $N'$ is $O_{k,l}(N'\sqrt\delta+\delta^{-1/2})$. Indeed, successive phase differences vary monotonically with step $\asymp_{k,l}\delta$. The number of indices where they lie within $\sqrt\delta$ of an integer is $O((N'\delta+1)/\sqrt\delta)$. In each remaining interval write the phase exponential as the difference of adjacent exponentials divided by $e(\text{phase difference})-1$. Partial summation gives $O(\delta^{-1/2})$ per interval, and there are $O(N'\delta+1)$ intervals. Since $\delta/s\to\infty$, the required smallness follows.

Consequently for every fixed $\varepsilon>0$, outside the two arcs $\arg q=\pm2\pi/3+O(\varepsilon s)$ there exists $c_\varepsilon>0$ such that
```math
|F(q)|\le \exp((P-c_\varepsilon)/\sqrt s).
```
More precisely take the omitted arcs to have half-width $\varepsilon s$. If no uniform gap existed, choose a sequence of counterexamples and pass to a subsequence. Equation (10) rules out irrational limits and rational limits with unbounded scaled angular displacement. Equations (7), (8) and the gap at rational angles exclude the remaining cases. For $k=3$ and $|\tau|\ge\varepsilon$ we also use $\Re(1-\mathrm i\tau)^{-1/2}<1$.

## 4. Constants and signs on the two major arcs

Consider $q=\omega e^{-w}$. Every exponent in $E(q)$ is a multiple of 3, so
```math
E(q)\sim \frac{3w}{4\pi}\exp\!\left(\frac{A\sqrt{2/3}}{\sqrt w}\right). \tag{11}
```
On the positive real axis this is the expansion of the zero-residue product in Section 2 of the [relative error estimate for counts](../04-asymptotics-and-sampling/relative-error-bounds.md), with lattice spacing $\sqrt{3w/2}$. To extend it to bounded $\tau$, let $f(z)=z/(e^z-1)$. Then
```math
w\frac{d}{dw}\log E(\omega e^{-w})
=-\sum_{b\ge2} f(3wb(b-1)/2)
=-\frac{A\sqrt{2/3}}{2\sqrt w}+1+O(\sqrt s).
```
Replacing $b(b-1)$ by $(b-1/2)^2$ introduces a total error $O(\sqrt s)$. Use the midpoint rule starting at $b=1$. The second derivative has bounded absolute integral on the scale $x=\sqrt s(b-1/2)$. Finally subtract the term $b=1$. Integrating along the segment from $s$ to $w$ gives (11).

In the part with $n=u-v\equiv j=\pm1\bmod3$ let
```math
z_1=\exp(2\pi\mathrm i(j+3c)/9),\qquad
z_2=\exp(2\pi\mathrm i(-j+3d)/9),\qquad 0\le c,d<3 .
```
By the finite Fourier expansion in (4), the coefficient of each phase is
```math
Q_{j,c,d}=\frac j9
\sum_{\substack{0\le u,v<3\\u-v\equiv j\bmod3}}
\omega^{C(u,v)}z_1^{-u}z_2^{-v}.
```
Take $p=3$. Since $g_r(b)\equiv rb\bmod3$,
```math
J_r=\frac B{3^{3/2}}\operatorname{Li}_{3/2}(z_r^3),\qquad
J'_r=\frac B{\sqrt3}\operatorname{Li}_{1/2}(z_r^3).
```
The first pair of polylogarithms sums to $(1/\sqrt3-1)\zeta(3/2)$, so the combined exponent in (7) and (11) is $P/\sqrt w$. The second pair consists of complex conjugates. Let
```math
R=\frac B{\sqrt3}\operatorname{Li}_{1/2}(\omega),\qquad
G=\exp\!\left(-(\Re R)^2-\frac{(\Im R)^2}3\right)>0,\qquad
L=\sum_{j,c,d}Q_{j,c,d}H_1(z_1)H_2(z_2).
```
The real correction factor in (7) equals $G$ for every phase. Hence uniformly
```math
F(\omega e^{-w})=\frac{3w}{4\pi}e^{P/\sqrt w}(GL+o(1)). \tag{12}
```

### Finite verification of the three real parts

For independent verification define $\zeta=e^{2\pi\mathrm i/9}$ and let
```math
H_r(\zeta^a)=\prod_{b=0}^2
(1-\zeta^{a+3rb})^{-c_{r,b}},\qquad
(c_{r,b})=\frac19\begin{pmatrix}5&2&-1\\4&1&-2\end{pmatrix}.
```
If $m=(a+3rb)\bmod9$ then $`m\in\{1,2,4,5,7,8\}`$, and the individual factor has modulus $(2\sin(\pi m/9))^{-c_{r,b}}$ and argument $-c_{r,b}\pi(m/9-1/2)$. Direct substitution in the finite sum above gives

| Choice of $j$ | Real part | Imaginary part |
|---|---:|---:|
| $1$ | $0.450019$ | $0.325581$ |
| $-1$ | $-0.410882$ | $0.192294$ |

Each number has absolute error below $0.000002$. For example, use the rational interval bounds for trigonometric functions from Section 3. By bisection enclose the positive ninth root of $2\sin(\pi m/9)$ in an interval of width below $10^{-10}$, then multiply the indicated integer powers. Hence
```math
0.039<\Re L<0.040,\qquad
0.428<\Re(\omega^{-1}L)<0.430,\qquad
-0.469<\Re(\omega^{-2}L)<-0.467.
```

### Coefficient extraction

Take $s=(P/(2h))^{2/3}$ and invert on $|q|=e^{-s}$. On the major arc let $w=s-\mathrm i\theta$. The exponent $hw+P/\sqrt w$ is stationary at $w=s$. Write $\theta=s^{5/4}x$. For fixed $x$,
```math
hw+P/\sqrt w=3hs-\frac{3P}8x^2+o(1).
```
On $|\theta|\le\varepsilon s$, taking $\varepsilon$ fixed and sufficiently small, the real part is at most $3hs-cx^2$. By (12) and Gaussian integration, this arc contributes
```math
\omega^{-h}\frac{3GL}{4\pi\sqrt{2\pi(3P/4)}}s^{9/4}e^{3hs}(1+o(1)).
```
The other arc contributes the complex conjugate, and the remaining arcs are exponentially small by Section 3. Substituting $s$ and adding gives (2), with
```math
\boxed{\displaystyle K=\frac{\sqrt3\,P}{4\pi^{3/2}}G .}
```
The signs of all three real parts are now determined, proving (1).

## 5. Direct consequences for counting distinct values in stable columns

For the same $h$, column 0 has $W$ equal to $6h$ and columns 1 and 2 both have $W$ equal to $6h-2$. By (2) of the [interpolation across residues](../04-asymptotics-and-sampling/monotonicity-by-parity.md) and the adjacent ratio for a single column, when the difference in $W$ is a fixed positive number the difference of counts is eventually strictly positive. In particular, for sufficiently large $h$,
```math
A_{3,0}(h-1)<\min_{j=1,2} A_{3,j}(h)
<\max_{j=1,2} A_{3,j}(h) \lt A_{3,0}(h).
```
The two outer inequalities use only comparisons between different values of $W$. The strict middle inequality requires (1). Thus all sufficiently large terms across the three columns are distinct, and the first $H$ levels contribute $3H+O(1)$ distinct counts.

## 6. Sign distribution of mirror differences for denominators √5 and √7

For $d=5,7$ and $1\le j<d/2$ let
```math
D_{d,j}(h)=A_{d,j}(h)-A_{d,d-j}(h).
```
**Theorem.** On every fixed arithmetic progression $h=h_0+qn$ with $q\ge1$, the positive and negative values of $D_{d,j}(h)$ each have relative natural density $1/2$, while the zeros have density 0. In particular the sign cannot be eventually periodic. For each denominator the first $H$ levels together give $dH+o(H)$ distinct counts.

More precisely there exist a nonzero complex number $C_{d,j}$ and real numbers $\alpha_d>0,\beta_d\ne0$ depending only on the denominator such that
```math
D_{d,j}(h)=h^{-3/2}e^{\alpha_d h^{1/3}}
\left\{\Re\left(C_{d,j}e^{\mathrm i\beta_d h^{1/3}-2\pi\mathrm ih/3}\right)+o(1)\right\}. \tag{13}
```

| $d$ | $\alpha_d$ | $\beta_d$ |
|---:|---:|---:|
| 5 | 2.59608 | $-0.58380$ |
| 7 | 2.81989 | $0.14856$ |

The error is given as an additive $o(1)$ because the trigonometric factor can come arbitrarily close to zero.

### 1. Changes to the formulas of the first three sections

Let $u=(u_1,\ldots,u_{d-1})$ record the multiplicities of all nonzero residues, and put $R=\sum r u_r$. Write
```math
H_{rs}=rs\bmod d,\quad b_r=r(d-r)+H_{rr},\quad
C_j(u)=\frac{u^{\mathsf T}Hu-b\cdot u+j(d-j)}{2d}.
```
In (3) use the sign $\mathbf1_{R\equiv j}-\mathbf1_{R\equiv-j}$, replace $g_r(l)$ by $d\binom l2+rl$, and take the product over all nonzero residues. We still have $`C_j(u)\ge c_d\|u\|^2-O_d(1)`$ with $c_d>0$. At a fixed rational angle $a/k$ the phases satisfy
```math
z_r^k=(-1)^{(k-1)H_{rr}}\exp(2\pi\mathrm i\,tr/d)
\quad (1\le t \lt d).
```
When $d\nmid k$, write $C_j$ as the integer $dC_j$ multiplied by the inverse $d^{-1}$ modulo $k$, then expand the sign function. Its constant Fourier coefficient vanishes, and multiplication by $k$ preserves all nonzero frequencies as nonzero. When $d\mid k$, first fix $R\equiv\pm j$ and then shift by $k$ as in Section 1. Since $d$ is an odd prime, the product phases for every nonzero residue avoid 1.

We may apply the Gaussian integral of Section 2 to each pair separately. Combine every term $c u_r u_s$ with $r<s$ in $u^{\mathsf T}Hu/(2d)$ with $\varepsilon(u_r^2+u_s^2)$ borrowed from the diagonal terms. Choose $0<2\varepsilon<c$ so that each diagonal term retains a positive remainder. Write the combination as
```math
A_+(u_r+u_s)^2-A_-(u_r-u_s)^2,\qquad
A_\pm=(c\pm2\varepsilon)/4.
```
For each pair take the contour in (5), replacing the Gaussian by $\exp(-x^2/(4w A_+)-y^2/(4w A_-))$ and normalizing so that the integral without marks is 1. Since $A_+>A_-$ we still have strict Gaussian decay. For each remaining diagonal term use an independent Gaussian contour with imaginary part a sufficiently large constant times $s$ to absorb the shift from $b\cdot u$. Equations (6) and (7) therefore apply as before, with
```math
B_d=\sqrt{\pi/(2d)},\quad \alpha_r=r/d-1/2,\quad
\mathcal J=J_0+\sum_{r=1}^{d-1}J_r,\qquad
G(z)=\exp\!\left(-\frac{(J')^{\mathsf T}HJ'}{2d}\right).
```
Here $J_r,H_r(z_r),J'_r$ are as defined in Section 2, with $B_d$ replacing $B$. The arguments for irrational angles and unbounded scaled angular displacements in Section 3 also apply.

### 2. Which angles and phases dominate?

Normalize by $d B_d\zeta(3/2)$ and write $Z=\mathcal J/(d B_d\zeta(3/2))$. Near the angle $a/k$ the maximum coefficient in the real part of the exponent is
```math
\rho(Z)=\sup_{\tau\in\mathbb R}\Re\frac Z{\sqrt{1-\mathrm i\tau}}
=|Z|\left(\max\{0,\cos(2\arg Z/3)\}\right)^{3/2}
```
with $\rho(0)=0$. Put $\varphi=\arctan\tau$ and differentiate $\sqrt{\cos\varphi}\cos(\arg Z+\varphi/2)$ to obtain this formula.

First exclude angles other than those with $k=3$. When $k=2^a d^b m$ and $(m,2d)=1$, the same proof as for (9) gives
```math
|Z|\le 2^{-3a/2}U(m)
\frac{V_d(b)+(d-1)d^{-3b/2}}d,\quad
V_d(b)=U(d^{(b-1)_+}).
```
Here $U$ has the product definition preceding (9), valid for any odd integer. When $b\ge1$ the bound is already less than $0.20$ except at $k=d$. The calculation at $k=d$ is the same as for $k=3,d=3$ and gives $Z=(1+(1/\sqrt d-1)/d^{3/2})/d<0.20$. When $b=0$ only the following small denominators might still exceed $0.208$. Those not coprime to $d$ have already been treated.
```math
k\in\{1,2,3,5,6,7,9,11,13,15,17,19,21,23,25,27,33\}.
```
This follows directly by counting prime factors. All primes from 29 onward give small enough values. For two distinct odd prime factors we need check only $3\cdot p$ with $p\le11$, since $U(5)U(7)<0.205$. A square factor and another prime factor give $U(9)U(5)<0.197$. For powers of a single prime and for even numbers the same monotonicity suffices.

For the finite sums with these $k\ne3$ we can even vary the $z_r$ independently subject to their $k$-th power relations. The table gives upper bounds on $|Z|$, maximizing over all reduced angles in each column and omitting the cases $d\mid k$ already treated.

| $d$ | $k=1,2,6$ | $k=5,7,9$ | $k=11,13,15$ | $k=17,19,21,23,25,27,33$ |
|---:|---:|---:|---:|---:|
| 5 | 0.117 | 0.193 | 0.175 | 0.159 |
| 7 | 0.108 | 0.207 | 0.181 | 0.151 |

To reproduce the table, precompute
```math
G_r(l)=\frac1{2k}\sum_{x=0}^{2k-1} e(a l g_r(x)/k),\qquad
J_r(z)=B_d\sum_{l\ge1}l^{-3/2}G_r(l)z^l ,
```
where $e(x)=e^{2\pi\mathrm i x}$ and $z_0=1$. For $1\le t<d$ the candidate phases for nonzero residues can be written as
$z_r=e((c+\delta_r)/k+tr/d)$, $0\le c<k$, with $\delta_r=0$ for odd $k$ and $\delta_r=(H_{rr}\bmod2)/2$ for even $k$. For each direction $v=e(l/64),\ 0\le l<64$ compute
```math
\frac{\Re(vJ_0)+\sum_{r=1}^{d-1}\max_c\Re(vJ_r(z_r))}
{d B_d\zeta(3/2)\cos(\pi/64)}.
```
The maximum is an upper bound for the modulus because the nearest direction has angular error at most $\pi/64$. When computing $J_r$ first sum $l^{-3/2}$ by residue classes with period $T=2kd$. For each class $h=1,\ldots,T$ sum directly from $h$ through $h+(N-1)T$. The two bounds on the remainder are
```math
\frac{2}{T\sqrt{x}}\quad\text{and}\quad
\frac{2}{T\sqrt{x}}+\frac1{x^{3/2}},\qquad x=h+NT
```
Take $N=4096$. The sum of the interval widths over all residue classes is at most $N^{-3/2}/\sqrt T$. Adding the sums also gives an interval for $\zeta(3/2)$. We can reuse the rational trigonometric bounds and square root bisection from Section 3.

### 3. Finitely many leading terms at the cube roots of unity

Take $a/k=1/3$ and $I=(2d)^{-1}\bmod3$. Write the phases as
```math
z_r=e(tr/d+l_r/3),\qquad 1\le t \lt d,\qquad
l\in -Ib+\operatorname{im}(H\bmod3).
```
Indeed, over $\mathbb F_3^{d-1}$ the linear Fourier coefficients of the quadratic phase are
```math
Q_{j,t,l}=\frac{e(-jt/d)-e(jt/d)}{d\,3^{d-1}}
\sum_{u\bmod3} e\!\left(\frac{I(u^{\mathsf T}Hu-b\cdot u+j(d-j))-l\cdot u}3\right).
```
Translation along $\ker H$ gives the stated support condition. When it holds, square the modulus of the sum above and sum by the difference of the two indices to obtain
```math
|Q_{j,t,l}|=\frac{2|\sin(2\pi jt/d)|}{d}\,3^{-\operatorname{rank}(H\bmod3)/2}.
```

Write the components of each vector $l$ in order as a string of digits. All pairs $(t,l)$ attaining the maximum $\rho$ are listed below.

| $d$ | $(t,l)$ | Common $Z$ | Maximum $\rho$ | Upper bound on all other $\rho$ |
|---:|---|---|---:|---:|
| 5 | $(1,1210),(2,1120),(3,0211),(4,0121)$ | $0.215752-0.074335\mathrm i$ | $0.219909$ | $0.205$ |
| 7 | $(2,220201),(5,102022)$ | $0.210184+0.016629\mathrm i$ | $0.210403$ | $0.195$ |

The approximations in the table have error less than $0.000003$. The values of $Z$ in each row are **exactly equal**. With period 3 the numerators of the roots used in $J_r$ are
$(3tr+d(l_r+g_r(x)))\bmod 3d$ for $x=0,1,2$. Collecting and sorting them over $r=1,\ldots,d-1$ gives respectively
```math
\begin{aligned}
d=5&:\quad 1,1,2,2,8,9,11,12,13,13,14,14,\\[0pt]
d=7&:\quad 1,1,2,2,3,4,5,6,8,9,17,17,18,18,19,19,20,20 .
\end{aligned}
```
To exclude the other phases in the table, use the following procedure.

~~~text
S = { -Ib mod 3 }
For each column v of H
    S = { (u+c v) mod 3  |  u in the previous S, c=0,1,2 }
Check that |S| is 27,81 for d=5,7 respectively
For l in S and t = 1,...,d-1
    Compute Z from the periodic sums of the preceding subsection
    Compute ρ(Z), retaining the table entries and the maximum outside the table separately
~~~

Computing $\rho$ requires no inverse trigonometric functions. Write $Z=X+\mathrm iY$ and take zero if $X\le-|Y|$. Otherwise let $c$ be the appropriate root in $[0,1]$ of $4c^3-3c=(X^2-Y^2)/(X^2+Y^2)$. For $X\ge0$ take the root in $[1/2,1]$, and for $X<0$ the root in $[0,1/2)$. Then $\rho=|Z|c^{3/2}$. We may compute at the midpoints of the intervals for the periodic sums. Since $\rho$ is a supremum of linear projections of norm at most 1, the input error is not amplified.

### 4. Terms with equal exponents do not cancel

Write $F_t=\prod_r H_r(z_r)$ and $G_t=G(z)$ only for the leading terms in the table. Replacing $t$ by $d-t$ reverses the order of the components of the corresponding $l$. Since $H_{d-r,d-s}=H_{rs}$, $b_{d-r}=b_r$ and $g_{d-r}(x)=g_r(-x)$,
```math
Q_{j,d-t,l^{\mathrm{rev}}}=-Q_{j,t,l},\qquad G_{d-t}=G_t.
```
However, $F_t$ includes endpoint terms and changes under reversal. Direct substitution in the product of Section 2 with period 3 gives

| $d$ | $t$ | $F_t$ |
|---:|---:|---:|
| 5 | 1 | $0.48441-1.49086\mathrm i$ |
| 5 | 2 | $0.76052-0.33860\mathrm i$ |
| 5 | 3 | $0.51946-0.37741\mathrm i$ |
| 5 | 4 | $1.54334+0.32805\mathrm i$ |
| 7 | 2 | $1.38934-2.03778\mathrm i$ |
| 7 | 5 | $1.75474-0.13150\mathrm i$ |

with errors below $0.00002$. Use positive $3d$-th roots as in Section 4. When $d=7$ the sum of the two terms is a nonzero factor times $F_2-F_5$, which suffices.

When $d=5$ we have $|F_1-F_4|>2$ and $|F_2-F_3|<0.26$, and the ratio of the moduli of $Q$ for the two pairs exceeds $0.6$. It remains only to check $|G_1|>|G_2|$. In the order for $t=1$ the values of $`J'_r`$ are approximately
```math
-0.1432-0.4612\mathrm i,\quad
0.0938+0.5765\mathrm i,\quad
0.0702-0.7363\mathrm i,\quad
-0.0908+0.2867\mathrm i .
```
For $`t=2`$ reorder them as $`2,4,1,3`$. An error below $`0.005`$ for each complex number suffices. Substitution into the quadratic form gives $`\log|G_1|>0.2,\ \log|G_2|<-0.1`$. To verify this, group the first $`2^{20}`$ terms of $`\operatorname{Li}_{1/2}(\lambda)`$ by period 15. Partial summation bounds the tail by $2/(|1-\lambda|\sqrt{2^{20}})$. Then multiply by $B_d$ and average over the three terms. Thus the two pairs have different moduli, so for every $j$ we have
```math
L_{d,j}:=\sum_{\text{leading terms in the table}} Q_{j,t,l}F_tG_t\ne0.
```

### 5. Complex saddle points and densities of the signs

Let $P_d=dB_d\zeta(3/2)Z$, using the common dominant value in the table for this denominator. For $E$ we still have
```math
E(\omega e^{-w})=E_d^*\,w\,\exp(J_0/\sqrt w)(1+o(1)),\qquad E_d^*\ne0 .
```
Use the logarithmic derivative as in (11). Split into three columns by $x\bmod3$ and replace $f(z)$ by $f_\lambda(z)=z\lambda/(e^z-\lambda)$, with $\lambda=\omega^{g_0(x)}$. Only for $\lambda=1$ do we have $f_\lambda(0)=1$. The other values are 0. Of the three columns beginning at $x=2,3,4$, the last two have $\lambda=1$, so the endpoint corrections sum to $(1/2-5/6)+(1/2-7/6)=-1$. Thus the logarithmic derivative times $w$ is $-J_0/(2\sqrt w)+1+O(\sqrt s)$. The remainder is integrable on the logarithmic scale, giving a finite logarithmic constant whose exponential is nonzero.

Take the principal value $`w_*=(P_d/(2h))^{2/3}`$ and integration radius $`e^{-s}`$, with $`s=\Re w_*>0`$. The maximum real part occurs at $`w=w_*`$, corresponding to $`\tau=-\tan(2\arg P_d/3)`$. The strict gap above and the subsequence argument of Section 3 restrict the integral to neighborhoods of this saddle and its conjugate. Locally set $`w=w_*-\mathrm i\theta`$. Then
```math
hw+P_d/\sqrt w=3hw_*-\frac{3h}{4w_*}\theta^2+O(h|\theta|^3/|w_*|^2).
```
Take $|\theta|\le\varepsilon s$. The real part of the quadratic term gives strictly negative Gaussian decay, and a small fixed $\varepsilon$ suffices to absorb the remainder. Integrating and adding the conjugate contribution gives (13), where
```math
\alpha_d+\mathrm i\beta_d=3(P_d/2)^{2/3},\qquad
C_{d,j}=\frac{E_d^* L_{d,j} P_d}{\sqrt{3\pi}} .
```

Finally, split any arithmetic progression further modulo 3. The term $-2\pi h/3$ in the phase becomes constant, and the remaining $\beta_d h^{1/3}$ is uniformly distributed modulo $2\pi$. For a direct proof divide $|\beta_d|h^{1/3}$ into full periods of length $2\pi$. Solving for $h$ gives a cubic function. In period $n$ the number of terms in a given subinterval differs from its length proportion times the full period count by $O(n+1)$, while the full period contains $\asymp n^2$ terms. The final incomplete period accounts for only a fraction $o(1)$. This proves uniform distribution. First omit phases where the cosine has absolute value below $\varepsilon$ and then let $\varepsilon\downarrow0$. Formula (13) gives the stated densities.

For a common denominator $W=2dh-j(d-j)$. Only $j$ and $d-j$ can share a residue class modulo $2d$ because $d$ is an odd prime. The other classes, ordered by $W$, have finitely many fixed positive spacings, so interpolation across residues eventually separates them strictly. Mirror coincidences account for only $o(H)$ terms. Thus the first $H$ levels give $dH+o(H)$ distinct counts.

## 7. The three-step cycle for denominator √6 despite a phase equal to 1

There are two mirror pairs here. As in the preceding section define $D_{6,1}=A_{6,1}-A_{6,5}$ and $D_{6,2}=A_{6,2}-A_{6,4}$. The signs are as follows.

| For sufficiently large $h$ | $h\equiv0\bmod3$ | $h\equiv1\bmod3$ | $h\equiv2\bmod3$ |
|---|---|---|---|
| $D_{6,1}(h)$ | Positive | Negative | Positive |
| $D_{6,2}(h)$ | Negative | Negative | Positive |

Thus for this denominator the first $H$ levels give $6H+O(1)$ distinct counts. Indeed, $-j(6-j)\bmod12$ takes the values $0,7,4,3$ for $j=0,1,2,3$ respectively, and interpolation across residues again orders the distinct classes.

### 1. Identifying all potentially contributing phases

Use the notation of Section 6 with $d=6$. All diagonal terms of the quadratic form are still strictly positive and zero cross terms require no treatment. Write $U_{rs}=\lfloor rs/6\rfloor$, using $U$ for the matrix when no single-variable function is intended, and let
```math
B(u)=-\tfrac12 u^{\mathsf T}Uu+\tfrac12\sum_r U_{rr}u_r,\quad
C_j(u)=B(u)+\frac{R^2-6R+j(6-j)}{12},\qquad R=\sum r u_r .
```
The quantity $B(u)$ is always integral. For a reduced angle $a/k$ first expand
```math
f(R)=(\mathbf1_{R\equiv j}-\mathbf1_{R\equiv-j})
e\left(\frac{a(R^2-6R+j(6-j))}{12k}\right)
```
with period $6k$, where all congruences here are modulo 6. A frequency $\nu$ in the support must satisfy $3\nmid\nu$. If $3\mid k$, translating $R\mapsto R+2k$ within each sign component shows that $\nu\equiv\pm aj\bmod3$. If $3\nmid k$, pair $R$ with $R'=R+2kx$, taking $kx\equiv-R\bmod3$ with $x$ unique modulo 3. The two points have the same parity and opposite residues modulo 3, hence opposite signs. The exponent difference $ax(R+kx-3)/3$ is integral. For a frequency divisible by 3 the Fourier factors also agree, so the terms cancel.

Next expand $e(aB(u)/k)$. Shifting $u_r$ by $k$ gives the multiplier $(-1)^{(k-1)U_{rr}}$, so the candidate phases satisfy
```math
z_r^k=(-1)^{(k-1)U_{rr}}\, e(\nu r/6),\qquad
\nu\bmod6\in\{1,2,4,5\}. \tag{14}
```
Only the product for $r=3$ can have phase 1.

Even with such a phase, the **upper bound** corresponding to (8) still holds. Specifically, for fixed $a/k$ and bounded $\tau$, the logarithm of the modulus of each twisted term, including $E$, is at most
```math
\Re(\mathcal J/\sqrt w)+o(s^{-1/2}),\qquad \mathcal J=J_0+\sum_rJ_r.
```
In the Gaussian integral of Section 6 first restrict all real contour parameters to $O(s^{1/8})$. The Gaussian bound makes the outside contribution exponentially small. Inside, each product argument has modulus at most $e^{-s/2}$ and tends to the original root of unity. Use the logarithmic series method of Section 3, taking the limit for fixed $l$ and then bounding the tail. The term with $x=0$ contributes only $O(\log(1/s))$. Thus (6) is unnecessary at a singularity.

Use $6B_6\zeta(3/2)$ as the unit below. For $k=2^a3^b m$ with $(m,6)=1$ the same quadratic sum estimates give
```math
|Z|\le W_2(a)U(m)
\frac{2V_3(b)+4\cdot3^{-3b/2}}6,
```
```math
W_2(a)=2^{-3a/2}+
\frac{1-2^{-3/2}}2\sum_{\ell=0}^{a-1}2^{-3\ell/2+(1-a+\ell)/2}.
```
Here $U(m)$ is still the scalar product of factors defined in Section 3. To check the factor at 2 note that $g_r(x)=3x^2+(r-3)x$. If the 2-part of the reduced denominator is $2^v$ with $v\ge1$, shifting by $2^{v-1}$ shows that for $v=1$ only even $r$ can give a nonzero sum, and for $v\ge2$ only odd $r$ can do so. The surviving modulus is $2^{(1-v)/2}$. To obtain it expand the squared modulus. The inner linear sum allows only differences $0,2^{v-1}$. Each parity group contains one residue with $3\mid r$ and two with $3\nmid r$. Factoring the quadratic sum over coprime moduli and averaging by the 2-adic valuation of $l$ gives the formula above.

The values $W_2(1),W_2(2),W_2(3),W_2(4)$ are respectively less than $0.677,0.468,0.328,0.230$ and decrease thereafter. Together with the bounds in Section 3 this leaves only
```math
k=1,2,3,4,5,6,7,8,10,11
```
to consider. Except for $k=3$, sum over the same 64 directions as in Section 6, replacing the candidate phases for nonzero residues by
$z_r=e((c+\delta_r+\nu r/6)/k)$, where $\delta_r=((k-1)U_{rr}\bmod2)/2$ and $0\le c<k$. In the order $k=1,2,4,5,6,7,8,10,11$ this gives upper bounds
```math
0.195,\ 0.256,\ 0.231,\ 0.225,\ 0.234,\ 0.191,\ 0.212,\ 0.175,\ 0.177.
```
For $k=3$ we have $g_r(x)\equiv rx\bmod3$, so except for $r=0,3$ all residues satisfy $G_r(l)=\mathbf1_{3\mid l}$. The maximum then requires even $\nu$ and $z_3=1$, and its normalized value is $0.30622034\ldots$. Every other choice gives modulus below $0.182$, again verifiable by periodic summation. Together with Section 3 this leaves only the two major arcs near $\omega,\overline\omega$.

### 2. Extracting the finite coefficients apart from a common factor

Take $a/k=1/3$. Use $\sigma=\pm1$ to specify $R\equiv\sigma j\bmod6$, choose $`B\in\{1,2\}`$ satisfying $B\equiv-\sigma j\bmod3$, and set $\delta_\sigma=0$ or $j$ according as the sign is positive or negative. Write
```math
z_r=e(Br/9+l_r/3),\qquad l_r\in\{0,1,2\},\qquad l_3\equiv-B\bmod3 .
```
On the major arc the Fourier coefficients of these phases are
```math
Q_{\sigma,l}=\frac{\sigma}{2\cdot3^5}e(\delta_\sigma/3-B\sigma j/9)
\sum_{\substack{u\in\{0,1,2\}^5\\ R\equiv\sigma j\bmod3}}
e((B(u)-l\cdot u)/3). \tag{15}
```
Indeed, first compute frequency $\nu$ of $f$ on $R=\sigma j+6n$ for $n=0,1,2$. The coefficient is $\sigma e(\delta_\sigma/3-\nu\sigma j/18)/6$ when $\nu\equiv\sigma j\bmod3$ and zero otherwise. Retain the even frequencies, write $\nu=2B+6c$, and sum over $c\bmod3$. This gives exactly the restriction and the factor 3 in (15).

Write $`I=\{1,2,4,5\}`$,
```math
L_j=\sum_{\sigma,l}Q_{\sigma,l}\prod_{r\in I}H_r(z_r).
```
Use period 3 for $H_r$. In direct substitution into (15) there are only $3^4$ choices of $l$ for each sign and $3^4$ terms in each inner sum. To reproduce the calculation, for $r\in I$ and $x=0,1,2$ put $m=(Br+3l_r+3rx)\bmod9$ and include the factor
$(1-e(m/9))^{-1/2+(x+r/6-1/2)/3}$. Use positive eighteenth roots as in Section 4. This gives the following table, with error below $0.00001$ in each entry.

| $j$ | $\Re L_j$ | $\Im L_j$ | $\Re(\omega^{-1}L_j)$ | $\Re(\omega^{-2}L_j)$ |
|---:|---:|---:|---:|---:|
| 1 | $0.029524$ | $-0.098173$ | $-0.099782$ | $0.070259$ |
| 2 | $-0.070259$ | $-0.074655$ | $-0.029524$ | $0.099782$ |

We now show that coefficient extraction contributes a common positive factor to all these terms, so the signs are indeed given by the table.

### 3. Isolating the residue with phase 1

Let $M=u_3$ and $J_0=A/\sqrt3$. Near the major arc $z_3=1$ and $g_3(x)=3x^2$. Write
```math
Z_3(e^{-\eta},w)=\prod_{x\ge0}(1-e^{-\eta-3wx^2})^{-1}
=\sum_{M\ge0}e^{-\eta M}S_M(w).
```
Here the second argument of $Z_3$ is $w$. Expanding $C_j$, the part depending on $M$ is
```math
M^2/4-M+M(u_1+u_5)/2 .
```
Thus for fixed $M$ we need apply the Gaussian expansion of Section 6 only to the four remaining residues, multiplying each of $z_1,z_5$ by $e^{-wM/2}$.

Let $`v_r=J'_r=B_6\operatorname{Li}_{1/2}(z_r^3)/\sqrt3`$ for $r\in I$. The four values of $z_r^3$ are $\omega^B,\omega^{-B},\omega^B,\omega^{-B}$ in order. Define
```math
\begin{aligned}
P_b&=J_0+\sum_{r\in I}J_r
=\frac A{\sqrt3}\left(1+\frac{2(1/\sqrt3-1)}{3^{3/2}}\right)>0,
& P_6&=P_b+\frac A{\sqrt3},\\[0pt]
\gamma&=(v_1+v_5)/2,\qquad
&G&=\exp(-v^{\mathsf T}H_{I,I}v/12).
\end{aligned}
```
These quantities are independent of $\sigma,l,j$. We have real $\gamma$ and $G>0$ because conjugation corresponds to reversal of the residues, which leaves the matrix invariant.

Fix a large constant $K$. For $0\le M\le K s^{-2/3}$ we have $sM=O(s^{1/3})$. Expanding this extra shift in (6) gives a correction $-\gamma\sqrt w M$ to the principal exponent with remainder $O(s^{3/2} M^2)=o(1)$. The linear coefficients of the original Gaussian integral change by only $O(sM)=o(1)$, so (7) still holds uniformly. We also have $E(\omega e^{-w})\sim(3w/(2\pi))e^{J_0/\sqrt w}$. Combining these gives the following contribution to the generating function on the major arc,
```math
\frac{3w}{2\pi}e^{P_b/\sqrt w}
\sum_{0\le M\le K s^{-2/3}}
e^{-w(M^2/4-M)-\gamma\sqrt w M}S_M(w)
\bigl(G L_j+o(1)\bigr). \tag{16}
```
The error lies **inside** the sum. Below we handle it by an integrable bound on the absolute value. We need this formula only on a fixed small interval $|\tau|\le\varepsilon$.

### 4. Choosing a real parameter and controlling all tails

Take real $\eta>0$ and let the $n_x$ be independent geometric random variables starting at zero with common ratio $e^{-\eta-3sx^2}$ for each respective index. Set
```math
M=\sum_{x\ge0}n_x,\qquad V=\sum_{x\ge0}3x^2n_x,\qquad m_s=\mathbb E_s M.
```
Determine $\eta$ by
```math
\eta+s-\gamma\sqrt s=sm_s/2. \tag{17}
```
The left side increases and the right side decreases strictly from infinity to zero, so the solution is unique and continuous. Let $c=(\pi/(4\sqrt3))^{2/3}$. Integral comparison on the scale $s^{1/3}x$ gives, for $\eta=c' s^{1/3}$,
$s^{2/3}m_s\to\int_0^\infty(c'+3u^2)^{-1}du=\pi/(2\sqrt{3c'})$. First bound the solution using values of $c'$ on either side of $c$, then substitute in (17) to obtain
```math
\eta\sim c s^{1/3},\qquad m_s\sim 2c s^{-2/3}.
```
Define the positive number
```math
T_s=Z_3(e^{-\eta},s)e^{s m_s^2/4}.
```
The real weights grouped by $M$ satisfy the exact identity
```math
e^{-s(M^2/4-M)-\gamma\sqrt s M}S_M(s)
=T_s\,e^{-s(M-m_s)^2/4}\Pr_s(M).
\tag{18}
```
and $\log T_s=J_0/\sqrt s+O(s^{-1/3})$. Indeed, the logarithm of the product differs from the integral by $O(\log(1/\eta))$, and setting $\eta$ to zero in the integral changes it by $O(\sqrt{\eta/s})$, as bounded by $`\int_0^\infty\log(1+\eta/(3s x^2))\,dx`$.

Let $\theta=s\tau$ and $w=s-\mathrm i\theta$. Since $|S_M(w)|\le S_M(s)$ and $\gamma$ is real, in the range of (16) the additional modulus factor is at most
$\exp(C\sqrt s M\tau^2)\le\exp(C_K s^{-1/6}\tau^2)$. We have $P_b>0$, so the modulus of the prefactor relative to its central value is at most $\exp(-c_1s^{-1/2}\tau^2)$. Thus the absolute value of (16) is at most
```math
C s e^{P_b/\sqrt s}T_s\exp(-c_2\theta^2/s^{5/2}). \tag{19}
```

We still need to show that terms with $M>K s^{-2/3}$ are negligible. First fix small $\delta>0$. When $K s^{-2/3}<M\le\delta/s$ the extra shift remains in the smooth neighborhood of (6), so bounded first derivatives control the change in the exponent by $O(\sqrt s M)$. Removing the common factor $Cs e^{P_b/\sqrt s}$, the sum of absolute values over this range is at most
```math
\sum_{M>K s^{-2/3}} S_M(s)\exp(-sM^2/4+O(\sqrt s M))
\le T_s\sup_{M>K s^{-2/3}}
\exp(-sM^2/4+O(\sqrt s M)+\eta M).
```
Since $\eta=O(s^{1/3})$, choosing $K$ sufficiently large bounds this by $T_s e^{-c_3 s^{-1/3}}$. When $M>\delta/s$ use directly the real decay from $M^2/4$ and absolute upper bounds for the remaining products. Specifically, first use the Cauchy bound at radius $e^{-s}$ for each multiplicity, then use the diagonal terms to control the multiplicities. This gives $e^{-c_4/s+O(s^{-1/2})}$. Thus in the integral all these tails are smaller than the principal scale in (19) by an arbitrary polynomial factor.

### 5. Why is the final integral positive?

The joint central limit is
```math
\left(s^{1/2}(M-m_s),\ s^{5/4}(V-\mathbb E_s V)\right)
\Longrightarrow
N\!\left(0,\operatorname{diag}\left(1,\frac{3J_0}4\right)\right).
```
For $M$ again use $s^{1/3}x$ as the integration variable to obtain $`s\operatorname{Var}_s M\to\int_0^\infty(c+3u^2)^{-2}du=1`$. For $V$ use $\sqrt{3s}x$, giving $\mathbb E_s V\sim J_0 s^{-3/2}/2$ and $`s^{5/2}\operatorname{Var}_s V\to3J_0/4`$. These integrals follow by termwise integration of the geometric series. The original covariance is $O(s^{-1}m_s)=O(s^{-5/3})$ because $v e^v/(e^v-1)^2\ll 1/(e^{v/2}-1)$ and halving the parameter still gives expected multiplicity $O(m_s)$. After rescaling the covariance is $O(s^{1/12})$. The third absolute central moment of an individual geometric variable is $O(e^{-v}/(1-e^{-v})^3)$. After summation the two sums of scaled third moments are $O(s^{1/6})$ and $O(s^{1/4})$ respectively, which suffices for joint convergence.

For a given large $h$ choose small $s>0$ satisfying
```math
h=\frac{P_b}{2s^{3/2}}+\mathbb E_s V+
\frac{m_s^2}4-m_s+\frac{\gamma m_s}{2\sqrt s}. \tag{20}
```
The right side is continuous and asymptotic to $P_6/(2s^{3/2})$, so such a choice exists and $s\sim(P_6/(2h))^{2/3}$. We retain all the terms of (20) to cancel the linear phase in the integral.

In coefficient inversion take $\theta=s^{5/4}x$. For fixed $x$ restore the joint distribution using (18). The extra phase factor in $S_M(w)$ relative to $S_M(s)$ is the conditional expectation of $e^{\mathrm i\theta V}$ given $M$. The remaining phase involving $M$ is
```math
\theta\left(M^2/4-M+\gamma M/(2\sqrt s)\right)+o(1).
```
The square root expansion has remainder $O(\theta^2 M/s^{3/2})=o(1)$. In any window $M-m_s=O(s^{-1/2})$ with a fixed implied constant, replacing $M$ in parentheses by $m_s$ gives a phase error $O(s^{1/12})$. Taking the constant sufficiently large makes the outside contribution small by (18).

After (20) cancels the linear phase, the quadratic term in $e^{hw+P_b/\sqrt w}$ contributes $e^{-3P_b x^2/8}$. The joint central limit supplies the further factor
```math
\mathbb E_s\!\left[e^{-s(M-m_s)^2/4}
e^{\mathrm i x s^{5/4}(V-\mathbb E_s V)}\right]
\longrightarrow \sqrt{2/3}\,e^{-3J_0 x^2/8}.
```
Their product is a strictly positive Gaussian function. Applying dominated convergence by (19) and adding the conjugate arc finally gives
```math
\boxed{\displaystyle
D_{6,j}(h)=
\frac{3s^{9/4}G\sqrt{2/3}}{\pi\sqrt{2\pi(3P_6/4)}}
\,e^{hs+P_b/\sqrt s}T_s
\left(\Re(\omega^{-h}L_j)+o(1)\right).}
```
The common factor is positive, proving the sign table. Thus for all denominator parameters $3,5,6,7$ the indices of equality in every mirror pair have density zero, and for $3,6$ there are only finitely many. Coincidences between counts for different denominators lie outside the scope of this result.
