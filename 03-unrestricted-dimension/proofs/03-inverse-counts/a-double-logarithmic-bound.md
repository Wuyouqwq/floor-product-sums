# A double-logarithmic bound on finite multiplicity

Let $N(M)$ count the exact optimizers with $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. For a positive integer $r$ write $`\mu(r)=\#\{M\ge1:N(M)=r\}`$. Here we count over all plateaus together.

**Main result.** Write $B=1+\log\log(3r)$. For every $r$ for which $\mu(r)$ is finite we have $\mu(r)=O(B^2\log(2B))$, as shown in (12). [Exact computation](upper-bounds-on-finite-multiplicities.md) gives a maximum finite value of 3 for $\mu(r)$ over $r\le P(2000)$. Our bound applies to larger $r$ as well, but still grows with $r$. The existence of a uniform constant remains open.

**A simpler bound.** There is an absolute constant $K$ such that each positive integer $r$ satisfies
```math
\boxed{\quad \mu(r)<\infty\quad\Longrightarrow\quad
\mu(r)\le K\bigl(1+\log\log(3r)\bigr)^3 .\quad} \tag{1}
```
More strongly, even after dropping the minimum-sum condition, the number of integer solutions of
```math
 P(h)+Q(L)=r,\qquad h\ge0,\quad L\ge-1 \tag{2}
```
satisfies the bound on the right without assuming $\mu(r)$ finite. Here $P(h)$ counts partitions into positive triangular numbers, and $Q(L)$ is the count correction on an integer plateau. To recover an actual target, take $k=2h-L$ and check $g(\binom k2-h)=k$. Equation (2) omits this step.

Why does this relaxation suffice? The [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md) places counts occurring infinitely often in the 24 stable columns. When $\mu(r)$ is finite these sources are already excluded. By Section 1 of the [classification of the remaining sources](upper-bounds-on-finite-multiplicities.md), at most $O(1)$ terms lie outside (2), including the special correction for optimizers off the lattice with denominator √2. If $\mu(r)=\infty$, the stable columns can still give the same $r$ repeatedly, so the bound on solutions of (2) cannot bound $\mu(r)$.

The [fixed-degree proof](upper-bounds-on-finite-multiplicities.md) gives $O_\epsilon((\log r)^\epsilon)$ for every fixed $\epsilon>0$. Its constant has uncontrolled dependence on $\epsilon$, so we cannot simply let $\epsilon$ decrease with $r$. Here the degree of the auxiliary polynomial grows with $r$. The first three sections are common to both proofs. First we interpolate the discrete counts by analytic functions with exponentially small error. Then an integer determinant confines the lattice points in each short interval to a low-degree algebraic curve.

- Section 4 gives a shorter proof of (1) using just one complex period and complex analysis in one variable.
- Sections 5 and 6 start afresh from the end of Section 3 and use both periods of the curve $e^w+e^z=1$ to obtain (12). The lemma on the complex curve can be read independently.

## 1. Restricting attention to indices near the two endpoints

In what follows let $r\to\infty$ and write
```math
 T=(\log r)^2,\qquad b=\lceil\log T\rceil,\qquad
 A=\frac{\sqrt\pi}2\zeta(3/2),\qquad C=3(A/2)^{2/3}.
```
The case $L=-1$ contributes only $O(1)$ solutions. Split the rest by writing $L=2n+\epsilon$, with $`\epsilon\in\{0,1\}`$ denoting parity only. In each resulting column an increase of 1 in $n$ increases $W$ by exactly $2d$. Equivalently, at fixed residue multiplicities the energy increases by 1. By Section 2 of the [lattice representation of the correction](counts-that-occur-twice.md), the columns $S$ and their lattice counts $`S^*`$ are as follows.
```math
\begin{array}{c|c|c|c}
 S(n)&d&W(n)&S^*(n)\\ \hline
 P(n)&1&2n&B_{1,0}(2n)\\[0pt]
 Q(2n+\epsilon)&4&8n+4\epsilon&B_{4,\,2\epsilon}(8n+4\epsilon)
\end{array}
```
The lattice for $d=4$ excludes all-even numerators. Both rows satisfy $`S(n)=S^*(n)(1+O(e^{-c n^{1/3}}))`$ because the number of partitions subtracted in the second row is at most $\exp(C(2n+\epsilon)^{1/3})$. The fixed constant $c>0$ may vary from one occurrence to another below.

By (1) and (3) of Section 1 of [Ratios of adjacent lattice counts](../../03-growth-and-records/adjacent-ratios-and-records.md), writing $c_d=C(2d)^{1/3}$ gives
```math
 \log S(n)=c_d n^{1/3}+O(n^{2/9}),\qquad
 \log\frac{S(n+1)}{S(n)}\sim\frac{c_d}3 n^{-2/3}.
```
Thus each column eventually increases strictly and every value has uniformly bounded multiplicity. Choose the endpoint $N$ so that $S(N)\le r<S(N+1)$. Uniformly for $r/T^2\le S(n)\le r$ we have
```math
 n\sim c_d^{-3}T^{3/2},\qquad
 T\log\frac{S(n+1)}{S(n)}\longrightarrow c_d^3/3,\qquad
 |n-N|\ll Tb . \tag{3}
```
The last estimate follows by summing the logarithmic increments. If the smaller summand in (2) is at most $r/T^2$, the other lies in $[r-r/T^2,r]$ with spacing $\asymp r/T$. Each column offers at most one choice for the latter, so there are only $O(1)$ such solutions. Split the remaining solutions according to which summand is smaller. We always denote the chosen ordering by $S_1(n_1)\le S_2(n_2)$.

## 2. Interpolation with exponentially small error on a large complex disk

For each column and its endpoint $N$ there is a function $U$ analytic on $|x|\le b^4$ and real on the real axis, and a parameter $\alpha$ tending to a positive constant, such that
```math
\begin{aligned}
 U(x)&=\alpha x+o(1) &&(|x|\le b^4),\\[0pt]
 U((n-N)/T)&=\log(S(n)/r)+O(\delta)
 &&(r/T^2\le S(n)\le r),\\[0pt]
 \delta&=\exp(-c T^{1/6}).
\end{aligned} \tag{4}
```
The term $o(1)$ above is uniform over the entire complex disk. We require greater accuracy than an expansion of any fixed order provides, so we use the integral in the proof of the adjacent ratio estimate directly.

Let $`W=W(N),\,t=(A/(2W))^{1/9}\asymp T^{-1/6}`$ and take $\alpha=2d Tt^6\to c_d^3/3$. Use the notation of (2) through (9) in Section 1 of the [proof of the adjacent ratio estimate for lattice counts](../../03-growth-and-records/adjacent-ratios-and-records.md). Fix the multiplicity vector $m$ for the nonzero residues. When the column index changes from $N$ to $N+k$ the residue condition stays the same and the required energy changes from $E$ to $E+k$. Retain only
```math
 \|t^4m-y^*\|\le D\sqrt t .
```
For $d=1$ the vector is empty. Take $D$ to be twice the sufficiently large constant of that proof. Then for any integer shift $|k|\ll Tb$ the discarded proportion is still $O(e^{-c/t})$. Indeed, the parameter $t'$ at the new endpoint satisfies $t'/t=1+O(bT^{-1/2})=1+o(\sqrt t)$, so the region retained here contains the region needed at the new endpoint.

For each retained $m$ adjust the means of the energy and multiplicities to $(E,m)$, with energy parameter $\sigma_m=2dt^6(1+O(t))$. Let $\varphi_m(s,z)$ be the centered characteristic function, where $s$ is the energy frequency and $z$ the multiplicity frequency. Integrate with normalized measure $d\nu$ on $[-\pi,\pi]^d$. Write $`I_m=\int\varphi_m\,d\nu`$ and $D_t=t^{15/2+3(d-1)}$. By (8), (9) there and the subsequent lower bound on the central probability, uniformly we have
```math
 I_m\gg D_t,\qquad \int|\varphi_m|\,d\nu\ll D_t,\qquad
 \int_{|s|>t^7}|\varphi_m|\,d\nu\ll e^{-c/t}.
```
For the last bound use $s^2t^{-15}>t^{-1}$ when $t^7<|s|\le t^6$. Higher frequencies contribute even less. If $\pi_m$ is the fraction of $`S^*(N)`$ contributed by this multiplicity level, then after a shift $`k`$ the count for the level divided by $`S^*(N)`$ is exactly
```math
 \frac{\pi_m}{I_m}\int\varphi_m(s,z)e^{(\sigma_m-is)k}\,d\nu .
```
This follows by undoing the geometric distribution weights and applying Fourier inversion.

On the retained levels define
```math
 R(x)=\sum_m\frac{\pi_m}{I_m}
 \int_{|s|\le t^7}\varphi_m(s,z)
 e^{(\sigma_m-2dt^6-is)Tx}\,d\nu .
```
The coefficient of $x$ in the exponent is $O(t)$, and $\sum_m\pi_m=1+O(e^{-c/t})$. Hence on $|x|\le b^4$,
```math
 R(x)=1+O(t|x|+e^{-c/t}).
```
For the integer $n=N+k$ of (3), the tail integral bound and the discarded proportion above give
```math
 \frac{S^*(n)}{S^*(N)}e^{-\alpha k/T}=R(k/T)+O(e^{-c/t}).
```
Here $k/T=O(b)$. Normalization amplifies the error by at most $e^{O(b)}$, which we can absorb by decreasing $c$. Thus
```math
 U(x)=\log(S^*(N)/r)+\alpha x+\log R(x)
```
satisfies (4), with the analytic branch of the logarithm near 1. Real values on the real axis follow from conjugate symmetry under reversal of the frequencies. The constant term $`\log(S^*(N)/r)=O(T^{-1})`$ follows from (3).

On $|x|\le b^4/2$ the Cauchy estimates give $U'(x)=\alpha+o(1)$. Integrating along line segments shows that $U$ is injective and that the ratio of image distance to original distance has fixed positive upper and lower bounds. Comparing $U(x)-w$ with $\alpha x-w$ on the boundary of this disk shows that its image contains $|w|\le b^3$. Thus the inverse $X$ is analytic on the latter disk and satisfies
```math
 X(w)=w/\alpha+o(1),\qquad
 |X(w)-X(w')|\asymp |w-w'| . \tag{5}
```

## 3. An integer determinant on each short interval

Denote the inverse functions of the two columns by $X,Y$ and their endpoints by $N_1,N_2$. For each solution write
```math
 x=(n_1-N_1)/T,\qquad y=(n_2-N_2)/T,\qquad w=U_1(x).
```
On $\Re w<0$ take
```math
 Z(w)=\log(1-e^w)=-\sum_{\ell\ge1}e^{\ell w}/\ell .
```
This function is uniformly bounded on $\Re w\le-1/4$ and has period $2\pi i$. By $S_1(n_1)+S_2(n_2)=r$ and (4), (5),
```math
 -3b\le w\le-1/2,\qquad
 x=X(w),\qquad y=Y(Z(w))+O(\delta). \tag{6}
```
Since both columns increase strictly in the range used, the first indices of the solutions are distinct. Thus the real numbers $w$ have pairwise spacing $\gg 1/T$.

Divide the range into intervals $s\le-w\le 2s$ for $s=1/2,1,2,4,\ldots$ up to $s\le3b$. Subdivide each interval into $M$ equal parts, where $M$ is a sufficiently large fixed integer. We prove that each subinterval contains at most $O(b^3/s)$ solutions.

Take all monomials $x^p y^q$ of degree at most $b$ and write
```math
 m=(b+1)(b+2)/2,\qquad
 U_*=\sum_{p+q\le b}(p+q)=b(b+1)(b+2)/3,\qquad V_*=m(m-1)/2 .
```
If there are fewer than $m$ solutions the desired bound already holds. Otherwise choose any $m$ solutions and form the integer determinant
```math
 \mathcal D=\det\big((n_1-N_1)^p(n_2-N_2)^q\big)
 =T^{U_*}\det(x^p y^q).
```
Each row corresponds to one solution. View the columns of the determinant on the right as function values at the real nodes $w$. By (6) they differ from the analytic functions
```math
 X(w)^pY(Z(w))^q
```
by at most $\delta\exp(O(b\log b))$. On a complex disk of radius $s/4$ centered at any point of the subinterval, these functions are bounded by $\exp(O(b\log b))$. The Cauchy estimates and the mean value theorem for divided differences therefore bound their real divided differences of order $j$ by $\exp(O(b\log b))(4/s)^j$. For $0\le j<m$ replacing the analytic values by the actual column entries introduces an error of only
```math
 \delta\exp(O(b\log b))(j+1)(O(T))^j
```
since every node difference has magnitude at least a constant times $1/T$. This error is smaller than the preceding bound and can be absorbed into it.

Replace successive rows by divided differences on the first $1,2,\ldots,m$ nodes, factoring out the product of all node differences, of absolute value at most $`(s/M)^{V_*}`$. Expanding the remaining determinant over permutations gives
```math
 |\mathcal D|\le T^{U_*}(4/M)^{V_*}\exp(O(mb\log b))<1.
```
The last step uses $`U_*\log T/V_*\le 8/3`$ and $`mb\log b=o(V_*)`$, and we may take $M=1000$. Thus the determinant vanishes for any $m$ rows. All points lie on a common real algebraic curve $F(x,y)=0$ of degree at most $b$. Normalize the maximum absolute coefficient to 1.

## 4. Bounding the number of points on one auxiliary curve using a complex period

Write
```math
 G(w)=F\big(X(w),Y(Z(w))\big).
```
At the node of each solution in the subinterval, (6) gives $|G(w)|\le \delta\exp(O(b\log b))$. Take
```math
 R=1000b^2,\qquad \rho=R-1/4,\qquad
 \mathcal B=\{w:|w+R|<\rho\}.
```
For sufficiently large parameters the closed disk lies in $\Re w\le-1/4,\ |w|\le b^3$. By (5) and boundedness of $Z$, throughout the closed disk
```math
 |G(w)|\le\exp(C_1 b\log b) . \tag{7}
```

Suppose this subinterval contains at least $N=\lceil H b^3/s\rceil$ solutions, with $H$ a large constant to be chosen. Pick any $N$ corresponding nodes $z_\ell$ and interpolate $G(z_\ell)$ by a polynomial $J$ of degree less than $N$. In the Lagrange formula the numerator factors have magnitude at most $2R$ and the denominator factors at least a constant times $1/T$, so
```math
 \max_{\overline{\mathcal B}}|J|
 \le \delta\exp\big(O(b\log b+N\log(RT))\big)
 \le \delta^{1/2}. \tag{8}
```
Here we first fix $H$ and then take $r$ sufficiently large, with $N=O_H(b^3)$. Thus $G-J$ has $N$ genuine zeros. Within the disk divide it by the following factor for each zero,
```math
 B_z(w)=\frac{\rho(w-z)}{\rho^2-(w+R)\overline{(z+R)}} .
```
Each factor has modulus 1 on the boundary circle, and the quotient is analytic in the disk. The maximum modulus principle and (7), (8) give
```math
 |G(w)|\le\delta^{1/2}
 +2\exp(C_1 b\log b)\prod_{\ell=1}^N |B_{z_\ell}(w)| . \tag{9}
```

Now take $b+1$ points separated by integer multiples of the period,
```math
 w=-u+2\pi i j,\qquad 0\le j\le b,\qquad
 \log b\le u\le\log b+1 .
```
For fixed $u$ these points have exactly the same second coordinate. They lie in the disk, and each $z=z_\ell$ satisfies
```math
 1-|B_z(w)|^2=
 \frac{(\rho^2-|w+R|^2)(\rho^2-|z+R|^2)}
 {|\rho^2-(w+R)\overline{(z+R)}|^2}
 \gg \frac{s\log b}{b^2}. \tag{10}
```
More precisely the first parenthesis is $2R(u-1/4)-u^2-(2\pi j)^2+1/16\gg R\log b$, the second is $\gg Rs$ by $s\le-z\le2s$, and the denominator is $O(R^2b^2)$. By (9) and (10), given any prescribed large constant $C_2$ we may take $H$ sufficiently large to ensure
```math
 |F(X(-u+2\pi i j),Y(Z(-u)))|\le\exp(-C_2 b\log b)
 \tag{11}
```
at all these points.

This contradicts the normalization of $F$. To track the losses write $F(x,y)=\sum_{p=0}^b F_p(y)x^p$. Fix $u$. The $b+1$ horizontal coordinates above have modulus $O(b)$ and by (5) their pairwise distances have a fixed positive lower bound. Lagrange interpolation in $x$ gives, by (11),
```math
 |F_p(Y(Z(-u)))|\le\exp(-C_2 b\log b+O(b\log b)).
```
Indeed, the sum of absolute coefficients of each interpolation basis polynomial is at most the product of the sums of absolute coefficients of its factors. Now take $u=\log b+k/b$ for $0\le k\le b$. These $b+1$ vertical coordinates are bounded in modulus and have pairwise distances $\gg b^{-2}$, by $dZ(-u)/du=1/(e^u-1)\asymp1/b$ and (5). Interpolating a second time in $y$ shows that every coefficient of every $F_p$ still has absolute value at most
```math
 \exp(-C_2 b\log b+O(b\log b)).
```
The constants implicit in both interpolations are independent of $C_2,H$. Taking $C_2$ sufficiently large and then choosing $H$ makes the maximum absolute coefficient less than 1, a contradiction.

Thus each subinterval has at most $O(b^3/s)$ solutions. The number of subdivisions of each interval is fixed and $\sum_{s=1/2,1,2,4,\ldots}s^{-1}=4$, giving a sum of $O(b^3)$. Considering both possible orderings of the summands and combining the estimates for the two parity columns gives (1).

The third power in the bound comes from losses in two estimates. After choosing $b\asymp\log T$ to make the integer determinant vanish, we need the analytic function to be sufficiently small at points up to $b$ periods apart. Formula (10) retains at least a constant times $s\log b/b^2$ for each zero, while the two interpolations together require us to offset $O(b\log b)$. This gives $b^3/s$. Deciding whether the frequency is always at most three in the finite case still requires sharper restrictions on exact integer coincidences in (2).

## 5. A stronger result using two complex periods

We can strengthen (1) to
```math
 \boxed{\quad \mu(r)<\infty\quad\Longrightarrow\quad
 \mu(r)\ll B^2\log(2B),\qquad B=1+\log\log(3r).\quad} \tag{12}
```
The same bound applies to all integer solutions of (2). We now take a different route from the end of Section 3, improving the bound on each subinterval to $O(b^2)$ and then summing over $O(\log b)$ intervals.

Section 4 used only one branch on $\Re w<0$. We now use the entire complex curve
```math
 \mathcal S=\{(w,z)\in\mathbb C^2:e^w+e^z=1\}.
```
We can add integer multiples of $2\pi i$ to either coordinate independently, allowing separation in both directions at once. We prove the quantitative lemma needed below. The lemma and its proof concern only this fixed curve and are independent of partition numbers.

**Lemma.** Let $R$ be sufficiently large and let $\Omega_R$ be the intersection of $\mathcal S$ with $|w|^2+|z|^2<R^2$. Suppose $g$ is analytic in a neighborhood of the closed set $\overline{\Omega_R}$ and satisfies $|g|\le M_0$ there. Given $N$ distinct zeros
```math
 (w_\ell,Z(w_\ell)),\qquad -\kappa R\le w_\ell\le-1/2,\qquad w_\ell\in\mathbb R ,
```
where $\kappa>0$ is a sufficiently small absolute constant, there is an absolute constant $c>0$ such that for at least $cR^2$ distinct integer pairs $(j,k)$,
```math
 a_{jk}=(-\log 2+2\pi i j,\ -\log 2+2\pi i k)\in\Omega_R,
 \qquad |g(a_{jk})|\le M_0\exp(-cN/R). \tag{13}
```
Both integer indices of all these $a_{jk}$ are $O(R)$.

### 1. The core and three families of half-planes

Equip the surface with the metric induced by $|dw|^2+|dz|^2$ and denote its area element by $dA$. In any holomorphic local coordinate the Dirichlet integral $\mathcal E(f)=\int|\nabla f|^2dA$ is just the planar Dirichlet integral, as the metric and area factors cancel. Write $\Delta$ for the Laplacian of this metric.

Let $a\in[2,3]$. Remove the following three families of disjoint half-planes and denote the remaining region by $\mathcal C_a$.
```math
\begin{array}{c|c|c}
 \text{Range}&\text{Parameter}&\text{Other coordinate, }\ k\in\mathbb Z\\ \hline
 \Re w<-a & w&z=Z(w)+2\pi i k\\[0pt]
 \Re z<-a & z&w=Z(z)+2\pi i k\\[0pt]
 \Re w>a & w&z=w+(2k+1)\pi i+Z(-w)
\end{array}
```
The ratio of the area element of each half-plane to the area element of its parameter plane has uniform positive upper and lower bounds. Both real parts are bounded on $\mathcal C_3$, so translates of a fixed compact set $K_0$ by $(2\pi i j,2\pi i k)$ cover it with bounded overlap. For $K_0$ take the portion with both imaginary parts in $[-\pi,\pi]$ and adjoin $a_{00}$.

Inside a fixed slightly larger compact region, finitely many chains of disks connect $K_0$ to $a_{00}$, as well as the boundary segments of the first two families of half-planes for $a=2$, $k=0$ and parameter imaginary part in $[-\pi,\pi]$. Here we use connectedness of $\mathcal S$. After projection to $`t=e^w\in\mathbb C\setminus\{0,1\}`$, loops around 0 and 1 independently change the two logarithm branches, so any two points can be joined by a path. Enlarge the disks slightly to cover the compact set and take a finite subcover. Write $K_{jk}$ for translates of the resulting region and $K_{0,jk}$ for translates of the original compact set. The enlargement is fixed, so overlap remains bounded.

### 2. An area estimate on the core

For any smooth compactly supported real function $f$,
```math
 \operatorname{area}\{x\in\mathcal C_3:|f(x)|>\lambda\}
 \ll \frac{\mathcal E(f)^2}{\lambda^4}\qquad(\lambda>0). \tag{14}
```
We include the proof to explain why the exponent is exactly 4. Let $v_{jk}$ be the mean of $f$ over a fixed small disk centered at $a_{jk}$.

First consider the first family of half-planes. Let $h_k(\theta)$ be the value of $f$ at $w=-2+i\theta$, $z=Z(w)+2\pi i k$. Fourier transformation in $\theta$ gives
```math
 \sum_k\int_{\mathbb R}|\xi||\widehat h_k(\xi)|^2\,d\xi\ll\mathcal E(f).
```
Indeed, for each frequency component $H(\tau)$ in the depth variable $\tau=-2-\Re w$, integrating the derivative of $|H|^2$ gives
$|\xi||H(0)|^2\le\int_0^\infty(|H'|^2+\xi^2|H|^2)d\tau$. Now apply Plancherel's identity. The left side of the Fourier estimate is also a constant times
```math
 \sum_k\iint_{\mathbb R^2}
 \frac{|h_k(u)-h_k(v)|^2}{(u-v)^2}\,du\,dv ,
```
as follows by integrating in the difference $u-v$ and using $\int |1-e^{i\xi v}|^2v^{-2}dv\asymp|\xi|$. Let $m_{jk}$ be the mean of $h_k$ on $[2\pi j-\pi,2\pi j+\pi]$. Apply the mean inequality to each pair of distinct intervals and use $|u-v|\le4\pi |j-j'|$ to obtain
```math
 \sum_k\sum_{j\ne j'}\frac{|m_{jk}-m_{j'k}|^2}{|j-j'|^2}\ll\mathcal E(f).
```
Moreover $\sum_{j,k}|m_{jk}-v_{jk}|^2\ll\mathcal E(f)$. This follows from the Poincaré inequality on regions of fixed size. First compare a segment mean with the mean on an adjacent small rectangle by integrating the first derivative along perpendicular lines. Then compare means along an overlapping chain of disks and sum using bounded overlap. Since $\sum_{n\ge1}n^{-2}<\infty$, we may replace $m$ by $v$ in the preceding estimate. The second family of half-planes gives the same estimate with $j,k$ interchanged.

Let $\widehat v$ be the Fourier series of the sequence $v$ on $[-\pi,\pi]^2$. Using
$\sum_{n\ge1}|1-e^{in\xi}|^2/n^2\asymp|\xi|$, which follows by splitting the sum at $1/|\xi|$, we obtain
```math
 \int (|\xi|+|\eta|)|\widehat v(\xi,\eta)|^2\,d\xi\,d\eta
 \ll\mathcal E(f).
```
For any set $E$ of $m$ cells take the sequence $q$ supported on $E$ with values $\operatorname{sgn} v_{jk}$. By the Cauchy–Schwarz inequality,
```math
 \sum_E|v_{jk}|
 \ll \mathcal E(f)^{1/2}
 \left(\int\frac{|\widehat q|^2}{|\xi|+|\eta|}\,d\xi\,d\eta\right)^{1/2}
 \ll \mathcal E(f)^{1/2}m^{3/4}.
```
In the last step use $|\widehat q|\le m$ inside radius $m^{-1/2}$ and $\int|\widehat q|^2\ll m$ outside. Hence the number of cells with $|v_{jk}|>\lambda/2$ is $O(\mathcal E(f)^2/\lambda^4)$.

Finally, the fixed-region estimate
```math
 \int_{K_{0,jk}} |f-v_{jk}|^4\,dA\ll
 \left(\int_{K_{jk}}|\nabla f|^2\,dA\right)^2
```
requires only an elementary planar inequality. For a smooth compactly supported function $u$, integrating the derivatives of $u^2$ separately in the horizontal and vertical directions gives
$`\int |u|^4\le4\|u\|_2^2\|u_x\|_2\|u_y\|_2`$. Multiply $f-v_{jk}$ in each chart by a fixed cutoff and control the quadratic norm by the Poincaré inequality and the disk chains to obtain the stated estimate. Summing with bounded overlap and applying Chebyshev's inequality gives (14). By smooth approximation it also holds for finite-energy functions approximable by smooth compactly supported functions.


### 3. The potential arising from the zeros

The given zeros can be connected along the negative real axis to $a_{00}$, so they lie in the same connected component of $\Omega_R$. If $g$ vanishes identically on this component, repeatedly translating two fixed paths between adjacent cells shows that all $a_{jk}$ with $|j|,|k|\le R/100$ belong to it. This gives (13) directly. Otherwise restrict attention to this component, denoted by $\Omega$.

First replace the unit point mass at each specified zero by a smooth radial probability density in a sufficiently small local coordinate disk. Take all disks disjoint, with arbitrarily small radii. Multiply each of these $N$ densities by $2\pi/N$ and sum to obtain a measure $\nu$. Let $p$ solve
```math
 -\Delta p\,dA=\nu\quad\text{in }\Omega,\qquad p|_{\partial\Omega}=0,
```
and extend it by zero elsewhere. Then
```math
 0\le p\le\frac1N\log\frac{M_0}{|g|}\quad\text{in }\Omega,\qquad
 \mathcal E(\min(p,\lambda))\le2\pi\lambda,\qquad
 -\Delta p\,dA\le\nu\quad\text{on all of }\mathcal S. \tag{15}
```

To avoid assumptions on boundary regularity, we detail the weak solution construction. Complete the space of smooth functions compactly supported in $\Omega$ in the Dirichlet norm. Here $R$ is fixed. The energy controls the quadratic norm with a constant that may depend on $R$. Indeed, connect finitely many local disks by chains of disks to one on which the function vanishes outside the closure of the domain, then apply the Poincaré inequality. Since $\nu$ is smooth, the linear functional $`f\mapsto\int f\,d\nu`$ is continuous. Take its Hilbert space representative $p$, so that
$`\int\nabla p\cdot\nabla f\,dA=\int f\,d\nu`$. It is smooth in the interior and harmonic away from sources. In each chart subtract the convolution of the logarithmic kernel with the smooth density. The remaining weakly harmonic function is harmonic by smoothing and the disk mean value formula.

Testing with the negative part and with $\min(p,\lambda)$ gives nonnegativity and the energy bound. For the upper comparison apply the same radial smoothing to the negative logarithmic singularities of $\frac1N\log(M_0/|g|)$ at the zeros. There are only finitely many zeros in the closure of this component. Additional zeros may also be smoothed in a neighborhood, counting repeated zeros with multiplicity. By the mean value formula for the logarithmic kernel outside each small disk, smoothing leaves the function unchanged there. Inside it stays nonnegative and at most the original function, and its negative Laplacian measure dominates $\nu$. Test with the positive part of $p$ minus the smoothed upper bound to obtain the comparison. Finally, for a nonnegative smooth compactly supported $f$, testing with $f\min(p/\tau,1)$ adds a nonnegative term on the left. Letting $\tau\downarrow0$ gives the last assertion of (15). For all these truncations one may first approximate smoothly and then pass to the limit by the chain rule for first derivatives.

By (14) and (15), applying the area estimate to $\min(p,2\lambda)$ gives
```math
 \operatorname{area}\{x\in\mathcal C_3:p(x)>\lambda\}\ll \lambda^{-2}.
```
Consequently for any measurable set $E$ in $\mathcal C_3$,
```math
 \int_E p\,dA\ll\sqrt{\operatorname{area}(E)} . \tag{16}
```
Simply integrate in height, splitting at $\operatorname{area}(E)^{-1/2}$.

### 4. A lower bound for the integral of the potential over the core

In $\Omega_R$ take a smooth cutoff $\chi$ equal to 1 inside radius $R/4$ and 0 outside radius $R/2$, with $|\Delta\chi|\ll R^{-2}$. For example, take a fixed smooth function of $(|w|^2+|z|^2)/R^2$. The real and imaginary parts of the coordinates are harmonic and have bounded gradients. The specified zeros and small disks all lie inside radius $R/4$. Testing on $\Omega$ with $\chi$ gives
```math
 2\pi=\int p(-\Delta\chi)\,dA,\qquad
 \int_{\mathcal S}p\,dA\gg R^2 . \tag{17}
```
The intersection of the cutoff support with $\Omega$ is compact in $\Omega$ because the component is relatively closed in the open set $\Omega_R$.

Write $`I=\int_{\mathcal C_3}p\,dA`$. We may choose a common $a$ in $[2,3]$ so that the sum of the integrals of $p$ over the depth-zero boundaries of the three families of half-planes above is $\ll I$. Integrate along the boundaries in the imaginary part of the parameter. Averaging over $a$ then gives integrals over three strips in $\mathcal C_3$ with bounded area factors.

In each half-plane write $\tau\ge0$ for the depth from the boundary and $\theta$ for the imaginary part of the parameter. Integrate $p$ with respect to $\theta$ and sum over all half-planes, denoting the result by $m(\tau)$. Take $D=2R$. Then $m(0)\ll I,\ m(D)=0$. By the last assertion of (15) and conformal invariance of the Dirichlet integral,
```math
 -m''\le \nu_* ,
```
where $`\nu_*`$ is the sum over the half-planes of the projections of $\nu$ onto the depth coordinate. We may use nonnegative test functions depending only on depth, cutting them off in the imaginary direction beyond the support. Thus
```math
 \int_0^D m(\tau)\,d\tau
 \le \frac D2 m(0)+\frac12\int_0^D \tau(D-\tau)\,d\nu_*(\tau)
 \ll R I+R(\kappa R+1).
```
For the first step subtract from $m$ the function with the same endpoint values and negative second derivative $`\nu_*`$, leaving a convex function. Alternatively use the Green kernel of the interval. The last step uses the total mass $2\pi$ of $\nu$ and the support depth bound $\kappa R+O(1)$. Combining the area factors in the half-planes with (17) gives
```math
 R^2\ll R I+\kappa R^2+R.
```
First choose $\kappa$ sufficiently small and then $R$ sufficiently large to obtain $I\gg R$.

### 5. From the integral lower bound to a lower bound on lattice points

The area of $\mathcal C_3\cap\Omega_R$ is $O(R^2)$ because $O(R^2)$ cells of fixed size suffice to cover it. Discard cells whose $K_{jk}$ meets the boundary of radius $R$. There are only $O(R)$ such cells, with centers in an annulus of fixed thickness. Also discard cells whose $K_{jk}$ meets a smoothed source. There are only $O(1)$ of these because both imaginary parts of the sources are bounded. By (16) these removals cost at most $O(\sqrt R)$ in the integral.

Discard the portion of the remaining region where $p<c_1/R$. For $c_1>0$ sufficiently small, an integral $\gg R$ still remains. Applying (16) again shows that the retained area is $\gg R^2$. Thus at least $\gg R^2$ cells contain a point with $p\ge c_1/R$. In each such cell the whole chain of comparison disks lies in $\Omega$ and is free of sources. Applying Harnack's inequality for a nonnegative harmonic function along this fixed chain gives $p(a_{jk})\gg1/R$. Now (15) implies (13), proving the lemma.

## 6. Completing the stronger bound by interpolation in two directions

Return to a subinterval of Section 3. If there are at least $m$ solutions we have obtained a nonzero polynomial $F$. Renormalize $F(bx,by)$ to have maximum absolute coefficient 1 and denote the result by $F_0(x,y)$. Every solution then satisfies $F_0(x/b,y/b)=0$. Choose a large fixed constant $K$, take $R=Kb$ and define
```math
 G(w,z)=F_0\big(X(w)/b,Y(z)/b\big).
```
In a neighborhood of $\overline{\Omega_R}$ both arguments are $O_K(1)$, so $|G|\le\exp(O_K(b))$. If there are at least $N=\lceil H b^2\rceil$ solutions in the subinterval, choose any $N$. By (6) the values $G(w_\ell,Z(w_\ell))$ all have modulus at most $\delta\exp(O_K(b))$. As in (8), interpolate these $N$ values in the first coordinate by a polynomial $J(w)$. On $|w|\le R$ we still have $|J|\le\delta^{1/2}$.

Choose $K$ so that $3b\le\kappa R$. Applying the lemma to $g=G-J$ gives, for at least $cR^2$ pairs $(j,k)$,
```math
 \left| F_0\left(
 \frac{X(-\log2+2\pi i j)}b,\frac{Y(-\log2+2\pi i k)}b
 \right)\right|
 \le\exp(O_K(b)-cN/R)+\delta^{1/2}. \tag{18}
```
Each coordinate has at most $C R$ distinct indices, where $C$ is an absolute constant. Increase $K$ further so that $cR^2>2CRb$. Then at least $b+1$ distinct values of $k$ each occur with at least $b+1$ distinct values of $j$. Otherwise there would be at most $2CRb$ pairs.

Fix such a $k$ and interpolate in the horizontal coordinate. By (5) the horizontal coordinates have modulus $O_K(1)$, and the distance between any two is at least $c'|j-j'|/b$. Order the chosen $b+1$ indices increasingly and number them $l=0,\ldots,b$. The denominator of the Lagrange basis polynomial at index $l$ has modulus at least
```math
 (c'/b)^b\,l!(b-l)!\ge (c'/b)^b b!/2^b\ge (c'/(2e))^b .
```
The sum of the absolute coefficients of the numerator is at most $\exp(O_K(b))$. Thus horizontal interpolation costs only a factor $\exp(O_K(b))$, and the same holds for interpolation at $b+1$ distinct vertical coordinates. Fix $K$ first and then take $H$ sufficiently large. By (18) every coefficient would have absolute value less than 1, a contradiction.

Thus each subinterval contains at most $O(b^2)$ solutions. Multiplying by the $O(\log b)$ intervals gives (12). This still leaves open the possibility of slowly growing finite multiplicity and does not prove that infinitely many counts occur three times.
