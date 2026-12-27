# Eventual strict increase of the interleaved even and odd half-integral counts

Suppose the minimum sum is an integer $k$ and put $\ell=\binom k2-M$. Half-integral solutions with a nonintegral entry have parameter $L=2\ell-k$. On a given plateau each decrease of 1 in the target increases $L$ by 2, preserving the parity of $k$. But when [comparing records across plateaus](../../03-growth-and-records/frequency-of-records.md) two candidates may have values of $L$ differing by only 1. Separate monotonicity of the even and odd subsequences does not settle this comparison.

We use [the two counts on an integral plateau](../../03-growth-and-records/adjacent-ratios-and-records.md) and [curvature on a single lattice](log-concavity-and-local-convexity.md). Write the half-integral lattice entries as $a_i/2$, so $d=4$. Count only multisets with at least one odd numerator and remove every numerator 4, obtaining the unrestricted count
```math
H(L)=B_{4,\,2L\bmod4}(4L),\qquad
A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad
t=\left(\frac{A}{8L}\right)^{1/9}.
```
Here $H(L)$ is $J(L)$ in [Section 3 of the plateau counting formula](../02-counts-on-a-plateau/injections-and-step-sizes.md). The count excludes integral solutions. The definition of $H$ does not require completion to a specified numerator sum. We use $t$ only for $L>0$. Since initially $H(0)=5>H(1)=4$, the strict increase below holds only for sufficiently large $L$.

Take $`P_*=L_4/3`$ from the [three-term estimate](../../03-growth-and-records/pointwise-bounds.md). As the integer $`L\to\infty`$,
```math
\boxed{\displaystyle
\frac{H(L+1)}{H(L)}
=1+4t^6\left(1-\frac{4P_*}{3A}t\right)+o(t^{15/2}).
} \tag{1}
```
Hence $H(L)$ eventually increases strictly. Moreover, the interleaved sequence is eventually strictly log-concave,
```math
\log\frac{H(L+1)^2}{H(L)H(L+2)}
\sim\frac{64}{3A}t^{15}.
```
Fixed-order differences and the Hermite limit of Jensen polynomials persist as well. Simply halve both parameters $\sigma_0,\delta$ used for the original two-step spacing.

## 1. A general formula across residues

Fix $2\le d\le7$, using only residues 0 and 2 for $d=4$. Let $B_{d,j}(W)$ count multisets $(b_i)$ of positive integers after removal of numerator $d$, satisfying
```math
\sum_i b_i\equiv j\pmod d,\qquad
W=\sum_i b_i(b_i-d)+2\sum_{i \lt k}(b_i b_k\bmod d).
```
For $d=4$ require an odd numerator as well. Fix residues $j,j'$ and an integer $s$ such that
```math
W\equiv j(j-d),\qquad W+s\equiv j'(j'-d)\pmod{2d}.
```
Write
```math
t=(A/(2W))^{1/9},\quad \tau=t^{15/2},\quad
\sigma_0=2dt^6\left(1-\frac{4P_*}{3A}t\right),\quad
P_*=L_d/3,\quad
g(q)=e^{-q\sigma_0}\frac{B_{d,j}(W+2dq)}{B_{d,j}(W)}.
```
Put $\Delta g(q)=g(q+1)-g(q)$. For each fixed integer $n\ge1$, as $W\to\infty$,
```math
\boxed{\displaystyle
e^{-s\sigma_0/(2d)}\frac{B_{d,j'}(W+s)}{B_{d,j}(W)}
=\sum_{r=0}^{n-1}\binom{s/(2d)}r\Delta^r g(0)+O_{d,s,n}(\tau^n).
} \tag{2}
```
The right side interpolates by finite differences of the original residue sequence. If two residues allow the same $W$, taking $s=0$ shows that their counts differ relatively by less than every fixed power of $W^{-1}$. This applies in particular to $j$ and $d-j$.

### Varying the level and multiplicities together

Use the notation of Section 1 of the [conditional Fourier proof](../../03-growth-and-records/adjacent-ratios-and-records.md). Write
```math
C_{ab}=ab\bmod d,\quad P(m)=m^{\mathsf T} C m,\quad
b_a=a(d-a)+C_{aa}.
```
Here $m_a$ is the total multiplicity of nonzero residue $a$. For fixed $m$ the required energy
```math
E=\frac{W-P(m)+b\cdot m}{2d}
```
is integral. Denote the energy and multiplicity random variables by $V,U$. Take a positive integer $a\equiv j'-j\pmod d$, adding a multiple of $d$ if needed to ensure $a^2>|s|$. Let $e_1$ be the unit vector for residue 1. For each nonnegative integer $k$ take
```math
m_k=m+ka e_1,\quad
W_k=W+sk+a^2k(k-1),\quad
j_k=(j+ka)\bmod d,\quad q(k)=\frac{W_k-W}{2d}.
```
The congruence for $W_k$ and $j_k$ follows by expanding $(j+ka)(j+ka-d)$. The choice $k=1$ gives the desired other sequence, while multiples $k$ of $d$ return to the original sequence. Crucially $C_{11}=1$, so the two quadratic terms cancel completely and
```math
E_k=E+c_m k,\qquad
c_m=\frac{s-a^2-2a(Cm)_1+a b_1}{2d}.
```

Define $R(k)=e^{-\sigma_0q(k)}B_{d,j_k}(W_k)/B_{d,j}(W)$. We first prove that on any fixed interval of $k$ and for each fixed $r\ge1$,
```math
\Delta_k^r R(k)=O_{d,s,r}\bigl((t^3\log(1/t))^r\bigr). \tag{3}
```
The constant may also depend on the interval.

By (4) of the [curvature proof](log-concavity-and-local-convexity.md) use only baseline multiplicities with $`\|y-y^*\|\le2t\log(1/t)`$, where $y=t^4m$. For fixed $k$ the vectors $m_k$ and $m$ differ by a bounded amount, as does $W_k-W$ from zero. Thus the shifted window covers the whole central window of level $k$. All central multiplicities are much larger than 1, so both shifts are feasible and the odd-numerator condition for $d=4$ is automatic. The omitted contribution divided by $B_{d,j}(W)$ is smaller than every fixed power, since the loss outside the window is $\exp(-c\log^2(1/t))$ and a fixed shift changes the main expression of the three-term estimate by only $O(t^6)$.

Fix a baseline $m$ and use its exact tilt parameters $\sigma_m=2d\lambda_m t^6,\ \eta=t^2\theta_m$ to achieve $\mathbb E(V,U)=(E,m)$. **Use these parameters for every $k$.** With $\varphi_m(u,z)$ the centered characteristic function, Fourier inversion gives the following ratio of weighted counts for the corresponding multiplicities at level $k$ and level zero
```math
\frac{\int\varphi_m(u,z)\exp(\alpha k+\gamma k^2)\,du\,dz}
{\int\varphi_m(u,z)\,du\,dz},
```
where the integrals are over $[-\pi,\pi]^d$ and
```math
\begin{aligned}
\alpha&=\sigma_m c_m+a\eta_1-\sigma_0(s-a^2)/(2d)
-\mathrm i(c_m u+a z_1),\\[0pt]
\gamma&=-\sigma_0a^2/(2d).
\end{aligned}
```
The exact tilt mean equations give $\theta_{m,r}=\pi^2/(4d^2\lambda_m y_r^2)+O(t)$. At the minimizer $`\theta^*=2Cy^*`$, and $\lambda_m=1+O(t)$. Thus
```math
\Re\alpha=a t^2\bigl(\theta_{m,1}-2\lambda_m(Cy)_1\bigr)+O(t^6)
=O(t^3\log(1/t)).
```
Take $u=\tau x,\ z=t^3 w$. Since $c_m=O(t^{-4})$,
```math
|\alpha|\ll t^3\log(1/t)(1+|x|+\|w\|),\qquad |\gamma|\ll t^6.
```
The difference of order $r$ of $\exp(\alpha k+\gamma k^2)$ is an integral of its derivative of order $r$ over the unit cube of dimension $r$. After factoring out the original exponential each derivative term is a constant times $(\alpha+2\gamma k)^{r-2l}\gamma^l$, gaining at least one small factor $t^3\log(1/t)$ per order. The tail bounds in (8) and (9) of the conditional Fourier proof absorb the remaining fixed-degree polynomial. The scaled denominator tends to a positive number. Finally average with the level-zero proportions of each multiplicity vector to prove (3).

### Interpolating from integer points in the original sequence to the other sequence

Choose an integer $r>5n/2$. Let
```math
P_n(k)=\sum_{\nu=0}^{n-1}\binom{q(k)}{\nu}\Delta^\nu g(0).
```
This polynomial has degree at most $2(n-1)<r$. For $k=0,d,2d,\ldots,(r-1)d$, $q(k)$ is a bounded nonnegative integer and $R(k)=g(q(k))$. By (3) of the [single-sequence higher-difference limit](log-concavity-and-local-convexity.md), $\Delta^\nu g(0)=O(\tau^\nu)$. Expanding $g(q(k))$ by the binomial identity gives $R(k)-P_n(k)=O(\tau^n)$ at these $r$ points.

On the other hand, by (3) the difference of order $r$ of $R-P_n$ throughout $0\le k\le(r-1)d$ is $o(\tau^n)$. Thus on this interval it differs from a polynomial of degree below $r$ by only $o(\tau^n)$. Indeed, take the first $r$ terms of the Newton expansion at the initial point. The remaining higher differences are fixed linear combinations of finitely many differences of order $r$. At the preceding $r$ fixed nodes this polynomial is $O(\tau^n)$, hence by interpolation it is also $O(\tau^n)$ at $k=1$. This is (2).

## 2. Returning to the unrestricted half-integral branch

Take $d=4,\ W=4L$ and put
```math
b(k)=e^{-k\sigma_0/2}\frac{H(L+k)}{H(L)}.
```
For each $k=0,\ldots,r$ use $s=4k,\ n=r+1$ in (2), then take differences of order $r$ in $k$. All terms of degree below $r$ cancel, and the difference of order $r$ of $\binom{k/2}{r}$ is exactly $2^{-r}$. Hence
```math
\boxed{\displaystyle
\Delta^r b(0)=2^{-r}\Delta^r g(0)+O_r(\tau^{r+1}).
}
```
The curvature scale of the original sequence is $\delta=16\tau/\sqrt{3A}$. Substituting its Gaussian moment limit gives exactly the same limit for the interleaved sequence with scale $\delta/2$. In particular $\Delta b(0)=o(\tau)$ and $\Delta^2 b(0)\sim-\delta^2/4$, proving (1) and strict log-concavity. The same difference identity gives the fixed-degree Jensen polynomial result coefficientwise.
