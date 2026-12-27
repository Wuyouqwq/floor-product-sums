# Error distribution of the minimum sum and an upper bound from six vector families

The dimension is unrestricted. For a finite nonnegative vector $x$ write $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. Denote the maximum at a given sum by $F(t)$. Relaxing the sum constraint to $T(x)\le t$ does not change the maximum of $\Phi(x)$. Let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$, and let $L(M)=(1+\sqrt{1+8M})/2$ be the [triangular-number lower bound](bounds-in-unrestricted-dimension.md).

**Three sampling schemes give three different limiting means.** The first row concerns the error in the lower bound. The second concerns the ratio of a plateau's width to the integer value taken by $g$ there. The third concerns the error in the upper bound $U_0(M)$ from six elementary vector families when this bound strictly exceeds $g(M)$.

| Uniform sampling space | Statistic | Limiting mean |
|---|---|---:|
| Positive integer targets $M\le X$ | Lower bound error $g(M)-L(M)$ | 0.357265312381 |
| Integer values $2\le k\le K$ of the minimum sum | Ratio of the difference between the plateau endpoints to $k$, namely $D(k)/k$ | 0.488693924124 |
| Positive integer targets with $M\le X$ and $U_0(M)>g(M)$ | Upper bound error $U_0(M)-g(M)$ | 0.064374955841 |

The mean in the second row also equals the limiting proportion of integer values of $g(M)$ under the first sampling scheme, about **48.8694%**. The third row considers only targets with positive upper bound error. There are only about $0.841291\sqrt X$ of them in $1\le M\le X$. For every positive integer $M$ we have

```math
\boxed{0\le U_0(M)-g(M)<\sqrt2-\frac{\sqrt5}{2}\approx0.296179574.}
```

This constant cannot be reduced. We first define $D(k)$ and $U_0(M)$, then derive the distributions separately.

**Which targets satisfy $g(M)=k$?** Write $F(k^-)$ for the maximum of $\Phi(x)$ subject to $T(x)<k$. For integers $k\ge2$ we have $F(k)=\binom k2$, so

```math
D(k)=\binom k2-F(k^-)-1,\qquad
g(M)=k\iff F(k^-) \lt M\le\binom k2 .
```

Every integer $k\ge2$ occurs as a minimum sum. The corresponding maximal interval of constancy, called a plateau, contains $D(k)+1$ targets. Its width is the difference between its endpoints, one less than the number of targets. For example, $F(4^-)=4$, so $D(4)=1$ and $g(5)=g(6)=4$.

**Six elementary vector families.** Let $`S=\{1,2,3,5,6,7\}`$. Choose $d\in S$ and write the nonnegative integer $p$ as $p=dn+j$ with $0\le j<d$. The vector consisting of $n$ copies of $\sqrt d$ and one $j/\sqrt d$ has sum $p/\sqrt d$ and sum of floored pairwise products

```math
H_d(p)=d\binom n2+nj=\frac{p(p-d)+j(d-j)}{2d}.
```

Write $F_0(t)=\max_{d\in S}H_d(\lfloor t\sqrt d\rfloor)$ and let $U_0(M)$ be the least $t$ for which $F_0(t)\ge M$. For instance, $U_0(31)=9$ whereas $g(31)=4\sqrt5$, giving an upper bound error of $9-4\sqrt5$.

**Results used in the proof.** The [unified formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) gives $0\le F-F_0\le3$. The limits in Sections 1–3 require only a uniform constant bound on this difference. The distribution and sharp constant for the upper bound error in Sections 4–5 also use all 52 families and the special case $M=213$. Section 6 gives elementary error bounds and Section 7 reproduces the constants. [Stronger frequency error bounds](frequencies-and-counting-errors.md) are also available for individual lattices.

## 1. Tail probabilities of two limiting distributions

Write

```math
a_d=\frac{\sqrt d-1}{2},\qquad c=\sqrt2-\frac12,\qquad
q_d(x)=\bigl[1-\sqrt d(x-a_d)\bigr]_0^1,\qquad
R(x)=\prod_{d\in S\setminus\{1\}}q_d(x).
```
Square brackets denote truncation to the interval $[0,1]$.

For every real $x$ we have
```math
\boxed{\lim_{K\to\infty}
\frac{\#\{2\le k\le K:D(k)/k>x\}}{K-1}=R(x),}
\tag{1}
```
```math
\boxed{\lim_{X\to\infty}
\frac{\#\{1\le M\le X:g(M)-L(M)>x\}}{X}
=q_1(x)R(x).}
\tag{2}
```

Both distributions can be represented using six independent uniform random variables $U_d\in[0,1]$. Let $Y_d=a_d+U_d/\sqrt d$ and write
```math
V=\min_{d\ne1}Y_d,\qquad W=\min_{d\in S}Y_d=\min(U_1,V).
```
The law of $V$ is the limiting distribution of $D(k)/k$ when sampling integer values $k$ of the minimum sum. The law of $W$ is the limiting distribution of $g(M)-L(M)$ when sampling targets $M$. This representation concerns the two marginal distributions alone and assumes no correspondence between the sampling schemes.

| Statistic | $W$, limiting lower bound error | $V$, limiting law of $D(k)/k$ |
|---|---:|---:|
| Range | $[0,c]$ | $[a_2,c]$ |
| Mean | 0.357265312381 | 0.488693924124 |
| Median | 0.360958126224 | 0.476758388588 |
| Proportion above 0.5 | 22.492711% | 44.985422% |
| Proportion above 0.8 | 0.388102% | 1.940511% |
| Proportion above 0.9 | 0.002535% | 0.025348% |

The means and all positive moments follow by integrating piecewise polynomials. For instance,
```math
\mathbb E V=\int_0^cR(x)\,dx,\qquad
\mathbb E W=\int_0^c(1-x)R(x)\,dx
=\mathbb E V-\tfrac12\mathbb E(V^2).
```
To obtain the moment of order $s$, integrate the corresponding tail probability multiplied by $s x^{s-1}$. Each range is also the set of all subsequential limits of the original sequence.

### Probabilities near the endpoints

For $0\le x\le a_2$ we have $\Pr(W\le x)=x$. For $0\le u\le a_3-a_2$ we have $`\Pr(V\le a_2+u)=\sqrt2\,u`$.

At the right endpoint we have exact formulas for $0\le u\le c-a_7$,
```math
\Pr(V>c-u)
=\sqrt2\,u\prod_{d\in\{3,5,6,7\}}
\left(\frac{(\sqrt d-\sqrt2)^2}{2}+\sqrt d\,u\right),
```
```math
\Pr(W>c-u)=(1-c+u)\Pr(V>c-u).
```
Thus as $u\downarrow0$ the two probabilities are asymptotic to $C_Vu,C_Wu$, respectively, where
```math
C_V=\sqrt2\prod_{d\in\{3,5,6,7\}}\frac{(\sqrt d-\sqrt2)^2}{2}
\approx0.009803976834,\quad
C_W=(1-c)C_V\approx0.000841048247 .
```

## 2. Deriving the general limiting distributions from the six families

### Maximum for a sum strictly below an integer

For fixed $d$ and sum strictly less than $k$, the largest allowed numerator is $p_d=\lceil k\sqrt d\rceil-1$. Write $\eta_d=k\sqrt d-p_d$ and $j=p_d\bmod d$. Substitution into $H_d$ gives
```math
\binom k2-H_d(p_d)=
k\left(a_d+\frac{\eta_d}{\sqrt d}\right)
-\frac{\eta_d^2+d\eta_d+j(d-j)}{2d}.
```
The quantity subtracted in the last term lies between 0 and $3/2$. For $d=1$ we have $\eta_1=1$, giving linear coefficient exactly 1. For the other $d$ we have $`\eta_d=\{k\sqrt d\}`$, and already the linear coefficient for $d=2$ is smaller than $c<1$. Hence the minimum of the linear coefficients is

```math
V_k=\min_{d\ne1}\bigl(a_d+\{k\sqrt d\}/\sqrt d\bigr).
```

Take the minimum of the six differences, use $0\le F(k^-)-F_0(k^-)\le3$ and account for the 1 subtracted in the definition of $D(k)$ to obtain
```math
\frac1k\le V_k-\frac{D(k)}k<\frac{11}{2k}.
\tag{3}
```
Since $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are linearly independent over the rationals, these five fractional parts are jointly equidistributed as $k$ runs through the integers. This proves (1).

### Six rounding thresholds at a fixed target

For $d\in S$ write
```math
z_d=\sqrt d\,(L(M)+a_d)=\frac d2+\sqrt{d(2M+1/4)},\quad
Y_{d,M}=\frac{\lceil z_d\rceil}{\sqrt d}-L(M)
=a_d+\frac{\{-z_d\}}{\sqrt d}.
```
To see why only six ceilings matter, take a nonnegative integer $p$ and $j=p\bmod d$. We have the identity
```math
H_d(p)-M=
\frac{(p-z_d)(p+z_d-d)}{2d}
+\frac{d-(2j-d)^2}{8d}.
```
Since $M\ge1$ and $d\le7$, we have $z_d>d$ and the last term belongs to $[-3/4,1/8]$. The left side is an integer, so $p\ge z_d$ implies $H_d(p)\ge M$ and $p<z_d$ implies $H_d(p)\le M$.

Consequently,
```math
g(M)\le U_0(M)\le L(M)+\min_d Y_{d,M}.
```
If the two sides differ, the largest numerator in each of the six families under the sum bound $g(M)$ is less than $z_d$ and $F_0(g(M))\ge M-3$. Hence some $p,d$ must satisfy
```math
H_d(p)\le M\le H_d(p)+3 .
```
For $M\le X$, each $d$ involves only $O(\sqrt X)$ values of $p$. Thus apart from $O(\sqrt X)$ targets,
```math
g(M)-L(M)=\min_{d\in S}Y_{d,M}.
\tag{4}
```

It remains to explain why the six fractional parts are jointly equidistributed over **integer targets**. Take any nonzero integer vector $h$, set $\omega=\sum h_d\sqrt d\ne0$ and write $e(t)=\exp(2\pi\mathrm i t)$. Comparing the sum with the integral on each unit interval bounds the error by a constant plus the integral of the absolute derivative of the integrand. Substituting $u=L(t)$ gives
```math
\sum_{M\le X}e(\omega L(M))
=\int_{2}^{L(X)}(u-1/2)e(\omega u)\,du
+O(1+|\omega|\sqrt X)
=O\left((|\omega|+|\omega|^{-1})\sqrt X\right).
\tag{5}
```
Integrate by parts once in the last integral. After division by $X$ the result tends to zero. The five frequencies used in (1) similarly require only finite geometric sums. Approximate continuous periodic functions by trigonometric polynomials and then bound the indicator of a box from above and below by continuous functions. This yields joint equidistribution, which together with (4) proves (2).

## 3. Limiting proportions of minimum sums on each lattice

The six lattices $`\{p/\sqrt d:p=1,2,\ldots\}`$ are pairwise disjoint. By (4), among $1\le M\le X$ the proportion for which $g(M)$ belongs to none of them is at most $O(X^{-1/2})$. For each $d\in S$ and real $x$, the limiting proportion for which $g(M)$ belongs to the corresponding lattice and the lower bound error exceeds $x$ is
```math
\boxed{J_d(x)=\sqrt d\int_{\max(x,a_d)}^c
  \prod_{e\in S\setminus\{d\}} q_e(t)\,dt ,}
\tag{6}
```
Take the integral to be zero when its lower limit is at least the upper limit. Indeed, among the six independent uniform variables, $Y_d$ has density $\sqrt d$ near $t$ and the other five must all exceed $t$. Ties have measure zero.

| Form of the minimum sum $g(M)$ | Limiting proportion of targets |
|---|---:|
| Integer | 48.86939241% |
| $p/\sqrt2$ | 33.26774475% |
| $p/\sqrt3$ | 15.97990417% |
| $p/\sqrt5$ | 1.62106900% |
| $p/\sqrt6$ | 0.24905484% |
| $p/\sqrt7$ | 0.01283482% |

The table counts targets. If several targets share a minimum sum, each is counted once. To count each plateau only once, use the [frequency table of minimum sums](../04-computations/plateau-and-mixed-radical-frequencies.md).

In particular, $J_1(0)=\int_0^cR=\mathbb E V$. There is also a direct verification. Exactly $D(k)+1$ targets satisfy $g(M)=k$. Weighting the average in (1) by $k$ and dividing the sum by $\binom K2$ gives the same limit.

The distribution of the lattice containing $g(M)$ differs near the two ends of the lower bound error range. For fixed $0<x\le a_2$, among targets with error at most $x$, the proportion with integral $g(M)$ tends to 1. For errors exceeding $c-u$, all terms of (6) except $d=2$ are $O(u^2)$ because the integrand contains $q_2(t)$. Thus taking $X\to\infty$ and then $u\downarrow0$, the conditional proportion for which $g(M)$ is of the form $p/\sqrt2$ tends to 1.

## 4. Conditional distribution of positive upper bound errors

Write $B(M)=U_0(M)-g(M)$. Counting targets with $B(M)>y$ requires the [offset table in the unified formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md). Set $m_1=2$ and otherwise $m_d=d$, indexing rows by $p\bmod m_d=r$. Within a row, consider how far $\Phi$ can exceed the baseline $H_d(p)$ when the sum bound increases from $p/\sqrt d$ to $(p+\delta)/\sqrt d$. Denote the least offset giving $\Phi\ge H_d(p)+h$ by $\delta_{d,r,h}$. The increment $h$ is the target minus the baseline. All subsequent sums run only over attainable positive integer increments in the table.

For example, when $d=2,r=0$, the offset required for $h=1$ is $17\sqrt{10}/5-10$, while both $h=2,3$ require $6\sqrt{10}-18$. These last two targets are distinct, so we count the same offset twice. We also include cases where $\delta=0$ already gives $\Phi>H_d(p)$.

For each cell $\gamma=(d,r,h)$ write
```math
\delta=\delta_\gamma,\quad \tau_\gamma=a_d+\frac{\delta}{\sqrt d},\quad
s_\gamma=\frac{1-\delta}{\sqrt d},\qquad
R_d(t)=\prod_{e\ne d}q_e(t).
```

**For every fixed $y\ge0$, including the four jump points below,**
```math
\boxed{\lim_{X\to\infty}
\frac{\#\{M\le X:B(M)>y\}}{\sqrt X}
=C(y)=\sum_{\gamma=(d,r,h)}
\frac{\sqrt{2d}}{m_d}\,\mathbf1_{y \lt s_\gamma}\,R_d(\tau_\gamma+y).}
\tag{7}
```
Thus conditional on $B(M)>0$, the proportion with $B(M)>y$ tends to $C(y)/C(0)$. At $y=0$, the value of $C(0)$ is approximately $0.841291235353$ as in the frequency table.

**Proof.** For sufficiently large $p\equiv r\pmod {m_d}$, each cell gives target $M=H_d(p)+h$ and sum $t=(p+\delta)/\sqrt d$. If $U_0(M)>t+y$, necessarily $B(M)>y$. Conversely, if $B(M)>y$, take a row attaining $g(M)$. Since $M>H_d(p)$, this row records an offset for $h=M-H_d(p)$, and the minimum offset is no larger than the current one. Rows involving only finitely many initial targets and the special case $M=213$ do not affect the limit.

First compare with elementary vectors for the same $d$. Since $H_d(p+1)-H_d(p)$ tends to infinity, for sufficiently large $p$ the least sum in this family satisfying $\Phi\ge M$ is exactly $(p+1)/\sqrt d$. Thus the necessary and sufficient condition for this comparison is $y<s_\gamma$, with strict inequality essential.

Next compare with $e\ne d$. Set $v=t+y$. Expansion gives
```math
M-H_e(\lfloor v\sqrt e\rfloor)
=v\left(a_e+\frac{\{v\sqrt e\}}{\sqrt e}-\tau_\gamma-y\right)+O(1).
```
Along $p=m_dn+r$, the steps $m_d\sqrt{e/d}$ of the five fractional parts are linearly independent over the rationals together with 1. After excluding boundary strips of vanishing width, the proportion for which none of the other five elementary families satisfies $\Phi\ge M$ under $T\le v$ tends to $R_d(\tau_\gamma+y)$. The number of numerators in this cell with $M\le X$ is $\sqrt{2dX}/m_d+O(1)$.

Finally check for repetitions. Distinct cells for the same $d$ give distinct targets apart from initial cases. A coincidence between $d,e$ requires
```math
q=\sqrt{e/d}\,p+\frac{e-\sqrt{de}}{2}+O(1/p).
```
By equidistribution for an irrational step, the upper density in a neighborhood of any fixed width can be made arbitrarily small by shrinking the width. Thus there are only $o(\sqrt X)$ repetitions. Summing gives (7).

### Four error values with positive limiting proportions

For $d\ne2$ we have $\tau_\gamma+s_\gamma=a_d+1/\sqrt d>c$, so $R_d$ vanishes before the cutoff. Only $d=2$ has its cutoff exactly at $c$. Put
```math
b=R_2(c)=(1-c)\prod_{d\in\{3,5,6,7\}}\frac{(\sqrt d-\sqrt2)^2}{2}
\approx0.000594710919,\qquad z=\sqrt{10}.
```
The four jumps are listed below. The last column gives the limiting number of targets with $B(M)$ exactly equal to the stated value, divided by $\sqrt X$.

| Value of $B(M)$ | Approximation | Limiting coefficient |
|---|---:|---:|
| $(19-6z)/\sqrt2$ | 0.018621 | $2b$ |
| $(14-22z/5)/\sqrt2$ | 0.060796 | $b$ |
| $(16-5z)/\sqrt2$ | 0.133369 | $b$ |
| $(11-17z/5)/\sqrt2$ | 0.175543 | $b$ |

Here one can prove the frequencies of the **exact values**. For a cell with $d=2$, require that none of the other five elementary families satisfy $\Phi\ge M$ under the sum bound $(p+1)/\sqrt2$. The comparison above gives exactly the proportion $R_2(c)$. After removing the $o(\sqrt X)$ coincidences between cells producing the same target, $g(M)$ is given by the minimum offset of this cell and $U_0(M)$ by the next lattice point $(p+1)/\sqrt2$.

If two distinct lattices gave the same difference for two different pairs of numerators, subtraction would imply that $\sqrt{e/d}$ was rational. Thus for a fixed offset and difference each pair of distinct lattices admits at most one pair of numerators. The same-lattice case with $d\ne2$ has frequency zero because $R_d(\tau_\gamma+s_\gamma)=0$. Among targets with $B(M)>0$ these four values account for about **0.35345%** in total.

### Sum and conditional mean of the upper bound errors

Using $0\le B(M)<1$ and integrating (7) in $y$ gives
```math
\lim_{X\to\infty}\frac{\sum_{M\le X}B(M)}{\sqrt X}
=I=\sum_{\gamma=(d,r,h)}\frac{\sqrt{2d}}{m_d}
\int_{\tau_\gamma}^c R_d(t)\,dt
\approx0.054158086125.
```
Here we used $\tau_\gamma+s_\gamma\ge c$ for all cells and, when $d\ne2$, the vanishing of $R_d(t)$ on $t\ge c$. Hence given $B(M)>0$ the conditional mean tends to $I/C(0)\approx0.064374955841$. Among these targets the limiting proportions with $B(M)>0.1$ and $B(M)>0.2$ are approximately 22.69% and 1.74%, respectively.

## 5. The sharp constant for the upper bound error

First prove the upper bound. Using $H_2(p)=\lfloor(p-1)^2/4\rfloor$, set $q=\lceil2\sqrt M\rceil-1$. Since $q^2<4M$ and squares modulo 4 are 0 or 1,
```math
q^2\le4M-3,\qquad U_0(M)\le\frac{q+2}{\sqrt2}\le\sqrt2+\sqrt{2M-3/2}.
\tag{8}
```

We need only consider $B(M)>0$. First suppose $M>100$ and $M\ne213$. By the unified formula for the minimum sum, at least one row satisfies
```math
g(M)=\frac{p+\delta}{\sqrt d},\qquad
M=H_d(p)+h,\quad 1\le h\le3.
```
If several targets share the same minimum sum, the actual offset is still at least the minimum needed for increment $h$. In the offset table of the unified formula, $T>28$ guarantees enough copies of the main entry for each construction. For smaller $T$, a shortage of main entries can only exclude some constructions. The remaining offsets and increments agree with the table, so its lower bounds on the offsets still apply. Set
```math
u=\frac p{\sqrt d}-\frac{\sqrt d}{2},\quad
v=a_d+\frac{\delta}{\sqrt d}-a_5,\quad j=p\bmod d.
```
We have $u\ge L(M)-1/\sqrt d-\sqrt d/2>25/2$ and
```math
g(M)-\frac{\sqrt5}{2}=u+v,\qquad
2M-\frac32=u^2+2h-\frac32-\frac{(j-d/2)^2}{d}.
```
Substituting the offset table row by row gives the following three rational lower bounds.

| $h$ | Lower bound on $v$ |
|---|---|
| 1 | $v>1/30$, with the sole exception $d=5,j=0,\delta=0$ |
| 2 | $v>1/10$ |
| 3 | $v>1/4$ |

Each row gives $2uv+v^2>2h-3/2$. In the sole exception $v=0$, the constant correction on the right is $2h-3/2-(j-d/2)^2/d=-3/4<0$. Thus $g(M)>\sqrt5/2+\sqrt{2M-3/2}$. Combining this with (8) gives the desired upper bound.

Check the remaining cases individually using the full minimum sum formula. The first seven rows of the table are exactly the targets with $M\le100$ and $B(M)>0$. Including $M=213$, all eight differences are less than $17/100$.

| $M$ | $g(M)$ | $U_0(M)$ |
|---:|---:|---:|
| 8 | $2\sqrt6$ | $7/\sqrt2$ |
| 31 | $4\sqrt5$ | $9$ |
| 37 | $29/3$ | $17/\sqrt3$ |
| 38 | $4\sqrt6$ | $17/\sqrt3$ |
| 58 | $41/\sqrt{12}$ | $12$ |
| 67 | $38/3$ | $22/\sqrt3$ |
| 93 | $51/\sqrt{12}$ | $33/\sqrt5$ |
| 213 | $224/\sqrt{105}$ | $49/\sqrt5$ |

Finally we prove sharpness. In (7) the cell $d=5,r=0,h=1$ has the smallest $\tau_\gamma=a_5$ and satisfies $s_\gamma=1/\sqrt5>c-a_5$. For every $0\le y<c-a_5$ its contribution to $C(y)$ is strictly positive. Hence infinitely many targets satisfy $B(M)>y$, giving
```math
\boxed{\sup_{M\ge1}B(M)=\limsup_{M\to\infty}B(M)=c-a_5=\sqrt2-\sqrt5/2.}
```
In particular the targets $M=5\binom n2+1$ alone suffice to approach the supremum. Start with $n$ copies of $\sqrt5$ and replace one by $2/\sqrt5$ and $3/\sqrt5$. The sum stays fixed while $\Phi$ increases by 1.

## 6. Rates of convergence and tails at varying thresholds

We can also make (1) and (2) hold **uniformly over all real thresholds**, with a somewhat conservative error bound. Denote the proportions on the left before taking limits by $R_K(x),S_X(x)$, respectively. Then
```math
\sup_x|R_K(x)-R(x)|=O\left((\log K/K)^{1/15}\right),
```
```math
\sup_x|S_X(x)-q_1(x)R(x)|=
O\left((\log X/\sqrt X)^{1/15}\right).
\tag{9}
```
For example, taking $u_X=X^{-1/31}$ gives
```math
\#\{M\le X:g(M)-L(M)>c-u_X\}\sim C_W X^{30/31}.
```
Among these targets, the proportion with $g(M)$ on the $d=2$ lattice still tends to 1. Here the threshold may vary with $X$.

**Proof.** Both equidistribution problems require only boxes. For (1) and (2), respectively, take $N=K,\sqrt X$ in dimensions 5 and 6. Group the integer frequency vectors $h$ into shells $`H\le\|h\|_\infty<2H`$, with $H$ ranging over nonnegative powers of 2.

In the first problem the frequencies $\sum_{d\ne1}h_d\sqrt d$ modulo 1 are separated from one another and from zero by at least a constant times $H^{-15}$. In the second problem the real frequencies $\omega$ have the same spacing on the real line. Indeed, subtract two frequencies and in the first case also subtract the nearest integer. The resulting nonzero linear combination has coefficients $O(H)$. Independently choose signs for $\sqrt2,\sqrt3,\sqrt5,\sqrt7$, with the sign of $\sqrt6$ determined by the first two. The product of the 16 values is a nonzero integer, since only even powers of the radicals remain and distinct squarefree radicals are linearly independent. Each of the other 15 factors is $O(H)$, proving the spacing claim.

Hence the sum of reciprocal distances to the nearest integer in the first case and the sum of $|\omega|^{-1}$ in the second are both at most $O(H^{15}\log(2H))$. This follows by ordering the frequencies by distance and summing a harmonic series. This bound also absorbs the additional $\sum|\omega|=O(H^7)$ in (5). Thus by finite geometric sums or (5), the sum of the absolute values of all exponential averages in this shell is
```math
O\left(H^{15}\log(2H)/N\right).
```

To bound the indicator of a box from both sides, enlarge or shrink each coordinate interval by $\epsilon$ at both ends, taking the entire circle or the empty set if needed. Convolve 16 times in each coordinate with the uniform probability density on $[-\epsilon/16,\epsilon/16]$. The total displacement is at most $\epsilon$, so the two functions still bound the original indicator from above and below. Both integrals differ from the original volume by $O(\epsilon)$. Since at least one coordinate frequency has magnitude at least $H$, each Fourier coefficient in the shell has magnitude at most
```math
O\left(H^{-1}\min(1,(\epsilon H)^{-16})\right).
```
Here $1/H$ comes from integrating over the interval itself and the other factors from the 16 convolutions. Summing over shells gives the following difference between the observed proportion and the volume of a box.
```math
O\left(\epsilon+\frac{\epsilon^{-14}\log(2/\epsilon)}N\right).
```
Choose $\epsilon=(\log N/N)^{1/15}$. The exceptions in (4) account for only $O(1/\sqrt X)$. In (3) we can omit the first $\sqrt K$ terms and relax the remaining thresholds by $11/(2\sqrt K)$, changing the volume by only $O(K^{-1/2})$. This proves (9).

Finally, if the error exceeds $c-u$ and $g(M)$ belongs to a lattice with $d\ne2$, then outside the exceptions in (4), both $Y_{2,M}$ and at least one other $Y_{d,M}$ lie in $[c-u,c]$. The total volume of these boxes is $O(u^2)$. Taking $u=X^{-1/31}$ makes both the volume and the counting error $o(u)$, proving the final assertion about conditional proportions.

## 7. Reproduction using rational arithmetic

The following Python program uses only the standard library and reads no external files. Each radical is enclosed between consecutive rationals with denominator $10^{19}$. We use
$q_d(t)=[1+d/2-\sqrt d(t+1/2)]_0^1$
to control the direction of rounding. The program prints lower and upper bounds in 11 lines, first for $\mathbb EW,\mathbb EV$, then for $J_d(0)$ in the order $d=1,2,3,5,6,7$, followed by $C(0)$, $I$ and $I/C(0)$. All units are $10^{-12}$. For example, the bounds on the two means are
```math
\frac{357265312380}{10^{12}}\le\mathbb EW\le\frac{357265312381}{10^{12}},
\qquad
\frac{488693924123}{10^{12}}\le\mathbb EV\le\frac{488693924124}{10^{12}}.
```
The final two sets of assertions check the rational lower bounds in Section 5 and the two medians.

~~~python
from fractions import Fraction as F
from math import isqrt
S = (1,2,3,5,6,7)
N = 10**19
half = F(1,2)
def root(d,b):
    return F(isqrt(d*N*N)+b,N)
def a(d,b):
    return (root(d,b)-1)/2
def cap(b):
    return root(2,b)-half

# b=0 gives a lower bound, b=1 an upper bound. Pass one point for a tail or both endpoints for an integral.
def area(J,b,l=0,u=None):
    lines = [(F(d+2,2),root(d,1-b)) for d in J]
    if u is None:
        p=F(1)
        for z,s in lines:
            p*=max(0,min(1,z-s*(l+half)))
        return p
    cut={l,u}
    for z,s in lines:
        for y in (0,1):
            t=(z-y)/s-half
            if l<t<u: cut.add(t)
    A=F(0)
    cut=sorted(cut)
    for x,y in zip(cut,cut[1:]):
        poly=[F(1)]
        for z,s in lines:
            if z-s*(x+half)<=0:
                poly=[]
                break
            if z-s*(y+half)>=1: continue
            poly=[(z-s*half)*v-s*w for v,w in zip(poly+[0],[0]+poly)]
        A+=sum(q*(y**j-x**j)/j for j,q in enumerate(poly,1))
    return A

def rows(b):
    z=root(10,b)
    for j in range(2): yield 1,[F(2,3),F(5,6)]
    yield 2,[17*z/5-10,6*z-18,6*z-18]
    yield 2,[5*z-15,22*z/5-13]
    for j in range(3): yield 3,[half]+([7*root(2,b)-9] if j==0 else [])
    for j in range(5):
        yield 5,[F(1,4) if j else 0,3*z-9 if j in (1,4) else half]+([4*z-12] if j in (2,4) else [])
    for j in range(6): yield 6,[0,F(2,5) if j else 0]
    for j in range(7): yield 7,[0] if j else [0,0]

def calc(b):
    P=[area(S,b,0,1), area(S[1:],b,0,1)]
    for d in S:
        J=tuple(e for e in S if e!=d)
        P.append(root(d,b)*area(J,b,a(d,1-b),cap(b)))
    C=I=F(0)
    for d,row in rows(1-b):
        J=tuple(e for e in S if e!=d)
        w=root(2*d,b)/(d if d>1 else 2)
        for v in row:
            t=a(d,1-b)+v/root(d,b)
            C+=w*area(J,b,t)
            I+=w*area(J,b,t,cap(b))
    return P+[C,I]

lo,hi=calc(0),calc(1)
lo,hi=lo+[lo[-1]/hi[-2]],hi+[hi[-1]/lo[-2]]
for x,y in zip(lo,hi):
    assert x<=y and y-x<F(1,10**15)
    print(x*10**12//1,(y*10**12//1)+1)

for d,row in rows(0):
    for h,v in enumerate(row,1):
        if d==5 and h==1 and v==0: continue
        assert a(d,0)+v/root(d,1)-a(5,1) > (0,F(1,30),F(1,10),F(1,4))[h]

for J,m in ((S,360958126224),(S[1:],476758388588)):
    assert area(J,0,F(2*m-1,2*10**12))>half
    assert area(J,1,F(2*m+1,2*10**12))<half
~~~
