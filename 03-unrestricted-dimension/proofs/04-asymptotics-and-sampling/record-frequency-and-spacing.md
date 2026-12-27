# The square-root scale of records, Pell phases and arithmetic loss

Let $N(M)$ count the exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion or deletion of zeros. A record occurs only when $N(M)$ strictly exceeds the counts for all smaller targets. Write $M_i$ for the target at record $i$ and $k_i=g(M_i)$ for its minimum sum. By the [basic estimates for record spacings](../../03-growth-and-records/frequency-of-records.md), the spacing between minimum sums at successive records is $k_i^{1/2+o(1)}$ and the number of records up to target $X$ is $X^{1/4+o(1)}$. After division by the leading powers, do the spacings have a limiting distribution and does the record count tend to a constant?

First distinguish two sampling schemes. Uniform sampling over records counts each record once, at its start. Uniform sampling over integer cutoffs $X$ counts the same record at every integer cutoff for which it still holds. Let $F(k^-)$ be the maximum of $\Phi(x)$ subject to $T(x)<k$, and $m_k$ the left endpoint of the integral plateau $g(M)=k$. Set
```math
\alpha=\sqrt2,\quad c=2\alpha-2,\quad Y=\sqrt{2X},\quad
m_k=F(k^-)+1,\quad L_k=k(k-2)-2m_k,\quad
\Delta(X)=4cY-4\max_{m_k\le X,\ g(m_k)=k}L_k .
```
Here $X$ is a positive integer. In the [formula for the maximum number of solutions](lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations), $\Delta(X)$ measures how far the counting parameter $4L_k$ falls short of the leading term of its upper bound. All sufficiently late records satisfy $M_i=m_{k_i}$. To compare candidates, maximize $L_k$ first and break ties in favor of larger $k$. Define the normalized spacing $d_i$ between minimum sums, the normalized parameter increment $e_i$ and the arithmetic loss $Z(X)$ at cutoff $X$ by
```math
d_i=\frac{k_{i+1}-k_i}{\sqrt{k_i}},\qquad
e_i=\frac{L_{k_{i+1}}-L_{k_i}}{\sqrt{k_i}},\qquad
Z(X)=\frac{\Delta(X)}{4\sqrt Y}.
```

All statistics involving $d_i,e_i$ start once this ordering applies and the minimum sums of successive records are strictly increasing. Earlier examples include [successive records on the same plateau](../../03-growth-and-records/frequency-of-records.md). The spacing between their minimum sums is zero, so its reciprocal cannot enter an average. Omitting a fixed finite number of terms leaves the asymptotic record count unchanged.

## Results

1. **The record count has order $X^{1/4}$ and still fluctuates after normalization.** There are $\Theta(X^{1/4})$ records with $M\le X$. After division by $X^{1/4}$ the liminf is strictly less than the limsup, by (23) and (27). Section 7, equation (21), gives a piecewise integral formula with counting error $O_\epsilon(X^\epsilon)$. Under uniform sampling over records the means of $d_i$ and $1/d_i$ are both bounded. Thus, for any arbitrarily small exceptional proportion, two positive constants suffice to bound the remaining spacings between minimum sums from below and above by those constants times $\sqrt{k_i}$.
2. **None of the three empirical distributions over initial segments converges.** For $d_i,e_i$, choose a starting record uniformly among those with $M_i\le X$. Every subsequential limit of either marginal is absolutely continuous, yet every subsequential limit of the joint law is supported on countably many hyperbolas. For $Z(X)$, sample uniformly from the integer cutoffs $1\le X\le T$ instead. Section 3 gives explicit integrals for the distributions along Pell subsequences, allowing some mass to escape to infinity.
3. **The arithmetic loss has an exact distribution on an initial range and an explicit lower bound for large values.** Write
```math
J=(3,5,6,7),\quad \beta=(\sqrt j)_{j\in J},\quad
a_j=\sqrt{2j}-j/2,\quad W=\prod_{j\in J}(a_j,1)\subset\mathbb T^4,\quad
p=|W|=\prod_{j\in J}(1-a_j)=0.006932458502\ldots .
```
Then
```math
\boxed{\displaystyle
\lim_{T\to\infty}\frac1T\#\left\{X\le T:\frac{\Delta(X)}{\sqrt Y}\le z\right\}
=\frac{p z^2}{32c\alpha}
\quad(0\le z\le4\sqrt{c/2}=2.574377\ldots).} \tag{1}
```
and
```math
\boxed{\displaystyle \limsup_{X\to\infty}\frac{\Delta(X)}{\sqrt Y}
>4\sqrt{\frac{3c\alpha}{p}}=90.0661572286\ldots .} \tag{2}
```
Even if we increase the right-hand side by a fixed positive amount, a positive proportion of targets in every sufficiently large interval $[T,2T]$ still exceed the resulting bound.
4. **Uniform two-sided bounds for every spacing remain conditional.** Sections 5 and 6 show that two positive constants bound all sufficiently late $d_i$ from below and above if and only if $\Delta(X)=O(\sqrt Y)$. This is also equivalent to a finite set of inhomogeneous approximation conditions. Whether these conditions hold for the four radicals in this problem remains open here. Nor does the failure of convergence in item 2 imply that the normalized spacings $d_i$ are unbounded.

Measuring spacings in terms of targets gives $(M_{i+1}-M_i)/M_i^{3/4}\sim 2^{3/4}d_i$. By the [relative increment formula](../../03-growth-and-records/frequency-of-records.md), $k_i^{1/6}(N(M_{i+1})/N(M_i)-1)$ is asymptotic to $4(A/(8c))^{2/3}e_i$ when $e_i>0$ and tends to zero when $e_i=0$, where $`A=\sqrt\pi\,\zeta(3/2)/2`$. Thus neither of these normalizations has a unique limiting distribution under ordinary averaging.

## 1. Two-sided bounds for the record count

Put $u_k=\lceil\alpha k\rceil-\alpha k$ and $`\theta_k=\{k\beta\}`$. By the estimates in [Why spacings between minimum sums at successive records are on the square-root scale](../../03-growth-and-records/frequency-of-records.md),
```math
L_k=ck-k\max\left(\alpha u_k,\ \max_{j\in J}\frac{2}{\sqrt j}(a_j-\theta_{k,j})\right)+O(1). \tag{3}
```
When $\theta_k\in W$ the maximum equals $\alpha u_k$. We will also use [equations (3) and (4) of the box lemma](../../../01-bounds/frequencies-and-counting-errors.md). They apply to $(\alpha,\beta)$ because the six distinct square roots of squarefree integers, including $1$, are linearly independent over the rationals.

Take an interval $[U,V]$ with $U<V\le 2U$ and $V-U\ge U^{1/2+\delta}$ for a fixed $\delta>0$. Let $n[U,V]$ be the number of records whose minimum sums lie in this interval. We prove the uniform bounds
```math
p\sqrt c-o(1)
\ \le\ \frac{n[U,V]}{\sqrt V-\sqrt U}
\ \le\ (1+\sqrt2)\sqrt{2c}+o(1). \tag{4}
```

### A sufficiently small arithmetic loss forces a new record

Fix $0<b<\sqrt c/2$. Every sufficiently large $k$ satisfying
```math
\theta_k\in W,\qquad \sqrt k\,u_k \lt b,
```
sets a record. Otherwise an earlier record would have minimum sum $k-r$ with $L_{k-r}\ge L_k$. By (3),
```math
cr+\alpha(k-r)u_{k-r}\le\alpha k u_k+O(1).
```
Hence $r\le(\alpha b/c)\sqrt k+O(1)$ and $u_{k-r}\le u_k+O(1/k)$. On the other hand, $z=u_k-u_{k-r}=\ell-\alpha r$ for an integer $\ell$. Since $|\ell^2-2r^2|\ge1$, we have $r|z|\ge1/(2\alpha)-o(1)$. But the left-hand side is at most $\alpha b^2/c+o(1)$, a contradiction.

The box lemma counts $(2bp+o(1))(\sqrt V-\sqrt U)$ such integers $k$. To see this, subdivide the interval equally and bound the window width on each subinterval by the endpoint values of $b/\sqrt k$. First let $U\to\infty$ with the number of subintervals fixed, then let their number tend to infinity. Taking $b\uparrow\sqrt c/2$ gives the lower bound.

### The spacing between minimum sums and the record increment cannot both be small

By the [proof of the estimates for record spacings and relative increments](../../03-growth-and-records/frequency-of-records.md), every consecutive pair starting in $[U,2U]$ satisfies
```math
k'=k+r,\quad r=U^{1/2+o(1)},\quad
u_k,u_{k'}\le U^{-1/2+o(1)},\quad L_k=ck+O(U^{1/2+o(1)}).
```
Except for $O_\epsilon(U^\epsilon)$ pairs, both endpoints satisfy $L_k=ck-\alpha k u_k+O(1)$. We can also count the exceptions directly by the box lemma, as they must lie simultaneously in two strips of width $U^{-1/2+o(1)}$, one for $u_k$ and one for some $\theta_{k,j}-a_j$.

For each remaining pair let $\ell=\lceil\alpha k'\rceil-\lceil\alpha k\rceil$ and $z=\ell-\alpha r$. Then
```math
e_i=cd_i-\alpha\sqrt k\,z-\alpha d_i u_{k'}+O(k^{-1/2}),\qquad
\boxed{2d_i(cd_i-e_i)=\ell^2-2r^2+o(1).} \tag{5}
```
The error is uniform because $d_i^2u_{k'}+d_i/\sqrt k+z^2=o(1)$. The integer on the right is nonzero.

Set $`x=\sqrt{2c}\,d_i`$, $`y=\sqrt{2/c}\,e_i`$ and $b_0=(\sqrt2-1)/2$. From $x|x-y|\ge1-o(1)$ and $y\ge0$ we get $x+b_0 y\ge1-o(1)$. Indeed, if $x\ge y$ then $x^2\ge1-o(1)$. If $x<y$, use
```math
x+b_0 y\ge(1+b_0)x+b_0(1-o(1))/x,\qquad
2\sqrt{b_0(1+b_0)}=1 .
```
Summing over all pairs starting in $[U,V]$ gives
```math
\sum d_i=(2+o(1))(\sqrt V-\sqrt U),\qquad
\sum e_i=(2c+o(1))(\sqrt V-\sqrt U). \tag{6}
```
The first formula is a Riemann sum for $`\int_U^V t^{-1/2}\,dt`$ with endpoint error $U^{o(1)}$. In the second, summation by parts applied to $L_k-ck$ also gives error $U^{o(1)}$. This proves the upper bound in (4). Moreover, since $1/x\le(1+o(1))(x+y)$ and the exceptional pairs satisfy $1/d_i=U^{o(1)}$, we have
```math
\frac1{n[U,V]}\sum_{k_i\in[U,V]}(d_i+d_i^{-1}+e_i)\ll1 . \tag{7}
```
Summing over dyadic intervals shows that the two constants in (4) also bound the liminf and limsup of the number of records with minimum sum at most $K$ divided by $\sqrt K$. Use $m_k=k^2/2+O(k)$ to return to the target scale.

## 2. Why the normalized spacings and increments have no unique limiting law

Use the unit of norm $1$ given by
```math
\lambda=3+2\alpha,\qquad P_n+\alpha Q_n=\lambda^n .
```
For $h=(h_0,h_1)\in\mathbb Z^2$ write
```math
A_h=\frac{h_0+\alpha h_1}{2\alpha},\qquad B_h=h_0-\alpha h_1 .
```
Every integer pair $(\ell,r)$ has a unique representation $\ell+\alpha r=\lambda^n(h_0+\alpha h_1)$. Equivalently,
```math
r=Q_n h_0+P_n h_1=\lambda^n A_h-\frac{B_h}{2\alpha\lambda^n},
\qquad \ell-\alpha r=\lambda^{-n} B_h. \tag{8}
```

Write $k=s^2\lambda^{2n}$ with $s$ in a fixed compact subinterval of the positive half-line. Discard the exceptions to (5) and restrict to $d_i,e_i\le D$. Then
```math
(d_i,e_i)=\left(\frac{A_h}{s},\ \frac{cA_h}{s}-\alpha s B_h\right)+o(1),\qquad A_h>0 . \tag{9}
```
Only finitely many $h$ are needed. Indeed, $r/\lambda^n$ and $\lambda^n z$ are bounded, so (8) bounds both $A_h,B_h$.

**Every subsequential limit of either marginal is absolutely continuous.** Sample uniformly over $k_i\le K$. Equation (7) gives tightness and rules out limiting mass at zero for $d_i$. Equation (5) confines the joint limit to the curves $`2d(cd-e)\in\{\ell^2-2r^2\ne0:\ell,r\in\mathbb Z\}`$.

Consider each marginal separately. First discard $k_i<\eta K$ and the cases $d_i>D$ or $e_i>D$, at a total cost of $O(\sqrt\eta+D^{-1})$. Choose $\lambda^n\le\sqrt K<\lambda^{n+1}$. The remaining $s$ lie in $[\sqrt\eta,\lambda]$. By (4), the limiting mass of any fixed short interval is at most a constant times its length. Thus for each $h$ every subsequential limit of the distribution of $s$ is absolutely continuous. Each function in (9) is nonconstant and its derivative vanishes at most once, so either coordinate map preserves absolute continuity. Sum over the finite set and let $\eta\downarrow0,\ D\to\infty$ to obtain the claim.

**Convergence over initial segments would force an atom under local sampling.** If the empirical distribution over initial segments of either coordinate converged to $\mu$, then for every fixed $0<\tau<1/4$, uniform sampling over
```math
\lambda^{2n}\le k_i\le (1+\tau)^2\lambda^{2n}
```
would also converge to $\mu$. Indeed, subtract two initial segments. By (4), the proportion of this interval in the longer segment is bounded below by a positive constant which may depend on $\tau$. By (7), we may fix $D$ independently of $\tau$ so that at least half the mass satisfies $d_i,e_i\le D$. Then by (9) at least half of $\mu$ lies in the images of finitely many functions on $[1,1+\tau]$, using the same finite set of $h$ throughout. Letting $\tau\downarrow0$ gives a finite set carrying at least half the mass, a contradiction.

The same argument applies when records are truncated at $M_i\le X$. The two cutoffs differ only for $k=\sqrt{2X}+O(1)$.

## 3. Distributions of the arithmetic loss along Pell subsequences

We now sample uniformly over integer cutoffs $X$. The Pell change of basis in Section 2 encodes both the spacing between minimum sums and the error in approximating $\sqrt2$. The four remaining radicals enter through the following four-by-two phase matrix with entries in $\mathbb T=\mathbb R/\mathbb Z$.
```math
D_n=(Q_n\beta,\ P_n\beta).
```
Take any subsequence with $D_n\to D$. We do not need these matrices to be equidistributed on the torus. Given $s>0$, define
```math
v_s(h)=(-A_h/s,\ s B_h),\qquad
\Lambda_s=v_s(\mathbb Z^2),\qquad
T_t=\{(x,y):x,y\ge0,\ cx+\alpha y\le t\}.
```
The lattice $\Lambda_s$ has covolume $1$. Choose $q$ uniformly in a fundamental parallelogram, independently choose $\theta\in\mathbb T^4$ uniformly, and define
```math
\Phi_{D,s}(t)=\Pr\big(\exists h\in\mathbb Z^2:\ q+v_s(h)\in T_t,\ \theta+Dh\in W\big). \tag{10}
```
Set this quantity to zero for $t<0$. For each finite $t$, only finitely many $h$ are needed, so this is a finite-dimensional volume. It is continuous in $D,s,t$ since the boundary involves only finitely many lines and coordinate endpoints on the torus. Changing the fundamental domain translates $\theta$ according to the lattice index and leaves the probability unchanged.

**Local limit.** Put $R=s\lambda^n$. Sampling uniformly over integer targets in the range $Y\in[R^2,R^2+R^{3/2}]$ gives
```math
\Pr(Z(X)\le t)\longrightarrow\Phi_{D,s}(t). \tag{11}
```
We may also use any interval length $R^{1+\delta}\le H=o(R^2)$ for fixed $\delta>0$. Along the subsequence, $s$ may tend to any positive number. We give the details of the passage from the box lemma to (11).

For each integer $k$ write
```math
x=(Y-k)/R,\quad y=Ru_k,\quad \theta=\theta_k.
```
Restrict $(x,y)$ to a fixed bounded region with $y\ge0$. Summing over these points and then averaging over targets gives measures converging locally weakly to $`dx\,dy\,d\theta`$. It suffices to check boxes. If $y\in I,\ \theta\in E$, the box lemma gives the following count of integers $k$ in an interval of length $H$.
```math
H|I||E|/R+O_\epsilon(H^\epsilon+1)
```
For each interior $k$, the condition $x\in I'$ contributes an interval of $Y$ of length $R|I'|$. Within $O(R)$ of the endpoints, $`\|r\alpha\|\gg1/r`$ leaves only $O(1)$ relevant values of $k$. On passing to counts of integer $X$, multiply each length by $(1+o(1))R^2$ and add $O(1)$, since $X=Y^2/2$. Division by the total number of targets gives the asserted measure limit.

By $m_k=k^2/2+O(k)$ and (3), an integer $k$ satisfying $cY-L_k\le t\sqrt Y$ and $m_k\le X$ must have $x\ge-O(1/R)$, bounded $x,y$, and $\theta$ within $O(1/R)$ of $\overline W$. Inside $W$,
```math
(cY-L_k)/\sqrt Y=cx+\alpha y+o(1).
```
Thus, outside boundary strips of vanishing measure, the condition is exactly $(x,y)\in T_t,\ \theta\in W$. We have retained the actual boundary $m_k\le X$. Integers $k$ just above $Y$ occur only in the boundary strip for $x$.

To avoid double counting, count only the qualifying point with smallest $x$. For another candidate $k+r$, equation (8) gives the exact changes in position and phase as
```math
\left(-\frac{A_h}{s}+\frac{B_h}{2\alpha s\lambda^{2n}},\ sB_h\right),\qquad D_nh .
```
When both points stay in a bounded set, only finitely many $h$ are needed. Conversely, given such an $h$, if the new vertical coordinate lies strictly in $(0,R)$ then the corresponding integer must be $\lceil\alpha(k+r)\rceil$. Thus the measure limit just proved shows that the desired probability tends to
```math
\int_{T_t\times W}
\mathbf1\{\text{no } A_h>0\text{ satisfies }(q+v_s(h),\theta+Dh)\in T_t\times W\}
\,dq\,d\theta .
```
In (10), sum over the possible indices of the point with smallest horizontal coordinate and translate the fundamental domain and the phase. This gives exactly the integral above. Selecting the point in this way retains all phase correlations among the candidates.

**Ordinary initial segments and logarithmic averages.** Take $T_n=\lfloor(s\lambda^n)^4/2\rfloor$. Along the same subsequence,
```math
\frac{\#\{X\le T_n: Z(X)\le t\}}{T_n}
\longrightarrow \frac4{s^4}\int_0^s w^3\Phi_{D,w}(t)\,dw . \tag{12}
```
For $w$ in any compact subinterval of the positive half-line, the error in (11) relative to $\Phi_{D_n,w}$ tends uniformly to zero. Otherwise a further convergent subsequence would give a contradiction. Divide the long interval into short intervals as above, integrate with $X=(w\lambda^n)^4/2$ and then let the omitted left endpoint tend to zero. This proves (12). Since we allow $s_n\to s$, taking $1\le s\le\lambda$ and all matrix accumulation points gives every subsequential limit over initial segments.

If $\frac1N\sum_{n=0}^{N-1}\delta_{D_n}$ converges weakly to $\nu$ along some subsequence, then along that subsequence
```math
\frac1{\log T}\sum_{X\le T}\frac{\mathbf1_{\{Z(X)\le t\}}}{X}
\longrightarrow \int\!\int_1^\lambda\Phi_{D,s}(t)\frac{ds}{s\log\lambda}\,d\nu(D),
\qquad T=\lfloor\lambda^{4N}/2\rfloor. \tag{13}
```
This follows by averaging over complete Pell periods using $`dX/X=4\,ds/s`$ in each. The last incomplete period has no effect on the limit. Equation (13) does not assume uniqueness of $\nu$.

## 4. First overlap and covering by triangles

### The scale determines the first overlap

The expected number of hits in (10) is $p|T_t|=pt^2/(2c\alpha)$. For $h\ne0$ write $(u,v)=v_s(h)$ and put
```math
b_s(h)=\max\big(cu_++\alpha v_+,\ c(-u)_++\alpha(-v)_+\big),\qquad
b(D,s)=\min_{\substack{h\ne0\\ |W\cap(W-Dh)|>0}} b_s(h).
```
where $u_+=\max(u,0)$. The set of translations placing two points separated by $v_s(h)$ inside the triangle has area $`(t-b_s(h))_+^2/(2c\alpha)`$. Take the larger of the two lower bounds in each coordinate and the smaller upper bound on the hypotenuse. Hence
```math
\Phi_{D,s}(t)=\frac{pt^2}{2c\alpha}\quad(0\le t\le b(D,s)),\qquad
\Phi_{D,s}(t)<\frac{pt^2}{2c\alpha}\quad(t>b(D,s)). \tag{14}
```
The second inequality follows because there is positive probability of at least two hits. The index set is nonempty. Among sufficiently many $Dh$ on the torus there must be two points whose difference lies in the interior of $W-W$.

Since $|uv|=|h_0^2-2h_1^2|/(2\alpha)\ge1/(2\alpha)$,
```math
b_s(h)\ge\max(c|u|,\alpha|v|)\ge\sqrt{c/2}.
```
Equations (14) and (12) give (1).

Now fix any accumulation point $D$. On $1\le s\le\lambda$, only finitely many $h$ enter the minimum because any admissible $h$ gives a preliminary upper bound. Each function $b_s(h)$ has the form $a/s+bs$ or $\max(a/s,bs)$, with $a,b>0$. Each level set is finite, so $b(D,s)$ cannot be constant on any open interval. Take $t$ between two distinct thresholds. By (14), $\Phi_{D,s}(t)$ varies with $s$. If the right-hand side of (12) were constant for all $s$, differentiation with respect to $s$ would force $\Phi_{D,s}(t)$ to be constant, a contradiction. Thus the ordinary empirical distributions over initial segments have a continuum of distinct subsequential limits. This argument requires only a single matrix accumulation point.

### How many points are needed to cover the plane?

Using only the condition that the expectation is below $1$ yields $4\sqrt{2c\alpha/p}=73.5387\ldots$. To prove (2) we give an area argument tailored to this lattice.

Multiply the coordinates by $(c,\alpha)$. The triangle becomes $`S_t=\{x,y\ge0:x+y\le t\}`$ and the lattice covolume becomes $c\alpha$. Fix a phase $\theta$ and keep the centers $`-(c\,v_{s,1}(h),\alpha\,v_{s,2}(h))`$ satisfying $\theta+Dh\in W$. If $\Phi_{D,s}(t)=1$, then for almost every $\theta$ the translates of $S_t$ with right angles at these centers cover the whole plane. Indeed, they first cover almost every point in one fundamental domain. Translate the fundamental domain in turn by each lattice vector, translating $\theta$ accordingly, then use the fact that a locally finite union of closed triangles is closed.

In such a covering, assign each point $(x,y)$ to the center $(a,b)$ maximizing $a+b$ among those with $a\le x,b\le y$. Break ties in favor of larger $a$. Since we have a covering, the chosen center lies in the square of side $t$ extending southwest from the point, and its assigned region lies in its own triangle. Translate one center to the origin. Its region is the first quadrant with the northeast quadrants of all higher-priority centers removed. Up to boundaries, this is a finite staircase.

Suppose the staircase has $m$ steps of positive width, with successive right endpoints at horizontal coordinates $x_1,\ldots,x_m$, and set $x_0=0$. Step $i$ has height at most $t-x_i$. Write $l_i=x_i-x_{i-1}$ and add $l_{m+1}=t-x_m$. The area is then at most
```math
\sum_{i=1}^m l_i(t-x_i)
=\frac{t^2-\sum_{i=1}^{m+1}l_i^2}{2}
\le t^2\frac{m}{2(m+1)}
\le t^2\left(\frac13+\frac{m-2}{18}\right). \tag{15}
```
The last step uses the tangent line at $m=2$. Each staircase has $m-1$ reentrant corners, all at other centers. A center can serve as a reentrant corner at most once, since a small square immediately southwest of it can belong to only one region.

Equality throughout (15) is impossible on this lattice. It would require $m=2$, both step widths equal to $t/3$ and successive heights $2t/3,t/3$. Thus there would be a center $(t/3,t/3)$, and the rightmost boundary would come from a center $(2t/3,b)$ with $b\le0$. Projection of the lattice onto the horizontal axis is injective, since in (8) $A_h=0$ implies $h=0$. The latter lattice vector would have to be twice the former, a contradiction. For fixed $s,t$, all relative centers that can cut out a staircase lie in a bounded square, since they have higher priority and their quadrants must meet $[0,t]^2$. Thus only finitely many shapes are possible, and we may subtract a uniform amount $\xi>0$ from the last upper bound in (15).

Sum over a square of side $L$. Enlarging it by $t$ in each direction includes every center that can contribute to the covering. Counting reentrant corners requires at most one more strip of width $t$, so $\sum(m-2)\le O_{s,t}(L+1)$. Integrating over $\theta$ gives an average of $pL^2/(c\alpha)+O_{s,t}(L+1)$ centers in the enlarged square. Dividing by $L^2$ and passing to the limit, we see that a covering requires
```math
1\le\frac{p}{c\alpha}\left(\frac{t^2}{3}-\xi\right).
```
Thus at $t_0=\sqrt{3c\alpha/p}$ we have $\Phi_{D,s}(t_0)<1$ for all $D,s$. By compactness of $D\in\mathbb T^{4\times2}$ and $1\le s\le\lambda$ and by continuity, a single $\epsilon>0$ suffices to give $\Phi_{D,s}(t_0+\epsilon)\le1-\epsilon$. Summing (11) over short intervals gives (2) and the asserted positive proportion.

## 5. The size of the loss at each Pell scale

To formulate the question of uniform bounds by constant factors, we need a finite list of matrices associated with $W$. For a matrix or vector, let $`\|\cdot\|_{\mathbb T}`$ denote the maximum of the distances of its entries to the nearest integer, measuring distance modulo $1$. Write $|\cdot|_\infty$ for the usual maximum norm.

**Finite list lemma.** There exists a nonempty finite list $\mathcal C$ depending only on $W$. Each entry $C$ is a $q\times4$ integer matrix of full row rank, with $1\le q\le4$, and the list has the following properties.

- $C\overline W\ne\mathbb T^q$, so the projection leaves an open set uncovered.
- For any four-by-two phase matrix $D$, if some $\theta$ satisfies $\theta+Dh\notin W$ for every $|h|_\infty\le L$, then some $C\in\mathcal C$ satisfies $`\|CD\|_{\mathbb T}\ll 1/L`$.
- If a closed subgroup $H\subseteq\mathbb T^4$ satisfies $W+H\ne\mathbb T^4$, then some matrix $C$ in the list vanishes on $H$.

We can generate the list from the window alone without enumerating targets.

Start with $G=\mathbb T^4$. Each node $G$ is the common kernel of the integer rows chosen so far. If $W+G\ne\mathbb T^4$, stop and take as $C$ a basis of the integer module generated by these rows, leaving the kernel $G$ unchanged. Then $CW\ne\mathbb T^q$. In fact $C\overline W$ does not cover the torus either.

Translate the window to a box starting at zero, of side lengths $w_j=1-a_j$. In the parameter range $0<w_j<1$, the condition that the closed box projects onto the torus is a Boolean combination of finitely many rational linear inequalities. Indeed, it suffices to check whether every point in the unit cube has a preimage. There are only finitely many choices of integer translations modulo $1$. We may eliminate the variables one at a time by pairing upper and lower bounds, first taking complements for universal quantifiers. If the closed box covers and the open box does not, the parameters must lie on a rational hyperplane. Otherwise the covering would persist when all sides are shortened slightly, and translating the smaller closed box into the open box gives a contradiction. Here $1,w_3,w_5,w_6,w_7$ are linearly independent over the rationals since the irrational parts of the four lengths are $-\sqrt6,-\sqrt{10},-2\sqrt3,-\sqrt{14}$ respectively.

If $W+G=\mathbb T^4$, choose a continuous nonnegative function $f$ positive in $W$ and zero outside, for instance the product of four triangular tent functions. Let $f_G$ be its uniform average along $G$. Then $\min f_G=m>0$. Choose a trigonometric polynomial $P$ approximating $f$ uniformly to within $m/4$. For each frequency $b$ of this polynomial that is nontrivial on $G$, create a child node $G\cap\ker b$. The process must terminate, since along each path the integer row module strictly increases and $\mathbb Z^4$ admits no infinite strictly increasing chain of submodules (the union has a finite generating set). Each node has finitely many children, so the entire tree is finite.

If every $h$ in the box misses the window, the average of $P_G-P$ over these $h$ is at least $m/2$. But $P_G-P$ contains only the listed nontrivial frequencies. Summing geometric series in each integer index, we find that some listed $b$ satisfies $`\|bD\|_{\mathbb T}\ll_G 1/L`$. Continue down this branch to a leaf. Passing to a basis of the row module changes only the constant. If instead a closed subgroup $H$ has a coset missing the window, start with $H\subseteq G$ and average over the missing coset of $H$. Some listed $b$ must be trivial on $H$. Descending the tree gives the third assertion. One can also check the correspondence between kernels and integer row modules coordinate by coordinate after putting the integer matrix in Smith normal form.

### Two-sided estimates at each scale

Set
```math
R=\lambda^n,\qquad
\rho_n=\min_{C\in\mathcal C}\|CD_n\|_{\mathbb T}.
```
Then $\rho_n>0$ and
```math
\boxed{\displaystyle
\max_{R^2\le Y\le 2R^2} Z(X)\asymp \rho_n^{-1}.} \tag{16}
```
More strongly, the lower bound holds for a positive proportion of integer targets in the interval, uniformly in $n$. We may replace the interval by $aR^2\le Y\le bR^2$ for any fixed $0<a<b$, with constants allowed to depend on $a,b$.

First we show that $\rho_n^{-1}=R^{o(1)}$. Fix $C$, write $\gamma=C\beta$ and let $a,b$ be nearest integer vectors to $Q_n\gamma,P_n\gamma$ respectively. Since $P_n^2-2Q_n^2=1$, there is a unique representation
```math
a=Q_n m+P_n r,\qquad b=P_n m+2Q_n r,\qquad m,r\in\mathbb Z^q .
```
Set $\delta=\gamma-m-\alpha r$. Then
```math
Q_n\gamma-a=Q_n\delta-r/R,\qquad
P_n\gamma-b=P_n\delta+\alpha r/R .
```
Thus we have the uniform comparison
```math
\|CD_n\|_{\mathbb T}\asymp R|\delta|_\infty+|r|_\infty/R . \tag{17}
```
For every row, $\gamma_j$ lies outside $\mathbb Q(\alpha)$. The product lower bound in the proof of the box lemma gives $|\delta_j|\gg_\epsilon(1+|r_j|)^{-1-\epsilon}$, while $|r|_\infty\ll R$. This yields the required estimate.

**Upper bound.** Fix $Y\asymp R^2$. In the plane $(x,y)=((Y-k)/R,R(\ell-\alpha k))$ initially allow arbitrary integers $k,\ell$. These points form a translated lattice with two uniformly bounded basis vectors given by (8) and covolume $1$. Set $L=\lceil K/\rho_n\rceil$ for a sufficiently large fixed constant $K$. Choose a lattice point within $O(1)$ of $(K_1L,K_1L)$. For sufficiently large $K_1$, adding all lattice vectors with $|h|_\infty\le L$ to this point gives $0<x,y\ll L$ throughout. Since $L=R^{o(1)}$, this ensures $k<Y$ and $\ell=\lceil\alpha k\rceil$. The phases are exactly $\theta+D_n h$. By the finite list lemma at least one hits $W$, so (3) gives $Z(X)\ll L$.

**Lower bound.** We need only treat sufficiently small $\rho_n$. The positive proportion result of Section 4 handles the rest. Choose a minimizing $C$. Since $C\overline W$ leaves an open set uncovered and $C$ has full row rank, there is a fixed open box $E_C\subset\mathbb T^4$ such that $CE_C$ is a positive distance from $C\overline W$. In the middle of the range of $k$, take
```math
0 \lt u_k<1/R,\qquad \theta_k\in E_C .
```
The box lemma gives $\gg R$ such integers, with pairwise distances $\gg R$. For each such $k$ take $k\le Y\le k+\kappa R$ with a fixed $\kappa>0$ small enough to make the intervals disjoint.

If a candidate $k'$ satisfies $(cY-L_{k'})/\sqrt Y\le b_0/\rho_n$, then (3) forces
```math
|k'-k|/R+Ru_{k'}\ll 1+b_0/\rho_n,\qquad
\operatorname{dist}(\theta_{k'},\overline W)\ll(1+b_0/\rho_n)/R=o(1).
```
By (8), the difference between the two integer values of $k$ corresponds to $`|h|_\infty\ll1+b_0/\rho_n`$, so the projected phase changes by at most $O(\rho_n+b_0)$. First choose $b_0>0$ sufficiently small and then restrict to sufficiently small $\rho_n$. This makes it impossible to reach the stated neighborhood of $C\overline W$ from $CE_C$. The list is finite, so the constants can be uniform. The short intervals have total length $\gg R^2$, giving the lower bound for a positive proportion.

## 6. Equivalent conditions for uniform bounds on the normalized spacings

For each matrix $C$ in the list, define
```math
\mathfrak b(C)=
\inf_{r\in\mathbb Z^q,\ r\ne0}
|r|_\infty\,\|C\beta-\alpha r\|_{\mathbb T}.
```
We may choose a separate integer $r_j$ for each row. We have the following chain of equivalences.
```math
\boxed{\begin{aligned}
&\mathfrak b(C)>0\quad(\text{every } C\in\mathcal C)\\[0pt]
\Longleftrightarrow\quad &\inf_n\rho_n>0\\[0pt]
\Longleftrightarrow\quad &\Delta(X)=O(\sqrt Y)\\[0pt]
\Longleftrightarrow\quad &0<\liminf_i d_i\le\limsup_i d_i<\infty\\[0pt]
\Longleftrightarrow\quad &\limsup_i d_i<\infty .
\end{aligned}} \tag{18}
```

The first step uses (17). If $`\|CD_n\|_{\mathbb T}\to0`$ along a subsequence, then the corresponding vectors satisfy $`|r|_\infty|\delta|_\infty\to0`$ and $`|r|_\infty\to\infty`$. Conversely, suppose $`H=|r|_\infty`$, $\delta=C\beta-m-\alpha r$, $\epsilon=|\delta|_\infty$ and $H\epsilon\to0$. Choose $\lambda^n\asymp\sqrt{H/\epsilon}$ and apply the two identities preceding (17) to these $m,r$. This gives $`\|CD_n\|_{\mathbb T}\ll\sqrt{H\epsilon}`$. The second step is (16) on the interval $[R^2,\lambda^2 R^2]$.

If $\Delta(X)=O(\sqrt Y)$, then by (3) the minimum sum of the current record must satisfy $|k-Y|\ll\sqrt Y$ and $u_k\ll1/\sqrt Y$. Apply this just before and at the next record to obtain $d_i\ll1$. Moreover, $`\|\alpha(k_{i+1}-k_i)\|\gg1/(k_{i+1}-k_i)`$ yields $d_i\gg1$.

### How a hole in phase space creates a long interval without records

Finally we prove that $\mathfrak b(C)=0$ forces $\limsup d_i=\infty$. Among such matrices $C$ in the list choose one with the fewest rows $q$. Keep $H,\epsilon,\delta$ as above and pass to a subsequence with
```math
H\epsilon\to0,\qquad \delta/\epsilon\to v,\qquad |v|_\infty=1 .
```
Let $V$ be the closure of the line $\mathbb R v$ in $\mathbb T^q$. We claim that
```math
CW+V=\mathbb T^q . \tag{19}
```
Otherwise $H'=C^{-1}(V)$ is a closed subgroup satisfying $W+H'\ne\mathbb T^4$. By the third assertion of the finite list lemma, some $C'$ vanishes on $H'$. Since $H'$ contains $\ker C$, we have $C'=BC$ for an integer matrix $B$. This follows from Smith normal form, or by viewing each row as a torus character factoring through the surjection $C$. Moreover $Bv=0$, so $C'$ has fewer than $q$ rows. The integer vector $Br$ has size $O(H)$ and error $O(\epsilon)$, giving $\mathfrak b(C')=0$. Here $Br$ cannot have a bounded subsequence, since then every entry of $C'\beta$ would lie in $\mathbb Q(\alpha)$. This contradicts the minimal number of rows.

Take a point outside $C\overline W$. By (19) and density of the positive ray in $V$, we can choose an open box $E$ with $\overline E\subset W$ and constants $0<a<b$ such that
```math
C\theta+t v\quad(\theta\in E,\ a\le t\le b)
```
stays a fixed positive distance from $C\overline W$. For density of the positive ray, use compactness to find arbitrarily large positive return times approaching the origin and then approximate negative times.

Choose a new observation scale $S=K\sqrt{H/\epsilon}$ for a sufficiently large fixed constant $K$. The box lemma ensures that in $[S^2,2S^2]$ we can choose
```math
\theta_k\in E,\qquad u_k<1/S,\qquad L_k=ck+O(S).
```
Consider $k'=k+l$ with $a/\epsilon\le l\le b/\epsilon$. To set a record it must satisfy $L_{k'}\ge L_k$. Since $1/\epsilon=o(S^2)$, equation (3) gives
```math
u_{k'}+\operatorname{dist}(\theta_{k'},\overline W)
\ll\frac{S+1/\epsilon}{S^2}=o(1).
```
But on the torus we have the exact identity
```math
C\theta_{k'}=C\theta_k+l\delta-r(u_{k'}-u_k).
```
where $l\delta$ is within $o(1)$ of $(l\epsilon)v$ and the last term has size at most
```math
O(H/S+H/(\epsilon S^2))=o(1)+O(K^{-2}).
```
Fix $K$ sufficiently large and then let $H\epsilon\to0$. This keeps $C\theta_{k'}$ inside the hole, a contradiction. Hence this entire interval contains no record. The consecutive records spanning it satisfy
```math
d_i\gg\frac{1}{\epsilon S}\asymp\frac1{\sqrt{H\epsilon}}\to\infty .
```
This completes (18). We deliberately changed the observation scale here. A large value in (16) alone does not directly imply a long spacing at the same location.

## 7. An integral formula for spacings and fluctuations in the record count

We return to uniform sampling over the starting points of records. We have proved that the distribution of normalized spacings fails to converge. This alone does not imply fluctuations in the count. We now give a finite integral formula for counts, spacings and increments together and prove that **the record count divided by $X^{1/4}$ still fails to converge**. The counting error grows more slowly than any fixed positive power.

### Looking backward and forward

Again take $R=\lambda^n$ and fix $0<a<b$. This time use the same $R$ to rescale the entire range of $k$. Write
```math
t=k/R^2\in[a,b],\qquad y=Ru_k,\qquad \theta=\theta_k,\qquad
g_t(h)=cA_h-\alpha t B_h .
```
Define the height bound imposed by earlier candidates by
```math
T_n(t,\theta)=\min\{B_h:A_h>0,\ B_h>0,\ g_t(h)<0,\ \theta-D_nh\in W\}. \tag{20}
```
For $0<y<T_n(t,\theta)$, consider the set
```math
A_h>0,\qquad y+B_h>0,\qquad g_t(h)>0,\qquad \theta+D_n h\in W
```
and let $h_+(t,\theta,y)$ be the index $h$ with smallest $A_h$ in this set. Injectivity of the horizontal projection ensures uniqueness whenever the minimum is attained. Here $T_n$ is a height function, distinct from the target cutoff in Section 3.

For every fixed bounded Lipschitz function $f$ we have
```math
\boxed{\begin{aligned}
&\sum_{aR^2\le k_i\le bR^2} f(k_i/R^2,d_i,e_i)\\[0pt]
&= R\int_a^b\!\int_W\!\int_0^{T_n(t,\theta)}
 f\left(t,\frac{A_{h_+}}{\sqrt t},\frac{g_t(h_+)}{\sqrt t}\right)
\,dy\,d\theta\,dt+O_{a,b,f,\epsilon}(R^\epsilon)
\end{aligned}} \tag{21}
```
for each $\epsilon>0$. In particular, taking $f=1$ gives the count, and dividing by this result normalizes the formula for uniform sampling over records. The right-hand side retains the actual $D_n$, so it also applies at scales approaching the holes of Section 5.

**Only $R^{o(1)}$ indices need checking.** Set $L=\lceil K/\rho_n\rceil$ for sufficiently large $K$. By the finite list lemma, every translated index square $h_0+[-L,L]^2$ contains an index hitting any prescribed translate of $W$, for either choice of $\pm D_n$. Place the center of the square first in the open cone
```math
A_h>0,\qquad B_h>0,\qquad cA_h<\alpha a B_h
```
and then in the open cone $A_h>0,\ B_h>0,\ cA_h>\alpha b B_h$. Both squares can lie entirely inside their respective cones with $`|h|_\infty=O_{a,b}(L)`$, since the map to $(A_h,B_h)$ is an invertible linear transformation. The first square ensures $T_n=O(L)$, and the second ensures that the minimizing future index satisfies $A_h=O(L)$. The slope restrictions and $y+B_h>0$ force the other coordinate of each optimizing index to be $O(L)$ as well. Thus only $O(L^2)=R^{o(1)}$ indices need checking in total.

**Replacing actual records by the two comparisons.** By the upper bound in (16) and by (3), both the actual record and the next record satisfy $Ru_k=O(L)$, and the spacing between their minimum sums is $O(RL)$. Here we apply (16) uniformly for $Y\asymp R^2$, including the target immediately before the next record. For any candidate integer $k$ satisfying $Ru_k=O(L),\ \theta_k\in W$, any smaller integer giving a better result must be within $O(RL)$ of $k$. To find the next record we likewise need only look ahead by a distance of this order. If an integer $k'$ in this range improves the result, it must satisfy
```math
Ru_{k'}=O(L),\qquad \operatorname{dist}(\theta_{k'},\overline W)=O(L/R).
```
Equation (8) shows that these comparisons involve only $|h|_\infty=O(L)$. Enlarge the implied constant once to include them all.

Together the two types of error below affect only $R^{o(1)}$ starting points.

1. We have $Ru_{k'}=O(L)$, but the phase lies outside $W$ at distance $O(L/R)$ from $\overline W$. The box lemma gives $O(L^2)+R^{o(1)}$ such integers $k$, including exceptional starting points themselves. Each $k$ can affect starting points corresponding to at most $O(L^2)$ indices.
2. Some comparison index satisfies $|g_t(h)|\ll L^2/R$. Every nonzero index satisfies $|A_h B_h|\ge1/(2\alpha)$, so $|B_h|\gg1/L$. For each index the relevant $k$ lie in an interval of length $O(RL^3)$. Restrict further to $Ru_k=O(L)$. By $`\|r\alpha\|\gg1/r`$, there are at most $O(1+L^4)$ starting points.

Outside these exceptions, take $r$ as in (8). For the relevant indices $r>0$ is equivalent to $A_h>0$, and ordering by $r$ agrees with ordering by $A_h$. Indeed, any two distinct horizontal coordinates differ by $\gg1/L$, whereas $r/R-A_h=O(L/R^2)$. For endpoints in $W$ the backward and forward comparisons are respectively
```math
L_{k-r}-L_k=-R g_t(h)+O(L^2),\qquad
L_{k+r}-L_k= R g_t(h)+O(L^2).
```
The earlier candidate has vertical coordinate $y-B_h$, which must be positive to give the correct ceiling. It also needs $g_t(h)<0$ to produce a larger counting parameter. Thus there is no better earlier candidate if and only if $y<T_n(t,\theta)$. A later candidate has vertical coordinate $y+B_h$, and $h_+$ gives exactly the first improvement. All relevant vertical coordinates are $O(L)<R$, so no further upper bound is needed. A vertical coordinate of zero is impossible for the positive integers $k$ considered here, and ties in $L$ are already covered by the second error type.

**Integration error.** Partition $(t,y,\theta)$ at $g_t(h)=0$, at $y=\pm B_h$ and at all coordinate endpoints of translated windows. This produces only $L^{O(1)}=R^{o(1)}$ boxes. Within each box the comparison results are fixed. For each box, $t$ determines an interval for $k$, and $y$ corresponds to an interval shortened by a factor of $R$. The box lemma gives a count equal to $R$ times the volume plus $R^{o(1)}$. To include $f$, sum by parts in $t$. The variation within a box is $O_{a,b,f}(1+L)$. Replacing the actual $d_i,e_i$ by the arguments in (21) gives error $O_{a,b,f}(L^2/R)$ per starting point. By (4) the total error is still $R^{o(1)}$. This proves (21).

If $D_n\to D$ and $CD\ne0$ for every matrix in the list, then $L$ stays bounded along this subsequence. There are only finitely many indices and the comparison boundaries have measure zero. Thus after dividing (21) by $R$ we may pass directly to the limit by replacing $D_n$ with $D$. We do not make this exchange of limits when $CD=0$.

### The leading coefficient of the record count also fluctuates

Let $`I_n(t)=\int_W T_n(t,\theta)\,d\theta`$. It is nonincreasing in $t$ because the set of admissible earlier indices in (20) can only grow. By (21),
```math
\frac{n[aR^2,bR^2]}{R}=\int_a^b I_n(t)\,dt+o(1). \tag{22}
```
The key is that $I_n$ must have a downward jump bounded away from zero in a fixed interval, with only finitely many possible jump locations.

Choose a closed box $E\subset W$ of positive volume at a positive distance from the boundary. For any $D_n$ the pigeonhole principle gives $1\le m\le M$ such that $D_n(m,0)$ lies closer to zero than this distance, with $M$ depending only on $E,W$. The index $(m,0)$ gives $A_h=m/(2\alpha), B_h=m$, so
```math
T_n(t,\theta)\le M\qquad(t>c/4,\ \theta\in E).
```
On the other hand, every admissible earlier index satisfies
```math
\alpha t B_h>cA_h,\qquad A_hB_h\ge1/(2\alpha),\qquad
B_h>\sqrt{c/(4t)} .
```
Take fixed $t_1>0$ sufficiently small and $t_2>c/4$. On $E$ the truncated function $\min(T_n,2M)$ drops from $2M$ to at most $M$. It can drop only at finitely many fixed values $cA_h/(\alpha B_h)$, since $0<B_h\le2M$ and $0<A_h<2\alpha t_2M/c$ (the endpoint bounds may be widened slightly). After integration, there must be a fixed $t_0$ and infinitely many $n$ for which the left and right limits of $I_n$ at $t_0$ differ by at least some constant $\eta>0$. The portion removed by truncation and the integral over $W\setminus E$ are also nonincreasing, so they cannot cancel this drop.

If the number of records with minimum sum at most $K$ divided by $\sqrt K$ converged to $B$, then (22) would tend to $B(\sqrt b-\sqrt a)$ on every fixed interval. Take intervals of the same small fixed length $l$ immediately to the left and right of $t_0$. Along the subsequence above, the two averages differ by at least $\eta$. But the assumed limit would give a difference of
```math
B\frac{2\sqrt{t_0}-\sqrt{t_0-l}-\sqrt{t_0+l}}{l}\longrightarrow0
\qquad(l\downarrow0).
```
This is a contradiction. Since $m_k=k^2/2+O(k)$, returning to targets gives
```math
\boxed{\displaystyle
0<\liminf_{X\to\infty}\frac{\#\{i:M_i\le X\}}{X^{1/4}}
<\limsup_{X\to\infty}\frac{\#\{i:M_i\le X\}}{X^{1/4}}<\infty .} \tag{23}
```

### Explicit bounds depending on the Pell phase

Equation (22) also gives a consequence involving only elementary constants. Temporarily omit the phase condition in (20) and define
```math
J_0(t)=\min\{B_h:A_h>0,\ B_h>0,\ cA_h<\alpha t B_h\}.
```
For every $n$ we have
```math
p J_0(t)\le I_n(t)\le J_0(t). \tag{24}
```
The lower bound is immediate. For the upper bound, take an index $h$ attaining $J_0$. Repeatedly translate $\theta\in W$ by $-D_nh$ and let $m(\theta)$ be the first positive return time to $W$. Then $m(\theta)h$ is also an admissible earlier index, so $T_n(t,\theta)\le m(\theta)J_0(t)$. Moreover $`\int_W m(\theta)\,d\theta\le1`$, since the translates of $`\{\theta\in W:m(\theta)>j\}`$ by $-jD_nh$ for $j=0,1,\ldots$ are pairwise disjoint. This also proves that returns occur almost everywhere.

Write $z=4t/c,\ \sigma=2-\alpha$. Then
```math
J_0(cz/4)=
\begin{cases}
1,&1 \lt z\le\lambda,\\[0pt]
\sigma,&\lambda \lt z\le\lambda^2,
\end{cases}
\qquad J_0(\lambda^2t)=\lambda^{-1}J_0(t). \tag{25}
```
Indeed, the admissibility conditions are exactly $0<h_0+\alpha h_1<z(h_0-\alpha h_1)$ and $B_h>0$. Multiplication by $\lambda$ increases the ratio of the two conjugates by a factor of $\lambda^2$ and scales the vertical coordinate by $\lambda^{-1}$. On the first interval use $(1,0)$. If $B_h<1$, then $0<h_1<(\lambda-1)/(2\alpha)<2$, leaving only $(2,1)$, whose ratio is exactly $\lambda$. On the second interval use $(2,1)$. If the ratio is strictly below $\lambda^2$, multiplying $h_0+\alpha h_1$ by $\lambda^{-1}$ gives a new index whose second component is a negative integer. Its vertical coordinate is at least $2+\alpha$, so the original vertical coordinate is at least $(2+\alpha)/\lambda=\sigma$.

Set $K=\sqrt{2X}$, choose $n$ so that $z=4K/(c\lambda^{2n})\in[1,\lambda^2)$, and define
```math
C(z)=\frac1{\sqrt{(2+\alpha)z}}
\begin{cases}
z+2+\alpha,&1\le z\le\lambda,\\[0pt]
\sigma z+\lambda,&\lambda\le z\le\lambda^2 .
\end{cases}
```
Then
```math
\boxed{\displaystyle
p\,C(z)-o(1)\ \le
\ \frac{\#\{i:M_i\le X\}}{X^{1/4}}\ \le\ C(z)+o(1).} \tag{26}
```
Integrate (24) from zero to $t=cz/4$, multiply by $R$ and divide by $X^{1/4}$. More precisely, first use (22) on intervals a fixed distance from zero. For the part near zero, sum (4) over dyadic intervals and then let the cutoff tend to zero. Monotonicity and continuity of the integral allow us to bracket the moving right endpoint. Summing (25) piecewise gives $`\int_0^1 J_0(cu/4)\,du=1+\lambda\sigma=3+\alpha`$ and hence the two branches above.

Each branch has minimum $2$. The maximum occurs at the endpoints of the period. Combining this with (23) gives
```math
\boxed{\displaystyle
2p\le\liminf_{X\to\infty}\frac{\#\{i:M_i\le X\}}{X^{1/4}}
<\limsup_{X\to\infty}\frac{\#\{i:M_i\le X\}}{X^{1/4}}
\le\frac{3+\sqrt2}{\sqrt{2+\sqrt2}}.} \tag{27}
```
The outer constants are approximately $0.0138649170$ and $2.3889551652$. We make no claim of optimality.

## Remaining arithmetic questions

For example, suppose
```math
\liminf_{|r|\to\infty}|r|\,\|\sqrt3-r\sqrt2\|=0,
```
Then the one-row matrix projecting onto the first coordinate already leaves a hole. Equation (17) and the third assertion of the finite list lemma, or the one-dimensional argument of Section 6 applied directly, give $\limsup d_i=\infty$. More generally, for every nonzero integer row $b$ satisfying $\sum_{j\in J}|b_j|(1-a_j)<1$, the projection $bW$ leaves a hole. Inhomogeneous lower bounds for these rows are necessary for a uniform upper bound on the normalized spacings.

We have proved neither that the liminf above is zero nor that it is positive. The $|r|^{-1-\epsilon}$ lower bound in the box lemma does not decide this. Section 5 gives a procedure to generate the finite list of matrices without enumerating it in full. Equations (1), (2), (4), (5), (21), (23) and (27) and the failure of convergence under ordinary averaging are independent of these open questions.

By [Part 1, Section 4, equation (8), of the proof on record fluctuations](lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations), these distributions translate directly into distributions for the logarithm of the maximum count. In the notation $`t_*,\mathcal B_4,W_*`$ of that article,
```math
Y^{1/6}\left(\log\mathcal B_4(W_*)+c_{1,4}t_*-\log\mathcal N(X)\right)
=\left(\frac{A}{8c}\right)^{2/3}\frac{\Delta(X)}{\sqrt Y}+o(1).
```

## Checking the constants

The following code checks only the explicit constants and the integer change of basis in (8). It does not need to iterate over the targets.

~~~python
from math import sqrt, prod
a = sqrt(2)
c = 2*a - 2
p = prod(1 + j/2 - sqrt(2*j) for j in (3, 5, 6, 7))
print(p, p/(32*c*a), 4*sqrt(c/2), 4*sqrt(3*c*a/p))
print(p*sqrt(c), (1+a)*sqrt(2*c))
print(2*p, (3+a)/sqrt(2+a))
P, Q = 1, 0
for n in range(40):
    assert P*P - 2*Q*Q == 1
    for i, j in [(1, 0), (0, 1), (5, -3), (-17, 8)]:
        ell, r = P*i + 2*Q*j, Q*i + P*j
        assert ell*ell - 2*r*r == i*i - 2*j*j
    P, Q = 3*P + 4*Q, 2*P + 3*Q
~~~

We can also check the directions of the comparisons in (20) and (21) separately. The following check uses only finite candidate sets. It computes a proxy for $L$ using six simple vector families, compares the values term by term in integer arithmetic and checks the two slope conditions against those comparisons. These small samples support no inference about global records, and we do not treat the proxy as the exact value of $L$.

~~~python
from math import isqrt, sqrt
a, c, S = sqrt(2), 2*sqrt(2)-2, 10**30
J = (3, 5, 6, 7)
cut = {j: isqrt(2*j*S*S) - j*S//2 for j in J}
def H(j, u):
    q, v = divmod(u, j)
    return j*q*(q-1)//2 + v*q

for n, center in [(9, .75), (10, 1.32), (10, 2.1)]:
    P, Q = 1, 0
    for _ in range(n):
        P, Q = 3*P + 4*Q, 2*P + 3*Q
    R = P + a*Q
    b = round(center*R)
    points = []
    for j in range(b-560, b+450):
        z = isqrt(2*j*j)+1
        for i in range(z, z+110):
            k, ell = Q*i + P*j, P*i + 2*Q*j
            if any(isqrt(d*k*k*S*S) % S <= cut[d] for d in J):
                continue
            assert ell == isqrt(2*k*k)+1
            peak = max(H(1,k-1), H(2,ell-1), *(H(d,isqrt(d*k*k)) for d in J))
            points.append((k, k*(k-2)-2*(1+peak), i, j))
    points.sort()
    count = 0
    for k, L, i, j in points:
        past, future = [], []
        for K, LL, I, J1 in points:
            if k == K:
                continue
            u, v = I-i, J1-j
            g = c*(u+a*v)/(2*a) - a*k/(R*R)*(u-a*v)
            assert (LL >= L) == (g > 0)
            if K < k and g > 0:
                past.append(K)
            if K > k and g > 0:
                future.append(K)
        if not past:
            count += 1
            assert min(future, default=0) == next(
                (K for K, LL, _, _ in points if K > k and LL >= L), 0)
    print(len(points), count)
~~~

The three lines should give $(760,84),(766,95),(772,63)$ in order. The second column counts only improvements in the proxy within each candidate set.

[Back to record spacings](../../03-growth-and-records/frequency-of-records.md) · [Arithmetic fluctuations of the maximum](lattice-counts-and-record-fluctuations.md#part-one-the-next-term-in-lattice-counts-and-record-fluctuations) · [Box lemma](../../../01-bounds/frequencies-and-counting-errors.md)
