# XII D. Rare peak losses and the leading constants of high moments

Let $\alpha=\sqrt2$, $\beta=(\alpha-1)/2$ and $\epsilon=u-\beta$. As $h\downarrow0$ take deterministic $`\beta<u=u_h<1`$ with $\epsilon/\sqrt h\to\infty$. Sample $c$ uniformly from $`[h,2h]`$. Put
```math
r=\sqrt{\frac{2-c}{1-c}},\qquad \nu=2/r,\qquad
\sigma=\frac{1+(2-c)(u-1/r)}2,\qquad
H=\frac{\sigma^2}{c}+\frac{2-c}{4}(u-1/r)^2 .
```
Let $M_2$ be the maximum of $n(n+\ell-1)-\binom k2$ over nonnegative integers with $nr+\ell/r\le k+u$. The [peak theorem](12-peak.md) proves $M=M_2$ uniformly throughout the sampling intervals for all sufficiently small $h$, so every formula also holds for the unrestricted peak.

Use the scales
```math
R(c)=\frac{\epsilon}{\sqrt c},\qquad R_h=\frac{\epsilon}{\sqrt h},\qquad
\rho_h=R_h^{-1/2},\qquad
S=c/h,\quad X_h=\frac{H-M_2}{R(c)}.
```
The typical loss has order $R(c)^{2/3}$. Here we describe the much rarer events on the scale $R(c)$. Their total probability at any fixed positive level is $O(\rho_h)$. The leading coefficient depends on a logarithmic phase, and can vanish on a whole interval of phases.

## 1. Explicit rare-event law

Write $V=3+2\alpha$ and
```math
N=\left\lfloor\log_V\sqrt{8/h}\right\rfloor,\qquad v_h=\sqrt{8/h}\,V^{-N}.
```
Pass to any subsequence with $`v_h\to v\in[1,V]`$. Use the primitive pairs
```math
(a,b)\in\mathbb Z\times\mathbb N,\quad (a,b)=1,\quad |a|\lt \alpha b,\qquad
d=2b^2-a^2,\quad \xi=\frac{a+\alpha b}{\sqrt d},\quad
s=(v/\xi)^2 .
```
Keep only $1\le s\le2$. For each retained pair define
```math
g=\frac{\sqrt d}{\alpha},\qquad D=\frac{2\alpha s^{5/4}}{\sqrt d}.
```
For $`1<s<2`$ put $I=\mathbb R$. If a pair has $s=1$ or $s=2$, take a further subsequence on which $`T=\lim\rho_h^{-1}\log(v_h/v)`$ exists in the extended reals. Use
```math
I=\begin{cases}
\{t:t\le 2sT/D\},&s=1,\\
\{t:t\ge 2sT/D\},&s=2.
\end{cases} \tag{1}
```
There is at most one boundary pair in total. Indeed $\xi^2=(\alpha b+a)/(\alpha b-a)$ determines the rational slope $a/b$ and has field norm one. The ratio of two such squares cannot be 2, whose field norm is 4. In particular $T=0$ gives half the contribution of an interior pair.

**Theorem.** For every fixed $`z>0`$ and continuous weight $\psi$ on $`[1,2]`$,
```math
\boxed{\displaystyle
\lim_{h\downarrow0}\rho_h^{-1}\mathbb E\big[\psi(S)\mathbf1_{\{X_h\gt z\}}\big]
=\sum_{a,b} \psi(s)D\int_I [1-w_g(z,t)]_+\,dt .} \tag{2}
```
The subsequence is as above and
```math
w_g(z,t)=
\begin{cases}
g(\sqrt z+|t|/g)^2,& |t|\le g\sqrt z,\\
4\sqrt z\,|t|,& |t|\ge g\sqrt z.
\end{cases}
```
Only $`d<2/z^2`$ and $`|t|<1/(4\sqrt z)`$ can contribute. The sum is finite since $b=\sqrt d(\xi+\xi^{-1})/(2\alpha)$ and $\xi$ is bounded above and away from zero.

For an interior pair the integral is $`\sqrt g\,F(gz)`$, where
```math
F(x)=
\begin{cases}
1/(4\sqrt x)-(2/3)x^{3/2},&0\lt x\le1/4,\\
4/3-2\sqrt x+(2/3)x^{3/2},&1/4\le x\le1,\\
0,&x\ge1 .
\end{cases} \tag{3}
```
This follows by setting $`t=\sqrt g\,y`$ and integrating the two pieces. At $`1<z<\sqrt2`$ only $d=1$ is possible. In our phase range this requires $(a,b)=(1,1)$, since $1/\sqrt2\le\xi\le V$ implies $b\le3/\sqrt2$. Thus the coefficient for $\psi=1$ is positive for $`1+\sqrt2<v<\sqrt2(1+\sqrt2)`$, zero outside the closed interval, and given by (1) at its endpoints.

## 2. Exact high-moment coefficients

For $`p>3/2`$ define
```math
\mathcal C_p(\psi)=
\sum_{a,b}\psi(s)D\int_I\int_0^\infty
       pz^{p-1}[1-w_g(z,t)]_+\,dz\,dt .
```
The contribution of an interior pair is
```math
\psi(s)Dg^{1/2-p}\gamma_p,\qquad
\gamma_p=p\int_0^1 x^{p-1}F(x)\,dx
=\frac{4(1+4^{-p}/(2p-1))}{(2p+1)(2p+3)} .
```
This series converges absolutely, since there are $O(B)$ retained pairs with $`B\le d<2B`$ and each contributes $`O_p(\|\psi\|_\infty B^{-p/2-1/4})`$. For a strictly positive weight the coefficient is positive by density of the primitive slopes $a/b$. It varies with the phase. For instance at $v=1+\sqrt2$ the interior contribution of $(1,1)$ enters, while the remaining series is continuous there by uniform summability and uniqueness of the boundary pair.

Along the subsequences of (2),
```math
\begin{aligned}
\rho_h^{-1}\mathbb E[\psi(S)X_h^p]&\longrightarrow\mathcal C_p(\psi),\\
\mathbb E[(H-M_2)^p]&\sim R_h^{p-1/2}\,\mathcal C_p(s\mapsto s^{-p/2}),\\
\mathbb E\left[\left(\frac{H-M_2}{R(c)^{2/3}}\right)^p\right]
 &\sim R_h^{p/3-1/2}\,\mathcal C_p(s\mapsto s^{-p/6}).
\end{aligned} \tag{4}
```
For fixed $u$ the multiplier $\rho_h^{-1}$ in (2) is $`\sqrt\epsilon\,h^{-1/4}`$.

For example $\gamma_2=7/60$. As the limiting phase crosses $v=1+\sqrt2$ from below, the coefficient of $R_h^{3/2}$ in $`\mathbb E[(H-M)^2]`$ jumps up by $7\cdot2^{5/4}/30$. Indeed the entering pair has $d=s=1$ at the boundary. The coefficient is the same for the variance, since the [typical-scale theorem](12-law.md) gives $`\mathbb E[H-M]=O(R_h^{2/3})`$. The [critical moment](12-critical.md) has a logarithmic leading term and its own phase-dependent bounded remainder.

## 3. Localization and uniform tail control

We give the proof independently of the typical-scale limit. Put $A=r^2$, $\kappa=2\sigma/c$, $`n_*=(r(k+u)-1)/(2(A-1))`$, $\tau=r(k+u)-An-\ell$, and $P=2n+\ell$. For the gain $B=n(n+\ell-1)-\binom k2$,
```math
H-B=\frac c4(k-\kappa)^2+(A-1)(n-n_*)^2+n\tau,\qquad
\tau=\frac A2\left(\nu(k+u)-P+\frac{c}{2-c}\ell\right). \tag{5}
```
Feasibility means $\tau\ge0$. Uniformly for $c\asymp h$,
```math
\kappa=2\epsilon/c+O(1),\qquad
J(c)=\sqrt{R(c)/c}=\sqrt\epsilon\,c^{-3/4},\qquad
J_h=J(h)=1/(\rho_h\sqrt h).
```
In particular $J_h=o(\kappa)$.

The following elementary bound suffices to integrate (2):
```math
X_h\ll1,\qquad
\Pr(X_h\gt z)\ll \rho_h z^{-3/2}\quad(z\gt 0). \tag{6}
```
For $\rho_h^{2/3}\le z\le1$, take $M=\lfloor\lambda J_h\sqrt z\rfloor$ with a small fixed $`\lambda>0`$. By the pigeonhole principle there is a reduced $p/q$ with $1\le q\le M$ and $`|q\nu-p|\le1/M`$. From $`|\alpha-p/q|\gg1/q^2`$ we have $1\ll hq^2+q/M$, whence $q\gg h^{-1/2}$ since $M\sqrt h\to\infty$ uniformly. Among $M$ consecutive integers $k$ centered at $\kappa$, the phases $\nu(k+u)$ include a shifted $q$-point mesh up to individual errors $1/M$. Some fractional part is at most $3/q$. Choose $P=\lfloor\nu(k+u)\rfloor$, $\ell=P\bmod2$ and $n=(P-\ell)/2$. In (5) this gives $`n-n_*=O(1)`$, $n\asymp\epsilon/h$ and $\tau\ll1/q+h$, so
```math
X_h\ll\lambda^2 z+1/(q\sqrt h)+\rho_h^2 .
```
Here $\sqrt h\le\rho_h^2$ since $`\epsilon<1`$. Taking $z=1$ proves the deterministic bound. Choosing $\lambda$ sufficiently small, $`X_h>z`$ requires $q\ll1/(z\sqrt h)$. For dyadic $`Q\le q<2Q`$ all rational centers are within $O(h)$ of $\alpha$ and are separated by at least $1/(4Q^2)$. Hence there are $O(hQ^2)$ of them. The $\nu$ density is $O(1/h)$, so their total probability is $O(Q/M)$. Dyadic summation gives (6) on the stated range. For smaller $z$ it is trivial, and for larger $z$ use the bound at 1 and boundedness of $X_h$. Thus (4) follows from (2) by the moment integral and dominated convergence.

Fix $`z>0`$ from now on. Applying the localization with $\min(z,1)$, the event $`X_h>z`$ requires a reduced $p/q$ with
```math
q\asymp_z h^{-1/2},\qquad |q\nu-p|\ll_z 1/J_h.
```
Consequently $d=2q^2-p^2$ is a positive integer bounded in terms of $z$, since $`|\nu-p/q|\ll_z h\rho_h=o(h)`$ and $\alpha-\nu\asymp h$. Let $`c_*`$ be the exact center $`\nu(c_*)=p/q`$, so
```math
c_*=\frac d{q^2+d/2},\qquad |c-c_*|\ll_z h\rho_h .
```
Writing $p+\alpha q=(a+\alpha b)V^N$ gives primitive integers $a,b$ with the same $d$ (the change of basis is integral and unimodular). We have $`b>0`$, $`|a|<\alpha b`$, and
```math
c_*=\frac8{\xi^2 V^{2N}+6+\xi^{-2}V^{-2N}},\qquad
\frac{c_*}h=(v_h/\xi)^2+O_z(h).
```
Indeed $\xi V^N=(p+\alpha q)/\sqrt d\asymp_z h^{-1/2}$, so $\xi$ ranges in a fixed compact subset of $(0,\infty)$. Thus only finitely many labels $(a,b)$ occur, and a contributing limit must have $1\le s\le2$. Conversely each retained label gives a reduced positive rational by multiplication by $V^N$ for large $N$. Different such centers in any finite list are separated by $\gg h$ by rational separation. Their bounded windows on the scale $h\rho_h$ are therefore disjoint.

## 4. The local family of parallel lines

Fix one retained label. Write $`J_*=J(c_*)`$ and use the parameter
```math
t=(q\nu-p)J_* .
```
For bounded $t$, $`c/c_*\to1`$ uniformly. Since $\nu'(0)=-\alpha/4$ and $`q\sqrt{c_*}\to\sqrt d`$,
```math
\frac{dc}{dt}=-\frac{2\alpha+o(1)}{qJ_*}
=-h\rho_h(D+o(1)),\qquad
\frac ch=(v_h/\xi)^2-D\rho_h t+o(\rho_h).
```
Here $h=o(\rho_h)$. In particular the image of the sampling interval, intersected with any fixed bounded $t$-interval, tends up to endpoint sets of vanishing length to the restriction $t\in I$ in (1).

The varying offset is
```math
f_h(t)=pu+(q\nu-p)(\kappa+u)
=pu+t(\kappa+u)/J_* .
```
It becomes uniform modulo one jointly with $t$ on every fixed bounded interval, irrespective of $pu$. Indeed $`|d\kappa/dc|\ll\epsilon/h^2`$ there, so
```math
f_h'(t)=\frac{2s^{-1/4}+o(1)}{\rho_h}
```
uniformly, the term involving $d\kappa/dt$ being $O(1)$. Changing variables by this strictly increasing function on any fixed subinterval proves the assertion by counting full periods. This argument also applies with the endpoint clipping above.

For integers $k,P$ consider the local coordinates
```math
x=(k-\kappa)/J_*,\qquad y=q\big(\nu(k+u)-P\big).
```
They satisfy exactly
```math
y=f_h(t)+t x+pk-qP. \tag{7}
```
For each prescribed integer $pk-qP$ the allowed $x$ form a mesh of step $`q/J_*=o(1)`$ because $(p,q)=1$. We claim that the threshold $X_h\le z$ is asymptotically a hit by the lines (7) of the compact cap
```math
K_{g,z}=\{(x,y):y\ge0,\ x^2/4+y/g\le z\}.
```

In fact any feasible gain with $(H-B)/R(c)\le z$ has $`k=\kappa+O_z(J_*)`$ and $`n=n_*+O_z(\sqrt{R(c)})`$ by (5). Consequently $n\sim\alpha\epsilon/c$, $\tau=O_z(\sqrt c)$ and $\ell=O_z(1+\sqrt{R(c)})$ since $`r(k+u)-An_*=O(1+ck)=O(1)`$. It follows that $x,y$ stay bounded, $y\ge-o(1)$ since $qc\ell=o(1)$, and
```math
\frac{H-B}{R(c)}\ge x^2/4+y/g-o(1).
```
Conversely for bounded mesh points with $y\ge0$, take $\ell=P\bmod2$, $n=(P-\ell)/2$. Then $k,n$ are positive for small $h$, $\tau\ge0$, $`n-n_*=O(1)`$, and equality holds in the last display up to $o(1)$.

Thus if $`(t,\{f_h(t)\})`$ converges and any limiting line meets the interior of the cap, the mesh eventually supplies a hit. If all limiting lines miss the closed cap, no hit is possible eventually. These alternatives suffice for convergence in the probability calculation. Indeed the projection of the cap under $(x,y)\mapsto y-tx$ is an interval. For each $t$ only the two endpoints modulo one can give boundary ambiguity, a set of zero measure for the uniform offset. Equivalently, one may omit arbitrarily small neighborhoods of these two continuous endpoint curves and use compactness on the remainder.

The minimum of this projection is $`-2\sqrt z\,|t|`$ and the maximum is $gz+t^2/g$ when $`|t|\le g\sqrt z`$, or $`2\sqrt z\,|t|`$ otherwise. The interval length is exactly $w_g(z,t)$, so the limiting conditional probability of no hit is $`[1-w_g(z,t)]_+`$. Integration with the computed Jacobian gives the term in (2). To justify summing, include all the finitely many labels and bounded windows required by Section 3, enlarged to include every possible nonzero term and its entire support $`|t|\le1/(4\sqrt z)`$. The windows are disjoint for small $h$, the localization excludes contributions elsewhere, and the local limit gives zero on any superfluous portions. This proves (2).
