# How often are the three multiplicity records attained?

Let $A$ count all minimum-sum lists at score at least $M$, and $E$
those scoring exactly $M$. Ignore zeros and order. Count positive
integers $M\le X$ for which **some** $0\lt c\lt1$ realizes the
specified event. The shift may vary with $M$.

**Theorem.** Write $N_{11},N_8,N_6$ for the counts with $A=11$,
$E=8$ and $A=E=6$, respectively. Then, with the natural logarithm,

```math
\begin{aligned}
N_{11}(X)&\sim C_{76}\,X^{1/4}\log X,\\
N_8(X)&\sim B_{76}(233)\,X^{1/4},\\
N_6(X)&\sim (2C_{76}+C_{75})\,X^{1/4}\log X .
\end{aligned}                                                 \tag{1}
```

The three coefficients are approximately $7.48\times10^{-7}$,
$4.21\times10^{-6}$ and $3.25\times10^{-6}$.
All constants are specified below. The argument uses Schmidt's
Subspace Theorem and the computer-assisted classification of
[the sharp bounds](../ties.md).

There are two different ways an elevenfold tie can look.

* With six exact hits the count is asymptotic to
  $(B_{63}(160)+B_{65}(208))X^{1/4}$, with coefficient about
  $0.00111218$. Both terms are positive.
* With seven exact hits it is asymptotic to $C_{76}X^{1/4}\log X$.

Thus almost every elevenfold tie has seven exact hits in the limit,
even though the [first six-hit example](first-records.md) occurs
much earlier. The ratio of the leading terms grows only like
$0.000673\log X$. This comparison gives no effective crossover point.

## 1. Constants and the distribution of the shift

Let $\mathcal D=\{1,2,3,5,6,7\}$. For a pair $d\gt e$ in the
tables below put

```math
\begin{aligned}
\alpha_j&=(1-1/j)/2,\qquad
v_j(\lambda)=(\sqrt d-\sqrt j)/2+(\alpha_d-\alpha_j)\lambda,\\
\lambda_d&=(3-\sqrt d)/(2\alpha_d),\qquad
P_{de}(\lambda)=
\prod_{j\in\mathcal D\setminus\{d,e\}}\min(1,(1-\sqrt j\,v_j(\lambda))_+),\\
I_{de}&=\int_0^{\lambda_d}
       P_{de}(\lambda)\frac{\alpha_d-\alpha_e}{\sqrt{v_e(\lambda)}}\,d\lambda .
\end{aligned}                                                 \tag{2}
```

Here $x_+=\max(x,0)$. For a square discriminant in our table use
$C_{7e}=\sqrt7\,I_{7e}/(2^{9/4}\pi^2)$. For a nonsquare use

```math
B_{de}(D)=\frac{2^{3/4}K(D)}{\sqrt d}\,I_{de},
```

where $K(D)$ is given in [the nonsquare count](nonsquare-count.md).
All integrands are positive on the open interval. More precisely,
**the limiting law of $kc$ in any one integer case** is obtained
by restricting the integral in (2) to the desired interval and
dividing by $I_{de}$. Here $C(k)=\binom k2$ and $`C(k)<M\le C(k+1)`$.

We list all integer cases. For each line the coefficient multiplies
$X^{1/4}\log X$ when $D$ is square and $X^{1/4}$ otherwise.
Different choices separated by commas in the last three lines
are counted separately.

| Event | $(d,e)$ | $z$ | $D$ | Coefficient |
|:---|:---|---:|---:|:---|
| Eleven | $(6,3)$ | 1 | 160 | $B_{63}(160)$ |
| Eleven | $(6,5)$ | 2 | 208 | $B_{65}(208)$ |
| Eleven | $(7,6)$ | 3 | $17^2$ | $C_{76}$ |
| Eight exact | $(7,6)$ | 3 | 233 | $B_{76}(233)$ |
| Six at a right endpoint | $(7,e)$ for $e=2,3,5,6$ | 0 | 113 | $B_{7e}(113)$ |
| Six at a right endpoint | $(7,e)$ for $e=5,6$ | 1 | $13^2$ | $C_{7e}$ |
| Six at a right endpoint | $(7,6)$ | 2 | $15^2$ | $C_{76}$ |

The following proof counts each case on its own. The combined
equivalents in (1) do not claim a second term of order $X^{1/4}$.

## 2. Which integral solutions give a switch?

Use the [record classification](first-records.md#1-the-lists-forced-by-equality)
and its parameters $U,H_0,b,z,h$ with $H_0$ the higher price remainder.
Set

```math
\begin{gathered}
a=2U-d,\qquad D=a^2+8d(z-b),\qquad
r=\sqrt{2M},\quad H=(2X)^{1/4},\quad \rho=r/H^2,\\
P=2dR+a,\qquad Y=2q-e,\qquad Z=2u+e(2h-1),\qquad
w=Y/(2\sqrt e)-r .
\end{gathered}
```

The conditions for matching the two targets are

```math
\begin{aligned}
P^2&=8dM+a^2-8db,\qquad d(Y^2-Z^2)=e(P^2-D),\\
P&\equiv a\pmod{2d},\qquad Y\equiv Z\pmod{2e},\qquad
Z\equiv e\pmod2 .                                             \tag{3}
\end{aligned}
```

All three variables are positive. Conversely these conditions
recover the indices $p=(P+d)/2,q=(Y+e)/2$, main counts
$R=(P-a)/(2d)$, $S=(Y-Z)/(2e)+h$ and $u=(Z+e)/2-eh$.
The relevant range has $w$ in a compact positive interval since
the crossing needs $q/\sqrt e\gt p/\sqrt d$ at zero and
$q=I_e$, giving

```math
(\sqrt d-\sqrt e)/2+O(1/r)\lt w\le 1/\sqrt e+O(1/r).
```

In this range $Z^2=8erw+4ew^2+8ez$, so $u\asymp\sqrt k$.

Take a shell $1/2\lt\rho\le1$ first. The following limiting
conditions are sufficient away from their boundaries and necessary
up to $o(1)$ errors. Use $\{x\}$ for the fractional part.

```math
\begin{aligned}
&w=v_e(\lambda),\quad 0\lt\lambda\lt\lambda_d,\\
&\theta_j=\{-\sqrt j\,r-j/2\}\gt\sqrt j\,v_j(\lambda)
                   \qquad (j\in\mathcal D\setminus\{d,e\}).
\end{aligned}                                                 \tag{4}
```

Here the value of $\lambda$ determined by $w$ approximates $kc$.
Indeed for the higher label, $p/\sqrt d=r+\sqrt d/2+O(1/r)$,
and its stipulated length and words apply. At that index the
preceding baseline misses by order $k$. For the lower label,
$q/\sqrt e=r+\sqrt e/2+w$. Inside $0\lt w\lt1/\sqrt e$ its
baseline qualifies and the preceding index again misses by order
$k$. This follows immediately by expanding
$H_j(p)=p(p-j)/(2j)+O(1)$. The bounded bonuses cannot change either
choice. For a strict interior phase $0\lt\theta_j\lt1$ the remaining
integer rows use the index $\lceil\sqrt j\,r+j/2\rceil$ by the
same argument. For $j=1$ this gives $k+1$ and excludes the first
two targets in a row and label 4.

Normalize sums by dividing by $\sqrt{1-c}$. For $kc=\lambda$
bounded, the [integer prices](../all-targets.md) with length
$p_j/j+O(\sqrt k)$ expand uniformly as

```math
\frac{p_j-cn_j}{\sqrt{(j-c)(1-c)}}
   =p_j/\sqrt j+\alpha_j\lambda+O(k^{-1/2}).
```

Thus the two selected prices intersect at $kc=\lambda+o(1)$
whenever the limiting inequalities are strict, by their distinct
slopes. The other rows must be higher, giving (4). For $d=6,7$
the first obstruction as $\lambda$ grows is $v_1=1$, by direct
substitution in $\sqrt j\,v_j=1$ for $j\lt d$.
Both $\lambda_d$ are below 1.91. Strict interiors give actual
switches by [price selection and descent](switch-thousand.md).
The boundaries, including phase zero, have zero measure in the
continuous laws below. Enclosing them in shrinking fixed neighborhoods
justifies use of (4), also for the converse.

The counts are of targets. At a fixed $M$ the higher label has
only one exit. In the elevenfold case [uniqueness](first-records.md)
also excludes two choices of higher label. At the lower integer
index the length determines the unique remainder and hence $u,S$.
For a right endpoint, pure or noninteger lower tests contribute
only $O(\log(2X))$. By the [square test](first-records.md#2-an-exact-search-on-a-shorter-interval)
they require a bounded difference $dY_0^2-eP^2$ with
$e\in\{1,2,3,5,6\}$ and $d=7$. It cannot be zero. Multiplication
of $dY_0+\sqrt{de}\,P$ by a power of a fixed norm-one unit brings
it into a compact interval away from zero. The conjugate is then
bounded too, leaving finitely many representatives and logarithmically
many powers.

## 3. Why a square adds a logarithm

For nonsquare $D$ we have already proved in
[the separate count](nonsquare-count.md) that the measure on
$(\rho,w,\theta)$, up to $o(H)$, is

```math
\frac{K(D)}{\sqrt{2d}}H\,\frac{d\rho}{\sqrt\rho}
                 \frac{dw}{\sqrt w}\,d\theta,                 \tag{5}
```

where $d\theta$ is probability measure on the phase torus.
For square $D$ we prove exactly the same law with
$K(D)H$ replaced by $K_*H\log H$ and error $o(H\log H)$, where

```math
K_*=\frac{7}{2\pi^2}.
```

Now $d=7$ and $e=5$ or 6. Write $s=S-h$ and $l=es+Z$.
In all three square cases (3) factors over the integers.

| $D$ | $2(M-z)=sl$ |
|---:|:---|
| $17^2$ | $(R-1)(7R+10)$ |
| $13^2$ | $R(7R+13)$ |
| $15^2$ | $(R+2)(7R-1)$ |

Choose either order $F_1=fR+b_1$, $F_2=gR+b_2$ of the two
factors, so $fg=d$ and $|fb_2-gb_1|=\sqrt D$. Write uniquely

```math
F_1=A n,\qquad s=B n,\qquad F_2=B m,\qquad l=A m,
\qquad (A,B)=1 .                                              \tag{6}
```

All variables here are positive for large targets. The line
equation is $fBm-gAn=fb_2-gb_1$. Its integer solutions require
$(fB,gA)=1$ because $(A,B)=1$ and $7\nmid\sqrt D$.
This also suffices. On a solution line $n,m$ increase by $fB,gA$
at each step and $R$ increases by $AB$. The congruences making
$R$ integral follow by reduction of the line equation modulo $f,g$.
The only remaining condition is $l-es\equiv e\bmod2$.

For the two choices of order let the respective denominators be
$B,B'$. From (6), $B'=n/(m,n)$ and $(m,n)\mid\sqrt D$.
Hence $BB'\asymp H^2$ on the shell. Furthermore

```math
\frac AB=\tau_0+O(1/H),\qquad \tau_0=f\sqrt{e/d},
\qquad B\gg\sqrt H.                                         \tag{7}
```

Indeed $R\sim r/\sqrt d$, $s=r/\sqrt e+O(H)$ and
$A/B=F_1/s$. The lower bound follows from the nonzero integer
$dA^2-ef^2B^2$.

It suffices to use both orders up to $B\ll H$. On a dyadic range
$B\asymp B_*$ the reduced fractions in (7) are spaced by
$\gg B_*^{-2}$, so there are $O(B_*^2/H)$ directions. Each gives
$O(1+H^2/B_*^2)$ points, hence the range costs $O(H)$.
Both orders simultaneously have $B\ll H$ only at $B\asymp H$.
Fix $0\lt\nu\lt1/4$ and retain both orders on

```math
H^{1/2+\nu}\le B\le H^{1-\nu} .                               \tag{8}
```

They are disjoint here and the loss is $O(\nu H\log H+H)$.

## 4. Direction density and the competing prices

The fraction of steps on a line allowed by parity depends only
on $(A,B)\bmod2$. The line equation reduces to $Bm+An=1$
modulo 2. If $e$ is even require $Am$ even. If $e$ is odd require
$Am+Bn$ odd.

| Parities of $(A,B)$ | even, odd | odd, even | odd, odd |
|:---|---:|---:|---:|
| $e=6$ | 1 | $1/2$ | $1/2$ |
| $e=5$ | $1/2$ | $1/2$ | 1 |

The three primitive classes have equal density. At 7 the condition
$(fB,gA)=1$ retains $7/8$ of the nonzero residue pairs.
Consequently the density of primitive directions weighted by
the allowed fraction of steps is

```math
\frac{6}{\pi^2}\,\frac78\,\frac23=K_* .
```

Here the strip in (7) is thin and the following justification of
the planar density is useful. Choose positive $a_0,b_0$ with
$L=a_0+b_0\sqrt{de}\asymp\sqrt H$ of norm one. For either order use the determinant-one matrix

```math
\binom AB=
\begin{pmatrix}a_0&ef b_0\\ g b_0&a_0\end{pmatrix}
\binom{A_0}{B_0}.                                            \tag{9}
```

It multiplies $A_0+\tau_0 B_0$ by $L$ and
$A_0-\tau_0 B_0$ by $1/L$. Thus on a dyadic interval
$B\asymp B_*$ with bounded $v=H(A/B-\tau_0)$ the new coordinates
lie in a box of side $O(T)$, $T=B_*/\sqrt H\ge H^\nu$.
In fact intervals for $B/B_*$ and $v$ pull back to polygons
of bounded perimeter after division by $T$. The area is preserved
before scaling. Primitivity is unchanged and the matrix permutes
the primitive residues modulo 2 and 7. Ordinary Möbius inversion
now gives the claimed density with error $o(T^2)$, uniformly on
the dyadic intervals. The tail after divisor $J$ is
$O(T^2/J+T\log T)$ in each box, excluding the origin.

We also need independent uniform phases. At a fixed nonzero
Fourier mode, replacing $r$ by $P/(2\sqrt d)$ changes the phase
by $o(1)$. Its step along a parity progression in (6) is
$\beta AB$, where $\beta$ is a nonzero integer combination of
$\sqrt{di}$ for $i\ne d,e$ in $\mathcal D$, possibly multiplied
by 2. In particular $1,\sqrt{de},\beta$ are rationally independent.
The product $AB$ in (9) has leading coefficient $ga_0 b_0$ in
$A_0$. The identity

```math
(a_0^2+de\,b_0^2)^2-de(2a_0b_0)^2=1
```

implies $\|j\beta a_0b_0\|\gg H^{-\eta}$ for every fixed
nonzero integer $j$ and $\eta\gt0$ by the
[Subspace Theorem argument](../../forward/25-two.md#3-uniform-phases-on-the-logarithmic-range).
Difference the quadratic phase of the step by a fixed positive
translation in $A_0$. The resulting linear frequency has this
bound, so the normalized sum over a box of side $T$ tends to
zero uniformly if $\eta\lt\nu$. Averaging arbitrarily many fixed
translates and applying Cauchy–Schwarz proves uniform distribution
of the steps in the unrestricted box, as in that argument.

For fixed $\xi\gt0$ at most $O(\xi T^2)+o(T^2)$ directions have
a step within $\xi$ of an integer. Even counting all their points
costs only $O(\xi H)+o(H)$. All other directions give geometric
sums of size $O(1/\xi)$ on each interval of the line, hence
$O(T^2/\xi)=o(H)$ in total. This use of an unrestricted box is
an upper bound on exceptional directions, so residue and primitivity
requirements cause no loss. Intervals of $\rho$ cut out intervals
on a line, and $v$ is fixed on it. Letting $\xi$ decrease proves
joint uniformity with these continuous variables, with error
$o(H)$ per dyadic range.

## 5. The continuous measure

For $\tau=A/B$ one has
$Z=l-es=(g\tau-ef/\tau)R+O(1)$. Since the derivative of the
parenthesis at $\tau_0$ is $2g$ and $Z^2=8erw+O(1)$,

```math
v=H(\tau-\tau_0)=\tau_0\sqrt{2w/\rho}+o(1).
```

The positive sign uses $Z\gt0$. Conversely these interior
conditions on $v,\rho$ give positive $Z$ and the indicated $w$
up to $o(1)$. The step of $R$ is $AB$ before parity is imposed,
so the step of $\rho$ is asymptotic to $\sqrt d\,\tau_0 B^2/H^2$.
The area element of the directions is $dA\,dB=(B/H)\,dv\,dB$.
Thus each order in (6) contributes the following measure on (8),
including the parity weight,

```math
\frac{K_*H}{\sqrt d\,\tau_0}\frac{dB}{B}\,dv\,d\rho
=\frac{K_*H}{\sqrt{2d}}\frac{dB}{B}
          \frac{dw}{\sqrt w}\frac{d\rho}{\sqrt\rho}.
```

Rounding the line intervals costs $O(T^2)=o(H)$ per dyadic range.
The planar density and phase estimates apply first to boxes of
$B/B_*,v,\rho$ and then to bounded Riemann integrable weights
by subdivision. The stated errors are uniform on (8), where
$T\to\infty$ and $T^2/H\to0$ uniformly. Integrating $dB/B$ over
both orders gives $(1-4\nu)\log H$. Let $\nu$ tend to zero using
the loss estimate in Section 3. This proves the claimed square
version of (5).

## 6. Integrating the winning condition

In (4), integrating the independent phases gives precisely
$P_{de}(\lambda)$. Substituting $w=v_e(\lambda)$ gives $I_{de}$.
The preceding shell bounds are $O(H)$ and $O(H\log(2H))$
respectively even before requiring the other prices to lose.
Thus successive dyadic shells in $r$ may be summed by geometric
domination. The integral of $d\rho/\sqrt\rho$ from zero to one
is 2. Substituting $H=(2X)^{1/4}$ and
$\log H\sim(\log X)/4$ gives the constants in (1).

For numerical evaluation the integral (2) is elementary. Substitute
$z_0=\sqrt{v_e(\lambda)}$ to integrate twice a polynomial in
$z_0^2$. For the quadratic characters use
$\chi_{40}(n)=(2/n)(n/5)$ on odd $n$ and zero on even $n$.
For $f=13,113,233$ use the Legendre symbol $(n/f)$.
A direct check of the scales uses the following values, rounded
for display.

| Pair | $I_{de}$ |
|:---:|---:|
| $6,3$ | $0.002017275$ |
| $6,5$ | $0.000346566$ |
| $7,2$ | $0.000613822$ |
| $7,3$ | $0.000194670$ |
| $7,5$ | $0.000031149$ |
| $7,6$ | $0.000013278$ |

In increasing order of $f=13,40,113,233$, the four $L$-values
are approximately $0.662735,1.150087,1.382352,1.407615$.
For example, sum 4,096 periods. Both the sum and the first moment
of each period of $\chi_f$ vanish, by nontriviality and evenness.
Expanding $1/(jf+i)$ through its linear term in $i$ bounds the
remaining whole-period error by
$\sum_{j\ge4096} j^{-3}\lt 3.0\times10^{-8}$.
