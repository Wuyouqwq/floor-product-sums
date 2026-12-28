# XVI. Second-order boundaries for the third main value

[Part XV](15-line.md) finds the sharp slope of the transition from $D_2$ to $D_3$. We resolve the next order at the unshifted end and reduce the last possible shift to two explicit alternatives. The distinction is arithmetic. An inexpensive root-three list may occur in a row where a root-two list already wins. Sections 1 and 2 separate the pure price calculation from this obstruction. Section 3 returns to the unrestricted problem. Section 4 proves the constant $11/12$ for every choice $ck\to0$. [The interior theorem](16-interior.md) treats the full range between the two ends.

## 1. Sharp costs of an ordinary root-three list

Put $s=\sqrt3$, $\eta=s/2$, $\beta=\eta-1/2$, $a_i=i+(i-1)c/(1-c)$, $z=\sqrt{a_3}$ and $t=ck/3$. An ordinary list uses labels $3,2,1$ of respective sizes $z,a_2/z,1/z$. Write $T_j(k,c)$ for its minimum cost at score at least $C(k)+j$. Define
```math
t_1=13/\sqrt5-5-\beta,\qquad t_2=4\sqrt5-8-\beta,\qquad t_3=1-\beta,
\qquad
F_{D,b}(t)=\frac{D}{24}-\left(\frac12+\eta+\frac b{s}\right)t+\frac52t^2.
```

**Theorem.** If $j=1,2,3$, $k\ge100$ and $0\le t\le t_j$, then
```math
T_j(k,c)\gt k+\beta+t+\frac{K_j}{k},\qquad K_j=F_{D_j,b_j}(t_j).
```
All three constants are best possible even if any finite set of rows is omitted.

| $j$ | $D_j$ | $b_j$ | number of ones in the label list | $K_j$ | seed $`(M_0,X_0)`$ |
|---:|---:|---:|---:|---:|---|
| 1 | 46 | 5 | 4 | $0.5136833390\ldots$ | $(11,5)$ |
| 2 | 54 | 3 | 3 | $1.2944708096\ldots$ | $(9,3)$ |
| 3 | 94 | 5 | 4 | $2.2253237155\ldots$ | $(11,3)$ |

**Eliminating label 2.** For these three labels the score between labels $i,j$ is $\lfloor ij/3\rfloor$. In particular $`1<a_2^2/a_3<a_2`$ and $`a_2/a_3<1`$. Replace a pair of labels 2 by $(3,1)$. The cost is unchanged by $`2a_2=a_3+1`$, and the internal score remains one. The score against a 3 or a 2 is unchanged and against a 1 increases. A lone remaining 2 can be split into two ones at no greater cost without losing points. This reduction is sufficient for the minimum, without excluding equal-cost ties.

**The norm obstruction.** For $n$ threes and $\ell$ ones put
```math
b=2\ell-3,\quad M=6n+b,\quad X=2k-1,\quad D=M^2-3X^2,\quad
\theta=\frac{a_3-3}{a_3}.
```
Then $b\ge-3$ is odd, $M\equiv b\pmod6$ and
```math
24\big(3C(n)+n\ell-C(k)\big)=D+3-b^2,\qquad
T=\frac3{2z}+\frac z6(M-\theta b).
```
In particular $D\ge24j-3+b^2$ in steps of 24. For a lower bound the negative choices of $b$ are dominated by the bound with $b=1$. For $b\ge5$ the relaxed cost
```math
\sqrt{3X^2+24j-3+b^2}-\theta b
```
is increasing in $b$, since its first term has derivative at least $`5/(\sqrt{12}\,k)`$ and $`\theta=2t/(k-t)<1.3/k`$. Thus one needs only the lower bounds at $b=1,3,5$. For $j=1,b=3$ the smallest formal norm 30 is impossible, and similarly for $j=2,b=5$ the norm 70 is impossible. Indeed 3 is a nonsquare modulo 5, so $5\mid D$ forces $25\mid D$. For $j=2$ the same monotonicity argument starting at 7 bounds all $b\ge7$ using $D=94,b=7$.

Consequently the following pairs $(D,b)$ suffice in the lower bounds, with the two indicated exclusions in rows 1 and 2 charged one additional point. The impossible norm 70 in row 3 is harmless as a relaxed lower bound.
```math
\begin{array}{c|l}
j& (D,b)\\\hline
1&(22,1),(54,3),(46,5)\\
2&(46,1),(54,3),(94,5),(94,7)\\
3&(70,1),(78,3),(94,5)
\end{array} \tag{1}
```

**An effective expansion from below.** Put $x=t/k$, $g=\sqrt{(1-3x)/(1-x)}$ and $U=\sqrt{(k-1/2)^2+D/12}$. For each pair in (1) the corresponding lower bound is
```math
\mathcal P_{D,b}=\frac Ug+\eta g-\frac{b x}{s\sqrt{(1-x)(1-3x)}}
\gt k+\beta+t+\frac{F_{D,b}(t)}k . \tag{2}
```
Here are details controlling the remainder. Since $D\le94$, $k\ge100$ gives $U\le k-0.45$. Rationalization gives
```math
U\ge k-\frac12+\frac{D}{24k}+\frac{0.47D}{24k^2}.
```
For $0\le x\le1/150$ use
```math
1/g\ge1+x+\tfrac52x^2+\tfrac{13}2x^3,\quad
g\ge1-x-1.6x^2,\quad
\frac1{\sqrt{(1-x)(1-3x)}}\le1+2.1x.
```
The first bound follows from the nonnegative series of $\log(1/g)$ and exponentiation, the others by squaring. Substitution leaves a remainder in (2) at least $1/k^2$ times
```math
\frac D{24}(0.47+t)+6.4t^3-
\left(\frac54+1.6\eta+\frac{2.1b}{s}\right)t^2 .
```
This is positive. For $b=1$ the last coefficient is below $3.86$ and $`t(3.86-6.4t)<0.6`$. For $3\le b\le5$ it is below $8.7$, $D\ge46$ and $`t(8.7-6.4t)<3`$ on $`[0,0.64]`$. For $b=7$ it is below $11.13$, $D=94$ and $`t(11.13-6.4t)<4.51`$ there.

To compare the few quadratics, each has vertex $t=(1/2+\eta+b/s)/5$. For $b=1$ its global minimum exceeds $j-1+0.538$, even before norm exclusions. For $b=3$ it exceeds $j-1+0.290$, with an extra 1 in row 1. In row 2 the $b=3$ vertex lies to the right of $t_2$. For $b=5,7$ the minima on the indicated intervals are at the right endpoints. The two competing values $`F_{94,5}(t_2)`$ and $`F_{94,7}(t_2)`$ both exceed $1.6$. These comparisons, or just substitution of $`1.73205<s<1.73206`$ and $`2.23606<\sqrt5<2.23607`$, yield the table.

**Sharpness.** For each row take
```math
M+sX=(M_0+sX_0)(7+4s)^i,\qquad
k=(X+1)/2,\quad n=(M-b_j)/6,\quad \ell=(b_j+3)/2 .
```
The norm, $M\bmod6$ and the parity of $X$ are preserved. The score is exactly $C(k)+j$, and expanding the exact price $`\mathcal P_{D_j,b_j}`$ gives
```math
T=k+\beta+t+\frac{F_{D_j,b_j}(t)}{k}+O(k^{-2}).
```
Take $c=3t_j/k$. If a strict cap $`T<k+1`$ is also required in the third row, take $t=t_3-3/k$ instead. Either choice gives the sharp limiting coefficient.

## 2. Suppressing the root-two competitor along root-three Pell rows

Use the notation of the ordinary root-three cost calculation. Set $\beta_2=(\sqrt2-1)/2$, $\beta_3=(\sqrt3-1)/2$, and $`\alpha_j=\sqrt2(\beta_3-\beta_2+t_j/4)`$. We give unconditional upper bounds for the cost of a root-three gain of at least $j$ when every root-two list must score at most $C(k)$ at that same budget. Only a small finite set of Pell norms needs consideration. The result does not assume equidistribution along any lacunary sequence.

For $V=7+4\sqrt3$ use the orbits
```math
M_i+\sqrt3 X_i=(a\pm b\sqrt3)V^i,\qquad k_i=(X_i+1)/2 .
```
Here $b$ denotes the positive seed coordinate. To distinguish the number of small entries write $B=2\ell-3$ and take $n=(M_i-B)/6$. The following table gives seed choices, their required $B$, and the resulting $1/k_i$ coefficient at $t=t_j$. In each group at least one fixed choice of seed and sign works for infinitely many $i$.

| $j$ | $(a,b)$ | $D=a^2-3b^2$ | $B$ | $`F_{D,B}(t_j)`$ |
|---|---|---:|---:|---:|
| 1 | $(11,5)$ | 46 | 5 | $0.5136833390\ldots$ |
| 1 | $(7,3)$ | 22 | 1 | $0.5477207604\ldots$ |
| 2 | $(9,3)$ | 54 | 3 | $1.2944708096\ldots$ |
| 2 | $(13,5)$ | 94 | 7 | $1.6257343722\ldots$ |
| 2 | $(7,1)$ | 46 | 1 | $1.6288390283\ldots$ |
| 3 | $(11,3)$ | 94 | 5 | $2.2253237155\ldots$ |
| 3 | $(9,1)$ | 78 | 3 | $2.2907078564\ldots$ |

**Meaning of the bounds.** Consider sequences $k\to\infty$, $t=ck/3\to t_j$. Among ordinary root-three lists of mass $`T<k+1`$ scoring at least $C(k)+j$ and admitting no root-two gain at that mass, the optimal limiting lower coefficient of $k(T-k-\beta_3-t)$ must be **one of the listed values in group $j$**. The same upper bounds hold if the exclusion of root-two gains is weakened to requiring the root-three score to beat every root-two score. To stay strictly below the next stable price if desired, one may take $t=t_j-k^{-1/2}$. The exclusion argument is uniform under $t=t_j+o(1)$.

**First, a sufficient phase condition.** In the table $M_i\equiv B\pmod6$, $X_i$ is odd and $D=24j-3+B^2$. Thus the lists gain exactly $j$ and their prices are
```math
T=k+\beta_3+t+F_{D,B}(t)/k+O(k^{-2}).
```
Let $r=\sqrt{a_2(c)}$. A competing list of $m$ copies of $r$ and $l$ of $1/r$ with numerator $p=2m+l$ has four times its score equal to $(p-1)^2-(l-1)^2$. To gain even one it requires
```math
p\gt 1+X_i/\sqrt2,\qquad p\le 2T/r+cl/(2-c).
```
Since $l=O(k)$ and $ck=O(1)$, this implies $p\le\sqrt2 k+O(1)$, hence $l=O(\sqrt k)$ by the score identity. Now
```math
2T/r=1+X_i/\sqrt2+\alpha_j+o(1).
```
Consequently it suffices to have $`\{-X_i/\sqrt2\}>\alpha_j+\delta`$ for some fixed $`\delta>0`$. We prove that infinitely often at least one seed in the group satisfies this condition.

**A finite torus argument.** Write $`V^i=A_i+\sqrt3 B_i`$ and work modulo $\mathbb Z^2$ with column vectors
```math
y_i=-\frac{1}{\sqrt2}(B_i,A_i)^{\mathsf T},\qquad
y_{i+1}=L y_i,\qquad L=\begin{pmatrix}7&4\\12&7\end{pmatrix}.
```
The phases are $`\{(a,\pm b)y_i\}`$. We use the open interval $(H/600,599/600)$ with $H=234$ in group 1 and $H=270$ in groups 2 and 3. Its left endpoint exceeds the respective $\alpha_j=0.38304\ldots,0.42918\ldots,0.44888\ldots$.

The [integer certificate](pell_phase.py) divides the torus into $600^2$ open grid cells. No orbit point for $i\ge1$ is on a grid line. A cell is deleted when one of the linear forms maps the whole open cell into the stated phase interval. On a cell of lower left index $(i,j)$, the range of $600(a,d)y$ starts at $ai+dj+\min(d,0)$ and has length $`a+|d|`$, where $d=\pm b$. Thus this deletion uses only integer comparisons.

Possible images of a cell of index $v$ have indices $Lv+(p,q)\pmod{600}$ where $(p,q)$ is the componentwise integer part of $Lz$ for some $z\in(0,1)^2$. We allow every $`0\le p<11,\ 0\le q<19`$ satisfying
```math
-7\lt 7p-4q\lt 5,\qquad -7\lt 7q-12p\lt 13 .
```
These necessary bounds follow by applying $L^{-1}$ to $(p,q)+(0,1)^2$. Repeatedly remove any cell without an incoming or outgoing edge to the remaining cells. The surviving counts, including the initial phase filter, are
```math
\begin{array}{c|l}
1&10412,\ 232,\ 60,\ 52,\ 32,\ 24\\
2&4900,\ 64,\ 32\\
3&18344,\ 296,\ 92,\ 56,\ 48 .
\end{array}
```
Every surviving cell touches a point of $(\tfrac1{24}\mathbb Z)^2$. This final check just tests that both cell indices are 0 or 24 modulo 25.

If every phase avoided the open interval from some time onward, then after the finite deletion rounds the entire sufficiently late orbit would be in surviving cells. Write $`y_i=z_i+e_i`$ modulo $\mathbb Z^2$, with $24z_i$ integral and $`\|e_i\|_\infty<1/600`$. Then $`e_{i+1}-Le_i`$ belongs to $(\tfrac1{24}\mathbb Z)^2$ but has norm below $`20/600<1/24`$. Thus $`e_{i+1}=Le_i`$ exactly. A bounded forward orbit for this linear map must lie on the stable line of slope $-\sqrt3$. Both error coordinates belong to $\mathbb Q(\sqrt2)$, so this forces $e_i=0$, impossible. The finite number of seeds and signs now gives one fixed witness infinitely often.

**Excluding any intermediate optimal coefficient.** A bounded upper coefficient allows elimination of label 2 as in the ordinary-list calculation. The resulting cost cannot increase, and the competitor remains excluded at the smaller budget. Write $D=M^2-3(2k-1)^2$ and $B=2\ell-3$ for the resulting pure list. Then $D\ge24j-3+B^2$ and $M=O(k)$. Rationalizing the square root in the price gives
```math
T-k-\beta_3-t=\frac{\sqrt{a_3}}6
\frac{D}{M+\sqrt3(2k-1)}+O((1+|B|)/k).
```
Hence $`D=O(1+|B|)`$ and both $D,B$ are bounded. After taking a subsequence the exact gain $g$ and $B$ are constant and the limiting coefficient is
```math
F_{D,B}(t_j)=g-1+\frac78-\frac{1+\sqrt3}2 t_j+\frac{t_j^2}{2}
              +\frac{(B-4\sqrt3\,t_j)^2}{24}.
```
Requiring at most the largest listed coefficient of the group forces $g=j$. The odd $B\ge-3$ left by this inequality are $1,3,5$ in group 1, $1,3,5,7$ in group 2, and $3,5$ in group 3. Remove $D=30,70$ by reduction modulo 5. This gives exactly the listed **coefficient values**. The seeds in the table suffice for the upper bounds. A complete phase test for a given coefficient would use all its Pell representatives, which can be reduced to $`|b|\le\sqrt D`$ by multiplying by a power of $V$.

**An exact phase criterion.** The preceding finite bounds use no Diophantine finiteness theorem. With Schmidt's subspace theorem as stated in [Part XI, Section 4](11-counting.md), a finite set of limsup tests characterizes the precise answer. For each listed $(D,B)$ use all positive $a$ and signed odd $b$ satisfying
```math
a^2-3b^2=D,\qquad a\equiv B\pmod6,\qquad |b|\le\sqrt D.
```
These representatives suffice by taking $(a+\sqrt3 b)/\sqrt D$ between $2-\sqrt3$ and $2+\sqrt3$. In each group test the coefficients in increasing order, stopping when some representative gives
```math
\limsup_{i\to\infty}\{-X_i/\sqrt2\}\gt \alpha_j.
```
The first passing coefficient is the answer. The finite torus argument guarantees a pass by the end. Sufficiency was proved above, with a fixed margin valid under any $t=t_j+o(1)$.

For necessity put $P=\lceil X/\sqrt2\rceil$ and $E=2P^2-X^2$. Along an unbounded sequence with fixed $D$ one has $E\to\infty$. Otherwise $E$ is bounded on a subsequence. Apply the subspace theorem to the three independent forms
```math
X,\qquad \sqrt2 X-2P,\qquad\sqrt3 X-M .
```
The product is $O(1/X)$ and the height is $O(X)$, so infinitely many triples would lie in one proper rational subspace. This is impossible since their normalized limit $(1,1/\sqrt2,\sqrt3)$ has rationally independent entries. Hence when the phase stays a fixed amount below $\alpha_j$, the ordinary root-two choice $p=P+1$ with zero or one low according to parity fits and earns $\lfloor(E+1)/8\rfloor\to\infty$ extra points. It beats any bounded root-three gain.

**Why equality cannot affect this criterion.** It remains to exclude equality of the maximum limsup over the signs for all candidates other than the last of each group. The reduced representatives in these cases are precisely the two signs of $(11,5)$ in group 1, $(9,3)$ or $(13,5)$ in group 2, and $(11,3)$ in group 3, by the preceding finite bounds on $b$ and the congruence on $a$.

If that maximum limsup were exactly $\alpha_j$, compactness would give a point $(u,v)$ of the torus such that
```math
\{au+bv\}=\alpha_j,\qquad
\{(a,\pm b)L^n(u,v)^{\mathsf T}\}\in[0,\alpha_j]\quad(n\in\mathbb Z).
```
Here one takes limits along a subsequence realizing the limsup. The allowed arc is closed on the circle, and the reflection $v\mapsto-v$ conjugates $L$ to its inverse, so either sign may be made positive at time zero. Substitute $u=(h+\alpha_j-bv)/a$ with $`0\le h<a`$ integral and $0\le v\le1$. Each subsequent linear form $C u+D v$ must lie in some $`[n,n+\alpha_j]`$. Multiplying by $a$ gives an interval test for the linear function
```math
C(h+\alpha_j)+(aD-bC)v.
```
The same script encloses $\alpha_j$ by rationals from brackets of width $10^{-14}$ for the square roots. For each current $v$-interval it checks all integers $n$ whose intervals can meet that range, rounding the constant term and threshold outwards. The initial restriction from the opposite sign at time zero, followed by the restrictions at times $\pm1,\pm2,\ldots$ for both signs, leaves the following numbers of intervals.
```math
\begin{array}{c|c|l}
j&(a,b)&\text{counts}\\\hline
1&(11,5)&121,\ 112,\ 70,\ 0\\
2&(9,3)&63,\ 0\\
2&(13,5)&143,\ 32,\ 0\\
3&(11,3)&77,\ 105,\ 63,\ 8,\ 2,\ 0
\end{array}
```
Thus every test needed before the last choice has a strict outcome. The argument does not decide which side holds for these particular irrational orbits.

**What a purely dynamical test can and cannot decide.** In each group, all the seed pairs preceding its last choice can simultaneously stay below the threshold for all times on uncountably many nonperiodic torus orbits. The special initial point matters. Here are explicit constructions, writing $s=\sqrt3$ and $e_\pm=(1,\pm s)^{\mathsf T}$.

* For groups 1 and 3 use the zero base orbit, and a perturbation $`d_{-h}=(s/2)V^{-h}e_+`$, $`d_h=(s/2)V^{-h}e_-`$ for $h\ge0$. The two values at zero differ by $(0,3)^{\mathsf T}$, so this is a torus orbit. For either of $(11,5),(11,3)$ the two phases at $h=0$ lie in $(.026,.027)$, at $`|h|=1`$ in $(.007,.361)$, and thereafter in $(0,.088)$ by geometric decay.
* For group 2 take the period-three base orbit $z_0=(19/30,4/5)$, $z_1=(19/30,1/5)$, $z_2=(7/30,0)$. With $p=s-3/2$ put $`d_{-h}=pV^{-h}e_+`$ and $`d_{h+1}=pV^{-h}e_-`$ for $h\ge0$. Here $Vp=s+3/2$ and $`Ld_0-d_1=(3,6)^{\mathsf T}`$. For the two seed pairs $(9,3),(13,5)$, the base phases lie in $`[1/30,3/10]`$. In $`z_i+d_i`$, the two sets of phases at $i=-h$ and $i=h+1$ agree by reflection. At $h=0,1$ they all lie in $(.105,.395)$ by substitution. For $h\ge2$ the positive increment is at most $`(13+5s)p/V^2<.026`$.

In either construction add to the base any sum $`\sum_{m\in S}d_{i-12m}`$ with $S\subseteq\mathbb Z$. This converges absolutely for fixed $i$ and gives an orbit modulo the integer lattice. The closest multiple of 12 accounts for at most one perturbation as above, since the base has period dividing 12. Contributions to each phase from all other perturbations are nonnegative and at most $`36V^{-5}/(1-V^{-12})<.0001`$. Thus all the desired phases remain strictly below their respective thresholds. Distinct sets give distinct orbits, since at a differing multiple of 12 the first coordinates differ modulo one by $\pm s/2$ or $\pm p$ up to an error below $.0001$. Only countably many orbits are periodic. This construction makes no distribution claim about $y_0=(0,-1/\sqrt2)$.

## 3. The last shift at which two values can fail

Keep the row variable $`u\in[0,1)`$ free. Write $t=ck/3$ as before, and
```math
h_j(c)=\min(1,\tau_j(c))\quad(j=1,2),\qquad h_3(c)=1.
```
Use the prices in [Part I](01-stable.md) and the values $`D_d=D_d(k,u,c)`$ of [Part XV](15-line.md). Thus $`u<h_j(c)`$ means the stable score falls short of $C(k)+j$. Define $s_j(k)$ to be the supremum of $0$ and of all $ck/3$ for which some $`0<c<1,\ 0\le u<h_j(c)`$ satisfy
```math
\widehat F_c(k+u)\ge C(k)+j,\qquad \widehat F_c(k+u)\gt D_2.
```
Denote the first passing coefficient of group $j$ in Section 2 by $K_j^{\rm adm}$.

**Theorem.** The last-shift correction is
```math
\boxed{\displaystyle \liminf_{k\to\infty} k(t_j-s_j(k))
    =K_j^{\rm adm}-3t_j\gamma_j},\qquad
(\gamma_1,\gamma_2,\gamma_3)
=\left(\frac{24}{5\sqrt5},\frac8{\sqrt5},0\right).
```
In particular, let $L(k)$ be the supremum of $0$ and of the values $ck$ at which the formula $`\max(C(k)+P_c(u),D_2)`$ fails somewhere in row $k$. Then
```math
\liminf_{k\to\infty} k\left(\frac{9-3\sqrt3}{2}-L(k)\right)
=3K_3^{\rm adm}\in
\{3F_{94,5}(t_3),3F_{78,3}(t_3)\}
=\{6.6759711467\ldots,6.8721235694\ldots\}.
```
The alternatives are genuine bounds. We have not determined which of the two is attained.

**Proof.** The first line of Part XV forces $`t<u-\beta_3<h_j(c)-\beta_3`$. Thus $c=O(1/k)$. Near zero the cheaper prices come from $`2z_5+a_3/z_5-5`$ and $4z_5-8$. Differentiation gives
```math
h_j(c)=\beta_3+t_j+\gamma_j c+O(c^2),\qquad
s_j(k)\le t_j+O(1/k).
```
Conversely take a passing Pell subsequence with a fixed positive phase margin from Section 2. For fixed $`\varepsilon>0`$ choose
```math
t=t_j+(3t_j\gamma_j-K_j^{\rm adm}-\varepsilon)/k,\qquad c=3t/k .
```
The cost $T$ of this ordinary list satisfies
$`k+h_j(c)-T=\varepsilon/k+O(k^{-2})>0`$.
Its score is $C(k)+j$ with every root-two score at most $C(k)$ at $u=T-k$. This gives one direction and finiteness of the liminf.

Take a subsequence attaining the liminf and feasible parameters within $o(1/k)$ of the defining supremum. Then $t=t_j+O(1/k)$ and $`0<u-\beta_3-t=O(1/k)`$. The strip theorem of Part XV applies. Both the stable and root-two scores fall short, so there is a list of $n$ copies of $z_3$ and $\ell$ copies of $1/z_3$ attaining the answer. At its own cost $T\le k+u$ it still strictly beats every root-two score. The upper bound on $T$ makes $k(T-k-\beta_3-t)$ bounded above. The rationalization in Section 2 gives bounded norm, bounded $\ell$ and bounded gain. Pass to a further subsequence with these data fixed. Its coefficient cannot be smaller than $K_j^{\rm adm}$. Indeed any smaller candidate would precede the first passing coefficient, hence have phase separated below $\alpha_j$ by the equality exclusion. In that case the root-two gain tends to infinity. Thus
```math
K_j^{\rm adm}
\le \lim k(T-k-\beta_3-t)
\le \liminf_{k\to\infty}k(t_j-s_j(k))+3t_j\gamma_j .
```
Letting $\varepsilon\downarrow0$ proves the assertion. For the last statement, a failure that gains $g$ qualifies for $j=\min(3,g)$, and every qualifying pair is a failure. Hence $`L(k)=3\max_j s_j(k)`$ for $k\ge10^4$. Since $`t_1<t_2<t_3`$, the third group alone supplies the stated liminf. $\square$

## 4. The exact correction when $ck$ tends to zero

There is no remaining choice of Pell coefficients at this end. Let $\mathcal E(k,c)$ be the infimum of $`u\in[0,1)`$ where the formula $`\max(C(k)+P_c(u),D_2)`$ fails, with value $+\infty$ for an empty set. For **every** sequence $`0\le c_k<1`$, $kc_k\to0$,
```math
\boxed{\displaystyle
\liminf_{k\to\infty} k\big(\mathcal E(k,c_k)-\beta_3-kc_k/3\big)=11/12 .}
```
This also proves that a uniform extension of the straight line in [Part XIV](14-line.md) cannot have order larger than $1/k$.

For the lower bound, any competing sequence with bounded upper coefficient again lies in the strip of Part XV. A strict win there requires $D_3\ge C(k)+1$. Its pure list has bounded $D,B$ by Section 2 and $D\ge21+B^2\ge22$. Its limiting coefficient is at least $22/24$.

For the converse take
```math
M_i+\sqrt3 X_i=(5+\sqrt3)(2+\sqrt3)^i .
```
Here $D=22$, both coordinates are odd, and $M_i\equiv\pm1\pmod6$. Take $B=\pm1$ with the matching sign, $`k=(X_i+1)/2,\ n=(M_i-B)/6,\ \ell=(B+3)/2`$. The gain is one and the coefficient tends to $11/12$. For infinitely many $i$ the phase $`w_i=\lceil X_i/\sqrt2\rceil-X_i/\sqrt2`$ exceeds $0.24$. Otherwise $`w_{i+2}-4w_{i+1}+w_i`$ would eventually be an integer in $(-0.96,0.48)$, hence zero. A bounded, strictly positive solution would have ratio $2-\sqrt3$, impossible since the $w_i$ belong to $\mathbb Q(\sqrt2)$. On this subsequence $`0.24>\sqrt2(\beta_3-\beta_2)`$, so the phase argument in Section 2 excludes every root-two gain at the price of the list. The stable first price tends to $`13/\sqrt5-5>\beta_3`$. This proves the upper bound. $\square$
