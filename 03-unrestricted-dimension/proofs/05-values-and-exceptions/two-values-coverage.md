# How many targets does a cap on exceptions cover with at most two distinct positive values?

Remove the zeros, then all occurrences of one most frequent positive value. The number of remaining entries is the number of exceptions. Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, consider only those with at most two distinct positive values. Write $R_2(M)$ for the minimum number of exceptions, setting it to $+\infty$ if no such optimizer exists. Put
```math
A(X,C)=\#\{1\le M\le X:R_2(M)\le C\}.
```
Throughout we may replace $C$ by $\lfloor C\rfloor$.

**Theorem 1.** Uniformly for $X\ge1,\ C\ge1$,
```math
\boxed{A(X,C)\asymp \min\{X,\ X^{3/4}\sqrt C\}.}
```
Both implied constants are absolute. For a fixed cap of 1 the coverage count has order $X^{3/4}$. As the cap increases there are two distinct scales. Near $X^{1/4}$ the coefficient of $X^{3/4}\sqrt C$ changes. Only near $\sqrt X$ does the count become comparable to $X$. Section 4 gives asymptotic formulas for fixed $C$ and for $C\to\infty,\ C=o(\sqrt X)$.

**What proportion is covered when the cap is comparable to the minimum sum?** Let $P$ be the limiting proportion of targets covered with at most two distinct positive values, and let $G$ be the [conditional limiting distribution function](two-values-limit-law.md) of $R_2/g$ among those targets. If $C/\sqrt{2X}\to\lambda>0$, then
```math
 \frac{A(X,C)}X\longrightarrow P\int_0^1 G(\lambda/\sqrt s)\,ds .
```
Indeed, for each fixed $0<s\le1$ apply the limiting distribution to $1\le M\le sX$ and subtract the results at consecutive endpoints to obtain the same distribution on each subinterval. Since $g(M)=\sqrt{2M}+O(1)$, on subintervals bounded away from zero we can bound $C/g(M)$ using the endpoints. Refine the partition using continuity of $G$ and finally let the proportion omitted at the origin tend to zero. This gives the integral. The support of $G$ extends only to $1/3$, so for $\lambda\ge1/3$ the limit already equals $`P\approx57.19\%`$. Increasing the cap further cannot cover targets with $R_2=\infty$.

## 1. A uniform upper bound

Let $K=\sqrt X$. We use the classification in Section 2 of [The minimum number of distinct positive values in an exact optimizer](../../04-structure/minimum-number-of-distinct-values.md). Targets on positive-offset plateaus, targets above the baseline on zero-offset plateaus and exceptional cases off the lattice together account for $O(K)$ targets. There are $O(K)$ plateaus of each type since $g(M)=\sqrt{2M}+O(1)$. We absorb the finitely many initial targets into the error as well.

The remaining optimizers with exactly two distinct positive values all have $u$ copies of numerator $d$ and $v$ copies of numerator $b$, each divided by $\sqrt d$. Here $d=1,2,\ldots,7$, $p=du+vb$, the minimum sum is $p/\sqrt d$ and $j=p\bmod d$. When the minimum sum is an integer $k$, consider two branches.

- If one entry is 1, the other positive value must be an integer. Take $d=1,p=k$.
- If one entry is 2, the other positive value is an integer or a half-integer. Take $d=4,p=2k$. Then $j=0$ or 2.

Cases with a single positive value contribute a further $O(K)$. On an integer plateau, an all-integer optimizer with every positive entry at least 3 would have deficit at least $k$, contradicting $h\le k-2$. The cited classification also shows that half-integer optimizers must contain 2 and that the usual optimizers with exactly two distinct positive values on noninteger plateaus must contain numerator $d$.

Define
```math
R=b^2\bmod d,\qquad P_d(v,b)=v\{b(b-d)+(v-1)R\}.
```
Completing the square gives the identity
```math
2dM=p(p-d)-P_d(v,b),\qquad vb\equiv p\pmod d. \tag{1}
```
On each plateau $P_d=O(p)$. For $d\ne4$ this quantity is $2dh-j(d-j)$, where $h=H_d(p)-M$ and $H_d(dn+j)=d\binom n2+nj$. For $d=4$, in terms of the integer-plateau deficit $h=\binom k2-M$, we have $P_4=4(2h-k)$.

We need only consider $C\le K$. If $v\le C$, then $P_d\ge v b(b-d)$ implies $b=O(1+\sqrt{p/v})$, giving the following bound for the number of targets on each plateau.
```math
O\left(C+\sqrt p\sum_{v\le C}v^{-1/2}\right)=O(\sqrt{KC})
```
If $v>C$ but the number of exceptions is at most $C$, we must have $u\le C<v$, hence $p<v(d+b)$. Substitution in the same inequality gives $b(b-d)\ll d+b$ and thus $b=O(1)$. For given $u,b$ the equation $du+vb=p$ uniquely determines $v$, so this branch contributes at most $O(C+1)$ targets per plateau. Multiplying by $O(K)$ plateaus gives the upper bound.

## 2. Few multiples of triangular numbers coincide

Write $T_b=b(b-1)/2$. For integers $B\ge2$ and any $V\ge1$, the total number of ordered pairs of distinct parameters giving equal values in the range $B\le b<2B,\ 1\le v\le V$ satisfies
```math
\#\{(v,b)\ne(w,c):vT_b=wT_c\}
\ll_\varepsilon V B^{1/2+\varepsilon}.                  \tag{2}
```

It suffices to consider $b<c$. Put $g=(T_b,T_c)$ and $m=T_b/g,\ n=T_c/g$, so $(m,n)=1$ and $m<n\ll m$. The multiplicities must have the form $(v,w)=(tn,tm)$, giving at most $V/n$ possibilities.

First consider $m\le\sqrt B$. For fixed $(m,n)$ we have
```math
\left(\frac{2b-1}{2c-1}\right)^2
=\frac mn+\frac{1-m/n}{(2c-1)^2}.
```
The right-hand side is strictly decreasing in $c$, and $m/n$ has an absolute positive lower bound. Thus the slopes are distinct and lie in an interval of length $O(B^{-2})$. Their denominators are at most $4B$, so distinct slopes differ by at least $1/(16B^2)$. Hence each $(m,n)$ gives only $O(1)$ index pairs. For each $m$ there are $O(m)$ choices of $n$, giving $O(V\sqrt B)$ in total.

Now consider $m>\sqrt B$. Fix $b$. Then $g\mid T_b$ and $g\ll B^{3/2}$. The condition $g\mid T_c$ requires $c(c-1)\equiv0\bmod g$. Since consecutive integers are coprime there are only two roots modulo each prime power, so the number of such $c$ is at most $2^{\omega(g)}(1+B/g)$. Each contributes at most $Vg/T_c\ll Vg/B^2$. By the elementary divisor bound $\tau(n)\ll_\varepsilon n^\varepsilon$ the total contribution for fixed $b$ is
```math
\ll \frac V{B^2}\sum_{\substack{g\mid T_b\\g\ll B^{3/2}}}
2^{\omega(g)}(g+B)
\ll_\varepsilon V B^{-1/2+\varepsilon}.
```
Summing over $b$ gives (2). There is no need to restrict $v$ to squarefree integers. If a value occurs $r$ times, removing duplicates costs only $r-1\le r(r-1)$ occurrences. Thus for sufficiently large $B$ at least half as many distinct values as parameter pairs remain, with a threshold independent of $V$.

## 3. A uniform lower bound

For every sufficiently large integer $k$ the integer plateau $g(M)=k$ contains all integers at or below $\binom k2$ within distance $k/6$ of it. Indeed, by [A uniform formula for the minimum sum](../../01-minimum-sum/minimum-sum-formula.md), when $T(x)<k$ the integer lattice gives a baseline of at most $\binom{k-1}2$, the other five simple lattices each give at most $`k^2/2-\sqrt2\,k/2+O(1)`$, and all additional increments are at most 3. Therefore
```math
\binom k2-F(k^-)\ge\frac{\sqrt2-1}2 k-O(1)>k/6.
```

Take $K/2\le k\le K$. Choose a sufficiently small absolute constant $\eta>0$ and put
```math
V=\min(\lfloor C\rfloor,\lfloor\eta k\rfloor),\qquad
B=\left\lfloor\frac15\sqrt{\frac kV}\right\rfloor .
```
Choose $\eta$ so that $B$ always exceeds the threshold in the previous section. Use $v$ copies of $b$ and $k-vb$ ones, where $B\le b<2B,\ 1\le v\le V$. We always have $vb\le2BV\le k$ and
```math
0 \lt vT_b\le2VB^2\le 2k/25 \lt k/6.
```
This vector has objective $\binom k2-vT_b$. Its sum $k$ is indeed minimal, and it has at most $v$ exceptions. By (2), each $k$ contributes at least a constant times $VB\asymp\sqrt{k\min(C,k)}$ distinct targets. Targets with different minimum sums are disjoint. Summation proves Theorem 1, with bounded $X$ handled by decreasing the absolute constant.


## 4. The exact leading term when the cap is of smaller order than the minimum sum

Let $T=\sqrt{2X}$ and $1\le C=o(T)$. We first give a compact formula for $C\to\infty$ and then the coefficient for fixed $C$. Put
```math
S=\{1,2,3,5,6,7\},\quad a_d=(\sqrt d-1)/2,\quad c=\sqrt2-1/2 .
```
Let $U_e$ be independent uniform random variables on $[0,1]$. For $d\in S$ put
```math
W_d=\min\left(c,\ \min_{e\in S,\ e\ne d}\left(a_e+\frac{U_e}{\sqrt e}\right)\right).
```
Also set $W_4=W_1$. Write $z_+=\max(0,z)$ and define
```math
I_d(t)=\int_0^1\int_0^1
 \mathbb E\sqrt{\left(\frac{2d s(W_d-a_d)}u-t^2u\right)_+}\,du\,ds .
```
Take weight $\omega_{d,r}=1$ except when $d=4$ and $r$ is odd, in which case take $1/2$.

**Theorem 2.** If $C\to\infty,\ C=o(T)$, then
```math
\boxed{
\begin{aligned}
A(X,C)&=T^{3/2}\sqrt C\left(\mathcal L(C/\sqrt T)+o(1)\right),\\[0pt]
\mathcal L(\lambda)&=\sum_{d=1}^7 d^{-3/2}
\sum_{r=0}^{d-1}\omega_{d,r}\, I_d\!\left(\lambda\sqrt{r^2\bmod d}\right).
\end{aligned}}
\tag{3}
```
The ratio $C/\sqrt T$ need not converge. The coefficient decreases strictly as the ratio increases from zero to infinity. The endpoint values in units of $X^{3/4}\sqrt C$ are as follows.

| Range | Limit of $A(X,C)/(X^{3/4}\sqrt C)$ |
|---|---:|
| $C\to\infty,\ C=o(X^{1/4})$ | Approximately $4.570318$ |
| $X^{1/4}=o(C),\ C=o(\sqrt X)$ | Approximately $3.307743$ |

This change comes from the term $v(v-1)R$ in (1). When $v$ is of order $X^{1/4}$, the term becomes comparable to the length of the whole plateau. The contributions with $R>0$ diminish, and eventually only terms with $R=0$ remain in the leading term.

The integral at the outset gives another check of the second constant. By the [lower-tail estimate for the limiting distribution](two-values-limit-law.md), $P G(y)\sim c_0\sqrt y$ with $c_0\approx2.950194$. First take the limit in $X$ and then let $\lambda\downarrow0$. Dividing the integrand $P G(\lambda/\sqrt s)$ by $\sqrt\lambda$ gives a function bounded by a constant times $s^{-1/4}$. Thus the ratio of the integral to $\sqrt\lambda$ tends to $4c_0/3$. Converting to the units of the table gives $4c_0/(3\cdot 2^{1/4})\approx3.307743$. This check takes two successive limits. Equation (3) separately establishes the result when $C$ varies with $X$.

### The exact coefficient for fixed $C$

For $d=4$ take $`J_4=\{0,2\}`$, and for the other $d$ take $`J_d=\{0,\ldots,d-1\}`$. For each $d,j$ list
```math
1\le v\le C,\quad 0\le r \lt d,\quad vr\equiv j\bmod d.
```
Write $v=f t^2$ with $f$ squarefree, put $R=r^2\bmod d$ and define
```math
D_R(v)=v(4R(v-1)-d^2).
```
Group the parameters by $(f,D_R(v))$. Within each group take the union of the arithmetic progressions
```math
z\equiv t(2r-d)\pmod{2dt}.
```
Denote the density of this union in the integers by $\delta_G$. It can be computed directly over a common period. Let
```math
L_{d,j}(C)=\sum_G\frac{2\delta_G}{\sqrt{f_G}},\qquad
\mu_d=\mathbb E\sqrt{(W_d-a_d)_+}.
```
Then for each fixed $`C\ge1`$,
```math
\boxed{A(X,C)\sim T^{3/2}\frac{2\sqrt2}{3}
\sum_{d=1}^7\mu_d\sum_{j\in J_d}L_{d,j}(C).}                 \tag{4}
```
Overlap within a group can occur. For example, when $d=4,\ j=0$ the parameters $v=1,r=0$ and $v=4,r=1$ both have group index $(1,-16)$. Simply adding the two parameter counts would overcount.

Equation (4) gives the leading term for any fixed cap. The table uses units of $X^{3/4}$ without dividing by $\sqrt C$.

| $C$ | 1 | 2 | 3 | 4 | 8 | 10 |
|---|---:|---:|---:|---:|---:|---:|
| Limiting coefficient | 2.224867 | 3.883351 | 5.167879 | 6.280312 | 9.902992 | 11.385565 |

Subtracting the terms for caps $C$ and $C-1$ gives the leading term in the count for which $R_2(M)$ **equals a given positive integer $C$**. The resulting coefficient is strictly positive. Adding a multiplicity cannot decrease the density of the union in any group, and $d=1$ always introduces a separate group. Only $O(\sqrt X)$ targets have $R_2=0$, so the first difference is valid as well. The coefficient for cap 1 agrees exactly with the leading coefficient in [A minimum of one exception](minimum-one-exception.md).

### Recomputing the endpoint constants

Take $`S_d=S\setminus\{d\}`$ for $d\ne4$ and $`S_4=S\setminus\{1\}`$. Integrating the tail probability gives
```math
\mu_d=\int_0^{\sqrt{c-a_d}}
 \prod_{e\in S_d}\min\!\left(1,\max(0,1-\sqrt e\,(a_d+z^2-a_e))\right)\,dz.
```
Splitting at $z=\sqrt{a_e-a_d}$ leaves only polynomial integrals. In order of $d=1,\ldots,7$ the approximate values are
```math
(0.6898916203,\ 0.4115440420,\ 0.1977040808,\ 0.1520971041,
\  0.0234575353,\ 0.0042353122,\ 0.0002809837).
```
Since $`I_d(0)=\frac43\sqrt{2d}\,\mu_d`$ and $I_d(t)\to0$ as $t\to\infty$, the two constants in the table are
```math
2^{3/4}\frac{4\sqrt2}{3}
\left(\sum_{d\in S}\mu_d+\frac34\mu_4\right),\qquad
2^{3/4}\frac{4\sqrt2}{3}
\left(\sum_{d\in S}\frac{\mu_d}{d}+\frac12\mu_4\right).
```
The square root in the integral has an integrable majorant $O(u^{-1/2})$, so dominated convergence applies. For any finite $0\le t_1<t_2$ we have $I_d(t_1)>I_d(t_2)$, since $W_d>a_d$ has positive probability and we may take $u>0$ sufficiently small.

## 5. Deriving the leading term from the counts on individual plateaus

Set $p/\sqrt d=q$ and denote the maximum of $\Phi(x)$ over vectors with $T(x)<q$ by $F(q^-)$. Fix $p$. Once we have constructed a vector with $T(x)=q$ and $\Phi(x)=M$, the condition $g(M)=q$ is equivalent to
```math
P_d(v,b)\le H:=p(p-d)-2d(F(q^-)+1).
\tag{5}
```
For now count only $b>d$, discarding $O(C+1)$ terms per plateau. When $H<0$ the plateau contributes nothing. By Section 1 the other possibility for the less frequent value, with $v>C$, also contributes only $O(C+1)$ terms. The total error is $O(T(C+1))=o(T^{3/2}\sqrt C)$.

Omitting $q>T$ and ignoring the truncation of plateaus near $T$ changes the count by only $O(T)$ targets since $g(M)=\sqrt{2M}+O(1)$. For any fixed $\varepsilon>0$ first count only $\varepsilon T\le q\le T$. The omitted range $q<\varepsilon T$ contributes at most $O(\varepsilon T^{3/2}\sqrt C)$. For the retained $q$ we have $vb=O(C+\sqrt{TC})=o(T)$, so the congruence condition alone suffices to complete the vector with copies of numerator $d$.

Two different $d$ can yield duplicate counts only for an integer minimum sum $k$, in which case $d=1,4$. Given $P_1,P_4$ we recover $k=P_1-P_4/4$ and the corresponding target uniquely. Over all integer plateaus combined there are $O(\sqrt{TC})$ possible values of $P_d$ on either side, since $b\ll1+\sqrt{T/v}$. Thus these overlaps total at most $O(TC)$ and are negligible.

For fixed $d,j$ put $H_+=\max(0,H)$. Sections 6 and 7 justify the removal of duplicates in the following two formulas for individual plateaus.

- If $C\to\infty$, removing duplicates changes the count by only $o(\sqrt{TC})$ uniformly over all plateaus. For each $v,r$ the possible $b$ form an arithmetic progression of step $d$ with upper endpoint obtained from (1). Thus the number of targets on this plateau is
  $`\displaystyle \sum_{\substack{v\le C,\ 0\le r \lt d\\ vr\equiv j\bmod d}} \frac1d\sqrt{(H_+/v-vR)_+} +o(\sqrt{TC}). \tag{6}`$
  Omitting $d^2/4+R$ in completing the square, handling the lower endpoint and rounding each cost only $O(1)$ per term.
- For fixed $C$ the grouping in Section 4 gives
  $`\displaystyle 4P_d(v,b)=f z^2+D_R(v),\qquad z=t(2b-d).`$
  Within each group we count the union of arithmetic progressions. Overlaps between groups are negligible. The number of targets on this plateau is $L_{d,j}(C)\sqrt{H_+}+o_C(\sqrt T)$.

The maximum given by the six types of simple vectors differs from the true maximum by at most 3. For $d\in S$ we have
```math
F(q^-)=q^2/2-q(1/2+W_d(q))+O(1),
```
where $W_d(q)$ is obtained from the definition of $W_d$ by replacing $U_e$ by $`\{q\sqrt e\}`$. For sums strictly below $q$ the cutoff from the current lattice is $a_d+1/\sqrt d$. Taking the minimum with the other cutoffs is equivalent to truncating at $c$ because $\min_{e\in S}(a_e+1/\sqrt e)=c$. For $d=4$ on integer plateaus we continue to use $W_1(q)$. Hence
```math
H=2d q(W_d(q)-a_d)+O(1).
```

Along the sequence of candidates with $p\equiv j\bmod d$ the fractional parts involved are jointly equidistributed, as in the [derivation of plateau frequencies](../../../04-computations/plateau-and-mixed-radical-frequencies.md). Indeed, the corresponding distinct square roots of squarefree integers are linearly independent together with 1. We may average jointly with $s=q/T$ as well by first partitioning the range of $s$ into finitely many intervals. For each $j$ the number of candidates is $T/\sqrt d+O(1)$. Substituting into the formula for fixed $C$ and using $`\int_0^1\sqrt s\,ds=2/3`$ gives (4).

Divide (6) by $\sqrt{TC}$ and view it as a function of $H_+/T$. These functions are uniformly bounded and satisfy a uniform Hölder estimate of exponent $1/2$ because $\sum_{v\le C}v^{-1/2}\ll\sqrt C$. Thus the same finite partition works for equidistribution averaging even when $C$ varies with $T$. After combining the different $j$, we need to restrict $v$ to even integers only when $d=4$ and $r$ is odd. The summand decreases with $v$, so the sum over even integers differs from half the full sum by only $O(\sqrt T)$. This gives the weights $\omega_{d,r}$.

Finally put $u=v/C$. Apart from fixed factors, the integrand of the resulting Riemann sum decreases with $u$ and is uniformly bounded by $O(u^{-1/2})$. The error thus tends to zero uniformly, even when $C/\sqrt T$ is unbounded. Substituting $H_+/T$ and letting the earlier $\varepsilon$ tend to zero gives (3).


## 6. Removing duplicates outside the critical range

We need only a simple bound for a quadratic equation.

**Lemma.** Let $a,b>0,\ n\ne0$ be integers. Suppose the absolute values of all coefficients and unknowns are bounded by a fixed power of $L$. Then the equation
```math
a x^2-b y^2=n
```
has only $O_\varepsilon(L^\varepsilon)$ integer solutions.

**Proof.** Multiply by $a$ and write $ab=Dm^2$ with $D$ squarefree. This gives $U^2-DV^2=an$, where $U=ax,V=my$. If $D=1$, factor the left-hand side directly. Otherwise first divide out $(U,V)$, whose square divides $an$. Thus there are only $O_\varepsilon(L^\varepsilon)$ possible common divisors. In each primitive equation $u^2-Dv^2=N\ne0$ we have $(v,N)=1$, so $u/v\bmod |N|$ is a square root of $D$. There are at most $4\cdot2^{\omega(|N|)}$ such roots, since a unit has at most two square roots modulo an odd prime power and at most four modulo a power of 2, and $D$ is squarefree.

For a fixed root, the quotient $(u+v\sqrt D)/(u'+v'\sqrt D)$ associated with any two solutions has integer coefficients and norm 1. Multiplication by the conjugate verifies divisibility using the congruence above. Order the nonzero values $|u+v\sqrt D|$ increasingly, identifying simultaneous sign changes. If the ratio of distinct values exceeds 1 it is at least $2+\sqrt3$, since the sum of the ratio and its reciprocal is an even integer greater than 2. The nonzero norm bounds these values between fixed negative and positive powers of $L$, so each root contributes only $O(\log L)$ solutions. The divisor bound and a reduction of each auxiliary $\varepsilon$ prove the lemma.

### A fixed cap on exceptions

Write the two parameter pairs on one plateau as $(v,b),(w,c')$. For brevity denote the second numerator $c'$ by $y$ below. Put $R=b^2\bmod d,\ S'=y^2\bmod d$, using $S'$ to distinguish this residue from the lattice set $S$. If the two pairs give the same target, (1) yields
```math
v(2b-d)^2-w(2y-d)^2=D_{S'}(w)-D_R(v).                  \tag{7}
```
For fixed $C$, if the right-hand side is nonzero the lemma shows that the two sequences have only $O_{C,\varepsilon}(T^\varepsilon)$ common values. If it is zero, positivity of the two roots implies that $v,w$ have the same squarefree part. This is precisely the same-group case of Section 4, where the union of arithmetic progressions already removes duplicates exactly. This proves (4).

### A growing cap on exceptions

Let $V=C,\ B=\sqrt{T/C}$. Now both $V,B$ tend to infinity. We aim to show that removing duplicates costs $o(VB)$ per plateau. Fix a small $\eta>0$. By the estimate for $b$ in Section 1 there are $`O(\sqrt\eta\,VB+V)`$ parameter pairs in total with $v<\eta V$ or $b<\eta B$. Discarding them costs at most this many occurrences, so we may estimate collisions between distinct parameter pairs in the range
```math
v,w\asymp_\eta V,\qquad b,y\asymp_\eta B
```
and finally let $\eta\downarrow0$. The implied constants below may depend on $\eta$. Fix $R,S'$ and set
```math
Q_R(b)=b^2-db-R.
```
A collision is equivalent to
```math
v(Q_R(b)+Rv)=w(Q_{S'}(y)+S'w).                         \tag{8}
```

**Both remainder terms vanish.** When $R=S'=0$ use the proof of Section 2 directly. Replacing $b(b-1)$ by $b(b-d)$ changes the numerator and denominator in the slope formula to $2b-d,2y-d$ and multiplies the error term by the fixed factor $d^2$. The number of roots modulo $g$ is still $O_{d,\varepsilon}(g^\varepsilon)$. More generally this root bound holds modulo $g$ for any monic quadratic polynomial of fixed nonzero discriminant. Completing the square gives at most two roots modulo each odd prime power away from the finitely many prime divisors of the discriminant. At each fixed exceptional prime, removing the fixed prime power from the discriminant still leaves a bounded number of roots. Thus we again obtain $O_\varepsilon(V B^{1/2+\varepsilon})$.

**Only one remainder term is nonzero.** Suppose $R=0,S'>0$. Equation (8) gives $V\ll B^2$, and $m=b(b-d)\asymp B^2$ must divide $w(S'w+Q_{S'}(y))$. Write $A=Q_{S'}(y)$. Completing the square gives
```math
(2S'w+A)^2\equiv A^2\pmod m .
```
Modulo $m$ the number of possible $w$ is at most $O_\varepsilon(B^\varepsilon\sqrt{(m,A^2)})$. Indeed, modulo a prime power $p^k$ the number of square roots is at most $4p^{\min(k,2\nu_p(A))/2}$. Multiply over the primes and allow for the fixed factor $2S'$. Each residue corresponds to only $O(1)$ actual values of $w$. For fixed $b$ write $`k_*=\prod_{p^\alpha\parallel k}p^{\lceil\alpha/2\rceil}`$. Then
```math
\begin{aligned}
\sum_{y\asymp B}\sqrt{(m,Q_{S'}(y)^2)}
&\le\sum_{k\mid m}\sqrt k\,\#\{y\asymp B:k_*\mid Q_{S'}(y)\}\\[0pt]
&\ll_\varepsilon B^\varepsilon\sum_{k\mid m}\sqrt k\,(1+B/k_*)
\ll_\varepsilon B^{1+\varepsilon}.
\end{aligned}
```
Here $`k_*\ge\sqrt k`$ and $\sqrt k\ll B$. Thus for $V\ge B^{1+\kappa}$ the total number of collisions is $O_\varepsilon(B^{2+\varepsilon})=o(VB)$. We take $\kappa>0$ to be a small fixed constant, specifically $\kappa=1/256$ below.

**Both remainder terms are nonzero and $V\ge B^{1+\kappa}$.** Again $V\ll B^2$. Fix $b,y$ and complete the squares in $v,w$ in (8), obtaining
```math
S'(2Rv+Q_R(b))^2-R(2S'w+Q_{S'}(y))^2
=S'Q_R(b)^2-R Q_{S'}(y)^2.
```
If the right-hand side is nonzero, the lemma gives only $O_\varepsilon(B^\varepsilon)$ choices per index pair. If it vanishes and $R=S'$, the only possibility is $b=y,v=w$, which is not a collision. If $R\ne S'$, we must have $R=m r^2,S'=m s^2$ with $r\ne s$, and therefore
```math
s(2b-d)^2-r(2y-d)^2=(s-r)(d^2-4mrs)\ne0.
```
Indeed, $4mrs=4\sqrt{RS'}<d^2$. Hence there are only $O_\varepsilon(B^\varepsilon)$ index pairs, and for given $v$ at most one positive $w$. The total number of collisions is $O_\varepsilon((B^2+V)B^\varepsilon)=o(VB)$.

**For $V\le B^{1+\kappa}$ first consider (7).** At least one of $R,S'$ is now positive. Suppose the right-hand side vanishes. If one residue is zero and the other nonzero, the positive quadratic term eventually dominates the linear term, making equality impossible. If $R=S'>0$, then $D_R$ is eventually strictly increasing, so the parameters must coincide. If $R,S'>0$ are distinct, then
```math
S'(8Rv-4R-d^2)^2-R(8S'w-4S'-d^2)^2
=(S'-R)(d^4-16RS')\ne0.
```
The lemma gives only $O_\varepsilon(V^\varepsilon)$ multiplicity pairs. Given one numerator there is at most one choice for the other, so the total contribution is $o(VB)$.

In all remaining cases each multiplicity pair contributes only $O_\varepsilon(B^\varepsilon)$ by (7). This suffices when $V\le B^{1-\kappa}$. In the range
```math
B^{1-\kappa} \lt V \lt B^{1+\kappa}
```
it still suffices for pairs with $(v,w)>B^{2\kappa}$ since there are at most $O(V^2/B^{2\kappa})$ such multiplicity pairs. For smaller common divisors we need the square sieve of the next section.


## 7. A square sieve for multiplicities comparable to the numerators

We now have $\kappa=1/256$, $B^{1-\kappa}<V<B^{1+\kappa}$ and $g=(v,w)\le B^{2\kappa}$. Interchanging the two sides if necessary, assume $R>0$. Put $v=ga,\ w=ge$ with $(a,e)=1$. By (8) there is an integer $t$ such that
```math
Q_R(b)+Rga=et,\qquad Q_{S'}(y)+S'ge=at .
```
Thus
```math
t=\left\lfloor \frac{Q_R(b)}e\right\rfloor+l,\qquad 1\le l\ll g .
```
For fixed $g,e,l$, specifying $b$ determines $t,a$ and hence at most one $y>d$. Eliminating $a$ gives
```math
\begin{aligned}
Z(b,t)
&=4Rg\,t(et-Q_R(b))+(Rg)^2(d^2+4S'-4S'ge)\\[0pt]
&=(Rg)^2(2y-d)^2.                                      \tag{9}
\end{aligned}
```
We show that for each fixed triple $g,e,l$ at most $O(B^{0.98})$ integers $b\asymp B$ make the left-hand side a positive square. The total number of triples is at most
```math
\sum_{g\le B^{2\kappa}} O((V/g)\,g)=O(V B^{2\kappa}),
```
so the total number of collisions is $o(VB)$.

### A joint counting estimate

Let $Y=B^{1/32}$ and first take any $m\le Y^2$. Denote the number of integers in the given interval $b\asymp B$ by $L$. For any residue classes $r,s\bmod m$,
```math
\#\{b:b\equiv r,\ \lfloor Q_R(b)/e\rfloor\equiv s\bmod m\}
=\frac{L}{m^2}+O(B^{0.6}).                               \tag{10}
```
The implied constant is uniform over the current parameter range.

To prove (10), write $b=r+mz$, so $z$ ranges over an interval of integers of length $H_0=L/m+O(1)$. Note that
```math
\frac{Q_R(r+mz)}m=mz^2+(2r-d)z+\frac{Q_R(r)}m .
```
The second congruence says that the right-hand side modulo $e$ lies in an interval of length $e/m$. We can therefore restrict the integer quadratic polynomial $P(z)=mz^2+(2r-d)z$ modulo $e$ to a cyclic interval containing $e/m+O(1)$ points.

Write $\mathrm e_e(x)=\exp(2\pi i x/e)$. For $1\le h<e$ we have
```math
\left|\sum_{z\text{ in the interval}}\mathrm e_e(hP(z))\right|
\ll (H_0/e+\log(2e))\sqrt{e\,(2hm,e)} .
```
Indeed, a complete quadratic exponential sum has absolute value at most $`\sqrt{e\,(2hm,e)}`$ even with an added linear phase. Square the absolute value and group by the difference of the indices. Only differences satisfying $2hm(z-z')\equiv0\bmod e$ contribute. For the remaining incomplete period expand the interval indicator modulo $e$ in a finite Fourier series. Summing a geometric progression shows that the normalized coefficients have absolute values summing to $O(\log(2e))$.

Apply the same expansion to the cyclic interval restricting $P(z)$. The zero frequency gives $L/m^2+O(1+H_0/e)$, and the normalized coefficient at each nonzero frequency is at most a constant times $1/\min(h,e-h)$. Using
```math
\sum_{h\le e/2}\frac{\sqrt{(h,e)}}h\ll\tau(e)\log(2e)
```
we find that the error is at most
```math
O\!\left(1+H_0/e+(H_0/e+\log(2e))\sqrt{2em}\,\tau(e)\log(2e)\right).
```
Since $B^{1-3\kappa}\ll e\ll B^{1+\kappa}$ and $m\le B^{1/16}$, this is $O(B^{0.6})$, proving (10).

### Ruling out most candidates for squares

Take all primes in $\sqrt Y<\ell\le Y$, numbering $J\gg Y/\log Y$. This lower bound needs only an elementary estimate for the prime counting function. For example, use $\binom{2n}{n}\ge4^n/(2n+1)$ and the fact that each prime contributes a power at most $2n$ to the binomial coefficient. Write $\chi_\ell$ for the quadratic character modulo $\ell$, extended by 0 at zero. Since $\ell>g$ and the parameters $d,R$ are bounded, we have $\ell\nmid 4Rg(d^2+4R)$ for all sufficiently large scales.

For fixed $\ell$ treat $b,t$ in (9) as two free residue classes. Then
```math
\left|\sum_{r,s\bmod\ell}\chi_\ell(Z(r,s))\right|\le4\ell.
```
Indeed, for $s\ne0$ completing the square in $r$ gives
```math
-Rg\,s(2r-d)^2+4Rg e s^2+Rg(d^2+4R)s+(Rg)^2(d^2+4S'-4S'ge).
```
Apart from the square term, the expression is a polynomial in $s$ with at most two roots since its linear coefficient is nonzero. For the other $s\ne0$ the character sum over $r$ has absolute value 1. This uses $\sum_x\chi_\ell(x^2-u)=-1$ for $u\ne0$, obtained by counting solutions of $(x-y)(x+y)=u$.

Take distinct $\ell,\ell'$ and put $m=\ell\ell'$. By the Chinese remainder theorem and (10), substituting $t=\lfloor Q_R(b)/e\rfloor+l$ gives
```math
\left|\sum_b\chi_\ell(Z(b,t))\chi_{\ell'}(Z(b,t))\right|
\ll \frac Bm+m^2 B^{0.6}
\ll B/Y+B^{0.725}.
```
The shift by $l$ leaves sums over complete residue systems unchanged. If $Z(b,t)$ is a positive square, it is bounded by a fixed power of $B$, so only $O(1)$ of the chosen primes can divide it. Therefore $\sum_\ell\chi_\ell(Z(b,t))\ge J/2$. Square and sum, using the preceding estimate for pairs of distinct primes and the trivial bound $L$ for diagonal terms. This gives
```math
\#\{b:Z(b,t)\text{ is a positive square}\}
\ll \frac BJ+\frac BY+B^{0.725}\ll B^{0.98}.
```
This settles the critical range and hence proves (6) and Theorem 2.
