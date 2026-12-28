# XVI A. The first failure throughout the interior

Keep the notation of [Part XVI](16-boundary.md), including its first failure budget $\mathcal E$. Use [the same integer certificate](pell_phase.py) for the phase filters. Put $`t_k=kc_k/3\to t\in[0,t_3)`$ and write
```math
J=\liminf_{k\to\infty}k\big(\mathcal E(k,c_k)-\beta_3-t_k\big),
\qquad \alpha(t)=\sqrt2(\beta_3-\beta_2+t/4).
```
The following symbols stand for the quadratics $F_{D,B}(t)$ in Part XVI, Section 1. The last column gives the positive seed coordinates $(a,b)$, always with both signs on $b$.

| Symbol | Gain | $(D,B)$ | Seeds |
|---|---:|---|---|
| $A$ | 1 | $(22,1)$ | $(7,3)$ |
| $A'$ | 1 | $(22,-1)$ | $(5,1)$ |
| $B_5$ | 1 | $(46,5)$ | $(11,5)$ |
| $C_3$ | 2 | $(54,3)$ | $(9,3)$ |
| $E$ | 2 | $(46,1)$ | $(7,1)$ |
| $G$ | 2 | $(94,7)$ | $(13,5)$ |
| $D_5$ | 3 | $(94,5)$ | $(11,3)$ |
| $H$ | 3 | $(78,3)$ | $(9,1),(15,7)$ |

### The candidate theorem

For fixed $t_k=t$ the answer is one of the entries in the indicated row, listed in increasing order. The same assertion holds for arbitrary $t_k\to t$ except at $`t_1,t_2`$, where it still holds for $t_k=t+o(1/k)$. At an internal cost crossing keep equal entries only once.
```math
\begin{array}{c|l}
0\le t\le \sqrt3/6&A,\ A'\\
\sqrt3/6\le t\le\sqrt3/4&A,\ B_5\\
\sqrt3/4\le t\le t_1&B_5,\ A\\
t_1\lt t\le1/\sqrt3&C_3,\ E\\
1/\sqrt3\lt t\le t_2&C_3,\ G,\ E\\
t_2\lt t\lt t_3&D_5,\ H
\end{array} \tag{1}
```
In particular $J(0)=11/12$ and $J(\sqrt3/4)=A(\sqrt3/4)=B_5(\sqrt3/4)$. In every row test the entries in order, stopping at the first pass or at the last entry. The phase tests below characterize the answer even at equality.

**Simultaneous exact intervals.** Split the domain into the four intervals
```math
I_A=[0,\sqrt3/4],\quad I_B=[\sqrt3/4,t_1],\quad
I_C=(t_1,t_2],\quad I_D=(t_2,t_3).
```
Call an interval exact if its cheapest quadratic $`A,B_5,C_3,D_5`$, respectively, gives $J$ throughout, with the endpoint convention of (1). At least two intervals are exact. More precisely, one of the following holds.

* $I_A$ is exact, and at least one of $`I_B,I_C`$ is exact.
* Both $`I_B,I_D`$ are exact. Also $J=C_3$ throughout $`t_1<t<t_\dagger`$, where
  $`\displaystyle \alpha(t_\dagger)=6\sqrt3-10,\qquad t_\dagger=0.4739311755\ldots .`$
  This includes $t_\dagger$ for fixed $`t_k=t_\dagger`$ and even for $`t_k=t_\dagger+O(k^{-\delta})`$, $`\delta>0`$. On the rest of $I_C$ only $C_3$ and $\min(E,G)$ are possible.

Thus at least $`t_\dagger-\sqrt3/4+t_3-t_2>0.0966`$ units of the $t$-axis attain the cheapest ordinary price, independently of any distribution conjecture. The argument does not determine which alternative holds.

### Phase tests and the two stable transitions

For a symbol $U$ take all its seeds in the table and set
```math
M+\sqrt3 X=(a\pm b\sqrt3)(7+4\sqrt3)^i,\quad
k=(X+1)/2,\quad w=P-X/\sqrt2,\quad P=\lceil X/\sqrt2\rceil .
```
Write $L_U$ for the maximum of the limsups of $w$ on these orbits. An entry passes its phase test if $`L_U>\alpha(t)`$ and fails if $`L_U<\alpha(t)`$. For algebraic $t$ and $t_k=t+O(k^{-\delta})$ with any $`\delta>0`$, the exact test, including a possible equality of limsups, is simply
```math
w\gt \alpha(t)\quad\text{infinitely often}. \tag{2}
```
This tests the phase alone. At the two stable transitions one must also check the price cap in (3). Consequently away from the stable transitions the piecewise formula (1) involves at most one unknown cut per tested symbol. Away from these finitely many cuts the choice is independent of the rate of convergence of $t_k$.

Here is an exact test for arbitrary $t_k$, including all transitions. For gain $g$ let $T$ be the exact root-three price in Part XVI, Section 1, at $c=c_k$. Put $p=P+1$ and let $`l_*`$ be the largest nonnegative integer congruent to $p$ modulo 2 with
```math
2(l_*-1)^2\le 2P^2-X^2+1-8g .
```
This integer exists eventually. A symbol qualifies if infinitely many of its rows satisfy **both**
```math
T\lt  k+h_g(c_k),\qquad
w\gt \frac{2T}{r}-1-\frac X{\sqrt2}+\frac{c_k l_*}{2-c_k},
\qquad r=\sqrt{a_2(c_k)} . \tag{3}
```
For $t=t_1$ and unrestricted convergence take the minimum qualifying coefficient among $`A,A',B_5,C_3,E`$. For $t=t_2$ use $`C_3,G,E,D_5,H`$. In all other cases use (1). If two prices tie, either seed family may witness that coefficient.

For example, suppose $`t_k=t_j+\sigma/k+o(1/k)`$, $j=1,2$. Let $K_j^{\rm adm}$ be the endpoint coefficient of Part XVI. The answer stays at $K_j^{\rm adm}$ if $`3t_j\gamma_j-\sigma>K_j^{\rm adm}`$. For the reverse strict inequality it moves to the first passing coefficient of the next gain group, evaluated at $t_j$. At equality use (3) on the rows realizing $K_j^{\rm adm}$. If they never qualify beyond finitely many rows, use the next gain group.

**Proof of the tests.** The strip theorem of Part XV reduces every failure with bounded upper coefficient to a pure root-three list. At its own price it still beats both competitors by monotonicity. Part XVI, Section 2 gives bounded $D,B,g$. On a fixed orbit the price is
```math
T=k+\beta_3+t_k+F_{D,B}(t_k)/k+O(k^{-2}).
```
A root-two list gaining $g$ requires numerator at least $p$. The score identity in Part XVI implies its low count is $O(\sqrt k)$ at this price, so its numerator is at most $`1+X/\sqrt2+\alpha(t)+o(1)<p+1`$. At numerator $p$, eight times its gain is $2P^2-X^2+1-2(l-1)^2$. Larger feasible $l$ never increases the price, proving (3). The right side of its second inequality is $\alpha(t_k)+O(k^{-1/2})$.

For every fixed algebraic $\xi$ and every $`\epsilon>0`$, all sufficiently large rows on a fixed orbit satisfy $`|w-\xi|>k^{-\epsilon}`$. Otherwise apply Schmidt's subspace theorem as quoted in [Part XI, Section 4](11-counting.md), to $(X,P,M,1)$ and the forms
```math
X,\quad \sqrt2 X-2P+2\xi,\quad \sqrt3 X-M,\quad 1
```
where the constants denote multiples of the fourth coordinate. The product is $O(k^{-\epsilon})$ at height $O(k)$, so one proper rational subspace contains infinitely many such vectors. Dividing a defining relation by $X$ gives rational dependence of $1,1/\sqrt2,\sqrt3$, or else a relation involving only the last coordinate, both impossible. Taking $\xi=0$ yields $2P^2-X^2\to\infty$ and existence of $`l_*`$. Taking $\xi=\alpha(t)$ proves (2), with $`\epsilon<\min(\delta,1/2)`$.

At $t=t_j$ the stable inequality in (3) for gain $j$ compares the coefficient with
```math
k(h_j(c_k)-\beta_3-t_k)=3t_j\gamma_j-k(t_k-t_j)+o(1).
```
Under $`t_k=t_j+o(1/k)`$ all row-$j$ candidates in (1) are strictly cheaper. Under arbitrary convergence gain $j+1$ always clears the stable condition. These observations prove the stated transition rules once the finite candidate bounds are established.

### Joint phase bounds

**A hand proof for norm 22.** We have $`\max(L_A,L_{A'})\ge1/2`$. Indeed write $`w_i,v_i`$ for the phases from $(5\pm\sqrt3)(2+\sqrt3)^i$ respectively. Even indices give the two signs of $A'$, odd indices the two signs of $A$ up to an index shift. Suppose both phases eventually lie in $(0,1/2)$. Then
```math
d=4w_{i+1}-w_i-w_{i+2},\qquad e=4v_{i+1}-v_i-v_{i+2}
```
are in $`\{0,1\}`$. The following quantities are integers by substitution of the seeds.
```math
h=4w_i-v_i+w_{i+1}-4v_{i+1},\qquad
q=3w_i-2v_i-2w_{i+1}+3v_{i+1}.
```
They lie in $`[-2,2]\times[-1,2]`$, and the next state is
```math
(2h-3q-d+4e,\ -h+2q+2d-3e).
```
In this 20-state rectangle remove states without a predecessor or successor. One round leaves $`\{-1,0,1\}\times\{0,1\}`$ and $(0,-1),(0,2)$. The next leaves just the six states of the smaller rectangle. They have two loops at $(0,0),(0,1)$ and a single four-cycle through $(-1,0),(1,0),(1,1),(-1,1)$ in that order. Each edge specifies $d,e$ uniquely. Thus $`w_{i+4}-w_i`$ eventually obeys the homogeneous recurrence with roots $2\pm\sqrt3$. It is bounded and nonzero, so successive differences of this type have ratio $2-\sqrt3$, impossible in $\mathbb Q(\sqrt2)$.

**Coupling different norms.** Use the torus and the open-cell certificate of Part XVI, Section 2, with the lower endpoint chosen separately for each seed. In the code this replaces the single lower grid index by the entry for $`(a,|b|)`$ in the comparison with the left end of the cell image. In units of $1/600$, take 230 for $A,B_5$, 258 for $C_3,E,G$, and 270 for $D_5$. These exceed the thresholds at the corresponding right endpoints $`t_1,t_2,t_3`$. The surviving counts are
```math
\begin{array}{c|l}
A,B_5&9736,\ 216,\ 60,\ 52,\ 32,\ 24\\
A,D_5&19500,\ 292,\ 36,\ 24\\
B_5,C_3&12280,\ 108,\ 40,\ 32\\
A,E&19200,\ 160,\ 40\\
A,G&12264,\ 192,\ 48,\ 40\\
C_3,E&14936,\ 116,\ 32 .
\end{array}
```
In every case the final cells touch the $1/24$ grid. The stable-line argument of Part XVI shows that **in every pair at least one limsup reaches its indicated bound**. We also use the pair $D_5,H$ already proved there.

**Derivation of (1).** For fixed gain $g$ the part of the cost depending on $B$ is $`(B-4\sqrt3\,t)^2/24`$, and increasing the gain by one adds one at fixed $B$. Use the joint bounds to stop at $\max(A,A')$ up to $\sqrt3/6$, at $\max(A,B_5)$ from there to $t_1$, at $\max(C_3,E)$ up to $t_2$, and at $\max(D_5,H)$ thereafter. In these four ranges the maximum squared distance of the bounding choices from $`4\sqrt3\,t`$ is below 16, so no higher gain can improve any bound. Among odd $B\ge-3$, the choices remaining after the distance test and the exclusion of norms 30 and 70 are precisely those in (1), up to ties. For instance $G$ is cheaper than $E$ only at $`t>1/\sqrt3`$. Other crossings are $A'=B_5$ at $\sqrt3/6$ and $A=B_5$ at $\sqrt3/4$. The reduced representatives follow by checking $`|b|\le\sqrt D`$ as in Part XVI.

At unrestricted convergence to $t_j$, use the upper bound of the next gain group at $t_j$. For gain $j=1$ this allows only $B=-1,1,5$ after the norm exclusions. For $j=2$ it allows $B=1,3,7$ and formally $B=9$, whose norm 126 is impossible since 3 is a nonsquare modulo 7 and $49\nmid126$. This gives the two transition lists in (3).

### A sharp conditional phase bound

We prove that if $`L_A<230/600`$, then
```math
L_{C_3}\ge 6\sqrt3-10 ,
\qquad w\gt 6\sqrt3-10\quad\text{infinitely often for }C_3. \tag{4}
```
If $`L_{C_3}\ge.4`$ this is immediate. Otherwise repeat the cell calculation with indices $230,240$ for $A,C_3$. The counts are $16404,280,64,56$. Because all forms have odd coordinates, pass to the lattice $\mathbb Z^2+\mathbb Z(1/2,1/2)$. Represent each remaining cell by indices $-1\le i\le298,-300\le j\le299$ by subtracting multiples of $(300,300)$ and $(0,600)$. Here is the entire list, with either sign of the second coordinate included by recording $`\min(|j|,|j+1|)`$.
```math
\begin{array}{c|l}
O&(-1,0),(0,0),(3,5),(3,6),(7,0)\\
P,N&(49,85),(49,86),(50,85),(53,79),(53,80)\\
Z&(92,0),(93,0)\\
R&(199,0),(200,0)
\end{array}
```
Split the second row by the sign of the lifted second coordinate, positive for $P$. The edges of the final grid graph and the translations $`L y_i-y_{i+1}`$ of these lifts are
```math
\begin{array}{c|l}
(0,0)&O\to O,\ O\to P,\ N\to O,\ N\to P\\
(1,2)&P\to Z,\ Z\to N\\
(2,4)&R\to R.
\end{array}
```
Both checks just use the surviving indices and edges. For the translation, applying $L$ to the lower left corner and subtracting the next lower left corner has coordinate errors below $20/600$, so rounding to the nearest half integer suffices.

An eventual $R$ orbit would converge on the stable line through $(1/3,0)$, impossible as in Part XVI. There must be infinitely many visits to $Z$, since otherwise the eventual translation is zero. Put $s=\sqrt3$, $V=7+4s$ and define
```math
d_0=(2/s-1,0),\qquad d_{\pm n}=(2/s)V^{-n}(1,\mp s)\quad(n\gt 0).
```
Then $`Ld_n-d_{n+1}`$ equals $(1,2)$ at $n=-1,0$ and vanishes elsewhere. Sum $d_{i-m}$ over the times $m$ of all visits to $Z$ on the surviving tail. This sum converges absolutely and has exactly the translations of the actual lifts for all sufficiently large $i$. Their difference follows the homogeneous linear map and is bounded, hence is $O(V^{-i})$ on its stable line. All summands have positive first coordinate, so at a visit to $Z$ the first coordinate $x$ is at least $2/s-1-O(V^{-i})$. On these cells both $9x\pm3y$ lie strictly between 1 and 2. Thus the larger phase is at least $9(2/s-1)-1-O(V^{-i})$. This proves the limsup part of (4). The preceding center $`m<i`$ contributes $(2/\sqrt3)V^{m-i}$ to $x$, outweighing the stable error since $m\to\infty$. This gives the strict assertion. The algebraic separation in (2) then permits a polynomially vanishing perturbation of $t_\dagger$.

A nonperiodic orbit with infinitely many visits to $Z$ attains the limsup bound in (4). Sum the same translates with centers at $m=12n^2$, $n=1,2,\ldots$. As the gaps tend to infinity the limsups are the maxima for one isolated translate. Direct substitution at $0,\pm1,\pm2$ and geometric decay thereafter give $`L_A<.15`$ and $`L_{C_3}=6\sqrt3-10`$. The orbit is nonperiodic since it approaches zero on the long gaps and has nonzero returns. This example makes no assertion about the specified initial point in Part XVI. For arbitrary initial points even the lower bound need not hold. A small positive multiple of the stable vector $(1,-\sqrt3)$ gives a nonperiodic orbit whose four phases eventually tend to zero from above.

Finally, if $L_A\ge230/600$, the interval $I_A$ is exact and the pair $`B_5,C_3`$ gives at least one further exact interval. Otherwise the four pairs with $A$ give $`I_B,I_D`$ and make $E,G$ available throughout $I_C$. Formula (4) proves the remaining assertion on $t_\dagger$. This completes the simultaneous statement.

### Intervals with a single polynomial

One can also localize the unknown cuts. **On each line below a single choice holds for the entire displayed interval**, with the endpoint convention of (1). The intervals have been rounded inwards.
```math
\begin{array}{c|l}
 0\le t\le .019 & A\ \text{or}\ A'\\
 .070\le t\le .208 & A\ \text{or}\ A'\\
 .308\le t\le .387 & A\ \text{or}\ B_5\\
 .496\le t\le 1/\sqrt3 & C_3\ \text{or}\ E\\
 1/\sqrt3\lt t\le t_2 & C_3\ \text{or}\ G\ \text{or}\ E
\end{array}
```
In the first three lines once $A$ ceases to hold it cannot return. The last two lines select $C_3$ together or neither does.

**A gap by hand.** Put $\rho=2-\sqrt3$. For $C_3$ the two signs interleave as $(9-3\sqrt3)(2+\sqrt3)^i$. We claim
```math
L_{C_3}\notin (2/5,\,5/(2\sqrt3)-1).
```
If the limsup is below the right endpoint, the phases eventually lie in $(0,1/2)$ and $`d_i=4w_i-w_{i-1}-w_{i+1}`$ is binary. Extend these digits backwards by zeros. Then
```math
w_i=\frac1{2\sqrt3}\sum_{j\in\mathbb Z}d_j\rho^{|i-j|}+O(\rho^i),
```
since the sum solves the recurrence and the remaining bounded solution is geometric. Three consecutive ones would contribute at least $(1+2\rho)/(2\sqrt3)=5/(2\sqrt3)-1$ at their center. Thus eventually there is no such triple, and we may again discard a finite prefix. A zero center has $`w_i<1/4`$. At a one center there is at most one neighboring one, which forces the next digit on that side to be zero. Group the remaining digits on each side into successive triples, each with at most its two nearest places occupied for an upper bound. This gives
```math
L_{C_3}\le\frac{1+\rho+\rho^2(1+\rho)^2/(1-\rho^3)}{2\sqrt3}=\frac25 .
```
With both neighbors zero the numerator bound is even smaller, $1+2\rho^2(1+\rho)/(1-\rho^3)$.

**An entire gain range at once.** If $I_C$ is not exact, one of the following two formulas holds on the entire interval $0\le t\le t_1$.
```math
J=\min(A,B_5),\qquad\text{or}\qquad J=\min(A',B_5).
```
In the second case $I_D$ is exact as well. To prove this, suppose $`L_{C_3}<5/(2\sqrt3)-1`$, since otherwise $I_C$ is exact. The digit proof gives $w_i\le2/5+O(\rho^i)$, so algebraic separation at $2/5$ gives $`w_i<2/5`$ eventually. The pair $`B_5,C_3`$ makes $B_5$ available throughout the first range. If $L_A\ge230/600$ this gives the first formula.

Otherwise the 56-cell proof applies without change, giving the sharper implication
```math
L_{C_3}\lt 5/(2\sqrt3)-1,\quad L_A\lt 230/600
 \quad\Longrightarrow\quad L_A\le 2/9\lt \alpha(0).
```
Indeed the visits to $Z$ have separation at least three. In the sum of translated $d$'s, both forms $(7,\pm3)$ receive positive contributions, decaying geometrically on each side of a center. At a center or one step to either side, the maximum for each raw form is therefore bounded by filling both tails at spacing three. At the center subtract 1 from each raw form. One step after a center subtract 1 from the minus form only, and one step before subtract 1 from the plus form only. The isolated center already justifies these subtractions. Summing the two geometric tails gives bounds $4/45,4/45$ at the center and $2/9,1/45$ one step after it, reversed one step before it. At distances at least two from every center both forms are at most $`14(2/\sqrt3)V^{-2}/(1-V^{-3})<.084`$ on the sum. The stable error tends to zero. For the last estimate no wrap to 1 is possible on the actual orbit since both phases are eventually below $230/600$. This proves the implication. Thus $A$ is unavailable for every positive $t$ and $A'$ is available by the norm-22 bound. The pair $A,D_5$ gives the last assertion.

**Further gaps by integer cells.** The [short certificate](gaps.py) proves the exclusions
```math
\begin{array}{c|c|c|r}
 U&\text{excluded open interval for }L_U&\text{last grid size}&\text{last cell count}\\\hline
 A&(4296/19200,139/600)&19200&384\\
 A&(4785/19200,179/600)&19200&1028\\
 A&(12810/38400,217/600)&38400&10248\\
 G&(2018/4800,258/600)&4800&25264
\end{array}
```
Suppose the limsup is strictly below the right endpoint $H/600$. Start the Part XVI cell test at this endpoint with just the indicated seed and both signs. After each pruning double the resolution and test only the four children of each survivor. Every sufficiently late orbit point survives each finite stage, by induction. At final resolution $N$ let $x$ be the left endpoint modulo $N$ of a scaled form on a surviving cell. If $`x+a+b<N`$, its phase is below $(x+a+b)/N$. Otherwise only the wrapped part can lie below $H/600$, giving the bound $(x+a+b-N)/N$. The largest bound over both signs and all surviving cells is the left endpoint in the table. This proves each exclusion.

The three $A$ gaps contain the images under $\alpha$ of the first three displayed parameter intervals. The hand gap contains the image of $`[.496,t_2]`$, and the $G$ gap contains that of $`[1/\sqrt3,t_2]`$. The assertion follows from (1).
