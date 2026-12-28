# Gaps between attainable counts and the effect of a curved cutoff

Let $g(M)$ be the minimum sum of the entries of a nonnegative vector with sum of floored pairwise products at least $M$. Write $N(M)$ for the number of vectors attaining the minimum sum and giving **exactly** $M$, up to permutation and insertion or deletion of zeros. We allow every finite dimension. Put
```math
 \mathcal A=\{N(M):M\ge1\}\cap\mathbb Z_{>0},\qquad
 D(Y)=\#(\mathcal A\cap[1,Y]).
```
Throughout, $Y$ bounds a **count**. We place no upper bound on the target $M$.

How long a run of missing counts can one find between $Y$ and $2Y$? Let $G(Y)$ be the largest number of consecutive integers in that interval outside $\mathcal A$. We prove
```math
 \boxed{\displaystyle
 \frac{Y}{(\log Y)^4\log\log Y}\ll G(Y)\ll\frac{Y}{(\log Y)^4}.}
 \tag{1}
```
The lower bound comes from grouping many attainable counts into short intervals. For the upper bound we approximate a prescribed count in two steps, using a triangular partition number and then a correction from a suitable integer plateau.

Section 3 gives the joint distribution of the two neighboring gaps when we choose an attainable count uniformly up to $Y$. The two gaps have the same limiting exponent relative to the chosen count. That exponent has a continuous distribution on $[0,1]$.

Sections 4 and 5 return to $D(Y)$. Requiring both summands of a count to be at most $Y$ leaves a small region where their sum exceeds $Y$. Its contribution has order $(\log Y)^4$, with an explicit factor $\zeta(2)$ from a two-dimensional integral.

## 1. The two summands and the available plateaus

Use the constants and scale of the [asymptotics of attainable counts](sparsity-of-attainable-counts.md),
```math
 A=\frac{\sqrt\pi}{2}\zeta(3/2),\qquad C=3(A/2)^{2/3},\qquad
 z=\log Y,\qquad T=(z/C)^3 .
```
For an integer minimum sum $k\ge12$, put
```math
 h=\binom k2-M,\qquad L=2h-k,\qquad
 D_k=\max_{g(M)=k}\left(\binom k2-M\right).
```
The possible deficits are all the integers from 0 to $D_k$. The [partition formula in Section 1 of the proof for counts occurring twice](counts-that-occur-twice.md) gives
```math
 N(M)=P(h)+Q(L).
 \tag{2}
```
Here $P(h)$ counts unordered partitions into $1,3,6,10,\ldots$. The correction $Q(L)$ counts half-integral solutions with a nonintegral entry, less the number of partitions into parts $j(j-2)$, $j\ge3$, of total size strictly less than $L$. It is positive for $L\ge-1$ and vanishes for $L\lt-1$. Every $P(h)$ is itself attainable.

We call a pair $(h,L)$ **admissible** if $k=2h-L\ge12$ and $0\le h\le D_k$. We will mainly use $L\ge0$. By the [inverse counting theorem](../../02-counts-and-inverse-questions/why-54-never-occurs.md) and [Part I, Sections 1 and 2 of the sparsity estimate](sparsity-of-attainable-counts.md#part-one-basic-estimates-and-two-sampling-schemes), all other sources together supply only $O(T)$ distinct positive counts up to $2Y$. Indeed, the 24 stable columns and the extra counts on the lattice with denominator $\sqrt2$ each have only $O(T)$ possible indices. The row $L=-1$ has only $O(T)$ choices of $h$, and the remaining exceptional counts form a bounded set.

Write $Z_1(2h)=P(h)$ and $Z_4(4L)=Q(L)$, with respective steps $\sigma_1=2$ and $\sigma_4=4$ in the argument $W$. For $d=1,4$ the [smooth expansion](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) and the [exponentially small relative effect of the correction](counts-that-occur-twice.md) give
```math
 \begin{aligned}
 \log Z_d(W)&=CW^{1/3}+O(W^{2/9}),\\[0pt]
 \log Z_d(W+\sigma_d)-\log Z_d(W)&\sim (C\sigma_d/3)W^{-2/3}.
 \end{aligned} \tag{3}
```
In particular, both sequences are eventually strictly increasing. For any fixed $B>0$, terms in $[YT^{-B},2Y]$ have $W\sim T$ uniformly. The number of indices with terms in any subinterval $[u,v]$ of this range is
```math
 O\big(1+T^{2/3}\log(v/u)\big).
 \tag{4}
```

For the minimum-sum condition let
```math
 \begin{aligned}
 E&=\{2,3,5,6,7\},\qquad c=\sqrt2-\tfrac12,\qquad
 \alpha_e=(\sqrt e-1)/2,\\[0pt]
 V(k)&=\min_{e\in E}\big(\alpha_e+\{k\sqrt e\}/\sqrt e\big),\\[0pt]
 R(x)&=\prod_{e\in E}[1-\sqrt e(x-\alpha_e)]_0^1 .
 \end{aligned}
```
Braces mean fractional part and brackets mean clipping to $[0,1]$. The [plateau width and box estimates](../../../01-bounds/frequencies-and-counting-errors.md) give
```math
 \frac{D_k}{k}=V(k)+O(1/k)\le c+O(1/k),\qquad
 \#\{2\le k\le K:D_k/k>x\}=K R(x)+O_\epsilon(K^\epsilon)
 \tag{5}
```
uniformly in $x$. For each fixed $x_0\lt c$, the integers with $V(k)>x_0$ have **bounded gaps even on either parity class**. Indeed the condition defines a box of volume $R(x_0)>0$. On a progression of step 1 or 2 the box estimate gives $nR(x_0)+O_\epsilon(n^\epsilon)$ hits in $n$ successive positions, uniformly in the starting point. Multiplication of the step vector by 2 preserves rational linear independence of its coordinates together with 1.

## 2. The longest run between $Y$ and $2Y$

**Upper bound.** We approximate each real $y\in[Y,2Y]$ from below by an attainable count. Take the largest $h$ with $P(h)\le y$. By (3), $2h\sim T$ and
```math
 B=y-P(h)\ll YT^{-2/3}.
```
If $B\le\delta=YT^{-4/3}$, the count $P(h)$ suffices. Otherwise take the largest $L$ with $Q(L)\le B$. Again by (3),
```math
 4L\sim T,\qquad k=2h-L\sim3T/4,\qquad h/k\longrightarrow2/3.
```
Both inversions use eventual increase and the fact that successive ratios tend to 1. All the estimates are uniform in $y$.

Fix $2/3\lt x_0\lt c$. By (5) and the bounded gaps just proved, some $0\le j\le J$ with $J$ fixed has $V(k+j)>x_0$. For large $Y$ this gives $h\le D_{k+j}$, so $(h,L-j)$ is admissible. Hence
```math
 0\le y-\big(P(h)+Q(L-j)\big)
 \le Q(L+1)-Q(L-j)\ll B T^{-2/3}\ll\delta .
```
Applying this to the last integer of a missing run proves the upper bound in (1).

**Lower bound.** For a sum (2) in $[Y,2Y]$ the larger summand lies in $[Y/2,2Y]$. By (4) there are $O(T^{2/3})$ possibilities for that summand. If the smaller summand is at most $\delta$, the sum belongs to one of $O(T^{2/3})$ intervals of length $\delta$. These intervals together cover only $O(YT^{-2/3})=o(Y)$ integers.

Otherwise the smaller summand lies in $[\delta,2Y]$ and has $O(T^{2/3}\log T)$ possible indices by (4). This leaves at most $O(T^{4/3}\log T)$ individual counts, including the other $O(T)$ counts from Section 1. Removing the intervals and the individual counts leaves $\gg Y$ integers in at most $O(T^{4/3}\log T)$ runs. At least one run has length $\gg Y/(T^{4/3}\log T)$, proving (1).

## 3. The two gaps at a uniformly chosen attainable count

For $r\in\mathcal A$ with $r>1$ let $g_-(r)$ and $g_+(r)$ be the distances to its predecessor and successor in $\mathcal A$. We use the full set for both neighbors, even when the successor exceeds $Y$. Put
```math
 \begin{aligned}
 p(x)&=2x,\qquad q(x)=4(2x-1),\qquad
 b(x)=\frac1{\max(p(x),q(x))},\\[0pt]
 \mathcal J(v)&=\int_{1/2}^{c} R(x)
       \min\left(\frac1{p(x)},\frac v{q(x)}\right)^2\,dx
       \qquad(v>0).
 \end{aligned} \tag{6}
```
At $x=1/2$ take $v/q(x)=+\infty$. Thus $\mathcal J(1)=\int_{1/2}^c R(x)b(x)^2\,dx$.

**Joint limit law.** Choose $r$ uniformly in $\mathcal A\cap[2,Y]$. Let $X_0$ have density $R(x)b(x)^2/\mathcal J(1)$ on $[1/2,c]$. Independently let $U$ have distribution function $u^6$ on $[0,1]$. Define
```math
 \Lambda=\left(\frac{\min(p(X_0),q(X_0))}
                       {\max(p(X_0),q(X_0))}\right)^{1/3}.
```
Then
```math
 \boxed{\displaystyle
 \left(\frac{\log r}{\log Y},
       \frac{\log g_-(r)}{\log r},
       \frac{\log g_+(r)}{\log r}\right)
 \ \xrightarrow{\ \mathrm d\ }\ (U,\Lambda,\Lambda).}
 \tag{7}
```
The function defining $\Lambda$ is strictly increasing from 0 to 1 on $[1/2,2/3]$ and strictly decreasing on $[2/3,c]$. In particular the limiting law of either gap exponent has no atoms.

**Separating the larger summands.** We give the details because equality of counts alone would give insufficient information about their neighbors. Work up to $2Y$. By (3) we may restrict both indices to at most $C_0T$ for a fixed large $C_0$. Discard pairs with either index below a fixed constant so that both sequences increase strictly. Also discard pairs with
```math
 |\log P(h)-\log Q(L)|\le6\log T .
```
By the lower bound on the logarithmic steps in (3), these two exclusions cost $O(T+T^{5/3}\log T)$ pairs.

Choose $\gamma>0$ small enough that $\gamma T^{-3}\le H^{-3}$ whenever $H\le C_0 T$. By [Part I, Section 3 of the spacing argument](sparsity-of-attainable-counts.md#part-one-basic-estimates-and-two-sampling-schemes), there are $O(H^{8/9})$ pairs with $H\le h\lt2H$ and $`|\log P(h)-\log Q(L)|\le H^{-3}`$. Sum over dyadic $H$ and discard every pair containing **either index** of a comparison within $\gamma T^{-3}$. This costs $O(T^{17/9})=o(T^2)$ pairs.

In every remaining sum the smaller summand is at most $T^{-6}$ times the larger. Two different larger summands have logarithms separated by at least $\gamma T^{-3}$, by the last exclusion across columns and (3) within a column. Consequently sums with different larger summands have logarithms separated by at least $\gamma T^{-3}/2$. Sums with the same larger summand are distinct by strict increase in the other index.

Mark the values of all discarded sums, the other counts from Section 1 and the immediate neighbors of all these values in the ordered list up to $2Y$. This marks only $o(T^2)$ values. For all large $Y$ the successor of every $r\le Y$ lies at most at $2Y$, since consecutive $P(h)$ have ratio tending to 1. Thus each unmarked $r\in[2,Y]$ and both its neighbors have representations among the remaining sums.

**Distribution of the parameters.** Set $x=h/k$ and $s=k/(Tb(x))$. Up to $o(T^2)$ pairs the conditions $L\ge0$, $P(h)+Q(L)\le Y$ on admissible pairs amount to
```math
 1/2\le x\le c,\qquad 0\lt k\le T b(x),\qquad h\le D_k .
```
Indeed $2h=kp(x)$ and $4L=kq(x)$. By (3), changing the cutoff to $2h,4L\le T$ affects only strips of width $O(T^{8/9})$ at these two boundaries. The bound on $D_k/k$ in (5) costs $O(1)$ points per $k$ above $c$.

For an interval $I\subset[1/2,c]$ and $0\lt t\le1$, the number of pairs in this last region with $x\in I$ and $s\le t$ is
```math
 \int_I \sum_{12\le k\le tTb(x)} k\,\mathbf1_{D_k/k>x}\,dx+O(T)
 =\frac{t^2T^2}{2}\int_I R(x)b(x)^2\,dx+O_\epsilon(T^{1+\epsilon}).
```
For fixed $k$ the allowed $x$ form an interval, giving the first equality up to rounding. The second follows by partial summation in (5). In particular $D(Y)\sim T^2\mathcal J(1)/2$, since the discarded pairs, other counts and marked values have negligible total size. The limiting joint density of $(x,s)$ is therefore
```math
 \frac{R(x)b(x)^2}{\mathcal J(1)}\,2s,\qquad
 1/2\lt x\lt c,\quad 0\lt s\lt1 .
 \tag{8}
```

**Locating the neighbors.** Temporarily restrict $s$ to $s\ge\eta$ and $x$ to distance at least $\eta$ from $1/2,2/3,c$, for fixed small $\eta>0$. Write $A_0$ and $B_0$ for the larger and smaller summands of an unmarked $r$. Their indices are both of order $T$. By (3) the larger summand is $P(h)$ when $x\lt2/3$ and $Q(L)$ when $x>2/3$.

Keep the larger summand fixed. If we change the index of the smaller one by $j$, the new minimum-sum candidate is $k-j$ in the first case and $k+2j$ in the second. In both directions we can find a nonzero $j$ of bounded magnitude, depending only on $\eta$, such that the new candidate $k'$ has $V(k')>c-\eta/2$. This follows from the progression estimate in Section 1. The new deficit ratio is $x+O_\eta(1/T)$, so (5) guarantees admissibility. By (3) these two candidates give
```math
 g_\pm(r)\ll_\eta B_0 T^{-2/3}.
```
Since $B_0\le A_0T^{-6}$, the separation of logarithms proved above forces both actual neighbors to have the same larger summand $A_0$. A change of at least one step in the smaller summand gives the matching lower bound $g_\pm(r)\gg_\eta B_0 T^{-2/3}$.

Now (3) gives, uniformly on the restricted region,
```math
 \frac{\log r}{\log Y}=s^{1/3}+o(1),\qquad
 \frac{\log g_\pm(r)}{\log r}
 =\frac{\log B_0}{\log A_0}+o(1)
 =\left(\frac{\min(p(x),q(x))}{\max(p(x),q(x))}\right)^{1/3}+o(1).
```
By (8) the excluded proportion tends to zero as $\eta\downarrow0$. The two factors in (8) are independent and $s^{1/3}$ has distribution function $u^6$. This proves (7).

## 4. The loss from adding the two summands

For admissible pairs with $L\ge0$, write $B(Y)$ for the number satisfying $P(h)\le Y$ and $Q(L)\le Y$. Let $\mathcal L(Y)$ count those among them for which $P(h)+Q(L)>Y$. These are counts of **pairs**, with no identification of equal values.

Take $\phi_d(W)$ for $d=1,4$ to be the explicit finite part of the [logarithmic expansion to arbitrary order](../04-asymptotics-and-sampling/lattice-counts-and-record-fluctuations.md#part-two-expansions-of-lattice-counts-to-arbitrary-order) through the term in $W^{-8/9}$. Thus, with the same exponentially small correction as in (3),
```math
 \begin{aligned}
 \log Z_d(W)&=\phi_d(W)+O(W^{-1}),\\[0pt]
 \phi_d'(W)&\sim (C/3)W^{-2/3},\qquad
 \phi_d''(W)=O(W^{-5/3}).
 \end{aligned} \tag{9}
```
Only the explicit finite expression is differentiated. Extend each $\phi_d$ to $W\ge0$ by its tangent line below a fixed sufficiently large argument so that the derivative is everywhere positive. With $F_d=\phi_d^{-1}$ put
```math
 V_d=F_d(z),\qquad v=V_4/V_1,\qquad x_v=\frac2{4-v}.
```
Here $V_1,V_4\sim T$ are smooth cutoffs. The point $x_v$ tends to $2/3$ and satisfies $q(x_v)/p(x_v)=v$.

**Cutoff theorem.** With $\mathcal J$ from (6),
```math
 \begin{aligned}
 B(Y)&=\tfrac12 V_1^2\mathcal J(v)+O_\epsilon(T^{1+\epsilon}),\\[0pt]
 \mathcal L(Y)&=\frac{\zeta(2)}8 R(x_v)F_1'(z)F_4'(z)+O(T).
 \end{aligned} \tag{10}
```
In particular the leading term of the loss is
```math
 \mathcal L(Y)\sim\frac{3\pi^2}{16 C^2} R(2/3)\,T^{4/3}.
```
The [bound for repeated values](almost-all-finite-repetitions.md) allows removal of $O(T)$ admissible pairs with indices $O(T)$ so that the remaining counts are distinct. All other sources supply $O(T)$ values by Section 1. Hence $D(Y)=B(Y)-\mathcal L(Y)+O(T)$ and
```math
 \boxed{\displaystyle
 D(Y)=\tfrac12 V_1^2\mathcal J(v)
       -\frac{\zeta(2)}8 R(x_v)F_1'(z)F_4'(z)
       +O_\epsilon(T^{1+\epsilon}).}
 \tag{11}
```
**Lower-order terms.** The second line of (10) also determines the corrections of orders $T^{11/9}$, $T^{10/9}$ and $T\log T$ to the loss. For example, put $s=T^{-1/9}$ and use $a_d,b_d,m_d$ from [Part II, Section 1 of the cutoff expansion](sparsity-of-attainable-counts.md#part-two-exact-cutoffs-and-asymptotics-for-distinct-counts). Then
```math
 \begin{aligned}
 V_d/T&=1+a_ds+b_ds^2+m_ds^3\log T+O(s^3),\\[0pt]
 \frac{C F_d'(z)}{3T^{2/3}}
 &=1+\tfrac89a_ds+\tfrac79b_ds^2+\tfrac23 m_ds^3\log T+O(s^3).
 \end{aligned}
```
Indeed after setting $V_d=Ty$ the equation $\phi_d(Ty)/(CT^{1/3})=1$ is analytic in $y,s,s^3\log T$ near $(1,0,0)$, with derivative $1/3$ in $y$ there. Thus one can differentiate the convergent local expansion of its solution and use $dT/dz=3T^{2/3}/C$. This step concerns only the inverse of the explicit function in (9).

Since $a_1=b_1=0$ and $R$ is polynomial near $2/3$, the first two terms are
```math
 \mathcal L(Y)=\frac{3\pi^2}{16 C^2}T^{4/3}
 \left(R(2/3)+\frac{a_4}{9}\big(8R(2/3)+2R'(2/3)\big)s+O(s^2)\right).
```
For (11) one can likewise expand the first term at $v=1$ by splitting (6) at $x_v$. Section 5 proves (10) independently of any estimate on coincidences.

## 5. Integrating near the intersection of the two cutoff lines

**Replacing the discrete tests.** Write $w=2h$ and $r=4L$. Replace $P,Q$ in the two cutoff tests by $e^{\phi_1(w)},e^{\phi_4(r)}$. All indices under consideration, including those passing just the smooth tests, have $k,w,r=O(T)$. For $W\le\delta T$ with sufficiently small fixed $\delta>0$, both the discrete and smooth terms are at most $Y^{1/2}$ for large $Y$. For larger $W$ their relative difference is $O(T^{-1})$ by (9). Thus either test can change only when the logarithm of the corresponding smooth maximum or sum is within $O(T^{-1})$ of $z$.

For fixed $k$, the arguments $w=2h$ and $r=8h-4k$ both increase with $h$. The logarithm of the smooth sum has derivative at least a constant times $T^{-2/3}$, by the weighted average of the logarithmic derivatives. The same lower bound holds on both pieces of the logarithm of the smooth maximum. Thus at most $O(1)$ integer values of $h$ per $k$ change either test. Replacing the resulting intervals of $h$ by their lengths and clipping $h/k$ at $c$ cost another $O(1)$ per $k$ by (5). The combined error is $O(T)$.

For fixed $x=h/k\in[1/2,c]$ define $K_B(x)$ and $K_S(x)$ by
```math
 \begin{aligned}
 K_B(x)&=\min\big(V_1/p(x),V_4/q(x)\big),\\[0pt]
 e^{\phi_1(p(x)K_S(x))}+e^{\phi_4(q(x)K_S(x))}&=Y .
 \end{aligned}
```
The second equation has a unique positive solution for large $Y$, and $K_S\le K_B$ with both comparable to $T$ uniformly. For the lower bound one may take $k$ a sufficiently small fixed multiple of $T$. Put
```math
 S_x(K)=\sum_{12\le k\le K}k\,\mathbf1_{D_k/k>x}
       =\tfrac12 R(x)K^2+O_\epsilon(T^{1+\epsilon})
       \qquad(K\asymp T),
 \tag{12}
```
by partial summation in (5). The change of variable $h=kx$ gives
```math
 \begin{aligned}
 B(Y)&=\int_{1/2}^{c} S_x(K_B(x))\,dx+O(T),\\[0pt]
 \mathcal L(Y)&=\int_{1/2}^{c}
       \big(S_x(K_B(x))-S_x(K_S(x))\big)\,dx+O(T).
 \end{aligned} \tag{13}
```
The first line of (10) follows immediately from (12).

**Localizing the error in the plateau estimate.** To retain an $O(T)$ error in the second line we use (12) only for
```math
 |x-x_v|\le B_1 T^{-1/3}\log T
```
with $B_1$ a sufficiently large fixed constant. The integrated error there is $O_\epsilon(T^{2/3+\epsilon}\log T)=O(T)$ on taking $\epsilon\lt1/3$.

Outside this interval, at $k=K_B(x)$ one argument has reached its cutoff $V_d$ and the other falls short of its own cutoff by $`\gg T|x-x_v|`$. Indeed $q(x)/p(x)=4-2/x$ has derivative bounded above and below by positive constants on $[1/2,c]$. Below the switch the shortfall is $V_1(v-q/p)$, and above the switch it is $V_1(1-vp/q)$. By (9) and the extension of $\phi_d$, its derivative is $\gg T^{-2/3}$ for all $0\le W\le 2T$. Thus the smaller exponential is at most $YT^{-4}$ for $B_1$ large enough.

The argument that reached its cutoff has coefficient $p(x)$ or $q(x)$ bounded below, since $V_d\asymp K_B(x)\asymp T$. Decreasing $k$ by a sufficiently large constant times $T^{2/3-4}$ brings the sum below $Y$. Consequently $K_B-K_S\ll T^{2/3-4}$ outside the stated interval. The sum in the difference in (13) there has at most one term of size $O(T)$, and the difference of the two main terms in (12) is $O(T(K_B-K_S))$. Both integrate to $O(T)$. We have proved
```math
 \mathcal L(Y)=\tfrac12\int_{1/2}^{c}
         R(x)(K_B(x)^2-K_S(x)^2)\,dx+O(T).
 \tag{14}
```

**The integral at the corner.** The integral with its factor $1/2$ in (14) is the integral of $R(h/k)\,dh\,dk$ over $K_S(x)\lt k\le K_B(x)$ and $1/2\le x\le c$. In the variables $w,r$,
```math
 h=w/2,\qquad k=w-r/4,\qquad
 x=\frac{w}{2(w-r/4)},\qquad dh\,dk=\tfrac18\,dw\,dr .
```
The rectangle is $0\le w\le V_1$, $0\le r\le V_4$ subject to the restriction on $x$. Introduce the logarithmic distances from the two upper edges,
```math
 u=z-\phi_1(w),\qquad t=z-\phi_4(r).
```
The excess over the sum cutoff occurs for
```math
 (u,t)\in\Omega=\{u,t\ge0:e^{-u}+e^{-t}>1\}.
```
If $u>4\log T$ then $t\le 2T^{-4}$, so $r$ is within $O(T^{2/3-4})$ of $V_4$. This part has area $O(T^{1+2/3-4})$ in the original rectangle. The same holds with $u,t$ exchanged.

For $0\le u,t\le4\log T$ both arguments are asymptotic to $T$, so $x$ is in the interior of $[1/2,c]$. The entire corresponding part of $\Omega$ is present. By inverse differentiation in (9),
```math
 F_d'(z)\sim (3/C)T^{2/3},\qquad
 F_d''(z-a)=O(T^{1/3})\quad(0\le a\le4\log T).
```
Hence $x=x_v+O((u+t)T^{-1/3})$. Since $R$ is Lipschitz, the transformed integrand before multiplication by $1/8$ satisfies
```math
 R(x)F_1'(z-u)F_4'(z-t)
 =R(x_v)F_1'(z)F_4'(z)+O\big(T(u+t)\big).
```
Finally,
```math
 \iint_\Omega du\,dt
 =\int_0^\infty-\log(1-e^{-u})\,du
 =\sum_{n\ge1}n^{-2}=\zeta(2),\qquad
 \iint_\Omega (u+t)\,du\,dt=2\zeta(3).
```
Both formulas follow by integrating the nonnegative power series for the logarithm. Extending the constant integrand to all of $\Omega$ adds $O(T^{4/3}T^{-4})$ from the two tails. The finite first moment gives an integrated error $O(T)$, proving (10).
