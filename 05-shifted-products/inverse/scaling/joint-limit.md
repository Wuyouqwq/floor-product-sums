# The joint limit and the transition just before a lattice point

Use the normalized budget $S=k+u$, $`0\le u<1`$, and write
```math
f_c(v)=\lfloor(1-c)v+c\rfloor,\qquad
a_j=(j-c)/(1-c),\qquad C(k)=k(k-1)/2.
```
Let $\widehat F_c(S)$ maximize $`\sum_{i<j} f_c(y_i y_j)`$ over finite nonnegative vectors of sum at most $S$. We allow $c=0$ throughout. Write
```math
\mathcal D=\{2,3,5,6,7\},\quad
H_d(p)=\frac{p(p-d)+j(d-j)}{2d},\qquad j=p\bmod d .
```

## 1. A uniform formula

For $d\in\mathcal D$ put
```math
r_d=\sqrt{a_d},\qquad X_d=\frac{dS}{r_d},\qquad
p_d=\lfloor X_d\rfloor,\qquad
z_d=\frac{p_d+1-X_d}{c\sqrt k}.
```
Take $z_d=+\infty$ when $c=0$ and omit terms with an infinite penalty.

**Theorem 1.** Uniformly over $`0\le c<1`$ and $`0\le u<1`$ as $k\to\infty$,
```math
\boxed{\displaystyle
\widehat F_c(k+u)=
\max\left\{ C(k),\;
 \max_{d\in\mathcal D} H_d(p_d),\;
 \max_{d\in\mathcal D}\left[
 H_d(p_d+1)-\frac{kd}{2(d-1)^2} z_d^2
 \right]\right\}+o(k).}
\tag{1}
```
Thus a lattice point can affect the answer **before** the usual budget for reaching it. The width in $X_d$ is of order $c\sqrt k$. The improvement over the preceding lattice value, divided by $k$, is
```math
\left(\frac1{\sqrt d}-\frac{d z_d^2}{2(d-1)^2}\right)_++o(1)
```
when $ck$ stays bounded, subject to competition from the other rows. Section 4 gives an exact integer refinement when this improvement determines the maximum with a positive linear margin.

### Constructions

For the ordinary term write $p_d=dm+j$, $`0\le j<d`$. Take $m$ copies of $r_d$ and $j$ copies of $1/r_d$. Their total cost in units of $r_d/d$ is $`dm+jd/a_d\le p_d`$. The scores of the three types of pairs are $d,1,0$.

Fix $d$ and abbreviate $X=X_d$, $P=p_d+1$. For $`c>0`$ let
```math
Y=\frac{(P-X)(d-c)}{c(d-1)},\qquad
N=\min\{n\in\mathbb Z_{\ge0}: n\ge Y,\ n\equiv P\pmod d\}.
\tag{2}
```
If $N\le P$, take $(P-N)/d$ copies of $r_d$ and $N$ copies of $1/r_d$. In the same units the cost is
```math
P-\frac{c(d-1)}{d-c}N\le X.
```
The exact score, with $j=P\bmod d$, is
```math
B_N=H_d(P)-\frac{N(N-d)+j(d-j)}{2d}.
\tag{3}
```
For bounded $ck$ and bounded $z_d$ we have $P\asymp k$ and $N=(d-c)z_d\sqrt k/(d-1)+O(1)$. Equation (3) proves the required lower bound with error $O(\sqrt k)$. Unbounded $z_d$ cannot improve the ordinary term since $`H_d(P)-H_d(P-1)=O(k)`$. The $k$ ones give $C(k)$.

## 2. Proof of the upper bound

First suppose $ck$ stays bounded. We prove the assertion along arbitrary sequences, passing to subsequences as needed. In particular we may assume $ck\to\lambda\ge0$. A violation of the upper bound would persist with a gap of at least $\epsilon k$ along a subsequence for some $`\epsilon>0`$.

Choose a maximizing vector of minimum total sum. This choice exists. Scores are bounded integers and for a fixed positive score one can record the positive integer demands on edges, deleting isolated vertices. At most twice the score many vertices remain. There are finitely many demand graphs and the product inequalities are closed in the compact budget simplex. Write
```math
B=\widehat F_c(S),\quad T=\sum_i y_i,\quad w=S-T,\quad
\ell(v)=v-f_c(v),\quad D=S^2-2B .
```
The same estimates up to the use of tight edges hold for arbitrary maximizing vectors. Since $0\le f_c(v)\le v$ and $B\ge C(k)$,
```math
D=S^2-T^2+\sum_i y_i^2+2\sum_{i\lt j}\ell(y_i y_j)\le 3k+1.
\tag{4}
```
In particular $T=k+O(1)$ and $w=O(1)$. We compare losses by
```math
J=\frac D{2k}-\frac12
=u-\frac{B-C(k)}k+O(k^{-1}).
\tag{5}
```

### The possible limiting main values

Give each point $`y_i>0`$ mass $y_i/T$ to form a probability measure. The mass above $L$ is $O(1/L)$ by (4). The sum of the coordinates below 1 is $O(\sqrt k)$ by retaining their diagonal and mutual losses in (4). Along a subsequence the measures converge weakly to a probability measure supported on $`[1,\infty)`$.

Any two points of the support, including a point paired with itself, have integral product. Otherwise bounded neighborhoods of the two points give $\Omega(k^2)$ distinct pairs whose products have fractional parts bounded away from zero, contradicting $`\ell(v)\ge\{v\}`$ and (4). Hence every support point is a square root of an integer, and all have the form $m\sqrt q$ for one squarefree $q$ and positive integers $m$. Write $\pi_r$ for the mass at a support point $r$.

For each support point $r$ take a group of coordinates in
```math
[\sqrt{a_{r^2}},\,r+\eta].
```
For fixed sufficiently small $`\eta>0`$ this group captures the limiting mass at $r$. Indeed, in a small neighborhood of $r$, two entries both below $\sqrt{a_{r^2}}$ lose at least $1/2$ on their pair. There are $O(\sqrt k)$ such entries. We can take a union $G$ of groups with total mass $1-o(1)$, writing $`y_i=s_i+v_i`$ in $G$ with $s_i$ the group label, so that
```math
0\le v_i=o(1),\quad \max_{i\in G}s_i=o(k),\quad
y_i y_j\lt s_i s_j+1\quad (i,j\in G).
```
For clarity, first use all support points up to a fixed integer $L$ and disjoint neighborhoods of radius less than $1/(4L+4)$. For each $L$ take $k$ large enough that the total mass error for these groups is below $1/L$, and $`k>L^2`$. Let $L$ increase in steps as these bounds become valid.

Set
```math
U=\sum_{i\in G}v_i,\qquad A=U+w,\qquad R=\sum_{i\notin G}y_i=o(k).
```
Since $`s_i s_j`$ is integral, the losses within $G$ are at least
```math
\sum_{i\lt j,\ i,j\in G}(s_i v_j+s_j v_i)
\ \ge\ \left(\sum_{i\in G}s_i-\max_{i\in G}s_i\right)U.
```
The coefficient is $(1+o(1))k$, so $U=O(1)$. For $`c>0`$, the lower endpoints of the groups give
```math
\liminf\frac{A}{ck}\ \ge\,
\sum_r \pi_r\,\frac{1-r^{-2}}2 .
\tag{6}
```
This follows first on each finite list from $(\sqrt{a_{r^2}}-r)/c\to (r^2-1)/(2r)$ and then by increasing the list. In particular (6) also controls $ck\to0$ through positive values.

For a fixed $i\in G$ the total loss against its complement outside $G$ is at least $`\{y_i R\}`$, by integrality of the total score on this row. Also
```math
y_iR\equiv s_i(S-A)+v_iR \pmod1,\qquad
\sum_{i\in G} v_iR=UR=o(k).
```
Combining this with the preceding internal bound and the diagonal in (4) yields
```math
J\ \ge\ \sum_{i\in G}\frac{s_i}{k}
\left(\frac{s_i-1}{2}+A+\frac{\{y_iR\}}{s_i}\right)-o(1).
\tag{7}
```
The weights sum to $1+o(1)$. This estimate keeps track of rounding, even when $u$ approaches 1.

### Integer and mixed limits

For $`s>0`$, $b\le A$ and $v_iR\le s(A-b)$, the row with $s_i=s$ satisfies
```math
A+\frac{\{y_iR\}}s
\ \ge\ b+\frac{\{s(S-b)\}}s .
\tag{8}
```
Indeed $s(S-A)+v_iR\le s(S-b)$, and subtracting the respective floors proves (8). If $A-b\ge\alpha A$ for some fixed $`\alpha>0`$, the exceptional rows of this fixed type number $o(k)$ by $UR\le AR$, also when $A\to0$. If $A=0$ there are no exceptional rows.

If the support is integral, use (8) with $b=0$ for $s=1,2$. The resulting costs are $u$ and $`1/2+\{2u\}/2\ge u`$. For $s\ge3$ the diagonal term alone gives at least 1. Thus $J\ge u-o(1)$, excluding a positive linear gain.

Write $s$ for the smallest support point in the nonintegral case. Again $s\ge3$ is impossible for a positive linear gain. Define
```math
b_d=S(1-\sqrt d/r_d),\qquad
\tau_d(\lambda)=\frac{\sqrt d-1}{2}+\frac{\lambda}{2}(1-1/d).
```
Then $`X_d=\sqrt d(S-b_d)`$, $b_d\to\lambda(1-1/d)/2$, and
```math
u-\frac{H_d(p_d)-C(k)}k
=\frac{\sqrt d-1}2+b_d+\frac{\{X_d\}}{\sqrt d}+O(k^{-1}).
\tag{9}
```
The only remaining nonsquare below 9 outside $\mathcal D$ is 8. If $s=\sqrt8$, (6) and (7) give $J\ge(\sqrt8-1)/2+b_2-o(1)$. This is at least the loss in (9) for $d=2$ up to $o(1)$.

Now $s=\sqrt d$ for $d\in\mathcal D$. If there is another support point, all larger points are at least $2s$, since $d$ is squarefree. For $`c>0`$, (6) gives
```math
\liminf A/(ck)\gt (1-1/d)/2=\lim b_d/(ck).
```
Consequently $A-b_d\ge\alpha A$ for some $`\alpha>0`$ eventually. For $c=0$ this holds directly. Apply (8) with $b=b_d$ to the smallest group. In all larger groups
```math
\frac{s_i-1}2\ \ge\ \frac{s-1}2+\frac1s ,
```
since $s^2\ge2$. Equation (7) now bounds $J$ below by the ordinary loss (9) up to $o(1)$. This excludes every mixed limit from a violation of (1).

### A pure limit gives many exact copies

It remains to consider concentration at a single $s=\sqrt d$, $d\in\mathcal D$. We use minimum total sum here. In logarithmic coordinates the positive edge demands are linear inequalities, and the sum of coordinates in the original scale is a differentiable strictly convex function. Taking all coordinates sufficiently large gives strict feasibility for the demand constraints. The optimality conditions therefore give nonnegative edge weights with sum $y_i$ at each vertex, supported on edges with product exactly $a_j$ for their positive demand $j$.

The group $`[r_d,s+\eta]`$ has all but $o(k)$ of the mass. An entry in this group strictly above $r_d$ has no tight edge to the group, because the product lies strictly between $a_d$ and $a_{d+1}$. Summing edge weights shows that such entries have total mass $o(k)$. Hence there are $m\sim k/s$ exact copies of $r_d$. Call all remaining entries the tail, of total mass $V=o(k)$.

Put
```math
b_i=f_c(r_d y_i),\quad t_i=d y_i/r_d,\quad e_i=t_i-b_i
\quad\text{on the tail},\qquad q=dm+\sum b_i .
```
Every tail entry with $b_i\ge1$ satisfies
```math
e_i\ge\frac{c(b_i-d)}{d-c}.
\tag{10}
```
For $b_i=0$ we have $e_i\ge0$. The main-to-tail losses give $`0\le r_d V-\sum b_i=O(1)`$ by (4). Since $V=o(k)$ and $c=O(1/k)$,
```math
V^2=\frac{(\sum b_i)^2}{d}+o(k).
```
The main and cross scores are $dC(m)+m\sum b_i$. Using $V^2/2$ for the tail score therefore gives
```math
B\le H_d(q)+o(k).
\tag{11}
```
Any lower bound on the losses of distinct tail pairs may also be subtracted on the right of (11). If $q\le p_d$ this suffices.

### The extra lattice point

Suppose $q\ge P=p_d+1$. Then
```math
\sum e_i\le X_d-q\lt 0.
```
In particular $`c>0`$. Negative $e_i$ occur only for $`1\le b_i<d`$, and then $`t_i=b_i+O(c)`$. Let $n_i$ count these entries for $b=i$. Two such entries in classes $i,j$ have loss at least $`\{ij/d\}-O(c)`$. Each diagonal fraction $`\{i^2/d\}`$ is positive because $d$ is squarefree. Thus $n_i=O(\sqrt k)$ by (4), and
```math
0\lt q-X_d\le \frac c{d-c}\sum_{i=1}^{d-1}(d-i)n_i=O(c\sqrt k)=o(1).
```
This forces $q=P$ and bounded $z_d$. We need the elementary inequality
```math
Q=\sum_{1\le i,j\lt d}\{ij/d\} n_i n_j
\ \ge\ \frac1d\left(\sum_{i=1}^{d-1}\frac{d-i}{d-1}n_i\right)^2 .
\tag{12}
```
For prime $d$ every fraction is at least $1/d$. For $d=6$ put $`w_i=(6-i)n_i/5`$. Outside the block $`i,j\in\{2,3,4\}`$ the same comparison works. Within that block the quadratic form is at least
```math
\frac{25}{24}(w_2+w_4)^2+\frac{25}{18}w_3^2
\ \ge\ \frac{25}{42}(w_2+w_3+w_4)^2 .
```
Here the first coefficient uses the three entries for $22,24,44$, and the second uses $33$. This is stronger than required. In all cases equality for nonzero vectors in (12) requires support on $i=1$.

Subtract at least $Q/2-O(\sqrt k+ck)$ for distinct negative tail pairs in (11). By (10) and (12),
```math
B\le H_d(P)-\frac1{2d}
\left(\frac{(d-c)(P-X_d)}{c(d-1)}\right)^2+o(k).
```
This is exactly the remaining term in (1) at the required precision.

### Removing the restriction on $ck$

At $c=12/k$ the ordinary and extra terms are below $C(k)$ for large $k$, by (9) and $`H_d(p_d+1)-H_d(p_d)=k/\sqrt d+O(1)`$. For $c\ge12/k$ the objective at fixed $S$ cannot increase, and even the unpenalized $`H_d(p_d+1)`$ cannot increase. The lower bound of $k$ ones completes the proof of uniformity.

## 3. Which main values can win?

Suppose $`kc_k\to\lambda<\infty`$ and $`u_k\to u\in[0,1]`$ with $`u_k<1`$. In the following formulas $S=k+u_k$. If all $z_d\to\infty$, then
```math
\frac{\widehat F_{c_k}(S)-C(k)}k
=\left(u-\min_{d\in\mathcal D}
\left[\tau_d(\lambda)+\frac{\{X_d\}}{\sqrt d}\right]\right)_++o(1).
\tag{13}
```
In particular this holds away from the rounding boundaries. On a sequence with
$`\limsup\{X_d\}<1`$ for every $d$, a unique winning row $d$ separated from all other rows and the baseline by a positive linear margin forces **every** maximizer to concentrate in mass at $\sqrt d$. Every minimum-sum maximizer then has $(1+o(1))k/\sqrt d$ exact copies of $r_d$.

To verify the statement for all maximizers, use (7) again. The mixed case gives a strict excess over (9) because each larger group pays at least $1/\sqrt d$ above the smallest diagonal, and $`\limsup\{X_d\}<1`$. The same strict comparison excludes $\sqrt8$ using $d=2$. In a pure group with label $s=\sqrt d$, (6) gives $A\ge b_d-o(1)$. For all but $o(k)$ rows we have $v_iR=o(1)$, so the floor of $s(S-A)+v_iR$ cannot exceed that of $X_d$. Applying the argument of (8) proves the ordinary bound (9) for that group. Thus only the winning row is possible. The exact-copy conclusion follows from the tight-edge argument above.

### A distribution on the integer budgets

Under uniform sampling of $1\le k\le K$, the left side of (13) converges in distribution as $K\to\infty$ to
```math
Z=\left(u-\min_{d\in\mathcal D}
 \left[\tau_d(\lambda)+U_d/\sqrt d\right]\right)_+,
```
where the five $U_d$ are independent uniform variables on $`[0,1]`$. Indeed
```math
X_d=k\sqrt d+\sqrt d\left(u-\frac\lambda2(1-1/d)\right)+o(1).
```
The numbers $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are linearly independent over the rationals, as follows by independent sign changes of the prime radicals. Each nonconstant Fourier character therefore has vanishing mean by the geometric sum formula. Equidistribution follows, and the exceptional intervals $`1-\{X_d\}=O(c_k\sqrt k)`$ have density zero. For $x\ge0$ the limiting distribution function is
```math
\Pr(Z\le x)=\prod_{d\in\mathcal D}
\left[1-\sqrt d\,\big(u-x-\tau_d(\lambda)\big)\right]_0^1,
\qquad [v]_0^1=\min(1,\max(0,v)).
```
The atom at zero describes a vanishing **linear** gain. It allows positive bounded gains.

The smallest possible left and right endpoints among the five individual cost intervals are both attained for $d=2$. Thus the full set of subsequential limits is
```math
\left[\big(u-\sqrt2+1/2-\lambda/4\big)_+,\,
\big(u-(\sqrt2-1)/2-\lambda/4\big)_+\right].
```
For the upper endpoint, even the extra branch cannot give a smaller loss than $\tau_d(\lambda)-o(1)$ by (1). For the lower endpoint use the ordinary $d=2$ construction. Equidistribution on open boxes and continuity of the minimum on the closed cube give all intermediate values and both endpoints by approximation.

### Individual thresholds

For each $d\in\mathcal D$, there is a positive-density set of budgets on which that row wins with a fixed positive linear margin if and only if
```math
u\gt \tau_d(\lambda).
\tag{14}
```
Necessity holds even for exceptional subsequences by (1). For sufficiency it is enough to make the $d$ phase close to zero and the others close to 1, in a box strictly inside the unit cube. Indeed $`\tau_d(\lambda)<1`$ implies
```math
\tau_d(\lambda)\lt \tau_2(\lambda)+1/\sqrt2 .
```
For $\lambda\ge2/5$ the right side exceeds 1. Below $2/5$ the difference of the left and right sides is at most $`\sqrt7/2-\sqrt2+1/14<0`$.

Allowing $u$ to vary below 1, the five critical parameters are
```math
\lambda_d=\frac{3-\sqrt d}{1-1/d},\qquad
\lambda_7\lt \lambda_6\lt \lambda_5\lt \lambda_3\lt \lambda_2=6-2\sqrt2 .
```
At $\lambda=\lambda_d$ the corresponding positive linear margin is already impossible. For $\lambda\ge\lambda_2$ the gain is uniformly $o(k)$ in $u$. Formula (1) alone does not decide exact stability at this scale.

In the original units $`t=\sqrt{1-c}\,S`$ one has $X_d=dt/\sqrt{d-c}$. When $c\downarrow0$ and $t\to\infty$, a finite limit of $ct$ equals the limit of $ck$. To apply the formulas directly to $t$ one must take $k=\lfloor t/\sqrt{1-c}\rfloor$ and $`u=\{t/\sqrt{1-c}\}`$. In particular the shift in the normalized budget is $\lambda/2+o(1)$ and can cross an integer.

### A consequence for the onset of exact stability

If $k_0(c)$ is the smallest integer from which the eventual tail formula holds simultaneously for all larger integers and all $u$, then
```math
\liminf_{c\downarrow0} c\,k_0(c)\ \ge\ 6-2\sqrt2 .
\tag{15}
```
Here it suffices to use a crude uniform bound for the eventual correction. We include a short proof to keep (15) independent of any classification of the tails.

For any tail with $`E=\sum(y_i-f_c(y_i))<1`$, we have $`b_i=f_c(y_i)=\lfloor y_i\rfloor`$, so replacing $f_c$ by the unshifted floor only increases its increment $K$. Set $`e_i=y_i-b_i`$. In this unshifted problem delete entries as long as $K$ does not decrease, and assume $`K>0`$. Put $m=\max b_i$, $`n_j=\#\{i:b_i=j\}`$. In each nonempty class $j=1,2$, take an entry with minimum $e_i=v$. The total of its incident gains $`\lfloor y_i y_l\rfloor-b_i b_l`$ exceeds $C(j)$ by the deletion test. These integer gains are nonnegative, so a set $I$ of at most $j$ other entries supplies at least $j$ units. Consequently
```math
j\le (j+v)\sum_{l\in I}e_l+jm v .
```
This forces $`v>0`$ and $`\sum_{l\in I}e_l\ge1-(m+1/j)v`$. The remaining entries in class $j$ give $`n_j<m+j+1/j`$. Also
```math
2K\lt 1+\sum_i b_i(3-b_i)
```
by dropping pairwise fractional losses and using $`E<1`$. For $m\ge3$ the right side is at most $7+7m-m^2$ using $n_1\le m+1$, $n_2\le m+2$ and the entry of size $m$. For $m\le2$ it is at most $7+4m$. Thus $K\le9$ uniformly.

Fix $`0<\lambda<\lambda_2`$ and an offset $u$ strictly between $\tau_2(\lambda)$ and 1. For every sufficiently small $c$, some integer $k=\lfloor\lambda/c\rfloor+O(1)$ has the $d=2$ phase in a fixed small interval strictly inside $(0,1)$ giving positive linear gain. In fact a sufficiently long finite segment of the irrational rotation by $\sqrt2$ meets any translate of a prescribed open interval, and the approximation of $X_2$ by that rotation plus the constant shift is uniform on this bounded segment. By (9) the ordinary construction beats $C(k)+9$, hence $`k_0(c)>k`$. Let $\lambda\uparrow\lambda_2$.

## 4. An exact refinement inside the transition

There is an additional integer effect within the quadratic transition of (1). For instance, in row 6 a configuration with two tails of numerator 2 and one of numerator 3 can improve the construction (3) by another two points.

**Theorem 2.** Consider a sequence with $`c>0`$ and bounded $ck$. Suppose a single extra term in (1), for some fixed $d$, exceeds every other term, including $`H_d(p_d)`$, by at least $\epsilon k$ for a fixed $`\epsilon>0`$. Use $X,P,Y,N$ from (2). If $N\to\infty$, define
```math
L=\left\lfloor\frac{d-1}{d}(N-Y)\right\rfloor,\qquad 0\le L\le d-2.
```
For all sufficiently large indices the exact maximum is
```math
\boxed{\widehat F_c(S)=B_N+\kappa_d(L).}
\tag{16}
```
The entries in each row below run from $L=0$ to $d-2$.

| $d$ | $\kappa_d(L)$ | Numerators realizing the positive bonuses, in order |
|---:|:---|:---|
| 2 | $0$ | |
| 3 | $0,0$ | |
| 5 | $0,0,0,1$ | $(2,3)$ |
| 6 | $0,0,0,1,2$ | $(2,3)$ and $(2,2,3)$ |
| 7 | $0,0,0,0,1,2$ | $(2,4)$ or $(3,3)$, then $(2,2,4)$ |

Each numerator $i$ replaces $i$ copies of $1/r_d$ in (3) by one $`a_i/r_d`$. The main copies remain unchanged. If $N$ stays bounded the finite maximization (20) below still gives the exact answer for large $k$.

### Proof

The positive margin and the upper-bound proof of Theorem 1 force every minimum-sum maximizer into the pure case of the indicated $d$ with $q=P$. Formally, a contrary sequence has a subsequence in one of the other cases of that proof and loses a positive multiple of $k$. In particular $N=O(\sqrt k)$.

We use the same tail notation as before, now counting **all** coordinates with $b_i=i'$ in class $i'$, $`1\le i'<d`$, regardless of the sign of $e_i$. Write the counts as $n_{i'}$. The negative $e_i$ have total magnitude $O(c\sqrt k)$ by Section 2, hence the positive $e_i$ also have sum $O(c\sqrt k)$ because $`\sum e_i<0`$. Thus all $`t_i=b_i+O(c\sqrt k)`$. The same diagonal-fraction bound as before gives $n_i=O(\sqrt k)$ for every $`1\le i<d`$. Set
```math
M=\sum_{i=1}^{d-1}\frac{d-i}{d-1}n_i,\qquad n_*=\sum_{i=2}^{d-1} n_i .
```
Inequality (10) and the budget give
```math
M\ge Y+\frac{1}{d-1}\sum_{b_i\gt d}(b_i-d).
\tag{17}
```
All entries with $`b_i>d`$ therefore have total mass $O(\sqrt k)$. Those with $b_i=0$ have total mass $O(c\sqrt k)$. The nonmain entries with $b_i=d$ are strictly above $r_d$ and within $o(1)$ of it. They have no tight edges to one another or to main copies. Summing tight-edge weights shows that their mass is $O(\sqrt k)$ as well. Hence $V=O(\sqrt k)$.

For the enlarged counts let $Q$ be as in (12). There is a constant $`\beta_d>0`$ such that
```math
Q\ge M^2/d+\beta_d M n_* .
```
Indeed on the indices $i\ge2$ alone the comparison in (12) is strict on the compact simplex of nonnegative vectors with weighted sum 1. The cross coefficients between 1 and any $i\ge2$ are also strictly larger than their counterparts in $M^2/d$. When $d=2$ the added term vanishes.

Now $V^2=(\sum b_i)^2/d+O(1)$ and $`\sum_{\rm tail} y_i^2\ge\sum b_i^2/d-O(1)`$ since $c=O(1/k)$, $V=O(\sqrt k)$ and $`\sum |e_i|=O(c\sqrt k)`$. A pair of classes $`1\le i,j<d`$ has loss at least $`\{ij/d\}-O(c)`$. Its product is $ij/d+o(1)$ and at least $ij/d-O(c)$ by (10), so the score cannot exceed $\lfloor ij/d\rfloor$. Expanding the tail score and subtracting the losses of these pairs yields, with $j=P\bmod d$,
```math
\begin{aligned}
B\le{}& H_d(P)-\frac{j(d-j)}{2d}
 -\frac1{2d}\sum_{\rm tail} b_i(b_i-d)
 -\frac Q2+\frac12\sum_{i=1}^{d-1}\{i^2/d\}n_i+O(1)\\
\le{}& H_d(P)-\frac{j(d-j)}{2d}
 -h(M)-(\beta_d M/2-O(1))n_*+O(1),
\qquad h(x)=\frac{x(x-d)}{2d}.
\end{aligned}
\tag{18}
```
For the second line the combined linear coefficient of $n_1$ in the first line is $1/2$. The coefficients for $`2\le i<d`$ contribute $`O(n_*)`$, and entries with $`b_i>d`$ have nonpositive contribution.

The construction (3) has $`B_N=H_d(P)-j(d-j)/(2d)-h(N)`$. Since $B\ge B_N$ and $`M\ge Y>N-d`$, (18) implies
```math
M=N+O(1),\qquad n_*=O(1).
```
For bounded $M$ this follows directly. For $M\to\infty$, use $h(M)-h(N)=(M-N)(M+N-d)/(2d)$, whose negative part is $O(M)$ since $`N-M<d`$. The positive part is bounded by (18). Equation (17) now shows that $`\sum_{b_i>d}(b_i-d)=O(1)`$. In particular every $b_i$ is bounded.

### Exact reduction of the remaining entries

For bounded $`b_i,b_j`$ the actual tail pair score is at most $`\lfloor b_i b_j/d\rfloor`$ for large $k$. A numerator $b=ad+t$ with $`0\le t<d`$ can be replaced by $a$ main copies and, if $`t>0`$, one $`a_t/r_d`$. For $`1\le i,j<d`$ the identity
```math
(1-c)\frac{a_i a_j}{a_d}+c
=\frac{ij}{d}+\frac{c(d-i)(d-j)}{d(d-c)}
\tag{19}
```
shows that the new residual pair score is exactly $\lfloor ij/d\rfloor$ for large $k$. Main pairs and main-to-residual pairs have scores $d$ and $i$. Thus performing these replacements simultaneously realizes the upper bound $`\lfloor b_i b_j/d\rfloor`$ across each pair of original entries, while any new internal scores are nonnegative. The original main-to-tail scores are preserved.

The cost cannot increase by (10). For $`t>0`$ the replacement uses $b+c(t-d)/(d-c)$ normalized numerator units, strictly below the old minimum if $a\ge1$. For $t=0$ it uses $b$ units, strictly below the old minimum for $`a>1`$. Any $b=0$ can be discarded. Minimum total sum now forces all entries to be main copies or exact $`a_i/r_d`$ with $`1\le i<d`$.

Let $`R=\sum_{i=1}^{d-1} i n_i`$ and $`l=\sum_{i=2}^{d-1}(i-1)n_i`$. We have $M=R-dl/(d-1)$, so the budget is equivalent to $R\ge Y+dl/(d-1)$. The $n_1$ entries score zero with all residual entries. If $I$ denotes the multiset containing $n_i$ copies of $i$ for $`2\le i<d`$, the answer therefore equals
```math
\max_{R,I}\left(B_R+
 \sum_{\{i,j\}\text{ pairs of positions in }I}\lfloor ij/d\rfloor\right)
\tag{20}
```
where $B_R$ means (3) with $R$ in place of $N$, and
```math
N\le R\le P,\quad R\equiv P\pmod d,\quad
\sum_{i\in I} i\le R,\quad
\sum_{i\in I}(i-1)\le (R-Y)(d-1)/d .
```
Every feasible choice gives an actual vector with $`n_1=R-\sum_{i\in I}i`$. This proves the exact finite maximization even without $N\to\infty$.

For a minimum-sum maximizer $`|I|=O(1)`$ by (18), so its bonus is bounded. Since $`B_{R+d}=B_R-R`$, when $N\to\infty$ one must have $R=N$. Only the condition $\sum_{i\in I}(i-1)\le L$ remains for large $N$. The table follows by listing the partitions of each integer up to $L\le5$, replacing each part $a$ by $`a+1<d`$, and summing the pair scores. More explicitly a scoring pair first costs $3$ for $d=5,6$ and $4$ for $d=7$. For $d=5$ the full budget is at most 3. For $d=6$ at cost at most 4, two scoring pairs require $(2,2,3)$. For $d=7$ at cost at most 5 they require $(2,2,4)$. No pair in these budgets scores more than 1. This proves (16).

### Existence of the transition regimes

For any $`0\le\lambda<\lambda_d`$, take positive $c_k$ with $kc_k\to\lambda$ and choose $`\tau_d(\lambda)<u<1`$. By the open-box argument in Section 3 there are subsequences on which the $d$ phase tends to 1 from below and the other phases stay in intervals near 1 with their losses strictly above $\tau_d(\lambda)$. Choose $`z>0`$ so small that adding $dz^2/(2(d-1)^2)$ to $\tau_d(\lambda)$ preserves a strict margin against the other rows, the baseline and the preceding $d$ value. Change $u$ by $o(1)$ along this subsequence so that $`X_d=P-zc_k\sqrt k`$ exactly, with $P$ the next integer. The extra term now wins by a positive linear margin, and $N\asymp\sqrt k$. A further adjustment of $X_d$ by $O(c_k)$ can prescribe any value of $N-Y$ in $`[0,d)`$ without affecting this margin, by choosing $Y$ that distance below an integer congruent to $P$ modulo $d$. Hence all the displayed bonuses actually occur along joint-limit sequences.

## 5. The ordinary winning rows retain the original integer corrections

This section uses the original local increment theorems listed below. Sections 1–4 are independent of them.

**Theorem 3.** Suppose $ck$ stays bounded and an ordinary row $`H_d(p_d)`$, $d\in\mathcal D$, beats every other term in (1) by at least $\epsilon k$ for fixed $`\epsilon>0`$. Suppose also $`\theta=\{X_d\}\le1-\eta`$ for fixed $`\eta>0`$. Let $j=p_d\bmod d$. Denote by $K_{d,j}(\theta)$ the largest increment in the original unshifted offset table for row $d$, residue $j$ and offset at most $\theta$, including the zero-offset increment. Then for some constant $C$ and all sufficiently large $k$,
```math
H_d(p_d)+K_{d,j}((\theta-Cc)_+)
\le\widehat F_c(S)\le
H_d(p_d)+K_{d,j}(\theta+Cc).
\tag{21}
```
In particular the old integer correction is exact away from $O(c)$ neighborhoods of the positive offsets. One evaluates it at the **shifted** phase $\theta$, with the shifted residue $j$. A minimum-sum maximizer has just $O(1)$ entries other than $r_d$.

For convenience the table below lists the minimum offsets required for increments at least $1,2,3$ in that order. A dash indicates no such increment in the applicable range. Write $z=\sqrt{10}$ and $\alpha=z-3$.

| $d$ | $j$ | First | Second | Third |
|---:|:---|---:|---:|---:|
| 2 | 0 | $17z/5-10$ | $6z-18$ | $6z-18$ |
| 2 | 1 | $5z-15$ | $22z/5-13$ | — |
| 3 | 0 | $1/2$ | $7\sqrt2-9$ | — |
| 3 | 1, 2 | $1/2$ | — | — |
| 5 | 0 | $0$ | $1/2$ | — |
| 5 | 1 | $1/4$ | $3\alpha$ | — |
| 5 | 2 | $1/4$ | $1/2$ | $4\alpha$ |
| 5 | 3 | $1/4$ | $1/2$ | — |
| 5 | 4 | $1/4$ | $3\alpha$ | $4\alpha$ |
| 6 | 0 | $0$ | $0$ | — |
| 6 | 1 to 5 | $0$ | $2/5$ | — |
| 7 | 0 | $0$ | $0$ | — |
| 7 | 1 to 6 | $0$ | — | — |

The unshifted local proofs apply for offsets below [1 in row 2](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md), [19/20 in row 3](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md), [2/3 in row 5](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md), and [7/15 and 1/4 in rows 6 and 7](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md). These cover the ranges here. For $`d>2`$, comparison with the ordinary row 2 by (9) gives $\theta\le\sqrt{2d}-d/2+o(1)$, strictly below the respective cutoffs.

### Proof

As in Theorem 2, the margin forces the pure case of the winning row for minimum-sum maximizers. For a mixed limit with smallest support point $\sqrt d$ use the strict comparison in Section 3, using only $\theta\le1-\eta$ for that row. The same condition excludes $\sqrt8$ if $d=2$. Equation (11), the positive margin over the extra term, and $`H_d(p_d)-H_d(p_d-1)\sim k/\sqrt d`$ then force $q=p_d$. Retain the notation $`V,b_i,t_i,e_i`$ for the tail.

First we prove $V=O(1)$. We have
```math
\sum e_i\le\theta,\qquad
\sum (e_i)_-\le O(cV)=o(1),\qquad
\sum(e_i)_+\le1-\eta/2
```
for large $k$, where $x_-=\max(0,-x)$. Indeed negative terms can occur only in the bounded classes $1,\dots,d-1$ and each costs at most $O(c)$ by (10).

Choose a sufficiently large fixed integer $`L>d`$. Put $W=\sum b_i$, $`H=\sum_{b_i>L}b_i`$, and let $n$ count the entries with $1\le b_i\le L$ and $d\nmid b_i$. Among these $n$ entries, all but $O_L(1)$ have $`|e_i|`$ below any fixed small constant. Within any one such class $b$, these small-error entries lose at least $1/(2d)$ per mutual pair since $d\nmid b^2$. The sum of these losses is therefore at least $`\gamma_L n^2-O_L(n+1)`$ for some $`\gamma_L>0`$.

The mass of the class $b_i=d$ is $O_L(1)+O(H)$, with an absolute coefficient for $H$ when $d$ is fixed. To see this, a nonmain entry with $b_i=d$ has $`y_i>r_d`$. For $e_i$ sufficiently small in terms of $L,\eta$ it has no tight edge to any entry with numerator $b_j\le L$, including main copies. The product exceeds the threshold for $b_j$ if positive and lies below the threshold for $b_j+1$ because $e_j\le1-\eta/2$. For $b_j=0$ the product is below 1. Sum the tight-edge weights, noting that the remaining $b_i=d$ entries have bounded count. The mass of $b_i=0$ is also bounded.

Expanding the tail score as in (18), using $q=p_d$, $`B\ge H_d(p_d)`$, $`t_i=b_i+e_i`$ and $r_d^2=d+O(c)$, gives
```math
0\le 2d(B-H_d(p_d))
\le \sum_i b_i(d+2\theta-b_i)
 -2d\gamma_L n^2+O_L(n+1)+o(W).
\tag{22}
```
Here $`V^2=(r_d^2/d^2)(W+\sum e_i)^2`$, the diagonal has $`\sum t_i^2\ge\sum b_i^2-O(cW)`$, and $cW^2=o(W)$ since $W=o(k)$. The bounded classes not divisible by $d$ contribute $O_L(n)$. Multiples of $d$ at least $2d$ contribute at most $-2\eta b_i$ per entry. The class $d$ contributes at most $O_L(1)+O(H)$ by the preceding paragraph, whereas the terms above $L$ contribute at most $-(L-d-2)H$. Taking $L$ large enough, the negative linear terms and the negative quadratic in $n$ absorb $o(W)$. This proves $W=O(1)$ and $V=O(1)$. All entries are bounded, so having a positive-score neighbor bounds every positive entry below away from zero. The count of tail entries is bounded as well.

Replace the main copies by $\sqrt d$ and each tail coordinate by $`x_i=\max(y_i,b_i/\sqrt d)`$. Then $`\sqrt d\,x_i=b_i+e_i'`$ with $e_i'\ge0$ and $\sum e_i'\le\theta+O(c)$, since the tail is bounded. In particular each $`e_i'<1`$. The unshifted vector has the same main and cross scores and at least the shifted tail score. Its total numerator is $p_d$, so the local increment theorem gives the upper bound of (21).

Conversely each positive offset in the table has a fixed unshifted realizing tail, extendible by main copies to every sufficiently large numerator of the prescribed residue. Multiply the tail by $1/(1-c)$ and use $r_d$ as main value. This preserves all score lower bounds and increases the normalized numerator cost by at most $O(c)$ over $p_d$ plus that offset. For zero-offset increments the cited constructions use only numerators $1,\dots,d-1$ in the tail. Replace each numerator $i$ by the coordinate $`a_i/r_d`$, whose normalized cost is at most $i$ by (10) at equality. Identity (19) preserves the required scores. This proves the lower bound also at $\theta=0$.
