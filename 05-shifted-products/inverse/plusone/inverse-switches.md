# All 32 switching patterns for a fixed target

For a positive integer $M$ and $`0\le c<1`$ write
```math
S_c(M)=\min\left\{\sum_i x_i:
\sum_{i\lt j}\lfloor x_i x_j+c\rfloor\ge M,\quad x_i\ge0\right\},
\qquad R=\frac{1+\sqrt{1+8M}}2 .
```
Dimension is unrestricted. We ignore permutations and zero entries.

**For a set of targets of natural density one, six explicit curves give the exact minimum simultaneously for all $c$.** The labels of the winning curves decrease as $c$ increases. Every subsequence of $7,6,5,3,2,1$ ending in $1$ occurs with positive natural density. The full sequence is rare, with density $6.49354\ldots\times10^{-11}$. For positive $c$ the same rule lists all minimizing vectors. A winning label $`d>1`$ typically forces order $M^{1/4}$ small coordinates, even for an arbitrarily small positive shift.

We use the limiting support and tail estimates from [the joint-limit proof](../scaling/joint-limit.md), abbreviated JL. We do not require a margin between the winning curves.

## 1. The six curves

Let $`\mathcal D=\{1,2,3,5,6,7\}`$ and define
```math
H_d(p)=\frac{p(p-d)+j(d-j)}{2d},\qquad
j=p\bmod d,\qquad p_d=\min\{p\in\mathbb Z_{\ge0}: H_d(p)\ge M\}.
```
Thus $p_1=\lceil R\rceil$. Put $W_1=0$. For each $`d>1`$ write $p=p_d$ and compute
```math
B_n=\frac{p(p-d)-n(n-d)}{2d},\qquad
N=\max\{0\le n\le p:n\equiv p\pmod d,\ B_n\ge M\}.
```
The set contains $j$. A quadratic inequality and rounding in one residue class give $N$.

Use the following two choices of $n$ and a multiset $I$ of integers in $`\{2,\ldots,d-1\}`$. In a sum over pairs of $I$, use distinct positions.

* Always include $n=N$, $I=\varnothing$.
* For $n=N+d\le p$ include every $I$ satisfying
```math
\ell=\sum_{i\in I}(i-1)\le d-1,\qquad
\sum_{i\in I}i\le n,\qquad B_n+\sum_{\{i,j\}\subset I}\lfloor ij/d\rfloor\ge M .
```

Take $W_d$ to be the maximum of $(d-1)n-d\ell$ over these choices, retaining **all** ties. The small enumeration uses only partitions of integers at most six. In particular a choice with $n=N+d$ and $\ell=d-1$ ties the first choice if it passes the score test and no better choice is feasible.

**Theorem 1.** Fix $`\eta>0`$ and take all sufficiently large $M$ satisfying
```math
H_d(p_d)-M\ge\eta R,\qquad M-H_d(p_d-1)\ge\eta R
\quad(d\in\mathcal D). \tag{1}
```
Then simultaneously for $`0\le c<1`$,
```math
\boxed{\displaystyle
S_c(M)=\min_{d\in\mathcal D} t_d(c),\qquad
t_d(c)=\frac{p_d(d-c)-cW_d}{d\sqrt{d-c}} .} \tag{2}
```
For $`c>0`$ take every winning row and every retained choice in it. Row $1$ gives $p_1$ copies of $\sqrt{1-c}$. A row $`d>1`$ gives

| Entry in original units | Multiplicity |
|---|---:|
| $\sqrt{d-c}$ | $(p_d-n)/d$ |
| $(1-c)/\sqrt{d-c}$ | $n-\sum_{i\in I}i$ |
| $(i-c)/\sqrt{d-c}$ | once for each position $i$ of $I$ |

These are exactly the minimizing vectors. At $c=0$ the displayed vectors still attain (2), with no claim of completeness there. In particular one can then use the usual vector with only $j$ small entries instead of $N+O(1)$.

### Proof of feasibility and preliminary estimates

Write $a_i=(i-c)/(1-c)$, $`r_d=\sqrt{a_d}`$ and use normalized coordinates $`y_i=x_i/\sqrt{1-c}`$ with score function $f_c(v)=\lfloor(1-c)v+c\rfloor$. The main entries are $r_d$ and the residual entries are $`a_i/r_d`$. The main pairs score $d$ and each residual scores $i$ against a main entry. For two residuals,
```math
(1-c)a_i a_j/a_d+c=\frac{ij}{d}+\frac{c(d-i)(d-j)}{d(d-c)} .
```
Thus the main and cross pairs contribute $B_n$ and the residual pairs contribute at least the specified bonus, exactly that bonus for all sufficiently small $c$. The sum is $t_d(c)$ for each retained choice.

Write $`T_d=t_d/\sqrt{1-c}`$, $b_d=(\sqrt d-1)/2$, $\alpha_d=(d-1)/(2d)$. Elementary expansion gives
```math
p_d=\sqrt d(R+b_d)+O(1),\qquad
N=\sqrt{2d(H_d(p_d)-M)}+O(1)\asymp_\eta\sqrt R\quad(d\gt 1).
```
Indeed $H_d(p)=p(p-d)/(2d)+O(1)$, and $`B_N\ge M>B_{N+d}`$ for large $M$. In particular $W_d=O(\sqrt R)$. Each $T_d$ for $`d>1`$ is strictly increasing throughout $`0\le c<1`$, since the sign of its derivative is that of
```math
(d-1)[p_d(d-c)-cW_d]-2d(1-c)W_d\gt 0.
```
For $0\le\lambda\le4$ we have, uniformly in value and first derivative in $\lambda$,
```math
T_d(\lambda/R)=p_d/\sqrt d+\alpha_d\lambda+O(R^{-1/2}). \tag{3}
```
Also $`p_d/\sqrt d\ge R+b_d-O(1/R)`$ by $`H_d(p_d)\ge M`$. Hence $`T_d(4/R)>p_1`$ for every $`d>1`$.

### Why only the six rows can occur

We first prove the theorem for $`0<c\le4/R`$. Argue along any putative sequence of failures, with $M\to\infty$ and (1) in force. Choose a minimizing vector, choosing an unlisted one if the value is correct but classification fails. A minimum exists by fixing integer edge demands of total $M$, deleting isolated vertices and minimizing on the resulting finitely many closed constraint sets within the budget supplied by row $1$. A minimizing vector is also sum-minimal for its own edge demands, so the tight-edge multiplier argument of JL §2 applies. Denote its normalized sum by $S$ and its score by $B\ge M$.

We have $R\le S\le p_1$. For the first inequality, draw two entries without replacement, each time with probabilities proportional to the remaining entries. A pair of product at least $1$ is drawn with probability
```math
\frac{y_i y_j}{S}\left(\frac1{S-y_i}+\frac1{S-y_j}\right)
\ge\frac{2y_i y_j}{S(S-1)}
```
because $`y_i+y_j\ge2`$. Sum over scoring pairs and use $f_c(v)\le v$. Put $k=p_1-1$, $S=k+u$, so $`0<u\le1`$ and $B-\binom k2\ge\eta R$. For every $`d>1`$, feasibility gives
```math
X_d=dS/r_d\le dT_d/r_d=p_d-\frac{cW_d}{d-c}\lt p_d,
\qquad H_d(\lfloor X_d\rfloor)\le M-\eta R. \tag{4}
```
All ordinary rows therefore miss the target by a linear margin, even when several shifted rows tie.

Pass to a subsequential limiting mass distribution as in JL §2. We spell out the application because this vector minimizes cost for a target and $u=1$ is allowed here. The proof of JL (4)–(9) needs only $S=k+u$, $0\le u\le1$, $B\ge\binom k2$ and bounded $ck$. A nonintegral mixed limit, or a pure limit at $\sqrt8$, bounds the score by some ordinary row plus $o(k)$, contradicting (4). A smallest support point at least $3$ gives $B\le\binom k2+o(k)$. Thus only integral limits and pure limits at $\sqrt d$, $`d>1`$ in $\mathcal D$, remain.

For an integral limit with $`u<1`$, JL (8) at shift zero gives the same contradiction to the linear gain. For $u=1$ suppose some limiting mass lies above $1$. In JL notation the quantity $A$ of (6) is then strictly positive eventually, since $`c>0`$ even if $ck\to0$. Use (8) with $b=\min(A/2,1/4)$. For $s=1,2$ the cost in JL (7) is bounded below, up to the negligible exceptional rows, by
```math
\frac{s-1}{2}+b+\frac{\{s(S-b)\}}s
=\frac{s-1}{2}+\frac1s=1 .
```
For larger integers the diagonal alone suffices. Again $B\le\binom k2+o(k)$. These arguments may be applied after separating subsequences with $`u<1`$ and $u=1$.

In a pure limit at $1$, all but $o(k)$ mass consists of exact ones. Indeed the mass below $1$ is $O(\sqrt k)$ by JL (4), and entries just above $1$ have no tight edge to the group $`[1,1.1]`$, so the multiplier weights bound their mass by the mass outside the group. Put $`b_i=f_c(y_i)`$, $`e_i=y_i-b_i`$ and $E=\sum e_i$. Losses against the exact ones give $E=O(1)$. Only pairs of nonunit entries can contribute to the excess over $\binom{\sum b_i}{2}$, and their product excesses are at most $`b_i e_j+b_j e_i+e_i e_j`$. Hence
```math
B\le\binom{S-E}{2}+o(k).
```
As $S-E$ is integral, (1) forces $S-E=k+1$. Then $E=0$, and $`c>0`$ forces every positive entry to equal $1$.

### The residual coordinates in a pure noninteger row

Suppose the limit is at $\sqrt d$ with $`d>1`$ in $\mathcal D$. By the tight-edge argument of JL §2 there are $m\sim k/\sqrt d$ exact copies of $r_d$. For the remaining entries put
```math
b_i=f_c(r_d y_i),\qquad e_i=d y_i/r_d-b_i,\qquad q=dm+\sum b_i.
```
By JL (11), $B\le H_d(q)+o(k)$, so $q\ge p=p_d$ by (1). The negative-error count following JL (11) gives $q-X_d=O(c\sqrt k)=o(1)$ since $`q>X_d`$. Thus $q=p$ and $`\sum e_i=X_d-p<0`$.

For clarity we give the comparison replacing the forward margin in JL §4. Let $n_i$ be the counts of tail classes $`1\le i<d`$, and set
```math
V=\sum_{i=1}^{d-1}\frac{d-i}{d-1}n_i,\qquad n_*=\sum_{i=2}^{d-1}n_i,\qquad h(x)=\frac{x(x-d)}{2d}.
```
The estimates JL (17)–(18) yield
```math
\begin{aligned}
V&\ge\frac{(p-X_d)(d-c)}{c(d-1)}
       +\frac1{d-1}\sum_{b_i\gt d}(b_i-d)
\ge N+\frac1{d-1}\sum_{b_i\gt d}(b_i-d),\\
B&\le B_N+h(N)-h(V)-(\beta_d V/2-O(1))n_*+O(1),
\end{aligned} \tag{5}
```
with $`\beta_d>0`$. Here $V$ denotes the weighted count called $M$ in JL (17). The estimates through (18) use only the pure limit, $`q=p>X_d`$, the bounded loss per unit of budget and tight-edge weights. In particular no comparison with a competing construction is used to obtain them. The second inequality of the first line uses (4) and $W_d\ge(d-1)N$.

We have $`B\ge M>B_{N+d}=B_N-N`$, so (5), $V\ge N$ and $N\asymp_\eta\sqrt k$ imply $V=N+O(1)$ and $`n_*=O(1)`$. Thus all $b_i$ are bounded. Also $`\sum|e_i|=O(c\sqrt k)`$ as in JL §4, since the total negative error has this bound and $`\sum e_i<0`$.

Consequently every tail pair scores at most $`\lfloor b_i b_j/d\rfloor`$ for large $k$. Replace a class $b=ad+t$, $`0\le t<d`$, by $a$ main copies and, if $`t>0`$, one residual $`a_t/r_d`$. These replacements preserve main-to-tail scores, attain the preceding upper bound across every two groups, and have nonnegative internal scores. The least possible cost of the old entry in units of $r_d/d$ is $b+c(b-d)/(d-c)$ for $`b>0`$. The new cost is $b+c(t-d)/(d-c)$ for $`t>0`$ and $b$ otherwise. Thus the cost strictly falls for $`b>d`$, for a nonmain entry in class $d$, for any positive class-zero entry removed, or for any residual above its threshold. Minimality leaves exactly the main copies and exact residuals in the table.

Now put $`n=\sum_{i<d} i n_i`$ with indices $`1\le i<d`$, and record classes $i\ge2$ in $I$. Then
```math
n\equiv p\pmod d,\qquad V=n-d\ell/(d-1)\ge N,\qquad
B=B_n+\sum_{\{i,j\}\subset I}\lfloor ij/d\rfloor=B_n+O(1).
```
The identity $`B_{n+d}=B_n-n`$ and $`M>B_{N+d}`$ exclude $n\ge N+2d$. If $n=N$ then $\ell=0$. If $n=N+d$ then $\ell\le d-1$. Hence the choice was enumerated. Its cost must equal the smallest listed cost, and $`c>0`$ forces the retained maximum $W_d$. This proves both the value and the completeness claim for $`0<c\le4/R`$.

At $c=4/R$ only the ones win by (3). At any larger $c$ the normalized score of each fixed vector can only decrease, and the same normalized ones remain feasible. Thus they remain uniquely optimal for every $`4/R\le c<1`$. Monotonicity of the $T_d$ keeps (2) valid there. At $c=0$ the value follows by continuity from
```math
S_0(M)\le S_c(M)/\sqrt{1-c}\le S_0(M)/\sqrt{1-c},
```
using normalized and original monotonicity respectively. This proves Theorem 1.

## 2. Exact switches and their limiting distribution

List the winning labels on successive open intervals of $c$, ignoring labels that win only at an isolated tie. Let $c_{\rm last}(M)$ be the first $c$ at which $p_1$ copies of $\sqrt{1-c}$ are optimal, with value $+\infty$ if this never happens. Once optimal, these copies stay optimal by normalized monotonicity. The normalized minimum is continuous because for $`c<c'`$ its ratio at $c'$ to that at $c$ lies between $1$ and $\sqrt{(1-c)/(1-c')}$.

**Theorem 2.** For every target covered by Theorem 1 the list decreases strictly to $1$. For $`d>1`$ put $c_d=0$ if $`p_d/\sqrt d>p_1`$. Otherwise let $c_d$ be the unique root in $(0,4/R)$ of
```math
[p_d(d-c)-cW_d]^2=d^2 p_1^2(d-c)(1-c).
```
Then $`c_{\rm last}(M)=\max_{d>1} c_d`$. The first switch away from the initial winner $`d_0>1`$ is the least of the crossings $`t_{d_0}=t_e`$ with $`e<d_0`$ in that same interval.

The simultaneous formula of Theorem 1 holds for a set of targets of natural density one. **All 32 strictly decreasing lists ending in $1$ have positive natural density.** More precisely their densities are the probabilities of the respective lists on the lower envelope of the six random lines
```math
A_d+\alpha_d\lambda,\qquad A_d=b_d+U_d/\sqrt d,\qquad
U_d\ \text{independent uniform on }[0,1],\qquad \lambda\ge0 .
```
For every $x\ge0$, the density of targets with $R c_{\rm last}(M)\le x$ is
```math
G(x)=\int_0^1\prod_{d\gt 1}
\left[1-\sqrt d\,(u-b_d-\alpha_d x)\right]_0^1\,du,
\qquad [z]_0^1=\min(1,\max(0,z)). \tag{6}
```
The atom at zero is $G(0)=0.4886939241\ldots$. With $`\lambda_d=(1-b_d)/\alpha_d`$ for $`d>1`$, the upper tail is
```math
1-G(x)=\frac{\sqrt2}{32}(\lambda_2-x)^2,\qquad
\lambda_3\le x\le\lambda_2=6-2\sqrt2 .
```
Above $\lambda_2$ the limiting tail vanishes.

**Proof.** On $0\le c\le4/R$ the derivatives of the normalized curves in (3) strictly increase with the label $d$, since the six $\alpha_d$ are distinct and increasing. Thus a larger label can lose to a smaller label only once, and can never regain the lead. At zero the intercepts are distinct because the labels are squarefree. Only row $1$ wins from $4/R$ onwards. This gives both switch rules by direct comparison, with no extraneous roots in the specified interval since both sides before squaring are positive.

To pass to integer targets put
```math
z_d=\sqrt d(R+b_d),\qquad U_{d,M}=\{-z_d\},\qquad A_{d,M}=b_d+U_{d,M}/\sqrt d .
```
The six phases $U_{d,M}$ are jointly equidistributed. Indeed any nonzero integer frequency vector gives $\omega=\sum h_d\sqrt d\ne0$ by independence of the squarefree radicals. Write $e(v)=\exp(2\pi\mathrm i v)$. Comparing the sum with an integral on each unit interval and using $s=R(t)$ gives
```math
\sum_{M\le X}e(\omega R(M))
=\int_2^{R(X)}(s-1/2)e(\omega s)\,ds+O(1+|\omega|\sqrt X)
=O_\omega(\sqrt X).
```
The integral estimate follows by parts. This is the Fourier criterion for equidistribution.

For $`|p-z_d|\le1`$, expansion gives
```math
H_d(p)-M=(p-z_d)R/\sqrt d+O(1).
```
On any inner cube $\epsilon\le U_{d,M}\le1-\epsilon$ for all $d$, sufficiently large targets have $`p_d=\lceil z_d\rceil`$ and satisfy (1) with $\eta=\epsilon/(2\sqrt7)$. The density omitted is at most $12\epsilon$. Letting $\epsilon\downarrow0$ proves the density-one assertion.

On the inner cube, subtracting $R$ from (3) yields the lines with intercepts $A_{d,M}$ up to a uniform error tending to zero on $`[0,4]`$. Except on finitely many hyperplanes of phase space, the lines have distinct initial values, no triple crossings and no ties at the endpoints. Their winning list is locally constant, and the same list persists for all sufficiently small perturbations in value and derivative. Indeed between disjoint small neighborhoods of consecutive switches the active line has a positive gap, while in each neighborhood only its two adjacent labels can win and their slopes remain ordered. This argument is uniform on compact subsets away from the exceptional hyperplanes. Equidistribution, followed by shrinking the omitted neighborhoods and the boundary strips, therefore gives the claimed probabilities.

All six intercept intervals have a common open subinterval
```math
\left((\sqrt7-1)/2,\ \sqrt2-1/2\right).
```
For a prescribed list $`d_1>\cdots>d_m=1`$ choose an initial intercept in this interval, and choose small strictly increasing positive switch times $`s_1,\ldots,s_{m-1}`$. Define the other selected intercepts by
```math
A_{d_{i+1}}=A_{d_i}+(\alpha_{d_i}-\alpha_{d_{i+1}})s_i .
```
Keep all of them inside the interval and place every unused intercept strictly above $A_1$. The adjacent crossing inequalities give the prescribed list and persist on an open box. This proves strict positivity for every subset of the five nonunit labels.

Finally the limiting last switch is $`\max_{d>1}((U_1-A_d)/\alpha_d)_+`$, where $v_+=\max(v,0)$. Conditioning on $U_1=u$ gives (6), also at $x=0$ since the initial label is almost surely unique. For $x\ge\lambda_3$ only $d=2$ can contribute to the upper tail. Integrating its linear factor gives the displayed quadratic. The value at zero follows by integrating the piecewise polynomial, splitting at the endpoints $`b_d,b_d+1/\sqrt d`$ inside $`[0,1]`$.

### Exact density of the full sequence

Write $`(d_1,\ldots,d_6)=(7,6,5,3,2,1)`$, set $s_0=0$ and put $`v_i=s_i-s_{i-1}`$ for the five consecutive switch times. The full sequence occurs exactly when every $`v_i>0`$ and every intercept lies in its own interval. The change of variables from $`(A_7,v_1,\ldots,v_5)`$ to the intercepts has absolute Jacobian
```math
\prod_{i=1}^5(\alpha_{d_i}-\alpha_{d_{i+1}})=\frac1{10!}.
```
The joint intercept density is $\sqrt{1260}$. Since the intercepts strictly increase along this list, only three endpoint constraints remain,
```math
A_7\ge b_7,\qquad A_1=A_7+\sum_{i=1}^5\alpha_{d_i}v_i\le1,
\qquad A_2=A_1-\alpha_2\sum_{i=1}^5v_i\le\sqrt2-1/2 .
```
The first two cut out a simplex of volume $`(1-b_7)^6/(6!\prod_{i=1}^5\alpha_{d_i})`$ in the new variables. Put $w=1-A_1$. The last constraint removes the simplex $`w+\alpha_2\sum v_i<3/2-\sqrt2`$ in the positive orthant. It lies inside the former region since
```math
w+\sum_{i=1}^5\alpha_{d_i}v_i
\le(\alpha_7/\alpha_2)(3/2-\sqrt2)\lt 1-b_7 .
```
The transformation from $A_7$ to $w$ has unit absolute Jacobian. Subtracting the volumes gives the natural density
```math
\boxed{\displaystyle
\frac{\sqrt{1260}}{6!\,10!}
\left[168\left(\frac{3-\sqrt7}{2}\right)^6
-1024\left(\frac32-\sqrt2\right)^6\right]
=6.49354331559\ldots\times10^{-11}.}
```

### Size of the correction to the last switch

On the same inner cubes the explicit curves also give the first correction to the random-line approximation. Put $`v_d=U_{d,M}/\sqrt d`$. Then $`W_d=(d-1)\sqrt{2dRv_d}+O(1)`$, so uniformly for $0\le\lambda\le4$,
```math
T_d(\lambda/R)-R
= A_{d,M}+\alpha_d\lambda
  -2\alpha_d\lambda\sqrt{2v_d/R}+O(R^{-1}).
```
Solving each comparison with row $1$ gives
```math
R c_{\rm last}(M)
=\max_{d\gt 1}\left[\frac{(U_{1,M}-A_{d,M})_+}{\alpha_d}
       \left(1+2\sqrt{2v_d/R}\right)\right]+O(R^{-1}).
```
The small residual coordinates thus delay the switch relative to the six straight lines at first order in $R^{-1/2}$. Their number is $N+O(1)\asymp_\epsilon \sqrt R$ on any winning nonunit interval by Theorem 1.
