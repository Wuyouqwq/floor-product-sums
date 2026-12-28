# XXVII E. Sparse nonsquare ties near the graph-count peak

Use the normalization of [Part II](02-transition.md) and count
maximizing score graphs up to permutation and deletion of isolated
vertices. Throughout take
```math
t_1=13/\sqrt5-5,\qquad \lambda_0=\tfrac83(t_1-\tfrac12).
```
Fix $`D>0`$. Call a row $k$ eligible if there are $`c>0`$ and $`0\le u<1`$
such that
```math
|k-\lambda_0/c|\le D,\qquad |u-t_1|\le Dc,\qquad
           \widehat F_c(k+u)=C(k).                              \tag{1}
```
The parameters witnessing eligibility may vary with the row. We
consider pure nonsquare classes $`d\in\{2,3,5,6,7\}`$ at the ordinary
or extra numerator. A tie means the class supplies a maximizing graph
under (1), with mass minimized separately for that graph.

**Results.** Only $d=2,3$ can tie for sufficiently large $k$.

* The number of rows $k\le Y$ admitting an extra tie is
  $O_D(Y^{1/6})$. For ordinary ties it is $O_D(\log(2Y))$.
  [The determinant refinement](27-determinant.md) improves the extra
  bound to $O_{D,\varepsilon}(Y^{1/8+\varepsilon})$.
* For any fixed $H$, every sufficiently large interval of $H$
  consecutive rows contains at most one triple
  $(k,d,\text{ordinary or extra})$ admitting such a tie.
  This uniqueness assertion uses the subspace theorem.
* An extra tie contributes exactly one or two graphs by the test
  below. Thus at most two extra graphs occur at a common budget.
  Even across a bounded window of rows and admissible parameters,
  the union of extra graphs for large rows has size at most two.

The bounds do not decide whether a given single class admits
infinitely many extra ties.

## 1. Exact test and expansion

Put $\alpha_d=\sqrt d$, $a_d=d+(d-1)\delta$,
$`z_d=\sqrt{a_d}`$, $\delta=c/(1-c)$ and
$`\theta_d=d(k+u)/z_d`$. Define
```math
\rho_d=t_1-\frac{\sqrt d-1}{2}-\frac{d-1}{2d}\lambda_0
      =1-\frac{\sqrt d}{2}+\frac{4-d}{3d}(t_1-\tfrac12).
```
For $d=5,6,7$ this is strictly negative. The pure-support upper
bound in Part II, (3), excludes these classes, since the argument
for a pure support uses only score comparisons and perturbations
preserving every demand. For $d=2,3$ one has $`\rho_d>0`$. Put
```math
\tau_d=\sqrt{2d\rho_d},\quad
b_d=\sqrt d\left(t_1-\frac{d-1}{2d}\lambda_0\right),\quad
\gamma_d=\frac{d-1}{d}\lambda_0\tau_d\gt 0 .
```

For a budget satisfying (1), take
```math
P=\lfloor\theta_d\rfloor+1,\quad W=(P-\theta_d)a_d/\delta,\quad
                 Q^2=(2P-d)^2-4d\,k(k-1).
```
For sufficiently large $k$ the necessary and sufficient conditions
for an extra tie are
```math
\boxed{\quad Q\in\mathbb Z_{\gt 0},\qquad Q\equiv2P-d\pmod{2d},
\qquad \frac{(d-1)(Q-d)}2\lt W\le\frac{(d-1)(Q+d)}2.\quad}       \tag{2}
```
Here the last displayed definition of $Q^2$ must admit the indicated
positive root. The number of extra graphs at this budget in class $d$
is then
```math
1+[d=3,\ W\le Q].                     \tag{3}
```
Use $n=(Q+d)/2$ labels 1 and $(P-n)/d$ main copies. The second
graph, when present, replaces two labels 1 by one label 2. Every
label $b$ has entry $`a_b/z_d`$. All these graphs have the same total
score, even when their minimum masses differ.

To prove the test use the [extra-graph classification](26-extra.md).
There $n$ is the least nonnegative integer congruent to $P$ modulo
$d$ with $(d-1)n\ge W$, and $n=O(\sqrt k)$. At an extra tie,
$`P=\sqrt d\,k+b_d+o(1)`$ and the score formula with bounded gain
gives $`n/\sqrt k\to\tau_d>0`$. Thus eventually $n\ge14$. In these
two classes the gain over the $n$ ones is zero. The complete list
of optimal nonunit words is the empty word and, only for $d=3$
and $\lfloor(2n-W)/3\rfloor=1$, the word $2$.
Consequently
```math
P^2-dP+dn-n^2=d\,k(k-1).
```
Completion of the square gives $Q=2n-d$. The residue and first
admissible integer conditions are exactly (2), with the lower
endpoint excluded. The second word appears precisely when $W\le Q$.

Conversely (2) gives an integer $n=(Q+d)/2\equiv P\bmod d$
satisfying those first-admissibility conditions. Since
$`P=\sqrt d\,k+O(1)`$, the discriminant gives $n=O(\sqrt k)$ and
the cap $n\le P$ holds. The interval in (2) now gives
$P-\theta_d=O(k^{-1/2})$, hence $`P=\sqrt d\,k+b_d+o(1)`$ and
$n/\sqrt k\to\tau_d$. The listed words are feasible and attain
$C(k)$, which is the global maximum by (1). This proves (2)–(3).

For the sparse count, (1) gives
$`\delta=\lambda_0/k+O_D(k^{-2})`$ and
$`\theta_d=\sqrt d\,k+b_d+O_D(k^{-1})`$. Since $W=(d-1)n+O(1)$,
```math
P=\sqrt d\,k+b_d+\frac{(d-1)\lambda_0 n}{d k}+O_D(k^{-1}).
```
Substitute in the score equation to obtain
```math
n^2-\left(d+\frac{2(d-1)\lambda_0}{\sqrt d}\right)n
            =2d\rho_d k+O_D(1).
```
In particular $`n=\tau_d\sqrt k+O_D(1)`$, and every extra tie satisfies
```math
P=\sqrt d\,k+b_d+\gamma_d/\sqrt k+O_D(k^{-1}).       \tag{4}
```
For an ordinary tie, the [bounded-tail result](26-ordinary.md)
gives $C(k)=H_d(P)+O(1)$ with $P=\lfloor\theta_d\rfloor$. Thus
```math
P=\sqrt d\,k+b_d^{\rm ord}+O_D(k^{-1}),\qquad
          b_d^{\rm ord}=(d-\sqrt d)/2.                   \tag{5}
```
Ordinary rows of one class in $`[K,2K]`$ are separated by
$\gg_D K$, by subtracting (5) and using
$`\|h\sqrt d\|\gg1/h`$ for positive integers $h$. This proves the
ordinary count.

## 2. A lattice count for the square-root correction

Here we use only (4). On $K\le k\le2K$ write $A=K^{1/4}$,
$x=k/K$, and abbreviate $\alpha=\sqrt d$, $b=b_d$,
$\gamma=\gamma_d$. Choose a positive Pell solution
$p^2-dq^2=1$ with $q\asymp A^3$, using powers of $3+2\sqrt2$
or $2+\sqrt3$. The integer change of coordinates
```math
(P,k)\longmapsto(qP-pk,\ pP-dqk)
```
has determinant $-1$. After translating by $-(qb,pb)$ its value
at a solution of (4) is
```math
A\,L\binom{x}{x^{-1/2}}+O_D(A^{-1}),\qquad
L=\begin{pmatrix}
  -A^3/(p+\alpha q)&\gamma q/A^3\\
   \alpha A^3/(p+\alpha q)&\gamma p/A^3
  \end{pmatrix}.
```
Indeed $p-\alpha q=1/(p+\alpha q)$. The entries of $L$ are
bounded and $\det L=-\gamma\ne0$. Applying $L^{-1}$ leaves a
translated lattice with covolume $1/\gamma$ and minimum separation
bounded below, uniformly in $K$. We need count its points within
$O_D(A^{-1})$ of $(Ax,Ax^{-1/2})$, $1\le x\le2$.

Divide this parameter range into intervals of length at most
$\eta A^{-2/3}$, using a small fixed $`\eta>0`$. In each interval,
Taylor's theorem encloses the points in a parallelogram with
horizontal width $O_D(\eta A^{1/3}+A^{-1})$ and vertical thickness
relative to the tangent $O_D(\eta^2 A^{-1/3}+A^{-1})$.
For small $\eta$ and then large $A$ its area is below half the
lattice covolume. Thus the points in the interval are collinear by
the lattice triangle area bound.

Each line contains $O_D(1)$ points of the entire tube. In fact,
write its equation as $aX+b'Y=h$ with $a^2+(b')^2=1$. The relevant
parameters satisfy
```math
|a x+b'x^{-1/2}-h/A|\ll_D A^{-2}.
```
If $`|b'|<1/3`$, the derivative has absolute value bounded below.
Otherwise the second derivative has fixed sign and absolute value
bounded below. In the second case the set consists of at most two
intervals, each of length $O_D(A^{-1})$ by the second difference
at its endpoints and midpoint. The first case gives an even shorter
interval. Each corresponding curve segment and its $O_D(A^{-1})$
neighborhood have diameter $O_D(1)$, so uniform lattice separation
proves the claim.

This gives $`O_D(A^{2/3})=O_D(K^{1/6})`$ possible pairs $(P,k)$ per
shell. Summing dyadically proves the asserted extra count, uniformly
over all witnesses in (1).

## 3. At most one exceptional row and type in a bounded window

Suppose infinitely many pairs of distinct triples occur with rows
$k,k+h$ at bounded distance. Fix $h$, the two classes and the types
on a subsequence. For each class use the constant $b_d$ in (4) or
$b_d^{\rm ord}$ in (5) as appropriate, denoting it by $B_d$ here.

For the same $d$, the difference of the two numerators converges to
$`\sqrt d\,h`$ plus the difference of the constants. For equal types
this can be an integer only if $h=0$, giving the identical triple.
For opposite types,
```math
b_d-b_d^{\rm ord}=\sqrt d\,\rho_d
```
has a nonzero $\sqrt{5d}$ coefficient in the basis of
$\mathbb Q(\sqrt d,\sqrt5)$, so the limit cannot be integral.

For distinct classes let $h_i$ be the offset of the row for
$i=2,3$, and use the algebraic linear forms
```math
L_i=P_i-\sqrt i\,k-(B_i+\sqrt i\,h_i)w
```
on integer vectors $`(k,P_2,P_3,w)`$ with $w=1$. At an ordinary
tie $`L_i=O_D(k^{-1})`$ and at an extra tie
$`L_i=\gamma_i/\sqrt k+O_{D,h}(k^{-1})`$. When at least one type
is ordinary, the four independent forms $`k,w,L_2,L_3`$ have product
$O_{D,h}(k^{-1/2})$ in absolute value. For two extra ties use
$`k,w,L_2,\gamma_3L_2-\gamma_2L_3`$, with the same bound.
Independence holds since $`\gamma_2>0`$.

The [subspace theorem](11-counting.md), §4, places these
vectors of height $\asymp k$ in finitely many proper rational linear
subspaces. An infinite subsequence in one would give a nontrivial
rational linear relation on $`k,P_2,P_3,1`$. Dividing by $k$ and
passing to the limit forces the coefficients of the first three
coordinates to vanish by independence of $1,\sqrt2,\sqrt3$. The
remaining constant coefficient must vanish as well. This proves
uniqueness. The cutoff supplied by this argument is ineffective.

For the same row and extra class, (4) determines the integer $P$
uniquely for all large $k$, independent of the witness in (1).
Then (2) determines $n$ uniquely. Thus allowing several different
witnesses does not enlarge the union beyond the two graphs in (3).
