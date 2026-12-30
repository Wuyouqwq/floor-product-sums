# XXIV A. A logarithmic correction when the shift can be chosen

For each integer target $M\ge1$, minimize the original total sum
of a nonnegative list giving score at least $M$. Write $E_M$
for the set of shifts $`0<c<1`$ at which at least one minimizer
has score exactly $M$. Let $N_j(Y)$ count $M\le Y$ for which
$E_M$ has $j$ connected components. Include any singleton.
The [component theorem](../inverse/sharp/exact-components.md)
shows $0\le j\le3$. All logarithms are natural.

**Theorem.** With the explicit positive constants below,
```math
\begin{aligned}
 Y-N_0(Y)&=K_*Y^{3/4}-C_*\sqrt Y\log Y+O(\sqrt Y),\\
 N_1(Y)&=K_*Y^{3/4}-(C_*+C_2)\sqrt Y\log Y+O(\sqrt Y),\\
 N_2(Y)&=C_2\sqrt Y\log Y+O(\sqrt Y),\\
 Y^{1/4}(\log Y)^4&\ll N_3(Y)\ll_\epsilon Y^{15/32+\epsilon}.
\end{aligned}                                                     \tag{1}
```
Here $Y-N_0$ may of course be replaced by $\lfloor Y\rfloor-N_0$.
The [known leading coefficient](../inverse/sharp/exact-density.md)
is $`K_*=1.450567136886\ldots`$. The logarithmic correction counts
targets met by two different winning labels. Only some of those
give two intervals. **A switch between two exact labels preserves
the component** unless an inexact winner intervenes. In particular
$`0<C_2<C_*`$. This is a different correction from the term of
order $\sqrt Y$ in [the right-limit count](23-zero.md) where a target
must admit a hit for all sufficiently small positive shifts.

The first three estimates also hold with any prescribed collection
of the generic winning paths, using the corresponding indicators
in the integrals and counting targets with at least one hit in the
first line. No asymptotic equivalent for $N_3$ is asserted.
The proof of the error terms uses the subspace theorem, and the
implicit constants need not be effective.

## 1. The constants and the inputs

Use $`\mathcal I=\{1,2,3,5,6,7\}`$,
$`b_i=(\sqrt i-1)/2,\ L_i=1/\sqrt i,\ \alpha_i=(i-1)/(2i)`$ and
$`(m_2,m_3,m_5,m_6,m_7)=(1,2,3,4,4)`$.
Take independent $Y_i$ uniform on $`[b_i,b_i+L_i]`$.
Read off the successive strict minima of
$`Y_i+\alpha_i\lambda,\ \lambda\ge0`$, using only pieces of
positive length. Equivalently one can stop at $\lambda=4$.
When a variable is fixed below, keep the others independent.

* Fix $`Y_d=b_d+u^2`$. Let $P_d(u)$ be the probability that $d$
  occurs in the path.
* For $`d>e>1`$ fix $`Y_d=b_d+u^2,\ Y_e=b_e+v^2`$.
  Let $`P^*_{de}(u,v)`$ be the probability that both appear, and
  $P^{\rm sep}_{de}(u,v)$ that they appear with at least one
  other winner between them. When restricting paths, intersect
  each event with that restriction.

Then
```math
\begin{aligned}
 K_*&=\frac{2^{9/4}}3\sum_{d\gt 1}m_d
             \int_0^{d^{-1/4}}P_d(u)\,du,\\
 (C_*,C_2)&=\sqrt2\sum_{d\gt e\gt 1} m_e\rho_{de}
     \int_0^{d^{-1/4}}\int_0^{e^{-1/4}}
        (P^*_{de},P^{\rm sep}_{de})(u,v)\,dv\,du,\qquad
 \rho_{de}=\begin{cases}3/\pi^2&d,e\ \text{both even},\\
                         2/\pi^2&\text{otherwise}.
           \end{cases}
\end{aligned}                                                      \tag{2}
```
The factor $m_e$ counts common offsets in the two score formulas.
The choices $`(Y_1,Y_2,Y_3,Y_5,Y_6,Y_7)=(.98,.79,.745,.72,.85,.90)`$
give path $5,3,2,1$, also on an open neighborhood. The pair
$5,2$ is separated and $5,3$ is adjacent. This proves both
strict inequalities for the unrestricted constants.
[Part XXIV B, Section 6](24-pairs.md) gives low-dimensional formulas.
[Certified evaluation](24-constants.md) gives $`C_*=0.00762451383437\ldots`$
and $C_2=0.00005628742576\ldots$.

Write $`C(k)=\binom k2,\ M=C(k)+j,\ 1\le j\le k`$.
Our input from the [all-target theorem](../inverse/all-targets.md),
[descending paths](../inverse/sharp/all-paths.md) and
[integer cells](../inverse/sharp/exact-density.md#2-parametrizing-the-rare-targets)
is as follows. Put $K=\sqrt{2Y}$, $R_0=(1+\sqrt{1+8M})/2$.
Discard $O(K)$ targets, namely the bounded initial range,
$j=1,2,k$, and the bounded offsets from the ordinary endpoints
where a different rule can be needed. There are only $O(1)$
such offsets per $k$, including all selected fixed tails, since
each candidate index is $`\sqrt i\,k+O(1)`$.
For the remaining targets:

1. Label 1 uses $k+1=\lceil R_0\rceil$ ones and misses the target.
   Each other label uses the first integer $p_i$ for which
   $`H_i(p_i)\ge M`$, where $`H_i(in+r)=iC(n)+nr,\ 0\le r<i`$.
   Its normalized price is
   $`(p_i-cn_i)/\sqrt{(1-c)(i-c)}`$, with
   $`n_i=p_i/i+O(\sqrt{R_0})`$ independent of $c$.
   Only label 1 wins beyond $cR_0=4$ by stabilization.
2. Mark a winning label if it has an exact-score minimizer. A winning label
   $`d>1`$ is marked exactly when
   $`\displaystyle M=dC(R)+RU+z,\qquad p_d=dR+U,\quad R\ge1,\quad U\ge20,\quad 0\le z<m_d.                 \qquad\text{(3)}`$
   All variables in (3) are integers. These are blocks of consecutive
   exact scores. The last score in a block can come from a different
   longest partition. The test includes all such ties. At fixed $p_d$
   the expression before adding $z$ decreases by $U$ when
   $U$ increases by $d$, so the representation is unique.
3. The actual winners descend and each generic label has one mark.
   The [switch rule](../inverse/queries.md#all-minimizers-at-a-switch)
   takes the union of neighboring minimizers. Thus the number of
   components is the number of runs of marked labels.

## 2. An algebraic polytope estimate

Here is the discrepancy fact used to keep the error for a **single**
marked label below the logarithmic term. Let
$\gamma\in\mathbb R^s$ have real algebraic entries independent
together with 1 over $\mathbb Q$. Take a fixed finite list of
nonzero real algebraic normal vectors. For any polytope cut out
of the unit cube by half-spaces with these normals, the number of
points $`\{p\gamma\}`$ in the polytope as $p$ runs through $N$
consecutive integers is
```math
N\,\operatorname{vol} + O_\epsilon(N^\epsilon).
                                                   \tag{4}
```
The translations of the faces are arbitrary. The estimate holds
for either boundary convention and for any bounded number of Boolean
operations on these tests. The constant can depend on the fixed
normals and the bound on the number of tests.

**Proof.** For any fixed basis $`v_1,\ldots,v_s`$ of algebraic
vectors, the argument of [Part XI, Section 4](11-counting.md) gives
```math
\|h\cdot\gamma\|\prod_{j=1}^s\max(1,|h\cdot v_j|)
                 \gg_\epsilon |h|^{-\epsilon}
\quad(0\ne h\in\mathbb Z^s).                                  \tag{5}
```
Indeed include a nearest integer $m$ and apply the subspace theorem
to $h\cdot\gamma-m$ and the $s$ forms $h\cdot v_j$.
On any exceptional rational subspace the first form has no
nonzero rational zero. Complete it to a basis of the restricted
forms with a subset of the other forms. The product on the left
of (5) dominates the product of these absolute values. Induct in
a fixed lattice basis of the subspace, absorbing fixed factors
by decreasing the exponent. In dimension one the first form alone
grows linearly. This proves (5).

For a full-dimensional polytope $P$ in a bounded region the
Fourier transform of its indicator satisfies
```math
|\widehat{\mathbf1_P}(h)|
  \ll\sum_{v}\prod_{j=1}^s \max(1,|h\cdot v_j|)^{-1}.            \tag{6}
```
There are finitely many bases $v$, depending only on the normals.
To verify this, on a face with tangent space $V$ project $h$
onto $V$. If the projected length exceeds one, integrate by
parts in its direction within the face, using the divergence theorem.
This bounds the transform by the sum of the boundary transforms
in absolute value divided by $`2\pi|\operatorname{proj}_V h|`$.
For each boundary face choose the unit vector in $V$ perpendicular
to that face as the next $v_j$. The reciprocal projection bound
is at most $`1/\max(1,|h\cdot v_j|)`$, up to the constant already
shown. If the projection has length at most one, use the bounded
face volume and complete the basis orthogonally in $V$. The
successive vectors are algebraic and come from a fixed finite
choice, since face directions depend only on the normals. This
proves (6), starting with the whole polytope.

Thicken and shrink the defining inequalities, including the cube
faces, by distance $N^{-1}$, convolve both indicators in
$\mathbb R^s$ with a smooth probability kernel supported in the
ball of radius $1/(2N)$, then periodize. They bound the torus
count from above and below. The change in volume is $O(N^{-1})$
by finitely many boundary strips. An empty or lower-dimensional
inner set has integral zero, and the same upper argument covers a
lower-dimensional test set. One may count half-open cube boundaries
using the unique representative in the cube. The thickened test
allows extra translates there, which only increases the upper bound.
The Fourier coefficients satisfy (6) times $`O_A((1+|h|/N)^{-A})`$.
Terms with $`|h|>N^3`$ contribute $O(1)$ by choosing $A$ large.

In each remaining basis group frequencies by the dyadic sizes
of $`\max(1,|h\cdot v_j|)`$, with product $D$. By (5), applied
also to differences, the points $h\cdot\gamma\bmod1$ are separated
from zero and one another by $\gg_\delta N^{-3\delta}/D$.
Thus the sum of their reciprocal distances from zero is
$O_\delta(DN^{3\delta}\log(2N))$. The geometric series bound
and (6) cancel $D$. Sum the $O((1+\log N)^s)$ groups and
choose $\delta$ small. This proves (4).

## 3. A single marked label, to order $O(\sqrt Y)$

Fix $`d>1,\ 0\le z<m_d`$. Let $`p=p_d,\ t=p/\sqrt d`$.
For every test (3) put
```math
u=\frac{U-d/2}{\sqrt{2dt}} .
```
In a dyadic range $`N\le p<2N`$ the index condition implies
$U=O(\sqrt N)$. Completing the square gives, uniformly,
```math
t-R_0=b_d+u^2+O(1/N),\qquad
H_d(p)-M=tu^2+O(1).
```
Hence we can use $`0<u<d^{-1/4}`$ at cost $O(1)$ mesh points
per $p$, including the bounded lower cutoff. Indeed
$`H_d(p)-H_d(p-1)=t/\sqrt d+O(1)`$. Replacing the upper target
cut by $`p\le\sqrt d\,K`$ involves $O(1)$ terminal indices.

Put $`x_i=\{p\sqrt{i/d}\}`$ for $i\ne d$. The other indices are
the ceilings of $`\sqrt i(R_0+b_i)`$ outside $O(1/N)$ of integers,
by the formula for $H_i$. Use
```math
r_i=x_i+\sqrt i(b_i-b_d-u^2),\qquad
Y_i-Y_d=(\lceil r_i\rceil-x_i)/\sqrt i,\qquad Y_d=b_d+u^2 .
                                                                  \tag{7}
```
The $O(1/N)$ ambiguities in the ceiling cost $O(1)$ mesh points
per $p$, since each strip in $u^2$ has inverse image of length
$O(N^{-1/2})$ and $u$ has spacing $\sqrt{d/(2t)}$.
Outside them the differences in (7) are the exact intercept
differences at zero. For fixed $x$, the path of the limiting lines
changes with $u$ only at a bounded number of ceiling decisions.

The actual price differences on $0\le\lambda=c R_0\le4$ differ
from the corresponding line differences by $O(N^{-1/2})$, by
Taylor expansion of the prices in Section 1. The derivatives have
the same error relative to the slopes. Remove those $p$ for which
any two different pairwise crossing times, or a crossing and 0 or 4,
are within a sufficiently large constant times $N^{-1/2}$, for
**any** of the boundedly many possible ceiling vectors in (7).
Every such test lies in an affine strip of width $O(N^{-1/2})$
in $x$, with a fixed nonzero algebraic normal, since all slopes
differ and the $`Y_i-Y_d`$ are independent affine coordinates on
each piece. The step vector $(\sqrt{i/d})_{i\ne d}$ satisfies
(4) by the independence of distinct square classes. Thus we have
removed $O(\sqrt N)$ indices, costing $O(N)$ tests. Elsewhere
crossing order, and hence the entire path, agrees with the linear
comparison. Any discarded exceptional targets of Section 1 cost
only $O(K)$ in this count by uniqueness.

Consequently the count at fixed $d,z$, including any prescribed
path restriction, equals
```math
\sum_{p\le\sqrt d\,K}\sqrt{2t/d}
     \int_0^{d^{-1/4}}\mathbf1_{\{d\ \mathrm{wins}\}}(x_p,u)\,du
     +O(K).                                                    \tag{8}
```
The indicator also imposes the selected paths, if any.
Here the integral comes from the mesh with $O(1)$ rounding
error per $p$, using the bounded number of intervals just proved.
For fixed $u$, each path decision in (7) is a Boolean combination
of a bounded number of half-spaces with fixed algebraic normals.
Conditional on this $u$, uniform $x$ gives exactly the independent
uniform intercepts of Section 1. Apply (4) followed by partial
summation with the weight $\sqrt p$ and integration in $u$.
The resulting discrepancy is $O_\epsilon(K^{1/2+\epsilon})$.
The weight sum is $2\sqrt2 K^{3/2}/3+O(\sqrt K)$. Summing over
$d,z$ proves that the number of marked labels with multiplicity
over all the targets is $`K_*Y^{3/4}+O(\sqrt Y)`$.

## 4. From marks to components

For each pair of marked labels $`d>e>1`$, the matrix of the two
factorizations in (3) has determinant twice the difference of the
offsets. [The determinant bound](25-determinant.md) gives $O(K)$
unequal-offset pairs and $o(K)$ triples, even before requiring a
winner. By [the equal-offset estimate](24-pairs.md), each common
offset contributes
```math
2\rho_{de} I_{de}^\circ K\log K +O(K)
```
with $I_{de}^\circ$ the appropriate integral in (2). The converted
coefficient is $`\sqrt2\,\rho_{de} I^\circ_{de}`$ since
$2K\log K=\sqrt{2Y}\log Y+O(\sqrt Y)$.
The same proof preserves any selected paths.

Subtract all pairs once from the mark count to obtain the count
of distinct hit targets up to $O(K)$. For the two-component count
retain only separated pairs. Indeed, with exactly two marks the
only issue is whether another winner intervenes. This proves the
first three lines of (1). More generally, a bounded statistic of
the path and marked set that vanishes on the empty set has the
same expansion. Weight each single by its value on that singleton
and each pair by its value on the pair minus the two singleton
values, evaluating all three on the same path. The error from
higher intersections remains $O(K)$.

For the final line of (1) the discarded targets need care.
In a generic row with $`j\notin\{1,2,k\}`$, three runs force
the full path $7,6,5,3,2,1$, with marks $1,0,1,0,1,0$.
The same holds for a fixed tail or an exceptional offset on these
rows, since the path and switch theorems still apply above the
bounded initial range. The three marked labels all have the
representations used in [Part XXV B](25-determinant.md), including
bounded remainders for fixed tails. The [grouped Fourier estimate](25-grouped.md)
in Part XXV E gives the stated upper bound, using the Subspace
Theorem and the Weil bound. For $j=1,2,k$, three runs need at least
one nonsquare hit, and the target itself has a label-1 representation
of bounded remainder. The two-label bound in Part XXV B gives
$O_\epsilon(Y^{1/4+\epsilon})$ for these cases. The lower bound is
the [eight-factor construction](25-products.md). The
[first two targets](25-two.md) have a separate, sharper law.
