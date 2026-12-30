# Five initial roots and a test for the remaining rows

For $M\ge1$ and rational $0\le c\lt1$, write $S=S_c(M)$ for the
least original sum and $J=F_c(S)$ for the greatest score there.
Use the [compact formula](compact.md). Count an integer square
root as one operation and keep all prices in radical form.

**Theorem.** The [calculator](compact.py) finds $S,J$ with at most
**five** integer square roots at zero shift and **ten** at positive
shift. No further root is needed for the left endpoint at zero.
The caps for $S,J$ at positive shift improve as follows.

| Inputs | Maximum number of roots |
|:---|---:|
| All positive targets | 10 |
| All sufficiently large targets, uniformly in $c$ | 9 |
| All but $O_\epsilon(X^{1/2+\epsilon})$ targets up to $X$, uniformly in $c$ | 8 |
| All but $O(X^{3/4})$ targets up to $X$, uniformly in $c$ | 7 |
| All but $O_\lambda(X^{3/4})$ targets for fixed algebraic $\lambda=kc$ | 6 |

In the last row $C(k)\lt M\le C(k+1)$ with $C(k)=\binom k2$.
One may prescribe a fixed finite set of such $\lambda$.
These are upper bounds for one arithmetic procedure. They make
no assertion of optimality. The last four bounds use the Subspace
Theorem and need not be effective. The calculator needs no
ineffective cutoff.

The calculator first checks whether [larger labels can be
excluded for every shift](prepare.md). This saves further roots,
including at zero. See also [four fixed radicals for the forward
computation and both endpoints](../forward/four-roots.md).

## 1. Row 6 comes from three other rows

Use $\kappa_2=\kappa_3=0,\ \kappa_5=15,\ \kappa_6=60,\ \kappa_7=63$,
and the five indices
```math
 p_i=\left\lceil\frac{i+\sqrt{8iM-\kappa_i}}2\right\rceil
 \qquad(i=2,3,5,6,7,\ i\le k).
```
Take $k=\lfloor(1+\sqrt{8M-7})/2\rfloor$. When $k\ge6$
compute $p_2,p_3$ in the usual way. The following rule uses
only these three integers. Round to a nearest integer for $v$.
```math
 \begin{aligned}
 v&=\left\lfloor\frac{(2p_2-3)(2p_3-3)}{4k}+\frac12\right\rfloor,\qquad
 X=12M-15,\\
 h&=\left\lfloor\frac{v^2+X}{2v}\right\rfloor,\qquad
 \boxed{\ p_6=3+h+[h^2\lt X]\ } .
 \end{aligned}
```
Brackets denote truth values. Only $p_5,p_7$ need separate roots.
This uses a single Newton step, even when $X$ is a square.

Indeed put $t=\sqrt{2M}$. We have $|t-k|\lt1/2$ by the triangular
inequalities, while $p_2-3/2$ and $p_3-3/2$ differ respectively
from $\sqrt2\,t,\sqrt3\,t$ by at most $1/2$. Thus
```math
 |v-\sqrt6\,t|
 \le\frac12+\frac{\sqrt6+\sqrt2+\sqrt3}2\,\frac tk+\frac1{4k}
 \lt3.58.
```
Here $t/k\lt13/12$ and $M\ge16$. In particular $v\gt10$.
Rationalizing gives $\sqrt6\,t-\sqrt X\lt0.56$, so
```math
 0\le\frac{v^2+X}{2v}-\sqrt X
    =\frac{(v-\sqrt X)^2}{2v}\lt\frac{4.14^2}{20}\lt1 .
```
Therefore $h$ is either the floor or the ceiling of $\sqrt X$.
One comparison gives the ceiling. Replacing $X$ by $12M$ gives
the same shortcut for the [unshifted table](../forward/six-rows.md).

## 2. No lengths until the squared prices are close

Use $k\ge64$ and assume we have not stopped at the
[uniform cutoff](nearcritical/line-ties.md). Write $s_i=\sqrt{i-c}$,
$P_1=(k+1)s_1$, and
```math
 P_i=\frac{p_i s_i}i,\qquad
 T_i=\frac{p_i-c n_i}{s_i}
     =P_i-\frac c{s_i}(n_i-p_i/i)
```
for the actual length $n_i$ in each digit row. These are
candidate prices. All short corrections still have to be
considered, even when the corresponding digit row is discarded.

We have $0\le n_i-p_i/i\le4\sqrt k$. The lower bound holds for
any partition. For the upper bound use
$p_i\le i/2+\sqrt{2iM}+1$, so that
```math
 X_i=(2p_i-i)^2-8iM\le8\sqrt7(k+1)+4.
```
In the [length formula](compact.md#1-six-ordinary-prices),
$U\le\max(i-1,(i+\sqrt{\max(X_i,0)})/2)$ and the correction
to length is at most three. Substitution gives the bound.
Also $p_i/i\le k$. Hence
```math
 0\le P_i^2-T_i^2\le 2(p_i/i)c(n_i-p_i/i)\le8ck\sqrt k .       \tag{1}
```
This proves the following test with $P_*^2=\min P_i^2$,
including label 1. Choose any $\sqrt k\le H\le2\sqrt k$.
Keep only digit rows satisfying
```math
 \boxed{\quad P_i^2\le P_*^2+8ckH.\quad}                       \tag{2}
```
An omitted price strictly exceeds an available offer. All ties
are preserved. With $c=a/b$ multiply the squared prices by
$210^2b$ to get integers. In Python $H$ is a power of two
obtained from the bit length of $k$. Equivalently use $H=\sqrt k$
and square once more after subtracting $P_*^2$, with no root
extraction. For each retained digit price one root now supplies
the length and highest score. At zero shift no lengths are needed.

## 3. Why the number of surviving rows falls

For a large row reaching the test, $kc\le4$.
All retained prices $P_i$ differ by $O(k^{-1/2})$ by (2).
With $\lambda=kc$,
```math
 \frac{P_i}{\sqrt{1-c}}=
 \frac{p_i}{\sqrt i}+\alpha_i\lambda+O(1/k),\qquad
 \alpha_i=(1-1/i)/2 .
```
We count surviving **nonpure** labels. If all five survived
infinitely often, put $u_i=p_i/\sqrt i$. Use the five independent
algebraic linear forms in the five integers $p_i$
```math
 u_2,\quad u_3-u_2,\quad
 u_i-u_2-\frac{\alpha_i-\alpha_2}{\alpha_3-\alpha_2}(u_3-u_2)
                  \quad (i=5,6,7).
```
Their sizes are $O(k),O(1)$ and three times $O(k^{-1/2})$,
so their product is $O(k^{-1/2})$. By
[Schmidt's Subspace Theorem, statement 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)
some proper rational subspace contains infinitely many such
points. Dividing by $k$ gives the limit vector
$(\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7)$, whose entries are
rationally independent. This proves the eventual bound of nine.

For $m=3,4$ specified surviving labels use the same elimination
of the two common parameters, leaving $m-2$ independent strips
of width $O(K^{-1/2})$ on a dyadic range $K\le k\lt2K$.
Indeed each $p_i$ is $\lfloor k\sqrt i\rfloor+O(1)$.
For each of the boundedly many integer choices these are strips
in the five fractional parts of $k\sqrt i$ with fixed algebraic
normals and intersection volume $O(K^{-(m-2)/2})$.
[Part XXIV A, equation (4)](../forward/24-count.md#2-an-algebraic-polytope-estimate)
gives at most
```math
 O_\epsilon(K^{1-(m-2)/2}+K^\epsilon)
```
rows. Each row contains $O(K)$ targets. Sum over the finitely
many subsets and dyadic ranges to get the stated bounds.
If $\lambda$ is fixed and algebraic, two retained labels
already give one such strip, proving the last line. The polytope
estimate also allows arbitrary translations of a fixed normal,
so in fact this last conclusion holds for every fixed real
$\lambda$ when considering exact real comparisons.

## 4. Reproducing the two changes

The first example checks row 6 even when the ceiling argument
is very close to an integer. The second checks that the preselection
does not remove a cheapest digit price. Run from [inverse](README.md).

~~~python
from compact import C, ROWS, _digits, _indices, _shortlist, index
from math import isqrt
for M in range(16, 100001):
    k = (1+isqrt(8*M-7))//2
    assert C(k) < M <= C(k+1)
    data = _indices(M, k, tuple(i for i in ROWS if i<=k))
    assert data == {i:index(i,M) for i in ROWS if i<=k}
    if k < 64:
        continue
    a,b = 1,k
    z = [i*b-a for i in range(8)]
    kept = dict(_shortlist(data,k,a,z))
    prices = {1:((k+1)**2*z[1],1)}
    for i,p in data.items():
        n,_ = _digits(i,p,M,True)
        prices[i] = ((p*b-a*n)**2,z[i])
    for i,(x,y) in prices.items():
        if i!=1 and all(x*v <= y*u for u,v in prices.values()):
            assert i in kept
~~~
