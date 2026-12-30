# Two scales in the error from using only six pairs

Let $E_c(M)=(U_c(M)-S_c(M))/\sqrt{1-c}$ be the normalized excess sum
from using [six elementary pairs](six-pairs.md). This error is
[less than 0.297](pair-error.md). Here we study its distribution
when the shift decreases with the target.

Take positive $c_M$ with $c_M\sqrt{2M}\to\lambda\in[0,\infty)$.
Write $E(M)=E_{c_M}(M)$. Two different counts govern this error.

* For $X^{3/4}$ as the counting scale, the positive errors have
  **five possible limiting sizes after division by $c_M$**.
* For $\sqrt X$ as the counting scale, a second population gives
  errors of order one. It accounts for the entire leading term of
  the sum of all errors.

For instance at $\lambda=0$, the number of positive errors through
$X$ is asymptotic to $0.05151665\ldots X^{3/4}$, whereas their sum
is asymptotic to $0.05415809\ldots\sqrt X$. Setting $c=0$ exactly
gives only $0.84129124\ldots\sqrt X$ positive errors, with the
same leading term for the sum. Thus an arbitrarily small positive
shift can change the **order of the count**.

## 1. The frequent small errors

Use the five rows $(d,z,\ell)$ of the
[table of required values](required-values.md#2-five-kinds-of-exceptional-steps).
For any bounded continuous function $f$ on $[0,\infty)$,
```math
\lim_{X\to\infty} X^{-3/4}
\sum_{\substack{M\le X\\E(M)\gt0}} f(E(M)/c_M)
=\sum_{(d,z,\ell)} K_d(\lambda) f(\ell/\sqrt d).
\tag{1}
```
The [integrals for $K_d$](required-values.md#3-the-leading-constants)
do not include a multiplicity. Thus the possible atoms are
$1/\sqrt5,2/\sqrt6,1/\sqrt6,2/\sqrt7,1/\sqrt7$.
Some weights can vanish. Taking $f=1$ counts the targets where the
pairs are insufficient. Allowing **any two values** changes that
count by $O(\sqrt X)$ at most, uniformly in the chosen shifts.

Indeed, set aside a set $\mathcal B$ of targets within a fixed
bounded distance of the pair endpoints $H_d(p)$ in the six labels,
including the triangular numbers. A bound of 200 points, together
with any bounded initial range needed for the word table, suffices.
This set contains $O(\sqrt X)$ targets up to $X$. Outside it, at
each winning price there is a minimizing pair unless the digit
correction in the table is required. At a switch take the union.
This proves the assertion on arbitrary two-value lists. When a
correction is needed, the reference pair in the winning label
costs exactly $\ell c_M/\sqrt{(1-c_M)(d-c_M)}$ more in normalized
units. Another label might undercut this pair. However, on the
mesh giving the [single-label integral](sharp/exact-density.md#3-averaging-at-fixed-label),
the limiting winning price has a strictly positive gap to the
other labels almost surely. Restricting to a gap above $\epsilon$
and then sending $\epsilon$ to zero therefore proves (1).
For every target outside $\mathcal B$ the error is bounded by
$O(c_M)$ and there are only $O(X^{3/4})$ positive ones.

## 2. Errors bounded away from zero

Here are explicit constants for a second limit. Write
```math
D=\{1,2,3,5,6,7\},\quad b_i=(\sqrt i-1)/2+\lambda(i-1)/(2i),
\qquad L_i=1/\sqrt i .
```
Independently sample $Y_i$ uniformly on $[b_i,b_i+L_i]$.
Set $z=\sqrt{10}$. Each entry in the table gives one offset $\delta$,
and a bracketed exponent denotes **how many times to use it**.

| Label $d$ | Offsets $\delta$ |
|---:|---|
| 1 | $\min(2/3+3\lambda/8,13/\sqrt5-5)$, $\min(5/6+3\lambda/8,4\sqrt5-8)$ |
| 2 | $17z/5-10$, $(6z-18)^{[2]}$, $5z-15$, $22z/5-13$ |
| 3 | $(1/2)^{[3]}$, $7\sqrt2-9$ |
| 5 | $0$, $(1/4)^{[4]}$, $(1/2)^{[3]}$, $(3z-9)^{[2]}$, $(4z-12)^{[2]}$ |
| 6 | $0^{[7]}$, $(2/5)^{[5]}$ |
| 7 | $0^{[8]}$ |

For each entry put
```math
u=b_d+\delta L_d,\qquad
Z_{d,\delta}=\left(\min\{b_d+L_d,\min_{i\ne d}Y_i\}-u\right)_+ .
```
For any continuous $f$ vanishing in a neighborhood of zero,
```math
\lim_{X\to\infty} X^{-1/2}\sum_{M\le X}f(E(M))
=\sum_{d,\delta}\sqrt{2/d}\ \mathbb E f(Z_{d,\delta}).
\tag{2}
```
Equivalently, at every continuity point $y\gt0$, the count with
$E(M)\gt y$ divided by $\sqrt X$ tends to
```math
C_\lambda(y)=\sum_{d,\delta}\sqrt{2/d}\,
 [y\lt(1-\delta)L_d]\prod_{i\ne d}
 \left[\frac{b_i+L_i-u-y}{L_i}\right]_0^1 .
\tag{3}
```
The brackets with subscripts mean clipping to $[0,1]$.
The restriction to continuity points matters when the same-label
pair creates a point mass.

**Proof.** Use $r_0=\sqrt{2M}+1/2$ as origin for normalized prices.
Within $\mathcal B$ consider targets $M=H_d(p)+h$ with $h$ bounded
and $p$ in one fixed residue modulo $d$. Different labels account
for the same target only $o(\sqrt X)$ times. Indeed the second
index would have to equal an irrational multiple of the first
plus a fixed constant up to $O(1/p)$, which has density zero.
So one may use one such residue at a time.

If $h\le0$, the same-index pair already qualifies. If $h\gt3$,
the first available index is the next one and bounded corrections
at $p$ cannot suffice. In either case the price difference tends
to zero. The remaining offsets are exactly the
[ordinary table](../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md)
with one entry for each positive $h$ reached, including zero
offset bonuses. In particular at $d=2$ an increment of three
with even $p$ also covers increment two. For label 1, combine
the two odd-index row 4 constructions with the stable tails,
as in [the sharp error calculation](pair-error.md#4-the-two-corners-in-the-limiting-error).

At a listed case the reference index is $p+1$, giving normalized
price $r_0+b_d+L_d+o(1)$. The cheaper correction costs
$r_0+b_d+\delta L_d+o(1)$ by the same expansion, since only the
main count is unbounded. For label 1 the offset already includes
the change in slope. For each other label $i$ the first index
is $\lceil\sqrt{2iM}+i/2\rceil$ and the length differs from this
index divided by $i$ by $O(M^{1/4})$. Its normalized price relative
to $r_0$ consequently has limiting law $Y_i$. These variables
are jointly independent in the limit, by equidistribution of the
phases with steps $\sqrt{di}$. Away from a vanishing proportion
of targets these other rows have no correction of order one.
The difference of the two minima therefore has law $Z_{d,\delta}$.
Each residue contributes $\sqrt{2X/d}+O(1)$ indices.
This proves (2) and (3). In fact (2) holds with the sum restricted
to $\mathcal B$ for any continuous $f$ with $f(0)=0$, by the
bounded size of $\mathcal B$ on this scale and the uniform error bound.

## 3. A change at the square-root moment

Put
```math
B_q=\sum_{d,\delta}\sqrt{2/d}\ \mathbb E Z_{d,\delta}^q,\qquad
A_q=\frac{3}{3-2q}
\left(\frac{\lambda}{\sqrt2}\right)^q
\sum_{(d,z,\ell)} K_d(\lambda)(\ell/\sqrt d)^q .
```
Use $A_q$ only for $0\lt q\le1/2$. The two sums give
```math
\sum_{M\le X} E(M)^q=
\begin{cases}
(A_q+o(1))X^{3/4-q/2}&0\lt q\lt1/2,\\
(A_q+B_q+o(1))\sqrt X&q=1/2,\\
(B_q+o(1))\sqrt X&q\gt1/2 .
\end{cases}
```
The first line is a limit on the given scale, which can be zero.
For the terms in $\mathcal B$ apply (2) in its restricted form.
Outside $\mathcal B$ the ratios in (1) are bounded. Apply (1)
with the power function truncated beyond that bound, then use
partial summation with weight $M^{-q/2}$. The factor $3/(3-2q)$
comes from integrating this weight against $d(M^{3/4})$.
For $q\gt1/2$ the bound on the number of small errors and
$c_M=O(M^{-1/2})$ already give $o(\sqrt X)$ by dyadic summation.
The argument also covers $\lambda=0$ by bounding the tail using
$c_M\le\epsilon/\sqrt M$.

## 4. The mean can fall and then rise

The first column of results below is $C_\lambda(0+)$, which counts
the positive part of the limiting distribution **on the second
scale only**. The second is $B_1=\int_0^\infty C_\lambda(y)\,dy$.
The first row agrees with the [ordinary calculation](../../01-bounds/error-distribution.md).

| $\lambda$ | $C_\lambda(0+)$ | $B_1$ |
|---:|---:|---:|
| 0 | .84129124 | .05415809 |
| .25 | .60726304 | .03668982 |
| .5 | .52104620 | .03051054 |
| .75 | .62247609 | .04599456 |
| 1 | .82821540 | .07467221 |
| 2 | 2.14075695 | .23822378 |
| 3 | 2.82842712 | .33849122 |
| 4 | 2.82842712 | .34217088 |

For $\lambda\ge6-2\sqrt2$ only the two stable gains contribute.
The following short numerical reproduction splits each polynomial
at its clipping points. The five-point quadrature integrates a
polynomial of degree at most five exactly before floating-point rounding.

~~~python
from math import sqrt,prod
def laws(lam):
    D=(1,2,3,5,6,7)
    b={i:(sqrt(i)-1)/2+lam*(i-1)/(2*i) for i in D}
    z=sqrt(10)
    cells={
        1:[min(2/3+3*lam/8,13/sqrt(5)-5),min(5/6+3*lam/8,4*sqrt(5)-8)],
        2:[17*z/5-10,6*z-18,6*z-18,5*z-15,22*z/5-13],
        3:[.5,.5,.5,7*sqrt(2)-9],
        5:[0]+[.25]*4+[.5]*3+[3*z-9]*2+[4*z-12]*2,
        6:[0]*7+[.4]*5,
        7:[0]*8}
    for d in D:
        for delta in cells[d]:
            u=b[d]+delta/sqrt(d)
            cap=b[d]+1/sqrt(d)-u
            def f(t,d=d,u=u):
                return sqrt(2/d)*prod(min(1,max(0,1-(u+t-b[i])*sqrt(i)))
                                     for i in D if i!=d)
            yield f,cap,{v-u for i in D if i!=d for v in (b[i],b[i]+1/sqrt(i))}
def stats(lam):
    p=mass=0.
    for f,cap,edges in laws(lam):
        p+=f(0)
        a=sorted({0,cap}|{x for x in edges if 0<x<cap})
        for x,y in zip(a,a[1:]):
            mass+=(y-x)*sum(w*f(x+(y-x)*j/4)
                            for j,w in enumerate([7,32,12,32,7]))/90
    return p,mass
for lam in (0,.25,.5,.75,1,2,3,4):
    print(lam,*('%.10f'%x for x in stats(lam)))
~~~
