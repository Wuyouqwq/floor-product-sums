# How often any positive shift can hit the target exactly

Write $E_M$ for the set of shifts $`0<c<1`$ at which some minimizer of
the [original sum](../all-targets.md) scores **exactly** $M$.
For a fixed shift the [stable equality cases](../tailopt/exact-targets.md)
give
```math
\#\{M\le X:c\in E_M\}
=\left(1+\mathbf1_{c\le1/5}+\mathbf1_{c\le(33-5\sqrt{41})/32}\right)
      \sqrt{2X}+O_c(1).
```
What if the shift can be chosen separately for every target?

**Theorem.** Even with this freedom almost every integer target has
an unattained exact-score infimum. More precisely,
```math
\boxed{\#\{M\le X:E_M\ne\varnothing\}
       \sim K_* X^{3/4},\qquad K_*=1.450567136886\ldots .}
```
The same asymptotic holds if we require exactly one component of $E_M$.
The [second term](../../forward/24-count.md) separates repeated hits
from genuinely disconnected intervals. The [zero-shift comparison](../../forward/23-zero.md)
uses a different quantifier, taking the right limit for each target first.

There is also a formula for a prescribed sequence of positive shifts
$c_M$ with $`c_M\sqrt{2M}\to\lambda\in[0,\infty)`$:
```math
\#\{M\le X:c_M\in E_M\}=K(\lambda)X^{3/4}+o(X^{3/4}).
```
In particular $K(0)=1.419738867251\ldots$. This constant also counts
targets that admit an exact minimizer for **all sufficiently small
positive** shifts, where the neighborhood may depend on $M$.
About $`1-K(0)/K_*=2.12526\%`$ of the targets hit at some shift
cannot be hit at arbitrarily small positive shifts. The ordinary
problem at $c=0$ itself has different ties.

| $\lambda$ | $0$ | $1/4$ | $1/2$ | $1$ | $2$ | $3$ |
|---:|---:|---:|---:|---:|---:|---:|
| $K(\lambda)$ | 1.419739 | 1.178352 | .964614 | .612274 | .167559 | .009390 |

The final part of this curve is particularly simple. For
$\lambda\ge 3(3-\sqrt3)/2$,
```math
K(\lambda)=\frac{2^{5/4}}{18}\,
           (6-2\sqrt2-\lambda)_+^{3/2}.                       \tag{1}
```

## 1. A formula for the constants

Let $`D=\{1,2,3,5,6,7\}`$. Put
```math
b_i=(\sqrt i-1)/2,\quad L_i=1/\sqrt i,\quad
\alpha_i=(i-1)/(2i),\qquad
(m_2,m_3,m_5,m_6,m_7)=(1,2,3,4,4).
```
For each $`d>1`$ in $D$, fix $Y_d=y$ and independently sample
$Y_i$ uniformly on $`[b_i,b_i+L_i]`$ for $i\ne d$. Compare the lines
```math
Y_i+\alpha_i z,\qquad z\ge0 .
```
Write $P_d(y;\lambda)$ for the probability that $d$ wins at
$z=\lambda$ and $`P_d(y;*)`$ for the probability that it wins
**somewhere** on this half-line. The constants are
```math
K(\lambda)=\frac{2^{5/4}}3
   \sum_{d\in D\setminus\{1\}}m_d\int_0^{L_d}
       P_d(b_d+w;\lambda)\,\frac{dw}{\sqrt w}.               \tag{2}
```
Use $`*`$ in place of $\lambda$ for $`K_*`$. Notice the weight
$w^{-1/2}$. Exact targets are a sparse sample. The unweighted
[six-line distribution](../plusone/inverse-switches.md) by itself
would give the wrong measure here.

For explicit probabilities let $`F_i(t)=[(b_i+L_i-t)/L_i]_0^1`$
where the brackets truncate to $`[0,1]`$. Form
```math
A(z)=\prod_{i\lt d} F_i(y+(\alpha_d-\alpha_i)z),\qquad
B(z)=\prod_{i\gt d} F_i(y+(\alpha_d-\alpha_i)z)
```
using labels from $D$. Then
```math
P_d(y;\lambda)=A(\lambda)B(\lambda),\qquad
P_d(y;*)=\int_0^\infty -A'(z)B(z)\,dz .                     \tag{3}
```
In fact the lower labels give an upper limit on $z$ with survival
function $A$. The higher ones give an independent lower limit with
distribution function $B$. The upper limit has no atoms and is
finite because of label 1. This proves (3), including an empty set
of higher labels.

For $\lambda\ge3(3-\sqrt3)/2$ every line of label at least 3 starts
at height at least 1 at that parameter. Only 2 can beat 1.
Its probability is $`(1-b_2-w-\lambda/4)_+`$. Substitution in (2)
gives (1).

## 2. Parametrizing the rare targets

Write $C(k)=\binom k2$, $M=C(k)+j$ with $1\le j\le k$.
Use the [all-target formula](../all-targets.md). We may discard
$j=1,2,k$, the bounded initial range, and all targets admitting
any selected fixed tail outside label 1. There are only $O(1)$
of these per $k$ since each index is $`\sqrt d\,k+O(1)`$ and each
fixed tail needs $M-H_d(p)$ in a bounded set. Here
$H_d(dn+r)=dC(n)+nr$ for $`0\le r<d`$. The only possible hits
left come from integer tests.

Fix the label $`d>1`$ and its index $p$. Use the notation
```math
p=dR+U,\qquad
D_p(U)=d C(R)+RU=\frac{p(p-d)-U(U-d)}{2d}.
```
As in the [longest-word table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint),
$R$ refers to the quotient determined by the length, not necessarily
the number of main entries. Up to $O(1)$ exceptions per $p$, the
targets admitting an exact list at the best length of that test are
```math
M=D_p(U)+a,\qquad
0\le a\lt m_d,\quad U\equiv p\pmod d,\quad
H_d(p-1)\lt M\le H_d(p).                                       \tag{4}
```
We take $U\ge20$ and $R\ge1$. For large $p$ the index condition
forces $U=O(\sqrt p)$, so $R$ is then large.

Here is why the multiplicities $m_d$ count **targets**. At a fixed
cell $(R,U)$ the baseline hits $D_p(U)$. The positive remainders
of the length rule give the next $0,0,1,2,2$ consecutive hits in
row order. In every row except 2 there is one more hit, the extra
word at the lowest bonus of the next cell $(R+1,U-d)$. Indeed
$`D_p(U-d)-D_p(U)=U-d`$, so its score is one above the preceding
sequence. These are all possibilities by that table. For large $U$
these blocks are disjoint. Any bounded-$U$ terms cost only $O(1)$
targets per index. We may also discard the bounded offsets from
$H_d(p-1)$ where the lookup might use a tail or the previous index.

The number counted more than once because two different integer
labels both hit is $O_\epsilon(X^{1/2+\epsilon})$. This is the
[two-label estimate](exact-components.md#5-how-many-targets-have-a-hit),
which does not require separate connected components. In particular
we may add the contributions from each label. It also justifies
the statement for a single component.

## 3. Averaging at fixed label

Put $t=p/\sqrt d$ and $R_0=(1+\sqrt{1+8M})/2$. Along (4),
```math
t-R_0=b_d+w+O(t^{-1/2}),\qquad
w=\frac{U^2}{2dt}.
```
The index condition has limiting range $`0<w<L_d`$. Indeed
$H_d(p)-M=tw+O(\sqrt t)$ and $`H_d(p)-H_d(p-1)=t/\sqrt d+O(1)`$.
Use the mesh variable $v=U/\sqrt{2dt}=\sqrt w$. Its step is
$\sqrt{d/(2t)}$, independent of the residue that starts the mesh.
The shift of the mesh endpoints by $o(1)$ in $v$ changes the final
answer by $o(X^{3/4})$. The same holds for replacing $M\le X$
by $p\le\sqrt{2dX}$, since only $O(1)$ terminal indices change.

For $i\ne d$, away from the integer boundaries, the chosen index
is $`\lceil\sqrt i(R_0+b_i)\rceil`$ since
$H_i(q)=q(q-i)/(2i)+O(1)$. This includes $i=1$. Its intercept
relative to $R_0$ is, up to $o(1)$,
```math
Y_i=b_i+\frac{\lceil z_i\rceil-z_i}{\sqrt i},\qquad
z_i=p\sqrt{i/d}+\sqrt i(b_i-b_d-v^2).
```
For fixed $v$ the residues of $p\sqrt{i/d}$ are jointly uniform
in the limit. Indeed the numbers $\sqrt{i/d}$ for the other five
indices have distinct nontrivial square classes and are linearly
independent with 1 over the rationals. The translation depending
on $v$ preserves uniform measure. Thus we get exactly the independent
uniform variables of Section 1, with $`Y_d=b_d+v^2`$.

For precision, average over $p$ with weight $\sqrt t$ and over $v$
with its mesh width. For a product of a continuous function of
the five residues and one of $v$, this is weighted equidistribution
by partial summation and ordinary Riemann sums. Approximation by
finite sums of products gives convergence for continuous functions
and hence for sets of boundary measure zero. The integer boundaries,
ties at a prescribed parameter and coincidences of two crossing
parameters have measure zero. To see this, fix $v$ and vary the
independent continuous intercepts. Consequently the same limits
hold for the discontinuous choices of indices and winners here.

In normalized units, at $c=z/R_0$ the six prices minus $R_0$ are
```math
Y_i+\alpha_i z+o(1)
```
uniformly for bounded $z$. This follows by expanding the
[integer prices](../all-targets.md#1-the-formula-for-m66)
with lengths $p_i/i+O(\sqrt t)$. The error in the length has this
size by the bound on $U$ and the bounded middle words. From $z=4$
onwards the [stable rule](../stable-formula.md) gives only pure ones
for the targets retained here. The limiting lines with $`i>1`$ are
also above 1 at $z=4$. Away from the measure-zero boundaries just
described, a line either wins strictly on some open interval or
misses the minimum by a positive amount on the entire compact
interval. This proves convergence of the indicator of ever winning.
It also handles prescribed $`c_M R_0\to\lambda`$ and the right limit
at zero.

Finally the mesh density in $w$ is $`\sqrt{t/(2d)}\,dw/\sqrt w`$.
Since
```math
\sum_{p\le\sqrt{2dX}}\sqrt{\frac{p}{2d\sqrt d}}
    \sim \frac{2^{5/4}}{3}X^{3/4},
```
multiplying by the number $m_d$ of target offsets and integrating
the winning probability proves (2).

## 4. Certified evaluation

The constants in (2) for algebraic $\lambda$, and $`K_*`$, are algebraic.
The breakpoints of each truncated factor as functions of $z$ are
affine in $w$. Split the $w$ interval wherever their order changes,
including crossings of zero, or at the fixed parameter for a point
query. Within each resulting cell the probability is a polynomial
of degree at most five in $w$. Indeed the integrand in (3) has
total degree at most four in $z,w$ on each strip and its limits
are affine in $w$. The formula extends to the ends of the cells
by continuity.

Here is a rational enclosure with Python 3.10 or later. Round all
competitors' intercepts upwards for an upper bound, and the fixed
label's base $b_d$ downwards, extending the integral to the larger
upper limit $L_d$. Couple using the same uniform quantiles to see
that this can only increase either winning probability. Reverse the
rounding for a lower bound. Within a cell interpolate the probability
at six rational points. Integrate each monomial against $dw/\sqrt w$
and round only the resulting endpoint radicals outwards.

The two integer columns after the parameter enclose $10^{12}K$.
In the first row they are 1450567136886 and 1450567136887.
In the second they are 1419738867251 and 1419738867252.
The final column is just the numerical width of the enclosure.

~~~python
from fractions import Fraction as F
from math import isqrt, prod
from itertools import combinations

rows = (1,2,3,5,6,7)
m = {2:1,3:2,5:3,6:4,7:4}
a = {i:F(i-1, 2*i) for i in rows}
S = 10**18

def bound(x, side):
    return F(isqrt((x.numerator*S*S)//x.denominator)+side, S)

def multiply(P,Q):
    R = [F(0)]*(len(P)+len(Q)-1)
    for j,u in enumerate(P):
        for h,v in enumerate(Q):
            R[j+h] += u*v
    return R

def integral(d, hi, lam):
    B = {i:(bound(F(i),hi)-1)/2 for i in rows}
    L = {i:bound(F(1,i),hi) for i in rows}
    B[d] = (bound(F(d),1-hi)-1)/2
    # Pure ones have exactly the interval [0,1].
    B[1], L[1] = F(0), F(1)
    delta = {i:a[d]-a[i] for i in rows if i != d}
    # Breakpoints in lambda are affine in w, with y=B[d]+w.
    lines = [(F(0),F(0))]
    for i,h in delta.items():
        for b in (B[i],B[i]+L[i]):
            lines.append(((b-B[d])/h,-1/h))
    if lam is None:
        cuts = [(u-v)/(s-r) for (u,r),(v,s) in combinations(lines,2) if r != s]
    else:
        cuts = [(lam-u)/r for u,r in lines if r]
    edges = sorted({F(0), L[d], *(x for x in cuts if 0<x<L[d])})

    def probability(w):
        P = {i:((B[i]+L[i]-B[d]-w)/h2,-delta[i]/h2)
             for i,h2 in L.items() if i != d}
        if lam is not None:
            return prod(max(F(0), min(F(1), u+v*lam)) for u,v in P.values())
        ts = sorted({F(0), *(u+v*w for u,v in lines if u+v*w>0)})
        val = F(0)
        for left,right in zip(ts,ts[1:]):
            mid = (left+right)/2
            low, high = [F(1)], [F(1)]
            for i,(u,v) in P.items():
                if u+v*mid <= 0:
                    break
                if u+v*mid < 1:
                    if i<d:
                        low = multiply(low, [u,v])
                    else:
                        high = multiply(high, [u,v])
            else:
                if len(low)>1:
                    D = [-i*x for i,x in enumerate(low) if i]
                    val += sum(x*(right**j-left**j)/j
                               for j,x in enumerate(multiply(high,D),1))
        return val

    total = F(0)
    for l,r in zip(edges,edges[1:]):
        xs = [l+(r-l)*i/5 for i in range(6)]
        coef = [F(0)]*6
        for x in xs:
            Y = [probability(x)]
            for z in xs:
                if z != x:
                    Y = multiply(Y, [-z/(x-z),1/(x-z)])
            coef = [c+y for c,y in zip(coef,Y)]
        for x,sgn in [(r,1),(l,-1)]:
            q = sgn*sum(2*c*x**j/(2*j+1) for j,c in enumerate(coef))
            total += q*bound(x, hi if q>=0 else 1-hi)
    return total

def K(lam,hi):
    D = F(isqrt(isqrt(32*S**4))+hi,3*S)
    return D*sum(m[d]*integral(d,hi,lam) for d in m)

for lam in (None,F(0),F(1,4),F(1,2),F(1),F(2),F(3)):
    lower,upper = K(lam,0),K(lam,1)
    print(lam,lower*10**12//1,-(-upper*10**12//1),float(upper-lower))
~~~
