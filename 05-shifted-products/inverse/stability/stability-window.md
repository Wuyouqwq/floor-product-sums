# The last competitors to the stable formula

Use normalized coordinates. Write

```math
f(v)=\lfloor(1-c)v+c\rfloor,\qquad
\delta=\frac{c}{1-c},\qquad
a_0=0,\qquad a_j=j+(j-1)\delta\quad(j\ge1).
```

Let $\widehat F_c(t)$ be the maximum of $`B=\sum_{i<j} f(y_i y_j)`$
over finite positive vectors of sum $T\le t$, allowing the empty vector.
For any tail put

```math
b_i=f(y_i),\quad e_i=y_i-b_i,\quad
A=\sum_i b_i,\quad E=\sum_i e_i,\quad K=B-C(A),
\qquad C(x)=x(x-1)/2.
```

Define $`P_c(u)=\max_{E\le u}K`$ for $`0\le u<1`$. Appending $k-A$
ones, when possible, gives score $C(k)+K$ at cost $k+E$.
Let $k_0(c)$ be the least nonnegative integer such that
$`\widehat F_c(k+u)=C(k)+P_c(u)`$ for every integer $k\ge k_0(c)$
and every $`0\le u<1`$.

## Theorem

Put
```math
L=6-2\sqrt2,\qquad
L_3=\tfrac32(3-\sqrt3),\qquad
q=\sqrt{a_2},\qquad v=\sqrt{a_3}.
```
For every fixed $`\eta>0`$ and all sufficiently small $`c>0`$, uniformly
in $ck\ge L_3+\eta$ and $`0\le u<1`$,
```math
\boxed{\displaystyle
\widehat F_c(k+u)=
\max\left\{ C(k)+P_c(u),\
  \max_{\substack{n,\ell\ge0\ \mathrm{integers}\\
                    nq+\ell/q\le k+u}}
                 n(n+\ell-1)\right\}.} \tag{1}
```

The second term uses $n$ copies of $q$ and $\ell$ copies of $1/q$.
For some fixed $`\rho>0`$, the same conclusion extends to
$ck\ge L_3-\rho$ upon including a third term in the maximum,
```math
\max_{\substack{n,\ell,m\ge0\ \mathrm{integers}\\
              nv+(\ell+m a_2)/v\le k+u}}
\bigl\{3C(n)+n(\ell+2m)+C(m)\bigr\}. \tag{1a}
```
These coordinates are $v,1/v,a_2/v$. The boundary $L_3$ in (1)
is sharp. For every fixed $`0<\lambda<L_3`$ there are arbitrarily
large $k$ with $c=\lambda/k$ and some $u$ where (1a) strictly
beats both terms in (1). These results concern the maximum and
give a maximizing construction without classifying ties.

Moreover, writing $\Gamma=(35\sqrt2-49)/4$,

```math
\boxed{\displaystyle
\limsup_{c\downarrow0}\left(k_0(c)-\frac Lc\right)
=1+\frac{4(\Gamma-3)}{L}
=-2.626757375\ldots .} \tag{2}
```

In particular, for all sufficiently small $c$, the stable formula
holds throughout $k\ge L/c$. The proof of (1) and the upper bound in
(2) is independent of a sharp bound on $P_c$. The matching lower bound
uses the [separate tail result](../maxgain/two-point-bound.md) $P_c(u)\le2$.

## 1. Preliminary facts

We first record a crude uniform bound to justify the first construction
in (1), independently of the sharp tail analysis. For $`E<1`$ we have
$`b_i=\lfloor y_i\rfloor`$, and

```math
K=\sum_{i\lt j}g_{ij}-\sum_i C(b_i),\qquad
g_{ij}=f(y_i y_j)-b_i b_j
\le b_i e_j+b_j e_i+e_i e_j .
```

Suppose $`K>0`$. Delete any vertex with $`\sum_{j\ne i}g_{ij}\le C(b_i)`$
until none remains. This preserves or increases $K$ and does not
increase $E$. Let $m=\max b_i$ and let $n_j$ count entries of class
$b_i=j$. Necessarily $m\ge1$. For $j\ge1$ with $`n_j>0`$, take the
vertex of that class with smallest $e_i=v$. Its positive incident
gains contain $h=1+C(j)$ units. Select exactly $h$ units, using a set
$N$ of at most $h$ neighbors, $a$ of them in class $j$. Then

```math
h\le (j+v)\sum_{s\in N}e_s+v\sum_{s\in N} b_s
 \lt  (j+v)(1-(n_j-a)v)+v\sum_{s\in N}b_s.
```

Since $h\ge j$, this implies $`v>0`$. Expanding and using $`n_jv<1`$
gives

```math
(h-j)n_j\le (h-j)/v
 \lt 1+\sum_{s\in N}b_s-j(n_j-a)
 \le 1+h\max(m,2j)-jn_j .
```

Thus $n_j\le\max(m,2j)$. On summing the bound on $g_{ij}$,

```math
2K\lt 1+\sum_{j\ge1} j(3-j)n_j .
```

If $m\ge7$, the right side is at most $1+4m+m(3-m)\le1$,
a contradiction. Hence $m\le6$, and the multiplicities above give
$A\le\sum_{j=1}^6j\max(6,2j)=190$. They also bound $K$ absolutely.
Since $K$ is integral, the maximum defining $P_c(u)$ exists, and for
every $k\ge190$ the first construction in (1) is feasible. This
argument needs no merger of two small entries.

For the full problem choose a maximizer of minimum sum. Existence
follows by fixing a graph of nonnegative integer edge requirements
with sum $B$, deleting isolated vertices, and minimizing on the closed
feasible set at the given budget. There are finitely many such graphs
up to relabeling, since $B\le t^2/2$ and at most $2B$ vertices remain.
In the variables $\log y_i$, each positive requirement $m_{ij}$
is a linear constraint with right side $`\log a_{m_{ij}}`$.
Minimizing $`\sum_i\exp(\log y_i)`$ on this polyhedron gives nonnegative
edge weights, supported on tight edges $`y_i y_j=a_{m_{ij}}`$, whose
sum at vertex $i$ equals $y_i$. This is the multiplier condition,
with strict feasibility obtained by taking all coordinates large.
In particular, if a set has no internal tight edge, its mass is at
most the mass of the vertices outside it that can meet it tightly.

## 2. Limiting supports

Consider any sequence with $c\to0$, $k\to\infty$,
$`ck\to\lambda\in[L_3,\infty]`$, and a strict improvement over the
first term of (1). Take a minimum-sum maximizer in each instance.
Write $`r_{ij}=y_i y_j-f(y_i y_j)\ge0`$. We have

```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt j}r_{ij}
\le (k+1)^2-k(k-1)=3k+1,\qquad T=k+O(1). \tag{3}
```

The mass distributions $`\mu_k=T^{-1}\sum_i y_i\,\delta_{y_i}`$
are tight, since their first moments are bounded by $D/T$.
Pass to a weakly convergent subsequence with limit $\mu$.
The mass of entries below $1$ is $O(\sqrt{k})$, as its square is
at most $D$. Thus $\mu$ is supported on $`[1,\infty)`$.

Any two support points, including two copies of the same point,
have integral product. Indeed, otherwise there are neighborhoods on
which $`r_{ij}/(y_i y_j)`$ is bounded below by a positive constant,
since $f(v)\le\lfloor v\rfloor$. Independent mass samples hit
these neighborhoods with positive limiting probability, while
coincident indices have probability $`\sum_i y_i^2/T^2=O(1/k)`$.
This contradicts (3). In particular each support point is a square
root of an integer.

Let $\sqrt d$ be the smallest support point. If $d\ge2$, using
$v'-f(v')\ge c(v'-1)$ for $v'\ge1$ on pairs of entries at least
$\sqrt d-\epsilon$, and then letting $\epsilon\downarrow0$, gives
```math
3\ge\liminf D/T\ge
\int y\,d\mu(y)+\lambda(1-1/d)
\ge\sqrt d+\lambda(1-1/d). \tag{4}
```
Here the first moment bound follows by lower semicontinuity.
Thus $d\le3$. If $d=3$ then $\lambda=L_3$, $\mu$ is concentrated
at $\sqrt3$, and $D/T\to3$. If $d=2$ then $\lambda\le L$,
and when $\lambda=L$ we again have concentration at the smallest
point and $D/T\to3$. In either case all support points are
integer multiples of $\sqrt d$, since $`\sqrt d\,y`$ and $y^2$
are integers and $d$ is squarefree.

## 3. Excluding support containing 1

Suppose $d=1$, so the support is integral. Set
$`\alpha=\mu(\{1\})>0`$ and $p=1-\alpha$.

### A positive density of exact ones

We first show that $N_1\gg k$ exact ones are impossible.
In that case $D\ge2N_1 E$, with $`b_i,e_i,A,E,K`$ defined for the
whole vector as in the introduction. Hence $E=O(1)$.
Pass to a subsequence with $r=k-A$ a fixed nonnegative integer.
For $r=0$, $E\le u$ contradicts strict improvement. Otherwise
$r\ge1$ and $`E<r+1`$.

If $p=0$, the mass in $`[1,1.1)`$ is $(1-o(1))T$. Every entry
in $(1,1.1)$ has no tight edge to $`[1,1.1)`$, so their mass is
$o(k)$ by the multiplier condition. Then the entire nonunit
mass is $o(k)$. Edges incident to ones have $g_{ij}=0$, and
summing $`g_{ij}\le b_i e_j+b_j e_i+e_i e_j`$ on remaining edges
gives $K\le o(k)$, whereas $C(k)-C(A)=rk+O(1)$.

For $`p>0`$, call entries with $1\le b_i\le k^{1/6}$ and
$e_i\le k^{-2/3}$ typical. The total exceptional mass $W$ is
$o(k)$. Indeed, entries with $b_i=0$ have mass at most $E$,
large $b_i$ are controlled by $\sum y_i^2=O(k)$, and only
$O(k^{2/3})$ entries can have large $e_i$, so Cauchy-Schwarz applies.
Typical pairs satisfy $g_{ij}\le0$. Also,
```math
\sum_{\rm typical} e_i
\ge \delta\sum_{\rm typical}(b_i-1)\ge\kappa
```
for some fixed $`0<\kappa<1`$, since $`\liminf ck>0`$ and typical
entries near integers at least $2$ carry a positive mass fraction.
For any typical nonunit $i$ its total gain against exceptional
entries is at most
```math
\left\lfloor b_i(r+1-\kappa)+e_i W\right\rfloor
\le r b_i+C(b_i)+e_i W/\kappa .
```
Indeed $\lfloor m-m\kappa+x\rfloor\le m-1+x/\kappa$ for integer
$m\ge1$ and $x\ge0$, by separating $`x<\kappa`$ and $x\ge\kappa$,
and $m-1\le C(m)$. The exceptional pairs contribute at most
$O(EW)=o(k)$. Since exact ones have zero gain, summation yields
$`K\le r(A-N_1)+o(k)<C(k)-C(A)`$, a contradiction.

### Choosing an anchor when exact ones are sparse

We may now assume $N_1=o(k)$. The multiplier condition applied
to $(1,1.1)$ as above shows $\alpha\le p$, so $p\ge1/2$.
Moreover $`\lambda<\infty`$, by the positive loss $c(v'-1)$ on
the positive mass fraction of pairs near integers at least $2$.

The entries in $`[1,1.1)`$ number $(\alpha+o(1))k$, and their
total excess above $1$ is $O(1)$, by their internal losses
$`y_i y_j-1`$. By averaging this excess multiplied by $k$ together
with the sum of incident losses, choose an anchor $t$ in the larger
half of this group by size, with
```math
t=1+O(1/k),\qquad \sum_i(t y_i-f(t y_i))=O(1).
```
The diagonal term for the anchor adds only $O(1)$. Redefine
$`b_i=f(t y_i)`$, $`e_i=t y_i-b_i`$, $`A=\sum_i b_i`$, $`E=\sum_i e_i`$.
Write $k(t-1)\to h\ge0$ and $k-A=r\in\mathbb Z$ fixed on a
subsequence. Then $E\le r+1+h+o(1)$.
Use the same typical cutoffs as above. Again the exceptional
mass is $o(k)$, and for each fixed $j$ the number of typical
entries with $b_i=j$, divided by $k$, tends to
$\alpha_j/j$ where $`\alpha_j=\mu(\{j\})`$. In particular
$\alpha_1=\alpha$.

For two typical entries, $`y_i y_j\le(b_i+e_i)(b_j+e_j)`$, so
$`g_{ij}=f(y_i y_j)-b_i b_j\le0`$. For a typical $j$-class with
$`\alpha_j>0`$, all but $o(k)$ of its entries satisfy, for every
fixed $`\epsilon>0`$,
```math
k(y_i-j)\ge \frac{\lambda(j^2-1)}{2j}-\epsilon .
```
Otherwise a positive proportion of pairs in that class would
fall strictly below $a_{j^2}$ and each would lose at least $1/2$
in (3). Multiplying by $t$ and summing the lower bounds over
fixed classes, then taking more classes and $\epsilon\downarrow0$,
gives
```math
\liminf \sum_{\rm typical}e_i\ge
 h+\frac\lambda2\sum_{j\ge1}\alpha_j(1-j^{-2}).
```
Consequently the exceptional error $E_{\mathrm{exc}}$ satisfies
```math
\limsup E_{\mathrm{exc}}\le r+1-\frac{3\lambda p}8\lt  r+0.65.
```
In particular $r\ge0$. As in the exact-one argument, a typical
entry of class $j$ gains at most $rj+j-1$ against the exceptional
entries, up to errors summing to $o(k)$. But the typical entries
in $`[1,t]`$ have $j=1$ and zero or negative gain against every
vertex, since $`f(y_i y_s)\le f(t y_s)=b_s`$. There are $\gg k$
of them by the choice of $t$. Thus $r\ge1$ is impossible. Also
any fixed $j\ge3$ with $`\alpha_j>0`$ would lose a positive amount
per vertex since $`j-1<C(j)`$. Hence $r=0$ and only classes $1,2$
occur in the limiting support.

Now restrict the typical set further to $`b_i\in\{1,2\}`$. The same
lower bound on typical error holds, as the support consists of
these two classes. Thus $`E_{\mathrm{exc}}<0.65`$ still holds for large indices.
Every $b_j$ is $O(\sqrt k)$ by (3). Therefore on each edge from
a typical $i$ to an exceptional $j$ we have
```math
g_{ij}\le b_i e_j+o(1)
```
uniformly by the cutoff $e_i\le k^{-2/3}$. A typical class $1$
entry has no positive gain. A typical class $2$ entry can gain
only one unit, and only against an exceptional entry with
$`e_j>0.49`$. There is at most one such entry, so all typical gains
are covered by $C(b_i)$.

Finally, for two exceptional entries their score is bounded above
by $`\lfloor (t y_i)(t y_j)\rfloor`$. The ordinary-floor vector
of exceptional coordinates $t y_i$ has integer parts $b_i$
and total fractional part below $0.65$. Its gain is nonpositive
by the [ordinary-floor first-jump bound](../plusone/first-jump.md),
whose threshold $13/\sqrt5-5$ exceeds $0.65$. Hence
$B\le C(A)=C(k)$, a contradiction.

## 4. An exact block and its residual error

Suppose $`d\in\{2,3\}`$, and put $Q=\sqrt{a_d}$. Write $p$ for
the limiting mass fraction above the smallest support point.
By (4), $p=0$ if $d=3$. If $d=2$, then
```math
p\le A_2=\frac{3-\sqrt2-L_3/2}{\sqrt2}\lt 0.449 .
```

The mass of $`H=\{i:y_i\ge Q\}`$ is $(1-o(1))T$. Indeed, for
fixed small $`\epsilon>0`$, among entries in $`[\sqrt d-\epsilon,Q)`$
every pair scores at most $d-1$ and suffers a loss bounded away
from zero. Their number is $O(\sqrt k)$ by (3), and entries
below $\sqrt d-\epsilon$ carry negligible mass by concentration.
The mass in $`[Q,\sqrt d+\epsilon]`$ is thus $(1-p+o(1))T$.
A vertex in $`(Q,\sqrt d+\epsilon]`$ has no tight edge to
$`[Q,\sqrt d+\epsilon]`$ if $\epsilon$ is small enough. By the multiplier condition
the number $N$ of exact copies of $Q$ satisfies
```math
NQ/T\ge1-2p+o(1).
```

For each vertex outside those $N$ copies redefine
```math
b_i=f(Qy_i),\qquad e_i=Qy_i-a_{b_i}\ge0,\qquad E=\sum_i e_i .
```
Write $s=1-1/d$. On pairs in $H$,
$`r_{ij}\ge sc\,y_i y_j`$. For the residual sum
```math
R=2\sum_{i\lt j}\left(r_{ij}-sc\,y_i y_j\,\mathbf1_{\{i,j\in H\}}\right)
```
all summands are nonnegative, and
```math
D\ge(1-sc)\sum_i y_i^2+sc\left(\sum_{i\in H}y_i\right)^2+R .
```
An edge to a copy of $Q$ contributes at least $(1-sc)e_i$
inside the parentheses. This is immediate outside $H$. Inside
$H$ it follows from $b_i\ge d$ and $`(1-sc)a_{b_i}\ge b_i`$.
Consequently $R\ge2N(1-sc)E$ and
```math
\limsup E\le\frac{\sqrt d\left(3-\sqrt d(1+p)-s\lambda\right)}
                       {2(1-2p)} .
```
This proves $E=o(1)$ for $d=3$, and for $d=2$ gives
```math
\limsup E\le (A_2-p)/(1-2p)\le A_2\lt 0.449 . \tag{5}
```

## 5. Splitting entries when the block value is $q$

For $d=2$ replace each remaining entry of class $b$ by
$\lfloor b/2\rfloor$ copies of $q$ and $b\bmod 2$ copies of
$1/q$. Class zero disappears. The new mass is
```math
\frac{b+\lfloor b/2\rfloor\delta}{q}\le\frac{a_b}{q}.
```
Its score against each old copy of $q$ remains $b$. Between
groups of classes $`b_i,b_j`$ the new score is $`\lfloor b_i b_j/2\rfloor`$,
and inside the group for $b$ it is $J(b)=\lfloor(b-1)^2/4\rfloor$.

We show that $\sum J(b_i)$ covers the losses
$`D_{ij}=(f(y_i y_j)-\lfloor b_i b_j/2\rfloor)_+`$. Whenever
$`D_{ij}>0`$, put $\sigma_{ij}=1$ for two odd classes and $0$
otherwise. For $`b_i,b_j\ge1`$ direct expansion gives
```math
2D_{ij}-\sigma_{ij}\le
\frac c{2-c}(b_i-2)(b_j-2)+b_i e_j+b_j e_i+e_i e_j. \tag{6}
```
In fact $`Qy_i=(b_i-c)/(1-c)+e_i`$, and the error coefficients
after multiplying out $`2((1-c)y_i y_j+c)`$ are no larger than
the ones displayed. For $b_j=0$ one has instead
$`2D_{ij}\le (1+O(c))(b_i+e_i)e_j`$ by $`f(y_i y_j)\le y_i y_j`$.
Also $\max b_i=O(\sqrt k)$ by (3).

### Larger multiples have zero limiting mass

First suppose $`p>0`$. The vertices with $b_i\ge4$ carry a
positive mass fraction and class $3$ has mass $o(k)$. Indeed,
apart from $O(1/\epsilon)$ vertices with $`e_i>\epsilon`$,
the bounded classes lie close to $b_i/\sqrt2$, whereas the
limiting support consists of multiples of $\sqrt2$.
The uniform first moment bound controls mass at large values.
Thus $`M=\sum_{b_i\ge4} b_i\gg k`$.

Among classes at least $4$ call $i$ regular when $b_i\le k^{1/8}$
and $e_i\le k^{-2/3}$. The remaining such classes have total
mass $o(k)$ by (3), (5) and Cauchy-Schwarz. For any regular $i$
and any other vertex $j$ outside the original block, (6) gives
```math
D_{ij}\le(1+o(1))\, b_i e_j
```
uniformly. Indeed $`c b_i b_j+b_j e_i+e_i e_j=o(1)`$ and
$`2D_{ij}-\sigma_{ij}\ge D_{ij}\ge1`$ for positive loss. Hence
edges incident to regular vertices cost at most $(0.45+o(1))M$.

The other edges cost $o(k)$. To see this, let $I$ consist of
the nonregular vertices of classes at least $4$, together with
class $3$. Then $`S=\sum_{i\in I} b_i=o(k)`$. For $i,j\in I$,
(6) sums to $O(cS^2+SE+E^2)=o(k)$. Against a class $b_j\le2$
a vertex $i\in I$ satisfies $`D_{ij}=O(b_i e_j)`$, since
$`b_j e_i\le0.9`$ and the first term of (6) is nonpositive for
$b_j=1,2$. Finally, pairs of classes at most $2$ have zero
loss by (5) and (6), or directly by taking the maximum possible
product. This proves the assertion. But $J(b)\ge b/2$ for
$b\ge4$, so the splitting strictly increases the score,
contradicting maximality. Hence $p=0$ and
$\sum b_i=o(k)$ outside the original block.

### Paying for all losses with bounded total error

For the rest of this section put $R_0=0.45$, so $`E<R_0`$.
Call classes at most $3$ small, and the others large.
For a pair of small classes the only possible losses are one
unit on a $(3,1)$ or $(3,3)$ edge. Each such edge requires
$`e_i+e_j>0.32`$. Indeed, the left side of (6) is at least one
and $`3(0.32)+(0.32)^2/4<1`$. All other small pairs have no loss
by (6), since for $(3,2)$ and all even-product pairs the
required excess is at least two. The pair $(1,1)$ has excess
less than one.

There cannot be two disjoint positive-loss edges among small
classes or a triangle of them, by the error bound. Hence all
such edges share a common vertex. If this vertex has class $3$
and error $x$, each class $1$ neighbor requires error at least
$(1-x)/(3+x)$ by (6). There cannot be two such neighbors, since
$`x+2(1-x)/(3+x)>R_0`$ for $0\le x\le R_0$. In either case the
number of positive-loss edges among small classes is at most
the number of class $3$ vertices. These losses are covered by
$J(3)=1$.

For pairs of large classes, sum (6), allocating to $i$ at most
$`(b_i+e_i)e_j`$ for each partner $j$, plus an overall term
$`O(c(\sum_{\rm large} b_i)^2)=o(\sum_{\rm large} b_i)`$.
In the latter estimate we used $\sum b_i=o(k)$.
For a large $i$ with $b=b_i$, $x=e_i$ and a small partner $j$,
the term involving $c$ in (6) is uniformly $o(1)$ and may be
absorbed using the integrality of a positive loss.
If $b$ is even or $x\le R_0/2$, it follows that
```math
D_{ij}\le(1+o(1))\frac{(b+x)e_j}{s_b-3x},
\qquad s_b=
\begin{cases}2& b\text{ even},\\1& b\text{ odd}.\end{cases}
```
Indeed $`(s_b-3x)D_{ij}\le(b+x)e_j+o(1)`$ for positive loss,
and the denominator stays bounded away from zero.
Thus the total allocated to this vertex, including large partners
but excluding the overall negligible term, is at most
```math
(1+o(1))(b+x)(R_0-x)\max\{1,(s_b-3x)^{-1}\}.
```
For even $b\ge4$, when $x\le1/3$ the product
$(b+x)(R_0-x)$ decreases from $0.45b$, and for $`x>1/3`$
the ratio $(R_0-x)/(2-3x)$ decreases from $R_0-1/3$.
Thus the allocation is at most $(0.45+o(1))b$.
For odd $b\ge5$ the ratio $(R_0-x)/(1-3x)$ increases up to
$9/13$ at $x=R_0/2$. Hence the allocation is at most
$`(9/13+o(1))(b+0.225)<0.74b`$.

There is at most one remaining large vertex, an odd $b$
with $`x>R_0/2`$. No small pair incurs any loss then, as the
remaining error is below $0.225$. Spend the unused $J(3)$
on the first unit of loss against each class $3$ vertex.
For each small partner the unpaid amount is at most
```math
(1+o(1))\,\frac{(b+x)e_j}{1-x}.
```
For $b_j\le2$ this follows from (6), using $2-2x\ge1-x$
for class $2$. For $b_j=3$ and $D_{ij}\ge2$ use
$`2D_{ij}-1-3x\ge(1-x)(D_{ij}-1)`$.
The allocation is therefore at most
$`(1+o(1))(b+x)(R_0-x)/(1-x)<0.50 b`$.

For even $b\ge4$ we have $J(b)\ge b/2$ and for odd $b\ge5$
we have $J(b)\ge4b/5$. The uniform margins absorb the overall
negligible term whenever there is a large vertex. This proves
the replacement never decreases the score.

## 6. The third term and sharpness of the boundary

For $d=3$ we have $E=o(1)$ and $\sum b_i=o(k)$ outside the
original block. Replace a class $b=3h+r$, $`0\le r<3`$, by $h$
copies of $v$ and, if $`r>0`$, one copy of $a_r/v$. The cost
does not increase since $`h a_3+a_r\le a_b`$. Against each original
$v$ the score stays $b$. Between two replacement groups it is
$`\lfloor b_i b_j/3\rfloor`$. Indeed, the residual pair with
$`r_i=r_j=2`$ scores $1$, and the other residual pairs score zero
for small $c$. These facts also verify the score in (1a).
Each class $b\ge4$ creates internal score $3C(h)+hr\ge b/4$.

To bound positive losses between groups, note that
```math
y_i y_j-b_i b_j/3
\le O(c b_i b_j+b_i e_j+b_j e_i+e_i e_j).
```
Any positive integer loss $a$ requires the left side to be
at least $a-2/3\ge a/3$. If both classes are at most $3$, the
right side is $o(1)$, so no loss occurs. If $`b_i\le3<b_j`$,
all terms except $`b_j e_i`$ are uniformly $o(1)$, and the gap
of $1/3$ bounds any loss by $`O(b_j e_i)`$. For two classes
above $3$, sum the estimate directly. With
$`M=\sum_{b_i\ge4} b_i>0`$, the total loss is therefore at most
$O(cM^2+ME+E^2)=o(M)$, covered by the internal scores.
For $M=0$ there is no loss.

This proves the uniform assertions. In fact, if (1) failed for
some fixed $`\eta>0`$ along $c\to0$, take a subsequence with
$`ck\to\lambda\in[L_3+\eta,\infty]`$. For large $k$ both terms
of (1) are feasible, so failure entails a strict improvement.
Sections 2 and 3 force $d=2$, and Section 5 contradicts failure.
Likewise, if no $\rho$ worked with (1a) included, take failures
with $`c<1/j`$, $ck\ge L_3-1/j$. Only $d=2,3$ remain possible
and both replacements are available. The same proof shows that
along every sequence of strict improvements over the stable term
with $\liminf ck\ge L$, one has $ck\to L$ and $D/T\to3$.

### Strict wins for the third term

Fix $`0<\lambda<L_3`$ and put $c=\lambda/k$. There is a sequence
of integers $k\to\infty$ along which
```math
0\lt \left\{\frac{k+1}{v}\right\}\longrightarrow0,\qquad
\frac34\lt \left\{\frac{2(k+1)}q\right\}\lt \frac78 .
```
Indeed these phases equal $k/\sqrt3$ and $k\sqrt2$, respectively,
plus fixed translations and $o(1)$. Kronecker's theorem applies
because $1,1/\sqrt3,\sqrt2$ are rationally independent. Shrink
the first open phase interval towards zero along the sequence.

Use $n=\lfloor(k+1)/v\rfloor$ copies of $v$ at $u=nv-k\to1$
from below. Direct expansion gives
```math
3C(n)-C(k)=
\left(\frac{3-\sqrt3}2-\frac{\lambda}3+o(1)\right)k ,
```
which beats the bounded stable increment. For any competitor
in the second term of (1) with score at least $C(k)$, write
$z=n'+\ell/2$ and $X=(k+1)/q$. Its cost gives
$`z<X+c\ell/(2(2-c))`$. Inserting this in
$z^2-z+\ell(2-\ell)/4$ gives $\ell=O(\sqrt k)$ since
$X^2-X-C(k)=O(k)$. Therefore $`z<X+o(1)`$, and the second
phase restriction forces $z\le X-3/8$ on the half-integer grid.
Its increment above $C(k)$ is at most
```math
\left(\frac{3-\sqrt2}2-\frac\lambda4-\frac{3\sqrt2}8+o(1)\right)k .
```
This is strictly smaller at the linear scale, since
$`(\sqrt3-\sqrt2)/2+\lambda/12<3\sqrt2/8`$.

## 7. The additive upper bound

Consider a sequence of strict improvements with $c\to0$ and
$k\ge L/c-O(1)$. By the preceding argument $ck\to L$ and
$D/T\to3$. The inequality $D\le(k+u)^2-k(k-1)$ implies $u\to1$.
Four copies of $\sqrt{a_5}$ form a tail of gain $2$ and error
$`4\sqrt{a_5}-8\to4\sqrt5-8<1`$, so a strict improvement has
$B-C(k)\ge3$.

By (1) we may use $n$ copies of $q$ and $\ell$ copies of $1/q$.
Set

```math
z=n+\ell/2,\qquad X=(k+1)/q,\qquad
d=\frac{\delta}{2q^2}=\frac{c}{2(2-c)} .
```

Their cost is $`q(z-d\ell)<k+1`$ and their score is
$B=z^2-z+\ell(2-\ell)/4$. Since $z\to\infty$,

```math
B-C(k)\lt X^2-X-C(k)
+\bigl(\tfrac12+(2X-1)d\bigr)\ell
-\bigl(\tfrac14-d^2\bigr)\ell^2. \tag{7}
```

Using $q^{-2}=(1-c)/(2-c)$, the first part expands as

```math
\begin{aligned}
X^2-X-C(k)
 &= -\frac{ck^2}{2(2-c)}
   +\left(\frac2{q^2}-\frac1q+\frac12\right)k
   +\frac1{q^2}-\frac1q\\
 &= \frac{k}{4}(L-ck)
    -\frac{L^2}{8}
    +L\left(-\frac12+\frac1{4\sqrt2}\right)
    +\frac12-\frac1{\sqrt2}+o(1)\\
 &=\frac{k}{4}(L-ck)+\frac{17(\sqrt2-2)}4+o(1).
\end{aligned}
```

The quadratic in $\ell$ in (7) has a uniformly negative leading
coefficient, and its vertex tends to $3\sqrt2-1$. Hence its
maximum over the nonnegative integers is attained at $\ell=3$
for all sufficiently large indices. Combining the constants gives

```math
3\le B-C(k)\lt \frac{k}{4}(L-ck)+\Gamma+o(1),
\qquad \Gamma=\frac{35\sqrt2-49}{4}. \tag{8}
```

In particular there can be no failure at $k\ge L/c$ once $c$
is sufficiently small, proving existence of $k_0(c)$ there.
For the last failing integer $k=k_0(c)-1$, sequences with
$k-L/c\to-\infty$ do not affect the upper limit. On every
subsequence bounded below relative to $L/c$, (8) yields

```math
\limsup (k-L/c)\le 4(\Gamma-3)/L .
```

This proves the upper bound in (2).

## 8. An infinite sequence attaining the upper limit

Here we use $P_c(u)\le2$. For $m=2n+\ell$ the identity
$4B=(m-1)^2-(\ell-1)^2$ shows that $B-C(k)=3$ at $\ell=3$
is equivalent to

```math
(2k-1)^2-2(2n+2)^2=-31.
```

Take

```math
x_j+y_j\sqrt2=(13+10\sqrt2)(3+2\sqrt2)^j,\qquad
k=(x_j+1)/2,\quad n=y_j/2-1 .
```

The norm is $-31$ and the parity is preserved, so these give
unbounded integer solutions. In particular
$n=k/\sqrt2-1-1/(2\sqrt2)+O(1/k)$.

For each sufficiently large solution choose $`c>0`$ by

```math
nq+3/q=k+1-k^{-2},\qquad q=\sqrt{(2-c)/(1-c)} .
```

Indeed the left side increases continuously in $c$ from
$k+1-L/4+O(1/k)$ to infinity. For each bounded fixed $s\ge0$
its value at $c=s/k$ is $k+1+(s-L)/4+O(1/k)$, whence the chosen
$c$ satisfies $ck\to L$. This construction is feasible at
$u=1-k^{-2}$ and strictly beats the stable value. Since
$X+3d-z=k^{-2}/q$, the gap in (7) is $O(1/k)$, and the
quadratic uses its maximizing integer. Thus

```math
3=\frac{k}{4}(L-ck)+\Gamma+o(1).
```

As $k_0(c)\ge k+1$, the matching lower bound in (2) follows.
