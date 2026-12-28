# XXVI C. The pure mass limit at 2 for individual maximizing graphs

Use normalized coordinates and omit isolated vertices. Minimize mass
separately for each maximizing demand graph. Let $`c>0`$, $k\to\infty$,
$`ck\to\lambda<\infty`$ and $u\to u_0$, with $`0\le u<1`$. Write
```math
\ell_0=\tfrac12,\quad \ell_1=\tfrac23,\quad \ell_2=\tfrac56,\qquad
L_j=\ell_j+3\lambda/8,\qquad \Gamma=\sqrt2-\tfrac12+\lambda/4,
\qquad t_1=13/\sqrt5-5,\quad t_2=4\sqrt5-8 .
```

**Result.** If the limiting mass measure is the point mass at 2, the
gain $B-C(k)$ eventually belongs to $`\{0,1,2\}`$. A sequence with
this limit and fixed gain $j$ exists precisely in the following closed
regions.

| $j$ | Lower bound for $u_0$ | Upper bound for $u_0$ |
|---:|---:|---:|
| 0 | $L_0$ | $`\min(1,\Gamma,t_1,L_1)`$ |
| 1 | $L_1$ | $`\min(1,\Gamma,t_2,L_2)`$ |
| 2 | $L_2$ | $\min(1,\Gamma)$ |

There are only two types of graphs with a possibly unbounded number
of entries off the main value. Set $z=z_4$, $s=a_3/z$, $q=a_2/z$.
In the notation below, **one odd label** gives exactly the following
minimum-mass lists for all sufficiently large indices.

| Gain | List | Conditions |
|---:|---|---|
| 0 | $`z^{[m]},q^{[r]},a_h/z`$ | $h=1,3$, $4m+2r+h=2k+1$ |
| 1 | $`z^{[m]},q^{[r]},s,a_2/s`$ | $4m+2r+5=2k+1$, $r\ge5$, $`u_0=L_2`$ |

Here $r=o(k)$ may grow without bound. Both rows occur throughout their
indicated regions subject to the first table. With three or more odd
labels the entire nonprincipal tail has bounded size. For an individual
budget always impose the listed cost $\le k+u$ and the score test
$\widehat F_c(k+u)=C(k)+j$. The closed regions alone govern limits,
not feasibility at a specified finite budget.

## 1. The comparison and the closed regions

The compactness and reciprocal perturbations in [Part II](02-transition.md), §2 preserve
each prescribed demand, as explained in Part III A, §1. For pure
support at 2 they give $m\sim k/2$ exact copies of $z$, with remaining
mass $o(k)$. Write $`b_i=f_c(zy_i)`$, $`e_i=zy_i-b_i`$ on the tail and
$S=\sum b_i$, $E=\sum e_i$. Part II, (3), (8), (12) and (14) use
only score comparisons in this pure case. They give
```math
4m+S=2k+1,\quad B=C(k)+o(k),\quad u_0\le\Gamma,\qquad
0\le E\le 2u-1-3ck/4+o(1)\le 2\sqrt2-2+o(1)\lt .829.
```
Indeed $P/2\ge k+1/2-o(1)$ and $`P/2<T<k+1`$ for $P=4m+S$,
using $`c>0`$ and $z-2\gg\delta$ in (12).

For comparison only, use the unshifted vector
```math
2^{[m]},\qquad (b_i+e_i)/2 .
```
Its main and cross demands agree with the original ones, and its tail
scores can only increase. The [unshifted theorem for main value 2](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md)
used in Part II, §3 holds for every finite vector with odd doubled
label sum and $`E<.829`$. Thus the comparison gain over $C(k)$ is at
most two and a gain at least $j=1,2$ requires $E\ge 2\ell_j-1$.
This gives the lower endpoints, also for zero by $E\ge0$. For
$j=0,1$ the next stable price and the next explicit fourth-root
price give the two additional upper bounds.

Conversely take a strict interior point of a row of the table.
Use Part II, §6 to avoid the nonsquare offers. Namely, for each
$d=2,3,5,6,7$ the interval
```math
[(\sqrt d-1)/2,\ u_0-\lambda(d-1)/(2d)]
```
has length less than $1/\sqrt d$ or is empty, by $`u_0<\Gamma`$.
We can keep $p/\sqrt d-k$ outside it with fixed clearance for
every integer $p$, simultaneously on a positive-density set of $k$
of either parity. Use $c=\lambda/k$ if $`\lambda>0`$ and $c=k^{-2}$
otherwise. By Part II, (3) applied to a globally cheapest maximizer,
only the stable and fourth-root offers remain. Both are below gain
$j+1$ in the first two rows, and neither exceeds two in the last.
For zero use the reference of numerator $2k+1$ in Part II, (6).
For positive $j$ use Part II, §1.3. Their costs are $k+L_j+o(1)$.
The main clique has $\sim k/2$ vertices with all demands 4.
At most one can lie below $z$, so every realization within budget
has limiting mass measure concentrated at 2. Taking diagonal
sequences of strict interior points gives every boundary point.
Indeed each region is an intersection of half planes with nonempty
interior.

## 2. A single odd label

We give a proof that works already with $k\ge10^{12}$,
$`\delta<4/k`$, $`m>.49999k`$, $`S<4.3\cdot10^{-6}k`$,
$4m+S=2k+1$, $`E<.829`$, and the maximizing score $C(k)+j$.
These are precisely the bounds needed in [Part XXVI A](26-graphs.md).
They also hold eventually for pure support at 2 in §1, since
$u_0\le1$ forces $\lambda\le4/3$.

Suppose exactly one doubled label is odd. Take ordinary integer
parts on the unshifted comparison vector of §1. Their sum is
$k$, the ordinary total error is $`R=(1+E)/2<.9145`$, and the
odd entry $v$ has error at least $1/2$. Every ordinary label
2 other than $v$ gains at least one against it, by direct
multiplication. There are already $m$ main twos.
[Part I](01-stable.md), Theorem 2 at zero, precludes gain two.
Thus $j=0$ or 1.

Compare the actual cost with the explicit gain $j'=j+1$ offer
of [Part II, §1.3](02-transition.md). Write $a\le5$ for its
number of high entries $a_3/z$, so its main count is
$m'=(2k+1-3a-j')/4$. This offer has to exceed the budget
strictly. Multiplying both costs by $z$ and using
$`a_4/a_3=4/3+\delta/(3a_3)`$ gives
```math
E\lt \frac{j'}3+\delta\left(3(m'-m)+2a+\frac{j'}{3a_3}\right)
  \le \frac{j'}3+\delta(3S/4+11)\lt \frac{j'}3+.00003 .
```
Hence $`R<.667`$ for $j=0$ and $`R<.834`$ for $j=1$. By the
unshifted tail prices in Part I every sublist has gain at most
$j$, and the full comparison must have gain exactly $j$.
Thus **every score in the comparison agrees with the actual one**.

Apply the arithmetic reduction in [Part XXVI B](26-mixed.md)
to this ordinary list with distinguished vertex $v$. For $j=0$
only $b=0,1$ are possible. Indeed the remaining type $b=2,t=1$
has error at least $a+(1-a)/(2+a)\ge.7$ for central error
$a\ge1/2$. For $j=1$ only $b=1,t=1$ is possible since the other
type costs at least $.9$. Part I, Theorem 3 also gives
$R\ge5/6$ in the last case. This implies $`u_0=L_2`$ by §1.
Thus we obtain exactly the one-odd patterns, since an ordinary
two other than $v$ has doubled label 4 and a nonspecial ordinary
one has doubled label 2. Ordinary zeros other than $v$ are isolated.

## 3. Realization, exact price comparison and sharpness

In either pattern a nonprincipal vertex with the edge pattern of a
main two can be lowered to $z$. Indeed all its demands are exactly
the demands to the main block. Thus it was already a main vertex
by graph minimality. The remaining ordinary ones can all be set
to $q$, the lower bound from the main block. For gain zero the
odd entry has lower bound $a_h/z$. For gain one the two special
entries have lower bounds $s,q$ and product at least $a_2$.
Their minimum sum is $s+a_2/s$ since $x+a_2/x$ is increasing
for $`x\ge s>\sqrt{a_2}`$, and $`a_2/s>q`$ for small $c$.
The displayed lists attain these bounds. In particular $`q^2>1`$,
$`q\,a_1/z<1`$, and $`qs,q\,a_2/s`$ both tend to values strictly
between 1 and 2. The doubled labels on the special pair remain
3 and 2. Directly, the ordinary small vertices have mutual
demand 1, demands 2 to the main clique and demands as for an
ordinary one in the comparison. This verifies the two gains.

These lists are also minimum-mass realizations of their respective
graphs when constructed from scratch. Let $Q=o(m)$ be the tail
minimum with the clique fixed at $z$. In any realization write
$x$ for the least clique coordinate. For $`x<z`$ the clique costs
at least $`x+(m-1)z^2/x>mz`$ and the tail costs at least $Q$.
For $x\ge z$ the total is at least $mx+zQ/x$, since multiplying
the tail by $x/z$ makes it feasible for the fixed clique.
This bound increases on $`[z,\infty)`$. Hence the prescribed clique
and tail are indeed minimizing.

For gain one let $a=5$ at even $k$ and $a=3$ at odd $k$. Subtract
the explicit Part II price $U_{4,2}$ from the price of this list.
Since $k=2m+r+2$, the difference is exactly
```math
mz+rq+s+a_2/s-U_{4,2}
  =\delta\left(\frac{a-1-2r}{4z}+\frac1s\right).
```
It must be strictly negative to avoid gain two. Now
$4z/s\to16/3$ and $r\equiv k\pmod2$, so this condition is
equivalent to $r\ge5$ for small positive $c$.

For gain zero either choice of $h$ and any compatible
$r=o(k)$ has price $k+L_0+o(1)$. Use the strict interiors and
diagonal argument of §1. For gain one take $u$ equal to the
constructed price minus $k$, which tends to $L_2$. First choose
$0\le\lambda$ with $`L_2<\min(t_2,\Gamma,1)`$. The strict price
comparison excludes the other fourth-root gain and the stable
gain is at most one. The same open phase arcs of §1 work with
this moving budget. The only remaining endpoint is obtained by
letting $\lambda$ increase to $8(t_2-5/6)/3$. All choices allow
either prescribed parity of $k$ with compatible counts. In
particular one may take $r\to\infty$ arbitrarily slowly.

The number of distinct maximizing graphs at one budget can also
diverge in these two types. Fix any $R_k\to\infty$ with $R_k=o(k)$.
At gain zero fix $h$ and use one strict interior budget for all
compatible $r\le R_k$. The price expansion is uniform in that range
since the contribution from replacing pairs is $O(\delta R_k)=o(1)$.
At gain one use the price
of the smallest allowed $r$ of the prescribed parity. Increasing
$r$ by two lowers the cost by $\delta/z$, so all compatible
$r\le R_k$ are simultaneously affordable and have the same
optimal gain. These graphs are distinct even by vertex count.

## 4. An explicit cutoff with at least three odd labels

Let $o\ge3$ be the odd number of odd tail labels. Assume
$`E< e=829/1000`$, as in §1. Let $N$ be the number of all
vertices off the exact main clique, including labels zero, and put
$`M=\max_i t_i`$ for $`t_i=zy_i=b_i+e_i`$. Then
```math
N\le17,\qquad o\le13,\qquad b_i\le11,\qquad
              q_{ij}\le22 ,
```
where $q_{ij}$ are the actual edge demands. The following argument
already gives $N\le20$ and $`M<14`$ before a short rational check.

### 4.1. Charging the even labels

Use the unshifted comparison scores only for deletion tests.
Its gain is the tail score minus $H_4(S)$, since appending main
copies preserves this difference and $H_4(2k+1)=C(k)$. Deleting
any even label $b$ decreases the comparison gain by
```math
\frac{b(4-b)}8+\frac14\sum_{j\ne i}
      \left(4\lfloor t_i t_j/4\rfloor-b b_j\right).             \tag{1}
```
 Delete
an even label other than 0 or 4 whenever doing so strictly increases
the comparison gain. There are at most two such deletions, since
the gain starts nonnegative and remains at most two. The number of
odd labels stays fixed. Write $n'$ for the number of surviving even
vertices, and put $n=(N-o-2)_+\le n'$.

If $`n'>0`$ take a surviving even vertex $i$ minimizing $s=e_i M$.
We claim
```math
        s\ge2\quad\text{or}\quad
E\ge1-s/2+n's/M .                              \tag{A}
```
Suppose $`s<2`$. A zero label would require $e_i M\ge4$ to have
a scoring neighbor, so $b=b_i\ge2$. For a partner $j$ put
```math
c_{ij}=4\lfloor t_i t_j/4\rfloor-b b_j .
```
We can select partners with $`c_{ij}>0`$ totaling at least $b$.

* For $b=2$ at least one positive contribution is necessary, or
  the $o$ odd partners each give at most $-2$ and the deletion
  marginal in (1) is negative. Any positive
  contribution is at least two.
* For even $b\ge6$ the same marginal gives
  $`\sum_{j\ne i}c_{ij}\ge b(b-4)/2\ge b`$ in the reduced list.
* For $b=4$ use the original graph. Since $`y_i>z`$, some positive
  edge at $i$ is tight or this vertex alone could be lowered.
  It must go to a tail vertex and have demand at least $b_j+1$,
  as $`y_i y_j>zy_j\ge a_{b_j}`$. Thus $c_{ij}\ge4$.
  This partner may have been deleted in the comparison.

For every selected partner,
```math
b e_j\ge c_{ij}-s
   \ge c_{ij}(1-s/2)+s\,\mathbf1_{\{b_j\ {\rm even}\}},
```
since a positive $c_{ij}$ is at least two, and at least four
when both labels are even. The selected errors therefore pay for
$1-s/2$ and an additional $s/b\ge s/M$ for each selected even
vertex. Every remaining surviving even vertex already has error
at least $s/M$. This proves (A).

In both cases $n'\le eM/2$. Indeed for $`s<2`$ use
$n'/M\le1/2-(1-e)/s\le e/2$. For $E_o$ the sum of the errors on
odd labels, we also obtain
```math
N\le o+2+eM/2,\qquad
E_o\le e-\frac{2n(1-e)}{M-2n}.                                 \tag{B}
```
For $`n>0`$, (A) gives $s\ge2M(1-e)/(M-2n)$, also true for
$s\ge2$ by $2n\le eM$. Subtract $ns/M$ from $e$.

### 4.2. The odd pairs

Write $T=\sum t_i$ and let $T_o$ be its restriction to odd labels.
The tail score is at least $H_4(S)=(S^2-4S+3)/8$ since $S$ is odd.
With $`L=\sum_{i<j}(t_i t_j/4-q_{ij})`$ this gives
```math
\sum_i t_i^2+8L\le (4+2E)T-4E-E^2-3.
```
For two odd labels put $`X_{ij}=t_i t_j-b_i b_j`$. Then
$`t_i t_j-4q_{ij}\ge1-X_{ij}`$, since a carry requires $X_{ij}\ge1$.
Summing and using nonnegativity on all other pairs gives
```math
8L\ge o(o-1)-2E_o T_o+E_o^2 .
```
In the combined inequality replace $E,E_o$ by $e$ on the right,
using monotonicity since $T\ge T_o\ge3$. With
```math
g=2+e,\quad G=g+e,\quad h=(1+G^2-g^2)/2,\quad
F=h^2-3-4e-2e^2
```
completing squares now gives
```math
(M-G)_+^2+(o-h)^2\le g^2N+F.
```
Here the squares before retaining the largest entry are centered
at $G$ for odd labels and $g$ otherwise. Put $a=e/2$,
$U=2+h+aG$. By (B) and Cauchy–Schwarz,
```math
N\le U+\sqrt{(1+a^2)(g^2 N+F)} .
```
Also substitute (B) directly and maximize $g^2o-(o-h)^2$ to get
```math
(M-G)_+^2\le g^2(aM+2+h+g^2/4)+F .
```
The corresponding quadratics are positive and increasing from
$N=21$ and $M=14$ respectively. Thus $N\le20$ and $`M<14`$.

### 4.3. A small rational check

Set $B=\max b_i\le13$. In (B) use $B+e$ for $M$, giving an upper
bound $f$ on $E_o$. Keeping only $b_i^2$ on the left of the first
inequality in §4.2 and writing $S_o$ for the odd label sum gives
```math
\sum b_i^2+o(o-1)
\le (4+2e)S+2fS_o+e^2+f^2-3 .
```
Thus with $`w(b)=b(4+2e+2f\,\mathbf1_{\{b\ {\rm odd}\}}-b)`$
we need $\sum w(b_i)\ge o(o-1)+3-e^2-f^2$. The maximum over
even labels is at 2, over odd labels at 3. Charge one occurrence
of $B$ precisely. For the edge bound charge also the second largest
label $b$, counting multiplicities. This gives $B+b\le18$, whence
$`16q_{ij}\le(t_i+t_j)^2\le(18+e)^2<16\cdot23`$.

See `four()` in [the rational checks](graph_templates.py).

For a finite graph rule use the same tail minimization as in the
[ordinary nonsquare columns](26-ordinary.md), with $m=(2k+1-S)/4$ integral and
$mz+V_c\le k+u$. The score test is
$`C(k)+\sum_{i<j}q_{ij}-H_4(S)=\widehat F_c(k+u)`$.
One may first filter the labels by the inequality for $\sum w(b_i)$
and the individual bounds $`0\le4q_{ij}\le(b_i+e_i)(b_j+e_j)`$.
