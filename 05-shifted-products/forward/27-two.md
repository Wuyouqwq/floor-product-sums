# XXVII C. Ordinary root-two ties at the peak

Use the normalization of [Part II](02-transition.md). Omit isolated
vertices and identify graphs up to permutation. Minimize the mass separately
for each maximizing score graph. Put
```math
t_*=\frac{13}{\sqrt5}-5,\qquad \lambda_*=\frac83(t_*-1/2),
\qquad \beta=\frac{\sqrt2-1}{2}.
```
Suppose $k\to\infty$, $`c>0`$, $`ck\to\lambda_*`$, $`u\to t_*`$, and the
maximum is $C(k)$. Write $z=z_2$, $2(k+u)/z=p+v$ with $p$ integral
and $`0\le v<1`$.

**Claim.** A maximizing graph with pure limiting support $`\{\sqrt2\}`$
and ordinary numerator $P=p$ requires $H_2(p)=C(k)$ eventually. At this
equality the full list of such graphs is as follows. Add $(p-S)/2$ main
vertices of value $z$, where $S$ is the sum of the tail labels. The
entries in the third column are $`t_i=zy_i`$.

| $p$ | tail labels | $t_i$ | tail edge | price $2T/z-p$ |
|---|---|---|---|---|
| even | empty | empty | none | $0$ |
| even | $1,1$ | $1,1$ | $0$ | $4/a_2-2$ |
| even | $1,3$ | $`a_2^2/a_3,a_3`$ | $2$ | $2/((2-c)(3-c))$ |
| odd | $1$ | $1$ | none | $2/a_2-1$ |

Thus there are three graphs for even $p$ and one for odd $p$. Equivalently
the required equality is
```math
(2k-1)^2-2(p-1)^2=
\begin{cases}-1 & p\text{ even},\\ +1 & p\text{ odd}.\end{cases}
```
The zero-gain hypothesis concerns the whole envelope. These Pell equations
alone do not assert that a row is a global peak.

## A sharp auxiliary bound

Let $`t_i=b_i+e_i`$ be any finite list with $b_i$ nonnegative integers,
$e_i\ge0$, $`E=\sum e_i\le E_*:=24/\sqrt{10}-7<.59`$. Put
```math
S=\sum b_i,\qquad
Q=\sum_{i\lt j}\lfloor t_i t_j/2\rfloor,\qquad
D_0=Q-H_2(S),\qquad H_2(S)=\lfloor(S-1)^2/4\rfloor.
```
Then $D_0\le0$. At equality, zeros are isolated, twos score $b_j$ against
every other label $b_j$, and after dropping zeros and twos the only
possibilities are
```math
\varnothing,\qquad 1,\qquad 11,\qquad 13,\qquad 133.
```
Here $13$ must score two on its edge. The last case requires $`E=E_*`$
and the triple $(4/\sqrt{10},\sqrt{10},\sqrt{10})$, which indeed gives
$Q=9=H_2(7)$. This sharpness refers to the auxiliary unshifted bound.

**Large labels.** Suppose $D_0\ge0$ and $D=\max b_i\ge5$. Merge pairs of
ones by adding their $t_i$. The mutual product is at most
$`(1+E/2)^2<2`$, floors are superadditive, and $`E<1`$ ensures the new label
is two. Thus $S,E$ are preserved, $D_0$ cannot decrease and at most one
one remains. Delete a two whenever all its pair scores equal the opposite
labels. This preserves $D_0$ since $`H_2(S)-H_2(S-2)=S-2`$. Denote the
remaining sum of errors again by $E$.

If $`r>0`$ twos remain, choose one with smallest error $w$. Some partner
$j$ has score at least $b_j+1$. It cannot be a two since
$`(2+E)E<2`$. Hence
```math
2\le Dw+(2+w)e_j\le\max(D/r,2+w)(rw+e_j)
\le\max(D/r,2+w)E.
```
In all cases $r\le3D/10$.

Put $`L_{ij}=t_i t_j-2\lfloor t_i t_j/2\rfloor`$ and $E_0=3/5$. From
$`4Q=(S+E)^2-\sum t_i^2-2\sum L_{ij}`$ and
$`4H_2(S)=S^2-2S+\mathbf1_{S\ {\rm odd}}`$ we have
```math
\sum b_i(b_i-2-2E_0)+2\sum L_{ij}\le E_0^2.
```
For the $n$ threes, each mutual remainder is at least
$`1-3(e_i+e_j)-e_i e_j`$. Their contribution to $2\sum L_{ij}$ is
therefore at least $`n(n-1)-6E_0(n-1)_+-E_0^2`$. Keeping just the largest
of the labels at least four now gives
```math
D(D-16/5)\le
\frac{18}{25}+\frac{11}{5}+\frac{12}{5}r+
\left(\frac35 n-n(n-1)+\frac{18}{5}(n-1)_+\right).
```
The parenthesis is at most three for integral $n\ge0$. At $D=5$ use
$r\le1$ to obtain $9\le8.32$. At $D\ge6$ the right side is at most
$`5.92+.72D<D(D-16/5)`$. This excludes large labels in the original list.

**Fours.** Return to the original list, now with all $b_i\le4$. A four
scores at most $2b_j+1$ on each edge, since the product excess over
$4b_j$ is at most $`4E+E^2/4<4`$. Gaining one needs $`e_i+e_j>9/20`$, by
the same estimate with $E$ replaced by $`e_i+e_j`$. If several fours
occur, the one with least error has $e_i\le E/2$. Two gains at it
would give $`E+e_i>9/10`$, impossible. If there is just one four with two
gains, choose the partner of smaller error $`e_j\le(E-e_i)/2`$. Then
$`2\le3e_i+(4+e_i)e_j\le3E<2`$. Hence some four can be deleted losing
at most $2(S-4)+1$, whereas $`H_2(S)-H_2(S-4)=2(S-4)+2`$. The deletion
strictly increases $D_0$. Repeat until only labels at most three remain.
It suffices to show $D_0\le0$ there, which will also preclude any four
at equality.

**Small labels.** The product excess is at most $`3E+E^2/4<2`$, so any
pair involving an even label scores exactly $`b_i b_j/2`$. Pairs of ones
score zero. Write $m,n$ for the numbers of ones and threes, $g$ for the
number of $33$ edges scoring five and $r$ for the number of $13$ edges
scoring two. The remaining $33$ and $13$ edges score four and one.
Direct subtraction gives
```math
D_0=g+r-n-H_2(m+n).
```
If $n=0$ equality requires $m\le2$. If $n\ge1$, put
$a=2(\sqrt{10}-3)$ and $`E_3=\sum_{b_i=3} e_i`$. Each of the $g$ edges
uses errors summing to at least $a$, so $ag\le(n-1)E_3$. If $r=0$ this
rules out $D_0\ge0$ for $n\ge2$ since $`E_*<2a`$ and
$n+H_2(n)\ge2(n-1)$. For $n=1,r=0$ the deficit is immediate.

Suppose $`r>0`$. Two distinct ones cannot both have a scoring-two edge
to a three. Disjoint pairs would each require errors at least $1/3$,
by $x+4/x-4\ge1/3$ for $x\ge3$. With a common partner the three errors
sum to at least $x+8/x-5\ge2/3$. Thus $r\le n$. The participating
one has error $`w>1/6`$, since for $w\le1/6$ its product with any three
is at most $`(1+w)(3+.59-w)<4`$. Consequently
```math
E_3\lt .59-1/6\lt 4a/3,\qquad
D_0\ge0\ \Longrightarrow\ g\ge H_2(n+1)=\lfloor n^2/4\rfloor .
```
For $n\ge4$ the latter bound is at least $4(n-1)/3$, a contradiction.
For $n=1$ only $m=r=1$ works. For $n=2,3$ integrality forces
$g=n-1$, $r=n$ and $m=1$. Both ends of a scoring-five edge must then
score two against the same one. If $x$ is the smaller of the two
three-label values, the sum of these three values is at least
```math
x+\max(x,10/x)+4/x\ge24/\sqrt{10}.
```
The minimum is unique at $x=\sqrt{10}$. This exhausts $`E_*`$ and forces
the stated triple. A further three would have value $3$ and could not
score two against $4/\sqrt{10}$. Thus only $133$ remains here, with
$D_0=0$, proving the auxiliary bound.

## Application to the shifted graphs

By pure-support concentration there are $m\sim k/\sqrt2$ main copies
of $z$. On the remaining vertices write $`t_i=zy_i=b_i+e_i`$ with
$`b_i=f(t_i)`$, $e_i\ge0$, $S=\sum b_i=o(k)$. Then $2m+S=p$ and
```math
E=\sum e_i\le(a_2/2)v+\delta S/2=O(1),\qquad
C(k)=H_2(p)+\sum_{i\lt j}q_{ij}-H_2(S),
\qquad q_{ij}=f(y_i y_j)\le\lfloor t_i t_j/2\rfloor.
```
The ordinary base graph is affordable, so $H_2(p)\le C(k)$. Also
$\sum q_{ij}\le(S+E)^2/4$, giving $C(k)-H_2(p)=O(S+1)=o(k)$. Thus
$p/\sqrt2-k=\beta+o(1)$ and
```math
v\to v_*=\sqrt2(t_*-\beta-\lambda_*/4)=.562129\ldots,\qquad
E\le v_*+o(1)\lt E_*.
```
Applying the bound gives $H_2(p)=C(k)$ and equality in every pairwise
estimate. Zeros are isolated. Any remaining two can be lowered to a main
copy without losing a demand, contrary to minimality. This proves the
exhaustion in the table.

Conversely the displayed entries realize the stated graphs. For $13$,
$`t_3\ge a_3`$ and $`t_1t_3\ge a_2^2`$, so the minimum is attained at
$`t_3=a_3`$ since $x+a_2^2/x$ increases for $`x\ge a_3>a_2`$ and
$`1<a_2^2/a_3<a_2`$. The price is
$`2(a_3-a_2)^2/(a_2a_3)=2/((2-c)(3-c))`$. All prices are strictly below
$v$ eventually, since $`v_*>1/3`$. At $H_2(p)=C(k)$ the graphs are
therefore maximizing. Their large main clique consists of twins, hence
has a common value $y\ge z$ in the unique minimum-mass realization
by strict convexity in log coordinates. If $`y>z`$, lowering all these
twins to $z$ and scaling the tail by $y/z$ would save mass, since the
tail has bounded mass by comparison with the displayed realization.
Thus the listed realizations are indeed the graphwise minima.
