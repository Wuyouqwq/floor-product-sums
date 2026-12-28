# XIV. A sharp asymptotic threshold for the stable and two-value branches

Continue the notation of [the graph transfer lemma](13-transfer.md).
In particular, $a=\sqrt2$, $H=\sqrt3$, $s=a-1/2$, $K=49/20$,
$\Lambda=6-2\sqrt2$, $t=\sqrt{a_2(c)/2}$, $B=C(k)+j$ with
$1\le j\le k$, and $R$ solves $R^2-2B=HR-K$. Put
```math
\beta=(H-1)/2,\qquad t_3=\sqrt{a_3(c)/3},\qquad
h_3=8,\qquad
Z_3(c)=R+(R-h_3)(t_3-1).
```

**Theorem.** If $k\ge40$ and $`0\le c<1`$, then
```math
\boxed{\quad \min\{U(c),L(c),Z_3(c)\}\le M(c)\le\min\{U(c),L(c)\}.
\quad} \tag{1}
```
Here $M$ is the minimum mass at target $B$, $U$ the stable price
capped at $k+1$, and $L$ the minimum price using $r=\sqrt{a_2(c)}$
and its reciprocal. Thus the ordinary and extra $d=2$ levels and
the stable score give the exact maximum for $T=k+u$ when $`T<Z_3(c)`$
at $j=1$. If any candidate list includes these constructions,
its best attained score is certified exact whenever $`T<Z_3(c)`$
at the next target.
For bounded $ck$ and fixed $j$ the new price is
```math
Z_3(c)=k+\beta+ck/3+O_j(1/k).
```

**Whole rows.** The stable and two-value scores alone suffice at
every fraction $`0\le u<1`$ whenever
```math
\boxed{\qquad ck\ge
\frac{3(1-\beta)k}{k+\beta-h_3} .\qquad} \tag{2}
```
Indeed $`R>k+\beta`$ for every $j$ and $t_3\ge1+c/3$. The right
side decreases from below $2.36$ at $k=40$ to
$3(1-\beta)=(9-3\sqrt3)/2=1.901923\ldots$.
The limit is optimal, even allowing any fixed finite set of initial
rows to be discarded.

For the sharpness assertion, fix $`0<\lambda<3(1-\beta)`$ sufficiently
close to this endpoint and take $c=\lambda/k$. Put
```math
\beta_d=(\sqrt d-1)/2,\quad p_d=\lceil\sqrt d(k+\beta_d)\rceil,
\quad \xi_d=p_d-\sqrt d(k+\beta_d).
```
Along infinitely many $k$, take $`\xi_2> .9`$ and $\xi_3$ in a
fixed positive interval with upper endpoint less than
$\sqrt3(1-\beta-\lambda/3)$. This follows from the rational
independence of $1,\sqrt2,\sqrt3$. The ordinary $d=3$ list at
numerator $p_3$ has cost at most
$`k+\beta+\xi_3/\sqrt3+\lambda/3+O(1/k)<k+1`$ and gain
$`k\xi_3/\sqrt3+O(1)>2`$. In contrast, a two-value gain needs
numerator $p\ge p_2$. Its number of reciprocals is $O(\sqrt k)$
under the row budget by their mutual losses. Thus it would cost
at least $`k+\beta_2+.9/\sqrt2+\lambda/4-O(1/\sqrt k)>k+1`$.
This proves sharpness without a classification of all candidates.

## 1. Half a unit of ordinary rounding error

For any list $x_i$ label $`a x_i=b_i+e_i`$ by its ordinary integer
and fractional parts. Write $P=\sum b_i$, $E=\sum e_i$,
$I(p)=\lfloor(p-1)^2/4\rfloor$ and let $m$ count odd labels.
We first show that
```math
E\lt 1/2\qquad\Longrightarrow\qquad
\sum_{i\lt j}\lfloor x_i x_j\rfloor\le I(P). \tag{3}
```
Indeed with $`g_{ij}=\lfloor x_i x_j\rfloor-\lfloor b_i b_j/2\rfloor`$
the left side is $`I(P)-I(m)-\sum I(b_i)+\sum g_{ij}`$ by counting
the odd pairs. Call labels at least three large, with total label
$P_h$ and error $E_h$. The other labels have total error $E_l$.
Two labels at most two cannot gain, by direct multiplication.

On a large-small pair with positive gain and $i$ large,
```math
g_{ij}\le b_i e_j+(1+e_j)e_i,\qquad
g_{ij}\le(b_i+e_i)e_j/(1-e_i).
```
For a small label 2 use $`2g_{ij}\le b_i e_j+2e_i+e_i e_j`$.
The second bound follows by $g_{ij}\ge1$. Thus the mixed gains
total at most
```math
P_h E_l+\sum_{\rm large}\frac{(b_i+1)e_iE_l}{1-e_i}
\le P_h E_l+\tfrac12\sum_{\rm large}(b_i+1)e_i.
```
On two large labels use $`g_{ij}\le b_i e_j+b_j e_i+e_i e_j`$.
Summing gives at most $`P_hE_h-\sum_{\rm large}b_i e_i+E_h^2/2`$.
Consequently $`\sum g_{ij}\le P_h E`$. If $`P_h>0`$ this is strictly
below $P_h/2$. Since $I(b)\ge b/2$ for $b\ge4$ and $I(3)=1$,
$`\sum g_{ij}-\sum I(b_i)<m/2`$. The left side is integral and
hence at most $I(m)$, including $m\le3$. This proves (3).

## 2. Passing half a unit to the shifted graph

It suffices to treat $`0<c`$ and $`ck<\Lambda`$, since the other
cases follow from the transfer lemma and Part IV. Assume
$`M(c)<\min\{U(c),L(c)\}`$ and fix all positive edge scores of
a shifted optimum as demands. Its minimum mass $Y$ at zero
satisfies $`Y<U(0)`$ by the no-crossing argument in (5) of
[the growth lemma](13-growth.md), since $k\ge40$. By the
[transfer lemma](13-transfer.md) we have $`R<Y<k+1`$.
Fix a minimum realization $x$ at zero and its tight-edge weights
with incident sums $x_i$. Let $S$ denote the mass below one and
$n$ the number of ones. Use the ordinary labels of Section 1.

**We must have $E\ge1/2$.** If $`E<1/4`$ the argument in Section 1
of the transfer lemma, starting at the replacement step, applies
unchanged. Here $`E<1/4`$ excludes ones, and
$`S\le\sqrt{3Y}<Y/3`$ suffices for the matching argument since
$Y\ge40$. For an oversized label use $`(3-E)/a>1.9`$ as there.

Suppose $`1/4\le E<1/2`$. Let $l$ be the larger of $m-2$ and the
least positive integer of parity $m$, where $m$ is the odd-label
count of Section 1. The pure list of numerator $P$ with $l$
reciprocals scores $I(P)-I(l)\ge B$. Indeed for $m\ge4$,
$I(m)-I(m-2)=m-2\ge m/2$, which absorbs the possible gain in
Section 1. For $m\le3$ use $I(l)=0$ and (3).

Since $n\le1$ by $`2(a-1)>E`$, every tight edge outside those meeting
lows has demand at least two. AM–GM on the ratios of new to old
coordinates therefore gives $M(c)\ge tY-2(t-1)S$. The pure list
costs $tP/a-(t-1)(1+1/t)l/a$. As $aS\le m+E$ and $m-l\le2$, the
first lower bound minus this cost, multiplied by $a$, is at least
```math
(2-t)E-4(t-1)-(t-1)^2m/t\gt 0
```
by $t-1\le1/28$, $`(t-1)Y<.95`$ and $m\le aY$. This contradicts
$`M(c)<L(c)`$.

## 3. Retaining the slack in the diagonal estimate

Write $`v=Y-k>\beta`$. Let $B+\Delta$ be the actual ordinary score
of the fixed graph's zero-shift realization. Thus $\Delta\ge0$.
Set
```math
J=Y^2-2B-HY+K=(Y-R)(Y+R-H),\qquad
\sigma=H-1/2,\quad \ell=H-a+3/8,\quad d=(H-a)a,\quad \omega=31/20.
```
Let $b$ count exact copies of $a$. Use the following endpoint
masses, counting both endpoints of a high pair, where $`x_i>1`$
is called high.

* $m$ now denotes the doubled weight of tight unequal high pairs
  of product 2.
* $p$ is twice the weight on tight high pairs of demand at least
  four plus the weight on tight high-one edges.
* $w$ is the doubled weight of tight unequal high pairs of product
  three having neither endpoint equal to $a$.

We claim
```math
\boxed{\
(S-\sigma)^2+(m/4-2\ell)^2+\omega n+(1-d)b
+(2-H)p+w(w-8)_+/36+2\Delta\le J+3.3 .\ } \tag{4}
```
A second bound, for
$`L_*=n+2S+(m+ab)/4`$, is
```math
L_*\le J/\omega+8 . \tag{5}
```

**Diagonal.** Put $`E_1=Y-\sum\lfloor x_i\rfloor\ge1+v`$ by
$`Y<U(0)`$ and Part I. Write $E'=E-n(a-1)$.
Let $\mathcal R$ be the ordered high-pair and high-low losses,
excluding high-pair losses against exact copies of $a$ and
high-low losses at those copies. We have
```math
\begin{aligned}
J\ge {}&(S-\sigma)^2+K-\sigma^2 +2\Delta +(2-H)p\\
&+n(1+2E_1-H)+2bE'-db-(H-a)m+\mathcal R . \tag{6}
\end{aligned}
```
Indeed the low block contributes $S^2$ and the high weight
matched to it at least $S$ on the high diagonal. Charge $H$ per
unit of remaining high weight. The edges counted by $p$ allow at
least 2, while product-two pairs allow at least $a$. Equal pairs
of product two have endpoint mass at most $ab$. Ones contribute
$n(1+2E_1)$ including their incident losses. The remaining ordered
losses at copies of $a$ total $2bE'$.

The two positive terms involving $E_1,E'$ satisfy
```math
n(1+2E_1-H)+2bE'\ge b+\omega n-2.3. \tag{7}
```
For $n=0$ use $E\ge1/2$. For $n=1$ use $E_1\ge b(a-1)$,
$E'\ge1/2-(a-1)$ and $`H-1+\omega<2.3`$.
If $n\ge2$, then $1+2E_1-H\ge2$ by $`v>\beta`$,
which suffices for $b\le3$. For $b\ge4$ use
$n(1-H-\omega+2b(a-1))-b\ge-2.3$ directly.

**Unequal pairs.** We also have
```math
\mathcal R\ge m(m-6)_+/16+w(w-8)_+/36. \tag{8}
```
For two vertex-disjoint unequal tight high edges of the same
product $i=2$ or $3$, let $z$ be the product of the two smaller
endpoints. Then $`1<z<i`$ and the larger endpoints have product
$i^2/z$. Since $i$ is prime, the two products cannot both be
integers. Hence
```math
\frac{\{z\}}z+\frac{\{i^2/z\}}{i^2/z}\ge
1-\frac{\lfloor z\rfloor\lfloor i^2/z\rfloor}{i^2}\ge1/i^2 .
```
Expand each ordered pair loss by splitting the two coordinate
masses into their incident weights as in Part IV. The ordered
pairs of edges at levels two and three use disjoint terms of
this expansion. None meets an exact copy of $a$, by the
definitions of $m,w$. An edge $x,i/x$ meets edges of its own
level having total doubled weight at most $2(x+i/x)\le2(i+1)$.
The factor for a pair of doubled weights is $1/(4i^2)$, giving
(8).

Substitution in (6) and completion of the square in $m$ prove (4)
since $`\sigma^2+4\ell^2+2.3-K<3.3`$. To obtain (5), instead subtract
$`\omega L_*`$ and complete the two squares in $S,m$. Use
$`1-d>\omega a/4`$ and
```math
(\sigma+\omega)^2+4(\ell+\omega/4)^2+2.3-K\lt 8\omega .
```

## 4. Price comparison

All tight edges of demand at least three give multiplier at least
$t_3$ in the AM–GM argument, and $`t_3-t\le(t_3-1)/4`$.
In units of $t_3-1$ the total shortfall on edges meeting lows is
at most $2S$, and on edges meeting ones at most $n$. Indeed a
high paired with a one has demand at least two, so both endpoints
together use at most half a unit per unit of edge weight.
High pairs cost at most $(m+ab)/4$. Consequently
```math
M(c)\ge Y+(t_3-1)(Y-L_*)\ge Y+\tau (Y-8-J/\omega)
\qquad(0\le\tau\le t_3-1). \tag{9}
```
For the last inequality use (5) and the trivial $M(c)\ge Y$ if
the parenthesis is negative.

Take $`\tau=\min\{t_3-1,(k+1-R)/(R-8)\}`$. Since $`R>k+\beta`$ and
$k\ge40$,
```math
\frac{\tau}{1+\tau}(Y+R-H)
\le\frac{(1-\beta)(2k+2-H)}{k-7}\lt \omega.
```
Thus (9) and $J=(Y-R)(Y+R-H)$ give
$`M(c)\ge R+\tau(R-8)=\min\{Z_3(c),k+1\}`$. This proves (1).

## 5. The tight clique at the boundary

Keep the strict hypothesis $`M(c)<\min\{U(c),L(c)\}`$, and suppose
also $M(c)\le k+\beta+ck/3$. We now give explicit bounds for
the zero-shift realization of this same graph.
With $\tau=\min(c/3,(1-\beta)/k)$, (9) gives
```math
Y-k-\beta\le\tau(8-\beta+J/\omega).
```
Since
$J+2j-1.95=(Y-k-\beta)(Y+k+\beta-H)$, we have
```math
J+.05+2(j-1)\le (3-H)(8-\beta+J/\omega).
```
In particular $`J<53`$. From (4),
```math
S\lt 8.74,\quad n\le36,\quad m\lt 35.56,\quad b\le102,
\quad p\lt 211,\quad w\lt 49.2,\quad\Delta\le28 .
```

The mass in exact copies of $H$ is at least
$Y-n-2S-m-3ab-p-w$. Indeed the excluded unequal product-three
edges meeting an exact copy of $a$ have doubled weight at most
$2ab$. All but at most $\Delta$ pairs within these copies must
have demand three. Delete one endpoint of each deficient pair.
This leaves a clique of demand three of mass greater than $Y-468$.
To check the constant directly from (4) use
```math
\begin{aligned}
2S&\le8(S-\sigma)^2+2\sigma+1/8,\\
m&\le8(m/4-2\ell)^2+8\ell+1/2,\qquad
w\le8w(w-8)_+/36+8 .
\end{aligned}
```
All other deductions, including $H\Delta$, are covered by eight
times their terms in (4). The total is below
$`8\cdot56.3+2\sigma+1/8+8\ell+1/2+8<468`$.

**For $k\ge600$** there are therefore at least 76 copies of $H$.
In (6)–(8), use
$E_1\ge76(H-1)$ and $E'\ge76(aH-2)$.
Either $n\ge1$ or $b\ge1$ would force $`J>53`$, even after
minimizing in $S,m$. Thus $n=b=0$. Now (4) holds with right side
$J+1$ since $`\sigma^2+4\ell^2-K<1`$. By Cauchy's inequality,
```math
L_*=2S+m/4\le2\sigma+2\ell+\sqrt{5(J+1)} .
```
Using the first bound in (9) with the same $\tau$ as above gives
$J+.05\le(3-H)(2\sigma+2\ell-\beta+\sqrt{5(J+1)})$.
This forces $`J<17`$ by substitution at 17 and the derivative there.
In particular
```math
S\lt 5.48,\qquad m\lt 22.52,\qquad p\lt 68,\qquad w\lt 29.8,\qquad
\Delta\le8.
```
Repeating the clique estimate with factor four instead of eight
and $w\le4w(w-8)_+/36+9$ gives a clique of mass greater than
```math
Y-\big(4\cdot18+2\sigma+1/4+8\ell+1+9\big)\gt Y-91.
```

Finally (6) now bounds **all** ordered losses outside the low
block, plus $2\Delta$, by
```math
J+\sigma^2-K+(H-a)m\lt 24 .
```
If $N_H$ counts copies of $H$, this gives
```math
\sum_i\{Hx_i\}\lt 12/N_H\lt 21/(Y-91).
```
For any tight high pair of product $i=2,3$, apply the same
normalized loss argument as in (8) to its products with $H$.
Unless both products are integers, each of the other $N_H-2$
copies contributes at least $2H/(3i)$ in the two ordered
directions. This exceeds the loss allowance in total. Thus tight
product-three high pairs must be $H,H$, and tight product-two
high pairs must be $2/H,H$.
