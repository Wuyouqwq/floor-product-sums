# II. The moving shift, including the last fraction of a lattice cell

Use the normalization of [Part I](01-stable.md). Write $t=k+u$, $\delta=c/(1-c)$, $a_m=m+(m-1)\delta$ for $m\ge1$, $a_0=0$, $`z_m=\sqrt{a_m}`$, $f(v)=\lfloor(1-c)v+c\rfloor$ and $B=\widehat F_c(t)$. The limit $c\downarrow0$ has two scales. The main phases move by order $ck$. Within order $c\sqrt k$ below a lattice point, a growing number of small entries can buy the next numerator. Their mutual loss is quadratic.

## 1. An exact envelope

**Theorem.** There is an absolute $`k_*`$ such that for all $`k\ge k_*`$, simultaneously for all $`0<c<1`$ and $`0\le u<1`$, the following rule gives $B$ exactly. The argument below is qualitative. [Part VIII](08-effective.md) shows that $`k_*=10^{100}`$ suffices for this precise rule. Allowing each fixed tail its own maximal feasible number of main entries yields a sufficient threshold of $10^{12}$ by its Section 5. In the stable region $ck\ge\Lambda=6-2\sqrt2$ no asymptotic cutoff is needed for $k\ge5$, by [Part IV](04-last.md). An enlarged version with small-row offers and maximal padding is exact for **all** rows by [Part VIII, Section 8](08-effective.md). The [rational-input evaluator](shifted.py) implements this version.

Start with $C(k)+P_c(u)$ from Part I. If $ck\ge\Lambda$, stop. Otherwise take the largest of this score and all the following feasible scores. For a positive integer $d$ put
```math
H_d(p)=dC(\lfloor p/d\rfloor)+\lfloor p/d\rfloor j
=\frac{p^2-dp+j(d-j)}{2d},\qquad j=p\bmod d.
```
For each $`d\in\mathcal D=\{2,3,5,6,7\}`$ put
```math
z=z_d,\quad \theta=\theta_d=dt/z,\quad p=p_d=\lfloor\theta\rfloor,\quad v=\{\theta\},\quad j=p\bmod d.
```
A tail entry $y$ has label $b=f(zy)$ in this part. A list of tail labels with sum $S$ is completed to numerator $P$ by $(P-S)/d$ copies of $z$. Require this count to be a nonnegative integer.

### 1.1. Ordinary numerator $P=p$

The base score is $H_d(p)$ plus the following bonus.

| $d$ | $j=0$ | $j\ne0$ |
|---|---:|---:|
| 2, 3 | 0 | 0 |
| 5 | 1 | 0 |
| 6, 7 | 2 | 1 |

When the bonus is zero take a single label $j$ or no label if $j=0$. Otherwise take the following labels, each realized as $a_b/z$. They have cost at most the neutral price $pz/d$ including main copies.

* $`d=5,\ j=0`$ uses $(2,3)$.
* $d=6$, in residue order from 0, uses $(2,3,3,4),(3,4),(2,3,3),(2,3,4),(3,3,4),(2,3)$.
* $d=7$, in residue order from 0, uses $(3,3,3,5),(3,5),(3,3,3),(2,4,4),(3,3,5),(4,4,4),(3,3)$.

For each applicable row of the next table add **one candidate** $H_d(p)+J$ if
```math
\pi_d(Y)=\frac d{z_d}\sum_{y\in Y}y-S\ \le\ v . \tag{1}
```
The increments $J$ are alternatives. In particular the even row of $d=2$ jumps directly from 1 to 3. A superscript $`[m]`$ denotes multiplicity.

| Tail $Y$ | Entries | Label sum $S$ |
|---|---|---:|
|$A(a,l)$|$`h^{[a]},(1/h)^{[l]}`$ with $`h=a_{d-1}/z_d`$|$(d-1)a+l$|
|$M(a,l)$|$`z_e^{[a]},(a_2/z_5)^{[l]}`$, where $(d,e,b)=(2,5,1)$ or $(5,2,2)$|$3a+bl$|
|$X$|$`z_2/z_3,z_3/z_2,z_3/z_2,z_2z_3`$|9|

| $d$ | $j$ | $J$ | $Y$ |
|---:|---|---:|---|
|2|0|1|$M(3,1)$|
|2|0|3|$M(6,0)$|
|2|1|1|$M(5,0)$|
|2|1|2|$M(4,1)$|
|3|0, 1, 2|1|$A(4-j,1)$|
|3|0|2|$X$|
|5|1 to 4|1|$A(6-j,1)$|
|5|0, 2, 3|2|$A(7-j,2)$|
|5|1|2|$M(3,1)$|
|5|4|2|$M(3,0)$|
|5|2|3|$M(4,0)$|
|5|4|3|$M(4,1)$|
|6|1 to 5|2|$A(8-j,2)$|

### 1.2. The extra numerator $P=p+1$

Set $`W=(P-\theta)a_d/\delta>0`$. For a list $\mathcal L$ of integers $`1\le b_i<d`$ put
```math
r=\sum b_i,\quad w=\sum(d-b_i).
```
Use only lists satisfying $r\equiv P\pmod d$, $r\le P$ and $w\ge W$. Add the score
```math
\boxed{\quad
 \frac{P^2-dP+dr-r^2}{2d}
 +\sum_{i\lt j}\left\lfloor\frac{b_i b_j}{d}\right\rfloor .
 \quad} \tag{2}
```
Take entries $`a_{b_i}/z`$ and fill with main copies. Their sum is $Pz/d-\delta w/(dz)$, so $w\ge W$ is precisely the budget constraint. A search bounded independently of $P,W$ is given in Section 4.

In particular let $n$ be the least nonnegative integer congruent to $P$ modulo $d$ such that $(d-1)n\ge W$. There are no lists if $`n>P`$. Otherwise $n$ copies of $1/z$ are feasible as the tail. For $d=2$ this is the only list needed, and the extra score is $((P-1)^2-(n-1)^2)/4$. Two small terms can replace a main term at no loss when moving from zero to two small terms, saving $\delta/z_2$.

### 1.3. The exceptional main value near 2

Put $R=z_4$, $s=a_3/R$. For $J=1,2$ use $n$ copies of $R$, $a$ copies of $s$ and $J$ copies of $1/s$.

| $J$ | $a$ for odd $k$ | $a$ for even $k$ | $n$ |
|---:|---:|---:|---|
|1|2|4|$(2k-3a)/4$|
|2|3|5|$(2k-1-3a)/4$|

Add $C(k)+J$ when $nR+as+J/s\le t$. This branch can win strictly, although it never gives a positive linear gain. Its two sharp windows are in Section 6.

### Proof inputs and scope

The argument for concentration in Section 2, the extra numerator, and the sharp last-transition result in [Part III](03-onset.md) need no unshifted computer-assisted theorem. The ordinary **integer** corrections and the exceptional branch use the local upper bounds and equality cases in the repository. We cite them at the points of use. The proof below works by subsequences. Any failure for arbitrarily large $k$ would give a sequence of failures, and every such sequence has a subsequence on which the formula is proved. The assertion concerns the maximum over budgets. It does not assert the same formula for arbitrary constrained vectors if one fixes a numerator and lets $c,k$ vary without the winning conditions.

## 2. Concentration and the possible main values

Take a maximizing vector of minimum sum $T$, omitting zeros. Existence was proved in Part I. We need only $ck\le16$ for the exact envelope. More generally suppose $`ck\to\lambda\in[0,\infty)`$ with $k\to\infty$ and $`c>0`$. For $`h>0`$ write
```math
\beta_h=(h-1)/2,\qquad \Delta_h=\lambda(1-h^{-2})/2 .
```
After taking a subsequence, either the stable candidate gives the answer or there is $`d\in\{2,3,4,5,6,7\}`$ such that all but $o(k)$ mass consists of exact copies of $z_d$. In the second case put $h=\sqrt d$, $`P=\sum f(z_d y_i)`$ over the whole vector. Then
```math
\beta_h-o(1)\le P/h-k\le u-\Delta_h+o(1),\qquad
0\le\frac{B-C(k)}k\le P/h-k-\beta_h+o(1). \tag{3}
```
In fact the only limiting mass measures are point masses, including at ties among minimum-sum optimizers.

### Compactness of the main values

For the chosen optimizer let $T=\sum y_i$ and
```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt j}\big(y_i y_j-f(y_i y_j)\big).
\tag{4}
```
Since $B\ge C(k)$, we have $T=k+O(1)$ and $D\le3k+1$. The mass of the entries below one is $O(\sqrt k)$ by their pair losses and diagonals. The probability measures $`\mu_k=T^{-1}\sum y_i\,\delta_{y_i}`$ are tight since $\sum y_i^2=O(k)$. Pass to a weak limit $\mu$, supported on $`[1,\infty)`$.

Every two support values have integral product, including a value paired with itself. Otherwise two bounded neighborhoods with nonintegral products bounded away from integers supply $\gg k^2$ losses bounded below by a positive constant, since $f(v)\le\lfloor v\rfloor$. Consequently the support is a subset of $`\sqrt{D_0}\,\mathbb N`$ for some squarefree integer $D_0$. Indeed all its squares are integers with the same squarefree part. Write $h$ for the least support value and $`\pi_q=\mu(\{q\})`$.

If $ck\to\infty$, let $Q$ and $H$ be the mass and count of entries at least one. The inequality $v-f(v)\ge c(v-1)$ for $v\ge1$ gives
```math
D\ge c\big(Q^2-H(H-1)\big).
```
Thus $H/k\to1$, $Q/k\to1$, and $\mu$ is the point mass at one.

Consider any sequence with limit supported at one. Fix small $`\epsilon>0`$ with $`(1+\epsilon)^2<2`$. The mass in $(1,1+\epsilon)$ is at most the mass outside $`[1,1+\epsilon)`$. Otherwise shrink the former group by a factor $1-\eta$ and inflate the latter by $1/(1-\eta)$ for sufficiently small $`\eta>0`$. Scores are preserved or improved and the mass strictly decreases. In this argument a pair in $`[1,1+\epsilon)`$ involving a shrinking entry has product strictly above one and below the second threshold. Hence when $\mu$ is the point mass at one, there are $N=k-o(k)$ exact ones. Put $`b_i=f(y_i)`$ for every term. Equation (4) gives $`E=\sum(y_i-b_i)\le D/(2N)=O(1)`$, and $\ell=k-\sum b_i$ is a bounded nonnegative integer. The non-one terms have total $S=o(k)$. Their correction is at most
```math
S^2/2-C(S-E)=O(S+1)=o(k).
```
If $\ell\ge1$, this cannot cover $C(k)-C(k-\ell)$. If $\ell=0$, their $E\le u$, precluding a strict excess. The lower construction in Part I then gives the answer. Among such maximizing vectors minimum mass forces the relevant price in Part I.

### Narrow bands forced by minimum mass

Assume henceforth that $`ck\to\lambda\in[0,\infty)`$, always with $`c>0`$. For a positive integer $m$ put $`z_m=\sqrt{a_m}`$. We first show that all but $o(k)$ mass lies in the bands
```math
z_{q^2}\le y_i\le(1+\delta)q,\qquad q\in\operatorname{supp}\mu .
\tag{5}
```
We will only need finitely many bands at each $k$, increasing the cutoff slowly enough that all products of two retained entries in bands $q,q'$ are less than $qq'+1$.

To see this, begin with disjoint narrow neighborhoods of finitely many support points, taking their widths small enough that products lie strictly between $qq'-1/2$ and $qq'+1$. In the neighborhood of $q$, any two entries below $z_{q^2}$ lose at least $1/2$ on their pair, so these entries have total mass $O_q(\sqrt k)$. Keeping only the entries at least $z_{q^2}$, we can retain $T-o(k)$ mass by a diagonal choice of the neighborhoods. More explicitly, take increasing finite sets of support points of limiting mass tending to one, and shrinking widths. Use each stage once the masses in its neighborhoods approximate their limits and the total discarded below the thresholds there is $o(k)$. For each fixed $q$, the retained mass in its band is $(\pi_q+o(1))k$.

Among the retained entries, an entry above $(1+\delta)q$ has product with any other retained entry in the $q'$-neighborhood strictly greater than $`(1+\delta)qq'>a_{qq'}`$, and below $qq'+1$. Shrink all such high entries by a common factor slightly below one, inflate the discarded entries by the reciprocal factor, and leave the other retained entries fixed. This preserves every score lower bound. Minimal mass therefore implies that the high entries have mass at most the discarded mass. Removing them proves (5). Write $G$ for the indices now retained, $q_i$ for their band labels, $W$ for the complement, and $`V=\sum_W y_i=o(k)`$.

For $d=h^2$, put $z=z_d$. A useful reference of numerator $p=dn+j$, $`0\le j<d`$, consists of $n$ copies of $z$ and one $a_j/z$, omitting zero. Its score and total are
```math
H_d(p)=dC(n)+nj=\frac{p^2-dp+j(d-j)}{2d},\qquad
n z+a_j/z\le pz/d.
\tag{6}
```
The cost inequality follows from $`a_j\le j a_d/d`$ for $`0\le j<d`$. Whenever $p/h=k+O(1)$, the expansions are
```math
H_d(p)=C(k)+k(p/h-k-\beta_h)+O(1),\qquad
pz/d=p/h+\Delta_h+o(1).
\tag{7}
```
For $h=\sqrt2$, rounding the affordable numerator $2(k+u)/z_2$ down yields
```math
\frac{B-C(k)}{k}\ge u-\beta_{\sqrt8}-\Delta_{\sqrt2}-o(1),
\qquad\beta_{\sqrt8}=\beta_{\sqrt2}+1/\sqrt2 .
\tag{8}
```

### Exclusion of mixtures

Suppose a support point strictly greater than $h$ occurs. Set $`m_i=q_i/h`$ on $G$. The numbers $`dm_i=hq_i`$ and $`dm_i^2=q_i^2`$ are integers. Since
```math
z_{q_i^2}^2-m_i^2z^2=\delta(m_i^2-1),
\qquad
\sigma=\sum_{i\in G}(y_i-m_i z),
```
all summands are nonnegative and $\sigma\gg\delta k$, by the positive mass of a fixed higher band. This estimate remains useful even when $\delta k\to0$.

For $j\in W$ put $`b_j=f((1+\delta)h y_j)`$, and write
```math
A=\sum_W b_j,\qquad M=d\sum_G m_i,\qquad
p=M+A,\qquad p_0=\lfloor d(k+u)/z\rfloor .
```
We have $A=hV+O(1)=o(k)$. Indeed $A\le (1+\delta)hV$, and for each $i\in G$ in the $h$-band the row loss against $W$ is at least $hV-A$. There are $\gg k$ such rows, and (4) bounds their total loss. Thus $p/h=k+O(1)$ since $`\sum_G(y_i-q_i)=O(\delta k)`$. Moreover
```math
pz/d\le T-\sigma+O(\delta V)\lt T.
```
Consequently $w=p_0-p$ is a bounded nonnegative integer.

For $i\in G$ let $`J_i=\sum_{j\in W}f(y_i y_j)-m_i A`$. In the $h$-band we have $J_i\le0$ by construction. In every band,
```math
J_i\le m_i((1+\delta)hV-A)\lt m_i(w+1).
\tag{9}
```
Indeed $`T=Mz/d+\sigma+V\le k+u<(p_0+1)z/d`$, so
```math
(1+\delta)hV-A
\lt w+1-d\sigma/z+O(\delta V)\lt w+1 .
```
It follows that
```math
J_i-m_i w\le \frac d2 m_i(m_i-1).
\tag{10}
```
For $m_i=1$ this is immediate. For $`m_i>1`$, the left side is strictly less than $m_i$, which suffices if $d(m_i-1)\ge2$. The only other possibility is $dm_i=d+1$, which forces $d=1$ since $dm_i^2$ is an integer. Then $m_i=2$ and the integral left side is at most one. Thus for $d\ge2$ each fixed higher band has a strictly positive uniform slack in (10), since the left side lies in $d^{-1}\mathbb Z$.

The score within $G$ is at most $`M^2/(2d)-d\sum_G m_i^2/2`$ by the product bounds. The score within $W$ is at most $V^2/2=A^2/(2d)+o(k)$, and the cross score is $`MA/d+\sum_G J_i`$. Subtracting the affordable score $`H_d(p_0)`$ gives
```math
0\le B-H_d(p_0)\le
\sum_G\left(J_i-m_i w-\frac d2 m_i(m_i-1)\right)+o(k).
\tag{11}
```
For $d\ge2$ the slack on a fixed higher band contradicts (11). For $d=1$ the $\gg k$ entries in the one-band contribute at most $-w$ each. Hence $w=0$ eventually.

In this remaining case $p=p_0=k$, $`m_i=q_i`$, and $`J_i\le C(q_i)`$. Expanding the score exactly, with no asymptotic error, gives
```math
B\le C(k)+\sum_{i\lt j,\ i,j\in W} f(y_i y_j)-C(A).
```
Raise each $y_j$ in $W$ to $`\max(y_j,a_{b_j})`$. Its score against one becomes $b_j$ by monotonicity and the definition of $b_j$. The total increase is at most $`\delta V+\delta A=O(\delta V)<\sigma`$, because $`b_j\le(1+\delta)y_j`$. Append $k-A\ge0$ ones. This yields score at least $B$ and total mass strictly less than $k+V-A+\sigma=T$, contradicting minimal mass. This excludes all mixtures, including ties.

### Pure supports and the possible main values

Now the limit is the point mass at $h\ge\sqrt2$. All entries in $G$ are at least $z$. Shrinking the entries in $G$ strictly above $z$, while inflating $W$ reciprocally, again shows that the shrinking group has mass at most $V=o(k)$. Indeed each affected internal product is strictly above $a_d$ and below $d+1$. Thus there are $N\sim k/h$ exact copies of $z$.

Off the exact copies put $S=\sum y_i=o(k)$, $`b_i=f(zy_i)`$, $`E=\sum(zy_i-b_i)`$, $p=dN+\sum b_i$. By (4), $2NE\le D$, so $E=O(1)$. Here $p$ is the total numerator $P$ of (3), not necessarily the ordinary numerator of Section 1. We have $p/h=k+O(1)$ and
```math
pz/d\le Nz+(z^2/d)S=T+O(\delta S).
\tag{12}
```
Counting the exact copies against the rest gives
```math
B\le H_d(p)+S^2/2-H_d(p-dN)\le H_d(p)+O(S+1).
```
The last inequality follows from $p-dN=zS-E$, $z^2\ge d$, and $H_d(m)\ge m^2/(2d)-m/2$. Equations (7) and (12) now give (3).

For $`h>\sqrt8`$, inequalities (3) and (8) contradict each other. If $h=\sqrt8$, note that $`z_8^2-4z_2^2=3\delta`$. Thus
```math
\lfloor p/2\rfloor z_2/2\le p z_8/8-\Omega(\delta k)\lt T
```
by (12). But the $d=2$ reference at numerator $\lfloor p/2\rfloor$ beats the upper bound $H_8(p)+o(k)$ by a positive multiple of $k$, by (7) and $`\beta_{\sqrt8}-\beta_{\sqrt2}=1/\sqrt2`$. This excludes $d=8$ even when $ck\to0$.

Only $d=2,\ldots,7$ remain. For each, (3) gives $\lambda\le d(3-\sqrt d)/(d-1)$ whenever it is an optimizing limit. For $d=4$, (12) implies $`p/2\le T-\Omega(\delta k)<k+1`$, since $z_4-2\gg\delta$. Together with $p/2-k\ge1/2-o(1)$, this forces $p=2k+1$ and $B-C(k)=o(k)$.

## 3. The ordinary cases

Fix a pure limit with $d=2,\ldots,7$. Remove **all** $m$ exact copies of $z=z_d$. Write $V=o(k)$ for the remaining mass and, on this tail, put
```math
b_i=f(zy_i),\quad S=\sum b_i,\quad
\epsilon_i=zy_i-a_{b_i},\quad e_i=zy_i-b_i,\quad E=\sum e_i .
```
Here $P=dm+S$ is the actual numerator, while $p=\lfloor\theta\rfloor$ and $v=\theta-p$ are as in Section 1. The budget gives
```math
\frac{a_d}{d}(P-\theta)+\sum\epsilon_i
\le\frac{\delta}{d}\sum_{b_i\gt 0}(d-b_i)\le O(\delta V)=o(1). \tag{13}
```
In particular $P\le p+1$. For $d\in\mathcal D$, $P\le p-1$ would give $`B\le H_d(P)+o(k)\le H_d(p)-m+o(k)`$, contrary to (6). For $d=4$, Section 2 already gives $P=2k+1$ and $B=C(k)+o(k)$. Here
```math
E=zT-3m\delta-P\le 2u-1-3ck/4+o(1)
\le 2\sqrt2-2-ck/4+o(1)\lt 0.829, \tag{14}
```
using (8). This branch is handled directly at odd numerator $2k+1$, whether or not it is the floor of $\theta_4$.

### A bounded tail in the ordinary cases

Assume $P=p$ for $d\in\mathcal D$, or $d=4$ as above. We have $E\le v+o(1)\le1+o(1)$ for $P=p$ by (13), and the stronger bound (14) when $d=4$. Also $B\ge H_d(P)$, since $H_4(2k+1)=C(k)$. Define
```math
L=\sum_{i\lt j}\left(\frac{(b_i+e_i)(b_j+e_j)}d-f(y_i y_j)\right)\ge0
```
on the tail. The tail score is at least $H_d(S)$ by the identity $`H_d(P)-H_d(S)=dC(m)+mS`$. Thus
```math
\sum b_i^2+2dL\le(d+2E)S+E^2=O_d(S+1). \tag{15}
```

Suppose $S\to\infty$. Nonprincipal entries of label $d$ with $e_i\le1/4$ are strictly above $z$, and their pair products are below $`(d+1/4)^2/d<d+1`$. Shrink them, inflate the other tail entries reciprocally, and keep exact copies fixed. Minimality bounds their mass by that of the other tail entries. There are $O(1)$ other entries of label $d$. Thus $`d\#\{i:b_i=d\}\le S/2+O(1)`$. By (15) the sum of labels exceeding a sufficiently large constant is at most $S/4$. After taking a subsequence some fixed positive $b\ne d$ occurs $\gg S$ times.

* If $d\nmid b^2$, a pair from this class with both errors below $1/(4b)$ contributes at least $1/d$ to $L$. All but $O(1)$ have this property, contradicting (15).
* If $b=ld$ with $l\ge2$, take a member with error $O(1/S)$. Replacing it by $l$ exact main copies saves positive mass because $`a_{ld}=l a_d+(l-1)\delta`$. Against other tail entries the new score is $l b_j$ and internally the new group earns $dC(l)$. Interactions with the original main block are unchanged. Consequently the old row needs at least $J=dC(l)+1$ positive units above $l b_j$. Choose at most $J$ partners giving these units. The product bound and $\max b_i=O(\sqrt S)$ give
```math
J\le l E+O_d(S^{-1/2})\le l+o(1),
```
which is impossible.

For squarefree $d$ this proves $S=O_d(1)$. The exceptional case $d=4$ also permits $b\equiv2\bmod4$. Let $o$ count the odd labels. It is odd, and $o=1$ is impossible. In fact replace the $m$ main terms by $2m$ ones and raise the remaining entries to $`\max(y_i,a_{\lfloor b_i/2\rfloor})`$. The increase on the tail is $O(\delta S)=o(\delta k)$, whereas the saving on the main part is $m(z-2)\gg\delta k$. The main score increases by $m$, the cross score decreases by at most $mo$, and the remaining score cannot decrease. Thus $o\ge3$.

For $d=4$ use the [unshifted local theorem for main value 2](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md). With odd numerator and offset below $0.829$ it bounds the gain over $H_4$ by 2. Compare with the unshifted vector of $m$ copies of 2 and tail entries $`(b_i+e_i)/2`$. All labels persist and scores can only increase. Choose three indices in the frequent class with $e_i=O(1/S)$ and delete them in succession from this comparison. The numerator remains odd. The change in gain on deleting an entry of label $b$ is the negative of
```math
\frac{b(4-b)}8+
\sum_{j\ne i}
\left(\left\lfloor\frac{(b+e_i)(b_j+e_j)}4\right\rfloor-\frac{bb_j}4\right). \tag{16}
```
The main copies contribute zero. For $b=2$, we have $`2e_j+e_i(b_j+e_j)<2`$ by (14)–(15). The sum is at most $-o/2\le-3/2$. For $b\ge6$, set $T_b=b(b-4)/8\ge b/4$. If the sum reaches $T_b$, at most $2T_b$ positive terms suffice, by half-integrality. Their total is at most $`bE/4+O_b(S^{-1/2})<T_b`$. Thus (16) is negative each time. Three deletions increase the integral gain by at least three, contradicting the cited theorem.

This proves $S=O(1)$ in all ordinary cases. Since $zV=S+E$, every entry is bounded. A positive entry has a scoring partner and is bounded away from zero. Hence the number of tail entries is bounded as well.

### Exact integer corrections for the squarefree classes

For $d\in\mathcal D$, the bounded tail gives $B=H_d(p)+O(1)$ and $E\le v+O(\delta)$. Necessarily $(1-v)/\delta\to\infty$ along an ordinary winning sequence. Otherwise $W$ in Section 1.2 would be bounded along a subsequence. Then a bounded number of labels 1 gives $H_d(p+1)-O(1)$, a linear improvement. Thus $`E<1`$, including the case $v\to1$. For $`d>2`$, comparing $H_d(p)+O(1)$ with the shifted $\sqrt2$ reference in (8) gives
```math
v\le\sqrt{2d}-d/2+o(1),
```
since $`\Delta_{\sqrt d}\ge\Delta_{\sqrt2}`$. These limits lie strictly below $19/20,2/3,7/15,1/4$ for $d=3,5,6,7$ respectively.

We use precisely the following earlier local results. In scaled coordinates $`t_i=b_i+e_i`$, the unshifted score is $`\sum\lfloor t_i t_j/d\rfloor`$, the label sum is $S$, and its increment over $H_d(S)$ depends on the offset $E$. In the stated ranges the upper envelopes are the bonuses and prices in Section 1.1 evaluated at $\delta=0$. They are proved for [root 2](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md), [root 3](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md), [root 5](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-5.md) and [roots 6 and 7](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md), restricting the entries to the available numerator if necessary. We use the [positive-offset equality arguments](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) locally. At a minimum positive offset the local upper bound already equals the target, so every reverse split must preserve the score, just as in that proof. For the even numerator at $d=2$, the local theorem explicitly treats a target increment of 2 reached by a gain of 3. These inputs include finite integer checks.

The proposed tails are attainable. For low labels $`1\le b,h<d`$ the score at $`a_b/z,a_h/z`$ equals $\lfloor bh/d\rfloor$ for small positive $c$. At integer $bh/d$ use
```math
a_b a_h-a_d a_{bh/d}=\delta(1+\delta)(d-b)(d-h)/d\gt 0.
```
At nonintegral products use continuity. In $A$, high and low labels are $d-1,1$, and the high-high, high-low, low-low scores are $d-2,1,0$. In $M$ the high pair scores $e$. A low scores 2 with a high for $d=2$, and 1 for $d=5$. In $X$ the labels are $1,2,2,4$ and the six scores in lexicographic order are $1,1,2,1,3,3$. Counting gives the displayed table. These statements use a finite set of strict comparisons and identities, so one choice of sufficiently small $c$ works throughout.

For the upper bound, replacing the tail by the unshifted scaled coordinates $`t_i=zy_i`$ cannot lower the score because $z^2\ge d$. Suppose a sequence reaches a positive-price increment below its proposed price (use the price of 3 for target 2 at $d=2$, even numerator). Pass to a subsequence with fixed tail labels and edge scores and a convergent tail. The limiting offset must equal the old minimum by the comparison and the assumed upper price. Since the old minimum is strictly below 1, labels persist. Any extra limiting main entries have label $d$ and actual cost at least $z$. Limiting pair scores can only increase. Except for the target 2 just mentioned, the old equality cases have exactly the target gain, so every individual score must be preserved. In that exception at most one unit of score can be lost.

**The $A$ prices.** In the old equality lists the scaled high entries are $d-1$ and the small entries are $d/(d-1)$, with the additional possibility of one merged $2d/(d-1)$ when $l=2$. For $d=3$ the counts $a$ are 1 through 4. For $d=5$ they are 2 through 5 at $l=1$, and $2,7,5,4$ at $l=2$ in residues $0,0,2,3$ respectively. For $d=6$ they are 3 through 7 at $l=2$. Let $x$ be the smallest actual high entry. Its main label gives $`x\ge h=a_{d-1}/z_d`$. Each unmerged small entry must earn 1 against $x$, and a merged one needs 2. Their combined cost is therefore at least $l/x$, strictly more in the merged case since $`a_2>2`$. The total is at least $ax+l/x$, strictly increasing near $(d-1)/\sqrt d$ for all these rows. This proves the claimed price for fixed $a$. In the two cases permitting both $a$ and $a+d$ the larger count is cheaper, since each high contributes
```math
d h/z_d-(d-1)=-\delta/a_d
```
to (1). This explains the choices 4 and 7 at residue zero.

**The $M$ prices.** The old equality lists use $a$ scaled high entries $\sqrt{10}$ and possibly one scaled low entry $4/\sqrt{10}$ for $d=2$, or 2 for $d=5$. Each pair of high entries requires product at least $a_e$, so their sum is at least $a z_e$ by summing the pairwise arithmetic-geometric mean inequalities. For the exceptional target 2 at $d=2$ the six high entries may lose a single edge demand, but the remaining graph still has a perfect matching, giving the same bound. For a low point with $d=5$ its main label already costs $`a_2/z_5`$. When $d=2$ and a low point occurs, let $x$ be the smallest high entry. For $x\le z_5$ the total is at least $`x+((a-1)a_5+a_2)/x`$, decreasing up to $z_5$. For $x\ge z_5$ it is at least $ax+a_2/x$, increasing there. These bounds agree at $z_5$.

**The $X$ price.** The unique old tail, in actual coordinates, is $(2,3,3,6)/\sqrt6$. Write the proposed shifted tail as $(A,B,B,D)$. The five tight edges are $12,13,14,24,34$ with demands $1,1,2,3,3$. Give the first two edges weights $(A+2B-D)/4$ each, edge $14$ weight $(A-2B+D)/2$, and the last two weights $(2B-A+D)/4$ each. They are positive for small $c$ and their incident sums are exactly $A,B,B,D$. Multiply the logarithmic inequalities on these tight edges by the weights and sum. For any competitor $x$ and the proposed vector $y$ this gives $`\sum_i y_i\log(x_i/y_i)\ge0`$, whence $`\sum_i x_i\ge\sum_i y_i`$. This completes the proof of the exact ordinary prices.

### Exact prices for $d=4$

The score in Section 1.3 is immediate from the six edge scores $4,3,1,2,1,0$ on $RR,Rs,R/s,s^2,s(1/s),(1/s)^2$. To see that the price is sharp in this class, use (14). The mass is greater than $k$ because $`RT\ge2k+1+3m\delta>Rk`$ for large $k$. Minimum mass then forces $`B>C(k)`$. The cited $d=4$ local theorem gives $`J=B-C(k)\in\{1,2\}`$ and $E\ge2b_J-1$ for $b_1=2/3$, $b_2=5/6$. Conversely the stated vectors give $T\le nR+as+J/s=k+b_J+3ck/8+o(1)$ by minimality, so $E\to2b_J-1$ on a subsequence with fixed $J$.

By the bounded-tail argument the same limiting equality reasoning applies. The old doubled-coordinate lists, apart from extra 4's, are $`(3^{[a]},4/3)`$ for $a=2,4$ at gain 1 and $`(3^{[a]},4/3,4/3)`$ or $`(3^{[a]},8/3)`$ for $a=3,5$ at gain 2. The numerator $2k+1$ fixes $a$ by parity. Extra limiting 4's cost at least $R$ each and can be made exact because their prescribed scores are the main-to-tail scores. If $x$ is the smallest actual entry of label 3, then $x\ge s$ and the small entries together cost at least $J/x$, strictly more in the merged case. Thus $T\ge nR+ax+J/x\ge nR+as+J/s$, with equality only at the proposed vector. In particular the old split and unsplit minimizers separate at every sufficiently small positive shift.

## 4. Reaching one numerator higher

Assume $d\in\mathcal D$ and $P=p+1$. We prove that (2) suffices even for arbitrary real tails. Its attainability follows from the low-label identity of Section 3. Let $N$ be the number of actual tail labels $`1\le b_i<d`$. By (13)
```math
W+\frac d\delta\sum\epsilon_i\le\sum_{b_i\gt 0}(d-b_i),
\qquad \sum_{b_i\gt d}(b_i-d)\le(d-1)N. \tag{17}
```
Thus $\sum\epsilon_i=O(\delta N)=o(1)$. For each low label $b$, the entries tend uniformly to $b/\sqrt d$, whose square is nonintegral by squarefreeness. Their mutual pair losses are bounded below by a positive constant. By (4), $N=O(\sqrt k)$, so $W=O(\sqrt k)$ and $n$ from Section 1.2 satisfies $n=O(\sqrt k)$. Also $V=O(N)$. This follows directly from (17) for labels other than $d$, including 0. Every remaining label $d$ is strictly above $z$ at distance $o(1)$, with slack internally and toward the exact copies. Reciprocal scaling bounds their mass by the other tail mass.

Replace each label by its residue modulo $d$, discarding zeros and filling to $P$ with main copies. The new list satisfies the three conditions of Section 1.2, since the sum of $d-b$ over positive labels only increases. The actual score is at most (2) for this new list plus $O(1)$. To see this, first compare with the old integer labels, scoring each tail pair $`\lfloor b_i b_j/d\rfloor`$. As $E=O(\delta N)$, the excess over these scores is bounded by
```math
\sum_{i\lt j}\big((b_i+e_i)(b_j+e_j)-b_i b_j\big)=O(\delta N^2)=O(1).
```
Here $\lfloor(h+x)/d\rfloor-\lfloor h/d\rfloor\le x$ for integral $h$ and real $x\ge0$. At fixed $P$ the integer-label score equals
```math
\frac{P^2-dP}{2d}
-\sum_i\frac{b_i(b_i-d)}{2d}-\sum_{i\lt j}\{b_i b_j/d\}.
```
Residue reduction preserves the fractional parts and can only lower the diagonal cost.

Let $M$ count the reduced labels and $`Q=\sum_{i,j}(b_i b_j\bmod d)`$ on the reduced list, including its diagonal. We will use $Q\ge M^2$. This follows from primality for $d\ne6$. For $d=6$ only the block $`\{2,3,4\}`$ needs checking. With counts $x,y,z'$ its contribution is $4x^2+4xz'+4(z')^2+3y^2\ge3(x+z')^2+3y^2\ge(x+y+z')^2$.

Let $J$ be the difference between (2) and the score of $n$ labels 1. By optimality $J\ge-O(1)$. Direct expansion gives
```math
2dJ=\sum_i[b_i(d-b_i)+(b_i^2\bmod d)]-Q-dn+n^2
\le 2dM-M^2-dn+n^2 . \tag{18}
```
Thus $M\le n+O(1)$ and $W\le w\le(d-1)M\le W+O(1)$ by minimality of $n$. Each original label $`b>d`$ adds at least $b-d$ to the weight sum in residue reduction, so all original labels were bounded. Since $\sum\epsilon_i=o(1)$, every actual pair score is now at most the corresponding unshifted integer score for sufficiently large $k$. This removes the $O(1)$ error and proves (2). In a least-sum optimizer the reduction cannot save any mass. Every label above $d$ would save positive mass because $`\delta>0`$, and each surviving label is realized at its lower threshold.

This finishes the proof of the exact envelope. It also proves that a least-sum optimizer can use $\Theta(\sqrt k)$ entries away from the main value on this branch.

### A bounded search for (2)

Set
```math
s=\left\lfloor\frac{(d-1)n-W}{d}\right\rfloor,\qquad
r=n+dq,\qquad S=r-M=\sum_i(b_i-1),\qquad
F=\sum_{i\lt j}\left\lfloor b_i b_j/d\right\rfloor .
```
Then $0\le s\le\min(d-2,n-1)$, $q\ge0$, and the weight condition reads $S\le s+(d-1)q$. The exact gain over the $n$ ones is
```math
J=F-nq-dC(q).
```
For any maximizing list $J\ge0$, so (18) implies $M\le n+2d$. Because $M\ge n+q-s$, both $q$ and $S$ are absolutely bounded. Enumerate only the sorted labels greater than 1 and fill the remaining numerator with ones. Neither $F$ nor $S$ changes upon this padding. This already proves bounded work in terms of the number of arithmetic operations.

Here is a faster variant, also useful for reproducing the small exceptions. Let $`N_*`$ count labels in $`[2,d-2]`$. We have
```math
Q\ge M^2+2N_*(M-N_*)+N_*^2/2\ge M^2+MN_*/2 .
```
Pairs joining the outer labels $1,d-1$ to the middle give residues at least 2. For $d=5$ the middle quadratic form is $4x^2+2xy+4y^2$, and for 6 use the preceding block bound. For 7 split into $`\{2,4\}`$ and $`\{3,5\}`$. Each group gives $4x^2+2xy+2y^2\ge7(x+y)^2/4$ in a suitable order and the cross residues are at least 3. For $d=2,3$ the middle is empty. The diagonal summands of (18) equal $d$ outside the middle and are at most $2d$ inside. Hence
```math
0\le 2dJ\le (M-n)(d-M-n)+(d-M/2)N_*.
```
If $M\ge2d$ we get $M\le n$, thus $q\le s$. Otherwise $q\le M+s-n\le2d-2$. It suffices to test $0\le q\le2d-2$ and, when $`q>s`$, at most $2d-1$ labels in total.

### The extra-level correction by hand

Let $`d\in\{2,3,5,6,7\}`$, $1\le n\le P$, $0\le s\le\min(n-1,d-2)$, and consider lists of labels $`1\le b_i<d`$ subject to
```math
\sum b_i=n+dq\le P,\qquad S=\sum(b_i-1)\le s+(d-1)q,\qquad q\ge0 .
```
Write $`F=\sum_{i<j}\lfloor b_i b_j/d\rfloor`$ and $J=F-nq-d\binom q2$. Put
```math
e=\max(3,d-3),\qquad
F_0(s,n)=[s\ge e,\ n\ge e+2]+[s\ge e+1,\ n\ge e+4].
```
The maximum of $J$ is $F_0(s,n)+I$, where $I=0$ for $d=2,3,5$. For $d=6,7$ put $I=1$ precisely when there exist $`q\in\{1,2\}`$ and $0\le a\le s$ with
```math
n+dq\le P,\qquad F_0(a,n)=F_0(s,n),\qquad n=q+a+t,\quad t\in T_{d,a}.
```
Here are the sets $T_{d,a}$, indexed by $a$. An empty last cell is unused. There are 42 triples $(d,s,n)$ admitting an improvement if the cap on $P$ is ignored.

| $d$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| 6 | 0,1 | 1,2 | 1,2,3 | 2,3 | 3,4 | |
| 7 | 0,1 | 1 | 1,2 | 1,3 | 2,3 | 3 |

In particular $J\le3$. Equality is possible precisely at $s=d-2$ and
```math
(d,q,n)=(6,1,8),(6,1,9),(6,2,9),(6,2,10),(7,1,9),(7,2,10),
```
subject to the cap $n+dq\le P$. The corresponding lists, up to order, are $`22334,\ 222333,\ 2233344,\ 22233334,\ 22444,\ 2244444`$, writing successive labels as digits.

**Proof.** The case $d=2$ is immediate. With $q=0$ each scoring pair uses at least $e$ units of $S$ for $d=5,6,7$ by AM–GM, and scores only one since $`b_i+b_j\le d`$ and $`d^2/4<2d`$. No pair scores for $d=3$. A scoring pair leaves at most one more non-unit label, necessarily 2. No triangle scores on all three pairs, since the only possible sorted triples for $d=6,7$ are $222,223,224,233$ with the last two available only for 7. Thus $F\le F_0(s,n)$. Both positive levels are attained by $(2,e)$ and $(2,2,e)$ respectively, padded with ones.

Now take $q\ge1$. A list consisting entirely of ones gives $J\le0$. Otherwise remove the $\ell$ ones and put
```math
q_0=\lfloor S/(d-1)\rfloor,\quad a=S-(d-1)q_0,\quad
n_0=\sum_{b_i\gt 1} b_i-dq_0,\quad h=q-q_0\ge0 .
```
If the shortened list has $`m>0`$ entries then $`q_0<m`$, so $`n_0=m+a-q_0\ge a+1`$. Its gain $J_0$ satisfies
```math
J_0-J=q_0\ell+hn+d\binom h2. \tag{*}
```
We first analyze the shortened list for $q_0\ge1$.

Let $H$ count the labels $d-1$, let $U,V$ count the even and odd middle labels $2\le b\le d-2$, and put $N=U+V$, $Q=q_0-H$. Then
```math
n_0=N+a-Q,\qquad T=\sum_{\rm middle}(b_i-1)=(d-1)Q+a+H\le(d-3)N .
```
For two middle labels $b,c$,
```math
2\lfloor bc/d\rfloor=b+c-4+\epsilon[b+c\text{ odd}],
\qquad \epsilon=1\ (d=3,5,6),\quad \epsilon=-1\ (d=7).
```
This follows by checking at most ten pairs per $d$. Every $d-1$ scores $b-1$ against a middle label $b$. Consequently
```math
\begin{aligned}
2F&=(N-1)(T-N)+\epsilon UV+2HT+(d-2)H(H-1),\\
2J_0&=-N^2+(a+1+(d-3)Q)N-a+(1-2a)Q-(d-2)Q^2
       +\epsilon UV-H(N-1).
\end{aligned}
```
If $N=0$, including $d=3$, write $p=-Q=\lceil H/(d-1)\rceil$. Then $2J_0=(p-1)(2a-(d-2)p)\le0$. If $N=1$ then $2J_0=Q((d-2)(1-Q)-2a)\le0$.

Suppose $N\ge2$. Completing squares gives
```math
\begin{aligned}
d=5:\quad24J_0={}&4(a^2-a+1)+4(7-2a)Q-20Q^2\\
 &-(3N-2a-2-4Q)^2-3(U-V)^2-12H(N-1),\\
d=6:\quad24J_0={}&4(a^2-a+1)+12Q(3-Q)\\
 &-(3N-2a-2-6Q)^2-3(U-V)^2-12H(N-1),\\
d=7:\quad8J_0={}&(a-1)^2+4Q(3-Q)\\
 &-(2N-4Q-a-1)^2-4UV-4H(N-1).
\end{aligned}
```
For 5 the first line is at most 12 if $Q\ne0$. Otherwise $H\ge1$ gives $24J_0\le28-12$. Hence $J_0\le0$.

For 6 and 7 these identities imply
```math
J_0\le L=1+[a\ge d-3]+[a=d-2].
```
We must compare this with $`F_0(a,n_0)`$, which ordinarily equals $L-1$. For the possible exceptions, $a\ge d-3$ and $n_0=a+1$ would give $N=Q+1$, contradicting $2Q+a+H\le d-3$ and $N\ge2$. When $a=d-2$ and $n_0=d$, one has $N=Q+2$ and $2Q+H\le d-4$. Hence $Q=0,1$, and substitution gives $`J_0\le1=F_0(a,n_0)`$.

It remains to attain $J_0=L$. This forces $Q=1,2$. The maximum allowed sums of the subtracted terms in the last two identities, in increasing order of $a$, are
```math
(4,4,12,4,4)\quad(d=6),\qquad (1,0,1,4,1,0)\quad(d=7).
```
Thus $H=0$, and for 7 also $UV=0$. The only potential obstruction to $H=0$ or $UV=0$ in these deductions, $`N=2,\ a=d-4`$, violates $T\le(d-3)N$. Put $t=N-2q_0$. The remaining square bounds give exactly the candidate sets above, using also that for 7 an odd $a$ requires odd $t$ since all middle labels have the same parity.

For 6 and $q_0=1$, the lists in table order, writing successive labels as digits, are
```math
(34,233),\quad(234,2233),\quad(334,2333,22233),\quad
(2334,22333),\quad(22334,222333).
```
For $q_0=2$ append $34$. For 7 use $N$ labels in $`\{3,5\}`$ if $a$ is even, and in $`\{2,4\}`$ if $a$ is odd. A middle sum $T=6q_0+a$ is possible because $2N\le T\le4N$ in the first case, while $N\le T\le3N$ and $T\equiv N\pmod2$ in the second. All these lists attain $L$, with $`n_0=q_0+a+t`$. In particular $J_0=3$ requires $n_0\ge d+2$.

Finally restore the original list. If $h=0$ and $q_0\ge1$, then $`s\ge a,\ n\ge n_0`$. By (*) and monotonicity of $F_0$, a strict improvement requires $\ell=0$ and $`F_0(a,n)=F_0(s,n)`$, precisely the stated rule. If $h\ge1$, a positive gain requires $d=6,7$, $h=1$ and $n\le2$. Then $J\le1$ since $n=1$ gives $n_0=n+d-\ell\le d+1$, excluding $J_0=3$. For both $n=1,2$ the same gain is already available at $`a=0,\ q=1`$ within the cap.

For equality $J=3$ we need $a=s=d-2$. For 7 the odd $a$ forces all labels even, so $N,T$ determine the list. For 6 the remaining square bound gives $`|U-V|\le1`$. Since $U\equiv T\pmod2$, this determines $U,V$, and then $T$ fixes the number of 4's. This proves uniqueness for each displayed triple.

The elementary bounded search preceding the table gives an independent finite verification. For each sorted list above 1 with label sum $b$ and each $s,q$, test the smallest possible $`n_*=\max(s+1,b-dq)`$, initially ignoring $P$. As $n$ increases the difference $J-F_0$ decreases by at least $q$ per step. The command **python shifted.py verify** checks that all 42 improvements agree with the formula, including the smallest cap $P$ in each case.

## 5. The two scales and the limiting law

### A uniform approximation within three points

Let $\mathcal B$ be the maximum of $C(k)$ and, for $d\in\mathcal D$, the ordinary score $`H_d(p_d)`$ and the extra score from $n$ labels 1 in Section 1.2 when $n\le P$. For every sufficiently large $k$, uniformly in $c,u$,
```math
0\le B-\mathcal B\le3 . \tag{19}
```
The lower bound uses actual constructions. For $`ck<16`$ the ordinary table and the extra-level bound give the upper bound. The proof of Sections 2–4 still applies up to $ck=16$ even if we choose to stop earlier. For $ck\ge16$, $\theta_d\le\sqrt d(k+1)/\sqrt{1+8/k}$, so even $`H_d(p_d+1)<C(k)`$ eventually. The extra score with $n$ labels 1 is at most $`H_d(p_d+1)`$, and Part I applies. The constant 3 is sharp, as shown below. Omitting the extra numerator can instead cost order $k$.

A continuous version follows from $n=W/(d-1)+O(1)$. With $`W_d=(p_d+1-\theta_d)a_d/\delta`$,
```math
B=\max\left(\{C(k)\}\cup\bigcup_{d\in\mathcal D}
\left\{H_d(p_d),\
H_d(p_d+1)-\frac{W_d^2}{2d(d-1)^2}\right\}\right)+O(\sqrt k). \tag{20}
```
Only $W_d=O(\sqrt k)$ can compete since one numerator step adds $O(k)$. Thus the rounding error in this quadratic approximation is $O(\sqrt k)$ where it matters. Formula (20) also follows without the finite shortcut by the elementary bound on $S$ in Section 4, which bounds all gains $J$ by a constant.

### Typical phases

Suppose $`kc\to\lambda<\infty`$. Define
```math
\alpha_d=\frac{\sqrt d-1}{2}+\frac{d-1}{2d}\lambda,
\qquad \gamma_d=\alpha_d+1/\sqrt d .
```
We have $`\theta_d=\sqrt d\,t-(d-1)\lambda/(2\sqrt d)+o(1)`$. The ordinary contribution to $(B-C(k))/k$ is
```math
u-\alpha_d-\{\theta_d\}/\sqrt d+o(1).
```
For an extra level with $W_d=O(\sqrt k)$, replace the last phase term $`-\{\theta_d\}/\sqrt d`$ by $`(1-\{\theta_d\})/\sqrt d-W_d^2/(2dk(d-1)^2)`$. All potentially competitive extra levels are in this range. The exact phases are essential close to a discontinuity.

For fixed $u$ and any sequence $kc_k\to\lambda$, sampling integers uniformly up to a growing cutoff gives the limiting law
```math
G=\left(u-\min_{d\in\mathcal D}\left(\alpha_d+\frac{U_d}{\sqrt d}\right)\right)_+,\qquad
\Pr(G\le x)=\prod_{d\in\mathcal D}[1-\sqrt d(u-\alpha_d-x)]_0^1\quad(x\ge0), \tag{21}
```
where the $U_d$ are independent uniform variables on $`[0,1]`$ and brackets truncate to this interval. The five radicals together with 1 are rationally independent, by averaging over the independent sign changes of $\sqrt2,\sqrt3,\sqrt5,\sqrt7$ in their multiquadratic field. The same is true of their reciprocals together with 1. The geometric sum for each nonzero integer frequency therefore gives equidistribution of $`(\theta_d\bmod d)_d`$, also within either parity of $k$. The extra numerator can compete only within a shrinking distance of the next integer, a set of density zero. Equation (21) describes weak convergence, allowing an atom at zero.

The density of strictly positive ordinary wins by index $d$ is
```math
\sqrt d\int_{\alpha_d}^{\min(u,\gamma_d)}
\prod_{e\in\mathcal D\setminus\{d\}} [1-\sqrt e(s-\alpha_e)]_0^1\,ds, \tag{22}
```
interpreting an empty interval as zero. This is positive exactly when $`\alpha_d<u`$. Indeed $\gamma_2$ is the smallest upper endpoint. Either $\lambda\ge6-4\sqrt2$ and $\gamma_2\ge1$, or $\lambda\le6-4\sqrt2$ and $`\alpha_7<\gamma_2`$, by checking the endpoints of this affine inequality. Thus, allowing any $`u<1`$, the upper scale for a positive linear win is
```math
\Lambda_d=\frac{d(3-\sqrt d)}{d-1},\qquad
\max_{d\in\mathcal D}\Lambda_d=\Lambda_2=6-2\sqrt2 . \tag{23}
```
On any subsequence with a fixed positive margin in the normalized score, Section 2 and the envelope force the corresponding pure main value for every minimum-sum optimizer.

For sharpness of (19), take $u=0.95$, $kc\to0$, $p_2$ even and $`\{\theta_2\}`$ close to $0.98$. The effective cost $\alpha_2+0.98/\sqrt2$ lies below $0.91$. Choose the other four costs above $0.92$, away from phase endpoints. These strict conditions hold on an open box of positive density. The last even price for $d=2$ tends to $`6\sqrt{10}-18<0.98`$. This gives $B-\mathcal B=3$.

### Returning to the original budget

For fixed **original** budget $t$, the value $F_c(t)$ equals $F_0(t)$ for all sufficiently small positive $c$. Indeed
```math
F_0(t)\le F_c(t)\le F_0(t/\sqrt{1-c}),
```
and $F_0$ is right-continuous by the bounded integer score and closed demand-graph argument of Part I.

At a fixed **normalized** budget $`t>0`$ with $t\notin\mathbb Z$ we have
```math
\boxed{\ \lim_{c\downarrow0}\widehat F_c(t)
    =F_0(t^-)+\mathbf1_{\{t=2\sqrt2\}}.\ } \tag{24}
```
At an integer $k$ the normalized value equals $C(k)$ even at zero shift, by $T^2-2B\ge T-1/4$ in Part I (the case $k=0$ is immediate).

**Proof of (24).** Slightly enlarging any vector of sum strictly below $t$ preserves all its positive demands for small $c$. This proves the lower bound $F_0(t^-)$. Suppose some $`c>0`$ gives $`B>F_0(t^-)`$. Then the same integer demands at zero shift must have minimum total mass exactly $t$. Every edge of demand at least two is slack there. A coordinate $`q>1`$ can have a tight product only with $1/q$. For each such $q$, scale all copies of $q$ by a factor close to 1 and all copies of $1/q$ by its reciprocal. Both directions are feasible for the unshifted demands. In particular, no group can be missing its partner, and their counts satisfy $`L_q=q^2 H_q`$ with the smaller entries counted by $L_q$.

Write $L=\sum L_q$, $H=\sum H_q$, let $n$ count the ones, and let $S$ be the common total mass on either side of one. As $t=2S+n$ is nonintegral we have $`S>1`$. Then $`L>H`$, $`\sum_{y_i>1}y_i^2=L`$ and
```math
D=t^2-2B\ge S^2+L+n+2nS .
```
But $`B>C(k)`$, so $`D-t\le 2ut-u-u^2-2<2t-4`$ as $`t>2`$. This forces
```math
(S-3)^2+L-5+2n(S-1)\lt 0.
```
Consequently $L\le4$. If $H=1$ then $L=S^2$ and $`2(S-1)(S-2+n)<0`$, giving $n=0$ and $L=2$ or 3. The latter case scores at most $3=C(3)$. If $H\ge2$ then $`S>2`$, $L\ge3$ and the same inequality forces $n=0$. Only one reciprocal pair of values is possible, since two groups would both have counts $(1,2)$ and hence the same value. For $(H,L)=(2,4),(3,4)$ the scores are at most $10,15$ respectively, already attained at integers 5 and 6. For $(2,3)$ the budget is $2\sqrt6$ and the score at most 7, reached earlier by $(\sqrt3,\sqrt3,1/\sqrt3,1/\sqrt3)$ at $8/\sqrt3$.

The remaining case $(1,2)$ gives $(\sqrt2,1/\sqrt2,1/\sqrt2)$ at $t=2\sqrt2$, earning 2 for all $c$. Two unit edges require total at least $2\sqrt2$ whether they meet or not, and one edge of demand two costs at least as much. Thus the left limit is 1. This proves (24), in fact bounding $\widehat F_c(t)$ above by the right side for every $`c>0`$.

Parts [VI](06-original.md) and [VII](07-discrepancy.md) study perturbations at growing budgets.

**A linear discrepancy even with $kc\to0$.** Take $u=1/3$ and integers $k\to\infty$ along which $`x=\{\sqrt2(k+u)\}\to0`$ through positive values. Write $P=\lfloor\sqrt2(k+u)\rfloor$. Choose $`\delta>0`$ such that
```math
\frac{a_2}{2}(P-\theta_2)=\frac{\delta\sqrt k}{5}.
```
A solution exists between 0 and $4x/k$. The left side minus the right side starts at $-x$ and ends at $`(\sqrt2-1+o(1))x>0`$. Then $kc\to0$, $p_2=P-1$ and $W_2=2\sqrt k/5$. Only the extra level beats the baseline at linear order, with
```math
\frac{B-C(k)}k=\frac13-\frac{\sqrt2-1}{2}-\frac1{25}+o(1).
```
The unshifted answer is higher by $k/25+o(k)$. To check it, apply (19) at each $k$ with a sufficiently small auxiliary positive shift and **original** budget $t$. By right-continuity the value is then $F_0(t)$, the ordinary numerators are $`\lfloor\sqrt d\,t\rfloor`$ and the extra levels are unavailable. The ordinary $d=2$ score gives the assertion. This example needs about $2\sqrt k/5$ entries $1/z_2$ in its least-sum realization.

## 6. Sharp windows for the two constant gains near main value 2

Write $b_1=2/3$, $b_2=5/6$, $t_1=13/\sqrt5-5$, $t_2=4\sqrt5-8$, and let a strict excess mean $`B>C(k)+P_c(u)`$. Use the Section 1.3 notation and $U_{4,j}=nR+as+j/s$ for its price with $J=j$.

Set $`\lambda_{4,j}=8(t_j-b_j)/3`$. Then
```math
\lambda_{4,1}=0.392293532887\ldots,\qquad
\lambda_{4,2}=0.295836204442\ldots .
```
If $ck\to\lambda$ and a minimum-sum optimizer tending in mass to main value 2 has a strict excess with gain $j$, then
```math
b_j+3\lambda/8-o(1)\le u\le t_j+o(1),\qquad
\lambda\le\lambda_{4,j}.
```
Indeed the lower bound follows from Section 1.3 and the price expansion, and strict excess requires $`u<\tau_j(c)`$, where the shifted jump prices near zero are
```math
\tau_1(c)=(13+10\delta)/\sqrt{a_5}-5,\qquad
\tau_2(c)=4\sqrt{a_5}-8.
```
In particular $`\tau_j(c)\to t_j`$ from above.

Conversely, for each $j=1,2$ and every $`0<\lambda\le\lambda_{4,j}`$, take $c=\lambda/k$. For $\lambda=0$, take any $`c>0`$ with $ck\to0$. One can choose a fixed $u$ so that a set of $k$ of positive lower density has
```math
P_c(u)=j-1,\qquad B=C(k)+j.
```
On this set the unique minimum-mass optimizer is the vector of Section 1.3, up to permutation and zeros. Either parity of $k$ may be prescribed. In particular both upper endpoints are attained in this sense.

**Proof.** For fixed $`\lambda>0`$, expansion of the cost gives
```math
nR+as+j/s=k+b_j+3\lambda/8+
\left(\frac{39\lambda}{128}-\frac a8-\frac{7j}{36}
                 -\frac{3(j-1)}{16}\right)c+O(c^2).
\tag{25}
```
Indeed $R=2+3\delta/4-9\delta^2/64+O(\delta^3)$, $s=3/2+7\delta/16+O(\delta^2)$, $1/s=2/3-7\delta/36+O(\delta^2)$, and $n=k/2-3a/4-(j-1)/4$. The coefficient of $c$ in (25) is negative in both rows throughout the claimed ranges.

For $j=1$, choose $u=t_1$. For $j=2$ and $`0\le\lambda<\lambda_{4,2}`$, choose any
```math
5/6+3\lambda/8\lt u\lt \min\{t_2,\sqrt2-1/2+\lambda/4\}.
```
Such a choice exists because $`\lambda_{4,2}<8(\sqrt2-1/2-5/6)`$. At $\lambda=\lambda_{4,2}$ choose $u=t_2$. Equation (25) proves feasibility even when $u=b_j+3\lambda/8$. For $\lambda=0$ the limit $`U_{4,j}-k\to b_j<u`$ suffices. The shifted jump prices give $P_c(u)=j-1$, so there is a strict excess for all sufficiently large $k$.

It remains to force global optimality. For these choices of $u$,
```math
u\lt \sqrt2-1/2+\lambda/4\le\beta_h+1/h+\Delta_h
\qquad(h=\sqrt d,\ d=2,3,5,6,7).
```
Here $\beta_h+1/h$ is increasing for $h\ge\sqrt2$. For each such $h$ the closed interval $`[\beta_h,u-\Delta_h]`$ therefore has length strictly less than $1/h$, or is empty. There exists an open arc of $`\{kh\}`$ on which no integer $p$ satisfies $`p/h-k\in[\beta_h,u-\Delta_h]`$, even after a fixed small enlargement of that interval. Choose one such arc for each $h$. The numbers $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are linearly independent over the rationals. Thus the five phases visit the product of the arcs with positive density, also within either prescribed parity class. This follows directly from the geometric sum for each nonzero integer frequency and the equidistribution criterion.

On the selected set, (3) excludes every limiting support except the point mass at 2. The local theorem then gives $B-C(k)\le2$. For $j=1$ it also excludes a gain of 2 because $`u=t_1<5/6`$. The explicit constructions attain the resulting upper bounds, and Section 3 gives the stated uniqueness.
