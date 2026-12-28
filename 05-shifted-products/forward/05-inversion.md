# V. Exact inversion from one Pell pair and sixteen exceptional rows

Use the normalization of [Part I](01-stable.md) and let $q=\sqrt{(2-c)/(1-c)}$. We ask for the **last row with a strict two-value win**. Write $J(c)$ for the largest integer $k\ge5$ for which some vector of $n$ copies of $q$ and $\ell$ copies of $1/q$ beats $C(k)+P_c(u)$ for some $`0\le u<1`$. Write $J_3(c)$ for the analogous largest $k$ subject instead to
```math
n(n+\ell-1)\ge C(k)+3,\qquad nq+\ell/q\lt k+1 .
\tag{1}
```
Both use the default value 4 for an empty set. Thus $J_3\le J$. [Part IV](04-last.md) proves that $k_0(c)=J(c)+1$ for arbitrary real lists, including the default case. The present paper computes $J$ using only the two indicated values and Part I. This makes the direction of the dependencies explicit.

## The formula

For **every** $`0<c<1`$, take the maximum of $J_3(c)$ and the first components $k$ of the following triples $(k,n,\ell)$ passing the specified test. The result is $J(c)$.

| Test | Triples |
|---|---|
| $`nq+\ell/q<k+1`$ | $(6,4,1),(8,5,2),(11,7,2),(13,8,3),(20,12,5),(23,15,3),(28,19,2),(30,19,5),(45,31,2),(74,51,3)$ |
| $`(n-2)q+\ell/q<k-2`$ | $(16,11,1),(18,11,4)$ |
| $`(n-4)q+(\ell+1)/q<k-4`$ | $(115,79,5),(132,92,3),(161,113,2),(260,183,2)$ |

Every test is strict and **all sixteen corrections are necessary**. For any row of the table write the test as $`Nq+L/q<B`$. The exact upper endpoint of its interval of validity is
```math
q_*=\frac{B+\sqrt{B^2-4NL}}{2N},\qquad c_*=\frac{q_*^2-2}{q_*^2-1}.
\tag{2}
```
In particular define $c_-$ by $(N,L,B)=(190,5,273)$ and $c_+$ by $(179,3,256)$. These are $0.01140774415\ldots$ and $0.01158440649\ldots$. Then
```math
\begin{aligned}
 J(c)&=J_3(c) &&(0\lt c\lt c_-),\\
 J(c)&=260\gt J_3(c) &&(c_-\le c\lt c_+).
\end{aligned}
```
The win in the second interval uses $(183,2)$ and gives exactly two additional points. Both the cutoff row 260 and the endpoint $c_-$ are therefore sharp.

The [integer verifier and evaluator](two_value.py) provides `last_witness(c)`. For a rational input such as `"0.0115"` it returns $(260,183,2)$, with the last two components giving the high and low counts. It returns `None` when $J=4$. Running the script without arguments checks the finite assertions below. The threshold table stored as `RECORDS` in the same file is reproduced by `certified_ranges()` and displayed below. For each integer in the first column’s inclusive range, the condition $`J(c)<k`$ is exactly $`c\ge c_*`$ with (2) and the displayed $N,L,B$. The internal grid certificate $a$ satisfies $`a/10^6<c_*\le(a+1)/10^6`$.


| $k$ | $(N,L,B)$ | $k$ | $(N,L,B)$ |
|---|---|---|---|
|14–16|$(9,1,14)$|87–98|$(67,5,99)$|
|17–18|$(9,4,16)$|99–103|$(72,2,104)$|
|19–20|$(12,5,21)$|104–115|$(75,6,111)$|
|21–23|$(15,3,24)$|116–127|$(87,6,128)$|
|24–28|$(19,2,29)$|128–132|$(88,4,128)$|
|29–30|$(19,5,31)$|133–144|$(100,4,145)$|
|31–35|$(23,4,36)$|145–156|$(108,5,157)$|
|36–40|$(27,3,41)$|157–161|$(109,3,157)$|
|41–45|$(31,2,46)$|162–173|$(121,3,174)$|
|46–47|$(31,5,48)$|174–185|$(128,6,186)$|
|48–52|$(35,4,53)$|186–202|$(141,4,203)$|
|53–57|$(39,3,58)$|203–214|$(149,5,215)$|
|58–59|$(39,6,60)$|215–231|$(162,3,232)$|
|60–64|$(43,5,65)$|232–243|$(169,6,244)$|
|65–69|$(47,4,70)$|244–255|$(177,7,256)$|
|70–74|$(51,3,75)$|256–260|$(179,3,256)$|
|75–76|$(51,6,77)$|261–272|$(190,5,273)$|
|77–81|$(55,5,82)$|273–284|$(198,6,285)$|
|82–86|$(59,4,87)$|285–301|$(211,4,302)$|

## 1. The price test and a size bound

Let $h_j$ be the location of the $j$-th jump of $P_c$, clipped at one, with $h_j=1$ for $j\ge3$. Explicitly,
```math
h_1=\min\{1,2q-2,(10q^2-7)/\sqrt{4q^2-3}-5\},\qquad
h_2=\min\{1,4q-1/q-4,4\sqrt{4q^2-3}-8\}.
```
The exact score is $n(n+\ell-1)$. A positive gain $j=n(n+\ell-1)-C(k)$ provides a strict win exactly when
```math
T=nq+\ell/q\lt k+h_j . \tag{3}
```
Equality is insufficient since the stable score at a jump already includes its new point.

For any win, multiplication of $T$ by $\sqrt{2-c}$ and AM-GM give
```math
(k+1)\sqrt{2-c}\gt
\frac n{\sqrt{1-c}}+(n+\ell-1)\sqrt{1-c}+\sqrt{1-c}
\gt \sqrt2(k-1/2)+\sqrt{1-c}.
```
Thus for $`0<c<1/5`$,
```math
kc\lt (\sqrt2+\sqrt{2-c})(\sqrt{2-c}+1/\sqrt2-\sqrt{1-c})\lt 3.5 .
\tag{4}
```
For the last inequality bound the first factor by $2\sqrt2$ and the last negative term by $-\sqrt{4/5}$.

For $c\ge1/5$ the same argument gives $`kc<6`$, so $`k<30`$. Here $h_j=1$ for all positive $j$. For $5\le k\le29$ and $`1\le n<2(k+1)/3`$ take $\ell=\max(0,\lceil(C(k)+1)/n\rceil-n+1)$. The minimum of $nq+\ell/q$ on $q\ge3/2$ occurs at $\max(3/2,\sqrt{\ell/n})$. Checking this minimum against $k+1$ leaves only $(5,3,2),(6,4,1),(8,5,2),(11,7,2)$, all increasing in $q$ on the required interval. The upper endpoint in $q$ for the first is $1+1/\sqrt3$, below $(7+\sqrt{33})/8$ for the second. None of these four admits gain three at an affordable price, since adding one further small entry already reaches or exceeds $k+1$. The last three rows therefore settle this range. For $`0<c<1/5`$ the row $(13,8,3)$ always wins, as checked in Section 3. Hence only $k\ge14$ requires further analysis.

## 2. A three-point win in the same row or twelve rows later

Suppose $k\ge261$ and there is a strict win of gain one or two. By (4), $`c<0.0135`$. Put
```math
m=2n+\ell-1,\quad R=m^2-2k(k-1),\quad D_*=2R-1=2m^2-(2k-1)^2 .
```
Then
```math
j=\frac{R-(\ell-1)^2}4,\qquad
T=\frac{(m+1)q}2-\frac{\delta\ell}{2q}.
```
If $R\ge12$, replacing $\ell$ by $\ell-2$ and adding one main copy gives gain at least three. Indeed $\ell\le2$ would already give gain at least three by integrality. For $\ell=3$, $R\ge12$ suffices, and for $\ell\ge4$ the square decreases by at least eight. This costs an additional $`\delta/q<0.010`$, whereas $`h_2\le4q-1/q-4<0.972`$. Hence (1) holds.

If $`R<12`$, the congruence $R\equiv m^2\bmod4$ and $R\ge4$ give $`D_*\in\{7,9,15,17\}`$. Divisibility by 3 of $2m^2-(2k-1)^2$ forces divisibility by 9, excluding 15. For the three remaining values, $\ell\le2$ by the gain formula and parity. In particular $`D_*=17`$ gives even $\ell$. For $7,9$ only gain one is possible.

Take $`k'=k+12,\ m'=m+17`$ and choose $\ell'=0$ or 1 with the required parity. Since $`m>\sqrt2(k-1/2)`$,
```math
R'=R+34m-48k+25\gt 13 .
```
This gives gain at least three. Its price relative to its new row increases by at most
```math
T'-k'-(T-k)\le 17q/2-12+\delta/q .
```
For $`D_*=7,9`$ this is below $0.072$ while $`h_1<0.84`$. For $`D_*=17`$ we have $k\ge936$. Indeed for $`261\le k<936`$ put $m=\lfloor\sqrt{2k(k-1)}\rfloor+1$ and check $2m^2-(2k-1)^2\ne17$ by integer arithmetic, as in the verifier. Only this $m$ is possible since $R=9$ and consecutive squares differ by more than nine here. Thus $`c<0.00375`$ by (4). Now the relative price increase is below $0.035$ and $`h_2\le4\sqrt{4q^2-3}-8<0.958`$. The comparisons follow by substituting the respective rational upper bounds for $c$ and squaring. In all cases the new price is strictly below $k'+1$.

This proves that every two-value win in rows $k\ge261$ implies a three-point win in row $k$ or $k+12$. It does not require that $k$ be the last winning row.

## 3. The sixteen price simplifications

All table tests have $`2N>L`$ and are strictly increasing on $q\ge\sqrt2$. For $`c<1/5`$ the first three triples are immaterial since row 13 wins. The remaining thirteen tests are exactly (3) for the respective witnesses. Their gains are one at $16,18$ and two elsewhere.

* For $16,18$ the price is below $k+0.74$ at $c=0.1$, while $`h_1>0.8`$ throughout. For $`0.1\le c<1/5`$, $h_1=2q-2$.
* For the first line starting at $13$, the price is below $k+0.81$ at $c=0.031$, while $`h_2>0.94`$ throughout. For $c\ge0.031$ one has $h_2=1$. At $k=13$ the full-budget inequality holds precisely for $`q<3/2`$.
* For the last line the price is below $k+0.87$ at $c=0.01$. For $c\ge0.01$, $h_2=\min(1,4q-1/q-4)$, since the derivative in $q$ of $4\sqrt{4q^2-3}-8$ exceeds that of $4q-1/q-4$ and the former is larger at $0.01$. The stated test expires before $0.031$. At its root, $`4q-1/q-4<1`$, as is also seen from the grid upper endpoints $0.026521,0.023221,0.018873,0.011585$.

All price comparisons with rational cutoffs here are simple squared integer inequalities, included in the verifier. In particular (2) always uses the larger root.

## 4. Finite certificate and inversion

For $14\le k\le260$ and target $j=1,2$, enumerate
```math
1\le n\le\lfloor(k+1)/\sqrt2\rfloor,\qquad
\ell=\max\left(0,\left\lceil\frac{C(k)+j}{n}\right\rceil-n+1\right).
```
For fixed $n$ and a given positive gain this is the least feasible low count. If the achieved gain is larger than $j$, the same vector is considered at the higher target or by (1). We need only gains exactly $j$ here. Discard a case if $n\sqrt2+2\ell/3\ge k+1$. This is a lower price bound for $`q\in[\sqrt2,3/2]`$. Every remaining case has $2n-\ell\ge18$, as the script checks. A necessary condition is the full-budget test and also the test with $(N,L,B)=(n-2,\ell,k-2)$ for $j=1$ or $(n-4,\ell+1,k-4)$ for $j=2$. These are increasing tests in $q$. Exclude the designated cases in this range from this comparison.

To compare endpoints use $D=10^6$. For each increasing test let $b$ be the first grid index for which it fails, computed by bisection with the exact condition
```math
[N(2D-a)+L(D-a)]^2\lt B^2(2D-a)(D-a)
\quad\text{at }c=a/D .
```
For two necessary tests use the smaller $b$. If $b=0$ the case cannot occur. For each of the 28 remaining triples the verifier finds a designated triple or a gain-three witness at a row at least as large with strictly larger grid index. Its test therefore still holds whenever both necessary tests hold. This covers the full real parameter interval, including grid points.

For gain-three references the script enumerates the same $n,\ell$ calculation with $j=3$ through $k=350$, retaining the same cheap lower price test and checking monotonicity. This is enough for the finite dominance check. By (4) it is also exhaustive whenever $`0.01\le c<1/5`$. Section 1 deals with $c\ge1/5$. At each designated test's grid index $b$, take $c=(b-1)/D$. The verifier checks that no higher designated row and no gain-three row at or above this one succeeds. Hence every listed correction is indispensable.

The largest upper endpoint for (1) at $k\ge260$ is attained by $(272,190,5)$, as certified by the strictly separated grid indices. The cutoff (4) excludes rows beyond 350 at this endpoint and above. For smaller $c$ this same increasing test still succeeds, proving the two assertions involving $`c_-,c_+`$. The same endpoint procedure applied in descending order gives 38 consecutive ranges from $k=14$ through $301$ in the table above. A threshold's exact formula is (2), so the grid only certifies the ordering.

## 5. Three prices and one numerator

Write $q=\sqrt{(2-c)/(1-c)}$, $\delta=c/(1-c)$ and $\alpha=c/(2-c)=\delta/q^2$. Use $n$ copies of $q$ and $\ell$ copies of $1/q$. With $m=2n+\ell-1$ the score and mass are
```math
S=n(n+\ell-1)=\frac{m^2-(\ell-1)^2}{4},\qquad
T=\frac q2(m+1-\alpha\ell).
```

### Minimum mass at any target

Suppose $k\ge13$ and $`kc<7/2`$. For **any** positive integer $j$ put
```math
Z_j=2k(k-1)+4j,\qquad m_j=\lceil\sqrt{Z_j}\rceil,\qquad
L_j=\max\{L\in\mathbb Z_{\ge0}: L^2\le m_j^2-Z_j,\ L\equiv m_j\pmod2\}.
```
The set is nonempty since $4\mid Z_j$. If $`m_j>\lceil3k/2\rceil`$ the target $C(k)+j$ is impossible below $k+1$. Otherwise the unique cheapest two-value list reaching at least that target is
```math
n_j=(m_j-L_j)/2,\qquad \ell_j=L_j+1,\qquad T_j=n_jq+\ell_j/q .
```

Indeed $`T<k+1`$ and AM-GM give
```math
2\sqrt S+\sqrt{1-c}\le T\sqrt{2-c}
\lt (k+1)\sqrt2,\qquad
2\sqrt S\lt \sqrt2(k+1/2)\lt 3k/2 ,
```
since $`c<7/(2k)<1/2`$. Every feasible numerator has $m\ge m_j$. At equality one must maximize $\ell$ to minimize mass, giving the stated list. For $m=m_j+a$ with $a\ge1$ write $\ell=L_j+1+d$. Maximality and congruence give $`m_j^2-Z_j\le L_j^2+4L_j`$. Consequently
```math
d^2+2L_jd\le4L_j+2m_ja+a^2,\qquad d\le a\sqrt{2m_j+1},
```
the second inequality being immediate for $d\le1$. But
```math
\alpha^{-1}\gt 4k/7-1\gt \sqrt{3k+2}\ge\sqrt{2m_j+1}
```
since $`16k^2-203k-49>0`$. Thus $`T-T_j=q(a-\alpha d)/2>0`$.

In particular let $`h_1,h_2`$ be the stable jump prices clipped at one, and $h_3=1$. A strict two-value win in this row is equivalent to
```math
T_j\lt k+h_j\qquad\text{for at least one }j=1,2,3.
```
The **earliest winning budget** is the least of the $T_j$ passing these tests. To see necessity, take $j$ to be the actual gain over $C(k)$ capped at three. Sufficiency follows by taking $u=T_j-k$, positive by the diagonal bound. This also proves the formula when a list overshoots its target. In evaluating the last two-value row these three tests replace all enumeration over $n$. Rows with $kc\ge7/2$ and $`c<1/5`$ have already been excluded by the elementary size bound.

### An entire late row

Suppose $k\ge13$, $`0<c\le1/5`$ and $kc\ge2$. Every two-value list with $`T<k+1`$ and $`S>C(k)`$ has
```math
\boxed{\,m=m_1\,}.
```
This applies even to lists that are not cheapest. Indeed, writing $s=\ell/q$,
```math
s^2+2n+\delta n^2=T^2-2S\lt 3k-1.
```
Thus $`\ell<(3/2)\sqrt{3k-1}`$ and $`n>2k/5`$. Otherwise $S\ge C(k)+1$ would give $`\ell\ge17k/20-1/4>(3/2)\sqrt{3k-1}`$ for $k\ge13$. Using $\delta\ge2/k$ now gives $`s^2<47k/25-1`$. If $m\ge m_1+1$ then $`m+1>\sqrt2(k-1/2)+2`$. Hence
```math
T-k\gt \sqrt2-\frac12+
ck\left(\frac14+\frac{2}{5k}-\frac{5\sqrt{47k/25-1}}{8k}\right)\gt 1 .
```
Here $q/\sqrt2\ge1+c/4+c^2/5$ by squaring, and $\delta\le5c/4$. The bracket exceeds $.045$ since $`\sqrt{47k/25-1}<.328k+.64`$ for $k\ge13$, again by squaring.

Thus at any $t=k+u$ take $p=m_1+1$ and let $l$ be the least **positive** integer of parity $p$ with
```math
l\ge (p-2t/q)/\alpha.
```
The best two-value score above the baseline, if positive, is
```math
B_2(t)=\frac{m_1^2-(l-1)^2}{4}\qquad (l\le p).
```
Omit this score if $`l>p`$. For even $p$, two small entries replace zero at equal score and lower mass, explaining the positive convention. The resulting counts $((p-l)/2,l)$ uniquely minimize mass at that score among winning two-value lists.

Wherever the structural theorem forces a two-value least-mass optimizer at a strict excess, the **unrestricted** value throughout the row is therefore
```math
\widehat F_c(t)=\max\{C(k)+P_c(u),B_2(t)\}.
```
There the three-price test also gives the first unrestricted strict excess. Without that structural hypothesis the conclusions here concern the two-value family.

## 6. At most 68 tests for every $`0<c\le0.01`$

Write
```math
\alpha=\sqrt2,\quad \Lambda=6-2\alpha,\quad N=\Lambda/c,\quad
s_*=(113-44\alpha)/14,\quad a=\lceil N-5/\sqrt c\rceil,\quad
q_0=(\alpha-1)/2.
```
Here $\alpha$ resumes its meaning in Part III. In this section $r=q=\sqrt{2+\delta}$. Put $`m_k=m_3`$, $`l_k=\ell_3`$ and $`T_k(c)=T_3`$ from Section 5, where the subscript 3 denotes the target in row $k$. Then
```math
\boxed{\quad J(c)=J_3(c)=\max\{k:\ T_k(c)\lt k+1,\quad
  \max(300,\lceil2.93/c\rceil,a)\le k\lt N-s_*\}.\quad} \tag{5}
```
In fact Section 4 proves the first equality. For a three-point hit at any $k\ge300$ the size bound (4) and Section 5 show that $T_k$ is the cheapest price. Thus it suffices to prove the sharp upper cutoff for $ck\ge2.93$, existence in the indicated range and the small size of the search. These are uniform in $c$ including arbitrarily close approaches to a price endpoint.

### Upper cutoff

For a hit with $k\ge300$ and $ck\ge2.93$, holding the numerator
inequality at gain three and minimizing over real $l$ gives
```math
T_k(c)\ge\frac{\sqrt{1-c}+\sqrt{2k(k-1)+12}}{\sqrt{2-c}} .
```
Indeed use $\sqrt{H+v^2}-dv\ge\sqrt{H(1-d^2)}$ with $v=l-1$,
$H=2k(k-1)+12$, $d=c/(2-c)$. After squaring, the hit implies
```math
ck^2\lt F(k+1)-15,\qquad
F=6-2c-2\sqrt{(2-c)(1-c)}\le\Lambda+.13c .
```
The inequality for $F$ follows by squaring
$\sqrt{(2-c)(1-c)}\ge\sqrt2-1.065c$ on this interval.
In particular $`ck<F<3.18`$. Write $b=2/r$, $d=\delta/(2+\delta)=c/(2-c)$ and $l=l_k$. The simultaneous score and price conditions imply
```math
[b(k+1)-1+dl]^2-(l-1)^2\gt 2k(k-1)+12.
```
The left side is a concave quadratic in $l$, centered at
```math
\frac{1+d[b(k+1)-1]}{1-d^2}
      =1-c/2+c(k+1)r/2\in(3,3.5).
```
Here $k\ge300$, $`2.93\le ck<3.18`$ and $c\le.01$. Thus the necessary
inequality still holds upon inserting the integer $l=3$. Multiplication
by $(2-c)/2$ and expansion give
```math
\begin{split}
0&\lt -ck^2+A k+B,\\
A&=6-5c-4(1-2c)/r,\\
B&=-14+6c-4(1-2c)/r+2(1-2c)^2/(2-c).
\end{split}
```
Set $J_0=9/\sqrt2-5$. We have
```math
A\le\Lambda+J_0c,\qquad B\le-13-2\alpha+(6+9/\sqrt2)c .
```
Indeed $(1-2c)/r\ge(1-9c/4)/\sqrt2$ by squaring, since
$2(1-2c)^2(1-c)-(2-c)(1-9c/4)^2=c^2(22-47c)/16$.
Also $2(1-2c)^2/(2-c)\le1$.
The resulting quadratic upper bound decreases for $`k\ge N-s_*`$.
At $`N-s_*`$ it equals
```math
c[6+9/\sqrt2-s_*(J_0+s_*)]\lt 0,
```
since $`s_*=(13+2\alpha)/\Lambda-J_0`$. This proves the strict upper cutoff.

### Existence at every shift up to one percent

Let $`c_*=[(\Lambda-2.93)/5]^2`$. Choose the first
$P+Q\sqrt2=(1+\sqrt2)^i$ with $Q\ge1.30/\sqrt c$. The recurrence for successive denominators and $`|P^2-2Q^2|=1`$ give
```math
1.30\le x=Q\sqrt c\le3.25,\qquad
|\sqrt2-P/Q|\lt 1/(2Q^2).
```
For $`c\le c_*`$ take $`a\le k<a+Q`$. Their phases have maximum circular
gap below $1.5/Q$, since they form a grid of spacing $1/Q$ moved in
one direction by less than $1/(2Q)$. Hence one has
```math
1.6c\le\xi=\lceil\alpha(k-1/2)\rceil-\alpha(k-1/2)
          \le1.6c+1.5/Q .
```
Here $ck\ge\Lambda-5\sqrt c\ge2.93$, $k\ge300$ and
$`\Lambda-ck>(5-x)\sqrt c`$. The zero-or-one small-entry construction
has gain at least three because
$`1/2+2\alpha(k-1/2)\xi+\xi^2>13`$.
Its cost is bounded by
```math
(k+q_0+\xi/\alpha)(1+c/4+c^2/4)
\le k+1-(\Lambda-ck)/4+\xi/\alpha+.9c\lt k+1,
```
where the last comparison uses
```math
x+\frac4\alpha(1.6\sqrt c+1.5/x)+3.6\sqrt c\lt 5.
```
For this inequality take $`c=c_*<.002335`$ and check the two endpoints
in $x$ by convexity.

For $`c_*\le c\le.01`$ the bound $ck\ge2.93$ already implies $k\ge a$.
Here is a short finite cover, beginning with $k_0'=293$ and taking
the remaining $k_i'$ in order:
```math
\begin{array}{rrrrrrrr}
301&313&330&342&354&371&383&400\\
412&429&441&470&499&511&540&569\\
598&610&639&668&709&738&779&837\\
878&919&977&1018&1076&1146&1216&1286 .
\end{array}
```
Each $k=k_i'$ is a strict hit at $c=2.93/k_{i-1}'$ and therefore
throughout $`[2.93/k_i',2.93/k_{i-1}']`$. The cost is increasing
there, since $`m_k+1>2l_k`$. For an exact check put
$`U=293,\ V=100k_{i-1}'`$ and calculate
```math
4(k+1)^2(V-U)(2V-U)-
[(2V-U)(m_k+1)-Ul_k]^2.
```
Its minimum over the displayed list is $`2\,645\,876\,336`$ at $470$.
This is just the squared price test. The intervals cover the range
as $`2.93/1286<c_*`$.

This proves (5), and the larger search over all $k\ge300$ has the same last hit.

### At most 68 tests

For a hit in (5) write $\xi=m_k-\alpha(k-1/2)$. Since the entries $1/r$ contribute at least $(l_k/r)^2$ to the defect, $l_k/r\le\sqrt{3T}$ with $T=T_k(c)$. Using $r/\alpha\ge1+c/4$ in $`T=(m_k+1)r/2-\delta l_k/(2r)<k+1`$ yields
```math
0\lt \xi/\alpha\lt (\Lambda-ck)/4+\delta\sqrt{3T}/2
    \lt (1.25+1.57)\sqrt c,\qquad \xi\lt 4\sqrt c .
```
Here $`\sqrt{3(\Lambda+c)}/(2(1-c))<1.57`$.
Set $L=\lfloor Q\sqrt2(a-1/2)\rfloor$ with $P,Q,a$ as above.
The integer
```math
h=Qm_k-P(k-a)-L
    =Q\xi+Q(\sqrt2-P/Q)(k-a)+\{Q\sqrt2(a-1/2)\}
```
lies strictly between $-2$ and $16$, since $`0\le k-a<5/\sqrt c`$
and $1.30\le Q\sqrt c\le3.25$. Thus try $h=-1,0,\ldots,15$.
For each $h$, solve $P(k-a)\equiv-L-h\pmod Q$, a single residue
class since $P,Q$ are coprime. The interval (5) has length less than
$4Q$, giving at most four integers per class. Test the strict price
on these rows to obtain the last hit.

For $c=u/v$ in lowest terms the lower integer for the phase search is
```math
a=\left\lceil\frac{6v-\sqrt{8v^2}-\sqrt{25uv}}{u}\right\rceil .
```
The sum of the two radicals has floor equal to the sum of their integer square roots or one more. A single squared comparison selects the correct case. The script may scan each residue up to $`k<(6-2\sqrt2)/c`$, since this enlarged interval still has length below four periods and none of the additional rows can pass the strict test. The implementation uses only integer arithmetic for every decision.

## 7. One row with an earlier strict victory

Write $c(N,L,B)$ for the upper endpoint of $`Nq+L/q<B`$. Suppose $`J(c)>4`$. In the last winning row of the two-value family, use the designated correction if there is one, and otherwise use the cheapest list at gain three or more. This rule gives the earliest strict win except on the single interval
```math
\boxed{\quad c(128,6,186)\le c\lt c(116,6,169),\qquad k=173.\quad}
```
On this interval, approximately $`[.016457371,.017463000)`$, replace $(121,3)$ of gain five by $(120,5)$ of gain two, saving exactly $\delta/q$ in mass.

For $c\ge1/5$ the small enumeration at the start of the last-witness proof settles the claim. For $`c<1/5`$ the last row $k$ satisfies $kc\ge2$. Indeed for $c\le.01$ the existence window gives $kc\ge2.93$. For $`.01<c<.2`$ multiply each record row by the lower endpoint of its shift range, using the next table entry's lower grid bound. The smallest certified product is $`13\cdot.161002>2`$.

All lower-cost alternatives thus increase $\ell$ by a positive even number. The first such step reduces the gain $g$ by $\ell$, and the second reduces it by a further $\ell+2$. At a designated correction $g\le\ell$. At the cheapest gain-three list, $g-\ell\le2$ by maximality of $\ell$. Therefore there is at most one cheaper alternative.

When $c\le1/700$ the existence window gives $kc\ge6-2\sqrt2-5\sqrt c$. For any positive gain, AM-GM as above gives
```math
T\ge\frac{\sqrt{2k(k-1)+4}+\sqrt{1-c}}{\sqrt{2-c}}
\gt  k+\frac{\sqrt2-1}{2}+\frac{ck}{4}-c .
```
Use $`\sqrt{2k(k-1)+4}>\sqrt2(k-1/2)`$, $(1-c/2)^{-1/2}\ge1+c/4$ and $\sqrt{1-c}\ge1-c$. Thus $`T-k>1-1.25\sqrt c-c>4\sqrt5-8+8\delta/\sqrt5\ge h_2`$, ruling out any cheaper win.

For $`1/700\le c<1/5`$, $`kc<7/2`$ leaves $`k<2450`$. The function `check_alternative()` uses the same grid functions as the threshold table. At each possible last row $`Dc>\mathrm{hi}-1`$ because every higher row must already have expired. For the cheaper alternative use the necessary price obtained from $h_1\le2q-2$ or $h_2\le4q-1/q-4$. All tested quadratics are increasing in $q$ as checked by the grid routine.

In detail, descend from $k=2450$ to $13$, initializing $\mathrm{hi}=\lceil10^6/700\rceil$. Compute the grid index $b$ of the cheapest gain-three price by Section 5 and substitute the designated price if present. On a nondesignated row with $`g>\ell`$, test the index of $(n-3,\ell+2,k-2)$ for $g-\ell=1$ or $(n-5,\ell+3,k-4)$ for $g-\ell=2$. If that index is below $\mathrm{hi}$, the cheaper list cannot win on a last row. Update $\mathrm{hi}\gets\max(\mathrm{hi},b)$ before descending to the next integer. The sole surviving record $(k,n,\ell,g,\mathrm{hi},\text{index},b)$ is $(173,121,3,5,16458,17463,17682)$. The routine also checks $g\le\ell$ for the designated corrections and that the designated price lasts longer than the three-point price there.

The threshold table gives the lower endpoint for row 173 from the next record, row 185. There $h_2=4q-1/q-4$ throughout the range in which the alternative can win, so its necessary test is exact. At its upper endpoint the lower-cost list ties the stable score and no longer wins.
