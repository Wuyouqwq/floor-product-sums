# IV, appendix. Exact inequalities in the finite ranges

Sections A and B complete the finite part of [the last row theorem](04-last.md). Sections C and D reuse the same two verifiers for [the earliest gain](09-first.md). Both scripts use only the Python standard library.

## A. Rows 13 to 34 and three boundary rows

We use the normalization of Part I. Write
```math
\delta=\frac{c}{1-c},\quad f(v)=\lfloor(1-c)v+c\rfloor,\quad
a_0=0,\qquad a_d=\frac{d-c}{1-c}\ (d\ge1),\quad r=\sqrt{a_2},\quad
C(v)=v(v-1)/2 .
```
Let $P_c$ be the stable correction. On the intervals below Part I
gives $`P_c(u)=\mathbf1_{\{u\ge2r-2\}}`$ for $`0\le u<1`$.

**Theorem.** On each closed interval in this table, with both endpoints
in millionths, the full maximum at every $k+u$, $`0\le u<1`$, is
```math
\max\left(C(k)+P_c(u),\
      \max_{b,l\in\mathbb Z_{\ge0},\ br+l/r\le k+u} b(b+l-1)\right).
\tag{1}
```

| $k$ | Lower endpoint | Upper endpoint |
|---:|---:|---:|
|13–15|161002|200000|
|16–17|153286|200000|
|18–19|129189|200000|
|20–22|123821|200000|
|23–27|102230|200000|
|28–29|93217|200000|
|30–34|80536|200000|
|35|72127|80537|
|47|54948|58654|
|59|43841|45449|

The second term uses only $r$ and $1/r$. The proof uses a short
[exact rational check](finite_moments.py). It tests integer counts and
endpoint multiplicities. There is no discretization of the coordinates.
All finite decimals denote exact rationals.

### A1. A dual bound at fixed counts

Suppose a maximizing vector beats (1) and take one of least total mass,
omitting zeros. Such a vector exists. The score is a bounded integer,
and a score of $B$ involves at most $2B$ nonisolated vertices. Minimize
over the finitely many maximizing score graphs, each realized by
closed product constraints in a compact budget simplex.
Write $T=k+v$ for its mass and $B_{\rm full}$ for its score. We have
$`0<v<1`$. Indeed for every list of mass $T$,
```math
T^2-2B_{\rm full}=\sum y_i^2+2\sum_{i\lt j}(y_i y_j-f(y_i y_j))
\ge T-1/4 ,
```
since the block below one, including its diagonal, contributes its
squared mass and the other diagonal terms dominate their mass.

Let $`[t,c_+]`$ be the shift interval after the following subdivisions. Use $.17,.18,.19,.195$ for row 13, $.166,.18$ for 14, $.18$ for 15, $.15$ for $18,19,23,24,25$, and $.1$ for $30,31,32$. Let $r_-$ and $r_+$ bound $r$
at the interval endpoints from below and above, respectively. Use
one of the following tests $B_{\rm full}\ge C(k)+j$ and $`T\le T_*`$ as follows.
```math
\begin{array}{c|cc}
 & (j,T_*)\text{ first test}&(j,T_*)\text{ second test}\\ \hline
 k\ne13 &(1,k+2r_+-2)&(2,k+1)\\
 k=13 &(1,8r_++3/r_+)&(3,14).
\end{array}
```
For row 13 the candidate $(b,l)=(8,3)$ gives gain two at cost
$8r+3/r\le11+2r$, by $r\le1.5$. Below this price use the first
test. At or above it a counterexample needs gain at least three.
The cost increases with $r$ here.

Strip the $n$ entries equal to one. On the remainder let $W=T-n$,
$m=k-n$, $A_0=\sum f(y)$ and $B$ be the score.
We have $A_0\le m-1$. Otherwise the whole list gives a tail of
error $v\le u$ and score no higher than the stable value.
In particular $`n<T/2`$, since
```math
T-1/4+2n(1+v)\le T^2-2B_{\rm full}\le T+2vT-v-v^2-2 .
```
Put $`V=T_*-n`$ and $`B_*=m(m-1)+2j+2n`$. Then
```math
2B\ge B_*+2n(m-A_0-1).
```
Call entries above one high and those below one low.
Write $h$ for the number of highs and $Q,S$ for the high and low
masses. Thus $h\ge1$ and $W=Q+S$.

For the fixed score demands, the product constraints are linear in
logarithmic coordinates and strictly feasible. The multipliers for
the minimum of the sum give nonnegative weights on tight edges with
incident weight at each vertex equal to its coordinate. All low
weight ends at highs. Let $sS$ be the contribution from these high
endpoints to the weighted sum of $1/y$ over high endpoints. We have
$sS\le\sum_{\rm low}y^2\le S$ since $`1/y_{\rm high}\le y_{\rm low}`$
on a scoring pair. If $S=0$, take $s=1$.

Let $Z$ be the contribution to this same reciprocal sum from high-high
edges of product $a_2$. Each such edge contributes its weight times
$1/x+1/y$. The rest of the high endpoint mass after matching with
lows is $X=Q-S=W-2S$, counting both ends of a high-high edge and
only the high end on an edge to a stripped one. With
```math
U=\frac{3-2t}{4-2t}
```
we have $Z\le UX$ and $h\le UX+sS$. Indeed a high pair of product
$p\ge a_2$ has average reciprocal at most $(1+1/p)/2$.
A high endpoint matched to a one is at least $a_2$.
Consequently
```math
h\le UV,\qquad 0\le S\le B_S:=\frac{UV-h}{2U-1}. \tag{2}
```

Define $\rho(w)=(1-t)w+t-f(w)$ for $w\ge1$, and put
```math
R=\sum_{\text{ordered distinct highs }i,j}\rho(y_i y_j)
      +2n(m-A_0-1).
```
Suppose that, beyond $`2t\sum_{\rm mixed}[xy-1]_+`$ on mixed
high-low pairs, the remaining doubled mixed losses are at least $qS$.
We always allow $q=0$. We next give a lower bound $N(q)$ on $Z-R$.

First,
```math
(1-t)\sum_{\rm high} y^2+th
\ge 3h-Z+S\left((1-t)/s+(t-3)s\right).
```
To see this sum $(1-t)y+t/y$ over high endpoints with the weights.
For a high-high pair its average equals $`[(1-t)xy+t]`$ times the
average reciprocal. The factor is at least two on a product-$a_2$
edge and at least three otherwise. A high endpoint $y$ tight with a
one satisfies $(1-t)y^2+t\ge3$. For the high endpoints paired with
lows, the weighted arithmetic-harmonic mean inequality gives the
contribution at least $S((1-t)/s+ts)$, in place of $3sS$.

Also
```math
\sum_{\rm mixed}[xy-1]_+
\ge [Q\sum_{\rm low}y^2-hS]_+\ge S[Qs-h]_+ .
```
Insert both bounds in $W^2-2B$, keeping $S^2$ on the small block.
It follows that
```math
\begin{aligned}
Z-R\ge {}&3h+t[(W-S)^2-h^2]-W^2+B_*+S^2\\
&\quad +S[(1-t)/s+(t-3)s+2t((W-S)s-h)_++q].
\end{aligned} \tag{3}
```
For fixed $S,s$ the right side decreases in $W$ since its one-sided derivatives
are at most $-2(1-t)W$. Replace $W$ by $V$, use the tangent
$1/s\ge5/2-25s/16$ and replace $`[z]_+`$ by $\lambda z$ for
$\lambda=9/10$. This gives an
affine expression in $s$, so minimize over $s=0,1$. At either endpoint
we have the quadratic
```math
3h+t(V^2-h^2)-V^2+B_*+C S^2+L S ,
```
where
```math
\begin{aligned}
C&=1+t-2t\lambda s,\\
L&=q-2tV+\tfrac52(1-t)-2t\lambda h+
    s[t-3-\tfrac{25}{16}(1-t)+2t\lambda V].
\end{aligned}
```
Take $S=-L/(2C)$ clipped to $`[0,B_S]`$, then the smaller of the
two values for $s=0,1$.
This is $N(q)$. We use a smaller upper bound on $S$ when indicated.

The count test uses $0\le n\le\lfloor k/2\rfloor$ and (2).
One further necessary condition follows from
$`W^2-2B\ge S^2+[(1-t)/h+t]Q^2-t h(h-1)`$ by minimizing over $S$.
```math
\frac{V^2}{1+t+(1-t)/h}+t h(h-1)\ge B_* .
```
Since $Z\le U(V-2S)$, we also have
```math
R\le R_*:=UV-N(2U).
```
Here $N(2U)$ follows by adding $2US$ to both sides of (3) with $q=0$.
This only uses $Z+2US\le UV$.
Discard $`R_*<0`$. The check verifies on all remaining counts
```math
N(0)\gt \max(2,R_*/4). \tag{4}
```

### A2. The equal case

Let $b$ count all exact copies of $r$. Assume $b\ge1$, and let $A$
be the total endpoint weight from unequal tight high-high pairs
$`x<r<y`$ with $xy=a_2$. Then $Z\le b+UA$.
If $`A>0`$, a copy of $r$ scores one against $x$ and two against $y$
since $`r^3<a_3`$ in this range. Thus $R\ge2b$ by using any one such
pair and $x+y\ge2r$. We also have $R\ge bA/r$. Indeed
```math
\rho(rx)/x+\rho(ry)/y\ge(1-c)(2r-1/x-x)\ge1/r .
```
Multiply by twice each edge weight and sum. The incident weights used
at a vertex do not exceed its mass. Therefore
```math
N(0)\le b+(Ur/b-1)R .
```
Since $`Ur<9/8`$, for $b=1$ this is at most
$`1+R_*/8\le\max(2,R_*/4)`$. For $b\ge2$ it is at most
$`2Ur-b<1/4`$ by $R\ge2b$. Both contradict (4), so $A=0$.

Now $Z\le b$. A high in $(1,r)$ would give
$R\ge2b(1-c)(r-1)=2b/(r+1)\ge.8b$, hence
$N(0)\le b-R\le R/4$, contradicting (4). Also $n=0$. If $n\ge1$ then
$`2n(m-A_0-1)\ge2[b(r-1)+S-2]`$. Move the $2S$ to the right of
(3) with $q=0$ by subtracting the entire stripped-one term from $R$
first. This gives $N(2)\le4+h(3-2r_-)$, contrary to the count test.

For $n=0$ we can now tighten $B_S$ in (2) by $`S\le T_*-hr_-`$.
Hence $b\ge\lceil N(0)\rceil$ with this tighter bound.
For each tail entry outside the $b$ copies let $`d_i=f(ry_i)`$ and set
$`t_i=ry_i`$ for $d_i\le1$, $`t_i=2y_i/r`$ otherwise.
Write $`E'=\sum(t_i-d_i)`$ and $\Delta=Q-rh\ge0$.
The label thresholds give $`t_i\ge d_i`$ and
$`f(y_i y_j)\le\lfloor t_i t_j/2\rfloor`$ on the tail.
In the latter comparison a low label suffices by multiplying the two
scales. If both labels are at least two, use
$(1-c)w+c\le2w/a_2$ for $w\ge a_2$.

The excess of $`ry_i-f(ry_i)`$ over $c(ry_i-1)$ at a high is
$`t_i-d_i-c(y_i/r-1)`$. The ordinary mixed loss against a small
entry is exactly $`t_i-d_i`$. Hence
```math
\begin{aligned}
T^2-2B_{\rm full}
&\ge S^2+(1-c)\sum_{\rm high}y_i^2+c(Q^2-h^2+h)
             +2bE'-2bc\Delta/r\\
&\ge S^2+2Q/r+c(1-1/r^2)Q^2+2bE'.
\end{aligned}
```
We used $Q^2/r^2-h^2\ge2b\Delta/r$ and
$(1-c)y^2+c\ge2y/r$ when $y\ge r$.
Put $p=t/(2-t)$. Increasing $T$ to $`T_*`$ in the upper bound for
$2bE'$ and maximizing over $S$, the count test verifies
```math
2bE'\le T_*^2-B_*-2T_*/r_+-pT_*^2+
      \frac{(1/r_++pT_*)^2}{1+p}\lt \lceil N(0)\rceil\le b . \tag{5}
```
The local comparison (L) in [Part IV, Section 2](04-last.md), using $b$ for its principal count and $d_i$ for its tail labels, now gives a two-value list of no greater mass and no smaller score. Its hypotheses were just $`E'<1/2`$, the product comparison and the label thresholds. In the last equality check $`a_3/a_2\le14/9<2`$ still holds here. This contradicts the assumed strict excess over (1). In fact this step shows that whenever the count tests apply and $A_0\le m-1$, any least-mass maximizer in the equal case has only the two values. We use this version in Part D below.

### A3. The unequal case

Assume $b=0$. Split the tight edges contributing to $Z$ by common
endpoints $`x<r<y`$ with $xy=a_2$, keeping only positive total weights.
For each such group let $i,j'$ be the full multiplicities of its
endpoints, put $d=\min(i,j')$, and let $`\ell=f(y^2)\in\{2,3,4\}`$.
We need at least one group by (4). Distinct groups have disjoint
vertex sets because the partner of an endpoint is determined.
Here $`r^3<a_3`$ and $`a_2^2<a_5`$ follow from $`0<\delta\le1/4`$.

**Large groups with $\ell=4$.** We may discard any such group with
```math
p+\min(i,2j')\ge k+1,\qquad p=i+2j'.
```
Indeed its internal score is $C(p)-j'$, and its mass is
$p+\sigma$ with $`\sigma=i(x-1)+j'(y-2)>0`$, as $`y^2\ge a_4>4`$.
The rest of the full list, including stripped ones, has mass $V_0$
and score $B_0$. Put $w=k-p\ge0$. Then
$`V_0+\sigma<w+1\le\min(i,2j')`$. Thus the integers
```math
I_0=\sum_{\rm rest} f(xs)\le xV_0\lt V_0+\sigma,\qquad
J_0=\sum_{\rm rest} f(ys)\le yV_0\lt 2(V_0+\sigma)
```
satisfy $I_0\le w$, $J_0\le2w+1$. Consequently
```math
B_{\rm full}\le B_0+C(p)+pw-i(w-I_0).
```
If $`I_0<w`$, then $`B_0\le C(V_0)+1/8\le C(w)+w+1/8<C(w)+i`$
by the diagonal bound and convexity. This contradicts
$`B_{\rm full}>C(k)`$. If $I_0=w$, replace this group by $p$ ones and
raise each remaining entry $s$ to at least $a_{f(xs)}$. The increase
in the rest mass is at most $`(x-1)V_0<\sigma`$ and the new score is at
least $B_0+C(p)+pw$. This contradicts the choice of least mass.

**Capacity.** Write $v=y/x$. The contribution to $Z$ is at most
```math
\min\{i(1+1/v),j'(1+v)\},
```
since the edge weights total at most $\min(ix,j'y)$.
Also
```math
\frac{\ell-t}{2-t}\le v\le
\min\left(\frac{\ell+1-c_+}{2-c_+},\frac{2-c_+}{1-c_+}\right).
```
For the lower endpoint use $(\ell-c)/(2-c)$ increasing in $c$.
The capacity bound is largest at $v=i/j'$ clipped to this interval.

**Internal loss.** Put $I=i(i-1)$, $J=j'(j'-1)$.
The contribution to $R$ from pairs within the copies of $x$ and
within the copies of $y$ is at least
```math
\min_v\{(2-t)(I/v+Jv)-(1-t)I-(\ell-t)J\}, \tag{6}
```
where $v$ ranges over the preceding interval with $c_+$ replaced by
$t$. Indeed hold $e=(1-c)y^2+c$ fixed, so the actual two losses are
bounded below by
```math
\left[\frac{(2-t)^2}{e-t}+t-1\right]_+,\qquad e-\ell .
```
For the first use the nonnegative derivative
$(1-(2-c)/(e-c))^2$ of $(2-c)^2/(e-c)+c-1$.
While the positive part vanishes, lowering $e$ to the zero of its
argument can only decrease the sum. This zero is $`4+t/(1-t)>\ell`$
unless the original $e$ was already smaller. Thus the substitution
$v=(e-t)/(2-t)$ proves (6). Use the minimizing endpoint or the
interior value $I/v+Jv=2\sqrt{IJ}$ when applicable.

**Mixed loss.** Beyond the linear mixed bound, the group certifies
the following $qS$ in (3):
```math
q=
\begin{cases}
0&\ell=2,\\
1&\ell=3,\\
9/5&\ell=4.
\end{cases}
```
Indeed for any low $s'$, if $`xs'<1`$ then each of the $i$ lower
vertices loses at least $s'$ beyond the linear bound.
Otherwise $`1<ys'<a_2`$, so the corresponding surplus at each upper
vertex is at least
```math
(1-c)(ys'-1)\ge (1-c)(y-x)s'
\ge (\ell-2)s'/\sqrt{a_\ell}.
```
Here $y-a_2/y$ increases in $y$. Count both orientations, using
$a_3\le7/2$ and $a_4\le19/4$. Only one group is needed for this estimate.

**Cross loss.** Take two different groups with $`x<x'`$.
Their four products $xx',xy',yx',yy'$ score respectively
$1,1,2,\ell'$ with $\ell'\le4$, since $`yx'<r^3<a_3`$.
The sum of their four residuals is at least one. If $\ell'\le3$
the product sum is at least $4a_2$, and
$`(1-c)(4a_2-2-a_2-a_3)=1`$.
For $\ell'=4$ the product sum is at least $`a_4+2a_2+a_2^2/a_4`$
by $yy'\ge a_4$ and $xy'+yx'\ge2a_2$. The excess is then at least
$`(1-c)(a_2-2+a_2^2/a_4)\ge1`$.
Thus the two groups contribute at least $2dd'$ to $R$.

**Selecting a single group.** For a group let $G$ be its capacity
bound minus the lower bound (6). Always $G\le(1+9/4)d$ by
$v\le a_2\le9/4$. If one group has $d\ge2$, select it. Each other
group of minimum multiplicity $d'$ contributes at most $13d'/4$ to
$Z$, while its cross loss against the selected group is at least
$4d'$. Therefore $Z-R\le G$ for the selected group.

Otherwise every $d$ equals one. Choose a group with maximal $G$.
For $m'$ groups in total, the cross bound gives
```math
Z-R\le m'G-m'(m'-1)\le\max(G,2G-2)
```
because $`G\le13/4<4`$ makes this quadratic decreasing on the
integers from two onward. The mixed bound from the selected group
alone gives $N(q)\le Z-R$.

The verifier considers all $i,j'\ge1$ with
$i+j'\le\lfloor U(k+1)\rfloor$ and $\ell=2,3,4$, skipping the
discarded large groups with $\ell=4$. It verifies, simultaneously
for all retained count triples $(j,n,h)$,
```math
N(q)\gt
\begin{cases}
\max(G,2G-2)&d=1,\\
G&d\ge2 .
\end{cases}
```
This final contradiction proves (1).

### A4. Reproducing the finite part

Run `python -B finite_moments.py` in this directory. The verifier
uses rational arithmetic and integer square roots. A lower square root
bound is $\lfloor\sqrt{\lfloor10^{14}x\rfloor}\rfloor/10^7$.
Adding $10^{-7}$ gives an upper bound. For the row-13 price use
that $8r+3/r$ increases with $r$.

For the 40 closed intervals the count tests retain 1,031 triples $(j,n,h)$. The smallest final margin, multiplied by one thousand and rounded down, is 139 at row 30 on $`[.080536,.1]`$. All earlier exclusions and the bound (5) are checked separately.

### A5. A short table at the actual lower endpoints

Put $z=\sqrt{a_2(c)}$. In each row let $`z_0>\sqrt2`$ solve $`Nz_0+\ell_0/z_0=b`$, and put $`c_0=(z_0^2-2)/(z_0^2-1)`$. For every indicated integer $k$, $c_0\le c\le.2$ and $`0\le u<1`$ we have
```math
\widehat F_c(k+u)=
\max\Big(\{C(k)+P_c(u)\}\cup
 \{n(n+\ell-1):n,\ell\in\mathbb Z_{\ge0},\ nz+\ell/z\le k+u\}\Big).
```
In the last column a triple $(n,\ell,g)$ gives an option worth $C(k)+g$ at mass $nz+\ell/z$. Take these options **only at the first integer** of each row. All other integers in the row need only the stable staircase. The lower endpoints of the shift ranges are included, and every price test against the actual budget is non-strict.

| $k$ | $N$ | $\ell_0$ | $b$ | Additional options at the first integer |
|---|---:|---:|---:|---|
| 13–15 | 9 | 1 | 14 | $(8,3,2)$ |
| 16–17 | 9 | 4 | 16 | $(11,1,1)$ |
| 18–19 | 12 | 5 | 21 | $(11,4,1),(12,2,3)$ |
| 20–22 | 15 | 3 | 24 | $(12,5,2)$ |
| 23–27 | 19 | 2 | 29 | $(15,3,2),(16,1,3)$ |
| 28–29 | 19 | 5 | 31 | $(19,2,2)$ |
| 30–34 | 23 | 4 | 36 | $(19,5,2),(20,3,5)$ |

In particular, at $k=30$ the attainable gains can jump from 2 to 5. The two prices there differ by $`z-2/z>0`$.

**Reading the table.** The additional options use $n$ copies of $z$ and $\ell$ copies of $1/z$. A strict gain with mass below $k+1$ forces $`\ell<2n`$, since otherwise
```math
n(n+\ell-1)\lt 3n\ell/2\le 3(k+1)^2/8\lt C(k).
```
Thus every relevant price increases with $z$. The [integer verifier](finite_moments.py) tests $`1\le n\le k,\ 0\le\ell<2n`$ at the lower shift, bracketed by adjacent millionths. It drops a gain of 1 when $(n-2)z+\ell/z\ge k-2$ already at the lower bound and $`2(n-2)>\ell`$, because Part I covers this gain for the entire range whenever the option is feasible. Here $`c_0>0.08`$, so the first stable price is $2z-2$. The equality $`9z_0+1/z_0=14`$ at $k=13$ is handled exactly. Each remaining option is printed by the verifier. The brackets follow from [Part V](05-inversion.md).

## B. The entire last row for $c\ge1/5$

Put $s=\sqrt{a_2}$ and
```math
s_{11}=(6+\sqrt{22})/7,\qquad s_8=(9+\sqrt{41})/10,\qquad
s_6=(7+\sqrt{33})/8.
```
Let $`k_*=k_0(c)-1`$. For every $`0\le u<1`$,
```math
\widehat F_c(k_*+u)=C(k_*)+g\,\mathbf1_{\{k_*+u\ge t_*\}},
\qquad
\begin{array}{c|r|r|l|l}
s &k_*&g&t_*&\text{multiplicities }(h,l)\\ \hline
[3/2,s_{11})&11&1&7s+2/s&(7,2)\\
{}[s_{11},s_8)&8&2&5s+2/s&(5,2)\\
{}[s_8,s_6)&6&1&4s+1/s&(4,1)\\
{}[s_6,\infty)&4&1&2\sqrt6&(2,3)
\end{array}
```
At the jump the unique optimizer up to order and zeros consists of $h$ copies of $x$ and $l$ of $1/x$, where $x=s$ in the first three rows and $x=\sqrt{3/2}$ in the last. In particular the row $k=8$ jumps directly from 28 to 30.

The first three constructions score $h(h+l-1)$ and cost $hs+l/s$, strictly increasing in $s\ge3/2$ and reaching $`k_*+1`$ at the right endpoint. The fourth scores seven since the two large entries score just one together. Part I gives $P_c=0$. For $k\ge16$ the argument in Part IV uses only Section A of this appendix, propagation and the large-row lemma. To cover the last and all subsequent rows below 16 we will prove the upper bounds simultaneously for
```math
\begin{array}{c|cccc}
k&4,5&6,7&8,9,10&11,12,13,14,15\\ \hline
s\ge s_{\min}&s_6&s_8&s_{11}&3/2.
\end{array}
```

### The finite reduction

For any attainable **integer target** above $C(k)$, minimize total mass at this target or higher. The minimum is attained by retaining just the target number of integer edge demands, using at most twice this many vertices and closed product constraints. Drop isolated vertices. Consider only minima strictly below $k+1$. Strip the $m$ ones, put $p=k-m$ and write $`x_1\ge\cdots\ge x_h>1`$ for the highs. Call entries below one lows. With $B$ the remaining score and $`b=\sum_i f_c(x_i)\le p`$, necessarily
```math
B\ge C(p)+1+m(p-b).
```
If $h=p$, no high pair scores twice and no low has a positive edge, by AM–GM and $s\ge3/2$. For $h=0$ there is no remaining score. For $h=1$ it is below $(p+1)^2/4\le C(p)+1$ if $p\ge3$. If $h=1,p=2$ then $m\ge2$ forces $b=2$, whence $x_1\ge9/4$ and $`B<x_1(3-x_1)<2`$. Thus $`2\le h<p`$.

The [integer verifier](window.py) uses $D=1024$, $Z=D^2$, $A=\lfloor Ds_{\min}\rfloor^2-Z$. Scale every coordinate by $D$, so the product threshold for $1+j$ points is at least $Z+jA$. Write $`X_i=Dx_i`$, $X=\sum X_i$, $T=(p+1)D$. Keep closed intervals $`L_i\le X_i\le U_i`$ and a strict bound $`X<V\le T`$. Initially $L_i=D$, $U_i=V=T$. Ordering gives $`iX_i<V-\sum_{j>i}L_j`$. If $`U_1 U_i<Z+A`$, high $i$ has no tight edge to a high or a one. Such highs can all shrink slightly while enlarging all lows by the reciprocal factor. Minimality bounds their combined mass by the low mass, so lower $V$ to at most $T$ minus the sum of their $L_i$.

The upper bounds on $b$ and the individual high extras are
```math
b^*=\sum_i(1+\lfloor(DU_i-Z)/A\rfloor),\qquad
w_{ij}=\lfloor(U_iU_j-Z)/A\rfloor.
```
Set $`G=C(p)+1+m(p-b^*)_+-C(h)`$ and $q=\sum L_i$. The cross score is strictly below $X(T-X)/Z$ and must be at least $G-\sum w_{ij}$. A second necessary test is
```math
G\lt \frac{X(T-X)}{Z}+
\frac{(h-1)(X^2-h^2 Z)-R}{2h A},\qquad
R=\sum_{i\lt j}\left[(L_i-U_j)_+^2+2h(L_iL_j-Z-Aw_{ij})_+\right].
```
Indeed $`2h\sum_{i<j} X_iX_j=(h-1)X^2-\sum_{i<j}(X_i-X_j)^2`$, and the second term in $R$ charges unused product on each pair. The script maximizes both quadratics over $X\ge q$.

A low earning $n$ points costs at least the $n$-th smallest integer $P_n$ in the multiset of $\lfloor(Z+jA)/U_i\rfloor$ for all high indices $i$ and integers $j\ge0$ with $Z+jA\le DU_i$. To bound the cost of any number of lows use $d_0=0$, $`d_n=\min_{1\le j\le n}(P_j+d_{n-j})`$, ignoring unavailable prices. This bounds the cost for **at least** $n$ points by retaining just $n$ demands. Thus $V$ can be lowered to $T-d_n$ for the required cross count. Remaining boxes split a widest interval at its integer midpoint and propagate order in both children. A surviving box of width at most one raises an error.

### Exact dominance in the surviving boxes

The only additional test uses $m=0$ and
```math
(k,h,l)\in\{(4,2,3),(6,4,1),(8,5,2),(11,7,2),(11,8,0),(13,8,3)\}.
```
If $`U_1^2<Z+2A`$ and $`(T-q)U_1<(l+1)Z`$, high pairs score at most two, cross pairs at most one (since $`DU_1<Z+A`$), and there are at most $l$ lows since each costs at least $Z/U_1$. A gain requires all $l$ lows and permits at most one missing point from $h(h+l-1)$, none for $k=6,11$.

Write $Q=\sum x_i$ in unscaled units. The lows cost at least $lh/Q$. Full lows each cost at least $1/x_h$. If one misses an edge then $l\ge2$ and this low costs at least $1/x_{h-1}$, with $`1/x_h+1/x_{h-1}\ge2h/Q`$. For $h\ge4$ we have $Q\ge hs$ by summing AM–GM on a cycle through the highs avoiding the one possible missing double edge. Thus the total cost is at least
```math
Q+lh/Q\ge hs+l/s.
```
This is at least $k+1$ for $(11,8,0)$ and $(13,8,3)$. In the other cases with $h\ge4$ it gives precisely the claimed threshold, and the score cap gives the claimed gain. Equality forces equality in AM–GM on every edge of the cycle, hence all highs equal and all lows reciprocal.

For $(4,2,3)$, if the two highs score twice then $Q\ge2s$ and the same low bound gives cost at least $2s+3/s\ge5$, impossible. So the highs score once, all low edges are present and the score is exactly seven. The cost is at least $Q+6/Q\ge2\sqrt6$, with equality only at the stated construction.

Running **python -B window.py** checks 87,414 boxes, including 48 uses of the exact dominance test, with no unresolved box.

## C. The least fractional budget through row 16

Put $d=1/(1-c)$, $r=\sqrt{1+d}$ and
```math
V=\min\{2\sqrt2-2,\ v_3,\ v_6,\ v_{11},\ v_{16}\},\qquad
v_k=nr+\ell/r-k
```
with $(k,n,\ell)=(3,2,1),(6,4,1),(11,7,2),(16,11,1)$, respectively.
For $`0<c<1`$, $0\le k\le16$ and $0\le u\le V$, the maximum is $C(k)$
except at $u=V$ in a row attaining this minimum. In such a row the
maximum is $C(k)+1$ and the optimizer is unique up to zeros and order.
It has $n$ copies of $r$ and $\ell$ copies of $1/r$, or, in row 2,
one copy of $\sqrt2$ and two of $1/\sqrt2$.

Each listed pair of multiplicities gives $n(n+\ell-1)=C(k)+1$.
One point costs at least two, settling rows 0 and 1. In row 2 a single
edge of weight two costs at least $`2r>2\sqrt2`$, and disjoint scoring
edges cost at least four. Two adjacent scoring edges cost at least
$x+2/x\ge2\sqrt2$ with $x$ their common endpoint. This gives the
claim in that row, including uniqueness.

For $3\le k\le16$ minimize mass at a target of at least $C(k)+1$ as
in the last-row verifier. Consider a minimum of mass at most $k+V$.
Keep the same notation $m,p,h,B,b$ after stripping the ones. Again
$B\ge C(p)+1+m(p-b)$ and $b\le p$. If $h=p$, a double edge on
highs would cost an excess of at least $`2r-2>V`$, and a high with a
low neighbor requires excess at least one. This case and $h=0$ are
impossible. A single high gives $`B<(p+1)^2/4\le C(p)+1`$ if $p\ge3$.
For $h=1,p=2$ we have $B\le(2+V)^2/4\le2$, so $m\ge1$ forces $b=2$.
But then $`x_1>2`$ and $`B\le x_1(2+V-x_1)<2`$. Thus $`2\le h<p`$.

The same box tests now apply with $D=1024$, $Z=D^2$,
$A=Z d_{\min}$ and $T=pD+L$. In the following table $`V<L/D`$,
strictly, so the verifier still uses an open upper budget even in
the equality cases.

| $32(d-1)$ | $L$ | Upper bound for $V$ |
|---|---:|---|
| $`[0,1]`$ | 390 | $v_{11}$ |
| $`[1,3]`$ | 492 | $v_6$ |
| $`[3,6]`$ | 608 | $v_6$ |
| $`[6,12]`$ | 750 | $v_3$ |
| $`[12,\infty)`$ | 850 | $2\sqrt2-2$ |

The finite right endpoints suffice since $`2n>\ell`$. The script checks
each bound by squaring. For $m=0$ the same exact dominance test is now
used at
```math
(k,h,\ell)=(3,2,1),(5,4,0),(6,4,1),(8,6,0),
(11,7,2),(11,8,0),(16,11,1).
```
In these boxes $`U_1^2<Z+2A`$ and $`(T-q)U_1<(\ell+1)Z`$. High pairs
score at most two and cross pairs at most one, and there are at most
$\ell$ lows. A gain needs all $\ell$ lows. The only possible missing
point is on a high pair in rows 5 and 8. Thus $Q=\sum x_i\ge hr$
by AM–GM on a cycle avoiding the missing edge, or on the sole high
pair for $h=2$. Each low meets every high, so the mass is at least
```math
Q+\ell h/Q\ \ge\ hr+\ell/r.
```
The function is strictly increasing on $Q\ge hr$. For the three
patterns without lows the resulting excess strictly exceeds
$`v_6,v_6,v_{11}`$, respectively, by $1-1/r$, $2r-2-1/r$, $r-2/r$.
For all other patterns we obtain $v_k\ge V$, with equality only
when AM–GM is sharp on each chosen edge and all low prices are tight.
This forces exactly the listed coordinates. Since their score is
$C(k)+1$, larger targets are impossible as well.

The second pass of [the verifier](window.py) checks 307,890 boxes,
including 132 exact comparisons. The five counts are 93,790, 107,808,
53,992, 40,410 and 11,890.

## D. The least fractional budget in rows 17 to 29

Put $r=\sqrt{(2-c)/(1-c)}$ and
```math
M(c)=\min_{(j,b,l)\in\mathcal A}(br+l/r-j),\qquad
\mathcal A=\{(6,4,1),(11,7,2),(16,11,1),(33,23,1)\}.
```
Every triple buys at least $C(j)+1$ points. For $`0<c\le1/5`$, $M(c)\le 2/3$ and hence it bounds the first attainable two-value price from above.

**Claim.** For $17\le k\le29$ and $`0<c\le1/5`$, every least-mass maximizer with score above $C(k)$ at a budget of at most $k+M(c)$ uses only $r$ and $1/r$. For $17\le k\le29$ and $c\ge1/5$ every list scoring above $C(k)$ costs more than $k+2\sqrt2-2$.

**Proof.** Take a minimum-mass maximizer within the given budget. In the first range $M(c)\le 4r+1/r-6\le 2/3$. By Part I the first stable jump costs more than $.81$ whenever available. Thus a strict gain above $C(k)$ implies $A_0\le m-1$ as in Section A. In the second range it suffices by normalized monotonicity to test $c=1/5$ and mass at most $k+.829$, where the stable correction is zero.

Apply Section A with the same notation and just one target $j=1$. Partition $`0<c\le1/5`$ using the following endpoints divided by $320$,
```math
0,1,2,4,8,12,16,20,24,32,48,64.
```
Take $`T_*=k+\min_{(j,b,l)\in\mathcal A}(br_++l/r_+-j)`$. These prices are increasing on $r\ge\sqrt2$ since $`2b>l`$. In the extra singleton test at $c=1/5$ take $`T_*=k+.829`$. The proof uses the same inequalities as in Section A. At the first lower bound $t=0$, the clipping in (6) only needs $4+t/(1-t)\ge\ell$. The actual shift remains positive. All large-group replacements still apply since $`T_*<k+1`$.

The [integer and rational check](finite_moments.py) verifies the count tests and the single-group inequalities. Thus the unequal case is excluded and the equal case gives the assertion by (L). Finally at $c=1/5$ any two-value list beating $C(k)$ has mass
```math
\frac{3b}2+\frac{2l}3\ge\frac23+\frac{5b}6+
\frac{2(C(k)+1)}{3b}\ge\frac23+\frac{2\sqrt{5(C(k)+1)}}3\gt k+\frac23
```
for $k\ge8$, by $`k^2-10k+20>0`$. Its mass is a multiple of $1/6$, hence at least $`k+5/6>k+.829`$. This excludes a strict gain throughout the extra singleton test.

The second pass of `python -B finite_moments.py` tests 156 intervals including the singletons. It retains 154 triples. The least final margin, multiplied by one thousand and rounded down, is 384 at row 18 on $`[4/320,8/320]`$.
