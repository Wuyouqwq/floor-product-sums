# I. Two jumps and infinitely many changes of the optimizers

**Problem 16.** Allow finite lists of nonnegative reals of arbitrary length, ignoring order and zeros. For $`0<c<1`$ set
```math
\delta=\frac{c}{1-c},\quad a_0=0,\quad a_j=j+(j-1)\delta\ (j\ge1),\quad
z_j=\sqrt{a_j},\qquad f(v)=\lfloor(1-c)v+c\rfloor .
```
Thus $f(v)\ge j$ iff $v\ge a_j$. Write $C(s)=s(s-1)/2$. Substituting $`x_i=\sqrt{1-c}\,y_i`$ in the original problem gives
```math
\widehat F_c(t)=F_c(\sqrt{1-c}\,t)
=\max_{\sum y_i\le t}\sum_{i\lt j} f(y_i y_j),\qquad t=k+u,\quad k\in\mathbb Z_{\ge0},\quad 0\le u\lt 1.
```
Allowing equality in the budget in place of the inequality gives the same maximum, by monotonicity in each entry. All comparisons between shifts use the **normalized** budget.

## 1. Results

Define the four prices
```math
r=2z_2-2,\qquad J=2z_5+a_3/z_5-5,\qquad
U=2z_2+a_3/z_2-4,\qquad V=4z_5-8.
```

**Theorem 1.** Put $\tau_1=\min(r,J)$ and $\tau_2=\min(U,V)$. Then
```math
\boxed{\ \widehat F_c(k+u)=C(k)+P_c(u),\qquad
P_c(u)=\mathbf1_{\{u\ge\tau_1\}}+\mathbf1_{\{u\ge\tau_2\}}\quad(k\ge\lceil16/c\rceil).\ }
```
A price at least 1 is unavailable. The first jump exists exactly for $`c<1/5`$. The second exists exactly for
```math
\boxed{\quad 0\lt c\lt c_2=\frac{33-5\sqrt{41}}{32}=0.03076183790111739\ldots .\quad}
```
There is no third jump. The following list gives **all least-cost tails** at the two jumps, up to permutation, zeros and extra ones. Retain the cheaper available row of each pair, or both at a tie. A superscript in square brackets indicates repetition. Append $k-A$ ones.

| Gain | Price | Tail | $A$ |
|---:|---|---|---:|
|1|$J$|$`(a_3/z_5,z_5,z_5)`$|5|
|1|$r$|$`(z_2,z_2)`$|2|
|2|$V$|$`z_5^{[4]}`$|8|
|2|$U$|$`(z_2,z_2,a_3/z_2)`$|4|

The $V$ to $U$ switch is at $c=0.0027503031220010\ldots$ and the $J$ to $r$ switch at $c=0.0100962692614507\ldots$. These are the unique crossings in the respective ranges of feasibility. In particular $1/65$ is the endpoint of the four-equal construction only. At $c=1/65$ the triple has labels $1,1,2$, edge scores $2,3,3$ and cost
```math
U=\frac{113}{2\sqrt{129}}-4=0.9745476207\ldots\lt 1 .
```
The non-strict comparison $u\ge\tau_j$ and the strict test $`\tau_j<1`$ are both essential.

For the approach to the unshifted problem see [II. The moving shift](02-transition.md) and [III. The last exceptional integer](03-onset.md). In particular the least uniform starting integer is asymptotic to $(6-2\sqrt2)/c$. [Part IV](04-last.md) determines it exactly for every shift and proves that $k\ge5$, $ck\ge6-2\sqrt2$ suffice. The proof of Theorem 1 and the results below use no numerical search or earlier unshifted classification.

### Tail coordinates

For a finite tail put
```math
b_i=f(y_i),\quad e_i=y_i-b_i,\quad A=\sum b_i,\quad E=\sum e_i,\quad
g_{ij}=f(y_i y_j)-b_i b_j,\qquad
K=\sum_{i\lt j}g_{ij}-\sum_i C(b_i).
```
Then $K$ is the internal score minus $C(A)$. Appending $k-A$ ones gives exactly $C(k)+K$ at cost $k+E$. We allow the empty tail. In the tail analysis $`E<1`$ and we allow $\delta=0$ too. Since $0\le f(v)\le\lfloor v\rfloor$, $`b_i=\lfloor y_i\rfloor`$. Every gain $g_{ij}$ is nonnegative, by
```math
a_b a_d-a_{bd}=(b-1)(d-1)\delta(1+\delta)\quad(b,d\ge1).
```
In particular none of the proofs needs superadditivity of the shifted floor.

**Theorem 2.** For every such tail $K\le2$. If $K=2$, its entire list is one of the following cores plus arbitrary entries of labels 0 or 1, subject just to $`E<1`$. The stated labels and scores are required. Entries of equal label are in increasing order, allowing equality.

| Labels | Edge scores | Minimum $E$ | Feasibility |
|---|---|---|---|
|$1,1,2$|$2$ between the lows, $3$ on both other edges|$U$|$`16\delta^2+31\delta-1<0`$|
|$2,2,2,2$|$5$ on all edges|$V$|$`64\delta<1`$|
|$2,2,2,2$|$4$ on the smallest pair, $6$ on the largest, $5$ on the other four|$`2z_6+2a_5/z_6-8`$|$`324\delta^2+387\delta-2<0`$|

The third core has its own endpoint $c=0.0051194464644159\ldots$. It is never the cheapest. Its unique minimum uses two copies each of $`a_5/z_6`$ and $z_6$.

**Theorem 3.** Call a label $b_i\ge2$ high. Fix the total number $N$ of high entries, including those whose deletion would leave $K$ unchanged. Write $`s=a_3/a_2`$ and $h=s+a_2/s-2$. The following are the exact minimum errors for $K\ge1$ and $`E<1`$, again feasible iff the displayed price is below 1. Each optimizer is unique up to order, zeros and ones, and has $K=1$.

| $N$ | Minimum $E$ | Optimizer |
|---|---|---|
|0|$r$|$`z_2,z_2`$|
|2|$J$|$`a_3/z_5,z_5,z_5`$|
|1 or $N\ge3$|$h+N\delta$|$`s,a_2/s,a_2^{[N]}`$|

In particular for $`c>0`$ on the plateau $P_c(u)=1$ the greatest high count among optimal tails is
```math
N_{\max}=\max\left(0,\ 2\mathbf1_{\{J\le u\}},\
\left\lfloor\frac{u-h}{\delta}\right\rfloor\right).
```
For every fixed $`5/6<u<4\sqrt5-8`$ this plateau applies for all sufficiently small $c$, and
```math
cN_{\max}\longrightarrow u-5/6.
```
Indeed $h=5/6+(25/36)\delta+O(\delta^2)$. The equations $h+N\delta=u$ give infinitely many distinct transitions as $c\downarrow0$, despite the two minima of two functions in Theorem 1. This count concerns normalized tails at a fixed shift. To realize any such tail with a prescribed $k$ one still needs $A\le k$.

## 2. Why the tail problem is exact, uniformly in the fractional budget

Let $P$ temporarily denote the maximum $K$ at $E\le u$. Sections 3–5 prove Theorems 2 and 3 and identify $P$ with the displayed staircase. Its lower bound for $\widehat F_c-C(k)$ is thus attained for every $k\ge8$. We give the independent upper reduction here.

For any budget, the score is a bounded integer. Prescribe the positive edge scores of a maximizing list as lower bounds and remove isolated vertices. A score of $B$ requires at most $2B$ nonisolated vertices. A realization of minimum total mass exists by compactness and closed product constraints. It still has the same edge scores. This works for each maximizing score graph separately.

Let $T$ be its mass, $B$ its score, $D=T^2-2B$, and $`A=\sum_i f(y_i)`$. Let $S$ be the mass below 1, $Q=T-S$, $l$ the number at least 1, $L=Q-l$ and $n$ the number exactly 1. The identity
```math
D=\sum_i y_i^2+2\sum_{i\lt j}\big(y_i y_j-f(y_i y_j)\big)
```
has two useful bounds. Use the first to control the number of ones, and the second to charge the loss on their incident edges.
```math
\begin{aligned}
D&\ge T+S^2-S+L[1+c(Q+l-2)]+2nS,\\
D&\ge T+S^2-S+2n(T-A).
\end{aligned} \tag{1}
```
Indeed the small block including its diagonal contributes $S^2$. The large block contributes at least $`(1-c)\sum_{y_i\ge1}y_i^2+c(Q^2-l(l-1))`$, and $`\sum_{y_i\ge1}y_i^2\ge Q+L`$. For the second bound use the diagonal alone on the large block, counting losses incident to the ones exactly.

The entries in $(1,7/5)$ have mass at most $S$ plus the mass of entries at least $7/5$. Otherwise shrink the former group slightly and inflate the latter two groups reciprocally, fixing the ones. The only unprotected products are strictly between 1 and 2, so all required scores persist while the mass decreases. Since $y/(y-1)\le7/2$ for $y\ge7/5$, this gives
```math
T-n\le 2S+7L. \tag{2}
```

Suppose $`B>C(k)`$ and $k\ge16/c$. Write $T=k+x$. The second bound gives $D\ge T-1/4$, so $`0<x<1`$. If $A\le k-1$, then $T-A\ge1+x$. Since
```math
D-T\le2xT-x-x^2-2\lt 2T,
```
the second bound implies $`n<T/2`$. Set $`w=S/T,\ v=L/T,\ a=n/T`$. The first bound of (1) and $T\ge cT\ge16$ imply
```math
16\{w^2+2aw+v(2-2w-v)\}-w-v\lt 2.
```
But $0\le a\le1/2$, $0\le w\le1$, $0\le v\le1-w$ and $2w+7v+a\ge1$ by (2). On this domain the left side is at least 2. To check it, minimize the concave quadratic in $v$ at an endpoint. At $v=1-w$ it is at least 7 since $w^2+(1-w)^2\ge1/2$. At $v=0$ it is at least $16w^2-w$ for $w\ge1/2$, and at least $31w-48w^2$ for $1/4\le w\le1/2$. On $v=(1-a-2w)/7$ it is concave in $a$, leaving $v=0$ or $a=0,1/2$. In the latter two cases 49 times its excess over 2 equals respectively
```math
1168w^2-643w+103,\qquad 1168w^2+221w+13/2,
```
both positive. Thus $A=k$, and the entire list is a tail with $E=x\le u$. This proves the uniform upper reduction.

The argument also describes maximizing score graphs. When $B=C(k)$ and $k\ge1+16/c$, the same proof works with $`-1<x<1`$ and the term $-2$ removed from the upper bound on $D-T$. Indeed $n\ge T/2$ would imply $(1-x)T+x+x^2\le1/4$, impossible. In any minimum-mass realization the number of entries other than 1 is bounded independently of $k,u$. A high label costs at least $(b_i-1)\delta$. A label 1 with a positive gain satisfies
```math
b_j+1+b_j\delta\le(1+e_i)(b_j+e_j)
\lt b_j+1+b_j e_i-e_i^2,
```
so $`e_i>\delta`$. A label 0 on a scoring edge exceeds $1/(2+1/\delta)$ since all entries are below $2+1/\delta$. Any other vertex of label 1 could be lowered to 1 and hence already equals 1. Thus there are fewer than $2+1/\delta$ non-unit entries, and their labels sum to $`k-n\le2E/\delta<2/\delta`$.

In particular for $k\ge1+16/c$ the following is an exhaustive generation rule for the maximizing score graphs and all their realizations. Take any non-unit tail with $E\le u$, $A\le k$ and $K=P_c(u)$, using the size bounds just proved. Append $k-A$ ones and prescribe the resulting edge scores as lower bounds. Allow arbitrary realizations within budget and additional isolated entries. Feasibility is given by the closed inequalities $`y_i y_j\ge a_{m_{ij}}`$ for these integer demands. Global optimality prevents any accidental increase. An arbitrary optimizer with spare budget need not itself contain exact ones.

For a constructive version of the tail test on each plateau, use the empty core for $P_c(u)=0$, the seven gain-one rows in Section 4 for $P_c(u)=1$, and the three rows in Theorem 2 for $P_c(u)=2$. Restore entries one at a time with incident gain exactly $C(b)$ to the entries already present, retaining the error and size bounds. Completeness follows by reversing the deletions in Section 3. No deletion with a strict increase of $K$ is possible at a plateau maximum. This rule distinguishes parameter families of optimizers from the finite lists at a jump.


## 3. A hand classification of the reduced tails

Delete any entry whose removal does not lower $K$. Each operation preserves $`E<1`$ and the process terminates. If the initial $K$ is positive we obtain a nonempty **core** with
```math
\sum_{j\ne i}g_{ij}\ge C(b_i)+1 \quad\text{for every }i. \tag{3}
```
We classify all such cores of positive gain. Call labels 0 and 1 low. Refer to an entry of label 2 as a two, and similarly for other labels. Only
```math
0\le g_{ij}\le\lfloor b_i e_j+b_j e_i+e_i e_j\rfloor
```
and monotonicity within a label class are needed in most of the argument.

Write $I$ for the total gain between lows, $L,T$ for the sums of low and high errors, $B$ for the sum of high labels, $m=\max b_i$, $r_2$ for the number of twos, and $q_i$ for the total gain of a high against lows. A low-low gain requires two ones. Each such edge costs at least $2\sqrt2-2$ in error and contributes one. Two disjoint edges are impossible, and two sharing an endpoint of error $x$ would cost at least $x+2(1-x)/(1+x)\ge1$. Hence $I\le1$.

For a high $b+x$, a gain $g\ge1$ with a low of error $v$ requires $(b+x)v\ge g-x\ge g(1-x)$. Thus $`q_i(1-e_i)\le (b_i+e_i)L`$ and $`q_i<b_i+e_i`$, whence $`q_i\le b_i`$. If there is at least one high, summing over high pairs and then using $`L<1-T`$ gives
```math
\begin{aligned}
K&\le I+\sum_{\rm high}(q_i-C(b_i)-b_i e_i)+BT+T^2/2,\\
K&\lt  I+r_2-D+T-T^2/2-\sum_{\rm high}(b_i-q_i)e_i,\qquad
D=\sum_{b_i\ge4} b_i(b_i-3)/2. \tag{4}
\end{aligned}
```
Here the second line uses $`\sum q_i\le(B+T)L+\sum q_i e_i`$.

Choose a two of least error $t$, if present. Select two units of its incident gain, possibly from one partner. Let $a$ count the twos among the **distinct** chosen partners, and $D_0$ be the sum of their labels. Each partner of label $b$ supplying $p$ units needs error at least $(p-bt)/(2+t)$. Hence
```math
1\gt E\ge(r_2-a)t+\frac{2-D_0t}{2+t},\qquad 2(r_2-a)\le D_0. \tag{5}
```
Indeed $`t>0`$ and $`(r_2-a)(2+t)<1+D_0`$. Consequently $r_2\le\max(m,4)$.

If there are no highs, (3) leaves just two ones. Otherwise $m\le5$ by (4), since for $m\ge6$ the upper bound is at most $`1+m-m(m-3)/2+1/2<1`$. When $I=1$ we have $`T<3-2\sqrt2<0.18`$, so there is no high-high gain. Every high must be a two with $q_i=2$. Its error $x$ satisfies
```math
2\le (2+x)L+2x\lt (2+x)(1-T)+2x,
```
so $`x>2T/(3-T)`$ and the high is unique. Any low giving it a gain needs error greater than $1/5$, so belongs to the low-low edge. This gives the first row of Theorem 2.

Suppose now $I=0$. Equation (4) excludes $m\ge5$ and gives $r_2\ge1$.

**Saturation.** If there is a two distinct from a given high $b+x$, then its $q_i$ is at most $b-1$. Indeed $q_i=b$ would require $`x>0`$ and $b$ distinct low partners, since otherwise $L\ge(b-(b-1)x)/(b+x)\ge1-x$. Each partner needs error at least $d=(1-x)/(b+x)$. After reserving $x$ and these $b$ minima there is less than
```math
R=1-x-bd=\frac{x(1-x)}{b+x}\le1/8
```
left. The other two, of error $v$, cannot gain with any other residual high since $`4R+R^2/4<1`$. Against the center its product increment satisfies $`2x+(b+x)v<2x+x(1-x)<2`$. Against any low its product is at most $`(2+v)(1+d+R-v)\le2(1+d+R)<3`$ because $`d+R=(1-x^2)/(b+x)<1/2`$. For label 0 the product is below 1 by the same bound with the 1 removed. This contradicts (3).

**One two.** A four is impossible by (4). The two must have $q_i=2$, since otherwise all highs have $`q_i\le b_i-1`$ and $`K<1-T^2/2`$. Its two partners have label 1, because a label 0 would force $L\ge(2-x)/(2+x)\ge1-x$. All other high errors together are below $1/8$. A three of error $h$ cannot gain with another three, gains at most two with the two and at most two with lows. To reach four requires $`x+h>2/3`$ and $`L\ge2(1-h)/(3+h)>1/2`$, impossible. Only the list $(1,1,2)$ of gain 1 remains.

**At least two twos.** Saturation gives
```math
1\le K\lt r_2-D-T^2/2. \tag{6}
```
Thus $r_2\le4$, with a four possible only when $r_2=4$ and then just once.

### Four twos

In (5) the two partners must be two other twos, or one two and one four. In the first case the error outside the four twos is below $t(1-2t)/(2+t)\le1/16$. Each two has error at most $1-2t-(1-2t)/(2+t)\le1/2$. In the second case the error outside the twos and the four is below $t(1-3t)/(2+t)\le1/24$. The two and four errors are each at most $1-3t-(1-4t)/(2+t)\le1/2$, by reserving a lower bound for another selected partner and three errors of size at least $t$. Thus no low can gain. If a four occurs, the first bound in (4) gives $`K\le2-B(1-T)-2T+T^2/2<1`$. No two threes can gain together, and a three of error $`h<1/16`$ has gain at most $`(3+h)(1-h)+8h<4`$ against the twos. This leaves exactly four twos.

Their sum $`S<9`$ gives $`28+K\le3S^2/8<31`$, so $K\le2$. The smallest has two distinct gaining partners by (5), hence the largest two gain with all others. At least five edges are positive. For $K=1$ the smallest pair gains zero and the others gain one. For $K=2$ monotonicity gives the two four-entry rows of Theorem 2.

### Three twos

Here $m\le3$. We first exclude low gains. Equation (5) requires two distinct high partners. Write $j=0,1,2$ for the number of selected threes, $t_p=(1-pt)/(2+t)$ for $p=2,3$. Charge the three twos at least $t$ each, increasing the charge to $\max(t,t_2)$ for a selected two. Charge each selected three $t_3$. The uncharged error is below both $1-3t$ and
```math
R_j=1-(1+j)t-(2-j)t_2-jt_3
=\frac{t[(3-j)-(1+j)t]}{2+t}.
```
In particular it is below $1/3$ (use $1-3t$ if $t\ge2/9$ and $`R_0<3t/2`$ otherwise). This excludes gains between lows and unselected threes. For a high and a low, putting all uncharged error on the smaller factor maximizes their product. A low of label 0 is also covered by testing label 1 at the same error, since increasing that label adds at least the high label to the product.

* For a two with $t\le t_2$ the product is at most $`(2+t_2)(1+R_0)=5(2+4t-t^2)/(2+t)^2<3`$, with numerator gap $2(1-2t)^2$. For $t\ge t_2$ use $(2+t)(2-3t)$, decreasing from the same strict bound at $t=\sqrt5-2$.
* For a selected three use $`(3+t_3)(1+R_1)=7(2+3t-2t^2)/(2+t)^2<4`$, by $`2-5t+18t^2>0`$.

Thus no lows remain. Write $p$ for the number of threes and $h$ for their total error. The first bound in (4) gives $`K\le3-B(1-T)-2T-h+T^2/2<3/2-h`$, so $K=1$ and $`h<1/2`$. All gains involving threes together are at most
```math
3pT+3h+(T-h)h+h^2/2\lt 3p+2.
```
Since total gain is $3p+4$, the twos give at least three among themselves. A double gain among them forces $`h<5-2\sqrt6<1/8`$, so the same bound forces at least four. Two doubles at a common endpoint of error $x$ require $E\ge x+4(1-x)/(2+x)\ge1$. Consequently all three two-two pairs gain. This leaves $`h<1-3(\sqrt5-2)<3/10`$, so no two threes gain together. A double between a two and a three costs more than $2/3$, disjoint from a gaining pair of twos. Thus no three can satisfy (3). The three twos have gains $1,1,2$.

### Two twos

Now $m\le3$, $K=1$ by (6), and there must be a low, since otherwise $`K\le2-B(1-T)-2T+T^2/2<1`$. Each two gains at most one with lows and each three at most two. Let $x\le y$ be the errors of the twos.

**If $(2+x)(2+y)\ge5$**, the error outside the twos is below $`5-2\sqrt5<8/15`$. A three of error $h$ supplying two low gains would cost at least $h+2(1-h)/(3+h)\ge2/3$ together with its partners. If some low gains with a two, it gains with the larger one, and the three entries cost at least
```math
y+\frac{1-y+(1-2y)_+}{2+y}\ge7/10 .
```
Hence all three-errors sum to less than $3/10$ and there is no three-three gain. Otherwise some low gains with a three. A three-three gain sharing this three would require outside error at least
```math
h+\frac{1-h+(1-3h)_+}{3+h}\ge8/15,
```
and disjoint gains cost at least $`1/3+2(\sqrt{10}-3)>8/15`$. Both displayed minima occur at the breakpoints. Every three also has $`h<1/3`$, since a low-three edge with $h\ge1/3$ already costs $8/15$, and one disjoint from such a three costs at least $1/3$ by itself.

A three now needs four units against the two twos and at most one low partner. Their labels sum to at most 5, forcing $E\ge h+(4-5h)/(3+h)\ge1$ for $h\le1/3$. Thus there is no three. A double gain between the twos would require $x\ge2(1-y)/(2+y)$, and the low gaining with the larger two would give $E\ge y+3(1-y)/(2+y)\ge1$. Consequently the twos gain one together and share a unique low partner. Its label is 0 or 1.

**If $`(2+x)(2+y)<5`$**, then $`x<\sqrt5-2<1/4`$. If the smaller two has no low gain, it needs two distinct threes, since a double with one would require $E\ge2x+(2-3x)/(2+x)\ge1$. For any low error $l$ and any three-error $h$ the two selected threes give
```math
l\lt \frac{2x(1-x)}{2+x}\lt 1/5,\quad
l+y\lt x+\frac{2x(1-x)}{2+x}\lt 1/2,\quad
l+h\lt 1-2x-\frac{1-3x}{2+x}\le1/2.
```
No low gain is then possible, since $`3l+h+lh<1/2+5l/2<1`$.

Both twos therefore gain with the same low of label $b$. The smaller two also needs a three of error $h$. Thus $E\ge2x+(2-(3+b)x)/(2+x)$, forcing $b=1$. The excess $y-x$ plus all errors outside these four entries is below $R=x(1-2x)/(2+x)\le1/16$, and $`h<1-2x-(1-x)/(2+x)\le1/2`$. No other low can gain. Another three of error $h'$ cannot gain with a two since $`3y+(2+y)h'\le3(y+h')<3(x+R)<1`$. It gains at most one with the selected three and at most two with lows, violating (3). Each two gains only one with the three, as two units would cost above $2/3$, disjoint from a low-two edge costing at least $1/2$. The low-three gain must be two.

This completes the classification and proves $K\le2$ for arbitrary tails, since the deletion process never reduces $K$.


## 4. Costs of the cores and recovery of the two-point plateau

The three gain-two cases of Theorem 2 follow from Section 3. For the triple let $X$ be the sum of the lows. Since $X\ge2z_2$ and the high is at least $2a_3/X$, its total cost is at least $`2z_2+a_3/z_2`$. Indeed $X+2a_3/X$ increases on this range. Equality forces the displayed triple. For four twos, write $x\le y\le z\le w$. When all gains are one, two disjoint edges give total at least $4z_5$, with equality only for equal entries. For the pattern with a double gain, $xz\ge a_5$ and $zw\ge a_6$, so
```math
x+y+z+w\ge 2a_5/z+z+\max(z,a_6/z).
```
This decreases up to $z_6$ and increases thereafter. Its minimum strictly exceeds $4z_5$ by AM–GM. Squaring the strict budget tests gives the conditions in Theorem 2. Each implies $`\delta<1/30`$. In that range
```math
a_3^2-a_2^3=1-2\delta^2-\delta^3\gt 0,\quad
a_5-a_2^2=1-\delta^2\gt 0,\quad
a_5^2-a_2^2 a_6=1-4\delta-10\delta^2-5\delta^3\gt 0,
```
so the stated constructions have the required labels and scores.

Every gain-two core costs more than $15/16$ in error. Each error in it is below $1/2$. For the four twos this follows from (5) and the proof above. In the triple the high error $`h_0<1/5`$ and each low error is below $`1-h_0-(1-h_0)/(2+h_0)\le1/2`$. All deletions must preserve $K=2$. Restore them in reverse order and suppose $b+v$ is the first high restored. The high and low errors $T,L$ before restoration sum to less than $1-v$ and the high labels total at most 8. Its necessary gain satisfies
```math
C(b)\le(b+v)T+8v+\frac{(b+v)L}{1-v}\lt b+9v\lt b+1 .
```
Thus $b=2$ or $3$. Neither gains with any restored low, since the extra errors total less than $1/16$.

* In the triple neither gains with its high, and a three gains at most one with each low. A two gaining with a low would produce two disjoint positive low-two edges, each costing at least $1/2$.
* In the four-entry cases a new two would have to gain with $w$. Since $\sqrt5\le z\le w\le5/2$, the five entries would total at least $w+5/w+z+10/z\ge2z+15/z\ge11$, impossible.
* A new three gains at most one with each two. Three gains would therefore cover both ends of a pair from one of the disjoint matchings with products at least 5. Each of those ends has error at least $`(1-2v)/(3+v)>0.28`$. The other pair costs at least $`2\sqrt5-4>0.47`$, again impossible.

Conversely arbitrary extra lows cannot lower $K$. The global bound prevents any increase. This proves Theorem 2.

### Gain-one cores

Here is the complete list from Section 3. All gains are one unless indicated. The fourth row is an infimum and all other minima are unique up to order. Put $`z_*=\sqrt{a_3a_7/a_5}`$.

| Labels | Exceptions | Least error or infimum |
|---|---|---|
|$1,1$|none|$r$|
|$1,1,2$|the lows gain zero together|$2\sqrt{2a_3}-4$|
|$2,2,2$|the largest pair gains two|$`2z_6+a_5/z_6-6`$|
|$2,2,2,2$|the smallest pair gains zero|$V$, unattained|
|$0,2,2$|none|$`2z_5+1/z_5-4`$|
|$1,2,2$|none|$J$|
|$1,2,2,3$|the twos gain zero together, the low and the three gain two|$`2z_*+2a_5/z_*-8`$|

Each row occurs exactly when its cost is below 1. The first row follows by AM–GM. In the second the high $w$ gives total at least $w+2a_3/w$, minimized at $\sqrt{2a_3}$ with lows $\sqrt{a_3/2}$. For rows three, five and six the larger two have sum $X\ge2\sqrt d$, where $`d=a_6,a_5,a_5`$ respectively. The remaining entry is at least $2b/X$, where $`b=a_5,1,a_3`$. The increasing bound $X+2b/X$ is tight at $(b/\sqrt d,\sqrt d,\sqrt d)$. In row four equality would require four equal entries, giving six gains. Two copies of $`x<z_5`$ and two of $a_5/x$ approach the infimum as $x\uparrow z_5$.

For the last row let $w$ be the smaller two, so $`w<z_5`$. If $`w\le z_*`$ the total is at least $`2w+(a_3+a_7)/w=2w+2a_5/w`$, decreasing up to $`z_*<z_5`$. If $`w\ge z_*`$ the three $v$ satisfies $`v\ge a_7/w>z_5`$ and the low is at least $a_5/v$. The resulting bound $`2w+a_7/w+a_5w/a_7`$ increases from $`z_*`$ since $`2+a_5/a_7-a_5/a_3>0`$. The unique minimum is $`(a_3/z_*,z_*,z_*,a_7/z_*)`$.

For the label checks, the first six prices increase and are at least 1 at $\delta=1/4$. Below this cutoff $\sqrt{2a_3}$ and $z_5$ exceed $a_2$. Row three requires $`\delta<1/16`$, so $`a_5^2>a_2^2a_6`$. Row seven requires $`4z_5-8<1`$, hence $`\delta<1/64`$, giving $`a_3a_7-a_2^2a_5=1-4\delta-9\delta^2-4\delta^3>0`$ and $`a_7a_5>a_3^3`$. These inequalities and substitution verify the stated labels and gains.

## 5. Proof of Theorem 3 and the two switches

A high costs at least $\delta$, so the residual error $E-N\delta$ cannot decrease when entries are added. All finite decimals below denote exact rationals.

Direct differentiation gives

```math
h(0)=5/6,\qquad
h'=\frac1{(2+\delta)^2}
+\frac{2(2+\delta)(1+\delta)}{(3+2\delta)^2}\lt \frac34 .
\tag{7}
```

In particular $h\le5/6+3\delta/4$. If $`J<1`$ then $`\delta<1/10`$, since $J$ increases and $`J(1/10)>1`$. On $`[0,1/10]`$ one has

```math
1\lt J'=\frac{24+20\delta}{(5+4\delta)^{3/2}}\lt \frac94,\qquad h'\gt \frac14 .
```

Indeed $J'$ decreases and the second term of $h'$ alone exceeds $1/4$ there. Thus $`J>0.81+\delta`$ and $`J<h+2\delta`$ throughout this interval, by comparison at zero. If $`h+2\delta<1`$, then $`\delta<1/12`$, so this last comparison also applies whenever needed to test feasibility.

Repeatedly delete a vertex of nonpositive deletion marginal. The remaining core is irreducible and has gain one or two. Restore the deleted vertices in reverse order, in which every restoration has nonpositive marginal. When the core has gain one, every restoration must have zero marginal since the final gain is at least one.

### Eliminating the costly cores

Except for $(1,1)$ and $(1,2,2)$, every core has residual cost strictly greater than $h$. We use the core costs from Section 4. Write $t$ for the core error and $k$ for its high count.

* For $(1,1,2)$ of either gain, the two low-high requirements give $t\ge 2\sqrt{6+4\delta}-4$. Feasibility implies $`\delta<1/16`$ and the derivative of this bound exceeds $1.6$ in this range. Hence $`t>0.89+1.6\delta>h+\delta`$.
* For $(2,2,2)$, one has $t\ge (17+14\delta)/\sqrt{6+5\delta}-6$. This increasing function exceeds $0.94$ at zero and $1$ at $1/40$, so $`t>h+3\delta`$.
* For $(2,2,2,2)$ of either gain and for $(1,2,2,3)$, one has $`t\ge4\sqrt{a_5}-8>0.94`$, so $`\delta<1/64`$ and $`t>h+4\delta`$.
* For $(0,2,2)$ the lower bound $`2\sqrt{a_5}+1/\sqrt{a_5}-4`$ is increasing and exceeds $1$ at $\delta=1/16$. It exceeds $0.915$ at zero and has derivative $`4/\sqrt{a_5}-2/a_5^{3/2}>1.5`$ on $`[0,1/16]`$. Thus $`t>0.915+1.5\delta>h+2\delta`$.

Each conclusion follows from (7), and $`t-k\delta>h`$ persists on restoration. We need only investigate the two remaining cores, both of gain one.

### The core $(1,2,2)$

This core has error $t\ge J$. If no further high is restored, $N=2$ and equality requires precisely the core minimizer apart from zeros and ones.

Suppose a first additional high $b+x$ is restored. All previously restored entries are low, and $x$ plus their total error is below $`1-t<0.19`$. Let $q$ be the gain with these extra lows. The low-gain bound $q\le b$ follows from $`q(1-x)\le(b+x)W<(b+x)(1-x)`$, where $W$ denotes their total error. Summing product increments against the core and the gaining extras bounds the new vertex's incident gain by

```math
(b+x)(1-x)+(5+q)x\le b+6x\lt b+2.
```

Consequently it cannot cover $C(b)$ for $b\ge4$. For $b=2,3$ no gain against the extra lows is possible, since $`b(x+W)<1`$ and $(b+x)(1+W)\le b+b(x+W)$.

If $b=2$, its required gain against the core yields two disjoint pairs, one of integer parts $(2,2)$ with product at least $a_5$ and one of parts $(1,2)$ with product at least $a_3$. Indeed if it gains against the low, use the original high pair. If it gains against a high, use the other high with the low. The $(1,2)$ pair has sum at least $`a_2+a_3/a_2`$ since $`a_2\ge\sqrt{a_3}`$. Hence

```math
t+x\ge2\sqrt{a_5}+a_2+a_3/a_2-7\gt 0.97+\delta.
```

Thus $`\delta<0.03`$ and $`t+x>h+3\delta`$.

If $b=3$, let $S\le5$ be the sum of the integer parts of the contacted core vertices. A gain of $d\ge1$ against a vertex of part $p$ and error $v$ requires

```math
(3+x)v\ge d+(3p+d-1)\delta-px\ge d+p(3\delta-x).
```

Covering $C(3)$ gives $(3+x)t\ge3+(3\delta-x)S$. Since $`(3+x)t<(3+x)(1-x)\le3`$, necessarily $`x>3\delta`$. Therefore $`1>t+x>0.81+4\delta`$ and $`\delta<0.0475`$. We also have

```math
t+x\ge t+\frac{3(1-t)+15\delta}{5+t}
\gt 0.81+\frac{3(1-0.81)+15\delta}{6}
=0.905+2.5\delta\gt h+3\delta.
```

In both cases, restoring a third high forces the residual cost strictly above $h$.

### The core $(1,1)$

Order the two lows as $L\ge M$, so $LM\ge a_2$ and $`t=L+M-2\ge2\sqrt{a_2}-2>0.82`$. Suppose a first high $b+x$ with $b\ge3$ is restored. Every previously restored entry has part at most $2$. If their errors sum to $V$, their total gain against the new vertex is at most $(b+x)V/(1-2x)$, since each positive gain $d$ with a restored entry of error $v$ satisfies

```math
d(1-2x)\le d-2x\le (b+x)v.
```

As $`V<1-x-t`$ and $`t>1/2`$, we have $`t+V/(1-2x)<1`$. The total gain against the core and the previously restored entries is therefore less than $`b+3x<b+1`$, too little for $b\ge4$. For $b=3$, no previously restored entry can give a gain because their combined error with the new vertex is below $0.18$ and $`3(0.18)+0.18^2/4<1`$. The two core lows give at most $`(3+x)t+2x<(3+x)(1-x)+2x\le3`$. This also fails to cover the penalty.

Thus all $N$ highs have part $2$. They cannot gain against any other entries outside the core since the total error there is below $0.18$. Every high must gain against the larger low $L$ and must be at least $`\max(a_2,a_3/L)`$. For $N=0$ the ordinary two-vertex minimum follows. For $N\ge1$,

```math
E\ge L+\frac{a_2}{L}-2+
N\left(\max\left(a_2,\frac{a_3}{L}\right)-2\right).
```

Since $`1>t+N\delta`$, we have $`\delta<0.18`$, hence $`a_3^2-a_2^3=1-2\delta^2-\delta^3>0`$. In particular $`s>\sqrt{a_2}`$. The displayed function decreases strictly from $\sqrt{a_2}$ to $s$, since $`s^2<a_2+a_3`$, and increases strictly after $s$. Its unique minimum is $h+N\delta$, forcing $L=s$, $M=a_2/s$ and every high equal to $a_2$. Other restored entries have zero error at equality.

Conversely, whenever $`h+N\delta<1`$ for $N\ge1$, we have $`\delta<1/6`$. The proposed entries have the stated integer parts. The lows multiply to $a_2$, and each high gains one against $s$ since $`a_2s=a_3`$. It gains nothing against the other low since $`a_2^3<a_3^2`$, and two highs gain nothing since $`a_4\le a_2^2<a_5`$. Thus $K=1$ exactly. The $N=0,2$ constructions and equality statements are those of the core table. This proves the theorem.


### The envelope

Since $h\ge r$ by AM–GM, the least price for $K\ge1$ is $\min(r,J)$. Its minimizers all have $K=1$, so when a gain of two is possible its price is strictly higher. The derivative $J'-r'$ is positive on $`[0,1/4]`$, and $J-r$ changes sign there. For the second gain we have $`U(0)>V(0)`$, $`U(1/64)<V(1/64)=1`$ and
```math
U'=\frac{9+4\delta}{2(2+\delta)^{3/2}}\lt
\frac{8}{\sqrt{5+4\delta}}=V'
```
by squaring. For reproducibility the switches $J=r$ and $V=U$ solve, respectively,
```math
-9+897c-554c^2+115c^3-8c^4=0,\qquad
2304\delta^4+12032\delta^3+20448\delta^2+11184\delta-31=0
```
in the indicated intervals. Finally $`r<1`$ iff $`\delta<1/4`$, while the last surviving gain-two condition is $`16\delta^2+31\delta-1<0`$. Converting back to $c$ proves Theorem 1. At $\delta=0$ the tail results still hold. Stabilization of the full objective at $c=0$ does not follow, because the uniform bound in Section 2 requires $`c>0`$.
