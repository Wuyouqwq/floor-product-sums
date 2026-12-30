# Floor products of arbitrary order

[Chapter overview](README.md) · [Uniform onset](linear.md) · [Gains and jumps](gaps.md) · [Chinese text](zh/proofs/all_orders.md)

For an integer $`r\ge 2`$ and a real total $`t\ge 0`$, put

```math
 S_r(x)=\sum_{\substack{I\subseteq\{1,\ldots,n\}\\ |I|=r}}
          \left\lfloor\prod_{i\in I}x_i\right\rfloor,\qquad
 F_r(t)=\max_{\substack{n\ge1,\ x_i\ge0\\\sum_i x_i=t}} S_r(x).
```

The length $`n`$ may be any positive integer. The scores are integers between $`0`$ and $`t^r/r!`$, so the maximum exists. We ask both how much mass a given score costs and which coordinates achieve it.

**Finite theorem.** Every bounded interval has an effective finite description by algebraic jump points. The first $`r+1`$ positive scores occur one at a time, all in $`[r,r+1]`$. For $`r\ge3`$ the next interval, through $`(r+1)2^{1/r}`$, also has a short formula.

**Eventual theorem.** For every $`r\ge3`$ and every real

```math
                         t\ge t_0(r)=2^{10^7 r^6},
```

the algorithm in §§4–6 gives $`F_r(t)`$ and an optimizer. It compares at most six scores. All orders from three onward share a table of 59 fixed tails, with a few changes, a separate rule for splitting coordinates in half and four sequences of thresholds that grow in length with $`r`$. One sequence first appears at **order 360**.

The displayed bound is a sufficient one. The [uniform theorem](linear.md) gives a bound $`Cr`$ with an absolute constant whose numerical value is still unknown. Below a proved range, a feasible entry gives a lower bound. The finite theorem applies throughout the intervening range.

## 1. The continuous bound and integer totals

Any set that scores has product at least one, so its entries sum to at least $`r`$ by AM–GM. Thus $`F_r(t)=0`$ for $`t\lt r`$. For $`t\ge r`$,

```math
                 F_r(t)\le \binom tr=\frac{1}{r!}\prod_{k=0}^{r-1}(t-k).
                 \tag{1}
```

Suppose some set scores. Sample $`r`$ distinct indices successively, with probabilities proportional to the remaining coordinates. Fix a scoring set $`I`$ of mean $`b\ge1`$. For an ordering $`\sigma`$ of its indices let $`s_{\sigma,k}`$ be the sum of its first $`k`$ entries. The mean over orderings of $`s_{\sigma,k}`$ is $`kb`$. By AM–GM over orderings and convexity of $`-\log`$,

```math
 \Pr(I)=\Big(\prod_{i\in I}x_i\Big)
   \sum_\sigma\prod_{k=0}^{r-1}(t-s_{\sigma,k})^{-1}
 \ge \frac{r!\prod_{i\in I}x_i}{\prod_{k=0}^{r-1}(t-kb)}
 \ge \frac{\lfloor\prod_{i\in I}x_i\rfloor}{\binom tr}.
```

Sum over scoring sets. Equality requires every $`r`$-set of positive coordinates to score and have mean one. Each of these sets consists of ones by equality in AM–GM. Thus for every integer $`n\ge r`$ the unique optimizer, up to order and zeros, is $`n`$ ones and $`F_r(n)=\binom nr`$.

## 2. A finite algorithm on any bounded interval

Let $`g_r(M)`$ be the least total giving at least $`M`$ points, with $`g_r(0)=0`$. We prove existence along with the algorithm. Call an $`r`$-set of positive score an edge. Delete coordinates on no edge and sort the rest as $`x_1\ge\cdots\ge x_n\gt0`$. An edge through the last coordinate implies $`x_1\cdots x_{r-1}x_n\ge1`$. Applying AM–GM to the first $`r-1`$ entries and $`(n-r+1)x_n`$ gives $`t\ge r(n-r+1)^{1/r}`$.

For the value alone, merge any two coordinates lying on no common edge by adding them. Each old set containing both scored zero. For each fixed choice of $`r-1`$ other indices, superadditivity of the floor preserves at least the sum of the two old scores. Repeat until each pair shares an edge. Now $`x_1\cdots x_{r-2}x_{n-1}x_n\ge1`$. The final $`m=n-r+2`$ entries have sum at least

```math
                  (m-1)x_{n-1}+x_n\ge m\sqrt{x_{n-1}x_n}.
```

Use two equal halves of this last bound in AM–GM with the first $`r-2`$ entries. This gives $`t\ge r(m/2)^{2/r}`$. Since $`r`$ copies of $`M^{1/r}`$ suffice, for $`M\ge1`$ we have the search bounds

```math
 \begin{array}{ll}
 n\le r-2+\lfloor2\sqrt M\rfloor &\text{for the value},\\
 n\le r-1+M &\text{for all minimizers, after deleting zeros}.
 \end{array}                                                    \tag{2}
```

For each length, enumerate nonnegative integer records $`w_I`$ with $`\sum_I w_I=M`$. Require every index to occur in a set with $`w_I\gt0`$. Impose $`x_i\gt0`$ and $`\prod_{i\in I}x_i\ge w_I`$ on the positive records. A score of at least $`M`$ supplies such a record by selecting $`M`$ units of score and dropping unused indices. At a minimum no positive coordinate can be unused.

In variables $`z_i=\log x_i`$ the inequalities are linear and the objective $`\sum_i e^{z_i}`$ is strictly convex. On any nonempty bounded-cost sublevel, coverage bounds the $`x_i`$ away from zero as well as from infinity. Thus each record has a unique minimizing vector. For exact computation, introduce a multiplier for each positive record and impose

```math
 x_i=\sum_{I\ni i}\lambda_I,\qquad
 \lambda_I\ge0,\qquad
 \lambda_I\left(\prod_{i\in I}x_i-w_I\right)=0.                  \tag{3}
```

Indeed the gradient in log coordinates must lie in the cone generated by the tight incidence vectors. Otherwise separation gives a feasible descent direction for a short step. Conversely the supporting hyperplane inequality for the objective proves sufficiency. Real quantifier elimination and root isolation now suffice. A unique vector defined by polynomial conditions over the rationals has real algebraic coordinates, even if the multipliers are nonunique.

Take the smallest cost over the records. For a rational endpoint $`L\ge r`$, (1) requires only $`M\le\lfloor\binom Lr\rfloor`$. Throughout $`[0,L]`$,

```math
                   F_r(t)=\max\{M\mid g_r(M)\le t\}.                 \tag{4}
```

Unused mass can be added to any coordinate. Equal costs give simultaneous jumps. The larger bound in (2) recovers all optimizers at a jump by using the highest score attained there. For algebraic inputs the comparisons terminate. An arbitrary real presented by approximations alone may require an additional equality test at a jump. See [the finite proof, §1](zh/proofs/finite.md) for the corresponding description inside plateaus.

## 3. The first two intervals

### A row for every point

Put $`\mu_1=0`$ and $`\mu_M=(M-1)\log(M/(M-1))`$ for $`M\ge2`$. We claim

```math
             g_r(M)=r e^{\mu_M/r}\qquad(1\le M\le r+1).        \tag{5}
```

Assign probabilities $`p_I`$ to the sets with $`w_I\gt0`$ and put $`u_i=\sum_{I\ni i}p_I`$. Applying weighted AM–GM to $`x_i/u_i`$ with weights $`u_i/r`$ gives the following bound, with zero-weight terms omitted.

```math
 r\log(t/r)\ge \sum_I p_I\log w_I-\sum_i u_i\log u_i.           \tag{6}
```

Write $`w_I`$ copies of $`I`$ as rows, and let $`d_i`$ be the number of rows containing column $`i`$. Take $`p_I=w_I/M`$ in (6) and multiply by $`M`$. For $`M\ge2`$ put $`c=\log(M/(M-1))`$. Each adjacent difference of logarithms on $`1,\ldots,M`$ is at least $`c`$. Hence

```math
\begin{aligned}
 rM\log(t/r)
 &\ge \sum_I w_I\log w_I+\sum_i d_i\log(M/d_i)\\
 &\ge c\left(\sum_I w_I(w_I-1)+\sum_i d_i(M-d_i)\right)
 \ge cM(M-1).
\end{aligned}
```

The sum over columns counts ordered row pairs with a marked column belonging only to the first row. Distinct rows supply at least one mark each, and the multiplicity term counts equal rows at distinct positions. This lower bound holds for every target.

For $`2\le M\le r+1`$ set $`a=e^{\mu_M/r}`$ and $`b=(M-1)/M`$. Use $`r+1-M`$ copies of $`a`$ and $`M`$ copies of $`ba`$. Omitting any one small entry gives product $`a^rb^{M-1}=1`$, at total $`ra`$. For $`M=1`$ take $`r`$ ones. The costs increase strictly since $`v\log(1+1/v)`$ increases for $`v\gt0`$. The last cost is $`r+1`$, where (1) excludes any further score.

For $`M\ge3`$ equality forces all rows distinct, each nonzero column degree equal to $`M`$ or $`M-1`$, and each ordered difference of distinct rows of size one. After deleting the common columns each column is omitted once. Each row therefore omits exactly one column, and equality in AM–GM forces the coordinates just given. For $`M=2`$ the two rows may also coincide, yielding $`r`$ copies of $`2^{1/r}`$.

### Through the first doubling

For $`r\ge3`$ and $`r+1\le t\le (r+1)2^{1/r}`$ take the largest score whose threshold is at most $`t`$.

| Threshold | Score | Range |
|---|---|---|
| $`r+1`$ | $`r+1`$ | All orders here |
| $`u_1=(r+1/2)2^{1/r}`$ | $`r+2`$ | All orders here |
| $`u_m=2^{1/r}g_r(m)`$ | $`r+1+m`$ | $`2\le m\le r+1`$ |
| $`v_5=r(5/3)^{3/r}`$ | $`10`$ | $`3\le r\le5`$ |

At $`u_1`$ use $`r`$ entries of size $`2^{1/r}`$ and one half that size. At $`u_m`$ scale the distinct-row construction in (5) by $`2^{1/r}`$. The $`m`$ omissions of small entries score two each, all other omissions one each. At $`v_5`$ use $`r-3`$ entries of size $`v_5/r`$ and five of size $`3v_5/(5r)`$. Omitting two small entries scores one.

Here is the upper bound, using the omitted-pair lemma proved in [the finite proof, §6.3](zh/proofs/finite.md). Write $`D=(t/r)^r\le2(1+1/r)^r\lt 2e\lt5.44`$. After merging, the argument for (2) gives $`n\le r+2`$. With $`r`$ entries the score is at most five, and a score of five already costs more than $`u_2`$.

With $`r+1`$ entries write $`w_i`$ for the score on omitting $`i`$. AM–GM after combining two omitted coordinates gives $`w_i+w_j\le D`$ for $`i\ne j`$. If the maximum is two and $`m\ge2`$ sets score two, divide every entry by $`2^{1/r}`$ and use (5) to get $`t\ge u_m`$. A single two can improve on $`r+1`$ only when all other sets score. Then the entry outside the product $`Q\ge2`$ must be at least the largest entry in it divided by $`Q`$, so $`t\ge rQ^{1/r}+Q^{1/r-1}\ge u_1`$.

A five stands alone. A four accompanied by another positive score requires $`D\ge5`$ and scores at most $`r+4`$ in total. A three accompanied only by ones and zeros requires $`D\ge4`$ if any one occurs. For a three and $`l\ge1`$ twos, (6) with probabilities $`(l+2)/(3l+2)`$ and $`2/(3l+2)`$ per two gives $`D\ge3(1+2/(3l))^l`$. Taking just three of the twos would violate $`D\lt5.44`$. For one or two twos the bounds $`5,16/3`$ exceed the costs in $`D`$ of $`u_3,u_4`$ respectively, which cover their scores.

With $`r+2`$ entries record the omitted pairs as graph edges and sort coordinates increasingly. Replacing an endpoint by a smaller unused index preserves an edge. The smallest two coordinates share a scoring set, so the first four indices form a clique. If any set scores at least twice, omitting indices 1 and 2 scores at least twice, while omitting 3 and 4 scores at least once. With common product $`Q`$ on the other indices, the first four entries then sum to at least $`2(1+\sqrt2)/\sqrt Q`$. Dividing this bound into two equal parts gives $`D\ge(1+\sqrt2)^2`$ by AM–GM, impossible. Every edge thus scores one.

The omitted-pair lemma bounds this edge count by the best affordable score among $`u_2,u_3`$ and the additional pairs

```math
 \left(v_j,\binom j2\right),\qquad
 v_j=r\left(\frac j{j-2}\right)^{(j-2)/r},\quad
 5\le j\le\min(7,r+2).
```

Its key test assigns probabilities to graph edges. If $`z_i`$ is the probability of omitting $`i`$, (6) gives $`\log D\ge-\sum_i(1-z_i)\log(1-z_i)`$. Equal omission probabilities on $`j`$ vertices give $`v_j`$. The cited lemma enumerates the remaining graph cases and gives explicit probability certificates.

We have $`u_1\lt u_2`$ since $`r(2^{1/r}-1)\gt\log2\gt1/2`$. The costs in $`D`$ of $`u_3,v_5,u_4`$ are $`9/2,125/27,128/27`$ in increasing order. For $`r\ge6`$ the first already gives ten points. The cost $`81/16`$ of $`v_6`$ exceeds $`2(7/6)^6`$, excluding it for $`r\le6`$ and making $`u_7`$ better thereafter. The cost $`(7/5)^5`$ of $`v_7`$ exceeds $`2(21/20)^{20}`$, so it can occur only when $`r+1\gt21`$. This proves the table. For the full equality cases see [§6.4](zh/proofs/finite.md).

For example, at order three the score jumps from seven to ten at $`t=5`$. The five ones give all ten triples, overtaking the scaled construction before it reaches its eighth point.

## 4. The eventual formula

A **branch** is a choice of the size $`q^{1/r}`$ of a repeated coordinate. Its advantage is that any $`r`$ such coordinates give the integer $`q`$ exactly. Measure all entries in units of $`a_q=q^{1/r-1}`$, so a repeated entry reads $`q`$. Compute independently for each branch

```math
 T=t/a_q=J+p,\qquad J=qN+s,\qquad
 J,N,s\in\mathbb Z,\quad 0\le s\lt q,\quad 0\le p\lt1 .
```

The residue $`s`$ determines the row. The phase $`p`$ is the mass available above the integer total $`J`$ in these units. Keep a branch only when $`p`$ is **strictly below** its listed cutoff. All numbers in this table are exact.

| Order | $`q=1`$ | $`2`$ | $`3`$ | $`4`$ | $`5`$ | $`6`$ |
|---|---|---|---|---|---|---|
| $`3`$ | 0.90 | 1 | 0.94 | 0.80 | 0.53 | 0.25 |
| $`4,5`$ | 0.88 | 1 | 0.93 | 0.75 | 0.46 | 0.125 |
| $`r\ge6`$ | 0.88 | 1 | 0.93 | 0.75 | 0.46 | omit |

Branch two always survives. Use the splitting rule below for branch four with even $`J`$. Otherwise take the last affordable entry for $`(q,s)`$ in §5, then apply §6. **At a threshold use the new entry.** Compare the exact integer scores of the surviving branches. Multiply every entry of a winning vector by its own $`a_q`$ and add any unused mass to one coordinate.

Write $`A_r(t)`$ for this literal rule, discarding any final construction with a negative count and using zero for an empty list. The eventual theorem states $`F_r(t)=A_r(t)`$ on its indicated domain.

### Counting a fixed tail

The exceptional entries form a tail $`y`$. Let $`V=\sum_i\lfloor y_i\rfloor=qk+s`$. The construction is $`n=N-k`$ copies of $`q`$ followed by $`y`$. It costs at most $`T`$ precisely when $`\sum_i y_i-V\le p`$. Define

```math
 D_j(y)=\sum_{|I|=j}\left\lfloor q^{1-j}\prod_{i\in I}y_i\right\rfloor,
 \qquad A_y(X)=\sum_{j\ge0}D_j(y)X^j,\qquad D_0=q.
```

An $`r`$-set with $`j`$ tail indices has $`r-j`$ ordinary factors $`q`$, which cancel the same number of powers in $`a_q^r=q^{1-r}`$. Its contribution is the corresponding summand of $`D_j`$. Thus the score before spending any surplus is exactly

```math
                  [X^r]\,(1+X)^{N-k} A_y(X)
                 =\sum_{j=0}^r D_j(y)\binom{N-k}{r-j}.           \tag{7}
```

For a nonnegative integer upper index use zero when the lower index is negative or exceeds it. Appending an ordinary entry multiplies $`A_y`$ by $`1+X`$. Consequently the series

```math
\begin{aligned}
 G_y(X)&=\frac{A_y(X)}{(1+X)^k}=q+sX+\Delta X^2+RX^3+\cdots,\\
 \Delta&=D_2-q\binom k2-sk,\qquad
 R=D_3-q\binom k3-s\binom k2-k\Delta
\end{aligned}                                                    \tag{8}
```

is unchanged. For triples the score is simply $`q\binom N3+s\binom N2+N\Delta+R`$. In every order the first variable coefficient is the gain in a pair problem, since $`D_2`$ counts the pair scores of $`y_i/\sqrt q`$. Higher coefficients decide ties.

### Splitting in branch four

For $`q=4`$ and even $`J`$ take the **smallest** nonnegative $`m`$ satisfying

```math
 m\equiv J/2\pmod 2,\qquad
 (r-2)m^2-(r-3)m\ge J/2-2(r-2).
```

Use $`n=(J-2m)/4`$ copies of $`4`$ and $`m`$ copies of $`2`$. A set with $`0,1,2`$ halves scores $`4,2,1`$ respectively, and all others score zero. The branch score is

```math
                    4\binom nr+2m\binom n{r-1}+
                    \binom m2\binom n{r-2}.                     \tag{9}
```

Splitting one more full entry gains one per set using both new halves and otherwise full entries. It loses one per old set using the split entry and two prior halves. The difference is

```math
               \binom{n-1}{r-2}-\binom m2\binom{n-1}{r-3}.
```

The stated quadratic inequality is exactly the first nonpositive marginal condition while $`n\ge r-2`$. The sign cannot turn positive again. At the eventual bound the change occurs with $`n\ge r`$, and $`m=\sqrt{J/(2(r-2))}+O_r(1)`$.

For example, take $`r=3`$ and $`t=88\sqrt[3]4`$. Here $`J=352`$. The first even $`m`$ with $`m^2\ge174`$ is $`14`$, leaving $`81`$ full entries. Formula (9) gives $`439\,371`$ against $`4\binom{88}3=438\,944`$ without splitting. This gain of $`427`$ compares two feasible constructions at a modest total. It gives no global upper bound at that input.

## 5. The shared table

In the following tables $`v^{[h]}`$ denotes $`h`$ copies of $`v`$. Each threshold equals $`\sum_i y_i-qk-s`$. The columns $`k`$ and $`(\Delta,R)`$ allow direct evaluation at order three and provide checks on (7) at every order. Use

```math
\begin{gathered}
 z=\sqrt{10},\qquad u=\sqrt[3]9,\qquad w=\sqrt[3]{32},
 \qquad \theta=32/z^3,\\
 B=13/\sqrt5-5,\qquad A=3z+4/z-10,\qquad E=6z-18,\\
 P=5z-15,\qquad O=4z+4/z-13 .
\end{gathered}
```

### Branches 1 and 2

| $`q`$ | $`s`$ | Threshold | Tail $`y`$ | $`k`$ | $`(\Delta,R)`$ |
|---|---|---|---|---|---|
| 1 | 0 | $`0`$ | $`\varnothing`$ | 0 | $`(0,0)`$ |
| 1 | 0 | $`3(\sqrt[3]2-1)`$ | $`{\sqrt[3]2}^{[3]}`$ | 3 | $`(0,1)`$ |
| 1 | 0 | $`B`$ | $`3/\sqrt5,{\sqrt5}^{[2]}`$ | 5 | $`(1,-9)`$ |
| 1 | 0 | $`2\sqrt2-2`$ | $`{\sqrt2}^{[2]}`$ | 2 | $`(1,-2)`$ |
| 2 | 0 | $`0`$ | $`\varnothing`$ | 0 | $`(0,0)`$ |
| 2 | 0 | $`A`$ | $`4/z,{z}^{[3]}`$ | 5 | $`(1,-9)`$ |
| 2 | 0 | $`3w+4/w-10`$ | $`4/w,{w}^{[3]}`$ | 5 | $`(1,-8)`$ |
| 2 | 0 | $`2\sqrt2-2`$ | $`{\sqrt2}^{[2]}`$ | 1 | $`(1,-1)`$ |
| 2 | 0 | $`E`$ | $`{z}^{[6]}`$ | 9 | $`(3,-55)`$ |
| 2 | 1 | $`0`$ | $`1`$ | 0 | $`(0,0)`$ |
| 2 | 1 | $`P`$ | $`{z}^{[5]}`$ | 7 | $`(1,-28)`$ |
| 2 | 1 | $`2\sqrt2-2`$ | $`{\sqrt2}^{[2]},3`$ | 2 | $`(1,-2)`$ |
| 2 | 1 | $`O`$ | $`4/z,{z}^{[4]}`$ | 6 | $`(2,-21)`$ |
| 2 | 1 | $`10/w+17w/5-13`$ | $`2w/5,10/w,{w}^{[3]}`$ | 6 | $`(2,-20)`$ |
| 2 | 1 | $`2z+4/z+2\sqrt{32/z}-13`$ | $`4/z,{z}^{[2]},(\sqrt{32/z})^{[2]}`$ | 6 | $`(2,-19)`$ |
| 2 | 1 | $`3z+4/z+16/5-13`$ | $`4/z,{z}^{[3]},16/5`$ | 6 | $`(2,-18)`$ |
| 2 | 1 | $`4w+4/w-13`$ | $`4/w,{w}^{[4]}`$ | 6 | $`(2,-17)`$ |

### Branches 3 and 4

| $`q`$ | $`s`$ | Threshold | Tail $`y`$ | $`k`$ | $`(\Delta,R)`$ |
|---|---|---|---|---|---|
| 3 | 0 | $`0`$ | $`\varnothing`$ | 0 | $`(0,0)`$ |
| 3 | 0 | $`3u-6`$ | $`{u}^{[3]}`$ | 2 | $`(0,1)`$ |
| 3 | 0 | $`1/2`$ | $`3/2,2`$ | 1 | $`(1,-1)`$ |
| 3 | 0 | $`7\sqrt2-9`$ | $`2/\sqrt2,(3/\sqrt2)^{[2]},6/\sqrt2`$ | 3 | $`(2,-5)`$ |
| 3 | 1 | $`0`$ | $`1`$ | 0 | $`(0,0)`$ |
| 3 | 1 | $`1/2`$ | $`3/2,{2}^{[3]}`$ | 2 | $`(1,-3)`$ |
| 3 | 1 | $`3u+3/u-7`$ | $`3/u,{u}^{[3]}`$ | 2 | $`(1,-2)`$ |
| 3 | 1 | $`2\sqrt6-4`$ | $`{\sqrt6}^{[2]}`$ | 1 | $`(1,-1)`$ |
| 3 | 2 | $`0`$ | $`2`$ | 0 | $`(0,0)`$ |
| 3 | 2 | $`1/2`$ | $`3/2,{2}^{[2]}`$ | 1 | $`(1,-1)`$ |
| 4 | 1 | $`0`$ | $`1`$ | 0 | $`(0,0)`$ |
| 4 | 1 | $`1/3`$ | $`4/3,{3}^{[4]}`$ | 3 | $`(1,-6)`$ |
| 4 | 1 | $`2/3`$ | $`8/3,{3}^{[5]}`$ | 4 | $`(2,-10)`$ |
| 4 | 3 | $`0`$ | $`3`$ | 0 | $`(0,0)`$ |
| 4 | 3 | $`1/3`$ | $`4/3,{3}^{[2]}`$ | 1 | $`(1,-1)`$ |
| 4 | 3 | $`2/3`$ | $`8/3,{3}^{[3]}`$ | 2 | $`(2,-3)`$ |

### Branches 5 and 6

| $`q`$ | $`s`$ | Threshold | Tail $`y`$ | $`k`$ | $`(\Delta,R)`$ |
|---|---|---|---|---|---|
| 5 | 0 | $`0`$ | $`2,3`$ | 1 | $`(1,-1)`$ |
| 5 | 0 | $`1/2`$ | $`5/2,{4}^{[2]}`$ | 2 | $`(2,-3)`$ |
| 5 | 1 | $`0`$ | $`1`$ | 0 | $`(0,0)`$ |
| 5 | 1 | $`1/8`$ | $`25/8,{4}^{[2]}`$ | 2 | $`(0,1)`$ |
| 5 | 1 | $`1/4`$ | $`5/4,{4}^{[5]}`$ | 4 | $`(1,-10)`$ |
| 5 | 1 | $`2z-6`$ | $`{z}^{[2]}`$ | 1 | $`(1,-1)`$ |
| 5 | 1 | $`3z-9`$ | $`2,{z}^{[3]}`$ | 2 | $`(2,-4)`$ |
| 5 | 2 | $`0`$ | $`2`$ | 0 | $`(0,0)`$ |
| 5 | 2 | $`1/4`$ | $`5/4,{4}^{[4]}`$ | 3 | $`(1,-6)`$ |
| 5 | 2 | $`2\sqrt5-4`$ | $`{\sqrt5}^{[2]},3`$ | 1 | $`(1,-1)`$ |
| 5 | 2 | $`1/2`$ | $`5/2,{4}^{[5]}`$ | 4 | $`(2,-10)`$ |
| 5 | 3 | $`0`$ | $`3`$ | 0 | $`(0,0)`$ |
| 5 | 3 | $`1/4`$ | $`5/4,{4}^{[3]}`$ | 2 | $`(1,-3)`$ |
| 5 | 3 | $`2z-6`$ | $`2,{z}^{[2]}`$ | 1 | $`(1,-1)`$ |
| 5 | 3 | $`1/2`$ | $`5/2,{4}^{[4]}`$ | 3 | $`(2,-6)`$ |
| 5 | 4 | $`0`$ | $`4`$ | 0 | $`(0,0)`$ |
| 5 | 4 | $`1/12`$ | $`25/12,3,4`$ | 1 | $`(0,1)`$ |
| 5 | 4 | $`1/4`$ | $`5/4,{4}^{[2]}`$ | 1 | $`(1,-1)`$ |
| 5 | 4 | $`1/3`$ | $`10/3,{3}^{[2]}`$ | 1 | $`(1,0)`$ |
| 5 | 4 | $`3z-9`$ | $`{z}^{[3]}`$ | 1 | $`(2,-1)`$ |
| 6 | 0 | $`0`$ | $`2,{3}^{[2]},4`$ | 2 | $`(2,-3)`$ |
| 6 | 1 | $`0`$ | $`{3}^{[3]},4`$ | 2 | $`(1,0)`$ |
| 6 | 2 | $`0`$ | $`{3}^{[2]},{4}^{[2]}`$ | 2 | $`(1,0)`$ |
| 6 | 3 | $`0`$ | $`2,3,4`$ | 1 | $`(1,-1)`$ |
| 6 | 4 | $`0`$ | $`{3}^{[2]},4`$ | 1 | $`(1,0)`$ |
| 6 | 5 | $`0`$ | $`{3}^{[3]},{4}^{[2]}`$ | 2 | $`(1,2)`$ |

## 6. How the table changes with the order

### Two local changes

For $`q=5,s=1,r\ge4`$ and $`p\lt1/8`$ replace the single $`1`$ by $`4^{[4]}`$, with $`k=3`$. These tails tie through degree three. Directly from (7), the new numerator exceeds $`(5+X)(1+X)^3`$ by $`X^4`$.

For $`q=2,s=1`$ and $`O\le p\lt10/w+17w/5-13`$ take the last affordable row whose minimum order does not exceed $`r`$.

| Threshold | Minimum order | Tail | $`k`$ |
|---|---|---|---|
| $`O`$ | 3 | $`4/z,z^{[4]}`$ | 6 |
| $`4z+32/25-13`$ | 5 | $`32/25,z^{[4]}`$ | 6 |
| $`O+4(\sqrt\theta-1)`$ | 5 | $`4/z,z^{[4]},(2\sqrt\theta)^{[2]}`$ | 8 |
| $`O+2(\theta-1)`$ | 4 | $`4/z,z^{[4]},2\theta`$ | 7 |

The last three choices first improve the original series at degrees five, five and four respectively. The fourth-degree improvement takes priority as soon as it is affordable.

### Four growing sequences

Only in the following intervals, start with the stated tail and $`n`$ ordinary entries. For each line use

```math
                 p_j=p_*+qj(\rho^{1/j}-1).                      \tag{10}
```

Take the **smallest** allowed $`j`$ with $`p_j\le p`$. If none exists, keep the starting construction. Otherwise change exactly $`j`$ ordinary entries from $`q`$ to $`q\rho^{1/j}`$. In particular the first line starts afresh with all ones, so its $`j=3`$ choice already includes the cube-root entry of §5.

| $`(q,s)`$ | Interval | Starting tail | $`n`$ | $`p_*`$ | $`\rho`$ | Allowed $`j`$ |
|---|---|---|---|---|---|---|
| $`(1,0)`$ | $`0\le p\lt B`$ | $`\varnothing`$ | $`N`$ | $`0`$ | $`2`$ | $`3\le j\le r`$ |
| $`(2,1)`$ | $`0\le p\lt P`$ | $`1`$ | $`N`$ | $`0`$ | $`3/2`$ | $`360\le j\le r`$ |
| $`(2,0)`$ | $`A\le p\lt3w+4/w-10`$ | $`4/z,z^{[3]}`$ | $`N-5`$ | $`A`$ | $`\theta`$ | $`1\le j\le r-3`$ |
| $`(2,0)`$ | $`E\le p\lt1`$ | $`z^{[6]}`$ | $`N-9`$ | $`E`$ | $`\theta`$ | $`1\le j\le r-3`$ |

For a successful change, add the appropriate gain below to (7) evaluated on the starting construction.

```math
 \begin{array}{ll}
 \text{lines 1 and 2} & \displaystyle\binom{n-j}{r-j},\\[4pt]
 \text{line 3} & \displaystyle\binom{n-j}{r-3-j},\\[4pt]
 \text{line 4} & \displaystyle20\binom{n-j}{r-3-j}
                              +6\binom{n-j}{r-5-j}.
 \end{array}                                                     \tag{11}
```

For example, in the last line three large entries give $`2(z/2)^3`$ before flooring, and five give $`2(z/2)^5`$. Multiplication by $`\theta`$ brings these to $`8`$ and $`20`$ simultaneously. A proper subset of the changed entries falls short. There are $`\binom63=20`$ and $`\binom65=6`$ choices respectively. The same count with three large entries and the small entry excluded gives line 3.

For $`c=\log\rho\gt0`$ the function $`(e^x-1)/x`$ increases on $`x\gt0`$, so the thresholds decrease strictly to $`p_*+qc`$. In line 2 they must precede $`P`$, where five copies of $`z`$ improve the pair coefficient. In fact

```math
 718\big((3/2)^{1/359}-1\big)\gt P\gt
 720\big((3/2)^{1/360}-1\big).
```

For an integer certificate take $`d=10^{12}`$ and $`a=3162277660168`$. Then $`a^2\lt10d^2\lt(a+1)^2`$. Compare $`2(2jd+5b-15d)^j`$ with $`3(2jd)^j`$. The former is smaller for $`(j,b)=(359,a+1)`$ and larger for $`(360,a)`$. These comparisons bound $`z`$ from the required sides. The first gap is only about $`3.20\cdot10^{-8}`$. Thus the sequence begins at order 360, and its first gain there is one.

## 7. Proof of the eventual theorem

We separate the uniform reduction from the branch calculations. The quantitative lemmas and the finite case analyses cited below have their full proofs in the linked Chinese manuscripts.

### From arbitrary length to a bounded tail

Put $`h=r-1`$, $`\beta=h/2`$ and $`C_0=2^{10000r^4}`$, so $`t_0=C_0^{1000r^2}`$. We use the following two structural lemmas at $`t\ge t_0`$.

* The [bulk lemma, §§1–8](zh/proofs/effective_bulk.md) assigns an optimizer to an integer $`1\le q\lt2(r/h)^r`$. In its units $`u_i=x_i/a_q`$ there are integer labels $`v_i\ge0`$ with $`\sum v_i=J`$ and $`\sum|u_i-v_i|\le2`$. After deleting inactive entries of label zero, at most $`C_0`$ entries are exceptional. Ordinary entries have label $`q`$, with the additional label $`2`$ allowed only for $`q=1,4`$ and then at most $`C_0\sqrt T`$ times. Replacing all these ordinary entries by their labels preserves or improves every set consisting solely of them.
* The [bounded-tail lemma, §§2–6](zh/proofs/effective_tail.md) then gives an optimizer of the form (7) with $`\#y\le C_0^{51r}`$ and $`\sum y_i\le C_0^{52r}`$, or of the form (9) on an even row of branch four. Its score is already optimal before any surplus is added.

Here are the main steps in the reduction. For a score $`S`$ define

```math
             \mathcal D(S)=\frac{h!}{t^h}\left(\frac{t^r}{r!}-S\right).
```

Draw $`r`$ indices independently with probabilities $`x_i/t`$, let $`Y`$ be their product and $`\mathcal C`$ the event of a repeated index. Then

```math
 \frac rt\mathcal D(S_r(x))
 =\Pr(\mathcal C)+
   \mathbb E\left[\mathbf1_{\mathcal C^c}\frac{Y-\lfloor Y\rfloor}{Y}\right].
```

The construction of $`\lfloor t\rfloor`$ ones with a leftover entry gives $`\mathcal D(F_r(t))=O_r(1)`$. Thus most of the mass has small collision and rounding losses. The bulk lemma groups entries into narrow intervals by value and keeps those carrying enough mass. Products of any $`r`$ representatives of retained intervals, allowing repeats, must be close to positive integers. Replacing a representative by $`z_i=n_i^{1/r}`$ from its pure product, the mixed products satisfy $`|n_i^h n_j-b_{ij}^r|\lt1`$ for integers $`b_{ij}`$. Equality of these integers gives $`z_j/z_i=b_{ij}/n_i`$. Reducing the prime exponents of $`n_i`$ modulo $`r`$ shows that all $`z_i`$ are integer multiples of a common $`q^{1/r}`$.

The collision cost restricts $`q`$, and the phase estimate in §4 of the bulk lemma bounds the mass at higher multiples. A large group has label $`q`$ and $`u_i\ge q`$. For most $`h`$-subsets $`B'`$ of this group, the integers

```math
                    \left\lfloor u_i\prod_{j\in B'}(u_j/q)\right\rfloor
```

read off all outside labels simultaneously. The key is that the sum of the readings is fixed for good tests and each reading increases weakly with the same multiplier. This avoids rounding a phase across an integer.

To see why small excesses can be removed, sort the ordinary log excesses $`a_i'=\log(\max(u_i,v_i)/v_i)`$ in decreasing order. A scoring set meeting the initial exceptions needs a certain minimum sum of these excesses to retain its score. There are at most $`(C_0+2)^{2r}`$ positive requirements, indexed by the exceptions, ordinary types and original score. The cutoff estimate in §3 of the bounded-tail lemma finds $`k\le C_0^{10r}`$ such that every unmet requirement after retaining the first $`k`$ excesses is at most $`R_k/(32C_0^2)`$, where $`R_k=\sum_{i\gt k}a_i'`$. Raise each retained entry and each initial exception to at least its label and reset the rest to their labels. Multiplying the initial exceptions by $`\exp(R_k/(32C_0^2))`$ then meets every remaining requirement. Sets of ordinary entries alone are covered by the bulk lemma. The good tests bound the cost of raising entries to their labels by a quarter of the discarded positive excess, and the multiplier costs at most another quarter. The remaining excess above labels therefore totals at most $`p\lt1`$. Sections 4–6 of that lemma absorb the extra label $`2`$ into the bounded tail except in the pure splitting case.

### Comparing tails uniformly

For a fixed branch, two tails first differing in degree $`i`$ of (8) have a score difference led by that coefficient difference times $`\binom N{r-i}`$. To make this uniform, put $`K=\lceil C_0^{52r}\rceil+1`$ and $`U=K+1`$. Pad each tail with $`K-k`$ ordinary entries. Its new polynomial is $`(1+X)^K G_y(X)`$. Padding preserves the first difference, which has magnitude at least one. The padded mass is below $`qU`$, so its degree-$`j`$ coefficient lies between zero and $`qU^j/j!`$.

Now $`t_0\ge10^8rU^r`$ and $`N\ge t/2-1`$. In (7) with $`N-K`$ ordinary entries, each successive binomial weight is at most $`\xi=r/(N-K-r+1)`$ times the last. Relative to one unit at degree $`i`$, the sum of all later differences in absolute value is at most $`6U^r\xi/(1-\xi)\lt1`$. Thus lexicographic comparison through degree $`r`$ is exact within a branch. Equality through that degree gives equal scores.

For different branches the baseline of $`N`$ copies of $`q`$ and remainder $`s`$ has normalized loss $`\beta+H_q+O_r(1/t)`$, where

```math
 H_q=\beta(q^{1/r}-1)+a_qp,\qquad
 \frac{\sup H_2-\beta(q^{1/r}-1)}{a_q}
       =\frac q2\left[1+r\left((2/q)^{1/r}-1\right)\right].
```

Here the supremum ranges over the phase of branch two. Its comparison with the minimum of $`H_q`$ gives the cutoff $`q\lt2(r/h)^r`$. The [uniform comparison lemma, §§3–4](zh/proofs/effective_compare.md) gives a margin exceeding $`1/2000`$ in normalized loss for the excluded phases of §4 before error terms. The bounded-tail error on the favorable side is at most $`13rU/t`$. Splitting improves the fourth baseline by between $`\sqrt{r/t}/512`$ and $`3\sqrt{r/t}`$ in normalized loss. This keeps the phase exclusions valid and beats all bounded tails of that even row. Near a crossing, the exact scores must still be compared.

### Which tails survive ties

The [pair reduction, §§2–5](zh/proofs/triple.md) first maximizes $`\Delta`$. The next coefficient $`R`$ requires retaining every possible tie for that pair optimum. The following branch results supply the upper bounds as well as the witnesses. Some use finite integer enumerations, with the tests given in the proofs.

| Branch | Maximization through degree three | Higher degrees on the retained phases |
|---|---|---|
| 1 | [branch one](zh/proofs/triple_one.md) | [§§2 and 4](zh/proofs/quartic_14.md) reduce the first interval to unit entries with excess and settle the remaining intervals |
| 2 | [branch two](zh/proofs/triple_two.md) | [zero pair gain](zh/proofs/high_order.md), [three](zh/proofs/all_two_even.md) or [six large entries](zh/proofs/all_two_six.md), [odd middle](zh/proofs/all_two_middle.md) and [odd final interval](zh/proofs/all_two_odd.md) |
| 3 | [branch three](zh/proofs/triple_three.md) | [all ties agree in every degree](zh/proofs/quartic_3.md) |
| 4, odd | [branch four](zh/proofs/triple_four.md) | [§3](zh/proofs/quartic_14.md) excludes further changes below the higher-order cutoff |
| 5 | [branch five](zh/proofs/triple_five.md) | [§§2–3](zh/proofs/quartic_56.md) give the four-entry replacement |
| 6 | [§6](zh/proofs/triple.md) | [§4](zh/proofs/quartic_56.md) keeps the six original tails |

The [combined triple table](zh/proofs/triple_exact.md) gives the entries of §5. The [fourth-order calculation for branch two](zh/proofs/quartic_2.md) also supplies the integer patterns used in the higher-degree proofs.

### Why one group of changed entries suffices

We give the common counting argument behind (11). In the first two lines, after the reductions just cited, the possible extra points come from ordinary sets $`I`$ satisfying

```math
               \sum_{i\in I}\log(1+e_i/q)\ge\log\rho,
               \qquad e_i\ge0,\quad \sum_i e_i\le p .
```

For two such sets let $`l`$ be their intersection size and $`v`$ the excess in the intersection. Averaging the two conditions and applying concavity on the intersection gives

```math
             \log\rho\le l\log(1+v/(ql))+(p-v)/(2q).
```

For $`l=0`$ the logarithmic term is zero and the bound is impossible since $`p\lt 2q\log\rho`$. Otherwise the right side increases with $`v\le p\lt1`$, so $`p\ge ql(\rho^{1/l}-1)`$. Hence $`l\ge j`$. This includes taking the same set twice and rules out any gain if no allowed index is affordable. For the last two lines the large entries can also vary. [The three-entry lemma, §4](zh/proofs/all_two_even.md) and [the six-entry lemma, §3.1](zh/proofs/all_two_six.md) give the same intersection conclusion on the ordinary indices after allowing this variation.

Let a family of $`d`$-sets on $`n`$ ordinary indices have pairwise intersections of size at least $`j`$. If all contain the same $`j`$ indices, the bound is $`\binom{n-j}{d-j}`$. Otherwise fix a member $`F`$. For each $`j`$-subset $`H`$ of $`F`$ choose a member missing some element of $`H`$. Every member containing $`H`$ must take at least one point of that chosen member outside $`H`$. Since every set contains some such $`H`$, for $`d\gt j`$ the total is at most

```math
 \binom dj d\binom{n-j-1}{d-j-1}\lt\binom{n-j}{d-j}
 \qquad(n\ge r+2^r r^2,\ d\le r).
```

When $`d=j`$ there is at most one member, and for $`d\lt j`$ none can qualify. Apply this separately to $`d=r,r-3,r-5`$ as appropriate. Equal increments on the same $`j`$ positions attain the bounds simultaneously, proving (11).

All listed fixed tails use $`k\le r+9`$ after the changed entries are included in the tail. Thus they fit the uniform comparison. When a branch lemma proves optimality only after sufficiently many ordinary entries have been appended, it still implies the required lexicographic bound. A better series would remain better after arbitrarily much common padding by (7)–(8), contradicting that lemma. The structural reduction, the within-branch comparisons and the final maximum now prove the eventual theorem.

## 8. Using the formulas

[orders.py](orders.py) accepts rational totals and uses [triple.py](triple.py) for the shared table. Fixed entries have rational twelfth powers, so floors of their scaled products can be checked by integer roots. The calculator also tries earlier affordable constructions to improve lower bounds at small totals. Its output can therefore differ from the literal $`A_r`$ outside the proved range.

An attained score equal to $`\lfloor\binom tr\rfloor`$ for $`t\ge r`$ certifies optimality by (1). The initial intervals, integer totals and explicit eventual bound supply other certificates. The scripts do not perform the general algebraic elimination in §2. For the onset of the literal rule and examples of its failure when order and total grow together, see [the uniform threshold](linear.md). For the distinction between branch thresholds and actual global jumps, see [gains and jumps](gaps.md).
