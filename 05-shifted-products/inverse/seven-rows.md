# Seven possible main values for a fixed target

For positive shifts the [all-target formula](all-targets.md) now
classifies **all** minimizers. The [path proof](sharp/all-paths.md)
extends the descending-label rule to $`M>66`$, with one exceptional
path at 213. This note also treats zero shift and constructs every
ordinary path infinitely often.

For a positive integer $M$ let $S_c(M)$ be the least sum of any finite nonnegative vector scoring **at least** $M$ in $`\sum_{i<j}\lfloor x_i x_j+c\rfloor`$. Put

```math
C(k)=k(k-1)/2,\qquad M=C(k)+j,\quad 1\le j\le k,\qquad
a_i=(i-c)/(1-c),\quad Q_d=\sqrt{a_d}.
```

We compare normalized sums $T=S_c(M)/\sqrt{1-c}$. The main value of row $d$ is $Q_d$ in normalized units and $\sqrt{d-c}$ in the original units.

**Theorem 1.** For $k\ge10^{12}$, simultaneously for $`0\le c<1`$, at most seven explicit curves give the minimum. The winning labels on successive open intervals of $c$ form a strictly decreasing subsequence of

```math
7,\ 6,\ 5,\ 4,\ 3,\ 2,\ 1
```

ending in $1$. Labels present only at an isolated tie are omitted. This is a statement about the indicated formula for the minimum. It does not assert that every minimizing vector belongs to this list, or that the small exceptional part of a winning row remains unchanged.

**All 64 such subsequences occur infinitely often.** The 32 containing $4$ occur only among the targets $C(k)+1$ and $C(k)+2$. Each has positive relative density already on the second of these sequences. Thus the seventh row, invisible in the density-one result for [the other six curves](plusone/inverse-switches.md), can be essential. For example the full sequence has relative density approximately $1.24978061\cdot10^{-11}$ among $C(k)+2$.

An [explicit example](seven-example.md) and an [exact-arithmetic query](inverse.py) accompany the proof. The separate [integer case](maxgain/all-integer.md), [nonintegral case](maxgain/all-nonintegral.md) and [stable equality cases](tailopt/exact-targets.md) recover all minimizers, including ties discarded by this value formula.

## 1. Constructing the curves

Work first on $0\le ck\le4$. Each row supplies one vector, chosen by integer comparisons independent of $c$ in this range for large enough $k$. At $c=0$ a tied choice suffices.

**Row 1.** Use the [stable inverse](stable-formula.md). The normalized cost is $k+\min(1,h_j)$ for $j=1,2$ and $k+1$ otherwise. This candidate is available whether or not the stable formula gives the actual maximum at earlier budgets. In this small-shift range the two applicable offsets for large $k$ are $`T=2Q_5+a_3/Q_5-5`$ and $V=4Q_5-8$ in the notation of that proof.

**Row 4.** Omit this row for $`j>2`$. Otherwise let $`h=a_3/Q_4`$. Use

```math
T_4(c)=nQ_4+ah+j/h,\qquad
a=\begin{cases}j+1&k\text{ odd},\\j+3&k\text{ even},\end{cases}
\qquad n=\frac{2k+1-3a-j}{4}.
```

Thus there are $n$ main entries, $a$ entries $h$ and $j$ entries $1/h$. This is the row at $2$ in the [integer case](maxgain/integer-catalogue.md). Its intercept at $c=0$ is $k+1/2+j/6$.

**Rows $d=2,3,5,6,7$.** Write

```math
H_d(p)=\frac{p(p-d)+r(d-r)}{2d},\quad r=p\bmod d,\qquad
p_d=\min\{p\ge0:H_d(p)\ge M\},
```

where $p$ is an integer. Check only the two indices $p_d-1$ and $p_d$, in this order. At each index use the following rule.

1. For each word $I$ in the [integer table](stability/uniform-catalogue.md), including the empty word, put
   $`\displaystyle b=\sum_{i\in I}i,\quad A_I=d|I|-b,\quad J_I=b(d-b)+2d\sum_{s<t}\left\lfloor i_s i_t/d\right\rfloor .`$
   Take the **largest** integer $\ell$ with
   $`\displaystyle 0\le\ell\le p-b,\qquad \ell\equiv p-b\pmod d,\qquad p(p-d)+J_I+\ell(d-2b-\ell)\ge2dM.`$
   This requires one quadratic root and rounding in an arithmetic progression. Skip an empty feasible set. If any word works, choose one maximizing $W=A_I+(d-1)\ell$ and stop. Use $(p-b-\ell)/d$ copies of $Q_d$, $\ell$ copies of $1/Q_d$ and one $`a_i/Q_d`$ per letter. The normalized cost is
   $`\displaystyle T_d(c)=\frac{Q_d}{d}\left(p-\frac{cW}{d-c}\right).`$
2. Otherwise consider the fixed tails in the table below at residue $p\bmod d$. Use the first with bonus at least $M-H_d(p)$, if any, and stop. Here $Y$ denotes the chosen tail, $`b_Y=\sum_{y\in Y}f_c(Q_d y)`$ and $f_c(v)=\lfloor(1-c)v+c\rfloor$. Its cost is
   $`\displaystyle T_d(c)=\frac{p-b_Y}{d}Q_d+\sum_{y\in Y}y .`$
3. If neither test succeeds move to the next index. At $p_d$ the empty word always works with $\ell=p_d\bmod d$.

### Fixed tails ordered by increasing cost at each residue

Let $`h=a_{d-1}/Q_d`$ within row $d$. Bracketed exponents indicate repetition. Use

```math
\begin{aligned}
A_s&=(Q_5^{[s]},(a_2/Q_5)^{[\mathbf 1_{s\le4}]}),\\
B_s&=(1/h,h^{[s]}),\qquad D_s=((1/h)^{[2]},h^{[s]}),\\
E_{s,t}&=(Q_2^{[s]},(a_2/Q_5)^{[t]}),\\
G&=(\sqrt{a_2/a_3},\sqrt{a_3/a_2},\sqrt{a_3/a_2},\sqrt{a_2a_3}).
\end{aligned}
```

A number after a tail is its bonus over $H_d(p)$. A missing residue has no positive-offset tail. The four $d=4$ tails were handled above.

| $d$ | Residue $r$ | Tail and bonus |
|---:|:---|:---|
| 2 | 0 | $`A_3\ (+1),\ A_6\ (+3)`$ |
| 2 | 1 | $`A_5\ (+1),\ A_4\ (+2)`$ |
| 3 | 0 | $`B_4\ (+1),\ G\ (+2)`$ |
| 3 | 1, 2 | $`B_{4-r}\ (+1)`$ |
| 5 | 0 | $`D_7\ (+2)`$ |
| 5 | 1 | $`B_5\ (+1),\ E_{3,1}\ (+2)`$ |
| 5 | 2 | $`B_4\ (+1),\ D_5\ (+2),\ E_{4,0}\ (+3)`$ |
| 5 | 3 | $`B_3\ (+1),\ D_4\ (+2)`$ |
| 5 | 4 | $`B_2\ (+1),\ E_{3,0}\ (+2),\ E_{4,1}\ (+3)`$ |
| 6 | $1\le r\le5$ | $`D_{8-r}\ (+2)`$ |

The integer table at a fixed $p$ can itself give a bonus. Its largest bonus is $0$ for $d=2,3$, $\mathbf1_{r=0}$ for $d=5$, and $1+\mathbf1_{r=0}$ for $d=6,7$ when $p$ is large. These are the $X\ge p$ cases of the [integer calculation](cert/integer-menu.md).

## 2. Proof that one curve per label suffices

The normalized minimum lies in $`(k,k+1]`$. For the lower bound, sample two positive coordinates without replacement, proportionally to the remaining mass each time. At total mass $S$, a pair with product at least one has selection probability

```math
\frac{y_i y_j}{S}\left(\frac{1}{S-y_i}+\frac{1}{S-y_j}\right)
\ge\frac{2y_i y_j}{S(S-1)}
```

by $`y_i+y_j\ge2`$. The score of a pair is at most its product. Summing gives $2M\le S(S-1)$, and $k+1$ ones give the upper bound. A minimum exists by the finite-demand argument of the [stable theorem](stable-formula.md).

At the minimum the [uniform catalogue](stability/uniform-catalogue.md) with its [explicit cutoff](maxgain/first-anchor.md) and [nonintegral reduction](maxgain/mixed-rescaling.md) supplies a feasible maximizing construction, which may score **more** than $M$. If the minimum is $k+1$, the ones already suffice. Conversely every feasible construction reaching the target gives an upper bound on the minimum. Thus it suffices to eliminate expensive choices within that catalogue. For the row with main value $Q_d$, measure cost in units of $Q_d/d$.

* An integer word has score given by the quadratic test above and cost $p-cW/(d-c)$. These are exact for $ck\le4$ and $k$ large. At fixed $p,I$ the cost decreases as $\ell$ increases. The cheapest qualifying word wins over every fixed tail at the same index.
* A fixed tail has score $H_d(p)$ plus the displayed bonus. Its cost is $p+\epsilon_Y+O(c)$ where $`\epsilon_Y=\sqrt d\sum Y(0)-b_Y`$ is strictly between zero and one. The table follows by counting the internal pairs and the scores to the main entries. Within each row and residue the offsets are strictly ordered as printed. For example $`A_3,A_6`$ have offsets $17\sqrt{10}/5-10$ and $6\sqrt{10}-18$, respectively, and $`B_s,D_s`$ have offsets $1/(d-1),2/(d-1)$.
* A competitive word with cost at most that of the empty word at $p_d$ has $p\le p_d+O(1)$, since $W=O(p)$ and $c=O(1/k)$. Its score condition then gives $\ell=O(\sqrt k)$ because $`H_d(p_d)-M=O(k)`$. Consequently $cW=O(k^{-1/2})$. This is too small to overcome the fixed positive gap between the cost of an earlier feasible index and that of the next one. All bonuses are bounded and $`H_d(p+1)-H_d(p)=\lfloor p/d\rfloor`$. No index at or below $p_d-2$ suffices. This proves the selection rule.
* For $d=4$ the only possible index at a cost below $k+1$ is $2k+1$, since smaller indices miss by order $k$ and larger ones cost too much. Here $H_4(2k+1)=C(k)$. The fixed tails in that residue yield precisely the two choices above, with the earlier, cheaper one used for $j=1$.

This proves the formula at positive shifts with $ck\le4$. At $c=0$ use the inequalities $`S_0(M)\le S_c(M)/\sqrt{1-c}\le S_0(M)/\sqrt{1-c}`$ and continuity of the displayed curves. For $ck\ge4$ row 1 suffices by the [effective stability bound](maxgain/explicit-stability.md). Only row 1 need be evaluated there.

Here are ample numerical margins for these comparisons. For $k\ge10^{12}$, expansion of $H_d$ gives $`|p_d-\sqrt d\,k|<10`$. Any integer word competitive with the empty choice has $p(1-c)\le p_d$, since $W\le(d-1)p$. Thus $p\le p_d+20$ and $`H_d(p)-M<40k`$. The printed words have at most eight digits and $b\le48$. The quadratic test then gives $`\ell<30\sqrt k`$, so $`cW/(d-c)<1000/\sqrt k`$. Even an unconstrained bonus above $H_d(p)$ is below 1000 by the same quadratic. The difference between consecutive indices near $p_d$ exceeds $k/4$ in score. Fixed offsets are in $`[1/4,0.974]`$, and distinct ones in the same cell differ by more than $0.001$. For each tail the derivative of its offset $`d\sum Y/Q_d-b_Y`$ in $c$ has absolute value below $10^5$ on $`[0,4/k]`$. This follows by the product rule from $`1\le a_i<8`$, $`0\le a_i'<7`$ and the displayed lists of at most nine entries. The rounding of their edge scores is justified in [the rescaling proof, Section 7](maxgain/mixed-rescaling.md). These bounds suffice even if the target lies one unit from a change of index.

### Why no main value returns

Let $\lambda=kc$, $\alpha_d=(d-1)/(2d)$ and $`A_d=T_d(0)-k`$. For $0\le\lambda\le4$,

```math
T_d(\lambda/k)=k+A_d+\alpha_d\lambda+O(k^{-1/2})
```

uniformly in value and first derivative with respect to $\lambda$. Indeed $`p_d=\sqrt d\,k+O(1)`$, $W=O(\sqrt k)$, and the finitely many fixed tails are analytic in $c$ near zero. The row 1 offset has derivative $O(1/k)$ in this range. The derivatives are strictly ordered for large $k$. Furthermore $A_d\ge(\sqrt d-1)/2-O(1/k)$ for $`d>1`$, by expanding $H_d(p)+O(1)\ge M$. Thus every other curve exceeds $k+1$ at $\lambda=4$. A higher label can cross a lower one from below only once. This proves strict descent and at most six changes of main label. The later changes of the tail **within** row 1 are given in the stable theorem.

For explicit margins in this last step, write each row with $`d>1`$ as $Q_d(p+e(c))/d$, where $`|p-\sqrt d\,k|<12`$, $`|e|\le2`$ and $`|e'|\le10^5+1000\sqrt k`$ by the bounds above. On this short interval $`|Q_d'|,|Q_d''|<100`$ and $Q'_d(0)=(d-1)/(2\sqrt d)$. The slope with respect to $\lambda$ differs from $\alpha_d$ by at most
```math
\frac{400}{k\sqrt d}+\frac{1400}{dk}
+\frac{Q_d}{d}\left(\frac{10^5}{k}+\frac{1000}{\sqrt k}\right)\lt 0.0011 .
```
Here the first term estimates the change of $Q'_d$, the second the bounded difference $`p+e-\sqrt d\,k`$ and the last the derivative of $e$. Row 1 obeys the same bound directly. Adjacent limiting slopes differ by at least $1/84$. In particular the conclusion applies with the explicit cutoff in Theorem 1.

## 3. The 32 paths through the missing row

The [six-row theorem](plusone/inverse-switches.md) already gives each of the 32 paths avoiding $4$ on a positive proportion of all integer targets. Now fix $M=C(k)+2$. As $k$ ranges over the positive integers, the limiting intercepts are

```math
A_1=4\sqrt5-8,\qquad A_4=5/6,\qquad
A_d=\frac{\sqrt d-1}{2}+\frac{U_d}{\sqrt d}\quad(d=2,3,5,6,7),
```

where the five $U_d$ are independent uniform variables on $`[0,1]`$. Indeed put $b_d=(\sqrt d-1)/2$. Away from a vanishing neighborhood of integer crossings, $`p_d=\lceil\sqrt d(k+b_d)\rceil`$, the index $p_d-1$ misses by more than the bounded bonuses, and $`A_d=p_d/\sqrt d-k`$. The phases of $\sqrt d(k+b_d)$ are jointly uniform modulo one since $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are rationally independent. For example each nonconstant Fourier mode averages to zero by the finite geometric series. The excluded neighborhoods have density tending to zero. Ties at zero and coincident switch times have probability zero, so the limiting path probabilities equal those of these lines.

To prescribe any path containing $4$, use the line of slope $\alpha_4$ through $5/6$ at zero. Set the crossings between the selected labels above and including $4$ in increasing order at times in $(0,0.03)$. These determine their intercepts backwards. They all lie between $`5/6-0.03(\alpha_7-\alpha_4)`$ and $5/6$, strictly inside the required supports. Similarly set crossings from $4$ through the selected labels in $`\{3,2\}`$ in increasing order in $(0.20,0.25)$. This determines their intercepts forward, inside their supports. The final crossing with $1$ is then after $0.25$, since $`5/6+\alpha_4/4<A_1`$. If no lower label other than $1$ is selected, the crossing is at $`(A_1-A_4)/\alpha_4`$.

Unused larger labels can start above $5/6$ and stay above the line of row 4. Unused labels $2,3$ can start at $0.90$. Until row 4 reaches row 1 they stay above row 4, and afterwards they stay above row 1. The chosen lines therefore have exactly the requested lower envelope. All inequalities are strict on an open set of intercepts, proving positive relative density. Together with the restriction on row 4 this proves the assertion about all 64 paths.

## 4. How rare is the full sequence?

The following probability refers to $M=C(k)+2$, sampled by integer $k$. Put

```math
B=A_1-A_4,\quad D=A_4-(\sqrt7-1)/2,\quad
\theta=D/B,\qquad q_i=(\alpha_i-\alpha_4)/\alpha_4\quad(i=5,6,7).
```

Thus $`(q_5,q_6,q_7)=(1/15,1/9,1/7)`$ and $`q_5<\theta<q_6`$. Write $t_i$ for the crossing from $i$ to $i-1$. The full path requires

```math
0\lt t_7\lt t_6\lt t_5\lt t_4\lt t_3\lt t_2.
```

Use gaps $`x_7=t_7`$, $`x_i=t_i-t_{i+1}`$ for $i=3,4,5,6$. The constraint $`t_3<t_2`$ is
$`\alpha_4(x_7+x_6+x_5+x_4)+\alpha_3 x_3<B`$.
The lower endpoint of the support of $A_7$ requires
$`\sum_{i=5}^7(\alpha_i-\alpha_4)x_i<D`$.
These two constraints and positivity suffice. The other upper-row intercepts lie between $A_7$ and $A_4$. Also $`t_3<B/\alpha_3`$, so $`A_2,A_3`$ lie between $5/6$ and $`5/6+(\alpha_4-\alpha_2)B/\alpha_3<0.88`$, inside both supports.

The Jacobian from these gaps to the five free intercepts is $`\prod_{i=3}^7(\alpha_i-\alpha_{i-1})`$, and their joint density is $\sqrt{1260}$. Set $`z_i=\alpha_4 x_i/B`$ for $i\ge4$ and $`z_3=\alpha_3 x_3/B`$. This gives the unit five-simplex cut by $`\sum_{i=5}^7 q_i z_i<\theta`$. Define

```math
G(q)=\frac{(q-\theta)^5}{q^3(q-q_5)}.
```

The full probability is

```math
\boxed{\displaystyle
\frac{\sqrt{1260}\,B^5\prod_{i=3}^7(\alpha_i-\alpha_{i-1})}
     {120\,\alpha_3\alpha_4^4}
\left(1-\frac{G(q_7)-G(q_6)}{q_7-q_6}\right)
=1.249780611112\ldots\times10^{-11}.}
```

For the volume calculation, fix $v=z_5$ and $`w=z_6+z_7`$. The excluded length in $z_7$ is the difference of $`(q_i w+q_5v-\theta)_+`$ for $i=7,6$, divided by $`q_7-q_6`$. The remaining two coordinates have area $(1-v-w)^2/2$. Integrating the product over $v,w\ge0$, $v+w\le1$ gives the excluded volume $`(G(q_7)-G(q_6))/(120(q_7-q_6))`$, as claimed.
