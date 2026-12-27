# The unique optimizers at $M=213$ and $M=381$

**The unique optimizer at $M=213$ has a single-radical representation, while the unique optimizer at $M=381$ requires two radicals.** In a single-radical representation every coordinate is a rational multiple of the square root of the same squarefree positive integer. Let $x$ be a nonnegative real vector of arbitrary finite dimension, with $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. In the table $g(M)$ is the minimum sum subject to $\Phi(x)\ge M$.

| Target $M$ | Minimum sum $g(M)$ | Unique optimizer up to permutation and zero padding |
|---|---|---|
| 213 | $\displaystyle\frac{224}{\sqrt{105}}\approx21.8601616340$ | $\displaystyle\frac{(15^7,21^4,35)}{\sqrt{105}}$ |
| 381 | $\displaystyle15\sqrt2+\frac{17}{\sqrt5}\approx28.8158345591$ | $\displaystyle((\sqrt2)^{15},(\sqrt5)^3,2/\sqrt5)$ |

Superscripts indicate multiplicities. Write $e(M)=\inf_{\Phi(x)=M}T(x)$. Both vectors in the table are exact optimizers, and each is the unique vector satisfying $T(x)=g(M)$ and $\Phi(x)\ge M$ for its target. Thus

```math
g(213)=e(213) \lt g(214),\qquad
g(381)=e(381) \lt g(382).
```

The proof has three steps. First merge pairs with product below 1. The interval calculations in Sections 4 and 5 confine the merged feasible vectors to regions (A) and (B), respectively. Sections 2 and 3 prove the lower bounds and equality conditions in these regions by hand. Section 6 excludes reverse splits, establishing uniqueness of the original vectors. Combined with the [plateau-by-plateau verification for 1 ≤ M ≤ 381](real-interval-proof-through-381.md), this shows that 381 is the first target whose optimizers necessarily involve mixed radicals.

---

## 1. An integer-product construction for $M=213$

Take

```math
a=\frac{15}{\sqrt{105}},\qquad
b=\frac{21}{\sqrt{105}},\qquad
c=\frac{35}{\sqrt{105}}.
```

The three coordinate values occur seven, four and one times, respectively. All three products between distinct groups are integers.

```math
a^2=\frac{15}7,\quad b^2=\frac{21}5,\quad
ab=3,\quad ac=5,\quad bc=7.
```

Thus the sum of floored pairwise products is

```math
2\binom72+4\binom42+3\cdot7\cdot4
+5\cdot7+7\cdot4
=42+24+84+35+28=213.
```

The sum of the entries is

```math
T_{213}=\frac{7\cdot15+4\cdot21+35}{\sqrt{105}}
=\frac{224}{\sqrt{105}}.
```

Comparing the squared sums of the two constructions gives

```math
\frac{7168}{15}
<
252+72\sqrt{10}.
```

Thus this vector has sum about $0.0415276052$ below the sum of six copies of $\sqrt5$ and six copies of $\sqrt2$ in the old table. This is why the [unified formula](../../01-minimum-sum/minimum-sum-formula.md) treats $M=213$ separately from the 52 families.

How can we find this construction? Prescribe three positive integer products $u,v,w$ across the groups and solve to obtain

```math
a=\sqrt{\frac{uv}{w}},\qquad
b=\sqrt{\frac{uw}{v}},\qquad
c=\sqrt{\frac{vw}{u}}.
```

This gives a triangle on which all three products are integers. Choosing $(u,v,w)=(3,5,7)$ recovers the example.

## 2. A direct proof in the remaining region for $M=213$

Sort the $n$ positive coordinates after merging in increasing order. The interval calculation in Sections 4 and 5 shows that if $T(x)\le T_{213}$ and $\Phi(x)\ge213$, the merged vector lies in the following region.

```math
n=12,\qquad
x_7^2<3,\quad x_{11}^2<5,\quad x_{12}^2<12.
\tag{A}
```

Partition the first seven entries, the middle four and the last into groups $A,B,C$. Condition (A) bounds the floors by edge type. For example, products between groups $A,C$ are strictly below $\sqrt{3\cdot12}=6$, so each pair contributes at most 5.

| Edge type | Edges | Upper bound on each floor | Total |
|---|---:|---:|---:|
| $AA$ | 21 | 2 | 42 |
| $BB$ | 6 | 4 | 24 |
| $AB$ | 28 | 3 | 84 |
| $AC$ | 7 | 5 | 35 |
| $BC$ | 4 | 7 | 28 |

The upper bounds sum to exactly 213, forcing equality on every edge. Write the three group sums as $X,Y,Z$. Summing products separately for each pair of groups gives

```math
XY\ge84,\qquad XZ\ge35,\qquad YZ\ge28.
```

Take

```math
X_0=\frac{105}{\sqrt{105}},\quad
Y_0=\frac{84}{\sqrt{105}},\quad
Z_0=\frac{35}{\sqrt{105}}.
```

These values satisfy the three product equalities above. Write

```math
p=X/X_0,\qquad q=Y/Y_0,\qquad r=Z/Z_0.
```

Then $pq,pr,qr\ge1$, so each of the three pair sums is at least 2. Distribute the objective coefficients $105,84,35$ among these sums, with first weight $(105+84-35)/2=77$ and the other two obtained similarly. Thus

```math
\begin{aligned}
\sqrt{105}(X+Y+Z)
&=105p+84q+35r\\[0pt]
&=77(p+q)+28(p+r)+7(q+r)\\[0pt]
&\ge224.
\end{aligned}
```

Equality requires $p=q=r=1$. Every crossing product must then attain its individual lower bound, since each group pair has total product equal to its total demand.

This gives the unique solution

```math
\boxed{\frac{(15^7,21^4,35)}{\sqrt{105}}}.
```

---

## 3. The global optimizer at $M=381$ and a counterexample to the single-radical conjecture

Take

```math
15\text{ copies of }\sqrt2,\qquad
3\text{ copies of }\sqrt5,\qquad
1\text{ copy of }\frac2{\sqrt5}.
```

The sum of floored pairwise products is

```math
2\binom{15}2+5\binom32
+15\cdot3\cdot3+15+3\cdot2
=381.
```

Write

```math
T_{381}=15\sqrt2+\frac{17}{\sqrt5}.
```

Again sort the coordinates in increasing order. The interval calculation in Sections 4 and 5 shows that if $T(x)\le T_{381}$ and $\Phi(x)\ge381$, the merged vector lies in the following region.

```math
\begin{gathered}
n=19,\qquad x_1^2<1,\quad x_{16}^2<3,\\[0pt]
x_{19}^2<6,\qquad x_{16}x_{19}<4.
\end{gathered}
\tag{B}
```

### A direct lower bound in this region

Denote the smallest entry by $z$, the next fifteen by $A$ and the final three by $B$.

| Edge type | Edges | Upper bound on each floor | Total |
|---|---:|---:|---:|
| $AA$ | 105 | 2 | 210 |
| $BB$ | 3 | 5 | 15 |
| $AB$ | 45 | 3 | 135 |
| $zA$ | 15 | 1 | 15 |
| $zB$ | 3 | 2 | 6 |

Each edge between the middle and largest groups has floor at most 3, using the final condition in (B). The bounds $x_{16}^2<3,x_{19}^2<6$ alone would give only 4. All edge bounds sum to exactly 381, forcing equality on each edge.

Any two entries in $A$ have product at least 2. Applying the arithmetic–geometric mean inequality to each pair gives

```math
\sum_{x\in A}x\ge15\sqrt2,
```

Equality requires all fifteen entries to equal $\sqrt2$.

Now consider the three entries in $B$ together with $z$. Let $t=\min B$.

If $t\le\sqrt5$, then every pair in $B$ has product at least 5 and $zt\ge2$, so

```math
\sum_{y\in B}y+z
\ge3\sqrt5+\frac2{\sqrt5}.
```

If $t\ge\sqrt5$, then

```math
\sum_{y\in B}y+z\ge3t+\frac2t
\ge3\sqrt5+\frac2{\sqrt5},
```

The last step follows from strict increase of $3t+2/t$ on this interval.

Equality in either case requires

```math
B=(\sqrt5,\sqrt5,\sqrt5),\qquad z=2/\sqrt5.
```

Thus the minimum sum within (B) is precisely

```math
\boxed{T_{381}=15\sqrt2+\frac{17}{\sqrt5}},
```

with equality only for the vector above.

### Why this disproves the single-radical conjecture

Direct calculation gives

```math
T_{381}^2
=\frac{2539}{5}+102\sqrt{10}\notin\mathbb Q.
```

The squared sum of a single-radical vector must be rational. Thus establishing $g(381)=T_{381}$ excludes all single-radical vectors satisfying $T(x)\le T_{381}$ and $\Phi(x)\ge381$. This implication is independent of uniqueness.

---

## 4. Computer-assisted proof covering arbitrary real coordinates

The two targets use the same interval algorithm. Group coordinates by their squares and use edges with fixed floors to compute unavoidable flooring losses. All remaining intervals fall into (A) or (B), respectively, with no need to enumerate upper triangular tables of integer demands.

### 4.1 Constraints on dimension and the sum of squares

Write $M$ for the target and $T$ for its candidate minimum sum $T_{213}$ or $T_{381}$.

First merge two entries of product below 1. This cannot decrease $\Phi(x)$. After repeated merging all pairwise products of positive entries are at least 1, hence $n\le T$.

If the sum is less than $T$, add the difference to an existing positive coordinate. The number of entries is unchanged and $\Phi(x)\ge M$ still holds. After sorting again, no coordinate decreases at any position. Regions (A) and (B) impose only upper bounds on coordinates and products, so if the enlarged vector lies in the corresponding region, so does the original. Thus only vectors with sum exactly $T$ need checking.

From

```math
M\le\frac{n-1}{2n}T^2
```

and

```math
\sum_i x_i^2+
2\sum_{i \lt j}\{x_ix_j\}
=T^2-2\Phi(x)
\le T^2-2M
```

we obtain the following parameters.

| $M$ | $T^2$ | $Q=T^2-2M$ | Values of $n$ to check |
|---|---|---|---|
| 213 | $7168/15$ | $778/15$ | 10–21 |
| 381 | $2539/5+102\sqrt{10}$ | $102\sqrt{10}-1271/5$ | 13–28 |

In particular,

```math
\sum_i\lfloor x_i^2\rfloor\le\lfloor Q\rfloor.
```

This reduces the initial search to a small integer partition problem. At most one entry can have square with integer part zero.

### 4.2 Representing arbitrary real numbers by intervals for their squares

Take

```math
D=256,\qquad S=10^5,\qquad H=S^2.
```

Use a triple $(a,b,m)$ to represent $m$ coordinates satisfying

```math
\frac aD\le x^2<\frac bD.
```

The initial intervals are

```math
(kD,(k+1)D,m).
```

Subsequently bisect one interval at a time and enumerate all $m+1$ ways to distribute its $m$ entries between the two subintervals.

We partition intervals containing real numbers. **The coordinates themselves need not lie on any lattice.**

Define an integer lower bound and a strict upper bound

```math
L_a=\left\lfloor S\sqrt{a/D}\right\rfloor,\qquad
U_b=\left\lfloor S\sqrt{b/D}\right\rfloor+1.
```

Then $L_a\le Sx<U_b$.

The exact integer constants used in the program are as follows.

| $M$ | $B=\lfloor ST\rfloor$ | $J=\lfloor H Q\rfloor$ |
|---|---:|---:|
| 213 | 2,186,016 | 518,666,666,666 |
| 381 | 2,881,583 | 683,523,213,371 |

All these constants can be checked with integer square roots. At $M=381$ we can express $J$ as

```math
J=\operatorname{isqrt}\bigl(10(102H)^2\bigr)-1271H/5.
```

Then $B=\operatorname{isqrt}(2MH+J)$ gives $\lfloor ST\rfloor$.

### 4.3 Upper bounds on crossing floors and edges with fixed floors

Consider two interval groups $(a,b,m)$ and $(c,d,r)$.

Since the squared product is strictly less than $bd/D^2$, an upper bound for the floor on any crossing edge is

```math
k=\left\lfloor\frac{\sqrt{bd-1}}D\right\rfloor.
```

Subtracting one handles the case where the open endpoint coincides with an integer.

If

```math
ac\ge k^2D^2,
```

then every crossing edge throughout the rectangle has floor $k$.

Each interval stays within one initial square interval, so every within-group floor is also fixed at $\lfloor a/D\rfloor$.

Prune if the sum of all upper bounds on floors is below $M$. A zero upper bound on any nonempty crossing edge class also contradicts the conditions after merging.

### 4.4 A lower bound on the loss from flooring

Suppose there are several interval groups, with group $i$ containing $m_i$ entries and all internal edge floors equal to $k_i$.

Write

```math
y_i=\sum_{x\in G_i}Sx,\qquad
l_i=m_iL_{a_i},\qquad
z_i=y_i-l_i.
```

Clearly,

```math
0\le z_i\le h_i=m_i(U_{b_i}-L_{a_i}).
```

Let $E$ be the set of group pairs with fixed crossing floors, denoted by $k_{ij}$.

Retaining the losses on all internal edges and fixed crossing edges, and dropping the nonnegative losses on other edges, gives

```math
\begin{aligned}
HQ\ \ge {}&
\sum_i\left(y_i^2-Hm_i(m_i-1)k_i\right)\\[0pt]
&+2\sum_{ij\in E}
\left(y_i y_j-Hm_i m_jk_{ij}\right).
\end{aligned}
\tag{1}
```

Indeed, $y_i^2$ includes the sum of squares in the group and twice the sum of internal products. After subtracting $Hm_i(m_i-1)k_i$, each internal pair contributes just twice its flooring loss. For fixed crossing edges, similarly subtract the known integer parts from $y_i y_j$. All internal and crossing losses in this section have been multiplied by $H$.

Substitute $y_i=l_i+z_i$ and drop the nonnegative quadratic remainder to obtain

```math
HQ\ge C+2\sum_i w_i z_i,
\tag{2}
```

where

```math
\begin{aligned}
C={}&\sum_i(l_i^2-Hm_i(m_i-1)k_i)\\[0pt]
&+2\sum_{ij\in E}(l_il_j-Hm_im_jk_{ij}),\\[0pt]
w_i={}&l_i+\sum_{j:ij\in E}l_j.
\end{aligned}
```

Also, since we need only consider vectors of sum $T$,

```math
\sum_i z_i=ST-\sum_i l_i
\ge B-\sum_i l_i.
```

Thus in increasing order of $w_i$, subject to the capacities $h_i$, it suffices to allocate the total

```math
B-\sum_i l_i.
```

This gives a lower bound on the linear part of the right side, since transferring an amount from a larger weight to a smaller one with spare capacity cannot increase it. All amounts allocated by this rule are integers, so the computed lower bound is integral. If it exceeds $J=\lfloor HQ\rfloor$ it must exceed $HQ$, excluding the entire interval branch.

This bound requires only integer addition, subtraction, multiplication, division and comparison. Even when rounding a square root down slightly weakens an estimate for an interval, the relaxation is always in the safe direction.

### 4.5 Ensuring complete interval coverage

The program processes each node as follows.

1. Check whether the allowed range of coordinate sums includes $T$.
2. If the node lies in region (A) or (B), apply the corresponding lemma proved by hand.
3. Compute the sum of all upper bounds on the edge floors.
4. Compute the lower bound in (2).
5. If the node remains, choose the widest square interval among endpoints of edges whose floors are not fixed, bisect and recurse.
6. If all relevant intervals are already of width 1 and the node remains unresolved, raise an `unresolved` exception.

This last rule prevents the search from terminating on the unproved assumption that the subdivision is sufficiently fine.

Neither target triggered this exception in the actual run.

---

## 5. Computational results and reproduction

With the parameters $D=256,S=10^5$ above, the measured counts were as follows.

| Target | Initial interval combinations | Nodes visited | Nodes transferred to hand verification | Unresolved nodes |
|---|---:|---:|---:|---:|
| 213 | 751,808 | 11,749,544 | 713 | 0 |
| 381 | 11,412,492 | 110,950,767 | 200 | 0 |

The number of nodes sent for hand verification is not a count of distinct solutions. The feasible equality vector in each region has already been proved unique by hand.

The complete programs are [ScoreBoxes.cs](../../../lab/native/ScoreBoxes.cs) and [verify_unrestricted.py](../../../lab/math_ai/theory/verify_unrestricted.py). Paste the following line in PowerShell 7 at the project root. Each target should have one solution, with 713 and 200 intervals, respectively, transferred to hand verification. On failure, retain the target and the first error message.

~~~powershell
python -B lab/math_ai/theory/verify_unrestricted.py 213 381 --vectors
~~~

## 6. Recovering all solutions before merging

The argument above determines the minimum sum. Uniqueness also requires checking which vectors could have existed before merging.

For each target the unique merged vector satisfies $\Phi(x)=M$. Thus any last merge must have preserved the objective. Split the merged entry $x$ into $\theta x,(1-\theta)x$ with $0<\theta<1$.

If some neighbor $y$ satisfies $xy=k$ for a positive integer product, a lossless split requires

```math
\theta k\in\mathbb Z.
```

Otherwise this edge loses at least 1. The original entries merged had product below 1, so the new pair contributes zero, and the total contribution of all remaining edges cannot increase.

### $M=213$

For each positive value one can find two other coordinates whose products with it are coprime positive integers.

| Entry to split | Two integral products |
|---|---|
| $15/\sqrt{105}$ | 3, 5 |
| $21/\sqrt{105}$ | 3, 7 |
| $35/\sqrt{105}$ | 5, 7 |

In every case these conditions force $\theta$ to be integral, a contradiction.

### $M=381$

- For a split of $\sqrt5$, its products with another $\sqrt5$ and with $2/\sqrt5$ are 5 and 2, respectively. Coprimality again rules this out.
- For a split of $\sqrt2$, preserving the contribution of another edge with product 2 requires equal halves. But the total contribution with a single $\sqrt5$ falls from 3 to $1+1=2$.
- For a split of $2/\sqrt5$, preserving a total contribution of 2 with $\sqrt5$ requires equal halves. But the total contribution with one $\sqrt2$ falls from 1 to 0.

Neither vector therefore admits even the first split preserving the sum of floored pairwise products.

We may also exclude strict inequality directly. Suppose a vector satisfies $\Phi(x)\ge M$ and $T(x)<T$. Merge, then increase one coordinate to reach sum $T$. The result must be the unique equality vector proved above. Each of its positive coordinates has a positive integer product with another coordinate. Decreasing that coordinate alone would take $\Phi$ strictly below $M$, contradicting feasibility before the increase.

[Plateau-by-plateau verification for 1 ≤ M ≤ 381](real-interval-proof-through-381.md) · [The other five critical values](five-critical-values.md) · [Positive coordinate values of optimizers](../../04-structure/positive-coordinate-values.md) · [Look up M = 381](../../../reader.html#score/381)
