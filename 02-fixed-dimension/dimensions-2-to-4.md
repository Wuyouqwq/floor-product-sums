# Minimum sums and optimizers in dimensions two to four

Let $x$ be a nonnegative vector with at most $n$ entries. Write $T=T(x)=\sum_i x_i$ and $\Phi=\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. For a nonnegative integer target $M$ let $g_n(M)$ denote the minimum sum subject to $\Phi\ge M$. Pad to $n$ entries with zeros if necessary and ignore permutations. A vector satisfying the inequality and $T=g_n(M)$ is an optimizer. If also $\Phi=M$, we call $x$ an exact optimizer.

**Every target has an exact optimizer in dimensions two to four.** In dimensions two and three the minimum sum increases strictly with $M$. In dimension four adjacent equalities occur only between $6a-1$ and $6a$ for positive integers $a$. For instance, $(2,1,1,0)$ and $(1,1,1,1)$ have sums of floored pairwise products 5 and 6, respectively, and both have sum 4. For target 5 the former is an exact optimizer. The latter is also an optimizer, but its objective exceeds the target.

The formulas below are arranged by dimension. The three-dimensional table also gives all optimizers. The last two sections prove two additional results in dimension four. Even among targets with $g_4(M)<g_4(M+1)$, the number of exact optimizers is unbounded. For every positive integer target, every optimizer has two equal positive entries, including optimizers whose objective exceeds the target.

## A product bound in dimension two

The condition $xy\ge M$ forces $x+y\ge2\sqrt M$. Taking both entries equal to $\sqrt M$ gives $g_2(M)=2\sqrt M$.

## Minimum sums and all optimizers in dimension three

Write $M=3q+r$ with $0\le r<3$. The last column is understood up to permutation.

| Target $M$ | Minimum sum $g_3(M)$ | Exact optimizers |
|---|---|---|
| $3q$ | $3\sqrt q$ | Three copies of $\sqrt q$ |
| $3q+1$ | $(3q+2)/\sqrt{q+1}$ | $(q,q+1,q+1)/\sqrt{q+1}$ |
| $3q+2$, $q\ge1$ | $(3q+1)/\sqrt q$ | $(q,q,q+1)/\sqrt q$ |
| $2$ | $2\sqrt2$ | $(0,\sqrt2,\sqrt2)$ or $(1,1,2)/\sqrt2$ |

**Proof of the lower bound.** Let $M>0$. For any feasible vector, subtract suitable nonnegative integers from the three edge weights $\lfloor x_ix_j\rfloor$ so that they remain nonnegative and sum to $M$. Call the resulting integers demands. Choose any edge of demand $a$ and let $u$ be the sum of the coordinates at its ends. Their product is at least $a$, hence $u\ge2\sqrt a$. The other two demands sum to $M-a$, so the third entry is at least $(M-a)/u$. A lower bound on the sum is

```math
H_M(a)=\min_{u\ge2\sqrt a,\ u>0}\left(u+\frac{M-a}{u}\right)
=\begin{cases}
2\sqrt{M-a}, & a\le M/5,\\[2pt]
(M+3a)/(2\sqrt a), & a\ge M/5.
\end{cases}
```

The second branch has derivative $(3a-M)/(4a^{3/2})$, so $H_M$ decreases to the left of $M/3$ and increases to its right.

- For $M=3q$, any edge gives a lower bound of at least $H_M(q)$.
- For $M=3q+1$, choose an edge of largest demand. Then $a\ge q+1$ and the lower bound is at least $H_M(q+1)$.
- For $M=3q+2$, choose an edge of smallest demand. Then $a\le q$ and the lower bound is at least $H_M(q)$. For $M=2$ use the first branch.

Substitution gives the values in the table. Pairwise calculation verifies $\Phi=M$ for every listed vector. The squared sums in the first three rows are $3M$, $3M+1/(q+1)$ and $3M+1/q$, respectively, and for $M=2$ the squared sum is $3M+2$. Thus $g_3(M)^2<3(M+1)\le g_3(M+1)^2$, so $g_3$ is strictly increasing and every optimizer is exact.

If $M>0$ and $M\ne2$, equality holds for the selected edge in the second branch of $H_M(a)$. Hence $u=2\sqrt a$, both endpoints equal $\sqrt a$ and the third entry is determined. For $M=2$ the third entry and the sum of the first two both equal $\sqrt2$. The two products involving the third entry sum to 2. Both must be integers, so the only possibilities are $0+2$ and $1+1$. This gives exactly the two exact optimizers in the table.

## Six formulas in dimension four

Split the four indices into two pairs and count only the four edges across the cut. There are three such partitions and each edge is counted twice. Since each cut weight is an integer, we first constrain the three weights by the residue of $M$ modulo 6, then determine the minimum sum. Residues 1 and 4 also require comparing two candidate formulas.

Write $M=6q+r$ with $q\ge0$ and $0\le r\le5$, and let $\ell =\lfloor\sqrt q\rfloor$. Then

| $r$ | $g_4(6q+r)$ |
|---:|---|
| 0 | $4\sqrt q$ |
| 1 | $T_1(q)$ |
| 2 | $2\sqrt{4q+2}$ |
| 3 | $(4q+3)/\sqrt{q+1}$ |
| 4 | $T_4(q)$ |
| 5 | $4\sqrt{q+1}$ |

where

```math
T_1(q)=
\begin{cases}
2(2q+\ell+1)/\sqrt{q+\ell+1},&q\le \ell(\ell+1),\\[0pt]
2\bigl(\sqrt{q-\ell }+\sqrt{q+\ell+1}\bigr),&q>\ell(\ell+1).
\end{cases}
```

Set $Q=q+1$. For $q<\ell(\ell+1)$ take $k=\ell$, and otherwise take $k=\ell+1$. Then

```math
T_4(q)=
\begin{cases}
\dfrac{4Q^2+2Qk-k^2}{Q\sqrt{Q+k}},& k^2 \lt Q,\\[4pt]
\dfrac{4Q+2k-1}{\sqrt{Q+k}},& k^2\ge Q.
\end{cases}
```

For example, the minimum sums for $M=0,\ldots,6$ are $0,2,2\sqrt2,3,5/\sqrt2,4,4$, respectively. The targets with $g_4(M)=g_4(M+1)$ are precisely those satisfying $M\equiv5\pmod6$. Every target has an exact optimizer.

**Example.** For $M=10$ we have $q=1,r=4,\ell =1$, hence $Q=2,k=1$, so we use the branch $k^2<Q$. The formula gives $g_4(10)=19/(2\sqrt3)$. Taking $x=(\sqrt3,\sqrt3,2/\sqrt3,\sqrt3/2)$ yields $\Phi(x)=3+2+2+1+1+1=10$. This proves only the corresponding upper bound. We first use the three cuts to prove the lower bounds for residues 0, 2, 3 and 5, then treat 1 and 4. For residue 4 this example can be substituted into the one-variable comparison after symmetrization.

### Constraints on six edges from three balanced cuts

Write $w_{ij}=\lfloor x_i x_j\rfloor$, $W=\sum w_{ij}$ and $T=\sum x_i$. The four vertices admit three unordered partitions into pairs. Call each partition a cut. If the coordinate sums on its two sides are $A,B$ and the four crossing edges have total weight $C$, then

```math
C\le AB\le T^2/4,\qquad C_1+C_2+C_3=2W.
```

The latter identity holds because each edge crosses exactly two cuts. Thus $g_4(M)^2\ge4\lceil2M/3\rceil$. For a given cut the two internal edges, one on each side, have total weight $W-C$. If $A\ge a\ge\sqrt C>0$ and $AB\ge C$, then $A+B\ge a+C/a$ because $u+C/u$ is nondecreasing for $u\ge\sqrt C$. When $C=0$ we use $A+B\ge A$ directly.

### Residues 0, 2, 3 and 5

**Residues 0 and 5.** Four copies of $\sqrt a$ give $\Phi=6a$ and $T=4\sqrt a$. For both $6a$ and $6a-1$ the cut bound gives $T^2\ge16a$. For $a\ge1$ and any integer $1\le h\le\lfloor\sqrt a\rfloor$, the vector $(a-h,a,a,a+h)/\sqrt a$ has the same sum. The product of the first and last entries is $a-h^2/a$, whose floor is $a-1$. The integer shifts on the other five edges cancel, so $\Phi=6a-1$. When $a=0$ the target is zero and we take the zero vector.

**Residue 2.** Let $D=4q+2$. Consider the vector

```math
x=(2q,\,2q+1,\,2q+1,\,2q+2)/\sqrt D
```

The middle pair and the two outer entries have products $q+\tfrac12$ and $q+q/(2q+1)$, respectively, each contributing $q$. The other four edges contribute $q,q,q+1,q+1$. Thus $\Phi=6q+2$ and $T^2=4D=4\lceil2(6q+2)/3\rceil$.

**Residue 3.** Again set $D=4q+2$. Every vector satisfying $\Phi\ge6q+3$ has $\sum C_i\ge3D$. If any cut has weight at least $D+1$, then $T^2\ge4D+4>4D+1/(q+1)$. Otherwise all three cuts have weight $D$. Among the six edges at least one has weight at least $q+1$. Put its endpoints on the same side, whose sum then satisfies $A\ge2\sqrt{q+1}>\sqrt D$. By the preceding monotonicity,

```math
T\ge 2\sqrt{q+1}+\frac D{2\sqrt{q+1}}
   =\frac{4q+3}{\sqrt{q+1}}.
```

Its square is exactly $4D+1/(q+1)$. Three entries equal to $\sqrt{q+1}$ and one equal to $q/\sqrt{q+1}$ give three edge weights $q+1$ and three $q$, attaining the bound.

### Opposite edge sums for residue 1

Let $M=6q+1$. If some cut has weight at least $4q+2$, then $T\ge2\sqrt{4q+2}>2(\sqrt{q+1}+\sqrt q)$. Two copies each of $\sqrt{q+1}$ and $\sqrt q$ give a feasible vector whose sum is the rightmost expression. Otherwise each cut has weight at most $4q+1$, while the sum of the three weights is even and at least $12q+2$. Hence $W=M$ and the cut weights are $4q,4q+1,4q+1$.

Choose the cut of weight $4q$. Its internal edge weights sum to $2q+1$. Write them in decreasing order as $H=q+k+1,\ L=q-k$ with $0\le k\le q$. The coordinate sums on the two sides satisfy $A\ge2\sqrt H,\ B\ge2\sqrt L,\ AB\ge4q$. Since $2\sqrt H>\sqrt{4q}$, the two lower bounds combine to give

```math
T\ge f(k)=2\left(\sqrt H+\max\{\sqrt L,q/\sqrt H\}\right).
```

Conversely set $`b=\max\{\sqrt L,q/\sqrt H\}`$ and take $(\sqrt H,\sqrt H,b,b)$. The internal edges contribute at least $H,L$, respectively, and each of the four crossing edges contributes at least $q$. This proves $g_4(6q+1)=\min_{0\le k\le q} f(k)$, with the case of a heavier cut also covered by $f(0)$.

We have $HL=q^2+q-k(k+1)$. On the side $k(k+1)\le q$, the function $f(k)=2(\sqrt H+\sqrt L)$ decreases with $k$. On the other side $f(k)=2(\sqrt H+q/\sqrt H)$ increases with $k$. If $q=k(k+1)$ the formulas agree and this $k$ is optimal. Otherwise we need only compare the integers $m-1,m$ on opposite sides of the transition. Substitute $q=m^2+s$, so $-m\le s\le m$. After canceling the common factor $2$, the square on the left minus the square on the right equals

```math
2\sqrt{q^2+m+s}-2q-\frac{m-s}{q+m+1}.
```

The quantities whose difference determines the sign are nonnegative. Squaring and multiplying by $(q+m+1)^2$ reduces the comparison to the sign of

```math
4(q+m+1)\bigl[2qs+(m+s)(m+1)\bigr]-(m-s)^2.
```

If $s\ge0$, the bracket is at least $m(m+1)$ and the expression is strictly positive. If $s\le-1$, using $q\ge m^2-m$ bounds the bracket above by $-2(m^2-m)+(m-1)(m+1)=-(m-1)^2$, making the expression strictly negative. Hence choose $k=\lfloor\sqrt q\rfloor$. Substitution gives $T_1(q)$. For $q=0$ the only choice is $k=0$.

### Symmetrization for residue 4

Suppose $W\ge6q+4$. If $T\ge4\sqrt{q+1}$, four copies of $\sqrt{q+1}$ already give a symmetric feasible vector of sum at most $T$. Suppose $T<4\sqrt{q+1}$. Each integer cut weight is then at most $4q+3$. Moreover $\sum C_i=2W\ge12q+8$, so $W=6q+4$ and the cut weights are $4q+2,4q+3,4q+3$.

Relabel so that the first cut is $`\{1,2\}\mid\{3,4\}`$. The internal edges of the other two cuts give

```math
w_{13}+w_{24}=w_{14}+w_{23}=2q+1.
```

Thus the row differences $\alpha=w_{13}-w_{23}=w_{14}-w_{24}$ agree in both columns, as do the column differences $\beta=w_{13}-w_{14}=w_{23}-w_{24}$ in both rows. Since $\alpha+\beta=w_{13}-w_{24}$ is odd, one of the two differences is even.

If $\alpha$ is even, replace both $x_1,x_2$ by $A=(x_1+x_2)/2$. For $j=3,4$, the number $(w_{1j}+w_{2j})/2$ is an integer and

```math
A x_j\ge (w_{1j}+w_{2j})/2.
```

The new edge weights in this column sum to at least their original total. Also $A^2\ge x_1x_2$ and the other internal edge is unchanged, so $\Phi$ does not decrease and $T$ is unchanged. If $\beta$ is even, apply the same operation to $x_3,x_4$. The resulting vector always has two equal entries. If the original sum was strictly below $4\sqrt{q+1}$, the cut bound above also forces the new vector to satisfy $\Phi=6q+4$.

#### One-variable minimization in the symmetric case

If the second pair was averaged, interchange the pairs. Denote the averaged entries by $A,A$ and order the others as $C\ge E$. For the first cut the internal edge weights before averaging sum to $W-(4q+2)=2Q$. Write them as $a=Q+k$ and $c=Q-k$ with $-Q\le k\le Q$. The integer half-sums in the two crossing-edge columns total $2q+1=2Q-1$, so at least one is at least $Q$. This gives four necessary conditions.

```math
 A^2\ge a,\quad CE\ge c,\quad A(C+E)\ge2Q-1,\quad AC\ge Q .
```

These conditions suffice for the lower bound. We construct the corresponding vector after selecting the branch.

When $k=0$, the inequalities $A\ge\sqrt Q,\ C+E\ge2\sqrt Q$ give the lower bound $4\sqrt Q$ on the sum. Now fix a positive integer $h=|k|$ and compare the two signs of $k$.

1. When $h^2<Q$, set $a=Q\pm h,\ c=Q\mp h$ and take $A=\sqrt a,\ C=Q/A,\ E=cA/Q$. The products $A^2,AC,CE$ equal $a,Q,c$, respectively, and the remaining product satisfies $AE=Q-h^2/Q\ge Q-1$. To prove minimality, denote the constructed values by $A_0,C_0,E_0$ and write the three ratios for an arbitrary feasible point as $p=A/A_0,\ u=C/C_0,\ v=E/E_0$. The first three products, tight in the construction, yield $p\ge1,\ pu\ge1,\ uv\ge1$. Hence $p+u,u+v$ are both at least 2. Using $0<C_0-E_0=h^2/(QA_0)<1/A_0\le2A_0$, write the sum as a linear combination with nonnegative coefficients,

   $`\displaystyle 2A+C+E=(2A_0-C_0+E_0)p+(C_0-E_0)(p+u)+E_0(u+v)\ge2A_0+C_0+E_0.`$

   Substitution gives

   $`\displaystyle F_\pm(h)=\frac{4Q^2\pm2Qh-h^2}{Q\sqrt{Q\pm h}}.`$

   Squaring and using a common denominator, the numerator of $F_-^2-F_+^2$ is $2h^5>0$ (denominator $`Q^2(Q^2-h^2)`$). Hence take $k=h$.

2. When $h^2\ge Q$ and $k=h$, the lower bound $T\ge2A+(2Q-1)/A$ is strictly increasing for $A\ge\sqrt{Q+h}$. Taking $A=\sqrt{Q+h},\ C=Q/A,\ E=(Q-1)/A$ satisfies $CE\ge Q-h$ precisely because $h^2\ge Q$. The minimum is

   $`\displaystyle G_+(h)=\frac{4Q+2h-1}{\sqrt{Q+h}}.`$

   If $k=-h$, set $L=Q+h,\ z=(2Q-1)/(2\sqrt L)$. We have $C+E\ge2\sqrt L$ and $A(C+E)\ge2Q-1$. For $A\ge z$ this gives $T\ge2z+2\sqrt L$. For $0<A\le z$ the function $2A+(2Q-1)/A$ decreases on this interval and gives the same lower bound $G_+(h)$. This suffices to select the positive branch.

On the positive branch the derivative of $F_+(h)$ has the sign of $-h(2Q+3h)$, and the derivative of $G_+(h)$ has the sign of $2h+1$. Thus for $q\ge1$ we need only compare $h=\ell$ and $\ell+1$. We have $F_+(1)<4\sqrt Q$ since putting the squares over a common denominator yields $16Q^3(Q+1)-(4Q^2+2Q-1)^2=4Q^2+4Q-1>0$. Hence vectors of sum at least $4\sqrt Q$ may be excluded.

To identify the final branch, fix $\ell \ge1$ and express the difference of squares as a function of $Q$,

```math
E(Q)=F_+(\ell )^2-G_+(\ell+1)^2
=8-\frac{4\ell ^2}{Q}+\frac{\ell ^4}{Q^2(Q+\ell )}-\frac{(2\ell+3)^2}{Q+\ell+1}.
```

The derivative of the sum of the middle two terms is

```math
\frac{\ell ^2}{Q^2}
\left(4-\frac{\ell ^2(3Q+2\ell )}{Q(Q+\ell )^2}\right)>0.
```

Here $Q\ge \ell$ and the fraction subtracted inside the parentheses is at most $5/4$. The last term also increases with $Q$, so $E$ is strictly increasing. Set $Q_0=\ell(\ell+1)$. Direct substitution gives $E(Q_0)=-2/[(\ell+2)(\ell+1)^2]$. From $Q_0$ to $Q_0+1$ the increase in the last term alone is $(2\ell+3)^2/[(\ell+1)^2((\ell+1)^2+1)]> -E(Q_0)$. Thus for $Q\le Q_0$ choose $\ell$, and for $Q\ge Q_0+1$ choose $\ell+1$, exactly as in the theorem.

For $q=0$, with $k=1$ take $A=\sqrt2,C=1/\sqrt2,E=0$ for a sum of $5/\sqrt2$. For $k=0$ the lower bound is $4$. The case $k=-1$ requires $AC\ge1, CE\ge2$, so $2A+C+E\ge C+4/C\ge4$, with equality at $(A,C,E)=(1/2,2,1)$. The earlier report gave $5$ as the lower bound for this nonoptimal branch. The correct bound is $4$.

### Adjacent equalities and existence of exact optimizers

For $6q$ the continuous lower bound on the squared sum at the next target is $16q+8/3>16q$. For $6q+1$ the candidate $f(0)=2(\sqrt q+\sqrt{q+1})$ is already strictly below the next value $2\sqrt{4q+2}$. For $6q+2$ the squared minimum sum increases by exactly $1/(q+1)$ at the next target. For $6q+3$ the next target has cut bound $16q+12>16q+8+1/(q+1)$. For $6q+4$ strictness follows from $F_+(1)<4\sqrt Q$ above and direct calculation for $q=0$.

For $6q+5$ the minimum sum equals the next target's minimum, and the earlier construction parametrized by $h$ gives exact optimizers. The equal-coordinate vector for the next target is also optimal here, but its objective is larger by 1. In all other cases $g_4(M)<g_4(M+1)$, so every optimizer satisfies $\Phi=M$. This proves existence of exact optimizers for every target.

**Recovering the maximum $F_n(t)$ at sum $t$ from the minimum sums.** In dimension two use $\lfloor t^2/4\rfloor$ directly. In dimension three start at $k=\lfloor t^2/3\rfloor$ and decrease $k$ by at most 1. In dimension four start at $k=\lfloor3t^2/8\rfloor$ and decrease $k$ by at most 2. In descending order take the first nonnegative integer $M$ satisfying $g_n(M)\le t$. Indeed $g_3(M)^2-3M$ is at most 2, and the [four-dimensional gap is at most 41/12](../01-bounds/upper-bounds-and-equality.md), less than $16/3$.

**Finite check of the number of four-dimensional optimizers.** An early enumeration counted all optimizers for each $1\le M\le100$, including those overshooting the target. For instance $M=100$ has just one optimizer, which in sorted order is $(13\sqrt{21}/17,17/\sqrt{21},\sqrt{21},\sqrt{21})$. Its six edge weights $13,16,16,17,17,21$ sum to 100, so it is also exact. The minimum sum formulas alone do not determine the counts. The original tables for 1–42, 43–54 and 55–100 are available only in the [local historical archive](../lab/README.md). The [verification program](../lab/math_ai/certificates/fixed_n4_full_enum_55_100_audit.py) for the last range needs these data. Neither the formulas for all targets above nor the following two theorems depend on these tables.

## Unbounded optimizer counts at strict increases in dimension four

**Example.** In dimension four, $`M=10\,840`$ has at least seven exact optimizers and $`g_4(10\,840)<g_4(10\,841)`$. Compare the [exact optimizer count in unrestricted dimension](../03-unrestricted-dimension/02-counts-and-inverse-questions/counting-exact-optimizers.md). The following vectors need not remain optimal once the dimension constraint is removed.

Choose a positive integer $m$ and set $q=m(m+1)$, $Q=q+1$ and $a=Q+m+1$. For each nonnegative integer $h$ satisfying $h(h+1)\le m$ take

```math
(a,a,Q+h,Q-1-h)/\sqrt a .
```

The first two entries have product $a$, and the four products between them and the last two entries sum to $4Q-2$. All these products are integers. The last two entries have product

```math
Q-(m+1)+\frac{m-h(h+1)}a .
```

After flooring, $\Phi=6q+4$ and the sum $(4Q+2m+1)/\sqrt a$ attains precisely the second branch of $T_4(q)$. Distinct $h$ give different smallest entries, so the solutions remain distinct up to permutation. Taking $m=42$ allows $h=0,\ldots,6$. As $m$ increases the number of exact optimizers is unbounded.

## Every four-dimensional optimizer has two equal entries

**For a positive target the equal entries can be taken positive.** The averaging argument gives an optimizer with equal entries. To prove that every optimizer has equal entries we also need the equality conditions before averaging. Again write $M=6q+r$ and pad with zeros to four entries.

**Residues 0, 1 and 3.** In residue 0 equality in the continuous lower bound forces all four entries equal. In residue 1 take the cut above with internal edge weights $H,L$ and first-side sum $A$. The lower bound used is

```math
T\ge\max\{A+2\sqrt L,\ A+4q/A\}.
```

Both terms are strictly increasing for $A\ge2\sqrt H>2\sqrt q$. The initial value $f(k)$ is attainable, so optimality requires $A=2\sqrt H$, making those coordinates equal. Similarly in residue 3, $A+D/A$ is strictly increasing for $A\ge2\sqrt{q+1}>\sqrt D$ and its initial value is the minimum sum. Thus the endpoints of the selected edge have equal coordinates.

**Residues 2 and 5.** The cut bound is attained. Choose a cut of weight $D=T^2/4$, where $D=4q+2$ or $4(q+1)$, respectively. Both sides have sum $\sqrt D$ and all four crossing products are integers. Each entry times $\sqrt D$ equals the sum of its two crossing products, so the two sides can be written as

```math
\frac{D/2\pm i}{\sqrt D},\qquad \frac{D/2\pm j}{\sqrt D},
```

with $i,j$ nonnegative integers. The internal products are $D/4-i^2/D$ and $D/4-j^2/D$, respectively.

- In residue 5 the internal edge weights sum to at least $2(q+1)-1$. If $i,j$ were both positive the sum would be at most $2q$. Hence the entries on one side are equal. This argument also covers $\Phi=M+1$.
- In residue 2 the internal edge weights sum to at least $2q$, with each at most $q$, so $i^2,j^2\le D/2$. The product $D/4+(i+j)/2+ij/D$ of the larger entries on the two sides is an integer, hence $2ij/D$ is integral and can only be 0 or 1. In the former case one side has equal entries. In the latter $i=j=\sqrt{D/2}$ and the corresponding entries on opposite sides agree.

**Residue 4.** Use the notation of the symmetrization argument. The minimum sum is strictly below $4\sqrt Q$, so $k=0$ is impossible. Let $2A$ be the original sum of the selected pair and $a$ their edge weight. Each positive-branch lower bound has a matching construction, so an optimizer must attain equality in its own branch.

- When $h^2<Q$, the negative branch has a strictly larger lower bound. In the decomposition of the sum on the positive branch the coefficient $2A_0-C_0+E_0$ of $p$ is strictly positive, so equality requires $p=1$, i.e. $A=\sqrt a$.
- When $h^2\ge Q$, the positive-branch lower bound increases strictly for $A\ge\sqrt a$. Equality of the negative branch with the positive lower bound would require $A=z$ and $C+E=2\sqrt L$. From $CE\ge L$ we get $C=E=\sqrt L$, hence $AC=Q-1/2<Q$, contradicting a necessary condition.

Thus $A=\sqrt a$. Even before averaging, the two entries summed to $2\sqrt a$ and their product was at least $a$, so they were already equal.

Finally, if at least three entries are positive there is at most one zero, so the equal pair must be positive. If exactly two are positive, optimality makes them equal. Otherwise by the arithmetic–geometric mean inequality replacing them by two copies of $\sqrt M$ would strictly decrease the sum.

[The first target affected by a dimension constraint](when-dimension-matters.md) · [Maximum error in dimension four](../01-bounds/upper-bounds-and-equality.md) · [Dimensions five to seven](dimensions-5-to-7.md)
