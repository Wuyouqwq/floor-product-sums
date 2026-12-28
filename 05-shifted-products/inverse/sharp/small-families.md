# Exact family counts for the first nine intervals and all large shifts

Use the [two-multiplicity convention](two-multiplicities.md).
A family consists of a fixed multiset and two positive values with
independently variable nonnegative integer multiplicities. At each
normalized budget $T$ under consideration a cover must realize the
maximum score with sum at most $T$. The families may depend on $c$.
Write $k=\lfloor T\rfloor$, $a_i=(i-c)/(1-c)$, $`Q_i=\sqrt{a_i}`$,
$a=a_2$, $b=a_3=2a-1$, and $`[P]=1`$ or $0$ according as $P$ is true
or false. Define
```math
c_*=\frac{2\sqrt2-1}{2\sqrt2+1},\qquad c_7=2-\sqrt3,\qquad
A(c)=\left[c\lt \frac{7-2\sqrt{10}}9\right]
     +[c\lt 1/3]+[c\lt 1/13]+[c\lt 1/33].
```

**Theorem.** For $`0<c<1`$ the minimum family count on $k\le8$ is
```math
\boxed{3+[c\lt c_*]+A(c).}
```
If all thirty families in Section 1 of the
[large-budget cover](two-multiplicities.md) are already available,
the **minimum number of additions** for $k\le8$ is
```math
\boxed{1+[c\gt c_7]+A(c)\le5.}
```
In particular exactly five additions are needed for $`0<c<1/33`$,
including $`0<c\le 0.001`$.

For $c\ge1/5$ both formulas hold on **all budgets**. With a fresh
choice of families the all-budget minimum is then
```math
\begin{cases}
5,&1/5\le c\lt 1/3,\\
4,&1/3\le c\lt c_*,\\
3,&c_*\le c\lt 1.
\end{cases}
```

## 1. A cover

Use the [first seven intervals](../nearcritical/small-budgets.md)
and the [next two](../plusone/early-jumps.md). For $c\ge1/5$ use
the [all-budget table](../nearcritical/finite-window.md) as well.
A pair $(v,1/v)$ in this section means a family with these free
values and empty fixed multiset.

* Use pure ones for every baseline. Use $(\sqrt2,1/\sqrt2)$ for
  target 2 and $`(Q_2,1/Q_2)`$ for all prices $`hQ_2+\ell/Q_2`$.
  The latter family is needed only for $`c<c_*`$ by the
  [binary theorem](../nearcritical/all-budgets.md).
* For target 7 use $`(Q_3,1/Q_3)`$ when $c\le c_7$ and
  $(\sqrt{3/2},1/\sqrt{3/2})$ otherwise. Indeed the price is the
  smaller of $`2Q_3+2/Q_3`$ and $2\sqrt6$, with a tie at
  $b=2+\sqrt3$. The other $Q_3$ prices occur only for $`c<1/5`$,
  and the price at target 22 allows the choice $`4Q_3+1/Q_3`$
  whenever it supplies a jump.
* For each active row below add one family supplying the list
  $`((a/y)^{[p]},y^{[r]},(1/y)^{[\ell]})`$ with
  $y^2=(pa+\ell)/r$. For instance fix the smallest entries
  and let the other two multiplicities vary.

| Target | $(p,r,\ell)$ | Active range |
|---:|:---:|:---|
| 8 | $(1,2,1)$ | $`0<c<(7-2\sqrt{10})/9`$ |
| 11 | $(1,2,2)$ | $`0<c<1/3`$ |
| 17 | $(1,3,2)$ | $`0<c<1/13`$ |
| 31 | $(2,4,1)$ | $`0<c<1/33`$ |

At the right endpoint for 8 use $`2Q_2+3/Q_2`$. The other three
right endpoints reach the next integer budget. For $c\ge1/5$
the only additional row beyond $k=8$ with a possible gain is
$k=11$, with price $`7Q_2+2/Q_2`$. This proves the first upper bound.
Pure ones and both $Q_i$ pairs for $i=2,3$ are already in the
thirty-family table. This gives the second upper bound as well,
since $`c_7>1/5`$ leaves only target 11 potentially active among
the four asymmetric rows when the binary choice for 7 is added.

## 2. Forced lists

Use the budget of first attainment of each target. At $T=2$ two
ones are forced by AM–GM. For target 2 the only minimum is
$`(\sqrt2,(1/\sqrt2)^{[2]})`$. A double edge costs at least
$`2Q_2>2\sqrt2`$, disjoint edges cost at least four, and two
incident unit edges give the stated list by AM–GM. Target 4
at $`c<c_*`$ forces $`(Q_2,Q_2,1/Q_2)`$. The proof through $k=4$
in the [first-interval calculation](../nearcritical/small-budgets.md)
forces the edge weights $2,1,1$ there. For leading sum $V\ge2Q_2$
the cost is at least $V+2/V$, with equality at the minimum only
for the stated list.

At target 7 the only options are the lists of respective prices
$`2Q_3+2/Q_3`$ and $2\sqrt6$ when cheapest. They have multiplicities
$(2,2)$ and $(2,3)$ in their respective pairs. Here are details
of equality in the same $k=4$ proof. Write $x\ge y$ for the two
largest entries, $E$ for the sum of scores at $x$.

* For five vertices the bound
  $T\ge x+y+2/y+1/x\ge x+y+6/(x+y)\ge2\sqrt6$
  forces $x=y=\sqrt{3/2}$ and three reciprocal entries.
* For four vertices the string $311$ of scores at $x$ requires
  two common unit neighbors of the leaders. With $V=x+y\ge2Q_3$
  equality in $T\ge V+4/V$ forces the first list. The other
  cases with $E\le5$ cost at least $2Q_2+2$, strictly above the
  cheaper price. For $a\le9/4$ use $`2\sqrt{7/2}+2/\sqrt{7/2} <2\sqrt2+2`$, and for $`a>9/4`$ use $`2Q_2+2>5`$.
* For three vertices with $E=5$ the bound is
  $`2Q_3+a/Q_3>2Q_3+2/Q_3`$. With three or four vertices,
  $E=6$ forces some incident score $j\ge2$, so
  $`T>x+6/x\ge2\sqrt6`$ since $`a_j>j`$.

The cited calculations also give uniqueness for every active
asymmetric list. Each is a maximizer at its first price.

## 3. Why none of the required families can be shared

The support of a list is its set of distinct positive entries.
The supports forced above are pairwise disjoint, including either
choice for 7 at the tie. To check the asymmetric lists, use squares.
Whenever one of them is active, $`2<a<5/2`$. Their middle squares
in the order $31,17,8,11$ satisfy
```math
1\lt \frac{2a+1}4\lt \frac{a+2}3\lt \frac{a+1}2\lt 2\lt
\frac{a+2}2\lt a .
```
For each such square $R$ the other squares are $1/R$ and
$`a^2/R>a`$. The latter decreases strictly with $R$. Also
```math
\frac{2a^2}{a+1}\lt b\lt \frac{3a^2}{a+2}.
```
This separates all three entries from $1$ and from the pairs with
larger square $2,a,b$. When $c\ge c_7$, only the list for 11 can
still be active, and its middle square exceeds 2. Thus the binary
pair with larger square $3/2$ is separate as well.

A family containing lists with disjoint supports must have empty
fixed multiset and can use at most two values in their union.
Every two tests here have union of size at least three. This proves
the first lower bound.

## 4. Testing membership in the fixed thirty families

It remains to exclude the binary list for 2, the binary list for 7
when $`c>c_7`$, and every active asymmetric list. None contains any
$Q_i$. For the asymmetric lists the previous inequalities give this
through $i=3$, and even their largest possible high square satisfies
$`4a^2/(2a+1)<a_4=3a-2`$.

In the eleven families of the first table, remove every free option
$Q_i$. The families involving only principal free values now leave
at most one entry. The exceptional row 3 with a fixed
$`\sqrt{a_2a_3}`$ is impossible because its square exceeds $a_4$
and both binary high squares. Each remaining family consists of
copies of $`h_d=a_{d-1}/Q_d`$ and one or two fixed reciprocals.
This cannot supply a three-value list. For $d\ge4$ one has
$h_d^2\ge(d-1)^2/d\ge9/4$ by substitution. For $d=3$ the
family has just one reciprocal, while both binary tests need at
least two.

In the nineteen integer families, omitting $Q_d$ leaves only digits
$`a_i/Q_d`$ with $`1\le i<d`$. A high to low ratio of $2$ or $3/2$
would require $(i-c)/(j-c)=m/(m-1)$ with $m=2$ or $3$,
making $c=mj-(m-1)i$ integral. This excludes both binary tests.
For the asymmetric lists, $y,1/y$ would require $`a_i a_j=a_d`$,
equivalently
```math
d=ij+(i-1)(j-1)c/(1-c).
```
Neither index can be one. Since $d\le7$ and $`0<c<1/3`$ on these
tests, the only possible pairs up to order are $(2,2),(2,3)$,
and the added term lies strictly between zero and one for both.
Thus no listed family supplies any of these tests. Their supports
already preclude sharing an additional family, completing the proof.
