# Extending the selected prices to every shift

Fix $M=C(k)+j$, $k\ge12$, $1\le j\le k$. Keep the indices, tails
and multiplicities from [the selection rule](selection-middle.md),
including both stable alternatives for $j=1$ or $2$. Evaluate the
same normalized price formulas at any $`0<c<1`$.
**Every price at most $k+1$ still buys score at least $M$.**
Thus taking the minimum with $k+1$ needs no feasibility test.

Use the [tail notation](../seven-rows.md) and put $x=a_2\ge2$, so
$a_i=1+(i-1)(x-1)$. It suffices to preserve the prescribed pair scores
as lower bounds, since the selection uses the score at zero.

* For integer labels $i,h\le d$ the argument of the floor is
  $ih/d+c(d-i)(d-h)/(d(d-c))\ge ih/d$. This covers every qualifying
  partition. For [213](../tailopt/small-shift-continuation.md) the
  cross scores are $3,5,7$ and the repeated groups have floor arguments
  $2+(1+c)/(7-c)$ and $4+(1-c)/(5-c)$.
* In $A,E$, use $`Q_2Q_5\ge a_3`$ and $`Q_2a_2/Q_5\ge1`$, since
  $`xa_5-a_3^2=x-1`$ and $x^3\ge4x-3$. In $B,D$, including row 4,
  $`h=a_{d-1}/Q_d`$ gives $h^2\ge a_{d-2}$ by
  $`a_{d-1}^2-a_da_{d-2}=(x-1)^2`$, and $Q_d/h\ge1$.

For $c\le1/3$ we have $2\le x\le5/2$. Here $Q_5\ge x$ and
$a_3\ge x^{3/2}$, since $a_5-x^2=(x-1)(3-x)$ and
$a_3^2-x^3=(x-1)(3x-x^2-1)\ge0$. Together with $`a_3\ge Q_5`$
these preserve all scores against ones in the four
[stable tails](../stable-formula.md). Each internal product equals
its prescribed threshold. In $G$ the products against $Q_3$ are
$`Q_2,a_3/Q_2,a_3/Q_2,a_3Q_2`$, giving at least $1,2,2,4$ since
$`a_4/a_3\le11/8<\sqrt2`$. The six internal products are
$`1,1,a_2,a_3/a_2,a_3,a_3`$.

For $`c>1/3`$, all four stable prices exceed $k+1$ by
$`Q_2>3/2`$, $`Q_5>5/2`$, $`a_3/Q_5>1`$ and $`a_3/Q_2>2`$.
For $G$ with $n$ main entries put $m=n+3$. Its index is $3m$, so
$`C(k)<M\le3C(m)+2<C(2m)`$ and $k+1\le2m$. But $`Q_3>2`$ and
the tail costs $`2v+1/v+\sqrt{xa_3}>3+3`$ with $`v=Q_3/Q_2>1`$.
Hence this price also exceeds $k+1$.
