# The sharp shift for the binary formula at every budget

For $`0<c<1`$ put $d=1/(1-c)$ and $a_j=1+(j-1)d$. A pair with product
$v$ earns $f_c(v)=\lfloor(1-c)v+c\rfloor$, so the threshold for $j$
points is $a_j$. Write $\widehat F_c(t)$ for the maximum score over
finite nonnegative vectors of sum at most $t$ and $C(x)=x(x-1)/2$.
Here $t$ is the **normalized** budget.

**Theorem.** The identity

```math
\widehat F_c(t)=C(\lfloor t\rfloor)
 +\mathbf1_{[2\sqrt2,3)\,\cup\,[2\sqrt6,5)}(t)
\qquad(t\ge0)
```

holds for every budget if and only if

```math
c\ge c_*=\frac{2\sqrt2-1}{2\sqrt2+1}=0.47759225\ldots .
```

Indeed, with $s=\sqrt{a_2}$, the vector $(s,s,1/s)$ earns four
points and has sum $`2s+1/s<4`$ exactly when $`c<c_*`$. Its sum is
greater than $3$. At equality the sum reaches $4$, outside the
interval where four points would be an improvement.

## The binary bound

For completeness, the following argument reproduces the binary lemma
of Appendix B1 of the problem collection. If each pair earns at most
one point, preserve all pairs with product at least one and minimize
the sum in the same dimension. A minimizer exists by compactness
after imposing the initial sum as an upper bound. Discard zeros.
Let $m$ entries equal one, and let $j$ entries exceed one. If $j=0$,
the bound is immediate. Otherwise multiply all entries above one by
$\lambda$ and divide those below one by $\lambda$. For $\lambda$
near one all required pairs persist, so the derivative of the sum
at one vanishes. Both groups have the same total $`A>j`$.

Let $k=\lfloor t\rfloor$ and $p=k-m$. Since $`2A<p+1`$, the score is at
most

```math
C(m+\lfloor p/2\rfloor)+\left\lfloor p(p+2)/4\right\rfloor .
```

Here the pairs joining the two groups contribute at most $A^2$.
After subtraction of $C(k)$ the bound is $i(3-i)/2-im$ for $p=2i$
and $-i(i-1)/2-(i+1)m$ for $p=2i+1$. Positive excess requires $m=0$
and $p=2$ or $4$, with excess one. At least two or six cross pairs,
respectively, are needed, so $t\ge2\sqrt2$ or $2\sqrt6$. The two
configurations are one $\sqrt2$ with two reciprocals and two
$\sqrt{3/2}$ with three reciprocals. Along with $k$ ones these give
the asserted lower bounds for every shift.

## Excluding additional gains at the critical shift

It suffices by monotonicity to work at $`c=c_*`$, whence

```math
d=\sqrt2+\tfrac12,\qquad a=a_2=1+d,\qquad
s=\sqrt a=1+1/\sqrt2,\qquad \alpha=1/d=1-c .
```

Assume a pair earns at least two points. We show that the total
score $B$ is at most $C(k)$. Call entries at least one high and the
others low. If there is only one high entry, it exceeds $a$ and its
partner costs at least its reciprocal times $a$. Thus $k\ge3$, and
$`B<(k+1)^2/4\le C(k)+1`$. Hence assume $h\ge2$ high entries $x_i$.
Write $`Q=\sum_i x_i=h+r`$, let $S$ be the low sum, and put $n=k+1-h$.
Then $`r+S<n`$. The extra score among the high entries is

```math
w=\sum_{i\lt j}\big(f_c(x_ix_j)-1\big).
```

We have $w\ge1$, since even a high-low product of at least $a$ forces
a high-high product above $a$. In particular $r\ge 2s-2=\sqrt2$.
The cross score is at most $`QS<Q(n-r)`$, so

```math
B-C(k)\lt h(1-r)+nr-r^2-C(n-1)+w. \tag{1}
```

### A bound for large $r$

By the linear majorant on each high pair and the sum of squares bound,

```math
w\le\alpha(h-1)\left(r+\frac{r^2}{2h}\right).
```

Using $nr-C(n-1)\le (r+3/2)^2/2-1$ in (1) gives

```math
B-C(k)\lt  h(1-cr)+(c+1/2)r-\frac{cr^2}2+\frac18
 -\frac{\alpha r^2}{2h}. \tag{2}
```

For $R=3/\sqrt2$ the right side decreases for $r\ge R$, since
$`cR>c+1/2`$. At $R$ direct substitution gives $`cR-1>1/100`$,
$`\alpha R^2/2>1`$ and $`(c+1/2)R-cR^2/2+1/8<9/8`$. Thus (2) is
less than $`9/8-h/100-1/h\le9/8-1/5<1`$. This settles $r\ge R$.

### The extra edges form a star

Suppose $`r<R`$. No high pair earns three points, since that would
cost at least $`2\sqrt{1+2d}-2>R`$ in excess of ones. Two disjoint
extra edges cost at least $`2\sqrt2>R`$, and a triangle costs at least
$3(s-1)=R$ by summing its three pairwise arithmetic-geometric mean
inequalities. Consequently the $w$ extra edges form a simple star,
so $w\le h-1$.

For $`2\le r<R`$, the integer $n$ maximizing $nr-C(n-1)$ may be
taken as $4$. Now (1) is bounded above by
$h(2-r)+4r-r^2-4\le0$. We may assume $`\sqrt2\le r<2`$, where the
maximizing $n$ is $3$.

* If $w=2$, the star center $x$ and two leaves cost at least
  $x+2a/x\ge2\sqrt{2a}$, so $r\ge2\sqrt2-1$. Substitution of $h\ge3$
  and $n=3$ into the bound (1) gives at most $`4-r^2<1`$.
* If $w\ge3$, then $r\ge d$. Indeed this follows immediately for
  $x\ge a$. For $x\le a$ the cost of the center and three leaves
  is at least $x+3a/x\ge a+3$, since $`a<3`$. We use integrality at
  each high vertex separately. With $`u_i=x_i-1`$ its cross score is
  at most
  $`\displaystyle \lfloor x_i S\rfloor \le n-2+\lfloor 2-d+(n-d)u_i\rfloor \le n-2+\frac{(n-d)u_i}{d-1}.`$
  The last inequality uses $\lfloor b+z\rfloor\le z/(1-b)$ for
  $`0\le b<1`$ and $z\ge0$. Summing, using $`r<2`$ and $w\le h-1$,
  gives $`B-C(k)<2(n-d)/(d-1)-1-C(n-1)<1`$. For the last step
  $C(n-1)+2-2(n-d)/(d-1)$ is minimized over integers at $n=4$,
  where it equals $`(7d-13)/(d-1)>0`$.
* If $w=1$ and $h\ge3$, (1) gives at most $3-r^2\le1$. For $h=2$,
  the choices $n=2$ and $n\ge4$ give at most $3-r^2$ and $2r-r^2$,
  respectively. Only $h=2,n=3$ remains.

In this last case let the two high entries be $x\ge y$. Improvement
would require at least five cross points. We have $`x\le1+r<3`$, and
in fact $`x<a`$, since $x\ge a$ would give $r\ge d$ and then (1)
would give $`2+r-r^2<1`$. Each low entry earns at most one point per
high entry. Five incidences cost at least

```math
S\ge\min\{5/x,\ 3/x+1/y,\ 1/x+2/y\},
```

according as zero, one or at least two low entries meet both high
entries. The first two alternatives give $Q+S\ge 1+2\sqrt5$ or
$Q+S\ge 2\sqrt3+2$. In the third alternative Cauchy's inequality
gives $Q+S\ge Q+(1+\sqrt2)^2/Q$. Since $Q\ge 2s=2+\sqrt2$, this
is at least $`2s+(1+\sqrt2)^2/(2s)>5`$. Every alternative contradicts
$`Q+S<5`$, completing the proof.
