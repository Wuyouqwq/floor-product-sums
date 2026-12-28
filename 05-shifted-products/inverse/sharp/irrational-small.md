# No irrational three-row ties from row size ten thousand

**Theorem.** Let $`\binom k2<M\le\binom{k+1}2`$, $k\ge10^4$ and
$`0<ck\le4`$. Use the seven price formulas and choices of words in
[the seven-row construction](../seven-rows.md). If $c$ is irrational,
no three distinct rows have equal prices, even above the lower envelope.

This is a statement about the formulas themselves. We improve the
[earlier bound](irrational-bounds.md) by taking divided differences of
the **squared** prices. At a common pole this gives an exact quadratic
identity.

## 1. Uniform estimates

Use the [price table](row-ties.md#1-the-possible-price-formulas) with
$r_i=\sqrt{i-s}$, holding all multiplicities fixed. Write $`F_i=t_i/k`$,
$`G_i=F_i^2`$ and
```math
D_i=\frac{G_i(c)-G_i(s)}{s-c}.
```
For analytic branches the diagonal value is $-G_i'(c)$.
All estimates allow complex $s$. Call a row regular if every radical
index in its denominators has distance at least $1/2$ from $s$.
For $`|s|>1/2`$ use the actual price at $c$ and any signs at $s$.
For $`|s|\le1/2`$ use the **same** analytic branch at both endpoints,
with any choice of signs. In these respective conventions the
following bounds hold for regular rows.

| Type | Bound |
|---|---|
| Integer $i$ | $\Re D_i\ge1/i$, $`\lvert D_i-1/i\rvert<.0221`$ |
| Reciprocal $i$ | $`\lvert D_i-1/i\rvert<.001`$ |
| Pure ones | $`\lvert D_1-1\rvert<.001`$ |
| $T,V,A,G,E$ on the small disk | $`\lvert D_i-1/i\rvert<.005`$ |
| $T,V,A,G$ outside | $`\lvert D_i-1/i\rvert<.020`$ |
| $E$ outside | $`\lvert D_5-1/5\rvert<.0105`$ |

In particular the real parts strictly decrease with the labels of
any two regular rows. The closest checks are
$`1/7+.0221<1/6-.001`$ and $`1/6+.0221<1/5-.0105`$.

**Index and integer estimates.** For each row $`i>1`$ its selected
index $p$ satisfies $`\sqrt i\,k<p<\sqrt i\,k+11`$. This follows
from $`H_i(p-1)<M\le H_i(p)+3`$ by completing the square, or directly
from $p=2k+1$ in row 4. For an integer row put $W=in-p$ and let
$\nu$ sum the labels below $i$. The integer score identity in
[the earlier proof](irrational-bounds.md) gives
```math
\nu(\nu-i)\lt 2p-i-1+280i,\qquad W\le(i-1)\nu .
```
Here the internal score of nonunit letters is at most $5\binom82$.
There are main entries, and replacing one by $i$ unit labels lowers
cost and loses $\nu$ points. Thus the excess over $M$ is less than
$\nu$, and $`W>0`$. Substitution gives
```math
W/k\lt (.018,.039,.088,.115,.144)
\quad(i=2,3,5,6,7).
```
Now use the exact formula
```math
D_i=(n/k)^2-\frac{(W/k)^2}{(i-c)(i-s)}.                     \tag{1}
```
When this row is regular, the subtracted term is smaller in modulus than
$`2W/(i\sqrt i\,k)`$, already supplied by the cross term in
$(n/k)^2$. The upper bounds follow by adding its modulus to
$((\sqrt i+.0011+W/k)/i)^2-1/i$. The resulting errors are below
$.014,.0167,.0194,.0206,.0221$ in label order. In particular
$`(n/k)^2<1/i+.017`$ even before testing regularity.

**Reciprocal rows.** Write $h=i-1$, $N=(m+a+j)/k$, $A=a/k$,
$J=j(h-1)$ and $B=J/k$, where $j$ counts the lows. Since
$ikN=p+a+(i-1)j$, the tail table gives $`0<N-1/\sqrt i<.0006`$.
Here $`F_i=r_i(N-A/(i-s)-B/(h-s))`$, so
```math
D_i=N^2-\frac{A^2}{(i-c)(i-s)}
+\frac{B}{(h-c)(h-s)}
\left(2N-2A-B-\frac B{h-c}-\frac B{h-s}\right).             \tag{2}
```
For a regular row the last two terms together have modulus below
$.00028$, using $A\le.0007$ and $J=1,4,6,8$ at most for
$i=3,4,5,6$ respectively. This gives the stated bound.

**Two-radical rows.** Write $`F_i=\mu r_i+L/k`$. Absorb the term
$b r_5/k$ from $`b r_2^2/(k r_5)`$ into $\mu r_5$ for type $E$.
Then $`|\mu-1/\sqrt i|\le.001`$ by the index and tail tables.
On $`|s|\le1/2`$ the following bounds on $`(|L|,|L'|)`$ follow by
differentiating the displayed tails.
```math
(11,2),\ (16,4),\ (10,15),\ (8,3)\qquad (i=1,2,3,5).
```
For example each summand of $G$'s tail has logarithmic derivative
bounded by $(2+2/3+2/5)/2$. Apply these bounds to the derivative
of $2\mu r_i L/k+L^2/k^2$ to obtain the small-disk estimates.

For $`x=|s|>1/2`$ bound $`|L|`$ at **both** endpoints respectively by
```math
4\sqrt{5+x}+2\sqrt2,\quad 6\sqrt{5+x}+3\sqrt2,\quad
9\sqrt{3+x},\quad 4\sqrt{2+x}+3\sqrt2 .
```
For $G$ use $`|r_u/r_v|\le\sqrt{1+2|u-v|}`$ at a regular denominator.
With $H$ the appropriate bound, the error from $\mu^2$ is at most
```math
\frac{2(2\mu\sqrt{i+x}\,H/k+H^2/k^2)}{x-.0004}.
```
This decreases with $x$ and gives the outside estimates at $x=1/2$.
Also $`|G_i(c)-(1-c/i)|<.003`$ on the actual branches of every
row, by $`|t_i(0)-k|<10`$ and the small-disk estimates.

## 2. A conjugate on the small disk

No signed price difference vanishes identically by the strict
separation of the squared derivatives at $c$. Multiplying over
radical signs gives a nonzero rational function over $\mathbb Q$,
so a tie forces $c$ algebraic. Choose a conjugate $s\ne c$ and
extend the embedding to the radicals, always using the same image
of a given radical. Suppose three rows agree at $c$, hence at $s$.

First take $`|s|\le1/2`$. The principal radicals have the same sign
relative to the branches positive at zero, by the real parts of
the prices. Indeed the principal terms have real part of magnitude
above $.6$ after division by $k$, and all corrections have modulus
below $.13$ by §1. Reverse all signs if needed.

Use $D_i$ on the conjugate branches. Let $P_i=0$ unless the
secondary term changes sign. In that case let $P_i$ be the product
of the two actual terms of $t_i(c)$ divided by $k$, grouping together
all terms with the principal radical. Thus
```math
(s-c)D_i+4P_i/k
```
is common to the three rows. Taking real parts after division by
$s-c$ shows that the $P_i$ are strictly monotone in label order.
They are nonnegative and at most two can be positive. Indeed label 5
blocks changes at 1 and 2, and with labels $1,2,3$ the sign of the
secondary term of $G$ cannot change. Each positive $P_i$ differs
by less than $.024$ from the corresponding entry below, by the
bounds on $\mu,L,L'$ in §1 and $c\le.0004$.
```math
\begin{array}{c|c}
1&13/\sqrt5,\ 4\sqrt5\\
2&17/\sqrt5,\ 22/\sqrt5,\ 25/\sqrt5,\ 30/\sqrt5\\
3&7\sqrt6/3\\
5&3\sqrt2,\ 4\sqrt2
\end{array}
```
Consequently the two positive terms must be the first two.
In fact if the zero comes first, the positive labels could only
be $2,3$ or $3,5$, and the displayed values strictly decrease in
both cases.

Write $`i<j<l`$ and $`d_u=\Re D_u`$. Then
```math
\frac{P_j}{P_i}=\frac{d_j-d_l}{d_i-d_l}.
```
For $(i,j)=(1,2),(1,3),(3,5)$ the right side is below $.5$
while the left side exceeds $.5$, by §1. This leaves $(2,3)$,
with $l=4,6,7$ since a change at 2 excludes 5.
Only $A_6$ can tie $G$. Indeed $`t_2(0)>t_3(0)`$ by the ordered
squared derivatives. For either fixed tail
$p/\sqrt i=\sqrt{2M}+\sqrt i/2\pm .001$ by $1\le M-H_i(p)\le3$.
Adding the tail offset gives $`t_2(0)-\sqrt{2M}<1.356`$ for
$`A_3,A_4,A_5`$, whereas $`t_3(0)-\sqrt{2M}>1.384`$ for $G$.
For $A_6$ the ratio lies in $(.42,.43)$, while the right side
is below $.37$ for $l=4$ and above $.44$ for $l=6,7$.

## 3. Near a pole

For $`|s|>1/2`$ the three $D_i$ agree. By §1 at least two rows
are nonregular, so $`|h-s|<1/2`$ for a unique index $h$ common to
their denominators. The possibilities from the price table are
```math
2:\{2,3\},\qquad 3:\{3,4\},\qquad 4:\{4,5\},\qquad
5:\{1,2,5,6\}.
```
Set $z=1/(k(h-s))$, $v=1/(kr_h)$, so $`|v|^2=|z|/k`$.
For brevity call a row weak here if it is neither integer $h$
nor reciprocal $h+1$.

**Weak rows.** A regular row has $`|F_i|<2.6`$ by §1. For a
nonregular weak row, substitution in the price table gives
```math
 |F_i-r_i/\sqrt i|\le e=.003+q|v|,
\qquad
 |D_i-1/i|\le
 \frac{.003+e(2\sqrt{(|i-h|+.5)/i}+e)}{h-.501}.
```
Here are the coefficients and resulting bounds. In the last
column use $`|v|\le.012`$, in the others $`|v|\le.022`$.
```math
\begin{array}{c|cccccc}
(h,i)&(5,1)&(5,2)&(5,5)&(4,4)&(3,3)&(2,3)\\ \hline
 q&2&3&7&5&4&3\\
 |D_i-1/i|\lt  &.046&.043&.029&.028&.035&.040
\end{array}
```
Indeed the singular terms at 5 have coefficients $-2,-3$ and
$-a$ or $-3$, using $`r_b^2=r_5^2+b-5`$. For type $G$ at 3 or
2 they have coefficients $`r_1r_2`$ or $`2r_1r_3`$. For a reciprocal
row at its own label use $-a v$ in (2)'s price formula.
All other terms are bounded using $`|r_h|<.708`$, the remaining
denominator distances at least $1/2$, and the bounds on $N,\mu$.
When reciprocal $h+1$ is present, neither weak label can be
$h+1$. In this case the displayed bounds and §1 separate any
two weak rows by their real parts. In particular a weak row 5
at $h=5$ has real part above $.171$, and row 7 is below $.165$.

**A lower bound at the actual tie.** If integer $h$ ties reciprocal
$h+1$, then
```math
w=W_h^2/k\ge J=j(h-1).                     \tag{3}
```
The same holds for integer 2 and $G$ with $j=1$. In fact
$`t_h(0)>t_{h+1}(0)`$ by §1. Put $B_0=\sqrt{2M}$. The integer
score identity and the excess bound give
```math
t_h(0)\le B_0+\frac{\sqrt h}2+
              \frac{\nu^2/h+\nu+h/4}{2B_0}.
```
The other price is at least
$B_0+\sqrt{h+1}/2+j/(h\sqrt{h+1})-.001$ by its index and tail,
also for $G$. In row 4 the index is $2k+1$ and $M=\binom k2+j$
with $j=1,2$, giving the same lower bound directly.
Among the pole indices only $h=2,3,5$ have integer rows. Their possible
nonunit words are empty or $23$ at 5, so
$\nu\le W_h/(h-1)+4$. If $`w<J`$, the last fraction above is less
than $.276,.186,.060$ respectively by $`B_0>k-1`$, whereas the
required increments are greater than $.44,.29,.26$. This proves (3).

**Reciprocal $h+1$ present.** At least one of the other rows is weak,
so (2)'s price formula gives
```math
J|z|\le .58+\sqrt2(2.6+7|v|).
```
Thus $`|v|<.022`$. The exceptional pair $(h,i)=(2,3)$ in the weak
table cannot occur here because row 3 would already be reciprocal.
The weak-row separation forces integer $h$ to occur, excluding
$h=4$.

Let $X$ be the common $D_i$, $l$ the weak label and
$U=(n_h/k)^2-X$. By (1), $z=(h-c)U/w$. Substitution into (2)
gives exactly
```math
 X=N^2-\epsilon+
 \left(2N-2A-B-\frac B{h-c}\right)\frac{JU}{w}
 -(h-c)\left(\frac{JU}{w}\right)^2,
\qquad
 |\epsilon|=\left|\frac{A^2}{(h+1-c)(h+1-s)}\right|\lt 10^{-6}.
```

If $`l<h`$, the bounds for $X$ give $`\Re X>1/h+.017\ge(n_h/k)^2`$
and $`|\Im X|<.046`$. Hence $`\Re X<1/(h+1)+.012`$ by (3), impossible.
If $`l>h+1`$, row $l$ is regular and
$1/l-.0105\le\Re X\le1/l+.0221$. In particular
$`\Re X<1/(h+1)-.001`$ and $`\Re U>0`$.
But
```math
(h-c)\frac Jw \Re U
\le h(1/h+.017-1/7+.0105)
\lt 2N-2A-B-B/(h-c)
```
for $h=2,3,5$. Taking real parts in the identity now gives
$\Re X\ge N^2-10^{-6}$, again impossible.

**No reciprocal $h+1$.** At $h=3,4$ only one row can be nonregular.
At $h=2$ we need integer 2 and type $G$ at 3. The third row is
regular, so $`|U|<.55`$ by §1 and $`|z|<1.1`$ by (3). Thus $`|v|<.012`$
and the two weak rows are separated.

## 4. The last pole at 5

Without reciprocal 6 at least one of the two or more nonregular
labels must be 1 or 2. If $`|v|\le.022`$, this label is separated
from every other weak row by the bounds in §3, and at most one
row is integer 5. Hence $`|v|>.022`$ and $`|r_5|<.00455`$.
For each nonregular row, write $Y$ for the common $F_i$ and
$\mathrm i=\sqrt{-1}$. The price table gives, with signs
$\sigma_i=\pm1$,
```math
\begin{array}{c|c|c}
i&\text{approximation to }Y&\text{error below}\\ \hline
1&2\sigma_1\mathrm i-2v&.0011\\
2&\sqrt{3/2}\,\sigma_2\mathrm i-3v&.0019\\
5&-b v&.003
\end{array}
```
Here $b=W_5,a$ or $3$ is a positive integer for the integer,
reciprocal or $E$ type respectively. These errors follow from
$`|5-s|<.000021`$, (1)'s bound $`n_5/k<.466`$ and the fixed
multiplicity bounds. For a regular third label $l$ we have
```math
|Y^2-(1-5/l)|\lt .115
```
by §1. For regular label 1 the pure and $V$ formulas even give
$`\big||Y|-2\big|<.002`$.

If both 1 and 2 are nonregular, use $`Y=3F_1-2F_2`$.
Its distance to $`\mathrm i(6\sigma_1-2\sqrt{3/2}\,\sigma_2)`$
is below $.008$, so the third row must be nonregular 5.
Eliminating $v$ gives $`|(1-2/b)Y-2\sigma_1\mathrm i|<.008`$.
But $(1-2/b)(6\pm2\sqrt{3/2})$ differs from 2 by more than
$.12$ for every positive integer $b$, by checking $2,3,4,5$
and monotonicity.

With only 1 and 5 nonregular the same elimination contradicts
$`|Y|\le\sqrt{1.5+.115}`$. With only 2 and 5 nonregular we need
```math
|(1-3/b)Y-\sqrt{3/2}\,\sigma_2\mathrm i|\lt .011 .
```
For regular label 1 this fails since
$`\big|2|1-3/b|-\sqrt{3/2}\big|>.025`$ by checking $1,2,7,8$
and monotonicity. For $l=3,4,6,7$ we have $`|Y|<.89`$, forcing
$b=1$. This would give $`.606<|Y|<.619`$ and $`\Re(Y^2)<0`$.
Labels 6 and 7 have positive real part of $Y^2$, label 3 has
$`|Y|>.74`$ and label 4 has $`|Y|<.605`$. This exhausts the possibilities.
