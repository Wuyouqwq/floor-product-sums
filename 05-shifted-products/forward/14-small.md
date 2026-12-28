# XIV B. The moving boundary in the small rows and at larger shifts

Put $\beta=(\sqrt3-1)/2$, $\delta=c/(1-c)$, $a=2+\delta$,
$b=3+2\delta$, $s=\sqrt a$, $q=\sqrt b$, $C(k)=k(k-1)/2$.
Use the normalized budget and stable correction of [Part I](01-stable.md). This complements [the line theorem](14-line.md). Set
```math
\xi=20/9-5\beta=0.3920952033\ldots,\qquad
\eta_k=\xi/k\quad(k\ge5).
```
For $1\le k\le4$ take $\eta_k=d/k$ with $0\le d\le1/50$, and put $\eta_0=0$. Write
```math
L_k=\beta+ck/3+\eta_k,\qquad
D_c(k,u)=\max\left(C(k)+P_c(u),\
      \max_{ns+l/s\le k+u}n(n+l-1)\right)
```
with nonnegative integer multiplicities.

**Proposition.** For $0\le k\le11$, $`0\le c<1`$, $`0\le u<1`$ and
$u\le L_k$, the exact value is $D_c(k,u)$ except on the following
two sets. In each, $D_c(k,u)=C(k)$ and the true value is $C(k)+1$.
```math
\begin{array}{c|c|c}
k&w_k&\text{exception}\\ \hline
2&2\sqrt2-2& c\ge3(w_2-\beta-\eta_2)/2,\quad w_2\le u\le L_2\\
4&2\sqrt6-4& c\ge3(w_4-\beta-\eta_4)/4,\quad w_4\le u\le L_4
\end{array}
```
At $d=0$ the two shift endpoints are $0.69360258\ldots$ and
$0.39971556\ldots$. Continue to impose $`u<1`$ in both rows.

Consequently [Part XIV A](14-line.md) and this proposition give
```math
\boxed{\displaystyle k\ge5,\quad 0\le c\lt 1,\quad
u\le\beta+\frac{ck}3+\frac{\xi}k
\quad\Longrightarrow\quad \widehat F_c(k+u)=D_c(k,u).}
```
The coefficient $\xi$ is best possible, even if only positive shifts are considered.

For **every** $k\ge12$ and $`1/8\le c<1`$ the formula $D_c(k,u)$
is exact on the entire row, even without the moving boundary.

**Proof.** Use the verified price theorems for [rows 0–6](../inverse/nearcritical/small-budgets.md), [rows 7–8](../inverse/plusone/early-jumps.md), [rows 9–11](../inverse/plusone/ninth-row.md) and [shifts from one eighth](../inverse/nearcritical/moderate-shifts.md).
Their small-row price inequalities extend to $c=0$. Indeed each
unshifted feasible vector remains feasible for the same demands after
scaling by $(1-c)^{-1/2}$, and all shifted feasible vectors meet the
same demands at zero shift. Thus each minimum price converges to its
unshifted value. The displayed prices are continuous on taking
$c\downarrow0$.

For $k\ge8$ the stable score is attainable. For $5\le k\le7$ only the four copies of $z_5$ might need more labels than available. When this is the cheaper second jump, $`c<.003`$ and $`L_k<.46`$, below the first jump. For $k\le4$, $`c<.2`$ gives $`L_k<.66`$ and $c\ge.2$ gives no stable jump. The two-value candidates are actual lists.

For $c\ge1/8$ the common offer at $k-2+2s$ is precisely the only
possible stable jump. In the moderate-shift theorem the only other
offers for $k\ge12$ are the following pairs $(n,l)$, ordered by row.
```math
\begin{array}{c|cccccc}
k&12&13&15&16&18&20\\ \hline
(n,l)&(7,4)&(8,3),(9,1)&(9,4)&(11,1)&(11,4),(12,2)&(12,5)
\end{array}
```
All use $s,1/s$. The same observation settles rows 9 and 10 in
this shift range. In row 11 the additional offer $6q+2/q$ is
excluded below. This argument concerns the value of the maximum.

### Rows zero to four

In row 4 the offer $`2q+2/q<5`$ has $`q<2`$, so its derivative in $\delta$ is at least $2/3$. By AM–GM it is at least
```math
8/\sqrt3+4c/3-(\sqrt{4/3}-\sqrt{2/3})^2\gt 4+L_4 .
```

In rows 0 and 1 there is no jump. Row 3 uses $2s+1/s$. In rows
2 and 4 the only remaining possible first prices are the binary
prices $k+w_k$. They are on or below the moving boundary exactly
in the indicated sets. There $`s>2`$ in row 2 and $`s>3/2`$ in row 4.
In row 2 a two-value gain needs at least $`s+2/s>3`$ for $n=1$,
and $`2s>3`$ for $n\ge2$. In row 4 a two-value gain needs, according
as $n=1,2,3$ or $n\ge4$, at least
```math
s+7/s,\qquad 2s+3/s,\qquad 3s+1/s,\qquad 4s ,
```
all greater than five. The second price in row 4 is then at least
five since $`2\sqrt{2a+2}>5`$ and $`2s+3/s>5`$. This proves the exact
deficits, including the two closed left endpoints.

### Rows five to eleven and the sharp constant

In row 5 the first price $P=2\sqrt{8+2\delta}$ is active exactly for $`0\le c<1/3`$. On this interval
```math
P'(c)=\frac{2}{(1-c)^{3/2}\sqrt{8-6c}}\le\frac32\lt \frac53 .
```
Consequently $5(P-5-\beta-5c/3)$ decreases strictly to $\xi$. At $c=1/3$ the price is 6, outside the row. For $`1/5<c<1/3`$ the stable correction vanishes and every root-two win costs at least $`3s+2/s>P`$. Indeed for $N=1,2,3$ one needs at least $11,5,2$ reciprocals respectively, while $`4s>3s+2/s`$. The first two prices exceed the third since $`s^2<5/2`$. Also
```math
(3s+2/s)^2-P^2=(s^2-2)^2/s^2\gt 0 .
```
The list with entries $a/y,y,y,1/y,1/y$, $y=\sqrt{(a+2)/2}$, costs $P$ and scores 11. This proves sharpness by actual strict failures as $c\uparrow1/3$.

The first gain in row 6 uses $4s+1/s$, row 7 also has $4s+3/s$ and $5s+1/s$, the first two gains in row 8 use $5s+2/s$ and the first gain in row 11 uses $7s+2/s$. Only prices outside the stable and root-two offers need checking. In rows 7 and 11 use $P=4q+1/q,6q+2/q$, respectively. While active, $`q<2`$ and $dP/d\delta\ge A$ with $A=11/6,8/3$ respectively. Thus
```math
P-k-\beta-kc/3\ge P(0)-k-\beta-(\sqrt{k/3}-\sqrt A)^2\gt .10\gt \xi/k.
```
Here $P(0)$ is $13/\sqrt3,20/\sqrt3$ respectively and the bound follows by AM–GM. The second price in row 6 and third in row 8 are active only for $`c<1/13`$ and $`c<1/33`$, respectively. Their lower bounds $4\sqrt3$ and $4\sqrt5$ already exceed the padded line at those right endpoints.

For rows 9 and 10 at $c\ge1/8$ use the moderate-shift theorem above. At $`c<1/8`$ the padded line in row 9 is below $9+.785$, hence below the common stable offer. The other first price $U=3R+2b/R+R/b$, $R=\sqrt{4+3\delta}$, is increasing, with $U(0)=29/3$ and $`U(.08)>9.91`$. The first bound suffices up to $c=.08$, the second thereafter. In row 10 the first four gains are root-two offers and the next price is at least $`19/\sqrt3>10+\beta+10/24+\xi/10`$. This proves the required value assertion for these rows. It suffices throughout to exclude scores strictly above both competitors.
