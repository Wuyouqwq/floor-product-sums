# Integer concentration with up to 24 percent outside two intervals

Keep the notation and both equality lists of the
[integer concentration theorem](integer-upgrade.md). Thus
$`0<ck\le4`$, $T=k+u$ is the minimum sum for target $C(k)+j$,
$1\le j\le k$, and $B$ is the score of **any** minimizer.
Write $Q=Q_4$, $\delta=c/(1-c)$ and $\ell(v)=v-f(v)$.

**Theorem.** Let $k\ge1000$. Write $X,Y$ for the masses in
$`[1,4/3]`$ and $`[Q,Q_5)`$ respectively, and $W=T-X-Y$.
The minimizer is a stable list or the row 4 list whenever
```math
W\le0.24k,\qquad\text{or}\qquad W\le0.27k\ \text{and}\ Y\ge0.40k.
```
The same conclusion holds directly if the mass $V$ outside
the narrower intervals $`[1,1+\delta]`$ and $`[Q,2+2\delta]`$ is
at most $k/3-12$. All statements include ties, $T=k+1$ and
scores above target. The only ordinary main-entry estimate needed
in addition to the previous exact-block conclusions is the
[coarse bound](integer-upgrade.md#2-the-ordinary-comparison-at-main-entry-two)
$\Delta\le10$ for odd integer-part sum and error below one.

Omit zeros. We have $`0<u\le1`$ and
```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt l}\ell(y_i y_l)\lt 3k .
```
Use [sampling and tight-edge weights](../finite-method.md).
Denote the two narrow groups by $`G_1,G_2`$ and their counts by
$m,q$. Let $n$ count the exact ones.

## 1. Narrow groups and the outside rounding cost

Assume $V\le k/3-12$. We are done if $n\ge k/2$ by the previous
theorem. Otherwise let $U$ be the sum of deviations from labels
one and two on $`G_1,G_2`$. As in the
[mixture argument](integer-upgrade.md#4-excluding-a-mixture),
for every outside entry $y_i$ put
```math
b_i=\lfloor y_i+c\rfloor,\qquad
z_i=\max\{y_i,b_i,\tfrac12\lfloor2y_i+c\rfloor\},\qquad
A=\sum b_i,\qquad L=\sum (z_i-y_i).
```
We have $`\lfloor z_i\rfloor=b_i`$, $`z_i\le(1+\delta)y_i`$ and
the cross scores against a member of $`G_1,G_2`$ are at most
$`b_i,\lfloor2z_i\rfloor`$ respectively. In particular
```math
A\le(1+\delta)V\lt k/3-4,\qquad
m+2q\ge(1-c)(T-V)\gt 2k/3+9.28 .
```
We prove
```math
U\gt L+9\delta . \tag{1}
```
Throughout $`U\ge q(Q-2)>0.748q\delta`$ when $`q>0`$.

**If $`0.04k\le n<k/2`$.** Write $`E=\sum_i\ell(y_i)`$ over the
whole list and $`a=\sum_i f(y_i)`$. Sampling off the ones gives
```math
C(k)\lt B\le C(n)+n(a-n)+C(k+1-n)
      =C(k)+k-n(k+1-a),
```
so $`E\le k+1-a<k/n`$. Each positive adjustment
$`e_i=z_i-y_i`$ is at most $\delta\ell(y_i)$. Indeed at an integer
$z_i$ we have $e_i\le c$ and $`\ell(y_i)\ge1-e_i`$.
At a nonintegral half-integer the bounds are $c/2$ and
$1/2-e_i$. Hence $`L<25\delta`$.

Any nonunit $x\in G_1$ has tight neighbors only at $`y=a_i/x<a_i`$,
where $y\ge i-c$ and $\ell(y)\ge1-c$. Their count is at most
$E/(1-c)$. The weights and Cauchy–Schwarz give
```math
m-n\le\sqrt{DE/(1-c)}.
```
Thus, with $t=n/k$,
```math
m/k\lt t+\sqrt{3/(kt(1-c))}\lt 0.578,
```
by convexity on $`[0.04,0.5]`$. This gives $`q>0.044k+4.6`$,
which proves (1).

**If $`n<0.04k`$.** Since nonunits of $G_1$ cannot touch that
group tightly, $2m\le T+n$. Hence $`q>0.073k+4.4`$.
On the adjusted entries $`z_i>y_i`$ give integer $z_i$ weight
$w_i=1$ and nonintegral half-integer $z_i$ weight $w_i=1/2$.
Let $N$ sum these weights. We have $L\le cN$.
For distinct adjusted entries the score is strictly below
$`z_i z_l`$ and thus at most $`z_i z_l-w_iw_l`$ by the possible
residues. Since $`z_i\le y_i+cw_i`$,
```math
\ell(y_i y_l)\ge (1-c^2)w_iw_l-c(w_i y_l+w_l y_i).
```
The same lower bound holds on the diagonal for $y_i^2$ since
$`y_i+cw_i\ge w_i`$. Summing over ordered pairs and adding the
narrow diagonals yields
```math
(1-c^2)N^2-2cNV\le D-m-4q\lt 2.188k.
```
Consequently $`N<0.0485k`$ by substitution at $k\ge1000$,
$c\le4/k$, $V\le k/3$. Again (1) follows.

## 2. Using the parity of the outside labels

Set $r=k-m-2q-A$. By (1) we have
```math
F=\sum(z_i-b_i)=u+r-U+L\lt r+1,
\qquad \sigma=\sum(\lfloor2z_i\rfloor-2b_i)\le2r+1 .
```
In particular $r\ge0$. Internal scores in the two groups are
at most their label products. Writing $B_0$ for the score outside,
```math
B\le C(k-r)+(\sigma-1)q+B_0-C(A). \tag{2}
```
At $r=0$ this forces ordinary gain at least $j$ for the $z_i$
with error $`F<1`$. The last step of the
[mixture argument](integer-upgrade.md#4-excluding-a-mixture)
gives a shifted witness of sum at most $`k+F+9\delta<T`$,
a contradiction.

Suppose $r\ge1$ and $\sigma\le2r$. Then $`V<A+r+1`$, and using
$B_0\le C(A+r+1)$ in (2) gives
```math
B-C(k)\le A+r-rm-q .
```
For $m\ge1$ this is at most $`A+1-m-q<0`$. For $m=0$ it equals
$`k-3q<0`$.

There remains $\sigma=2r+1$. The ordinary coordinates $2z_i$ on
the outside have integer-part sum $2(A+r)+1$ and total error
$`2F-\sigma<1`$. Their ordinary scores $`\lfloor (2z_i)(2z_l)/4\rfloor`$
dominate the shifted scores there. The coarse bound gives
$B_0\le C(A+r)+10$. Now (2) gives $B-C(k)\le10-rm$,
so $m\le9$ and $`q>k/3`$.

Add to the ordinary list $m$ twos and $q$ fours. All scores still
dominate the original ones edge by edge, and the integer-part sum
is $2k+1$. By the same coarse bound the total excess over the
original score is at most nine. Yet the exact copies of $Q$ in
$G_2$ number at least $`2q-T/Q>10`$, by the tight-edge weights
on the members above $Q$. If any outside or $G_1$ entry scored
less against an exact copy than its ordinary bound, it would lose
against every copy. Hence all these edges attain the ordinary
bounds. Replacing all of $G_2$ by $Q$ preserves or increases every
score, so minimality forces all $q$ copies to be exact. The
[exact block theorem](integer-upgrade.md) gives precisely row 4.

## 3. Moving from broad intervals to narrow ones

Assume $W\le0.27k$. Let $R=V-W$ be the mass in the broad
intervals outside their narrow groups. We show
```math
8hR^2\lt (2k+W-Y)^2,\qquad h=\min(q+n/2,0.20k). \tag{3}
```
For each broad entry $`x_i=s_i+v_i`$ use its label $s_i=1,2$.
Write $`A_*=\sum s_i`$, $`U_*=\sum v_i`$ on the broad intervals.
Internal scores are at most the label products. Each entry
counted in $R$ is above $s_i(1+\delta)$ and has no tight
neighbor in either broad interval. Indeed it exceeds the product
threshold for the label product against every broad entry, and
$`(4/3)Q_5<3`$.

For $y$ outside the broad intervals let $\ell_2(y)$ be the mean
loss $\ell(xy)$ over $x\in G_2$, or zero when $q=0$. If $y$ is
a tight neighbor of $x_i$ counted in $R$, then for some $b\ge1$
```math
y=a_b/x_i\lt (b-c)/s_i,\qquad s_i y\ge b-v_i y.
```
Thus $`f(y)<b/s_i`$ and, for $x\in G_2$,
$`f(xy)\le\lfloor 2y+c\rfloor<2b/s_i`$. By integrality,
```math
1\le 2\ell(y)+v_i y,\qquad
1\le\ell_2(y)+2v_i y/s_i\quad(q\gt 0).
```

Write $\lambda_{iy}$ for the tight-edge weights from these $x_i$
to the outside. For $`h>0`$ take the weighted average of the last
two bounds with weights $n/2,q$. Multiply by $h\lambda_{iy}/y$
and sum over the edges. Since $`\sum_i\lambda_{iy}\le y`$,
$`\sum_y\lambda_{iy}=x_i`$ and $`2x_i/s_i\le8/3`$, we obtain
```math
h\sum_{i,y}\lambda_{iy}/y
\le n\sum_y\ell(y)+q\sum_y\ell_2(y)+\tfrac83 hU_* . \tag{4}
```
Let $D_W$ be the contribution to $D$ from outside diagonals and
pairs with both ends outside. The contribution from the broad
intervals alone is at least
```math
\sum s_i^2+2A_*U_*+U_*^2\ge T-W+Y+2(A_*-1)U_*,
```
since $`\sum s_i^2\ge T-W+Y-2U_*`$. Also
$`A_*\ge3(T-W)/4`$ gives $`A_*-1\ge8h/3`$. Keeping the cross losses
in (4) now gives
```math
D_W+2h\sum_{i,y}\lambda_{iy}/y\lt 2k+W-Y.
```
Finally $`\sum_{i,y}\lambda_{iy}y\le\sum_y y^2\le D_W`$, so
Cauchy–Schwarz gives (3) from $`R=\sum_{i,y}\lambda_{iy}`$.
It also holds trivially for $h=0$.

## 4. Numerical consequences of (3)

Put $t=R/k$, $y=Y/k$, $w=W/k$. Then $0\le t\le w$.
The nonunit members of the first broad interval have no tight
neighbors there, so $n\ge T-2W-2Y$. The second gives
$q\ge(1-c)(Y-R)/2$. Thus
```math
h/k\ge\min\{0.20,\ (1/2-w-y)_++0.498(y-t)_+\}.
```

For $w\le0.24$ set $z=(0.26-y)_+$. Then $h/k$ is at least
$\min(0.20,0.498(0.26-t)+0.502z)$ and $2+w-y\le1.98+z$.
If $0.081\le t\le0.24$ these bounds contradict (3). Indeed
$`8000t^2\cdot0.20>2.24^2`$ and
```math
8000\cdot0.498\,t^2(0.26-t)\gt 1.98^2
```
by checking both endpoints, as the only interior stationary point
is a maximum. Adding $8000t^2\cdot0.502z$ more than covers the
increase from $1.98^2$ to $(1.98+z)^2$ for $0\le z\le0.26$.

For $w\le0.27$ and $y\ge0.40$ we have
$h/k\ge0.498(0.40-t)$. On $0.051\le t\le0.27$ again
```math
8000\cdot0.498\,t^2(0.40-t)\gt 1.87^2
```
by both endpoints, contradicting (3).
In either case $`V/k=w+t<0.321\le1/3-12/k`$,
so the narrow-group argument applies.
