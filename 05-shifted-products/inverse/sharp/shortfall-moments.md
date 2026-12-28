# Plateau lengths, jumps and moments from the record times

This gives a second derivation of the [shortfall law](../last-exception.md)
from [the records](monotone-start.md), with a convergence rate. Write
```math
\alpha=\sqrt2,\quad p=1+\alpha,\quad U=p^2,\quad L=6-2\alpha,\quad
A=1/\sqrt L,\quad b=\alpha L/4,\quad X=L/c,\quad K(X)=k_0(L/X).
```
If $k,k+t$ are consecutive recorded indices, then $K(X)=k+1$ on
$`(\tau_k,\tau_{k+t}]`$. Normalize the shortfall, full plateau length
and next jump by the same factor,
```math
Y=\frac{X-K(X)}{A\sqrt X},\qquad
W=\frac{\tau_{k+t}-\tau_k}{A\sqrt X},\qquad J=\frac{t}{A\sqrt X}.
```

**Results.** The sets of subsequential limits as $X\to\infty$ are
```math
Y:\ [0,1+2\alpha],\qquad W:\ [0,2\alpha],\qquad
J:\ [\alpha-1,2+\alpha].
```
In particular the limsup of the length of the current plateau in the original
parameter $c$, divided by $c^{3/2}$, equals $2\sqrt2/L$.
Under logarithmic averaging the limiting moments include
```math
\begin{array}{c|cc}
 &\text{mean}&\text{second moment}\\ \hline
 Y&3/\log U&(1+2\alpha)/\log U+p/2\\
 W&4(4-\alpha)/(3\log U)&15\alpha/(2\log U)-3p/4\\
 J&(4-\alpha)/\log U&(3/2+3\alpha)/\log U-p/4
\end{array}
```
These averages weight a plateau by its logarithmic length. Uniform sampling
of $X$ has different limits depending on the final phase. Section 4 gives
a sharp second term for the shortfall distribution near zero.

## 1. Two return times give two rectangles

Put $B_j=(L/8)U^j$, $z=\sqrt{X/B_{2m+1}}$ on a cycle
$`B_{2m+1}\le X<B_{2m+3}`$. Define
```math
a=p/z+z/p,\qquad e=z/p,\qquad
(d,g)=
\begin{cases}
(z,z-1/z),&1\le z\lt p,\\
((1-1/p)z,(1-1/p)z-(1+p)/z),&p\le z\lt U .
\end{cases}
```
Set $`h=d-e,\ w=a-g`$. For each $z$ choose $(r,v)$ uniformly by
area on the union of the following two rectangles, of total area $2\alpha$.
The columns on the right specify the limiting quantities.
```math
\begin{array}{c|ccc}
\text{rectangle}&Y&W&J\\ \hline
0\lt v\lt h,\quad 0\lt r\lt a & r+v&a&a-e\\
h\lt v\lt d,\quad 0\lt r\lt w & r+v&w&w+h
\end{array} \tag{1}
```
Let $\Phi_f(z)$ denote this average of $f(Y,W,J)$.
For $B=B_{2m+1}$, uniformly in every subinterval $`I\subset[B,U^2B]`$,
```math
\int_I f(Y,W,J)\,\frac{dX}{X}
=\int_I \Phi_f(\sqrt{X/B})\,\frac{dX}{X}+O_f(B^{-1/4}).
\tag{2}
```
This holds for bounded Lipschitz $f$ and also for
$`f=\mathbf1_{\{Y\le s\}}`$ uniformly in $s$.

To prove (2), write $\epsilon_k=\lceil\alpha(k-1/2)\rceil-\alpha(k-1/2)$,
and use $`r_j,t_j`$ from Sections 5–6 of the record calculation. In
$`[B_j,B_{j+1})`$, records differ from the indices $`\epsilon_k<r_j`$
by $O(B^{1/4})$ insertions and deletions. The fixed displacement $L/8$
of the block endpoints in that calculation costs $O(1)$ terms.
Every actual or ideal plateau here has length $O(\sqrt B)$ in $X$,
by (10)–(11) there and the return times. Thus discarding altered pairs of
consecutive indices costs $O(B^{-1/4})$ in (2). The same estimates allow
cutting by $k\in I$ instead of $X\in I$, at cost $O(B^{-1/2})$,
since only $O(1)$ records lie within $O(\sqrt B)$ of each cut.

At the remaining indices set $`v=\sqrt k\,\epsilon_k/(Ab)`$ and
$r=(X-\tau_k)/(A\sqrt k)$. The record timing estimate gives
```math
\tau_k=k+k\epsilon_k/b+O(B^{1/4}),\qquad Y=r+v+O(B^{-1/4}).
```
Evaluate the coefficients in (1) at $z=\sqrt{k/B}$.
The two cutoffs $`r_j,r_{j+1}`$ for $\epsilon_k$ become exactly $d,h$
for $v$. The next ideal index is obtained by one of two returns,
```math
\begin{array}{c|cc}
& t & \epsilon_{k+t}-\epsilon_k\\ \hline
\epsilon_k\lt r_{j+1}&t_{j+1}-t_j&r_j-r_{j+1}\\
r_{j+1}\lt \epsilon_k\lt r_j&t_{j+1}&-r_{j+1}.
\end{array}
```
Since $`t_j/r_j=(B_j+L/8)/b`$, dividing $t$ by $A\sqrt k$
gives $a-e$ and $w+h$, respectively, up to $O(B^{-1})$.
The change in the scaled vertical coordinate adds $e$ or $-h$
to these jumps, giving $W=a$ or $w$ up to $O(B^{-1/4})$.
Thus integration over a single plateau amounts to integrating in $r$
over the indicated rectangle with factor $A/\sqrt k$. All errors so far
cost $O_f(B^{-1/4})$ after summation. For the shortfall indicator, shifting
the cut $r+v=s$ by $O(B^{-1/4})$ changes at most this much $r$-length.

It remains to replace $\epsilon_k$ by a uniform variable. Split the
indices into blocks of a Pell denominator $Q\asymp B^{3/4}$ as in
Section 4 of the record calculation, cutting at the two phase boundaries.
Within each block freeze $z$, $\sqrt k$ and their reciprocals at the
left endpoint. Their relative variation is $O(B^{-1/4})$.
The cutoffs in $\epsilon_k$ are constant within each phase block, and
there are $O(B^{1/4})$ relevant indices per grid by separation.
After integrating in $r$, the functions of $\epsilon_k$ on the two
cutoff intervals have uniformly bounded variation, also for the shortfall
indicator. The grid count differs from the uniform count by $O(1)$ on
each interval, hence also for these functions by integration by parts.
The total grid error is $O(B^{1/4}/\sqrt B)$. A partial grid costs
the same by separation. Unfreezing the smooth factors in the integral
costs $O(B^{-1/4})$. The resulting area element is precisely
```math
\frac{A}{\sqrt k}\,dk\ \frac{Ab}{\sqrt k}\,dv\,dr
=\frac{dk}{k}\frac{dv\,dr}{2\alpha}.
```
This proves (2). It also explains why the two rectangles agree with the
fundamental region obtained by the translated-lattice method.

## 2. Extremes, including exceptional records

The joint law (1) attains the interiors of all three asserted ranges in
its marginal supports. For example $w$ decreases from $2\alpha$ to
zero on the first phase. The jump branches $p/z$ and $(1+p)/z$
on their respective ranges already cover the claimed jump interval in
closure. The shortfall bounds follow from the translated-lattice proof.
To rule out rarer exceptional lengths and jumps, consider the right endpoint
$X=\tau_{k+t}$ of a plateau. Take a convergent phase subsequence, identifying
$U$ with $1$. The old and new rows give limiting points $(r,v)$
and $(0,v')$ in the closed positive quadrant, respectively.
Indeed the timing estimate above holds for all records, so $r$ is the
limiting $W$. The lattice identification follows by using the corresponding
ceiling integers in Section 2 of the shortfall law.

No strictly positive point of smaller coordinate sum than $r+v$
can occur in this limiting translate. Such a point would give a strictly
later failing row at the endpoint. The basis is $D=(a,-e)$,
$B_0=(-g,d)$, in the piecewise convention of the table. Subtracting
$D$ gives $r\le a\le2\alpha$, including when $v=0$. This proves the
width bound. Since $c=L/X$, the normalized $c$-length equals
$W/L+o(1)$.

The difference of the two points is $mD+nB_0$ for integers $m,n$,
with positive coordinate sum equal to the limiting jump. Positivity also
follows from the record separation bound. When $`g>0`$, subtracting $B_0$
gives $v\le d$. The bounds $0\le ma-ng\le a$, $nd-me\le d$
leave only $(m,n)=(1,0)$ or $m=n\ge1$. In the latter case $m\ge2$
would allow subtraction of $D+B_0=(w,h)$ with both residual coordinates
positive. Thus the two ordinary jump formulas still suffice.

If $g=0$, then $z=1$ or $p$ and $m=0$ or $1$. For $m=0$
the jump is a positive multiple of $d=1$ or $\alpha$ bounded by
$1+2\alpha$ from the shortfall theorem, so it is at most $3$.
For $m=1$ we have $`r=a>0`$, so again $v\le d$ and $n\le1$.
The jump is $p+n$ at $z=1$ or $1+n\alpha$ at $z=p$.
Positivity puts both in $`[\alpha-1,2+\alpha]`$, completing the bounds.

## 3. Computing the averages

On a complete cycle use $dz/(z\log U)$. Equation (2) has summable
errors across successive cycles. It gives uniform error $O(1/\log T)$
for the shortfall distribution with measure proportional to $dX/X$
on $`[X_0,T]`$, for any fixed $`X_0>L`$. The same rate holds for every
fixed polynomial moment, since all variables are eventually bounded.

For a strip $`l<v<m,\ 0<r<q`$ with jump $j$ in (1), its contribution to
$`2\alpha\,\Phi_{Y^i W^s J^t}`$ is
```math
j^t\sum_{\nu=0}^i
\binom i\nu
\frac{q^{i-\nu+1+s}(m^{\nu+1}-l^{\nu+1})}
{(i-\nu+1)(\nu+1)} .
```
Substitute the two rows of (1) and integrate Laurent monomials $z^n$
against $dz/z$ on $`[1,p]`$ and $`[p,U]`$ to obtain the table.
The same strips give the small-width probability
```math
\Pr(W\le x)\sim \frac{3+\sqrt2}{16\log U}\,x^2 \qquad (x\downarrow0).
```
Indeed only the upper strips contribute. Their weight is
$`w\,dz/(2\alpha p\log U)`$, and $w$ vanishes with slopes
$-2\alpha/p$ and $-2/U$ at the right ends of the two phases.

For comparison, extend $\Phi_f(z)$ multiplicatively with period $U$.
For $T=B_{2m+1}z^2$, $`1\le z<U`$, uniform sampling of $X$ gives
```math
\frac1{T-X_0}\int_{X_0}^{T} f(Y,W,J)\,dX
=\int_0^1\Phi_f(z\sqrt x)\,dx+O_f(T^{-1/4}).
```
This follows by partial integration in (2) and summing the geometric scales.
For $f=Y$ the right-hand main term is nonconstant. Indeed
$\Phi_Y(1)=(2\alpha+1)/2$ and $\Phi_Y(p)=(2+\alpha)/2$,
with distinct one-sided limits from the right. If
$`2z^{-2}\int_0^z t\Phi_Y(t)\,dt`$ were constant, differentiation would
force $\Phi_Y$ to be constant almost everywhere.

## 4. The one-cycle error is sharp

Write $\Pr_B$ for probability with density $1/(2X\log U)$ on the cycle
$`[B,U^2B]`$. For every fixed $`0<s<1`$,
```math
\Pr_B(Y\le s)=\frac{s^2}{4\sqrt2}
+\frac{2L^{3/4}(1-1/p)}{3\log U}\,s^{3/2}B^{-1/4}
+O_s(B^{-1/2}\log B). \tag{3}
```

The event is the union over rows $k$ of the intervals
$`\tau_k<X`$, $X-k-1\le As\sqrt X$. They are disjoint for large $B$.
Otherwise two distinct points of a limiting lattice translate would belong
to $`r,v\ge0,\ r+v\le s`$, by the timing estimate. They stay distinct by
compactness of the lattice family. Translating both slightly in the positive
direction would then put both strictly inside $`r+v<1`$ in the open positive
quadrant, which lies in the fundamental region for every phase.

The right endpoint of each interval is $k+As\sqrt k+O(1)$. Subtract
the full expansion (10) of the record calculation, valid for every locally
feasible row, and set $D=2^{5/4}\sqrt{b/A}=\alpha L^{3/4}$. Then
```math
2\log U\,\Pr_B(Y\le s)
=\sum_{B\le k\le U^2B}\frac A{\sqrt k}\,G_k(\epsilon_k)+O(B^{-1/2}),
\quad
G_k(x)=\left(s-\frac{\sqrt k\,x}{Ab}+D\sqrt{\frac{x}{Ab}}\right)_+ .
```
Indeed only $O(\sqrt B)$ rows with $\epsilon_k=O(B^{-1/2})$
contribute, each with logarithmic length error $O(1/B)$.
Cycle endpoint cuts and possible parity obstructions at
$\epsilon_k\le10/k$ affect only $O(1)$ rows by rotation separation.

Replacing $`G_k(\epsilon_k)`$ by $`\int_0^1G_k(x)\,dx`$ in this weighted sum
costs $O(B^{-1/2}\log B)$ by partial summation. In detail, interval
discrepancy on every prefix is $O(\log B)$, so the same bound multiplied
by total variation holds for a fixed test function. Each $G_k$ has bounded
variation and $`G_k-G_{k+1}`$ has variation $O(1/k)$. The latter rises
linearly to the positive root of the inner expression for $G_{k+1}$, at
$x=O(k^{-1/2})$, then decreases to zero. Thus the successive variation
norms for the weighted differences sum to $O(B^{-1/2})$.
Substitution of $`u=\sqrt k\,x/(Ab)`$ gives
```math
\frac A{\sqrt k}\int_0^1G_k(x)\,dx
=\frac1{2\alpha k}
\left(\frac{s^2}{2}+\frac{2D}{3}k^{-1/4}s^{3/2}+O_s(k^{-1/2})\right).
```
Summing proves (3).
