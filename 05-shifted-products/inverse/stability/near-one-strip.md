# Excluding the near-1 branch at the last transition

Let $k\ge1000$, $`0\le u<1`$, $3+64/k\le ck\le24/7$ and
$f(v)=\lfloor(1-c)v+c\rfloor$. Put $q=\sqrt{(2-c)/(1-c)}$
and $C(k)=k(k-1)/2$. Choose a maximizing vector of minimum sum
$T\le k+u$ and drop zeros. We use its nonnegative tight-edge
weights with vertex sums equal to the coordinates, as in the
[stability proof](stability-window.md).

**Proposition.** If the mass in $`[1,1.1)`$ is at least $0.30k$,
the vector cannot beat the [stable value](../stable-formula.md)
$C(k)+P_c(u)$. Suppose also that in the other branch
[effective concentration](../scaling/critical-concentration.md)
guarantees the number of exact copies of $q$ required by the
[two-value splitting lemma](../two-value-cutoff.md). Then, since
the stable value is attainable for $k\ge8$, the maximum is
```math
\max\left\{C(k)+P_c(u),\
\max_{\substack{n,\ell\ge0\ {\rm integers}\\nq+\ell/q\le k+u}}
 n(n+\ell-1)\right\}.
```

## 1. Remove the exact ones

Suppose the full score exceeds the stable value, hence is at least
$C(k)+1$. Then $`T>k`$. In fact the full diagonal plus twice the
pair losses is at least $T-1/4$, by keeping the diagonal at or above
one and the squared mass below one, and $T^2-T+1/4$ is too small
for twice the score when $0\le T\le k$.

Remove the $N$ exact ones. Put $p=k-N$, and write $Z$, $B$ for
the remaining mass and score. Thus $`p<Z<p+1`$. The sum of scores
against one removed copy, or a hypothetical one if $N=0$, is
at most $p-1$. Indeed it is an integer at most $p$, and equality
with $p$ would realize the whole improvement as a tail of error
$Z-p\le u$. Thus $B\ge C(p)+N+1$ and
```math
D=Z^2-2B\lt 5p-2k-1\lt 5Z-2k . \tag{1}
```
Write $s$ for the mass below one. Split the remaining coordinates
above one into the following groups.

| Symbol | Range | Number | Mass |
|---|---|---:|---:|
| $x$ | $(1,q)$ | $n$ | $X$ |
| $y$ | $`[q,2.2)`$ | $a$ | $Y$ |
| $z$ | $`[2.2,\infty)`$ | $b$ | $H$ |

There are no tight edges from the $x$ group to itself or the removed
ones. The tight-edge weights therefore give $X\le Z/2$.
Throughout we have $`c<0.0035`$, $`cZ<3.44`$ and $`q<1.42`$.
Write $V=X+Y+H=Z-s$, $R=n+a+b$, and let $t_i$ denote the
remaining coordinates.

### Few entries in $(1,q)$

If $`n<2\sqrt k`$, our hypothesis yields $N\ge0.30k-1.1n$, so
$`Z<0.70k+2.2\sqrt k+1<0.771k`$. Then
```math
R\le n+(V-n)/\sqrt2,\qquad R^2\le (V^2+nV)/2,
\qquad \sum_{t_i\gt 1}t_i^2\ge \sqrt2 V-(\sqrt2-1)n
```
by convexity and $x(\sqrt2-x)\le\sqrt2-1$. Since $v-f(v)\ge c(v-1)$,
```math
\begin{aligned}
D&\ge s^2+(1-c)\sum_{t_i\gt 1}t_i^2+c(V^2-R^2)\\
 &\ge s^2+1.414 V+1.5V^2/k-1.8n-4\\
 &\ge 1.414 Z+1.5Z^2/k-3.6\sqrt k-8 .
\end{aligned}
```
Indeed $`cV<2.65`$, the derivative of $1.414 V+1.5V^2/k$ is
below $3.8$, and $s^2-3.8s\ge-3.61$.
But $`2-3.586w+1.5w^2>0.125`$ on $0\le w\le0.771$,
and $`0.125k>3.6\sqrt k+8`$. This contradicts (1).

## 2. The four-vertex inequality

Now $n\ge2\sqrt k$. Write $\eta(v)=(1-c)v+c-f(v)$
and let $F$ be the sum of $\eta$ over
ordered distinct pairs above one. Thus
```math
D\ge s^2+(1-c)\sum_{t_i\gt 1}t_i^2+c(V^2-R^2)+F .
\tag{2}
```
Take two different indices in each of the first two groups,
with respective entries $x,x'$ and $y,y'$. Then
```math
\eta(xx')+\tfrac14\eta(yy')
+\tfrac12\big(\eta(xy)+\eta(x'y')\big)\ge c/4 . \tag{3}
```
If either mixed product is below $q^2$, its score is one and
its fractional loss exceeds $0.4$. Otherwise
$xx'+yy'/4\ge\sqrt{(xy)(x'y')}\ge q^2$. The two internal
scores are at most 1 and 4, so the first two terms in (3)
sum to at least $(1-c)q^2+5c/4-2=c/4$.

Set $r=\min(n,2a)$. Averaging (3) over the four vertices yields
```math
F\ge \tfrac c4(r^2-2r). \tag{4}
```
Indeed $r^2-2r$ is at most $n(n-1),4a(a-1),2na$, respectively,
and for $a\le1$ the claim is automatic.

## 3. From counts to masses

Set $U=X-n$, $\Delta=Y-2a$, $\Gamma=H-3b$, $A=(V+X)/2$.
Write $`F_{xy},F_{xz}`$ for the corresponding mixed losses in
one direction. On individual edges we have
```math
2-xy\le2\eta(xy),\qquad 3-xz\le5\eta(xz).
```
Only products below 2 and 3 need checking, respectively.
These are at least $\sqrt2$ and $2.2$, so the corresponding losses
exceed $0.4$ and $0.19$. Summing gives
```math
\Delta_-\le(YU+2F_{xy})/n,\qquad
\Gamma_-\le(HU+5F_{xz})/n ,
```
where $v_-=\max(-v,0)$ and $v_+=\max(v,0)$.
Reserve a fraction $`\theta=3k/n^2+15/n<1`$ of $F$.
Since $`F\ge2(1-c)(n-1)U+2F_{xy}+2F_{xz}`$ and
$Y+H\le k+1$, we have
```math
\theta F\ge5.5(\Delta_-+\Gamma_-).
\tag{5}
```
In particular $`6k(1-c)(1-1/n)>5.5(k+1)`$.

The count satisfies
$A-R=U+H/6+\Delta/2+\Gamma/3$.
Using $y^2\ge4y-4$ and $z^2\ge6z-9$ in (2) gives
```math
\begin{aligned}
D\ge{}&s^2+(1-c)(2V-X+H)+c(V^2-A^2)\\
 &+c(A+R)(U+H/6)+\alpha\Delta+\beta\Gamma+F,\\
\alpha={}&2(1-c)+c(A+R)/2,\qquad
\beta=3(1-c)+c(A+R)/3.
\end{aligned}
```
Both coefficients lie between 1 and $5.5$, so (5) pays for
their negative parts. Also $r\ge X-U-s-H-\Delta_+$, using
$X\le Z/2$ in $2a=V-X-H-\Delta$. Thus (4) gives
```math
(1-\theta)F\ge
\frac{cX^2}{4}-\frac{cX}{2}(U+s+H+\Delta_+)-10 .
```
Here $`c(2r+\theta r^2)/4\le c(3k+17n)/4<10`$ since $n\le Z/2$.

Now $`cX/2<0.86`$ and $A+R\ge X$. The positive terms pay for the
subtractions involving $U,H,\Delta_+$. Using $`c(2V-X)<7`$ and
$V=Z-s$ therefore gives
```math
\begin{aligned}
D&\ge s^2+2V-X+c(3V^2-2VX)/4-s-17\\
 &\ge \tfrac32 Z+\tfrac c2 Z^2
       +s^2-(3+5cZ/4)s-17\\
 &\ge \tfrac32 Z+\tfrac c2 Z^2-31 .
\end{aligned}
```
The last step completes the square. Together with (1) this yields
$`2k-3.5Z+cZ^2/2<31`$. The left side decreases up to $k+1$
and is at least $(ck-3)k/2-0.5\ge31.5$ there. This contradiction proves
the proposition.
