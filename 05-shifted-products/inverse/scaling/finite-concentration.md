# Effective concentration for every phase

This gives a finite substitute for the limiting-support argument in [the uniform catalogue, Section 2](../stability/uniform-catalogue.md). The estimate holds even when $ck$ approaches zero arbitrarily fast and a rounding phase approaches 1.

Write $S=k+u$ with $k$ a positive integer, $`0\le u<1`$, $C(k)=k(k-1)/2$, $f(v)=\lfloor(1-c)v+c\rfloor$, $\delta=c/(1-c)$, $a_j=j+(j-1)\delta$ and $`Q_j=\sqrt{a_j}`$ for $j\ge1$. For $`d\in\mathcal D=\{2,3,5,6,7\}`$ put
```math
X_d=dS/Q_d,\quad
H_d(p)=\frac{p^2-dp+r(d-r)}{2d},\quad r=p\bmod d .
```

**Theorem.** Suppose
```math
0\lt \epsilon\le10^{-6},\qquad k\ge10^5\epsilon^{-4},\qquad
0\lt c\lt 1 .
```
Let a finite positive vector $y$ of total mass $T\le S$ have score $`B=\sum_{i<j}f(y_i y_j)`$ satisfying
```math
B\ge C(k),\qquad
B\ge H_d(\lfloor X_d\rfloor)\quad(d\in\mathcal D,\ ck\le4).
```
For $`ck>4`$ only $B\ge C(k)$ is needed among these comparisons. Assume nonnegative edge weights supported on the tight edges $`y_i y_j=a_m`$, $m\ge1$, whose sum at vertex $i$ is $y_i$. These hypotheses hold for any maximum-score vector of minimum total mass, by the multiplier argument in [the stability proof](../stability/stability-window.md) and the construction using $\lfloor X_d\rfloor$ units, grouped into copies of $Q_d$ and at most $d-1$ copies of $1/Q_d$. Put $I=u-(B-C(k))/k$. Then one of the following holds.

1. **Integer groups.** There are disjoint groups $`G_1,G_2`$ with
   $`Q_{j^2}\le y_i\le j+k^{-2/3}`$ for $i\in G_j$. The mass outside the groups is at most $100\epsilon k$ and
   $`\displaystyle \frac{3c}{8}\sum_{i\in G_2}y_i\le \sum_{j=1,2}\sum_{i\in G_j}(y_i-j)\le2,\qquad u-22\epsilon\le I\le u.`$
2. **One nonintegral row.** For some $d\in\mathcal D$ there are at least $(1-500\epsilon)k/\sqrt d$ exact copies of $Q_d$. The mass outside these copies is at most $500\epsilon k$. Moreover put
   $`\displaystyle b_d=S(1-\sqrt d/Q_d),\qquad L_d=\frac{\sqrt d-1}{2}+b_d+\frac{\{X_d\}}{\sqrt d}.`$
   Necessarily $ck\le(3-\sqrt d)/(1-1/d)+200\epsilon$. If $`\{X_d\}\le1-100\epsilon`$, then $`L_d-70\epsilon\le I\le L_d+1/k`$.

In particular $\epsilon=10^{-13}$ works for $k\ge10^{57}$, with exceptional mass below $10^{-10}k$. If $ck\le4$, every $`\{X_d\}\le1-100\epsilon`$ and a single cost among $`u,L_2,L_3,L_5,L_6,L_7`$ is at least $71\epsilon$ smaller than all the others, the corresponding alternative is forced.

## 1. A common squarefree part from three coordinates

Write $\ell(v)=v-f(v)$. We have $k-1\le T\le k+1$ and
```math
D=T^2-2B=\sum_i y_i^2+2\sum_{i\lt j}\ell(y_i y_j)\le 3k+1\le4k .
\tag{1}
```
The mass below 1 is at most $2\sqrt k$ by retaining the diagonal and mutual losses of that set. The mass above $x$ is at most $4k/x$. In particular at least $k/20$ coordinates lie in $`[1,8]`$.

Divide $`[1,8]`$ into 140 intervals of length $1/20$. In a most populated interval at least $k/4000$ coordinates have total incident loss at most $40000$, since the number excluded everywhere is at most $k/10000$. Among those retained, choose three different coordinates with each mutual loss at most $\eta=10^9/k$. Each choice excludes at most $40000/\eta$ other coordinates, so this is possible. All three products have the same score $d_0$ with $1\le d_0\le64$ because the products vary by at most $16/20$ and each differs from its integer score by at most $\eta$. For any one of these coordinates $x$, dividing the product of the two incident products by the third gives
```math
d_0/\sqrt{d_0+\eta}\le x\le (d_0+\eta)/\sqrt{d_0},
\qquad |x-\sqrt{d_0}|\le\eta.
```

Retain provisionally the other coordinates with
```math
1\le y_i\le\epsilon^{-1},\qquad \ell(xy_i)\le\epsilon/1024 .
```
Define $`p_i=f(xy_i)`$ and $`s_i=p_i/\sqrt{d_0}`$. For all retained indices,
```math
|y_i-s_i|\le\epsilon/1024+\eta/\epsilon\le\epsilon/512,\qquad
|y_i y_j-s_i s_j|\lt 1/200 .
\tag{2}
```
The lower bound on $k$ gives the first inequality on the error scale, and $`(2/\epsilon+\epsilon/512)\epsilon/512<1/200`$ gives the second.

Discard all $i$ with $`d_0\nmid p_i^2`$. Within a discarded residue class $`p_i\bmod d_0`$, each pair has $`s_i s_j`$ at distance at least $1/64$ from an integer. Its loss is at least $`1/64-1/200>1/100`$. If the discarded multiplicities are $n_r$, (1) implies $`\sum_r n_r(n_r-1)\le400k`$. By Cauchy–Schwarz the number discarded is at most $64+160\sqrt k\le161\sqrt k$. Writing $d_0=h^2 q$ with $q$ squarefree, the retained labels now satisfy $`s_i=m_i\sqrt q`$ for positive integers $m_i$, since $hq\mid p_i$.

Discard also all $i$ with $`y_i<Q_{s_i^2}`$. Every pair in this last discarded set has
```math
y_i y_j\lt \sqrt{a_{s_i^2}a_{s_j^2}}\le a_{s_i s_j} .
```
Indeed $(rs-c)^2-(r^2-c)(s^2-c)=c(r-s)^2$. Its score is at most $`s_i s_j-1`$, so its loss is at least $1-1/200$ by (2). Hence there are at most $3\sqrt k$ such coordinates.

Call the surviving set $G$ and its complementary mass $W$. Counting the low and large coordinates, $x$ itself, excessive losses to $x$, and the two discarded sets gives
```math
W\le 2\sqrt k+4\epsilon k+8+
\frac{40000\cdot1024}{\epsilon^2}+
\frac{164\sqrt k}{\epsilon}
\le5\epsilon k .
\tag{3}
```
For the last inequality divide by $\epsilon k$ and use $\sqrt k\ge\sqrt{10^5}\epsilon^{-2}$.

## 2. Costs of the rows including rounding

On $G$ put $`v_i=y_i-s_i\ge0`$, $`U=\sum_G v_i`$, $w=S-T$, $Z=U+w$, and $`A=\sum_G s_i/k`$. By (2)–(3), $`\max_G s_i\le2/\epsilon`$ and $A\ge1-7\epsilon$, using $`|G|\le T`$. As $`s_i s_j`$ is integral and $`y_i y_j<s_i s_j+1`$, the internal losses total at least $`(kA-\max_G s_i)U`$. Thus $U\le2$ by (1).

The losses on edges from $i\in G$ to the complement sum to at least $`\{y_iW\}`$ by integrality. Use $2kI=S^2-2B-k-u^2$, the diagonal, and $(S^2-T^2)/(2k)\ge w A$. We get
```math
I\ge\sum_{i\in G}\frac{s_i}{k}
\left(\frac{s_i-1}{2}+Z+\frac{\{y_i W\}}{s_i}\right)-6\epsilon.
\tag{4}
```
Indeed the discarded error is at most $`(1-A)/2+U\max_G s_i/k+1/(2k)\le6\epsilon`$. All the row costs inside parentheses are nonnegative.

For any real $b$, if $`v_iW\le s_i(Z-b)`$ then
```math
Z+\frac{\{y_iW\}}{s_i}\ge b+\frac{\{s_i(S-b)\}}{s_i}.
\tag{5}
```
This follows by comparing floors in $`y_iW\equiv s_i(S-Z)+v_iW\pmod1`$, using $`s_i\sum_G s_j\in\mathbb Z`$ and $v_i\ge0$.

Put $`\alpha_j=1-\sqrt j/Q_j`$. For $j\ge1$,
```math
\frac c2(1-1/j)\le\alpha_j\le\frac{c}{1+\sqrt{1-c}},\qquad
Z\ge w+\sum_{i\in G} y_i\alpha_{s_i^2}.
\tag{6}
```
The bounds follow from $\sqrt j/Q_j=\sqrt{(1-c)/(1-c/j)}$ and $`y_i\ge Q_{s_i^2}`$. If $`ck>4`$ and $`q>1`$, all labels are at least $\sqrt2$, so $`Z\ge c(T-W)/4>1-6\epsilon`$. Then (4) gives $`I\ge(1-7\epsilon)((\sqrt2-1)/2+1-6\epsilon)-6\epsilon>1`$, impossible since $I\le u$. Thus $`ck>4`$ leads directly to the integer argument in Section 4.

Now suppose $ck\le4$, so $`c<1/1000`$ and $\alpha_j\le0.51c$. With $p=\lfloor X_d\rfloor$, $x'=p/\sqrt d-k$ and $r=p\bmod d$, the assumed comparisons give
```math
I\le u,\qquad I\le
L_d-\frac{(x')^2-\sqrt d\,x'+r(d-r)/d}{2k}
\le L_d+1/k .
\tag{7}
```
Here $0\le L_d\le4$ since $cS\le4+c$ and (6) holds.

Some label is below 3. Otherwise (4) gives $I\ge A(1+Z)-6\epsilon$, so $I\le1$ forces $Z\le14\epsilon$. But (6) then gives $0.4ck\le Z$, hence $ck\le35\epsilon$. By (7) with $d=2$ this implies $`I<0.92`$, contradicting $I\ge1-13\epsilon$. Therefore $q=1$ or $q\in\mathcal D$.

## 3. Excluding the larger multiples

Suppose first $q=d\in\mathcal D$. Since $T-W\ge(1-6\epsilon)k$, (4) and (6) give
```math
1\ge I\ge(1-7\epsilon)
\left(\frac{\sqrt d-1}{2}+(1-6\epsilon)\frac{ck}{2}(1-1/d)\right)-6\epsilon
\ge\frac{\sqrt d-1}{2}+\frac{ck}{2}(1-1/d)-40\epsilon .
```
This gives the asserted necessary bound on $ck$.

Let $H$ be the mass in $G$ with $m_i\ge2$. We prove $`H<200\epsilon k`$. For $m\ge2$,
```math
\alpha_{m^2d}-\alpha_d
\ge \frac{\sqrt{1-c}}2\frac{c}{d}(1-m^{-2})\ge c/20
```
by the derivative of $(1-x)^{-1/2}$. Since $`b_d=S\alpha_d`$, (6) gives
```math
Z-b_d\ge cH/20-0.51cW .
\tag{8}
```
If $H\ge200\epsilon k$, the right side is at least $\delta W$ by (3).

**Tight edges control the error in (5).** Any vertex in $G$ with $`v_i>\delta s_i`$ has no tight edge to $G$. Indeed $`y_i y_j>(1+\delta)s_i s_j\ge a_{s_i s_j}`$ while $`y_i y_j<s_i s_j+1\le a_{s_i s_j+1}`$. By summing the edge weights, the total mass of these vertices is at most $W$. For all remaining rows we can use (5) with $b=b_d$ under the assumed lower bound on $H$. For $s_i=m\sqrt d$ the resulting cost exceeds or equals $L_d$ plus
```math
\frac{(m-1)\sqrt d}{2}
-\frac{\lfloor m\{X_d\}\rfloor}{m\sqrt d}
\ \ge\ (m-1)\left(\frac{\sqrt d}{2}-\frac1{m\sqrt d}\right).
```
This is at least $1/3$ for $m\ge2$. Even after removing the exceptional rows the total weight is at least $1-12\epsilon$, and the weight of the larger multiples is at least $H/k-2/k-5\epsilon$. Hence (4) implies
```math
I\ge (1-12\epsilon)L_d+
\tfrac13(H/k-2/k-5\epsilon)-6\epsilon
\ge L_d+H/(3k)-56\epsilon .
```
This contradicts (7), proving the bound on $H$.

The group with label $\sqrt d$ has mass at least $T-W-H$. Within this group any entry strictly above $Q_d$ has no tight neighbor in the group, so these entries have mass at most $W+H$. Thus the exact copies have mass at least $T-2(W+H)\ge(1-411\epsilon)k$. Since $\sqrt d/Q_d\ge1-0.51c\ge1-\epsilon$, their number has the claimed lower bound.

For the additional estimate when $`\{X_d\}\le1-100\epsilon`$, discard again only the rows with $`v_i>\delta s_i`$. On the remaining rows of label $\sqrt d$,
```math
s_i(S-Z)+v_iW\le X_d+s_i(0.51c+\delta)W
\le X_d+100\epsilon
```
by (8). In fact the last bound is strict since $`s_i<3`$, $`\delta<1.01c`$, $ck\le4$ and (3) holds. Thus the floor cannot exceed $\lfloor X_d\rfloor$, giving the same lower bound $L_d$ as in (5). For the larger multiples their diagonal term alone exceeds the smallest diagonal by at least $1/\sqrt d$. Including $Z\ge b_d-0.51cW$ their cost is at least $L_d-11\epsilon$. In (4) the retained weight is at least $1-12\epsilon$, giving $I\ge L_d-70\epsilon$.

## 4. Integer groups

Let $q=1$. Use (5) with $b=0$. Rows on which $`v_i W>s_i Z`$ have combined label sum at most $UW/Z\le W$ if $`Z>0`$, and there are none otherwise. The other rows of label $m$ cost at least
```math
u+(m-1)/2-\lfloor mu\rfloor/m,
```
which is at least $u$ and at least $u+1/3$ for $m\ge3$. With $H$ now the mass in $G$ of labels at least 3, the same accounting gives
```math
I\ge(1-12\epsilon)u+\tfrac13(H/k-2/k-5\epsilon)-6\epsilon
\ge u+H/(3k)-20\epsilon.
```
Thus $H\le60\epsilon k$ since $I\le u$. From the remaining two labels discard entries with $`v_i>k^{-2/3}`$. They number at most $2k^{2/3}$ by $U\le2$, each of size below 3. The total outside mass is at most $5\epsilon k+60\epsilon k+6k^{2/3}\le100\epsilon k$. Finally (6) applied to the retained label 2 gives the stated lower bound for its deviation. This proves both alternatives.
