# XV. The third main value enters at a sharp boundary

Use the normalization of [Part I](01-stable.md). Write
```math
H=\sqrt3,\quad \beta=(H-1)/2,\quad \lambda=ck,\quad
r=\sqrt{a_2},\quad Z=\sqrt{a_3},\quad z_4=\sqrt{a_4}.
```
In a row $k+u$, $`0\le u<1`$, denote by $`D_2,D_3`$ the maxima of
```math
d C(n)+n l\qquad (n,l\in\mathbb Z_{\ge0},\ nz_d+l/z_d\le k+u)
```
at $d=2,3$ respectively.

**Theorem.** Suppose $k\ge10^4$ and $`0\le c<1`$. Then
```math
\boxed{\begin{aligned}
u\le\beta+\lambda/3
&\quad\Longrightarrow\quad
\widehat F_c(k+u)=\max(C(k)+P_c(u),D_2),\\
u\le\beta+\lambda/3+1/2000
&\quad\Longrightarrow\quad
\widehat F_c(k+u)=\max(C(k)+P_c(u),D_2,D_3).
\end{aligned}} \tag{1}
```
The first line includes equality and its slope is best possible. In particular the first line covers the **entire row** at
```math
ck\ge(9-3\sqrt3)/2=1.9019237886\ldots .
```
At a strict win over the stable score in the first line, every least-mass maximizer uses only $r,1/r$, up to permutation and zeros. In the additional strip, such a maximizer either has this form or uses labels 1, 2, 3 at $Z$ as described in Section 6.

For the value, each $D_d$ that can beat the baseline needs only two numerator tests. At $P=\lfloor d(k+u)/z_d\rfloor$ or one higher take the least nonnegative $l\le P$ with $l\equiv P\bmod d$ making $n=(P-l)/d$ feasible. Indeed the low block gives $(l/z_d)^2\le3k+1$ at a strict win. The cost condition gives $P\le d(k+u)/z_d+(d-1)cl/(d-c)$, with last term below 1 when $`ck<2.59`$. The score is $(P^2-dP+dl-l^2)/(2d)$. Smaller numerators cannot help since their unrestricted scores are bounded by the ordinary choice at the floor. This follows by taking the least residue of $P$ modulo $d$, which gives the nondecreasing function $H_d(P)$ of [Part II](02-transition.md). At $ck\ge2.59$ only the first line is needed and [Part IV](04-last.md) supplies the reduction and evaluation.

The proof uses weighted high endpoints. For $\lambda\ge2.59$ apply the quantitative lemma and stabilization theorem of Part IV. Thus assume $`0\le\lambda<2.59`$, $`c<.00026`$, $`r<1.415`$, $`Z<1.733`$ and $u\le\beta+\lambda/3+.0005$ throughout. All terminating decimals are exact.

## 1. A bound at the unit anchor

For any $w\ge0$ write $`e(w)=(1-c)w+c\mathbf1_{\{f_c(w)>0\}}-f_c(w)`$. If a list $z_i$ has labels $`b_i=f_c(z_i)`$ summing to $k$ and shifted error $\sum e(z_i)\le.78$, then its score is at most $C(k)$.

Suppose otherwise. Take an inclusion-minimal sublist whose score exceeds $C(B)$ at its own label sum $B$. Write $`e_i=e(z_i)`$, $F=\sum e_i$, $t=cB$, $`d=(1-c)^{-2}<1.00053`$. Every vertex has total incident gains at least $C(b_i)+1$, where
```math
g_{ij}=[f_c(z_i z_j)-b_i b_j]_+
\le d(b_i e_j+b_j e_i+e_i e_j+c b_i b_j).
```
For positive labels multiply the excess before flooring by $1-c$ and use $`(1-c)z_i=b_i+e_i-c`$. The shift term is $`c(b_i-1)(b_j-1)`$. For a zero label use $`f_c(z_i z_j)\le z_i z_j`$.

If $`t<.032`$, the ordinary total error is at most $`(.78+.032)/(1-c)<.813`$, below the first price of Part I. Otherwise $`B>123`$. Summing gains and comparing with $\sum C(b_i)$ gives
```math
\sum(b_i^2-b_i)\le d B(2F+F^2/B+t)\lt B(1.5675+t).
```
Consequently $b_{\max}\le1/2+\sqrt{B(1.57+t)}$. Take a positive label $b=b_i$ minimizing $`e_i/b_i`$, so $`e_i/b_i\le F/B`$. Then
```math
g_{ij}\le d b[(1+F/B)e_j+(F/B+c)b_j].
```
Summing gives $C(b)+1\le b(1.5675+t)$, hence $b\le9$ and $b=9$ requires $`t>1`$. Also
```math
d(F/B+c)b_{\max}\le d\left[
\frac{.78/123+.00026}{2}
+\sqrt{.00026}\,(.78/\sqrt t+\sqrt t)\sqrt{1.57+t}\right]\lt .097 .
```
For $t\ge1$ the bound is $`<.08`$. Check the endpoints of $`[.032,2.59]`$ and $`[1,2.59]`$ since $(.78+t)^2(1.57+t)/t$ is convex. Use $h=.097$ for $b\le8$ and $h=.08$ for $b=9$. On each positive gain the second summand is at most $`hb\le hb\,g_{ij}`$. It follows that
```math
(1-hb)(C(b)+1)\le d b(1+F/B)F\lt .786b ,
```
false for every $1\le b\le9$. This proves the bound.

## 2. The charge on the high endpoints

Suppose the maximum $C(k)+J$ exceeds the stable score. Choose a least-mass maximizer, omitting zeros. Assume it is not a two-value list. The [shifted replacement](15-replacement.md) then implies
```math
F_{\rm all}=\sum_i e(ry_i)\gt .4998. \tag{2}
```
Prescribe its positive edge scores and use the tight-edge multipliers of Part IV. Write $T=k+v$ for its mass, $`0<v\le u`$. Strip $n$ exact ones, retaining their weights, and put $m=k-n$, $W=T-n$. On the remainder write $A$ for the sum of labels $`f_c(y_i)`$, $B$ for its score, $Q,S$ for the masses above and below one, $h$ for the number of highs $`x>1`$, and $b$ for the count of exact copies of $r$. Then
```math
\begin{aligned}
m-A&\ge\max(1,b(r-1)-v),\\
D=W^2-2B&=(1+2v)W-v-v^2-2J-2n(m-A).
\end{aligned} \tag{3}
```
Indeed $A=m$ would give a stable tail by Part I. By (3) of the [minimum mass note](13-growth.md), $`n+2S<3\sqrt k`$ since the strict win lies below the full stable cap at target $J$. In particular
```math
W\gt .97k,\qquad Q/W\gt .984,\qquad \tau=cW\lt 2.6.
```

Put $X=Q-S=W-2S$, $\kappa=\min(\tau,1.95)$ and $K=H+2\kappa/3$. All low weight is matched to highs. Its high endpoints contribute at least $S$ to the weighted sum of $\phi(x)=(1-c)x+c/x$. On the remaining high endpoint mass $X$, use $z$ for the average reciprocal on each tight pair, using only the high endpoint for a high tight with a one. Then $z\le3/4$. Write $\bar z$ for the weighted average.

We may add $\kappa(1-z^2)$ per unit on each group while retaining **all** ordered residuals $e(xy)$ involving a high entry in the stripped list. Indeed the high contribution to $D$ is the weighted sum of $\phi$ plus $c(Q^2-h^2)$ and the high residuals. The mixed loss is at least $cy(xy-1)_++e(xy)$ for $`y<1<x`$. With $`sS=\sum_{y<1}y^2`$ and $s=0$ if $S=0$, we have $h\le\bar z X+sS$. Thus the available nonresidual contribution is at least
```math
c(Q^2-h^2)+2cXS(s-\bar z)_+\ge cXW(1-\bar z^2),
```
using $1-\bar z s+(s-\bar z)_+\ge1-\bar z^2$. In the mixed term split high mass into endpoint weights and use convexity of the positive part, first with weights on the high endpoints and then with low weights $y/S$. The assertion follows by concavity of $1-z^2$.

Let $b_3$ count the exact copies of $Z$. Charge $K+.006$ on every unit of $X$ except equal pairs $Z,Z$, where we charge $K$. This extra charge will give at least $.006(X-b_3 Z)$.

A high tight with a one supplies the full charge since $\phi(x)\ge2-c$ and $z\le1/2$. For a tight pair of product $a_j$, $j\ge4$, the mean of $\phi$ is at least $`4/\sqrt{a_4}>1.999`$ and $z\le5/8$, so the charge is covered. For product $a_3$ the available average is
```math
3z+\kappa(1-z^2),\qquad 1/Z\le z\le2/3 .
```
On the entire interval this is at least $K-c$. Indeed at the lower endpoint use $3/Z\ge H-c$ and $1/Z^2\le1/3$, and at the upper endpoint use $`2+5\kappa/9>K+.006`$. On $`[.587,2/3]`$ the stronger lower bound $K+.006$ follows by checking $.587$ and $2/3$, again by concavity.

On the remaining unequal pairs of product $a_3$ with $`z<.587`$, each smaller endpoint $x$ satisfies $`1.44<x<Z`$, by $`(1/x+x/a_3)/2<.587`$. For $p$ such vertices, their mutual ordered residuals are at least $.073p(p-1)$ since their products lie between $1.44^2$ and $a_3$ and score two. The extra charge required on these edges is at most $`.006\cdot 2Zp<.021p`$ when $`p>0`$. Thus the total uncovered charge at product $a_3$ is at most $\tau+.021$, using $cX\le\tau$. Only ordered residuals between vertices strictly in $(1.44,Z)$ have been used.

On pairs of product $r^2$ the mean of $\phi$ is $2z$. Equal pairs need at most
```math
br[H+.006-2/r+\kappa(1/r^2-1/3)]\lt .92b
```
when $`b>0`$. For unequal pairs $`x<r<y`$ of product $r^2$ the deduction per unit of **edge** weight is bounded by
```math
2H+.012-4z+\kappa(2z^2-2/3)\lt 1.55, \tag{4}
```
since $4z=2(x+y)/r^2$, $x+y\ge2r$, and $z\le3/4$.

## 3. Endpoints close to one

Let $\mathcal A$ consist of all vertices $`1<x\le r^2/z_4`$ and write $`M=|\mathcal A|`$. We have $(1-c)(x-1)\le.126c$ by squaring. On the scaled full list $xy_i$ the number of positive labels is at most
```math
h+n+xS\le.75T+n/4+(x-.5)S\le.75T+.751\sqrt k .
```
If its label sum is at least $k$, its shifted error is at most
```math
v-.124cT+.751c\sqrt k\le\min(1,\beta+\lambda/3+.0005)-.116\lambda\lt .78 .
```
The upper envelope peaks at $\lambda=3(1-\beta-.0005)$, with value below $.7796$. A sum above $k$ would give negative error. At equality Section 1 contradicts monotonicity of score under scaling by $x$. Thus the scaled label sum is at most $k-1$.

For every $x\in\mathcal A$ the outgoing residuals on the stripped list, excluding the diagonal, have sum at least
```math
1+v-c(W-h)-(1-c)(x^2-1)\gt 1.01 . \tag{5}
```
Indeed the scaled stripped label sum is at most $m-1$ and $f_c(x^2)=1$. To check the numerical bound put $\sigma=h/W$, $\mu=Q/W$. The high squares and losses alone in (3) give $1+2v\ge(1-c)\mu^2/\sigma+\tau(\mu^2-\sigma^2)$. Thus (5) is bounded below by
```math
\frac12+\frac{(1-c)\mu^2}{2\sigma}
-\frac{\tau}{2}(1-\sigma)^2-\frac{\tau}{2}(1-\mu^2)-.001 .
```
This decreases in $\sigma$ since $`2\tau\sigma^2(1-\sigma)\le5.2\cdot4/27<(1-c)\mu^2`$. Use $\sigma\le.75$, $`\mu>.984`$ and $`\tau<2.6`$.

The deduction on all tight unequal pairs with a given smaller endpoint $x\in\mathcal A$ is below $1.38$. Indeed $y\ge z_4\ge2$ and $4z\ge3-.001$, so the deduction is at most
```math
x[2H+.012-3+.001+1.95(2(3/4)^2-2/3)]\lt 1.38.
```
Take the residuals in both directions incident to $\mathcal A$, counting each ordered pair only once. An internal ordered residual is at most $.253c$ since both entries are at most $1+.126\delta$. Also $M\le h\le.75W$. Each $x\in\mathcal A$ has residual at least $`(1-c)(r-1)>.414`$ against each copy of $r$. Thus these residuals sum to at least
```math
M\left(\max(2.02,.828 b)-.494\right), \tag{6}
```
using $`.253cM<.494`$ to correct the double counting.

## 4. Other unequal pairs

Consider the positive-weight pairs $`x<r<y<z_4`$ with $xy=r^2$. Their smaller and larger endpoints form two sets of vertices, disjoint from $\mathcal A$ and from the exact copies of $r$. Count the smaller endpoints by vertex and call their number $N$. If $N\le8$, (4) gives a total deduction below $`8\cdot1.415\cdot1.55<20`$.

Suppose $N\ge9$. The ordered residuals among the smaller endpoints are at least $2(1-c)(N-1)\sum(x-1)$ since each pair scores one. Distribute this over the weights at $x$. For $`y<1.77`$ the available amount per unit of edge weight is at least
```math
2(1-c)(N-1)(1-1/x)\ge16(1-c)(1-1.77/2)\gt 1.55 .
```
If $p$ larger endpoints are at least $1.77$, each of their mutual ordered residuals is at least $.132$, since their products are below $a_4$. Their mass is below $2.001p$ when $`p>0`$. Thus the uncovered amount is at most
```math
3.102p-.132p(p-1)\le (3.102+.132)^2/.528\lt 20.
```

## 5. Forcing exact copies of the third square root

Let $R$ count the ordered residuals involving a vertex of $\mathcal A$ or an exact copy of $r$ or $Z$ on the stripped list, counting each pair once. Put
```math
N_1=2n(m-A)-2\tau n/3\ge0 .
```
We claim
```math
R+N_1\ge.92 b+1.38M-10.3 . \tag{7}
```
If $M\ge3$ and $b\ge4$, (6) already pays both charges since $3(.828b-.494-1.38)\ge.92 b$. If $M\ge3$ and $b\le3$, (6) pays $1.38M$ and the rest costs at most $2.76$.

For $M\le2$ allow $2.76$ for these endpoints. If $n\ge2$, use
```math
N_1\ge4b(r-1)-4v-4\tau/3\ge .92b-7.47,
```
where (3) permits replacing $n$ by two since $`2(m-A)-2\tau/3>0`$. If $n\le1$, take all residuals against the copies of $r$. By (2),
```math
R\ge2b(F_{\rm all}-n e(r)),\qquad
N_1\ge n[2b(r-1)-2v-2\tau/3] .
```
Since $e(r)\le r-1$, the sum is at least $.9996 b-3.74$. This proves (7). The only residuals used in Sections 2 and 4 were within the separate ranges $(1.44,Z)$, $(1,r)$ outside $\mathcal A$, and $`[1.77,z_4)`$. Thus none entered $R$.

Adding the low block and completing the square gives
```math
D\ge KW-(K-1/2)^2+.006(X-b_3 Z)-\tau-.021-20-.92b-1.38M+R .
```
Comparison with (3) yields
```math
\begin{aligned}
0\ge{}& (K-1-2v)W+2\tau n/3+v+v^2+2J-(K-1/2)^2\\
       &+.006(X-b_3 Z)-\tau-20.021 + R+N_1-.92b-1.38M . \tag{8}
\end{aligned}
```
If $\tau\le1.95$, then $(\tau-\lambda)W=\tau(v-n)$, so the first two terms are at least $(H-1-2v+2\lambda/3)W\ge-.001W$. If $`\tau>1.95`$, then $`K>3`$, giving a nonnegative lower bound. By (7) and $`(K-1/2)^2<6.42`$,
```math
.006(X-b_3 Z)\le6.42+2.6+20.021+10.3-2+.001W
\lt 37.35+.001W .
```
But $`X=T-n-2S>k-3\sqrt k\ge.97k`$ and $W\le k+1$, so $`b_3Z>.18k`$ and $`b_3>.103k`$.

Now put $`F_3=\sum e(Zy_i)`$ on the stripped list. We have $`R\ge2b_3F_3`$, since $e(Z^2)=0$. Half already pays for the other deductions, as
```math
b_3 F_3\ge b_3(.44b+.73M)\ge.92b+1.38M .
```
Here $`e(Zr)>.44`$, and $`e(Zx)>.73`$ at $x\in\mathcal A$. Returning to (8) gives
```math
b_3 F_3+N_1\le6.42+2.6+20.021-2+.001W\lt 28+.001W .
```
A stripped one is impossible since $m-A\ge b_3(Z-1)-v$ would give $`N_1\ge2b_3(Z-1)-2v-2\tau/3>28+.001W`$. Thus $n=0$ and $`F_3<.04`$ on the full list.

## 6. Exact replacement around the third square root

Here is a local observation also useful away from the boundary. Write
```math
b_i=f_c(Zy_i),\quad e_i=e(Zy_i),\quad P=\sum b_i,\quad
F=\sum e_i,\quad d=\frac3{(1-c)(3-c)} .
```
Under the current bounds $`d<1.001`$, $`dcP\le dcZT<5`$. We claim that already $F\le .08$ permits splitting every label into threes and its residue modulo 3. Use the threshold values $a_b/Z$ for $b=1,2,3$, omitting zero residues. This does not increase mass because $`a_b\ge\lfloor b/3\rfloor a_3+a_{b\bmod 3}`$, with $a_0=0$. It cannot decrease the score and strictly increases it if any $b_i\ge4$.

For the score, compare with the integer baseline $`\lfloor b_i b_j/3\rfloor`$ on each pair. That score is exactly achieved across replacement groups, using $`1<a_2^2/a_3<a_2`$ and $`a_2<a_3`$. Write $g_{ij}$ for the positive part of the old score minus this baseline. For $`b_i,b_j>0`$ we have
```math
g_{ij}\le d\left(b_i e_j+b_j e_i+e_i e_j+\frac c3 p_i p_j\right),
\qquad p_i=(b_i-3)_+ ,
```
except that when both labels are below three one must retain the term $`c(b_i-3)(b_j-3)/3`$ in place of the product term. Indeed a positive integral increase $g$ requires an increase above $`b_i b_j/3`$ of at least $g/3$ before flooring. Multiply by $3-c$ and expand $`(1-c)Zy_i=b_i-c+e_i`$. When a label vanishes use $`f_c(y_i y_j)\le y_i y_j\le d(b_i+e_i)(b_j+e_j)/3`$.

Call labels at least four high for this paragraph. Two other labels give no gain since $`d(3F+F^2/4+4c/3)<1`$. On a high-low pair with $i$ high, a positive gain satisfies
```math
(1-3dF)g_{ij}\le d(b_i+e_i)e_j,\qquad
g_{ij}\le1.5 b_i e_j .
```
For two highs use the displayed pair bound. Put $`B_4=\sum_{\rm high}b_i`$, $`P_4=\sum p_i`$. As $`\sum_{i<j,\ \rm high}e_i e_j\le F\sum_{\rm high} e_i\le\sum_{\rm high}b_i e_i`$, all gains together are at most
```math
1.5 B_4 F + dcP_4^2/6 .
```
Each high replacement earns internally $I_b=3C(\lfloor b/3\rfloor)+(b\bmod3)\lfloor b/3\rfloor$. We have $I_b\ge b/4$ and $I_b\ge b(b-3)/6$. By Cauchy's inequality and $6(b-3)/b^2\le1/2$,
```math
P_4^2\le B_4\sum_{\rm high}p_i^2/b_i\le (B_4/2)\sum_{\rm high} I_{b_i}.
```
The total possible loss is at most $`(6F+5/12)\sum I_{b_i}`$, strictly less than the internal score if any high label occurs. This proves the claim.

Maximality and minimum mass therefore leave only the threshold values of labels 1, 2 and 3. Replace two labels 2 by one 3 and one 1. The cost is unchanged and the score is unchanged against a 2 or 3, increased against a 1, and unchanged internally. A single remaining 2 can be split into two ones without losing score, saving mass if $`c>0`$. This proves the second line of (1). It also shows that for $`c>0`$ the only possible least-mass exception to the pure $Z,1/Z$ form on this branch consists of exactly two labels 2, no label 1, and copies of $Z$.

To see why the first line of (1) holds, write $N,l$ for the multiplicities after this conversion. With $Z^2=a_3$ we have
```math
C(k)+1\le 3C(N)+Nl\le
N(ZT-3/2)-(a_3-3/2)N^2\le\frac{(ZT-3/2)^2}{4a_3-6}.
```
Consequently
```math
T\ge\frac3{2Z}+\sqrt{\frac{3+c}{3-c}}\sqrt{k(k-1)+2}.
```

Finally $3/(2Z)\ge H/2-.29c$ by differentiation,
$\sqrt{(3+c)/(3-c)}\ge1+c/3+c^2/18$ and $\sqrt{k(k-1)+2}\ge k-1/2+.875/k$ by squaring. It follows that
```math
T\ge k+\beta+\lambda/3+
\frac{.875-.457\lambda+.055\lambda^2}{k}\gt k+\beta+\lambda/3,
```
because the quadratic is decreasing and positive on $`[0,2.59]`$. Thus this branch is impossible on the first line of (1).

## 7. Sharpness of the linear coefficient

Fix any $`0<\lambda<3(1-\beta)`$ and take $c=\lambda/k$. Put $\beta_d=(\sqrt d-1)/2$, $`p_d=\lceil\sqrt d(k+\beta_d)\rceil`$, $`\xi_d=p_d-\sqrt d(k+\beta_d)`$ for $d=2,3$. By Kronecker density choose $k\to\infty$ with $`\xi_2>1/2`$, $\xi_3\to0$ and $k\xi_3\to\infty$. For instance, for successive large integers $j$ take $`k>j^2`$ with $`1/(2j)<\xi_3<1/j`$.

Write $p_3=3N+b$, $`0\le b<3`$. Take $N$ copies of $`z_3=\sqrt{a_3}`$ and one copy of $`a_b/z_3`$ if $`b>0`$. The score is $3C(N)+Nb=C(k)+k\xi_3/\sqrt3+O(1)$, eventually beating the stable score. Its price is
```math
p_3 z_3/3+O(c)=k+\beta+\lambda/3+o(1).
```
A two-value list beating $C(k)$ below $k+1$ needs $2n+l\ge p_2$ by the score identity $4n(n+l-1)=(2n+l-1)^2-(l-1)^2$. Its low block contributes $(l/r)^2$ to the defect, so $l=O(\sqrt k)$. Consequently the price is at least
```math
p_2r/2-\delta l/(2r)
\ge k+\beta_2+1/(2\sqrt2)+\lambda/4-O(k^{-1/2}).
```
This is larger by a fixed positive margin because $`\beta_2+1/(2\sqrt2)>\beta+3(1-\beta)/12`$. Thus for every such $\lambda$ the first breakdown of the formula can approach $\beta+\lambda/3$ along arbitrarily large rows.
