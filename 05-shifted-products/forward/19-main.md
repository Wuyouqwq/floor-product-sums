# XIX A. A direct forward theorem from row 45

Use the normalization of [Part I](01-stable.md), including $a_j=(j-c)/(1-c)$, and put
```math
z_j=\sqrt{a_j},\quad t_j=z_j/\sqrt j,\quad
\delta=c/(1-c),\quad t=t_2,\quad a=\sqrt2,\quad C(k)=\tbinom k2.
```
All terminating decimals are rational numbers.

**Theorem.** For every $`k\ge45,\ 0<c<1,\ 0\le u<1`$, the maximum at normalized budget $T=k+u$ is the largest feasible score on the following list.

1. Take $C(k)+P_c(u)$ from Part I.
2. For $d=2,3,5,6,7$, use integer labels $`b\in\{1,\ldots,d\}`$, each contributing $`a_b/z_d`$ to the mass. It suffices to use label sum $\lfloor dT/z_d\rfloor$ or one higher.
3. Allow each of the 28 fixed tails of [Part II, Sections 1.1 and 1.3](02-transition.md) as many copies of its main entry as fit. Omit an unaffordable tail.

The integer step takes a bounded number of tests by [Part II, Section 4](02-transition.md) and [Part VIII, Sections 5–6](08-effective.md). The result supplies a witness. The [companion classification](../inverse/all-targets.md) also treats the smaller rows and ties among minimum-mass lists. The proof here uses no finite-row exclusion or inverse classification from that work. It uses the original unshifted tight-edge inequality, ordinary local results, and the elementary integer optimization in Part II. Key auxiliary results are the simultaneous price and score bound (4) and the absolute threshold $E_7\ge.47$.

## 1. A counterexample and its ordinary realization

Let a least-mass maximizing list beat the menu strictly, with score $B=C(k)+j$, mass $`M\le T<k+1`$, and no zero or isolated vertices. By [Part IV](04-last.md), $`ck<6-2\sqrt2`$, so $`c<1/8`$. To see directly that the reciprocal comparisons are available, consider $n$ copies of $z_d$ and $l$ of $1/z_d$, of score above $C(k)$. The low block and the ordinary diagonal give $`(l/z_d)^2<3k+1`$. For $P=dn+l$,
```math
P-dT/z_d\le l(d-1)c/(d-c)
\lt c(d-1)\sqrt{(3k+1)/((1-c)(d-c))}\lt 1
```
when $d=2$, or when $d=3$ and $`ck<1.91`$, by substitution at $k=45$ and monotonicity. A numerator below $\lfloor dT/z_d\rfloor$ is already covered by the basic score at that index since $dC(n)+nl\le H_d(P)$ and $H_d$ increases here. Thus $`B>D_2`$. For $ck\ge1.91$ we now have a contradiction by [Part XIV](14-line.md). Hence $`0<ck<1.91`$ and $`B>D_3`$. The only other reciprocal comparison in Section 4 below uses $`d=6,\ l=10`$ in row 62, with $`50c/(6-c)<1`$.

Prescribe all positive pair scores of the list as demands. Realize these demands at zero shift with minimum mass, using coordinates $x_i$. Write
```math
B_x=\sum_{i\lt l}\lfloor x_i x_l\rfloor\ge B,\quad
Y=\sum x_i=k+v,\quad E_d=\sum_i\{\sqrt d\,x_i\},\quad
D=Y^2-2B_x,\quad F_h=hY-D.
```
In particular $Y\le M$, $D\ge Y-1/4$, and $`Y>k`$. The log-coordinate multiplier rule gives nonnegative weights $\lambda_e$ on tight edges of product $m_e$ equal to a prescribed positive integer. The incident sum is $x_i$ at vertex $i$. By the no-crossing argument of [Part XIII](13-growth.md), applied to this fixed graph at its last crossing, $`Y<k+\min(1,\tau_j(0))`$, with $\tau_j=1$ for $j\ge3$. In fact $`k-H(1)>16`$ there and the stable cap increases by less than the lower graph increment after a crossing. Thus $`v<.814`$ for $j=1$. The argument for (1) and the paragraph immediately following it in [Part XIV A](14-line.md) give
```math
v\gt (\sqrt3-1)/2,\qquad E_1\ge 1+v,\qquad E_2\ge 1/2 .
```
Those steps after the cap at zero need only the comparisons above, $`c<1/8`$ and $`(t-1)Y<.95`$, all valid here.
With $`n=\#\{i:x_i=1\}`$, the estimate just before (2) in the proof in Part XIII gives, for $`l=E_1-v\in\mathbb Z_{\ge1}`$,
```math
ln+j\le(3l+1)/2+8(l+v).
```
Hence $n\le15$, using $`v<.814`$ at $j=1$ and $`v<1`$ for $j\ge2$.

Apply the [second-root transfer](19-two.md) and [third-root transfer](19-three.md). They use no lower bound on $M/Y$ other than the automatic $1$. All their comparisons are in the menu. Thus
```math
E_2\ge2,\qquad E_3\ge1. \tag{1}
```

## 2. Pricing the tight edges

Define the signed sum
```math
\kappa_1=1,\quad \kappa_m=-.98(1-2/m)\quad(m\ge2),\qquad
\Gamma=2\sum_e\lambda_e\kappa_{m_e},\qquad b=1-1/t .
```
AM–GM on the shifted-to-ordinary coordinate ratios yields
```math
M\ge2\sum_e\lambda_e t_{m_e}
      \ge tY-(t-1)\Gamma,\qquad M/t\ge Y-b\Gamma. \tag{2}
```
Indeed $`(t_m-t)/(t-1)=(1-2/m)(1+t)/(t_m+t)`$ and $`t_m<1.022`$, so the ratio multiplying $1-2/m$ exceeds $.98$.

We use the following three inequalities.
```math
\begin{aligned}
F_{2.2}&\le 2.4^2+1.7 &&(E_4\ge.2),\\
F_{2.65}+.72\Gamma&\le3.37^2+5.1 &&(v\gt .5,\ E_4\ge.3), \tag{3}\\
F_{3.45}+2.08\Gamma
&\le \max(30.59,\ 59.45-30v)+Y(.431-E_4)_+ . \tag{4}
\end{aligned}
```

Here is a proof, with constant checks in [phase.py](phase.py). We adapt the [ordinary tight-edge argument, Section 2](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md). Use $(h,s)=(2.2,0),(2.65,.72),(3.45,2.08)$, $`g_m=h+s\kappa_m`$. In $F_h+s\Gamma$ the linear term of an edge $(x,y)$ is $`\lambda_e(2g_m-x-y)`$, $m=xy$. Keep all type I incidences, those on edges with both squares integral. Among the remaining type II edges one may drop products $m\ge5$, since $`g_5<\sqrt5`$ and $g_m$ decreases for $m\ge2$. Allocate each ordered loss $`\{x_i x_l\}`$, $i\ne l$, in proportions $`\lambda_e/x_i,\lambda_f/x_l`$ at the two endpoints.

**Type II.** For the retained edges set $`w_e=\lambda_e/m_e,\ Z=\sum w_e`$. Their linear term less their mutual allocated losses is at most
```math
2LZ-Z^2,\qquad L=2.4,\ 3.37,\ 5.53
```
respectively. We include the verification to specify the role of the signed sum. With both diagonals temporarily included, the coefficient of $`w_e w_f`$ in the loss is at least one unless all four crossing products are integral. Indeed opposite products $p,q$ have integer product $`m_e m_f`$ and $`q\{p\}+p\{q\}\ge pq-\lfloor p\rfloor\lfloor q\rfloor`$. Call the exceptions compatible. Record the type $(m,A)$ with $A$ the smaller endpoint square, the other being $B'=m^2/A$. For compatible types of products $m,n'$, the smaller squares are $uv/n',un'/v$, where $u,v$ are the smaller-first-endpoint products with the two endpoints of the other edge. Both divide $mn'$, with $`u\le v,\ uv\le mn'`$. There are just four unordered compatible type pairs:
```math
(3,3/2)\ \text{with}\ (2,2/3),(4,2/3),(4,8/3),
\qquad (3,3/4)\ \text{with}\ (4,4/3).
```
For the first two pairs assign weights $1/2,2$ in the two directions, starting at $(3,3/2)$. For the others assign $1,1$. If $d_e$ is the sum of outgoing weights of the type, then
```math
m^2\left(\{A\}/A+\{B'\}/B'\right)\ge1+d_e .
```
Thus the additional same-type coefficients cover all missing coefficients by weighted AM–GM on the sums of $w_e$ by type. This gives $Z^2$ before diagonal removal. At a shared vertex of nonintegral square, discard the unit charge for each intersecting pair and the extra same-type charge. On any incident subcollection $\mathcal A$ at $x$,
```math
(\sum_{\mathcal A} w_e)^2\le x\sum_{\mathcal A}\lambda_e/m_e^2.
```
Apply this first to all incidences and then by type. The coefficient of $2w_e$ after the deduction is at most
```math
m(g_m-(x+y)/2)+
\frac{1+d_e}{2m}\sum_{\substack{u\in\{x,y\}\\u^2\notin\mathbb Z}}u\le L.
```
For $d_e=0$ use $mg_m-(m-1/m)\sqrt m$. The script checks the other cases by rational enclosures.

**Type I.** At $`x=\sqrt i,\ y=\sqrt j,\ m=xy`$, we have $`2\kappa_m\le\kappa_i+\kappa_j`$ by the arithmetic–geometric mean of $1/i,1/j$, also when one index is 1. Thus charge $`A_j=\sqrt j\,g_j-j`$ per full copy at root $j$. Let $r_j$ be the sum of the fractions of the incident weight coming from type I at that root. Write $`E_j^I=\sum_i r_i\{\sqrt{ij}\}`$, $`E_j^{II}=E_j-E_j^I`$, including all dropped incidences in the latter. Put $`U_j=A_j-2E_j^{II}`$. All losses touching type I give the upper bound
```math
G=\sum_j r_j U_j-\sum_{i,j}r_i r_j\{\sqrt{ij}\}
```
for the additional cost. Positive $U_j$'s can occur only at $j\le4$. For $Z_j$ the sum of $w_e$ on retained type II edges for which both $`\sqrt j\,x,\sqrt j\,y`$ are integral, the opposite-products inequality gives $`E_j^{II}\ge(Z-Z_j)/\sqrt j`$. Indeed the normalized error sum $`\{\sqrt j\,x\}/x+\{\sqrt j\,y\}/y`$ is at least $1/(m\sqrt j)$ on each other edge.

Group the roots by squarefree part. For different groups $`Z_i+Z_j\le Z`$ and $Z_1=0$ because a type II edge cannot have two integer endpoints. Let $Q$ dominate
```math
\frac{(U_i)_+(U_j)_+}{2\{\sqrt{ij}\}}
```
between different groups. Then
```math
G\le Q+\max_g\sum_{j\in g} r_j(A_j-2E_j)_+ . \tag{5}
```
For clarity, write $`u_g=\sum_{j\in g}r_j(U_j)_+`$, $`S=\sum_g u_g`$, and take $u$ largest among these group sums. If $S-u\le Q$, charge both directions of the losses incident to the positive terms of this largest group against them, obtaining (5). If $`S-u>Q`$, necessarily $`Q>0`$, and
$`G\le S-\sum_{g<l}u_g u_l/Q`$.
For $w=S-u\le u$ the latter is at most $2w-w^2/Q\le Q$. If $`w>u`$, use $`\sum_{g<l}u_g u_l\ge Sw/2`$, then $S\le2w$ if the resulting coefficient is positive.

For the first two tests use $Q=1.7,5.1$ from the four $A_j$'s. By (1) and the stated hypotheses all excess terms in (5) vanish. Maximizing $2LZ-Z^2$ gives (3).
For (4), $`A_1=4.53,\ A_2<2.88,\ A_3<1.80,\ A_4=.8616`$. We have $A_j\sqrt j\le4.53$, so
```math
(U_j)_+\le A_j(1-(Z-Z_j)/2.265)_+\quad (j\le4).
```
The ratios using $`A_i,A_j`$ are below 16 and below 6 without index 1. By AM–GM one may take $Q=16(1-Z/4.53)_+^2$, and by $Z_1=0$ one may also take
```math
Q=\max\{16(1-Z/2.265)_+,\,6(1-Z/4.53)_+^2\}.
```
With the first choice $`11.06Z-Z^2+Q\le5.53^2<30.59`$. With the second this is below $21.5$ for $0\le Z\le2.265$, by the two quadratics. The excess at root 1 is zero for $Z\ge2.265$, and at most $15(2.53-2v)$ otherwise. That at root 4 is at most $`Y(.431-E_4)_+`$. This proves (4).

## 3. A price comparison independent of the candidate roots above three

First $`v>1/2`$. If $`v<1/2`$, then $`E_4\ge2v>.73`$. At $v=1/2$, $E_4=0$ is impossible. Indeed, if $`b_i=2x_i`$ were all integral with sum $P=2k+1$, we would have
```math
8B_x=P^2-4P+\sum_i b_i(4-b_i)-2\sum_{i\lt l}(b_i b_l\bmod4).
```
For the odd number $m$ of odd labels the correction is at most $3m-m(m-1)\le4$. Every label two is paid for by its losses with the odd labels. But $8(C(k)+1)=P^2-4P+11$. Thus $E_4\ge1$ at equality. In either case (3) contradicts
```math
F_h\ge(h-1-2v)Y+2j+v+v^2 \tag{6}
```
at $h=2.2$.

We claim $`\Gamma<0`$, so in particular
```math
M\gt tY. \tag{7}
```
Suppose $\Gamma\ge0$. Set $q=\lfloor aT/t\rfloor$; its basic second-root score is $I(q)=\lfloor(q-1)^2/4\rfloor$. Since $`B>I(q)`$, we have $2B\ge(q-1)^2/2+3/2$. By (2), $`(q-1)/a>Y-b\Gamma-a>0`$, using $\Gamma\le Y$. Thus
```math
F_{3.45}+2.08\Gamma\gt
(3.45-2a)Y+3.5+(2.08-2bY)\Gamma
\ge (3.45-2a)Y+3.5 ,
```
since $`2bY<c(k+1)/(2(1-c))<1.03`$. This contradicts (4). Here are the comparisons to see this last step. Use $E_4\ge2v-1$, so the last term of (4) is at most $Y(1.431-2v)_+$. For $`v>.92`$ the preceding lower bound exceeds $32$, while the upper bound is at most $31.85$. On $`1/2<v\le.92`$ use (6), with $j\ge2$ for $v\ge.814$. After subtracting the upper bound the coefficient of $Y$ is positive, so set $Y=45+v$. The difference increases on $`[1/2,.7155]`$ and is concave on each subsequent piece. Its values at $1/2,.7155,.814,.92$, using the smaller $j$ at shared endpoints, all exceed 1.

By (7) we can now use the [fourth- and eighth-root test](19-even.md) to obtain $`E_4\ge.874,\ E_8\ge1/2`$. Also $`ck<1.4`$. Indeed if $ck\ge1.4$, then $t-1\ge c/4$, (2) and $`M<k+1`$ give $`\Gamma> (v-.65)k/.35`$. Combine (6) with (3) to obtain
```math
3.37^2+5.1\gt
\big(1.65-2v+.72(v-.65)/.35\big)k+2\gt .34k+2 ,
```
impossible. The [fifth](19-five.md), [sixth](19-six.md) and [seventh](19-seven.md) transfers now apply. The basic second-root numerator $\lfloor aY\rfloor$ is available by (7). We have proved
```math
(E_2,E_3,E_4,E_5,E_6,E_7,E_8)\ \ge\
(2,1,.874,.75,.5,.47,.5) \tag{8}
```
component by component.

## 4. Two improvements to the basic scores

These use only prices of explicit lists and the preceding bounds.

* In row 50, $`v>.814`$ implies $j\ge11$. Otherwise 26 copies of $z_3$ and ten of $1/z_3$, of score 1235, cost more than $T$. Set $q=2b-b^2=1-t^{-2}$. We have $`b<.186/51`$ by (7), and
```math
Y\lt T/t\lt \frac{88+16q}{\sqrt3\sqrt{1+q/3}}
\le\frac{88}{\sqrt3}+.9q\lt 50.814 ,
```
where the second comparison follows by squaring for $0\le q\le.008$ and the last one uses $`q<2(.186)/51<.007295`$. This gives the contradiction.

* In row 62, $`v>.85`$ implies $j\ge3$. Indeed $`b<.15/63`$, so $`\sqrt{10}\le w=2z_5/z_2=\sqrt{16-6/t^2}<3.168`$. With 39 copies of $z_2$, three of $z_5$ and one of $`a_2/z_5`$, the price in units $t/a$ is
```math
88+3(w-3)+4/w-1\lt 88.8\lt aY,
```
and the score is at least $1893=C(62)+2$.

In the same row, $`v>.897`$ implies $j\ge6$. Otherwise $1894\le B\le1896$, so the basic second-root score $I(89)=1936$ implies $`Y<X=89/a`$. Consequently
```math
F_3\gt 3X-X^2+3788\gt 16.29 .
```
In this short interval use the same proof as Section 2 with
$(h,s)=(3.2,1)$. It gives
```math
F_{3.2}+\Gamma\le18.49.
```
Here are the details for this additional test. Retain type II products through six and drop any edge with $`x+y>2g_m`$. The same compatible-pair check now has seven unordered pairs. It uses the same weights, with weight one on every new pair. It gives $L=4.3$. We have
```math
(A_1,\ldots,A_6)\le(3.2,2.526,1.977,1.42,.841,.239),\quad A_j\lt 0\ (j\ge7).
```
In particular $`A_j\sqrt j<4`$, all positive pair ratios are below 12 and (5) applies with $Q=12(1-Z/4)_+^2$. The four numerical tests are all in the same script. By (8) and $E_1\ge1+v$, there is no excess term. Hence the bound is $8.6Z-Z^2+12(1-Z/4)_+^2\le18.49$.

Thus $`\Gamma<18.49-16.29-.2(62.897)<-10`$, so $`Y+10b<T/t`$. Use the two reciprocal lists with counts $(38,13)$ at root two and $(24,10)$ at root six. They score 1900 and 1896, respectively, so both cost more than $T$. In terms of $q=2b-b^2$,
```math
Y+10b\lt T/t\lt \min\left(X-13q/a,\
        \frac{154+86q}{\sqrt6\sqrt{1+2q/3}}\right)
\le\min(X-18b,\ 154/\sqrt6+28.5b).
```
Here $`b<.15/63`$ and the second price is concave in $q$, with derivative at zero $`(86-154/3)/\sqrt6<14.25`$. Maximize at the intersection after subtracting $10b$. This gives $`Y<154/\sqrt6+(18.5/46.5)(X-154/\sqrt6)<62.896`$, a contradiction.

## 5. Final test on a single real variable

By (8) use
```math
H=\min\left(3,\ \min_{3\le d\le6}\big(\sqrt d+2E_d/\sqrt d\big)\right),
\qquad 7/\sqrt6\le H\le3 .
```
We have $H\sqrt j-j\le2E_j$ for all $1\le j\le8$, using $`3\sqrt7-7<.94`$. The [ordinary tight-edge inequality, Section 2](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md) gives
```math
F_H\le15.1+30.1(H-\sqrt8). \tag{9}
```
Indeed its proof gives upper bounds $15.1,20.25$ at the ends for the type II quadratic plus the type I allowance, with the type I argument at the actual $H$. Interpolate that bound at fixed edge weights. The slope $30.1$ suffices since $`15.1+30.1(3-\sqrt8)>20.25`$. No optimality at an ordinary target is assumed.

By (7), $q=\lfloor aT/t\rfloor$ satisfies $`(q-1)/a>Y-a`$, so $`F_H>(H-\sqrt8)Y+3.5`$. For $k\ge450$ this already contradicts (9), since $`(7/\sqrt6-\sqrt8)(450-30.1)>11.6`$.

For completeness, here is the full remaining one-dimensional certificate. Put $`K=k+1,\ X=Y^2,\ r_d=2(d-1)/d`$ and
```math
R_d(X)^2=\frac{dK^2}{1+r_d(K^2/X-1)}
\le \left(\frac{\sqrt d\,T}{t_d}\right)^2 .
```
Indeed $`t_d^2=1+r_d(t^2-1)`$, $t\le T/Y$ and the ratio $t/t_d$ is nonincreasing in $t$. Also $`t<K/Y`$. The integer $`p_d=\lfloor R_d(X)\rfloor`$ gives an affordable basic score
```math
H_d(p_d)=d C(\lfloor p_d/d\rfloor)+
             \lfloor p_d/d\rfloor (p_d\bmod d)
```
by the main entries and a single remainder. Therefore $B_x$ is at least one more than the maximum of $C(k)$ and these five scores.

Cut $`(k^2,K^2]`$ at all integer crossings of $R_d$, $d=2,3,5,6,7$, and the three cutoffs of Section 4. The crossing at $p$ is exactly
$`X=K^2 r_d p^2/(dK^2+(r_d-1)p^2)`$.
At each right endpoint $X_+$ use $`p_d=\lceil R_d(X_+)\rceil-1`$, including at equality. These give a common lower bound $`B_*`$ on $B_x$ throughout the interval, strengthened when applicable by Section 4. For $e_d$ the entries in (8) let $`P_d=\lfloor\sqrt{d X_+}-e_d\rfloor`$. Then $H$ is at least the minimum of 3 and
```math
h_d(Y)=\sqrt d+2Y-2P_d/\sqrt d,\qquad d=3,4,5,6 .
```
To contradict (9) it is enough for each of these five choices $h$ that
```math
(Y-30.1)h-Y^2+2B_*-15.1+30.1\sqrt8\gt 0 .
```
This expression decreases throughout the interval. For a varying $h_d$ the derivative is $`h_d-60.2<0`$ since $`h_d\le\sqrt d+2(1+e_d)/\sqrt d<4.1`$ and for 3 it is $`3-2Y<0`$. Check just $Y=\sqrt{X_+}$. The [rational verification](phase.py) gives margin above $.066$ on all **6,823** intervals, smallest in row 50 at the third root. Contradiction proves the theorem.
