# XIX G. A seventh-root test starting at row 45

Use [Part II](02-transition.md) and [Part XV](15-line.md). Take $k\ge45$, $`0<ck\le1.4`$, $`k\le T<k+1`$. A fixed graph without isolates has positive integral demands totalling $`B>C(k)`$, attainable within $T$ at shift $c$. Let $x_i$ be its ordinary minimum-mass realization, $Y=\sum x_i$, and write
```math
h=\sqrt7,\quad \delta=c/(1-c),\quad
t_d=\sqrt{1+(1-1/d)\delta},\quad t=t_7,\quad z=ht,\quad p=\lfloor hT/t\rfloor .
```
Assume $`Y>k+1/2`$, $T\ge t_2Y$, and $B$ strictly beats $`D_2,D_3`$, the second-root mixed list $M(3,1)$ with arbitrary padding, and the basic seventh-root lists of Part II at $p,p+1$, including the ordinary bonus and all feasible extra-numerator lists. Then
```math
\boxed{E=\sum_i\{h x_i\}\ge .47.}
```
There is no condition on the number of exact sevens.

## 1. Two elementary bounds

Suppose $`E<.47`$. Put $`s_i=h x_i=b_i+f_i`$ with integer and fractional parts, $P=\sum b_i$, $b=\max(7,\max b_i)$, $H=h(k+1)$. Let $m$ count small labels $1,\ldots,6$. For the actual ordinary score $B_x\ge B$ put $K=14B_x-P^2+7P$. Then
```math
\begin{split}
 K&\gt -2.48k+25.5+(H-P)(H+P-7),\\
 K&\le(13+16E)m-m^2+2E^2+4E^2(b+1)
                    -\sum_{b_i\gt 7}b_i(b_i-7-2E). \tag{1}
\end{split}
```
The first line uses $B_x\ge C(k)+1$. For the second, take the ordinary tight-edge weights scaled to incident sums $s_i$. If $N$ labels 7 have positive error then $7N\le2E(b+1)$ as in Part XVII D. Indeed on each tight incidence from such a vertex $`7\le s_i f_j+b_j f_i`$. Multiply by the edge weight divided by $`s_i s_j`$ and sum, using the incident sums.

Now $`K=\sum b_i(7-b_i)+2\sum_{i<j}g_{ij}`$, where
```math
g_{ij}=7\lfloor x_i x_j\rfloor-b_i b_j\le u_{ij}=b_i f_j+b_j f_i+f_i f_j.
```
Edges to exact sevens contribute zero. On small pairs $g_{ij}$ is a nonzero integer, hence $`g_{ij}\le-1+2u_{ij}`$. Summing $2u_{ij}$ once on all remaining pairs and again on small pairs gives (1), using $14EN\le4E^2(b+1)$ and $1+j(7-j+4E)\le13+16E$ for $1\le j\le6$.

In particular $`K<114`$. The quadratic in $m$ costs at most $20.52^2/4$, the term $2E^2$ is below $.442$, and the last two terms together are below $7.48$ by checking $b=7,8$ and decreasing thereafter. For $`E<1/4`$, keeping the largest-label penalty gives
```math
K\le(13+16E)m-m^2+1/8-b(b-8). \tag{2}
```

## 2. The interval $`1/4\le E<.47`$

Write $H_d(dn+j)=dC(n)+nj$ for $`0\le j<d`$. The two-value list of numerator $\lfloor\sqrt2Y\rfloor$ fits, so $`B_x>Y^2/2-\sqrt2 Y+3/4`$. Hence
```math
K\gt (2E+7-2\sqrt{14})P+10.5-2\sqrt{14}E,
```
which exceeds 114 if $P\ge6500$. Also $P\ge120$. Set $y=(P+1/4)/h\le Y$. We have $`\sqrt3\,T/t_3>\sqrt3\,y-1/4`$, since $`1-t_2/t_3<.09c`$ for $`0<c\le1.4/45`$ and $`.09\sqrt3\,c(k+1)<1/4`$. Thus $B$ strictly exceeds the maximum of
```math
C(\lfloor y\rfloor),\qquad
H_2(\lfloor\sqrt2\,y\rfloor),\qquad
H_3(\lfloor\sqrt3\,y-1/4\rfloor).
```
Also $B\le\lfloor(P^2-7P+113)/14\rfloor$. The [integer check](phase.py), function `check_sevens`, compares these four integers for $`120\le P<6500`$. The only survivor is $`P=166,\ B=1893`$.

Then $`62.83<166.25/h\le Y<166.47/h<63`$, so $k=62$. Put $`w=2\sqrt{a_5/a_2}`$. As $`t_2<63/Y`$, we have
$`\sqrt{10}\le w=\sqrt{16-6/t_2^2}<3.168`$.
Now $`2T/\sqrt{a_2}\ge\sqrt2 Y>88.85`$.
Take 39 copies of $\sqrt{a_2}$, three of $\sqrt{a_5}$ and one $`a_2/\sqrt{a_5}`$. Its price in these numerator units is
$`88+3(w-3)+4/w-1<88.8`$, and it scores at least $H_2(88)+1=1893$, a contradiction.

## 3. The interval $`0\le E<1/4`$

The [ordinary local bound](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-6-or-root-7.md) gives $`B_x\le H_7(P)+1+\mathbf1_{7\mid P}`$. This increases with $P$ in our range, forcing $`P>p`$, or $`hT<tP`$. Thus $`c>0`$.

By AM–GM on the ratios of shifted to ordinary entries, $hT$ is at least the sum of the scaled tight weights times $2t_d$ at demand $d$. Relative to $2t$ the deduction for $`d<7`$ is at most $\delta(1/d-1/7)$. Charge $6\delta/(7j)$ at a small endpoint $j$, and $6\delta/7$ at a zero. One small endpoint suffices against a label at least 7. On two small labels $i,j$ with $d\ge2$ use $(6/7)(1/i+1/j)\ge12/(7\sqrt{7d})\ge1/d-1/7$. For $d=1$ the only possible deficit is at $2,3$, requiring $E\ge1/3$. Thus
```math
hT\ge t(P+E)-(t^2-1)(m+E).
```
By (1),(2), $`m\le8.5+\sqrt{2.48k+63}<3.3\sqrt k`$, so $`P>hk+1>(t+1)(m+E)`$. Now $`(t^2-1)(m+E)>tE`$, and
```math
H-P\gt tE+(t-1)[P-(t+1)(m+E)]\ge\frac{PE}{2(m+E)} .
```

If $`E>0`$, an incident tight edge at any positive error has a positive integral increment, so $bE+E^2/4\ge1$ and $`bE>63/64`$. Since $`P(H+P-7)>13.9k^2`$, (1),(2) give
```math
13m-m^2+1/8-b(b-8)\gt
-2.48k+25.5+E\left(\frac{6.95k^2}{m+1/4}-16m\right).
```
The parenthesis is positive. Substitute $63/(64b)$ for $E$ there and use $`13+16\cdot63/(64b)<15.5`$. For $Q=b(m+1/4)$ this yields
```math
(m-7.75)^2+(b-4)^2+6.8k^2/Q\lt 2.48k+51 .
```
Completing squares gives $Q\le(m-7.75)^2+(b-4)^2+70$. Thus $`2\sqrt{6.8}\,k<2.48k+121`$, impossible for $k\ge45$.

## 4. Integer labels

Now $E=0$, and each tight edge touches a multiple of 7. Write $`S=\sum_{\rm small}b_i`$, $W=7m-S$. The previous charge at a small label $j$ improves to $\delta(1/j-1/7)$, so
```math
hT\ge tP-\delta W/7,\qquad (t-1)W\lt 1 .
```
For the second inequality use (1) at $E=0$ to get $`H-P<(2.48k+17)/(H+P-7)<.55`$ and $m\le6.5+\sqrt{2.48k+17}$. Thus $`W\le6m<.90P`$ and $`t-1<2(t_2-1)<1.1/P`$. In particular $`\delta W/7=(t^2-1)W/6<1`$, so $P=p+1$.

Split labels above 7 into sevens and possible residues. This cannot decrease the ordinary score. At the new low weight $W'\ge W$ the shifted price is $Pz/7-\delta W'/(7z)$, enough whenever $W'\ge tW$. This already holds if any high nonmultiple occurs. For a multiple at least 14 each unit of incident weight improves the preceding lower bound by $\delta/15$. Against a partner at least 7 use $`2(t_d-t)\ge2(t_{14}-t)>\delta/15`$, and against a small $j$ use $d\ge2j$ and
```math
2(t_d-t)+\delta(1/j-1/7)\ge
\delta(1/j-1/d)/1.017\ge\delta/(12\cdot1.017)\gt \delta/15 .
```
Indeed $`t_d<1.017`$. Rationalize the difference, distinguishing $`d<7`$ and $d\ge7$. The improvement $14\delta/15$ exceeds $\delta(t-1)W/(7t)$, so the split list again fits.

Only labels at most 7 remain. Let $n=(P-S)/7$ count sevens. Retain all edges incident to a seven whose demands equal the partner's label, and let $r$ count the missing edges of these types. Then $B_x-B\ge r$ and
```math
14r-2.48k+25.5\lt K\le\sum_{\rm small} b_i(7-b_i)-m(m-1).
```
Since $j+j(7-j)/2\le10$, we get
```math
S+7r+21\lt 1.24k+8.25+10.5m-m^2/2
        \le1.24k+63.375\lt P,
```
so $`n>r+3`$.

Give each vertex weight $`a_{b_i}/a_7`$, where $a_j=j+(j-1)\delta$. Every independent set in the retained graph has at least its own weight in neighbors. For a purely small set this follows from the ordinary tight weights since small weights only decrease from $j/7$ and main weights stay 1. For a set with $i\ge1$ sevens and $l$ small vertices, write $q$ for the number of neighboring sevens. Then $r\ge C(i)+i(n-i-q)+il$, whence
```math
q\ge n-(i+1)/2+l-r/i\ge i+l .
```
Indeed $(3i+1)/2+r/i-r\le i(5-i)/2\le3$ since $r\ge C(i)$.

Weighted Hall on the bipartite double cover now gives edge weights with these incident sums. A deficient set would yield a deficient independent set on removing its intersection with its neighbors, and a bipartite flow symmetrizes. Multiply the weights by $z$. Their incident sums are exactly the proposed shifted entries $`a_{b_i}/z`$, and every retained edge is tight there. AM–GM gives $`T\ge\sum a_{b_i}/z`$. These entries realize at least the ordinary score by Part II, so the extra numerator suffices, the final contradiction.
