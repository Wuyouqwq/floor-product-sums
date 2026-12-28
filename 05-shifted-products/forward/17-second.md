# XVII A. The sharp first offsets at the second square root

This proves the first two lines of the [ordinary local theorem](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md) without a search. Only the lower bounds and their sharpness are needed here.

Let $`t_i=b_i+e_i`$ be positive reals with integer parts $b_i$ and fractional parts $e_i$. Write
```math
P=\sum b_i,\quad E=\sum e_i,\quad
I(p)=\lfloor(p-1)^2/4\rfloor,\qquad
\Delta=\sum_{i\lt j}\lfloor t_i t_j/2\rfloor-I(P).
```
Then
```math
\boxed{\quad\Delta\ge1
\quad\Longrightarrow\quad E\ge
\begin{cases}
17\sqrt{10}/5-10,&P\ \text{even},\\
5\sqrt{10}-15,&P\ \text{odd}.
\end{cases}\quad} \tag{1}
```
The first bound is attained by three copies of $\sqrt{10}$ and one of $4/\sqrt{10}$, the second by five copies of $\sqrt{10}$. Any number of twos can be appended.

Write $p=P\bmod2$ and $e=.752+.06p$. Only $E\le e$ needs consideration. Assume $\Delta\ge1$. If $`t_i t_j<2`$, merge those entries. This preserves $P,E$ and cannot lower the score. Delete any even label whenever its deletion does not decrease $\Delta$. These operations preserve parity and cannot increase $E$. Stop when neither applies. Put $`n_b=\#\{i:b_i=b\}`$, $`E_b=\sum_{b_i=b}e_i`$ and $M=\max b_i$. We have $`n_0+n_1\le1`$, since two entries of label at most one have sum at most $`2.812<2\sqrt2`$. For an even label $h$ the incident gains
```math
g_{ij}=\lfloor t_i t_j/2\rfloor-\lfloor b_i b_j/2\rfloor
```
total strictly more than $h(h-2)/4$, by the deletion test.

**Bounding the largest label.** Two labels 2 cannot gain since $`4+.812<2\sqrt6`$. If $`n_2>0`$ take the smallest error $u$ in this class. A positive gain with another label forces
```math
2\le Mu+(2+u)(.812-n_2u)
  =1.624+(M+.812-2n_2)u-n_2u^2 .
```
Thus $n_2\le M/2$ (the coefficient must be positive). If $M\le4$ we even have $n_2\le1$, since $`1.624+.812^2/8<2`$.

Put $h(b)=b(2+2e-b)$ and $`G(x)=\max_{n\in\mathbb Z_{\ge0}}\{n h(3)-n(n-1)+6(n-2)_+x\}`$. Expansion and retention of the losses on pairs of label 3 give
```math
4\Delta\le 2e^2-p+h(1)+n_2 h(2)+G(E_3)
+\sum_{b\ge4} h(b)n_b-4E_2-8E_4 . \tag{2}
```
Indeed the exact expansion before bounding is
```math
\sum_i b_i(2+2E-b_i)-2\sum_i b_i e_i+E^2-p-\sum_i e_i^2
-2\sum_{i\lt j}(t_it_j-2\lfloor t_it_j/2\rfloor).
```
For two labels 3 the last parenthesis is at least $`1-3(e_i+e_j)-e_i e_j`$. Use $E^2+E_3^2\le2e^2$. In $G(x)$ one need only compare $n=1,2,3,4$ for $0\le x\le e$, since the quadratic for $n\ge2$ has vertex below four.

If $M\ge6$, (2) is at most $2e^2-p+h(1)+G(e)+M(2+4e-M)$, maximized at $M=6$ and below $3.663$ for both parities. For $M=4$ take a label 4 of error $u$. It needs at least three incident gain units. Select at most three neighbors supplying those units. Their labels sum to at most 12, so
```math
6\le12u+(4+u)(.812-u),\qquad u\gt .32 .
```
The remaining substitutions are shown below. The lower bounds $d_2$ on $E_2$ follow by substituting $`u=d_2/n_2`$ in the increasing portion of the first quadratic for $`n_2>0`$. Use $d_4=.32$ for $M=4$ and zero for $M=5$. The last two columns bound $`2e^2-p+h(1)+n_2h(2)+h(M)+G(e-d_2-d_4)-4d_2-8d_4`$ from above.

| $M$ | $n_2$ | $d_2$ | even | odd |
|---:|---:|---:|---:|---:|
|4|0|0|.604|1.447|
|4|1|.13|3.092|3.479|
|5|0|0|0|1.295|
|5|1|.09|1.312|3.103|
|5|2|.64|1.124|1.871|

All bounds are below four. Hence $M\le3$.

**Small labels.** Let $m$ count odd labels. By counting odd pairs, and since $M\le3$,
```math
\Delta=\sum_{i\lt j}g_{ij}-I(m)-n_3 . \tag{3}
```
Every gain is at most one. An odd-odd gain requires errors summing to at least $`2\sqrt{10}-6>.324`$ on a $3,3$ pair and at least $1/3$ on a $1,3$ pair. In the latter case put all the error at the smaller label to maximize the product.

If a zero label remains, all others must be threes, and its error $u$ satisfies $2\le u(3+.812-u)$, so $`u>.6`$. The only possible gains then come from that vertex, giving $\Delta\le0$.

If a label 2 remains, it gains against some 3. This pair alone requires error at least $2/3$ since $(2+u)(3+v)\le3(2+u+v)$ for $`u+v<1`$. No gain can be disjoint from this pair. An odd-odd gain is necessary by (3). If two or more threes gain against the 2, the odd-odd gain must therefore join two of them, and there are exactly two. But the two threes have combined error greater than $.324$, leaving $`u<.488`$ at label 2. Both incident gains require
```math
E\ge u+2(2-3u)/(2+u)=(2-u)^2/(2+u)\gt .812,
```
a contradiction. Thus only one 3 gains against the 2. Every odd-odd gain is incident to that same 3, giving at most $m-1$ such gains. Now $\Delta\le1-I(m)$, which suffices for $m\ge3$. If $m\le2$ the only remaining possibility is $1,2,3$ with both edges at 3 gaining. Writing $t$ for the entry of label 3, the sum is then at least $`t+12/t\ge2\sqrt{12}>6+.812`$.

**Only odd labels remain.** If $m\ge6$, the gain graph cannot contain three disjoint edges by the error budget. It therefore has at most $2m-2$ edges. Indeed if a maximum matching has two edges, its four endpoints span at most six edges. The unmatched vertices are independent, and each matched pair sends at most $m-4$ edges to them, since otherwise it can be replaced by two disjoint edges. A matching of size at most one gives the bound immediately. But (3) requires at least
```math
I(m)+m\ge m(m+2)/4\gt 2m-2
```
edges. For $m\le3$ a positive increment is impossible. For $m=4$, (3) forces the labels $1,3,3,3$ with every pair gaining. If $S$ is the sum of the three entries of label 3, their pairwise products are at least 10, so $S\ge3\sqrt{10}$. The fourth entry is at least $12/S$. Consequently
```math
E\ge S+12/S-10\ge 3\sqrt{10}+4/\sqrt{10}-10,
```
as claimed. For $m=5$ with a label 1, at most one edge may fail to gain. In particular the four threes have two disjoint gain edges, consuming more than $.648$ of error. The entry of label 1 is then below $1.164$, yet at least three threes multiply with it to at least four. Each would exceed $3.43$, impossible. Finally for five threes every pair must gain. Summing $`t_i+t_j\ge2\sqrt{10}`$ over all pairs gives the odd bound in (1).
