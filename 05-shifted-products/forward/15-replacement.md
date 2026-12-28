# XV, lemma. A shifted replacement at the square root of the second threshold

Use the notation of [Part I](01-stable.md). Set $r=\sqrt{a_2}$, $0\le c\le1/8$, and
```math
d=\frac{2}{(1-c)(2-c)},\qquad
b_i=f_c(ry_i),\qquad
e_i=(1-c)ry_i+c\mathbf1_{\{b_i\gt 0\}}-b_i .
```
For a finite list of nonnegative entries put
```math
F=\sum e_i,\qquad P=\sum b_i,\qquad l=\#\{i:b_i=1\},
\qquad B=\sum_{b_i\ge3} b_i.
```

**Lemma.** If
```math
F\lt \frac{(1-c)(2-c)}4,\qquad dcB\le4 ,
```
one can replace the list by copies of $r$ and $1/r$ with no increase in mass or decrease in score, preserving the label sum $P$. At least one comparison is strict unless the original list already has these two values, allowing zeros. Interactions with any additional copies of $r$ are preserved.

In particular, for $k\ge10^4$, $ck\le2.59$ and total mass at most $k+1$, it suffices that $F\le.4998$. Indeed $`c<.00026`$, $`r<1.415`$, $`d<1.0004`$ and $`dcB\le dcr(k+1)<3.67`$.

## 1. The score bound

Let $`\varepsilon_i=d e_i`$, so $`\sum\varepsilon_i<1/2`$. Call labels at least three high and all others low. For a pair write
```math
t_{ij}=f_c(y_i y_j)-b_i b_j/2 .
```
When both labels are positive we have
```math
\begin{aligned}
(2-c)t_{ij}
&\le (2-c)\big((1-c)y_i y_j+c-b_i b_j/2\big)\\
&= (b_i-c)e_j+(b_j-c)e_i+e_i e_j
    +\tfrac c2(b_i-2)(b_j-2).
\end{aligned} \tag{1}
```

For two low labels the increment is nonpositive, and for two ones it is $-1/2$. In fact if a label vanishes, $`y_i y_j\le F(2+F)/((1-c)(2-c))<1`$. For two positive low labels of even product a positive increment would require the right side of (1) to be at least $2-c$, whereas it is at most $2F+F^2/4$. For two ones a positive increment would require at least $(2-c)/2$, whereas the right side is at most $F+F^2/4+c/2$.

On all other pairs, with $`p_i=(b_i-2)_+`$, we claim
```math
2[t_{ij}]_+
\le b_i\varepsilon_j+b_j\varepsilon_i+\varepsilon_i\varepsilon_j+
\frac{dc}{2}p_i p_j\,\mathbf1_{\{\max(b_i,b_j)\ge4\}} . \tag{2}
```
For a zero label use $`f_c(y_i y_j)\le y_i y_j`$ and
$`2y_i y_j\le d(b_i+e_i)(b_j+e_j)`$. Otherwise (1) suffices except for two labels three. In that case a positive increment is at least $1/2$, so $c/2\le ct_{ij}$. Moving this term to the left of (1) gives
```math
2(1-c)t_{ij}\le 3e_i+3e_j+e_i e_j ,
```
which proves (2) since $d\ge1/(1-c)$.

We sum the first three terms as in the local comparison of [Part IV](04-last.md). Write $L,X$ for the sums of $\varepsilon_i$ on low and high labels, and $`E=L+X<1/2`$. For high $i$ let $q_i$ be the sum of positive increments against low labels. Each positive increment against low $j$ has $`b_j\le2t_{ij}`$ by integrality. Therefore
```math
2(1-\varepsilon_i)q_i\le(b_i+\varepsilon_i)L,\qquad q_i\le b_iE/2 .
```
The second inequality follows from $L\le E-\varepsilon_i$ and $`(b_i+1)E\le b_i`$. For the high pairs the first three terms of (2), after division by two, sum to at most $`\sum_{\rm high}b_i(X-\varepsilon_i)/2+X^2/4`$. Adding the $q_i$ by the first inequality gives the bound
```math
\sum_{\rm high}\left[
\frac{b_i E}{2}+
\varepsilon_i\left(q_i-\frac{b_i}{2}+\frac L2+\frac X4\right)
\right]\le BE/2.
```
The parentheses are nonpositive by $`q_i\le b_iE/2`$.

It remains to pay the last term of (2). Let $m$ count labels three, and put $`B_4=\sum_{b_i\ge4}b_i`$, $`P_4=\sum_{b_i\ge4}p_i`$. The correction to the total increment is at most
```math
\frac{dc}{4}\left(mP_4+\frac{P_4^2}2\right)
\le \frac{dc}{8}(2m+B_4)P_4
\le \frac{P_4}{2}.
```
Thus if $`B>0`$ the positive increments involving high labels total strictly less than
```math
B/4+P_4/2\ \le\ \sum_{\rm high}\frac{b_i(b_i-2)}4 .
```
Here $b(b-3)\ge2(b-2)$ for $b\ge4$.

The score is $`(P^2-\sum b_i^2)/4+\sum_{i<j}t_{ij}`$. Counting also the negative half units between labels one proves
```math
\boxed{\qquad
\operatorname{score}\le \frac{P^2-2P+l(2-l)}4 .
\qquad} \tag{3}
```
The inequality is strict when $`B>0`$.

## 2. Restoring parity

Take $l'=l$ if $l\equiv P\pmod2$. Otherwise use $l'=l-1$ for $l\ge2$, and $l'=l+1$ for $l=0,1$. A mismatch requires an odd label at least three, so $0\le l'\le P$. Take $(P-l')/2$ copies of $r$ and $l'$ reciprocals. The score is the right side of (3) with $l'$ replacing $l$. This is at least the original score, using integrality when $l=1$ and $P$ is even.

The mass of the original list is exactly
```math
\frac{Pr}{2}+\frac{\delta}{2r}\left(\sum_i p_i-l\right)
      +\frac{F}{(1-c)r},
```
while the new mass is $Pr/2-\delta l'/(2r)$. The difference is nonnegative because a mismatch requires $\sum p_i\ge1$. If $`B>0`$, the score strictly increases except possibly when $l=1$ and $P$ is even. In that case $l'=2$ gives a strict saving whenever $`c>0`$ or $`F>0`$. When $c=F=0$ all increments are nonpositive and the high labels alone give a deficit of at least $3/4$ in (3), more than the $1/4$ needed. Finally if $B=0$, equality of costs forces $F=0$, so each entry already equals its own replacement. This proves the lemma.
