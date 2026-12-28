# The last two-value competitor, with finite margins

Write $Q=\sqrt{(2-c)/(1-c)}$, $L=6-2\sqrt2$ and $C(k)=\binom k2$. The goal is to detect a strict improvement over the [stable value](stable-formula.md) in a **whole** normalized row $`[k,k+1)`$. We work in the strip

```math
0\lt c\le1/65,\qquad 3.07\le ck\le24/7 .
```

**Theorem.** In this strip the maximum at $k+u$ is the larger of $C(k)+P_c(u)$ and the best score of a list consisting of copies of $Q$ and $1/Q$. In particular, for every $`0<c\le1/994`$ the exact stabilization index is $k_0(c)=J(c)+1$, where $J(c)$ is the last row in which such a list beats $C(k)$ by at least three with sum strictly below $k+1$. For the full proof read Section 1, [the sharp strip argument](last-strip.md), then Sections 3–4 below. Section 2 and the opening of Section 3 give an independent route when $k\ge3000$.

## 1. A quantitative splitting lemma

Suppose a maximizing vector at $k+u$, $`0\le u<1`$, has $n\ge0.914k/\sqrt2$ copies of $Q$. The same score is attainable with copies of $Q$ and $1/Q$ alone.

Remove those $n$ copies and on the remaining entries write $`t_i=Qy_i`$, $`b_i=f_c(t_i)`$, $`e_i=t_i-b_i\ge0`$, $`E=\sum_i e_i`$. For the full score $B\ge C(k)$ the diagonal, main pairs, and cross losses give

```math
3k+1\ge(k+u)^2-2B
\ge 2n+n^2\delta+2nE,\qquad \delta=\frac{c}{1-c}.
```

Consequently

```math
E\le \frac{(3+1/k)\sqrt2}{1.828}-1-\frac{0.914\cdot3.07}{2\sqrt2}\lt 1/3 .
```

Split label $b_i=2h+r$ into $h$ copies of $Q$ and $`r\in\{0,1\}`$ copies of $1/Q$. Its cost multiplied by $Q$ is $`h a_2+r\le t_i`$ and its main-edge contribution is unchanged. Between groups $i,j$ the new score is $`\lfloor b_i b_j/2\rfloor`$.

If the score on a pair drops by an integer $z\ge1$, then

```math
2z-\mathbf1_{\{b_i b_j\ \mathrm{odd}\}}
\le b_i e_j+b_j e_i+e_i e_j.
```

This uses $f_c(v)\le v$ and $Q^2\ge2$. Two labels at most two cannot lose, since $`2E+E^2/4<1`$. Call labels at least three large. When $b_i=3$ and $b_j\le2$, a loss is impossible too, since $`3e_j+(2+e_j)e_i\le3E<1`$.

When $b_i\ge4$ and $b_j\le2$, we have

```math
z\le \frac{(b_i+e_i)e_j}{1-e_i}.
```

Indeed $b_j\le1$ in the odd case, and in the even case $`2z-b_j e_i\ge2z(1-e_i)`$. Write $`E_s,E_l`$ for the sums of the small and large errors, and $R$ for the sum of large labels. The loss to all small labels from a given $b_i\ge4$ is at most

```math
b_i E_s+(b_i+1)\frac{e_i E_s}{1-e_i}
\le b_i E_s+(b_i+1)E^2 \lt  b_i E_s+b_i/6,
```

using $`E_s\le E-e_i\le E(1-e_i)`$. Among large labels alone, summing $`z\le b_i e_j+b_j e_i+e_i e_j`$ bounds losses by $`R E_l-3E_l+E_l^2/2\le R E_l`$. Thus if $`R>0`$ total losses are strictly below $`R/3+\sum_{b_i\ge4}b_i/6`$. The internal score $h(h-1)+hr$ of a split group equals one at $b_i=3$ and is at least $b_i/2$ for $b_i\ge4$. The resulting strict improvement contradicts maximality. When $R=0$ there are no losses, proving the assertion.

## 2. An independent test at the right endpoint for large rows

In this section assume $k\ge3000$.

A list with $n'$ copies of $Q$ and $\ell$ of $1/Q$ has cost $n'Q+\ell/Q$ and score $B=n'(n'+\ell-1)$. Put $z=n'+\ell/2$, $X_u=(k+u)/Q$ and $`t=c/[2(2-c)]`$. Then $z\le X_u+t\ell$ and $B=z^2-z+\ell(2-\ell)/4$. When $B\ge C(k)$, substituting the upper bound for $z$ and maximizing the resulting quadratic in $\ell$ gives

```math
B-C(k)\le X_u^2-X_u-C(k)+\frac{(1/2+(2X_u-1)t)^2}{1-4t^2}.
```

The last summand is below $3$ since $`X_1c/(2-c)<1.22`$ and $`1-4t^2>0.999`$. Using $1/Q^2=1/2-t$, $1/\sqrt2-1/Q\le t$ and $t\ge c/4$ gives

```math
X_1^2-X_1-C(k)\le k(L-ck)/4 .
```

At $u\le0.97$ the right side may be decreased by at least $0.029k$, since $`X_1^2-X_1-(X_u^2-X_u)=(1-u)((2k+1+u)/Q^2-1/Q)`$. This contradicts $B\ge C(k)$ even at $ck=3.07$. For $`u>0.97`$ both stable jumps have already occurred, because $`4\sqrt{a_5}-8<0.957`$ throughout the strip.

Thus for every row where each strict failure has a maximizer as in Section 1, the row fails **if and only if**

```math
\exists n',\ell\ge0\ \text{integers},\qquad n'Q+\ell/Q\lt k+1,\qquad
n'(n'+\ell-1)\ge C(k)+3. \tag{1}
```

In particular if $ck\ge L$ no such failure exists. In (1) it is essential to use a strict inequality on the cost. A witness defines a suitable $`u<1`$ even when the available margin is very small. See [the exact search](cert/pair_witness.md).

## 3. The two candidates and the cost of inverting them

For $k\ge3000$ choose a maximizer of smallest sum. Its tight-edge multipliers exist by the [finite demand argument](finite-method.md). The [concentration lemma](scaling/critical-concentration.md) leaves two possibilities. A mass greater than $0.30k$ in $`[1,1.1)`$ precludes a strict improvement by the [near-one estimate](stability/near-one-strip.md), since $`3+64/k<3.07`$ here. Otherwise the number of copies of $Q$ is at least $0.914k/\sqrt2$, so Sections 1–2 apply. This proves the formula and the equivalence with (1) independently for these rows.

The [block proof](last-strip.md) establishes the same conclusions throughout the stated strip, which implies $k\ge200$. We now use only these conclusions.

In fact the second candidate is obtained with only two integer tests. Write $m=2n'+\ell$, $\beta=c/(2-c)$ and $X=2(k+u)/Q$. The exact identities are

```math
2(n'Q+\ell/Q)/Q=m-\beta\ell,\qquad
4B=(m-1)^2-(\ell-1)^2.
```

For $B\ge C(k)$ and sum at most $k+1$, one has $m\le Q(k+1)$ and

```math
(\ell-1)^2\le Q^2(k+1)^2-2k(k-1)\lt 11k,\qquad
\beta\ell\le \frac{1.73}{k}(1+\sqrt{11k})\lt 1 .
```

At $m\le\lfloor X\rfloor$ the parity choice $\ell=0$ or $1$ is feasible and maximizes the score at that $m$. The resulting maximum increases weakly with $m$. Thus we need only $\lfloor X\rfloor$ and $\lfloor X\rfloor+1$. At the latter take the smallest nonnegative $\ell\le m$ of the correct parity satisfying $m-\beta\ell\le X$, if one exists. This is the $d=2$ empty word in the [forward query](stability/query_catalogue.py).

For $`C(k)<M\le C(k+1)`$ take the smallest $p$ for which $\lfloor(p-1)^2/4\rfloor\ge M$. A larger $m$ cannot improve on the parity choice at $p$ while competing with the $k+1$ ones, since $`m-\beta\ell>m-1\ge p`$. At $p$ take the largest allowed $\ell$ of the correct parity with $(\ell-1)^2\le(p-1)^2-4M$. Compare with the stable candidate and $k+1$ ones. This proves the [inverse query](inverse.py) in the same strip, including the possibility of overshooting $M$.

## 4. Where the last exception occurs

For $`0<c\le1/10`$ the [integer search](cert/pair_witness.md) returns the largest row $J(c)$ satisfying (1). The pair at that row defeats the stable formula. If

```math
0\lt c\le1/65,\qquad c(J(c)+1)\ge3.07 ,
```

then **every** subsequent row is stable. Up to $ck=24/7$ this follows from Section 3 and the absence of a witness. Above it, apply the [uniform stability bound](nearcritical/sharp-uniform-bound.md). The two inequalities hold on $`0<c<t_{3116}=0.00100680282225\ldots`$ by the [explicit lower bounds](cert/pair-lower-bounds.md). This interval includes $`0<c\le1/994`$. Its right endpoint concerns this particular sufficient test. It need not be the first failure of the index formula.

For instance, at $c=10^{-12}$ the last exception is $`J=3\,171\,572\,242\,708`$, witnessed by $`2\,242\,640\,239\,149`$ copies of $Q$ and $`1\,386`$ reciprocals. Hence $`k_0=3\,171\,572\,242\,709`$. No intervening rows need be scanned.

At other shifts, the two-value construction still gives the lower bound $J+1$. Equality also follows whenever this matches the [refined upper bound](nearcritical/refined-bound.md), as it does at $c=1/65$.
