# The first jump and its two equality patterns

Write $\delta=c/(1-c)$, $a_j=j+(j-1)\delta$ and
$f(v)=\lfloor(1-c)v+c\rfloor$. For any finite positive tail put
```math
b_i=f(y_i),\qquad e_i=y_i-b_i,\qquad E=\sum_i e_i,\qquad
g_{ij}=f(y_i y_j)-b_i b_j,\qquad
K=\sum_{i\lt j}g_{ij}-\sum_i\binom{b_i}{2}.
```
We restrict to $`E<1`$, so $`b_i=\lfloor y_i\rfloor`$. Permutations and extra copies of $1$ are immaterial.

**Theorem.** Put
```math
P=2\sqrt{a_2}-2,\qquad
T=2\sqrt{a_5}+\frac{a_3}{\sqrt{a_5}}-5
 =\frac{13+10\delta}{\sqrt{5+4\delta}}-5.
```
For $`0\le c<1/5`$, the least $E$ with $K\ge1$ is $\min(P,T)$.
The full list of minimizers is

| Range | Minimizing tail |
|---|---|
| $`0\le c<c_*`$ | $`(a_3/\sqrt{a_5},\sqrt{a_5},\sqrt{a_5})`$ |
| $`c=c_*`$ | Both rows |
| $`c_*<c<1/5`$ | $`(\sqrt{a_2},\sqrt{a_2})`$ |

Here $`c_*=\delta_* /(1+\delta_*)=0.01009626926\ldots`$, where $`\delta_*`$ is the unique positive root of
```math
441\delta^4+1662\delta^3+2083\delta^2+861\delta-9=0.
```
In fact every tail with $E\le P$ has $K\le1$ in this range. If $K=1$, the tail is either the equal pair or a triple of classes $(1,2,2)$ with all three gains equal to one, possibly supplemented by entries of classes $0,1$ with no incident gains. For $`1/5\le c<1`$ there is no tail with $`E<1`$ and $K\ge1$.

The proof uses only inequalities for arbitrary finite tails. We first classify small offsets for the ordinary floor, then transport the classification to the shifted thresholds.

## 1. An ordinary-floor lemma

Call a tail **reduced** if deleting any entry strictly decreases $K$, equivalently
```math
\sum_{j\ne i}g_{ij}\ge 1+\binom{b_i}{2}
\quad\text{for every }i.
```
Set $R=2\sqrt2-2$, so $4R+R^2=4$ and $`R<5/6`$.

**Lemma.** With $f(v)=\lfloor v\rfloor$, suppose a reduced tail has all $b_i\ge1$, all $`e_i>0`$, $E\le R$ and $K\ge1$. Its integer parts are either $(1,1)$ or $(1,2,2)$. In both cases every pair has $g_{ij}=1$ and $K=1$.

**Proof.** For a pair of ones in the integer parts, positive gain requires the sum of the two entries to be at least $2\sqrt2$. This uses all the offset, giving just the pair, with equal entries. Henceforth pairs of integer parts $(1,1)$ have zero gain.

Write $m=\max b_i$, let $n_j$ count the entries with integer part $j$, and put $`s=n_1+n_2`$. We claim
```math
s\lt R\max(m,4)+R^2.
```
If $`s>0`$, choose the least error $t$ in classes $1,2$ and denote its integer part by $p$. Reduction supplies at least $p$ units of incident gain. Take exactly $p$ such units from a neighbor set $J$, with $c_j\ge1$ units from $j$, and let $a$ count members of $J$ in classes $1,2$. Then
```math
(p+t)e_j\ge c_j-b_jt,\qquad
R\ge (s-a)t+\frac{p-t\sum_{j\in J} b_j}{p+t}.
```
Multiplying through and using $`(s-a)t^2>0`$, $st\le R$ and $`|J|\le p`$ gives
```math
ps\lt \sum_{j\in J} b_j+pa+R-\frac{p(1-R)}t
\le p\max(m,4)+R-\frac{p(1-R)s}{R}.
```
Thus $`s<R\max(m,4)+R^2/p`$, proving the claim, which is automatic for $s=0$. In particular $s\le3$ for $m\le3$, and $s\le m$ for $m\ge4$.

Let $`D=\sum_i b_i(1+2E-b_i)`$. Bounding all products by their unfloored values gives
```math
2K\le D+E^2-2\sum_i b_i e_i-\sum_i e_i^2.
```
Each class $1,2$ entry contributes at most $2R$ to $D$, and each higher entry contributes a negative amount. Thus for $m\ge4$,
```math
2K\le m(1+4R-m)+R^2\le12R-8\lt 2.
```

For $m=3$, write $`L=\sum_{b_i=1}e_i`$ and $H=E-L$. Pairs within class $1$ have zero gain, so we can subtract the unfloored excess on each such pair. Combining their quadratic terms with the diagonal squares gives
```math
2K\le D+E^2-2E-2H-L^2-2(n_1-1)L.
```
If $n_1\le1$, use $E^2-L^2\le2H$ to obtain
```math
2K\le D-2E\le 4R-10(1-R)\lt 2.
```
Indeed $D-2E$ increases with $E$, and at $R$ the largest bound comes from one class $1$, two class $2$ and one class $3$ entries. If $n_1\ge2$, use $H+L=E$ to get
```math
2K\le D+E^2-4E\le2R+R^2-6(1-R)\lt 2,
```
using $s\le3$ and $n_3\ge1$.

Now $m\le2$ and $s\le3$. Every gain is at most one since $`2R+R^2/4=1+R<2`$. At least one class $2$ entry is needed, and two entries in total cannot suffice. For three class $2$ entries the sum of gains is at most $`4R+R^2/3<4`$, too little. For one class $2$ entry with error $z$ and two class $1$ entries, both mixed pairs must gain one. This requires
```math
E\ge z+\frac{2(1-z)}{2+z}\gt R,
```
where the last inequality follows from $`z^2-Rz+2-2R=(z-R/2)^2+1-R>0`$. The remaining case $(1,2,2)$ needs all three gains. This proves the lemma.

## 2. Compressing the errors

Take $0\le\delta\le1/4$ and assume $K\ge1$, $`E<1`$ and $E\le P$. Delete entries as long as $K$ does not decrease. The result is reduced and all remaining errors are positive. Indeed, for an entry with $e_i=0$ and integer part $b\ge1$, the incident gain is at most $`bE<b\le1+\binom b2`$.

Put $\lambda=R/P$ and transform each remaining entry to
```math
\widetilde y_i=\max(1,b_i)+\lambda e_i.
```
Compute the new gains using the ordinary floor. The offset is now at most $R$. The diagonal costs $\binom{b_i}{2}$ are unchanged even for $b_i=0$. We claim that **each individual gain is preserved or increased**. Two useful identities, from $P+P^2/4=1+\delta$ and $R+R^2/4=1$, are
```math
\lambda\delta=(1-\lambda)(1+\lambda P^2/4),\qquad
\lambda^2\delta=(1-\lambda)(R/P+R^2/4)\ge1-\lambda.
```

Suppose first that $`b_i,b_j\ge1`$, and write $`B=b_i b_j`$ and $`q=f(y_i y_j)`$. For $q\le B$ the claim is immediate. For $`q>B`$,
```math
\begin{aligned}
\widetilde y_i\widetilde y_j-q
&\ge -(1-\lambda)(q-B)+\lambda(q-1)\delta
     -\lambda(1-\lambda)e_i e_j\\
&=(1-\lambda)\big[B-1+\lambda((q-1)P^2/4-e_i e_j)\big]\ge0
\end{aligned}
```
because $q\ge2$ and $`e_i e_j\le P^2/4`$.

An original class $0$ entry cannot score against class $0$ or $1$, since $`E<1`$. For a pair of classes $0,b$ with $b\ge2$, write the original entries as $x$ and $b+z$. If the pair scores $q\ge1$, then $z\ge(b-1)\delta\ge\delta$ and
```math
\begin{aligned}
(1+\lambda x)(b+\lambda z)-b
&=\lambda x(b+z)+\lambda z[1-(1-\lambda)x]\\
&\ge \lambda[q+(q-1)\delta]+\lambda^2\delta\ge q.
\end{aligned}
```
This proves the claim. The transformed tail remains reduced, so the lemma applies. Its $K$ is exactly one. Thus the original tail also had $K=1$, and on the reduced tail every original gain equals the corresponding transformed gain.

## 3. Sharp bounds, including equality

If the transformed classes are $(1,1)$, the original classes must also be $(1,1)$ since the pair gained one. Its product is at least $a_2$, so $E\ge P$, with equality only for two copies of $\sqrt{a_2}$.

Otherwise write the original entries as $t,y,z$, with $y,z$ in class $2$. Put $S=y+z\ge2\sqrt{a_5}$, since $yz\ge a_5$. If $t$ were in class $0$, we would need $ty,tz\ge1$. Then
```math
E\ge S-4+2/S\ge 2\sqrt{a_5}-4+1/\sqrt{a_5}\gt P.
```
For the strict inequality, the left expression exceeds $P$ at $\delta=0$ and its derivative $`(4-2/a_5)/\sqrt{a_5}`$ exceeds $P'=1/\sqrt{a_2}$ throughout $`[0,1/4]`$.

Thus $t$ is in class $1$, and $ty,tz\ge a_3$. Consequently
```math
E\ge S-5+\frac{2a_3}{S}\ge T
```
since the right side as a function of $S$ is strictly increasing for $S\ge2\sqrt{a_5}$. Equality requires $y=z=\sqrt{a_5}$ and $`t=a_3/\sqrt{a_5}`$. Conversely both listed constructions have the asserted classes and score exactly one above baseline whenever used. In particular $`a_2\le\sqrt{a_5}<a_3`$ and $`1<a_3/\sqrt{a_5}<a_2`$ throughout this interval.

For $`0\le\delta<1/4`$ the pair has $`P<1`$, so restricting the search for the minimum to $E\le P$ lost nothing. The sign of $T-P$ equals the sign of the polynomial in the theorem, obtained by squaring twice with positive sides. It changes once, from negative to positive, before $\delta=1/4$.

At $\delta=1/4$ the lower bound is $P=1$, which excludes every $`E<1`$. Lowering any larger $\delta$ to $1/4$ while keeping the entries fixed preserves the integer parts when $`E<1`$ and can only increase the pair scores.

## 4. Restoring the deleted entries

Every deletion preserved $K$. Reverse the deletions, applying the same compression to the entire tail, including the restored entries. The reduced pair or triple already uses at least $13/\sqrt5-5$ of the compressed offset by the ordinary-floor bounds in Section 3. Thus the total compressed error of all restored entries is at most $`R-(13/\sqrt5-5)<1/50`$. In the compressed triple each error is below $3/8$, since the two other entries have sum at least $2\sqrt3$ for a mixed pair or $2\sqrt5$ for a class $2$ pair. The compressed equal pair uses all of $R$ and its errors are $R/2$.

Suppose we first restore a class $b\ge2$ entry with compressed error $w$. All previous integer parts after compression are at most $2$, and every preceding error is at most $R/2$. At least $h=\binom b2$ units of gain are needed to preserve $K$, and compression does not decrease any of them. For $b=2$ each product excess is at most $`R+(2+R/2)/50<1`$. For $b\ge3$, choosing exactly $h$ units from at most $h$ neighbors gives
```math
h\le (b+w)R+2hw\le (b+1/50)R+2h/50\lt h,
```
where $h\ge b$ and $`R<5/6`$. Both are impossible. Hence only classes $0,1$ can be restored. Their gains are nonnegative, since $`a_p a_q\ge a_{pq}`$ for $p,q\ge1$, and therefore every restored edge has zero gain. At a minimum the restored entries must have zero error, leaving only copies of $1$. This proves all the equality assertions, including at $c=0$.
