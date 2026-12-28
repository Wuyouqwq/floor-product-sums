# The second jump, in arbitrary dimension

Let $`0\le c<1`$, $\delta=c/(1-c)$, $a_j=j+(j-1)\delta$ for $j\ge1$, and
$f(v)=\lfloor(1-c)v+c\rfloor$. For a finite positive list $y$ put
```math
b_i=f(y_i),\quad e_i=y_i-b_i,\quad A=\sum b_i,\quad E=\sum e_i,
\qquad K=\sum_{i\lt j} f(y_i y_j)-\binom A2.
```
All assertions below concern tails with $`E<1`$. No stabilization theorem is needed for the tail inequalities.

**Theorem.** Every tail has $K\le2$. Define
```math
U=2\sqrt{a_2}+\frac{a_3}{\sqrt{a_2}}-4,\qquad
V=4\sqrt{a_5}-8.
```
There is a tail with $K=2$ and $`E\le u<1`$ exactly when $u\ge\min(U,V)$.
At its first occurrence the complete list, up to permutation and extra ones, consists of
```math
(\sqrt{a_2},\sqrt{a_2},a_3/\sqrt{a_2})\quad\text{if }U\le V,
\qquad
(\sqrt{a_5})^4\quad\text{if }V\le U,
```
where the superscript means four copies. Each description presupposes that the minimum is less than one.

In particular, for the stabilized correction the second critical value is
```math
\boxed{c_2=\frac{33-5\sqrt{41}}{32}=0.030761837901\ldots}.
```
The feasible interval is open at this endpoint. In fact
```math
U\lt 1\iff 16\delta^2+31\delta-1\lt 0
\iff \delta\lt \frac{5\sqrt{41}-31}{32},\qquad
V\lt 1\iff\delta\lt 1/64.
```
At $c=1/65$ the three-entry tail has $`E=113/(2\sqrt{129})-4<1`$
and its three edge scores are $2,3,3$.

The minimizing pattern changes exactly once while the second jump exists.
Indeed $`V(0)<U(0)`$ and $`V(1/64)=1>U(1/64)`$, where the argument is $\delta$.
On $0\le\delta\le1/64$,
```math
V'(\delta)=\frac8{\sqrt{5+4\delta}}\gt 3,\qquad
U'(\delta)=\frac{9+4\delta}{2(2+\delta)^{3/2}}\lt 2 .
```
Thus the unique crossing in this interval separates the four-entry and three-entry minimizers.

## 1. Reduction to at most four positive integer parts

Since $f(v)\le v$, all errors are nonnegative and $`E<1`$ implies $`b_i=\lfloor y_i\rfloor`$.
Write
```math
g_{ij}=f(y_i y_j)-b_i b_j,\qquad
K=\sum_{i\lt j}g_{ij}-\sum_i\binom{b_i}{2}.
```
Assume $K\ge2$. Repeatedly delete any entry whose removal does not decrease $K$.
The resulting tail satisfies
```math
\sum_{j\ne i}g_{ij}\ge1+\binom{b_i}{2}\qquad\text{at every entry }i.
\tag{1}
```
Throughout the reduction $E$ can only decrease. Let $n_j$ count the entries with $b_i=j$,
$m=\max b_i$, $`s=n_1+n_2`$, and $`z=\sum_{b_i=0}e_i`$.

An entry of class zero has zero score against any entry of class one, since
$`e_i(1+e_j)<(1-e_j)(1+e_j)\le1`$.
Two entries of class zero also score zero. For all other edges use
$`g_{ij}\le b_i e_j+b_j e_i+e_i e_j`$.
On the zero-one edges this latter bound would have contributed at least $n_1z$ in total.
Summing, and omitting the zero-zero pairs, gives
```math
\begin{split}
2K\le{}&\sum_i b_i(3-b_i)-(2A-1+E)(1-E)-(1-z)^2\\
       &-2\sum_{b_i\gt 0}(b_i-1)e_i-\sum_{b_i\gt 0}e_i^2-2n_1z .
\end{split} \tag{2}
```
Here $A\ge1$, since otherwise there is no scoring edge. In particular
$`4\le2K<\sum_i b_i(3-b_i)`$, so $s\ge3$.

Choose an entry of smallest error $t$ among classes one and two, and let its class be $p$.
By (1) its positive incident increments supply at least $p$ units.
Choose exactly $p$ of these units, taking $d_j\ge1$ from each distinct neighbor $j$ in a set $J$.
If $a$ of these neighbors belong to classes one and two, then
```math
(p+t)e_j\ge d_j-b_jt,\qquad
1\gt E\ge (s-a)t+\frac{p-t\sum_{j\in J}b_j}{p+t}.
```
This forces $`t>0`$, and expansion gives
```math
ps\lt 1+\sum_{j\in J}\bigl(b_j+p\,\mathbf1_{1\le b_j\le2}\bigr)
\le 1+p\max(m,4).
\tag{3}
```
Thus $s\le\max(m,4)$. For $m\ge4$, (2) would imply
$`4<2m-m(m-3)\le4`$. Hence $m\le3$ and $`s\in\{3,4\}`$.

If $s=4$, the sum over $J$ in (3) must be at least $4p$.
Each summand is at most four and equals four only when $p=b_j=2$.
Thus $p=2$ and there are two distinct class-two neighbors. In particular $n_2\ge3$.
Each neighbor has error at least
$a_5/(2+t)-2$, and the other two errors in classes one and two are at least $t$.
Consequently these four entries alone use error at least
```math
2t+2\left(\frac{a_5}{2+t}-2\right)\ge4\sqrt{a_5}-8=V\gt 0.9 .
\tag{4}
```

## 2. Eliminating class three

At any class-three entry of error $w$, choose four positive incident units by (1).
If the sum of the integer parts of their distinct neighbors is $L$, then
```math
4\le (3+w)(E-w)+Lw\lt 3+(L-2)w-w^2.
\tag{5}
```
Since $L\le12$, this forces $`w>1/10`$, which is incompatible with (4) when $s=4$.

Suppose $s=3$ and class three is present. Write $`T=\sum_{b_i=3}e_i`$.
When $n_3=1$, each choice in (5) has $L\le6$, so $`w>1/4`$.
When $n_3=2$, it has $L\le9$, so each $`w>1/7`$.
For $n_3\ge3$ use $`w>1/10`$. In all cases $`T>1/4`$.
Now (2) implies
```math
1\gt (1-z)^2/2+n_1z+\sum_{b_i\gt 0}(b_i-1)e_i .
\tag{6}
```
If $n_1\ge1$, the right side is at least $`1/2+2T>1`$.
Otherwise $n_2=3$. Set $`r=\sum_{b_i=2}e_i`$ and $`R=r+T<1-z`$.
By (6), $`1>R^2/2+R+T`$, whence $`R<3/5`$ and $`r<7/20`$.
No two class-two entries can gain a unit, since that would cost error at least
$`2\sqrt5-4>7/20`$.
At the smallest class-two error $t\le r/3$, the two units in (3) cannot use a class-zero
neighbor, since then the sum on the right is at most $`1+4<6`$.
Thus both units come from class three, giving
```math
2\le6t+(2+t)T\le2R+tT\lt 2,
```
a contradiction. This eliminates every entry of class three.

## 3. Three entries in classes one and two

We use these elementary bounds for the rest of the proof.
A pair of classes $1,1$ or $1,2$ gains at most one unit, and a pair of classes $2,2$
gains at most two. Indeed their sums are strictly less than $3,4,5$, respectively.
A gain on a $1,1$ pair costs error at least $2\sqrt2-2$, and a gain on a $1,2$
pair costs at least $1/2$, since $(1+u)(2+v)\le2+2(u+v)$ for $`0\le u<1`$.
A single or double gain on a $2,2$ pair costs at least $2\sqrt5-4$ or $2\sqrt6-4$, respectively.
Two double gains sharing a class-two endpoint $`x<3`$ are impossible, since the three entries would have sum at least
$`x+12/x>7`$.

First consider class zero. Each such entry must score against a class-two entry by (1),
and therefore also against the largest entry $2+w$.
It exceeds $1/3$ and scores only one per positive edge, since
$(2+w)(1-w)\le2$. There can be at most one such entry, by $w+2/(2+w)\ge1$.
When it is present $s=4$ is excluded by (4), and no double gain is possible.

Suppose $s=3$ and there is one class-zero entry. We need at least $2+n_2$ gains.
If $n_2\le2$, each scoring zero-two pair uses error at least $1/2$, since
$w+1/(2+w)\ge1/2$. Its complementary pair then cannot gain.
Across the three partitions into two pairs there are at most three gains in all.
This leaves only $n_2=1$, with all three gains incident to the class-two entry $x$
(the zero-two edge excludes its complementary one-one edge).
The sum would be at least $`x+(2a_3+1)/x\ge2\sqrt7>5`$.
If $n_2=3$, all three two-two pairs cannot gain, since that would cost error at least
$`3(\sqrt5-2)>2/3`$. To obtain five gains, all three zero-two pairs and two two-two
pairs must score an increment. The smallest class-two entry $x$ thus meets the zero and
the largest class-two entry on gaining edges. The sum is at least
$2x+6/x\ge7$ for $x\ge2$. This excludes class zero.

When $s=3$ there remain three entries with $n_2$ ranging from zero to three.

* If $n_2=0$, two gains sharing an endpoint $x$ require total sum at least
  $x+2a_2/x\ge4$.
* If $n_2=1$, all three pairs must gain, so $K=2$. The sum $S$ of the two
  class-one entries is at least $2\sqrt{a_2}$, and the third is at least $2a_3/S$.
  Since $`4a_2>2a_3`$, their total is at least
  $`2\sqrt{a_2}+a_3/\sqrt{a_2}`$. Equality forces the displayed three-entry tail.
* If $n_2=2$, four gains require a double on the two-two pair and a gain on each mixed pair.
  The class-two sum $S$ is at least $2\sqrt6$, giving total sum at least
  $`S+6/S\ge2\sqrt6+3/\sqrt6>6`$.
* If $n_2=3$, five gains require two doubles with a common endpoint, already excluded.

## 4. Four entries in classes one and two

By (4) at least three are of class two. Suppose the entries are $x\ge y\ge z'\ge2$
and $q$ of class one. Five units are necessary.
If a two-two pair gains twice, its complementary mixed pair cannot gain by the error costs.
A mixed gain at either endpoint $v$ of the double would force the three incident entries
to have sum at least $v+9/v\ge6$, leaving no room for the remaining entry.
Thus all mixed gains vanish, and at most four units remain.

Without doubles at least five pairs must gain. If all three two-two pairs gain,
then $yz'\ge a_5$ and $qy\ge a_3$, giving total at least $`2y+(a_5+a_3)/y`$.
Otherwise all mixed pairs and two two-two pairs gain, so $xz'\ge a_5$ and $qz'\ge a_3$,
giving total at least $`2z'+(a_5+a_3)/z'`$.
Both bounds are at least $`2\sqrt{2(a_5+a_3)}\ge8`$, a contradiction.

For four class-two entries, split the six edges into three perfect matchings.
Each matching gains at most two units, since a double leaves insufficient error for a disjoint gain.
Hence $K\le6-4=2$, and (4) gives $E\ge V$.
Equality in (4) forces $2+t=\sqrt{a_5}$ and every remaining entry equal to it.

## 5. Constructions and equality before reduction

The formula for $`U<1`$ follows by squaring $`7+4\delta<5\sqrt{2+\delta}`$.
On this interval $`\delta<1/16`$, so $`1\le\sqrt{a_2}<a_2`$ and
$`a_2\le a_3/\sqrt{a_2}<3`$. The three-entry list has integer parts $1,1,2$
and scores $2,3,3$, hence $K=8-6=2$.
When $`V<1`$, the four-entry list has integer parts all equal to two and every pair
scores five, hence $K=30-28=2$. These constructions attain both bounds.

At the first occurrence of $K=2$, every deletion must have had error zero.
For $`c>0`$ this permits only ones. Even at $c=0$, restoring an integer $j\ge3$
would change $K$ by at most $`\lfloor jE\rfloor-\binom j2<0`$, and restoring a two
would also decrease $K$, since all remaining errors are less than $1/2$.
This proves the equality statement in arbitrary dimension.
