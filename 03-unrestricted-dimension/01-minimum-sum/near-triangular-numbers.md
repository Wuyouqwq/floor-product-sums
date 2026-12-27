# Minimum sums near triangular numbers and two classes of optimizers

Given $M=\binom k2-d$, find the minimum sum $g(M)$ subject to $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor\ge M$ over all vectors of finitely many nonnegative real entries. **Whenever $4d\le k$, two candidates determine $g(M)$.** One class starts with $k$ copies of 1 and merges some entries. The other uses copies of $\sqrt2$ with at most one extra $1/\sqrt2$. We can enumerate all optimizers in both classes.

## Statement of the result

Take integers $k\ge2,\ d\ge0$. Let

```math
r=\sqrt2,\qquad M=\binom k2-d,\qquad
q=\lfloor rk\rfloor,\qquad H(p)=\left\lfloor\frac{(p-1)^2}{4}\right\rfloor .
```

Write $p$ as $2n+\varepsilon$, where $`\varepsilon\in\{0,1\}`$. Take $n$ copies of $r$ and, if $\varepsilon=1$, append one $1/r$. The resulting vector has sum $p/r$ and objective $H(p)=n(n-1)+n\varepsilon$. Call it the standard vector.

**Theorem.** If $k\ge4d$, the following table gives the minimum sum and all optimizers subject to $\Phi\ge M$, up to permutation and padding with zeros.

| Condition | Minimum sum $g(M)$ | All optimizers |
|---|---:|---|
| $M>H(q)$ | $k$ | Positive integers $a_i$ satisfying $\sum a_i=k$ and $\sum\binom{a_i}{2}\le d$ |
| $M\le H(q)$ | $q/r$ | Entries $j_i/r$ with positive integers $j_i$, $\sum j_i=q$, and loss $\ell\le H(q)-M$ as defined below |

Let $o$ be the number of odd numerators and put $\varepsilon=q\bmod 2$. The same function $H$ also gives the loss.

```math
\boxed{\ell=H(o)+\sum_i H(j_i)},\qquad
4\ell=\sum_i j_i(j_i-2)+o(o-1)+\varepsilon .\tag{1}
```

To require $T(x)=g(M)$ and $\Phi(x)=M$, replace the last inequality in the relevant row by equality. In the first row the number of exact optimizers equals the number of partitions of $d$ into positive triangular numbers, since $\sum_{a_i\ge2}a_i\le2d\le k$. The second row also requires only integer partition counts. When $H(q)=M$, odd $q$ gives only the standard vector, whereas even $q$ gives two solutions. The other splits one $r$ into two copies of $1/r$.

For example, $k=17,\ d=4$ gives $M=132$. Then $q=24$, $H(24)=132$, and $g(132)=12\sqrt2$. The optimizers are 12 copies of $\sqrt2$, or 11 copies of $\sqrt2$ with two copies of $1/\sqrt2$. Taking $d=3$ instead gives $M=133$ and $g(133)=17$. The two exact optimizers use a single 3 or three 2s, completed with 1s.

**The exact count in the second row depends only on the loss and parity.** Put $s=H(q)-M$. It suffices to list all nonnegative integers $o$ of the same parity as $q$ and all multiplicities $m_j$ of numerators $j\ge3$ satisfying

```math
H(o)+\sum_{j\ge3}H(j)m_j=s,\qquad
\sum_{\substack{j\ge3\\j\text{ odd}}}m_j\le o .
```

Use numerator $1$ to bring the number of odd numerators to $o$, then numerator $2$ to bring the sum to $q$. The last step of the proof shows there is always room. For example, if $k=29,\ d=7$ then $M=399$, $q=41$, and $H(41)=400$. Two numerator sequences have loss 1. Use one 3 or three 1s and fill the rest with 2s. Hence $N(399)=2$. If we require only $\Phi\ge399$, include one more optimizer with $\Phi=400$.

## Two equations at the transition

Put $J=k+2d$. If $J<rk+1$, then $g(M)<k$ holds if and only if one of the following cases occurs.

| Condition | Minimum sum | All optimizers, each exact |
|---|---:|---|
| $J^2=2k^2-1$ | $J/r$ | $(J-1)/2$ copies of $r$ and one of $1/r$ |
| $(J-1)^2=2k^2-2$ | $(J-1)/r$ | $(J-1)/2$ copies of $r$, or split one into two copies of $1/r$ |

In particular, when $2d<(\sqrt2-1)k$ only the first family remains. For example, $k=5,\ d=1$ gives $g(9)=7/\sqrt2$ with a unique optimizer.

**Deduction from the theorem.** If $J<rk+1$ but $k<4d$, substituting $k\le4d-1$ gives $(2-4(r-1))d<2-r$, possible only for $k=3,\ d=1$. Then $M=2$. A feasible vector of sum at most $2r<3$ must reduce after merging to two entries, both $r$. Splitting one as $a+b=r$ while preserving $\Phi=2$ requires $ar=br=1$. Any further split decreases $\Phi$ by at least 1. This agrees with the second family.

The theorem applies in all other cases. Check $k=2$ directly and assume $q\ge4$ henceforth. Put $L=2k^2-q^2>0$ and $\varepsilon=q\bmod2$. If $H(q)\ge M$ then

```math
2(H(q)-M)=J-q-\frac{L-\varepsilon}{2},\qquad
1>J-rk\ge L\left(\frac12-\frac1{rk+q}\right)-\frac{\varepsilon}{2}>
\frac{3L}{8}-\frac{\varepsilon}{2}.
```

Hence $L<4$. Squares modulo $8$ can only be $0,1,4$, excluding $L=3$. The cases $L=1,2$ correspond to odd and even $q$ respectively, and $rk-q=L/(rk+q)<1$. The preceding display gives $J-q<2$, hence $H(q)=M$, with $J=q$ and $J=q+1$ respectively. Conversely, set $q=J$ and $q=J-1$ in the two respective equations in the table. Both give $q<rk<q+1$ and $H(q)=M$.

## Proof of the theorem

Write $T=T(x)=\sum_i x_i$ and $\Phi=\sum_{i<j}\lfloor x_ix_j\rfloor$. Take an optimizer with $\Phi\ge M$, remove zeros, and repeatedly merge pairs of product below 1. Merging preserves $T$ and cannot decrease $\Phi$, hence preserves optimality. We study the merged solutions first and then recover all others.

We use the tight edge weights from [the basic methods](../../00-problem-and-methods.md). A pair whose product is a positive integer can be assigned a nonnegative weight $w_{ij}$ so that the weights incident at each vertex sum to exactly $x_i$. All other edges have weight zero. This follows from the first-order conditions for minimizing $\sum x_i$ in the variables $\log x_i$ after fixing integer lower bounds on pairwise products. Every entry has a neighbor joined to it by an edge of positive weight.

### 1. Bounding the edge contributions relative to $3/2$

Put $`F=\sum_{i<j}\{x_ix_j\}`$ and $\delta=k-T\ge0$. From $2\Phi=T^2-\sum x_i^2-2F$ we obtain

```math
B=\sum_i x_i^2-\frac32T+2F
=\sum_{i \lt j}w_{ij}(x_i+x_j-3)+2F
\le 2d-\frac k2-(k+T-\tfrac32)\delta
\le -(k+T-\tfrac32)\delta .\tag{2}
```

The advantage of $3/2$ is that an edge of positive weight and product at least $3$ contributes strictly positively, while an edge of product $2$ can contribute negatively only if both endpoints lie in $(1,2)$.

Let $m$ count the copies of $r$ and put $\rho=r(3/2-r)=3r/2-2$. The total negative contribution from edges between two copies of $r$ has magnitude at most $\rho m$. Every other negatively contributing edge of product $2$ has an endpoint $x\in(1,r)$. Let $A$ consist of all entries in this interval, counted by index. For each $x\in A$ the magnitude of its negative contribution is at most

```math
x(3-x-2/x)=(x-1)(2-x).
```

Write $G$ for the sum of these bounds, and $F_A$ for the sum of the fractional parts of products within $A$. If $|A|\ge2$, the internal products lie in $(1,2)$, so

```math
F_A=\sum_{i \lt j,\ i,j\in A}(x_ix_j-1)
\ge\sum_{i\in A}(x_i-1)\ge G.
```

If $|A|\le1$, then $G\le1/4$. We will use these two estimates repeatedly.

### 2. An optimizer containing 1 must be integral

If there are $u\ge1$ copies of $1$, merging ensures that every other entry is at least $1$. The magnitude of the negative contribution from edges of product $1$ is at most $u/2$. Write $`R=\sum_i\{x_i\}`$. Pairs involving a $1$ contribute $uR$ to the fractional parts, with no overlap with $F_A$. By $R\ge m(r-1)$ and (2),

```math
(k+T-\tfrac32)\delta+
\left(2u-\frac{\rho}{r-1}\right)R
\le \frac u2+\frac14 .
```

Both coefficients are at least $u$ and the right side is strictly less than $u$. Since $\delta+R=k-\sum\lfloor x_i\rfloor$ is a nonnegative integer, it must vanish.

### 3. Bounding negative contributions in the absence of 1

In the absence of $1$ there is at most one entry $z<1$. An edge of product $1$ can join only $z$ and $1/z$, with the magnitude of the negative contribution bounded by $h=\max(0,3z-z^2-1)<1$. In the absence of such edges take $h=0$. If $|A|=1$ and $h>0$, all pairwise products are at least $1$, forcing $z>1/r$. The unique entry in $A$ is then $x=1/z$. In this case

```math
h+G=3(x+z)-(x+z)^2-1<1 .
```

Let $P$ be the sum of all positive edge contributions in (2) and put $F_0=F-F_A$. Combining the estimates of Section 1 gives

```math
B\ge P-h-G-\rho m+2F_A+2F_0
> P-1-\rho m+2F_0 .\tag{3}
```

We first show $m>0$ and then that each entry is an integer multiple of $1/r$.

### 4. Excluding the absence of both $1$ and $r$

Suppose $m=0$. Equation (3) gives $P+2F_0<1$.

**The largest entry $y$ is below $2$.** If $y\ge2$, its positive-weight edges to entries above $1$ have product at least $3$, contributing at least $y+3/y-3\ge1/2$ per unit weight. If no positive-weight edge joins it to $z$, then $P\ge y/2\ge1$. Otherwise $zy$ is a positive integer. If $zy=1$, every other entry is at least $y$ and hence equal to $y$. The positive-weight contributions between $y$ and these entries total at least $(y-z)(2y-3)>1$.

This leaves $zy\ge2$. The weight from $y$ to entries other than $z$ is at least $y-z>1$. If all these positive-weight edges had product at least $4$, each unit of weight would contribute at least $1$, again a contradiction. Hence some entry is $p=3/y$. By $1\le zp<2$ and $2/y\le z<1$ we have $2\le y<3$ and

```math
\begin{aligned}
P+2F_0
&\ge (y-z)(y+3/y-3)+6z/y-2\\[0pt]
&\ge 1+\left(y-\frac2y-\frac32\right)^2+\frac2{y^2}-\frac14\ge1.
\end{aligned}
```

The second line substitutes $z=2/y$ because the coefficient of $z$ in the first line is $3-y+3/y$, which is positive. The final step is immediate for $y\le\sqrt8$. For $y>\sqrt8$ use $y-2/y>2$.

**If there is no $z$.** When $|A|\ge2$ we have $2F_A>G$. If $A$ is empty, every positive-weight edge has product at least $3$. Either case forces $B>0$. Thus $A$ has exactly one entry $x$ and $P\le G\le1/4$. Its positive-weight neighbors can only be $t=2/x>r$. Since $t>x$, such a neighbor must also be joined to an entry greater than $r$ with product $3$. If this entry differs from $t$, it cannot have a tight edge to $x$, so $P\ge(2\sqrt3-3)r>1/4$. If it equals $t$, at least two copies of $t=\sqrt3$ have total weight at least $2\sqrt3-x$ to entries other than $x$. Each edge counts at most twice, hence $P\ge(2\sqrt3-3)(2\sqrt3-x)/2>1/4$.

**If $z\le1/r$.** The other $n$ entries all exceed $r$, and $n\ge2$ since two entries that are each other's only positive-weight neighbors must be equal. The largest entry is below $2$, so the only possible positive-weight neighbor of $z$ is $1/z$. Among the other entries, positive-weight edges have product at least $3$. If $n\ge3$ these edges give

```math
P\ge(2\sqrt3-3)(3r-1/r)/2>3/r-3/2\ge h .
```

If $n=2$, these two entries must be equal. Otherwise the larger could assign weight only to the smaller, making balance impossible. A positive-weight edge must join them. Its product is $3$, so $P\ge(2\sqrt3-3)(2\sqrt3-1/\sqrt3)/2>3/r-3/2$. Both cases yield $B>0$.

**If $z>1/r$.** A positive-weight neighbor of $z$ is $x=1/z\in A$. Since $x>z$, we also need an entry $t=2/x>r$. If $|A|\ge2$, then $F_A\ge x^2-1$ and $F_0\ge zt-1=2/x^2-1$. Thus

```math
B\ge -h+F_A+2F_0\ge-h+x^2+4/x^2-3>0 .
```

If $|A|=1$, the inequality $t>x$ requires another positive-weight edge at the larger endpoint, whose other endpoint must be $3/t$. Its product with $z$ is $3/2$, contradicting $2F_0<1$. This proves $m>0$.

### 5. Rounding down the remaining entries in the presence of $r$

Let $`E=\sum_i\{rx_i\}`$. Then $F_0\ge mE$. If there is an edge of product $1$ and $z>1/r$, the combined contribution of $z$ and $1/z$ to $E$ is at least $2r-2$, contradicting $2E<\rho+1/m$ from (3).

If there is no edge of product $1$, then $h=0$. In the first step of (3) retain $2F_A-G\ge-1/4$ to obtain $E\le\rho/2+1/(8m)<r-1$. Thus $A$ is empty, since even one $x\in A$ contributes $rx-1>r-1$. Repeating the estimate now gives $E\le\rho/2$.

The remaining possibility is $z=1/r$ since $zr\ge1$. Now $A$ is empty and $h=3/r-3/2$. If some $y\ge2$ exists, its positive-weight edges to entries other than $z$ contribute at least $1/2$ per unit weight by Section 4. Hence $P\ge(2-1/r)/2>h$, and we still have $E\le\rho/2$. If all entries are below $2$, then $E\le(\rho+h)/2<1/2$. Except for $z$, each lies in $[r,2)$ and can be written as $(2+e_i)/r$ with $e_i\ge0$ and $\sum e_i\le E$. Their pairwise products lie between $2$ and $(2+E/2)^2/2<3$, and their products with $z$ all have floor 1. Replacing them all by $r$ preserves $\Phi$. By optimality every entry other than $z$ must already equal $r$.

It remains to treat $E\le\rho/2<1/8$. Write

```math
rx_i=j_i+e_i,\qquad j_i=\lfloor rx_i\rfloor\ge1,\qquad Q=\sum j_i,\qquad \sum e_i=E .
```

Here $j_i\ge1$ follows from the presence of $r$ and the fact that all pairwise products after merging are at least $1$. Round each entry down to $j_i/r$. In the new vector the fractional part of a product is $1/2$ if both numerators are odd and zero otherwise. Thus

```math
4\Phi((j_i/r)_i)=Q^2-\sum_i j_i^2-o(o-1).
```

Using $4H(p)=p(p-2)+(p\bmod2)$ and $o\equiv Q\pmod2$ gives the two expressions in (1), with $q$ replaced by $Q$. Put $W=\sum_{j_i\ge3} j_i$. Since $4H(j)\ge j$ for $j\ge3$, the objective is at most $H(Q)-W/4$.

We bound the decrease in $\Phi$ due to rounding down. For each pair $i,j$ let $b_{ij}$ be its loss. Set $a_i=j_i$ if $j_i\ge3$, and $a_i=0$ otherwise. Then

```math
2b_{ij}\le 1+j_i e_j+j_j e_i+e_i e_j
\le 1+2E+E^2/4+a_i e_j+a_j e_i .
```

The constant part is below $3/2$. If $b_{ij}\ge1$ then $a_i e_j+a_j e_i>2b_{ij}-3/2\ge b_{ij}/2$. Since $b_{ij}$ is a nonnegative integer, necessarily $b_{ij}\le2(a_i e_j+a_j e_i)$. Summing bounds the total loss by $2WE\le W/4$. Hence even the original objective $\Phi$ is at most $H(Q)$. If $E>0$, the standard vector with numerator sum $Q$ would still be feasible with smaller sum, a contradiction. Thus $E=0$.

Finally, $Q\le q$ and

```math
H(q-1)\le (rk-2)^2/4< k^2/2-3k/4\le M .
```

Hence $Q=q$. The only possible minimum sums after merging are the integer $k$ and $q/r$. The latter is strictly smaller and feasible exactly when $H(q)\ge M$.

### 6. Recovering all solutions before merging

**$T=k$.** If the loss after merging relative to $\binom k2$ is $e=\sum_i\binom{x_i}{2}\le d$, then at least $k-2e$ copies of $1$ remain. Suppose the last merge combined $a,b>0$ into an integer with $ab<1$. Both must be nonintegers. Reversing this merge reduces by 1 the combined contribution of the two parts paired with each remaining $1$. Thus the loss before merging is at least $e+k-2e-1\ge k-d-1>d$, contradicting $\Phi\ge M$.

**$T=q/r$.** Put $s=H(q)-M\ge0$. The sum of numerators other than $2$ is at most $4s+2$, even before completing the vector with copies of $2$. Indeed there are at most $o$ copies of numerator $1$ and $o\le4H(o)+2$, so

```math
\sum_{j_i\ne2}j_i\le o+\sum_{j_i\ge3}j_i
\le 2+4H(o)+4\sum_{j_i\ge3}H(j_i)\le4s+2 .
```

We also have

```math
s\le (rk-1)^2/4-M\le(3/4-r/2)k+1/4,\qquad q>rk-1.
```

For $k\ge6$ this gives $q>6s+4$. Among $2\le k\le5$ only $k=5,\ d=1$ belongs to this row, and $q=7,\ s=0$ satisfies the same inequality. Thus the counting procedure at the start can always complete the numerator sum to $q$. In every solution with integer numerators satisfying $T=q/r$ and $\Phi\ge M$, the multiplicity $m$ of numerator $2$ satisfies $2m\ge q-4s-2>2s+2$.

Reverse the merges one at a time. If one part of a split is nonintegral when multiplied by $r$, so is the other. Pairing the two parts with each remaining $r$ loses 1 in total per such entry. The total loss is at least $m-1>s$, contradicting $\Phi\ge M$. Thus each split leaves all numerators integral, so the estimate applies again. This recovers every solution before merging.

Conversely, one can check $T$ and $\Phi$ directly for each vector in the table. When (1) vanishes, all numerators are at most $2$ and the number of copies of $1$ must be one of $0,1,2$ with the parity of $q$. This gives precisely the one or two solutions stated.

[Number of exact optimizers](../02-counts-and-inverse-questions/counting-exact-optimizers.md) · [Uniform formula](minimum-sum-formula.md) · [Query M = 399](../../reader.html#score/399)
