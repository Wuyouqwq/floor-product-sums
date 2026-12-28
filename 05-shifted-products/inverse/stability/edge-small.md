# The second increment in row 43

In the notation of the [finite tight-edge proof](finite-tight.md),
the small-error conclusion holds also for $(k,j)=(43,2)$, i.e.
for actual score $B=905$, including a tie. We sharpen the charged
ordinary estimate at its upper endpoint.

## 1. An extra loss on edges of product four

**Lemma.** Under the hypotheses of (1) in the finite proof at
$R=3$, one has $`G_3+W<20`$.

Keep the notation of Section 2 of the
[ordinary tight-edge estimate](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md)
with the charges for $W$ in the finite proof. Only type II edges
whose charged coefficient exceeds $4.46$ need attention.
They have product four and no compatible partner.
Indeed the charged coefficient for product one is at most four,
and the other coefficients without compatible partners are at
most $3m-(m-1/m)\sqrt m$. On the 23 types with compatible
partners the original rational check gives an upper bound $4.312$.
To verify this, in its first code block replace
`assert bound(e,3,D)<F(9,2)` by
`assert bound(e,3,D)<F(4312,1000)`.

For such an exceptional edge $(a,b)$ with $a\le b$,
```math
4.46\lt \beta_e(3,0)\le12-15(a+b)/8 .
```
Hence $`a+b<4.022`$ and $`16/5<a^2<4`$, since at $a^2=16/5$
the sum is $`\sqrt{16/5}+\sqrt5>4.022`$.
For two disjoint exceptional edges the small-small product is in
$(16/5,4)$ and the large-large product in $(4,5)$. These two
products alone give an interaction coefficient at least
$16-3\cdot4=4$ in the ordinary proof. Only one was charged there.

Write $`Z_*`$ for the sum of $`w_e=\lambda_e/4`$ on exceptional
edges. The total $`w_e w_f`$ on ordered exceptional pairs sharing
a vertex is at most
```math
\sum_i\left(\sum_{e\ni i,\ e\ {\rm exceptional}}w_e\right)^2
\le\sum_{e=(a,b)\ {\rm exceptional}} w_e(a+b)/4
\lt 1.01 Z_*
```
when $`Z_*>0`$. Thus we can charge another
$`3(Z_*^2-1.01Z_*)_+`$, with no change to any diagonal or
compatibility correction. The old coefficient bound $4.5$
now gives
```math
\begin{aligned}
 G_3+W
 &\le 8.92Z-Z^2+12(1-Z/4)_+^2
   +0.08 Z_*-3(Z_*^2-1.01Z_*)_+\\
 &\le 4.46^2+0.08\cdot1.01\lt 20 .
\end{aligned}
```
Here the first three terms increase up to $Z=4$ on $`[0,4]`$,
and the last two attain their maximum at $`Z_*=1.01`$.

## 2. Two competing prices

Assume no qualifying index. In the finite proof we have
$p=62$, $X=62/\sqrt2$, $g=12$ and $l=10$. Its Section 2
gives $`43.80<t<X`$. The hypotheses of the lemma hold.
For indices $1,2,8$ this was shown in the finite proof.
For $3,4,5,6,7$ the upper bounds on $B_d$ when $`r_d>0`$ are
respectively $74,86,97,106,115$ by $`t<X`$ and the error cutoffs.
For $d=4$ even sums are allowed here. In each case
$`2(43.80\sqrt d-B_d)>3\sqrt d-d`$.

Put $z=Q_2/\sqrt2$, $\beta=1-1/z$ and $v=t-\beta W$.
The transfer inequality gives $T/z\ge v$. Also
$`\beta(2t-3)<1`$ and $`v>3/2`$, so
```math
3v-v^2+2B\le G_3+\beta W(2t-3)\lt 20 .
```
It follows that $`T/z\ge v>1.5+\sqrt{1792.25}>43.8349`$.
Yet 26 copies of $Q_2$ and ten reciprocals score 910, giving
$T/z\le X-14\beta$. Since $`X<43.8407`$, $`\beta<0.00042`$.

Finally 18 copies of $Q_5$ and eight reciprocals score 909.
Put $Y=98/\sqrt5$. Using $Q_5/(z\sqrt5)\le1+0.6\beta$,
$c/(1-c)=2z(z+1)\beta$ and $`Q_5<2.28`$ gives
```math
T/z\le Y+\beta\left(0.6Y-\frac{64(z+1)}{5Q_5}\right)
\lt 43.8270+15.2\cdot0.00042\lt 43.8349 .
```
This contradiction proves the claim.
