# All minimum prices from row 68 at shifts at least one thirty-third

Put $a_j=(j-c)/(1-c)$ for $j\ge1$, $a=a_2$, $q=\sqrt a$,
$f(v)=\lfloor(1-c)v+c\rfloor$, $C(k)=\binom k2$ and
$c_2=(33-5\sqrt{41})/32$. Use normalized coordinates and ignore
permutation and zeros.

**Theorem.** For $`1/33\le c<1`$, $k\ge68$ and
$`C(k)<M\le C(k+1)`$, form the following lists of cost at most $k+1$.

| List | Score |
|---|---:|
| $k+1$ ones | $C(k+1)$ |
| $J_k$, two copies of $q$ and $k-2$ ones | $C(k)+1$ |
| Two copies of $q$, one $a_3/q$ and $k-4$ ones, if $c\le c_2$ | $C(k)+2$ |
| $r$ copies of $q$ and $l$ copies of $1/q$, for any nonnegative integers $r,l$ | $r(r+l-1)$ |

Discard lists scoring below $M$. Keep **every** remaining list at
the smallest sum. These are exactly all minimizers for score at least
$M$, including ties at the integer endpoint. The second stable jump
is essential in this statement because $`1/33<c_2`$. At $c=c_2$
its cost is exactly $k+1$, just as the cost of $J_k$ is $k+1$
at $c=1/5$. For a forward query at sum $k+u$, $`0\le u<1`$, take
the maximum of $C(k)$ and the affordable displayed scores.

The proof extends the [row 32 argument](thirteen-upper.md).
The main extra steps are a split of a high entry near two, a second
estimate for blocks of product at least $a_3$, and two consecutive
bounds on the total mass of oversized labels. All decimal bounds
are rational.

## 1. Reduction, including the endpoints

Take any minimizer. Its cost is at most $k+1$ and exceeds $k$ by
[sampling](../finite-method.md). Remove $n$ ones and set $m=k-n$.
Unless the list is $k+1$ ones, the remaining mass $Z$ satisfies
$`m<Z\le m+1`$. Write $B$ for its score, $A$ for its score against one
and $S$ for the mass below one. Since $`f(y)<y`$ on positive nonunits,
$A\le m$. The actual gain is $g=B-C(m)-n(m-A)\ge1$.

If $A=m$ and $`Z<m+1`$, the [two stable jumps](../stable-formula.md)
and their equality cases give exactly the indicated stable candidates.
For clarity, minimality here is for the target $M$. The least stable
cost for that target is an available comparison even if this list
earns more than $M$.

For a nonunit list at cost $k+1$, the
[integer endpoint lemma](../plusone/integer-endpoints.md) permits an
arbitrarily small decrease of the shift and cost preserving all scores.
The comparisons with one and the scores against one can be preserved
as well, by the same rescaling after lowering the shift. This excludes
$`c>1/5`$ by the [uniform theorem](sharp-uniform-bound.md), which also
excludes lower costs for these shifts.

When $A=m$ at the endpoint, apply the open tail bounds at these
nearby shifts. Gain one for the target requires $c=1/5$, since
$J_k$ is cheaper below it. The equality argument for the stable
case of [moderate ties](moderate-ties.md), §1, applies verbatim
at this shift for every $k\ge12$. It gives just $J_k$. For a higher
target the nearby gains are at most two. Thus the target gain and
actual gain are two and $c=c_2$, since below it the second jump costs
less. At the nearby shifts the [reduced tail](../maxgain/two-point-bound.md)
has labels $112$ or $2222$. The latter is impossible since
$`4\sqrt{a_5}-8>1`$ there. Pass to a subsequence with the same surviving
indices. The $112$ triple has products at least $`a,a_3,a_3`$ and
hence costs at least $2q+a_3/q$ at the limit, with equality only
for $(q,q,a_3/q)$. Indeed the smaller entry $x$ in the first pair
requires the other two to be at least $\max(x,a/x)$ and $a_3/x$,
and the sum is minimized at $x=q$. This uses the entire excess one,
so every discarded positive entry is a unit.

It remains to treat $`A<m`$ and $c\le1/5$. The strict upper bound on
$2B$ at the end of the [uniform proof](sharp-uniform-bound.md)
also holds at $Z=m+1$. Thus we need only consider
```math
ck\lt 6-2\sqrt2,\qquad 68\le k\le104,\qquad
65/32\le a\lt 2.05,\qquad q\lt 1.432 .
```
Here $m\le3$ is impossible since $2B\le16$ but $B\ge C(m)+n+1$.

Use the notation
```math
\tau=1/33,\quad \beta=1/65,\quad s=\sqrt{65/32},\quad p=2/s,
\quad K=k+1,\quad w=p/2+\beta Z,\quad
U=Z^2-2B-\beta Z^2-pZ+w^2 .
```
As in the row 32 argument,
```math
U+2n(m-A-1)+2g+(m+1-Z)(m+Z-4)
= H_0(Z):=(5-p)Z-4-2k-\beta Z^2+w^2 .                    \tag{1}
```
We have $`w<2.318`$ and $`H_0'(Z)>0.43`$ on $`[0,K]`$.

## 2. Block estimates

Use the tight-edge weights and blocks of
[Sections 1–2 of the row 32 proof](thirteen-upper.md).
They apply to any minimizer since it minimizes the cost of its own
positive demands. Thus $G=Z-2S=H+T$ is the strong mass.
$T=X+I+V$ comes from genuine tight pairs of product $a$,
with $X$ from equal pairs, $V$ from unequal pairs $`x<y`$ with
$y^2\ge a_4$, and $I$ from the other unequal pairs.
Put $P=X+I$. Split $`H=H_3+H_4`$ into pairs of product $a_3$ and
all remaining strong blocks. The latter include doubled endpoints
from removed ones, whose product is at least $a^2\ge a_4$.

We will use the following bounds, with $`\sigma=0.404[P<s]`$,
$z_+=\max(z,0)$ and $b=S-w$.
```math
\begin{aligned}
 U\ge{}& b^2-\sigma S+0.46VS+0.055V+0.13(VP+IX)\\
       &\quad +0.06I(I-6.1)_+ + F,                            \tag{2}\\
 F={}&\min\big((0.31+0.00399G+0.001H)H,\
                (0.586-0.00016G+0.00174H)H\big)+0.25H_4 .
\end{aligned}
```
A second valid choice is
```math
F=\min(0.066+0.00764G,\ 0.586-0.00016G)\,H+0.49H_4 .        \tag{3}
```
In either bound add $0.17X$ per unit of $H_3$ from pairs with
neither endpoint equal to $q$.

Here are details verifying the estimates. The ordered loss identity
uses relative loss $1-f(v)/v$, corrected to $\tau(1-1/y^2)$ on high
diagonals with extra charge $\phi(y)=(1-\tau)y+\tau/y$ per unit of
high mass. The baseline $\beta G^2+pG+2\beta GS+pS+S^2$ contributes
$b^2$ to $U$. The strong-mixed estimate and diagonal compensation
using $P$ apply as in the uniform proof, with $`p-1<0.404`$ when
$`P<s`$. In $V$, $`x\le a/\sqrt{a_4}<1.007`$, $`y>2`$ and $`y/x>2`$.
For any low $v$ either $`xv<1`$ or $`2<yv<a`$. The two losses sum to
more than $1/2$, leaving $0.46VS$ beyond $2\beta VS$.

Two different shapes in $T$ have mean loss at least
$`(1-1/s+2\beta)/4>\beta+0.065`$. For disjoint pairs of the same
shape in $I$, put $v=y^2$ and $j=f(v)=2$ or $3$.
The two square losses sum to $`2-v/a^2-j/v>0.274`$ by concavity
on $`[a,a_3]`$ and $`[a_3,a_4]`$, checking the endpoints. Here
$a_3/a^2$ and $a_4/a^2$ decrease with $a$. This gives surplus
above $0.06$ in the average. Overlaps have mass at most
$2(x+y)\le6.1$ per first block. Their shortfall is covered by
the same diagonal calculation as in the row 32 proof, since
$`\tau(x+y)(x+y+2q)/(2a^2)<0.07<(1-\tau+\tau/a)/2`$.
For $V$ use actual square losses first. Their sum is at least
$1-4/a^2$ since $(1-v/a^2)(1-4/v)\ge0$ for $`v\in[a_4,a^2]`$.
Thus the mean falls short by at most $\beta^2/2$. Correcting the
diagonals as there leaves at least
$`1/2+2/a-p-105\beta^2/2>0.055`$ per unit of $V$.

On $H$ use the linear relative loss $\tau(1-1/v)$. The mean
reciprocal $z$ of a block is at most $65/98$, compared with
$97/130$ on $T$. Round $z$ up to $4/7$ if smaller. The mean
diagonal charge is at least three times the rounded value, plus
$0.25$ on $H_4$. Indeed for product $d$ it is
$((1-\tau)d+\tau)z$ before rounding, and on $H_4$ it is also
at least $`4/\sqrt{a_4(\tau)}>1.97`$, where $a_j(\tau)=(j-\tau)/(1-\tau)$.
For the mass-weighted average $z'$ after rounding, the surplus
per unit, apart from the extra $0.25$, is at least
```math
3z'-p+\tau\big[(32/65-z'^2)H+2(32/65-(97/130)z')T\big].
```
The endpoint bounds of this concave expression give (2). Rounding
up only to $0.49$ instead leaves at least $0.49$ extra on $H_4$
and gives (3). For a genuine pair in $H_3$ without a $q$, cross
it with $X$. If its smaller endpoint is below $q$, one cross product
is in $(q,a)$. Otherwise the larger cross product is in
$`[\sqrt{aa_3},a_3)`$. In both cases the excess over the linear
loss exceeds $0.17$, by $(1-\tau)(1-1/s)$ in the first case and
$(1-\tau)(1-(65/32)/\sqrt{(65/32)(49/16)})$ in the second.
Counting both orders gives the claimed addition.

## 3. Removing ones

By (2), $`U\ge b^2-0.404S>-0.98`$. At $Z=48$ the right side
of (1) is below $-0.7$ even at $k=68$, so $`Z>48`$. If $g=1$,
comparison with $J_k$ gives $`m+1-Z\ge3-2q>0.136`$, so the final
product on the left of (1) exceeds two. Hence
```math
U+2n(m-A-1)\le H_0(Z)-4\le H_0(K)-4\lt 34.036.               \tag{4}
```
Indeed $`H_0(K)-4=(3-p)K-\beta K^2-6+w_K^2`$ decreases for $K\ge69$,
where $w_K=p/2+\beta K$. In particular $`S<8.45`$.

Suppose $n\ge1$. In estimating $Z-A$, lows contribute $S$.
On $T$ the contribution per unit is at least $1-97/130$, and
on $X$ it is at least $1-1/s$. On $H_3$ it exceeds $0.15$.
To see the last bound, both endpoints score at most two against
one, and at most one scores two. If both score one use the mean
reciprocal. Otherwise, with $`a\le y<a_3`$ the larger endpoint,
the mean score per mass is $`(2/y+y/a_3)/2<0.85`$ by convexity
and the endpoint values. All other contributions are nonnegative.
Since $m-A-1\ge Z-A-2$ and $m-A-1\ge0$, (2) gives
```math
U+2n(m-A-1)\ge0.556G+1.596S-4.3\ge0.556Z-4.3 .
```
Indeed $H$ gets at least $0.31+0.25$ per unit, $V$ and $X$ at
least $0.556$. For $I$, $0.507I+0.06I(I-6.1)_+\ge0.556I-0.3$.
This contradicts (4) for $Z\ge69$. For $Z\le68$ compare at $68$
with $k=68$, where $`H_0(68)-4<32.5`$, using $`H_0'(Z)>1.5`$ up
to 68. In the intervening interval $k\ge69$ and $`H_0(Z)-4<32.04`$.
Thus $n=0$, $`Z>k\ge68`$, $`G>51.1`$.

## 4. The extreme blocks have mass below six

By (2), $F\ge(0.5138+0.001H)H\ge0.55H-0.33$.
If $V\ge6$, substitution of $H=Z-2S-P-V$ gives
```math
U\ge0.55 Z-0.495V-0.33+(0.13V-0.55)P
            +(S-w)^2+(0.46V-1.504)S .                     \tag{5}
```
Here $`w>1.747`$. The last two terms are at least
$`1.256\cdot1.747-1.256^2/4>1.79`$, so $`V>9.7`$ by (4).
Using $`0.46V-1.504>2.958`$ gives a lower bound $2.97$ for those
terms and forces $`V>12`$. Expanding the square and using
$S^2\ge2S-1$ now gives
```math
(0.13V-0.55)P+(0.46V-4.14)S \lt  0.495 V-5.08 .
```
Both coefficients are positive. Comparing the right side with
four times the first and twice the second gives $`P+2S<4`$.

We exclude this possibility by the splitting argument of
[the near-unit cut](thirteen-cuts.md), adapted as follows.
Let $h,Q$ be the count and mass of highs, $\alpha=32/33$,
$\psi(x)=(32x-65/x)/33$, and set
```math
\begin{aligned}
 D'&=\sum_{x\gt 1}x\psi(x)+S,\\
 L'&=\sum_{\text{high pairs}}\big(\alpha(xy-1)+1-f(xy)\big)
            +\sum_{\text{high-low pairs}}(xv-f(xv)).
\end{aligned}
```
All losses in $L'$ are nonnegative. Expansion gives
```math
L'+D'/2=\tfrac{\alpha}{2}Q^2+h^2/66-h+S/2+QS-C(k)-g
\le20.30 .                                                 \tag{6}
```
For the bound, $`Z^2/(h+1)\le Q^2/h+S^2\le Z^2-2B<3Z`$, hence
$`h>21`$. The reciprocal bounds on strong blocks give
$h\le(97/130)G+S\le97K/130$. The convex term $h^2/66-h$ is
therefore at most its value at $97K/130$ (the farther endpoint
from 33). Replace $Q$ by $K-S$ and $g$ by two. If $g=1$ this
is still an upper bound, since $`K-Z>0.136`$ and $`Q>59`$.
Maximize in $S$ at $(2K+33)/68$. The resulting quadratic in $K$
is concave and decreasing from $K=69$, where it is below $20.30$.

The strong pairs contributing to $H$ have
$\psi(x)+\psi(y)\ge2/\sqrt{49/16}=8/7$, whereas those in $T$
have nonnegative sum. Mixed pairs pay $\psi(x)+1\ge0$.
Thus $D'/2\ge2H/7$.

Choose the large endpoint $y$ of a $V$ pair, so $`2<y<a`$.
There are at least
```math
d=\min(22,\lceil V/2.014\rceil)
```
distinct small endpoints $`x<1.007`$ of $V$ blocks, by their
mass $V/2$. Every such $x$ is below $y/2$, since
$`2a<a_4`$. Replace $y$ by two copies of $y/2-\epsilon$ for a
sufficiently small positive $\epsilon$. This saves mass and earns
one internal point. For each neighbor $z$, let
$i=f((y/2-\epsilon)z)$. Since $`c>0`$, the old score is at most
$2i+1$ for small $\epsilon$. Thus at least two distinct neighbors
satisfy $f(yz)=2i+1$, or minimality fails.

If $i=0$ at one of these conflicts, then $`z<1`$, each of the $d$
chosen pairs $xz$ scores zero, and each costs at least
$`1/a>31/65`$ in $L'$. If $i\ge1$, then
```math
z\ge a_{2i+1}/a\ge(66i+32)/65,\qquad f(xz)\le i .
```
Thus $z$ is high and outside the chosen set. Each pair costs at
least $\alpha(z-1)+1-i\ge(33-i)/65$. For $i\ge3$ the shortfall
from $31/65$ is paid out of $D'/2$ in addition to $2H/7$.
Indeed $`z>i+1/2`$ for $i\ge3$ and
```math
\psi(z)-1-8/7\ \ge\ 44(i-2)/65
```
by checking $z=3.5$ and using $`\psi'(z)>32/33`$.
Reserve this amount per unit of the incident mass at $z$ in $D'$.
The balance at that endpoint is still at least $1+8/7$, and
every partner contributes at least $-1$. This also works when
both endpoints need the reserve. Since $d\le22$ and $`z>1`$ this
suffices for all selected pairs. All pair charges are distinct.

Consequently (6) has left side at least $2H/7+62d/65$.
For $d=22$ this exceeds $20.30$ already. Otherwise use
$`H>64-V`$ and $d\ge V/2.014$ to get
```math
2H/7+62d/65\gt 2(64-V)/7+62V/(65\cdot2.014)\gt 20.30
```
for $`V>12`$. This proves $`V<6`$.

## 5. At least twenty exact copies of $q$

Write $W=V+I$, so $G=H+X+W$. Since $`V<6`$, the interaction
terms in (2) are at least
```math
0.13XW+0.06 W(W-6.1)_+ .
```
This follows by expanding the cross term $2IV$, using that
$V(V-6.1)\le0$.

We first prove $`X>7.6`$. Put $J=\min(66,64.5-2b)$, so $`0<J\le G`$
since $`Z-2w>64.5`$. For the two branches of $F$ in (2), ignore
$0.25H_4$ and decrease $G$ to $J$, keeping $X+W$ fixed, with
$H$ replaced by $(J-X-W)_+$. Both branches are increasing in $G$
where $H$ is positive. At $J\le66$ the first branch is smaller.
Its derivative in $H$ with $J$ fixed is at most
$`0.31+0.00599\cdot66<0.706`$. Consequently
```math
b^2+F\ge b^2+0.31J+0.00499J^2-0.706(X+W)
         \ge39.84-0.706(X+W).
```
For the last bound use $J=66$ or substitute $64.5-2b$, dropping
the extra positive quadratic term and completing the square.
If $`\sigma>0`$ and $`V<0.88`$, then $`X+W<2.31`$ and
$`U\ge39.84-0.706\cdot2.31-0.404\cdot8.45>34.036`$.
Otherwise $0.46VS\ge\sigma S$. Minimizing in $W$ gives
```math
U\ge39.84-0.706X-(1.072-0.13X)_+^2/0.24 .
```
This concave lower bound exceeds $34.036$ at zero and at $7.6$.
Thus $`X>7.6`$.

Let $N$ count all exact copies of $q$, and $Y$ be the mass of
$H_3$ blocks with an endpoint $q$. Then $X+Y/2\le Nq$.
Apply (3). The addition $0.17X$ on $H_3$ outside $Y$ pays at
least $0.49$ per unit. The coefficient of $H$ in (3) before
the addition is at least $0.45$ since $`G>51.1`$, and at least
$0.49$ when $b\le3$, since then $`G>58.5`$.
Using $`0.13XW>0.98W`$ for $`W>0`$ yields
```math
U\ge b^2+\lambda G-0.98Nq,\qquad
\lambda=\begin{cases}0.98&b\le3,\\0.94&b\gt 3.\end{cases}
```
Indeed the $H$ terms supply $\lambda H-0.49Y$ and
$-0.49Y\ge0.98X-0.98Nq$. If $N\le19$, then
$`b^2+\lambda(64.5-2b)-0.98\cdot19\cdot1.432>34.036`$
in both cases, a contradiction.

## 6. Reducing the error below $0.39$

Separate all $N$ copies of $q$. For each remaining value $y_i$ put
```math
b_i=f(qy_i),\quad
z_i=\begin{cases}2y_i/q&y_i\gt 1,\\qy_i&y_i\lt 1,\end{cases}
\qquad e_i=z_i-b_i,\qquad E=\sum e_i .
```
Errors are nonnegative. On $`1<y_i<q`$ the label is one and
$`e_i>2/1.432-1>0.396`$. Let $r$ count these intermediate entries.
Above $q$, $b_i\ge2$ and $`e_i\ge(b_i-2)/65`$.

In the ordered loss identity, charge $\beta$ on all high pairs
except possibly two intermediate entries, and use the full high
diagonals. The excess on each separated-to-remaining interaction
is at least $e_i$, as in §5 of the row 32 proof. Explicitly,
$`(1-\beta)qy_i-b_i\ge e_i`$ for highs and $`qy_i-b_i=e_i`$ for lows.
Each high diagonal has excess
$`(1-\beta)y_i^2-py_i\ge z_i(z_i-2)/2`$ for $`y_i>q`$,
and at least $-0.42$ for intermediates. Thus
```math
U\ge(S-w)^2+2NE+D_L-0.42r-0.032r^2,\qquad
D_L=\sum_{b_i\ge3} z_i(z_i-2)/2 .                           \tag{7}
```
The possible shortfall on intermediate pairs uses
$`\beta q^2<0.032`$. Since $`r<105-20s<77`$, $E\ge0.396r$
and $N\ge20$, (7) excludes $r\ge3$. Hence $`E<0.876`$.

Any remaining label two is a high strictly above $q$.
All its tight neighbors have label at least three. In fact a tight
unit product requires a low of label zero with error $2/(2+e_i)$,
giving combined error at least one. A tight product at least $a$
against label at most one gives $`z_i z_j\ge4`$, again requiring
combined error at least one. Against another label two the product
must be at least $a_3$, giving $`z_i z_j\ge6`$ and error at least
$`2\sqrt6-4>0.876`$. These arguments include the separated copies.

Let $L$ be the mass of labels at least three. The incident-weight
equations now bound the remaining label-two mass by $L$.
Therefore
```math
D_L\ge L/q\ge (Z-S-rq-Nq)/(2q).
```
If $E\ge0.64$, substitute in (7) and minimize over $S$. This gives
```math
U\ge \frac{68-2.318}{2\cdot1.432}-0.032
      +(1.28-0.5)20-1-0.97\gt 34.036 ,
```
using $`1/(16q^2)<0.032`$. Thus $`E<0.64`$ and $r\le1$.
Now a label two cannot touch a three tightly either. Such a product
would exceed $a_3$ since $f(qy_j)=3$ and the two is above $q$.
Tightness would then require at least $a_4$. Thus $`z_i z_j\ge8`$, requiring error
at least $`2\sqrt8-5>0.64`$.
The remaining label-two mass is therefore at most the mass of
labels at least four. On these $`z_i(z_i-2)/2\ge2y_i/q`$,
so $D_L\ge(Z-S-rq-Nq)/q$.
If $E\ge0.39$ then $`2NE+D_L\ge0.78(N+D_L)`$.
Another minimization over $S$ gives
```math
U\ge0.78(68-2.318)/1.432-0.075-0.78-0.452\gt 34.036,
```
where $`(0.78/(2q))^2<0.075`$. This proves $`E<0.39`$, in particular
$r=0$.

## 7. Strict savings except at reciprocal lists

Use the replacement in [§5 of the row 32 proof](thirteen-upper.md).
A label $b_i=2h+\epsilon$, $`\epsilon\in\{0,1\}`$, becomes $h$
copies of $q$ and $\epsilon$ copies of $1/q$. Its cost falls
strictly for $b_i\ge3$ since $`ha+\epsilon<a_{b_i}`$.
It also falls strictly for any other remaining value except $1/q$.
The separated interactions are unchanged. Between two replaced
groups a positive integer loss $L_{ij}$ satisfies
```math
2L_{ij}-[b_i b_j\text{ odd}]\le b_i e_j+b_j e_i+e_i e_j ,
```
since $`2f(y_i y_j)\le z_i z_j`$ for a high-high or high-low pair
and two lows score zero. Two small labels (at most two) never lose.

We check the two changes needed because the minimum error on a
three is now $1/65$. If a three loses to a small label, the latter
is a one and the loss is one. This one is low, so
$`(3+e_i)(1+e_j)\ge2a\ge65/16`$. The combined error is at least
```math
\min_{x\ge1/65}\big(x+(65/16)/(3+x)-1\big)\gt 0.362 .
```
Thus no label at least four occurs, since it costs at least $2/65$
in error. Each losing small partner needs error at least
$`(65/16)/3.39-1>0.198`$, so there is only one. No pair of threes
can lose since their error sum would have to reach
$`2\sqrt{10}-6>0.324`$. One new internal point per three suffices.

Otherwise write $t$ for the count of threes, $R$ for the sum of
labels at least four, and $`E_s,E_l`$ for the error sums on small
and large labels. The same summation as in the row 32 proof gives
loss at most $R(E_s+1/16)$ against small labels and
$`R E_l+(3t-3)E_l+E_l^2/2`$ on pairs of large labels.
For $t\le6$ the last two terms sum to at most $t$. For $t\ge7$
a pair of threes has error sum below $`0.39-5/65<0.324`$.
Omitting their zero losses from the latter summation saves at least
$`3t(t-1)/65>0.17t`$, more than the possible excess over $t$.
Hence the total loss is at most $R(E+1/16)+t\le R/2+t$,
covered by the internal scores $h(h-1)+h\epsilon$.

The replacement preserves at least the target score. Sum minimality
therefore forces every remaining positive entry to be $1/q$.
Together with the initial stable cases, this proves the theorem.
