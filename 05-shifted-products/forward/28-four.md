# XXVIII C. Eleven fourth-root graphs with three or more odd labels

Use [Part XXVI C](26-four.md), §§1 and 4. Write
```math
z=\sqrt{a_4},\quad s=a_3/z,\quad q=a_2/z,\quad
w=\sqrt{a_7},\quad v=a_4/w .
```
Take a maximizing graph, minimize mass for that graph, and remove
all $m$ exact main entries $z$. Assume $o\ge3$ odd labels remain.
The following table is exhaustive for pure limiting support at 2.
It also applies under the finite hypotheses of Part XXVI C, §2.
In a label word powers denote repetition. Put $S$ equal to its
digit sum and require $m=(2k+1-S)/4$ to be a nonnegative integer.
The total price is $mz$ plus the sum of the listed tail coordinates.

| Gain $j$ | Word | Tail coordinates | $k$ | Limiting price minus $k+3\lambda/8$ |
|---:|---|---|---|---:|
| 0 | $1^3$ | $`(1/z)^{[3]}`$ | odd | $1/2$ |
| 0 | $3^3$ | $`s^{[3]}`$ | even | $1/2$ |
| 0 | $`1\,3^6`$ | $`1/s,\ s^{[6]}`$ | odd | $2/3$ |
| 1 | $`1\,3^a`$, $a=2,4$ | $`1/s,\ s^{[a]}`$ | odd, even | $2/3$ |
| 1 | $`1^2\,3^7`$ | $`(1/s)^{[2]},\ s^{[7]}`$ | odd | $5/6$ |
| 1 | $`3^3\,5^2`$ | $`v^{[3]},\ w^{[2]}`$ | odd | $26/\sqrt7-9$ |
| 2 | $`2\,3^a`$, $a=3,5$ | $`a_2/s,\ s^{[a]}`$ | odd, even | $5/6$ |
| 2 | $`1^2\,3^a`$, $a=3,5$ | $`(1/s)^{[2]},\ s^{[a]}`$ | odd, even | $5/6$ |

The first two graphs use two distinct coordinates each, and the
other nine use three each, including the main value. The main clique
has demand 4 and each digit gives the demand to this clique. Among
tail vertices the demands for $11,13,23,33,35,55$ are respectively
$0,1,2,2,4,7$ whenever present. These data distinguish all the
graphs, as the clique has all but boundedly many vertices.

For a given budget retain the rows whose price is affordable and
whose gain is the actual optimum minus $C(k)$. For limit pairs
$(\lambda,u_0)$ use the upper bound in Part XXVI C, §1 at gain $j$
and the lower bound $u_0\ge \ell+3\lambda/8$, where $\ell$ is
the last column above. These conditions are sharp. In particular
$`1\,3^6`$ and $`1^2\,3^7`$ are confined to the next fourth-root
price boundary. Each costs exactly $\delta/z$ **less** than that
next price. The intercept of $`3^3\,5^2`$ is
$`0.8270762982\ldots<5/6`$.

## 1. A finite certificate for the possible label words

Write $`t_i=zy_i=b_i+e_i`$ off the main clique. The sum of the
errors is less than $e=.334,.667,.829$ respectively at gains
$0,1,2$. Indeed the two smaller cutoffs follow by comparing the
cost with the explicit next offer as in Part XXVI C, §2.
That price comparison uses only $4m+S=2k+1$, regardless of $o$.
Throughout this calculation the unshifted comparison
$`Q_{ih}=\lfloor t_i t_h/4\rfloor`$ dominates the actual demands.
Its gain over $H_4(S)$ is at least $j$ and at most two.

Run [the certificate](fourlist.py) with Python 3 and assertions enabled.

~~~text
python -B fourlist.py
~~~

The certificate uses no floating-point estimates.

| $j$ | Label multisets tested | Error boxes visited | Words left |
|---:|---:|---:|---:|
| 0 | 343 | 420 | 9 |
| 1 | 1652 | 7486 | 14 |
| 2 | 2375 | 23651 | 4 |

**Labels.** Start from $N\le17$, $o\le13$ odd, $B=\max b_i\le11$
and the sum of the two largest labels at most 18 by Part XXVI C,
§4. In its even-label deletion argument at most $2-j$ deletions
are possible. Thus for $r=N-o$ and $n=(r-2+j)_+$, inequality (B)
there gives
```math
2n\le e(B+e),\qquad E_o\le f=e-\frac{2n(1-e)}{B+e-2n}.
```
Here $E_o$ sums errors on odd labels. As the tail actually scores
$H_4(S)+j$, the last weight test of that section strengthens to
```math
\sum_i W(b_i)\ge o(o-1)+3+8j-e^2-f^2,\qquad
W(b)=b(4+2e+2f\,\mathbf1_{\{b\ {\rm odd}\}}-b).
```
The function $\mathrm{candidates}$ fixes one occurrence of $B$,
then enumerates the other odd and even labels as sorted multisets.
It uses $W(3)$ and $W(2)$ as the respective parity maxima for early
rejection.

**Boxes.** The function $\mathrm{check}$ orders the errors within
each label class and uses integer intervals
$`l_i\le D e_i<u_i`$ with $D=1000$. Write $R=De-\sum l_i$.
For indices $i,\ldots,h$ of one label the coordinate $D e_i$ is
strictly less than $`(R+\sum_{\nu=i}^h l_\nu)/(h-i+1)`$.
Round this upper endpoint up to an integer.

Suppose the scaled entries $`Dt_i,Dt_h`$ now lie in $`[x,X),[y,Y)`$.
Their sum is strictly below $s_0=\min(X+Y,x+y+R)$.
Maximizing the product on the closed region gives a strict bound
```math
4D^2 t_i t_h \lt  A(2s_0-A),\qquad
A=\max\{2x,2(s_0-Y),\min(s_0,2X,2(s_0-y))\}.
```
Indeed at total $s_0$ the first coordinate is as close to half the
total as the intervals allow. Strictness follows from the open
upper endpoints and the strict sum bound. This gives
$`Q_{ih}\le\lfloor(A(2s_0-A)-1)/(16D^2)\rfloor`$.
Write $D_i$ for the sum of these integer upper bounds at $i$.
The following are necessary.

* $`\sum_i D_i\ge2(H_4(S)+j)`$.
* For $b_i=0,4$, $`4D_i>b_i(S-b_i)`$. A zero must have a scoring
  neighbor. A nonprincipal 4 lies above $z$, so a tight positive
  edge must go to a tail vertex $h$ with demand at least $b_h+1$.
  Every other comparison score at this 4 is at least $b_h$.
* For even $b_i$, $`8D_i\ge2b_i S-b_i^2-4b_i-8(2-j)`$.
  This is the deletion identity (1) in Part XXVI C, since after
  deletion the unshifted gain still cannot exceed two.

Bisect a nonsingleton integer range at an undetermined pair,
propagating the new bound along the ordered label class. Any
unresolved terminal box is retained. The search stops at the
first retained box for a word. Thus it only excludes words, and
the next argument handles every possible graph on the survivors.

## 2. Testing all demands on the surviving words

For $j=0,1$ compare with the known gain $j+1$ price $U_{4,j+1}$.
Every maximizing graph must cost **strictly less**. Let
```math
R_b=H_4(S)+j-\sum_{i\lt h}\lfloor b_i b_h/4\rfloor .
```
On the surviving words the base edge scores
$`\lfloor b_i b_h/4\rfloor`$ are all attained or exceeded by the
label lower bounds $`a_{b_i}/z`$. Indeed the only positive integral
product in this base after division by 4 occurs at $22$, and
$`a_2^2>a_4`$. All other comparisons are strict at zero shift.
Thus $R_b$ counts needed increases. Directly using
$`t_i t_h\le b_i b_h+\max(b_i,b_h)e+e^2/4`$, the only possible
increases on these words are a single point on edges of the
following types.

| $j$ | Possible types |
|---:|---|
| 0 | $13,35$ |
| 1 | $13,23,35,55,15$ |
| 2 | $13,23$ |

For the $j=1$ words $`1\,3^a5`$, $a=3,5$, the final type $15$
cannot help. It would require $`t_1t_5\ge8`$ between these two
labels and thus error on the 1 greater than $.5$ since
$`1.5(5+.667-.5)<8`$. This leaves less than $.167$ for any $35$
pair, insufficient for $`t_3t_5\ge16`$. At most $`a+1<2a`$ increases
would remain.

Below $Q$ denotes a lower bound for the tail cost. Write
$D=(mz+Q-U_{4,j+1})/\delta$. In each row with several exponents
the entries in the other columns follow their listed order.

### Gain zero

The words $111$ and $333$ need no increases and have the stated
coordinates. All other surviving words are as follows.

| Word | $R_b$ | $Q$ | $D$ |
|---|---:|---|---|
| $113$ | 1 | $s+1/s+1/z$ | 0 |
| $`1\,3^a`$, $a=2,4,6$ | $1,3,6$ | $as+1/s$ | $0,0,-1/z$ |
| $`12\,3^2`$ | 2 | $2s+q+1/s$ | 0 |
| $3^a5$, $a=2,4$ | $2,4$ | $as+a_4/s$ | $1/s,1/s$ |

For a needed $13$ edge the high coordinate $x\ge s$ and its
partner cost at least $x+1/x\ge s+1/s$. For $3^a5$ all $35$
edges must increase, so the smallest 3-coordinate $x$ gives
$`ax+a_4/x\ge as+a_4/s`$ as $a\ge2$ and $`2s^2>a_4`$.
Only $`1\,3^6`$ survives this price comparison, with all six
$13$ demands required.

### Gain one

The words $`1\,3^a`$, $a=2,4$, require all $a$ possible $13$
increases and give the explicit gain-one formula. The other
survivors give the following comparisons.

| Word | $R_b$ | $Q$ | $D$ |
|---|---:|---|---|
| $`1^2\,3^a`$, $a=1,3,5,7$ | $2,5,9,14$ | $as+2/s$ | $1/z,0,0,-1/z$ |
| $`2\,3^a`$, $a=3,5,7$ | $2,4,7$ | $as+a_2/s$ | $1/s,1/s,1/s-1/z$ |
| $`2^2\,3^3`$ | 3 | $3s+q+a_2/s$ | $1/s$ |
| $`1\,3^a5`$, $a=3,5$ | $6,10$ | $as+(1+a_4)/s$ | $1/s,1/s$ |
| $`3^5\,5^2`$ | 11 | $5s+2a_4/s$ | $2/s$ |
| $`3^3\,5^2`$ | 7 | $3v+2w$ | negative |

In the first row each 1 needs a $13$ increase. Select one per 1.
For different high partners use $x+1/x$, and for a common one
use $x+2/x$, both increasing for $x\ge s$. A required $23$ edge
costs at least $s+a_2/s$ because $`s^2>a_2`$. This suffices for
the next two rows. In the fourth row every $13$ and $35$ edge
must increase. At the least 3-coordinate $x$ the lower bound is
$ax+(1+a_4)/x$, increasing on $x\ge s$.

In the last two rows all $35$ edges must score 4 and the $55$
edge must score 7. If $x\ge s$ is the smallest 3-coordinate,
the lower bound is
```math
ax+2\max(w,a_4/x).
```
For $a=5$ the minimum occurs at $s$. For $a=3$ it occurs at
$`x=v>s`$ because $`3-2a_7/a_4<0`$. Equality forces both 5-coordinates
to equal $w$. The resulting $3v+2w$ tends to $26/\sqrt7$, below
$2z+3s+2/s\to59/6$. Thus exactly $`1^2\,3^7`$ and $`3^3\,5^2`$
survive in this table.

All displayed differences use $k=2m+(S-1)/2$ and the identities
```math
z+q=2s,\qquad 4s-3z=-\delta/z,\qquad
a_4-1-a_3=\delta .
```
In particular exact equality with the next price excludes a
candidate even though its unshifted edge pattern can exist.

### Gain two

Only $`2\,3^a`$ and $`1^2\,3^a`$ for $a=3,5$ remain. They need
respectively $a$ and $2a$ increases, hence all possible $23$ or
$13$ edges. Their minimum tail costs are $as+a_2/s$ and
$as+2/s$ by the same inequalities. The former costs $\delta/s$
more, which is allowed since both attain the same gain.

## 3. Sufficiency

For small positive shifts the displayed coordinates realize all
listed demands. In particular $vw=a_4$, $w^2=a_7$,
$zv\to8/\sqrt7\in(3,4)$, $zw\to2\sqrt7\in(5,6)$ and
$v^2\to16/7\in(2,3)$. The strict comparisons throughout already
hold for $`0<\delta<10^{-4}`$ by direct substitution. For instance
$`v<1.512`$ and $`w<2.646`$ give $`3v+2w<9.828`$, whereas
$2z+3s+2/s\ge59/6$. The displayed tails achieve the lower bounds
at the fixed clique. Part XXVI C, §3 then proves graphwise
minimality with the clique free. Strict convexity in logarithmic
coordinates gives uniqueness for each graph.

Use the open phase avoidance in Part XXVI C, §1 for strict points
of each stated region and choose the required parity. For the two
words at the next price boundary set the budget equal to their
actual price. First take $\lambda$ where that limiting price is
strictly below $\Gamma,1,t_{j+1}$. The difference $-\delta/z$
keeps the next fourth-root offer infeasible. The same phase
avoidance works with these moving budgets. Diagonal choices then
give all remaining boundary points.
