# A prescribed score at a jump

Let $`B_c(x)=\sum_{i<j}\lfloor x_ix_j+c\rfloor`$, allowing any finite
nonnegative list up to permutation and zero entries. For a positive
integer $M$ write
```math
S_c(M)=\min_{B_c(x)\ge M}\sum_i x_i,\qquad
I_c(M)=\inf_{B_c(x)= M}\sum_i x_i.
```
The distinction between minimum and infimum is essential. The two
numbers always agree, yet for fixed $`c>0`$ the exact-score infimum
is unattained for a set of targets of natural density one.

## 1. Closing the exact-score set

For every $`0\le c<1`$, the minimum $S_c(M)$ exists. Record
nonnegative integer pair requirements totaling $M$, delete isolated
vertices, and impose $`x_i x_j\ge m_{ij}-c`$ on the positive requirements.
There are finitely many such records up to relabeling on at most $2M$
vertices. A feasible two-entry list supplies a compact budget bound.

**Lemma.** Every minimizer for the inequality is a limit, in its own
dimension, of lists scoring exactly $M$. In particular $`I_c(M)=S_c(M)`$.

**Proof.** Write $B\ge M$ for its score. Call a pair tight if its product
plus $c$ is a positive integer. Slightly scaling all entries down
loses one unit on each tight pair and leaves all other scores unchanged.
Minimality implies that this takes the total below $M$.
To separate the losses, use
```math
x_i(\epsilon,s)=x_i\exp\!\left(\epsilon(2^{-i}-s)\right),
\qquad 0\le s\le1 .
```
For small positive $\epsilon$, uniformly over this interval, each
tight pair drops a unit just after $s=(2^{-i}+2^{-j})/2$, and no
other score changes. These transition times are distinct. Thus the
path realizes every integer between $B$ and the final score while
converging uniformly to the given list as $\epsilon\downarrow0$.
This proves the lemma. In particular the infimum is attained exactly
when at least one inequality minimizer has score $M$.

## 2. Complete list in the stable range

Use normalized coordinates $`y_i=x_i/\sqrt{1-c}`$ and write
```math
f(v)=\lfloor(1-c)v+c\rfloor,\quad
a_j=(j-c)/(1-c),\quad C(k)=k(k-1)/2.
```
Choose $k,s$ uniquely by $`M=C(k)+s,\ 1\le s\le k`$.
Assume $`k\ge5,\ ck\ge6-2\sqrt2`$. For $k\ge16$ the proof uses
only inequalities. The small rows requiring a finite check are
specified below.
Put
```math
c_1=\tfrac15,\qquad c_2=\frac{33-5\sqrt{41}}{32},\qquad
h=\mathbf1_{c\lt c_1}+\mathbf1_{c\lt c_2}.
```

**Theorem.** Use the table below if $s\le h$. Take every least-cost
row for that $s$, including ties. Exponents on entries denote
multiplicity. Each tail is padded by $k-A$ ones.

| $s$ | Tail | $A$ | Extra cost $E$ |
|---|---|---|---|
| 1 | $(\sqrt{a_2})^2$ | 2 | $2\sqrt{a_2}-2$ |
| 1 | $`a_3/\sqrt{a_5},(\sqrt{a_5})^2`$ | 5 | $`2\sqrt{a_5}+a_3/\sqrt{a_5}-5`$ |
| 2 | $`(\sqrt{a_2})^2,a_3/\sqrt{a_2}`$ | 4 | $`2\sqrt{a_2}+a_3/\sqrt{a_2}-4`$ |
| 2 | $(\sqrt{a_5})^4$ | 8 | $4\sqrt{a_5}-8$ |

The minimum in original units is $`\sqrt{1-c}\,(k+E)`$ with this least
$E$. These rows give all minimizers, each scoring exactly $M$.
For example, at $c=1/65$ the equal four-entry row costs one extra
unit, but the three-entry row for the same target costs strictly less.
Thus the four-entry row is not a second minimizer at that shift.

If $`s>h`$, then $`S_c(M)=\sqrt{1-c}\,(k+1)`$. The $k+1$ ones always
minimize, scoring $C(k+1)$. There are just two exceptions to uniqueness.

| Shift and target | Additional minimizer in normalized units | Score |
|---|---|---|
| $`c=c_1,\ s=1`$ | $k-2$ ones and $3/2,3/2$ | $M$ |
| $`c=c_2,\ s=2`$ | $k-4$ ones and $`\sqrt{a_2},\sqrt{a_2},a_3/\sqrt{a_2}`$ | $M$ |

Multiply all normalized entries by $\sqrt{1-c}$ to recover the original
lists. In particular **two distinct scores at the same minimum cost**
occur precisely in the last two rows. There are never more than two
minimizing lists in the stated range. The exact-score infimum is attained
precisely for
```math
s=k\qquad\text{or}\qquad
1\le s\le\mathbf1_{c\le c_1}+\mathbf1_{c\le c_2}.
```

### Proof

The formula for the minimum follows from the
[sharp uniform stabilization theorem](../nearcritical/sharp-uniform-bound.md)
and the [first](../plusone/first-jump.md) and
[second](../sharp/two-points.md) jump costs. Every fractional jump is
of size one. We must also classify minimizers at the integer endpoint,
where the maximum can jump past the prescribed score.

**The integer-sum bound, including the endpoint.** First suppose
$`k\ge16,\ c\le1/5`$, or $`k\ge8,\ ck\ge24/7`$.
For any minimizing vector, put $`A=\sum_i f(y_i)`$ on the entire vector,
$`T=\sum_i y_i\le k+1,\ E=T-A`$. Then
```math
A\ge k. \tag{1}
```
Indeed the vector minimizes sum for its own positive edge demands.
Hence the tight-edge argument of the sharp uniform theorem applies
even if the vector does not maximize the score at its sum.
In the first range remove $n$ ones and put $`m=k-n,\ Z=T-n`$.
If $`A<k`$, then $m\ge1$, and the internal score $B$ after removal
must satisfy $2B\ge m(m-1)+2n+2$ to reach $C(k)+1$.
Section 3 of that proof gives $`Z^2-2B>5Z-6-2k`$ on the **closed**
interval $0\le Z\le k+1$. For $m\ge4$ the maximum of $Z^2-5Z$
on $`[0,m+1]`$ is at $m+1$, giving
$`2B<m(m-1)+2n+2`$ even for $T=k+1$. For $m\le3$ the bound
$2B\le Z^2\le16$ suffices since $n\ge13$.

For the second range use [the earlier moment proof](../maxgain/explicit-stability.md)
with $Z\le W$ in place of $`Z<W`$ in Section 2 there.
If $`A<k`$, its inequality (2) would require $G\le0$ at the enlarged
mass $W$. All the bounds in Section 3 there are strictly positive,
including the final $R_1(k+1)\ge24/49$. Thus (1) still holds.

When $s\le h$, $`T<k+1`$, so $A=k$ and $`E<1`$. The score is $M$
by the jump formula. The equality cases in the two jump proofs now
give exactly the fractional rows.

Suppose $`s>h`$, so $T=k+1$. If $A=k+1$, all errors vanish and
$`c>0`$ forces all positive entries to be one. Otherwise $A=k$
and $E=1$. Write $K=B_c(x)-C(k)\ge s$.
There must be an entry above one, since entries at most one score
only on pairs of ones. The mass $Q$ above one thus exceeds one,
whereas the mass $L$ below one is at most $E=1$.

**Approach the shift from below.** Fix $`c'<c`$ sufficiently close.
All thresholds for scores $j\ge2$ are now strictly lower, with the
threshold for score one unchanged. Multiply entries above one by
$1-\epsilon$, entries below one by its reciprocal, and fix all ones.
This preserves the mixed products. For small enough positive
$\epsilon$ all previous pair requirements still hold, and all
individual integer scores $f(y_i)$ stay unchanged by finiteness and
the strict upper slack to their next thresholds. The new sum decreases
because the derivative is $`L-Q<0`$. Thus the new error is below one,
with excess at least $K$. By the tail jump theorems,
```math
h\lt s\le K\le\mathbf1_{c'\lt c_1}+\mathbf1_{c'\lt c_2}.
```
This forces either $`c=c_1,\ K=s=1`$ or $`c=c_2,\ K=s=2`$.

At $c=c_2$, take $c'\uparrow c_2$ and $\epsilon\downarrow0$.
Only the three-entry core in [Three cores, Theorem 1](three-cores.md)
is feasible for such $c'$. Its least cost tends to one. Hence all
extra errors tend to zero, and the limiting core attains its minimum.
That minimum is unique by the product bounds of the three-entry row,
which hold also at equality $E=1$.

At $c=c_1$, a direct equality check suffices. Write $`b_i=f(y_i)`$,
$`e_i=y_i-b_i`$, $`g_{ij}=f(y_i y_j)-b_i b_j`$. Then
$`K=\sum g_{ij}-\sum C(b_i)`$. If any $e_i=1$, all other entries
are ones, yielding $K\le0$. Thus $`b_i=\lfloor y_i\rfloor`$.
Call $b_i\ge2$ high. With no high entries the only possible gain
is on a pair of class ones with product at least $9/4$. Their sum
is at most three, forcing two copies of $3/2$ and only ones elsewhere.

If a high entry is present, all small-small gains vanish. Each high
class $j$ costs $e\ge(j-1)/4$. If $\sum_{\rm high}(j-1)=4$,
every high entry is exactly $a_j$ and the other entries are ones.
Gains between classes $j,l$ are then
$\lfloor(j-1)(l-1)/4\rfloor$. Their sum is at most one, which cannot
cover the diagonal costs. Otherwise the high classes are among
$2,3,4,22,23,222$. Each high entry gains at most one unit against
all small entries together. Indeed its product with a class-zero or
class-one entry is at most $(j+e)(1-e)$ or $(j+e)(2-e)$.
Both bounds decrease with $e$, and at $e=(j-1)/4$ they are below
the respective thresholds $9/4$ and $a_{j+2}$ for two gains.
A positive gain requires small error at least
$`\min(1,1+j/4-e)/(j+e)>(1-e)/2`$. The strict inequality follows from
$`(j+e)(1-e)<2`$ and
$`2-j/2+(j-3)e+e^2>0`$ on these ranges.
The pair in 23 gains at most one, and in
222 each pair has sum at most $19/4$, precluding any gain. In 22
a gain requires product at least six, leaving at most
$`5-2\sqrt6<1/8`$ error. Each high entry has $e\le3/4$ and thus
cannot gain against a small entry in this case. In every high case
the diagonal costs cover the gains.

**Remaining cases.** These all have $`c>1/5`$. If $k\ge16$, lower
the shift to $1/5$ with the normalized coordinates fixed. Scores can
only increase. The classification just proved there leaves the ones
or the extra pair $3/2,3/2$, which loses its extra point at the
original shift. Thus only the ones remain.

For $5\le k\le15$, choose $`c'<c`$ for which every normalized budget
in $`[k,k+1)`$ still has maximum $C(k)$. For $k=5,6$, or $k=7$
with $ck\ge24/7$, take $c'=12/25$ by the
[binary theorem](../nearcritical/all-budgets.md).
For the remaining $`7\le k\le15,\ ck<24/7`$ use the
[finite table](../nearcritical/finite-window.md) with $c'=1/5$,
except $c'=3/8$ at $k=8$ and $c'=7/25$ at $k=11$.
The two listed first costs there exceed 9 and 12, respectively.
Only this last group needs the finite check.

At total $k+1$ the opposite scaling used above, in either direction,
would now contradict the bound at $c'$ unless the masses above and
below one coincide. If nonzero, their common mass $v$ lies in
$`[3/2,(k+1)/2]`$ and $2v$ is an integer, since $`v>1`$ and there
are $n=k+1-2v$ ones. By $f(w)\le w$ and a high sum of squares
strictly above $v$,
```math
B_c(x)\lt C(n)+nv+v^2+(v^2-v)/2
=C(k)-\big[-3v^2/2+(k+1/2)v-k\big].
```
By concavity the bracket is at least $-1$ for $k\ge7$, and also
for $k=5,6$ unless $n=0$. In that last case $c\ge1/2$. With
$`j<v`$ entries above one, use $f(w)\le(w+1)/2$ on high pairs.
This yields $B_c(x)\le v^2+v^2(1-1/j)/4+C(j)/2$, at most
$85/8$ or $379/24$ respectively. Every case falls short of
$C(k)+1$, completing the classification.

## 3. Frequency and a direct approximation

For fixed $`0<c<1`$ the number of targets $M\le X$ attaining
$I_c(M)$ is
```math
\bigl(1+\mathbf1_{c\le c_1}+\mathbf1_{c\le c_2}\bigr)
\sqrt{2X}+O_c(1).
```
This follows by counting the same one, two or three targets in each
sufficiently large triangular block. For every skipped internal score
$`M=C(k)+s,\ 1\le s<k`$, a simple approximation in normalized units
is one $1-\epsilon$, $s$ copies of $1/(1-\epsilon)$, and
$k-s$ ones. For small positive $\epsilon$ the last $k$ entries
score on every pair and the first scores against precisely $s$ of
them. The sum $k+1-\epsilon+s\epsilon/(1-\epsilon)$ tends to
$k+1$ from above. Outside the two exceptional rows the infimum
for a skipped internal score has no exact realizing list.
