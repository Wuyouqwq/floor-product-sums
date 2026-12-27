# Sets of modes and the range of maximum multiplicities among exact optimizers

Given a positive integer target $M$, write $T=g(M)$. Consider only exact optimizers satisfying $T(x)=T$ and $\Phi(x)=M$, up to permutation and zero padding. If [no exact optimizer exists](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md), all quantities below are undefined. For an exact optimizer $x$, put

```math
C(x)=\max_{a>0}\#\{i:x_i=a\},\qquad
A(x)=\{a>0:\#\{i:x_i=a\}=C(x)\}.
```

The **set of modes** $A(x)$ consists of all positive values of highest multiplicity. Over all exact optimizers for the same target, we seek

```math
\mathcal A(M)=\{A(x)\},\qquad
B_*(M)=\max\bigcup\mathcal A(M),\qquad C_-=\min_x C(x),\quad C_+=\max_x C(x).
```

Here $`B_*`$ is the largest possible mode, and $C_-,C_+$ are the minimum and maximum, respectively, of the highest multiplicity. For example, $`A(x)=\{1,3\}`$ means that 1 and 3 have equal multiplicities strictly greater than those of all other values. If there are $N(x)$ positive entries, the number of exceptions in this optimizer is $N(x)-C(x)$. Even at a fixed target, $N(x)$ can vary from one optimizer to another. Thus maximizing the multiplicity and [minimizing the number of exceptions](four-values-suffice-for-minimum-exceptions.md) are distinct problems.

**Both sharp upper bounds are 3.** A mode is at most 3, and an optimizer has at most three modes. The first targets at which 3 occurs as a mode, as the unique mode and as a mode tied with 1 and 2 are **677, 1,337 and 1,730**, respectively. Section 8 lists all 17 possible modes and all seven sets of modes satisfying $|A(x)|\ge2$.

**Under uniform sampling over targets, about 17.9726% of targets admit multiple modes and about 1.0363% admit three modes.** In the latter class, apart from a set of density zero, every nonempty subset of 1, 2 and 3 can occur as the entire set $A(x)$, giving seven possibilities. Yet if we first sample a target and then sample uniformly from its exact optimizers, the probability that the chosen optimizer has multiple modes tends to zero.

## Seven sets of modes for a single target

For $`M=205\,313`$ the minimum sum is $k=642$ and the deficit is $h=\binom k2-M=448$. Among vectors of sum strictly below $642$, the largest objective from the [six basic families](../../01-minimum-sum/minimum-sum-formula.md) is only $`205\,212`$ even after adding 3. Every row of the table gives sum 642 and deficit $n_2+3n_3+6n_4=448$, where $n_i$ denotes the multiplicity of the integer $i$.

| $A(x)$ | $n_1$ | $n_2$ | $n_3$ | $n_4$ |
|---|---:|---:|---:|---:|
| $`\{1\}`$ | 105 | 103 | 101 | 7 |
| $`\{2\}`$ | 100 | 106 | 102 | 6 |
| $`\{3\}`$ | 101 | 103 | 105 | 5 |
| $`\{1,2\}`$ | 106 | 106 | 96 | 9 |
| $`\{1,3\}`$ | 107 | 97 | 107 | 5 |
| $`\{2,3\}`$ | 96 | 106 | 106 | 4 |
| $`\{1,2,3\}`$ | 103 | 103 | 103 | 6 |

Here $`B_*=3`$, $C_-=103$ and $C_+=604$. The maximum multiplicity is attained with 604 ones and $3,5,30$. The seven sets in the table comprise three singletons and four sets of multiple modes.

**The maximum multiplicity and the minimum number of exceptions can be incompatible.** In the [example with minimum sum one million and deficit fifty thousand](../../06-random-sampling/extremal-and-random-optimizers.md), every optimizer is integral with unique mode 1. The two extreme multiplicities are $`900\,000`$ and $`999\,653`$. The latter requires only the additional entries $5,5,21,316$. The [minimum of three exceptions](four-values-suffice-for-minimum-exceptions.md) is attained with $161,185,201$, giving $`999\,453`$ ones.

To attain both extrema simultaneously, the three exceptions $a,b,c$ would have to sum to 347 with sum of squares $`100\,347`$. If the largest entry were at most 315, the sum of squares would be at most $`315^2+32^2=100\,249`$. If it were at least 317, its square alone would exceed the required sum. Thus the largest entry must be 316. The remaining two entries would have sum 31 and sum of squares 491, so the square of their difference would be $2\cdot491-31^2=21$, a contradiction.

## 1. The deficit and the possible modes

For a [zero-offset plateau](../../01-minimum-sum/minimum-sum-formula.md), write
```math
d\in\{1,2,3,5,6,7\},\quad T=p/\sqrt d,\quad p=dn+j,\quad 0\le j \lt d,\quad
H_d(p)=d\binom n2+nj,\qquad h=H_d(p)-M .
```
The deficit $h$ relative to the baseline vector can be as low as $-2$. The pointwise formulas below assume **$n\ge256$**, a convenient threshold for the proof that we have not optimized. Section 6 gives exact algorithms for smaller parameters and other plateaus. Every condition below presupposes that the proposed sum is indeed minimal.

| Minimum sum | Largest possible mode $`B_*`$ |
|---|---|
| Integer $k=n$ | 3 if $3h-2k\ge 2(k\bmod2)$, otherwise 2 if $3h\ge k$, and 1 in all remaining cases |
| $p/\sqrt2$ | $2\sqrt2$ if $3h-2n+2(1-j)\ge0$, otherwise $\sqrt2$ |
| $p/\sqrt d,\ d=3,5,6,7$ | Every optimizer has unique mode $\sqrt d$ |

**The multiplicities can differ by an amount of the same order as the minimum sum.** Write $u=h/n$ and $h_+=\max(h,0)$. Uniformly we have
```math
C_+=n-\sqrt{2h_+/d}+O_d(1+h_+^{1/4}),\qquad C_-=n f_d(u)+O_d(1),
\tag{1}
```
```math
\begin{aligned}
 f_1(u)&=\max\{1-2u,\ (1-u)/2,\ (3-2u)/10\},\\[0pt]
 f_2(u)&=\max\{1-u,\ (2-u)/4\},\\[0pt]
 f_d(u)&=1-2u/d\quad(d=3,5,6,7).
\end{aligned}
```
We also give exact algorithms below. The two breakpoints for integer plateaus are precisely $1/3,2/3$. The second also appears in the [comparison of the counts in the two branches for a random optimizer](../../03-growth-and-records/pointwise-bounds.md), although the two transitions are about $k^{8/9}$ apart on the deficit axis.

## 2. Pointwise criteria for the seven sets of modes on integer plateaus

Put
```math
D=3h-k,\qquad J=3h-2k,\qquad e=k\bmod2 .
```
Write $z\succeq_m (b_0,\ldots,b_{m-1})$ to mean $z\ge b_{z\bmod m}$, selecting the threshold by residue. Each row of the table gives a necessary and sufficient condition for the indicated set to be **exactly** $A(x)$.

| Set | Condition |
|---|---|
| $`\{1\}`$ | Always possible |
| $`\{2\}`$ | $D\ge1$ |
| $`\{1,2\}`$ | $D\succeq_6(0,25,14,39,28,53)$ |
| $`\{3\}`$ | $J\ge5-2e$ |
| $`\{1,3\}`$ | $J\ge1+20e$ |
| $`\{2,3\}`$ | $J\succeq_4(4,37,14,47)$ for even $k$ and $J\succeq_4(12,45,2,35)$ for odd $k$ |
| $`\{1,2,3\}`$ | $J\succeq_{10}(0,101,102,33,134,115,66,137,68,69)$ for even $k$ and $J\succeq_{10}(20,121,82,53,154,115,86,117,88,49)$ for odd $k$ |

For instance, when $3h=2k$, the value 3 can be a mode only if $6\mid k$, in which case 1, 2 and 3 must all be modes.

### Proof for integer optimizers

A vector of smaller sum on the lattice associated with √2 gives $0\le h<(\sqrt2-1/2)k<0.915k$. See the [upper bound on the deficit](../../../01-bounds/error-distribution.md). Write $T_a=\binom a2$, so $\sum a n_a=k,\ \sum T_a n_a=h$. Represent $h$ by three triangular numbers. The corresponding entries have total mass at most $\sqrt{6h}+3$, as in the [construction with three exceptions](four-values-suffice-for-minimum-exceptions.md). Indeed, for $s\le3$ entries their mass $b$ satisfies $b^2\le s(2h+b)$. Thus 1 can be the unique mode. Moreover,
```math
0 \lt k-h=n_1+n_2-\sum_{a\ge4}\frac{a(a-3)}2n_a ,
\tag{2}
```
so for every $a\ge4$ we have $n_a<\max(n_1,n_2)$.

**Comparing the multiplicities of 2 and 1.** We have
```math
n_2-n_1=D-\sum_{a\ge3}\frac{a(3a-5)}2n_a .
```
If $D\ge1$, take $n_4=\lfloor(D-1)/14\rfloor$, set the multiplicities of all other values greater than 2 to zero, and use the two sum equations to determine the multiplicities of 1 and 2. The multiplicity of 2 exceeds that of 1 by between 1 and 14, and $n_2\ge(k-4n_4)/3$, so 2 is the unique mode.

For equal multiplicities, $D$ must be a nonnegative integer combination of $6,14,25,39,\ldots$. The least attainable values modulo 6 give the thresholds in the table, since we may add any number of copies of 6. To keep the multiplicity of 3 strictly smaller, take a minimal representation in each residue class modulo 14 instead and then add copies of 14. Each minimal representation uses at most six copies of 6 and one copy of 25, with the remainder made up of copies of 14. Thus
```math
n_1=n_2=(k-3n_3-4n_4-5n_5)/3\ge(k-23-4D/14)/3>6.
```
The divisibility follows automatically from $D=3h-k$. Equation (2) rules out any other positive value as a mode.

**When can 3 be a mode?** Set $n_3=c,\ n_1=c-r,\ n_2=c-s$ and require $r,s\ge0$. Write
```math
w_a=a(3a-7)/2,\qquad W=\sum_{a\ge4}w_a n_a,\qquad S=\sum_{a\ge4}a n_a .
```
The two sum equations are equivalent to
```math
J=2r+s+W,\qquad r+S\equiv k\pmod2,\qquad
c=(k+r+2s-S)/6 . \tag{3}
```
The first equation automatically enforces the condition modulo 3. We have $w_4,w_5,w_6,w_7,\ldots=10,20,33,49,\ldots$. Thus $J\ge2e$ is necessary for 3 to be a mode. The following constructions also prove sufficiency.

- For 3 to be the unique mode we need $r,s\ge1$. For odd $k$ take $r=1$, and for even $k$ take $r=2$. Fill the remainder with copies of 10 and $1\le s\le10$. This gives the lowest threshold, since adjusting the parity via odd $S$ would require $W$ to be at least 20.
- For exactly 1 and 3 to be modes we need $r=0,s\ge1$. First use $e$ copies of 20, then copies of 10 and $1\le s\le10$.
- For exactly 2 and 3 to be modes we need $s=0,r\ge1$. For each $W,S$ take the smallest positive $r$ of the same parity as $k-S$. Minimizing $2r+W$ in each residue class modulo 4 gives the two parity cases in the table. Each additional 4 can be obtained by increasing $r$ by 2, while each additional 20 can instead be obtained from two copies of 10, so $r\le10$ suffices.
- If all three are modes, we need $r=s=0$. Minimize for each parity of $S$ and each $W\bmod10$, then add arbitrary copies of 10.

Here $S\le2W/5\le2J/5$, so $c\ge(k-2J/5)/6>0.117k$, and neither $r,s$ in these constructions exceeds $c$. Equation (2) rules out other modes. Section 7 gives a short computation of the thresholds.

## 3. Two candidate integers suffice to minimize the maximum multiplicity on integer plateaus

### Integer optimizers

Write $`\|D\|_6=\min_{z\in\mathbb Z}|D-6z|`$. The exact formulas are as follows.

1. If $3h\le k$, then $C_-=k-2h$.
2. If $k\le3h\le2k$, then $`C_-=(k-h+\|D\|_6)/2`$.
3. If $3h\ge2k$, put $Y=3k-2h,\ c_0=\lceil Y/10\rceil$. We need test only $c_0$. If the test below succeeds, $C_-=c_0$. Otherwise $C_-=c_0+1$.

The test amounts to solving an equation with right-hand side at most 9. Put $c=c_0$ and enumerate nonnegative integers $r_1,r_2,r_3,b$ satisfying
```math
3r_1+4r_2+3r_3+5b=10c-Y .
```
The test succeeds if some choice makes
```math
k-6c+r_1+2r_2+3r_3-5b
```
a nonnegative multiple of 4. Take $n_i=c-r_i$ for $1\le i\le3$ and $n_5=b$, and divide the displayed expression by 4 to obtain $n_4$.

**Proof.** The first range follows from $n_1=k-2h+\sum_{a\ge3}a(a-2)n_a$, with equality using only 1 and 2. For the second use (2) and $2\max(n_1,n_2)=n_1+n_2+|n_1-n_2|$. When using only 1, 2 and 3, choose $n_3$ to be a nearest integer to $D/6$. Since $0\le D/6\le(k-h)/2$, the multiplicity $n_3$ cannot exceed the larger of the first two multiplicities, and both of those are nonnegative. Each copy of 4 increases $n_1+n_2$ by 2 and can reduce the distance of the difference to a multiple of 6 by at most 2. Using any $a\ge5$ increases the sum by at least 5, already exceeding the greatest possible distance of 3.

In the third range, for a multiplicity bound $c$ write $r_i=c-n_i$. The identity
```math
10c-Y=3r_1+4r_2+3r_3+\sum_{a\ge5}a(a-4)n_a \qquad(4)
```
gives both the lower bound and the test, since $6(6-4)=12>9$. When reconstructing the vector, (2) ensures $n_4<c$. If $c=c_0+1$, the right-hand side must equal $\delta\in[10,19]$. Use no $a\ge5$. Take $r_2=\delta\bmod3,\ q=(\delta-4r_2)/3\ge1$, choose one of $r_1=0,1$ and put $r_3=q-r_1$. The two resulting masses both have the required parity and differ by 2 modulo 4, so exactly one makes $n_4$ integral. Also
```math
10n_4=J-2r_1-r_2+3r_3\ge-4,
```
so $n_4\ge0$. This yields a finite procedure to recover all optimizers attaining the minimum multiplicity. In the third range substitute the actual $C_-$ into (4). Only $a\le6$ can occur. Again determine the number of copies of 4 from the mass equation, requiring $0\le n_i\le C_-$. In the second range (2) allows at most one 4 and no larger entry, and in the first the construction is unique.

### Why the half-integer branch leaves the answers unchanged

By the [classification of all real optimizers](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) we must also check half-integer optimizers containing nonintegers. Using the [half-integer formula](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md), put $L=2h-k$ and let the $2v$ nonintegers have the form $t+1/2$. Write each odd integer as $2a+1$ and each even integer as $2b$. Dropping nonnegative cross terms gives
```math
L\ge v(v-2)+\sum_t t(t-1)+\sum_a(4a^2+2v-1)+\sum_b4b(b-1).
```
All sums count occurrences with multiplicity. Thus $-1\le L<0.829k$. In $2k-L$ each noninteger contributes at most 3, giving a total of at most $6v-v(v-2)\le16$ after combining with the first term. Among the integers only 1, 2 and 3 can contribute positively, by at most 1, 4 and 1, respectively. Thus
```math
C(x)\ge(3k-2h-16)/6.
```
For $k\ge256$ this strictly exceeds the minima in the second and third ranges above, and the first range has no half-integer branch. The total number of nonintegers is at most $2+2\sqrt{L+1}$ and the multiplicity of any integer at least 3 is at most $(L+1)/5$. Both are below this lower bound. Thus only 1 or 2 can be a mode. In this case $D\ge(k-3)/2$, and all three sets $`\{1\},\{2\},\{1,2\}`$ are already feasible in the integer branch.

The half-integer branch has at most $L+1$ ones and at most $k/2$ twos. Both counts are smaller than the multiplicity $k-\sqrt{6h}-3$ attainable in the integer branch. Hence the integer branch determines both extreme multiplicities and all sets of modes.

## 4. Modes on plateaus with noninteger minimum sum

First work on the ordinary lattice. Divide the numerators in $x_i=a_i/\sqrt d$ into two groups. The numerators not divisible by $d$ form a multiset $U$. For the others let $n_a$ be the multiplicity of $ad$, so $n_1$ counts copies of $\sqrt d$. Write
```math
\sum_{u\in U}u=db+j,\qquad h_0=H_d(db+j)-\sum_{\{u,v\}\subset U}\lfloor uv/d\rfloor
```
where the sum runs over pairs of indices. Pairs involving a multiple of $d$ incur no flooring loss, so
```math
\sum a n_a=n-b,\qquad \sum T_a n_a=(h-h_0)/d=:l . \tag{5}
```
In particular $l$ must be a nonnegative integer. The construction with numerator $p-1$ has strictly smaller sum, so $h\le n-1$.

### Only three gaps for $d=2$

Put $e=1-j,\ L=3h-2n+2e$, using this definition of $L$ only in this subsection. The value $\sqrt2$ can always be the unique mode, and $2\sqrt2$ can be the unique mode if and only if $L\ge2$. The two can tie as modes precisely when
```math
L\ge0,\qquad
\begin{cases}
L\notin\{3,10,11\},&j=0,\\[0pt]
L\notin\{5,6,7\},&j=1.
\end{cases}
```
No other modes are possible. The minimum multiplicity is
```math
C_-=\begin{cases}
n-h-e,&L<0,\\[0pt]
(2n-h-F_j(L))/4,&L\ge0 .
\end{cases}\tag{6}
```
Use the following table for $F_j$ according to $L\bmod12$. Only a few initial values need adjustment.

| $j$ | Residues 0 through 11 | Only these arguments need corrections |
|---|---|---|
| 0 | $2,3,4,5,2,3,4,5,6,3,4,1$ | $F_0(3)=1$ |
| 1 | $4,5,2,3,4,1,2,3,4,1,2,3$ | $F_1(0),F_1(1),F_1(7),F_1(8)=0,1,-1,0$ |

**Derivation.** Suppose $U$ contains $2v+j$ odd numerators $2q_i+1$. By the [odd-numerator formula](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md),
```math
b=v+\sum q_i,\quad h_0=v(v-e)+\sum q_i^2,\quad
A=3h_0-2b+2e,\quad Z=2b-h_0.
```
We have $b-h_0\le e$ and
```math
A=3v(v-e)-2v+2e+\sum q_i(3q_i-2)\ge0,\quad
Z\le(5-j)v-v^2+j\le6.
```
By (5),
```math
\begin{aligned}
2(n_1-n_2)&=A-L+\sum_{a\ge3}a(3a-5)n_a,\\[0pt]
2(n_1+n_2)&=2n-h-Z+2\sum_{a\ge4}a(a-3)n_a .
\end{aligned}\tag{7}
```
Hence $\max(n_1,n_2)\ge n/4-3/2$. There are at most $2\sqrt n+2$ odd numerators, and the multiplicity of any other value indexed by $a\ge3$ is at most $n/6$. Both bounds are below the preceding lower bound. Section 5 constructs an optimizer with unique mode $\sqrt2$. Take $v=e$, set exactly $h\bmod2$ of the $q_i$ equal to 1 and the others to zero, use $l$ copies of numerator 4 and fill the remaining sum with copies of numerator 2. Then $A=h\bmod2$ and $n_1=n-h-e$ is minimal. This gives the answer for $L<0$ and makes numerator 4 strictly the most frequent for $L\ge2$. Necessity follows from (7) and parity.

A tie requires $L=A+12n_3+28n_4+\cdots$. In the range $0\le L\le23$ only $A$ and 12 are needed. Checking each value gives the listed exceptions. Every value from $12$ through $23$ is representable, and we can add arbitrary copies of 12 thereafter. We can always use a small representation with $A\le23$. Then $h_0\le A$ by $b-h_0\le e$, $n_3\le L/12$, and $n_1=n_2$ is positive. Again (7) rules out other modes.

**Why two rows suffice for (6).** To minimize $4\max(n_1,n_2)$ we must maximize
```math
Z-2\sum_{a\ge4}a(a-3)n_a-
\left|L-A-\sum_{a\ge3}a(3a-5)n_a\right| .
```
First relax the conditions for completing the vector, retaining only $A\equiv L\pmod2$. Each 4 can be replaced by two copies of 3. The absolute value increases by at most 4, while the sum in the preceding penalty decreases by exactly 4 before multiplication by 2. If any $a\ge5$ occurs, the entire expression is at most $6-10=-4$. If $v\ge6$ or any $q_i\ge4$ occurs, then $Z\le-3$, since changing $q_i=1$ to 4 loses at least 9. Even the worst value in the small table is $-1$, so all these cases can be omitted.

We need only maximize $Z-|L-A-12n_3|$ over $0\le v\le5,\ 0\le q_i\le3$. Temporarily allowing $n_3$ to be any integer gives the periodic rows. Reinstating $n_3\ge0$ for $0\le L\le23$ gives the table of corrections, and each entry can be attained with $A\le23$. For $L\ge24$ start at the corresponding entry between $12$ and $23$ and increase $n_3$. These optimal choices satisfy $h_0\le23,\ n_3\le(L+6)/12$, and the two terms inside the absolute value differ by at most 6. Both $n_1,n_2$ obtained from (7) are positive. Thus the relaxation does not change the answer.

Finally, the [two additional fine-lattice optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) occur only on specific plateaus with $p=4m,\ h=2m-4$. Both have unique mode $2\sqrt2$, with multiplicities $m-3,m-5$. Here $n=2m$. Formula (6) is smaller than both multiplicities and the upper extreme in Section 5 is larger than both, while the list of mode sets already includes theirs.

### The main entry is the unique mode for $d=3,5,6,7$

The ordinary lattice already contains every optimizer. For $U$ in (5) write $m=|U|,\ V=db+j,\ Z=db-2h_0$. Take $w$ to be 2 when $d=6$ and 1 otherwise. By the [identity for the loss from remainders](../../02-counts-and-inverse-questions/recurring-counts.md),
```math
2dh_0-j(d-j)
=\sum_{u\in U}u(u-d)+2\sum_{i \lt t}(u_i u_t\bmod d).
```
For prime moduli each product has remainder at least 1. Modulo 6 split the residues into $`\{1,3,5\}`$ and $`\{2,4\}`$. Within each group the product remainders are at least 1. Thus twice the sum of these remainders is at least $m^2/w-m$. Using first $u(u-d)\ge-d^2/4$ and then $u(2d-u)\le d^2$ gives
```math
m\le w(1+d^2/4)+\sqrt{2wdn},\qquad
dZ\le (d^2+1)m-m^2/w\le w(d^2+1)^2/4 .
```
Hence
```math
n_1\ge n-(2h+Z)/d\ge n(1-2/d)-w(d^2+1)^2/(4d^2)>m .
```
For the last inequality substitute $n\ge256$ for each of the four values of $d$. When $d\ge5$ this lower bound also exceeds $l\le(n+1)/d$, using $h_0\ge-2$. For $d=3$ the [plateau bound](../../02-counts-and-inverse-questions/recurring-counts.md) gives $b-h_0\le1+[j=0]$. Numerator $p-1$ gives a smaller sum and permits an objective at least 1 above the corresponding baseline, so $h\le n-2-[j=0]$. Thus $n_1-l\ge n-h-(b-h_0)>0$. Each multiplicity indexed by $a\ge2$ is at most $l$, proving that the main entry is the unique mode.

**Pointwise computation of $C_-$.** It suffices to maximize $Z$ over the multisets $U$ satisfying (5), giving
```math
C_-=n-\frac{2h+\max Z}{d} . \tag{8}
```
Indeed, for fixed $U$, assigning the entire loss $l$ to $l$ copies of $2d$ brings $n_1$ down to its lower bound. The preceding inequalities also guarantee that the vector can be completed.

We need only a finite table independent of $n$. If $h\ge0$ put $t=h\bmod d$. For $t<j$ start with $j$ ones and replace $t$ of them by $d+1$. For $t\ge j$ start with $d+j$ ones and replace $t-j$ of them by $d+1$. The resulting $U$ always satisfies $h_0=t,\ b\le d,\ Z>-d$. If $h<0$, every feasible $U$ has $Z>0$. Thus it suffices to consider $Z>-d$. Bounding the individual square terms by $\sum u_i^2\ge V^2/m$ gives
```math
(V-dm)^2/m < (d^2+1)m-m^2/w+d^2 \qquad (m>0).
```
Hence $m\le w(d^2+1)+1$ and $V<(d+\sqrt{2d^2+1})m$, so $h_0<(V+d)/2\le600$. Handle the empty set separately. Thus for $h\ge600$ the correction in (8) depends only on $(d,j,h\bmod d)$. Consequently, whenever $d=3,5,6,7$, $n\ge256$, $h\ge600$ and both $h,h+d$ lie on the same plateau, **increasing the deficit by $d$ decreases the minimum multiplicity $C_-$ by exactly 2**. We have not optimized this threshold either. To tabulate the values, enumerate [residue multiplicities and numerator increases](../../02-counts-and-inverse-questions/recurring-counts.md) up to $h_0\le\min(h,599)$, retaining only the largest $b$ for each $j,h_0$.

## 5. Upper bounds on the maximum multiplicity and constructions attaining them

Define $P(t)$ as the minimum mass needed to represent $t$ by positive triangular numbers, so
```math
P(0)=0,\qquad P(t)=\min_{a\ge2,\ T_a\le t}\{a+P(t-T_a)\}.
```
The quantity $P(t)$ counts the ones used up in merging. A representation of the same $t$ by more triangular numbers can have smaller total mass. On an integer plateau $C_+=k-P(h)$. On the other zero-offset plateaus,
```math
\boxed{\quad C_+=n-\min_U\{b+P((h-h_0)/d)\}.\quad} \tag{9}
```
Here $U$ ranges over multisets of nonmultiples satisfying the residue, divisibility and nonnegativity conditions in (5). Unlike (8), this formula has no cutoff at 599. For each $j,h_0$ retain only the smallest $b$.

**Proof.** Equation (5) gives the exact number of main entries to remove. On integer plateaus the minimum number removed is $P(h)\le\sqrt{6h}+3$. The remaining ones outnumber the at most $k/2$ copies of any $a\ge2$, and the half-integer branch is already excluded. On the other zero-offset plateaus, for $h\ge0$ use the construction following (8), which works also for $d=2$. It removes at most $d+\sqrt{6h/d}+3<n/2$ main entries, so the vector can be completed. For $d=2$ the number of odd numerators is much smaller than $n/2$, while $2\sqrt2$ has multiplicity at most $n/2$. On the remaining lattices use uniqueness of the mode. If $h<0$ then $d\ge5$. Take $U$ from any existing optimizer and replace the other entries by a partition of minimum mass. It will still be possible to complete the vector.

After removing all copies of $\sqrt d$, suppose the remaining numerators sum to $s=db'+j$. The total loss equals $H_d(s)$ minus the sum of the floored products among the remaining entries, so $H_d(s)\ge h$. Put
```math
b_*=\min\{b'\ge0:H_d(db'+j)\ge h\}.
```
Thus $`C_+\le n-b_*`$. On the other hand, first using the largest $T_a\le t$ leaves a remainder smaller than $a$. Using three more triangular numbers gives $P(t)=\sqrt{2t}+O(1+t^{1/4})$, with the lower bound following from $T_{P(t)}\ge t$. Together with the construction with bounded $b$ in (9), this gives the estimate for the upper extreme in (1).

### When is the largest available triangular number mandatory on an integer plateau?

Take $a=\lfloor(1+\sqrt{1+8h})/2\rfloor,\ r=h-T_a$. There are two distinct sharp thresholds.

- For $`h>87\,140`$ we have $P(h)=a+P(r)$. The last failure of this identity occurs at $`87\,140=T_{416}+T_{41}`$, with minimum mass 457 and largest admissible index 417.
- For $`h>220\,779`$ every optimizer attaining $C_+$ contains $a$. The last tie occurs at $`220\,779=T_{663}+T_{52}=T_{664}+663`$, where $P(663)=51$ and both representations have mass 715.

Thus to compute $P$ at large arguments we can repeatedly take the largest available triangular number. Each step reduces the argument to the order of its square root, and a small table gives exact values for the remainder. Both thresholds above and any prescribed fixed deficit occur on sufficiently large integer plateaus.

**Proof and finite bound.** Put $s=1+P(r)$. We know that mass $a-1+s$ is feasible. If $s\le a-1$, any representation omitting $a$ and using at most this mass has loss at most $T_{a-1}+T_s$, by concentrating as much mass as possible at the cap $a-1$. Thus
```math
T_s \lt r+a-1
\tag{10}
```
rules out every optimal partition omitting $a$. For $r\ge3000$ one greedy step followed by a representation with three triangular numbers gives
```math
s\le\sqrt{2r}+\sqrt{6\sqrt{2r}}+5<2\sqrt r .
```
Hence $s\le a-1$ and $T_s<2r\le r+a-1$. For $0\le r<3000$, failure of (10) implies $T_s\ge2r$ and $a\le T_s-r+1$. A short program finds the largest possible value to be 664. For $a\ge665$, the condition $s>a-1$ would itself violate (10), so no separate check is needed. Only $h<T_{665}$ remains, and we can use the original recurrence wherever (10) is inconclusive. At $`h=220\,779`$ a construction of equal mass omitting 664 exists, so the second threshold is sharp as well.

### For which denominators is the rounded bound attained?

For $d=5,6,7$ and every $h\ge0$ we have **exactly $`C_+=n-b_*`$**. For $h=0$ use the standard optimizer. If $h>0$, put $`s=db_*+j,\ u=H_d(s)-h`$. Then $0\le u<s-d$. We seek numerators of sum $s$ yielding objective $u$, filling the remaining sum with ones. For $d=6,7$ the [small-numerator construction](../../04-structure/simultaneous-constraints.md) already suffices. For $d=5$ use only ones if $u=0$. For odd values take $3,3$ and $(u-1)/2$ copies of 2. For positive even values take $3,4$ and $(u-2)/2$ copies of 2. The sum is at most $u+5$ and adding copies of numerator 1 preserves the objective. This proves attainability of the rounded upper bound.

Conversely, fix $j$ and count the deficits in $1\le h\le H$ for which the rounded upper bound is attained. For $d=1,2$ there are only $\Theta(\sqrt H)$ such deficits, and for $d=3$ there are $\Theta(H^{3/4})$. We may take the minimum sum sufficiently large to accommodate the entire parameter range.

Each $s$ corresponds to a range $0\le u<s-d$. For $d=1$, splitting into at least two entries yields an objective of at least $s-1$, so only $u=0$ is possible. For $d=2,3$ suppose $s$ is sufficiently large. If some numerator satisfies $a>s/2$, put $t=s-a$. Then
```math
u\ge t\lfloor a/d\rfloor\ge t(s-t-d+1)/d.
```
Since $u<s-d$, the quantity $t$ is bounded, giving only a constant number of partitions. Otherwise all numerators are at most $s/2$. None can satisfy $a\ge2d$, since its contribution against the others would already be at least $2(s-a)\ge s$. Nor can two numerators lie in $[d,2d)$, since their contribution against the rest would be at least $2(s-4d)>s$. If exactly one $a\in[d,2d)$ occurs, then $s-a\le u<s-d$, leaving only a constant number of possibilities for $u$. Finally, if all numerators are less than $d$, the objective is zero for $d=2$ and exactly $`T_{\#2}`$ for $d=3$. All these triangular numbers below $s-3$ satisfy the numerator sum constraint, so each range gives $\Theta(\sqrt s)$ of them. Summing over $s=O_d(\sqrt H)$ in the corresponding arithmetic progression proves the claim.

## 6. Comparing sampling over targets with sampling over optimizers

Use the notation of Section 3 of the [distribution of the minimum-sum error](../../../01-bounds/error-distribution.md). Put
```math
a_d=(\sqrt d-1)/2,\qquad c=\sqrt2-1/2,\qquad
q_d(t)=\min(1,\max(0,1-\sqrt d(t-a_d))),
```
```math
J_d(y)=\sqrt d\int_{\max(y,a_d)}^c\prod_{r\in\{1,2,3,5,6,7\}\setminus\{d\}}q_r(t)\,dt
```
with value zero if the lower limit exceeds the upper limit. First choose $M$ uniformly among targets from $1$ to $X$ admitting an exact optimizer and put $x=T-(1+\sqrt{1+8M})/2$. The probability of lattice $d$ and $x>y$ tends to $J_d(y)$. Also
```math
h/n=\sqrt d(x-a_d)+O_d(1/n).
```
Targets on nonzero-offset plateaus, targets with no exact optimizer and targets within a fixed distance of the critical points on each plateau number $O(\sqrt X)$ in total and do not affect the limit.

Write $U=J_1(1/3),\ V=J_1(2/3),\ W=J_2(a_2+2/(3\sqrt2))$. By Sections 1–4, outside a set of targets of density zero, $\mathcal A$ consists of all nonempty subsets of some set. The table classifies targets by the cardinality of that set.

| Number of possible modes across all optimizers | Limiting proportion | Possible modes |
|---|---:|---|
| One | $`1-U-W\approx82.02738\%`$ | Only $\sqrt d$ on the given lattice |
| Two | $`U+W-V\approx16.93633\%`$ | $1,2$ or $\sqrt2,2\sqrt2$ |
| Three | $`V\approx1.03628\%`$ | $1,2,3$ |

In particular, the second and third rows admit optimizers with multiple modes, and the first does not. For the distribution of $`B_*`$ alone, the proportions for 1, 2 and 3 are $J_1(0)-U,\ U-V,\ V$, respectively. Those for $\sqrt2,2\sqrt2$ are $J_2(a_2)-W,\ W$, and for each remaining $\sqrt d$ the proportion is $J_d(a_d)$.

**Now choose an optimizer uniformly among all exact optimizers for that target.** The [multiplicity of the main entry in a random optimizer](../04-asymptotics-and-sampling/multiplicity-of-the-mode.md) and the [crossover in the counts of the two branches](../../03-growth-and-records/pointwise-bounds.md) give the following description of the joint limit. First sample the lattice and $x$ according to $J_d$ above, and put $u=\sqrt d(x-a_d)$. In the limit the random optimizer has a unique mode $a_{\mathrm{rnd}}$, and
```math
a_{\mathrm{rnd}}=
\begin{cases}
2,& d=1,\ x>2/3,\\[0pt]
\sqrt d,&\text{otherwise},
\end{cases}
\qquad
\left(\frac{C_-}{T},\frac{C(x_{\mathrm{sol}})}{T},\frac{C_+}{T}\right)
\ \Longrightarrow
\ \left(\frac{f_d(u)}{\sqrt d},\frac1{a_{\mathrm{rnd}}},\frac1{\sqrt d}\right).
```
Here $x_{\mathrm{sol}}$ denotes the sampled optimizer. The critical points themselves have probability zero in the limit. More precisely, first discard fixed small neighborhoods of $u=0$ and the crossover point of the two branches. Outside them, apply the single-target theorem along any convergent subsequence, then shrink the neighborhoods. This yields the following differences.

- The probability that **the mode of a random optimizer is strictly smaller than the largest possible mode across all optimizers** tends to $`U+W\approx17.97262\%`$. The probability of choosing an optimizer with multiple modes tends to zero.
- For a proportion about $V$ of targets, the random multiplicity is about half the largest attainable multiplicity. For the remaining targets the ratio approaches 1. This describes the limiting distribution of the ratio under two-stage sampling.
- On integer plateaus where $h=2k/3+O(1)$ is attained, $C_-\sim k/6,\ C_+\sim k$. Along actual plateaus attaining $h=\lfloor2k/3\rfloor+2$, the value 3 can already be the unique mode. Yet with probability tending to one the random optimizer still has unique mode 1, of multiplicity about six times the minimum. The same holds if $+2$ is replaced by any integer offset tending to infinity and of order $o(k^{8/9})$. Indeed, the crossover of the two branch counts is centered at $2k/3+\tau k^{8/9}+o(k^{8/9})$ with $\tau>0$. The deficit can reach $3k/4$ on a positive proportion of integer plateaus, so this discrepancy recurs.

### Small parameters, other plateaus and arbitrary additional tie conditions

The following general exact algorithm also works without the large-parameter formulas. Use the [classification of all real optimizers](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) and the [table of equality cases at plateau right endpoints](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) to select the branch. On positive-offset plateaus check only the equality cases. For small-target exceptions see the [table for the first 381 targets](../../../04-computations/exact-results-through-381.md), treating $M=213$ separately. Return the empty set if no exact optimizer exists. Among zero-offset plateaus, use $(d,p)=(4,2k)$ throughout for integer plateaus and, if desired, $(8,2p)$ throughout for √2 plateaus, where $p$ on the right denotes the original numerator. Keep the original lattices in the other cases. For targets 17 and 31 include the optimizers outside the lattice listed in the classification.

In the [fixed-lattice recurrence](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) choose the full multiplicity $z$ of each candidate numerator at once. Augment the state by the current highest multiplicity $c$ and the set $A$ of numerators attaining it, initially $(0,\varnothing)$. Leave this pair unchanged for $z=0$, replace it by $`(z,\{a\})`$ for $z>c$ and adjoin $a$ for $z=c>0$. Adding $z$ copies of numerator $a$ increases the numerator sum in the original state by $za$ and increases the sum of squares plus twice the sum of product remainders by
```math
za^2+z(z-1)(a^2\bmod d)+2z\sum_r m_r(ar\bmod d),
```
where $m_r$ are the previous residue multiplicities. Retain only states with numerator sum $\le p$ and second quantity $\le p^2-2dM$. Both bounds must hold with equality at the end. Processing distinct numerators in a fixed order visits each multiset exactly once. Taking the union over terminal states gives all $(C,A)$. Divide the numerators by $\sqrt d$ to obtain the corresponding positive values. This even determines the largest possible multiplicity for any prescribed tie pattern at each target. To find only the two extremes, there is no need to store sets. Ranging over all optimizers, as in the introduction, requires covering every possibility without necessarily generating the individual vectors.

## 7. Short computations

Only the Python standard library is needed. The first block reproduces the tie thresholds for integer plateaus. Every cell modulo 6, 14, 4 or 10 already has a representation at or below the cutoff, so larger generators cannot lower it.

~~~python
V={0}
for a in range(3,10):
    s=a*(3*a-5)//2
    V|={v+t for v in V for t in range(s,62-v,s)}
for m in (6,14):
    print([min(v for v in V if v%m==r) for r in range(m)])
W={(0,0)}
for a in range(4,12):
    s=a*(3*a-7)//2
    W|={(v+t*s,(k+t*a)%2) for v,k in W for t in range(1,(154-v)//s+1)}
for k in (0,1):
    print([min(v for v,e in W if e==k and v%10==r) for r in range(10)])
    print([min(v+2*t for v,e in W for t in (1,2)
               if (e+t)%2==k and (v+2*t)%4==r) for r in range(4)])
~~~

The second block reproduces the gaps in the tie criterion for √2 and formula (6). The periodic row is the relaxed upper bound. In the first 24 cells we also check that small representations attain the actual values.

~~~python
from itertools import combinations_with_replacement
for j in (0,1):
    Pairs=[]
    for v in range(6):
        for q in combinations_with_replacement(range(4),2*v+j):
            b=v+sum(q)
            h=v*(v-1+j)+sum(x*x for x in q)
            Pairs.append((3*h-2*b+2*(1-j),2*b-h))
    print([l for l in range(24) if not any(a<=l and (l-a)%12==0 for a,z in Pairs)])
    def f(l,free=False,small=False):
        def r(a):
            t=(l-a+6)//12
            return t if free else max(t,0)
        return max(z-abs(l-a-12*r(a)) for a,z in Pairs
                   if (a-l)%2==0 and (not small or a<=23))
    print([f(l,True) for l in range(12)])
    print([f(l) for l in range(12)])
    assert all(f(l)==f(l,small=True) for l in range(24))
    assert all(f(l,True)==f(l) for l in range(12,24))
~~~

The third block reproduces the sharp thresholds for the greedy rule for maximum multiplicity and the examples at the outset. Here $`\binom{665}2=220\,780`$.

~~~python
from math import isqrt
def T(a):return a*(a-1)//2
P=[0]
bad=[]
for h in range(1,T(665)):
    a=(1+isqrt(1+8*h))//2
    r=h-T(a)
    s=1+P[r]
    val=a+P[r]
    if s>a-1 or T(s)>=r+a-1:
        val=min(val,min((b+P[h-T(b)] for b in range(2,a)),default=val))
    if val<a+P[r]:bad.append(h)
    P.append(val)
assert max(T(v+1)-r+1 for r,v in enumerate(P[:3000]) if T(v+1)>=2*r)==664
assert (len(bad),bad[-1])==(148,87140)
assert [P[h] for h in (448,50000,87140,663,220779)]==[38,347,457,51,715]
assert T(663)+T(52)==220779 and 663+52==P[220779]
def H(d,p):
    n,j=divmod(p,d)
    return d*T(n)+n*j
assert 3+max(H(d,isqrt(d*642**2-1)) for d in (1,2,3,5,6,7))==205212
~~~

Finally, integrate piecewise polynomials to reproduce the proportions of targets, taking the left endpoint as the origin on each piece.

~~~python
from math import sqrt
A={d:(sqrt(d)-1)/2 for d in (1,2,3,5,6,7)}
c=sqrt(2)-.5
def J(d,y):
    pts=sorted({c,y}|{x for x in A.values() if y<x<c})
    z=0.
    for l,r in zip(pts,pts[1:]):
        p=[sqrt(d)]
        for e,a in A.items():
            if e==d or a>l:continue
            b=sqrt(e)
            p=[(1-b*(l-a))*v-b*u for u,v in zip([0]+p,p+[0])]
        z+=sum(v*(r-l)**i/i for i,v in enumerate(p,1))
    return z
u=J(1,1/3)
v=J(1,2/3)
w=J(2,A[2]+2/(3*sqrt(2)))
print(u,v,w,1-u-w,u+w-v,u+w)
~~~

## 8. Modes and maximum multiplicities over all targets

**Global theorem.** For every positive integer target admitting an exact optimizer, $`B_*\le3`$ and each exact optimizer has at most three modes. Both bounds are sharp.

| First occurrence | Target | Minimum sum | Witness given by the multiplicities of $1,2,3,4$ |
|---|---:|---:|---|
| 3 is a mode | 677 | 38 | $(7,5,7,0)$ |
| 3 is the unique mode | 1,337 | 53 | $(9,5,10,1)$ |
| Three modes | 1,730 | 60 | $(10,10,10,0)$ |

**Exactly seven sets of tied modes are possible.** Besides $`\{1,2,3\}`$ and its three two-element subsets, the only possibilities are
```math
\{\sqrt2,2\sqrt2\},\qquad
\{1/\sqrt3,\sqrt3\},\qquad
\{3/\sqrt6,\sqrt6\}.
```
The last two occur at targets 7 and 38, respectively. By Section 6 each of the first five occurs on a set of targets of positive density.

There is a finer restriction. **Only the following 14 targets admit a mode whose square is not an integer.** The table includes ties, so a target may occur in two rows.

| Mode | All corresponding targets |
|---|---|
| $1/\sqrt2$ | 2 |
| $1/\sqrt3$ | 7, 17, 18 |
| $2/\sqrt3$ | 17, 18, 39, 68 |
| $3/\sqrt6$ | 8, 38 |
| $5/\sqrt{20}$ | 31 |
| $3/2$ | 60, 67, 160 |
| $15/\sqrt{105}$ | 213 |
| $4/\sqrt5$ | 215 |

In total there are **exactly 17 possible modes**, namely $\sqrt1,\ldots,\sqrt9$ and the eight values in the table.

### Why only small multiplicities need to be checked

Suppose an optimizer lies on the numerator lattice $(d,p)$, with $T=p/\sqrt d$. Take $q=\lceil\sqrt2T\rceil-1$. Then
```math
M\ge H_2(q)+1\ge T^2/2-\sqrt2T+7/4.
```
This follows from $q-1\ge\sqrt2 T-2\ge0$. Put $\lambda=\lceil1000\sqrt{8d}\rceil$, rounding the radical upward to use only integer arithmetic. The numerator multiplicities $z_i$ give
```math
G=\lambda p-1000(p^2-2dM)
=\sum_i f(i,z_i)-2000\sum_{i \lt b}(ib\bmod d)z_i z_b\ge3500d,
```
```math
f(i,t)=ti(\lambda-1000i)-1000t(t-1)(i^2\bmod d).
```
Call numerators satisfying $i\le\lfloor\lambda/1000\rfloor$ small. All other numerators can only decrease $G$.

For $d\le7$ designate a numerator $a$ of highest multiplicity $C$. We need only check the cases $a>3\sqrt d$ or $d\nmid a^2$. If neither occurs, the possible sets of modes on each lattice are already restricted to subsets of $`\{1,2,3\}`$ or $`\{\sqrt2,2\sqrt2\}`$, or the singleton consisting of $\sqrt d$. The numerical bounds below follow by substituting the seven values of $d$ individually.

- The linear terms for small numerators satisfy $`\sum_i f(i,1)\le70\,000`$, ruling out $a\ge15$. If $d\nmid a^2$ then $`G\le70\,000C-1000C(C-1)`$, so it suffices to check $C\le72$.
- If $a>3\sqrt d,\ d\mid a^2$, then $f(a,1)$ plus the sum of the linear terms for all small numerators satisfying $d\mid i^2$ is at most $-909$. For the remaining small numerators $`\sum_i\max_{t\ge0}f(i,t)\le130\,784`$, as one verifies by comparing the integers on either side of each quadratic's vertex. Thus we need check only $C\le150$.
- On the additional fine lattice $d=8$ for √2 plateaus, if the original numerator satisfies $q_0<19$, impose $p=2q_0\le36$ directly and require an odd numerator to occur. The sum $`84\,000`$ of linear terms still rules out $a\ge15$. For $q_0\ge19$, the [two additional optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) require us to examine only $q_0=4m$ separately. For $5\le m\le13$ all candidate targets can be attained or exceeded by basic vectors of smaller sum. For $m\ge14$ both optimizers have unique mode $\sqrt8$.

For each $a,C$ enumerate the multiplicities of the other small numerators. First subtract only the cross terms with $a$ and maximize each column independently for an upper bound. Discard any multiplicity that falls short even if all other columns attain their maxima. After subtracting the product remainders between the other columns, recursively add larger numerators if $G$ remains large enough. Each step can only decrease $G$. An assertion in the program verifies that even the preliminary upper bound rules out $a>3\sqrt d$. If $a$ itself is not small, no further copies may be added to the $C$ copies of $a$ already placed.

The final test requires only that the objective exceed the maximum from the six basic families at strictly smaller sums. The output is $(M,p,\text{set of numerators corresponding to modes})$. Candidates failing the minimum-sum test must still be removed.

~~~python
from math import isqrt
from collections import Counter
from itertools import product
def H(d,p):
    n,j=divmod(p,d)
    return d*n*(n-1)//2+n*j
def left(d,p):
    return max(H(e,isqrt((e*p*p-1)//d)) for e in (1,2,3,5,6,7))
def check(d):
    c=isqrt(8000000*d-1)+1
    def f(a,t):return t*a*(c-1000*a)-1000*t*(t-1)*(a*a%d)
    low=range(1,c//1000+1)
    K=isqrt(9*d)
    hit=set()
    def tail(z,p,v,b):
        if v<3500*d or (d==8 and p>36):return
        score=(v-c*p+1000*p*p)//(2000*d)
        if score>left(d,p) and (d!=8 or any(x%2 for x in z)):
            A=tuple(sorted(i for i,t in Counter(z).items() if t==C))
            hit.add((score,p,A))
        while v+f(b,1)>=3500*d:
            if z.count(b)<C:
                tail(z+(b,),p+b,v+f(b,1)-2000*sum(b*x%d for x in z),b)
            b+=1
    for a in range(1,15):
        if a<=K and a*a%d==0:continue
        B=[b for b in low if b!=a]
        for C in range(1,1+(36//a if d==8 else 72 if a*a%d else 150)):
            R=[[f(b,t)-2000*(a*b%d)*t*C for t in range(C+1)] for b in B]
            top=f(a,C)+sum(map(max,R))
            if top<3500*d:continue
            ranges=[[t for t,u in enumerate(r) if u>=max(r)+3500*d-top] for r in R]
            for ns in product(*ranges):
                p=a*C+sum(b*t for b,t in zip(B,ns))
                if d==8 and p>36:continue
                v=f(a,C)+sum(r[t] for r,t in zip(R,ns))
                v-=2000*sum((b*y%d)*t*u for i,(b,t) in enumerate(zip(B,ns))
                            for y,u in zip(B[:i],ns[:i]))
                if v<3500*d:continue
                assert a<=K
                z=(a,)*C+tuple(b for b,t in zip(B,ns) for _ in range(t))
                tail(z,p,v,1+max(low))
    print(d,sorted(hit))
for d in range(1,9):check(d)
assert all(4*m*m-4*m+4<=left(2,4*m) for m in range(5,14))
~~~

The largest target in the output is only 215. Comparing with the [table of minimum sums for small targets](../../../04-computations/exact-results-through-381.md) leaves 2 for $d=2$, the targets 7, 17, 18, 39 and 68 for $d=3$, the targets 60 and 160 for $d=4$, the target 215 for $d=5$, the targets 8 and 38 for $d=6$, and none for the other lattices. The [three optimizers outside the lattice](../01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md) also contribute $2/\sqrt3$ for target 17 and $5/\sqrt{20}$ for target 31.

### Finite checks for the remaining plateaus

The mode for target 213 is $15/\sqrt{105}$. The positive-offset targets below 381 are 37, 58, 67, 93, 137, 157, 211, 212, 261 and 277. Substituting the representatives of the [52 families](../../01-minimum-sum/minimum-sum-formula.md) gives the respective modes
```math
2,\sqrt3,3/2,\sqrt3,2,\sqrt5,\sqrt3,2,\sqrt3,2 .
```
Each optimizer above has a unique mode. Only target 212 has a second optimizer, obtained by splitting numerator 8 over denominator 6 equally into two copies of 4 without changing the mode.

For positive offsets with $T>28$ use the [complete list of optimizers at plateau right endpoints](../01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md). From the multiplicities of the remaining entries, a sum above 28 ensures that the main entry has strictly greater multiplicity than any of them, apart from the three candidates below. Write candidates as $(d,\text{list of numerators})$. The six basic families at smaller sums rule out every row.

| $d$ | Numerators | Objective | Maximum from the basic families at strictly smaller sums |
|---:|---|---:|---:|
| 80 | $20^{[7]},16^{[7]},10$ | 392 | 406 |
| 150 | $30^{[6]},25^{[7]},12$ | 410 | 420 |
| 150 | $30^{[7]},25^{[7]},12$ | 483 | 496 |

Splitting the last entry in half leaves the same exclusion in force. This proves the classification of possible modes and ties in the global theorem.

### The three first occurrences

It remains to establish the first occurrences of 3 as a mode. The classification has already restricted these to integer plateaus. First exclude the half-integer branch. The quantity $L$ in Section 3 satisfies the stronger bound $L\le(2\sqrt2-2)k-7/2$ directly by the inequality at the start of this section. Suppose 3 has highest multiplicity $C$. For $v=1$ we have $5C\le L+1$ and $2k-L\le6C+7$, since the nonintegers now contribute at most 7 in total. These bounds give $k<3$, which is impossible. For $v\ge2$ we have $7C\le L$, and every odd integer contributes nonpositively to $2k-L$, so $2k-L\le4C+16$. This gives $k\le15,\ C\le1$. At least four nonintegers are then distinct, so $\sum t(t-1)$ alone is at least 8. Adding the 7 for one copy of 3 exceeds $L$.

Equation (3) for integer optimizers is necessary on every integer plateau. In particular we need $J\ge2(k\bmod2)$. Using $\mathrm{left}(1,k)$ from this section's program, impose the following condition for $2\le k\le60$.
```math
3\bigl(\binom k2-\mathrm{left}(1,k)-1\bigr)\ge2k .
```
This leaves only $12,19,31,38,50,53,60$. The table for small targets gives actual maximum deficits of 7 and 13 for the first two plateaus, neither meeting the condition. For each remaining plateau, take the strict left limit row by row in the [offset table](../../01-minimum-sum/minimum-sum-formula.md).

| $k$ | 31 | 38 | 50 | 53 | 60 |
|---|---:|---:|---:|---:|---:|
| $F(k^-)$ | 443 | 676 | 1191 | 1336 | 1729 |
| Maximum $J$ | 1 | 2 | $-1$ | 17 | 0 |

For $k=38$ the value $J=2$ still does not allow 3 to be the unique mode. For $k=53$ a three-way tie requires at least $J=20$, as the parity constraint in (3) shows. Comparing with the three witnesses at the start of this section establishes the three first occurrences.

[Sampling optimizers](../04-asymptotics-and-sampling/multiplicity-of-the-mode.md) · [Minimum exceptions and number of distinct values](../../04-structure/simultaneous-constraints.md) · [Largest coordinates across all optimizers](../../06-random-sampling/largest-coordinate-of-a-random-optimizer.md)
