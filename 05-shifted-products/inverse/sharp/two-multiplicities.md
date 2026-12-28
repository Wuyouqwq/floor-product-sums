# Thirty families with two free multiplicities

Use normalized coordinates, $`0<c<1`$, $f(v)=\lfloor(1-c)v+c\rfloor$,
$a_i=(i-c)/(1-c)$, $`Q_d=\sqrt{a_d}`$ and $C(k)=\binom k2$.
At budget $S=k+u$, $k=\lfloor S\rfloor$, maximize
$`\sum_{i<j}f(y_i y_j)`$ over finite nonnegative lists of sum at most $S$.
Ignore permutations and zeros. A family is
```math
Y\cup x^{[n]}\cup y^{[m]},\qquad n,m\ge0
```
with independent integer multiplicities. The two positive values and the
finite multiset $Y$ may depend arbitrarily on $c$. A cover must supply at
least one maximizer at each budget in its domain.

**Theorem.** Put $K=10^{12}$. On $k\ge K$, thirty families suffice for
every shift. For every sufficiently small positive shift, thirty are
necessary. The same assertion holds with any larger **fixed** cutoff.
On the union of $k\ge K$ and $k\le8$ the corresponding number is **35**.
Adding the single budget where the score first reaches at least 213
raises this number to **36**. In particular an all-budget cover needs
at least 36 families for every sufficiently small positive shift.
The [all-target theorem](../closure.md) covers this middle range as well for sufficiently small shifts. Allowing a cutoff depending
on $c$ would change the question.

## 1. A cover

We use the [uniform catalogue](../stability/uniform-catalogue.md),
its [explicit cutoff](../maxgain/first-anchor.md) with [the remaining cases](../maxgain/mixed-rescaling.md) and the
[integer menu](../cert/integer-menu.md). If $c\ge(6-2\sqrt2)/K$,
all large budgets are [stable](../stable-formula.md). Use ones and at
most two fixed exceptional tails, one for each active jump. This takes
at most three families. For the remaining shifts use the following table.
Write $`h_d=a_{d-1}/Q_d`$, $`l_d=1/h_d`$, $`\rho=a_2/Q_5`$,
$`\sigma=a_3/Q_5`$ and $`x=\sqrt{a_3/a_2}`$. Each option in the last
column is a separate fixed multiset.

| Free values | Fixed multisets |
|---|---|
| $1,Q_5$ | $\varnothing$ or $(\sigma)$ |
| $`Q_2,Q_5`$ | $\varnothing$ or $(\rho)$ |
| $`Q_3,h_3`$ | $(l_3)$ |
| $Q_3,x$ | $`(1/x,\sqrt{a_2a_3})`$ |
| $`Q_4,h_4`$ | $(l_4)$ or $`(l_4,l_4)`$ |
| $`Q_5,h_5`$ | $(l_5)$ or $`(l_5,l_5)`$ |
| $`Q_6,h_6`$ | $`(l_6,l_6)`$ |

These eleven families include the three stable choices and all 28
positive-offset tails. The second line works in both directions.
For the other nineteen families let a digit $i$ denote $`a_i/Q_d`$.
An entry $i:W$ allows arbitrary numbers of $Q_d$ and digit $i$,
with fixed word $W$. A dash denotes the empty word.

| $d$ | Ten families with free digit 1 | Nine additional families |
|---:|---|---|
| 2 | 1:– | |
| 3 | 1:– | |
| 5 | 1:–, 1:23 | |
| 6 | 1:–, 1:23, 1:223 | 2:33334, 2:3334, 4:233, 2:333, 4:2233 |
| 7 | 1:–, 1:24, 1:224 | 4:22, 3:5, 4:222, 4:2 |

Here are details verifying the integer cover and preparing the lower
bound. For index $M$ put $X=dS/Q_d$ and
```math
Y_0=\max\{0,(M-X)(d-c)/(c(d-1))\},\quad
N=\min\{j\ge Y_0:j\equiv M\bmod d\},\quad
R=(M-N)/d,\quad H=\lfloor(d-1)(N-Y_0)/d\rfloor .
```
Only $N\le M$ matters. A complete digit word $I$, including its ones,
has $\sum I=N+md$ and $R-m$ main entries. Its cost in units of $Q_d/d$
and its score are
```math
M-\frac{cW}{d-c},\qquad D(N)+B,\qquad
W=\sum_{i\in I}(d-i),\quad D(N)=dC(R)+RN,\quad
B=\sum_{s\lt t}\left\lfloor\frac{I_s I_t}{d}\right\rfloor-mN-dC(m).
\tag{1}
```
Here $0\le m\le R$ for feasible words by minimality of $N$. For these
tiny shifts the internal floors follow by substitution for all digits.
At the first price of slack $H$, $W=(d-1)N-dH$ and $`m=|I|+H-N`$.

The ten families cover the menu for $d=2,3,5$, the zero bonus and the
fallback choices. For $d=6,7$ and $N=0,1,2$ use the last word in
row $N+d$ of the table below. It is available by slack $d-2$ in
that row, so its $W\ge(d-1)(N+d)-d(d-2)=(d-1)N+d$ makes it cheaper
even than the first price for $N$. Its bonuses $2,2,3$ give exactly
the former scores because $D(N+d)=D(N)-N$. For $3\le N\le10$ the
table gives one word at every positive bonus increase. Each triple
means $(H,B,I)$. A plus sign denotes padding the word with ones to
digit sum $N$.

| $N$ | $d=6$ | $d=7$ |
|---:|---|---|
| 3 | (0,1,23334) | (0,1,33335) |
| 4 | (1,1,2233) | (1,1,24444) |
| 5 | (1,1,223334) | (2,1,2244) |
| 6 | (2,1,233334), (3,2,2334) | (2,1,224444) |
| 7 | (2,1,2223334), (3,2,22333) | (3,1,22244), (4,2,2444) |
| 8 | (3,2,2233334), (4,3,22334) | (3,1,2224444), (4,2,244444) |
| 9 | (3,1,23+), (4,3,222333) | (4,2,3333335), (5,3,22444) |
| 10 | (3,1,23+), (4,3,22233334) | (4,1,24+), (5,3,2244444) |

Substitution in (1) verifies the words, including the alternatives
to the menu witnesses. For $N\ge11$ the fallback suffices.

**Finite indices.** The nineteen families attain the maximum of the
38 profiles at any feasible index for $d=2,3,5$ and at every feasible
$M\ge18$ for $d=6,7$, throughout $`0<c<2/3`$. For the two alternative
words 233334 and 244444, the minimum over their pairs of the threshold
$dr/((d-i)(d-j)+r)$, $r=d-(ij\bmod d)$, is $3/2$ and $2$ respectively.
Thus the [integer menu's floor test](../cert/integer-menu.md) applies
to these words as well as the original profiles. In row 5 the
word 23 at $N=0$ is used only if $R\ge1$. In rows 6 and 7, $N\ge11$
needs only $m=0$. If $N\le10$, then $`M-N\ge8>d`$ gives $R\ge2$.
All words in the table have $m\le2$. The replacements at $N=0,1,2$
use $m=2$ relative to the original $N$ except for 244444 at $d=7$,
$N=1$, which needs $m=3$. There $M\equiv1\bmod7$ forces $M\ge22$.

In particular for $k\ge28$ both catalogue indices $\lfloor X\rfloor$
and $\lfloor X\rfloor+1$ satisfy the bound, since in rows 6 and 7
we have $`X>kd/\sqrt{3d-2}\ge42`$. Even if other indices are
allowed, every profile scoring at least $C(k)$ has
$M^2\ge d k(k-1)$, by bounding each edge by the product of its labels
divided by $d$ with main label $d$. This already gives $M\ge18$ for
these two rows at $k\ge8$. For $c\ge2/3$ and $k\ge28$ the stable
formula gives the baseline alone. The finite substitution concerns
the profile maximum and does not assert catalogue completeness below $K$.

## 2. Budgets forcing a specified row

We explain why selecting one convenient catalogue witness cannot
artificially inflate the lower bound. The following argument controls
**every** optimizer at the test prices. Write
```math
{\cal D}=\{2,3,5,6,7\},\qquad
\tau_d(\lambda)=(\sqrt d-1)/2+\lambda(1-1/d)/2,\qquad
X_d(S)=dS/Q_d.
```
For $d\in{\cal D}$ we prescribe an index $M$ modulo $d$ and either
an integer price from (1) or a positive-offset tail $Y$ with
$`b_Y=\sum_{y\in Y}f(Q_d y)`$ and $M\equiv b_Y\bmod d$. In the latter
case take the exact budget $`(M-b_Y)Q_d/d+\sum Y`$. Thus
$`X_d(S)=M+E_0+o(1)`$, with $`E_0=\sqrt d\sum Y(0)-b_Y`$ for a fixed tail
and $E_0=0$ for integer words below, where $N=O(c^{-1/4})$.

For every sufficiently small $`c>0`$ these prescriptions can be met with
```math
.001\lt ck\lt .002,\qquad |u-.905|\lt .0005,\qquad
.995\lt \{X_j(S)\}\lt .999\quad(j\in{\cal D}\setminus\{d\}).
\tag{2}
```
Indeed, at $k+.905$ require the chosen coordinate modulo $d$ to be
within $10^{-4}$ of the prescribed price modulo $d$ and the others
modulo 1 within $10^{-4}$ of $.997$. Adjust the budget to the exact
price. The limiting rotation steps $\sqrt j$ are rationally independent
together with 1, also after dividing one step by $d$. A finite prefix
of their orbit is a sufficiently fine net for every translate. On
any block of this fixed length the actual steps $j/Q_j$ converge to
these steps, with arbitrary initial translation. This proves (2) and
permits any fixed number of repetitions in widely separated blocks.

For $d=4$ take odd $k$, $M=2k+1$ and $`Y=(h_4^{[j+1]},l_4^{[j]})`$
for $j=1,2$. At its exact price
```math
u=1/2+j/6+3ck/8+o(1).
```
Require only the $ck$ and other-row conditions of (2), now for all
five irrational rows. The same net argument works on odd $k$ because
increasing $k$ by two increases the exact price by $Q_4$.

Here are the positive-offset tests. The notation and the ordering at
each residue are those of the [seven-row table](../seven-rows.md).

| $d$ | Tail | Residue | Bonus over $H_d(M)$ |
|---:|---|---|---|
| 2 | $`(Q_5^{[3]},\rho)`$ or $`(Q_5^{[6]})`$ | 0, 0 | 1, 3 |
| 3 | $`(l_3,h_3^{[2]})`$ or $`(1/x,x^{[2]},\sqrt{a_2a_3})`$ | 2, 0 | 1, 2 |
| 4 | $`(l_4^{[j]},h_4^{[j+1]})`$ | 3 | $j=1,2$ |
| 5 | $`(l_5,h_5^{[2]})`$ or $`(l_5^{[2]},h_5^{[4]})`$ | 4, 3 | 1, 2 |
| 6 | $`(l_6^{[2]},h_6^{[3]})`$ | 5 | 2 |

For $d\in{\cal D}$ each test, including the integer ones below, scores
```math
C(k)+k\bigl(u-\tau_d(ck)-E_0/\sqrt d+o(1)\bigr).
```
Indeed $`H_d(M)=[M(M-d)+r(d-r)]/(2d)`$ with $r=M\bmod d$, and the
integer correction is $O(1+N^2)=o(k)$. In all tests
$`\tau_d(ck)+E_0/\sqrt d<.900`$. The largest offset in row 2 is
$6\sqrt{10}-18$, and in row 3 it is $7\sqrt2-9$. Every other irrational
row has $`\tau_j(ck)+\{X_j\}/\sqrt j>.909`$. For row 4 our two test
scores $C(k)+j$ strictly beat the stable term, which gives $C(k)+j-1$.

To justify the exclusions, take any sequence of minimum-sum maximizers
as $c\downarrow0$. Sections 2–4 of the uniform catalogue apply verbatim
to a minimum-sum maximizer beating the stable term. Integer support
gives no linear gain, and concentration at 1 or a mixture of 1 and 2
cannot beat the stable term. For a pure limit $\sqrt j$, write $n$ for
the exact main count, $M'=jn+\sum b_i$ with $`b_i=f(Q_j y_i)`$ on the
remaining entries, and $`E=\sum(Q_j y_i-b_i)\ge0`$. Those sections give
```math
M'+E\le X_j(S)+o(1),\qquad B_{\rm total}\le H_j(M')+o(k).
```
Consequently the other irrational rows cannot even reach $C(k)$,
and the designated row must have $M'=M$ since losing one index costs
order $k$. For row 4 the same conclusion follows from $M'=2k+1$ in
Section 4. This subsequence argument is uniform over the indicated
test prices for all sufficiently small $c$.

Writing $V=o(k)$ for the sum of the remaining entries, we now have,
also for $d=4$,
```math
E\le X_d(S)-M+(a_d-d)V/Q_d=E_0+o(1),
```
since $M+E=dn+Q_d V$ and $ck$ is bounded. At an integer test
necessarily $E\to0$. The splitting argument of
Section 4 preserves or increases score and strictly saves cost for
every class $`b>d`$ since $`a_{dh+r}>ha_d+a_r`$ for $`dh+r>d`$ and
$`0\le r<d`$ (put $a_0=0$). It also saves cost at any off-threshold
entry. Hence every minimum-sum optimizer is a digit word.

For the nine positive-offset tests, in table order, the values of
$E_0$ are
```math
\frac{17\sqrt{10}}5-10,\quad 6\sqrt{10}-18,\quad
\frac12,\quad 7\sqrt2-9,\quad \frac13,\quad \frac23,\quad
\frac14,\quad \frac12,\quad \frac25.
```
These are strictly below the respective cutoffs $1,.95,.829,2/3,7/15$
in the [ordinary local theorems listed in Section 5](../stability/uniform-catalogue.md).
Use $n$ copies of $d$ and the tail $`t_i=Q_d y_i`$, scoring a pair by
$`\lfloor t_i t_j/d\rfloor`$. Since $`E<1`$, the integer parts still sum
to $M$. Every edge scores at least as much as before, since
$Q_d^2\ge d$ and $f(v)\le\lfloor v\rfloor$. Thus the ordinary score
is at least the actual score, which is at least $H_d(M)+\Delta$ for
the tested bonus $\Delta$. At the indicated residue the local tables
give minimum error exactly $E_0$ for this bonus. The next bonus is
impossible or requires a strictly larger error. Consequently
$`E\to E_0>0`$, both bonuses equal $\Delta$ for all sufficiently small
$c$, and every edge retains its score.

Section 4 of the catalogue now bounds the tail size and entries.
Pass to a convergent subsequence with fixed tail labels and scores.
Every tail entry has a scoring neighbor, so its limit is positive.
Since $`E_0<1`$, all integer parts persist. No ordinary score can
drop in the limit, and none can rise by the same local tables.
Thus Section 5 classifies the ordinary equality cases and
minimizes the shifted cost for their edge demands. Equality in cost
is mandatory. In row 2 pairwise AM-GM forces
every high entry to equal $Q_5$ and the low, if present, to equal
$\rho$. At bonus 3 no missing edge is possible. In the exceptional
row 3 graph the sum is strictly convex in logarithmic coordinates,
so the displayed minimizer is unique. In the remaining graphs the
strictly increasing bound $R'+a j/R'$ for $a$ highs of total $R'$
and $j$ unit lows forces $R'=ah_d$, then each low equals $l_d$.
A single double low is strictly dearer since $`a_2>2`$. The two
redundant high counts in Section 5 are strictly dearer as well.
For row 4 see also the [equality argument](../maxgain/integer-catalogue.md)
at the end of Section 4 there. The ordered table at the selected
residues now gives exactly the indicated tails, since every cheaper
choice has lower bonus and every higher bonus costs more.

In particular these positive-offset prices use the entire budget.
The same holds for the integer tests in Section 3, by the strict
score jumps verified there. Thus **all** optimizers at the tests
have minimum sum, so the conclusions cover arbitrary competing families.

## 3. The forced integer words

For the tests below $N\ge3$ and $0\le H\le d-2$. Prescribe
$M\equiv N\bmod d$ and $X_d(S)=M-c((d-1)N-dH)/(d-c)$.
Moving to a smaller budget at this index either lowers the slack
or moves to $N+d$ or beyond. In the latter case $D$ drops by at
least $N$ and the bonus is at most 3 by the integer menu. This is
strictly worse in every test. In the former case the menu gives
a strict score drop at every selected positive $H$. Formula (1)
therefore holds with exact weight $W=(d-1)N-dH$ for all optimizers.

First let $N$ tend to infinity on the scale $c^{-1/4}$. Use the
following tests, listing only the nonunit part of the word.

| $d$ | $H=0$ | Further $(H,B,\text{word})$ |
|---:|---|---|
| 2, 3 | empty | |
| 5 | empty | (3,1,23) |
| 6 | empty | (3,1,23), (4,2,223) |
| 7 | empty | (4,1,24 or 33), (5,2,224) |

To see that these are exhaustive, the strict quadratic estimate in
Section 6 of the uniform catalogue bounds the number of nonunit digits
by 34. Above this bound replacement by ones and main entries strictly
increases score at no additional cost. Their internal score is then
bounded, and ones have no internal edges. Thus $B\ge0$ in (1) forces
$m=0$ for large $N$. The nonunit digits satisfy $\sum(i-1)=H$.
Partitioning $H\le5$ and testing (1) gives exactly the table.

Next use the following bounded tests. Every complete word is given,
including alternatives with the same price and score.

| $d$ | $(N,H,B)$ | All words |
|---:|---|---|
| 6 | (3,0,1) | 23334 |
| 6 | (4,1,1) | 23344 or 2233 |
| 6 | (6,3,2) | 2334 |
| 6 | (7,2,1) | 2223334 |
| 6 | (7,3,2) | 233344 or 22333 |
| 6 | (8,3,2) | 2233334 |
| 6 | (8,4,3) | 22334 |
| 6 | (9,4,3) | 2233344 or 222333 |
| 6 | (10,4,3) | 22233334 |
| 7 | (3,0,1) | 33335 |
| 7 | (4,1,1) | 24444 |
| 7 | (7,3,1) | 22244 |
| 7 | (9,5,3) | 22444 |

The following finite check partitions the exact weight into parts
$d-i$. It also counts the most rows one can meet while varying a
single digit multiplicity and keeping the rest fixed.

~~~python
from itertools import combinations
from collections import Counter

def words(d, w, lo=1):
    if w == 0:
        yield ()
    for i in range(max(lo, d-w), d):
        for tail in words(d, w-d+i, i):
            yield (i,) + tail

tests = {
    6: [(3,0,1),(4,1,1),(6,3,2),(7,2,1),(7,3,2),
        (8,3,2),(8,4,3),(9,4,3),(10,4,3)],
    7: [(3,0,1),(4,1,1),(7,3,1),(9,5,3)]}
for d, rows in tests.items():
    counts = Counter()
    for N,H,B in rows:
        options = set()
        for I in words(d, (d-1)*N-d*H):
            m = len(I)+H-N
            z = sum(i*j//d for i,j in combinations(I,2))
            if m >= 0 and z-m*N-d*m*(m-1)//2 == B:
                print(d,N,H,''.join(map(str,I)))
                for i in range(1,d):
                    options.add((i,tuple(j for j in I if j != i)))
        assert options
        counts.update(options)
    assert max(counts.values()) == (2 if d == 6 else 1)
~~~

## 4. Counting families

For each test take 50 repetitions as in Section 2 at the same shift,
with disjoint ranges of possible main counts. In the growing-$N$
tests vary $N$ in steps of $d$, also giving distinct counts of ones
in the digit word. The alternative 24 or 33 has the same digit sum.
For the stable row use 50 large integers $k$ with $ck\ge4$, at $u=0$
and at $u=2Q_5+\sigma-5$. The unique choices are pure ones and
ones with $`(Q_5,Q_5,\sigma)`$ by the
[stable minimum-cost tables](../tailopt/stable-components.md).
Indeed at small positive $c$ every other first-gain price is strictly
higher, as seen already at $c=0$ by taking the limits of those prices.

In any cover with fewer than 50 families, for each test some family
must serve at least two repetitions. It must have $Q_d$ as a free
value, since a fixed main count would serve at most one. In each
growing-$N$ test it must also have $1/Q_d$ free. Erasing the two
free values leaves a fixed multiset. Hence the ten growing-$N$
tests require ten different families, including the choice between
24 and 33 in row 7.

Within one row, two bounded tails can share a family with free $Q_d$
only if their multiplicities differ at at most one other value.
The nine bounded tests of row 6 therefore require at least five
families and the four of row 7 require four, by the check above.
None can use a growing-$N$ family since their words after erasing
ones differ from every possible fixed word in that row.

The nine positive-offset tests and two stable tests require eleven
more. In each row the two selected tails, when both present, differ
in at least two multiplicities. In row 6 the positive-offset tail
contains both $l_6$ and digit 5, absent from all bounded integer tests.
Erasing digit 1 also separates every positive-offset tail from the
growing-$N$ fixed words.

For clarity, no identifications across rows reduce these counts.
A family serving two repeated tests in different rows would have
to use both main values as its free values. The growing-$N$ tests
already require a reciprocal. For the bounded tests erase both main
values and compare the displayed multisets. The only other main
value appearing in a tested tail is $Q_5$ in rows 1 and 2, and
both row 5 tests retain $`l_5,h_5`$. All remaining comparisons give
different multisets. These exact distinctions hold for small
positive $c$ even when limits coincide. To check them, square the
coordinates and factor into $`a_i=(i-1)a_2-(i-2)`$ for $i\ge2$.
Distinct factors have distinct roots, so different exponent vectors
can agree only at isolated shifts. In total the lower bound is
```math
10+5+4+11=30.
```

## 5. Five further families at small budgets

Use the [first seven intervals](../nearcritical/small-budgets.md)
and the [next two](../plusone/early-jumps.md). For small positive
$c$ all their prices can be attained by the families above except
for five unique minimizers, at targets $2,8,11,17,31$. For the
first target the list is $(\sqrt2,1/\sqrt2,1/\sqrt2)$.
A double edge would cost at least $`2Q_2>2\sqrt2`$, disjoint unit
edges cost at least 4, and two incident unit edges give the stated
unique minimum by AM-GM. For the others put $a=a_2$ and use
```math
((a/y)^{[p]},y^{[r]},(1/y)^{[\ell]}),\qquad
y^2=(pa+\ell)/r,\qquad
(p,r,\ell)=(1,2,1),(1,2,2),(1,3,2),(2,4,1)
```
respectively. At each price uniqueness and attainment of the maximum
follow from the cited small-interval results. For $k=4$ the first
price uses $`2Q_3+2/Q_3`$ at small shifts. Thus five extra fixed lists
suffice. For $c\ge(6-2\sqrt2)/K$ even a separate family per active
small-interval threshold, together with the stable families, takes
fewer than 35.

The five supports are pairwise disjoint and disjoint from every
coordinate of every forced large-budget test for sufficiently small
positive shifts. Indeed the four asymmetric squared supports use
$y^2,1/y^2,a^2/y^2$, with a negative zero or pole. The only shared
negative root occurs for the two choices proportional to $a+2$,
whose different constants distinguish the functions. The large
tests have only nonnegative zeros and poles and their only constant
squared value is 1. The binary squared support $`\{2,1/2\}`$ is
therefore separate too. A family meeting two disjoint supports must
have empty fixed multiset, so their union can contain at most two
values. This rules out sharing any of the five families with one
another or with any family counted in Section 4. Hence the combined
lower bound is 35.

## 6. A thirty-sixth family at 213

Let $T_c$ be the least normalized budget at which a score of at least
213 is possible. For sufficiently small positive $c$, the
[continuation theorem](../tailopt/small-shift-continuation.md) gives
the unique maximizer at $T_c$, with score exactly 213. In normalized
coordinates it is
```math
(x^{[7]},y^{[4]},z),\qquad
x^2=\frac{a_3a_5}{a_7},\quad
y^2=\frac{a_3a_7}{a_5},\quad
z^2=\frac{a_5a_7}{a_3}.
```
Here $T_c=7x+4y+z$ lies in $(21,22)$ since $T_0^2=7168/15$.

As rational functions of $a=a_2$, each of these three squares has
two distinct simple positive zeros and one simple positive pole.
No square in the tests of Sections 2–5 has this pattern. In the
large-budget tests the only square with two distinct simple zeros
is $`a_2a_3`$, which has no pole. The five small-budget tests use
constants or functions with a negative zero or pole. Hence the
three values are disjoint from every earlier test support for all
sufficiently small positive $c$, by the finite comparison in Section 4.

Any family supplying the three distinct values at $T_c$ must have
a nonempty fixed multiset. It therefore serves none of the tests
forcing the first 35 families. Conversely, the fixed entry $z$ and
free values $x,y$ suffice at this additional budget. For any other
shift one extra family still suffices by fixing a maximizer at $T_c$.
This proves the claim on the enlarged domain.
