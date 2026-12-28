# A polynomial gap for nonoptimal ordinary demand graphs

Let $M\ge1$ be an integer and let $g=g(M)$ be the ordinary minimum sum
for $`\Phi(x)=\sum_{i<j}\lfloor x_i x_j\rfloor\ge M`$ over all finite
nonnegative lists. A record $h$ assigns nonnegative integer demands
$h_{ij}$ to pairs, with $`\sum_{i<j}h_{ij}\ge M`$. Write $t(h)$ for the
minimum sum subject to $`x_i x_j\ge h_{ij}`$. Ignore isolated vertices.

**Theorem.** For every such record, either $t(h)=g$ or
```math
t(h)\gt g+\frac{10^{-42}}{(g+1)^7}.                 \tag{1}
```
The constant is conservative. The proof uses the repository's finite
checks for the ordinary problem, with two short changes to interval
checks reproduced below. In particular it includes targets strictly
inside plateaus.

For the shifted problem use normalized thresholds
$a_j=(j-c)/(1-c)$ for $j\ge1$ and $a_0=0$. If
```math
0\lt c\le 10^{-42}(g+1)^{-8},                       \tag{2}
```
then every record of total demand at least $M$ met by a shifted
minimizer at target $M$ has $t(h)=g$. Indeed, the shifted minimum is
at most $g/\sqrt{1-c}\le g(1+c)$ by scaling, and is at least $t(h)$.
In particular $c\le10^{-140}$ suffices simultaneously for
$g\le10^{12}+1$. This reduction retains **all** records optimal at
zero, including subrecords of ordinary optimizers with surplus score.
Selecting among their shifted continuations is a separate problem.

## 1. Lifting a rounded list to every original demand

Write $W=g+1$, $L=2\sqrt W$, $\epsilon=10^{-42}W^{-7}$.
Suppose $x$ minimizes a record $h$ with $`g<T=\sum x_i\le g+\epsilon`$.
We will produce a realization of the same record of sum $g$.
Every list of sum at most $T$ and score at least $M$ has entries
below $L$. In fact $`M>\binom{\lceil g\rceil-1}2`$ by the construction
with ones, whence the sum of squares is at most $`T^2-2M<4W`$.
Existence and the tight-edge multiplier rule for a record follow from
the [logarithmic minimum argument](../stable-formula.md#2-why-an-arbitrary-number-of-coordinates-cannot-do-better).
The tight edges for $h$ are also integer-product edges of $x$.

Merge pairs of product below one by adding the entries, for any number
of steps. The resulting entries $v_P$ are sums over groups $P$ of
original indices. Every internal demand of a group vanishes. For
different groups set $`H_{PQ}=\sum_{i\in P,j\in Q}h_{ij}`$, so
$`H_{PQ}\le\lfloor v_Pv_Q\rfloor`$ and $`\sum_{P<Q}H_{PQ}\ge M`$.
We will obtain an ideal list $z$ with the following properties.

* $\sum z_P=g$ and $`z_Pz_Q\ge H_{PQ}`$.
* The positive rational squares $z_P^2$ have denominators at most
  $D=10^5$. Apart from one square class all entries are at most 16.
  Entries are in the same square class if their ratio is rational.

Usually $z$ will preserve even the full floors of the merged list.
First we show why these properties suffice, regardless of how much
score the merges gained.

The list $z$ minimizes the aggregate record $H$. Thus nonnegative
weights on pairs with $`z_Pz_Q=H_{PQ}>0`$ have incident sums $z_P$.
Putting $`r_P=v_P/z_P`$ gives
```math
T-g=\sum_{P\lt Q}\lambda_{PQ}(r_P+r_Q-2)
\ \ge\ \sum_P(\sqrt{v_P}-\sqrt{z_P})^2 ,
```
since $`r_Pr_Q\ge1`$ on weighted pairs. Thus
$`|v_P-z_P|\le2\sqrt{L\epsilon}`$. This bound holds for any such
balanced comparison with products at least the weighted products.

For each group $P$ choose one tight neighbor $Q$ and put
```math
s_i=\sum_{j\in Q}h_{ij},\qquad x_i'=s_i/z_Q
\quad(i\in P).
```
The new entries sum to $z_P$ in this group. Also
$`0\le x_i v_Q-s_i\le v_Pv_Q-z_Pz_Q\le4L\sqrt{L\epsilon}`$.
Since $z_Q\ge1/L$, we obtain
$`|x_i-x_i'|\le6L^2\sqrt{L\epsilon}`$. Each product changes by at most
$12L^3\sqrt{L\epsilon}$.

Suppose a demand $`b=h_{ij}>0`$ fails, with $Q,R$ the chosen neighbors
for the two groups. If $`z_Qz_R`$ is rational its denominator is at most
$D$, so $`b-x_i'x_j'\ge1/(DL^2)`$. Otherwise one of $Q,R$ belongs to
a class outside the designated one. The group that chose it belongs
to that same class, since their product is integral. Thus
$`z_Qz_R\le16L`$ and $b\le17L$, using the bound on $`|v_P-z_P|`$.
Subtracting squares gives
```math
b-x_i'x_j'=
\frac{b^2z_Q^2z_R^2-s_i^2s_j^2}{z_Q^2z_R^2(b+x_i'x_j')}
\ge\frac{1}{2\cdot10^4 D^2L^3}.
```
Both bounds exceed the possible change, since
$`24\cdot10^4D^2 L^{13/2}\sqrt\epsilon<1`$.
Consequently $x'$ realizes every original demand. This simultaneous
projection avoids a loss depending on the number of reverse splits.

## 2. Ordinary units close to their least offset

In Sections 2–4 take $M\ge382$, so $`T\ge g>28`$. We use the
[ordinary 52-family theorem](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md)
and its local results for each unit. Distinct prices in that table,
including plain lattice prices, cannot both lie in $`[g,T]`$.
Indeed each price is a nonnegative combination of at most two
squarefree radicals with coefficients in $\frac1{25200}\mathbb Z$.
The only mixed pairs are $\sqrt2,\sqrt5$ and $\sqrt3,\sqrt6$.
The field of two prices has degree at most eight, even for two
different mixed pairs since $\sqrt6=\sqrt2\sqrt3$. Multiplying a
nonzero difference by 25200 gives an algebraic integer. Each other
conjugate has magnitude at most $50400W$, so a nonzero difference is
at least $`25200^{-1}(50400W)^{-7}>\epsilon`$ by its norm.

Set
```math
B_d=\sum_i\lfloor\sqrt d\,x_i\rfloor,\qquad E_d=\sqrt d\,T-B_d,
\qquad (\rho_1,\dots,\rho_7)=(.915,1,.95,.829,2/3,7/15,1/4).
```
Suppose $`E_d<\rho_d`$, requiring also odd $B_4$ if $d=4$.
Put $`\Delta=\Phi(x)-H_d(B_d)`$, with
$H_d(dn+r)=d\binom n2+nr$ for $`0\le r<d`$.
The ordinary local tables give a construction with the same
numerator and offset $e\le E_d$ sufficient for $\Delta$, taking
$e=0$ for $\Delta\le0$. All required numerators are available
since $`T>28`$. For $d=1$ a positive increment is impossible here.
It would be one with offset at least $13/\sqrt5-5$, whereas the
row at 2 with offset $2/3$ would reach the target below $g$.
For odd $B_4$ a positive increment is read in the consolidated row
at 2. A nonpositive increment there is impossible since
$(B_4-1)/2$ ones already attain $`H_4(B_4)`$ below $g$.
The price $(B_d+e)/\sqrt d$ lies in $`[g,T]`$, so is $g$. Thus
```math
0\le E_d-e\le3\epsilon.                     \tag{3}
```

For $e=0$, round all $`\sqrt d\,x_i`$ down and divide by $\sqrt d$.
This preserves the floors since the change in each scaled product
is less than one and the new scaled product is integral. It gives
the list $z$ of Section 1 without merges. The same argument works
for $d=8$ whenever $E_8=\sqrt8(T-g)$.

For $`e>0`$ merge all pairs of product below one. In the scaled
coordinates $`t_P=\sqrt d\,v_P`$ this preserves $`B_d,E_d`$ since
$`E_d<1`$. It cannot reduce the ordinary score. We use the near-equality
calculation in [the quantitative tail proof, Section 4](quantitative-tails.md#4-quantitative-use-of-the-ordinary-local-tables)
with $\zeta=3\epsilon$ in place of $10^{-38}$. Here no main block
needs to be removed. For clarity, the inputs and resulting errors
are as follows.

* In rows $2,3,5$ use precisely the local cutoffs there, all still
  valid by (3). The required increment is the original $\Delta$,
  even if merging gained points. Entries deleted after merging use
  at most $\zeta$ fractional mass in total, since the reduced core
  still requires $e$. In row 3 the deletion test can change residue,
  but the first offset is at least $1/2$ in every residue and the
  second is possible only at residue zero. The rational carry
  estimates and the weighted AM-GM estimates there give ideal
  coordinates of the same integer parts, within $100\sqrt\zeta$
  each, with total offset exactly $e$. Restore deleted entries
  at their integer parts.
* For row 6 the only positive case is $e=2/5$, nonzero residue
  and increment two. In the no-$(2,5)$-carry estimate there,
  replace $10^{10}$ by $3W$ as a bound for the sum of small labels.
  The bound $`28+6\zeta W+.401^2<29`$ still forces the carry.
  The same conclusion on ideal coordinates follows. Row 7 has no
  positive case.
* In row 4 use the [ordinary row-4 check](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md)
  at $.334,.667$ for $\Delta=1,2$ respectively. After the allowed
  even-label deletions the core has one label $\Delta$ and $a$
  labels 3, with $a=2,4$ or $3,5$ respectively. All edges to the
  low entry must score $\Delta$. If the errors on the threes sum to
  $s$, the remaining error is at least
  $s+4\Delta/(3+s/a)-\Delta\ge\Delta/3+.7s$, counting the low
  entry and the threes together. Thus $s\le2\zeta$ and deleted
  errors total at most $\zeta$. Use $4\Delta/3$ for the low entry
  and integers elsewhere.

Divide the ideal coordinates by $\sqrt d$ to obtain $z$. Its sum is
$g$. Its squares have denominators below $D$ by the displayed local
cores, and all entries outside the class of $1/\sqrt d$ are below
five. No entry can round to zero because each merged entry has a
positive edge. No floor can decrease either. Indeed the product
change is at most $100(2L+1)\sqrt\zeta$, whereas the gap from an
ideal product to a strictly larger integer is at least
$`1/[D^2(2(L+1)^2+1)]`$ by subtracting squares. Thus Section 1 applies.

If only $`E_4<.829`$ with even $B_4$ remains, put $p=B_4/2$.
If $p\ge g$, price separation gives $p=g$ and rounding works again.
Otherwise $p$ ones cost less than $g$ and $`\Phi(x)>\binom p2`$.
The even-numerator argument in Section 3 of the 52-family proof
applies unchanged, giving a contradiction.

## 3. The integer boundary in the row at $\sqrt2$

We need the following extension of the [boundary lemma](../../../03-unrestricted-dimension/02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md#lemma-1-the-case-e_21-is-impossible).
Suppose $g=q/\sqrt2$, $q$ integral, and
$E_2=1+\eta$, where $\eta=\sqrt2(T-g)\le2\epsilon$.
In scaled coordinates $`t_i=\sqrt2\,x_i`$ the integer sum is $q-1$.
The last construction at numerator $q-1$ costs strictly less than
$g$, so the increment at this numerator must be at least
3 for even $q$ and 4 for odd $q$.

Merge pairs with $`t_i t_j<2`$ until none remain. A carry in the
integer parts leaves error $\eta$ and integer sum $q$, so direct
rounding and Section 1 finish the proof. Otherwise let $e_i$ denote
the new fractional parts. If any $e_i\ge1-\xi$, with
$\xi=1/(100W)$, round this entry up and all others down. Each change
is at most $\xi+\eta$. The scaled products change by less than one
since all entries are below $2W$, and the rounded products are
integers. This again gives Section 1 with sum $g$.

It remains to treat $`\max e_i<1-\xi`$. Delete entries with even
integer part when this does not decrease the increment, as in the
[ordinary row-2 proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md).
If the total error ever drops below one, its parity bounds already
contradict the required increment. Thus the final error is in
$`[1,1+\eta]`$. Write $b_i$ for the remaining integer parts, $n_h$
for the class counts and $m=\max b_i$. We verify that the unchanged
boundary computation covers this slightly enlarged range.

1. As before $n_0\le1$, $`n_0n_1=0`$ and $n_1\le2$ by the product
   condition and $`3\sqrt2>4+\eta`$. For $h=2,4$ take the least error
   $v$ in the class and select contributions totaling $K=1,3$
   respectively as in inequality (1) of the ordinary row-2 proof.
   Their neighbors $J$ satisfy
   $`2K\le h\sum_{j\in J} e_j+v\sum_{j\in J} t_j`$.
   Thus $v\ge\xi/W$ for $h=2$ and $v\ge1/(2W)$ for $h=4$.
   If $a$ selected neighbors have label $h$, expansion gives
   $`\displaystyle hn_h+(2K-h)/v \le 1+\sum_{j\in J}(b_j+h\mathbf1_{b_j=h}) -(n_h-a)v+(h+v)\eta/v .`$
   When $`n_h>K`$, the last two terms together are below $-v/2$,
   which also absorbs the error $2n_h\eta$ from using
   $2/v\ge2n_h/(1+\eta)$ for $h=4$. This gives the original strict
   bounds $`2n_2<1+\max(4,m)`$ and $`6n_4<1+3\max(8,m)`$.
   For $n_h\le K$ these are immediate. When $n_2=2$ and $m\le3$
   the displayed inequality still forces the selected neighbor
   to be the other 2.
2. Inequality (2) of that proof remains strict. Retain the negative
   term $-\sum e_i^2$ in the square expansion. In its right side
   the increase from replacing 1 by $1+\eta$ is at most
   $`2\eta\sum b_i+2((1+\eta)^2-1)+6n_3\eta<30W\eta`$.
   This is less than $\sum e_i^2\ge1/(2W)$ since after merging
   there are fewer than $2W$ entries. Thus the same multiplicity
   bounds and initial filters hold.
3. For $`b_i>b_j`$ the product increase above $`b_i b_j`$ is at most
   $`b_i(e_i+e_j)-\xi e_i`$. This is strictly below $b_i$ if
   $e_i\ge\xi/2$ since $`2W\eta<\xi^2/2`$, and otherwise
   $`e_i+e_j<1`$. For equal labels the increase is below $b_i+1$.
   Therefore both integer edge caps remain valid, and
   $\sum\lfloor256e_i\rfloor\le256$ as in the boundary calculation.

The two checks of the boundary lemma visit 37,330 and 13,405
interval nodes. They leave only six labels 3 for increment at least
3 and no pattern for increment at least 4.
Six threes have even sum, whereas $q-1$ is odd when 3 suffices.
This proves the desired reduction also at this boundary.

## 4. Covering the unclassified range

Now assume all $`E_d\ge\rho_d`$ for $1\le d\le7$. Put
$G_R=RT-T^2+2\Phi(x)$. The tight-edge estimate (2) of the
52-family proof applies to $x$, since it uses only the balanced
weights on integer-product edges. In particular $G_{\sqrt8}\le15.1$.
Use $`p=\lceil\sqrt2\,g\rceil-1`$ and $`u=\sqrt2\,T-p`$. The construction
at $p$ costs strictly less than $g$ and gives
```math
G_{\sqrt8}\ge\sqrt2(1-u)T+u+u^2/2\ge1.5-2T\epsilon ,
\qquad 0\lt u\le1+\sqrt2\epsilon .
```
For $T\ge31$ this forces $`u>.65`$. When $`u<1`$, we have
$E_2\ge1+u$ and $`E_8\ge2u-1>.3`$. When $u\ge1$ price separation
forces $g=(p+1)/\sqrt2$. Then $E_8=\sqrt8(T-g)$ permits direct
rounding, and $E_2=1+\sqrt2(T-g)$ was handled in Section 3.
Outside these two reductions, $u\ge1$ gives $E_8\ge1$ and $E_2\ge2$.

Consequently (3) and (4) of the 52-family proof apply, using the
same $G_{\sqrt8}$ upper bound alone for $`28<T<31`$. At $T\ge30000$
the left side of its (3) is at least
$`1.5-2T\epsilon+(T-31)/2000>15.1`$, impossible. For smaller $T$
use the interval program in Section 5 there, second block, through
the definition of $`\,\mathrm{check}`$. In that function replace
$\mathrm{floor52}(x)$ by $\mathrm{floor52}(x-2)$ and run

~~~python
assert check(28,41,1)=={381,382,383,444,535,786,787,788,789}
assert not check(41,30000,1)
~~~

The counts are 60,513 and 183,529 interval nodes. Indeed on every
enclosing interval $`[x/P,y/P]`$ one has $`(x-2)/P<g`$, since
$P=420000000$. Thus every score counted at that smaller price is
strictly below $M$. The required tail numerators are still available
at $28-2/P$. The program's upper bound uses $T$ itself.
Only the critical plateaus handled next can remain.

## 5. Small targets and the five critical plateaus

It remains to handle $1\le M\le381$ and the plateaus beginning at
$382,444,535,786,787$. Write $m$ for the plateau's left endpoint.
The sum $g=g(m)$ is unchanged and the merged score is at least $m$.
Merge until all products are at least one. Here $`T<42`$.

### Targets through 381

Use the [real interval verification](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/real-interval-proof-through-381.md)
with the same inputs. Indeed $\lfloor10^{10}T^2\rfloor$ is unchanged
from $g$. Through 380, $g^2$ has denominator at most 105. At 381,
$g^2=2539/5+102\sqrt{10}$ and the distance from the scaled square
to the next integer exceeds $10^{-14}$ by subtracting squares.
The scaled sum $\lfloor10^5T\rfloor$ is likewise unchanged.
These are the only budget inputs to the real interval routine.

For the following comparisons use the notation of
[the certificate checker](../../../lab/math_ai/theory/verify_unrestricted.py).
For $g=A/\sqrt d$ the dimension rejections in the function
$\mathrm{Stage.add}$ use $`n^2d>A^2`$ or $`2nmd>(n-1)A^2`$.
Any strict inequality has integer margin at least one, more than
the perturbation since $n\le28$, $d\le105$. If $n=g$, use the
all-ones reference vector and uniform weights $1/(n-1)$.
In the strict dual test an integer $J$ gives $10^{10}T\ge J$
and $`dJ^2>10^{20}A^2`$. This is impossible since
$`10^{20}d(T^2-g^2)<1`$. All other terminal certificates are
matchings along tight edges of a reference $z$ of sum $g$.
The denominators of $z_i^2$ are at most $`105\cdot28^2<D`$ by the
scales in the checker. The token matching supplies balanced weights
by dividing each match by twice the square root of the scaled
denominator parameter and forgetting orientation.

For every balanced reference here the merged entries satisfy its
weighted product bounds, so $`|v_P-z_P|\le2\sqrt{42\epsilon}`$
by Section 1. The change of any product is at most
$`4\cdot42\sqrt{42\epsilon}<1/(2\cdot42^2D^2)`$. Thus every merged
floor is preserved or increased by the reference, by subtracting
squares as before. At 213 and 381 the special regions already
force the full edge requirements, whose sums equal the target.
Use the [two balanced references at zero](../tailopt/small-shift-continuation.md#1-solving-the-two-demand-records-by-hand).
In every case the reference has score at least $M$, so its entries
are below $`L<16`$. Section 1 recovers the original record.

### The critical plateaus

Use the [pivot proof](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/five-critical-values.md)
and its notation, with $A=2m$ and $B=\sqrt{C/F}$. At 786 the
existing strict upper bounds on $g$ from that proof also hold for
$T$, since $`g<40.951398-\epsilon`$ by squaring. In particular an
anchor of squared sum at least 1678 is impossible because
$`T<40.951398<\sqrt{1678}`$. The same 183 regions remaining for
direct inspection force the full table, with the stated ideal vector of sum $g$.
On the other four plateaus $g=B$. We explain why the integer
partition stage is unchanged, then enlarge the sum interval in the
continuous stage.

The dimension and pivot bounds
```math
\frac{T^2}{T^2-A}\le n\le T,\qquad
n-1\le K\le A(1-A/T^2)
```
give the same integer ranges at $B$ and $B+\epsilon$. Indeed
$`28<B<41`$, $`B^2-A>50`$, the two rational functions have derivatives
of magnitude below $10^6$ there, and the endpoints at $B$ are
rational of denominator at most 5041 or the square root of such
a rational. The restriction when $`K>2(B-2)`$ also persists by
squaring. For the remaining entries $y_i$ of pivot labels $k_i$
use $`\tilde y_i=(1+\epsilon/B)y_i`$. Their mutual floors sum to
at least $m-K$ and they satisfy the original lower bounds
$`\tilde y_i\ge A k_i/(KB)`$. Moreover with
$R(b)=(b+\sqrt{b^2-4K})/2$ one has
```math
\sum\tilde y_i\le(1+\epsilon/B)R(B+\epsilon)\le R(B)+4\epsilon
```
since $K\le99$ and $`R'(b)<2`$ on this interval. Put $Z=CK^2$.
The integer $V$ used by the program is the floor plus one of
```math
ZR(B)^2=\frac{Z(C-2FK)+Z\sqrt{C(C-4FK)}}{2F}.
```
Its margin is at least $`1/[2F(2ZC+2F)]>10^{-14}`$ by subtracting
squares, since $F\le3$, $`Z<5\cdot10^7`$, $C\le5041$. Indeed
$(2FV-Z(C-2FK))^2-Z^2 C(C-4FK)$ is a strictly positive integer. Thus
$`Z(\sum\tilde y_i)^2<V`$. These are all the hypotheses needed for
the three integer partition filters. Only this step uses the
rescaled entries.

For the actual entries increase both $U$ and the padding by one
at the four single-radical targets. This includes the scaled sum
$`10^6\sqrt F\,T`$. The pivot bounds and interval losses use the
enlarged $U$. The reference test still compares with $C/F$, so we
need the following observation about its integer margin.

In the notation of the pivot proof, a successful reference test
excludes $`\sum_Jq_i\le\sum_Iq_i`$ whenever $I$ is nonempty.
Indeed its edge counting at each $`h>0`$ uses only the floor caps
and the allowed shortfall. Thus $`\sum_Jq_i-\sum_Iq_i`$ is nonnegative
for every $`h>0`$, and at least one whenever either set is nonempty.
Integrating gives
```math
\max_i|r_i-1|\le\sqrt d\,T-\sum q_i,\qquad
r_i=v_i/(q_i/\sqrt d).
```
Any reference strictly above $B$ is impossible, since the squared
price gap is at least $1/(Fd)$ and $d\le12$. Otherwise the right
side is at most $4\epsilon$ on the four single-radical plateaus.
The reference of sum $g$ therefore preserves every merged floor by
the product gap above. This proves the validity of the reference
test including its equality branches.

To reproduce the additional check, run the following in PowerShell 7
from the project root. The change is in memory only.

~~~powershell
$ErrorActionPreference='Stop'
$src=Get-Content -Raw -LiteralPath 'lab/native/PivotEqual.cs'
$src=$src.Replace('grid=M==786?', 'if(M!=786){U++;pad++;} grid=M==786?')
Add-Type -TypeDefinition $src -CompilerOptions @('/checked','/optimize+')
foreach($m in 382,444,535,787){[PivotEqual]::Run($m)}
~~~

| $m$ | Partitions | Interval nodes | Saved roots | Unresolved |
|---:|---:|---:|---:|---:|
| 382 | 15,343 | 1,018,482 | 83 | 0 |
| 444 | 11,119 | 1,128,268 | 269 | 0 |
| 535 | 22,852 | 1,930,508 | 177 | 0 |
| 787 | 156,628 | 29,028,802 | 443 | 0 |

The reference vector, including the mixed case at 786, now satisfies
the two requirements of Section 1. This finishes (1) for the
remaining plateaus and proves the theorem.
