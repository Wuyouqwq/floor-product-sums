# Transferring the ordinary main entry two

Let $k\ge35$, $`0<c\le1/8`$, $\delta=c/(1-c)$,
$a_i=i+(i-1)\delta$, $Q=\sqrt{a_4}$ and $C(k)=\binom k2$.
Consider **any** normalized minimum-sum list $y$ for target
$M=C(k)+j_0$, $1\le j_0\le k$, omitting zeros. Write $T=\sum y_i$.
Fix all its positive demands $`m_{il}=\lfloor(1-c)y_i y_l+c\rfloor`$.
Let $x$ be the ordinary minimum-sum realization of those demands,
so $`x_i x_l\ge m_{il}`$ on the same edges.

**Theorem.** Suppose
```math
\sum_i\lfloor x_i\rfloor\le k-1,\qquad
\sum_i\lfloor2x_i\rfloor=2k+1,\qquad
E=\sum_i\{2x_i\}\lt 0.829 .
```
Then $j_0=1$ or $2$ and $y$ is exactly the row 4 list of the
[candidate rule](../sharp/one-table.md). Put $h=a_3/Q$ and
for $j=1,2$ define
```math
a=\begin{cases}j+1& k\ \text{odd},\\ j+3& k\ \text{even},\end{cases}
\qquad n=(2k+1-3a-j)/4,\qquad
Y_j=(Q^{[n]},h^{[a]},(1/h)^{[j]}).
```
The conclusion is $`y=Y_{j_0}`$ up to order, including at a tie.
It requires no prescribed multiplicity of the ordinary value two.

## 1. The cost of small demands

Write $t=\sum x_i=k+(1+E)/2$, $`2x_i=b_i+e_i`$ with $b_i$ integral
and $`0\le e_i<1`$, and $`n_s=\#\{i:b_i=s\}`$. The ordinary score
$`\Phi=\sum_{i<l}\lfloor x_i x_l\rfloor`$ dominates the actual
shifted score $B=C(k)+j$. By the
[ordinary main-entry theorem](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md),
```math
1\le j_0\le j\le \Phi-C(k)\le2 .
```

Use [tight-edge weights](../finite-method.md) $\lambda_{il}$
at the ordinary minimum $x$. They sum to $x_i$ at vertex $i$ and
are supported on $`x_i x_l=m_{il}`$. On such an edge the ratios
$`y_i/x_i,y_l/x_l`$ have product at least $a_m/m$ for $m=m_{il}$.
Summing AM–GM with these weights gives
```math
T\ge2\sum_{i\lt l}\lambda_{il}\sqrt{a_m/m}
\ge \tfrac Q2 t-\delta D,\qquad
D=\sum_{m\lt 4}\lambda_{il}(1/m-1/4), \tag{1}
```
where $m=m_{il}$ in both sums and only tight positive demands enter. Indeed the
difference of the squared factors $Q^2/4-a_m/m$ is
$\delta(1/m-1/4)$ and both factors are at least one.

Per unit of weight allow $3/4$ on labels zero and one, $3/8$
on two, $1/12$ on three and zero above three. The allowances
cover $1/m-1/4$ on every edge of demand below four. Without
a label below two, demand one requires two twos. Without a label
below three, demand below four must be three and needs a three.
Consequently
```math
D\le\tfrac38(n_1+n_2+E)+n_3/8 .
```

Here are bounds **before** any ordinary reductions.

* We have $n_1\le7-2j$. Merging $4-j$ disjoint pairs of ones
  would gain at least $\binom{4-j}2$ between the merged vertices
  alone, violating the ordinary bound of two. The sum of the
  parts is preserved since $`E<1`$.
* After reduction in the ordinary proof the largest label is
  at most twelve, with at most five twos and two fours.
  Its inequality (4) bounds the contribution from classes other
  than three by $`1+5+5(7.32)+2(6.64)+13<69`$. The contribution
  from $l$ threes is at most $l(9-l)$, so $l\le13$.
  An odd part at least five cannot merge with a positive part,
  and deletions remove only even parts. Thus every original odd
  part is at most eleven. A three can disappear only by merging
  with a one, so $`n_3\le13+n_1`$.
* We claim $n_2\le2-j+k/7$. The number $J$ of odd parts is at
  least three by the hypothesis on $\sum\lfloor x_i\rfloor$.
  Take a two with least error $v$ among $L$ twos. If all its
  ordinary scores against parts $b$ are $\lfloor b/2\rfloor$,
  deleting it increases the gain over the new baseline by
  $(J-1)/2\ge1$. Repeat this test, which preserves $J$.
  At most $2-j$ such deletions are possible.

  If $L\ge6$ twos remain, an increased score must involve a
  different class $b$ since two twos score one. Their product
  in the doubled coordinates increases over $2b$ by at most
  $`\displaystyle (2+v)(E-Lv)+bv .`$
  For odd $b\le11$ this is below two since $`2L>11+E`$.
  For even $b$ it must reach four. Since
  $`b\le2\sqrt{t^2-2\Phi}<\sqrt{12k}`$, the upper bound is
  at most $\max(2E,(b+E)E/L)$ by $0\le v\le E/L$.
  Thus $`L\le0.829(\sqrt{12k}+0.829)/4<k/7`$. Also $5\le k/7$,
  proving the claim.

Substitution gives $`D<0.192k`$ for $j=1$ and $`D<0.152k`$ for
$j=2$. In the latter case the same bounds give
$`D-1.1<0.121k`$ by retaining the term $3k/56$ before rounding.

## 2. Two price comparisons

The displayed $Y_j$ scores $C(k)+j$ by direct substitution.
Its price $T_j$ therefore satisfies
```math
T\le T_j=\frac Q2\left(k+\frac{1+j/3}{2}\right)-\delta H_j,\qquad
H_j=\frac{a}{4Q}+\frac{2jQ}{3a_3}.
```
In particular $`H_2>1.1`$. With (1) we obtain
```math
\frac Q4(E-j/3)\le\delta(D-H_j),\qquad
2T\ge2k+1+E+\delta(0.73k-2D), \tag{2}
```
using $`Q-2=3\delta/(Q+2)>0.73\delta`$.

If $j=1$ and $E\ge0.58$, the pair of $\sqrt{a_2}$'s padded
by ones gives $2T\le2k+1.657+1.415\delta$. Hence
$`k\delta\le0.077/(0.346-1.415/35)<0.253`$.
But then $`\delta D<0.049`$, contradicting the first bound in (2).
If $j=2$ and $E\ge0.80$, the bound $T\le k+1$ gives
$`k\delta\le0.20/0.426<0.47`$, whence
$`\delta(D-H_2)<0.057<1/15`$, again impossible.

## 3. Equality in the shifted problem

The [ordinary reverse reductions](../maxgain/integer-upgrade.md#2-the-ordinary-comparison-at-main-entry-two)
apply at the strict cutoffs just proved. They use only $E$ and
the ordinary gain. There are no isolated vertices since the
shifted list is minimal. For $j=1$ the bound $`E<0.58<2/3`$
excludes ordinary gain two, and for $j=2$ the universal upper
bound of two suffices. Hence $\Phi=B$, so all ordinary pair
scores equal their shifted demands. The labels are $n$ fours,
$a$ threes, and either one part $j$ or two ones for $j=2$.
The counts follow from the residue of $2k+1$ modulo four.
Every pair containing a four scores the other label. Every low
scores its label against every three.

Let $v$ be the mean shifted value on the fours and $R$ the
total shifted mass on the threes. The demands imply
$v\ge Q$ by pairwise AM–GM, $vR\ge aa_3$, and total low mass
at least $ja/R$, strictly more for a single two since $`a_2>2`$.
If $R\ge ah$, then $R+ja/R$ is strictly increasing there.
If $`R<ah`$, use instead
```math
T\ge R+a(na_3+j)/R .
```
The right side decreases up to $ah$ since $`ah^2<na_3+j`$.
Indeed $`h^2/a_3=a_3/Q^2\le3/4`$, $a\le5$ and $n\ge14$
for $k\ge35$.
Both bounds give $T\ge T_j$, with equality only for all fours
equal to $Q$, all threes equal to $h$ and $j$ lows equal to
$1/h$. Finally $`T_2-T_1=h+1/h-Q=(1-2\delta-2\delta^2)/(a_3Q)>0`$.
Thus $`j>j_0`$ is impossible, proving the result.

## 4. Extension to rows 12 through 34

**Corollary.** The theorem also holds for $12\le k\le34$ and
$`0<c\le1/20`$, under the same hypotheses on $x$.
Here $\delta\le1/19$ and $`H_1>0.66`$.

We use three short checks with the unchanged functions from the
ordinary main-entry theorem. In each line the required ordinary
gain is at least $h_0$ and $`E<r/1000`$.

~~~python
for h0,r in [(1,630),(1,829),(2,829)]:
    V = list(vectors(4,h0,r))
    S = [w for w in V if possible(w,4,h0,r)]
    print(h0,r,len(V),len(S),max(w.count(3) for w in S),
          max(b for w in S for b in w if b%2))
    if h0 == 2:
        print(S)
~~~

| $h_0$ | $r$ | Tested | Left | Most threes | Largest odd part |
|---:|---:|---:|---:|---:|---:|
| 1 | 630 | 359 | 2 | 4 | 3 |
| 1 | 829 | 5463 | 18 | 7 | 5 |
| 2 | 829 | 2426 | 4 | 5 | 5 |

**Ordinary gain two.** The four surviving reduced patterns are
$`(2,3^{[a]})`$ and $`(1,3^{[a]},5)`$ with $a=3,5$.
In the latter patterns the pairwise score bounds for $33,13,35,15$
are respectively $2,1,4,2$, and all are needed to attain gain
two. If $s$ is the total error on threes and $v$ the doubled
coordinate of the five, then $v\ge16/(3+s/a)$. Thus
```math
E\ge s+v+8/v-6
\ge s+16/(3+s/a)+(3+s/a)/2-6\ge5/6,
```
since the last expression increases with $s$. This is impossible.

On the other two patterns the reverse reductions used in Section 3
still work. In their notation the deleted error $d_0$ is below
$0.163$ and $`d_0+s<1/3`$ by the same bound
$E\ge2/3+d_0+(1-8/(9a))s$. For restoring an even part $2m+e$
the only changed inequalities are
```math
(2+e)(0.829-e)+3e\lt 2,\qquad
(1+e/6)(0.829-e)\lt 1-3e/2\qquad (0\le e\le0.163).
```
The even-part product estimate with $4e$ instead of $3e$ is
below four. A zero part would be isolated since $`0.829(4+1/3)<4`$.
This proves the same classification for gain two up to the full
cutoff $0.829$. In particular the original vector then has at
most one part two. When $j=2$ this already gives the required
ordinary pattern and $\Phi=B$.

**Shifted gain one.** Now $j=1$, still allowing $`\Phi>B`$.
In fact $n_1\le3$. Merging two disjoint pairs of ones would
produce at least gain two and two parts two, impossible by the
preceding paragraph. Merging preserves the absence of isolated
vertices since the merged pair scored zero.
Also two twos cannot both be exact. Deleting either would raise
the gain by $(J-1)/2\ge1$ and leave $J$ unchanged, allowing
a second such increase. Consequently no tight edge of demand
one joins twos. We can lower the allowance on twos
in Section 1 to $1/4$, giving
```math
D\le3(n_1+E)/8+n_2/4+n_3/8 .
```

By the second line of the table and the merge argument of Section 1,
$`n_3\le7+n_1\le10`$ and all odd parts are at most five.
In the least-error deletion test it now suffices to have $L\ge3$
since $`2L>5+E`$. Hence
```math
n_2\le1+\max\{2,\ 0.829(\sqrt{12k}+0.829)/4\}.
```
We get $n_2\le5$ and $`D<3.936`$. For $k\ge16$, if $E\ge0.58$
the comparison with the padded pair in Section 2 gives
$\delta(0.73k-2D-1.415)\le0.077$. Then $`\delta<0.033`$,
contradicting (2) since $`0.033(3.936-0.66)<(0.58-1/3)/2`$.

For $12\le k\le15$ the same bound on $n_2$ gives $n_2\le3$,
hence $`D<3.436`$. By (2),
```math
E\lt 1/3+2(3.436-0.66)/19\lt 0.63.
```
The first line of the table now gives $`n_3\le4+n_1\le7`$.
Using this count and the new error bound together gives
$`D<3(3+.63)/8+3/4+7/8<2.987`$ and
$`E<1/3+2(2.987-0.66)/19<0.58`$.
The ordinary classification in Section 3 applies as before.

**The small counts of fours.** Once the ordinary patterns are
known, Section 3 needs $n\ge2$ and $`ah^2<na_3+j`$.
The first holds throughout. For the second, the counts satisfy
$`3a/4<n+j/3`$ except for $j=2$, $k=12,14$. The strict inequality
has margin at least $1/12$, enough since
$a_3/Q^2\le3/4$ and $`j/3-j/a_3<1/12`$.

The two exceptions cannot occur at the ordinary minimum.
The pattern requires $t\ge2n+3a/2+2j/3$ by the ordinary offset
bound. Give the fours value $v$, the threes $3/v$, and each low
of label $b$ value $bv/3$ in the original ordinary coordinates.
For $v$ just above two this still meets all the demands, including
two between any threes. The sum $nv+3a/v+jv/3$ has derivative
$`n-3a/4+j/3<0`$ at two, contradicting minimality.
This completes the extension.
