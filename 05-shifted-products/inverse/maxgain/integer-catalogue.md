# Effective exclusion of integer mixtures and the exact row at 2

This gives a finite version of Sections 3–5 of the
[uniform catalogue](../stability/uniform-catalogue.md) for the integer
labels. It uses the ordinary-floor local bounds there, including the
slightly enlarged search cutoffs for the main entry 2.

## Interface

Write $S=k+u$, $`0\le u<1`$, $\lambda=ck$, $\delta=c/(1-c)$,
$a_j=j+(j-1)\delta$ for $j\ge1$, and $f(v)=\lfloor(1-c)v+c\rfloor$.
Suppose $k\ge10^{48}$ and $`0<\lambda<24/7`$. Let a list of sum
$T\le S$ and score $`B=\sum_{i<j}f(y_i y_j)`$ maximize the score and,
subject to this, minimize the sum. Drop all zeros. Put

```math
G_j=\{i:\sqrt{a_{j^2}}\le y_i\le j+10^{-8}/\sqrt k\},\quad j=1,2,
\qquad G=G_1\cup G_2,\qquad W=\sum_{i\notin G}y_i .
```

**Proposition.** If $W\le10^{-9}k$, the catalogue attains $B$.
It suffices to retain the stable term and, when $`\lambda<2`$, the ordinary
integer baseline of row $d=2$ and the following four tails of row $d=4$.
Write $Q=\sqrt{a_4}$, $h=a_3/Q$, $l=1/h$. In the table
$n'=(2k+1-3a-\eta)/4$ and superscripts indicate multiplicities.

| Target | $a$ for odd $k$ | $a$ for even $k$ | List |
|---|---:|---:|---|
| $C(k)+1$ | 2 | 4 | $`(Q^{[n']},h^{[a]},l^{[\eta]})`$, $\eta=1$ |
| $C(k)+2$ | 3 | 5 | $`(Q^{[n']},h^{[a]},l^{[\eta]})`$, $\eta=2$ |

The hypothesis includes neighborhoods of width $k^{-2/3}$ carrying
at least $(1-10^{-12})T$ mass. The proof below needs only that
the claimed optimum meets the given lower bounds and has tight-edge
multipliers. Thus it also applies to a minimum-cost vector for a target,
tested at its own budget when the listed competitors have smaller score.

## 1. Estimates used throughout

Assume a strict improvement over the indicated candidates. Thus $`B>C(k)`$,
$`k-1<T<k+1`$, and

```math
D=\sum_i y_i^2+2\sum_{i\lt j}(y_i y_j-f(y_i y_j))
=T^2-2B\le3k+1 .
```

In particular $`\max y_i<2\sqrt k`$. The tight-edge multipliers imply that
any set with no internal tight edge has mass at most that of all its
possible tight neighbors. Every vertex has a positive edge.

For $`\lambda<2`$ define $I=u-(B-C(k))/k$. Then

```math
I\le\sqrt2-\tfrac12+\lambda/4+20/k. \tag{1}
```

Indeed $m=\lfloor2S/\sqrt{a_2}\rfloor$ units, paired into copies of
$\sqrt{a_2}$ with one $1/\sqrt{a_2}$ if $m$ is odd, give at least
$`(m^2-2m)/4>S^2/a_2-2S/\sqrt{a_2}`$. Now use
$1/a_2\ge 1/2-c/4-c^2$.

Write $`v_i=y_i-j`$ on $G_j$ and $`U=\sum_{i\in G}v_i`$. Products on $G$
score at most the products of the labels. Hence the losses on these
edges alone sum to at least $(T-W-U-2)U$, so $`U<2`$.

## 2. A large group near 1

First suppose the mass of $G_2$ is at most $0.01k$. Any nonunit member
of $G_1$ has no tight edge to $G_1$, so the mass outside the exact ones
is at most $`2(0.01k+W)<0.021k`$. There are more than $0.97k$ exact
ones. With $`b_i=f(y_i)`$, losses to these ones give
$`E=\sum_i(y_i-b_i)<2`$. Therefore $r=k-\sum b_i$ equals zero or one.
At zero the stable term suffices. At one the gain above $C(k-1)$ is
at most $`0.021k\,E<k-1`$, by expanding the products off the exact ones
and ignoring the diagonal costs $C(b_i)$. Both are impossible.

Now assume the mass of $G_2$ exceeds $0.01k$ and that of $G_1$ is at
least $10^{-6}k$. Then $`U>0.002\lambda`$, since $G_2$ contains at least
$0.004k$ entries and $`Q-2=3\delta/(Q+2)>0.74c`$. Put $`m_1=|G_1|`$.
Choose a median $t$ of the entries in $G_1$. We have
$t-1\le2U/m_1$ and $`(t-1)W<0.01U`$. Set $b_i=j$ on $G_j$ and
$`b_i=f(t y_i)`$ outside $G$. There put $`e_i=t y_i-b_i`$. With
$r=k-\sum b_i$,

```math
E=\sum_{i\notin G}e_i=T-k+r-U+(t-1)W\le u+r-0.99U . \tag{2}
```

In particular $r\ge0$. No separate bound on $r$ is necessary.
Let $`g_{ij}=f(y_i y_j)-b_i b_j`$ and $K=B-C(k-r)$. Then
$`K=\sum g_{ij}-\sum C(b_i)`$. On $G$ the gains are nonpositive.
Outside $G$ they sum to at most $tWE\le2W(r+1)$ by expansion.
For a row $i\in G_j$, its total gain against the outside is at most

```math
\lfloor jE+v_i W\rfloor\le jr+j-1+2v_i W/U .
```

For the last step use (2), distinguishing $`v_i W<U/2`$ from
$v_i W\ge U/2$ and recalling $`U/2<1`$. On at least half the rows of
$G_1$ the gain is nonpositive by the choice of median. Since
$j-1=C(j)$ for $j=1,2$, summing gives

```math
K\le r(k-r)-m_1r/2+(2r+4)W.
```

For $r\ge1$ this is strictly below $C(k)-C(k-r)=r(k-r)+C(r)$.
Thus $r=0$ and $B-C(k)\le4W$.

We have $`E<1-10^{-4}`$. For $\lambda\ge0.1$ this follows from (2)
and $`U>0.002\lambda`$. Otherwise (1) yields $`u\le I+4W/k<0.94`$.
An individual gain from $i\in G_j$ to an outside entry $s$ is at
most $`j e_s+v_i y_s\le j e_s+2\cdot10^{-8}`$. Thus label one cannot
gain, and label two can gain one point against at most one outside
entry. The diagonal costs cover all these gains.

Consequently the ordinary-floor gain on $`(t y_s)_{s\notin G}`$ is at
least $B-C(k)$, with fractional sum $E$ since $`E<1`$.
By the ordinary cases of the [first](../plusone/first-jump.md) and
[second](two-point-bound.md) jump theorems, the same gain is possible
with integer-part sum at most eight and no more fractional mass.
Multiply that witness by $1+\delta$. This meets all the shifted edge
demands, including those against one. Its mass above the old integer
parts is at most $E+9\delta\le u$, by (2) and $`U>0.002ck`$. As this is
below one, none of those integer parts can increase. This contradicts
strict improvement over the stable term.

## 3. Concentration at 2

It remains that $G_1$ has mass below $10^{-6}k$. Any member of $G_2$
strictly above $Q$ has no tight edge to $G_2$. Thus, removing all $n$
copies of $Q$, the remaining mass satisfies

```math
V\le2(10^{-6}k+W)\lt 2.1\cdot10^{-6}k,\qquad n\gt 0.49999k.
```

On this tail set $`t_i=Qy_i`$, $`b_i=f(t_i)`$, $A=\sum b_i$,
$`E=\sum(t_i-b_i)`$, $M=4n+A$. Losses to the exact copies give
$`E\le D/(2n)<3.01`$, and $`A\le QV<4.3\cdot10^{-6}k`$. Consequently

```math
B\le4C(n)+nA+(A+E)^2/8
=\frac{M(M-4)}8+\frac{(4+2E)A+E^2}8
\lt \frac{M(M-4)}8+10^{-5}k .
```

Also

```math
2T=M+E+(Q-2)(2n-V)\gt M+E+0.73\lambda .
```

These bounds force $M=2k+1$, $`B-C(k)<10^{-5}k`$ and $`\lambda<2`$.
Now (1) gives

```math
E\le2u-1-0.73\lambda
\le2\sqrt2-2-0.23\lambda+2\cdot10^{-5}+40/k\lt 0.829 .
```

In ordinary $d=4$ coordinates form the vector $w$ of $n$ copies of 4
and the $t_i$. Its integer-part sum is $M$, its fractional sum is
$E$, and $`\Phi=\sum_{i<j}\lfloor w_i w_j/4\rfloor\ge B`$ edge by edge.
The [ordinary main-entry-2 theorem](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md)
therefore gives $`\eta=B-C(k)\in\{1,2\}`$ and $E\ge\eta/3$.

Use the table above for this $\eta$ and parity. Its score is $C(k)+\eta$
by substitution, using $Qh=a_3$, $f(Ql)=1$, $f(h^2)=2$, $hl=1$ and
$`l^2<1`$. Its cost $T'$ obeys $`T'>T`$ under the strict-improvement
hypothesis. Since $Q^2=4+3\delta$ and
$`Ql=4/3+\delta/[3(3+2\delta)]`$, this implies

```math
0\le E-\eta/3
\lt \delta\left(3(n'-n)+2a+\frac{\eta}{3(3+2\delta)}\right)
\lt \sigma=3\cdot10^{-5}. \tag{3}
```

Here $n'-n\le A/4$ and $`\delta<4/k`$. In particular the ordinary
score is exactly $B$ since the next gain is impossible at this $E$.

## 4. A quantitative reverse reduction

The ordinary theorem's Section 3 gives a stronger fact than its table
of minimum offsets. With odd integer-part sum, after merging pairs of
product below four and deleting eligible even integer parts as in that
proof, the only surviving integer parts are

* $`(1,3^{[a]})`$, $a=2,4$, for gain at least one and $`E<0.334`$,
* $`(2,3^{[a]})`$, $a=3,5$, for gain at least two and $`E<0.667`$.

Both cutoffs apply in their respective cases by (3). Every step
preserves the gain at $\eta$, since the ordinary theorem rules out
an increase even after reducing $E$. In the reduced list, each pair
of threes therefore scores two and every edge from the low entry to
a three scores $\eta$. Indeed these are upper bounds by $`E<0.667`$
and their sum is exactly the required score. If the total error on
the threes is $s$, the low entry is at least $4\eta/(3+s/a)$.
Thus

```math
E\ge s+4\eta/(3+s/a)-\eta
\ge\eta/3+(1-4\eta/(9a))s\ge\eta/3+0.7s .
```

It follows that $`s<10^{-4}`$ and the errors on all deleted entries
total less than $\sigma$. We reverse the operations, keeping every
integer part at most four, every error in classes three and four
below $10^{-4}$, and at least three odd integer parts.

**Reverse deletion.** Add $2m+e$ with $`e<\sigma`$. Write
$`w_j=b_j+e_j`$ for the current entries. Each

```math
g_j=\left\lfloor(2m+e)w_j/4\right\rfloor-m b_j/2
```

is a half-integer or an integer. Preserving the gain requires
$\sum g_j=m(m-2)/2$, by expanding the change of baseline at odd
integer-part sum. Whenever $`g_j>0`$, we have $g_j\ge1/2$ and
$`g_j\le m e_j/2+e w_j/4`$, so $`0.999g_j\le m e_j/2`$ as $`w_j<4.001`$.
Thus $m\ge3$ is impossible by $`E<0.667`$, regardless of the number
of nearly integral entries. For $m=1$ each floor equals
$\lfloor b_j/2\rfloor$, giving $\sum g_j\le-3/2$. Only zero and
four can be added as integer parts.

**Reverse merge.** Integer parts add under each split. Each old edge
score must be preserved in aggregate by the two children, by ordinary
floor superadditivity and preservation of the gain. A split of a four
or a three into two positive integer parts loses a point against
another three. For a four the old score is three and both splits
$1+3,2+2$ give at most two. For a three the old score is two and
$1+2$ gives at most one. Here the child errors sum to less than
$10^{-4}$. Splitting the two into two ones is possible, and then
both score one against every three. Splits with a zero integer part
preserve the other label. These observations prove the induction.
No zero label survives at the end, since a value below $0.667$ cannot
score against any entry below $4.001$, whereas every original vertex
has a positive edge.

Thus the original list has $a$ threes, a single low part $\eta$ or two
ones for $\eta=2$, and the rest fours. The residue of $M$ fixes $a$
as in the table. Since $\Phi=B$, the actual shifted scores match the
ordinary scores edge by edge. Each four costs at least $Q$. Each
three costs at least $h$. If the threes have total cost $R$, the low
entries cost at least $\eta a/R$ by summing their product bounds,
strictly more for a single two since $`a_2>2`$. The function
$R+\eta a/R$ increases for $R\ge ah$ as $`ah^2>\eta`$. Hence

```math
T\ge n'Q+ah+\eta/h=T',
```

a contradiction. This also proves the exact minimum in the concentrated
row when it competes at either target: if $T=T'$ is allowed throughout
the comparison, (3) still holds with a weak middle inequality, and
equality forces the displayed list.
