# All minimum-sum vectors with a nonintegral main entry

Use the normalized notation of [mixed rescaling](mixed-rescaling.md).
Let $`0<c<1`$, $k\ge10^{12}$ and
```math
N=C(k)+j,\qquad 1\le j\le k .
```
Let $T$ be the least mass attaining score at least $N$. We classify
all minimizing vectors having at least $0.1k$ mass in exact copies
of one $Q_d$, $`d\in\{2,3,5,6,7\}`$, up to permutation and zero padding.
We do not assume that a given minimizer has the maximum score
at mass $T$.

## 1. The list, retaining ties

**Theorem.** For $ck\ge L=6-2\sqrt2$ there are no such vectors.
For $`ck<L`$ apply the following rule separately to each $d$.
Keep its output precisely when the indicated mass equals $T$.
This gives all the requested vectors.

Write $Q=Q_d$ and let $p_d$ be the first nonnegative integer with
$`H_d(p_d)\ge N`$. Try $p=p_d-1$ first and then $p=p_d$.
At each index perform the following tests in order, stopping the row
at the first successful test.

1. **Integer labels.** Use every nondecreasing word $I$ on
   $2,\ldots,d-1$ of length $s$ at most the following bound,
   including the empty word.

   | $d$ | 2 | 3 | 5 | 6 | 7 |
   |---:|---:|---:|---:|---:|---:|
   | Maximum $s$ | 0 | 9 | 21 | 25 | 33 |

   Write $b=\sum_{i\in I}i$, $A_I=ds-b$ and
   $`J=b(d-b)+2d\sum_{v<w}\lfloor I_v I_w/d\rfloor`$.
   For this word choose the **largest** integer $\ell$ satisfying
   $`\displaystyle 0\le\ell\le p-b,\qquad \ell\equiv p-b\pmod d,\qquad p(p-d)+J+\ell(d-2b-\ell)\ge2dN .`$
   Skip a word with no such integer. Among the remaining words
   retain **all** those maximizing $W=A_I+(d-1)\ell$.
   Each gives $(p-b-\ell)/d$ copies of $Q$, $\ell$ copies of $1/Q$,
   and one $a_i/Q$ for each letter. The mass is
   $`\displaystyle \frac Qd\left(p-\frac{cW}{d-c}\right).`$

2. **Positive offsets.** Use the first fixed tail in the row and
   residue $p\bmod d$ of the [seven-row table](../seven-rows.md)
   whose bonus is at least $N-H_d(p)$. If it exists, take it with
   $(p-\sum_{y\in Y}f(Qy))/d$ copies of $Q$. There is only one
   output from this test. Its mass is the sum of these entries.

The empty word works at $p_d$. For a shorter implementation the
38 words of the [uniform catalogue](../stability/uniform-catalogue.md)
suffice to find the winning $W$ when the integer test succeeds,
by that catalogue's fixed-index pruning. To recover all the ties
one can then use $\ell=(W-A_I)/(d-1)$ in the full test above.
The pruning by itself need only preserve one best witness.

## 2. Strict comparisons and the range of shifts

Fix a minimizing vector with $nQ\ge0.1k$ and actual score $B\ge N$.
By the [sampling inequality](../seven-rows.md) and the $k+1$ ones,
$`k<T\le k+1`$. The vector minimizes mass for its own positive
edge requirements, so the tight-edge multipliers still apply.
The comparison available to us is
```math
T'\lt T\quad\Longrightarrow\quad B'\lt N\le B . \tag{13}
```
In [mixed rescaling](mixed-rescaling.md) use $p$ for the integer sum
called $M$ there. Take
```math
X=dT/Q,\qquad q=\lceil X\rceil-1,\qquad h=q-p,\qquad
A=E-\beta=X-p .
```
Every index $q$ so obtained admits the ordinary $H_d(q)$ construction
at strictly smaller mass. This convention is important at integral $X$.

First we check that the argument reaches the small-shift range
uniformly. As before $D=T^2-2B\le3k+1$. The diagonal and mutual
losses of the block alone give
```math
D\ge nd+n^2(Q^2-d)=nd+\gamma(nQ)^2,\qquad
\gamma=1-d/Q^2\lt 301/k .
```
Thus $`Q<2.65`$. Equations (1)–(5) of mixed rescaling apply with
$`E<41`$, $`U<127\sqrt k`$ and the relaxed $`\beta<0.039`$.
Indeed the same-label loss bound only needs $`1-81\gamma>0.99`$.
Now $h\ge-1$ and $E\le h+1+\beta$, with equality allowed.
The proof of (6) with $h_+=\max(h,0)$ gives
```math
R-2h_+P\le41^2+0.078Q(k+1)+16408\sqrt k\lt 0.23k .
```
If $h\ge1$, (13) at $q$ forces
$`R-2hP\ge2hdn+h^2-dh>0.28k`$, since
$`d/Q=\sqrt{d(1-\gamma)}>1.41`$. Thus $`h\in\{-1,0\}`$,
$`-0.039<A\le1`$ and $`R<0.23k`$.

From (7) of mixed rescaling, $`T>k`$ and $\gamma\ge c(1-1/d)$,
```math
D/k\ge ck(1-1/d)+(d-0.078)/\sqrt d-0.23/d-10^{-8}.
```
For $ck\ge4$ this exceeds 3.24 in every row, impossible.
Thus $`\gamma<4/k`$, so we recover $`\beta<0.001`$ and (6) with
$`R<0.024k`$. The improved bound
```math
D/k\ge ck(1-1/d)+(d+2A)/\sqrt d-0.024/d-10^{-8}
```
exceeds 3.11 for $ck\ge24/7$. For $`L\le ck<24/7`$, as in
Section 3 of mixed rescaling, it forces $d=2$, $E\le0.01$ and
$`T>k+0.99`$. The split and the quadratic estimate there give
$B\le C(k)+2$. At $T=k+1$ replace the strict inequality on
$w$ by $w\le Y+t\ell$, since the final numerical upper bound
on the excess is still strictly below 3. Four $Q_5$ and $k-8$
ones have mass $`k+4Q_5-8<k+0.99`$ and score $C(k)+2$,
contradicting (13). Hence $`ck<L`$.

## 3. Exactly which integer vectors can tie?

When $h=-1$, $`E\le\beta<0.001`$. More generally if $E\le0.01$
the split in Section 3 of mixed rescaling never lowers the score.
By (13) it cannot lower the mass either. Every positive entry of
label zero would be discarded, a tail entry of label $d$ would
be strictly lowered to $Q$, and a label $`b_i=ad+r>d`$ would save
mass since $`a a_d+a_r<a_{b_i}`$ for $`c>0`$.
Hence all tail labels are in $1,\ldots,d-1$ and each coordinate
already equals $`a_{b_i}/Q`$. These are precisely the unpruned
integer profiles. Their score is the left side of the quadratic
test in Section 1 divided by $2d$, and $X=p-cW/(d-c)\le p$.
Consequently $h=-1$ in this case. Equality $X=p$ requires $W=0$,
giving just the exact block.

At fixed $p$ a strict increase of $W$ at score at least $N$
violates (13). To justify the length bounds without losing ties,
put $w=A_I/(d-1)$ and take $e$ to be the smallest integer
**strictly larger** than $w$ congruent to $b$ modulo $d$.
For $s$ exceeding the indicated bound we have
$e\le w+d\le b$ by $b\ge2s$ and $w\le s(d-2)/(d-1)$.
Replace the word by $e$ additional ones in label coordinates
and $(b-e)/d$ additional main entries. This strictly increases $W$.
The new score times $2d$ minus the old one is
```math
e(d-e)-J+2\ell(b-e).
```
Section 6 of the uniform catalogue proves
```math
J\le2ds-w^2-\kappa_d s^2,\qquad
(\kappa_3,\kappa_5,\kappa_6,\kappa_7)=(3/4,5/8,2/3,7/12).
```
The possibly closed upper endpoint $e=w+d$ still gives
$e(e-d)\le w(w+d)$. Thus
```math
J-e(d-e)\le 2ds+dw-\kappa_d s^2\le0
```
for $s\ge10,22,26,34$, respectively, a contradiction to (13).
For $d=2$ the alphabet is empty. This proves the length bound
and the rule of keeping every word at the greatest saving.

## 4. The positive offsets force the actual entries

The remaining case has $h=0$, $`E>0.01`$ and $`H_d(p)<N\le B`$
by (13). The bounds (8)–(10) of mixed rescaling hold verbatim
with the following convention for the comparison in row 2.
Use $v=\lceil 2T/Q_2\rceil-1$ there. Since $v\ge 2T/Q_2-1$,
```math
B\gt H_2(v)\ge T^2/Q_2^2-2T/Q_2 .
```
In the proof that $`E<1`$ for $d=2$ take the smallest integer
$`\ell>U`$ congruent to $p+1$ modulo 2. It still satisfies
$`\ell\le U+2<1802`$. If $E\ge1$, then
$`p+1-\gamma\ell<p+E-\beta`$, giving the strict cost improvement
needed in (13).

Now take $\Delta=B-H_d(p)\ge1$, using the actual score of this
vector. A lifted ordinary witness of score at least $B$ has
mass at least $T$ by (13), which is exactly the inequality needed
for (11). Thus Sections 5–6 of mixed rescaling apply through the
classification of the original entries after projection. No
assumption of failure of a catalogue is needed, since the only
use of that assumption there was to ensure $\Delta\ge1$.

The final shifted comparisons in Section 7 there must be equalities.
We spell out why these give the entries of the minimizer itself.

* A single two-unit low in place of the two separate lows is
  impossible. For $a$ highs of total mass $H\ge a h_d$, where
  $`h_d=a_{d-1}/Q`$, it would require total tail mass at least
  $`H+a a_2/H\ge a h_d+a_2/h_d>a h_d+2/h_d`$.
  The two lows of size $1/h_d$ with those highs at $h_d$
  attain the required score with smaller mass.
* The single-low row-3 choice with one high and the double-low
  row-5 choice with two highs also cannot occur. Even their
  minimum mass is strictly improved by the corresponding choices
  with four and seven highs. The cost differences multiplied by
  $Q$ are $`3a_2-2a_3=-\delta`$ and $`5a_4-4a_5=-\delta`$,
  respectively. These exchanges preserve score and index.
* In every remaining case the displayed shifted tail satisfies
  the original edge requirements and has no greater mass, by the
  AM-GM and multiplier comparisons of the catalogue. It has the
  same length with the same main entries. Holding those entries
  fixed, the constraints for the required positive edges are linear
  inequalities in the logarithms of the tail entries, and total
  tail mass is strictly convex in those variables. Hence the
  minimum for these demands is unique. Equality of the masses
  forces precisely the displayed shifted tail, after relabeling.
  This includes the exceptional six-high case in row 2. Even if
  one edge could be deficient, the minimum uses six copies of
  $Q_5$ and therefore gives the full bonus 3.

This proves that every positive-offset minimizer is an actual
fixed-tail construction.

## 5. The two indices and the order of the tests

In both cases $`X>p-0.001`$. Also
```math
B-H_d(p)\le R/(2d)\lt 0.006k\lt n
\le H_d(p+1)-H_d(p).
```
Thus $p\ge p_d-1$. If $`p>p_d`$ the ordinary construction at
$p_d$ has smaller mass and reaches $N$, so $p\le p_d$.

In units $Q/d$, the cost at index $p$ is at most $p$ for every
integer profile. For a listed fixed tail it is $p+\varepsilon_Y(c)$,
where $`\varepsilon_Y(c)=d\sum_{y\in Y}y/Q-\sum_{y\in Y}f(Qy)`$.
At zero these offsets are in $`[1/4,0.974]`$ and strictly increase
within each cell of the seven-row table, with gaps greater than
$0.001$, by substitution. Their labels and edge scores persist by
Section 7 of mixed rescaling. The change of each offset is below
$10^{-6}$, since each summand $dy/Q$ changes by a relative factor
at most $`(1+\delta)^4-1<2\cdot10^{-11}`$ and the sums at zero are
below 100. Thus every fixed tail costs strictly between $p$ and
$p+0.975$ in these units.

It follows that an earlier feasible index rules out a minimizer
at the next index, and that the integer test takes
precedence over every fixed tail at the same index. Among fixed
tails a strictly earlier qualifying choice also rules out every
later one in the same cell. This proves necessity of the rule.

Conversely all its candidates attain at least $N$. For clarity
they also meet the block-size hypothesis. The definition of $p_d$
gives
```math
\sqrt d(k-1)\lt p_d\le\lceil\sqrt d(k+1)+d\rceil\lt \sqrt d\,k+11 .
```
Use $H_d(v)\le v^2/(2d)$ for the lower bound and
$H_d(v)\ge v(v-d)/(2d)$ for the upper bound. For an integer word
$J\le2ds$ and $s\le33$, so its quadratic test gives
```math
\ell(\ell-d)\le p^2-dk(k-1)+2ds\lt 66k,
```
whence $`\ell<9\sqrt k`$. Since $b\le198$, the main mass exceeds
$0.99k$. The same bound is immediate for the fixed tails.
Consequently every output whose mass equals $T$ is one of the
claimed minimizers.
