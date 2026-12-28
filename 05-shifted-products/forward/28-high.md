# XXVIII E. Complete ordinary graph lists for the sixth and seventh labels

Use the ordinary column of [Part XXVI D](26-ordinary.md). Work along $k\to\infty$,
$ck=O(1)$, $`c>0`$, with pure limiting mass at $\sqrt d$,
$d=6$ or $7$, after minimizing mass separately for each maximizing
score graph. Isolated vertices are omitted. Write
```math
z=\sqrt{a_d},\quad a_i=i+(i-1)\delta\ (i\gt 0),\quad
\delta=c/(1-c),\quad d(k+u)/z=p+v,\quad p\in\mathbb Z,\quad
0\le v\lt 1,\quad j=p\bmod d .
```
The ordinary numerator is $P=p$. In the tables a digit is a tail
label $b$, and its scaled coordinate $t=zy$ is $a_b$ unless
starred. Use the following starred coordinates.
```math
\begin{array}{c|c|c|c|c}
d&\text{label}&t&\text{partner label}&\text{edge score}\\\hline
6&1^*&a_6/a_5&5&1\\
6&2^*&a_6a_2/a_5&5&2\\
7&1^*&a_7/a_6&6&1\\
7&4^*&a_7a_3/a_5&5&3
\end{array}
```
Each starred entry has the indicated score against **every** partner
of the specified label. All other tail edges score
$`\lfloor b_i b_l/d\rfloor`$. Complete a word $I$ of label sum $S$
by $(p-S)/d$ copies of $z$. The column headed $\Delta$ gives the
increment over $H_d(p)$. Keep a word precisely when
```math
\pi(I)=\frac d{a_d}\sum_{i\in I}t_i-S\le v,\qquad
H_d(p)+\Delta=\widehat F_c(k+u).                             \tag{1}
```
The completion count is automatically a nonnegative integer for
large $k$ in the indicated residue. The displayed coordinates are
the unique minimum for that graph, up to relabeling.

## 1. The two lists

For $d=6$ put $`A_n=1^*5^{[n]}`$, $`B_n=1^*1^*5^{[n]}`$ and
$`C_n=2^*5^{[n]}`$, where brackets mean repetition.

| $j$ | $\Delta=1$ | $\Delta=2$ | Maximum simultaneous count |
|---:|---|---|---:|
| 0 | | 2334, $`B_2,B_8,C_2,C_8`$ | 5 |
| 1 | 223, 22333, 233344, 2344, 3334, 34, $A_6$ | $`B_7,C_7`$ | 7 |
| 2 | 22334, 233, 3344, $A_5$ | $`B_6,C_6`$ | 4 |
| 3 | 23334, 234, $A_4$ | $`B_5,C_5`$ | 3 |
| 4 | 2233, 23344, 334, $A_3$ | $`B_4,C_4`$ | 4 |
| 5 | 223334, 2234, 23, 2333, 33344, 344, $`A_2,B_9`$ | $`B_3,C_3`$ | 8 |

The word $B_9$ survives only in the thin window
$`\pi(B_9)\le v<\pi(B_3)`$, of width $6\delta/a_6$.
There are 41 templates. The sharp maximum number of distinct
coordinates, including the main value, is **four**, as in 2334.

For $d=7$ put $`D_n=1^*6^{[n]}`$. In the third column prepend one
$`4^*`$ to each displayed string. Here $\Delta=2$ for $j=0$ and
$\Delta=1$ otherwise.

| $j$ | Words without $`4^*`$ | Suffixes after $`4^*`$ | Maximum simultaneous count |
|---:|---|---|---:|
| 0 | 2444, 3335 | 55 | 3 |
| 1 | 224, 244444, 33333, 333355, 35, 44, $D_7$ | 245, 335, 3555, 56 | 11 |
| 2 | 22444, 333, 3355, 4444, $D_6$ | 255, 5 | 7 |
| 3 | 244, 33335, $D_5$ | 355 | 4 |
| 4 | 24444, 335, $D_4$ | 25 | 4 |
| 5 | 2244, 3333, 33355, 444, $D_3$ | 35, 555 | 7 |
| 6 | 224444, 24, 33, 333335, 355, 44444, $D_2$ | 225, 3355, 45, 556 | 11 |

There are 47 templates. The sharp coordinate maximum is **five**.
The word $`4^*245`$ uses scaled values $`a_2,a_4,a_7a_3/a_5,a_5,a_7`$,
whose limits are distinct.

## 2. A small set of possible carries

Part XXVI D gives at most 37 tail vertices of labels at most 33.
Write $`t_i=b_i+e_i`$ and $E=\sum e_i$. The budget gives
$E\le v+O(\delta)$. The bounded tail implies the score is
$H_d(p)+O(1)$. Comparing this with the rounded second-root reference
as in Part II, (7)–(8), gives
```math
v\le\sqrt{2d}-d/2+o(1).
```
Indeed the shift correction $(d-1)ck/(2d)$ is at least $ck/4$.
Hence $`E<e`$, with $e=7/15$ for $d=6$, $e=1/4$ for $d=7$.
By the affordable integer constructions of Part II, the required
increment is at least $`1+\mathbf1_{\{j=0\}}`$.

Call labels $1,\ldots,d-1$ small and labels $`h>d`$ large.
Write $q_{il}$ for the actual tail edge scores. On a small pair
$x\le y$ the ordinary score $\lfloor xy/d\rfloor$ is attained at
the two thresholds for small $c$, by Part II's low-label identity.
A carry is one additional unit. The product increment is at most
$yE+\mathbf1_{x=y}E^2/4$, since for $`x<y`$ it is best to put all
the error on the smaller endpoint. Also $`d q_{il}\le t_i t_l`$.
Checking $d-(xy\bmod d)$ leaves just the four pairs in the starred
table, with at most one carry per edge.

Call a smaller endpoint active when it receives such a carry.
For $d=6$ let $r$ be the largest error among the 5's, and let $m'$
be the sum of the active labels. Their errors together with $r$
are at least
```math
r+m'\left(\frac6{5+r}-1\right).
```
For $m'\ge3$ this is at least $3/5$ by substituting 3 and minimizing
at zero. Hence $m'\le2$, and the same argument gives a cost at
least $m'/5$. For $d=7$ the two types cannot coexist, since their
disjoint costs are at least $1/6$ and $1/5$. Two active 1's would
cost at least $r+2(7/(6+r)-1)\ge1/3$ using the largest error $r$
among 6's. Two active 4's would cost at least
$r+2(21/(5+r)-4)\ge1/4$ for $0\le r\le1/4$ using the largest
error among 5's. Thus the possible active groups are exactly the
empty group or one of
```math
1,\ 11,\ 2\quad(d=6),\qquad 1,\ 4\quad(d=7).
```
Denote the stated lower cost by $`u_*`$, using zero for the empty
group. This cost uses only errors on small labels.

## 3. Excluding all large labels

The integer verification is in [highlist.py](highlist.py).
Here are the inequalities and the rationale for the finite search.
Set $`g_{il}=d q_{il}-b_i b_l`$ and
```math
\mathcal C=2d\Delta+j(d-j)
     =\sum_i b_i(d-b_i)+2\sum_{i\lt l}g_{il}.
```
Let $S_0$ be the sum of the small labels and $\mathcal C_0$ the
same expression on them, giving every active endpoint a carry
against **all** possible partners. Thus this is an upper bound at
this stage. With $F$ the total error on large labels, put
```math
\Phi(h)=h(h-d-2e)-(2h+1)\mathbf1_{\{h\gt 2d\}}.
```
For $n_{d+1}$ labels equal to $d+1$ we have
```math
\mathcal C\le
\mathcal C_0+2F(S_0-d-1)+e^2-\sum_{h\gt d}\Phi(h)
                     -2\binom{n_{d+1}}2 ,                    \tag{2}
```
summing with multiplicity. This argument works on the original
word without combining vertices.

Indeed a label $d$ has no gain against labels at most $2d$.
For a larger partner $`h>2d`$, a positive $g$ is at least $d$ and
satisfies $`g\le d e_h+(h+e_h)e_i`$, with $b_i=d$. Hence
$g\le (2h+1)e_i$ since $`e_h<1/2`$, and twice the sum of these positive terms for fixed $h$ is at most
$2h+1$ because $`\sum_{i:b_i=d}e_i<1/2`$. For the remaining edges incident
to large labels sum the bound
$`g_{il}\le b_i e_l+b_l e_i+e_i e_l`$. Twice their total is at most
```math
2F S_0+2\sum_{h\gt d} h(E-e_h)+e^2-2\binom{n_{d+1}}2 .
```
The last saving holds because a pair of labels $d+1$ has residue
one and cannot carry, so its $g$ is at most $-1$.
A zero label has zero diagonal contribution and cannot score
against any nonlarge label. This proves (2).

The term in $F$ requires only $`F=0,e-u_*`$ for its upper bound.
To enumerate the small counts $n_i$, the script reserves the
positive contributions of active pairs on the larger endpoint.
If $m$ entries of label $x$ are active against $y$, the diagonal
and reserved terms for label $i$ are
```math
n_i\big[i(d-i)-(n_i-1)(i^2\bmod d)
      +2m(d-(xy\bmod d))\mathbf1_{\{i=y\}}+2Fi\big].
```
Every remaining
off-diagonal term is nonpositive. The recursion in decreasing label
order therefore bounds unfinished columns by their separate maxima
for $0\le n_i\le37$. It discards a branch only if even adding $e^2$
cannot reach $3d-1$, the minimum required $\mathcal C$.

The maximum of $`\mathcal C_0+2F(S_0-d-1)+e^2`$ in this search is
$107/3+(7/15)^2$ or $31+1/16$ respectively. All $`\Phi(h)>0`$ in
the range checked. Subtracting the penalties and retaining only
words meeting the residue-specific lower bound on $\mathcal C$
leaves the following results.

| $d$ | Possible large labels | Words for the interval check | Survivors |
|---:|---|---:|---|
| 6 | 7,8,9 | 162 | $`1\,5^{[n]}\,7`$, $3\le n\le7$ |
| 7 | 8 | 14 | None |

At this point a zero label is isolated, since $`e(9+e)<6`$.
A vertex of label $d$ can have no extra edge unit, since $`9e<6`$.
It can be lowered to $z$ while preserving every demand, so it
already belongs to the main clique. Neither case needs enumeration.

For the interval check enclose the real variables $120 e_i$
between integers $`l_i,h_i`$, initially $0$ and $120e$. Intersect
with sorted order within equal labels and the total error bound.
For each pair let $`A=120b_i+l_i`$, $`B=120b_j+l_j`$ and
$R=120e-\sum l_i$. An upper bound for $`120^2 t_i t_j`$ is
```math
\min\big((120b_i+h_i)(120b_j+h_j),\
               AB+\max(A,B)R+R^2/4\big).
```
Each pair can gain at most one over $`\lfloor b_i b_j/d\rfloor`$
since $`9e+e^2/4<6`$. Count a possible gain whenever the upper
bound reaches the next multiple of $120^2d$. Drop a box only
when inconsistent or when even all possible gains are insufficient.
Otherwise bisect an uncertain coordinate at an integer midpoint,
keeping both closed halves. Unresolved boxes are retained, so there
is no assumption that the true errors lie on a grid.

For each surviving word $`1\,5^{[n]}\,7`$, the baseline gain is
$1-2n$. Reaching 1 requires all $n$ edges from 1 to 5 and all $n$
edges from 7 to 5 to carry. No other carry is possible.
For $x$ the least scaled coordinate among the 5's, the scaled tail
mass is at least
```math
nx+\frac{a_6+a_6^2}{x}
  \ \ge\ n a_5+\frac{a_6+a_6^2}{a_5},
```
since $x\ge a_5$ and $n\ge3$. Instead take $B_n$ and one more
main copy, with the same numerator. Its scaled mass is less than
this bound by $`a_6\delta/a_5>0`$, and its increment is 2.
This contradicts score maximality and eliminates all large labels.

## 4. Recovering the small words and their exact prices

With only small labels, choose one partner of each active endpoint.
For a partner of scaled value $t$ and label $y$, group it with
the active endpoints assigned to it. Their combined scaled mass
is at least
```math
t+\frac{a_d\sum a_q}{t},\qquad t\ge a_y ,
```
where $q$ runs over the assigned carry demands. This is strictly
increasing for small $c$. At $c=0$ its numerator $d\sum q$
is at most 12 against $5^2$ for $d=6$, and at most 7 against
$6^2$ or 21 against $5^2$ for $d=7$. Thus the minimum occurs
at the partner threshold and the indicated starred values.
All inactive entries outside these groups can also be placed at
threshold. This preserves every edge demand by the small-label
identity and gives every possible partner the carry. Any additional
score would contradict maximality, and any strict saving in mass
would contradict minimality for the given graph. Consequently the
word with the stated coordinates is forced. Conversely these same
products realize the table for sufficiently small $c$ by continuity
and the threshold identities, and (1) tests the budget and total
score exactly. The main clique is identified by its edges of score
$d$. The labels are read from that clique and the starred entries
from the carries, so different words give different graphs.

The small-word recursion now uses $F=0$ and its score bound is
exact. Retain only $`\Delta\ge1+\mathbf1_{\{j=0\}}`$. One final
price comparison is needed for $d=6$, $j\ne0$, $\Delta=1$.
The competing gain 2 is available at $B_{8-j}$. An unstarred
label $b$ contributes $-(6-b)\delta/a_6$ to the price in (1).
For the words with one $`2^*`$ put
```math
R=\sum_{\text{unstarred } b}(6-b)-(8-j).
```
Their price minus that of $B_{8-j}$ is
$`\delta(6/a_5-R/a_6)`$. The enumeration verifies $R\le6$ in all
these cases, so the gain-2 competitor is strictly cheaper.
For two $`1^*`$ the same difference is $-R\delta/a_6$, using the
same definition of $R$. Only $B_9$ has $`R>0`$ among the gain-1
candidates. This gives precisely the lists above. Their enumeration
and the assertions on count and coordinate multiplicity use integer
arithmetic throughout.

## 5. Realizing the maxima

For $d=7$ take $v=.22$. All listed words of the given residue fit,
since their limiting prices are at most $1/5$.
For $d=6$, take $v=.43$ for the gain-2 column and $v=.30$ for
the gain-1 column except at $j=5$. There take the midpoint of
$`[\pi(B_9),\pi(B_3))`$ for gain 1. Part II's exact ordinary bonus
table confirms that the indicated gain is the highest for this
ordinary numerator in each case. The extra numerator at $d$ is
a fixed positive phase distance away.

For completeness these choices can all win globally. Take $c=k^{-2}$
and fix $u_0=.96$. Let $v_0$ be the desired limiting phase, which
is $.4$ in the midpoint case. By the independence of distinct
square classes and Kronecker's theorem we can choose $k\to\infty$
and $p\equiv j\bmod d$ so that
```math
\sqrt d(k+u_0)-p\to v_0,\qquad
\{\sqrt i(k+u_0)\}\in(1-2\epsilon,1-\epsilon)
       \quad(i\in\{2,3,5,6,7\}\setminus\{d\})
```
for a sufficiently small fixed $`\epsilon>0`$. Set
$k+u=(p+v)z/d$ exactly, so $u\to u_0$. All other nonsquare
labels stay away from their extra numerators. The limiting gain
per $k$ at $d$ is $`u_0-(\sqrt d-1)/2-v_0/\sqrt d`$.
It is positive and strictly exceeds $u_0-(\sqrt8-1)/2$,
which bounds the corresponding competing gains from above up
to $O(\epsilon)$. Stable and fourth-root offers give only
bounded gains. This proves simultaneous attainability within
each displayed column, including the shrinking window.
