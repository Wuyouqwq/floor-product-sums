# XXVI E. Every extra-numerator maximizing graph

Use the notation of [Part II](02-transition.md), §§1–4. We omit
isolated vertices and identify score graphs up to permutations. Take
$k\to\infty$, $`0<c<1`$, $`ck\to\lambda<\infty`$, $t=k+u$ and $u\to u_0$
with $`0\le u<1`$. Minimize mass **separately for each maximizing graph**
by imposing its positive edge demands. Maximality forces every edge
score to remain unchanged, as in [Part III A](03-graphs.md), §1.

Consider a pure limiting mass measure at $\sqrt d$ with
$`d\in\{2,3,5,6,7\}`$. Write $z=z_d$, $\theta=dt/z$, $p=\lfloor\theta\rfloor$
and suppose the actual numerator is $P=p+1$. Define
```math
W=(P-\theta)a_d/\delta,\qquad
n=\min\{l\ge0:l\equiv P\bmod d,\ (d-1)l\ge W\},\qquad
s=\left\lfloor\frac{(d-1)n-W}{d}\right\rfloor .
```
Here $n\ge1$, $0\le s\le\min(d-2,n-1)$.

**Result.** Every such graph eventually has the canonical form below.
For a fixed budget, the sharp bounds in a single class, along such sequences, are

| $d$ | 2 | 3 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|
| All extra numerators | 1 | 3 | 6 | 6 | 8 |
| $n\ge14$ | 1 | 2 | 4 | 4 | 7 |

These bounds count graphs, including those that cost more than another
maximizing graph. The number of tail vertices can grow as $\sqrt k$.
Only a bounded number of them have labels different from 1.
Across all five extra classes the elementary bound is 19 graphs.
The subspace theorem reduces it to 18. Neither aggregate bound is
asserted sharp.

## 1. Why changing the graph cannot introduce a missing tie

The pure-support argument of Part II, §2, yields $m\sim k/\sqrt d$
exact copies of $z$. Its reciprocal scaling preserves all edge
demands, so it applies at the minimum for the specified graph.
Remove these copies, and write $`b_i=f(zy_i)`$,
$`\epsilon_i=zy_i-a_{b_i}`$, $`e_i=zy_i-b_i`$ on the tail, with $a_0=0$.
The numerator is $P=dm+\sum b_i$.

The estimates of Part II, §4 through (18) still apply. For clarity,
the only use of minimality there concerns reciprocal scaling, which
preserves the graph demands. Indeed (17) gives
```math
W+\frac d\delta\sum_i\epsilon_i\le\sum_{b_i\gt 0}(d-b_i).
```
If $N$ counts the labels $1,\ldots,d-1$, then $N=o(k)$ and
$\sum\epsilon_i=O(\delta N)=o(1)$. Pairs of any one low label have
loss bounded below by squarefreeness. Hence $N=O(\sqrt k)$, and
$W,n=O(\sqrt k)$. The labels above $d$ have total excess over $d$
at most $(d-1)N$. Any tail entries of label $d$ exceed $z$ strictly
and uniformly tend to $z$. Shrink them together, inflating the other
tail entries reciprocally. For small perturbations every demand
persists, so their mass is at most that of the other tail entries.
It follows that the total tail mass is $O(N)$ and
$\sum e_i=O(\delta N)$.

At fixed $P$ the auxiliary integer score, including main copies, is
```math
B_{\rm int}=\frac{P^2-dP}{2d}-\sum_i\phi(b_i)
                -\sum_{i\lt j}\{b_i b_j/d\},\qquad
\phi(b)=\frac{b(b-d)}{2d}.
```
Here the sums may run just over the tail. The actual score is at most
$`B_{\rm int}+O(\delta N^2)=B_{\rm int}+O(1)`$ by the pair estimate
in Part II. Reduce each label modulo $d$, remove zeros and complete
to $P$ by main copies. This leaves the fractional parts unchanged,
weakly lowers the diagonal cost, and gives a feasible integer list.
Write $M$ for its number of low labels and $w$ for their total weight
$\sum(d-b_i)$. Its score is at least the score of $n$ ones completed
to $P$, less $O(1)$, by global maximality in score. Thus (18) gives
```math
M\le n+O(1),\qquad W\le w\le(d-1)M=W+O(1).
```
Each original $`b>d`$ increases the weight by at least $b-d$ upon
reduction. Hence all labels are bounded.

Now all actual pair scores are at most $`\lfloor b_i b_j/d\rfloor`$
for sufficiently large $k$, since all errors tend uniformly to zero.
The reduced list realizes its full integer score by the low-label
identity of Part II, §3. The crucial strict inequality is
```math
\phi(b)-\phi(b-d)=b-d\gt 0\qquad (b\gt d).
```
A single such label would give a strict improvement in **score**.
Thus none occurs. With $0\le b_i\le d$, setting $`y_i=a_{b_i}/z`$
preserves every demand, including those at label $d$. A zero label
would be isolated. Minimality for the chosen graph forces the
thresholds themselves, and all labels $d$ are main copies.

Conversely the canonical list has the unique minimum mass for its
graph, even among arbitrary realizations. Let $m$ be its main count,
$`A=\sum_{\rm tail}a_b=O(\sqrt k)`$, and $x$ the smallest main
coordinate in a realization. When $x\ge z$ its mass is at least
$mx+A/x$, strictly increasing there since $`mz^2>A`$. When $x\le z$
it is at least $x+((m-1)z^2+A)/x$, strictly decreasing up to $z$.
Equality requires all main coordinates equal to $z$ and all tail
coordinates equal to $a_b/z$. The edges of score $d$ identify the
whole main block, and the scores to it recover every tail label.
Consequently distinct sorted words give distinct graphs.

## 2. Enumeration and multiplicities

Take a sorted word $I$ on $2,\ldots,d-1$ and a nonnegative integer
$q$. Write $b=\sum_{i\in I}i$ (counting occurrences),
$`F=\sum_{i<j}\lfloor I_i I_j/d\rfloor`$, and require
```math
b-|I|\le s+(d-1)q,\qquad b\le n+dq\le P .
```
Use the labels in $I$, then $n+dq-b$ labels 1, and
$(P-n-dq)/d$ main copies. Their score equals
```math
\frac{P^2-dP+dn-n^2}{2d}+J,\qquad
J=F-nq-d\binom q2.
```
Keep every tuple attaining the largest $J$ if this score equals the
global maximum. Otherwise the class is empty. Part II, §4 proves
$0\le q\le2d-2$ for any maximizing tuple, and if $`q>s`$ then there
are at most $2d-1$ low labels in total. Since $n=O(\sqrt k)$ and
$P\asymp k$, the cap $n+dq\le P$ is eventually automatic.

The following table gives all multiplicities. Each string starts at
$n=s+1$, has one digit per successive $n$ through $14$, and repeats
its last digit thereafter. The entries are conditional on the class
winning globally.

| $d$ | $s$ | Number of graphs |
|---:|---:|:---|
| 2 | 0 | 11111111111111 |
| 3 | 0 | 21111111111111 |
| 3 | 1 | 2322222222222 |
| 5 | 0 | 62111111111111 |
| 5 | 1 | 5322222222222 |
| 5 | 2 | 555444444444 |
| 5 | 3 | 61111111111 |
| 6 | 0 | 63141111111111 |
| 6 | 1 | 3221422222222 |
| 6 | 2 | 234316444444 |
| 6 | 3 | 36121411111 |
| 6 | 4 | 6151213111 |
| 7 | 0 | 64141111111111 |
| 7 | 1 | 4213222222222 |
| 7 | 2 | 223274444444 |
| 7 | 3 | 24311877777 |
| 7 | 4 | 4623152222 |
| 7 | 5 | 624112111 |

The only eightfold case is $d=7,n=9,s=3$. Seven words have $q=0$,
with $I$ empty or $2,22,222,23,3,4$. The last has $q=3$ and
$I=222444444$. All eight give $J=0$.

Here is a complete finite verification. For $`q>0`$ the largest
eligible $n$ comes from $J\ge0$. The assertion verifies it is
at most 13 for every nonempty range. For $q=0$ the word is already
available at $n=14$ since $b\le2s\le10$ and its gain is constant.

See `extra()` in [the integer verification](graph_templates.py).

## 3. Which limits admit these graphs?

Put
```math
g_d=\frac{\sqrt d-1}{2}+\frac{d-1}{2d}\lambda,\qquad
g_*=\frac{\sqrt8-1}{2}+\frac{\lambda}{4}.
```
For a prescribed $\tau=\lim n/\sqrt k\ge0$, the necessary and
sufficient condition for such a sequence in class $d$ is
```math
g_d+\frac{\tau^2}{2d}\le\min(u_0,g_*). \tag{1}
```
One may prescribe any admissible fixed $n,s$ when $\tau=0$.
Alternatively one may require $n\to\infty$ with any fixed residue
modulo $d$ and any $0\le s\le d-2$, also when $\tau=0$.

Indeed $P/\sqrt d=k+u-\lambda(d-1)/(2d)+o(1)$ and $J=O(1)$, so
```math
(B-C(k))/k=u-g_d-\frac{n^2}{2dk}+o(1).
```
Compare with pure ones and the rounded class 2 reference in Part II,
(8), to obtain (1).

First assume strict inequalities and $`0<u_0<1`$. Write
$\Delta_e=\lambda(e-1)/(2e)$. Choose $k$ along a subsequence so
that $`\sqrt d(k+u_0-\Delta_d)`$ approaches an integer $P$ with the
prescribed residue, while every other $`\sqrt e(k+u_0-\Delta_e)`$,
$`e\in\{2,3,5,6,7\}\setminus\{d\}`$, has fractional part in
$(1-2\eta,1-\eta)$ for a sufficiently small fixed $`\eta>0`$.
This follows from Kronecker's theorem applied with $\sqrt d/d$ and
the remaining $\sqrt e$, independent together with 1 over the rationals.
Take $c=\lambda/k+k^{-2}$, choose $n$ as prescribed, and set
```math
W=(d-1)n-ds,\qquad
                 t=\frac{Pz_d}{d}-\frac{\delta W}{d z_d}.
```
Here $`W>0`$, $n$ is the first admissible integer in its residue,
and $t-k\to u_0$. Thus $P=p+1$. Every competing class $e$ stays
a fixed distance below its next numerator, so its extra level cannot
maximize. Its ordinary score has limiting upper gain at most
$`u_0-g_e-(1-2\eta)/\sqrt e`$ in units of $k$. Since
$`g_e+1/\sqrt e\ge g_*`$ for all five classes, these scores and the
ordinary score at $d$ are strictly lower for small $\eta$. The stable
and exceptional branches have gain $O(1)$ in score and lose as well.
Since $`g_2\le g_d<1`$, we have $`\lambda<6-2\sqrt2`$,
within the nonstable range of the exact envelope. This proves sufficiency.

For equality or $u_0=1$, approach from the strict interior and
diagonalize. If $`\tau>0`$, decrease it slightly. If $\tau=0$ and
$`\lambda>0`$, decrease $\lambda$ slightly. This improves the comparison
with $`g_*`$ whenever it can be tight, since then $`d>2`$. At
$\tau=\lambda=0$ one already has $`g_d<g_*`$. In all cases choose
nearby $u_0$ in $(0,1)$ above the adjusted left side, retaining
the prescribed finite word parameters or growing residue class.
For example $`\lambda=0,\ u_0=.9,\ \tau=0`$ realizes every entry of
the table along a suitable sequence.

## 4. An aggregate bound at collisions

If two extra classes $`d<e`$ both win, the common height gives
$`n_d^2/(2dk)\ge g_e-g_d+o(1)`$, bounded below by a positive constant.
Consequently only the largest winning class can use a small-$n$
multiplicity. Summing the first line of bounds for this class and
the second line for the smaller ones gives at most 19.

In fact five simultaneous winning extra numerators are impossible for large
$k$ on the stated scale. To see this let $`x_d=P_d/\sqrt d`$ and
$\alpha_d=(d-1)/(2d)$. Expanding the price with $W_d=O(\sqrt k)$
gives
```math
x_d=t-\alpha_d\,\delta t+O(k^{-1/2}).
```
Use the five independent algebraic linear forms in the integer
coordinates $P_d$ consisting of $x_2$, $`x_3-x_2`$, and
```math
x_e-x_2-\frac{\alpha_e-\alpha_2}{\alpha_3-\alpha_2}(x_3-x_2)
                 \qquad(e=5,6,7).
```
Their product is $O(k^{-1/2})$ at height $\asymp k$. The subspace
theorem as stated in [Part XI](11-counting.md), §4, would
place these vectors in finitely many proper rational subspaces.
Yet $P_d/k\to\sqrt d$, and the five radicals are rationally
independent. This excludes an infinite sequence. With at most four
classes the largest possible sum of the individual bounds is
$2+4+4+8=18$.
