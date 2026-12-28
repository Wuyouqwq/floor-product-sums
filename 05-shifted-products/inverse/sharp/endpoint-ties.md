# Six simultaneous minimizers at a shifted plateau endpoint

Write $T_c(M)$ for the minimum normalized sum at score at least
$M$ and $C(k)=\binom k2$. For infinitely many targets $M\to\infty$
there is a shift $`0<c<0.002/k`$, where $`C(k)<M<C(k+1)`$, such that
```math
T_c(M)\lt T_c(M+1)
```
and exactly six distinct lists attain $T_c(M)$, ignoring zeros and
permutations. Five come from row 7 and one from row 2. All six hit
the target exactly. For all large $X$ there are $\gg X^{1/8}$ such
targets below $X$.

## 1. Matching the two scores

Take $P+Q\sqrt{14}=(15+4\sqrt{14})^h$ and a positive integer $t$.
Transform $F(x,y)=x^2+13xy+14y^2$ by the determinant-one matrix
```math
\begin{pmatrix}P&14Q\\ Q+tP&P+14tQ\end{pmatrix}.
```
Write the result as $n x^2+(14R+13)xy+14m y^2$. Expansion gives
```math
R=28PQt^2+(26PQ+2P^2+28Q^2)t+4PQ+26Q^2,\qquad
n-m=14t^2+13t .
```
Preserving discriminant 113 gives the common target
```math
M=mn=7C(R)+10R+1.
```
At index $p_7=7R+10$ the [longest-partition table](longest-ties.md)
with $(U,H,b)=(10,4,1)$ gives five longest lists, all exact, of
length $R+6$. At $p_2=m+n+1$ take $m$ twos and $n-m+1$ ones.
Their score is $m(m-1)+m(n-m+1)=M$. Replacing a two by two ones
strictly lowers this score and each subsequent score, so the longest
choice is unique, of length $n+1$. In particular both lengths must
decrease to attain $M+1$ at the respective indices.

## 2. Isolating the crossing

Put $S=p_7/\sqrt7$ and require
```math
.0001\lt p_2/\sqrt2-S\lt .0002,\qquad
.84\lt \{\sqrt j\,S\}\lt .99\quad(j=1,3,5,6).                      \tag{1}
```
Take $k=\lfloor S\rfloor$. Since $S=\sqrt{2M}+\sqrt7/2+O(1/S)$,
both $M-C(k)$ and $C(k+1)-M$ are positive of order $k$.
Thus row 4 is absent and row 1 costs $k+1$.

For $j=3,5,6$ the index $\lfloor\sqrt j S\rfloor$ misses both targets
by order $k$ because
$`\sqrt j/2+.84/\sqrt j>\sqrt7/2`$. Indeed at this index
$`H_j=S^2/2-S(\sqrt j/2+\{\sqrt j S\}/\sqrt j)+O(1)`$.
The bonuses are bounded. By the [seven-row formula](../seven-rows.md)
these rows cost at least $S+.01/\sqrt j+o(1)$ in normalized units
for $0\le ck\le.002$. In the two designated rows the preceding
index likewise misses by order $k$, using
$`\sqrt2-.0002>\sqrt7/2`$ for row 2. Also $`H_7(p_7)=M+2`$ and
$`H_2(p_2)-M`$ is positive of order $k$ by (1).
Hence both targets use integer lists at the designated indices.

At each such index the longest feasible length $l_i$ gives price
```math
\frac{p_i-cl_i}{\sqrt{(i-c)(1-c)}}
=\frac{p_i}{\sqrt i}+\frac{i-1}{2i}\,ck+o(1),
```
uniformly here since $`l_i=p_i/i+O(\sqrt k)`$. At target $M$ row 7
starts cheaper, and at $ck=.002$ it is dearer by (1) and
$`(3/7-1/4)\cdot.002>.0002`$. At their crossing both are below
$S+.001$, strictly ahead of all other rows. At **that same shift**
the two prices for $M+1$ are strictly higher by the exact formula
and the length drops in Section 1. This proves the endpoint claim.
The [integer classification](../maxgain/all-integer.md) and
[nonintegral classification](../maxgain/all-nonintegral.md) exhaust
the minimizers at these winning indices. The two sets of lists are
distinct since row 7 contains main entries larger than every row-2 entry.

## 3. Infinitely many parameters

Take $t/Q$ in a closed interval of positive length around $1.86659$,
small enough that the first inequality of (1) holds for large $h$.
Indeed $`S\sim28\sqrt7\,PQt^2`$ and
```math
\frac{p_2}{\sqrt2}-S
=\frac{\sqrt2-\sqrt7}{2}
 +\frac{(n-m)^2}{\sqrt2(\sqrt n+\sqrt m)^2}+o(1)
=\frac{\sqrt2-\sqrt7}{2}+\frac{(t/Q)^2}{4\sqrt2}+o(1).
```

We show that for a set of $h$ with bounded gaps a positive fraction
of the $N\asymp Q$ eligible integers $t$ satisfy (1).
Any nonzero integer Fourier mode of the four phases is quadratic in $t$ with
leading coefficient $P Q\rho$, where
$`\rho=28\sum_{j=1,3,5,6}b_j\sqrt{7j}\notin\mathbb Q(\sqrt{14})`$
by independence of squarefree radicals.

Put $L=15+4\sqrt{14}$. For any fixed such $\rho$ and $`C>0`$,
the indices with $`Q^2\|PQ\rho\|\le C`$ have density zero, where
$`\|\cdot\|`$ denotes distance to the nearest integer. At these indices
there are integers $a_h=B L^{2h}+O(L^{-2h})$ with
$B=\rho/(4\sqrt{14})$. If a fixed positive gap $r$ recurred
infinitely often between two such indices, the numbers
```math
L^{2h}(a_{h+r}-L^{2r}a_h)\in\mathbb Z[\sqrt{14}]
```
would be bounded in both real embeddings. The conjugates tend to
$B(L^{2r}-L^{-2r})$. Only finitely many ring elements are bounded
in both embeddings, forcing $B\in\mathbb Q(\sqrt{14})$, a contradiction.
Thus the gaps tend to infinity.

Take a continuous function between zero and one supported inside
the box in (1), of mean $`\eta>0`$. Approximate it uniformly within
$\eta/4$ by a trigonometric polynomial. If fewer than $\eta N/4$
choices hit the box, some nonconstant mode of this fixed polynomial
has exponential average bounded away from zero. By the elementary
[differencing estimate in Section 3](eleven-three.md) this forces
$`Q^2\|qPQ\rho\|\ll1`$ for some bounded positive integer $q$.
There are only finitely many possible $q\rho$. Each exceptional
set has gaps tending to infinity by the preceding paragraph, so their
union cannot cover arbitrarily long blocks. This proves the claim.
The successful $Q$ therefore have bounded successive ratios. Take
$Q\asymp X^{1/8}$ sufficiently small that all the resulting targets
$M\asymp Q^8$ lie below $X$. They are distinct since $R$ increases
with $t$.

For a finite example take $h=10$, $t=145654734223480$.
The four fractional parts in (1) start with $.96,.94,.85,.85$
and the first gap is $.0001227058\ldots$. The [inverse query](../inverse.py)
at $ck=.0001,.002$ gives winners 7 and 2 respectively.
