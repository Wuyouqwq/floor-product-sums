# XX D. A local law at every jump size

Use [the row counts](20-hits.md), $`m_d=\beta_d+(d-1)\lambda/(2d)`$,
$\mathcal D=(2,3,5,6,7)$, and put $s_d^0=1/\sqrt d$.
Let $D_{c,N}(h)$ count the open jumps of size **exactly** $h$
in rows $1\le k\le N$ for one common $`c>0`$. Write
```math
\Psi_d(\lambda,v)=
\mathbf1_{0\le v\lt s_d^0}(1-m_d-v)_+
     \prod_{\substack{e\in\mathcal D\\ e\ne d}}
              [1-\sqrt e(m_d+v-m_e)]_0^1,\qquad
a=6\sqrt5-9\sqrt2 ,
```
where the brackets truncate to $`[0,1]`$. Put
```math
Q(\lambda)=\frac{2\Psi_6(\lambda,0)}{\sqrt6}
           +\frac{2\Psi_7(\lambda,0)}{\sqrt7}
           +\frac{\Psi_2(\lambda,a)}{\sqrt2}.
```

**Theorem.** For every $`\epsilon>0`$, uniformly in all integers
$`h\ge2,\ N\ge1`$ and $`0<c<1`$, write $M=\min(N,\Lambda/c)$. Then
```math
\boxed{\begin{aligned}
D_{c,N}(h)&=\int_0^M
  \left(\sum_{d\in\mathcal D}\frac1{\sqrt d}
       \Psi_d\left(ct,\frac{h^2}{2dt}\right)
             +[h=2]Q(ct)\right)\,dt
             +O_\epsilon(M^{1/2+\epsilon}).
\end{aligned}}                                                 \tag{1}
```
The unit jumps have the different law of [Part XX B](20-law.md),
obtained by subtracting the $B$ count from the $L$ count.
In particular, if $cN\to0$, all $3\le h=o(\sqrt N)$
have the same leading count
```math
\left(\sum_d\Psi_d(0,0)/\sqrt d+o(1)\right)N
                =(0.894166721586\ldots+o(1))N .
```
The two-point jumps have the additional term $Q(0)N$, giving a
coefficient $0.914104185850\ldots$ in place of $0.894166721586\ldots$.
Whenever $M\to\infty$, the common leading term for $3\le h=o(\sqrt M)$
is the integral in (1) with its second argument replaced by zero,
by splitting off $t=o(M)$ and using continuity on the remainder. The square-root error in (1) is per height.
It permits summing intervals of heights that shrink on the scale
$\sqrt M$. We give the proof because the weak law for scaled
heights does not by itself give such a statement.

## 1. Jumps within a column

It is enough to work with large rows $`K\le k<2K`$, $ck\le\Lambda$,
stopping anywhere within that range. The stable part contributes
no nonunit jumps except possibly in bounded small rows. Use the
exact rule of [Part II, Section 1](02-transition.md), valid uniformly
for all sufficiently large $k$. Write $`s_d=z_d/d`$.
The ordinary columns have centers $t=P s_d$, and their completed
integer heights are $H_d(P)$ plus the stated ordinary bonuses.
Every strictly positive fixed offset at zero shift is strictly less
than its own grid spacing by the tables there. All offsets vary by
$O(1/K)$ here. The special fourth-root offers and the two stable
ones raise the baseline by at most two, in unit steps. Indeed
the first fourth-root price precedes the second by
$1/6+O(1/K)$, by Part II, Section 6, and the stable prices
are strictly ordered.

Call a row separated when all the relevant centers avoid each other
and the endpoints by $D/\sqrt K$, for a sufficiently large fixed
$D$. Include the centers just outside the row in these tests.
Only $O_\epsilon(K^{1/2+\epsilon})$ rows fail them by the rectangle
estimate of Part XX B, Section 2. Each costs $O(1)$ for a **fixed**
$h\ge2$, even during collisions. Indeed in Part XX A only boundedly
many blocks can be partially visible. Each fully visible large block
has just one nonunit jump $n-\ell_d$, with
$\ell_d=(0,0,1,2,2)$ in root order, and these sizes do not repeat
in the column. All remaining offers have boundedly many jumps.

In a separated row consider a single column and let $R$ be the
best earlier score outside this column, before its rising part.
On completing the column, the only candidates for additional
nonunit jumps are the fixed offsets considered in Section 4.
During the rising part one may use a constant $R$ at the cost of
discarding rows where an earlier offset of a different root or
a baseline offer falls within $O(1/\sqrt K)$ of the center.
This is still $O_\epsilon(K^{1/2+\epsilon})$ rows. For an earlier
offset the test is a translated strip in $`y_e=\{t/s_e\}`$, and
for a baseline offer it is a strip in $`x=\{t\}`$ with a constant
or affine center in $ck$. These are the same rectangle estimates.
A different root may have its ordinary center before the rising
part and its later offset after it. Only the earlier available
score enters $R$. In all cases
```math
R=\max\big(C(k),\ \max_e H_e(P_e)\big)+O(1),                   \tag{2}
```
where $`P_e s_e`$ is the last center of root $e$ strictly before
$t$. A point before the row can be included, since its height
is below $C(k)$ for large $k$.

Put $n\equiv P\bmod d$ and use $B_n$ from Part XX A.
For $n\ge13$ the sole nonunit jump of a complete block is
$h=n-\ell_d$, up to $B_n$. Its full size survives if and only
if $R\le B_n-h$. For the last blocks we give the complete short
calculation. For each $1\le n\le12$, start with
$`B_{n+d}+F_0(d-2,n+d)+I_d(d-2,n+d,P)`$, the preceding peak.
Take successive differences of the running maximum as one inserts
```math
B_n+F_0(s,n)+I_d(s,n,P),\qquad
                 s=0,\ldots,\min(n-1,d-2),
```
using [Part II, Section 4](02-transition.md), where the cap on
$P$ is inactive. The neutral price adds nothing after the last
block. Here are all resulting jumps of size at least two,
before comparison with $R$. Each index $n$ in the table belongs
to its own residue $P\equiv n\bmod d$.

| $d$ | Starts of size $n-\ell_d$ for $n\le12$ | Other jumps, all of size 2, as $(n,s)$ |
|---:|---|---|
| 2 | $2,\ldots,12$ | |
| 3 | $2,\ldots,12$ | |
| 5 | $3,\ldots,12$ | |
| 6 | $5,\ldots,12$ | $(8,3),(9,4),(10,4)$ |
| 7 | $4,\ldots,12$ | $(9,4),(10,5)$ |

For example the sixth-root jump at $n=8,s=3$ uses labels
$2,2,3,3,3,3,4$ in the low tail, in place of eight unit labels
and two mains. These seven labels have total 20 and internal
score 24, giving a net increase of $24-2\cdot8-6=2$.
For $h\ge3$ each root therefore has exactly one candidate of
that full size in one residue. For $h=2$ the respective numbers
over all residues are $1,1,1,3,3$.

## 2. Shortened jumps via an integer equation

After cutting the sequence of scores from below at $R$, the
first surviving jump may be shortened. Uniformly in $h$, there
are $O_\epsilon(K^{1/2+\epsilon})$ such jumps of size $h$
in the entire interval of rows. To see this, write
$R=H_e(Q)+O(1)$ with $`e\in\mathcal D\cup\{1\}`$, using $Q=k$
for the baseline. The new score must be $B_n+O(1)$. Consequently
```math
e(2P-d)^2-d(2Q-e)^2=e(2n-d)^2+8de h+O(1).                  \tag{3}
```
There are boundedly many integral choices in the final $O(1)$.
Here $P,Q\asymp K$, $n,h=O(\sqrt K)$. For each $n$,
(3) allows only $O_\epsilon(K^\epsilon)$ pairs. In the case
$e=d$ factor the difference of squares and use $`Q<P`$.
Otherwise $ed$ is nonsquare and after multiplication by $e$
the equation is $X^2-edY^2=L$ with $`0<|L|\ll K`$.

Here are details of the latter divisor bound. Divide out the greatest
common divisor of $X,Y$, whose square divides $L$.
In the primitive equation of norm $L'$ the coordinate $Y$
is invertible modulo $`|L'|`$. The residue $X/Y$ has square $ed$
there. For fixed $ed$ there are $O_\epsilon(K^\epsilon)$
such roots by prime powers and the divisor bound. Outside $2ed$
each root modulo a prime is simple and lifts uniquely. At the
finitely many other primes first remove the fixed valuation of
$ed$, leaving boundedly many choices, since an odd unit has
at most four square roots modulo powers of two. If $`|L'|=1`$
use just one class. For any two solutions in a class the ratio
of their $`X+\sqrt{ed}\,Y`$ is an integral combination of
$1,\sqrt{ed}$ of norm one, by the residue congruence.
Distinct positive ratios above one are bounded away from one,
since their rational part is an integer greater than one.
The values for positive $X,Y=O(K)$ thus give at most
$O(\log K)$ solutions per class. All divisor and logarithmic
factors can be absorbed by decreasing $\epsilon$. This proves
the claim on summing over $n$, since an anchor $P$ determines
its row. This argument does not require an equidistribution theorem
for the rounding of the last partially visible block.

## 3. Full jumps

In the notation of (3) of [Part XX B](20-law.md), let
$\Delta'$ denote the minimum before taking the positive part.
By (2) and the uniform expansions there, the condition for a full
jump in a specified residue is
```math
\Delta'\ \ge\ \frac{h^2}{2dk}+O\big((1+h)/K\big).           \tag{4}
```
This means that outside a band of the stated width the leading
test decides the comparison. Indeed the new score is
$C(k)+k(x-m_d)-n^2/(2d)+n/2+O(1)$, and $n=h+O(1)$.
The preceding score in this column is the new score minus $h$.
For a candidate with $h=O(\sqrt K)$ all these prices lie
within $O(1/\sqrt K)$ of the center. They belong to the row
for our separated anchors. We can assume the bound on $h$
with a sufficiently large absolute constant because both the
actual counts and the integrand vanish beyond it.

Evaluate (4) on each involved residue progression $P$ modulo
$d$, of density $1/(d s_d)=1/\sqrt d+O(1/K)$ per unit budget.
The rectangular test in Part XX B has moving level
$v=h^2/(2dk)$ of variation $O(K^{-1/2})$ on blocks of length
$\lceil\sqrt K\rceil$. Thus all faces including the error strips
in (4) give total count error $O_\epsilon(K^{1/2+\epsilon})$.
The same-grid condition $`v<s_d`$ is deterministic. Only
$O(\sqrt K)$ rows have $`|v-s_d|=O(K^{-1/2})`$, since near that
positive spacing the level decreases at rate comparable to
$1/K$. Replace $s_e$ by $s_e^0$ and $k$ by $t$ at the
same cost. The volume is then $\Psi_d(ct,h^2/(2dt))$. Its
total variation on the dyadic interval is bounded independently
of $h,c$, by monotonicity of the two arguments and the one
possible cutoff. Its sum can therefore be replaced by the integral
with the progression density above. For $h=2$ all these volumes
can use $v=0$ at cost $O(1)$ in the interval, accounting for
the first two terms in $Q$.

## 4. Delayed offers

At zero shift the fixed positive offsets in Part II are strictly
ordered at each residue, with their scores increasing by one from
the neutral bonus, except at $`d=2,\ P`$ even. For clarity, the
following are the lists of offsets, in score order, rounded with
absolute error below $10^{-5}$. They follow by substituting
$a_i=i$ in the tail prices and subtracting the neutral price.
The comparisons persist for all sufficiently small shifts.

| $d$ | Residue | Offsets |
|---:|---|---|
| 2 | 0 | $.531563,.688486$ |
| 2 | 1 | $.573738,.646311$ |
| 3 | 0 | $.288675,.519324$ |
| 3 | 1,2 | $.288675$ |
| 5 | 0 | $.223607$ |
| 5 | 1 | $.111803,.217718$ |
| 5 | 2 | $.111803,.223607,.290291$ |
| 5 | 3 | $.111803,.223607$ |
| 5 | 4 | $.111803,.217718,.290291$ |
| 6 | 1 through 5 | $.163299$ |

The exception is a jump from $H_2(P)+1$ to $H_2(P)+3$ at
offset $a+O(c)$, after the cheaper mixed list. Outside the excluded coincidence strips it survives at
full size precisely when no other offer has reached $H_2(P)+2$
strictly earlier. A tied higher offer would also have to be
excluded at an exact coincidence. Since $`0<a<s_2^0`$, at the shifted anchor
$t+a+O(c)$ this is exactly the record comparison with the
competitors' latest centers, with level $a$ in place of zero,
up to error strips as before. Explicitly it requires
$`m_2<x<1-a`$ and
```math
s_e\{(t+a)/s_e\}\gt m_2+a-m_e\quad(e\ne2)
```
up to strips of width $O(1/\sqrt K)$. If another rising part
meets this delayed price the same strips cover it. The even
residue has density $1/\sqrt2+O(1/K)$, yielding the last term
of $Q$. This proves (1) by dyadic summation.
