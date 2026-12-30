# Every permitted fourth score occurs infinitely often

Fix $\ell\ge2$. Choose one of the three rows below with $\ell\ne j$
and one lower label $e$ indicated in the same line.
Use $M=d\binom R2+UR-j$.

| $d$ | $U$ | $j$ | $e$ | $D$ |
|---:|---:|---:|:---|:---|
| 6 | 5 | 2 | 2, 3, 5 | $112-48\ell$ |
| 6 | 6 | 3 | 2, 3, 5 | $180-48\ell$ |
| 7 | 5 | 2 | 2, 3, 5, 6 | $121-56\ell$ |

**Theorem.** Count $M\le X$ with a first exit from the specified
higher row to label $e$ giving [four exact scores](four-hits.md)
at offsets $0,1,j,\ell$. This count is asymptotic to
```math
 \boxed{\displaystyle \frac{2^{3/4}}{\sqrt d}\,K I_{de}\,X^{1/4} .}
```
Every coefficient is strictly positive. In particular **any**
permitted set of offsets occurs infinitely often, even with
prescribed rows. For four consecutive scores sum all ten terms
with $\ell=5-j$. The coefficient is **$0.00554456906\ldots$**.
All these shifts are cubic. In general a pure exit can contribute
only finitely many times at a fixed $\ell$, since its excess
grows at least linearly in $k$.

## 1. The constant

Use the positive integral $I_{de}$ in
[the frequency theorem](record-density.md#1-constants-and-the-distribution-of-the-shift).
Put $a=2U-d$, $z=-\ell$, so $D=a^2+8d(j+z)$.
All these discriminants are negative except $D=84$ in the
middle row at $\ell=2$. In particular none is a square.

Write $f$ for the fundamental discriminant of $\mathbb Q(\sqrt D)$,
$\chi_f$ for its quadratic character and
$L(1,\chi_f)=\sum_{m\ge1}\chi_f(m)/m$. Set
```math
\begin{aligned}
 g(s)&=\frac12\#\{t\bmod 2s:
 dt^2+at-2(j+z)\equiv es(s+1)\pmod{2s}\},\\
 K&=\frac{L(1,\chi_f)}{\zeta(2)}
 \prod_{p\mid 2dD}
 \left(\frac{1-\chi_f(p)/p}{1+1/p}
                   \sum_{h\ge0}\frac{g(p^h)}{p^h}\right).
\end{aligned}                                                 \tag{1}
```
The product is over primes. The local series converge even for
imprimitive discriminants. The same formula works in the proof
below with any fixed integer $z$ making $D$ nonsquare.

Here are the values for consecutive hits. The last column sums
the coefficients over all permitted $e$ on that line.

| $D$ | $f$ | $K\zeta(2)/L(1,\chi_f)$ at even $e$ | At odd $e$ | Sum |
|---:|---:|---:|---:|---:|
| $-32$ | $-8$ | $3/4$ | $1$ | .00295034408 |
| $84$ | $21$ | $3/4$ | $3/2$ | .00215370000 |
| $-47$ | $-47$ | $7/12$ | $7/12$ | .00044052497 |

To check the local factors for $d=6$, the positive-exponent
coefficients $g(2^h)$ are $1,0,\ldots$ or $1,2,0,\ldots$ at
$D=-32$, and $0,0,\ldots$ or $2,0,\ldots$ at 84, in order of
even and odd $e$. For the first case divide the congruence by
2 and multiply by 3 to get
$(3t+1)^2\equiv-2+3e2^{h-1}\bmod 2^h$. For the second use
$3t(t+1)-1\equiv e2^{h-1}\bmod 2^h$. At 3 there is one root
in each power for the first and none for the second. For $d=7$
the derivative is odd, and $g(2^h)=g(7^h)=1$. The three
$L$-values are $1.11072073\ldots,0.68380725\ldots,2.29124193\ldots$.
One numerical method is to sum complete periods and expand
$1/(mf+i)$ at the start of each remaining period, using $|f|$
in place of $f$ for negative discriminants. After retaining the
linear term the summed error beyond $m=N$ is at most
$\sum_{m\ge N}m^{-3}$. Use $\chi_{-8}(i)=1$ for residues $1,3$,
$-1$ for $5,7$, zero otherwise, $\chi_{21}(i)=(i/3)(i/7)$ and
$\chi_{-47}(i)=(i/47)$ in Legendre symbols.

## 2. Reduction to two integer indices

For all sufficiently large targets the lower row must have
$M=eC(S)+uS+z$, $q=eS+u$, $u\ge13$, by
[the fourth-score rule](four-hits.md#2-where-can-the-fourth-score-come-from).
The greater price at shift zero must be the lower label's.
Use the [two-index calculation](record-density.md#2-which-integral-solutions-give-a-switch)
with $b=-j$, $h=0$ and this $z$. Explicitly put
```math
 P=2dR+a,\qquad Y=2q-e,\qquad Z=2u-e .
```
Then
```math
 P^2=8dM+a^2+8dj,\qquad d(Y^2-Z^2)=e(P^2-D),\quad
 P\equiv a\pmod{2d},\quad Y\equiv Z\pmod{2e},\quad Z\equiv e\pmod2 .
```
On each strict interior of the limiting winning region in that
calculation, $u$ grows as $\sqrt k$. Hence $-\,\ell$ is in the
allowed interval $1+L_e-u\le z\le0$ of the
[longest word table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
and the lower baseline really gives the fourth score. Conversely
the first-exit condition is necessary up to shrinking neighborhoods
of the boundary. Each target is counted once, since both rows
and the longest length are determined at that exit.

It remains to justify applying the [nonsquare count](nonsquare-count.md)
with these discriminants. Its limiting measure (2) gives the stated
coefficient by [integration](record-density.md#6-integrating-the-winning-condition).
We give the changes to the proof, including the negative case.

## 3. Why the same count applies

The norm-one change of variables in Section 1 of that count
preserves the same residues. Such a unit exists for each nonsquare
$de$ by the [bounded norm argument](../../forward/25-determinant.md#1-an-integral-change-of-scale).
The proof that $s\gt0$ still works. The period congruence is now
exactly (1). At odd primes outside $2dD$ there are two roots or
none according as the prime splits or stays inert. At the finitely
many other primes the numbers $g(p^h)$ are bounded in $h$.
Indeed a solution gives $(2dt+a)^2\equiv D\bmod p^h$.
For $h$ larger than the valuation of $D$ strip off that fixed
valuation. The remaining unit square congruence has at most two
roots at odd primes and four at 2, by factoring the difference
of two squares. Recovering $t$ and the extra parity costs only
a bounded factor. Thus the local corrections in (1) are absolutely
summable at 1 and the convolution in Section 2 of that count gives
$\sum_{s\le T}g(s)=KT+o(T)$.

At $D\gt0$ the real-form reduction in Section 3 applies verbatim.
For $D\lt0$ the form $sX^2+xXY+dlY^2$ is positive definite.
Take a shortest nonzero lattice vector for its first column and
complete it to a basis of determinant one. Reduce the middle
coefficient to absolute value at most the first by adding multiples
of the first column. The last coefficient is at least the first
by minimality. Thus the first coefficient is at most $\sqrt{|D|/3}$,
and the discriminant bounds all three. There are finitely many
classes. The stabilizer is finite by positive definiteness, so
count every basis and divide by its order. In the notation there,
$\sigma=F(V)$ for a fixed positive definite form $F$. A fixed
linear change followed by polar coordinates gives
$dV=\mathrm{const}\,d\sigma\,d\phi$ on a compact annulus,
where $\phi$ is the angle.

The counting of bases and the phase argument in Sections 4 and 5
now apply without change. They require a nonzero first coefficient
and rational independence of $1,\sqrt{de},\beta$, guaranteed by
the distinct squarefree parts of the labels. In either signature
the constant density is positive. Indeed the form with
$s=1,x=a,l=-2(j+z)$ satisfies the residue conditions, so at
least one basis class is allowed. Each such class has positive
density by the primitive-column calculation there. Matching one
period gives the constant $K/d$ from (1), proving $K\gt0$ as well.
The change back to the target in Section 6 is independent of the
sign of $D$. This proves the theorem.
