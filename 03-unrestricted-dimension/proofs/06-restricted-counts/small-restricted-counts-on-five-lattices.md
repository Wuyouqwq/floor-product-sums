# When the five noninteger lattices admit one to three exact optimizers with at most three distinct positive values

Let the minimum sum be $g(M)$. Among exact optimizers whose coordinates sum to this value and whose floored pairwise products sum to exactly $M$, let $K_3(M)$ count those with at most three distinct positive values, ignoring permutations and zeros. We consider only the five noninteger lattices with $g(M)=p/\sqrt d$ and $`d\in\{2,3,5,6,7\}`$. The tables below list all cases of $K_3=1,2,3$ by deficit. The same parameters may occur on several plateaus.

To prove completeness it suffices to construct four distinct qualifying optimizers for every sufficiently large deficit. Section 2 gives bounds for a finite enumeration. Sections 3–5 progressively narrow the range requiring individual counts. Computing the total count $N(M)$ without a restriction on distinct values for each cell then gives the lists in the following three articles.

[Five total counts when exactly one optimizer qualifies](../../05-few-distinct-values/one-optimizer-with-at-most-three-values.md) · [Nineteen total counts when exactly two qualify](../../05-few-distinct-values/two-optimizers-with-at-most-three-values.md) · [Twenty-five total counts when exactly three qualify](../../05-few-distinct-values/three-optimizers-with-at-most-three-values.md) · [Code to reproduce the calculation](../../../lab/native/joint/k3others.py)

## 1. The lists

Use the [minimum-sum formula](../../01-minimum-sum/minimum-sum-formula.md) to determine that the minimum sum is $p/\sqrt d$, with $d=2,3,5,6,7$. Write
```math
 p=dn+j,\quad 0\le j \lt d,\qquad h=d\binom n2+nj-M.
```
The final columns of both tables give deficits $h$. If a row lists several values of $j$, it applies to every listed $j$. A dash or an omitted residue means that the corresponding count cannot occur. Cases omitted from both tables have count zero or at least four. Corrections for three small targets follow the tables.

| $d$ | $j$ | Exactly one | Exactly two |
|---:|---:|---|---|
| 2 | 0 | 1, 3, 7, 19, 43 | 0, 5, 11, 13, 17, 31, 53, 73, 109, 127, 271 |
| 2 | 1 | 0 | 1, 2 |
| 3 | 0 | — | 1 |
| 3 | 1, 2 | — | 0 |
| 5 | 0 | −1 | — |
| 5 | 1 | — | 2 |
| 5 | 2 | — | 1 |
| 6 | 0 | — | 7, 19, 79, 157, 199 |
| 6 | 2, 4 | — | −1 |
| 7 | 0 | — | −2 |
| 7 | 3, 4 | — | −1 |

**Exactly three qualifying optimizers** occur in the following cases only.

| $d$ | $j$ | $h$ giving exactly three |
|---:|---:|---|
| 2 | 0 | 9, 23, 25, 37, 47, 49, 61, 63, 67, 71, 79, 97, 103, 115, 139, 151, 157, 179, 295, 337, 487, 1819 |
| 2 | 1 | 3 |
| 3 | 1, 2 | 1 |
| 5 | 3 | 1 |
| 6 | 0 | 1 |

For example, at $M=2713$ we have $d=2,\ p=106,\ j=0$. Looking up $h=53\cdot52-2713=43$ gives $K_3=1$.

**Three small targets require separate treatment.** The tables count optimizers on the main lattice that can be completed with copies of the main numerator $d$. For the following targets we must also count optimizers omitted from the tables.

| $M$ | $(d,p,h)$ | Tabulated count | Reason for correction | Actual $K_3$ |
|---:|:---:|---:|:---|---:|
| 8 | $(6,12,-2)$ | 0 | Main numerator 6 absent | 1 |
| 17 | $(3,12,1)$ | 2 | Two off-lattice optimizers | 4 |
| 31 | $(5,20,-1)$ | 1 | One off-lattice optimizer | 2 |

There is also the integer minimum-sum case $M=32$. See the [conditions for exactly two qualifying optimizers](../../05-few-distinct-values/two-optimizers-with-at-most-three-values.md).

## 2. Reduction to counting at most two distinct remaining numerators

Remove all copies of numerator $d$. We call the remaining numerators residual numerators. By the [remainder theorem](../../02-counts-and-inverse-questions/recurring-counts.md), the [partition formula for the square-root-of-2 lattice](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md) and the [counting bounds for at most three distinct positive values](counting-with-at-most-three-values.md), the residual lists counted below can always be completed with copies of $d$. For $M>381$ every lattice optimizer contains the main numerator $d$. We check the first 381 targets against [all real optimizers](../../../04-computations/exact-results-through-381.md). An optimizer with exactly three distinct residual numerators and no main numerator occurs only at $M=8$.

Use $u$ copies of $a$ and $v$ copies of $b$ as residual numerators. The two numerators are positive, distinct and different from $d$. Either multiplicity may be zero. Write
```math
 F_b(v)=v\{b(b-d)+(b^2\bmod d)(v-1)\},\qquad
 w=2dh-j(d-j).
```
The conditions are exactly
```math
 au+bv\equiv j\pmod d,\qquad
 F_a(u)+F_b(v)+2(ab\bmod d)uv=w. \tag{1}
```

**Exhaustive enumeration for small deficits.** Suppose $h\le H$ and put $a_0=1+\lfloor d^2/4\rfloor$ and $B_0=2dH+\lfloor a_0^2/4\rfloor$. All five values of $d$ are squarefree. If $d\nmid b$ then $F_b(v)\ge v^2-a_0v$. If $d\mid b$ and $b\ne d$ then $F_b(v)\ge 2d^2v$. The cross term is nonnegative, so each $F_b(v)\le B_0$. Hence for each numerator that occurs,
```math
 b\le\frac{d+\sqrt{d^2+4B_0}}2,\qquad
 v\le\max\left(\frac{a_0+\sqrt{a_0^2+4B_0}}2,\frac{B_0}{2d^2}\right).
```
The routine small generates these cases individually, counting first the empty list, then one distinct numerator, and for two distinct numerators only $a<b$. Start with $H=80$ and finally raise the bound to cover the cases left in Section 5.

**Checking optimizers outside the tables.** At $M=8$ divide $(2,3,3,4)$ by $\sqrt6$, with no need to add copies of 6. The two off-lattice optimizers for denominator $\sqrt2$ occur only at $p=4k\ge20,h=2k-4$. Here $h$ is even and at least 6, and there are already at least four lattice optimizers. The counting bounds cited above cover all other cases directly. On the square-root-of-6 lattice, both positions $(j,h)=(0,-2),(3,-1)$ require four distinct positive values whenever copies of 6 must be added, so these positions are absent from the tables.

## 3. A general construction for sufficiently large deficits

Assume $h>80$ throughout this section. Take the largest $U$ satisfying $d\binom U2+jU\le h$ and put
```math
 t=dU+j,\qquad r=h-d\binom U2-jU.
```
Since $0\le r<t$, a first optimizer uses $t-r$ copies of 1 and $r$ copies of $d+1$. We now seek three further optimizers, taking care never to count the first one again.

**Starting with one numerator and appending copies of $2d$.** Start with $u$ copies of $b$ alone and calculate $j=bu\bmod d$ and $h_0=(F_b(u)+j(d-j))/(2d)$. If $h_0<h$ and $h_0\equiv h\bmod d$, simply append $(h-h_0)/d$ copies of $2d$. Different starting multisets give different optimizers, all containing $2d$.

The routine seeds tries the empty multiset and the choices $1\le b,u<2d^2$ with $d\nmid b$. For every cell $(j,h\bmod d)$ reached, take three distinct starting multisets. In the order $d=2,3,5,6,7$ the required values of $h_0$ are bounded by 9, 12, 46, 107 and 64, respectively. For the square-root-of-6 lattice the small table in Section 2 also covers 81 through 107. The remaining cells are precisely Class C in the [three-class criterion](counting-with-at-most-three-values.md). In these cells one numerator not divisible by the lattice parameter together with any number of divisible numerators cannot satisfy the congruence conditions.

| $d$ | $j$ | $h\bmod d$ |
|---|---|---|
| 2, 3, 5, 7 | 0 | Nonzero |
| 6 | 0 or 3 | 1, 4 |
| 6 | 2 or 4 | 1, 3, 5 |

## 4. Constructing an optimizer from two roots of a congruence

This is the key to covering infinitely many deficits. Take $b<c$ with both numerators congruent to the same residue $e=1$ or $d-1$ modulo $d$, excluding $(1,d+1)$. Use only these two residual numerators, both with positive multiplicity. Put
```math
 A=\frac{b(b-d)+d-1}{2d},\quad C=\frac{c(c-d)+d-1}{2d},
 \quad D=C-A,\quad L_b=2dA-d,\quad L_c=2dC-d .
```
Here $A,C$ are nonnegative integers. Write $s$ for the total number of residual entries, including $v$ copies of $c$. Equation (1) becomes
```math
 s\equiv ej\pmod d,\qquad
 s(s+L_b) \lt w \lt s(s+L_c),\qquad
 s(s+L_b)\equiv w\pmod{2dD}. \tag{2}
```
Since $v=(w-s(s+L_b))/(2dD)$, the two strict inequalities are precisely $0<v<s$. Distinct triples $(b,c,s)$ necessarily yield distinct optimizers.

**Length of the admissible interval.** Set $J=ej\bmod d$ and $s=dz+J$. The positive roots at the two endpoints determine an open interval for $z$ of length
```math
 D-\frac{L_c^2-L_b^2}{2d(\sqrt{L_c^2+4w}+\sqrt{L_b^2+4w})}
 \ \ge\ D-\frac{dD(A+C-1)}{2\sqrt w}.
```
Use only pairs of numerators with $D>1$ and $\gcd(D,2d)=1$. The condition modulo $2d$ holds automatically by the choice of $J$, leaving a quadratic congruence modulo $D$. If two roots in $z$ modulo $D$ have circular distance at least $G>0$, the largest gap between consecutive roots is at most $D-G$. Hence whenever
```math
 w\ge B=1+\left\lfloor\frac{(dD(A+C-1))^2}{(2G)^2}\right\rfloor ,
 \tag{3}
```
the open interval must contain a root. The additional 1 accounts for the strict inequalities.

**Estimating root separation.** For each $p^\alpha\parallel D$ put $m=D/p^\alpha$. Solve
```math
 (dm i)^2\equiv L_b^2+4w\pmod p,\qquad 0\le i\le(p-1)/2.
```
Discard the numerator pair if there is no solution or if $i=0$ and $\alpha>1$. For $i=0,\alpha=1$ we may use a repeated root. For $i>0$ there are two simple roots, each of which lifts one digit at a time to a root modulo $p^\alpha$, since each step requires solving only a linear congruence with nonzero coefficient.

Fix the roots at the other prime powers and interchange just these two simple roots. The two values of $z$ differ by a multiple of $m$. Dividing the difference by $m$ gives $\pm i$ modulo $p$. Thus the circular distance is at least $mi$. We can take $G$ to be the maximum of $mi$ over these prime powers. If all are zero, discard the pair.

**Obtaining several optimizers from one numerator pair.** If $k$ primes have $i>0$, interchange the two roots at the prime giving the largest $G$. At each of the other $k-1$ primes there are two independent choices. This yields $2^{k-1}$ disjoint pairs of roots, each satisfying the separation bound above. Thus $w\ge B$ guarantees $2^{k-1}$ distinct optimizers. The program conservatively records only $\min(k,3)$.

## 5. Finite verification after sieving

From the project root run [k3others.py](../../../lab/native/joint/k3others.py) with `python -B -X utf8 lab/native/joint/k3others.py`. The program uses only the Python standard library. Leave assertions enabled. It recomputes the residue table on the spot without reading any earlier certificate.

**Intermediate range.** For $`81\le h\le 20\,000\,000`$ use pairs of numerators with $c\le90$. Write $s=dn+J$, fix each $s$ in turn and let $v$ run from 1 through $s-1$. Equation (2) gives the arithmetic progression
```math
 h=d\binom n2+Jn+sA+Dv.
```
For each deficit dense records only four states, namely 0, 1, 2 and at least 3. When three additional optimizers have yet to be found, direct tries $1\le a<b\le55$ in (1), with neither numerator a multiple of $d$ and excluding $(1,d+1)$. It takes $1\le u\le\lfloor\sqrt w\rfloor+d^2$, solves for a positive integer $v$ and checks by substitution into the original equation. Both steps need only find witnesses, so no other optimizers need be enumerated. The only unresolved cases are 14 deficits on the square-root-of-2 lattice, the largest being 1819, and 157 and 199 on the square-root-of-6 lattice, all with $j=0$. The small table of Section 2 gives their exact counts.

**Tail.** Suppose $`h>20\,000\,000`$. The program uses $c\le480$, keeping only pairs for which the prime factors of $D$ lie between 3 and 37 and the product of the distinct prime factors satisfies $r\le30000$. The threshold in (3) depends only on $w\bmod r$. Initially keep only $`w\ge2d\cdot20\,000\,000`$ and select the following classes from the residue table in Section 3.

- For $d=2$ take $w\equiv4\bmod8$.
- For $d=3,5,7$ retain $w\equiv0\bmod 2d$ and finally exclude $d\mid h$.
- For $d=6$ take $w\bmod72$ in $3,4,12,28,39,48,52$. For a given $w$ handle $j=2,4$ separately.

At each step narrow multiplies the modulus by the next prime coprime to the initial modulus and fully subdivides each remaining arithmetic progression. When the new prime is the largest prime factor of $D$, record the threshold for this numerator pair once per guaranteed optimizer, up to three times. Each cell stores only the three smallest thresholds. Once $w$ reaches the third smallest threshold, three additional optimizers are guaranteed and that part of the progression can be discarded. Each numerator pair enters just one batch. A progression with only one term left may be passed early to the individual check. In the end all progressions have been reduced to finite segments. Recover each $(j,h)$ individually and use finish to try $c\le90$ in the exact open interval in (2). Three additional optimizers are found in every case.

| $d$ | Intermediate cases passed to direct search | Small-table bound $H$ | Tail cases checked individually |
|---:|---:|---:|---:|
| 2 | 14 | 1,819 | 1,484 |
| 3 | 0 | 80 | 133 |
| 5 | 30 | 80 | 239,753 |
| 6 | 541 | 199 | 1,577,660 |
| 7 | 178 | 80 | 1,581,372 |

The program prints $(j,h)$ row by row for counts one, two and three, then outputs `OK`. Handling the three exceptional targets $M=8,17,31$ as in Section 2 gives the lists in Section 1.
