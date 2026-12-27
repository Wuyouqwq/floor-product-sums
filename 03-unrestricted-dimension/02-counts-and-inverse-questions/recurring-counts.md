# Why counts of exact optimizers recur on different plateaus

As the target decreases from [315](../../reader.html#score/315) to 309, the minimum sum remains $15\sqrt3$. From [513](../../reader.html#score/513) down to 507, it remains $19\sqrt3$. On both intervals the successive counts of exact optimizers are
```math
4,\ 2,\ 4,\ 11,\ 8,\ 12,\ 20 .
```
Adding four copies of $\sqrt3$ to an exact optimizer from the first interval raises the sum from $15\sqrt3$ to $19\sqrt3$ and increases the objective by $4\cdot45+3\binom42=198$. Conversely, **does every exact optimizer in the second interval contain at least four copies of $\sqrt3$?**

Yes. A vector lies on the lattice of step $1/\sqrt d$ if each coordinate is an integral multiple of that step. First find the [minimum sum](../01-minimum-sum/minimum-sum-formula.md) $g(M)$ subject to $\Phi(x)\ge M$, then count exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, ignoring permutations and zeros. Here we consider $d=3,5,6,7$. Separate [counting formulas](from-the-minimum-sum-to-the-count.md) cover $d=1,2$. For comparing two targets on the same plateau, see the [criteria for different step lengths](largest-one-step-drop.md).

## Matching indices on two plateaus

Suppose $g(M)=p/\sqrt d$ with a positive integer $p$. Write
```math
p=dn+j,\quad 0\le j \lt d,\qquad
H_d(p)=d\binom n2+nj,\qquad h=H_d(p)-M.
```
Here $H_d(p)$ is the sum of floored pairwise products for a vector consisting of $n$ copies of $\sqrt d$ and one entry $j/\sqrt d$, omitted when $j=0$. The deficit $h$ of the target from this reference value can be negative. For instance, when $d=6,\ j=0$, a vector of sum $p/\sqrt6$ can have $\Phi$ exceed $H_6(p)$ by 2. Writing $S$ for the right endpoint of the plateau, the index used in the [pointwise estimates](../03-growth-and-records/pointwise-bounds.md) is $\ell=S-M=h+S-H_d(p)$.

**Theorem.** On the $1/\sqrt d$ lattice the count of exact optimizers depends only on $(d,j,h)$. Denote it by $A_{d,j}(h)$. After deleting all numerators equal to $d$, the remaining numerator sum $W$ **automatically satisfies $W\le p$**, even for small $p$. Whenever the three parameters coincide, adding or deleting copies of $\sqrt d$ gives a bijection between the lattice solutions at the corresponding positions on two plateaus.

By the [lattice classification of real optimizers](../proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md), including exact optimizers off the lattice gives
```math
N(M)=A_{d,j}(h)+2[M=17]+[M=31].
```
A bracketed condition has value 1 if true and 0 otherwise. At $M=17$ there are two exact optimizers on the lattice and two off it. At $M=31$ there is one of each. Section 1 proves $W\le p$ and Section 2 computes $A$. Neither step depends on the classification of all real optimizers.

In the opening example the two plateaus have $p=45,57$, respectively, both with $d=3,j=0$, and we compare $h=0,\ldots,6$. Removing all 3s from the numerators of any corresponding lattice solution on the second plateau leaves a sum $W$ of at most 45. Hence the solution contained at least $(57-45)/3=4$ numerators equal to 3. Before applying the theorem, check that both sums equal the corresponding $g(M)$. For instance, $16\sqrt3$ gives reference value 360, but for [M = 360](../../reader.html#score/360) the minimum sum is $39/\sqrt2$.

## Which sequences decrease and which never do?

The table shows only $A_{d,0}(h)$ for $j=0$. Each step to the right increases $h$ by 1 and decreases $M$ by 1. Initial zeros indicate that the lattice has no corresponding solutions. To compute $N(M)$ on a given plateau, use only the indices covered by that plateau and apply the two corrections above.

| $d$ | $h=-2$ | $-1$ | $0$ | $1$ | $2$ | $3$ | $4$ | $5$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 0 | 0 | 4 | 2 | 4 | 11 | 8 | 12 |
| 5 | 0 | 1 | 11 | 7 | 16 | 20 | 33 | 58 |
| 6 | 1 | 8 | 27 | 27 | 49 | 74 | 110 | 148 |
| 7 | 2 | 8 | 32 | 44 | 57 | 92 | 124 | 176 |

For example, the plateau with $g(M)=24\sqrt5$ is $1{,}379\le M\le1{,}381$. Since $H_5(120)=1,380$, the indices from its right endpoint to the left are $h=-1,0,1$, with counts 1, 11 and 7.

For $d=3$ the [comparison of adjacent terms](../proofs/02-counts-on-a-plateau/root-3-two-drops.md) gives a complete criterion. The sequences for residues 1 and 2 increase strictly. For residue 0 a drop to the next term occurs only at $h=0,3$ and a tie only at $h=6,12$. In the step from $M=18$ to $M=17$, the two additional solutions off the lattice at the latter target turn the expected drop into a tie.

Across the five columns for [d = 5](../proofs/02-counts-on-a-plateau/root-5-only-drop.md) there is just one drop, from 11 to 7. For [d = 6](../proofs/02-counts-on-a-plateau/root-6-only-tie.md) all columns are nondecreasing, with the only tie between consecutive terms of 27 in column 0. For [d = 7](../proofs/02-counts-on-a-plateau/root-7-strict-increase.md) all seven columns increase strictly. Together with the cases $d=1,2$ and the remaining forms of the minimum sum, these results [determine changes in the count on any plateau](largest-one-step-drop.md).

**What happens if we replace residue $j$ by $d-j$?** Take $0<j<d/2$ and compare the two columns at the same $h$. Their leading asymptotic terms agree. For $d=3,6$ the sign of the difference is eventually determined by $h\bmod3$. For $d=5,7$, along any fixed arithmetic progression each column is strictly larger with limiting frequency $1/2$, and ties have limiting frequency zero. See the [comparison of complementary residue classes](../proofs/03-inverse-counts/comparing-mirror-sequences.md). To find targets with a prescribed count, see the [inverse counting theorem](why-54-never-occurs.md).

## What is the least increase over $d$ steps?

For each residue $j$ let $L_j$ be the smallest attainable index $h$ on the lattice. The next table gives **the minimum of $A_{d,j}(h+d)-A_{d,j}(h)$ over all $h\ge L_j$**. Entries in each list are ordered by $j=0,1,\ldots,d-1$.

| $d$ | $L_j$ | Least increase over $d$ steps |
|---|---|---|
| 3 | $0,0,0$ | $6,4,4$ |
| 5 | $-1,0,0,0,0$ | $32,32,29,37,35$ |
| 6 | $-2,-1,-1,-1,-1,-1$ | $109,135,115,110,115,132$ |
| 7 | $-2,-1,-1,-1,-1,-1,-1$ | $174,227,200,192,197,212,242$ |

For example, when $d=3,j=0$ the change from $h=1$ to $4$ is $2\to8$, an increase of exactly 6. The table gives the least increase over the entire lattice sequence. The proof first appends a numerator $2d$ and then uses a numerator $3d$ to reduce infinitely many comparisons to the first $3d$ differences in each column. Neither of the two corrections for solutions off the lattice affects a pair of targets $d$ apart on one plateau.

## 1. Why the remaining sum imposes no further constraint

List only the positive integer numerators $b_i$ left after deleting the copies of $d$. The list may be empty. For the complete list $(a_i)$, use $a_i a_k=d\lfloor a_i a_k/d\rfloor+(a_i a_k\bmod d)$ to expand $p^2$. In $p(p-d)-2dM$ each numerator $d$ has zero individual term and zero pairwise remainders. Hence
```math
W=\sum b_i\equiv j\pmod d,\qquad
I=\sum_i b_i(b_i-d)+2\sum_{i \lt k}(b_ib_k\bmod d)=2dh-j(d-j).
\tag{1}
```
Ordinarily we would also have to check $W\le p$ to append $(p-W)/d$ copies of $d$. We now show that every multiset satisfying (1) can be completed. Here $W$ denotes the remaining numerator sum. It is $I$ in (1) that the [pointwise estimates](../03-growth-and-records/pointwise-bounds.md) denote by $W$.

**An upper bound in terms of $h,j$ alone.** Put $V=2W-I$. Then
```math
V=\sum_i b_i(d+2-b_i)-2\sum_{i \lt k}(b_ib_k\bmod d),\qquad
W-dh=\frac{V-j(d-j)}2.
```
Replace each numerator by its least nonnegative residue modulo $d$ and delete zeros. The pair terms are unchanged and the individual terms do not decrease, since for $b=a+dk$ we have
```math
a(d+2-a)-b(d+2-b)=dk\,\bigl(2a-2+d(k-1)\bigr).
```
If $a=0$ and $k>0$, then $k\ge2$ because the numerator $d$ has already been removed. Thus we need only maximize $V$ over multiplicity sequences for the residues $1,\ldots,d-1$. The same replacement cannot increase $h$.

Let $n_a$ denote the multiplicity of residue $a$ and put $q_a=a^2\bmod d>0$ and $c_a=a(d+2-a)+q_a$. After replacement,
```math
V(n)=\sum_a n_a(c_a-q_an_a)-2\sum_{a \lt b}n_an_b(ab\bmod d). \tag{2}
```
Each individual term is at most $\lfloor c_a^2/(4q_a)\rfloor$. Thus finding the multiplicity sequences with $V(n)\ge0$ requires only finitely many comparisons. Negative values cannot improve the maximum of $W-dh$ or the minimum of $h$, since the single numerator $j$ (the empty list for $j=0$) already gives $W-dh=j,\ h=0$.

| $d$ | Number of multiplicity sequences with $V(n)\ge0$ | $R_j=\max(W-dh)$ |
|---|---:|---|
| 3 | 20 | $6,4,5$ |
| 5 | 142 | $20,16,17,18,19$ |
| 6 | 670 | $30,25,26,27,28,29$ |
| 7 | 1,048 | $42,36,37,38,39,40,41$ |

The code at the end verifies both this table and $L_j$. A common formula is $R_j=d(d-2)+(j\text{ if }j>0,\text{ otherwise }d)$. The nonzero residue columns attain their bounds with $2d-j$ copies of $d-1$, and the zero residue column uses $d$ copies.

**Using vectors of smaller sum.** Suppose $W>p$. Congruence gives $W\ge p+d$, hence $dh\ge p+d-R_j$. On the other hand, take $T=p/\sqrt d$ and put $u=\lfloor\sqrt2 T\rfloor$. Since $d=3,5,6,7$ we have $u/\sqrt2<T$, whence
```math
M\ge H_2(u)+1\ge u(u-2)/4+1>T^2/2-\sqrt2 T+7/4.
```
Here $M\ne1$ since $g(1)=2$. If $\Phi(x)\ge2$, either one pair has product at least 2 or two pairs each have product at least 1. In the first case use the arithmetic–geometric mean inequality directly. In the second, divide the entries into two groups with the endpoints of each pair in different groups. The product of the two group sums is then at least 2. Both cases give $T\ge2\sqrt2$, so $p>d$. Substituting into $2dH_d(p)=p(p-d)+j(d-j)$ yields
```math
(1+d/2-\sqrt{2d})p \lt R_j-11d/4+j(d-j)/2.
```
Using just $R_j\le d(d-1)$ and $j(d-j)\le d^2/4$ gives $p<40$ in all four cases.

Finally, for $d<p<40$ and each $`e\in\{1,2,3,5,6,7\}`$ take the largest nonnegative integer $u_e=\lfloor\sqrt{(ep^2-1)/d}\rfloor$ satisfying $u_e/\sqrt e<p/\sqrt d$ and check
```math
1+\max_e H_e(u_e)\le M\le H_d(p)-\max\{L_j,(p+d-R_j)/d\}.
```
Only $d=6,p=12,M=8$ remains. Here $h=-2$, and $W>12$ would require $W-dh=30$. The only residue list attaining this bound in (2) is six copies of $5$. Raising any to a larger numerator or adding any multiple of $6$ greater than itself strictly decreases $V$. Thus there can only be six copies of $5$, but this list has $W=30,h=0$, a contradiction. This eliminates the constraint $W\le p$ entirely.

## 2. Counting without tracking the sum

Given a multiplicity sequence $n$ for the nonzero residues, put $W_0=\sum a n_a$, $j=W_0\bmod d$ and
```math
h_0=\frac{2W_0-V(n)+j(d-j)}{2d}.
```
Raising a numerator $a$ to $a+dk$ increases $h$ by $ak+d\binom k2$ independently of the other numerators. Adding a numerator $dk$ with $k\ge2$ increases $h$ by $d\binom k2$. This gives the generating function
```math
\sum_h A_{d,j}(h)x^h
=\prod_{k\ge2}\frac1{1-x^{d\binom k2}}
\sum_{\sum a n_a\equiv j\pmod d} x^{h_0}
\prod_{a=1}^{d-1}
\left([u^{n_a}]\prod_{k\ge0}\frac1{1-u x^{ak+d\binom k2}}\right).
\tag{3}
```
Extracting coefficients separately in each residue class counts repeated uses of a numerator only once per multiset. To compute through $h\le H$, note that $h_0\le H$ implies $V(n)\ge-2dH$. The finite comparison used for (2) therefore suffices.

**Why is the increase over $d$ steps strict?** Suppress the fixed parameters $d,j$. Adding a numerator $2d$ maps level $h$ bijectively onto the multisets at level $h+d$ containing $2d$. Thus the difference $D(h)=A(h+d)-A(h)$ counts precisely the multisets at level $h+d$ without $2d$. Adding a numerator $3d$ to one of these still leaves it without $2d$, so $D(h+3d)\ge D(h)$. Checking $L_j\le h<L_j+3d$ finds the global minimum. It suffices to compute through $4d$.

**Every fixed finite initial segment occurs on infinitely many plateaus.** Along $p=dn+j$ the fractional parts $`\{p\sqrt{e/d}\}`$ for the other five denominators are [jointly equidistributed](../../04-computations/plateau-and-mixed-radical-frequencies.md) and hence can all exceed $0.95$ simultaneously. Consider vectors of sum strictly less than $T=p/\sqrt d$. On the $1/\sqrt e$ lattice the largest possible numerator sum is $T\sqrt e-\rho$, where $\rho=1$ for $e=d$ and $\rho>0.95$ in the other five cases. The corresponding reference value is
```math
T^2/2-(\sqrt e/2+\rho/\sqrt e)T+O(1).
```
All six linear coefficients strictly exceed $\sqrt d/2$ with a uniform positive gap. By the [global error bound of 3](../01-minimum-sum/minimum-sum-formula.md), for any fixed $H$ and all sufficiently large $T$ chosen as above, every vector of sum strictly less than $T$ satisfies $\Phi(x)<H_d(p)-H$. At sum $T$ one can attain $H_d(p)-L_j$, since the fixed residue list realizing $L_j$ can be completed with numerators equal to $d$. Thus every target with index from $L_j$ to $H$ satisfies $g(M)=T$. The minimum increases in the table are therefore attained on infinitely many plateaus.

## Verification code

Only the Python standard library is needed. For each $d$ the first output line gives the number of multiplicity sequences, $R_j$ and $L_j$. For $d=6$ the program also prints the multiplicity sequence giving equality and the single small case that still needs exclusion. The last two lines give the first eight terms for residue zero and the minimum increases for all residues.

~~~python
from math import isqrt

def profiles(d,H):
    # Enumerate multiplicities of the nonzero residues with V >= -2dH.
    q = [a*a%d for a in range(d)]
    c = [a*(d+2-a)+q[a] for a in range(d)]
    U = [0]+[c[a]**2//(4*q[a]) for a in range(1,d)]
    def visit(a,n,V):
        if a == d:
            W = sum(i*k for i,k in enumerate(n,1))
            j = W%d
            R = (V-j*(d-j))//2
            yield n,j,R,(W-R)//d
            return
        b = c[a]-2*sum(k*(a*i%d) for i,k in enumerate(n,1))
        D = b*b+4*q[a]*(V+sum(U[a+1:])+2*d*H)
        if D < 0: return
        for k in range(1+(b+isqrt(D))//(2*q[a])):
            v = V+k*(b-q[a]*k)
            if v+sum(U[a+1:]) >= -2*d*H:
                yield from visit(a+1,n+(k,),v)
    yield from visit(1,(),0)

def series(d,H):
    # Row j, column h+2 stores the count. H must be nonnegative.
    P = [(n,j,h) for n,j,R,h in profiles(d,H) if h<=H]
    T = H+2
    A = [[0]*(T+1) for _ in range(d)]
    B = {}
    for r in range(1,d):
        U = [[1]+[0]*T for _ in range(1+max(n[r-1] for n,j,h in P))]
        k = 1
        while (s:=r*k+d*k*(k-1)//2) <= T:
            for a in range(1,len(U)):
                for t in range(s,T+1):
                    U[a][t] += U[a-1][t-s]
            k += 1
        B[r] = U
    for n,j,h in P:
        V = [1]+[0]*(H-h)
        for r,a in enumerate(n,1):
            if a:
                U = B[r][a]
                V = [sum(U[s]*V[t-s] for s in range(t+1)) for t in range(len(V))]
        for t,z in enumerate(V,h+2): A[j][t] += z
    k = 2
    while (s:=d*k*(k-1)//2) <= T:
        for row in A:
            for t in range(s,T+1): row[t] += row[t-s]
        k += 1
    return A

def H0(e,p):
    n,j = divmod(p,e)
    return e*n*(n-1)//2+n*j

for d in (3,5,6,7):
    P = list(profiles(d,0))
    R = [max(r for n,j,r,h in P if j==i) for i in range(d)]
    L = [min(h for n,j,r,h in P if j==i) for i in range(d)]
    print(d,len(P),R,L)
    if d==6: print([n for n,j,r,h in P if j==0 and r==R[0]])
    for p in range(d+1,40):
        j = p%d
        low = 1+max(H0(e,isqrt((e*p*p-1)//d)) for e in (1,2,3,5,6,7))
        high = H0(d,p)-max(L[j],(p+d-R[j])//d)
        if low<=high: print(d,p,low,high)
    A = series(d,4*d)
    print(A[0][:8])
    print([min(v[t+d]-v[t] for t in range(l+2,l+2+3*d))
           for l,v in zip(L,A)])
~~~


[Full counting method](from-the-minimum-sum-to-the-count.md) · [Exact counts for a given target](counting-exact-optimizers.md)
