# Deviations of the numerators from equal shares in a four-entry construction

Let $d=3,5,6,7$, $0\le j<d$ and $h\ge0$ be integers. For a list $b$ of nonnegative integer numerators, put

```math
W=\sum b_i,\quad H_d(dn+j)=d\binom n2+nj,\quad
L(b)=H_d(W)-\sum_{i \lt k}\left\lfloor b_i b_k/d\right\rfloor .
```

**Theorem.** We can always choose at most four numerators satisfying $W\equiv j\pmod d$ and $L(b)=h$. For $h\ge900$ there are at least $\lfloor\sqrt h/30\rfloor$ unordered four-entry solutions. We can also choose a solution in which all four entries satisfy

```math
b_i=\sqrt{dh/2}+O(h^{1/4}).
```

When minimizing the largest numerator with at most four entries, neither the leading term nor the order of the error admits a uniform improvement. The four-entry theorem uses only one external number-theoretic result, [Legendre's three-square theorem](https://math.berkeley.edu/~avizeff/additive/talk_1.pdf#page=5).

By the [plateau remainder theorem](../../02-counts-and-inverse-questions/recurring-counts.md), if the parameters correspond to the minimum sum for some target, we can delete numerators $0,d$ and fill with main entries to obtain an exact optimizer with at most four exceptions. Separate constructions with at most four entries cover negative deficits. In particular, for $d=6,7$ and $(j,h)=(0,-2)$ the [complete list of endpoint optimizers](../05-values-and-exceptions/minimum-eight-exceptions.md) shows that at least four exceptional lattice entries are necessary.

**Do four exceptions guarantee at most four distinct positive values in all?** The four exceptions here may all be distinct, giving five distinct positive values including the main entry. For simultaneous restrictions on the number of values and the number of entries, see the [classification proof for at most four exceptions taking at most three distinct values](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md). Here we also require the four entries to be nearly equal.

- Sections 1–4 prove the four-entry theorem and estimate the largest numerator. Readers needing only the matrices $B_3,B_5,B_7$ can go straight to “Removing a common factor in a three-square representation” at the end of Section 1.
- Section 5 treats several arithmetic progressions for $d=7$ separately. Three entries suffice there. The [three-entry construction for four denominators](../05-values-and-exceptions/three-exceptional-values-and-denominator-7.md) uses this step.
- Section 6 bounds both the largest numerator and the number of distinct numerators. Even allowing eight entries, if the largest numerator must stay near the lower bound from equal division, only on the order of $X/\sqrt{\log X}$ deficits up to $X$ can be attained with at most three distinct exceptional values.

## 1. An identity for four numerators

Always pad the list to four entries with zeros. Put $r_i=b_i\bmod d$ and $S=\sum_{i<k}(r_i r_k\bmod d)$. Since $2dH_d(W)=W(W-d)+j(d-j)$, we have

```math
L(b)=h\quad\Longleftrightarrow\quad
\sum_{i=1}^4 (b_i-d/2)^2=2dh+d^2-j(d-j)-2S. \tag{1}
```

First suppose $h\ge900$. Throughout the following argument take

```math
N=2dh+K,\qquad \tfrac78\sqrt N \lt u<\sqrt N,\qquad
x^2+y^2+z^2=N-u^2. \tag{2}
```

In some cases $x,y,z,u$ may be half-integers. Set

```math
b_{\alpha,\beta}=\frac{d+u+\alpha x+\beta y+\alpha\beta z}{2},
\qquad \alpha,\beta\in\{-1,1\}. \tag{3}
```

The four row vectors of coefficients are pairwise orthogonal, so $W=2d+2u$ and the sum of squares in (1) is $N$. In particular,

```math
|x|+|y|+|z|\le\sqrt{3(N-u^2)} \lt u
```

follows from $7/8>\sqrt3/2$. Thus under arbitrary permutations and sign changes of $x,y,z$, all four numerators exceed $d/2$. We can adjust the residues without risking negative numerators.

### Removing a common factor in a three-square representation

For $p=3,5,7$, every positive integer representable as a sum of three squares has such a representation with the three roots not all divisible by $p$. The next three matrices correspond to these three values of $p$ in order.

```math
B_3=\begin{pmatrix}1&2&2\\2&1&-2\\2&-2&1\end{pmatrix},\quad
B_5=\begin{pmatrix}3&4&0\\-4&3&0\\0&0&5\end{pmatrix},\quad
B_7=\begin{pmatrix}6&3&-2\\-2&6&3\\3&-2&6\end{pmatrix}.
```

Each satisfies $B_p^tB_p=p^2 I$. Divide the three roots by the largest common power $p^a$, then apply $B_p$ successively $a$ times to restore the original sum of squares. Before each application move a root nonzero modulo $p$ to the first position and choose its sign to keep the new first entry nonzero modulo the prime. This is possible because the first entries for the two signs differ by a quantity nonzero modulo $p$.

## 2. A table for odd denominators that can be checked by hand

First take $j\le d/2$. The entries for $u$ and $(x,y,z)$ are residues modulo $d$. For $j>d/2$ use the row for $d-j$ and negate the **residues** of $u,x,y,z$ simultaneously. This negates all $r_i$ and preserves $S$ and $K$.

| $d$ | $j$ | $K$ | $u$ | $(x,y,z)$ | Sorted $r_i$ |
|---:|---:|---:|---:|---|---|
| 3 | 0 | 3 | 0 | $(-1,1,1)$ | $0,2,2,2$ |
| 3 | 1 | 7 | 2 | $(-1,1,1)$ | $0,0,0,1$ |
| 5 | 0 | $-5$ | 0 | $(0,1,2)$ | $1,2,3,4$ |
| 5 | 1 | 9 | 3 | $(0,1,2)$ | $0,1,2,3$ |
| 5 | 2 | 1 | 1 | $(0,1,2)$ | $0,1,2,4$ |
| 7 | 0 | 35 | 0 | $(1,2,3)$ | $0,3,5,6$ |
| 7 | 1 | 23 | 4 | $(1,2,3)$ | $0,1,2,5$ |
| 7 | 2 | 15 | 1 | $(1,2,3)$ | $0,2,3,4$ |
| 7 | 3 | 11 | 5 | $(-1,2,3)$ | $0,1,3,6$ |

Substitution in each row verifies $2u\equiv j$, $K\equiv u^2\pmod d$ and $K=d^2-j(d-j)-2S$. Also require $u$ to be even when $N\equiv1\pmod4$ and $u$ to be odd when $N\equiv3\pmod4$. Then $N-u^2\equiv1,2\pmod4$. Apply the three-square theorem and remove the common factor $d$ to obtain the three roots.

Their squares sum to zero modulo $d$. When sorted by absolute residue $\min(a\bmod d,-a\bmod d)$, the only possible triples of absolute residues are $(1,1,1)$, $(0,1,2)$ and $(1,2,3)$, respectively. This follows by inspecting the quadratic residues for the three moduli. Thus permutations and sign changes give the residues in the table. Since $u+x+y+z\equiv N\equiv1\pmod2$, all four numerators are integers, completing the construction for (1).

## 3. Denominator 6

In the order $j=0,\ldots,5$ take

```math
K=(26,23,14,23,14,23)_j.
```

**Even $j$.** Choose an even integer $u$ satisfying $2u\equiv j\pmod6$. Then $N-u^2\equiv2\pmod4$ and an integral three-square representation suffices. The sum $u+x+y+z$ is even, so (3) gives integers.

**Odd $j$.** Take an odd integer $c=2u\equiv j\pmod6$. Then $4N-c^2\equiv3\pmod8$, so it is a sum of squares of three odd integers $X,Y,Z$. Choose signs so that $c+X+Y+Z\equiv0\pmod4$ and set $(x,y,z)=(X,Y,Z)/2$. Negating any two roots preserves the sum modulo 4, so (3) again gives four integers.

For the residues we need only check the 126 possibilities $0\le r_1\le\cdots\le r_4<6$. Retain those satisfying

```math
\sum r_i\equiv j\pmod6,\qquad \sum(r_i-3)^2\equiv K\pmod{12}.
```

The second condition holds because the square of an integer modulo 12 depends only on its residue modulo 6. Apart from the two cases below, we have $36-j(6-j)-2S=K$.

| $j$ | Residues requiring adjustment | $u\bmod6$ | After adjustment |
|---:|---|---:|---|
| 2 | $0,0,1,1$ | 4 | $3,3,4,4$ |
| 4 | $0,0,5,5$ | 2 | $2,2,3,3$ |

In these two rows negate $x,y,z$ simultaneously, replacing each $r_i$ by $u-r_i\bmod6$. The resulting residues satisfy (1).

## 4. Number of admissible sums and the largest numerator

The open interval for $u$ in (2) has length $\sqrt N/8$. For odd denominators, $u$ has step size $2d$. For an even denominator the step is 6 for even $j$ and 3 for odd $j$. For $h\ge900$, dividing the length by the step gives strictly more than $\sqrt h/30$, as direct substitution from the tables shows. Each admissible $u$ gives a different $W=2d+2u$, hence at least $\lfloor\sqrt h/30\rfloor$ unordered four-entry solutions. Even deleting numerators $d$ cannot identify two of them, since the number deleted is determined by the number remaining.

Taking just the largest admissible $u$ gives $\sqrt N-u\le14$, hence $N-u^2\le28\sqrt N$. By (3) all four numerators satisfy $b_i=\sqrt{dh/2}+O(h^{1/4})$.

**Lower bound on the error order.** Fix $(d,j)$ and let $B(h)$ be the minimum possible largest numerator among solutions with at most four entries. Put $s=\sqrt{8dh}$ and pad with zeros to four entries. Equation (1) yields $\sum(b_i-d/2)^2=s^2/4+O(1)$. Thus $B(h)\ge s/4+O(1)$, and the construction above gives $B(h)\le s/4+O(\sqrt s)$. In a minimizing list each $b_i=s/4+O(\sqrt s)$, since subtracting the upper bounds for the other three squares leaves at least $s^2/16-O(s^{3/2})$ and $b_i-d/2$ is bounded below by a constant.

Write $T=W-2d$. Then

```math
D=\sum (b_i-W/4)^2=(s^2-T^2)/4+O(1)=O(s),\qquad T=s+O(1).
```

Take $q=kd+j$ and let $k\to\infty$ along $h=\lfloor(q^2-\sqrt q)/(8d)\rfloor$. Then $s=q-o(1)$ and $q^2-s^2\to\infty$. Since $D\ge0$ and $T\equiv j\pmod d$, we must have $T\le q-d$, giving $D\ge(d/2-o(1))s$. Put $A=B(h)-W/4$. The four differences $B(h)-b_i$ are nonnegative and sum to $4A$, so $D=\sum(B(h)-b_i)^2-4A^2\le12A^2$. Combining these estimates gives the following bound along this subsequence.

```math
B(h)\ge s/4+\bigl(\sqrt{d/24}-o(1)\bigr)\sqrt s.
```

Thus $O(h^{1/4})$ cannot be replaced by $o(h^{1/4})$ valid for all $h$.

### Checking small deficits and residues for denominator 6

The following Python program searches directly for solutions with at most three entries for $0\le h<900$. We need only find a solution, so the numerator cutoff need not cover every possible solution. The second part checks the residue conditions for denominator 6. Leave assertions enabled. The output should be `3 ok`, `5 ok`, `6 ok`, `7 ok` and `residues ok`, in order.

~~~python
from itertools import combinations_with_replacement as C

for d in (3, 5, 6, 7):
    ok = [set() for _ in range(d)]
    for a,b,c in C(range(128), 3):
        n,j = divmod(a+b+c, d)
        h = d*n*(n-1)//2+n*j-a*b//d-a*c//d-b*c//d
        if 0 <= h < 900:
            ok[j].add(h)
    assert all(len(row)==900 for row in ok)
    print(d, 'ok')

for j,K in enumerate((26,23,14,23,14,23)):
    bad = set()
    for r in C(range(6), 4):
        if sum(r)%6 != j or (sum((x-3)**2 for x in r)-K)%12:
            continue
        S = sum(x*y%6 for k,x in enumerate(r) for y in r[:k])
        if 36-j*(6-j)-2*S != K:
            bad.add(r)
    assert bad == {2:{(0,0,1,1)}, 4:{(0,0,5,5)}}.get(j,set())
print('residues ok')
~~~

## 5. Three entries suffice on several arithmetic progressions for denominator 7

This argument is independent of the four-entry theorem. Besides the case $j=0$ with $7\mid h$, handled directly by three triangular numbers, the following congruence classes also admit three-entry solutions without requiring $h$ to exceed any unspecified threshold.

| $j$ | $C$ | Condition on $h$ |
|---:|---:|---|
| 0 | $91$ | $h\equiv127\pmod{343}$ |
| $1,6$ | $35$ | $h\equiv1500,1843\pmod{2401}$ |
| $2,5$ | $35$ | $h\equiv471,1500\pmod{2401}$ |
| $3,4$ | $-21$ | $h\equiv1501,2187\pmod{2401}$ |

Put $n=(56h+C)/49^2$. The table ensures that $n$ is a positive integer with $n\equiv3\pmod8$, and that for $j\ne0$ the residue $n\bmod7$ equals $0$ or $j^2$. Represent it by three odd squares, use Section 1 to ensure that the three roots are not all divisible by 7, then take absolute values and order them as $v_1\ge v_2\ge v_3>0$. **We have yet to prescribe the individual residues of the roots.**

Let $B=B_7$. Form the eight matrices in $\mathcal P$ from $B$ and $B^t$ by independently choosing signs for the second and third columns of each. The integer check below shows that some $M\in\mathcal P\mathcal P$ always satisfies

```math
t_i=|(Mv)_i|,\quad t\not\equiv(0,0,0)\pmod7,\quad 4\sum t_i\equiv j\pmod7.
```

Since $M^tM=49^2 I$, we have $\sum t_i^2=56h+C$. Every $t_i$ is odd, since each row of $M$ has odd squared norm and all three roots are odd. Set $b_i=(7+t_i)/2$, so $b_i\equiv4t_i\pmod7$. The squares of the three roots sum to zero modulo 7 and the roots are not all zero modulo 7, so the absolute residues of $b_i$ are again exactly $1,2,3$. Enumerating the eight sign patterns of these entries gives

```math
147-4j(7-j)-8\sum_{i \lt k}(b_ib_k\bmod7)=C,
```

where $C$ is precisely the corresponding number in the table of this section. The three-entry analogue of (1) now gives $L(b)=h$.

### Why the finite check covers all directions

Divide $v$ by its first coordinate. Its direction lies in the closed triangle with vertices $(1,0,0),(1,1,0),(1,1,1)$. For fixed $M$, suppose the inner products of each row with the three vertices are either all nonnegative or all nonpositive. We can then fix a sign for each row throughout the triangle. With signs fixed, attainment of the target depends only on $v\bmod7$. Subdivide any unresolved triangle into four by joining the side midpoints, doubling the vertices to keep them integral. Depth 6 suffices. The actual roots are odd, so no transformed root can vanish and boundaries cause no problem.

For nonzero $j$ multiply the **input vector modulo 7** by $j^{-1}$ and check target 1. The sum of squares modulo 7 becomes 0 or 1. The direction triangle stays unchanged. The real direction has already determined the signs, so the remaining congruence is linear and this normalization does not change negative roots into positive ones.

~~~python
from itertools import product

def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def mul(A,B):
    cols = list(zip(*B))
    return tuple(tuple(dot(r,c) for c in cols) for r in A)
def add(a,b):
    return tuple(x+y for x,y in zip(a,b))

B = ((6,3,-2),(-2,6,3),(3,-2,6))
P = [tuple(tuple(u*v for u,v in zip(r,(1,s,t))) for r in M)
     for M in (B,tuple(zip(*B))) for s,t in product((-1,1),repeat=2)]
A = [mul(X,Y) for X,Y in product(P,repeat=2)]
def verify(j):
    R = [r for r in product(range(7),repeat=3)
         if any(r) and (j==0 or dot(r,r)%7 in (0,1))]
    def check(V,R,depth):
        for M in A:
            rows = []
            for row in M:
                vals = [dot(row,v) for v in V]
                if min(vals)<0<max(vals):
                    break
                rows.append(row if max(vals)>0 else tuple(-x for x in row))
            if len(rows)<3:
                continue
            def good(r):
                z = [dot(row,r)%7 for row in rows]
                return any(z) and (4*sum(z))%7==j
            R = [r for r in R if not good(r)]
            if not R:
                return
        assert depth>0
        a,b,c = V
        x,y,z = add(a,b),add(a,c),add(b,c)
        for W in ((add(a,a),x,y),(add(b,b),x,z),
                  (add(c,c),y,z),(x,y,z)):
            check(W,R,depth-1)
    check(((1,0,0),(1,1,0),(1,1,1)),R,6)

verify(0)
verify(1)
print('all directions ok')
~~~

## 6. How restricting the number of distinct exceptional values affects the largest numerator

Again fix $d,j$ and denote the upper bound on the number of exceptional entries by $\ell\ge4$. In particular we may take $\ell=8$. Set

```math
R(h)=\sqrt{2dh/\ell}.
```

With only the entry count restricted, every $h\ge0$ admits numerators satisfying $\max b_i\le R(h)+O(h^{1/4}+1)$. If we also allow at most three distinct exceptional values, then for every fixed $A>0$,

```math
\boxed{\quad
\#\{1\le h\le X:\ \text{a solution exists with at most }\ell\text{ entries, at most three distinct values and }
\max b_i\le R(h)+A h^{1/4}\}
\asymp_{d,j,\ell,A} \frac{X}{\sqrt{\log X}} .
\quad} \tag{4}
```

Thus on a set of deficits of density one, a construction with at most three distinct exceptional values cannot attain the same error order. More precisely, for any fixed $0<\epsilon<1/4$ the set of deficits allowing error at most $h^{1/4}(\log h)^{1/4-\epsilon}$ still has density zero. The bound on the largest numerator is essential. Without it every nonnegative deficit admits a construction with at most four entries taking at most three distinct exceptional values.

**Upper bound with unrestricted distinct values.** Let $m$ be the integer nearest $R(h)/d$ and first take $\ell-4$ copies of $dm$. Each increases the deficit by $d\binom m2$ without affecting $j$. The remaining deficit $h'=4h/\ell+O(\sqrt h)$ is positive for sufficiently large $h$. By the four-entry theorem all four additional entries can be taken equal to $\sqrt{dh'/2}+O(h'^{1/4})=R(h)+O(h^{1/4})$ up to the indicated error. For the finitely many smaller deficits use the four-entry theorem directly.

**Counting theorem needed.** For a positive definite integral binary quadratic form, the number of distinct positive integers up to $Y$ represented by the form is $\asymp Y/\sqrt{\log Y}$. If the form is primitive, meaning that its three coefficients have greatest common divisor 1, the count has the same order even when restricted to values coprime to the discriminant. This is Bernays's theorem and the coprime case in its proof. See [Brink, Moree and Osburn, Section 1, equation (2), and Section 2, pp. 3–4](https://arxiv.org/pdf/1003.1094#page=3). For a nonprimitive form divide out the common factor to obtain the first assertion.

**Upper bound.** First consider $H\le h<2H$. Pad with zeros to $\ell$ entries and write $S$ for the sum of the residues of all pairwise products. The general form of (1) is

```math
\sum_i(b_i-d/2)^2=2dh+\ell d^2/4-j(d-j)-2S.
```

Given the bound $R(h)+A h^{1/4}$ on the largest numerator, use the upper bounds for the other $\ell-1$ squares in turn to deduce that every entry is $R(h)+O((1+A)H^{1/4})$. In particular, for sufficiently large $H$ there are no padding zeros. Divide equal numerators into three nonempty groups with values $a,b,c$ and multiplicities $m_1,m_2,m_3$. If there are fewer than three distinct values, split a group as needed. Then

```math
\begin{aligned}
Q&=\ell\sum_i(b_i-W/\ell)^2\\[0pt]
 &=m_1m_2(a-b)^2+m_1m_3(a-c)^2+m_2m_3(b-c)^2\\[0pt]
 &=\ell\bigl(2dh+\ell d^2/4-j(d-j)-2S\bigr)-(W-\ell d/2)^2.
\end{aligned}\tag{5}
```

The middle line is a positive definite binary quadratic form in $a-c,b-c$, and $Q\ll(1+A)^2\sqrt H$. The multiplicities and residues have only a bounded number of possibilities and $W$ has $O(\sqrt H)$ possibilities. Given these and $Q$, the last line uniquely determines $h$. Including $Q=0$, the counting theorem bounds the number of deficits in the interval by

```math
O\!\left((1+A)^2H/\sqrt{\log H}\right).
```

Summing over dyadic intervals proves the upper bound. The argument allows $1+A$ to grow with $H$ as fast as $\log H$, giving the density-zero assertion above as well.

**Lower bound.** Take multiplicities $(1,1,\ell-2)$, giving the binary form

```math
F(u,v)=(\ell-1)(u^2+v^2)-2uv.
```

Put $\delta=\gcd(\ell-1,2)$. Then $F/\delta$ is primitive with discriminant $-4\ell(\ell-2)/\delta^2$. Choose a small constant $\eta>0$ and take distinct represented values satisfying

```math
0 \lt F(u,v)\le\eta\sqrt X
```

with $F(u,v)/\delta$ coprime to this discriminant. The coprime case gives $\gg_\eta\sqrt X/\sqrt{\log X}$ such values. Choose a representing pair for each, group the pairs by $(u,v)\bmod\ell d$ and keep the largest class. Its size still has the same order.

Put $g=\gcd(\ell,d)$. Since $\delta$ is coprime to $\ell$, the discriminant is divisible by $\ell$. Together with $F(u,v)\equiv-(u+v)^2\pmod\ell$ this yields $\gcd(u+v,\ell)=1$. We can fix $1\le\lambda\le g$ satisfying $\lambda(u+v)\equiv j\pmod g$. Choose a common integer $W$ satisfying

```math
W\equiv j\pmod d,\qquad W\equiv\lambda(u+v)\pmod\ell.
```

Further restrict $W$ to one admissible residue class modulo $\ell d$. For each representing pair put

```math
c=\frac{W-\lambda(u+v)}\ell,\qquad
a=c+\lambda u,\qquad b=c+\lambda v.
```

The residues of $a,b,c$ modulo $d$ are now fixed, so $S$ is fixed and $Q=\lambda^2F(u,v)$ in (5). The interval

```math
\sqrt{d\ell X}\le W\le\sqrt{3d\ell X/2}
```

contains $\gg\sqrt X$ admissible values of $W$. All three values are $`W/\ell+O(\sqrt\eta\,X^{1/4})`$ and hence positive for sufficiently large parameters. Equation (5) yields $h=W^2/(2d\ell)+O(\sqrt X)$, which lies in $[X/3,X]$, and $R(h)=W/\ell+O(1)$. Taking $\eta$ sufficiently small ensures the bound on the largest numerator.

For fixed $W$ distinct represented values give distinct deficits. For different $W$ the values of $(W-\ell d/2)^2$ are separated by at least a positive constant times $\sqrt X$, while $Q$ varies by at most $g^2\eta\sqrt X$. Decreasing the fixed $\eta$ again ensures that the deficits obtained for different $W$ are disjoint. Multiplication of the two counts gives the lower bound in (4).

[Tradeoffs among the three measures](../../04-structure/simultaneous-constraints.md) · [Minimizing exceptions with at most four distinct positive values](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) · [Three-entry constructions for sufficiently large deficits and their threshold](../07-three-and-four-term-constructions/effective-three-term-threshold.md)
