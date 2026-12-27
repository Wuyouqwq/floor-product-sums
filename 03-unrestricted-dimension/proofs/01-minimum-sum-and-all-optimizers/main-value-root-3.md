# Minimum offsets for main entry $\sqrt3$ with a fixed sum of integer parts

Take any finite collection of positive real numbers $t_i=b_i+f_i$, where $b_i=\lfloor t_i\rfloor$, $B=\sum b_i$ and $E=\sum f_i$. Write

```math
H_3(3n+j)=3\binom n2+nj\quad(0\le j<3),\qquad
\Delta=\sum_{i \lt k}\left\lfloor\frac{t_i t_k}3\right\rfloor-H_3(B).
```

The original vector has coordinates $t_i/\sqrt3$. After appending $n$ copies of $\sqrt3$, the sum of the floored pairwise products is $H_3(3n+B)+\Delta$ and the coordinate sum is $(3n+B+E)/\sqrt3$. Thus the offset $E$ contributes $E/\sqrt3$ to the coordinate sum.

## Result

**The table holds throughout $0\le E<19/20$**, covering the full range $E\le\sqrt6-3/2$. For fixed $B$ it gives the minimum $E$ subject to $\Delta\ge h$. A dash means no solution exists in this range. For every $B$ we have $\Delta\le2$.

| $B$ | $h=1$ | $h=2$ |
|---|---:|---:|
| $0,1,2$ | — | — |
| $4$ | $2\sqrt6-4$ | — |
| $3,6$ | $1/2$ | — |
| $B\ge9$ and $3\mid B$ | $1/2$ | $7\sqrt2-9$ |
| $B\ge5$ and $3\nmid B$ | $1/2$ | — |

To obtain $\Delta=1$, take one $3/2$ and one, two or three copies of $2$, corresponding to $B=3,5,7$, respectively. Then append any number of copies of $3$. To obtain $\Delta=2$, take

```math
(t_1,t_2,t_3,t_4)=(2,3,3,6)/\sqrt2,\qquad B=9,\qquad E=7\sqrt2-9.
```

This gives objective $11=H_3(9)+2$. Appending arbitrary copies of $3$ covers every feasible $B$ in this column. **For fixed $B$ this is the unique vector attaining the minimum offset under $\Delta\ge2$, up to permutation and zero padding.** For instance, appending 111 copies of $\sqrt3$ to the original vector gives $B=9+3\cdot111=342$, coordinate sum $111\sqrt3+14/\sqrt6$ and objective $`H_3(342)+2=19\,325`$. Here both $B$ and the unit of comparison are fixed. For comparisons of minimum sums across different units see the [global proof](52-families-and-endpoint-optimizers.md). For other equality cases with $\Delta=1$ see [All optimizers at plateau right endpoints](classification-at-right-endpoints.md).

First handle two small exceptions. Merging two entries with product less than $3$ cannot decrease the objective. Since $E<1$, merging preserves $B,E$. If at least two entries remain after merging, every pairwise product is at least $3$, so the sum of $m$ entries is at least $m\sqrt3$. For $B\le2$ the objective can only be zero. For $B=4$ at most two entries remain. To reach $H_3(4)+1=2$ their sum must be at least $2\sqrt6$, with equality when both equal $\sqrt6$.

## Excluding large integer parts

Let $j=B\bmod3$ and write

```math
c_{ik}=3\lfloor t_it_k/3\rfloor-b_i b_k,\qquad
S=\sum_i b_i(3-b_i)+2\sum_{i \lt k}c_{ik}=6\Delta+j(3-j).
```

Since $\Delta,h$ are integers and $j(3-j)$ can be only 0 or 2, we have $\Delta\ge h$ if and only if $S\ge6h$. Using $S$ as our criterion lets us delete entries later without preserving the residue. First merge until every pairwise product is at least $3$.

Let $A$ consist of the entries with $b_i\le4$ and $L$ of the remaining entries. Denote by $S_A$ the value of $S$ computed within $A$ alone. Put $Y=\sum_A f_i$, $X=\sum_L f_i$, $C=\sum_{i\in A,\ b_i\ne3}b_i$ and $z=\sum_{b_i=3}f_i$. The following bound treats all entries with $b_i\ge5$ together.

```math
S\le S_A+2CX+\sum_{i\in L}
\left[b_i(3-b_i)+2(b_i+f_i)\frac{E-f_i}{1-f_i}\right]. \tag{1}
```

For ordinary edges use $c_{ik}\le b_i f_k+b_k f_i+f_i f_k$. If $i\in L,b_k=3$, then $c_{ik}/3=\lfloor f_i+(b_i+f_i)f_k/3\rfloor$, so $c_{ik}\le (b_i+f_i)f_k/(1-f_i)$. Indeed, $\lfloor f+u\rfloor=m\ge1$ implies $u\ge m-f\ge m(1-f)$. Sum over all edges incident to $L$. For ordinary edges the terms from the $A$ side contribute $CX$. The terms from each $i\in L$ contribute at most

```math
(b_i+f_i)\left(E-f_i-z+\frac{z}{1-f_i}\right)
\le (b_i+f_i)\frac{E-f_i}{1-f_i}.
```

This counts $f_i f_k$ twice within $L$, which is harmless for an upper bound. This proves (1).

The expression in brackets equals
```math
b(3+2E-b)+2f\left(1-\frac{(b+1)(1-E)}{1-f}\right).
```
When $b\ge5$, we have $(b+1)(1-E)>1/4$. By $(1-2f)^2\ge0$ the second term is at most $1/2$. The bracketed expression is strictly less than $b(4.9-b)+1/2$. Thus the expression is negative for $b\ge5$ and less than $-6$ for $b\ge6$. If also $E<1/2$, it is strictly less than $b(4-b)$ and hence less than $-12$ for $b\ge6$.

The first finite check in the next section gives
```math
S_A+2C(19/20-Y)<18.
```
Since $X<19/20-Y$, any entry with $b_i\ge6$ makes the sum of the bracketed terms in (1) less than $-6$, giving $S<12$. If also $E<1/2$, this sum is less than $-12$, giving $S<6$. Thus we need consider only $b_i\le5$ for every candidate with $\Delta\ge2$ and every candidate with $\Delta\ge1$ and $E<1/2$.

## Three finite checks

For a positive vector with all pairwise products at least $3$, assume $b_i\le m$ and $E<a/20$. In this section $C$ is the sum of the integer parts over the whole vector, excluding entries with $b_i=3$. The quantity to check is

```math
F=S+2rC(a/20-E).
```

| $(m,a,r,h)$ | Result | Prefixes | Initial boxes | Boxes examined | Left for hand calculation |
|---|---|---:|---:|---:|---:|
| $(4,19,1,18)$ | $F<18$ | 3,664 | 742 | 1,632 | 0 |
| $(5,10,0,6)$ | $S<6$ | 215 | 5 | 5 | 0 |
| $(5,19,0,12)$ | If $S\ge12$ and deleting any entry strictly decreases $S$, the only possible integer parts are $(1,2,2,4)$ up to permutation | 12,160 | 1,737 | 3,121 | 51 |

The first row uses $r=1$ to allow for the cross terms with large entries in (1). The last two use $r=0$ to check $S$ directly. All 51 surviving boxes give the same integer parts. Any counterexample to either of the first two claims would remain a counterexample after repeated deletion of entries whose removal does not decrease $F$. Thus for all three checks it suffices to consider vectors for which deleting any entry strictly decreases $F$. The next section handles the case left by the third check by hand.

**Why are finitely many entries enough?** At most one entry has $b_i\le1$, since two such entries would sum to less than $3$. At most two entries have $b_i=3$, for the following reasons.

- Every entry with $b_i=3$ must have an incident edge with $c_{ik}>0$, since otherwise deletion would not decrease $F$. Such an edge requires $f_i+f_k>1/2$. Indeed, if the fractional parts sum to at most $1/2$, the increase in the product is at most $5/2+1/16<3$. Hence any two such edges intersect.
- No vertex $k$ can have two such neighbors of class $3$. Each neighbor must satisfy $f_i\ge3(1-f_k)/(b_k+f_k)$, and two would make the sum of the fractional parts exceed 1. Hence if an edge of this kind joins two entries of class $3$, a third entry of class $3$ has no possible neighbor. Without such an edge, at most one entry of class $3$ can have a positive contribution.

**How are the continuous regions covered?** First enumerate a prefix with $p_i=\lfloor10f_i\rfloor\ge1$, sorted by decreasing $(p_i,b_i)$ and satisfying $\sum p_i<10a/20$. The remaining entries form a tail with $f_i<1/10$. No tail entry can have $b=0$, since its product with every other entry would be less than $3$, and a single entry cannot reach the required lower bound. For a pair in the tail, $c=0$ if either entry has $b=3$ and $c\le-1$ otherwise, as direct substitution of $b=1,2,3,4,5$ shows.

Given the prefix, consider a tail entry with integer part $b$. Let $q_b$ bound the sum of its own term, twice its edge contributions against the prefix and $`2r b\, (a/20-E)`$, taking the last term to be zero when $b=3$. For the products use the open upper endpoints of the intervals. For $E$ use the lower bound on the sum of the fractional parts in the prefix. If the tail has $k$ entries outside class $3$, each of them must satisfy $q_b>2(k-1)$, since otherwise deleting it would not decrease $F$. More precisely, the value of $F$ before deleting entry $i$ minus its value afterward also includes $`-2r(C-\mathrm{cost}_i)f_i\le0`$. Here $\mathrm{cost}_i$ is zero for $b_i=3$ and $b_i$ otherwise, and $C$ is the sum of these costs. Dropping this nonpositive term still gives an upper bound. This bounds both $k$ and the possible entries. The code multiplies both $q_b$ and $F$ by $D$ to work with integers.

**How is each box verified?** For a pair of coordinates write $l\le Dt_i<u,\ v\le Dt_k<w$. Subtract all lower endpoints of the fractional parts from the upper bound on their sum, leaving $\text{left}$ in units also scaled by $D$. The two scaled numbers sum to strictly less than $L=\min(l+v+\text{left},u+w)$. On the closure take their sum to be $L$ and the first number as close as possible to $L/2$. Let $x$ be twice that number. Then the floored product on this edge is at most $\lfloor(x(2L-x)-1)/(12D^2)\rfloor$. Subtracting 1 uses the strict upper bound on the sum and integer arithmetic. If the bounds still do not rule out the box, choose an edge whose floor is undetermined and bisect the wider of the two endpoint intervals. An assertion stops the program if the precision is insufficient or an unexplained table remains.

## Uniqueness of the vector attaining the minimum offset for $\Delta\ge2$

Suppose $S\ge12$ after merging. Repeatedly delete entries whose removal does not decrease $S$. By the third check the only remaining pattern is $(1,2,2,4)$. Among these four entries the pair in class $2$ cannot contribute 2. Otherwise its fractional parts would sum to at least $2\sqrt6-4$, leaving the entry of class $1$ with fractional part less than $0.052$. Its product with the smaller entry of class $2$ would be less than $1.052\cdot2.475<3$.

The other three edge types, $1$–$`2`$, $1$–$`4`$ and $2$–$`4`$, have upper bounds $1,2,3$ on their floored products, respectively. Thus the objective is at most $2+2+6+1=11$, giving $S\le12$. To reach $12$ all these bounds must hold with equality. Put $q=(2,3,3,6)$. Except for the edge joining the two entries in class $2$, every pair now satisfies $t_i t_k\ge q_iq_k/2$. Give edges $12,13,14,24,34$ the respective weights $1,1,2,5,5$, so that each vertex has weighted degree $2q_i$. Multiply the inequalities
```math
\frac{t_i}{2q_i}+\frac{t_k}{2q_k}\ge\frac1{\sqrt2}
```
by these weights and sum to get $\sum t_i\ge7\sqrt2$. Equality forces $t=q/\sqrt2$.

The original vector therefore also has $S\le12$. If $\Delta\ge2$, we must have $S=12$ and $3\mid B$. Before and after every deletion we still have $S=12$, so the deleted integer parts are all multiples of $3$. None can be $0$, since its product with the first retained entry would be less than $3$. Thus all are $3$, and $B\ge9$ and $E\ge7\sqrt2-9$ follow. At the minimum offset every deleted entry must have fractional part zero.

Finally, check for other optimizers before merging. At the minimum offset each reverse split must preserve the objective, $B$ and $E$. Each of the first three of the four entries lies on an edge of product exactly $3$, so none can split. The fourth entry contributes $2,3,3$ against the first three, with each corresponding product an exact integer multiple of $3$. Splitting the fourth entry in proportion $\lambda$ would require both $2\lambda,3\lambda$ to be integers, ruling out a nontrivial split. Each remaining integer $3$ could only split as $1+2$ to preserve $B$, but this would reduce its total contribution against $\sqrt2$ from 1 to 0. This proves uniqueness.

## Reproducing the calculation

Run the code with the Python standard library and assertions enabled. The first argument of `verify(B,a,r,h)` is the individual bound $m$ from the table of checks. In the text $B$ denotes the sum of the integer parts. The three output lines should match the last four columns of the table. Enumeration takes place entirely in memory.

~~~python
from itertools import combinations_with_replacement as multisets

def verify(B, a, r, h):
    # Bound each integer part by B and test S + 2*r*C*(a/20 - E) >= h.
    D = 10 * 2**10
    A, step = a*D//20, D//10
    cost = [0 if b == 3 else b for b in range(B+1)]
    count = [0,0,0,0]

    def check(H):
        # (b,l,u) means l <= D*t < u.
        left = A - sum(l-b*D for b,l,u in H)
        if left <= 0: return
        count[2] += 1
        if h == 12 and sorted(b for b,l,u in H) == [1,2,2,4]:
            count[3] += 1
            return
        s = sum(b*(3-b)*D + 2*r*cost[b]*left for b,l,u in H)
        split = []
        for i,(b,l,u) in enumerate(H):
            for j,(c,v,w) in enumerate(H[:i]):
                L = min(l+v+left, u+w)
                x = max(2*l, 2*(L-w), min(L,2*u,2*(L-v)))
                z = (x*(2*L-x)-1)//(12*D*D)
                if z == 0: return
                s += 2*D*(3*z-b*c)
                if z > l*v//(3*D*D):
                    split.extend([(u-l,i),(w-v,j)])
        if s < h*D: return
        assert split
        width,i = max(split)
        assert width > 1
        b,l,u = H[i]
        m = (l+u)//2
        for v,w in ((l,m),(m,u)):
            check(H[:i]+((b,v,w),)+H[i+1:])

    def edge(b,p,c,q):
        return 3*(((10*b+p+1)*(10*c+q+1)-1)//300) - b*c

    def head(H,left,s):
        count[0] += 1
        o = sum(b<=1 for b,p in H)
        f = sum(b==3 for b,p in H)
        w = 2*r*left
        v = s*D + w*sum(cost[b] for b,p in H)
        q = [D*(b*(3-b)+2*sum(edge(b,0,c,p) for c,p in H))
             + w*cost[b] for b in range(B+1)]
        v += (2-f)*max(0,q[3])
        P = [b for b in range(1,B+1) if b!=3 and (b!=1 or not o)]
        M = max([0]+[q[b] for b in P])
        for k in range(1+(M+2*D-1)//(2*D)):
            if v + k*(M-(k-1)*D) < h*D: continue
            for tail in multisets([b for b in P if q[b]>2*(k-1)*D], k):
                if tail.count(1)>1: continue
                if v+sum(q[b] for b in tail)-k*(k-1)*D < h*D: continue
                for g in range(3-f if q[3]>0 else 1):
                    count[1] += 1
                    J = H + tuple((b,0) for b in tail+(3,)*g)
                    check(tuple((b,b*D+p*step,b*D+(p+1)*step) for b,p in J))
        for p in range(1,min((left-1)//step,H[-1][1] if H else 9)+1):
            for b in range(B+1):
                if H and p==H[-1][1] and b>H[-1][0]: continue
                if (b<=1 and o) or (b==3 and f>=2): continue
                gain = [edge(b,p,c,t) for c,t in H]
                if any(z+b*c==0 for z,(c,t) in zip(gain,H)): continue
                head(H+((b,p),),left-p*step,s+b*(3-b)+2*sum(gain))
    head((),A,0)
    print(count)

verify(4,19,1,18)
verify(5,10,0,6)
verify(5,19,0,12)
~~~

[Back to the unified formula](../../01-minimum-sum/minimum-sum-formula.md) · [How the local results for each main entry enter the global proof](52-families-and-endpoint-optimizers.md) · [All optimizers at plateau right endpoints](classification-at-right-endpoints.md)
