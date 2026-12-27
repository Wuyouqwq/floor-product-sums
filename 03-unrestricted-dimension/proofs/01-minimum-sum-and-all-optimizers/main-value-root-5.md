# Minimum offsets in the five residue classes for main entry $\sqrt5$

Let $`t_i=\sqrt5\,y_i=b_i+f_i>0`$, where $b_i=\lfloor t_i\rfloor$. Write $B=\sum b_i$, $E=\sum f_i$ and $r=B\bmod5$, and put

```math
H_5(5w+r)=5\binom w2+wr,\qquad
\Delta=\sum_{i \lt j}\left\lfloor t_i t_j/5\right\rfloor-H_5(B).
```

**Theorem.** For any finite collection of positive real numbers, $E<2/3$ implies $\Delta\le3$. Let $\alpha=\sqrt{10}-3$. For each fixed $r$, the minimum $E$ required for $\Delta\ge K$ is given below. A dash means no solution exists in this range.

| $r$ | $K=1$ | $K=2$ | $K=3$ |
|---:|---:|---:|---:|
| 0 | 0 | $1/2$ | — |
| 1 | $1/4$ | $3\alpha$ | — |
| 2 | $1/4$ | $1/2$ | $4\alpha$ |
| 3 | $1/4$ | $1/2$ | — |
| 4 | $1/4$ | $3\alpha$ | $4\alpha$ |

The table fixes the residue. If the sum $B$ of the integer parts is also prescribed, check that the indicated vector can be extended to that sum by appending main entries. Each additional $t_i=5$ increases $B$ by 5 and preserves $\Delta,E$. The coordinate sum of the original vector $y$ is $(B+E)/\sqrt5$, so $E=1/4$ in the table contributes $1/(4\sqrt5)$ to the coordinate sum. For example, when $r=1$ and $\Delta=1$, the construction with $E=1/4$ applies starting at $B=21$.

This covers the range $E\le\sqrt{10}-5/2<2/3$ needed for asymptotic comparisons. Under the weaker assumption $E<1$, five entries $t_i=\sqrt{10}$ give $\Delta=20-15=5$ and six give $\Delta=30-24=6$. The increment here uses only $H_5$ as its baseline. The global upper bound of 3 on the increment uses the largest objective among six basic constructions as the baseline.

## Attaining the values in the table

We give the scaled entries $t_i$ throughout. The positive offsets come from three types of remaining entries, involving $5/4$, $5/2$ and several copies of $\sqrt{10}$, respectively.

- For $\Delta=1$ and $r=0$ take $(2,3)$. One $5/4$ together with $2,3,4,5$ copies of 4 gives $r=4,3,2,1$, respectively.
- For $\Delta=2$ and $r=0,2,3$ take one $5/2$ together with $2,5,4$ copies of 4, respectively. For $r=4$ take three copies of $\sqrt{10}$, and append one 2 to obtain $r=1$.
- For $\Delta=3$ and $r=2$ take four copies of $\sqrt{10}$, and append one 2 to obtain $r=4$.

For example, three copies of $\sqrt{10}$ give $B=9$. Each of the three pairs contributes 2, and $H_5(9)=4$, so $\Delta=2$. In the original coordinates these entries are three copies of $\sqrt2$. Appending the main entry $\sqrt5$ then gives a sum involving two distinct radicals.

## Reducing to finitely many patterns of integer parts

Check $\Delta\ge K,\ E<e$ for each of $(K,e)=(1,1/4),(2,1/2),(3,2/3)$. In the first case check only $r\ne0$. The second includes the two residues with $3\alpha<1/2$, and the third covers $4\alpha<2/3$. Candidates remain in both of these open ranges. We derive sharp lower bounds for them in the next section.

If $t_it_j<5$, merge the two entries. Since $E<1$, this preserves $B,E$ and cannot decrease the objective. If $b_i=5$ and $\lfloor t_i t_j/5\rfloor=b_j$ for every $j\ne i$, delete the entry. Since $H_5(B)-H_5(B-5)=B-5$, this preserves $\Delta,r$ and cannot increase $E$. Repeat until neither operation applies.

Put $\rho_{ij}=t_it_j-5\lfloor t_it_j/5\rfloor$ and $c(b)=b(5+2e-b)$. Expanding the square and dropping $-\sum f_i^2$ gives

```math
10\Delta < e^2+\sum_i c(b_i)-2\sum_i b_if_i-2\sum_{i \lt j}\rho_{ij}-r(5-r). \tag{1}
```

Below, “a $b$” denotes an entry with integer part $b$. For two entries with integer parts $a\le b$ whose fractional parts sum to $s$, the product is at most
$ab+bs+[a=b]s^2/4$. For $a<b$, assigning the entire fractional sum to the smaller entry gives the bound. Brackets denote an indicator, equal to 1 if the condition holds and 0 otherwise.

Group entries by integer part, using the same letters as the enumeration variables in the code below. Subdivide each of classes 3 and 6 to determine which products can reach the next multiple of 5.

| Integer part | Number of entries | Subdivision |
|---:|---|---|
| 1, 2, 4, 7 | $i,j,l,p$, respectively | None |
| 3 | $k=h+v$ | $h$ entries with $f\ge1/7$ and $v$ with $f<1/7$ |
| 6 | $u=x+m$ | $x$ entries with $f\ge1/6$ and $m$ with $f<1/6$ |

After merging, each pairwise product is at least 5, so

```math
i\le1,\quad i(j+k)=0,\quad j\le2,\qquad
\frac{3[j=2]+h}{7}+\frac x6 \lt e .
```

Indeed, the fractional parts of two entries in class $2$ sum to at least $2\sqrt5-4>4/9$, and three entries in class $2$ would give $E>2/3$. The product of a $1$ and a $3$ is strictly less than $3(1+2/3)=5$.

Put $P(n)=\binom n2$. We can use the following lower bound on the sum of the remainders.

```math
R=4P(v)+P(l)+P(m)+jk+2kl+3l[j=2]+iu
 +4hv[h=4]+3vm[h=3]\ \le\ \sum_{\mu<\nu}\rho_{\mu\nu}. \tag{2}
```

The first five terms and $iu$ sum the residues modulo 5 of the corresponding products of integer parts. None of these pairs can reach the next multiple of 5. If $j=2$, the larger $2$ has fractional part at least $\sqrt5-2$, so the fractional parts of the smaller $2$ and any $4$ sum to less than $1/2$. Outside each pair counted by the last two terms, three entries in class $3$ still have $f\ge1/7$. The fractional parts within the pair therefore sum to less than $2/3-3/7=5/21$, again ruling out a carry.

Temporarily omit class $5$ and all entries with integer part $\ge8$. Apart from $-r(5-r)$, the remaining terms in (1) are bounded above by

```math
A=e^2+i c(1)+j c(2)+k c(3)+l c(4)+u c(6)+p c(7)-2R-6h/7-2x .
```

To find the maximum we need check only $p=x=0,\ v\le2,\ l\le5,\ m\le1$. Indeed, $c(7)<0,\ c(6)\le2$, and the three quadratic terms prevent any further gain when $v,l,m$ increase beyond their respective bounds. The three maxima are $305/16,\ 971/28,\ 2512/63$, respectively. This already gives $10\Delta<40$ for the third case, provided the omitted entries cannot raise the bound.

If $n>0$ entries in class $5$ remain, choose one with the smallest fractional part $f$. It must have a partner $b+g$ such that $5g+f(b+g)\ge5$. Thus $b\ge8$, since otherwise the left-hand side would be at most $7(f+g)<5$. Write $M=\max b_i$. Then

```math
n\le\frac{(E-g)(M+g)}{5(1-g)}<\frac{e(M+1)}5,\qquad
f+g\ge5/M .
```

Thus whenever $M\ge8$, the combined contribution to the upper bound from class $5$ and integer parts $\ge8$ is at most
$c(M)+\max(0,2e^2(M+1)-50/M)$. This decreases for $M\ge8$. Evaluating at 8 and adding each of the three maxima gives a value less than the corresponding $10K$. Thus none of these entries can occur. An entry in class $0$ cannot have product at least 5 with any entry of integer part $\le7$, and a single entry cannot satisfy $\Delta\ge K$.

The excess of each maximum over $10K$ is less than 15. The preceding bound lets us restrict the search to $p\le2,\ v\le3,\ l\le9,\ m\le5$. Indeed, $p\ge3$ incurs losses of at least $31.5,21,14$ in the three cases, respectively, and in the third case the excess is less than 10. Raising $v$ from 2 to 4, $l$ from 5 to 10 or $m$ from 1 to 6 incurs losses of at least $20,70/3,20$, respectively. Further increases only add to these losses.

## Checking the carry condition for each pair

A pair has a carry if its floored product exceeds $\lfloor ab/5\rfloor$. Since $b\le7$, each pair can have at most one carry. Assign the entries counted by $h$ and $x$ the respective lower bounds $d=1/7,1/6$ on their fractional parts, and use 0 for the other entries. The fractional parts of a given pair sum to strictly less than $s=e-h/7-x/6+d_1+d_2$, so a carry requires
$bs+[a=b]s^2/4>5-(ab\bmod5)$. The following three restrictions apply simultaneously.

1. Each $6$ can have carries with at most two entries in class $3$. Otherwise let $z$ be the fractional part of that $6$. Its product with the smallest of three such entries in class $3$ would be strictly less than $(3+(2/3-z)/3)(6+z)\le20$.
2. Regard all entries in classes $3,6$ as $N=k+u$ vertices. The fractional parts at the ends of an edge with a carry sum to more than $2/7$. If $e\le1/2$, every two such edges intersect, so there are at most $\max(3,N-1)$ edges. If $N\ge5$, any five vertices span at most seven such edges. Otherwise we would have a complete graph with at most two edges missing, which still contains a triangle and a disjoint edge. Summing the three inequalities on the triangle, dividing by 2 and adding the inequality on the disjoint edge gives $E>5/7$. Averaging over five-vertex subsets bounds the number of edges by $\lfloor7P(N)/10\rfloor$.
3. If $j=1$, a carry between that $2$ and a $4$ or $6$ requires a fractional sum of at least $1/2$. A carry between a $4$ and a $6$ requires at least $1/6$, so any two carry edges of different types must intersect. According as the number of carry edges incident to the $2$ is 0, 1, 2 or at least 3, the total number of edges of the two types is at most $lu,\ 1+\max(l,u),\ 3,\ l+u$, respectively.

The computation gives the following results. The second column includes the correction for $r$. The third gives the reduced integer parts without distinguishing the subclasses counted by $h,x$.

| $(K,e)$ | Multiplicity vectors passing (1) and (2) | Cases where the pairwise bounds still allow increment $K$ |
|---|---:|---|
| $(1,1/4)$, $r\ne0$ | 15 | None |
| $(2,1/2)$ | 69 | Three entries in class $3$, optionally with one $2$ |
| $(3,2/3)$ | 92 | Four entries in class $3$, optionally with one $2$ |

In the last two rows, $\Delta\ge K$ requires a carry between every two entries in class 3. Each such pair sums to at least $2\sqrt{10}$. Summing gives $E\ge3\alpha$ or $E\ge4\alpha$, respectively. At equality all entries in class 3 equal $\sqrt{10}$, and any entry in class 2 has fractional part zero. Merging and deletion preserve the residue and cannot increase $E$, so the lower bound holds for the original real vector. The constructions at the outset now establish the minimum offsets. To count all optimizers at $E=1/4,1/2$ one must include both endpoints and reverse the merges, as in [All optimizers at plateau right endpoints](classification-at-right-endpoints.md).

## Reproducing the calculation with integers

A common denominator for the rational bounds above is $84$. In the code `E` denotes the scaled strict upper bound $84e$, and `T` denotes the upper bound on the increment. The loops enumerate class sizes without discretizing $t_i$. The code also checks the maxima of $A$, since the loops include the smaller range needed to compute them.

~~~python
from itertools import combinations, product
from collections import Counter
from fractions import Fraction

Q = 84
def C(n):
    return n*(n-1)//2

for K, E in enumerate((21, 42, 56), 1):
    c = [b*Q*((5-b)*Q+2*E) for b in range(8)]
    top, count, ans = 0, 0, set()
    for i,j,h,v,l,m,x,p in product(*map(range,(2,3,5,4,10,6,4,3))):
        k,u = h+v,m+x
        if i*(j+k) or 36*(j==2)+12*h+14*x >= E:
            continue
        R = 4*C(v)+C(l)+C(m)+j*k+2*k*l+3*l*(j==2)+i*u
        R += 4*h*v*(h==4)+3*v*m*(h==3)
        A = E*E+i*c[1]+j*c[2]+k*c[3]+l*c[4]+u*c[6]+p*c[7]
        A -= (2*R+2*x)*Q*Q + 72*h*Q
        top = max(top,A)
        w,r = divmod(i+2*j+3*k+4*l+6*u+7*p,5)
        if (K==1 and r==0) or A <= Q*Q*(10*K+r*(5-r)):
            continue
        count += 1
        V = [(1,0)]*i+[(2,0)]*j+[(3,12)]*h+[(3,0)]*v
        V += [(4,0)]*l+[(6,0)]*m+[(6,14)]*x+[(7,0)]*p
        T = -5*C(w)-w*r
        g = Counter()
        for (a,d),(b,f) in combinations(V,2):
            T += a*b//5
            s = E-12*h-14*x+d+f
            if 4*b*Q*s+(a==b)*s*s > 4*Q*Q*(5-a*b%5):
                g[a,b] += 1
        z = g[3,3]+min(g[3,6],2*u)+g[6,6]
        N = k+u
        if E<=42:
            z = min(z,max(3,N-1))
        elif N>=5:
            z = min(z,7*C(N)//10)
        T += sum(g.values())+z-g[3,3]-g[3,6]-g[6,6]
        if j==1:
            T -= max(0,g[2,4]+g[2,6]+g[4,6]-max(l*u,l+u,3,1+max(l,u)))
        if T>=K:
            ans.add((tuple(a for a,_ in V),T))
    print(K,Fraction(top,Q*Q),count,sorted(ans))
~~~

[Back to the unified formula](../../01-minimum-sum/minimum-sum-formula.md) · [How the local results for each main entry enter the global proof](52-families-and-endpoint-optimizers.md) · [All optimizers at plateau right endpoints](classification-at-right-endpoints.md)
