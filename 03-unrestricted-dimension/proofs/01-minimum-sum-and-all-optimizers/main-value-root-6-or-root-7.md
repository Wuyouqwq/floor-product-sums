# Upper bounds on the increment and minimum offsets for main entry $\sqrt6$ or $\sqrt7$

Fix $`d\in\{6,7\}`$. For any finite collection of exceptional entries $y_i>0$, write

```math
t_i=\sqrt d\,y_i=b_i+f_i,\qquad b_i=\lfloor t_i\rfloor,\quad
E=\sum_i f_i,\quad B=\sum_i b_i,\quad j=B\bmod d,
```

```math
\Delta=\sum_{i \lt k}\left\lfloor\frac{t_it_k}{d}\right\rfloor-H_d(B),
\qquad H_d(dn+j)=d\binom n2+nj\quad(0\le j \lt d).
```

Append $n$ copies of $\sqrt d$ and put $p=dn+B$. The coordinate sum is $(p+E)/\sqrt d$ and the sum of the floored pairwise products is $H_d(p)+\Delta$. Suppose that for these fixed exceptional entries, infinitely many values of $n$ give an objective exceeding the best of the six basic constructions under the same upper bound on the coordinate sum. Then necessarily

```math
E\le U_d=\sqrt{2d}-d/2.
```

Indeed, write $T$ for the coordinate sum. The vector above has objective $T^2/2-(\sqrt d/2+E/\sqrt d)T+O(1)$, while the basic construction for $\sqrt2$ gives at least $`T^2/2-\sqrt2\,T-O(1)`$. Comparing the linear terms gives the necessary condition and motivates the ranges of offsets below. The theorem itself applies to arbitrary positive real vectors, with no need to designate exceptional entries in advance.

**Theorem.** Assume $E<7/15$ for $d=6$ or $E<1/4$ for $d=7$. For fixed $j$, the table gives the minimum $E$ subject to $\Delta\ge h$. A dash means no solution exists. Dividing the tabulated value by $\sqrt d$ gives the contribution of the offset to the original coordinate sum.

| $d$ | $j$ | $h=1$ | $h=2$ | $h\ge3$ |
|---:|:---|---:|---:|---:|
| 6 | 0 | 0 | 0 | — |
| 6 | 1 to 5 | 0 | $2/5$ | — |
| 7 | 0 | 0 | 0 | — |
| 7 | 1 to 6 | 0 | — | — |

The table fixes the residue $j$. If the sum $B$ of the integer parts is prescribed as well, check that the integer parts of the construction below sum to at most $B$, then make up the difference with copies of $d$. In particular, when $j=0$, both $\Delta\ge1$ and $\Delta\ge2$ allow $E=0$, since the same zero-offset construction attains $\Delta=2$.

## Constructions

We list the scaled coordinates $t_i$. For residue zero take $(2,3,3,4)$ for $d=6$ and $(3,3,3,5)$ for $d=7$. Both give $\Delta=2$. The following vectors, listed in increasing order of nonzero residue, all give $\Delta=1$.

- For $d=6$ take $(3,4)$, $(2,3,3)$, $(2,3,4)$, $(3,3,4)$ and $(2,3)$.
- For $d=7$ take $(3,5)$, $(3,3,3)$, $(2,4,4)$, $(3,3,5)$, $(4,4,4)$ and $(3,3)$.

**The only feasible case in the table requiring a positive offset is $d=6$, $j\ne0$ and $\Delta\ge2$.** Take one $12/5$ and $m$ copies of 5 with $3\le m\le7$. Then $E=2/5<U_6$ and $B=2+5m=6(m-1)+(8-m)$, so each of the five nonzero residues occurs exactly once. The floored products among these remaining entries sum to

```math
2m+4\binom m2=2m^2=H_6(B)+2.
```

In the original coordinates these entries are $(12,25^{[m]})/\sqrt{150}$, with the superscript denoting multiplicity. Each main entry $\sqrt6$ can be written as $30/\sqrt{150}$. These are precisely the five families with denominator $\sqrt{150}$ in the [unified formula](../../01-minimum-sum/minimum-sum-formula.md).

## Step 1 of the upper bound. Controlling large entries

Put

```math
g_{ik}=d\left\lfloor\frac{t_it_k}{d}\right\rfloor-b_i b_k,\qquad
C=2d\Delta+j(d-j)=\sum_i b_i(d-b_i)+2\sum_{i \lt k}g_{ik}.
```

The last equality follows from $2dH_d(B)=B^2-dB+j(d-j)$. Bounding $C$ treats all residues at once. For a nonzero residue, $\Delta\ge2$ requires $C\ge4d+(d-1)$, hence at least 29 for $d=6$ and at least 34 for $d=7$.

We assume $E<e$ with $e=7/15$ for $d=6$ and $e=1/4$ for $d=7$. Both cutoffs strictly exceed the corresponding $U_d$. We also treat $d=6,\ E<e=2/5$ separately to rule out a smaller offset for a nonzero residue with $\Delta\ge2$.

Call the entries with $b_i<d$, $b_i=d$ and $b_i>d$ small, middle and large, respectively. Let $S$ and $L$ be the sets of small and large entries, respectively, and put $B_S=\sum_{i\in S}b_i$ and $F=\sum_{i\in L}f_i$. Write $C_S$ for the rightmost expression for $C$ restricted to small entries. We have

```math
C\le C_S+2F(B_S-d-1)+e^2. \tag{*}
```

For small–middle and middle–middle pairs we have $g_{ik}=0$, since the product of the integer parts is a multiple of $d$ and the increase is at most $dE+E^2/4<d$. For small–large and large–large pairs use $g_{ik}\le b_i f_k+b_k f_i+f_i f_k$. The sum of $2g_{ik}$ over these edges is at most

```math
2FB_S+2\sum_{i\in L}b_i(E-f_i)+e^2.
```

It remains to control the edge between a large entry $i$ and a middle entry $k$. If $b_i\le2d$, then $b_i-d\ge1>f_i$ bounds the increase in the product by $b_i E<d$, so $g_{ik}=0$. If $b_i>2d$, every positive $g_{ik}$ is at least $d$, whence

```math
g_{ik}\le d f_i+(b_i+f_i)f_k
\ \Longrightarrow\ 
g_{ik}\le\frac{b_i+f_i}{1-f_i}f_k\le(2b_i+1)f_k .
```

Hence $`2\sum_{k:\,b_k=d}g_{ik}\le b_i(b_i-d-2E)`$ for each large entry. Indeed, for $b_i\le2d$ the left-hand side vanishes. For $b_i>2d$ it is less than $2b_i+1$ while the right-hand side is at least $d b_i$. Combining these bounds with the terms $b_i(d-b_i)$ for the large entries leaves $-2\sum_{i\in L} b_i f_i\le-2(d+1)F$, proving $`(*)`$.

## Step 2 of the upper bound. Three cases for the small entries

First merge any pair with $t_it_k<d$. Its contribution was zero, and merging cannot decrease its total contribution against the other entries. Since $E<1$, merging preserves $B,E$. Repeat until no such pair remains and apply $`(*)`$ to the resulting vector. Let $a_x$ count entries with $b_i=x$. Then $a_1,a_2\le1$, and $a_1=1$ implies $a_2=\cdots=a_{d-2}=0$. These facts follow from $(2+e/2)^2<d$ and $(1+e)(d-2)<d$. An entry with $b_i=0$ contributes nothing to $C_S,B_S$.

Consider two small entries with integer parts $1\le x\le y<d$. We say the pair has a carry if adding the fractional parts increases the floored product beyond $\lfloor xy/d\rfloor$. For $x<y$ the increase in the product is at most $y(f_i+f_k)$, and for $x=y$ it is at most $xe+e^2/4$. Comparing these bounds with $d-(xy\bmod d)$ in each case leaves only the following possible pairs with a carry. Each carry increases the floor by 1, and we obtain lower bounds on the required sum of the fractional parts.

- For $d=6$ the only possibilities are $(1,5)$, requiring at least $1/5$, and $(2,5)$, requiring at least $2/5$.
- For $d=7$ the only possibilities are $(1,6)$, requiring at least $1/6$, and $(4,5)$, requiring at least $1/5$.

In each case the two types of carry cannot coexist, since integer part $1$ precludes $2,\ldots,d-2$. For $d=7$, at most one entry of class $4$ can have a carry with some entry of class $5$. Otherwise let $v$ be the smaller fractional part of two such entries in class $4$ and $w$ the largest fractional part in class $5$. Then $2v+w<1/4$ gives $(4+v)(5+w)<(4+v)(21/4-2v)\le21$, a contradiction.

There are three cases, in order. No pair has a carry, a pair of type $(1,d-1)$ has a carry, or a pair of the other type has a carry. Let $u$ be the lower bound on the fractional sum above, taking $u=0$ if there is no carry. The respective upper bounds $N$ on the number of pairs with a carry are $0,a_{d-1},a_5$. Hence $F\le e-u$ and

```math
C_S\le P=\sum_{x=1}^{d-1}a_x\bigl[x(d-x)-(a_x-1)(x^2\bmod d)\bigr]
-2\sum_{1\le x \lt y \lt d}a_xa_y(xy\bmod d)+2dN .
```

By $`(*)`$, we have $C\le P+2F(B_S-d-1)+e^2$. We know only that $0\le F\le e-u$, and $B_S-d-1$ can have either sign. Thus we take the larger value of $Q(\lambda)=P+\lambda(B_S-d-1)$ at the two endpoints $`\lambda=0,\,2(e-u)`$, then add $e^2$.

## Step 3 of the upper bound. Checking eight rows of quadratic bounds

| $d$ | $e$ | Pair type with a carry | $\max Q(0)$ | $\max Q(2(e-u))$ |
|---:|---:|:---|---:|---:|
| 6 | $7/15$ | None | 24 | $86/3$ |
| 6 | $7/15$ | $(1,5)$ | 21 | $452/15$ |
| 6 | $7/15$ | $(2,5)$ | 33 | $107/3$ |
| 6 | $2/5$ | None | 24 | 28 |
| 6 | $2/5$ | $(1,5)$ | 21 | $138/5$ |
| 7 | $1/4$ | None | 28 | 31 |
| 7 | $1/4$ | $(1,6)$ | 26 | $179/6$ |
| 7 | $1/4$ | $(4,5)$ | 28 | $143/5$ |

We maximize subject to the count restrictions above and the presence of both endpoints of the specified pair type. There is no endpoint restriction in the absence of carries. It suffices to check values from 0 to 6 for $a_3,\ldots,a_{d-1}$. Fix the other variables and write $Q=-r a_x^2+L a_x+\text{constant}$, where $r=x^2\bmod d>0$. From the formula above, for $d=6$ and $x=3,4,5$ the coefficients $L$ are bounded by $15,16,32/3$, respectively. For $d=7$ and $x=3,4,5,6$ the coefficients $L$ are bounded by $16,16,29,10$, respectively. When estimating the coefficient of $a_{d-1}$, retain the negative cross term from the other endpoint of the specified pair with a carry. In every column $L\le13r$, so reducing a multiplicity greater than 6 to 6 cannot decrease $Q$.

The code below scales $e,u$ and the table entries by 60, using integer arithmetic throughout. Each pair in the output corresponds to the last two columns of the table. For example, the third pair for $d=6,e=7/15$ is $[1980,2140]$, giving $33,107/3$ after division by 60.

~~~python
from itertools import product

def check(d, e60, x, y, u60):
    R = range(1, d)
    best = [-10**6, -10**6]
    for z in product(range(2), range(2), *([range(7)] * (d-3))):
        a = (0,) + z
        if a[1] and any(a[2:d-1]):
            continue
        if x and not (a[x] and a[y]):
            continue
        B = sum(i*a[i] for i in R)
        P = sum(a[i]*(i*(d-i) - (a[i]-1)*(i*i % d)) for i in R)
        P -= 2*sum(a[i]*a[k]*(i*k % d) for i in R for k in range(1, i))
        P += 2*d*a[y]   # y=0 if no pair has a carry
        for k in (0, 1):
            best[k] = max(best[k], 60*P + 2*k*(e60-u60)*(B-d-1))
    return best

for d, e60, cases in [
    (6, 28, [(0,0,0), (1,5,12), (2,5,24)]),
    (6, 24, [(0,0,0), (1,5,12)]),
    (7, 15, [(0,0,0), (1,6,10), (4,5,12)]),
]:
    print([check(d, e60, *case) for case in cases])
~~~

Finally, for $d=6$ we have $C\le107/3+(7/15)^2<36$, hence $\Delta\le2$. If $E<2/5$, then $C\le28+(2/5)^2<29$, whereas $\Delta\ge2$ for a nonzero residue requires at least $C\ge24+5=29$. For $d=7$ we have $C\le31+(1/4)^2<34$, below both the 42 required for $\Delta\ge3$ and the $28+6=34$ required for $\Delta\ge2$ with a nonzero residue. Together with the constructions, this proves the theorem.

[Back to the unified formula](../../01-minimum-sum/minimum-sum-formula.md) · [How the local results for each main entry enter the global proof](52-families-and-endpoint-optimizers.md) · [All optimizers at plateau right endpoints](classification-at-right-endpoints.md)
