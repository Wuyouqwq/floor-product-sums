# When does a mixed radical with six copies of $\sqrt5$ correspond to just one target?

Take $s$ copies of $\sqrt2$ and six of $\sqrt5$. Their sum is $U_s=s\sqrt2+6\sqrt5$ and their objective is $S_s=s^2+17s+75$. Let $g(M)$ be the minimum sum of a nonnegative real vector of arbitrary finite length satisfying $\Phi(x)\ge M$. In the range $S_s\le10^{12}$, whenever $g(S_s)=U_s$ we have [N(Sₛ−1) = 0](when-exact-optimizers-do-not-exist.md). That is, there is no exact optimizer with sum $g(S_s-1)$ and objective $S_s-1$. The same observation holds even up to $10^{24}$.

**This implication fails for general $s$.** Sometimes $g(S_s)=U_s$ while a different vector of sum strictly less than $U_s$ satisfies $\Phi=S_s-1$ exactly. In that case the plateau of $g$ containing $S_s$ consists of a single integer.

The first parameter for which this occurs is

```math
\boxed{s=21\,904\,264\,237\,682\,954.}
```

The corresponding target is

```math
\boxed{S_s=479\,796\,791\,794\,236\,774\,297\,390\,662\,776\,409.}
```

We then have

```math
g(S_s)=s\sqrt2+6\sqrt5,\qquad
g(S_s-1) \lt g(S_s).
```

The vector attaining $\Phi=S_s-1$ comes from the half-offset construction with main term $\sqrt3$. Put

```math
q=53\,654\,270\,573\,416\,808,\qquad
n=17\,884\,756\,857\,805\,601.
```

Then the vector

```math
\left((\sqrt3)^{[n]},(3/2,2,2)/\sqrt3\right)
```

has sum $(q+1/2)/\sqrt3<U_s$ and objective exactly $S_s-1$.

Under $T(x)<U_s$, maximize $\Phi(x)$ separately for each of the six main terms and subtract $S_s$ to obtain the following table.

| Parameter $d$ of the main term $\sqrt d$ | Maximum in each class minus $S_s$ |
|---:|---:|
| 1 | −1,814,056,995,271,962 |
| 2 | −2 |
| 3 | −1 |
| 5 | −4,940,648,065,901,392 |
| 6 | −1,631,866,705,680,253 |
| 7 | −3,264,173,934,173,083 |

## Proof that this is the first example

A short program checks the cases $s<233$ individually. Thereafter, if $g(S_s)=U_s$ and $N(S_s-1)>0$, the missing-value criterion above implies that under $T<U_s$ the maximum of $\Phi$ must be exactly $S_s-1$. The preceding candidate with main term $\sqrt2$ has only $\Phi=S_s-2$. Thus the representative at the right endpoint of the plateau containing $S_s-1$ must come from a different main term.

If another offset construction with parameter $d$ satisfies $\Phi=S_s-1$, let its numerator be $q$, its residue $r=q\bmod d$, and its increment over the reference value $K$. Put

```math
v=2s+17,\qquad w=2q-d.
```

Direct expansion gives

```math
\boxed{w^2-2dv^2=2d(7-4K)+(d-2r)^2.}
```

It therefore suffices to solve finitely many generalized Pell equations. For $d=1,3,5,6,7$ the respective fundamental units $(a,b)$ are

```math
(3,2),(5,2),(19,6),(7,2),(15,4).
```

The forward iteration is

```math
(w,v)\longmapsto (aw+2dbv,\ av+bw).
```

To enumerate initial solutions we need only consider $1\le v\le200$. Indeed, write $R$ for the right-hand side. At the first step where the inverse transformation would make some component nonpositive, we must have

```math
2dv^2\le-a^2R
\quad\text{or}\quad
v^2\le b^2R.
```

As long as both components remain positive after the inverse transformation, $v$ strictly decreases, since forward iteration from the preceding positive solution strictly increases $v$. Substitution of the full offset table shows that 200 suffices.

Taking $r,K$ from each row of the [offset table in the uniform formula](minimum-sum-formula.md) gives 78 initial solutions. Iterate up to the stated $s$, keeping solutions with $v$ odd and $w+d\equiv2r\pmod{2d}$. Removing duplicates for $s\ge233$ leaves just 461 records to check. The 461st is the first to meet the conditions. Each of the preceding 460 admits a feasible vector of smaller sum.

The corresponding Pell equation has a particularly simple form.

```math
w^2-6v^2=19,\qquad
w+v\sqrt6=(13+5\sqrt6)(5+2\sqrt6)^{16}.
```

Thus even checking the first million parameter values would miss this type of singleton plateau.


## Reproducing the calculation

Run the following code at the project root using the [integer comparison routine](../../lab/math_ai/theory/prices.py). The list of values of $K$ includes the maximum increment over the reference value at zero offset. For a fixed sum keep only a vector maximizing $\Phi$. Even if an equation admits extra candidates in this procedure, the final step compares all candidate sums again.

~~~python
import sys
sys.path.insert(0,'lab')
from math_ai.theory.prices import query, price
from math import isqrt
for s in range(233):
    assert query(s*s+17*s+75)[2]!=price([((2,2),s),((5,5),6)])

def solo(limit=21904264237682954):
    seen=set()
    seeds=0
    for d,a,b in [(1,3,2),(3,5,2),(5,19,6),(6,7,2),(7,15,4)]:
        for r in range(d):
            ks={1:[0,1,2],3:[0,1,2] if r==0 else [0,1],
                5:[[1,2],[0,1,2],[0,1,2,3],[0,1,2],[0,1,2,3]][r] if d==5 else [],
                6:[2] if r==0 else [1,2],7:[2] if r==0 else [1]}[d]
            for k in ks:
                R=2*d*(7-4*k)+(d-2*r)**2
                assert max(-a*a*R//(2*d),b*b*R)<201**2
                for v in range(1,201):
                    q=2*d*v*v+R
                    if q<=0:continue
                    w=isqrt(q)
                    if w*w!=q or (a*w>2*d*b*v and a*v>b*w):continue
                    seeds+=1
                    while v<=2*limit+17:
                        if v%2 and (w+d-2*r)%(2*d)==0 and v>=483:
                            seen.add((v-17)//2)
                        w,v=a*w+2*d*b*v,a*v+b*w
    assert (seeds,len(seen))==(78,461)
    for s in sorted(seen):
        m=s*s+17*s+75
        start,end,cost,reps=query(m)
        if cost==price([((2,2),s),((5,5),6)]) and start==m:
            assert s==limit and end==m
            print(s,m,query(m-1)[:3])
            break
    else:
        raise AssertionError()
    print(list(sorted(seen)).index(s)+1)
solo()
~~~

[Criterion for N(M) = 0](when-exact-optimizers-do-not-exist.md) · [Other Pell equations near triangular numbers](near-triangular-numbers.md)
