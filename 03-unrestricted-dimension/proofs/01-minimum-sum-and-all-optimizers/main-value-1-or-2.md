# Minimum offsets and equality cases for main entry 1 or 2

Let $x$ be a positive vector of finite dimension. Write $T(x)=\sum_i x_i$ and $\Phi=\sum_{i<j}\lfloor x_ix_j\rfloor$. For $d=1,4$ put

```math
t_i=\sqrt d\,x_i=b_i+e_i,\quad b_i=\lfloor t_i\rfloor,\quad
B=\sum_i b_i,\quad E=\sum_i e_i.
```

The cases of main entries 1 and 2 admit a common baseline. For $d=1$ take $p=B$, and for $d=4$ consider only odd $B=2p+1$. In the ranges of $E$ in the table below, both cases satisfy $p=\lfloor T(x)\rfloor$ and the respective coordinate sums are

```math
T=p+E\quad(d=1),\qquad T=p+(1+E)/2\quad(d=4).
```

We can therefore use $p$ ones as the baseline in both cases and write $\Delta=\Phi-\binom p2$. The table gives vectors in the **$t_i$** coordinates. Any number of copies of $d$ may be appended, and superscripts denote multiplicities. [Section 3 of the global proof](52-families-and-endpoint-optimizers.md) treats $d=4$ with even $B$ separately.

| $d$ | Range | Condition | Minimum $E$ | All minimizing vectors |
|---:|---|---|---|---|
| 1 | $E<0.915$ | $\Delta\ge1$ | $13/\sqrt5-5$ | $(3/\sqrt5,\sqrt5,\sqrt5)$ |
| 1 | As above | $\Delta\ge2$ | Impossible | |
| 4 | $E<0.829$, $B$ odd | $\Delta\ge1$ | $1/3$ | $(4/3,3^a)$, $a=2,4$ |
| 4 | As above | $\Delta\ge2$ | $2/3$ | $(8/3,3^a)$ or $(4/3,4/3,3^a)$, $a=3,5$ |
| 4 | As above | $\Delta\ge3$ | Impossible | |

The two rational cutoffs strictly exceed $\sqrt2-1/2$ and $2\sqrt2-2$, respectively. Each equality case has $\Delta$ exactly equal to the lower bound in its condition. If $p$ is fixed as well, keep only constructions that can be extended to the required $B$. For example, when $d=4$, each additional 4 increases $p$ by 2. The two patterns of remaining entries for $\Delta=1$ start at $p=3,6$, respectively, and those for $\Delta=2$ start at $p=5,8$. Each covers all subsequent values of the same parity.

Thus for $p\ge8$ and $\Delta\ge1$, vectors with main entry 1 satisfy $T(x)\ge p+13/\sqrt5-5$, whereas main entry 2 allows $T(x)=p+2/3$. Under $\Delta\ge2$ the minimum sum for main entry 2 is $p+5/6$. The two equality cases differ in whether $8/3$ is split. These give the two positive offsets from the integer $p$ in the [unified formula](../../01-minimum-sum/minimum-sum-formula.md). Comparisons must use the original sum $T(x)$, since $E$ depends on the scaling. For instance, $(4/3,3,3)$ corresponds to $(2/3,3/2,3/2)$, which gives $E=1/3$ for $d=4$ but $E=5/3$ for $d=1$.

## 1. Reduction and bounds on multiplicities

Write $\eta_1=0,\ \eta_4=3$ and put

```math
g_{ij}=d\left\lfloor t_it_j/d\right\rfloor-b_i b_j,\qquad
C=2d\Delta+\eta_d
=\sum_i b_i(d-b_i)+2\sum_{i \lt j}g_{ij}.
```

Here $g_{ij}$ measures the difference between $d$ times the floored product of the actual coordinates and $b_i b_j$, the product of the integer parts. Expanding $B^2$ gives the identity above, with the constant 3 coming from $4B-B^2=3-4p(p-1)$. To test deletion of an entry, we need only inspect its own term and the edges incident to it.

At each step merge a pair with $t_it_j<d$ or delete an entry whose removal does not decrease $\Delta$. For $d=1$ test any entry for deletion. For $d=4$ test only entries with even $b_i$. Since $E<1$, merging preserves both $B,E$. The merged pair contributed zero, and its total contribution against the other entries cannot decrease. Deletion does not increase $E$ and preserves the parity condition for $d=4$. Both operations decrease the number of entries, so the procedure terminates.

Henceforth assume no further operation is possible, $\Delta\ge1$ and $E<R$, where $R$ is the cutoff in the table or a smaller number specified below. Let $m=\max b_i$ and let $n_j$ count the indices with $b_i=j$. Since all pairwise products are at least $d$, we have $n_0\le1$, and $m=0$ precludes $\Delta>0$. For $d=4$ we also have $n_1\le1$ and $n_0(n_1+n_2+n_3+n_4)=n_1n_2=0$. Indeed, for two integer parts $x>y$ the product exceeds $xy$ by less than $xR$, and for equal integer parts the increase is less than $xR+R^2/4$.

For each positive integer part $j$ eligible for the deletion test, choose an entry in that class with the smallest $e_i=u$. Since it cannot be deleted,
```math
j(d-j)+2\sum_{k\ne i}g_{ik}>0. \tag{1}
```
From the positive $g_{ik}$ we can select $K$ units of size $v$ each, with the following choices.

| Condition | $v$ | $K$ |
|---|---:|---:|
| $d=1,\ j\ge1$ | 1 | $1+\binom j2$ |
| $d=4,\ j=2$ | 2 | 1 |
| $d=4,\ j\ge4$ even | $\gcd(j,4)$ | $1+j(j-4)/(2v)$ |

The last two rows use the fact that all $g_{ik}$ are multiples of $v$. In particular, when $j=2$, (1) gives only $\sum_{k\ne i}g_{ik}>-2$, so we also use the oddness of $B$. Since $\sum_{k\ne i}g_{ik}\equiv-2(B-2)\equiv2\pmod4$, this sum is at least 2.

If we take $c_k$ units from neighbor $k$, then $(j+u)e_k\ge v c_k-b_k u$. At most $K$ distinct neighbors are selected. Suppose $a$ of them also belong to class $j$. Then
```math
R>E\ge(n_j-a)u+\frac{vK-u\sum_{k:\,c_k>0}b_k}{j+u}.
```
Since $vK>jR$, necessarily $u>0$. Expanding, dropping the nonnegative term $(n_j-a)u$ and using $n_j u<R$ gives
```math
\frac{vK n_j}{R}
 \lt j n_j+\frac{vK-jR}{u}
 \lt R+\sum_{k:\,c_k>0}\left(b_k+j\,\mathbf 1_{b_k=j}\right)
\le R+K\max(m,2j).
```
Hence
```math
n_j<\frac{R\max(m,2j)}v+\frac{R^2}{vK}. \tag{2}
```

## 2. Bounding the largest integer part

Put $A(j)=j(d+2R-j)$ and $\rho_{ik}=t_i t_k-d\lfloor t_i t_k/d\rfloor$. Expanding $C$ gives
```math
C<\sum_j A(j)n_j+R^2-2\sum_i b_i e_i-2\sum_{i \lt k}\rho_{ik}. \tag{3}
```

**Case $d=1$.** We can drop the last two terms. If $m\ge7$, (2) gives $n_1,n_2\le m$. The remaining positive-index classes have negative coefficients and at least one entry has integer part $m$, so
```math
2\le C<0.84+3.49m+m(2.83-m)<2.
```
Thus $m\le6$.

**Case $d=4$.** For two entries in class 3, the increase in the product is $v'=3(e_i+e_k)+e_i e_k<3$, so $\rho_{ik}\ge1$. For two entries in class 5, write $v'=5(e_i+e_k)+e_i e_k$. Then $\rho_{ik}\ge1-v'/3$, since the remainder is $1+v'$ when $v'<3$ and the right-hand side is nonpositive otherwise. Summing over these pairs and retaining $-10\sum_{b_i=5}e_i$ in (3) gives
```math
C<\frac{4R^2}3+\sum_j A(j)n_j-n_3(n_3-1)-n_5(n_5-1)
+\frac{10R}3(n_5-4)_+ . \tag{4}
```

In (4) the total for class 3 is at most $n_3(9-n_3)\le21$, and that for class 5 is at most $n_5(7.06-n_5)\le13$. If $m\ge13$, (2) gives $n_2<0.415m+0.345$ and $n_4<0.208m+0.173$. We also have $A(1)<5,A(2)<7.32,A(4)<6.64$, so
```math
11\le C<44+10.1m-m^2<11.
```
Thus $m\le12$. Applying (2) again yields $n_2\le5,n_4\le2$. Substituting in (4) gives $n_3,n_5\le17$, since if either multiplicity reaches 18, the magnitude of its negative contribution already exceeds the sum of all other positive contributions.

## 3. Excluding intervals by integer arithmetic

Test the conditions $\Delta\ge h$ and $E<R$ together for each case. The first two sections leave finitely many choices for the multiplicities of the integer parts. For $d=1$, we have $A(j)<0$ starting at $j=3$. For $d=4$, we have $A(j)<0$ starting at $j=6$. Enumerate the multiplicities associated with these negative coefficients one at a time, terminating a branch if the remaining upper bound falls below $2dh+\eta_d$.

Sort by increasing $b_i$ and then by increasing $e_i$ within each class. Take $D=256$ and $q_i=\lfloor D e_i\rfloor$, so $\sum q_i\le\lceil DR\rceil-1$. Maintain integer intervals $l_i\le q_i\le u_i$ and narrow them using the within-class ordering and the sum bound. Specifically, from position $i$ to the end of its class, every entry is at least $q_i$. Subtract the lower bounds outside this segment from the sum bound and divide the remainder by the segment length to obtain an upper bound on $q_i$.

The floored product on each edge is strictly less than
```math
\frac{(Db_i+u_i+1)(Db_k+u_k+1)}{dD^2}.
```
Also use the upper bound on the increase in the product from Section 1. Reject the current region if any floored product has upper bound less than 1 or if the bounds cannot satisfy both $C\ge2dh+\eta_d$ and (1). Otherwise bisect the longest interval. When each interval contains just one integer, retain the integer parts for the hand calculation in the next section. Retention means only that the test has yet to rule them out.

| $d$ | $h$ | $R$ | Multiplicity vectors passing the initial test | Surviving integer parts |
|---:|---:|---:|---:|---|
| 1 | 1 | $0.815$ | 104 | $(1,2,2)$ |
| 1 | 2 | $0.915$ | 256 | None |
| 4 | 1 | $0.334$ | 3 | $(1,3^2),(1,3^4)$ |
| 4 | 2 | $0.667$ | 155 | $(2,3^3),(2,3^5)$ |
| 4 | 3 | $0.829$ | 821 | None |

Constructions already give upper bounds for the three minima. For each it suffices to choose $R$ slightly above the corresponding offset, rule out smaller values and check equality. The two impossible cases require the full range. The surviving integer parts in the table are those after reduction. For instance, when $d=4,h=2$, two copies of $4/3$ merge to one $8/3$, so the table shows only the integer part 2 for that entry. We reverse this merge in the next section.

## 4. Minimum offsets and all equality cases

**Case $d=1$.** Denote the three entries by $t,y,z$, with integer parts $1,2,2$, respectively. The upper bounds on the three floored products are $3,3,5$. All three must be attained to reach $\binom52+1=11$. Thus $S=y+z\ge2\sqrt5$ and $tS\ge6$. The function $S+6/S$ is strictly increasing in this range, so the sum is at least $13/\sqrt5$, with equality only for $y=z=\sqrt5,t=3/\sqrt5$.

**Case $d=4$.** Write $t$ for the first entry and $S$ for the sum of the other $a$ entries, all in class 3. Each pair within class 3 contributes 2. If the first integer part is 1, its contribution against each entry in class 3 is at most 1. If it is 2, each contribution is at most 2. Substituting the values of $a$ in the table shows that attaining the required $\Delta$ always forces equality in all these bounds. Thus $S\ge3a$ and, respectively, $tS\ge4a$ or $tS\ge8a$. The relevant function, $S+4a/S$ or $S+8a/S$, is strictly increasing in this range. Equality forces every entry of class 3 to equal 3 and the first entry to be $4/3$ or $8/3$, respectively.

**Recovering the optimizers before reduction.** Since we have determined the minimum $E$, only integer entries $t_i$ could have been deleted. The reduced vector attains the specified lower bound on $\Delta$ exactly, so every step must also preserve $\Delta$.

- For $d=1$, restoring a deleted integer $k$ changes $\Delta$ by $\sum_i\lfloor k e_i\rfloor-\binom k2\le k-1-\binom k2$. This is strictly negative for $k\ge3$ and also for $k=2$ because every $e_i<1/2$. Hence only 1 can be restored. A reverse split must preserve the sum of the integer parts, and the two new entries must have product less than 1. Splitting $\sqrt5$ or $3/\sqrt5$ therefore produces an entry with integer part zero. Its product with another $\sqrt5$ is less than 1, so the total contribution from a pair whose product was an integer must decrease. An entry 1 cannot be split either.
- For $d=4$, restoring $2k$ changes $\Delta$ by at most $kE/2-k(k-2)/2$, strictly negative for $k\ge3$. For $k=1$ the change is $(1-J)/2$, where $J$ counts the entries with odd integer part. Every equality case has $J\ge3$. Thus only 4 can be restored. The only possible splits of 4 and 3 are into 1 and 3, and into 1 and 2, respectively. Each reduces the total contribution against another 3. Splitting $4/3$ also reduces the contribution against a 3. To preserve the total contribution of 2 against a 3, an entry $8/3$ must split into two copies of $4/3$, and this indeed incurs no loss. After the split $J\ge3$ still holds, so the same checks continue to apply.

This establishes all equality cases listed at the outset.

## Reproducing the calculation in Python

Only the standard library is required. Each of the five output lines lists $d,h,1000R$, the number of multiplicity vectors passing the initial test and the surviving integer parts, in that order.

~~~python
from itertools import product

def vectors(d, h, r):
    # E < r/1000. Scale the bounds in (3) and (4) by 3*s*s.
    s = 1000
    target = 3*s*s*(2*d*h + 3*(d == 4))
    def A(x):
        return 3*s*x*((d-x)*s+2*r)

    for m in range(1, 7 if d == 1 else 13):
        n = [0]*13
        def cap(x, k, v):
            # The selected vertex needs k positive units of size v.
            return (r*s*k*max(m, 2*x)+r*r-1)//(s*s*k*v)

        def extend(x, bound):
            if bound < target:
                return
            if x > m:
                w = tuple(i for i in range(m+1) for _ in range(n[i]))
                if n[m] and (d == 1 or sum(w)%2):
                    yield w
                return
            limit = (bound-target)//(-A(x))
            if d == 1:
                limit = min(limit, cap(x, x*(x-1)//2+1, 1))
            elif x%2 == 0:
                v = 4 if x%4 == 0 else 2
                limit = min(limit, cap(x, x*(x-4)//(2*v)+1, v))
            for n[x] in range(int(x == m), limit+1):
                yield from extend(x+1, bound+n[x]*A(x))

        if d == 1:
            for n[0], n[1], n[2] in product(range(2), range(cap(1,1,1)+1),
                                           range(cap(2,2,1)+1)):
                if m >= 2 or n[2] == 0:
                    yield from extend(3, 3*r*r+n[1]*A(1)+n[2]*A(2))
        else:
            for n[0], n[1], n[2], n[3], n[4], n[5] in product(
                    range(2), range(2), range(cap(2,1,2)+1),
                    range(18), range(cap(4,1,4)+1), range(18)):
                if any(n[m+1:6]) or (n[0] and any(n[1:5])) or n[1]*n[2]:
                    continue
                b = 4*r*r+sum(n[x]*A(x) for x in range(1,6))
                b -= 3*s*s*sum(n[x]*(n[x]-1) for x in (3,5))
                b += 10*s*r*max(0,n[5]-4)
                yield from extend(6, b)

def possible(w, d, h, r, D=256):
    N = len(w)
    I = range(N)
    R = (D*r-1)//1000
    a = [x*(d-x) for x in w]
    end = [1+max(j for j in I if w[j] == x) for x in w]
    pairs = []
    for i,x in enumerate(w):
        for j,y in enumerate(w[:i]):
            b = 4*1000**2*x*y + 4000*r*x + (r*r if x == y else 0)
            pairs.append((i,j,x*y,(b-1)//(4*1000**2*d)))
    if any(k < 1 for i,j,z,k in pairs):
        return False

    def check(l,u):
        for i in range(1,N):
            if w[i] == w[i-1]:
                l[i] = max(l[i],l[i-1])
        free = R-sum(l)
        if free < 0:
            return False
        for i in reversed(I):
            if i+1 == end[i]:
                b = free
            else:
                u[i] = min(u[i],u[i+1])
            b += l[i]
            u[i] = min(u[i],b//(end[i]-i))
            if u[i] < l[i]:
                return False
        t = [D*w[i]+u[i]+1 for i in I]
        gain = a[:]
        val = sum(a)
        for i,j,z,k in pairs:
            v = min(k,(t[i]*t[j]-1)//(d*D*D))
            if v < 1:
                return False
            e = 2*(d*v-z)
            val += e
            gain[i] += e
            gain[j] += e
        if val < 2*d*h+3*(d == 4):
            return False
        if any(gain[i] <= 0 for i in I if d == 1 or w[i]%2 == 0):
            return False
        i = max(I,key=lambda j:u[j]-l[j])
        if l[i] == u[i]:
            return True
        mid = (l[i]+u[i])//2
        left = u[:]
        left[i] = mid
        if check(l[:],left):
            return True
        l[i] = mid+1
        return check(l,u)
    return check([0]*N,[R]*N)

for d,h,r in [(1,1,815),(1,2,915),(4,1,334),(4,2,667),(4,3,829)]:
    V = list(vectors(d,h,r))
    print(d,h,r,len(V),[w for w in V if possible(w,d,h,r)])
~~~

[Back to the unified formula](../../01-minimum-sum/minimum-sum-formula.md) · [How the local results for each main entry enter the global proof](52-families-and-endpoint-optimizers.md) · [All optimizers at plateau right endpoints](classification-at-right-endpoints.md)
