# Upper bounds on the increment and minimum offsets for main entry $\sqrt2$

Take finitely many positive numbers $`t_i=\sqrt2\,y_i`$. Write $b_i=\lfloor t_i\rfloor$, $e_i=t_i-b_i$, $B=\sum b_i$, $E=\sum e_i$ and $p=B\bmod2$. Set

```math
H_2(B)=\left\lfloor\frac{(B-1)^2}4\right\rfloor
=\frac{B^2-2B+p}4,\qquad
\Delta=\sum_{i \lt j}\left\lfloor t_it_j/2\right\rfloor-H_2(B).
```

Thus $H_2(2r+j)=r(r-1)+rj$ for $j=0,1$. Throughout we assume **$E<1$**. The original vector $y$ has coordinate sum $(B+E)/\sqrt2$. The baseline $H_2(B)$ is the sum of the floored pairwise products for a vector of $\lfloor B/2\rfloor$ copies of $\sqrt2$ and a remaining entry $p/\sqrt2$. Appending $t_i=2$ increases both $\Phi(y)$ and the baseline by $B$. We can therefore study the increment $\Delta$ according to the parity of $B$.

**Result.** For even $B$ we have $\Delta\le3$, and for odd $B$ we have $\Delta\le2$. Let $z=\sqrt{10}$ and $w=4/z$. The table gives the minimum $E$ under each condition and all vectors attaining it. Entries are given in the $t_i$ coordinates, up to permutation, and any number of copies of 2 may be appended.

| Parity of $B$ | Requirement | Minimum $E$ | Required entries | $\Delta$ at equality |
|---|---|---|---|---|
| Even | $\Delta\ge1$ | $17z/5-10$ | Three copies of $z$ and one $w$ | 1 |
| Odd | $\Delta\ge1$ | $5z-15$ | Five copies of $z$ | 1 |
| Even | $\Delta\ge2$ or $\Delta\ge3$ | $6z-18$ | Six copies of $z$ | 3 |
| Odd | $\Delta\ge2$ | $22z/5-13$ | Four copies of $z$ and one $w$ | 2 |

Here only the parity is fixed. For prescribed $B$, the four constructions require minimum sums of integer parts $10,15,18,13$, respectively. Make up the difference with copies of 2. Returning to the original coordinates gives $z/\sqrt2=\sqrt5$ and $w/\sqrt2=2/\sqrt5$.

**For even $B$ the conditions $\Delta\ge2$ and $\Delta\ge3$ yield the same minimum offset.** Equality forces $\Delta=3$, so $\Delta=2$ requires $E>6z-18$. The [criterion for the existence of an exact optimizer](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md) uses this distinction. Only Section 2 requires a finite integer computation. The complete code appears at the end.

## 1. Restricting the range of the integer parts

We run two checks. For $k=1$ we seek only the minimum offset under $\Delta\ge1$. We check $E<752/1000$ for even $B$ and $E<812/1000$ for odd values. These rational cutoffs strictly exceed the respective values in the first two rows of the table, as one verifies by squaring. For $k=2$ we must also prove the upper bound on the increment, so we check $\Delta\ge2$ throughout $E<1$.

If $t_it_j<2$, merge the two entries. Since $e_i+e_j<1$, both $B,E$ are preserved and $\Phi(y)$ cannot decrease. Delete an entry with even $b_i$ whenever this does not decrease $\Delta$. Both operations preserve $p$ and never increase $E$. Repeat until neither is possible.

Let $n_h$ count the remaining entries with $b_i=h$ and put $m=\max b_i$. Each pair contributes at least 1, so $n_0\le1$ and $n_0n_1=0$. Three entries with integer part 1 and all pairwise products at least 2 would have sum at least $3\sqrt2>4$, so $n_1\le2$. For each even $b_i=h$, the impossibility of deletion gives

```math
\sum_{j\ne i}\left(\lfloor t_it_j/2\rfloor-hb_j/2\right)>\frac{h(h-2)}4. \tag{1}
```

For each of $h=2,4$, choose an entry in the class with the smallest $e_i=u$. By (1) the extra contributions from the neighbors sum to at least $K$, with $K=1$ for $h=2$ and $K=3$ for $h=4$. Select integer contributions totaling $K$, taking a positive integer $c_j$ from each selected neighbor, with $\sum c_j=K$. Then $(h+u)e_j\ge2c_j-b_ju$. If $a$ of the selected neighbors also belong to class $h$, then

```math
1>E\ge(n_h-a)u+\frac{2K-u\sum_j b_j}{h+u}.
```

Thus $u>0$ and
```math
hn_h+(2K-h)/u<1+\sum_j(b_j+h\,\mathbf1_{b_j=h}).
```

Using $n_hu<1$ gives
```math
2n_2<1+\max(4,m),\qquad 6n_4<1+3\max(8,m).
```
If $m\le3$ and $n_2=2$, the neighbor selected in the derivation of the first inequality can only be the other entry in class 2, so this pair contributes at least 3.

Put $n=n_3$. Expanding the sum of the floored pairwise products gives
```math
4\Delta<\sum_i b_i(4-b_i)+1-p-2\sum_i b_i e_i-\sum_i e_i^2
-2\sum_{i \lt j}\bigl(t_it_j-2\lfloor t_it_j/2\rfloor\bigr).
```

In the last term keep only pairs with both integer parts equal to 3. Put $v=3(e_i+e_j)+e_ie_j$. The expression in parentheses is $1+v-2\lfloor(1+v)/2\rfloor\ge1-v$. Summing these inequalities and using $2\sum_{i<j}e_ie_j<1$ gives

```math
4k\le4\Delta<3n_1+4n_2+3n-n(n-1)+6(n-2)_++2-p-\sum_{h\ge5}h(h-4)n_h. \tag{2}
```

Here $`3n-n(n-1)+6(n-2)_+`$ is at most 13. If $`m\ge9`$, the right-hand side is at most $`21+2m-m(m-4)<4`$, a contradiction. Hence $`m\le8`$ and $`n_2,n_4\le4`$. If $`n\ge11`$, the expression in $`n`$ above is at most $`-23`$, again contradicting (2). Finally, $`\sum_{h\ge5}h(h-4)n_h<33`$, so we may use the following componentwise bounds on $n_0,\ldots,n_8$.

```math
(1,2,4,10,4,6,2,1,1).
```

## 2. Four candidate patterns of integer parts

Sort by increasing $b_i$ and then by increasing $e_i$ within each class. Put $D=256$ and $q_i=\lfloor D e_i\rfloor$. If $E<R/1000$, then $\sum q_i\le\lfloor(DR-1)/1000\rfloor$. Given integer intervals $l_i\le q_i\le u_i$, the contribution of any pair with $x=b_i\ge b_j=y$ is at most

```math
\min\left(
\left\lfloor\frac{(Dx+u_i+1)(Dy+u_j+1)-1}{2D^2}\right\rfloor,
\left\lfloor\frac{xy+x-\mathbf1_{x\ne y}}2\right\rfloor
\right).
```

The first bound uses the open upper endpoints. The second follows from $e_i+e_j<1$. If $x>y$, then $t_it_j-xy=x e_j+(y+e_j)e_i<x$. If $x=y$, the increase is less than $x+1/4$.

Enumerate the multiplicities allowed by (2). For each choice, bisect the longest integer interval for the $q_i$ and narrow the intervals using the within-class ordering and the sum bound. Reject a region if some edge has upper bound below 1, if the necessary condition from the preceding section for two entries of class 2 fails, or if even the edgewise upper bounds cannot meet (1) or the lower bound on the objective. The surviving regions cover every real solution. We use them only to determine which integer parts still require a hand calculation.

| $k$ | Multiplicity vectors passing the initial test | Interval nodes examined | Surviving integer parts |
|---|---:|---:|---|
| 1 | 2,090 | 36,364 | $(3,3,3,3,3)$, $(1,3,3,3)$ |
| 2 | 1,260 | 84,792 | $(3,3,3,3,3,3)$, $(1,3,3,3,3)$ |

## 3. The remaining cases and all conditions for equality

Two entries in class 3 contribute at most 6, and a pair from classes 1 and 3 contributes at most 2. If an edge contributes 6, the fractional parts at its endpoints sum to at least $2\sqrt{12}-6>0.92$. Each disjoint edge therefore still contributes $\lfloor b_i b_j/2\rfloor$. At most one edge contributes 6, since at a common endpoint $i$ each such neighbor would satisfy $e_j\ge3(1-e_i)/(3+e_i)>\tfrac34(1-e_i)$.

Thus when $k=1$ no edge contributes 6. When $k=2$, if six entries of class 3 include such an edge, the six pairs among the other four entries each contribute 4, giving a total of at most $75+1-6=70<74$. If one entry of class 1 and four of class 3 include such an edge, the three pairs among the remaining three vertices each lose 1, giving a total of at most $38+1-3=36<38$. This rules out both cases.

Reading the table at the end of Section 2 from left to right and top to bottom, the four upper bounds on the objective are $50,21,75,38$ and the corresponding values of $H_2(B)$ are $49,20,72,36$. The last two cases give $\Delta\le3$ for even $B$ and $\Delta\le2$ for odd values. Reduction preserves parity and cannot decrease $\Delta$, so both bounds hold for the original vector as well. To have $\Delta\ge k$, every pair within class 3 must contribute 5 and every pair across classes 1 and 3 must contribute 2, with one exception. Among six entries of class 3, one pair may contribute 4.

With five entries of class 3, sum $t_i+t_j\ge2z$ over all pairs to obtain a total of at least $5z$. With six entries, match the six vertices in three pairs avoiding the one edge that may fall short of its bound. Each pair sums to at least $2z$. In either case equality requires all entries to equal $z$.

In the other two cases let $S$ be the sum of the $r=3$ or $4$ entries of class 3. As before, $S\ge rz$. Write $t$ for the entry of class 1. Then $tS\ge4r$. Since $S+4r/S$ is strictly increasing for $S\ge rz$, the sum is at least $rz+w$. Equality requires all entries of class 3 to equal $z$ and $t=w$. These vectors attain the increments listed in the table.

**Reversing the reductions.** If the original vector attains the corresponding minimum $E$, only integer entries could have been deleted. Restoring an entry $2h$ changes $\Delta$ by
```math
\sum_i\lfloor he_i\rfloor-h(h-1)\le h-1-h(h-1).
```
A reverse step cannot increase $\Delta$ but may decrease it. We must check whether $h\ge2$ can decrease $\Delta$ by exactly 1. For $h\ge3$ the change is at most $-4$. For $h=2$ all entries satisfy $e_i<1/2$ in every vector in the table and in every extension by copies of 2, so the change is $-2$. Both losses exceed the allowed amount. Taking $h=1$ preserves $\Delta$.

A reverse split requires $x+y=t$ and $xy<2$ and must preserve the sum of the integer parts. When splitting $z$, integer parts 1 and 2 would give $xy\ge2$, so the only possibility is 0 and 3. The smaller entry is at most $z-3$ and contributes 0 against any other $z$. The larger contributes at most 4 against that $z$. When splitting $w$, the smaller entry is at most $w-1$ and the larger contributes at most 1 against each $z$. An entry 2 can only split into two ones, again reducing the total contribution against each external $z$ by 1. All three splits decrease $\Delta$ by at least 2, whereas the four equality cases allow a decrease in $\Delta$ of at most 1. Thus no first split is possible, and we can only append arbitrary copies of 2.

## A direct consequence for $`M=58\,324`$

If $T(y)\le6\sqrt5+233\sqrt2$, then $\sum t_i\le484+(6z-18)$. Assuming $E<1$, we have $`\Phi(y)\le H_2(483)+3=58\,084`$ if $B\le483$. If $B=484$, then $`H_2(484)=58\,322`$. To have $`\Phi(y)\ge58\,324`$ we must attain the minimum $E$ in the table. The scaled vector therefore consists of six copies of $z$ and 233 copies of 2, giving $`\Phi(y)=58\,325`$. **The assumption $E<1$ is still needed here.** The [criterion for the existence of an exact optimizer](../../01-minimum-sum/when-exact-optimizers-do-not-exist.md) uses a global loss estimate to rule out $E\ge1$.

## Reproducing the calculation in Python

The code uses only the standard library and integer arithmetic. Once one region survives for a given pattern of integer parts, there is no need to check the other regions for that pattern.

~~~python
from itertools import product
D=256
def possible(b,target):
    n=len(b)
    def branch(l,u):
        global nodes
        nodes+=1
        for i in range(1,n):
            if b[i]==b[i-1]: l[i]=max(l[i],l[i-1])
        spare=(D*(1000 if k==2 else (812 if sum(b)%2 else 752))-1)//1000-sum(l)
        if spare<0: return False
        for i in reversed(range(n)):
            r=i+1
            while r<n and b[r]==b[i]: r+=1
            u[i]=min(u[i],(spare+sum(l[i:r]))//(r-i))
            if i+1<r: u[i]=min(u[i],u[i+1])
            if u[i]<l[i]: return False
        score=0
        gain=[0]*n
        for i,x in enumerate(b):
            for j in range(i):
                y=b[j]
                z=min(((D*x+u[i]+1)*(D*y+u[j]+1)-1)//(2*D*D),
                      (x*y+x-(x!=y))//2)
                if z<1 or (x==y==2 and b[-1]<=3 and z<3): return False
                score+=z
                gain[i]+=z-x*y//2
                gain[j]+=z-x*y//2
        if score<target: return False
        if any(x%2==0 and 4*gain[i]<=x*(x-2) for i,x in enumerate(b)): return False
        i=max(range(n),key=lambda i:u[i]-l[i])
        if l[i]==u[i]: return True
        h=(l[i]+u[i])//2
        return (branch(l[:],u[:i]+[h]+u[i+1:]) or
                branch(l[:i]+[h+1]+l[i+1:],u[:]))
    return branch([0]*n,[D-1]*n)
def candidates():
    for ns in product(*(range(h+1) for h in (1,2,4,10,4,6,2,1,1))):
        a,c,d,r,f,g,h,j,v=ns
        if a*c: continue
        p=(c+r+g+j)%2
        if 3*c+4*d+3*r-r*(r-1)+6*max(0,r-2)+2-p-5*g-12*h-21*j-32*v<=4*k: continue
        b=[i for i,q in enumerate(ns) for _ in range(q)]
        if 2*d<1+max(4,b[-1]): yield b
for k in (1,2):
    nodes=0
    bs=list(candidates())
    print(k,len(bs),[b for b in bs if possible(b,(sum(b)-1)**2//4+k)],nodes)
~~~

[Back to the unified formula](../../01-minimum-sum/minimum-sum-formula.md) · [How the local results for each main entry enter the global proof](52-families-and-endpoint-optimizers.md) · [All optimizers at plateau right endpoints](classification-at-right-endpoints.md)
