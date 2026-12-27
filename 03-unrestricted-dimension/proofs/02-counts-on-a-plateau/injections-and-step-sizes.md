# How the number of exact optimizers varies with the step size on a plateau

For a positive integer $M$, write $g(M)=\min_{\Phi(x)\ge M}T(x)$. Let $N(M)$ count exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$, up to permutation and insertion of zeros. Compare $M$ and $M-s$, where $s$ is a positive integer, $M-s\ge1$, and the two targets lie on the same plateau, so $g(M-s)=g(M)$. For $s=1$, the minimum of $N(M-s)-N(M)$ is $-908$. The difference is nonnegative for $s=2,3$ and strictly positive for $s\ge4$. See the [table of changes within a plateau](../../02-counts-and-inverse-questions/largest-one-step-drop.md) for the complete criteria and consequences for longer steps.

**Two measures of distance.** For $g(M)=p/\sqrt d$, write $p=da+j$ with $0\le j<d$. The reference value is $H_d(p)=d\binom a2+aj$. Denote the right endpoint of the plateau by $S_{\max}$. Put
```math
h=H_d(p)-M,\qquad \ell=S_{\max}-M=h+S_{\max}-H_d(p).
```
Here $\ell$ measures the distance from $M$ to the right endpoint, whereas $h$ may be negative. For instance, the plateau with $g(M)=24\sqrt5$ has right endpoint 1,381 and reference value 1,380. As $M$ decreases from 1,380 to 1,379, $h$ goes from 0 to 1 and $\ell$ from 1 to 2. Below and in related tables, a step is usually labeled by its starting index $h$. Coefficients of differences are often indexed by the endpoint $n=h+1$.

**Scope of the proofs.** For $d=3,5,6,7$, first apply the [counting formula on a plateau](../../02-counts-and-inverse-questions/recurring-counts.md) to reduce the problem to comparisons in columns of fixed residue. The proofs for individual columns are given for [d = 3](root-3-two-drops.md), [d = 5](root-5-only-drop.md), [d = 6](root-6-only-tie.md) and [d = 7](root-7-strict-increase.md).

Here we treat $d=1,2$. In these cases $S_{\max}=H_d(p)$, so $h=\ell$. Write
```math
N_k(h)=N\left(\binom k2-h\right),\qquad
A_p(h)=N\left(H_2(p)-h\right),\qquad H_2(p)=\lfloor(p-1)^2/4\rfloor .
```
The first expression applies to plateaus with integer minimum sum $k$, the second to those with minimum sum $p/\sqrt2$. Both counts follow from the [formula for the number of exact optimizers](../../02-counts-and-inverse-questions/from-the-minimum-sum-to-the-count.md). Before comparing them, check with the [minimum sum formula](../../01-minimum-sum/minimum-sum-formula.md) that the two targets belong to the same plateau.

## Results and boundary cases

**Three results proved directly here.** The first two hold on all plateaus of the indicated types. For the third we give a separate combinatorial argument that also yields an explicit lower bound for the increment in the specified range.

1. $A_p(h+2)>A_p(h)$. More strongly, for any number of distinct positive integers $t_i$, successive forward differences with steps $t_i(t_i+1)$ always give a positive integer. Thus if a step decreases the count and the next step stays on the same plateau, the subsequent increase strictly exceeds the decrease.
2. $N_k(h+4)>N_k(h)$. As $h$ increases one step at a time, the number of integral solutions **decreases exactly three times**, always by one. Including the other solutions gives, at these three positions respectively, equality, an increase of one, and an increase of three.
3. Fix any $\gamma<6/11$. For sufficiently large integers $k$, throughout $1\le h\le 2k/3+k^\gamma$ we have $N_k(h)\ge N_k(h-1)$, with equality only for
   $`\displaystyle h\in\mathcal P=\{1,2,4,5,7,8,11,14,17\}`$
   Equality holds at each of these indices. The proof gives a direct injection between partitions, accommodating even all the nonintegral solutions at the preceding level among the new triangular partitions at the next level.

**Complete classification of adjacent terms.** The following two papers prove the results over the full range. For $d=1$ the index is the endpoint $h$, and for $d=2$ it is the starting point $h$.

- On a [plateau with integer minimum sum](monotonicity-on-integer-plateaus.md), we have $N_k(h)\ge N_k(h-1)$. Equality holds precisely when $h\in\mathcal P$ and $h<\lfloor k/2\rfloor$, or when $(k,h)=(12,7)$. The latter case is $g(60)=g(59)=12$ with $N(60)=N(59)=9$.
- On a [plateau with minimum sum p/√2](root-2-last-drop.md), consider the step from $A_p(h)$ to $A_p(h+1)$. For odd $p$ there is equality only at $h=1,4$ and strict increase elsewhere. For even $p$ the count strictly decreases at $h=0,2,4,\ldots,118,122$ and strictly increases elsewhere. In particular, it rises at $h=120$ and falls again at $h=122$. For $h\ge123$ each step increases the count by at least 333 in the even column and 13,522 in the odd column.

## 1. Positive differences of every order for minimum sum $p/\sqrt2$

Put $\varepsilon=p\bmod 2$. First count only solutions with integer numerators and denominator $\sqrt2$, writing $B_\varepsilon(h)$ for their number. After removing all numerators 2, the remaining numerators are determined by the following data.

- Let $o\ge0$ be the number of odd numerators, with $o\equiv\varepsilon\pmod2$. Their baseline deficit is $H_2(o)$.
- Write each of the $o$ odd numerators as $2b+1$. Each contributes an additional $b^2$, with $b\ge0$.
- Even numerators $2(t+1)$ each contribute $t(t+1)$, with $t\ge1$ and unrestricted multiplicity.

These contributions sum to $h$. By the lemma on the remaining sum, we can always add numerators 2 to attain the prescribed numerator sum.

Write $\Delta_d f(h)=f(h+d)-f(h)$. For distinct $t_1,\ldots,t_r$, put $d_i=t_i(t_i+1)$ and $s=h+\sum_i d_i$. Then
```math
\Delta_{d_1}\cdots\Delta_{d_r} B_\varepsilon(h)
=\#\{\text{partitions of deficit }s\text{ avoiding every specified even numerator }2(t_i+1)\}.
```
Indeed, multiplying by $\prod_i(1-x^{d_i})$ cancels precisely the corresponding geometric series.

The right side is at least 1. Choose the largest $o$ of the same parity as $p$ satisfying $H_2(o)\le s$. Since $H_2(o+2)-H_2(o)=o$, the remainder $s-H_2(o)$ is less than $o$. Use that many 3s and fill the remaining slots with 1s, avoiding all forbidden numerators.

**A lower bound independent of the order of differencing.** For $s\ge1000$, choose any subset of $`\{3,\ldots,\lfloor s^{1/3}\rfloor\}`$ and insert one numerator $2b+1$ for each selected $b$. The sum of the squares of the selected indices is at most $s/2$. Choose the largest admissible $o$ for the remaining deficit. Then $o>\sqrt{2s}-1$. The selected indices occupy at most $o/2$ slots. Represent the remainder $u<o$ by $\lfloor u/4\rfloor$ copies of 5 and $u\bmod4$ copies of 3, again using at most $o/2$ slots. Fill the remaining slots with 1s. The numerators at least 7 recover the selected subset, so
```math
\Delta_{d_1}\cdots\Delta_{d_r} B_\varepsilon(h)
\ge 2^{\lfloor s^{1/3}\rfloor-2}.
```

**The two solutions outside the lattice do not affect positivity.** The counting formula adds 2 only when $p\ge20,\ 4\mid p$ and the target is $H_2(p-1)+3$. Then $p-1$ is odd and at least 19. Four copies of $\sqrt5$, one $2/\sqrt5$ and $(p-14)/2$ copies of $\sqrt2$ give a vector with sum strictly less than $p/\sqrt2$ and objective $H_2(p-1)+2$. Hence the two extra solutions, if present, occur only at the largest $h$ on the plateau, and $h=p/2-4$ is even. In the differences above, this extra term can occur only at the far endpoint, with coefficient $+1$.

In particular, the minimum of $A_p(h+2)-A_p(h)$ is 1. If $h+2\ge6$, besides a solution with only odd numerators we can insert one 6 and complete the solution with odd numerators. Thus the difference is at least 2. Checking $h=0,1,2,3$ shows that for even $p$ the difference equals 1 precisely at $h=1$, and for odd $p$ precisely at $h=0,1$.

## 2. Exactly three decreases in the integral branch

Let $I_k(h)$ count the integral solutions for minimum sum $k$ and put $T_j=\binom j2$. Let $P(h)$ count unordered partitions into triangular numbers $T_j\ (j\ge2)$, and let $Q_\triangle(h)$ use only $j\ge3$. Thus $P(h)-P(h-1)=Q_\triangle(h)$. Let $S(u)$ count unordered partitions into parts $j(j-2)\ (j\ge3)$. Count the empty partition once and set counts at negative indices to zero.

Put $L=2h-k$ and $B(L)=\sum_{0\le u<L}S(u)$. By the correction formula for triangular partitions, $I_k(h)=P(h)-B(L)$. With $k$ fixed, as $h$ increases from $h-1$ to $h$, the parameter $L$ increases from $L-2$ to $L$. Hence
```math
I_k(h)-I_k(h-1)=Q_\triangle(h)-S(L-2)-S(L-1). \tag{1}
```

Indeed, $h$ copies of 2 have sum $2h$ and deficit $h$. Replacing $T_j$ copies of 2 by one $j\ge3$ preserves the deficit and reduces the sum by $j(j-2)$. If the reduction is less than $L$, the sum still exceeds $k$. Since $L<h$ and $T_j\le j(j-2)$, these partitions can always be completed to the required deficit with 2s. Thus we must subtract $B(L)$ from $P(h)$. Taking the difference between levels eliminates precisely the partitions containing $T_2=1$ in the positive term, while the negative term need only subtract the two additional levels.

If $2h\le k$, (1) equals $Q_\triangle(h)$. Every $T_j,\ j\ge3$ is a sum of 3s and 10s, since the only residues modulo 3 are 0 and 1, and a term of residue 1 is at least 10. Thus the positive integers $h$ for which $Q_\triangle(h)=0$ are precisely the nine elements of $\mathcal P$.

**For $h\ge550$, inject both subtracted classes directly into the positive term.** On a plateau with minimum sum $k$, the basic $\sqrt2$ construction with sum strictly below $k$ gives $h<(\sqrt2-1/2)k<0.915k$. Hence $h-u>50$ for both $u=L-2,L-1$. Transform a partition counted by $S(u)$ as follows.

| Original part | Replacement |
|---|---|
| $3$ | Set aside temporarily |
| $8$ | Replace by $T_4=6$ |
| $j(j-2)$, $j\ge5$ | Replace by $T_{j+1}\le j(j-2)$ |

The new parts are distinguishable and use neither 3 nor 10. For $u=L-2$ choose 0 to 2 copies of 10, and for $u=L-1$ choose 3 to 5. In each case a unique choice lets us fill the remainder with 3s. To invert, recover the original $u$ from the number of 10s, decode the other parts apart from 3s, and finally use $u$ to recover the original number of 3s. This proves injectivity. All partitions containing at least six 10s remain unused, so
```math
I_k(h)-I_k(h-1)\ge Q_\triangle(h-60)>0\qquad (h\ge550).
\tag{2}
```

**Smaller indices.** Only $2h>k,\ h<550$ remains to be checked. The six basic constructions with sum strictly less than $k$ give
```math
h\le\binom k2-1-\max_{d\in\{1,2,3,5,6,7\}}
H_d(\lfloor\sqrt{dk^2-1}\rfloor).
```

The first program in Section 5 lists 15 pairs with nonpositive increments in this enlarged range. Exclude $(9,5),(12,8),(19,14)$ because the respective targets 31, 58 and 157 admit feasible vectors of sums $4\sqrt5,41/\sqrt{12},169/\sqrt{80}$, each strictly less than the corresponding $k$. The minimum sum formula confirms the remaining positions. Specifically, for $k=12,19,21,24,31,38,45$ the largest values of $h$ are respectively $7,13,11,14,21,26,28$.

| Change in the number of integral solutions | $(k,h)$, from $h-1$ to $h$ |
|---|---|
| Decrease by one | $(12,7),(21,11),(24,14)$ |
| Equality, restricted to $2h>k$ | $(19,10),(19,11),(19,13),(24,13),(31,17),(31,20),(38,20),(38,23),(45,23)$ |

All other steps with $2h>k$ give a strict increase. In particular, **the integral branch always increases strictly from step 24 onward**.

## 3. Restoring the half-integral branch

For $k\ge12$ let $J(L)$ count half-integral solutions with at least one nonintegral coordinate. Combining these additional solutions with the terms subtracted in Section 2 gives
```math
N_k(h)=I_k(h)+J(L)=P(h)+Q(L),\qquad
Q(L)=J(L)-B(L),\quad L=2h-k.
```
Here $Q(L)$ is the net correction to the unrestricted triangular partition count. This correction and $Q_\triangle(h)$ from Section 2 govern the two increments
```math
N_k(h)-N_k(h-1)=Q_\triangle(h)+Q(L)-Q(L-2).
```
[Comparing correction terms two levels apart](two-step-differences.md) corresponds to fixing $k$ and decreasing the target from $M$ to $M-1$. [Comparing adjacent correction terms](the-only-repeated-correction.md) crosses between the even and odd columns and is mainly useful for the inverse counting problem. Thus $Q(L+1)<Q(L)$ does not imply $N(M-1)<N(M)$ on the same plateau.

Specifically, $J(L)$ counts the following multisets. The nonintegral entries are $n+1/2$ with $n\ge0$. There are $2v\ge2$ of them, with $r,s$ entries for even and odd $n$, respectively. There are $u$ odd integers $2a+1$ with $a\ge0$. The remaining listed even integers are $2b,\ b\ge2$. The unlisted 2s are added at the end. We require
```math
L=v(v-2)+rs+(2v-1)u+\sum n(n-1)+4\sum a^2+4\sum b(b-1).
\tag{3}
```

We have $J(L)$ equal to zero for $L<-1$. For $L=-1,0,1,\ldots,10$ its successive values are
```math
2,5,4,6,12,10,14,19,21,31,34,37 .
```
We can now see how the three decreases in the integral branch are offset.

| Minimum sum $k$ | Targets in descending order | Final $h$ | Change in $L$ | Integral $I_k$ | With a nonintegral entry $J$ | Total $N_k$ |
|---:|---:|---:|---:|---:|---:|---:|
| 12 | 60 → 59 | 7 | 0 → 2 | 4 → 3 | 5 → 6 | 9 → 9 |
| 21 | 200 → 199 | 11 | −1 → 1 | 7 → 6 | 2 → 4 | 9 → 10 |
| 24 | 263 → 262 | 14 | 2 → 4 | 10 → 9 | 6 → 10 | 16 → 19 |

The [proof for the full half-integral branch](monotonicity-on-integer-plateaus.md) gives $J(L+2)>J(L)$ for $L\ge-3$. Combining this with the integral result of Section 2 yields the complete classification. For a larger step we also have the following direct argument.

Adding one $b=2$ in (3) increases $L$ by 8, so $J(L+8)\ge J(L)$. If $L+8\ge-1$, two further partitions omit this part. Take $v=1$ and let the two values of $n$ for the nonintegral entries both be 0 or both be 1. Use $L+9$ copies of the odd integer 1 for the rest. Hence the increment is then at least 2.

The second program in Section 5 gives $J(L)>J(L-2)$ for $-1\le L\le1024$. Together with the complete table in the preceding section, this yields the finite-range rule for adjacent terms stated above. For $k<12$, the largest values of $h$ on the plateaus with $k=2,\ldots,11$ are respectively
```math
0,0,1,0,2,2,2,4,2,3.
```
Only $k=9,h=4$ requires two additional nonintegral solutions, as can be checked directly from the partitions of $2k$. Also $L<(2\sqrt2-2)k-2$, so $L\le1024$ when $k\le1239$. For $k=1240$ the same conclusion follows using the evenness of $L$.

Finally compare any two levels four steps apart. If the endpoint satisfies $h+4\le23$, the table of adjacent terms contains no run of four equalities. If the endpoint is at least 24, the integral count never decreases over the four steps and increases at least once, while the half-integral count does not decrease overall. This proves $N_k(h+4)>N_k(h)$ over the full range.

## 4. A combinatorial extension of monotonicity beyond $2k/3$

We give a combinatorial proof for all sufficiently large $k$. The implied constants in $O$ may depend on the fixed exponents chosen below. Put $U=2h-k-2$ and combine (1) and (3). If we can inject all partitions counted by $J(U)$ into those counted by $Q_\triangle(h)$ containing 6 to 11 copies of 10, their images will be disjoint from those of the two earlier subtracted classes. All partitions containing at least 12 copies of 10 will still be unused. We will therefore obtain
```math
N_k(h)-N_k(h-1)\ge Q_\triangle(h-120) \tag{4}
```
for large $h$ with $h\le 2k/3+k^\gamma$. We need only treat $U\ge-1$. If $U$ is bounded above by a fixed constant, $J(U)$ is bounded as well. Encode the partition number by the multiplicity of 6 and complete the sum with 6 to 8 copies of 10 and some 3s. We now consider large $U$.

### Encoding half-integral solutions as triangular partitions

Multiply the right side of (3) by 2 and denote the fixed term by $P=2v(v-2)+2rs\ge-2$. Write $w$ for the weight of any other part. Assign a triangular number index to each part as follows.

| Original part | Weight $w$ | Triangular number index $j$ | Difference $w-T_j$ |
|---|---:|---:|---:|
| $n\ge2$ | $2n(n-1)$ | $2n-1$ | $n-1$ |
| $a\ge1$ | $8a^2+4v-2$ | $4a$ | $2a+4v-2$ |
| $b\ge2$ | $8b(b-1)$ | $4b-2$ | $2b-3$ |

Each part satisfies $w-T_j\ge\sqrt w/4$, and the index sets are disjoint. The parts with $n=0,1$ have zero weight and their multiplicities can be recovered from $r,s$. The part with $a=0$ has weight $4v-2$. Record its multiplicity separately. Also record the multiplicities for $j=3,5$ separately, since we will use 3 and 10 to complete the sum.

Choose $0<\beta<1/11$ and set
```math
R=\lfloor U^\beta\rfloor,\quad b_0=\lceil\log_2(4U+10)\rceil,\qquad D=(R+5)b_0 .
```
From the remaining parts in the table, remove the $R$ heaviest, counting repetitions, taking all if there are fewer, and breaking ties by index. Store their $R$ indices separately, padding with zeros. Also store $v,r$ and the three multiplicities just set aside. Fixed-length binary encoding uses only $D$ bits in all, since every index and multiplicity is less than $4U+10$. Call the remaining parts the retained parts.

### Storing the additional information

**If $v\ge16D^2$**, take the $D$ indices $j=4,8,\ldots,4D$. For an index with $m$ retained parts, change the output multiplicity to $2m+\epsilon$, where $`\epsilon\in\{0,1\}`$ records the corresponding bit. Output other retained parts as in the table. Since $T_{4a}\le8D^2\le v/2$ and this row has $w\ge4v$, even outputting each retained part twice saves at least $\sqrt w/4$ in weight. Storing the bits costs at most $Dv/2$, less than $P/2$. To decode, read the parities of these multiplicities and then divide by 2 with integer truncation.

**If $v<16D^2$**, also store all odd indices of retained parts, at most $2v$ of them, in $32D^2$ index slots, in the prescribed order and padded with zeros. Together with the previous $D$ bits, this record has length at most $D+32D^2b_0$ bits. Output retained even indices directly. Instead of outputting the odd indices directly, use multiplicities 0 or 1 at $j=7,9,11,\ldots$ to record the bit string. The triangular numbers used sum to at most
```math
O((D^2b_0)^3)=O(U^{6\beta}\log^9 U)=o(\sqrt{UR}),
```
The last equality uses precisely $6\beta<(1+\beta)/2$.

Reserve 6 to 8 copies of 10 in the first case and 9 to 11 in the second to complete the sum. Decoding starts by distinguishing the cases by the number of 10s. The record length is known from $U$. After recovering the indices, use $v,r$ to obtain $s$ and restore the parts with $n=0,1$. Thus the entire encoding is injective.

### Why the encoded triangular numbers sum to at most $h$

For now omit the final 3s and 10s. If the retained parts weigh less than $U$ in total, the fixed term $P$ plus the weights of all separately recorded parts exceeds $U$. Even accounting for the triangular numbers used in the encoding, the saving relative to $2U$ is at least $U/2-o(\sqrt{UR})$.

If the retained parts weigh at least $U$ in total, removing the $R$ heaviest parts ensures that every retained part satisfies $w\le(2U+2)/(R+1)$. The saving in their combined weight is therefore at least
```math
\frac14\sum_{\text{retained}}\sqrt w
\ge\frac U4\sqrt{\frac{R+1}{2U+2}}.
```
For the second encoding, first subtract the full weight of the parts converted to binary, then add the sum of the triangular numbers used for the encoding. The fixed term is at least $-2$. In either case there is a constant $c_0>0$ such that the output triangular numbers sum to at most $2U-c_0\sqrt{UR}$.

Given $\gamma<6/11$, choose $0<\beta<1/11$ such that $\gamma<(1+\beta)/2$. For $h\le2k/3$ we have $h-2U=2k-3h+4\ge4$. For $2k/3<h\le2k/3+k^\gamma$ we have $U\sim k/3$ and $h-2U\ge4-3k^\gamma$. In either case the remainder after encoding is at least 110 for sufficiently large $U$. Of the three reserved choices for the number of 10s, choose the unique one giving the required residue modulo 3, then complete with 3s. This proves (4).

In fact the same injection shows that throughout this range at least this many new integral solutions remain even if all half-integral solutions of the preceding level disappear. For sufficiently large $k$, every fixed small step lies in the purely integral range $2h<k-1$. Together with the zeros of $Q_\triangle(h)$, this gives the third result.

## 5. Reproducing the finite checks

Both programs run independently using only the Python standard library. The first uses only integer partitions. Its variable `Q` denotes $Q_\triangle$ from Section 2. It outputs the 15 pairs in the enlarged range and their increments.

~~~python
from math import isqrt
def H(d,p):
    n,r=divmod(p,d)
    return d*n*(n-1)//2+n*r

def parts(N,weights):
    a=[1]+[0]*N
    for x in weights:
        if x>N: break
        for u in range(x,N+1):
            a[u]+=a[u-x]
    return a

N=550
Q=parts(N,(j*(j-1)//2 for j in range(3,N)))
S=parts(N,(j*(j-2) for j in range(3,N)))
def s(n):
    return S[n] if n>=0 else 0

bad=[]
for k in range(2,2*N):
    end=k*(k-1)//2
    limit=end-1-max(H(d,isqrt(k*k*d-1)) for d in (1,2,3,5,6,7))
    for h in range(k//2+1,min(N-1,limit)+1):
        L=2*h-k
        z=Q[h]-s(L-2)-s(L-1)
        if z<=0:bad.append((k,h,z))
print(bad)
~~~

The second program stores coefficient $i$ of the generating function starting at bit $192i$ of a large integer. For each fixed $v,r$ or fixed number $o$ of odd numerators there are at most four independent classes of positive-weight parts. In each class weight number $j$ is at least $j^2$. Truncating at $m=1025$ and taking $t=(4/m)^{2/3}$, the sum of all coefficients is bounded by
```math
\exp(tm)\prod_{j\ge1}(1-e^{-tj^2})^{-4}
\le\exp(tm+12/\sqrt t)=\exp(4(16m)^{1/3}).
```
Indeed $\sum_{j\ge1} e^{-utj^2}\le\sqrt\pi/(2\sqrt{ut})$ and $\sum_{u\ge1}u^{-3/2}<3$. Multiplying by fewer than 2,000 choices of counts still gives less than $2^{192}$. Thus no carry crosses a bit-block boundary. At each step only the necessary low-degree coefficients need be retained.

~~~python
from math import isqrt
N=1024
B=192
mask=(1<<((N+2)*B))-1
def coef(a,i):
    return a>>(i*B) & ((1<<B)-1)
def repeat(a,w):
    while w<=N+1:
        a=(a+(a<<(B*w))) & mask
        w*=2
    return a
def slots(n,cost):
    A=[1]*(n+1)
    t=1
    while cost(t)<=N+1:
        for i in range(1,n+1):
            A[i]=(A[i]+(A[i-1]<<(B*cost(t)))) & mask
        t+=1
    return A

V=1+isqrt(N+1)
e=slots(2*V,lambda t:2*t*(2*t-1))
o=slots(2*V,lambda t:2*t*(2*t+1))
W=1
for b in range(2,V+1):
    W=repeat(W,4*b*(b-1))
J=0
for v in range(1,V+1):
    A=0
    for r in range(2*v+1):
        s=2*v-r
        w=(v-1)**2+r*s
        if w>N+1: continue
        # Keep only the required low-degree coefficients
        cut=mask>>(w*B)
        A+=(((e[r]&cut)*(o[s]&cut))&cut)<<(w*B)
    for a in range(V):
        A=repeat(A,4*a*a+2*v-1)
    J+=A
J=(J*W)&mask
print([coef(J,i) for i in range(12)])
print([i-1 for i in range(N) if coef(J,i+2)<=coef(J,i)])
print(coef(J,N+1))
X=slots(2*V,lambda t:t*t)
Y=1
for t in range(1,V+1):
    Y=repeat(Y,t*(t+1))
for j in (0,1):
    A=sum(X[r]<<(((r-1)**2//4)*B) for r in range(j,len(X),2))
    A=(A*Y)&mask
    print([i for i in range(N) if coef(A,i+1)<coef(A,i)])
    print([i for i in range(N) if coef(A,i+1)==coef(A,i)])
    print(coef(A,N))

~~~

The output list of nonpositive differences two steps apart for $J$ is empty, and $`J(1024)=18\,414\,592\,354\,681`$. The positions of decreases and equalities for even and odd numerator sums are listed at the start. At deficit 1024 the lattice counts are $`403\,442\,596\,876\,218`$ and $`401\,899\,241\,866\,029`$ respectively. The finite computation here goes only this far. The infinite range requires the further proofs cited at the start.
