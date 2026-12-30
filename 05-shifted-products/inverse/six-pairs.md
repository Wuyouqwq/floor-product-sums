# Six pairs give the maximum to within three points

Let $0\le c\lt1$, $s_i=\sqrt{i-c}$ and $C(n)=n(n-1)/2$.
Write $F_c(t)$ for the maximum of $\sum_{i\lt j}\lfloor x_ix_j+c\rfloor$
on finite nonnegative lists of sum at most $t$. Its inverse $S_c(M)$ is
the least sum reaching at least $M$. Use $S_c(0)=0$.

Try a single integer $d\ge1$ and only two values
```math
\boxed{s_d,\quad (1-c)/s_d.}
```
Call the resulting maximum $P_c(t)$ and its inverse $U_c(M)$. The counts
are arbitrary. At $d=1$ both values coincide, so use $n$ copies of $s_1$.
For $d\ge2$ with counts $n,m$ the three pair scores are $d,1,0$, giving
```math
p=dn+m,\qquad D=dC(n)+nm,\qquad
t_{n,m}=\frac{p-c(n+m)}{s_d}.
```

**Theorem.** In both directions it suffices to use
$`\mathcal D=\{1,2,3,5,6,7\}`$. For every real shift in the stated range,
every $t\ge0$ and every nonnegative integer $M$,
```math
0\le F_c(t)-P_c(t)\le 3,\qquad
U_c(\max(0,M-3))\le S_c(M)\le U_c(M).
\tag{1}
```
Consequently **two inverse comparisons** recover the exact forward answer.
With $b=P_c(t)$ put
```math
j=2[S_c(b+2)\le t],\qquad
\boxed{F_c(t)=b+j+[S_c(b+j+1)\le t].}
```
Here brackets denote truth values. This avoids a search in an interval
whose length depends on $t$. The error three in (1) is sharp even if the
two values can be chosen freely. See [the first example at 1899](../forward/few-values.md).

## 1. One index in the inverse problem

At $M\ge1$ take the minimum of six costs. Row 1 gives $K s_1$ where
$K$ is the least integer with $C(K)\ge M$. In each other row put
```math
q=\left\lceil\frac{d+\sqrt{8dM}}2\right\rceil,\qquad
v=\left\lfloor\frac{d+\sqrt{(2q-d)^2-8dM}}2\right\rfloor,\qquad
m=v-((v-q)\bmod d),\qquad n=(q-m)/d .
```
Use $t_{n,m}$. In particular $q$ can be computed as
$1+\lfloor(d+\lfloor\sqrt{8dM-1}\rfloor)/2\rfloor$.

Indeed, for $p=da+r$, $0\le r\lt d$, the greatest pair score at $p$ is
```math
H_d(p)=dC(a)+ar=\left\lfloor(2p-d)^2/(8d)\right\rfloor .
```
The error before rounding is $(2r-d)^2/(8d)\lt1$. At fixed $p$ the
score $n(p-d(n+1)/2)$ is nondecreasing up to $\lfloor p/d\rfloor$,
and the sum is nondecreasing in $n$. Thus $q$ is the first feasible
index. The displayed $m$ is the greatest feasible remainder there,
by $2dD=p(p-d)-m(m-d)$. Its cost is at most $q s_d/d$.
By Section 3 a higher index beating the constant list would have
cost strictly greater than $q s_d/d$.

## 2. Two indices in the forward problem

Use $C(\lfloor t/s_1\rfloor)$ in row 1. For the other rows put
$p=\lfloor dt/s_d\rfloor$ and take $H_d(p)$, which is always affordable.
For $c\gt0$ also try
```math
n=\min\left(\left\lfloor\frac{p+1}d\right\rfloor,
 \left\lfloor\frac{t s_d-(1-c)(p+1)}{c(d-1)}\right\rfloor\right),
\qquad m=p+1-dn.
```
If $n\ge0$ take the larger of the two scores. This is the largest
affordable $n$ at the next index. All earlier indices give at most
$H_d(p)$. By Section 3 any later index loses to row 1.

## 3. Moving by a whole index is too expensive

Suppose $D\ge1$ and write $K(D)$ for the least integer with $C(K(D))\ge D$.
We claim for $`d\in\{2,3,5,6,7\}`$ that
```math
t_{n,m}\lt K(D)s_1\quad\Longrightarrow\quad
\frac{dt_{n,m}}{s_d}=p-\frac{c(d-1)m}{d-c}\gt p-1. \tag{2}
```
Set $v=s_d/s_1$, $T=t_{n,m}/s_1=nv+m/v$.
A displacement of at least one implies $m\ge2$ and
$v^2\ge dm/(m-1)$. The minimum $T_*$ under this constraint is
```math
T_*=\begin{cases}
2\sqrt{nm},&m\gt dn,\\
(dn+m-1)\sqrt{m/(d(m-1))},&m\le dn .
\end{cases}
```
We prove $T_*\ge K(D)$. Since $K(D)\lt\sqrt{2D}+3/2$,
$T_*^2-2D\ge3T_*$ suffices. In the first case the left side
is at least $nm$, sufficient for $nm\ge36$. In the second case
```math
T_*^2-2D=\frac{dn^2}{m-1}+dn+\frac{m(m-1)}d\ge n(d+2\sqrt m),
\qquad T_*\le2n\sqrt{dm/(m-1)} .
```
For $m\ge26$ use $6\sqrt{9d/8}-d\le81/8\lt2\sqrt{26}$.
For $m\le25$ and $n\ge105$ the first term alone suffices.
The short check below covers the remaining rectangle.

## 4. Why the other integers disappear

If $m\ge dn$ and $d\ge4$, then $T\ge2\sqrt{nm}$. At this lower
bound the difference of its square and $2D$ is at least $nm+dn$.
For $dn\ge7$ this is at least $6\sqrt{nm}-9/4$, by completing
a square. Hence $T\ge\sqrt{2D}+3/2$. For $dn\le6$ we have
$n=1,m\ge4$. Directly $K(m)\le2\sqrt m$ for $m=4,5,6$ and
$2\sqrt m\ge\sqrt{2m}+3/2$ for $m\ge7$.

Otherwise $m\le dn$ and $T\ge T_0=n\sqrt d+m/\sqrt d$.
For $d\ge9$ use
```math
(T_0-3/2)^2-2D=n(d-3\sqrt d)+(m/\sqrt d-3/2)^2\ge0 .
```
For $d=4$, $H_4(2a)\le H_4(2a+1)=C(a)$ so row 1 suffices
at $T_0=p/2$. For $d=8$ the short check below handles $n\le3$.
If $n\ge4$ and $m\ge2n+1$ the same square inequality as for $d\ge9$
holds, since $(2n+1)/\sqrt8-3/2\ge\sqrt{(3\sqrt8-8)n}$,
first at 4 and then by comparison of derivatives.

Finally let $d=8$, $m\le2n$. Write $z=(8-c)/(2-c)\ge4$. Then
```math
t_{n,m}/s_2=(n-m/6)\sqrt z+7m/(6\sqrt z)
```
is nondecreasing in $z$ since $24n\ge11m$.
At $c=0$, $(T_0-\sqrt2)^2-2D=(m/\sqrt8-\sqrt2)^2$.
Thus $t_{n,m}/s_2\ge\sqrt D+1\ge\lceil1+2\sqrt D\rceil/2$,
and row 2 reaches $D$ at this sum.

The two small checks use only integers.

~~~python
from math import isqrt
def K(d,n,m):
 return (3 + isqrt(8*(d*n*(n-1)//2+n*m)-7))//2
for d in (2,3,5,6,7):
 for m in range(2,36):
  for n in range(1,106):
   L=K(d,n,m)
   if m>d*n: assert 4*n*m>=L*L
   else: assert (d*n+m-1)**2*m>=d*(m-1)*L*L
for n in range(1,4):
 for m in range(int(n==1),8*n+1):
  assert (8*n+m)**2>=8*K(8,n,m)**2
print('ok')
~~~

## 5. From the six pairs to the full maximum

Take $M=F_c(t)\ge1$ and first suppose $c\gt0$. Write $M=C(k)+j$,
$1\le j\le k$. The [sampling bound](finite-method.md#1-locating-the-right-interval)
gives $k s_1\le S_c(M)$. So $j\le3$ already suffices.
Choose a winner by the [all-target rule](all-targets.md).

* For a digit list of length $N$ at $p$, write
  $p-N=(d-1)R+H$ with $0\le H\le d-2$, $U=p-dR$.
  The pair $R,U$ has length $R+U=N+H$ at the same index and is
  no more expensive. By the [partition bound](sharp/longest-ties.md#2-finite-reduction-in-all-three-parameters)
  the winning digit score exceeds $D(R,U)$ by at most three.
  The selected representatives preserve their scores on their winning
  intervals, including the switches, by the [query rule](queries.md).
* For the mixed or reciprocal choices in rows 2, 3, 5 and 6, the index
  $p$ satisfies $1\le M-H_d(p)\le3$. The [price comparison](by-length.md#7-an-intrinsic-parameter-for-the-whole-sequence-of-answers)
  gives $p s_d/d\lt S_c(M)$, so $H_d(p)$ is affordable.
* The stable choices, row 4 and the isolated lists at
  $2,7,8,11,17,31,213$ have $j\le3$. The remaining small winners
  use the same digit or reciprocal rules, or the constant list.

For $c=0$ hold $t$ fixed and let positive shifts decrease to zero.
The original list still attains at least $M$. The six pairs chosen
above have bounded counts since their entries stay bounded away from
zero. Along a subsequence a fixed choice tends to a feasible pair at
zero with the same score. This proves the forward inequality in (1).
Inversion gives the other two inequalities.
