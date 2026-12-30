# Why the first four-value example is 1899

Use the notation of [the theorem on distinct positive values](few-values.md).
We prove that $F_2=1896$ and $F_3=1897$ at
```math
t=(154-30c)/\sqrt{6-c},\qquad 0\lt c\lt c_*,
```
where $c_*$ is the first positive solution of
```math
\frac{154-30c}{\sqrt{6-c}}=\frac{89-51c}{\sqrt{2-c}}.
```
It lies in $(0.0046698,0.0046699)$. In fact $F_2=1896$ throughout
the interval $S_c(1899)\le t\lt S_c(1900)$ for each such $c$.
The assertion on $F_3$ here is at the **left endpoint**.

## 1. Minimality and the four lists

For $M\le66$ the [small table](../inverse/all-targets.md#3-the-first-66-targets)
and the replacements in the theorem exclude both worst losses.
For $66\lt M\le1899$ the four necessary progressions leave only
$4\le R\le25$. An isolated tie could never be necessary for these
losses, since one can always use a winner from an adjacent open piece.
Run the following in [the inverse directory](../inverse/README.md).
It uses [exact polynomial comparisons](../inverse/queries.md).

~~~python
from curves import pieces, C, F
for d,r in ((6,2),(6,3),(6,4),(7,2)):
 for R in range(4,26):
  M=d*C(R)+R*r+3-r
  if 66<M<=1899:
   prices,_=pieces(M)
   assert ((d,d*R+r,'I',R+r+1) in prices)==(M==1899)
for M,N in ((1898,30),(1899,30),(1900,29)):
 w,z=pieces(M)
 assert w==[(6,154,'I',N),(2,89,'I',51),(1,62,'P',63)]
 while z[0].hi-z[0].lo>F(1,10**8):
  z[0].narrow()
 assert F(45,10000)<z[0].lo<z[0].hi<F(47,10000)
 if N==30: assert F(46698,10**7)<z[0].lo<z[0].hi<F(46699,10**7)
~~~

Thus the first score which can work is 1899. On the stated interval
the minimum at both 1898 and 1899 equals $t$ and the next minimum is
```math
S_c(1900)=\min\{(154-29c)/s_6,\ (89-51c)/s_2\}\gt t,\qquad
s_i=\sqrt{i-c}.
```
At the switch to row 2, 38 copies of $s_2$ and 13 copies of
$(1-c)/s_2$ already give $38(37+13)=1900$.

The only minimizers at 1898 before that switch have the following
multiplicities of digits $1,2,3,4,6$, by the
[longest partition query](../inverse/sharp/longest.py) at $(6,154,1898)$.

| 1 | 2 | 3 | 4 | 6 | Score |
|---:|---:|---:|---:|---:|---:|
| 0 | 2 | 4 | 3 | 21 | 1898 |
| 1 | 3 | 3 | 0 | 23 | 1898 |
| 3 | 2 | 1 | 0 | 24 | 1898 |
| 0 | 3 | 4 | 1 | 22 | 1899 |

Every row uses four values. Any competitor for 1898 at sum at most
$t$ must itself minimize, so three values cannot reach 1898.
The lists in [the theorem](few-values.md) give the required lower bounds.

## 2. Excluding arbitrary two-value competitors

A competitor for 1897 might cost more than $S_c(1897)$, so counting
minimizers there would leave a gap. Suppose it costs less than
$S_c(1900)$. Write its two values as $x\ge y\gt0$, with counts
$n,m\ge1$. We may split a constant list into two groups and discard
entries with no scoring pair. Thus the scores within the first group,
between groups and within the second group satisfy
```math
a=\lfloor x^2+c\rfloor\ge b=\lfloor xy+c\rfloor\ge
j=\lfloor y^2+c\rfloor,\qquad b\ge1 .
```
The same definitions apply to singleton groups.
Let $T=(154-29c)/(s_6s_1)$. Comparing sums, products and squares gives
```math
n\le T,\quad nm\le T^2/4,\quad na+mj\le T^2-2\cdot1897 .
```
For the last inequality normalize by $s_1$ and use
$\lfloor(1-c)v+c\rfloor\le v$ for every $v\ge0$.
For fixed $n,m,a,j$ take the least $b\ge\max(1,j)$ giving the
required score. This only relaxes the constraints.

On a band $l/H\le c\le h/H$ with $H=10000$, upper bound the
allowed sum by $(154-29l/H)/\sqrt{6-l/H}$, using its negative derivative.
Take the weakest demand thresholds at $h/H$. With
$X=\sqrt H x$, $Y=\sqrt H y$ these require
$X^2\ge A$, $Y^2\ge D$, $XY\ge B$. If $AD\ge B^2$ the two square
bounds suffice. Otherwise minimize $nX+mB/X$ on
$[\sqrt A,B/\sqrt D]$ with the upper endpoint infinite at $D=0$.
This gives the following integer-only check.

~~~python
from math import isqrt
def band(lo,hi,H):
 # t(lo/H)^2 * H = (154H - 29lo)^2/(6H-lo)
 C=lambda n:n*(n-1)//2
 Q,R=(154*H-29*lo)**2,6*H-lo
 L=Q//(R*(H-hi))-2*1897
 N=Q//(4*R*(H-hi))
 for n in range(1,isqrt(4*N+3)+1):
  for m in range(1,N//n+1):
   for a in range(1,L//n+1):
    A=H*a-hi
    for j in range(min(a,(L-n*a)//m)+1):
     D=max(0,H*j-hi)
     b=max(1,j,-((C(n)*a+C(m)*j-1897)//(n*m)))
     if b>a:continue
     B=H*b-hi
     if A*D>=B*B:
      diff=Q-R*(n*n*A+m*m*D)
      ok=diff>=0 and diff**2>=4*n*n*m*m*A*D*R*R
     elif n*A>m*B:ok=R*(n*A+m*B)**2<=Q*A
     elif m*D>n*B:ok=R*(m*D+n*B)**2<=Q*D
     else:ok=4*n*m*B*R<=Q
     if ok:yield n,m,a,b,j

for lo in range(0,47,10):
 for n,m,a,b,j in band(lo,min(47,lo+10),10000):
  assert n*(10000*a-47)>=m*10000*b
  assert (a==6 and n*a+m*b==154 and n+m<=29 or
          a==2 and n*a+m*b==89 and n+m<=51)
~~~

For each survivor the last test on the counts gives
$n(a-c)\ge m(b-c)$. Hence the true cost is at least
$n s_a+m(b-c)/s_a$, by minimizing with the first square bound
and the cross constraint. The final assertion in the code makes
this at least $S_c(1900)$, a contradiction.
