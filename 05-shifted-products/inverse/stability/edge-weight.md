# An endpoint allocation for the ordinary tight-edge estimate

Use the notation of [the finite estimate](finite-tight.md). Fix positive
coordinates $x_i$ and nonnegative weights $\lambda_e$ on edges of
positive integral product $`m_e=x_i x_j`$, with incident weights summing
to $x_i$ at each vertex. Write
```math
t=\sum_i x_i,\quad \Phi=\sum_{i\lt j}\lfloor x_i x_j\rfloor,\quad
E_d=\sum_i\{\sqrt d\,x_i\},\quad R=\sqrt8,\quad G_0=Rt-t^2+2\Phi .
```
An edge is type I if both endpoint squares are integers and type II
otherwise. Write $`p_i,b_i`$ for the two incident weight sums, so that
$`x_i=p_i+b_i`$. Put
```math
r_d=\sum_{x_i=\sqrt d}p_i/\sqrt d,\qquad
W=2\sum_{m_e=1}\lambda_e,\qquad I_2=2\sum_{m_e=2}\lambda_e .
```

**Lemma.** Assume $`E_d\ge\rho_d`$ only at indices with $`r_d>0`$, where
```math
(\rho_1,\ldots,\rho_7)=(1.435,1,.95,.829,2/3,7/15,1/4).
```
Then
```math
G_0+.6W+\eta I_2\le 3.62^2=13.1044                 \tag{1}
```
for $\eta=0$. It holds also for $\eta=.06$ if $r_2=0$ or
$E_2\ge1+.06/\sqrt2$. In either case the hypothesis at 1 can be
weakened to $2E_1\ge R-.4$ when $`r_1>0`$. There is no row restriction
or assumption of optimality at an ordinary score target.

We adapt [the ordinary proof, Section 2](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/52-families-and-endpoint-optimizers.md).
The improvement comes from keeping the loss between the **other**
two endpoints when two edges meet. A single edge paired with itself
also needs only one deduction in total across its two endpoints.

## 1. Splitting the estimate

Use $`K_{ij}=\{x_ix_j\}/(x_ix_j)`$ off the diagonal and $K_{ii}=0$.
In the identity
```math
G_0=\sum_i x_i(R-x_i)-\sum_{i,j}x_ix_j K_{ij}
```
assign the linear terms in $b_i$ and the quadratic terms in $`b_i b_j`$
to type II. Assign the rest, including both directions of the cross
terms, to type I. Charge each part for its own edges in (1).

On a type II edge with endpoint values $x,y$ and demand $m=xy$, use
the larger charge even when $\eta=0$. Denote this charge per unit of
$2\lambda_e$ by $c_m$, so $`c_1=.6,\ c_2=.06`$ and $c_m=0$ otherwise.
Retain just the edges satisfying
```math
x+y\lt 2(R+c_m).
```
All others give nonpositive charged linear terms and we may omit
their type II pair losses. Retained edges have $1\le m\le7$ by
AM–GM, and $`1/7<x,y<7`$. Write $`w_e=\lambda_e/m_e`$ and
$`Z=\sum_e w_e`$ over the retained edges.

The type I contribution is at most
```math
\sum_{d\ge1}r_d U_d-\sum_{d,h\ge1}r_dr_h\{\sqrt{dh}\},\quad
U_d=A_d-2E_d^B,\qquad E_d^B=\sum_i(b_i/x_i)\{\sqrt d\,x_i\},
```
where
```math
A_d=R\sqrt d-d+.6\,\mathbf1_{d=1}+\eta\sqrt2\,\mathbf1_{d=2}.
```
Indeed demand one uses two ones. A type I edge of demand two joins
$1,2$ or joins two copies of $\sqrt2$. In the first case its charge
$2\eta\lambda_e$ fits into the allowance $.6\lambda_e$ at the one.
In the second case use the allowance at both copies of $\sqrt2$.

Only $1\le d\le7$ can have $`U_d>0`$. The hypotheses give
$`A_d\le2E_d`$ whenever $`r_d>0`$ in this range. The checks below give
```math
A_d\sqrt d\le 3.32,\qquad
A_d A_h\le 2(8.51)\{\sqrt{dh}\}\quad(dh\text{ nonsquare}).
```
Here and below the larger choice of $\eta$ suffices for constant
upper bounds. For each $d$ let $Z_d$ count the part of $Z$ with
both $`\sqrt d\,x,\sqrt d\,y`$ integral. As in the ordinary proof,
$`E_d^B\ge(Z-Z_d)/\sqrt d`$ by the integer product $dm$, so
```math
(U_d)_+\le A_d(1-2(Z-Z_d)/3.32)_+.
```
For nonsquare $dh$, $`Z_d+Z_h\le Z`$. Taking the arithmetic mean
of the two factors when both are positive gives
```math
(U_d)_+(U_h)_+\le2Q\{\sqrt{dh}\},\qquad
Q=8.51(1-Z/3.32)_+^2 .
```
The squarefree group argument of the ordinary proof now bounds
the type I contribution by $Q$. Indeed its second input is exactly
$`U_d\le2(E_d-E_d^B)`$ at the indices with $`r_d>0`$.

## 2. Restoring the zero diagonal

Record the type of a retained edge as $\tau=(m,\min(x^2,y^2))$.
Two types are compatible when all four cross products are integers.
For each type let $d_\tau$ be its degree among the possible compatible
types enumerated in Section 4, zero for types absent from that graph.
Use the following target coefficient for an ordered pair $e,f$ of
types $\tau,\nu$, with demands $m,n$.
```math
P_{\tau\nu}=
\begin{cases}
  1+d_\tau &\tau=\nu,\\
  0 &\tau,\nu\text{ compatible},\\
  1 &\text{otherwise}.
\end{cases}
```
No type II edge is compatible with its own type. Summing
$`w_ew_f P_{\tau\nu}`$ gives at least $Z^2$. In fact, writing
$V_\tau$ for the total weight $w_e$ of a type, each compatible pair
can use $`V_\tau^2+V_\nu^2\ge2V_\tau V_\nu`$. The graph may have
additional neighbors from rounding the retention test outwards.

The actual coefficient is $mn$ times the sum of $K$ over the four
endpoint pairings. If the edges have disjoint vertices, the ordinary
integer-product argument gives at least one for incompatible types.
Indeed two opposite cross products $u,v$ have $uv=mn$. If either
is nonintegral, $`v\{u\}+u\{v\}\ge mn-\lfloor u\rfloor\lfloor v\rfloor\ge1`$.
For identical types the coefficient is
$`B\{A\}+A\{B\}`$ with $`A=x^2,\ B=y^2=m^2/A`$. This is at least one,
and at least $1+d_\tau$ by the check in Section 4 for types of
positive degree. These latter types all have exactly one nonintegral
square.

Suppose distinct edges meet at a vertex of square $A$. The actual
coefficient is exactly
```math
A\{mn/A\}.
```
The other two off-diagonal products are $m,n$. If $A$ is integral,
the omitted diagonal was already zero and the disjoint-vertex
calculation still applies. For nonintegral $A$ the edges are
incompatible. We will assign nonnegative numbers $H_m(A)$ to
endpoints, zero for integral $A$. We require
```math
\begin{aligned}
 H_m(A)+H_m(B)&\ge1+d_\tau,\\
 H_m(A)&\ge1+d_\tau-A\{m^2/A\}\quad(A\notin\mathbb Z),\\
 \tfrac12\left(\tfrac nm H_m(A)+\tfrac mn H_n(A)\right)
 &\ge1-A\{mn/A\}\quad(A\notin\mathbb Z,\ m\ne n).
\end{aligned}                                                    \tag{2}
```
The first line handles $e=f$, the second handles distinct edges of
equal demand meeting at this vertex, and the third handles different
demands. For each common vertex subtract the expression on the left
of the last line from $P_{\tau\nu}$, also using it when $m=n$.
By (2) this gives a lower bound on the actual coefficient.

After multiplying by $`w_e w_f`$ and summing over ordered pairs, the
deduction at a vertex $i$ is
```math
\left(\sum_{f\ni i}\lambda_f\right)
\sum_{e\ni i}\frac{\lambda_e H_{m_e}(x_i^2)}{m_e^2}
\ \le\ x_i\sum_{e\ni i}\frac{\lambda_e H_{m_e}(x_i^2)}{m_e^2}.
```
Consequently the type II part is at most $2bZ-Z^2$, for $b=3.62$,
provided
```math
m(R+c_m)-\frac m2(x+y)+\frac{xH_m(A)+yH_m(B)}{2m}\le b .       \tag{3}
```
Combining with Section 1 gives (1) since
$Q\le(b-Z)^2$ for $0\le Z\le3.32$, and $Q=0$ beyond that.

## 3. Endpoint allowances

First construct preliminary allowances $h_m(A)$, allowing a positive
value even at an integral square. For $B=m^2/A$ put
```math
\begin{aligned}
 C_m(A)&=m^2(1+m/A)+2m(b-m(R+c_m))/\sqrt A,\\
 L_m(A)&=(1-A\{m^2/A\})_+,\\
 S_m(A)&=C_m(A)-L_m(A)-(m/A)L_m(B).
\end{aligned}
```
Condition (3) allows $`H_m(A)+(m/A)H_m(B)`$ up to $C_m(A)$.
The reserve after covering the second line of (2) at degree zero
is $S_m(A)$. Split this equally in cost except in three short
intervals. Let $\chi_m$ indicate the sets
```math
J_2=(2.9,3],\qquad J_3=(3.9,4]\cup(5.75,6],\qquad
J_m=\varnothing\quad(m\ne2,3).
```
Define
```math
p_m(A)=\tfrac12+.3(\chi_m(A)-\chi_m(B)),\qquad
h_m(A)=L_m(A)+p_m(A)S_m(A).
```
Since $`p_m(B)=1-p_m(A)`$ and $`S_m(B)=(A/m)S_m(A)`$, this spends
exactly $C_m(A)$. The interval check below proves for
$`1/49<A<49`$, $A$ nonintegral, $1\le m,n\le7$,
```math
\begin{aligned}
S_m(A)&\ge0,\qquad h_m(A)+h_m(B)\ge1,\\
(n/m)h_m(A)+(m/n)h_n(A)&\ge2(1-A\{mn/A\})\quad(m\ne n).
\end{aligned}                                                   \tag{4}
```

If both squares are nonintegral the degree is zero, and we take
$`H_m=h_m`$ at both ends. If only $A$ is nonintegral, put
$`H_m(A)=C_m(A)`$ and $H_m(B)=0$. This can only increase the allowance
at the nonintegral end. Since $L_m(A)=1$ here, the new allowance
is at least one. At positive degree the separate compatibility check
gives $`C_m(A)\ge1+d_\tau`$. This proves (2) and (3) in every case.

## 4. Rational verification

For compatibility enumerate $m,n$ and divisors $u,v$ of $mn$ as
in the ordinary proof. If $x\le y$ and $s\le t'$ are the two
endpoint pairs then $u=xs$, $v=xt'$, so $u\le v$, $uv\le mn$,
$x^2=uv/n$ and $s^2=un/v$. The retention test uses lower bounds
on the two roots and an upper bound on $R$.

The second check uses intervals $`(l,h]`$ excluding integral $A$.
All integer boundaries are cuts. Thus $\lfloor A\rfloor=\lfloor l\rfloor$
and, for positive integer $v$,
```math
\lfloor v/h\rfloor\le\lfloor v/A\rfloor\le\lceil v/l\rceil-1.
```
This convention includes the jump at a nonintegral right endpoint.
In the code, `A,B` in the interval loop are lower bounds for
$`L_m(A),L_m(B)`$. Their upper bounds are subtracted directly to
obtain `R`, a lower bound for $S_m(A)$. With $p\le p_m(A)\le q$,
the reserve multiplier in $`h_m(A)+h_m(B)`$ is bounded below by
the minimum of $z+(1-z)l/m$ over $z=p,q$. The initial extra cuts at
$m^2/k$ avoid straddling the large jumps in $L_m$. Only the Python
standard library is needed. The output is `18 12` and `386`.

~~~python
from fractions import Fraction as F
from math import isqrt,ceil
from collections import defaultdict
P=10**8
def lo(x):
    return F(isqrt(int(x*P*P)),P)
def hi(x):
    return lo(x)+F(1,P)
def charge(m):
    return (F(3,5) if m==1 else F(3,25) if m==2 else F(0))
M=range(1,8)
b=F(181,50)
K={m:2*m*(b-m*hi(8)-charge(m)) for m in M}

# Bounds for the type I part.
rho={1:F(1435,1000),3:F(19,20),4:F(829,1000),
     5:F(2,3),6:F(7,15),7:F(1,4)}
A={j:hi(8)*hi(j)-j+F(3,5)*(j==1)+F(3,50)*hi(2)*(j==2) for j in M}
for j in M:
    if j!=2:
        assert A[j]<2*rho[j]
    assert A[j]*hi(j)<F(332,100)
    for k in range(1,j):
        if isqrt(j*k)**2!=j*k:
            assert A[j]*A[k]<2*F(851,100)*(lo(j*k)-isqrt(j*k))

# charge(m) equals m*c_m. Enlarge the compatibility graph by rounding.
def keep(e):
    m,a=e
    c=m*m/a
    return (a%1 or c%1) and m*(lo(a)+lo(c))<=2*(m*hi(8)+charge(m))
edges=defaultdict(set)
for m in M:
    for n in M:
        div=[u for u in range(1,m*n+1) if m*n%u==0]
        for u in div:
            for v in div:
                if u>v or u*v>m*n:
                    continue
                e,f=(m,F(u*v,n)),(n,F(u*n,v))
                if keep(e) and keep(f):
                    assert e!=f
                    edges[e].add(f)
                    edges[f].add(e)
for (m,a),adj in edges.items():
    c=m*m/a
    d=1+len(adj)
    assert a%1 and c%1==0 and c*(a%1)>=d
    assert m*hi(8)+charge(m)-m*(lo(a)+lo(c))/2+d*hi(a)/(2*m)<b
print(len(edges),sum(map(len,edges.values()))//2)

# Intervals (l,h] with integral A excluded.
bands={2:[(F(29,10),3)],3:[(F(39,10),4),(F(23,4),6)]}
def meets(m,l,h):
    return any(l<=v and h>=u for u,v in bands.get(m,()))
def inside(m,l,h):
    return any(u<l and h<=v for u,v in bands.get(m,()))
def check(l,h):
    L,H=lo(l),hi(h)
    j=int(l)
    u={}
    for m in M:
        v=m*m
        a,c=v/h,v/l
        p=F(1,2)+F(3,10)*(inside(m,l,h)-meets(m,a,c))
        q=F(1,2)+F(3,10)*(meets(m,l,h)-inside(m,a,c))
        A=max(0,1-v+l*int(a))
        B=max(0,1-v+a*j)
        C=v*(1+m/h)+K[m]/(H if K[m]>0 else L)
        R=C-max(0,1-v+h*(ceil(c)-1))-(m/l)*max(0,1-v+c*j)
        if R<0 or A+B+min(z+(1-z)*l/m for z in (p,q))*R<1:
            return False
        u[m]=A+p*R
        for n in range(1,m):
            if u[m]*n/m+u[n]*m/n<2*(1-m*n+h*(ceil(m*n/l)-1)):
                return False
    return True
cuts=sorted({F(1,49)} | {F(j) for j in range(1,50)} |
            {F(m*m,k) for m in M for k in range(1,m*m+1)})
todo=list(zip(cuts,cuts[1:]))
count=0
while todo:
    l,h=todo.pop()
    count+=1
    if not check(l,h):
        assert h-l>F(1,10**9),(l,h,count)
        z=(l+h)/2
        todo.extend([(l,z),(z,h)])
print(count)
~~~
