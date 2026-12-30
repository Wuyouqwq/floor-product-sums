# When a third or fourth value becomes necessary

Let $a_c(M)$ be the least number of **distinct positive coordinates**
among lists minimizing the sum for score at least $M$. The dimension
is unrestricted and $0\lt c\lt1$. A tie can give several choices.
Four values [always suffice](sharp/coordinates.md). How often does
one really need all four?

## 1. An example with two reversals

Fix the single target
```math
M=2\,940\,013\,377\,875\,652\,441 .
```
As $c$ increases, the winning labels descend through $7,6,5,3,2,1$.
The least number of distinct entries first falls, **then doubles**,
then falls again. The last column gives all possible excess scores
at the minimum sum.

| $10^{12}c$ | Label | Least number of values | Length | Score minus $M$ |
|---:|---:|---:|---:|---:|
| 30 | 7 | 3 | 916550777 | 0 |
| 34 | 6 | 2 | 990005729 | 32259 |
| 40 | 5 | 4 | 1084500381 | 0 |
| 70 | 3 | 2 | 1400060680 | 26781 |
| 110 | 2 | 2 | 1714687649 | 67719 |
| 120 | 1 | 1 | 2424876649 | 2344643835 |

Subtract just **one** from the target. The winning labels traverse
exactly the same path, but now the counts on its open pieces are
$2,2,2,2,2,1$. The arithmetic behind the change is
```math
\begin{aligned}
M-1&=7C(916511632)+916511632\cdot39149\\
   &=5C(1084422160)+1084422160\cdot78224 .
\end{aligned}
```
At both labels the extra point can be obtained by changing a few
small entries. In row 7 one may replace six ones by `33` or `24`,
giving a choice of three or four distinct digits. In row 5 replace
five ones by `23`, forcing four distinct digits. A digit $i$
means $(i-c)/\sqrt{d-c}$ in row $d$.

The two factorizations can be generated directly from
$2(M-1)=131\cdot155\cdot6996272\cdot41391353$ by using
$131\cdot6996272$ and $155\cdot6996272$ as the two main counts.
The exact check below uses [the direct query](compact.md) and
[the polynomial price paths](queries.md). Run it in this directory.

~~~python
from compact import solve, score, Fraction
from curves import pieces, lists_at
M=2940013377875652441
for x in (30,34,40,70,110,120):
    c=Fraction(x,10**12)
    s=solve(M,c)
    print(x,[(len(v),sum(n for _,n in v),score(c,v)-M) for v in s.ties])
for T in (M-1,M,M+1):
    prices,_=pieces(T)
    print(T,[p[0] for p in prices],
          [min(len(v) for _,v in lists_at(T,p)) for p in prices])
~~~

## 2. Five kinds of exceptional steps

For a target bound $X$ let $N_2(X)$ count targets $M\le X$ for which
**some** positive shift forces $a_c(M)\ge3$. Let $N_3(X)$ similarly
require $a_c(M)=4$. We will show
```math
\begin{aligned}
N_2(X)&=A_2 X^{3/4}-B_2\sqrt X\log X+O(\sqrt X),\\
N_3(X)&=A_3 X^{3/4}-B_3\sqrt X\log X+O(\sqrt X).
\end{aligned}\tag{1}
```
Here logarithms are natural. The constants are
```math
\begin{aligned}
A_2&=0.051545728499\ldots,& B_2&=0.000009988214052\ldots,\\
A_3&=0.051100198113\ldots,& B_3&=0.000009150111890\ldots .
\end{aligned}
```
Thus among the targets where two values could ever be insufficient,
about **99.14%** eventually also need four somewhere, in the sense
of a limiting fraction. The shifts can differ.

To see which steps matter discard $O(\sqrt X)$ targets where a
[short correction](compact.md#6-how-often-must-the-corrections-be-tried)
can occur, the triangular endpoints, and bounded distances from
any $H_d(p)$. Each restriction removes only $O(1)$ per index.
For the rest the winning labels follow an ordinary descending path.
The all-equal piece has one value. In any other winning label $d$,
write $p=q_d$ for the first index with $H_d(p)\ge M$.
Consider the pair scores
```math
D_p(U)=d C(R)+RU,\qquad p=dR+U,\qquad C(R)=R(R-1)/2.
```
Adjacent such scores differ by $U$ on increasing $U$ by $d$.
We can assume that the relevant $U$ is at least 20, with plenty
of main entries, by the bounded-distance exclusion above.

The [longest partition rule](sharp/longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
now gives the complete answer. A winning label needs just two
values except at the following five steps $M=D_p(U)+z$.
Start with $R$ mains and $U$ ones. To insert a word remove its
digit sum in ones. In the last column $\ell$ is the increase in
length over the cheapest **qualifying pair in this label**.

| $d$ | $z$ | Word choices | Least values | $\ell$ |
|---:|---:|---|---:|---:|
| 5 | 1 | `23` | 4 | 1 |
| 6 | 1 | `23` | 4 | 2 |
| 6 | 2 | `223` | 4 | 1 |
| 7 | 1 | `24` or `33` | 3 | 2 |
| 7 | 2 | `224` | 4 | 1 |

Indeed that pair uses $R+1$ mains and $U-d$ ones. The length
difference is $d-1$ minus the sum of $i-1$ over the inserted digits.
At every other step the longest lists include a pair. At a switch
the minimum number of values is the smaller of the two adjacent
numbers, so a new requirement cannot arise only there.

## 3. The leading constants

Use $D=\{1,2,3,5,6,7\}$,
$b_i=(\sqrt i-1)/2$, $L_i=1/\sqrt i$, $\alpha_i=(i-1)/(2i)$.
Independently choose $Y_i$ uniformly on $[b_i,b_i+L_i]$.
Write $P_d(y;\lambda)$ for the conditional probability, with
$Y_d=y$, that $d$ is lowest among $Y_i+\alpha_i\lambda$.
Use $*$ in place of $\lambda$ for appearing **anywhere** on
the lower envelope for $\lambda\ge0$. Set
```math
K_d(\lambda)=\frac{2^{5/4}}3\int_0^{L_d}
 P_d(b_d+w;\lambda)\frac{dw}{\sqrt w}.
```
Each line of the word table contributes one $K_d$ to the leading
term for which it qualifies. In particular
```math
A_2=K_5(*)+2K_6(*)+2K_7(*),\qquad A_3=A_2-K_7(*) .
```
Indeed the parametrization, mesh and equidistribution in
[the exact-score count](sharp/exact-density.md#3-averaging-at-fixed-label)
apply to each individual $z$. The factor there counting several
offsets is now replaced by the number selected above. Multiple
labels contributing at the same target affect only the next orders.

The same leading-term calculation holds if the shifts are **prescribed**
and $c_M\sqrt{2M}\to\lambda$ with $c_M\gt0$. Replace $*$ by
$\lambda$, with remainder $o(X^{3/4})$. Ties between labels at
that parameter are negligible by the same equidistribution.
This includes $\lambda=0$ for positive shifts tending to zero
faster than $1/\sqrt M$. The ordinary case $c=0$ itself has
different ties.

| Parameter | $K_5$ | $K_6$ | $K_7$ | Need at least 3 | Need 4 |
|---|---:|---:|---:|---:|---:|
| $*$ | .03722244 | .00671611 | .00044553 | .05154573 | .05110020 |
| 0 | .03719449 | .00671555 | .00044553 | .05151665 | .05107112 |
| $1/4$ | .02111017 | .00259228 | .00005302 | .02640077 | .02634775 |
| $1/2$ | .00979095 | .00049624 | 0 | .01078342 | .01078342 |
| $3/4$ | .00265078 | 0 | 0 | .00265078 | .00265078 |
| 1 | 0 | 0 | 0 | 0 | 0 |

For reproduction use the [enclosure code](sharp/exact-density.md)
with one coefficient $m_d=1$ and the others zero for each column.
For example, $K_7(*)=K_7(0)$ since the largest slope can only win
at the start. More generally $K_d(\lambda)\gt0$ precisely when
$b_d+\alpha_d\lambda\lt1$ for $d=5,6,7$. Indeed all the other
upper endpoints exceed this lower endpoint until it reaches 1,
by substitution. Afterwards label 1 suffices to exclude that row.

## 4. The logarithm and the return to four values

Use $W_{de}$ for the coefficient of $\sqrt X\log X$ for **one common
offset** at two winning labels $d\gt e$ in $\{5,6,7\}$. By the
[pair theorem](../forward/24-pairs.md), this is
```math
W_{de}=\frac{2\sqrt2}{\pi^2}
\int_0^{d^{-1/4}}\int_0^{e^{-1/4}}
 P^*_{de}(u,v)\,dv\,du ,
```
where $Y_d=b_d+u^2$, $Y_e=b_e+v^2$, and both labels must appear
on the lower envelope. Other intercepts are independent as before.
Unequal offsets, triple intersections and the errors from each
single step cost $O(\sqrt X)$ in total by
[the mark count](../forward/24-count.md#4-from-marks-to-components).
Its single-step proof applies to each fixed offset. Thus we subtract
a pair once for every common offset of the chosen word sets. This gives
```math
B_2=W_{65}+W_{75}+2W_{76},\qquad B_3=W_{65}+W_{76}.
```
This proves (1). The error terms use the Subspace Theorem and need
not be effective. The constants use the verified volume routine
in [the forward directory](../forward/README.md), with its
[rounding allowance](../forward/24-constants.md#2-rational-endpoints-and-the-error-allowance).

~~~python
from components import probability, PI, I, S, sqrt, bounds
slack = I(-S//10**28, S//10**28)
def W(d,e):
    return 2*sqrt(2)*probability(d,e)/(PI*PI)
a,b,h=W(6,5),W(7,5),W(7,6)
for t in (a,b,h,a+b+2*h,a+h,b+h):
    print(bounds(t+slack,22))
~~~

One can now ask how often a single target **requires exactly three
at one shift and four at another**. Up to $O(\sqrt X)$, this means
offset 1 in label 7 and the same offset in label 6 or 5. Thus the
count is
```math
(B_2-B_3)\sqrt X\log X+O(\sqrt X),
\qquad B_2-B_3=0.0000008381021613\ldots .
```
The three-value requirement comes first. A two-value interval in
between forces the winning path to start $7,6,5$, with 6 unmarked.
If another two-value interval follows before the final constant list,
the path must then include 2 or 3. Consequently the number having
the successive requirements $3,2,4,2,1$, with adjacent repeats
suppressed, is
```math
(5.4102591280071\ldots\times10^{-10})\sqrt X\log X+O(\sqrt X).
```
Restricting to the **full** path $7,6,5,3,2,1$ as in Section 1
gives coefficient $1.867427049354\ldots\times10^{-11}$.
In particular the example belongs to an infinite family.

Here is the full path calculation. Restrict the pair integral for
7 and 5 to the indicated path as allowed by the pair theorem.
The first intersection must be positive. Each middle active line
lies below the intersection of its two neighbors, equivalently the
successive crossing times increase. Each omitted line must be
above the intersection of the neighbors straddling its slope.
These inequalities characterize the path, up to null boundaries.
The routine returns integer endpoints in units of $10^{-23}$.
The last two intervals enclose the coefficients for all four paths
and for the three with a final two-value interval, respectively.

~~~python
from components import PI, I, S, sqrt, bounds, volume, base, width, slope, combine
def coefficient(path):
    free = (1,2,3,6)
    y = {i:tuple(int(i==j) for j in free)+(0,0,0) for i in free}
    y[7]=(0,0,0,0,base[7],1,0)
    y[5]=(0,0,0,0,base[5],0,1)
    tests=[]
    for i in free:
        lo,hi=base[i],base[i]+width[i]
        tests += [(*y[i][:4],-lo,0,0),(*[-v for v in y[i][:4]],hi,0,0)]
    def cross(i,a,b):
        return combine((slope[a]-slope[b],slope[b]-slope[i],slope[i]-slope[a]),
                       (y[i],y[a],y[b]))
    tests.append(combine((1,-1),(y[6],y[7])))
    for a,i,b in zip(path,path[1:],path[2:]):
        tests.append(tuple(-x for x in cross(i,a,b)))
    for a,b in zip(path,path[1:]):
        for i in free:
            if b<i<a:tests.append(cross(i,a,b))
    return 2*sqrt(2)*volume(free,tests,width[7],width[5])/(PI*PI)
slack=I(-S//10**28,S//10**28)
out=[]
for mid in ((),(2,),(3,),(3,2)):
    w=(7,6,5,*mid,1)
    out.append(coefficient(w))
    print(w,bounds(out[-1]+slack,23))
print(bounds(sum(out)+slack,23),bounds(sum(out[1:])+slack,23))
~~~
