# Six changes cannot all be early

For $C(k)\lt M\le C(k+1)$, $C(k)=k(k-1)/2$, measure the shift
by $\lambda=kc$. Consider the complete path of winning labels
```math
 7\longrightarrow6\longrightarrow5\longrightarrow4
 \longrightarrow3\longrightarrow2\longrightarrow1 .
```
Write $x,y$ for the **first and last** label changes on this scale.
Take limits as $k\to\infty$ through targets with this path.

**Theorem.** The set of all limiting pairs $(x,y)$ is exactly
the quadrilateral
```math
 \boxed{\quad 0\le x\le u,\qquad v\le y\le4B-x/2,\quad}          \tag{1}
```
where
```math
 \begin{aligned}
 D&=5/6-(\sqrt7-1)/2,& u&=56D/3=0.195209985619376\ldots,\\
 B&=4\sqrt5-8-5/6,& v&=8B/3=0.295836204442201\ldots .
 \end{aligned}
```
In particular the least limiting span is
$v-u=0.1006262188228\ldots$. The first three changes may converge
to $u$ while the last three converge to $v$. This separation comes
from the position of label 4, which also forces $M=C(k)+2$ for
every sufficiently large $k$ on the full path.

In contrast the [first five changes](early-switches.md) on the
path omitting 4 may all converge to **zero**.

## 1. Two exact examples

Both lines below have rational bounds. The numbers in the table
are rounded displays of $\lambda$, not the original shift $c$.

| Path | Successive changes of label |
|:---|:---|
| $7,6,5,3,2,1$ | $10^{-10}$ times $0.982,\ 2.010,\ 3.002,\ 3.998,\ 5.001$ |
| $7,6,5,4,3,2,1$ | $0.195209985317,\ 0.195209985420,\ 0.195209985520,\ 0.295836204286,\ 0.295836204386,\ 0.295836204487$ |

The first path is finished by $\lambda=5.01\cdot10^{-10}$.
The span in the second differs from $v-u$ by less than
$3.5\cdot10^{-10}$. Here is the complete check, from
[inverse](../README.md). The integer $h$ in each test certifies
the interval $(h,h+1)10^{-15}$ by comparing both ends.
[Descent](all-paths.md) and absence of label 4 for the first
target exclude any additional label between the samples.

~~~python
from compact import solve, C
from fractions import Fraction as F

k5 = 97634320872020102591657046368268249384606713028195849441731110004018198
k6 = 103826019071079898671852712343993155498378961659945680511631428999637499

def check(k, j, labels, crossings):
    M = C(k)+j
    def label(h):
        answer = solve(M,F(h,10**15*k))
        assert len(answer._winners) == 1
        x = answer._winners[0]
        return 1 if x.kind in ('equal','stable') else x.counts[0]
    for d,e,h in zip(labels,labels[1:],crossings):
        assert (label(h),label(h+1)) == (d,e)

check(k5, 13*k5//100, [7,6,5,3,2,1],
      [98164,201040,300175,399811,500091])
check(k6, 2, [7,6,5,4,3,2,1],
      [195209985317383,195209985420403,195209985520176,
       295836204286438,295836204386447,295836204486746])
~~~

To find such examples one can prescribe the six times below
subject to (2), recover the five intercepts by successive
differences and approximate the corresponding fractional parts of
$k\sqrt d$. The check only needs the resulting integer $k$.
There is no minimality claim for the examples.

## 2. Why a quadrilateral appears

Label 4 requires $M=C(k)+j$ with $j=1,2$.
On the bounded $\lambda$ scale the normalized costs are
$k+A_i+\alpha_i\lambda+O(k^{-1/2})$ with
$\alpha_i=(1-1/i)/2$. This [uniform expansion](../seven-rows.md)
also holds for first derivatives. The label-7 intercept is
at least $(\sqrt7-1)/2-O(1/k)$ by its baseline bound.
At $j=1$ this already exceeds $A_4=2/3$ and the slope is larger.
Thus only $j=2$ remains. Its two fixed intercepts are
$A_4=5/6,\ A_1=4\sqrt5-8$.

Denote the ordered limiting times by $t_i$ for $i\to i-1$.
Put $\beta_i=\alpha_i-\alpha_4$ for $i=5,6,7$.
The adjacent differences are
$A_{i-1}-A_i=(\alpha_i-\alpha_{i-1})t_i$.
Hence, with $x=t_7,\ y=t_2$,
```math
 \begin{aligned}
 &0\le x\le t_6\le t_5\le t_4\le t_3\le y,\\
 &\beta_7x+\beta_6(t_6-x)+\beta_5(t_5-t_6)\le D,\\
 &\alpha_4 t_4+\alpha_3(t_3-t_4)+\alpha_2(y-t_3)=B.          \tag{2}
 \end{aligned}
```
The first constraint on the times gives $x\le u$. The last line
lies between $\alpha_4x+\alpha_2(y-x)$ and $\alpha_4y$.
This gives (1).

Conversely, for any interior point of (1) choose $t_6,t_5$
slightly above $x$ and strictly ordered. Taking $t_4=t_3$
first gives
$t_4=(B-\alpha_2y)/(\alpha_4-\alpha_2)$ strictly between $x$
and $y$. Now split these two times slightly while preserving (2).
All intercepts are in their open supports. For the upper labels
they lie between $(\sqrt7-1)/2$ and $5/6$. For 2 and 3 they
are between $5/6$ and $5/6+(\alpha_4-\alpha_2)B/\alpha_3$.
The [phase proof for all paths](../seven-rows.md#3-the-32-paths-through-the-missing-row)
gives a positive density of such approximations among integers $k$.
Take closures to include the edges. In particular $u\lt v$.
Minimizing the **unscaled** last change over $M\le X$ now gives
$v/\sqrt{2X}$ asymptotically. For the upper bound one may find
a path near the lower edge in any fixed relative interval below
$\sqrt{2X}$ for $k$. This proves (1) of [the early-switch theorem](early-switches.md).

## 3. The joint density

Here $k$ is sampled among the positive integers, with $M=C(k)+2$.
We give the density **including** the probability of a full path.
Its integral is the [full-path frequency](../seven-rows.md#4-how-rare-is-the-full-sequence)
$1.2497806111\ldots\cdot10^{-11}$.

For an interior point of (1) set
```math
 \begin{gathered}
 J=\sqrt{1260}\prod_{i=3}^7(\alpha_i-\alpha_{i-1}),\quad
 r=D-\beta_7x,\quad q=B-y/4-x/8,\\
 U=8q,\qquad L=24[q-(y-x)/12]_+,\\
 I(z,r)=\int_{\substack{s,t\ge0\\ \beta_6s+\beta_5t\le r}}
                  [z-s-t]_+\,ds\,dt.
 \end{gathered}
```
The density is $3J(I(U,r)-I(L,r))$ inside (1) and zero outside.
The integral in this formula is elementary:
```math
 I(z,r)=\frac16\left(z^3-
 \frac{[\beta_6z-r]_+^3/\beta_6^2-[\beta_5z-r]_+^3/\beta_5^2}
      {\beta_6-\beta_5}\right).
```
Indeed first integrate $t$ to the smaller of $z-s$ and
$(r-\beta_6s)/\beta_5$, with negative upper limits giving zero.

For the density, the five coordinates $t_7,\ldots,t_3$ have
constant mass $J$ on the allowed region by the [Jacobian calculation](../seven-rows.md#4-how-rare-is-the-full-sequence).
Use $s=t_6-x,\ t=t_5-t_6,\ h=t_4-x$. The last condition
in (2) becomes $q=h/8+(t_3-t_4)/12$. For fixed $x,y,s,t$
the available interval for $h$ is $[\max(L,s+t),U]$, if nonempty.
Replacing $t_3$ by $y$ has absolute Jacobian 3.
Integrating the length of the interval gives the formula.

## 4. The two boundaries have different frequencies

Let $P$ mean limiting frequency among all $k$ at $M=C(k)+2$,
with the full path required in both events. As $\delta\downarrow0$,
```math
 \begin{aligned}
 P(y\le v+\delta)&\sim C_E\delta^2,&
 C_E&=1.6583767\ldots\cdot10^{-8},\\
 P(y-x\le v-u+\delta)&\sim C_W\delta^5,&
 C_W&=2.5265692\ldots\cdot10^{-7}.
 \end{aligned}                                                  \tag{3}
```
For the first event put $a=t_3-t_4,\ b=y-t_3$.
Then $y-v=a/9+b/3$. The absolute Jacobian replacing $t_4,t_3$
by $a,b$ is $\alpha_2/\alpha_4=2/3$. The area of
$a,b\ge0,\ a/9+b/3\le\delta$ is $27\delta^2/2$. Thus
```math
 C_E=9J\int_0^u I_z(v-x,D-\beta_7x)\,dx ,
```
where $I_z$ denotes the first partial derivative, the area of
$s,t\ge0,\ s+t\le v-x,\ \beta_6s+\beta_5t\le D-\beta_7x$.
The intercepts at equality lie in the interior of the supports
for 2 and 3. Boundary points in the other coordinates have zero
volume, so the area calculation gives the leading term.

For the second event set
$w=u-x-(\beta_6s+\beta_5t)/\beta_7$. The five variables
$w,s,t,a,b$ are nonnegative and
```math
 y-x-(v-u)=w+\frac{\beta_6}{\beta_7} s+
                 \frac{\beta_5}{\beta_7} t+\frac a9+\frac b3 .
```
At their common origin $t_5=u\lt v=t_4$, so no further inequality
is active in a sufficiently small neighborhood. This simplex gives
```math
 C_W=\frac{2J}{3}\frac{27\beta_7^2}{120\beta_6\beta_5}.
```

The same asymptotics apply to the **actual** switches in a
dyadic range $K\le k\lt2K$ with $\delta=K^{-b_0}$, for
$0\lt b_0\lt1/2$ in the first line or $0\lt b_0\lt1/5$ in the
second. Divide the counts by $K$. Indeed in this range only
$O(1)$ indices can require fixed tails or different rounding
from the limiting formula. Each would force
$\sqrt i(k+(\sqrt i-1)/2)$ within $O(1/K)$ of an integer,
and the quadratic irrational spacing argument in
[Section 3](early-switches.md#3-exactly-at-the-first-critical-scale)
applies. For the rest each crossing of adjacent labels differs
from the linear prediction by $O(K^{-1/2})$, since all slope
gaps are bounded below. Relax or contract every order inequality
by a constant times $K^{-1/2}$. In the two small simplices this
has relative volume cost $O(K^{-1/2}/\delta)$. In the first
calculation the three unrestricted coordinates have bounded
polyhedral sections whose volumes converge to the stated
integral. The [algebraic polytope estimate](../../forward/24-count.md#2-an-algebraic-polytope-estimate)
contributes a count error $O_\epsilon(K^\epsilon)$, negligible
in the indicated ranges.

**A sharp rate for the shortest span.** Among full paths with
$K\le k\lt2K$,
```math
 \min(y-x)=v-u+K^{-1/5+o(1)} .
```
The preceding count proves the upper bound. If the excess were
at most $K^{-1/5-\epsilon}$ infinitely often, take
$0\lt\epsilon\lt1/4$. The relaxed simplex bounds all five
coordinates by $O(K^{-1/5-\epsilon})$, including at exceptional
indices, using the actual intercepts at zero. Therefore the five
intercepts must be this close to their fixed algebraic values at
$x=u,y=v$. Write them as $p_i/\sqrt i-k+b_i$ with $b_i$ from
the finite offset sets. As in [the proof for early changes](early-switches.md#2-beyond-the-critical-exponent),
use the forms $1,k$ and the five differences from the limiting
values, homogenizing with the last integer coordinate 1.
Their product is $O(K^{-5\epsilon})$.
The Subspace Theorem contradicts independence of
$1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$. This also rules out a
negative excess for all sufficiently large full paths.
