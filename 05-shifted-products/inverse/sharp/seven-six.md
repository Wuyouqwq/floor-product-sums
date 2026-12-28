# Eleven minimizers, eight exact solutions and a sixfold right endpoint

For a positive target $M$ minimize the sum of a finite nonnegative list
subject to $`\sum_{i<j}\lfloor x_i x_j+c\rfloor\ge M`$. Ignore zeros and
permutations. Write $C(k)=\binom k2$ and choose $`C(k)<M\le C(k+1)`$.

**Theorem.** Each line of the following table occurs for infinitely many
different targets, at a winning switch from row 7 to row 6 with
$`0.05<kc<0.1`$. Each pair counts all minimizers and then those scoring
exactly $M$. At the last switch in the table the minimum rises strictly
at target $M+1$.

| Row 7 | Row 6 | Total | $(U,H,b,h)$ |
|---:|---:|---:|---:|
| $(8,5)$ | $(3,2)$ | **$(11,7)$** | $(5,0,-2,1)$ |
| $(7,6)$ | $(3,2)$ | **$(10,8)$** | $(9,4,1,1)$ |
| $(5,5)$ | $(1,1)$ | **$(6,6)$** | $(10,4,1,0)$ |

In fact each line occurs for $\gg Z^{1/8}$ targets $M\le Z$,
allowing the shift to vary with the target. The shifts can all be
chosen of algebraic degree exactly three. Section 5 gives three
explicit examples and an integer-only check.

## 1. The scores and the desired crossing

Choose the four parameters from one line. Seek integers $R,S,u\ge13$
such that
```math
M=7C(R)+UR+b=6C(S)+uS+h(3-u).                              \tag{1}
```
Use the indices and lengths
```math
p=7R+U,\qquad n=R+U-H,\qquad q=6S+u,\qquad m=S+u .
```
For row $d$ and index $v$ use parts $`i\in\{1,\ldots,d\}`$ summing to $v$,
giving original coordinates $(i-c)/\sqrt{d-c}$. Their pair scores are
$\lfloor ij/d\rfloor$ for our small shifts, since the argument before
flooring differs from $ij/d$ by $c(d-i)(d-j)/(d(d-c))$.
By [the longest-partition tables, Sections 3 and 4](longest-ties.md),
the greatest lengths reaching $M$ in these two alphabets are $n,m$,
with exactly the indicated counts. In row 6 the first two lines take
the lowest bonus $3-u$ at slack zero, and the third takes bonus zero.
The two minimum prices at the indicated indices are
```math
t_7(c)=\frac{p-cn}{\sqrt{7-c}},\qquad
t_6(c)=\frac{q-cm}{\sqrt{6-c}} .
```
They are equal at a root of
```math
(p-cn)^2(6-c)-(q-cm)^2(7-c)=0.             \tag{2}
```
If $R$ is large this root is unique in the desired interval when it
exists. Indeed the derivative of $`\log(t_7/t_6)`$ is at least
```math
\frac1{2(6-c)}-\frac1{2(7-c)}-\frac{7n-p}{(7-c)(p-cn)}\gt 0,
```
since $6m\ge q$ and $`0<7n-p\le32`$. This already holds for $R\ge1000$
and $`c<0.1`$.

## 2. A sufficient finite test excluding every other solution

Assume $k\ge10^{49}$, $R\ge1000$ and that the left side of (2) is
negative at $c_-=1/(20k)$ and positive at $c_+=1/(10k)$.
For $j=1,2,3,5$ put
```math
Z_j=\frac{jp}{7}\sqrt{\frac{7-c_+}{j-c_+}},\qquad
v_j=\lfloor Z_j+0.001\rfloor,\qquad v_6=q-1,\quad v_7=p-1 .
```
Use $H_j(ja+r)=jC(a)+ar$ for $`0\le r<j`$. Our sufficient score test is
```math
M\gt \frac{k}{1000}+
     \max\big(\{C(k)\}\cup\{H_j(v_j):j=1,2,3,5,6,7\}\big).    \tag{3}
```

Take the crossing $c$ and let $s=t_7(c)/\sqrt{1-c}$ be its normalized
price. Write $Q_j=\sqrt{(j-c)/(1-c)}$, $`X_j=js/Q_j`$.
For $`j<6`$, $`X_j\le Z_j`$ by $n\ge p/7$ and monotonicity of
$(7-c)/(j-c)$. Thus $`s<k+1`$ by (3), and $`s>k`$ by the
[sampling inequality](../finite-method.md). Also $`X_6<q`$ and $`X_7<p`$
by the two strict inequalities $`6m>q,\ 7n>p`$.

Consider **any** minimizer for score at least $M$. It has normalized
cost at most $s$, score $B\ge M$ and tight-edge weights by
[finite demand records](../finite-method.md). With $\epsilon=10^{-11}$
all the hypotheses of [effective concentration](../scaling/finite-concentration.md)
hold by (3). Its integer alternative would imply
$B-C(k)\le22\epsilon k$, impossible. Thus for some
$`j\in\{2,3,5,6,7\}`$ there are $`a>k/4`$ copies of $Q_j$ and a remaining
tail of normalized mass $V\le5\cdot10^{-9}k$.

For the tail entries $y_i$ put $f(v)=\lfloor(1-c)v+c\rfloor$,
$`b_i=f(Q_j y_i)`$, $`E=\sum(Q_j y_i-b_i)`$, $v=ja+\sum b_i$.
The losses against the main entries give
$2aE\le s^2-2B\le3k+1$, so $`E<7`$.
The elementary expansions (3) and (4) of the
[effective tail argument](../stability/quantitative-tails.md)
give
```math
2j(B-H_j(v))\le E^2+(j+2E)\sum b_i,\qquad
v+E\le X_j+\frac{c(j-1)}{j-c}Q_jV .
```
Here $`\sum b_i\le Q_jV\le3V`$, so $`B<H_j(v)+10^{-6}k`$ and
$`v+E<X_j+10^{-6}`$. Consequently $`v>v_j`$ by (3).
This excludes $j=2,3,5$. In the two remaining rows it forces $v=q,p$
respectively and $`E<10^{-6}`$.

Apply Section 2 of the same tail argument. Rounding to exact labels
and splitting labels above $j$ preserves or raises the score and
cannot cost more. Any entry off its threshold saves strictly, and
splitting an oversized label saves strictly since $`c>0`$.
Minimality therefore forces the entire vector to be a partition at the
indicated index. Section 1 now gives the price and **all** the solutions.
The two sets are disjoint since each row-7 vector has a main entry
larger than every row-6 entry. The argument also works on both sides
near the crossing, taking the smaller normalized price in place of
$s$. Both bounds $`X_6<q,\ X_7<p`$ still hold and (3) is unchanged.
This proves the switch.

## 3. Matching the scores and tuning their price difference

Let
```math
L=(13+2\sqrt{42})^{2N}=A+B\sqrt{42},\qquad
              0.263\sqrt L\lt t\lt 0.2634\sqrt L                 \tag{4}
```
for positive integers $N,t$. For the selected line set
```math
\begin{aligned}
 M_0&=7C(t)+Ut+b,& P_0&=14t+2U-7,\\
 X_0&=M_0+3-3h,& Y&=M_0-3-3h,\\
 X&=AX_0+3BP_0,& P&=AP_0+14BX_0,\\
 R&=(P-2U+7)/14,& S&=(X-Y)/6+h,\qquad u=Y+3-6h .
\end{aligned}
```
These are integers since $A\equiv1\bmod 14$, $A\equiv1\bmod 6$
and $B$ is even. Indeed each multiplication by $13+2\sqrt{42}$
negates the first coefficient modulo 14 and preserves it modulo 6.
With $\gamma=\sqrt{42}/14$ we have
```math
X\pm\gamma P=L^{\pm1}(X_0\pm\gamma P_0).
```
Thus $X^2-3P^2/14$ is unchanged. Since $`X_0^2-Y^2=12(M_0-3h)`$,
and $`56M_0=P_0^2-(2U-7)^2+56b`$, we get
```math
X^2-Y^2=12\big(7C(R)+UR+b-3h\big).
```
Expanding with $X=6S+u-3$ and $Y=u-3+6h$ proves (1).

Put $r=P/\sqrt{28}=\sqrt{2M}+O(M^{-1/2})$. Uniformly in (4),
$k=r+O(1)\asymp L^2$ and $u\asymp L$. The small difference
```math
D=X-\gamma P=\frac{7t^2}{2L}+O(L^{-1/2})
```
sets the price gap. In fact
```math
p/\sqrt7=r+\sqrt7/2,\qquad
q/\sqrt6=r+\sqrt6/2+D/\sqrt6 .
```
With $\lambda=kc$ bounded, expand the two prices using
$n=p/7+O(1)$ and $m=q/6+O(\sqrt k)$. This yields
```math
t_7-t_6=\frac{\lambda}{84}
  -\frac{D-(\sqrt{42}-6)/2}{\sqrt6}+O(k^{-1/2}).
```
By (4) the value of
$84(7t^2/(2L)-(\sqrt{42}-6)/2)/\sqrt6$ lies between $0.059$
and $0.085$. Hence (2) has the required signs for all large $N$.

For $j=1,2,3,5$ require the four conditions
```math
\eta_j=\{-\sqrt j\,r-j/2\}\in(\ell_j,0.995),\qquad
   (\ell_1,\ell_2,\ell_3,\ell_5)=(0.88,0.91,0.83,0.50).        \tag{5}
```
These imply (3) for large $N$. Indeed
```math
Z_j=\sqrt j\,r+j/2+
\sqrt j\left(\frac{\sqrt7-\sqrt j}2+\frac{1/j-1/7}{20}\right)
+O(1/k).
```
The added constants are positive and below $0.866,0.897,0.808,0.465$
respectively. Thus $`v_j=\lfloor\sqrt j\,r+j/2\rfloor`$ and
```math
M-H_j(v_j)=(1-\eta_j)k/\sqrt j+O(1)\gt k/1000 .
```
For $j=1$ this uses $v_1=k$. For $j=6,7$ the corresponding gaps are
$(1-D)k/\sqrt6+O(1)$ and $k/\sqrt7+O(1)$, again sufficient.

## 4. Four simultaneous phases in the short interval

We prove that for each line, in every block of some fixed length of
sufficiently large $N$, at least one $N$ has $\gg\sqrt L$ choices of
$t$ in (4) satisfying (5). Only elementary exponential sums are needed.

Write $e(x)=\exp(2\pi\mathrm i x)$ and $`\|x\|`$ for distance to the nearest
integer. First, on an interval of $J$ consecutive integers, if
```math
\left|\sum_t e(\alpha t^2+\beta t)\right|\ge\delta J
```
for fixed $`\delta>0`$ and large $J$, then
$`\|a\alpha\|\ll_\delta J^{-2}`$ for some positive $a\ll_\delta1$.
Indeed the square is at most
```math
J+2\sum_{h=1}^{J-1}\min\big(J,1/(2\|2h\alpha\|)\big)
```
by grouping pairs by their difference. Hence $\gg_\delta J$
indices $h$ satisfy $`\|2h\alpha\|\ll_\delta1/J`$.
Two of them differ by some $q\ll_\delta1$, so
$`\theta=\|2q\alpha\|\ll_\delta1/J`$. If $\theta=0$ we are done.
One residue class modulo $q$ still contains $\gg_\delta J$ good
indices. Along that progression the phases lift to steps of size
$\theta$ over a bounded real interval. At most
$O_\delta(1+1/(J\theta))$ steps lie within $O_\delta(1/J)$ of an
integer. This gives the stated bound with $a=2q$.

Next, for fixed $\xi\notin\mathbb Q(\sqrt{42})$ and $`C>0`$, the
positive integers $N$ with
```math
\|B_N\xi\|\le C/B_N                  \tag{6}
```
have gaps tending to infinity. Here $`A_N,B_N`$ are the coefficients
in (4). Otherwise take infinitely many pairs $N,N+s$ at one fixed
positive separation $s$. Their two nearest integers to $B_i\xi$
can be written $`x A_i+y B_i`$ for $i=N,N+s$ with the same $x,y$.
The determinant is $`A_N B_{N+s}-B_N A_{N+s}=B_s`$, so both coefficients
are rational with denominators dividing $B_s$. Cramer's rule and
the errors in (6) give $`|x|+|y-\xi|=O_{s,C}(1)`$ since
$`B_{N+s}/B_N`$ is bounded. Passing to a fixed pair of coefficients
and dividing by $B_N$ gives $\xi=x\sqrt{42}+y$, a contradiction.

Now for any nonzero integer frequency vector $`v=(v_j)_{j=1,2,3,5}`$
the leading quadratic coefficient of $`\sum v_j(-\sqrt j\,r-j/2)`$
as a polynomial in $t$ is
```math
-49 B_N\sum_j v_j\sqrt{j/28}.
```
Each nonzero rational multiple of the sum lies outside
$\mathbb Q(\sqrt{42})$ by the [independence of distinct radical classes](../finite-method.md).
The four classes are $7,14,21,35$. The interval in (4) contains
$J\asymp\sqrt{B_N}$ integers. The exponential-sum bound shows that
a normalized Fourier average of absolute value at least $\delta$
forces one of finitely many conditions (6). For any finite set of
nonzero frequencies the union is still over a fixed finite number,
say $K$, of such conditions. In any sufficiently late block of $K+1$
consecutive exponents each condition occurs at most once. At some
exponent in the block all the averages are therefore below $\delta$.

To apply this to (5), center a product of the four factors
$((1+\cos(2\pi x))/2)^m$ at the center of that box on the torus.
Its mean is $\gg m^{-2}$ by integrating within $m^{-1/2}/10$ of
each center, whereas outside the box it is at most $\rho^m$ for
some fixed $`\rho<1`$. Fix $m$ large enough that this bound is below
one quarter of the mean. Apply the previous paragraph to its finitely
many nonconstant frequencies, with $\delta$ small enough to put the
average within one quarter of the mean. Since the product is bounded
by one, a positive fraction of the $t$ lie in (5).

Finally $M\asymp L^4$ and it increases strictly with $t$ at fixed $N$.
For large $Z$ take the last exponent for which the uniform upper bound
$C_0 L^4\le Z$ holds, and a good exponent within the preceding fixed
block including it. There $L\asymp Z^{1/4}$, giving the claimed
$\gg Z^{1/8}$ distinct targets.

### Degree of the switching shift

For this family (2) is irreducible over the rationals for all large
$N$. Indeed, after dividing the polynomial by $k^2$, its coefficients
converge to those of $c(6-c)(7-c)/42$. The three simple limiting
roots separate the roots into neighborhoods of $0,6,7$.
None of $0,6,7$ is a root, by the strict crossing and the positive
deficits $W_6=6m-q=5u$, $W_7=7n-p$.

Suppose a rational root $a/l$ in lowest terms persisted along a
subsequence, $`l>0`$. The integers $6l-a,7l-a$ have the same sign
and a square ratio by (2). The two numerators cannot vanish together
since $p/n\to7$, $q/m\to6$. By coprimality
$`|jl-a|=v_j^2`$ for $j=6,7$, and $`v_6,v_7`$ are coprime.
Clearing denominators in (2) gives $v_7\mid lp-an$ and $v_6\mid lq-am$,
so $`v_j\mid W_j`$ since each $v_j$ is coprime to $l$. A root tending
to zero or six would force $l$ bounded by $v_7\le32$, impossible.
At a root tending to seven put $`\Delta=|c-7|`$. Since $`|q-cm|\asymp k`$,
(2) gives $\Delta\ll(\Delta+1/k)^2$, hence $\Delta=O(k^{-2})$.
But $`l\le v_6^2+v_7^2=O(k)`$, contradicting $\Delta\ge1/l$.
This excludes any rational root, proving irreducibility.

## 5. Three exact certificates

Take $N=10$ and $t=36580568542819,36580568543197,36580568544367$
in table order. The shift in each case is specified exactly by
(2) and the isolating interval $(1/(20k),1/(10k))$.
The following code from the inverse directory checks the integer
tests and the counts using [the partition routine](longest.py).
It also verifies irreducibility by reducing (2) to a cubic with
no root modulo the indicated prime.

~~~python
from math import comb, isqrt
from sharp.longest import longest

A, B = 1, 0
for _ in range(20):
    A, B = 13*A + 84*B, 2*A + 13*B

def H(d, p):
    a, r = divmod(p, d)
    return d*comb(a, 2) + a*r

def score(d, v):
    return sum(comb(x, 2)*(i*i//d)
               + sum(x*y*(i*j//d) for j,y in enumerate(v[:i-1], 1))
               for i,x in enumerate(v, 1))

cases = [(5, 0, -2, 1, 36580568542819, 11, 7),
         (9, 4,  1, 1, 36580568543197, 10, 8),
         (10,4,  1, 0, 36580568544367,  6, 6)]
for U, ell, b, h, t, total, exact in cases:
    M0 = 7*comb(t, 2)+U*t+b
    X0, Y, P0 = M0+3-3*h, M0-3-3*h, 14*t+2*U-7
    X, P = A*X0 + 3*B*P0, A*P0 + 14*B*X0
    R, S, u = (P-2*U+7)//14, (X-Y)//6+h, Y+3-6*h
    M = 7*comb(R, 2)+U*R+b
    assert M == 6*comb(S, 2)+u*S+h*(3-u)
    p, n, q, m = 7*R+U, R+U-ell, 6*S+u, S+u
    k = (1+isqrt(8*M-7))//2
    assert k >= 10**49 and R >= 1000 and min(S, u) >= 13
    for L, sign in [(20*k, -1), (10*k, 1)]:
        assert sign*((L*p-n)**2*(6*L-1)-(L*q-m)**2*(7*L-1)) > 0
    prime = 7 if h else 3
    assert (m*m-n*n) % prime
    assert all(((p-x*n)**2*(6-x)-(q-x*m)**2*(7-x)) % prime for x in range(prime))
    for j in (1, 2, 3, 5):
        z = (isqrt(10**6*(j*p)**2*(70*k-1)//(49*(10*j*k-1)))+1)//1000
        assert 1000*(M-H(j, z)) > k
    assert 1000*(M-max(H(6, q-1), H(7, p-1), H(1, k))) > k
    scores = []
    for d, index, length in [(7, p, n), (6, q, m)]:
        for v in longest(d, index, M):
            assert sum(v) == length
            scores.append(score(d, v))
    assert min(scores) == M and (len(scores), scores.count(M)) == (total, exact)
    print(U, k, total, exact)
~~~
