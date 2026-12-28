# Transferring a square-root-2 price to positive shifts

Let $g(m)$ be the ordinary minimum sum for score at least $m$, with
$g(0)=0$. Use the [52-family formula including the exception at 213](../../../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md).
This is the only previous extremal result used here. In particular the
argument does not require a classification of ordinary optimizers.

For $`0<c<1`$ write $\delta=c/(1-c)$, $q=\sqrt{2+\delta}$ and
$f(v)=\lfloor(1-c)v+c\rfloor$. Coordinates in this note are normalized,
so the original minimum sum is $\sqrt{1-c}$ times the normalized one.

## 1. A transfer test

Take integers $n\ge2$, $1\le\ell\le 2n$ and put
```math
M=n(n+\ell-1),\qquad p=2n+\ell,\qquad t=p/\sqrt2 .
```
Suppose $g(M)=t$. Fix $`0<e\le 1/(5n)`$ and set
```math
Q=\sqrt{2+e},\qquad T=nQ+\ell/Q,\qquad
z=\frac Q{\sqrt2}\sqrt{1+\frac{3}{5(n-1)}} .
```
Check the following ordinary prices for integers $1\le b\le M$ with
$`b<z(T-z)`$.
```math
g(M-b)\gt T-\max\left\{1,\frac{T-\sqrt{T^2-4b}}2\right\} . \tag{1}
```
A simpler sufficient test is $`g(M-B)>T-1`$ for the largest such $B$.

**Theorem.** If (1) holds, then for every $`0<\delta\le e`$ the unique
minimizer up to permutation and zero padding is
```math
(q^{[n]},(1/q)^{[\ell]}) .
```
Its normalized price is $nq+\ell/q$ and its score is exactly $M$.
Thus the same test covers the entire interval $`0<c\le e/(1+e)`$.
The target may lie strictly inside an ordinary plateau.

For example $g(24)=g(25)=11/\sqrt2$. Taking $(n,\ell)=(4,3)$ and
$(5,1)$ respectively gives distinct prices $4q+3/q$ and $5q+1/q$
throughout $`0<c\le1/26`$. The ordinary tie opens by exactly $\delta/q$.

### Deletion and contraction

Consider any positive vector of score at least $M$ and sum at most
$nq+\ell/q\le T$. The last inequality follows by monotonicity since
$\ell\le2n$. Isolated zero-score entries may be discarded during the
argument. The final equality in the budget will exclude them.

There is no entry $y$ in $`[1,z)`$. Indeed, let $b$ be the score incident
to this entry, capped at $M$. Then $`1\le b\le y(T-y)<z(T-z)`$, using
$`z<Q\le T/2`$ and $f(v)\le v$. The remaining entries have ordinary score
at least $M-b$ and sum at most $T-y$, contradicting (1).

Call entries below 1 low and the others high. Let $Z$ be the total low
mass. Write the $h$ high entries as $qu_i$, with $`U=\sum_i u_i`$.
Every high product $v$ is at least $q^2/2$, so
```math
f(v)\le 2v/q^2 .
```
This follows from $f(v)\le1$ below $q^2$ and
$(1-c)v+c\le 2v/q^2$ above it. Multiply all high entries by $\sqrt2/q$
and all low entries by $q/\sqrt2$. The ordinary score of the result is
at least the original shifted score. By $g(M)=t$ and the budget,
```math
2n+\ell\le 2U+qZ,\qquad q^2 U+q Z\le q^2 n+\ell .
```
Since $`\delta>0`$, it follows that $\rho=n-U\ge0$.

### A loss estimate forcing equality

Define
```math
D=\sum_i u_i(u_i-1)+\sum_{i\lt j}\left(2u_i u_j-f(q^2u_i u_j)\right).
```
The pair terms are nonnegative. Low pairs score zero, and the mixed
score is at most $qUZ$. Thus
```math
M\le U^2-U-D+qUZ,\qquad
D\le \rho(1-\ell+\delta U-\rho)\le\rho(0.2-\rho)\le0.01 .
\tag{2}
```

We first show $h-1\ge3(n-1)/4$. Suppose $`h<n`$. If $U\ge h$, then
$D\ge U(U-h)/h\ge0$, forcing $\rho\le0.2$ and hence $U-h\ge0.8$,
contrary to (2). So $`U<h`$ and $`\rho>n-h\ge1`$. Since $u_i\ge1/\sqrt2$,
each diagonal term is at least $`-(\sqrt2-1)/2>-0.21`$. It follows that
```math
0.21h\gt 0.8(n-h)^2 ,
```
giving $`h>3(n-h)`$, as required by integrality.

Match as many small entries $`u<1`$ as possible to distinct large entries
$v\ge1$. Each match has nonnegative total contribution from its two
diagonal terms and their pair. In fact, if $uv\ge1$, the two diagonal
terms have nonnegative sum since $u+v\ge2$. If $`uv<1`$, the pair term
is $2uv-1\ge\sqrt2-1$, giving a net contribution above $0.20$.

Let $m$ be the number of small entries. If $`r=2m-h>0`$ remain unmatched,
use all small-small pairs as well. Each contributes at least
$3/(5(n-1))$ by the choice of $z$. Since
$m(m-1)-(h-1)r=(h-m)(h-m-1)\ge0$,
```math
D\ge -0.21r+\frac{3m(m-1)}{10(n-1)}
\ge (-0.21+0.225)r\gt 0.01 ,
```
a contradiction. Thus every small entry is matched, and (2) forces
$uv\ge1$ in every match. Consequently $U\ge h$. The preceding argument
excluded this when $`h<n`$, so $h=n=U$. Each match would then have sum
two and product at least one, forcing both members to equal one. Hence
all high entries equal $q$.

Now $qZ=\ell$ and equality is necessary in the mixed-score bound.
For $`c>0`$ the only positive $v$ with $f(v)=v$ is $1$. Thus all low
entries equal $1/q$, proving the theorem.

## 2. An explicit infinite family

No individual queries are needed if
```math
n\ge128,\qquad 1\le\ell\le\sqrt n/2,\qquad
0.4\le\{t\}\le0.9,\qquad e=1/(5n) .
\tag{3}
```
Here $T\le t+0.071$, $z\le1+0.36/n$ and $`t<1.45n`$ by direct substitution.
Thus $`B<z(T-z)<t`$. Put $B_0=0$, $B_1=B$. For $j=0,1$,
```math
M-B_j\ge t^2/2-t/\sqrt2-\ell(\ell-2)/4-jt
\gt  t^2/2-(0.753+j)t ,
```
using $\ell^2/4\le n/16$.

The ordinary formula bounds the score at sum $x$ by
$`3+\max_d H_d(\lfloor\sqrt d\,x\rfloor)`$ for $d=1,2,3,5,6,7$, where
```math
H_d(b)=d\binom a2+ar\le b^2/(2d)-b/2+d/8,\qquad b=da+r,\quad 0\le r\lt d .
```
Take $`x<t`$ for $j=0$ and $x=T-1$ for $j=1$. The integer arguments for
$d=1,2$ are at most $t-0.4-j$ and $p-1-j$, respectively. For $d\ge3$
use $x\le t-0.929j$. Substitution in the quadratic bound gives in all
cases an upper bound, including the extra 3, of
```math
t^2/2-(0.866+0.929j)t+6 .
```
Here one can substitute the displayed upper bounds for the arguments
by convexity, since the quadratic at zero is smaller. This is strictly
below $M-B_j$ since $t\ge128\sqrt2$. The case $j=0$ proves $g(M)=t$
using the construction at zero. The case $j=1$ gives the simpler
deletion test.

For each fixed $\ell$ at least one of any three consecutive $n$ satisfies
the phase condition, since the three points spaced by $\sqrt2$ modulo one
have maximum circular gap below $1/2$. Distinct admissible pairs give
distinct targets since $g(M)$ determines $p$, and $n(p-n-1)$ increases
strictly for integers $n\le(p-1)/2$. Taking $n$ between $\sqrt X/3$ and
$\sqrt X/2$ and $1\le\ell\le X^{1/4}/4$ shows that at least a constant
times $X^{3/4}$ targets up to $X$ satisfy (3) for all sufficiently large
$X$. None is triangular, since its ordinary price is irrational.

## 3. Small targets

The following counts include every distinct $M$ of the indicated form
with $g(M)=t$, $n\ge2$, $1\le\ell\le2n$. The last three columns count
those certified by (1), using rational lower bounds for the ordinary
prices. A failed test gives no conclusion.

| Upper bound on $M$ | Eligible | $e=1/(50n)$ | $e=1/(10n)$ | $e=1/(5n)$ |
|---:|---:|---:|---:|---:|
| 381 | 53 | 50 | 48 | 44 |
| 5000 | 396 | 356 | 334 | 310 |

The following Python code runs at the project root. Its variables $t,z$
inside the test store $T^2,z^2$, respectively. For $g\ge0$ the condition
$`g>(T+\sqrt{T^2-4b})/2`$ is equivalent to $`2g>T`$ and $`g^2+b>gT`$.

~~~python
from fractions import Fraction as F
from math import isqrt
from lab.math_ai.theory.prices import query

N, K = 5000, 10**12
P = [()] * (N+1)
i = 1
while i <= N:
    a, b, v, _ = query(i)
    P[i:b+1] = [v] * (b-i+1)
    i = b+1

def root_down(d, r):
    return F(isqrt(d * (r.numerator*K)**2 // r.denominator**2), K)

G = [sum((root_down(d, r) for d, r in v), F(0)) for v in P]

def passes(n, l, e):
    m = n*(n+l-1)
    t = (2*n+l+n*e)**2/(2+e)
    z = (1+e/2)*(1+F(3, 5*(n-1)))
    for b in range(1, m+1):
        if (b+z)**2 >= z*t:
            break
        g = G[m-b]
        if (g+1)**2 > t:
            continue
        if 4*g*g <= t or (g*g+b)**2 <= g*g*t:
            return False
    return True

for cap in (381, 5000):
    for level in (50, 10, 5):
        A, B = set(), set()
        for n in range(2, isqrt(cap)+1):
            for l in range(1, 2*n+1):
                m = n*(n+l-1)
                if m <= cap and P[m] == ((2, F(2*n+l,2)),):
                    A.add(m)
                    if passes(n,l,F(1,level*n)):
                        B.add(m)
        print(cap,level,len(A),len(B))
~~~

## 4. A positive proportion of targets and a strict overshoot

Keep the notation of Section 1, but now take
```math
n\ge400,\quad 1\le\ell\le\sqrt n/2,\quad 0\le j\lt \ell,\quad
M=n(n+\ell-1)-j,\quad e=1/(5n).
```
The following alternative test uses $z=1.02$ in place of the old cutoff.
Suppose $g(M)=t$ and (1) holds with this new $z$. Then for
$`0<\delta\le e`$ the **unique** normalized minimizer is still
$`(q^{[n]},(1/q)^{[\ell]})`$. It scores $M+j$.

In particular these hypotheses hold whenever $`0.4\le\{t\}\le0.9`$.
To see this, take $B_0=0$ and $B_1$ the largest integer below
$1.02(T-1.02)$, so $`B_1<1.02t`$. Now
$\ell(\ell-2)/4+j\le n/16+\sqrt n/4\le0.075n$. For $r=0,1$ this gives
```math
M-B_r\gt t^2/2-(0.761+1.02r)t .
```
The upper bounds in Section 2 for the ordinary score at $`x<t`$ and
$x=T-1$ are still strictly smaller since $`0.014t>6`$.

### Proof of the alternative test

Take a minimizer, whose existence and nonnegative tight-edge weights
follow from the [finite minimization argument](../finite-method.md).
Apply deletion and contraction as in Section 1, so $U\le n$ and
$Z/q\le\rho+\ell/q^2$. Include the mixed loss in $D$ by writing
```math
D'=D+qUZ-\text{mixed score}\le j+\rho(0.2-\rho)\le j+0.01 .
```
Let $W$ be the sum of the $u_i$ outside $`[1,1.2)`$ and let $m$
count those below one. A pair of the latter contributes at least
$2(1.02)^2/q^2-1\ge0.04$. A term with $u_i\ge1.2$ contributes at
least $0.2u_i$ on the diagonal. Hence
```math
D'\ge0.2(W-m)-0.21m+0.02m(m-1)\ge0.2W-2.32.
```
Using $`j<\sqrt n/2`$ gives
```math
W\le 5(j+2.33)\lt 0.16n,\qquad
\rho\le0.1+\sqrt{j+2.33}\lt 0.01n.
```
No entry with $`1<u_i<1.2`$ has a tight edge to an entry with
$`1\le u_i<1.2`$, since $`1.44q^2<3+2\delta`$. The weights thus bound
the sum of the $u_i$ in the open interval by $W+Z/q$. The number $N$
of exact copies of $q$ is at least
```math
U-2W-Z/q\ge n-2\rho-2W-\ell/2\gt 0.64n.
```

For entries $y_i$ remaining after removing these copies, put
$`b_i=f(qy_i)`$, $`E=\sum_i(qy_i-b_i)`$. In $NE$ the high interactions
contribute their pair terms from $D'$ plus $N\delta(U-N)$, and the
low interactions are included in the mixed loss. Since only the $m$
small diagonal terms can be negative,
```math
E\le \frac{j+0.01+0.21m}{N}+\delta(U-N)\lt 0.2 ,
```
using $m\le\sqrt2 W$. We can now use the label-splitting calculation
in [Section 1 of the two-value proof](../two-value-cutoff.md).
Only $`E<1/3`$ is needed in that calculation. Replacing each label
$b_i=2a+r$, $r=0,1$, by $a$ copies of $q$ and $r$ copies of $1/q$
does not decrease the score. The cost multiplied by $q$ becomes
$b_i+a\delta$, strictly below $qy_i$ for $b_i\ge3$ because
$`qy_i\ge b_i+(b_i-1)\delta`$. Thus minimality forces every positive
entry to be $q$ or $1/q$, since any slack for labels $0,1,2$ would
also save cost.

For multiplicities $a,b$ of these two values, contraction and the
budget give
```math
p\le 2a+b\le p+\delta(n-a)\lt p+1 .
```
Therefore $2a+b=p$ and $a\le n$. For $a\le n-1$ the score
$a(p-a-1)$ is at most $`n(n+\ell-1)-\ell<M`$. This proves uniqueness.

### Counting the targets

For every sufficiently large $X$, at least a constant times $X$ targets
$M\le X$ have **no exact-score minimizer**, simultaneously for every
$`0<\delta\le2/(5\sqrt X)`$. Indeed, take
```math
\sqrt X/3\le n\le\sqrt X/2,\qquad
X^{1/4}/8\le\ell\le X^{1/4}/4,\qquad 1\le j\lt \ell
```
and keep the phase condition as in Section 2. For each $\ell$ at least
one in every three consecutive $n$ works. These targets are distinct
since $g(M)$ determines $p$, and at fixed $p$ the intervals
$`((n-1)(p-n),n(p-n-1)]`$ are disjoint. The unique minimizer in every
case has score strictly above the target.
