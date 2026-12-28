# XXIV B. Two labels meeting the same target

Let $`\mathcal I=\{1,2,3,5,6,7\}`$,
$b_i=(\sqrt i-1)/2$, $\alpha_i=(i-1)/(2i)$,
$`(m_2,m_3,m_5,m_6,m_7)=(1,2,3,4,4)`$ and $K=\sqrt{2Y}$.
Fix $`d>e>1`$ in $\mathcal I$ and one common offset $`0\le z<m_e`$.
For each of $i=d,e$ require an integer cell
```math
\begin{gathered}
R_i\ge1,\quad U_i\ge20,\quad p_i=iR_i+U_i,\qquad
M=i\binom{R_i}{2}+R_iU_i+z,\\
H_i(p_i-1)\lt M\le H_i(p_i),\qquad
H_i(in+r)=i\binom n2+nr\quad(0\le r\lt i).
\end{gathered}                                                   \tag{1}
```
The offset is the one after grouping the exact scores of an integer
test into consecutive blocks, as in the [exact-hit rule](../inverse/sharp/exact-density.md#2-parametrizing-the-rare-targets). Define $`N_{de,z}^*(Y)`$ to count targets
$1\le M\le Y$ for which both cells exist and both labels win on
open intervals. Define $N_{de,z}^{\rm sep}$ by requiring in addition
an intervening winning label. No restriction is placed on whether
a third label can hit.

Here are the price hypotheses used in the count, so the estimate can
also be applied directly to a model of the integer cells. Set
$R_0=(1+\sqrt{1+8M})/2$. For each $`i>1`$ take the first $p_i$ with
$`H_i(p_i)\ge M`$. On $0\le\lambda\le4$ compare
```math
T_i(\lambda)=
\frac{p_i-\lambda n_i/R_0}
     {\sqrt{(1-\lambda/R_0)(i-\lambda/R_0)}}-R_0,\qquad
n_i=p_i/i+O(\sqrt{R_0}),\qquad
T_1=\lceil R_0\rceil-R_0.                                      \tag{2}
```
Only label 1 can matter later for large $R_0$. The integer prices
are increasing in $c=\lambda/R_0$, since their derivative has sign
$`p_i(i+1)-2in_i+c[(i+1)n_i-2p_i]`$, positive at both 0 and 1 by
the length estimate. At $\lambda=4$ they already exceed the
pure-ones price, by the expansion in Section 4. The bound is uniform for any fixed
choices of the lengths within (2). In the original problem these
are the regular integer prices with $\lambda=cR_0$. By the [all-target theorem](../inverse/all-targets.md) and
[uniform onset bound](04-last.md) one may discard
or change $O(K)$ exceptional targets, including the bounded initial
range, $j=1,2,k$ for $M=\binom k2+j$, the selected fixed tails and
bounded exceptions to the integer-cell rule. Such exceptions at
bounded distance from an ordinary endpoint number $O(1)$ per $k$,
since $`p_i=\sqrt i\,k+O(1)`$. All analytic estimates below are proved
directly from (1)–(2).

For $`u\in[0,d^{-1/4}]`$, $`v\in[0,e^{-1/4}]`$, set
$`Y_d=b_d+u^2`$, $`Y_e=b_e+v^2`$ and sample the other $Y_i$
independently and uniformly on $`[b_i,b_i+1/\sqrt i]`$.
Write $`P^*_{de}(u,v)`$ for the probability that both labels win on
open intervals on the lower envelope of $`Y_i+\alpha_i\lambda`$,
$\lambda\ge0$. In $P^{\rm sep}_{de}$ also require an intervening
winner. Put
```math
I^\circ_{de}=\int_0^{d^{-1/4}}\int_0^{e^{-1/4}}
       P^\circ_{de}(u,v)\,dv\,du,\qquad
\rho_{de}=\begin{cases}3/\pi^2&d,e\text{ both even},\\
                        2/\pi^2&\text{otherwise}.\end{cases}
```

**Proposition.** For either choice $`\circ=*`$ or $\circ={\rm sep}$,
```math
N^\circ_{de,z}(Y)=2\rho_{de} I^\circ_{de} K\log K+O(K).       \tag{3}
```
Thus summing over common offsets for a pair gives the factor $m_e$.
Pairs with unequal offsets together cost $O(K)$ by [Part XXV B, Section 1](25-determinant.md).
See [Part XXIV A](24-count.md) for the consequences for distinct targets.
The same estimate holds with any fixed set of allowed paths of winning
labels in addition to the two required wins, with the analogous probability
in the integral. This follows from preservation of the full path in Section 4.
The implicit constant in (3) is ineffective. The proof uses a power
saving in the shorter of two transformed lattice scales, which is
summable even as one approaches the end blocks.

## 1. Coordinates and blocks

Write $D=de$. Set $`V_i=i(R_i-1)+2U_i`$ for $i=d,e$.
Since $`R_i V_i=2(M-z)`$, the following positive integer factorization
is unique.
```math
\begin{pmatrix}R_d&R_e\\V_e&V_d\end{pmatrix}
  =\begin{pmatrix}g\\h\end{pmatrix}(a\ \ b),\qquad
(a,b)=1,\qquad t=\sqrt{abgh}=\sqrt{2(M-z)} .
```
The two integrality tests for $U_i$ are
```math
bh\equiv d(ga-1),\qquad ah\equiv e(gb-1)\pmod2.        \tag{4}
```
They force $abgh$ even. For each $M$ the index $p_i$ is determined,
and at fixed $p_i$ the score in (1) is
$`[p_i(p_i-i)-U_i(U_i-i)]/(2i)+z`$, strictly decreasing for
$U_i\ge20$. Thus the admissible factorization counts the target once.

Introduce
```math
\xi=\tfrac12\log\frac{bh}{dag},\quad
\nu=\tfrac12\log\frac{ah}{ebg},\quad
u=\sqrt{t/2}\,\xi,\quad v=\sqrt{t/2}\,\nu .
```
For $d$ this gives
$`U_d=\sqrt d\,t\sinh\xi+d/2`$, $`p_d=\sqrt d\,t\cosh\xi+d/2`$,
and similarly with $e,\nu$. Since
$H_i(p)=p(p-i)/(2i)+O(1)$ and
$`H_i(p)-H_i(p-1)=p/i+O(1)`$, (1) forces $U_i=O(\sqrt t)$.
Hence $u,v$ lie in a fixed bounded box and
```math
H_d(p_d)-M=t u^2+O(1),\qquad
p_d/\sqrt d-R_0=b_d+u^2+O(1/t)                              \tag{5}
```
with the corresponding equations for $e,v$.

Use dyadic blocks $`X\le t<2X`$, $`A\le a<2A`$. In coordinates
$(x,s,u,v)=(t/X,\log(a/A),u,v)$ the inverse map has
```math
b=a\sqrt{d/e}\,e^{\xi-\nu},\qquad
g=\frac{t e^{-\xi}}{\sqrt d\,a},\qquad
h=\frac{t\sqrt e\,e^\nu}{a},\qquad
da\,db\,dg\,dh=4X\,dx\,ds\,du\,dv .                            \tag{6}
```
The logarithms of the four integer variables have absolute Jacobian
$2$ in $(\log a,\log t,\xi,\nu)$, giving (6).
The bounds $b/a=\sqrt{d/e}+O(X^{-1/2})$ and
$h/g=\sqrt D+O(X^{-1/2})$ imply $a,g\gg X^{1/4}$ by squaring
and using the nonzero integer differences $eb^2-da^2,h^2-Dg^2$.
Thus $X^{1/4}\ll A\ll X^{3/4}$. Put
```math
B=A X^{-1/4},\qquad C=X^{3/4}/A,\qquad W=\min(B,C).
```
In particular $B^2C^2=X$, $W\ll X^{1/4}$ and $W\gg1$.

Choose positive integers $l,m$ with $l^2-Dm^2=1$ and
$l+m\sqrt D\asymp X^{1/4}$. For
$D=6,10,12,14,15,18,21,30,35,42$ one may take powers of the
respective units with coefficient pairs
$(5,2),(19,6),(7,2),(15,4),(4,1),(17,4),(55,12),(11,2),(6,1),(13,2)$.
Make the unimodular changes
```math
\binom ab=\begin{pmatrix}l&em\\dm&l\end{pmatrix}\binom{a'}{b'},
\qquad
\binom gh=\begin{pmatrix}l&m\\Dm&l\end{pmatrix}\binom{g'}{h'} . \tag{7}
```
In the scaled coordinates $(a'/B,b'/B,g'/C,h'/C)$ images of
rectangles in $(x,s,u,v)$ are uniformly bounded with uniformly
Lipschitz parametrizations of their boundary faces. Indeed the
positive eigendirections in (7) are contracted by $O(X^{-1/4})$
by the inverse matrices. The other components in (6) contain
$e^{\xi-\nu}-1$ or $e^{\xi+\nu}-1$, which along with their first
derivatives are $O(X^{-1/2})$ before the $O(X^{1/4})$ expansion.
Dividing by the indicated scales therefore bounds all first
derivatives. A cubic grid of mesh $\omega$ covers these boundaries
with total volume $O(\omega)$, by dividing each three-dimensional
parameter face into $O(\omega^{-3})$ pieces. In particular a block
contains $O(X)$ lattice points. In what follows we can assume $W$
is sufficiently large, using this crude bound for bounded $W$.

Put $L=l^2+Dm^2$, $J=2lm$. Then $L^2-DJ^2=1$,
$L\asymp X^{1/2}=BC$ and
```math
2p_d-d=dga+bh
    =L(da'g'+b'h')+J(D b'g'+d a'h').                    \tag{8}
```

## 2. A simultaneous estimate for growing frequencies

Let $`\beta=(\sqrt{i/d})_{i\in\mathcal I\setminus\{d,e\}}`$.
The six numbers $`1,1/\sqrt D,\beta_1,\ldots,\beta_4`$ are rationally
independent by their distinct square classes. This also covers
$d,e$ from $`\{2,3,6\}`$. All the coefficients belong to
$F=\mathbb Q(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$ of degree at most 16.

For all sufficiently large $L$ as in (8),
```math
\|L\,k\cdot\beta\|_{\mathbb R/\mathbb Z}\ge L^{-1/5}
         \qquad(0\lt |k|_\infty\le L^{1/100},\ k\in\mathbb Z^4). \tag{9}
```
We prove the same assertion for any $s\le4$ coefficients
$\gamma_i\in F$ such that $`1,1/\sqrt D,\gamma_1,\ldots,\gamma_s`$
are independent, and with any fixed constant multiplying the
frequency bound. Induct on $s$, with $s=0$ vacuous.

Suppose infinitely many violations, with nearest integer $N$.
Take the integer vector $`(x_i,y_i,N)=(Lk_i,Jk_i,N)`$ and the
independent algebraic forms
```math
x_i,\qquad x_i/\sqrt D-y_i,\qquad
N-\sum_i\gamma_i x_i .
```
Writing $`H=\max_i|k_i|`$, the product of their absolute values is
$\ll H^{2s}L^{-1/5}\ll L^{-3/25}$, since
$`|L/\sqrt D-J|\ll1/L`$. The vector has height $O(L^{101/100})$.
We use [Schmidt's subspace theorem, in the form stated in Part XI](11-counting.md).
For independent algebraic forms in as many variables as there are
forms, integer points with product smaller than a fixed negative
power of their maximum norm lie in finitely many proper rational
subspaces. Therefore a fixed nontrivial integral relation
$`\sum_i(A_i x_i+B_i y_i)+C_0N=0`$ holds along an infinite subsequence.

Divide by $L$ and use the bounds on both errors to obtain
```math
\left|\sum_i k_i(A_i+B_i/\sqrt D+C_0\gamma_i)\right|
       \ll H/L^2+L^{-6/5}.
```
If nonzero the left side is $\gg H^{-15}$ by clearing a fixed
denominator and bounding the other conjugates in the field norm.
It thus vanishes exactly for large $L$. Independence and $k\ne0$
force $C_0=0$ and $`\sum_i A_i k_i=\sum_i B_i k_i=0`$.
These impose a fixed proper rational subspace on $k$. Express its
integer points in a fixed integral lattice basis. The new coordinates
have size $O(H)$, and the new coefficients, obtained by pairing
$\gamma$ with these basis vectors, remain independent together with
$1,1/\sqrt D$. The induction hypothesis contradicts the infinite
subsequence. This proves (9), including the dimension reduction
when an exceptional subspace occurs.

## 3. A quantitative box estimate

Set $\tau=1/1000$. Let $1\le q\le W^\tau$ be integral. In addition
to (4) and coprimality, allow any chosen subset of residue classes
of $(a,b,g,h)$ modulo $q$. Define $\rho$ as the corresponding
natural density in the four integer variables with all these
conditions imposed. In particular without extra residue restrictions
it is $\rho_{de}$. Indeed modulo two the number of quadruples
satisfying (4) and $(a,b)\ne(0,0)$ is six for $d,e$ both even and
four otherwise. The odd-prime product is
$`\prod_{p>2}(1-p^{-2})=8/\pi^2`$.

For each rectangle $\mathcal R$ in the bounded $(x,s,u,v)$ domain
and each box $\mathcal T$ in the four-dimensional unit torus,
uniformly in the residue restrictions,
```math
\#\{(x,s,u,v)\in\mathcal R,\ \theta\in\mathcal T\}
     =4X\rho\,|\mathcal R|\,|\mathcal T|+O(X W^{-\tau/3}),
\qquad \theta=\frac{p_d}{q}\beta\bmod1 .                      \tag{10}
```
Here and below the count is over integer quadruples with the
conditions just specified. The proof in this section works for
boxes without any lower bound on their side lengths.

Use Möbius inversion on $(a,b)=(a',b')$, truncating the divisor
at $W^\tau$. For nonzero $(a',b')$ the number of terms discarded,
including multiplicity, is
```math
\ll C^2\sum_{W^\tau\lt n\ll B}(1+B/n)^2\ll XW^{-\tau}.
```
The analogous continuous density tail is $O(W^{-\tau})$ by
$`\sum_{n>W^\tau} n^{-2}`$. For a retained divisor $n$ all conditions
amount to a union of classes modulo $m_0=\operatorname{lcm}(2,q,n) \le2W^{2\tau}$. The fraction of these classes is at most $n^{-2}$
by divisibility of $a,b$ and unimodularity. The classes can be
imposed directly in the transformed coordinates.

Use a grid of mesh $W^{-\tau}$ in the four scaled coordinates of
Section 1. On each complete grid cube in one residue class, the
integer variables run over four progressions of common step $m_0$.
The two lengths in $a',b'$ are comparable to $B W^{-\tau}/m_0$,
the two in $g',h'$ to $C W^{-\tau}/m_0$. Ordinary counting therefore
has relative error $O(W^{-1+3\tau})$. Cubes meeting the boundary
of the transformed rectangle have total volume $O(W^{-\tau})$
and are bounded using just this ordinary count.

Consider a nonzero Fourier mode $k$ of $\theta$ with
$`|k|_\infty\le W^\tau`$. Fix $a',g'$ and use the two progressions
in $b',h'$. For $H_0=\lfloor W^\tau\rfloor$, shift along the
shorter scale, which is $b'$ if $B\le C$ and $h'$ otherwise.
Write $S,T$ for the progression lengths on the shorter and longer
scales. The squared modulus of the normalized exponential sum is
```math
\ll H_0^{-1}+H_0/S+
 \max_{1\le j\lt H_0}
  \frac{1}{T\,\|j m_0^2 L\,k\cdot\beta/(2q)\|_{\mathbb R/\mathbb Z}} .
                                                                   \tag{11}
```
Indeed average over $H_0$ shifts of the short progression, losing
$O(H_0/S)$ at the ends, and apply Cauchy–Schwarz over the original
pair of variables. Upon expanding the square, equal shifts cost
$1/H_0$. A difference of $j$ steps gives a geometric progression
on the long variable by (8), with precisely the frequency in (11).

Since $W\ll L^{1/2}$, the integer vector $j m_0^2 k$ has norm
$`\ll W^{6\tau}<L^{1/100}`$. By (9) the distance in (11) is at least
$L^{-1/5}/(2q)\ge L^{-1/4}$ for large $W$. Also
$S\gg W^{1-3\tau}$ and $T\gg L^{1/2}W^{-3\tau}$. Thus (11) is
$O(W^{-\tau})$, uniformly in all the progressions. The normalized
Fourier averages on each complete cube are $O(W^{-\tau/2})$.

For completeness, convolve the indicator of a torus box enlarged
or shrunk by $H_0^{-1/2}$ in each coordinate with the product of
the four Fejér kernels
```math
F_{H_0}(t)=H_0^{-1}\left|\sum_{j=0}^{H_0-1}e^{2\pi ijt}\right|^2 .
```
Each kernel has mass one and mass $O(H_0^{-1/2})$ outside that
distance from zero by the geometric series bound. Adding or
subtracting $O(H_0^{-1/2})$ therefore gives a majorant or minorant.
The coefficient sums in absolute value are $O((1+\log H_0)^4)$
by the interval Fourier coefficient bound $`O(1/(1+|j|))`$.
This proves box discrepancy $O(W^{-\tau/3})$ on a complete cube
in one class. Summing over cubes and allowed classes, then using
$`\sum_n n^{-2}<\infty`$ and (6), proves (10).

## 4. From boxes to the two winning events

Take $\eta=\tau/50$, $\omega=W^{-\eta}$. The application to (3)
only requires $q=1$. We explain the same argument for $q\le W^\eta$
to allow additional tests on the other indices modulo $q$.
Split $q\theta=j+\psi$, $`j\in\{0,\ldots,q-1\}^4`$ and
$`\psi\in[0,1)^4`$. For $`i\notin\{d,e\}`$ let
```math
r_i=\psi_i+\sqrt i\,(b_i-b_d-u^2).
```
Indeed, by (5), $`\sqrt i(R_0+b_i)`$ equals $`j_i+r_i+O(1/X)`$
modulo $q$. Except within $O(1/X)$ of integer boundaries, the
selected index $p_i$ is $`\lceil\sqrt i(R_0+b_i)\rceil`$,
by $H_i(p)=p(p-i)/(2i)+O(1)$. This includes $`p_1=\lceil R_0\rceil`$.
Consequently its residue modulo $q$ is
$`j_i+\lceil r_i\rceil`$ and its intercept up to $O(1/X)$ is
```math
Y_i=b_i+(\lceil r_i\rceil-r_i)/\sqrt i.
```
Under uniform measure on $\psi$ these intercepts are independent
uniforms on the stated intervals, conditionally on $u,v$. Uniform
$j$ gives independent uniform index residues, independently of
the intercepts. The other two intercepts are given by (5).

Partition $(x,s,u,v,\psi)$ into boxes of side at most $\omega$
using $O(\omega^{-8})$ boxes per $j$. For fixed $j$ the $\psi$
intervals pull back to intervals in $\theta$, so adding the errors
from (10) costs at most
```math
O(X q^4\omega^{-8} W^{-\tau/3})=O(X W^{-\eta}).         \tag{12}
```
We check that the boxes where the winning tests can be ambiguous
have total continuous measure $O(\omega)$, with the normalized
uniform average over $j$.

* In (1), $U_d\ge20$ and the index inequalities agree with
  $`0<u<d^{-1/4}`$ outside $O(X^{-1/2})$ neighborhoods of the
  endpoints by (5) and the formula for $U_d$. The same holds for
  $e,v$. Boxes near these endpoints or near any integer boundary
  for $r_i$ have total measure $O(\omega)$. For the latter, use
  the unit derivative in $\psi_i$ and the bounded range of $r_i$.
* For the limiting lines, consider all their pairwise intersection
  parameters and the endpoints $0,4$. Exclude boxes on which two
  different entries in this list come within a fixed large multiple
  of $\omega$. Away from the preceding integer boundaries the
  parameters are uniformly Lipschitz. A difference involving an
  external intercept has a nonzero constant derivative in some
  $\psi_i$. This follows directly from the distinct slopes, even
  when two pairs share an index. Thus such boxes have measure
  $O(\omega)$. The only remaining tests involving a crossing are
  for the pair $d,e$ against $z'=0$ or $4$, namely
  $`b_d-b_e+u^2-v^2+(\alpha_d-\alpha_e)z'`$ near zero. In these
  strips $`|v|`$ is bounded below by a positive constant since
  $`b_d>b_e`$, giving the same bound.

On every remaining box all ceiling decisions and the order of
crossings are fixed. The Taylor expansion of (2) on $`[0,4]`$ gives
```math
T_i(\lambda)=Y_i+\alpha_i\lambda+O(X^{-1/2}),\qquad
T_i'(\lambda)=\alpha_i+O(X^{-1/2}).
```
Here the prime denotes differentiation in $\lambda$. The expansion
uses $`p_i/\sqrt i=R_0+O(1)`$ and the length bound in (2).
As $X^{-1/2}=o(\omega)$ and the slopes have a fixed positive
minimum separation, the actual crossings inside the interval are
unique and move by $O(X^{-1/2})$. No other crossing enters from
outside. Hence the path is the same, preserving both the unrestricted
pair test and the test with an intervening winner. At $\lambda=4$
every limiting line of label $`i>1`$ exceeds 1, so the same list
suffices for the half-line. The exceptional boxes cost
$O(X\omega)$ by their continuous measure and (12), including any
ties exactly on their boundaries.

With $q=1$ and no additional residue conditions the resulting count
per full block is therefore
```math
4 X(\log 2)\rho_{de} I^\circ_{de}
       + O(XW^{-\eta}).                             \tag{13}
```
For bounded $W$ this error follows from the crude block bound.

## 5. Summable errors

In one $t$ range $`X\le t<2X`$, take all dyadic $A$ in
$`[X^{1/4},X^{3/4}]`$. Only $O(1)$ further end blocks can contribute,
each costing $O(X)$ by Section 1. There are
$\frac12\log_2 X+O(1)$ included blocks. Since $B$ doubles and $C$
halves at each step,
```math
\sum_A \min(B,C)^{-\eta}=O_\eta(1).
```
Thus (13) sums to $`2\rho_{de} I^\circ_{de} X\log X+O(X)`$.
Taking successive $X=K/2,K/4,\ldots$ gives
$\sum X=K+O(1)$ and $\sum X\log X=K\log K+O(K)$ down to a fixed
initial scale. Replacing $`t<K`$ by $M\le Y$ changes only boundedly
many targets since $M=t^2/2+z$. This proves (3) without removing
any targets with a third exact integer label.

## 6. Computing the two probabilities

Write $L_i=1/\sqrt i$ and let $`P^{\rm adj}_{de}=P^*_{de}-P^{\rm sep}_{de}`$
denote the probability that $e$ follows $d$ immediately.
For a lower-dimensional integral, let
$`F_i(y)=[(b_i+L_i-y)/L_i]_0^1`$, where brackets truncate to $`[0,1]`$.
For fixed $`y=Y_d,w=Y_e`$ the probability vanishes if $y\ge w$.
Otherwise define
```math
z_0=\frac{w-y}{\alpha_d-\alpha_e},\quad
A=\max\left(\{0\}\cup
 \left\{\frac{y-Y_i}{\alpha_i-\alpha_d}:i\gt d\right\}\right),\quad
B=\min_{i\lt e}\frac{Y_i-w}{\alpha_e-\alpha_i} .
```
The independent variables $A,B$ have, for $z\ge0$, distributions
```math
\Pr(A\le z)=\prod_{i\gt d}F_i(y-(\alpha_i-\alpha_d)z),\qquad
\Pr(B\gt z)=\prod_{i\lt e}F_i(w+(\alpha_e-\alpha_i)z).
```
Keep the atom of $A$ at zero. For $`e<i<d`$ write
$`H_i(z)=y+(\alpha_d-\alpha_i)z`$ and
$`J_i(z)=w-(\alpha_i-\alpha_e)z`$. Then $P^{\rm sep}_{de}$ is the expectation of
```math
\mathbf1_{\{A\lt z_0\lt B\}}
\left(\prod_{e\lt i\lt d} F_i(\max(H_i(A),J_i(B)))
      -\prod_{e\lt i\lt d} F_i(H_i(z_0))\right).                     \tag{14}
```
Indeed $d$ can first clear the higher labels at $A$, and $e$ clears
the lower labels until $B$. The intermediate labels must allow both
wins. They prevent a direct transition exactly when at least one
is cheaper at $z_0$. Events of equality have measure zero.

For $`P^*_{de}`$ drop the subtracted term. For $P^{\rm adj}_{de}$ keep
only the subtracted product with a positive sign, or just use
```math
P^{\rm adj}_{de}=\mathbf1_{\{y\lt w\}}
          \prod_{i\ne d,e} F_i(y+(\alpha_d-\alpha_i)z_0).
```
The atom at $A=0$ is the product of the higher-label factors at
zero. The variable $B$ is continuous because label 1 is among
its defining labels.
