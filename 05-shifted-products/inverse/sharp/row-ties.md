# No three of the seven row prices coincide for large targets

For a positive integer target $M$ work in original units.
Write $`C(k)<M\le C(k+1)`$, $C(k)=\binom k2$,
and assume $`0<c<1`$, $ck\le4$. Use the seven candidate prices in the
[fixed-target construction](../seven-rows.md), omitting row 4 when it
is unavailable.

**Theorem.** For all sufficiently large $k$, uniformly in $c$, no
three distinct rows have the same price, even above the lower envelope.
This includes every positive-offset tail, both early stable jumps and
the all-ones price. Hence every change of the winning row is a switch
between two labels, with no third label present only at the tie.
Every pair occurs at infinitely many switches, by prescribing adjacent
labels in the positive-density paths of the seven-row theorem.
Among targets $M\le X$, the number admitting a rational switch is
of order $\sqrt X$. Section 4 gives an infinite family of examples.
For a single prescribed shift Section 5 gives a sharp uniform bound
and constructions at both rational and quadratic irrational shifts.

The proof in this note gives a qualitative cutoff. Its rational
argument uses Schmidt's Subspace Theorem. The later
[rational](rational-small.md) and [irrational](irrational-small.md)
proofs give the explicit cutoff $k\ge10^4$ by elementary estimates
and finite arithmetic. All these arguments concern row labels.
The [inverse menu](../cert/inverse-menu.md) may supply several tied
lists within one row.

## 1. The possible price formulas

Use a variable $s$ for the shift and abbreviate $r_i=\sqrt{i-s}$.
For each target the lists are chosen at $s=c$. When conjugating their
prices we keep all multiplicities fixed. The formulas below list
**all** possibilities, with $m$ main entries in the fixed-tail rows.
In row 1 use normalized ones, each of original size $r_1$.

| Label | Type | Original price $t_i(s)$ |
|---|---|---|
| $1$ | pure | $(k+1)r_1$ |
| $1$ | $T,V$ | $`(k-5)r_1+2r_5+r_3^2/r_5`$, or $`(k-8)r_1+4r_5`$ |
| $2,3,5,6,7$ | integer | $`(p_i-sn_i)/r_i=n_i r_i-W_i/r_i`$ |
| $2$ | $A$ | $`m r_2+a r_5+b r_2^2/r_5`$, $a=3,4,5,6$, $b=\mathbf1_{a\le4}$ |
| $3,4,5,6$ | reciprocal | $`m r_i+a r_{i-1}^2/r_i+j r_i r_1^2/r_{i-1}^2`$ |
| $3$ | $G$ | $`m r_3+r_1r_2r_3(1/r_1^2+2/r_2^2+1/r_3^2)`$ |
| $5$ | $E$ | $`m r_5+a r_2+b r_2^2/r_5`$, $a=3,4$, $b=0,1$ |

The reciprocal type has $a$ highs and $j=1,2$ lows as in the
[fixed-tail table](../stability/uniform-catalogue.md). For an integer
list the entries are $(h-c)/\sqrt{i-c}$, $1\le h\le i$. Here $p_i$
is the actual sum of the labels $h$, $n_i$ is the length, and
$`W_i=i n_i-p_i`$. In particular $p_i$ may be one below the first index
whose baseline reaches $M$.

Every fixed tail in a row $`i>1`$ has bounded size. Its main count
satisfies
```math
i m+b_i^*=i/2+\sqrt{2iM}+O(k^{-1}),\qquad
b_i^*=\sum_{y\ {\rm in\ tail}}\lfloor r_i(c)y+c\rfloor ,
\tag{1}
```
where $y$ is in original units. Indeed its index $`p=i m+b_i^*`$ has
$M=H_i(p)+O(1)=p(p-i)/(2i)+O(1)$ by the choice of a positive offset
in the inverse table. Thus $m=k/\sqrt i+O(1)$.

For integer rows we have
```math
p_i=\sqrt i\,k+O(1),\quad 0\lt W_i=O(\sqrt k),\quad
n_i=k/\sqrt i+O(\sqrt k). \tag{2}
```
Indeed the empty profile at the first baseline index costs $k+O(1)$,
so $`p_i\le\sqrt i\,k+O(1)`$ since $`n_i\le p_i`$ and $ck\le4$. For the
38 profiles the nonunit residual word has bounded size. With $\nu$
the sum of all labels below $i$, the score is
```math
\frac{p_i(p_i-i)-\nu(\nu-i)}{2i}+O(1).
```
Reaching $M$ gives the reverse bound on $p_i$ and $\nu=O(\sqrt k)$.
Consequently $W_i=(i-1)\nu+O(1)$. There are main entries. Replacing
one by $i$ unit labels loses $\nu$ points and saves
$`c(i-1)/\sqrt{i-c}>0`$. The same word with this extra padding is
allowed, so the excess over $M$ is less than $\nu$. This also proves
$`W_i>0`$.

Put $R=(1+\sqrt{1+8M})/2$, $\beta_i=(\sqrt i-1)/2$ and
$\alpha_i=(1-1/i)/2$. The score estimate with excess $O(\sqrt k)$ gives
$`p_i/\sqrt i=R+\beta_i+\nu^2/(2ik)+o(1)`$ by expanding the square.
Thus in normalized units
```math
\frac{t_i(c)}{\sqrt{1-c}}
=R+\beta_i+\alpha_i ck+
\frac{W_i^2}{2i(i-1)^2k}+o(1) \tag{3}
```
for an integer row. For a fixed tail in row $`i>1`$ the last fraction
is replaced by its constant offset
$`\sum y(0)-b_i^*/\sqrt i`$, using (1). In particular this offset is
$j/((i-1)\sqrt i)$ for a reciprocal tail and $(7\sqrt2-9)/\sqrt3$
for $G$.

In what follows suppose triples occur along a sequence $k\to\infty$,
passing to fixed row labels and tail types and to convergent bounded
parameters whenever needed.

## 2. Rational shifts

Write $c=A/B$ in lowest terms and $D_i=Bi-A$. Thus $B\ge k/4$,
$\gcd(B,D_i)=1$ and
```math
\gcd(D_i,D_l)\mid |i-l|\qquad(i\ne l).
\tag{4}
```

All three principal $D_i$ have the same square class over $\mathbb Q$.
Indeed, each price is a positive sum of one or two rational multiples
of square roots, with principal term of order $k$ and any second term
bounded. Distinct squarefree radicals are linearly independent over
$\mathbb Q$, so the principal classes must agree. In fact every term
belongs to this class. Otherwise all three rows would have two classes,
hence labels among $1,2,3,5$, with row 3 using $G$ if present. If 5 is
present, at least one of 1 and 2 is present and its secondary term has
class 5 already. Without 5 the labels are $1,2,3$, so $`D_1D_2D_3`$
has the principal class too. Both alternatives contradict two classes.

Write $`D_i=g x_i^2`$ for the common squarefree part $g$ and positive
integers $x_i$. Here $g$ is bounded by (4), and $x_i\asymp\sqrt B$.
Use this notation also for every individual radical in the same
class. Multiply the common price by $\sqrt{B/g}$, so that each such
$r_i$ becomes $x_i$.

### Bounding the denominator

The possible indices of factors in the denominators of the resulting
rational prices are as follows. An index $l$ means a divisor of $D_l$.
The extra factor $g$ is bounded.

| Type | Indices |
|---|---|
| pure, $V$, $A$ or $E$ with $b=0$ | none |
| integer $i$ | $i$ |
| reciprocal $i$ | $i-1,i$ |
| $G$ | $1,2,3$ |
| $T$, $A$ or $E$ with $b=1$ | $5$ |

For $G$ use $`x_3\sqrt{D_1D_2}(1/D_1+2/D_2+1/D_3)`$ for its tail.
Here $`\sqrt{D_1D_2}`$ is integral since $`D_1D_2`$ is a rational square.
By (4), a denominator omitting index $i$ has bounded gcd with $x_i$.

* An integer row has scaled price $`n_i x_i-BW_i/(g x_i)`$. If the
  other price has denominator $D$ omitting index $i$, clearing
  denominators gives $`x_i\mid D B W_i`$. Since $\gcd(x_i,B)=1$
  and $\gcd(x_i,D)$ is bounded, $`x_i\ll W_i`$. Thus $B=O(k)$ and
  $A=O(1)$ by (2).
* A reciprocal row has tail
  $`aD_{i-1}/(g x_i)+j x_iD_1/D_{i-1}`$. If another row omits $i$,
  the same argument gives $x_i\ll1$, impossible. The same applies
  to $G$ at index 3 since $`\gcd(D_3,D_1D_2)`$ is bounded.
* The last line of the table has a term $`D_l/(g x_5)`$ with $l=3$
  for $T$ and $l=2$ otherwise. A row omitting 5 again forces
  $x_5\ll1$. Moreover $T$ and $A$ with $b=1$ cannot occur together
  since their difference forces $`x_5\mid D_3-D_2=B`$.

Only index 5 occurs in denominators at three distinct labels.
If all three denominators contain 5, label 6 is excluded by the
reciprocal-row test at 6. This leaves $1,2,5$, requiring the impossible
pair $T,A$ with $b=1$. Thus either $A=O(1)$ or all denominators are
absent.

### Two simultaneous approximations

First let $A=O(1)$. For labels $`e<f<d`$ put $q=x_e$. Subtracting
squares gives
```math
x_f-\sqrt{f/e}\,q=O(q^{-1}),\qquad
x_d-\sqrt{d/e}\,q=O(q^{-1}).
```
If labels 1 and 4 are both present, the positive integer
$`x_4^2-4x_1^2=3A/g`$ is bounded, impossible by factoring it. Otherwise
$1,\sqrt{f/e},\sqrt{d/e}$ are linearly independent over $\mathbb Q$,
as is seen by multiplying by $\sqrt e$.

Apply [Schmidt's Subspace Theorem, Theorem 10.1.2 in Evertse's notes](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)
to the independent forms $`X,Y-\sqrt{f/e}\,X,Z-\sqrt{d/e}\,X`$.
Their product at $`(q,x_f,x_d)`$ is $O(q^{-1})$, eventually below the
supremum norm to the power $-1/2$ in absolute value. A subsequence
lies in one proper rational subspace. Dividing by $q$ and taking
limits contradicts the stated independence.

Finally suppose all denominators are absent. The labels must be
$1,2,5$, with prices at 2 and 5 given by $`m_2r_2+a_2r_5`$ and
$`m_5r_5+a_5r_2`$, where $`a_2,a_5`$ here denote fixed multiplicities.
Set $`X=m_5-a_2`$, $`Y=m_2-a_5`$. Then $`Y/X=r_5/r_2`$ at $c$, and
$`Z=Xr_1/r_2`$ is rational. Since $3Z^2=4X^2-Y^2$, it is integral.
By (1) and this identity,
```math
(X,Y,Z)=\sqrt{2M}\,(1/\sqrt5,1/\sqrt2,1/\sqrt{10})
             +(u,v,w)+O(k^{-1})
```
with fixed algebraic constants. Apply the same theorem to $(X,Y,Z,1)$
with the first and last coordinate forms and the two forms
```math
Y-\sqrt{5/2}\,X-(v-\sqrt{5/2}\,u)U,\qquad
Z-X/\sqrt2-(w-u/\sqrt2)U
```
where $U$ denotes the last coordinate. The product is $O(k^{-1})$.
A fixed rational relation along a subsequence is impossible because
the three leading coefficients are independent, and the last
coordinate is 1.

## 3. Irrational shifts

A tie forces $c$ to be algebraic. Indeed the product of a price
difference over all choices of signs of the radicals is rational in
$s$ with rational coefficients. No factor is identically zero: on a
small disk about zero the leading terms divided by $k$ tend to
$\pm\sqrt{1-s/i}$ for distinct labels $i$. These limits differ as
functions.

Choose a conjugate $s\ne c$ and extend the embedding $c\mapsto s$ to
the field of all the radicals. In particular the **same** $r_i$ has
the same image at every occurrence. We use the displayed formulas
at $s$ with these signs. If $`|s|\to\infty`$, the squared prices divided
by $-k^2s$ tend to $1/i$ at label $i$, impossible. Pass to a finite
limit $s_0$.

### A conjugate tending to zero

Suppose $s_0=0$. All main square roots must have the same sign near
zero since the leading prices agree. Reverse all prices if necessary.
After this choice the only possible changes from the analytic branches
positive at zero are sign changes of secondary terms. Their values at
zero are
```math
\begin{array}{c|c}
1 & 13/\sqrt5,\ 4\sqrt5\\
2 & (5a+2b)/\sqrt5\\
3 & 7\sqrt6/3\\
5 & a\sqrt2 .
\end{array}
```
Write $L_i$ for such a value if its sign changes and zero otherwise.
Subtracting each original price at $c$ from its conjugate at $s$ gives
```math
-k(s-c)\left(\frac1{2i}+o(1)\right)-2L_i+o(1).
```
The estimate follows by integrating the derivative along the small
segment, using (2) for integer rows. Since the differences agree for
three distinct labels, $k(s-c)$ is bounded and the three $L_i$ must
be affine in $1/i$ in the limit. If all are zero, the derivative
estimate rules out $s\ne c$ since the change in a price difference
divided by $k(s-c)$ tends to a nonzero constant.

Otherwise the affine relation has rational coefficients, all nonzero.
By independence of the squarefree radicals, only labels 1 and 2 can
have nonzero $L_i$, and both must occur. With third label $`l>2`$ the
relation requires $`L_1/L_2=2(l-1)/(l-2)>2`$, whereas the table gives
at most $20/17$.

### A nonzero limit

Away from its denominator indices in Section 2 each row has
$`t_i(s)^2/k^2\to1-s_0/i`$. Thus at least two rows must have a denominator
index at $s_0$. The full list of such limits $h$ and the labels
whose prices can be singular there is
```math
2:\{2,3\},\qquad 3:\{3,4\},\qquad
4:\{4,5\},\qquad 5:\{1,2,5,6\}.
```
Write
```math
z=\frac1{k(h-s)},\qquad v=\frac1{k r_h},\qquad v^2=z/k.
```
In the prices divided by $k$ there are three possible singular terms.

* Integer row $h$ contributes $-W_h v$ in addition to a term tending
  to zero.
* Reciprocal row $h+1$ has, up to overall sign, price divided by $k$
  equal to
  $`\displaystyle 1/\sqrt{h+1}-j(h-1)z+o(1).`$
  Indeed the error in replacing the numerator of its pole by its
  limiting value is $`O(|h-s|)`$ before multiplication by $z$.
* The remaining singular terms are $`O(|v|)`$, with bounded algebraic
  factors at $h$.

Suppose the reciprocal row $h+1$ occurs. Then $z$ is bounded, since
otherwise its price would grow faster in magnitude than either other
price, which is $`O(1+\sqrt{|z|})`$ after division by $k$. Hence
$v\to0$ and the integer row $h$ must also occur, since two unaffected
leading squares differ. This excludes $h=4$ because row 4 is always
of reciprocal type, with its $`a r_3^2/r_4`$ term contributing only
$`O(|v|)`$ after division by $k$. Write $l$ for the third label.
From (3) and the positive offset of the reciprocal row,
```math
w=\lim W_h^2/k\ \ge\
2j(h-1)^2/\sqrt{h+1}\gt  j(h-1),
```
using $`\beta_{h+1}>\beta_h`$ and $`\alpha_{h+1}>\alpha_h`$.
Taking a limit $z_0$ of $z$ gives
```math
D=1-h/l=wz_0=
\left(1/\sqrt{h+1}-j(h-1)z_0\right)^2 .
```
Thus $z_0$ is real and $`D>0`$. We have $`l>h+1`$ and $`D>1/(h+1)`$, so
```math
w=\frac{j(h-1)D}{1/\sqrt{h+1}+\sqrt D}\lt j(h-1),
```
a contradiction.

Without that reciprocal row, $h=3,4$ are impossible since at most
one remaining label can be singular there.
For $h=2$ we need integer row 2 and row 3 of type $G$. Equation (3)
and the positive offset at 3 give $`\lim W_2^2/k>0`$. The third price
divided by $k$ stays bounded, hence $z$ is bounded. Now $v\to0$,
so row 3 and the third row have different limiting squares.

### The remaining limit 5

Only the following rows can be singular, with at least two present.
Put $\mathrm i=\sqrt{-1}$. Up to errors $o(1)$ the prices divided
by $k$ are
```math
\begin{array}{c|c}
1\ (T) & \pm 2\mathrm i-2v\\
2\ (A,\ b=1) & \pm\sqrt{3/2}\,\mathrm i-3v\\
5 & -b_* v
\end{array}
```
where $`b_*=W_5`$ for an integer row, $`b_*=a`$ for the reciprocal
type and $`b_*=3`$ for type $E$ with $b=1$. Indeed
$`a r_4^2/(k r_5)=-a v+a r_5/k`$ for the reciprocal type.
The coefficients of $v$ have their indicated signs because
the same $r_5$ occurs throughout. If $v$ were unbounded, the third
row would have to be singular too, but the first two coefficients
differ. If $v\to0$, at most row 5 changes its leading square.
Thus $v$ has a finite nonzero limit $v_0$ along a subsequence,
and $`b_*`$ is a fixed positive integer when present.

If both 1 and 2 are singular, equality makes $v_0/\mathrm i$
irrational and the common limiting price has magnitude at least
$`6-2\sqrt{3/2}>2`$. This excludes a nonsingular third row. A singular
row 5 would instead force $`(2-b_*)v_0=\pm2\mathrm i`$, also impossible.

It remains to match a singular row 5 with exactly one of 1 and 2.
With 1 the limiting magnitude is $`2b_*/|2-b_*|\ge2`$, larger than
any remaining nonsingular magnitude. With 2 the limit is purely
imaginary of magnitude $`\sqrt{3/2}\, b_*/|3-b_*|`$. The remaining
label must be 1, 3 or 4, with magnitude $2,\sqrt{2/3},1/2$
respectively. Only the middle ratio to $\sqrt{3/2}$ is rational,
and $`b_*/|3-b_*|=2/3`$ has no positive integral solution. A zero
denominator in either comparison makes the original equality
impossible. This finishes the proof.

## 4. Rational switches occur on the square-root scale

Let $N(X)$ count positive integers $M\le X$ for which some **rational**
$c$ with $`0<c<1`$, $ck\le4$ gives a tie between two winning labels.
Count targets in the range of the seven-row theorem. Then
```math
N(X)\asymp\sqrt X .
```
The upper bound holds even for ties off the lower envelope. Thus
every pair among $1,2,3,5,6,7$ occurs at irrational switches for a
positive proportion of targets by the
[density theorem](../plusone/inverse-switches.md).

### Upper bound

Any target using a positive-offset row $`i>1`$ has $M=H_i(p)+O(1)$
with $p\ll\sqrt X$. Row 1 using $T,V$ requires $M=C(k)+1$ or
$C(k)+2$. Together these account for $O(\sqrt X)$ targets.

For two integer rows $`e<f`$ allow the pure row 1 by taking
$`p_1=n_1=k+1`$, $W_1=0$. A tie solves the cubic
```math
(p_e-cn_e)^2(f-c)-(p_f-cn_f)^2(e-c)=0 .
```
An irrational solution has degree two or three, necessarily two
if $e=1$ since then 1 is a root. For $c=A/B$ in lowest terms let
$`G=\gcd(D_e,D_f)`$ with the notation of Section 2. The ratio
$`D_e/D_f`$ is a rational square, so $`D_i=G u_i^2`$ for coprime
positive integers $`u_e,u_f`$. Equality gives
```math
(Bp_e-An_e)/u_e=(Bp_f-An_f)/u_f.
```
Both sides are integers. Since $`Bp_i-An_i=n_iD_i-BW_i`$ and
$\gcd(B,u_i)=1$, it follows that $`u_i\mid W_i`$.
Thus $B\asymp k$, $A=O(1)$ by $`u_f\le W_f`$ and $G\mid f-e$.

Take a block $`L\le k<2L`$. Only $O(1)$ pairs $`(u_e,u_f)`$ can occur.
Indeed $u_i\asymp\sqrt L$ and
$`|u_f-\sqrt{f/e}\,u_e|\ll L^{-1/2}`$. Two distinct pairs differ by
$(q,p)$ with $`|p-\sqrt{f/e}\,q|\ll L^{-1/2}`$, hence
$`|q|\gg\sqrt L`$ by $`|ep^2-fq^2|\ge1`$. This uses the distinct
square classes of the integer labels. There are also only boundedly
many $G,A,B$, since $B$ follows from $G,u_i,A$.

Put $`b_i=W_i/u_i=O(1)`$. For fixed parameters the equation
```math
G(n_e u_e-n_f u_f)=B(b_e-b_f)
```
leaves $O(\sqrt L)$ possibilities for the lengths, since $n_e$
is fixed modulo $u_f$ and is $O(L)$. This fixes $`p_f,W_f`$.
The nonunit word has boundedly many choices, each fixing the unit
count and score. The excess over $M$ is $O(\sqrt L)$ by Section 1.
Hence at most $O(L)$ targets occur in this block. Summing dyadically
proves the upper bound.

### A family of global rational ties

Take $y+x\sqrt2=(3+2\sqrt2)^h$ for a positive integer $h$, so
$y^2-2x^2=1$. For a positive integer $t$ put
```math
c=\frac1{x^2+1},\qquad K=x+ty,\qquad m=tx,\qquad M_0=m(m+y-1).
```
For all large $h$ and $t/x$ in a sufficiently small fixed interval
about $3/2$, every integer
```math
M_0-y\lt M\le M_0
```
gives a switch between rows 2 and 1 at this $c$. The two prices are
exactly equal. In normalized units $Q_2=y/x$, so
$`mQ_2+y/Q_2=ty+x=K`$. Row 2 uses $m$ main entries and $y$ unit
labels, scoring $M_0$.

To verify the range, write $\theta=t/x$. Then
```math
2(C(K)-M_0)=x^2+t^2-x-ty+2tx,\qquad
\frac{M-C(K-1)}{x^2}
=\frac{(3\sqrt2-2)\theta-\theta^2-1}{2}+o(1).
```
Both gaps are positive of order $x^2$ at $\theta=3/2$ and throughout
a fixed neighborhood. Thus $k=K-1$, and row 1 uses $K$ ones. At
$p=2m+y$ we have $`H_2(p)-M_0=(y-1)^2/4`$, whereas
$`H_2(p)-H_2(p-1)=(p-1)/2`$. The preceding index misses $M$ by order
$x^2$, and the next padding at $p$ loses $y$ points. Hence this is
the chosen row 2 price. Finally $`ck=\sqrt2\,\theta+o(1)`$ and
$`\beta_3+\alpha_3(3\sqrt2/2)>1`$. By (3) and the nonnegative
fixed offsets, every higher label costs more than $R+1\ge K$ in
normalized units. The strictly ordered slopes give a switch.

For each $x$ this supplies order $x$ choices of $t$, with disjoint
target intervals of length $y\asymp x$ since consecutive $M_0$ differ
by order $x^3$. All these targets are $O(x^4)$, and consecutive
Pell values of $x$ have bounded ratio. Taking $x\asymp X^{1/4}$
small enough to stay below $X$ proves the lower bound.

For example the following exact check uses [inverse.py](../inverse.py)
from its own directory. The power 33 puts $k$ above $10^{49}$.

~~~python
from fractions import Fraction
from inverse import solve
x, y = 0, 1
for _ in range(33):
    x, y = 3*x + 2*y, 4*x + 3*y
t = 3*x//2
m = t*x
M0 = m*(m+y-1)
for M in (M0-y+1, M0):
    k, status, rows, winners = solve(M, Fraction(1, x*x+1))
    assert k == x+t*y-1 and k >= 10**49 and winners == [1, 2]
~~~

## 5. Keeping one shift fixed

For **one prescribed real shift** $c$, let $N_c(X)$ count the targets
$M\le X$ in the same range, including the condition $ck\le4$, at
which two prices coincide. Uniformly,
```math
N_c(X)\ll\min(\sqrt X,1/c).
```
The bound $1/c$ is attained up to constant factors by winning ties
along both rational and quadratic irrational sequences $c\downarrow0$,
taking $X$ a sufficiently large constant times $c^{-2}$. The rational
examples already follow from Section 4 since all $t$ for one $x$
use the same shift.

### Spacing the integer indices

Again use a block $`L\le k<2L`$. Fixed tails account for $O(L)$ targets
by (1) and the two special targets of row 1. For two integer rows
$`e<f`$, including the pure row 1, set
```math
\alpha=\sqrt{(e-c)/(f-c)},\qquad \gamma=\sqrt{e/f}.
```
Consider two solutions of $`p_e-cn_e=\alpha(p_f-cn_f)`$.
Write $P,Q$ for the differences of the two indices at $e,f$.
By $`n_i=(p_i+W_i)/i`$, $W_i=O(\sqrt L)$ and
$\alpha=\gamma+O(c)$, subtraction gives
```math
|P-\gamma Q|\ll (|Q|+\sqrt L)/L ,
```
using $c\le4/L$ and dividing by $1-c/e$. For distinct index pairs
this implies $`|Q|\gg\sqrt L`$. Indeed if $`|Q|\le\sqrt L`$ the right
side is $O(L^{-1/2})$, while $`|fP^2-eQ^2|\ge1`$ gives the claim by
factoring. Hence there are only $O(\sqrt L)$ index pairs.

For fixed indices the lengths are unique if $\alpha$ is irrational.
Otherwise $c$ is rational and the reduced denominator of
$`\alpha=u_e/u_f`$ is $\gg\sqrt L$ by Section 4. Then $n_f$ is fixed
modulo $u_f$ in a range of length $O(\sqrt L)$, so again there are
only $O(1)$ choices. Each choice covers $O(\sqrt L)$ targets by
the same score estimate as in Section 4. Summing the $O(L)$ bound
over blocks up to $k\ll\min(\sqrt X,1/c)$ proves the assertion.

### One quadratic irrational shift with many ties

Take $P+S\sqrt2=(1+2\sqrt2)(3+2\sqrt2)^h$, so $P$ is odd and
$2S^2-P^2=7$. Put $a=(P-1)/2$ and let $q$ be the larger root of
```math
aq^2-Sq+1=0,\qquad c=\frac{q^2-2}{q^2-1}.
```
For large $h$ the discriminant $S^2-4a$ lies strictly between
$(S-2)^2$ and $(S-1)^2$, so $q$, $q^2$ and $c$ are quadratic
irrationals. At $\sqrt2$ the polynomial has value $-7/(P+\sqrt2 S)$
and derivative asymptotic to $P/\sqrt2$. Thus
$q-\sqrt2\sim7/(\sqrt2 P^2)$ and $c\sim14/P^2$.

Choose any positive integer $r$ with $\theta=r/P$ in a sufficiently
small fixed neighborhood of $3/14$. Set
```math
m=ra,\qquad K=rS,\qquad M_0=m(m+r-1),\qquad M_0-r\lt M\le M_0.
```
The normalized row 2 price is $mq+r/q=K$, since $Q_2=q$. Its
score is $M_0$. Directly,
```math
2(C(K)-M_0)=4r^2+r(P-1-S),\qquad
\frac{M-C(K-1)}{P^2}
=\theta\left(\frac{3/\sqrt2-1}{2}-2\theta\right)+o(1).
```
Both gaps have order $P^2$ and are positive. At $p=2m+r=rP$,
$`H_2(p)-M_0=r^2/4+O(r)`$ and the preceding index loses
$p/2+O(1)$, so it misses by order $P^2$. The next padding at $p$
loses $r$ points. Thus row 2 is selected at that price, $k=K-1$,
and $`ck=7\sqrt2\,\theta+o(1)`$ is near $3\sqrt2/2$. The same strict
comparison as in Section 4 gives a winning tie with row 1.
Consecutive $M_0$ differ by order $P^3$. We obtain order $P$
disjoint intervals of order $P$ targets each at this single $c$.
