# An eleven-point rule and the first nested radical

Let $D_K=D_{1,K}$ be the coefficient in the
[fixed-size theorem](fixed-size.md) for one free multiplicity.
The least worst-case loss with $K$ families is
$D_K/c+o(1/c)$ as the positive shift $c$ tends to zero.
We determine $D_K$ directly, including its algebraic degree.

* The formula uses five floors, at most eleven ordered points
  and at most two quadratic equations, for **any** $K$.
* Every constant occurs for **two to seven consecutive** $K$.
  For example $K=2277,\ldots,2283$ all give $A_7/9$.
* The only possible degrees over the rationals are 2, 4 and 8.
  The first degree eight occurs at $K=149,150$. It requires
  a nested square root. Its normal closure has degree 64.

The [distribution theorem](family-statistics.md) gives the
frequencies and the sharp second-order error.

## 1. Five irrational numbers

Use $\mathcal D=\{2,3,5,6,7\}$ and the constants of the
[fixed-size theorem](fixed-size.md#1-two-free-multiplicities).
Expanding the maxima gives
```math
\begin{aligned}
 A_2&=(11-6\sqrt2)/4,& A_3&=(18-9\sqrt3)/8,\\
 A_5&=(35-15\sqrt5)/16,& A_7&=21/4-7\sqrt{14}/5,\\
 A_6&=(6-4\sqrt2)\left((3-\sqrt6)/2-5(6-4\sqrt2)/12\right).
\end{aligned}
```
These five numbers and 1 are rationally independent. Compare
the coefficients of $\sqrt6,\sqrt{14},\sqrt5,\sqrt3,\sqrt2$
in that order. In particular the five sequences of positive
multiples of $1/A_d$ are disjoint.

Set $B=\sum d A_d=2.97172005331\ldots$, and write
```math
 t_d(u)=\lceil u A_d\rceil-1,\quad r_d(u)=u A_d-t_d(u)\in(0,1],
 \quad G(u)=1+\sum d\,t_d(u),\quad u\gt0.
```
The endpoint convention keeps the lower count at each jump.
By the previous theorem the number of families needed for
$D_K\le1/u$ is
```math
\begin{aligned}
 M(u)&=G(u)+2\,J(u),\\
 J(u)&=\mathbf1\big\{u A_d(r_2(u)/u)\gt t_d(u)+1
                        \text{ for some }d=6,7\big\}.
\end{aligned}                                                   \tag{1}
```
Thus $1/D_K$ is the largest $u$ with $M(u)\le K$.

## 2. Inverting the count without a search

Start at $u_0=K/B$, set $t_d=\lfloor K A_d/B\rfloor$ and
$G=1+\sum d\,t_d$. Form the eleven points
```math
 (t_d+i)/A_d,\qquad 1\le i\le l_d,\qquad
 (l_2,l_3,l_5,l_6,l_7)=(5,3,1,1,1).
```
Visit them in increasing order. At a point of label $d$,
if $G+d\gt K$ stop and call that point $b$. Otherwise increase
$t_d$ by one and $G$ by $d$.

Indeed $G(u_0)\le K$ by integrality and rational independence.
Since $G(u)\gt Bu-22$, the stopping point lies at most
$22/B$ to the right of $u_0$. An interval of that length
contains at most $\lceil22 A_d/B\rceil=l_d$ points per row.
The strict lower bound uses that the five $r_d$ cannot all be 1.

**If $G\le K-2$ return $D_K=1/b$.** Otherwise put
$a=\max_d t_d/A_d$, taking $1/a=+\infty$ if $a=0$.
The answer lies between $1/b$ and $1/a$ since the preceding
jump of $G$ has size at least two. Throughout $(a,b]$ the
counts $t_d$ are fixed. With $h=t_2$ and $m_d=t_d+1$ the result is
```math
 \boxed{\displaystyle
 D_K=\min\{1/a,\ \max(1/b,\ X_6(h,m_6),\ X_7(h,m_7))\}.}      \tag{2}
```

Here is the same formula for both $X_d$. Write
```math
 s=3/2-\sqrt2,\quad a_d=(3-\sqrt d)/2,\quad
 \alpha_d=(d-1)/(2d),\quad
 P_d(v)=v(a_d-\alpha_d v),\quad g(v)=v(s-v/4).
```
Let $p_d=a_d/(2\alpha_d)$ and
$q_d=(a_d-s)/(2\alpha_d-1/2)$ be the vertices of $P_d$
and $P_d-g$ respectively. With $m=m_d$, set
```math
\begin{aligned}
 U&=m/4+h\alpha_d,\qquad V=ms+h a_d,\\
 v&=\min\!\left(q_d,\max\!\left(p_d,
        \frac{V+\sqrt{\max(0,V^2-4Um A_2)}}{2U}\right)\right),\\
 X_d(h,m)&=\min\left(\frac{P_d(v)}m,\
                      \frac{P_d(v)-g(v)+A_2}{m+h}\right).
\end{aligned}                                                  \tag{3}
```
To verify this, put $x=1/u$. Requiring $mx\ge A_d(A_2-hx)$
is the same as requiring, for all $v\ge0$,
```math
 x\ge\min\{P_d(v)/m,\ (P_d(v)-g(v)+A_2)/(m+h)\}.
```
Both parabolas increase to the left of $p_d$ and decrease
to the right of $q_d$. On $[p_d,q_d]$ the first is decreasing,
the second increasing. The sign of their difference is the sign
of $hP_d(v)+m g(v)-mA_2$, strictly decreasing there because
$p_d\gt2s$. Its vertex is left of $p_d$. The crossing, clipped
to this interval, gives (3) even if the discriminant is negative.
This proves (2). See [the interval implementation](family_limit.py)
for numerical evaluation with rigorous error bounds.

## 3. When the extra square root is necessary

An interval of constant $D_K$ corresponds exactly to a jump
of $M$ and has length equal to the size of the jump. A jump
at $u=n/A_d$ gives $D_K=A_d/n$, quadratic except for $d=6$,
where all four conjugates are distinct. At a new crossing in
(3), the left endpoint gives $P_d(p_d)/m$, a quadratic
irrational. The right endpoint is possible only for $d=7$
and gives $(A_2+A_7)/(m+h)$ of degree four.
Indeed $h/m\lt A_2/A_d$ since $t_2\lt uA_2$ and $t_d+1\ge uA_d$.
For $d=6$ this makes the difference negative already at
$4s\lt q_6$ where $P_6(4s)=A_6$ and $g(4s)=0$.

Consider a crossing strictly between the vertices and put
$R=h/m$. It satisfies
```math
 R P_d(v)+g(v)=A_2,\qquad
 \Delta=(R a_d+s)^2-(4R\alpha_d+1)A_2.                      \tag{4}
```
In the real biquadratic field $E_d=\mathbb Q(\sqrt2,\sqrt d)$
the discriminant $\Delta$ has exactly **one negative conjugate**.
Here are elementary bounds to see the signs.

* For $d=6$, $p_6\le v\le4s$ gives
  $0.0453\lt P_6(v)\lt0.0455$ and $13.6\lt R\lt13.9$.
  For $d=7$, $p_7\le v\le q_7$ gives
  $0.017\lt P_7(v)\lt0.0184$ and $33\lt R\lt38$.
  Use $0\le g(v)\le s^2\lt0.0074$ and $0.6286\lt A_2\lt0.6287$.
* At the given embedding $\Delta\gt0$ by strict decrease in (4).
  Changing only the sign of $\sqrt2$ gives $s\lt2.915$
  and $A_2\gt4.87$. For row 6 the square is below
  $(13.9\cdot0.276+2.915)^2$ while the subtracted term exceeds
  $(4\alpha_6\cdot13.6+1)4.87$. For row 7 use $38,0.178,33$
  in place of $13.9,0.276,13.6$. Both signs are negative.
* Changing the sign of $\sqrt d$ gives $a_d\gt2.7$.
  Now $(2.7R)^2\gt(4\alpha_d R+1)4.88$, for either sign of $\sqrt2$.

The four conjugates of $\Delta$ have their negative sign in
four different embeddings. No nonempty product is a square in
$E_d$, by looking at an embedding where just one factor is
negative. Thus their square roots generate an extension of
degree $2^4$ over $E_d$. This follows also by adjoining them
successively, since the elements of a ground field becoming
squares in a quadratic extension have square class either 1
or that of the defining radicand.

Each conjugate of $v$ generates its quadratic extension over
$E_d$, and so does the corresponding conjugate of the answer
$x=P_d(v)/m$. Indeed
```math
 (a_d-4\alpha_d s)v=(m+4\alpha_d h)x-4\alpha_d A_2
```
has nonzero coefficient on the left. Hence the two conjugates
over each embedding are distinct, and the four pairs are
disjoint since their quadratic fields over $E_d$ are distinct.
This proves degree eight. The field generated by $x$ contains
$E_d$ by equality of degrees. Its normal closure therefore has
degree $4\cdot16=64$. Two conjugates are nonreal, so no expression
using field operations on square roots of positive rationals
alone can give $x$.

## 4. Exactly which lengths occur?

Away from the five original sequences the only possible jump
is an increase by two. On an interval between original points
$u A_d(A_2-h/u)$ increases strictly, with $h$ constant.
At a point of label 2 the correction can disappear, so the
net jump is zero or two. To see this, immediately on the right
$r_2$ tends to zero, while the other $r_d$ lie strictly between
0 and 1. At labels 6 and 7 the corresponding correction holds
just before the point and stops holding just after it. This
uses $0\lt A_d(w)-A_d\le w$ for $w\gt0$ and $0\lt r_2\lt1$
at such a point. A jump there is $d-2$ or $d$.

At labels 3 and 5 the correction cannot change at the very
same point. A crossing there would identify $A_3/n$ or
$A_5/n$ with a value from (3). The degrees above exclude the
cases of degrees four and eight. The remaining endpoint values
are irrational in $\mathbb Q(\sqrt6)$ or $\mathbb Q(\sqrt7)$,
also impossible. Thus these jumps have sizes 3 and 5.
The same degree argument excludes a simultaneous crossing in
the other correction at a point of label 6 or 7. For row 6
against the linear expression involving $A_7$, compare the
coefficient of $\sqrt{14}$.

Here are examples of all lengths.

| $K$ | Length | $D_K$ |
|:---|---:|:---|
| 1–2 | 2 | $A_2$ |
| 5–7 | 3 | $A_3$ |
| 57–60 | 4 | $A_6$ |
| 22–26 | 5 | $A_5$ |
| 184–189 | 6 | $A_6/3$ |
| 2277–2283 | 7 | $A_7/9$ |

For the last example the other counts $(t_2,t_3,t_5,t_6)$
at $u=9/A_7$ are $(484,232,70,34)$. The row 6 check has
$35.017\lt u A_6(r_2/u)\lt35.019$, so the correction stays.
This is the **first** length seven. For $u=n/A_7$, $1\le n\le8$,
the row 6 check is below its next integer by respectively
$0.108,0.216,0.323,0.432,0.554,0.647,0.755,0.864$ to within
$0.001$. All these comparisons follow from the two quadratic
vertices and crossings in (1) of the [fixed-size theorem](fixed-size.md#2-one-free-multiplicity),
or by using each square root to within $10^{-10}$ with outward rounding.

For the first nested radical take $h=34$, $d=7$, $m=1$.
Equation (3) has $p_7\lt v\lt q_7$ and
```math
 0.01828642\lt X_7(34,1)\lt0.01828643 .
```
At its reciprocal the five $t_d$ are $(34,16,4,2,0)$, giving
$G=149$, and row 6 passes since $u P_6(p_6)\lt3$. Thus
$D_{149}=D_{150}=X_7(34,1)$. Before $u=34/A_2$ we have
$h\le33$. Row 7 requires $R\gt33$ and no ratio $h/m$ there
lies in $(13.6,13.9)$ for row 6. From $34/A_2$ to the stated
crossing the five counts are fixed on the open interval.
This proves minimality.
