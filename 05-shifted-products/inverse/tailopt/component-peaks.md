# Where the optimizer set has the most components

Use the [stable catalogue](stable-components.md), valid for $k\ge10$
and $ck\ge4$. Let $N_c(u)$ count connected components after sorting
and padding by zeros. Put $d=c/(1-c)$, $`a=2+d,\ b=3+2d,\ p=5+4d`$
and $q=6+5d$. Write $L=\min(1,B_1)$, $R=\min(1,B_2)$ for the
two jump budgets capped at one. Let $M_i$ be the maximum of $N_c$
on the plateau of excess $i$, provided it exists.

This theorem takes the maximum over a **stable row**. If the row
can vary as well, [the global peak](../../forward/27-peak.md) occurs
earlier for small shifts. See the [two leading constants](../../results.md#stable-rows-and-the-global-peak).

**Theorem.** The first plateau always wins. In fact,
```math
M_0-M_1\ge3\quad(c\lt 1/5),\qquad
M_1-M_2\ge8\quad(c\lt c_2),\qquad
c_2=(33-5\sqrt{41})/32 .
```
Both constants are sharp. At the first jump the count drops by at
least three and never comes back within two of its former peak.
The corresponding permanent gap at the second jump is at least eight.
When $c\ge1/5$ there is just the zero-excess plateau.

Here is the entire interval of maximizers. Define
```math
Y=ab/p,\quad Z=3\sqrt p-6,\quad
(F_0,F_1,F_2)=(1/a,1-1/a,1-3/a+Y),
\qquad n_i=\max\left(0,\left\lceil\frac{L-F_i}{d}\right\rceil-1\right).
```
Then
```math
\max_{0\le u\lt 1} N_c(u)=M_0=1+\mathbf1_{Z\lt L}+n_0+n_1+n_2.
```
It is attained **exactly on $`[u_*,L)`$**, where $`u_*`$ is the largest
of zero, $Z$ if $`Z<L`$, and $`F_i+n_i d`$ for the indices with
$`n_i>0`$. The ceiling minus one keeps every strict endpoint.

The winning plateau never changes. However, as $c$ increases, its
peak height visits every positive integer in descending order, dropping
one at a time. As $c\downarrow0$, the identity of the row setting
$`u_*`$ changes infinitely often.

## 1. Comparing the peaks

Within a plateau, feasible score matrices persist, so the peak equals
the left limit at its right endpoint. The zero-excess rows of the
catalogue give $M_0$ and $`u_*`$ immediately. For $`L<1`$ put
```math
\begin{aligned}
(T_0,T_1,T_2,T_3,T_4)
&=\left(2\sqrt a-2,\ 2\sqrt p+b/\sqrt p-5,\ 2\sqrt{2b}-4,\
         2\sqrt p+1/\sqrt p-4,\ 2\sqrt q+p/\sqrt q-6\right),\\
G_1&=a^2/b-1/a,\qquad G_2=2Y-3/a.
\end{aligned}
```
Here $`L=\min(1,T_0,T_1)`$ and
$R=\min(1,U,V)$ with $`U=(4a-1)/\sqrt a-4,\ V=4\sqrt p-8`$.
Write $`m_i=\#\{r\ge1:G_i+rd<R,\ r\text{ integral}\}`$.
Then $`M_1=\#\{j:T_j<R\}+m_1+m_2`$.

**The first gap.** Since $`L\ge13/\sqrt5-5>13/16`$,
the width $R-L$ is below $3/16$. Removing one class-one
neighbor from a star saves
```math
G_1-F_1=a^2/b-1\ge1/3,\qquad G_2-F_2=Y-1\ge1/5 .
```
In particular $`n_2\ge m_2`$, and the first saving exceeds the width
by more than $7/48$. The following bounds on $n_0$ will be useful:
```math
n_0\ge6\ (d\le1/16),\qquad n_0\ge4\ (d\le1/10),\qquad
n_0\ge2\ (d\le1/4).
```
Indeed $L-F_0$ is concave as the minimum of three concave functions
minus $1/a$. At $d=0$ it is positive, and at the three displayed
right endpoints it exceeds $6d,4d,2d$, respectively, by substitution.
Also $`n_1\ge n_0-1`$ since $`F_1-F_0=d/a`$.

* For $d\le1/16$, we have $`n_1\ge m_1+2`$, since $`2d<7/48`$.
  This also holds when $m_1=0$ by the bound on $n_0$.
  Even counting all five fixed rows gives $`M_0-M_1\ge1+6+2-5=4`$.
* For $`1/16<d\le1/10`$, we have $`n_1\ge m_1+1`$.
  Here $`T_2,T_3,T_4\ge1`$, by substitution at $1/16$ and
  monotonicity. Thus $`M_0-M_1\ge1+4+1-2=4`$.
* For $`1/10\le d<1/4`$, we have $M_1=1$. Indeed
  $`T_1,G_1+d,G_2+d>1`$ already at $1/10$ and all increase.
  Now $M_0\ge1+2+1=4$.

Equality in the first gap holds precisely for $`d_0\le d<1/4`$, where
$d_0=0.21372218848\ldots$ is the unique solution in $(1/5,1/4)$ of
```math
2\sqrt a-2=F_1+2d .
```
Indeed $L=T_0$ for $`1/10\le d<1/4`$, and $`T_0-F_1-2d`$ decreases
through zero there. Before that zero $n_1\ge2$, while from $d_0$
onwards $`Z,F_0+3d,F_2+d>1`$, giving exactly four components at the peak.

**The second gap.** Suppose $`R<1`$, so $`d<(5\sqrt{41}-31)/32<0.032`$.
At least four fixed rows contribute. Indeed $`T_0,T_1<0.89<R`$.
We have $`T_2<U`$ by strict arithmetic-geometric mean, and $`T_2<V`$
by comparison at zero followed by differentiation. Likewise $`T_3<V`$,
and $`T_3<U`$ follows on squaring from
```math
p(4a-1)^2-a(2p+1)^2=3(a-1)\gt 0 .
```
Here $`0<G_1'<3/4,\ 1.6<G_2'<1.75,\ U'<2,\ 3.5<V'<4`$, with
derivatives in $d$. Thus $R-G_1-4d$ decreases, but even at the
right endpoint it is above $`1-5/6-4.75(0.032)>0`$.
Also $U-G_2-d$ decreases to a value above $`1-0.9-2.75(0.032)>0`$,
and $V-G_2-d$ increases from a positive value. Hence
$`m_1\ge4,\ m_2\ge1`$ and $M_1\ge9$.

For $d\ge1/64$, $M_2=1$. For $`d<1/64`$, $M_2\le3$ but
$m_1\ge7$, since $R-G_1-7d$ decreases and is positive even
at $1/64$. This proves the gap. Equality holds precisely for
$`d_1\le d<(5\sqrt{41}-31)/32`$, where $d_1=0.02833961987\ldots$
is the unique root in $(0.028,0.030)$ of
```math
U=G_1+5d .
```
Indeed $R=U$ on the range $`d\ge1/64,\ R<1`$, and the difference
is strictly decreasing. At and beyond $d_1$ we have $`T_4>1`$
and $`G_2+2d>1`$, already true at $0.028$. Thus exactly nine
components precede the last plateau with its single component.

## 2. Why no two losses of peak height coincide

Each event $F_i+rd=L$, $r\ge1$, occurs exactly once, with the row
absent at equality. On $`0<d\le0.02`$ the ratios $(L-F_i)/d$
decrease strictly, since $`L-F_i>0.08`$ and $`L'-F_i'<2.5`$
on each smooth branch. From $0.02$ onwards $L=\min(1,T_0)$,
so $`L'-F_i'<1`$ and the costs cross only downwards in the count.
The other event $Z=L$ occurs once since $`Z'>L'`$ before $L=1$.
It lies in $`0.061<d<0.062`$. In that interval the three ratios
belong respectively to $(6,7),(5,6),(1,2)$, by checking the two
endpoints. Thus this event is separate. Rows 0 and 1 cannot vanish
together, since their difference is $d/a$.

It remains to exclude $`F_i+rd=F_2+sd=L`$ with $i=0,1$ and
$r,s\ge1$. Necessarily $`d<0.1`$, since $`F_2+d>L`$ at $0.1$.
Write $`m=r-s=(F_2-F_i)/d`$. For $i=0$ we have $m\ge4$
because $`F_2-F_0`$ starts at $1/5$ with derivative above one
throughout this range. For $i=1$ the difference starts at $1/5$
and increases, giving $m\ge3$. If $i=0,m=4$, the decreasing
function $`F_2-F_0-4d`$ has its zero between $0.075$ and $0.080$.
There $`5<(L-F_0)/d<6`$, again by checking endpoints.

Otherwise $a$ solves the integer cubic
```math
P_i(z)-m z(4z-3)(z-2)=0,\quad
\begin{cases}
P_0(z)=2z^3+3z^2-19z+12,\\
P_1(z)=2z^3-z^2-8z+6 .
\end{cases}
```
The signs at $0,1/2,3/4$ are $+,-,+$. Both remaining roots
therefore lie in $(0,3/4)$. By the rational root test $a$ cannot
be rational. Its reduced numerator would divide 12, impossible in
$(2,2.1)$. Hence it has an irrational algebraic conjugate $z$
in $(0,3/4)$. Substitute this conjugate in the squared identity
for $L=F_2+sd$, writing
```math
D=1-3/z+\frac{z(2z-1)}{4z-3}+s(z-2).
```
If $L=T_1$, then $`(4z-3)(D+5)^2=(10z-7)^2>0`$, impossible.
If $L=T_0$, then $`(D+2)^2=4z<3`$. But the first three terms
of $D$ sum to less than $-3$, as is immediate on each side of
$z=1/2$, and the last is below $-5/4$. This also contradicts
the identity. Thus the decreasing peak height loses exactly one
component at every event, from arbitrarily large values down to one.

## 3. Infinitely many changes in the start of the peak interval

For small $d$, put $`w=(L-u_*)/d`$. Write $\langle x\rangle$
for $`x-\lceil x\rceil+1\in(0,1]`$. Then
```math
w=\min_{i=0,1,2}\left\langle \frac{L-F_i}{d}\right\rangle ,
```
since the fixed row $Z$ stays a positive distance below $L$.
Take $c$ uniformly in $`[\epsilon,2\epsilon]`$ and let
$\epsilon\downarrow0$. The limiting probability that row $i$
sets the start of the peak interval is, in order,
```math
\boxed{3/8,\qquad 3/8,\qquad 1/4.}
```
In particular all three rows do so infinitely often. The limiting
survival function of $w$ is $(1-2x)(1-x)$ for $0\le x\le1/2$.

Indeed put $t=1/d=1/c-1$ and $\alpha=13/\sqrt5-11/2$.
The ratios for rows 0 and 2 are
$\alpha t+O(1)$ and $(\alpha-1/5)t+O(1)$, with each remainder
converging to a constant by Taylor expansion. Their slopes have
irrational ratio. The two fractional parts thus tend jointly to
independent uniforms. For any nonconstant Fourier character the
linear phase has nonzero frequency, and integration by parts with
the density $1/(\epsilon(1+t)^2)$ gives $O(\epsilon)$.
Row 1 differs from row 0 by $-1/a\to-1/2$. The smaller of these
two residues is therefore uniform on $(0,1/2)$ in the limit, independent
of row 2. This gives the survival function and a probability $1/4$
of row 2 winning. The two other probabilities agree by symmetry.
