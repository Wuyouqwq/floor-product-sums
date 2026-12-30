# A counting law for every tie threshold

At a positive shift $c$ and positive integer target $M$, let $A$
count all lists of least sum for score at least $M$, and $E$
just those scoring exactly $M$. Ignore order and zeros. Define
$R=A$ if $A=E$ and $R=0$ otherwise. Thus $R$ counts ties at a
right endpoint of the sequence of minimum sums.

For $V=A,E,R$ let $N_V(j;X)$ count targets $M\le X$ at which
**some** $0\lt c\lt1$ gives $V\ge j$. The shift may depend on
the target. For example, $N_A(5;X)$ counts targets admitting
five or more simultaneous minimizers, even if the tie occurs
at just one shift. Each target counts once.

## 1. The answer

The leading orders for real shifts are given below. Each entry is
an asymptotic equivalent, except that the zeroes are exact.
Write $T=X^{3/4}$, $L=\sqrt X\log X$, $H=\sqrt X$,
$G=X^{1/4}\log X$ and $P=X^{1/4}$. Decimal coefficients are
rounded for orientation. The exact definitions follow the tables.

| Threshold $j$ | All lists $N_A$ | Exact hits $N_E$ | Endpoint ties $N_R$ |
|---:|---:|---:|---:|
| 1 | $X$ | $1.45056714\,T$ | $1.09141203\,T$ |
| 2 | $0.51130608\,X$ | $0.00760717\,T$ | $0.00044553\,T$ |
| 3 | $0.35960064\,T$ | $5.03352\cdot10^{-6} L$ | $8.36696\cdot10^{-7} L$ |
| 4 | $0.00716164\,T$ | $2.44733\cdot10^{-7} L$ | $2(w_6+w_7)H$ |
| 5 | $2.44733\cdot10^{-7} L$ | $(3w_6+4w_7)H$ | $w_7H$ |
| 6 | $2.44733\cdot10^{-7} L$ | $(w_6+w_7)H$ | $(2C_{76}+C_{75})G$ |
| 7 | $(3w_6+4w_7)H$ | $(C_{73}+C_{75}+3C_{76})G$ | 0 |
| 8 | $(2w_6+3w_7)H$ | $B_{76}(233)P$ | 0 |
| 9 | $(2w_6+w_7)H$ | 0 | 0 |
| 10 | $w_6H$ | 0 | 0 |
| 11 | $C_{76}G$ | 0 | 0 |
| 12 or more | 0 | 0 | 0 |

Here $w_6=0.01227735455\ldots$, $w_7=0.00105081739\ldots$ are the
[frequencies of individual quadratic sequences](persistent-ties.md#3-a-frequency-for-every-line).
Use $C_{7e}$ and $B_{76}(233)$ from the
[record counts](record-density.md#1-constants-and-the-distribution-of-the-shift),
extending the same integral formula to $e=3$.
In particular $C_{73}+C_{75}+3C_{76}\approx0.00001497085$.
Asymptotic comparisons involving logarithms can be very slow.
No effective crossover is implied.

Two consequences illustrate the different scales.

* Among targets admitting **at least five** minimizers, the
  proportion also admitting **six** tends to one. The leading
  contribution comes from two triples meeting at one price.
* Admitting ten is much more common asymptotically than admitting
  eleven. A persistent group of nine necessarily meets another
  list on its way out. Meeting a second group of two is much rarer.

### Restricting the shift to rational numbers

Use the same notation and count only positive rational shifts below
one. In the next table $K_i=K_i(*)$ is the
[single-offset coefficient](../required-values.md#3-the-leading-constants).

| $j$ | All lists | Exact hits | Endpoint ties |
|---:|---:|---:|---:|
| 1 | $X$ | $1.45056714\,T$ | $1.09141203\,T$ |
| 2 | $(K_3+K_5+K_6+2K_7)T$ | $(K_6+2K_7)T$ | $K_7T$ |
| 3 | $(K_6+K_7)T$ | $(11w_6+8w_7)H$ | $4(w_6+w_7)H$ |
| 4 | $(9w_6+6w_7)H$ | $(6w_6+5w_7)H$ | $2(w_6+w_7)H$ |
| 5 | $5(w_6+w_7)H$ | $(3w_6+4w_7)H$ | $w_7H$ |
| 6 | $(3w_6+4w_7)H$ | $(w_6+w_7)H$ | 0 |
| 7 | $(2w_6+3w_7)H$ | 0 | 0 |
| 8 | $(2w_6+w_7)H$ | 0 | 0 |
| 9 | $w_6H$ | 0 | 0 |
| 10 or more | 0 | 0 | 0 |

Thus even the **order** of the twofold count changes when one requires
a rational shift. Both tables use the [classification of all minimizers](../queries.md)
and the [sharp bounds for rational shifts](rational-records.md).

## 2. Counting all steps except bounded offsets

First take real shifts. For $N_A(2;X)$, every generic path that
starts outside label 1 must switch before reaching the final
constant list. A path with only label 1 has a unique list.
Thus the coefficient is one minus the
[probability of the constant path](curvature.md), namely
$1-0.4886939241\ldots$.

Discard $O(\sqrt X)$ targets as in the
[single and double mark theorem](../../forward/24-count.md#1-the-constants-and-the-inputs).
These include bounded distances from all ordinary endpoints.
On every remaining open piece the unmarked state is $(A,E)=(1,0)$.
Write $p=dS+U$ and $M=dC(S)+SU+z$, with $U\ge20$ and
$C(S)=S(S-1)/2$. The [longest words](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
give these states at the successive marked offsets $z$.

| Label | 0 | 1 | 2 | 3 |
|---:|---|---|---|---|
| 2 | $(1,1)$ | | | |
| 3 | $(1,1)$ | $(2,1)$ | | |
| 5 | $(1,1)$ | $(1,1)$ | $(2,1)$ | |
| 6 | $(1,1)$ | $(1,1)$ | $(1,1)$ | $(3,2)$ |
| 7 | $(1,1)$ | $(2,2)$ | $(1,1)$ | $(3,2)$ |

At a switch **add the two states coordinatewise** before testing
$A,E$ or $R$. Different labels give different lists here. A single
marked label $d$ necessarily has a neighbor since the path ends
at 1. For $N_A(j;X)$ with $j\ge3$ the test with this single mark
is therefore $A+1\ge j$. For $E,R$ just test the marked state.
Write $I_j(x)$ for this singleton indicator for the chosen statistic,
and $J_j(x,y)$ for the test on the sum of two neighboring states.

Here is an exact formula including the second term for the entries
of order $T$ in the first table. It also defines the coefficients
of every entry of order $L$.
```math
N_V(j;X)=\mathcal K T+\mathcal W L+O(H),\qquad
\mathcal K=\sum_{d,z}K_d I_j(x_{d,z}).
```
For each $d\gt e\gt1$ and each common offset $z$, set
$x=x_{d,z},y=x_{e,z}$. Add to $\mathcal W$ the quantity
```math
-W_{de} I_j(x)I_j(y)+
W^{\rm adj}_{de}(1-I_j(x))(1-I_j(y))J_j(x,y).
```
Use the [pair integral](../../forward/24-count.md#1-the-constants-and-the-inputs)
for one common offset, so $W_{de}=\sqrt2\,\rho_{de}I^*_{de}$,
$W^{\rm adj}_{de}=\sqrt2\,\rho_{de}(I^*_{de}-I^{\rm sep}_{de})$.
The factor for two even labels must be retained.

Indeed the first term corrects a double count. The second adds
a threshold first met at the switch. A qualifying singleton is
never lost, since an adjacent switch still realizes at least
$A+1$ lists and the open piece still realizes its own $E,R$.
The [counting proof](../../forward/24-count.md#4-from-marks-to-components)
works for each chosen single offset and each common offset, with
a total error $O(H)$ for unequal offsets, triples and discarded
targets. In particular $N_A(5;X)$, $N_A(6;X)$ and $N_E(4;X)$
all have $\mathcal K=0$ and $\mathcal W=W_{76}$, from offset 3.
Labels 7 and 6 are always adjacent when they both win.

The following code lists the coefficients multiplying
$(K_2,K_3,K_5,K_6,K_7)$ and then encloses $10^{19}\mathcal W$.
Run it in [the forward directory](../../forward/README.md).
It uses the [certified pair volumes](../../forward/24-constants.md).

~~~python
from components import probability,sqrt,PI,bounds,I,S
from itertools import combinations
D=(2,3,5,6,7)
cell={2:[(1,1)],3:[(1,1),(2,1)],5:[(1,1),(1,1),(2,1)],
      6:[(1,1),(1,1),(1,1),(3,2)],7:[(1,1),(2,2),(1,1),(3,2)]}
def level(v,which):
    A,E=v
    return {'A':A+1,'E':E,'R':A*(A==E)}[which]
def pair(x,y,which):
    A,E=x
    B,F=y
    return {'A':A+B,'E':E+F,'R':(A+B)*(A==E and B==F)}[which]
W={}
for e,d in combinations(D,2):
    b=(3 if d%2==e%2==0 else 2)*sqrt(2)/(PI*PI)
    W[d,e]=probability(d,e)*b,probability(d,e,adjacent=True)*b
slack=I(-S//10**28,S//10**28)
for which,m,n in [('A',3,6),('E',1,4),('R',1,3)]:
    for j in range(m,n+1):
        mult=[sum(level(t,which)>=j for t in cell[d]) for d in D]
        total=I(0)
        for (d,e),(both,adj) in W.items():
            for x,y in zip(cell[d],cell[e]):
                a,b=level(x,which),level(y,which)
                if min(a,b)>=j:total-=both
                if max(a,b)<j<=pair(x,y,which):total+=adj
        print(which,j,mult,bounds(total+slack,19))
~~~

## 3. The entries of order $\sqrt X$

Any open-piece state with $A\ge4$ or $E\ge3$ lies on one of
[19 quadratic progressions](persistent-ties.md), and always comes
first. At the first switch the $A$ count necessarily increases
by at least one. Each of the 19 lines contributes $w_d H$
with error $O_\epsilon(X^\epsilon)$.

For real shifts and $j\ge7$ count lines having $A\ge j-1$.
For $E$ at thresholds 5 and 6 and $R$ at thresholds 4 and 5,
count lines meeting the threshold themselves. This gives the
stated coefficients, with error $O(P\log X)$. Indeed an additional
case requires a large first state and a second state with
$A\ge2$ or $E\ge1$. Two ordinary states with $A\le3,E\le2$
could otherwise only give $A\le6,E\le4$ and $R\le3$, since
only label 7 can give $R=2$ in the generic table.

Here is the bound for a second state. The first target has
$M=dC(R_0)+rR_0+h$ with bounded $r,h$. If the second label also
lies a bounded distance from one of its ordinary endpoints, the
count is $O(\log(2X))$. This includes fixed tails, stable gains,
and the triangular endpoint. To verify it, complete the two
squares. For distinct labels the resulting equation is an
indefinite norm equation with fixed nonzero right side and
nonsquare ratio, taking label 1 for the stable and label 4 cases.
The [unit argument](record-density.md#2-which-integral-solutions-give-a-switch)
gives the logarithmic bound.

The remaining second states are marked digit steps in some
label $e\lt d$. Indeed every extra list in the generic word table
includes an exact hit. Fix the offset $z$ of this second mark.
With $p=dR_0+r$ set
```math
a=2r-d,\quad D=a^2+8d(z-h),\qquad
P_0=2p-d,\quad Y=2q-e,\quad Z=2U-e ,
```
where $q=eS+U$ is the second index in the marked representation
of Section 2. We have
```math
d(Y^2-Z^2)=e(P_0^2-D).
```
On $T_0/2\lt\sqrt{2M}\le T_0$ put $B=\sqrt{T_0}$.
Then $P_0,Y=O(B^2)$, $Y-\sqrt{e/d}P_0=O(1)$ and $Z=O(B)$.
The [unit reduction](nonsquare-count.md#1-reduce-the-size-and-retain-the-residues)
therefore puts the three variables in a box of side $O(B)$
with equation $x^2-4dsl=D$.

For completeness the box has $O(B\log(2B))$ solutions, improved
to $O(B)$ for nonsquare $D$. At $s=0$ there are $O(B)$.
For $|s|=n\gt0$ we have $|x|\ll\sqrt{Bn}+1$ and
$x^2\equiv D\bmod n$. Write $\rho(n)$ for the number of roots.
The count is bounded by a constant times
$\sum_{n\ll B}\rho(n)(1+\sqrt{B/n})$.
For $D=0$, writing $n=ab^2$ with $a$ squarefree gives
$\rho(n)=b$. For nonzero square $D$, away from primes dividing
$2D$ use $\rho(n)\le\sum_{m\mid n}1$.
For nonsquare $D$ replace this by
$\sum_{m\mid n}\chi(m)$, where $\chi$ is its primitive quadratic
character. The bound follows on each prime power by lifting the
two simple roots or having none. The partial sums of this
convolution are $O(B)$ by summing the bounded character sums
over the other divisor. At the finitely many bad primes the
number of roots on each power is $O_D(1)$ by removing the fixed
valuation of $D$, so summing the bad parts costs a constant.
Thus $\sum_{n\le B}\rho(n)$ is $O(B)$ or $O(B\log(2B))$ as
claimed. Partial summation and then dyadic summation prove the
required bounds. This argument also applies with a bounded-offset
label smaller than the marked one, including $d=1$, using the
same change of variables for any distinct squarefree labels.
The necessary norm-one unit exists for each nonsquare $de$.

## 4. Seven exact hits and the highest thresholds

The [record theorem](record-density.md) treats $A\ge11,E\ge8$
and $R\ge6$. For $E\ge7$, the highest label must give at least
five exact lists and receive an additional exact mark at its
exit. A lower label below 6 gives at most one exact list, and
below 7 at most two, by [the lower-label bound](../ties.md#proof).
It suffices to consider asymptotically large targets. Bounded
offsets in both labels give only a logarithmic count.

For label 6 only $(r,h)=(0,-3)$ can contribute. The lower
labels supply $z=0,1,2$ when available, giving
$D=180,228,276$, all nonsquares. For label 7 the possibilities
are as follows.

| $r,h$ | First $E$ | Lower offset $z$ | $D$ |
|---|---:|---|---|
| $2,-1$ | 6 | $0,1,2,3$ | $65,121,177,233$ |
| $3,-2$ | 5 | 3 | 281 |
| $5,-2$ | 5 | 3 | 289 |
| $6,-3$ | 5 | 3 | 361 |

Nonsquares contribute $O(P)$ by Section 3. At $D=121$ the lower
label can be 3, 5 or 6. At 289 and 361 it must be 6.
In all three square cases
```math
2(M-z)=(R_0-1)(7R_0+b),\qquad b=4,10,12
```
respectively. Apply the [square count](record-density.md#3-why-a-square-adds-a-logarithm).
Its line parametrization uses coefficients $1,7$ and determinant
$b+7$ odd and coprime to 7. These conditions hold in all three
cases. The parity table for odd $e$ is the same for 3 and 5.
For $e=3$ the norm-one unit is $55+12\sqrt{21}$ and the remaining
phase steps $\sqrt{7i}$ are still independent with $1,\sqrt{21}$
by their distinct square classes. The same lower-label length
and phase calculation therefore gives $C_{7e}G$ per case.
There is no double counting, since the first state has a unique
exit and the lower offset is determined there. This proves the
coefficient $C_{73}+C_{75}+3C_{76}$.

## 5. What changes for rational shifts?

Every open piece contains rational points. For the terms of
order $T$, it therefore suffices to use the **open** values in
the offset table. The total number of targets with a rational
switch is $O(H)$ by the [rational switch bound](row-ties.md).
Only the real-shift test $A+1$ needs to be replaced by $A$.

For the smaller terms we need a sharper observation. A rational
switch with at least one exact list in an integer label contributes
only $O(P\log X)$ targets. When the other label is a fixed
correction, use the box argument of Section 3. When it is an
integer price, allow a pure label 1. Write $c=a/b$ in lowest
terms. On a dyadic block $L\le k\lt2L$, the
[rational counting argument](row-ties.md) gives
$ib-a=G u_i^2$ in the two labels, with bounded $G,a$ and only
$O(1)$ possibilities for the denominators and the two $u_i$.
Here $u_i\asymp\sqrt L$, $u_i\mid in_i-p_i$ for digit index
$p_i$ and length $n_i$, and $in_i-p_i=O(\sqrt L)$.
For fixed quotients $(in_i-p_i)/u_i$ the price equation leaves
$O(\sqrt L)$ choices of the two lengths. This fixes both indices
and hence the boundedly many possible lists at these lengths.
To see the last point, a winning middle word has bounded size,
and the counts of mains and ones then follow from length and index.
An exact list fixes the target itself. The factor $O(\sqrt L)$
for a variable score deficit in the general rational switch
estimate is therefore unnecessary. Summation gives $O(P)$.

Two noninteger corrections supply only two lists outside the
bounded initial range. By [the exact-hit property](persistent-ties.md)
every integer state with multiple lists contains an exact hit.
A rational switch contributing to the square-root terms beyond
the open states must therefore have an exact integer mark.
Thus the terms of order $H$ come from the open states alone, with
error $O(P\log X)$. Counting the lines of the 19-case table proves
all their coefficients. The exact zeroes follow from the
[sharp rational bounds](rational-records.md).
