# When do eleven lists first tie?

Let $S_c(M)$ be the least sum of a finite nonnegative list with
$\sum_{i\lt j}\lfloor x_i x_j+c\rfloor\ge M$, where $0\lt c\lt1$.
Ignore zeros and permutations. Write $A$ for the number of minimizing
lists and $E$ for the number scoring exactly $M$. Put $C(k)=\binom k2$
and $`C(k)<M\le C(k+1)`$.

**The first elevenfold tie occurs at $M=2\,254\,595\,376\,659$.**
Just two functions are needed near the tie. Take their minimum.

```math
\frac{5201459-866914c}{\sqrt{6-c}},\qquad
\frac{3677987-1227497c}{\sqrt{3-c}} .
```

The small positive crossing is at $c\approx2.2414546373989\times10^{-7}$. The excesses of the eleven scores over $M$ are

```math
0,0,0,0,0,0,\quad 1,1,1,\quad 2,\quad 2251 .
```

So the sum first needed for this target already suffices for 2,251
more points. Only one list gets that far.

**Theorem.** The following are the least targets over all positive
shifts. The first three rows exhaust the types with eleven minimizers.
The last two rows give the first occurrence over **all** types of the
other two [sharp bounds](../ties.md).

| Event | First target | Winning labels | $(R,S,u)$ | $(A,E)$ |
|:---|---:|:---:|:---|:---:|
| Eleven | 2,254,595,376,659 | $6\to3$ | $(866909,1225245,2252)$ | $(11,6)$ |
| Eleven | 81,130,449,746,026,579 | $6\to5$ | $(164449029,180140702,20922)$ | $(11,6)$ |
| Eleven | 1,383,768,491,788,584,540 | $7\to6$ | $(628778519,679151002,44531)$ | $(11,7)$ |
| Eight exact | 4,356,482,679,491,024,543,660 | $7\to6$ | $(35280438446,38107173392,332951)$ | $(10,8)$ |
| Six at a right endpoint | 115,649,366,528,476 | $7\to6$ | $(5748275,6208137,4267)$ | $(6,6)$ |

Every elevenfold tie and every eightfold exact hit has a **cubic
irrational** shift. Within either event the target determines the shift
and the shift determines the target. At each such sum the highest
scoring list is unique. [Rational shifts](rational-records.md) have
smaller sharp bounds. The [frequency theorem](record-density.md)
counts how often each case occurs.

The least targets use a finite calculation. The reduction below explains
why one can check the fourth row without scanning $10^{21}$ targets.

## 1. The lists forced by equality

The [global bounds](../ties.md) require $k\ge1000$ and $ck\lt1.91$
at any of the three records. Two distinct labels $d\gt e$ must tie.
A winning integer test in row $d$ has entries $(i-c)/\sqrt{d-c}$
with $1\le i\le d$. Write its index, length and target as

```math
p=dR+U,\qquad n=R+U-H,\qquad M=dC(R)+UR+b,
\qquad 0\le H\le d-2 .
```

Its lists are exactly the longest qualifying partitions of $p$.
For the lower integer label write $q=eS+u$, $m=S+u-G$. The
[lower-label bound](../ties.md#proof) gives $u\ge13$.
The only possibilities at the higher label are as follows.

| Event | $d$ | $(U,H,b)$ | Excesses in this row, with multiplicity |
|:---|---:|:---:|:---|
| Eleven | 6 | $(5,0,-2)$ | $0^{[5]},1^{[3]},2$ |
| Eleven | 7 | $(5,0,-2)$ | $0^{[5]},1^{[2]},2$ |
| Eight exact | 7 | $(9,4,1)$ | $0^{[6]},1$ |
| Six at a right endpoint | 7 | $(10,4,1)$ | $0^{[5]}$ |

Indeed the lower label supplies at most two lists below 6, at most
three below 7, and at most one at a right endpoint. For exact hits
alone it supplies at most one below 6 and two below 7. In the
[finite longest-word enumeration](longest-ties.md#5-reproducing-the-enumeration)
keep $R=6$, where all comparisons have stabilized. The following
filter after the construction of `data` gives exactly the four lines.
The bound on $p$ and $U\le12$ give $R\gt6$ in any actual high row here.

~~~python
for (U,R,H,b), A,E,peak,_ in data:
    if R == 6 and (len(A) >= {6:9,7:8}.get(d,20) or
                   d == 7 and (len(E) >= 6 or peak and len(A) >= 5)):
        print(d, U, H, b, len(A), len(E))
~~~

For the lower label [the rule at $u\ge13$](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
gives precisely the following integer cases, with
$M=eC(S)+uS+z-hu$.

| Higher row in the table | $e$ | $h$ | $z$ | $G$ |
|:---|:---|---:|:---|:---|
| First | 3 or 5 | 1 | 1 or 2 respectively | 0 |
| Second or third | 6 | 1 | 3 | 0 |
| Fourth | 2, 3, 5 or 6 | 0 | 0 | 0 |
| Fourth | 5 or 6 | 0 | 1 | 3 |
| Fourth | 6 | 0 | 2 | 4 |

At $h=1$ this row contributes one excess $u-z$ and either one
exact hit for $e=3,5$ or two for $e=6$. At $h=0$ the sole list is
exact. In particular $E=8$ forces $A=10$. Only the fourth line of
the higher table also allows a pure or noninteger lower price.

For each integer pair the switch must solve

```math
(p-cn)^2(e-c)=(q-cm)^2(d-c).                               \tag{1}
```

The counts alone do not certify a switch. Both tests must be on the
lower envelope. By [the crossing rule](switch-thousand.md) the higher
label loses there as $c$ increases and can never return. In the
elevenfold case the same target cannot give two different higher labels.
If both were possible, at zero the row 6 price would be lower than
the row 7 price. In fact for $U=5,b=-2$ the intercept is

```math
p/\sqrt d=\sqrt{2M+4+(10-d)^2/(4d)}+\sqrt d/2 ,
```

strictly smaller at 6 than at 7 for the targets in question. The row
tests are fixed throughout this range of shifts. The crossing rule
therefore excludes the row 7 win. This proves uniqueness of the shift
given the target for either event.

## 2. An exact search on a shorter interval

Put $a=2U-d$, $P=2p-d$, $Y=2q-e$, $Z=2u+e(2h-1)$ and

```math
D=a^2+8d(z-b).
```

The two equations for the target are equivalent to

```math
P^2=8d(M-b)+a^2,\qquad
d(Y^2-Z^2)=e(P^2-D).                                         \tag{2}
```

In particular $2(M-z)=(S-h)(e(S-h)+Z)$. Here $S\gt h$ since
$u=O(\sqrt k)$ by [the length bound](switch-thousand.md#1-bounds-for-the-integer-and-fixed-tests).
More explicitly $u\le e+\sqrt{2(\sqrt e(k+1)+e+1)+6e}$.

There is a one-sided bound independent of the target,

```math
0\lt Y-\sqrt{e/d}\,P\lt2 .                                 \tag{3}
```

The lower price must be strictly higher at zero. This gives the lower
bound $\sqrt{de}-e\gt0$ in (3). The index $q$ equals
$`I_e=\lceil(e+\sqrt{8eM-\kappa_e})/2\rceil`$ by the
[integer index formula](../by-length.md#why-there-is-only-one-integer-index-per-row).
Here $\kappa_e\ge0$, while $P^2-8dM=a^2-8db\gt0$. These give the
upper bound.

To test all $M\le X$, take $P_0=\lfloor\sqrt{8d(X-b)+a^2}\rfloor$.
Choose a unit $L=A_0+B_0\sqrt{de}$ of norm one of order $X^{1/4}$,
using the powers in [records.py](../records.py). The change

```math
x=A_0P-dB_0Y,\qquad y=A_0Y-eB_0P
```

has integer inverse obtained by negating $B_0$. It preserves (2).
In particular $x=P/L-dB_0(Y-\sqrt{e/d}P)$ and
$y=\sqrt{e/d}P/L+A_0(Y-\sqrt{e/d}P)$. Thus, with
$J=\lfloor P_0/(2A_0-1)\rfloor$,

```math
-2dB_0\le x\le J,\qquad 0\lt y\le J+2A_0,\qquad
\frac{y-Z}{2}\frac{y+Z}{2}=\frac{e(x^2-D)}{4d}.             \tag{4}
```

The factors are integers. If $B_0$ is even, $A_0$ is odd and
$y\equiv Y\equiv Z\bmod2$. The only odd $B_0$ used occurs at
$(d,e)=(7,5)$ with even $A_0$ and odd $P,Y,Z$.
Also $x\equiv A_0a\bmod 2d$ for even $B_0$, and modulo $d$
otherwise.

For each $x$ in (4) try the positive divisors of the absolute value
on the right. A negative product is allowed. At zero take every
$y=Z$ in the interval. This covers all positive $y,Z$. Reverse the
change of variables, check the required residues, the target range
and $q=I_e$. Test the strict signs in (1) at $0$ and $1.91/k$.
Finally check adjacency on the actual lower envelope with the
[exact polynomial comparison](../curves.py). The decimal shift
never enters these decisions.

The short sieve in `factors` removes a prime at both of its square
root residues when first encountered. For $x^2\gt2D$ any remaining
prime divisor must exceed $x$. Otherwise the earlier index $x-p'$
for that prime $p'$ would also have its square congruent to $D$.
If this earlier index is exactly $r=\sqrt D$, use $r-p'$ when
$p'\le r$, or $p'-r$ otherwise. The latter cannot equal $r$ since
all integral $r$ here exceed one. The remaining positive part is
less than $x^2$, so is either one or prime. The bounded initial range
uses trial division. The extra primes $2,3,5,7$ cover the multiplier
in (4).

For the sixfold endpoint also check the other prices. A pure exact hit
has $M=C(k+1)$, and stable tails and row 4 require $M=C(k)+j$,
$j=1,2$. Every other fixed tail in a lower row requires
$M=H_e(q)+j$, $1\le j\le3$, by the [selection table](../all-targets.md).
Consequently some $e\in\{1,2,3,5,6\}$ has a square within $24e$
of $8eM$. The routine `other_endpoints` checks this necessary
condition at every $M=7C(R)+10R+1$ up to the proposed first
endpoint and checks the remaining prices exactly. There are no
additional solutions.

Run `python -B records.py` from [inverse](..). For each line of the
first table the search includes the stated bound and returns just
the one displayed solution. The first three searches are separate
because they give the first target **for each pair**.

## 3. Why a shift cannot be reused

Consider eleven minimizers or eight exact hits. Section 2 now gives
$k\ge2\,000\,000$. Write
$W=dn-p$, $V=em-q=(e-1)u$, $f=d-e$. Then $W=25,30,26$
for the first three possible higher rows in Section 1, respectively.
We shall use

```math
.37k\lt n\lt .42k,\qquad m\gt .40k,\qquad
26\le V\le12\sqrt k .
```

These follow directly from $P^2=8dM+O(1)$ with the constants in (2),
$q=I_e$ and the explicit bound on $u$ above.

Set $t=\sqrt{(d-c)/(e-c)}$. The unsquared price equality gives
$t=(p-cn)/(q-cm)$ and $c=(et^2-d)/(t^2-1)$. Hence $c$ and $t$
generate the same field. Substitution gives

```math
F(t)=-Vt^3+(W-fn)t^2+(V+fm)t-W=0 .                         \tag{5}
```

One root is the actual $t\gt1$. Another lies strictly between
zero and $1/V$, since
$F(1/V)=1-W+f(m-n/V)/V+(W-1)/V^2\gt0$.
Their sum with the third root is $(W-fn)/V\lt-40$, so the third
root is below $-40$.

In lowest terms a rational root would have absolute numerator at
most $W\le30$ and denominator at most $V$. This excludes both
other roots. For the actual root $t=a'/b'$ rationality would imply
$c\ge1/((a')^2-(b')^2)\gt1/900$, contradicting $ck\lt1.91$.
Thus (5) is irreducible.

Under $t\mapsto(et^2-d)/(t^2-1)$ the small root gives a conjugate
in $(d,d+.01)$, and the negative root gives one in $(e-.01,e)$.
Thus the conjugates of the shift recover both labels. For a fixed
record and pair the constant term of (5) is known, so the entire
polynomial is determined by its root. Its coefficients recover
$V,n,m$, hence $p,q$ and $M$.

In fact even the two records cannot share a shift. The only common
label pair would be $(7,6)$. Passing from eleven to eight exact hits
would multiply (5) and thus $p,q,n,m,u,S$ by $\gamma=26/30$.
The lower relation $M=6C(S)+uS+3-u$ gives

```math
M'-\gamma^2 M=(\gamma^2-\gamma)(q+u)/2+3(1-\gamma^2).
```

The higher relation gives the same left side as
$(\gamma^2-\gamma)p/2+C'-\gamma^2 C$, where
$C=(49-121)/56$ and $C'=(49-65)/56$. These are incompatible since
$p-q-u\gt .18k$ from (2), $q=I_6$ and the bound on $u$.
