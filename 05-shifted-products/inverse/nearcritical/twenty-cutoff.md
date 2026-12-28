# Last exceptional rows between shifts one twentieth and one sixteenth

Write $a_d=(d-c)/(1-c)$, $`Q_d=\sqrt{a_d}`$, $C(k)=\binom k2$ and
$E=k+1$. All prices are normalized. In this interval the
[stable formula](../stable-formula.md) has a single jump, of size
one at $`J_k=k-2+2Q_2`$. Let $k_0(c)$ be the least row from which
that formula holds for every budget in every row.

**Theorem.** For each
$(k,h,t)$ in the following display define
```math
q_k=\frac{E+\sqrt{E^2-4ht}}{2h},\qquad
\gamma_k=\frac{q_k^2-2}{q_k^2-1},
\qquad
(k,h,t)\in\{(57,39,3),(52,35,4),(47,31,5)\}.
```
Then
```math
\boxed{
\begin{array}{c|r|r}
\text{shift}&\text{last exceptional row}&k_0(c)\\ \hline
[1/20,\gamma_{57})&57&58\\
{}[\gamma_{57},\gamma_{52})&52&53\\
{}[\gamma_{52},\gamma_{47})&47&48\\
{}[\gamma_{47},1/16]&45&46
\end{array}}
```
At the right endpoint this agrees with the
[next interval](thirteen-offers.md). Each transition is caused by
a price reaching the excluded row endpoint $E$.

## Only rows 45 through 63 matter

Row 45 always improves on stability. Indeed $`31Q_2+2/Q_2`$ gives
gain two and is increasing in $c$, reaching $`991/\sqrt{465}<46`$
at $c=1/16$. Rows $k\ge64$ are stable by the
[uniform bound](sharp-uniform-bound.md) since $`64/20>6-2\sqrt2`$.

We use the [coverage theorem](thirteen.md) only in the remaining nineteen rows. Any improvement
in one of them requires an offer with $h$ copies of $Q_d$ and $t$
copies of $1/Q_d$ for $d=2$ or $3$, with
```math
L=hQ_d+t/Q_d\lt E,\qquad B=dC(h)+ht\gt C(k).
```
A gain of one would also require $`L<J_k`$. The cheapest relevant
offers found below all have gain at least two.

Put $A=a_d(1/20)$. Necessarily $`t<hA`$, since otherwise
$`ht<E^2/4`$ and $`h^2<E^2/(4A)`$ imply $`B<3E^2/8<C(k)`$.
Hence $L$ increases strictly with $c$. Testing affordability
at the left endpoint gives
```math
B\lt h(E\sqrt A-d/2)-(A-d/2)h^2. \tag{1}
```

For $d=3$, $A=59/19$ and $`\sqrt A<30/17`$. The maximum of the
quadratic in (1) is below $C(k)$ since
```math
\frac{61}{19}k(k-1)-\left(\frac{30E}{17}-\frac32\right)^2
=\frac{2116z^2+99404z+186741}{21964}\gt 0,\qquad z=k-45.
```
This excludes all $d=3$ offers in these rows.

## Eight integer checks for $d=2$

Here $A=39/19$ and $`\sqrt A<43/30`$. Set
$F(x)=x(43E/30-1)-20x^2/19$ and $x_0=(2k-8)/3$.
The function $F$ increases up to $x_0$ and
```math
C(k)-F(x_0)=\frac{21z^2+677z+2716}{1710}\gt 0 .
```
By (1), $`h>x_0`$. Now put $p=2h+t$, so $B=h(p-1-h)$.
The score and price bounds give
```math
1+2\sqrt{C(k)+1}\le p
\lt \frac{43E}{30}-\frac{x_0}{19}=\frac{797k+897}{570}.
```
For fixed $p$ the price is $`(p+(a_2-2)h)/Q_2`$, increasing in $h$.
The smallest integer $h$ attaining positive gain is
```math
h=\left\lceil\frac{p-1-\sqrt{(p-1)^2-4(C(k)+1)}}2\right\rceil,
\qquad t=p-2h .
```
Indeed the quadratic is maximal at $(p-1)/2$ and the interval
between the two roots contains an integer. If the discriminant is
zero then $p$ is odd, and otherwise the interval has length at
least one.

The eight checks below use $R=741E^2-(19p+h)^2$. Its sign tests
the strict price inequality at $1/20$ since $L=(19p+h)/\sqrt{741}$
there.

| $k$ | $p$ | $h$ | $t$ | $B-C(k)$ | $R$ |
|---:|---:|---:|---:|---:|---:|
| 45 | 64 | 31 | 2 | 2 | 12947 |
| 47 | 67 | 31 | 5 | 4 | 6848 |
| 49 | 70 | 31 | 8 | 2 | 179 |
| 52 | 74 | 35 | 4 | 4 | 4988 |
| 54 | 77 | 35 | 7 | 4 | -2479 |
| 57 | 81 | 39 | 3 | 3 | 2640 |
| 59 | 84 | 39 | 6 | 5 | -5625 |
| 62 | 88 | 43 | 2 | 1 | -196 |

The following integer calculation reproduces the table.

```python
from math import isqrt

for k in range(45, 64):
    K = k*(k-1)//2
    lower = 2 + isqrt(4*K + 3)
    upper = (797*k + 896)//570
    for p in range(lower, upper+1):
        D = (p-1)**2 - 4*(K+1)
        h = (p-isqrt(D))//2
        t = p-2*h
        gain = h*(p-1-h)-K
        R = 741*(k+1)**2 - (19*p+h)**2
        print(k, p, h, t, gain, R)
```

Thus exactly five rows among $45,\dots,63$ can improve on stability. Each has one
surviving index $p$, and at its cheapest positive gain the score
already exceeds the stable maximum. Consequently the row is
exceptional exactly when $`L<E`$. The price increases to $E$ at
the larger quadratic root $q_k$ given above. Using the same
formula for row 49 as well, substitution of the rational endpoints
into $`(ha_2+t)^2-E^2a_2`$ gives
```math
\begin{aligned}
0.05023&\lt \gamma_{49}\lt 0.05024,\\
0.05211&\lt \gamma_{57}\lt 0.05212,\\
0.05494&\lt \gamma_{52}\lt 0.05495,\\
0.05865&\lt \gamma_{47}\lt 0.05866 .
\end{aligned}
```
In particular row 49 disappears while row 57 is still exceptional.
Row 45 persists throughout, proving the displayed cutoff.
