# The labels decrease. The scores can occur in any order.

Fix a large integer target $M$ and increase the shift $c$ from
zero to one. On each open piece take a list of **least sum**
scoring at least $M$. Record how far its actual score exceeds $M$.

**Theorem.** On a set of targets of density one, the scores on
different open pieces are distinct. The final piece scores most.
**All orders of the earlier scores occur with positive natural
density**, even after prescribing any one of the
[32 typical paths](../plusone/inverse-switches.md).

On the full path $7,6,5,3,2,1$ this gives **120 possible orders**.
Here are two extremes. The same six rational shifts work in both
examples. Each listed score comes from the unique minimum-sum
list at that shift, up to order and zeros.

| $10^{12}c$ | Label | Excess at $M=2\,940\,013\,377\,868\,499\,602$ | Excess at $M=2\,940\,013\,377\,861\,453\,515$ |
|---:|---:|---:|---:|
| 30 | 7 | 33,650 | 27,651 |
| 34 | 6 | 23,438 | 33,526 |
| 40 | 5 | 13,979 | 38,055 |
| 70 | 3 | 11,408 | 42,085 |
| 110 | 2 | 9,750 | 76,147 |
| 120 | 1 | 2,351,796,674 | 2,358,842,761 |

In the first column of excesses the score drops at four successive
switches. In the second it rises every time. In fact just 3,000
terms of **one arithmetic progression** realize every ordering
at these same six shifts. See [the short verification and the
local law](score-windows.md). The same region also contains a
[rare reversal in the number of distinct entries](../required-values.md).

## 1. Two roundings give the answer

Put $t=\sqrt{2M}$, $s_d=\sqrt{d-c}$,
$\mathcal D=\{1,2,3,5,6,7\}$. In every row define
```math
 p_d=\lceil\sqrt d\,t+d/2\rceil,\qquad
 w_d=\frac{p_d-\sqrt d\,t-d/2}{\sqrt d},\qquad
 A_d=\sqrt d/2+w_d,\qquad \alpha_d=(1-1/d)/2 .
```
Use $p_1$ copies of $s_1$ in row 1. For $d\gt1$ write $p=p_d$,
```math
 \begin{aligned}
 D_d&=\sqrt{(p-d/2)^2-2dM},\qquad
 \rho_d=(p-d/2-D_d)/d,\\
 R_d&=\lceil\rho_d\rceil,\qquad
 Z_d=R_d-\rho_d,\qquad u_d=p-dR_d.
 \end{aligned}
```
Take $R_d$ copies of $s_d$ and $u_d$ copies of $(1-c)/s_d$.
Its cost $T_d$ and excess $E_d$ are **exactly**
```math
 \boxed{\quad T_d=\frac{p-c(R_d+u_d)}{s_d},\qquad
 E_d=D_d Z_d-\frac d2 Z_d^2 .\quad}                            \tag{1}
```
Indeed $R_d$ is the first integer on the increasing side reaching
the target for $B(r)=pr-dr(r+1)/2$, with $B(\rho_d)=M$.
The derivative there is $D_d$. Thus $B(R_d)-M$ gives (1).
In particular
```math
 D_d^2=2dtw_d+dw_d^2,\qquad u_d=D_d+d(1/2-Z_d).
```

**An explicit shortcut.** Outside $O(X^{3/4})$ targets through $X$,
the smallest of these six sums is the exact answer for **all**
$0\le c\lt1$. At every positive shift take just the tied rows
to get **all** minimum-sum lists. Here is a sufficient exclusion
test for the shortcut.

* Exclude $M\le 10^4$ and distances at most 200 from the integers
  $H_d(p)=\lfloor(2p-d)^2/(8d)\rfloor$ in each of the six rows.
* At $p=p_d$, $d\gt1$, also exclude $M-B(R_d-1)\le3$.

The first set costs $O(\sqrt X)$ targets. In the second,
$p=O(\sqrt X)$ and $u_d=O(X^{1/4})$ by the formula for $D_d$.
For each pair $p,u_d$ there are at most three targets.
Outside both sets all [short corrections](../compact.md) disappear.
The index is $p_d$ and $u_d\ge13$, since small $u_d$ would force
$H_d(p)-M\le(u_d+d/2)^2/(2d)$ by the second test and $B(R_d-1)\lt M$.
The [large-tail table](longest-ties.md#4-the-counts-far-below-the-ordinary-endpoint)
now leaves only the baseline, even when all tied lists are retained.
Indeed the previous cell misses by more than its greatest bonus
and its successor admits an extra word only within three points
of that previous baseline. Row 1 uses $C(p_1)$, with $C(n)=\binom n2$.
These claims also follow from the [six-pair inverse](../six-pairs.md)
and the [complete selection rule](../all-targets.md).

## 2. Independent uniform variables

Sample $M$ uniformly from the positive integers through $X$.
As $X$ tends to infinity the following variables have a joint limit
with **independent** components:
```math
 (\sqrt d\,w_d)_{d\in\mathcal D},\qquad
 (Z_d)_{d\gt1},\qquad
 (R_d\bmod Q,\ u_d\bmod Q)_{d\gt1},\qquad M\bmod Q.
```
The continuous components are uniform on $[0,1]$, the others
uniform on $\mathbb Z/Q\mathbb Z$, for any fixed positive
integer $Q$. Limits throughout refer to joint distributions,
including when restricted to an event of positive probability
with null boundary.

To prove this, first take $M=C(k)+vk+O(1)$ with fixed $0\lt v\lt1$.
Then $t=k+v-1/2+O(k^{-1})$, $w_1\to1-v$. For $d\gt1$ put
$L=210Q$ and
```math
 y_{d,k}=\{(\sqrt d(k+v-1/2)+d/2)/L\},\qquad
 \theta_d=\lceil Ly_{d,k}\rceil-Ly_{d,k}.
```
These five phases $y_{d,k}$ are jointly uniform, by independence
of $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$. Off fixed neighborhoods
of the endpoints and jumps, $p_d\bmod L$ equals
$\lceil Ly_{d,k}\rceil\bmod L$, and
$\sqrt d\,w_d=\theta_d+O(k^{-1})$. The two limiting quantities,
bin number and distance to the end of the bin, are independent.
Also
```math
 \frac{\rho_d}{Q}
 =\frac{p_d}{dQ}-\frac1{2Q}
  -\sqrt k\,\frac{\sqrt{2\sqrt d\,\theta_d}}{dQ}+O(k^{-1/2}).
```
Since $dQ\mid L$, the first term modulo one is fixed by the
bin number. The [joint rounding lemma](joint-rounding.md) therefore
gives independent uniform $\rho_d\bmod Q$ conditional on the
limiting phases. Thus the rounded $R_d\bmod Q$ and the residuals
$Z_d$ are independent uniforms. Replacing $p_d$ by $u_d=p_d-dR_d$
preserves uniformity of the residue pairs. The removed neighborhoods
can be arbitrarily small.

Finally prescribe any residue of $M$ modulo $Q$ and run through
the $k/Q+O(1)$ admissible targets in each row. Sampling those
in increasing order by quantile $v\in(0,1)$ gives
$M=C(k)+vk+O_Q(1)$. For each fixed $v$ the preceding limit
persists under weighting by $k$, by partial summation. Integrate
over $v$ by bounded convergence. A final incomplete row has
negligible weight. This proves the assertion over all targets.

## 3. Conditional score law

Read the winning labels from the lower envelope of
```math
 A_d+\alpha_d\lambda,\qquad \lambda=tc\ge0 .
```
As in the [path calculation](../plusone/inverse-switches.md),
this gives the correct sequence of pieces on a density-one set.
Indeed after dividing costs by $s_1$ and subtracting $t$ the
approximation holds with vanishing error on $0\le\lambda\le4$
together with its first derivative. The pure row wins thereafter
by [stability](../stable-formula.md). Boundaries have measure zero.

Given these limiting intercepts the excesses of the nonpure
pieces, divided by $(2M)^{1/4}$, are **independent uniforms on**
```math
 \left[0,\sigma_d\right],\qquad \sigma_d=\sqrt{2d w_d} .
```
This follows directly from (1) and Section 2. The last excess
divided by $\sqrt{2M}$ tends to $w_1$, positive almost surely.
Thus collisions have density zero. Every prescribed ordering of
the nonpure pieces has positive conditional probability since
their intervals overlap in an interval of positive length.
For instance the probability that row $d$ scores more than row
$e$ given these intercepts is $\sigma_d/(2\sigma_e)$ when
$\sigma_d\le\sigma_e$, and $1-\sigma_e/(2\sigma_d)$ otherwise.
The orders generally have unequal probabilities.

The integer residues give further information about the
[arithmetic of the multiplicities](score-arithmetic.md).
The same independent variables also describe the
[second correction to the switch locations](switch-fluctuations.md).
