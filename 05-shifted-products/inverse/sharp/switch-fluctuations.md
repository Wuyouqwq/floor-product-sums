# How precisely do switch locations reveal the scores?

When the minimizing label changes as the shift $c$ increases,
record the switch position $c_{de}$ from label $d$ to $e$.
For typical targets a first approximation comes from intersecting
two lines. Their first correction depends on the sizes of the
small coordinates. **The next correction determines how many
points the winning lists overshoot by.** A whole path gives
an invertible triangular system.

Throughout use $t=\sqrt{2M}$, $\lambda=tc$, and the
[two roundings](score-law.md#1-two-roundings-give-the-answer).
Use the actual phases of the given target in the approximations.
Limit statements hold for a uniform target through $X$ as
$X\to\infty$, also conditional on any typical path.

## 1. The first two corrections

Define
```math
 \begin{gathered}
 A_d=\sqrt d/2+w_d,\qquad \alpha_d=(1-1/d)/2,\qquad
 \beta_d=(3-2/d-1/d^2)/8,\\
 \sigma_d=\sqrt{2d w_d},\qquad
 a_d=\frac{d-1}{d^{3/2}}\sigma_d,\qquad b_d=\frac{d-1}{\sqrt d},\\
 V_d(x)=\beta_d x^2+\alpha_d A_d x,\qquad
 U_d=Z_d-1/2 .
 \end{gathered}
```
Set $U_1=0$. In particular $a_1=b_1=V_1=0$.
Write $\Delta f=f_d-f_e$ at an adjacent switch, and put
```math
 x=\frac{A_e-A_d}{\Delta\alpha},\qquad r=\frac{\Delta a}{\Delta\alpha}.
```
Then
```math
 \boxed{\displaystyle
 t c_{de}=x+\frac{rx}{\sqrt t}
  +\frac1t\left(r^2x-\frac{\Delta V(x)}{\Delta\alpha}
         -\frac{x}{\Delta\alpha}(b_d U_d-b_e U_e)\right)
  +O(t^{-3/2}) .}                                              \tag{1}
```
The error is uniform on compact interiors of the phase regions
where the path is fixed. As usual one discards arbitrarily small
fixed neighborhoods of the boundaries before passing to the limit.

Indeed the normalized price of row $d\gt1$ is
```math
 \frac{T_d}{\sqrt{1-c}}=
 (t+A_d)\sqrt{\frac{1-c/d}{1-c}}
 -\frac{(d-1)c u_d}{d^{3/2}\sqrt{(1-c/d)(1-c)}} .
```
Use $u_d=\sqrt t\,\sigma_d-d U_d+O(t^{-1/2})$ from the score
formula and expand with bounded $\lambda$. Subtracting $t$ gives
```math
 A_d+\alpha_d\lambda-\frac{a_d\lambda}{\sqrt t}
       +\frac{V_d(\lambda)+b_d\lambda U_d}{t}+O(t^{-3/2}).
```
This also holds for the constant normalized price in row 1.
The difference of the two derivatives tends to the positive
number $\Delta\alpha$. Substitution and the mean value theorem
give (1). The first correction at a final switch agrees with
the [one-switch estimate](../plusone/inverse-switches.md#size-of-the-correction-to-the-last-switch)
after translating the conventions for the scale and intercepts.

## 2. The random part telescopes

From the measured switch position form
```math
 Y_{de}=\frac{\Delta\alpha}{x}
   \left(r^2x-\frac{\Delta V(x)}{\Delta\alpha}
                 -t\left(tc_{de}-x-\frac{rx}{\sqrt t}\right)\right).
```
Conditional on the limiting intercepts, the joint limiting law
over the path is that of the successive differences
```math
 Y_{de}\ \longrightarrow\ b_d U_d-b_e U_e ,
 \qquad U_d\ \text{independent uniform on }(-1/2,1/2)
 \quad(d\gt1).
```
This is the [joint rounding law](score-law.md#2-independent-uniform-variables).
The final nonpure row has a single uniform term. Every earlier
difference has a trapezoidal density. Nonadjacent differences
are independent in this limit. Adjacent ones share just the
middle term, with conditional covariance $-b_e^2/12$ for
$d\to e\to f$. These are statements about the limiting distribution,
without a moment assertion across nearly degenerate paths.

If the labels are $d_1,\ldots,d_m,1$, let $d_{m+1}=1$. Summing
from the end recovers all the residuals, hence the leading
parts of all the excesses:
```math
 \frac{E_{d_i}}{\sqrt t}
 =\sigma_{d_i}
 \left(\frac12+\frac1{b_{d_i}}
     \sum_{j=i}^{m}Y_{d_jd_{j+1}}\right)+O(t^{-1/2}).
```
In particular precision $o(t^{-2})=o(M^{-1})$ in the original
shifts suffices to recover these normalized scores with vanishing
error, on compact interiors.

## 3. Exact recovery by integer rounding

The same precision actually recovers the **integer counts**.
Suppose the target and path are known and each measured switch
has error $o(t^{-2})$. Start with the known pure price of
$p_1$ copies. At the preceding switch compute
```math
 n_d=
 \frac{p_d-(p_e-c n_e)\sqrt{(d-c)/(e-c)}}{c},
 \qquad n_1=p_1 .
```
Here $n_d=R_d+u_d$ by equality of the two prices.
At a switch in a compact interior, $c\asymp1/t$.
The numerator has derivative $O(t)$ and size $O(1)$ at the
true switch. On the measurement interval the derivative of the
quotient is $O(t^2)$. Thus rounding to the nearest integer
gives $n_d$ exactly for sufficiently large targets. Continue
backwards, always using the recovered integer. Then
$R_d=(p_d-n_d)/(d-1)$ and $u_d=p_d-dR_d$ give the exact scores.
This proof uses the exact equality of prices and requires no
estimation of a fractional part at an integer boundary.
