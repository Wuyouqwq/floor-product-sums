# XXI C. Quantitative localization of extremal rows

Use the visible curves of [Exact hits](20-hits.md), the
[collision comparison](21-collisions.md) and the
[ordinary phase maximum](21-max.md). Take any of the three weight
vectors $w=L,A,B$ of the last note. Write $`D=(d_1,\ldots,d_r)`$ for
its winning word, $`\lambda_*`$ for its unique winning parameter and
$`S_*=f_D(\lambda_*)`$. Thus $D$ is respectively $(7,6,5,3,2)$,
$(6,5,3,2)$ or $(3,2)$. Use $\lambda=ck$ and put
```math
m_d(\lambda)=\frac{\sqrt d-1}2+\lambda\frac{d-1}{2d},\quad
t_1=1-m_{d_1},\qquad t_i=m_{d_{i-1}}-m_{d_i}\quad(i\ge2).
```
All $t_i$ are evaluated at $\lambda$ unless starred. Let
$`C_i=\sqrt{2\lambda}\,w_{d_i}/\sqrt{d_i}`$.
The result applies to any statistic satisfying
```math
\sqrt c\,N_w(k)=\Phi+O(\sqrt c),\qquad
\Phi=\sqrt\lambda\sum_{(d,P)}\frac{w_d}{d}|V_{d,P}|.           \tag{1}
```
This includes $`J_c(k), A_c(k)`$ and $B_c(k)$ by Part XX A.

## 1. Necessary and sufficient scales

Suppose $`\sqrt c\,N_w(k)\ge S_*-\eta`$ with $\eta\ge0$ and put
$\epsilon=\eta+\sqrt c$. For all sufficiently small $\epsilon$,
there is one relevant center
$`x_i=P_i z_{d_i}/d_i-k`$ for each letter of $D$ and no other
visible center. In order of increasing budget the visible arcs
occur precisely in that order. Define
```math
q_i=\frac{\delta(d_i-1)}{d_i z_{d_i}}\sqrt{2d_i k}
=\sqrt{2\lambda c}\,\frac{d_i-1}{\sqrt{d_i(1-c)(d_i-c)}},
\quad g_i=x_i-x_{i-1}\quad(i\ge2).
```
The following bounds are uniform:
```math
\begin{aligned}
|\lambda-\lambda_*|&\ll\sqrt\epsilon,\qquad
\max_i|1-x_i|\ll\epsilon,\\
(x_r-1)_+&\ll\sqrt c\,\epsilon,\qquad
g_i\ge \rho_i-O(\sqrt c\,\epsilon),\\
\rho_i&=\frac{q_i^2+q_i\sqrt{q_i^2+4t_i}}2
      =\sqrt{2\lambda c}\,(1-1/d_i)\sqrt{t_i}+O(c).
\end{aligned}                                                \tag{2}
```
In particular every $g_i\gg\sqrt c$. Here $\rho_i$ is the
separation needed for the next arc to reach its predecessor's top
no earlier than the predecessor itself. The last center may enter
from the right, so phase distance means distance modulo the lattice.
The bounds imply $`\|d_i(k+1)/z_{d_i}\|\ll\epsilon`$, and also
$`\|\sqrt{d_i}(k+1)-\sqrt{d_i}\lambda(d_i-1)/(2d_i)\|\ll\epsilon`$.
Conversely (2) with $\epsilon\to0$ and $\epsilon\ge\sqrt c$
implies $`|\sqrt c\,N_w(k)-S_*|\ll\epsilon`$.

## 2. Equality in the limiting comparison

First let $\epsilon\to0$. Bounded rows and the stable region are
excluded. In (1) the lengths and the number of columns are bounded,
so $\lambda$ stays away from zero. On any convergent subsequence
of $\lambda$ and the phases, apply the cluster comparison.
At a cluster with entering height $b$ and increasing tops
$`h_1<\cdots<h_s`$, the visible contributions are bounded by
```math
\sum_{i=1}^s C_i\big(\sqrt{h_i-y_{i-1}}-\sqrt{h_i-y_i}\big),
\qquad b=y_0\le y_1\le\cdots\le y_s,\qquad y_i\le h_i .
```
Here the local indexing is by visible tops. If the cluster is
truncated at the open endpoint one may extend the last segment
and append any missing higher top for an upper bound. After
deleting zero-length segments, an interior cut cannot maximize
this sum. Its derivative has the sign of
$`(C_i/C_{i+1})\sqrt{(h_{i+1}-y_i)/(h_i-y_i)}-1`$, increasing
strictly. The resulting complete record subsequence is realizable
in the ordered closure by the simultaneous separation argument.

Thus equality forces $`\lambda=\lambda_*`$ and the complete record
word $D$, with all its centers tending to 1. Indeed all other
words have a strict gap, and equality in the winning word has
exactly these positions. By the strict spacing and omission
inequalities at $`\lambda_*`$, all preceding marks have negative
height bounded away from zero, and omitted families cannot be
visible. Later marks stay a fixed distance beyond the row.
So along any such sequence just the $r$ centers of $D$ remain
possible. Their tops $`h_i=x_i-m_{d_i}(\lambda)`$ tend to the
strictly increasing partial sums of $`t_i^*>0`$.

At finite $c$ the first price at height $`y<h_i`$ on the $i$-th
curve is exactly
```math
x_i-q_i\sqrt{h_i-y}.                 \tag{3}
```
Since $`q_1>\cdots>q_r`$, each difference of an earlier and a
later price has positive derivative on their common interval.
The first supplier therefore changes in increasing order of $i$.
No arc can disappear asymptotically, since a missing arc gives
the strict gap for a shorter word. Passing to limits of the cuts
in the preceding display for cluster contributions shows that
each cut $y_i$ tends to $`h_i^*`$. Otherwise an interior cut could
be improved strictly, a missing segment could be deleted, or a
truncated last segment could be extended strictly. Each possibility
contradicts equality. This argument works on every subsequence.

## 3. Exact local loss

Set $`h_0=y_0=0`$, $`\Delta_i=h_i-h_{i-1}`$ and
$`s_i=\sqrt{h_i-y_i}`$, $s_0=0$. All $s_i=o(1)$, and
$\Delta_i$ stay bounded away from zero. Direct integration of
the visible lengths, or the change of variable
$`v=\sqrt{2d_i(h_i-y)}`$, gives
```math
\Phi=\sum_{i=1}^r C_i
   \big(\sqrt{\Delta_i+s_{i-1}^2}-s_i\big).        \tag{4}
```
The last loss is $`s_r=(x_r-1)_+/q_r`$. At a switch $i-1\to i$
either $`g_i\ge q_i\sqrt{\Delta_i}`$ and $s_{i-1}=0$, or
```math
g_i=q_i\sqrt{\Delta_i+s_{i-1}^2}-q_{i-1}s_{i-1}.             \tag{5}
```
This follows by comparing (3) at the preceding top or at the
intersection. It already implies $g_i\gg\sqrt c$, since
$s_{i-1}=o(1)$ and $q_i\asymp\sqrt c$. As
$`\Delta_i=t_i+g_i`$ for $i\ge2$, the zero-loss condition is
exactly $`g_i\ge\rho_i`$. Factoring the difference of square roots
in (5) gives
```math
s_{i-1}=b_{i-1}+O(b_{i-1}^2+\sqrt c\,b_{i-1}),\qquad
b_{i-1}=\frac{(\rho_i-g_i)_+}{q_{i-1}} .
```
Indeed the function $`s-(q_i/q_{i-1})(\sqrt{\Delta_i+s^2}- \sqrt{\Delta_i})`$ has derivative bounded below by a positive
constant and equals $s+O(s^2)$ near zero. Also
$`q_i\sqrt{t_i+g_i}-g_i=(\rho_i-g_i)(1+O(\sqrt c))`$.
Put $`b_r=s_r`$.

For the ordinary full records put $`p_i=C_i/(2\sqrt{t_i})`$.
By the strict tangent inequalities, $`p_1-p_i`$ is bounded below
by a positive constant for $i\ge2$. Here
$`\Delta_1=t_1+x_r-1-\sum_{i\ge2}g_i`$. By concavity,
```math
\sum_i C_i\sqrt{\Delta_i}\le
f_D(\lambda)+p_1(x_r-1)-\sum_{i\ge2}(p_1-p_i)g_i .
```
The possible positive term $`p_1(x_r-1)_+`$ is $`O(\sqrt c\,s_r)`$.
Equation (4) subtracts $`\sum C_i s_i`$ up to $O(\sum s_i^2)$.
Finally $`f_D''(\lambda_*)<0`$. It follows that
```math
S_*-\Phi\asymp
\mathcal E:=(\lambda-\lambda_*)^2+(1-x_r)_+
                   +\sum_{i=2}^r g_i+\sum_{i=1}^r b_i .       \tag{6}
```
The reverse bound follows by Taylor expansion. In fact with
$`K=-f_D''(\lambda_*)/2>0`$ we have
```math
S_*-\Phi=
K(\lambda-\lambda_*)^2+p_1^*(1-x_r)_+
+\sum_{i=2}^r(p_1^*-p_i^*)g_i+\sum_{i=1}^r C_i^*b_i
+O(\mathcal E^{3/2}).                                       \tag{7}
```
Here $\sqrt c=O(\mathcal E)$ because $r\ge2$ and the gaps are
at least a constant times $\sqrt c$. Equations (1) and (6)
prove necessity in (2).

Conversely assume (2). All $b_i=O(\epsilon)$. Equations (3),(5)
give successive cuts within $O(\epsilon^2)$ of the corresponding
tops, since the equation for a positive $s$ has the derivative
bound above. These cuts are strictly ordered. The adjacent
comparisons in (3) then imply the full comparisons, and all
earlier centers are below the row end by the gap bounds.
Thus (4) holds and (6) gives sufficiency.

## 4. The continuous optimum at the microscopic scale

With independently translated phases and the exact curves in
(1), the optimum near $`\lambda_*`$ occurs at
```math
x_r=1,\qquad g_i=\rho_i\quad(i\ge2).
```
Indeed for fixed gaps the derivative of (4) in $x_r$ is positive
below 1 and has an extra term $`-C_r/q_r`$ above 1. For fixed
$x_r$ and all other gaps the derivative in $g_i$ tends to
$`p_i^*-p_1^*<0`$ on the side $`g_i>\rho_i`$. Below $\rho_i$,
$`ds_{i-1}/dg_i=-(1+o(1))/q_{i-1}`$ by (5), and its coefficient
in (4) is $-C_{i-1}+o(1)$. The derivative there is positive.
The prescribed centers are feasible because preceding centers
have strictly negative heights. The compactness argument of
Section 2 confines the global free-phase maximum to this neighborhood.

Consequently the maximum of this continuous model, including
optimization in $\lambda$, is
```math
S_*-\sqrt c\sum_{i=2}^r(p_1^*-p_i^*)\,
         \sqrt{2\lambda_*}(1-1/d_i)\sqrt{t_i^*}+O(c).
```
To see the remainder, substitute the optimal gaps in
$`C_1\sqrt{t_1-\sum_{i\ge2}\rho_i}+ \sum_{i\ge2}C_i\sqrt{t_i+\rho_i}`$. This is smooth in
$(\lambda,\sqrt c)$ near $`(\lambda_*,0)`$, with a nondegenerate
maximum in $\lambda$ at zero shift. The new maximizing parameter
differs by $O(\sqrt c)$, affecting the value by $O(c)$.
For the actual integer count (1) has an $O(\sqrt c)$ rounding
error, so this last coefficient pertains only to the continuous model.
