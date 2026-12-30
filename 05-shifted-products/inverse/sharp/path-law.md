# One probability formula for every path

How often do the winning labels of $S_c(M)$ change as $c$
increases? Sample the target uniformly up to $X$ and let
$X\to\infty$. Count a change of label once, even if the formula
within label 1 changes later.

| Number of changes | Limiting probability |
|---:|---:|
| 0 | .4886939241235 |
| 1 | .4803239539758 |
| 2 | .0307292596497 |
| 3 | .0002525202176 |
| 4 | $3.4196846724\cdot10^{-7}$ |
| 5 | $6.4935433156\cdot10^{-11}$ |
| 6 | 0 |

Thus **96.90% of targets** need at most two formulas over the
entire shift range. The mean number of changes is
$0.54254140212646\ldots$. This is also the limiting mean number
of length calculations in [simultaneous evaluation](../prepare.md).
Here the exceptional targets requiring fixed tails have zero
density. The [six-change example](seven-window.md) belongs to
a different sampling problem.

**Theorem.** One integral of an affine product over a simplex
cut by one inequality, or a section of that simplex, gives every
path probability in all the following experiments. Write
$M=C(k)+j$, $C(k)=\binom k2$, $1\le j\le k$.

1. Sample all positive targets up to $X$.
2. Fix $j$ and sample the rows $k$ up to $Y$.
3. Choose one $j\ge3$ per row with $j/k\to v$ and sample the rows
   up to $Y$, where $0\le v\le1$.

Use the limits $X,Y\to\infty$. In the third experiment the
probabilities are piecewise polynomials in $v$ of degree at most
five. In the first two experiments and at rational $v$, all
answers belong to $\mathbb Q(\sqrt2,\sqrt3,\sqrt5,\sqrt7)$.
For example the frequency of $765321$ in the first experiment is
```math
 -\frac{119}{460800}\sqrt5-\frac{33889}{54432000}\sqrt{35}
                       +\frac{11}{21600}\sqrt{70}.
```
This is the same small positive number as in the
[direct calculation](../plusone/inverse-switches.md#exact-density-of-the-full-sequence).

## 1. The position in the row matters

At offset $j=1$ there are 15 paths of positive frequency, at
$j=2$ there are 61, and at each fixed $j\ge3$ there are 31.
The respective mean numbers of changes are
$1.1019125371,\ 1.1317599544,\ 1.1521006118$ to ten decimals.
[Which paths can ever occur?](positions.md) also settles the
exceptions of zero density.

For $j\ge3$ with $j/k\to v$, let $\mu=1-v$,
$a_i=(\sqrt i-1)/2$, $b_i=a_i+1/\sqrt i$.
At every position the number of paths with positive frequency is
```math
 \boxed{\quad
 2^{\,\#\{i\in\{2,3,5,6,7\}:a_i\lt\mu\}}
        -[\mu\ge b_2].\quad}                                   \tag{1}
```
As one moves from the beginning to the end of a row the successive
counts are $31,\ 32,\ 16,\ 8,\ 4,\ 2,\ 1$. The extra path
at the first transition is the constant label 1.

Indeed the five nonpure lines have independent intercepts
$Y_i$ uniform on $[a_i,b_i]$ and slopes $\alpha_i=(1-1/i)/2$.
Label 1 is the horizontal line at $\mu$. A nonempty decreasing
sequence of nonpure labels starting at $d$ can occur exactly when
$a_d\lt\mu$. Necessity follows at zero. For sufficiency the upper
bound at 2 in [the path construction](positions.md#1-which-paths-have-positive-frequency)
is easiest when $\mu\le b_2$. For larger $\mu$ the hardest pair
is still first and last nonpure labels both 7, at $\mu=1$.
That pair passes the strict test. The pure path requires $\mu\lt b_2$.
One may couple the limiting paths for all positions using the same
five intercepts. Lowering $\mu$ simply cuts the nonpure sequence
shorter. This is a statement about the distributions. Different
positions in one actual row need not use the same phases.

To check the line model put $\lambda=kc$. For $j/k\to v$ the
first index of row $i$ outside the short exceptions is
$\lceil\sqrt i(k+v+a_i)+o(1)\rceil$. The five phases are jointly
uniform over $k$ by independence of the square classes. Removing
a shrinking neighborhood of the integer boundaries costs density
zero. Subtract $k+v$ from normalized prices and use the
[uniform expansion](../seven-rows.md). This gives the claimed
intercepts and slopes. At fixed $j=1,2$ instead subtract $k$,
keeping the two deterministic lines below. For uniform targets
$Y_1$ is independently uniform on $[0,1]$ by
[the six-line law](../plusone/inverse-switches.md). Equivalently
average the third experiment over uniform $v$.

## 2. Switch durations as coordinates

Take a decreasing path $d_0,\ldots,d_m=1$. Write
$\mathcal D=\{2,3,5,6,7\}$. Only at $j=1,2$ may the path
contain 4. Use the following data.

| Experiment | $p$ | Constraint label $l$ | Cap $q$ | Additional variable |
|:---|:---|---:|:---|:---|
| All targets | 1 | 2 | $b_2$ | $x_0=1-Y_1$ |
| Fixed $j=1$ | $13/\sqrt5-5$ | 4 | $2/3$ | None |
| Fixed $j=2$ | $4\sqrt5-8$ | 4 | $5/6$ | None |
| Position $v$, including $v=0$ for fixed $j\ge3$ | $1-v$ | 2 | $b_2$ | None |

For the $m$ nonpure pieces let $x_h$ be the duration in $\lambda$
multiplied by $g_h=\alpha_{d_{h-1}}$, $1\le h\le m$.
Take all $x$ nonnegative. Put
```math
 r_{ih}=\min(1,\alpha_i/g_h),\qquad
 r_{i0}=1\ \text{if present},\qquad
 z_i=p-r_i\cdot x,\qquad s=p-\sum_h x_h .
```
The sum includes $x_0$ when present. The first intercept is $s$.
For each active label $i$ the intercept must be $z_i$. For each
inactive label it must be at least $z_i$. In fact $z_i$ is the
largest value of the envelope minus $\alpha_i\lambda$. This
maximum is at the vertex where the slopes pass $\alpha_i$, or
at zero for a label above the first. Summing the slope differences
gives the stated formula.

Use these constraints:
```math
 \sum_h x_h\le p-a_{d_0},\qquad
 r_l\cdot x\ge p-q .                                           \tag{2}
```
When 4 is active use **equality** in the second constraint.
In that case take the density with respect to $q$, or equivalently
the derivative in $q$ of the integral with the inequality, holding
$p$ fixed. The lower bounds on active intercepts all follow from
$s\ge a_{d_0}$. The smallest upper endpoint among the nonpure
random labels is $b_2$, and $z_i\le z_2$. In the cases with a
fixed 4 the inequality implies $z_2\le(p+2q)/3\lt b_2$.

Let $R$ denote the labels of $\mathcal D$ absent from the path.
Then the answer is
```math
 \boxed{\displaystyle
 \sqrt{1260}\left(\prod_{h=1}^m
      \frac{\alpha_{d_{h-1}}-\alpha_{d_h}}{g_h}\right)
 \int_{(2)}\ \prod_{i\in R}\left(b_i-\max(a_i,z_i)\right)\,dx .} \tag{3}
```
For a fixed endpoint and no switches, take probability zero in
the cases with label 4 available. Otherwise the probability is
$\prod_{i\in\mathcal D}\min(1,[\sqrt i(b_i-p)]_+)$.
The free-endpoint case of no switches is already covered by (3).

To see the Jacobian, the differences between adjacent intercepts
are their slope gaps times the corresponding switch positions.
Changing positions to durations has determinant one. Scaling
durations divides by $\prod g_h$. When the final intercept is
free its derivative in $x_0$ has absolute value one. The five
uniform densities multiply to $\sqrt{1260}$. Integrating inactive
intercepts gives the factors in (3). If 4 is active, first give
its intercept unit density on a neighborhood of $q$, then take
the section at $q$. The same determinant applies.

## 3. Evaluation using only field arithmetic

Only an inactive label above $d_0$ can require clipping at $a_i$.
There $z_i=s$. Split $s$ at the corresponding $a_i$.
A piece $L\le s\le U$ is the difference of the two simplexes
$\sum x_h\le p-L$ and $\sum x_h\le p-U$, using the same
polynomial on both and retaining the cut in (2).

For a monomial $\prod x_h^{m_h}$ on a simplex in $n$ variables
of sum at most $H$ with $r_l\cdot x\ge R_0$, put
$N=n+\sum m_h$. Form the $N+1$ nodes consisting of zero and
$m_h+1$ copies of each weight $r_{lh}$. Use the divided difference
of order $N$ at these nodes:
```math
 \boxed{\displaystyle
 \left(\prod_h m_h!\right)
 [w_0,\ldots,w_N]\ \frac{[Hw-R_0]_+^N}{N!}.}                  \tag{4}
```
For a section lower the exponent and the factorial from $N$
to $N-1$, leaving the order and nodes unchanged. Repeated nodes
use derivatives divided by the derivative factorial.

For a short proof split $x_h$ into a sum of $m_h+1$ nonnegative
variables. This gives the monomial factor divided by
$\prod m_h!$. Include the unused simplex mass as the zero-weight
node. On the unit simplex integration of
$f^{(N)}(\sum w_i t_i)$ gives $[w_0,\ldots,w_N]f$:
integrating along the segment that exchanges mass between the
first and last coordinates gives exactly the divided-difference
recursion by the fundamental theorem of calculus. The initial
case is evaluation at one point. Apply this to the truncated power
in (4), using limits for repeated nodes. The $N$-th derivative
gives the indicator times $H^N$, precisely the scale factor.
Differentiating in the cap gives the section formula.
At the two prescribed sections no knot lies at the cut. Indeed
a knot would require $q=p-r(p-a_i)$ with rational $0\lt r\le1$.
For $r=1$ neither prescribed cap is an endpoint. Otherwise the
positive $\sqrt5$ coefficient from $p$ cannot cancel in the
right-hand side.

The weights are rational and the other data are in the stated
field for rational $v$. For varying $v$ each monomial integral
is piecewise polynomial. Its degree is at most the number of
duration coordinates plus the number of inactive random labels,
which is five in the third experiment.

## 4. Reproduction

Run from [inverse](../README.md). Omit `--exact` for decimal display.

~~~powershell
python -B sharp/path_law.py
python -B sharp/path_law.py --offset 1
python -B sharp/path_law.py --offset 2 --exact
python -B sharp/path_law.py --position 1/10
~~~

The [evaluator](path_law.py) stores rational coefficients of the
16 square classes. It tests zero coefficient by coefficient and
determines signs by enclosing the radicals with rational bounds.
Every distribution is checked for nonnegative entries and an
**exact** sum of one before conversion to decimals.
