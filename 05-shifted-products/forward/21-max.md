# XXI B. The extremal ordinary phases for three record weights

Write $\mathcal D=(2,3,5,6,7)$ and put
```math
r_d=\frac{d-1}{2d},\qquad m_d(\lambda)=\frac{\sqrt d-1}{2}+r_d\lambda,
\qquad a_d(\lambda)=1-m_d(\lambda),\qquad s_d=1/\sqrt d.
```
In the ordinary phase problem, the marks of family $d$ in $(0,1)$
are a translate of the lattice of spacing $s_d$, restricted to the row.
A mark at $x$ offers height $x-m_d(\lambda)$. Start with record height
zero and read the marks in increasing order of $x$. If a new record
of family $d$ raises the height by $`\Delta>0`$, assign it the value
```math
\sqrt{2\lambda W_d\Delta},\qquad W_d=\frac{w_d^2}{d}.
```
Allow limits of strictly ordered configurations, including approaches
to the right endpoint from below. The optimization here concerns this
ordinary record functional. [Part XXI A](21-collisions.md) handles
overlapping windows and transfers the maximum to the discrete problem.

## 1. Result

For a decreasing word $`D=(d_1,\ldots,d_n)`$ define
```math
t_1=a_{d_1},\qquad t_i=a_{d_i}-a_{d_{i-1}}\quad(i\ge2),
\qquad
f_D(\lambda)=\sum_i\sqrt{2W_{d_i}\lambda\,t_i(\lambda)}.
```
Write $`t_i(\lambda)=\alpha_i+\beta_i\lambda`$. For each of the three
rows below the unique maximizing parameter $`\lambda_*`$ is the root in
$`0<\lambda<a_{d_1}(0)/r_{d_1}`$ of
```math
\sum_{i=1}^n
\sqrt{W_{d_i}}\,
\frac{\alpha_i+2\beta_i\lambda}{\sqrt{\alpha_i+\beta_i\lambda}}=0 .
\tag{1}
```
The exact maximum in the ordered closure is $`f_D(\lambda_*)`$.
The two decimal columns give strict **lower endpoints** of intervals
of widths $10^{-14}$ and $10^{-12}$, respectively.

| Weights $w$ in order $\mathcal D$ | Record order $D$ | $`\lambda_*`$ | Maximum |
|---|---|---:|---:|
| $L=(1,1,2,3,3)$ | $7,6,5,3,2$ | 0.38029306857801 | 1.256510638876 |
| $A=(1,2,3,4,4)$ | $6,5,3,2$ | 0.56436657652988 | 1.834288300622 |
| $B=(1,1,1,1,1)$ | $3,2$ | 1.47792882615472 | 1.018837639054 |

Every maximizing sequence has the indicated positive record order
eventually, with all its record positions tending to $1$ from the
left. Each limiting increment is the corresponding $`t_i(\lambda_*)`$.
In particular for $L$ the five increments are approximately
$.01414160,.10265808,.11304910,.27736146,.19060971$.

## 2. The feasible words

The attainable heights decrease with the index at fixed position.
In particular the sum of record increments is at most $a_2(\lambda)$
when there is a positive record. Thus we can assume $`\lambda<3.18`$.
There is at most one positive mark for each of $5,6,7$, since
$`a_d(0)<s_d`$ for those indices, and at most two for each of $2,3$.

Take the cutoffs $C=1.2561,1.81,.99$ in the order of the table.
For $0\le\lambda\le.17$, Cauchy–Schwarz bounds the squared total by
```math
2(.17)a_2(0)\left(\sum_{d\in\mathcal D}W_d+W_2+W_3\right)\lt C^2.
```
For $\lambda\ge.17$ the index three cannot repeat because
$`a_3(.17)<s_3`$. If two records of index two occur, the first one is
before every positive mark of any other family, since its position
is at most $`1-s_2<m_3(0)`$. These two marks differ in position by
exactly $s_2$. In particular the first increment is at most
$`a_2(\lambda)-s_2`$.

Hence all nonempty record words lie among 586 candidates. Take all
325 nonempty words of distinct indices, then also prefix a two to
each of the 261 containing a two. For any such word $D$, with
increments $\Delta_i$, the record positions must satisfy
```math
x_i=m_{d_i}+\sum_{j\le i}\Delta_j .
```
It follows from $`x_1\le\cdots\le x_n\le1`$ that
```math
\sum_i\Delta_i\le a_{d_n}(\lambda),\qquad
\Delta_i\ge(a_{d_i}(\lambda)-a_{d_{i-1}}(\lambda))_+
\quad(i\ge2). \tag{2}
```
Use also $\Delta_1\ge0$ and the upper bound on $\Delta_1$ in the
repeated case. These necessary conditions suffice for the upper
bounds. They allow arbitrary small positive separations and their
ordered limits.

## 3. The winning word

For a decreasing word the lower bounds in (2) for $i\ge2$ are
exactly $t_i$, and $`\sum_i t_i=a_{d_n}`$. Putting every position at
the right endpoint gives $f_D$. This function is strictly concave
on the interval in (1), since each $`\alpha_i>0`$ and
```math
\frac{d^2}{d\lambda^2}\sqrt{\lambda(\alpha_i+\beta_i\lambda)}
=\frac{-\alpha_i^2}{4(\lambda(\alpha_i+\beta_i\lambda))^{3/2}} .
```
Its derivative has opposite infinite limits at the two ends. Thus
(1) specifies a unique value. At this value the certificate below
checks
```math
\frac{W_{d_1}}{t_1(\lambda_*)}\gt
\frac{W_{d_i}}{t_i(\lambda_*)}\qquad(i\ge2). \tag{3}
```

The score $`J(\lambda,\Delta)=\sum_i\sqrt{2W_{d_i}\lambda\Delta_i}`$
is jointly concave by concavity of the geometric mean. At
$`(\lambda_*,t(\lambda_*))`$ its derivative in $\Delta_i$ is
$`p_i=\sqrt{\lambda_* W_{d_i}/(2t_i(\lambda_*))}`$. For every feasible
point of this word, (2) and (3) give
```math
\sum_i p_i(\Delta_i-t_i(\lambda))
=p_1\left(\sum_i\Delta_i-a_{d_n}(\lambda)\right)
+\sum_{i\ge2}(p_i-p_1)(\Delta_i-t_i(\lambda))\le0 .
```
Use the supporting tangent of $J$ and the affinity of $t_i$ to get
```math
J(\lambda,\Delta)\le f_D(\lambda_*)+
f_D'(\lambda_*)(\lambda-\lambda_*)=f_D(\lambda_*).
```
Equality forces all the $t_i$ increments and then $`\lambda=\lambda_*`$
by strict concavity. Thus within this word every record must occur
at $1$ in the ordered closure.

## 4. Excluding every other word

For a parameter interval $`[p,q]\subseteq[.17,3.18]`$ use the total
budget $`a_{d_n}(p)`$, the lower bounds of (2) at $p$, and the cap
$`a_2(p)-s_2`$ if index two occurs twice. This relaxes (2) throughout
the interval.
Indeed the positive lower bounds come from descents, where their
slopes are positive. For the objective replace $\lambda$ by $q$.

For a total budget $M$ and lower bounds $l_i$, the maximizer of
$`\sum_i\sqrt{W_{d_i}\Delta_i}`$ has
$`\Delta_i=\max(l_i,\theta W_{d_i})`$ with $`\sum_i\Delta_i=M`$.
This follows by equalizing the marginal derivatives on free
coordinates. Starting from the proportional split, fix violated
lower bounds and repeat on the remaining coordinates. Each such
step decreases the free multiplier. If the first-coordinate cap
is violated, fix that coordinate at its cap and solve once more
on the others. The one-coordinate optimum is concave as a function
of this coordinate, so this restriction is exact.

The rational computation in Section 6 uses outward rounding and
successive bisection only on intervals where this upper bound
has yet to fall below $C$. The 585 competing words require
1,573, 1,195 and 1,078 terminal intervals, respectively. In every
case their upper bounds are strictly below $C$. This also gives a
strict gap excluding all other words in any maximizing sequence.
The feasible closure of the remaining word is compact on the
bounded parameter interval, so the equality conditions of Section 3
give the claimed convergence.

## 5. Realizing the limit inside the row

At each winning parameter $`a_d(\lambda_*)<s_d`$ for all indices in
the winning word, and omitted families have $`a_d(\lambda_*)<0`$.
For small fixed $`\epsilon>0`$ prescribe
$x_i=1-(n+1-i)\epsilon$. The preceding lattice mark of each family
has negative height. The prescribed marks lie strictly inside the
row and give the desired record order. Their total tends to
$`f_D(\lambda_*)`$ as $\epsilon$ decreases to zero.

For the shifted lattice $z_d=\sqrt{(d-c)/(1-c)}$, marks of bounded
position obey, when $`kc\to\lambda_*`$,
```math
\frac{Pz_d}{d}-k
=\frac{P-\sqrt d\,k}{\sqrt d}+r_d\lambda_*+o(1).
```
The numbers $1,\sqrt2,\sqrt3,\sqrt5,\sqrt6,\sqrt7$ are rationally
independent by the sign changes in the multiquadratic field.
Thus the rotation by $(\sqrt d)_{d\in\mathcal D}$ modulo one is dense,
with bounded gaps of visits to every fixed open box by compactness.
For each fixed small $\epsilon$ choose open phase boxes giving the
stated ordering, with errors smaller than $\epsilon^2$. One can
take $k$ within bounded distance, depending on the box, of
$`\lambda_*/c`$. First let $c$ tend to zero at fixed separation, then
let $\epsilon$ tend to zero. This realizes the ordinary lower bound
for the maximum over rows, without counting the next integer itself.

## 6. Reproducible rational certificate

The [certificate](jump_max.py) encloses each square root with integer square roots at
denominator $10^{22}$. The three tests in (1) use the signs of
the derivative at the specified bracketing endpoints. All numerical
checks use the Python standard library with assertions enabled. Run `python -B jump_max.py` to reproduce the counts.
