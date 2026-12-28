# XXV A. Three separate intervals from three equal products

Let $S_c(M)$ be the least original sum giving score at least
$M$ and $E_M\subset(0,1)$ the shifts at which a minimizer
scores exactly $M$. The [run criterion](../inverse/sharp/exact-components.md)
gives at most three connected components. We count **generic**
examples, away from the first two targets and the last one in a row.
As usual $C(k)=k(k-1)/2$.

**Theorem.** For all sufficiently large $Y$, at least
```math
\gg Y^{1/4}(\log Y)^4                    \tag{1}
```
distinct targets $`Y/3<M<2Y/3`$ have the following properties.

* Writing $M=C(k)+j$, one has $`.05k<j<.15k`$.
* The strict winners as the shift increases have labels
  $7,6,5,3,2,1$, with exact-score marks $1,0,1,0,1,0$.
  In the three marked labels the integer tests all have offset zero.
* The three components of $E_M$ and both intervening gaps each
  have length $\gg Y^{-1/2}$. All three components lie below
  $Y^{-1/2}$.

The constants are independent of $Y$. The proof uses the
[all-target theorem](../inverse/all-targets.md), the
[descending paths](../inverse/sharp/all-paths.md), and the
[subspace theorem in Part XI](11-counting.md). The exponents of
the four logarithms come from four independently chosen scales.

## 1. A path and its arithmetic requirements

Put $`t=\sqrt{2M},\ R_0=(1+\sqrt{1+8M})/2`$,
$`b_i=(\sqrt i-1)/2,\ \alpha_i=(i-1)/(2i)`$, and
$`\mathcal D=\{1,2,3,5,6,7\}`$. On the interior of the cells in
[the exact-hit rule](../inverse/sharp/exact-density.md#2-parametrizing-the-rare-targets)
the index and intercept are
```math
p_i=\lceil\sqrt i(R_0+b_i)\rceil,\qquad
Y_i=p_i/\sqrt i-R_0\in (b_i,b_i+1/\sqrt i).
```
For label 1 this gives $p_1=k+1$. For $`i>1`$ an offset-zero
hit is supplied by
```math
2M=R_i S_i,\qquad S_i=i(R_i-1)+2U_i,\qquad
p_i=iR_i+U_i,\qquad U_i\asymp\sqrt t .                 \tag{2}
```
For any hit in this range, including higher offsets, a necessary
condition is that
```math
(2p_i-i)^2-8i(M-z)\ \text{is a square for some}\
                  z\in\{0,1,2,3\}.                   \tag{3}
```
Indeed the integer-cell score is $`iC(R_i)+R_iU_i+z`$.
Interior here always means separated from both endpoints by fixed
positive margins. The ordinary scores at $`p_i,p_i-1`$ then exceed
and miss $M$, respectively, by order $t$, so the bounded
exceptions and fixed tails in the lookup do not intervene.

Choose reference intercepts $y_i$ by $y_7=.827$ and
```math
y_e=y_d+(\alpha_d-\alpha_e)\lambda_{de}
\quad\text{on consecutive pairs of }(7,6,5,3,2,1),
\qquad (\lambda_{de})=(.04,.08,.12,.16,.25).
```
All lie strictly inside their cells and $`.91<y_1<.92`$.
The successive crossing times strictly increase, hence these are
the consecutive strict minimum lines $`y_i+\alpha_i z`$ for
$z\ge0$. The same order holds with strict margins at sample
points on each piece in sufficiently small open neighborhoods.
At $c=z/R_0$ the normalized prices minus $R_0$ are
$`Y_i+\alpha_i z+o(1)`$, uniformly for $0\le z\le 1$, by the
[integer-price expansion](../inverse/sharp/exact-density.md#3-averaging-at-fixed-label).
The descent theorem now forces exactly the stated path, with
the last switch before $.3/R_0$. Taking $Y_1$ close to $y_1$
also forces $`.05<j/k<.15`$, since $j/k=1-Y_1+O(1/k)$.

We impose (2) on labels $2,5,7$. To force both misses, choose a
different prime $`p>7`$ for each pair $(i,z)$ in (3) with
$i=3,6$. Require $M\equiv5\pmod p$. A residue of $p_i$
making (3) a nonsquare exists since $x^2-8i(5-z)$ is square,
including zero, for at most $(p+1)/2$ residues. This follows
by counting $(x-y)(x+y)=8i(5-z)$. Combine the conditions on each
$p_i$ modulo the fixed product $q$ of the eight primes.
Pure ones miss as $`j<k`$. All claimed interval lengths then
follow from the strict sample intervals and the switch rule.

## 2. Eight factors and four scales

Index $`d_1=2,d_2=5,d_3=7`$ by $i=1,2,3$. In expressions with
three different subscripts use $`\{i,j,l\}=\{1,2,3\}`$.
Take eight positive pairwise coprime integers
$`H,G,a_1,b'_1,a_2,b'_2,a_3,b'_3`$. Only $G$ is even. Set
```math
R_{d_i}=H b'_i a_j a_l,\qquad S_{d_i}=G a_i b'_j b'_l,\qquad
2M=HG\prod_i a_i b'_i.
```
Thus $`U_{d_i}`$ in (2) is integral. Modulo $q$ require $H=10$
and all seven other factors equal to 1. These conditions give
$M=5\bmod q$. Define
```math
\theta_i=\sqrt{d_jd_l},\quad u_i=H a_i,\quad v_i=G b'_i,\quad
l_i=\log\frac{v_i}{\theta_i u_i},\qquad
\chi_i=\frac{l_j+l_l-l_i}{2}.
```
In particular $`\theta_j\theta_l=d_i\theta_i`$.
The two factors in (2) now have ratio
$`S_{d_i}/(d_iR_{d_i})=\exp(2\chi_i)`$. Consequently
```math
U_{d_i}=\sqrt{d_i}\,t\sinh\chi_i+d_i/2,\qquad
Y_{d_i}=b_{d_i}+t(\cosh\chi_i-1)+O(1/t)                      \tag{4}
```
for the index computed by (2). Being in the open intercept interval
automatically identifies this integer with the required ceiling.

Let $X=Y^{1/4}$, $\eta=10^{-4}$. Choose powers of two
$`H_0,G_0,W_1,W_2`$ independently in
```math
X^\eta\le H_0,G_0\le X^{2\eta},\qquad
X^{1/6}\le W_1,W_2\le X^{1/6+\eta},\qquad
W_3=\frac{X^{1/2}H_0G_0}{W_1W_2}.
```
All $W_i\ge X^{1/6}$. Take $`H/H_0,G/G_0`$ in $(1,1+\epsilon)$
for a sufficiently small fixed $`\epsilon>0`$.
Let $A=70^{-1/6}$, $`c_i=\sqrt{2(y_{d_i}-b_{d_i})}`$. Require
```math
u_i/(\sqrt X W_i)\ \text{near } A,\qquad
X l_i\ \text{near } c_j+c_l .                           \tag{5}
```
All neighborhoods can be taken fixed and open. Since
$\prod\theta_i=70$ and $`t=\sqrt{\prod u_iv_i}/(HG)`$,
the ratio $t/X^2$ is as close to 1 as desired.
Also $X\chi_i$ is close to $`c_i>0`$. Thus (4) has the required
margins, $`U_{d_i}\asymp X`$ and $`Y/3<M<2Y/3`$.

Choose integers $`A_i,B_i`$ with
$`L_i=A_i+B_i\theta_i\asymp\sqrt X,\ A_i^2-\theta_i^2 B_i^2=1`$
by taking powers of $6+\sqrt{35},15+4\sqrt{14},19+6\sqrt{10}$,
respectively. Use the unimodular changes
```math
\binom{u_i}{v_i}=
\begin{pmatrix}A_i&B_i\\\theta_i^2B_i&A_i\end{pmatrix}
\binom{x_i}{s_i}.
```
In $`(x_i,s_i)`$ choose rectangular boxes of sides comparable to
$W_i$ inside (5), with both coordinates $O(W_i)$. Indeed
```math
v_i\pm\theta_i u_i=L_i^{\pm1}(s_i\pm\theta_i x_i).
```
The linear map from $`(x_i,s_i)/W_i`$ to
$`(u_i/(\sqrt XW_i),\sqrt X(v_i-\theta_i u_i)/W_i)`$
has determinant one and bounded entries. Its target contains a
fixed open rectangle by (5). This also proves uniformity in the
choice of powers and scales.

## 3. The three remaining phases

We need the three coordinates
```math
p_2\sqrt{e/2}/q\bmod1,\qquad e=1,3,6           \tag{6}
```
in a fixed open box. Indeed
$`\sqrt e(R_0+b_e)=p_2\sqrt{e/2}+\sqrt e(b_e-Y_2)`$.
For each $e$, choosing the ceiling residue modulo $q$ and
the gap to that ceiling in a fixed open interval prescribes an
open arc modulo $q$. For $e=1$ any residue will do. Shrinking
the neighborhood of $Y_2$ in (5) makes a single box work for
all our choices. We prove uniform distribution of (6) on each
of the boxes above even in arbitrary residue classes of all six
variables modulo $F=m_0 HG$ with $m_0$ any fixed even integer.

Fix a nonzero Fourier character and put
$`\beta=(h_1/\sqrt2+h_3\sqrt{3/2}+h_6\sqrt3)/q`$.
The numbers $`1,1/\theta_1,1/\theta_2,1/\theta_3,\beta`$
are rationally independent, by their distinct square classes.
We have
```math
p_2=1+\frac{\mathcal P}{2HG},\qquad
\mathcal P=2v_1u_2u_3+u_1v_2v_3 .
```
Let $C$ be the coefficient of $`x_1x_2x_3`$ after the change of
variables and $C_i$ that of the monomial with $x_i$ replaced by
$s_i$. These integers satisfy
```math
C=\tfrac12\theta_1 L_1L_2L_3+O(X^{-1/2}),\qquad
C_i=C/\theta_i+O(X^{-1/2}).
```
Indeed $\mathcal P$ equals
```math
\frac1{4\theta_1}\sum_{\sigma_1\sigma_2\sigma_3=1}
       \sigma_1\prod_i L_i^{\sigma_i}(s_i+\sigma_i\theta_i x_i).
```
The three nonleading terms all have two negative exponents.

For any positive integer $m$ and $`\delta>0`$, this implies
```math
\|mC\beta\|\gg_\delta
          m^{-4-\delta}X^{-\delta}.          \tag{7}
```
Apply the subspace theorem to $mC,mC_i,n$, where $n$ is nearest
to $mC\beta$, using the forms $`mC,\ mC_i-mC/\theta_i,\ n-mC\beta`$.
Their product is $`O(m^4\|mC\beta\|)`$ and the height is
$O(m X^{3/2})$. No exceptional proper rational subspace can occur
for unbounded $X$, by dividing its equation by $mC$ and using
the independence just proved. Using exponent $\delta/2$ suffices.

Fix the three $s_i$. On each of the three progressions in $x_i$
the lengths $`N_i\asymp W_i/F`$ exceed $X^{.16}$ for large $X$.
For fixed $J$, average over $J$ translates first in the first
variable and then in the second, using Cauchy–Schwarz each time.
The fourth power of the absolute normalized character sum is
```math
\ll J^{-1}+O_J(N_1^{-1}+N_2^{-1})
    +\max_{1\le h,k\le J}
      \min\left(1,\frac1{N_3\|hkCF^3\beta/(2HG)\|}\right).
```
Indeed after two nonzero differences the phase is linear in the
third progression with just the indicated slope. In (7) we have
$m=hk F^3/(2HG)\ll_J X^{8\eta}$. Taking $\delta=.01$, then
$X\to\infty$ and $J\to\infty$, proves uniform cancellation.
The Fourier criterion gives uniform distribution on each class,
hence also on any union of these classes. No growing-modulus loss
is needed in averaging the relative errors.

## 4. Coprimality and distinct targets

First impose only the parity and modulo-$q$ conditions and
pairwise coprimality at primes up to a fixed $B$ including those
of $2q$. Let $m_0$ be the fixed joint modulus. For fixed $H,G$
and prescribed classes of $`a_i,b'_i`$ modulo $m_0$ the conditions
on $`u_i,v_i`$ are residues modulo $`m_0H,m_0G`$, respectively.
The unimodular maps give a union of full classes modulo $F$ of
density $1/(m_0^2 HG)$ for each $i$. Each coordinate interval
contains many full periods. In particular before the fixed residue
tests the six-variable count for given $H,G$ is comparable to
```math
\prod_i\frac{W_i^2}{HG}\asymp\frac X{HG}.
```
Then sum over $H,G$, using equidistribution in fixed residue
classes on their intervals with weights $1/H,1/G$.
The density of the fixed tests is bounded below independently
of $B$. At every extra prime $p$ it is the probability that
at most one of eight independent residues vanishes, which is
$1-O(p^{-2})$. By Section 3, imposing (6) in the required open
box still leaves $\gg X$ choices per scale tuple with uniform
lower constant, for sufficiently large $X$ depending on $B$.

For $`B<p\le X^{.02}`$, two specified factors being divisible by
$p$ costs $O(X/p^2)$ choices. Indeed, impose the divisibilities
on the small factors directly, and on each large pair by requiring
$`u_i,v_i`$ divisible by $H,G$, with the corresponding modulus
multiplied by $p$ for each required divisibility. The period
$pHG$ is still much smaller than each $W_i$. A required
divisibility of $H$ or $G$ has relative cost $O(1/p)$
in its interval, including when there is no multiple.
The total discarded here is $O(X/B)$.

Larger primes cannot divide $H,G$. Within one pair they must
divide both $`x_i,s_i`$ by unimodularity. There are at most
$`O(W_i^2 X^{-.02}+W_i\log X)`$ such pairs, using $p\ll W_i$
since the zero vector is excluded. For two different pairs first
fix one offending factor. It has $O(1)$ prime divisors above
$X^{.02}$. At the other pair a specified row of a unimodular
matrix must vanish modulo $p$, costing $`O(W_i^2/p+W_i)`$
points. Both estimates are $o(W_i^2/(HG))$ uniformly. Other
variables retain their elementary lattice counts. Choosing $B$
large, then $X$ large, proves the required $\gg X$ after all
coprimality restrictions.

Finally $M$ determines each ceiling, then the positive large
$U_i$ uniquely by the quadratic identity underlying (3), and
hence each factorization (2). Each of the eight factors is recovered
by taking the gcd of the three sides in its membership pattern,
since the patterns are distinct and the factors pairwise coprime.
The chosen scale boxes are disjoint by taking the relative windows
in $`H,G,u_1,u_2`$ narrower than a factor of two. There are
$\gg(\log X)^4$ scale tuples, proving (1).
