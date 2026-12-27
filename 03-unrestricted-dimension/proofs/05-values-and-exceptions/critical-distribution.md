# Probability that the minimum number of exceptions exceeds the critical scale with at most three distinct positive values

We use the notation of [The median minimum number of exceptions and the coverage count with at most three distinct positive values](median-and-coverage-bounds.md). Among exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$ consider only those with at most three distinct positive values. After removing all occurrences of a mode, let $R_3(M)$ be the minimum number of remaining positive entries, setting it to $\infty$ if no such optimizer exists. Choose an integer uniformly from $1\le M\le X$ and denote probability and expectation by $\Pr_X,\mathbb E_X$. Put
```math
 H(X)=(\log X)^{1/4}\sqrt{\log\log X}.
```

**Upper bound on the right tail.** There is an absolute constant $A$ such that for every fixed $t\ge1$,
```math
 \boxed{\displaystyle\limsup_{X\to\infty}
 \Pr_X\{R_3(M)>tH(X)\}\le A/t^2 .} \tag{1}
```
The [article on the median](median-and-coverage-bounds.md) showed that this upper limit tends to zero as $t\to\infty$. Equation (1) gives a rate of decay. The same constant $A$ works for all fixed $t$. In taking the limit we must first fix $t$ and then let $X\to\infty$. We cannot directly substitute $t$ growing with $X$.

**Available multiplicity pairs.** We also have a counting result more precise than (1). Put $B=\lfloor tH(X)/3\rfloor$ and count the distinct integer pairs $(b,c)$ satisfying
```math
 B\le b\le1.01B,\qquad 1.02B\le c\le1.03B,
```
for which target $M$ has an exact optimizer with exactly three distinct positive values, two occurring $b,c$ times respectively and the third more than $c$ times. Count a pair only once regardless of the number of choices of values. Denote this count by $N_t(M)$, suppressing its dependence on $X$. For every fixed $t>0$,
```math
 \begin{aligned}
 \mathbb E_X N_t &\asymp t^2,\\[0pt]
 \boxed{\displaystyle \mathbb E_X\frac1{1+N_t}\asymp\frac1{1+t^2}.}
 \end{aligned} \tag{2}
```
Here and below a two-sided estimate means the lower and upper limits as $X\to\infty$ have the corresponding positive constant lower and upper bounds, with constants independent of $t$. In particular,
```math
 \limsup_{X\to\infty}\Pr_X(N_t\le k)\ll\frac{k+1}{1+t^2}
 \qquad(k\ge0),\qquad
 \limsup_{X\to\infty}\Pr_X(N_t\ge u t^2)\ll 1/u
 \qquad(u>0). \tag{3}
```
The two bounds in (3) follow by applying Markov's inequality to $(1+N_t)^{-1}$ and $N_t$, respectively. Taking $k$ to be zero gives (1), since
```math
 \{R_3>tH(X)\}\subseteq\{N_t=0\},\qquad
 \Pr_X(N_t=0)\le\mathbb E_X\frac1{1+N_t}.
```
Finding even one pair gives $R_3\le b+c<tH(X)$. Conversely, even if the two intervals contain no admissible pair, other multiplicities may still give fewer exceptions.

**Probabilities of intervals near the left endpoint.** There exist absolute constants $0<c<C$ and $t_0>0$ such that for each fixed $0\le s<t$,
```math
 \limsup_{X\to\infty}\Pr_X\{sH(X) \lt R_3\le tH(X)\}
 \le C(t^2-s^2).
```
If also $t\le t_0$, we have the corresponding lower bound
```math
 \liminf_{X\to\infty}\Pr_X\{sH(X) \lt R_3\le tH(X)\}
 \ge c(t^2-s^2).
```
Thus for $R_3/H(X)$, **every subsequential limiting distribution has a probability density** $f$. Almost everywhere,
```math
 0\le f(t)\le 2Ct\quad(t>0),\qquad
 f(t)\ge 2ct\quad(0 \lt t \lt t_0).
```
In particular, even if we choose the integer $k$ depending on $X$, the proportion with $R_3=k$ tends to zero uniformly. Section 8 proves the interval bounds and can be read independently of the right-tail estimate.

Equation (2) gives two-sided bounds for the count of multiplicity pairs. For $R_3$ itself, two-sided estimates for interval probabilities currently extend only to $t_0$. Whether $t^{-2}$ is the correct order of the right tail and whether the limiting distribution is unique both remain open.

## 1. Two changes to the earlier proof

We refer to the [article on the median](median-and-coverage-bounds.md) as the earlier article and prefix its equation numbers with “earlier”. We use the quaternary count with congruences in earlier (17) and its elementary proof in Section 9 of that article, as well as the collision factorization in earlier (22). We give the other strengthened estimates here. Both changes keep the constants independent of $t$.

1. The earlier proof approximated the product of weights at small primes by upper and lower inclusion–exclusion bounds. We now use a nonnegative inclusion–exclusion upper bound directly as a weight, dividing by its **exact mean** in the independent model. This lets us sieve throughout up to $Y^\delta$ for a fixed positive constant $\delta$.
2. Prescribing residue classes at many small primes in the earlier proof reduced the available multiplicity pairs. We now fix only an absolutely bounded number of primes. At each other prime first average the local densities of the rows, then normalize by the reciprocal of that average. The key is to verify that the sum of squares remains uniformly bounded even after multiplication by the squares of these reciprocals.

Write $T_u=u(u-1)/2$. Suppose the minimum sum is $p/\sqrt d$ with $`d\in\{1,2,3,5,6,7\}`$, $p=dn_0+j$ and $0\le j<d$, and the deficit is $h=dT_{n_0}+n_0j-M$. The exceptional numerators are $du+r,dv+s$ and the main numerator is $d$, with $(r,s)$ chosen as follows.
```math
 \begin{array}{c|c}
  \text{Case}&(r,s)\\\hline
  d=1&(0,0)\\[0pt]
  d=2,\ j=1&(0,1)\\[0pt]
  d=6,\ j\text{ odd}&(2,1)\\[0pt]
  \text{Otherwise}&(1,1)
 \end{array}
```
Call a multiplicity pair $i=(b,c)$ a row. Require $br+cs\equiv j\bmod d$ and put $n_i=bc$, $S_i=b+c$ and $l_i=(br+cs-j)/d$. After completing the sum with main numerators, earlier (3) gives the conditions
```math
 \begin{aligned}
 h=A_i(u,v)&=b(dT_u+ru)+c(dT_v+sv)+dT_{l_i}+jl_i,\\[0pt]
 m_i(h):=8dh-D_i&=b(2du+2r-d)^2+c(2dv+2s-d)^2,\\[0pt]
 D_i&=4(br+cs)^2-b(4r^2+d^2)-c(4s^2+d^2)+4j(d-j).
 \end{aligned} \tag{4}
```

First study $Y\le h\le2Y$ and put
```math
 L=\log Y,\qquad B\asymp t L^{1/4}\sqrt{\log L},\qquad t\ge1
```
using the two multiplicity intervals at the outset. The comparison constants here are fixed and absolute. We need only consider $Y\to\infty$ with $t$ fixed first. The threshold and terms tending to zero may depend on $t$, while the constants in all main estimates are independent of $t$. Let $N(h)$ count the rows representing $h$ with $u,v\asymp\sqrt{Y/B}$ and distinct exceptional numerators. We aim to prove
```math
 \frac1Y\sum_{Y\le h\le2Y}\frac1{1+N(h)}
 \ll \frac{\sqrt L\log B}{B^2}+o_t(1)
 \ll \frac1{t^2}+o_t(1). \tag{5}
```
Here we may take the bounds for $u,v$ from the support of the fixed smooth weight in the earlier article.

## 2. Selecting rows and their distribution at fixed primes

### 1. Fixing only finitely many small primes without omitting any deficits

Take a sufficiently large absolute constant $p_0>7$. Denote primes below by $\ell$. For $\ell\le p_0$ partition the $h$ into finitely many congruence classes $\mathcal A$, prescribing two unit classes for $b,c$ in each. Use a common modulus $Q_0$ with prime factors exactly $\ell\le p_0$. Under these conditions the local densities $\sigma_{i,\ell}(h)$ defined in Section 4 of the earlier article are positive constants $\gamma_\ell$ on $\mathcal A$, independent of the row. Write $\Gamma=\prod_{\ell\le p_0}\gamma_\ell$. We retain all classes as follows.

- For odd primes $\ell\mid d$ first choose unit classes of $b,c$ satisfying the numerator sum congruence. Since $s=1$, the density is 1. For other odd primes choose two units so that $m_i(h)$ is not divisible by $\ell$. The density is then $1-\psi_{n_i}(\ell)/\ell$ from earlier (13), where $\psi_n(a)=(-4n/a)$. When $\ell\ge5$, fixing $c$ makes $D_i$ a linear or quadratic polynomial in $b$ with unit leading coefficient. For $\ell=3$ it is still linear if $r=0$. If $r=s=1$, then $S_i$ can take all values modulo 3 and the quadratic polynomial is nonconstant.
- At 2, by Section 4 of the earlier article the density is 1 when $d$ or $j$ is odd. When $d,j$ are both even, write $`D=d/2,C_*=(1-D)^2/(4D)`$, so $`D`$ is odd. After translating the coordinates the left-hand side is $`h-dT_{l_i}-jl_i+(b+c)C_*`$ and the right-hand side is $bD x^2+cD y^2$. First choose odd $b,c$ satisfying $b+c\equiv j\bmod d$ and $b+c\equiv2\bmod4$. Take $x=1$ and choose $y=0$ or 1 according to parity. When $b$ is replaced by $b+2dk$, half the change in the resulting $h$ is
```math
 k(j+dl_i-d/2)+dk^2+dk(D-C_*).
```
Its linear coefficient is odd and its quadratic coefficient even, so it permutes the classes modulo 4. We can therefore make the two sides agree modulo 8. The right-hand side then has valuation 0 or 1, ruling out solutions with both coordinates even. Squares of odd integers are uniform on $1+8\mathbb Z_2$, so the density is positive and fixed. We merely need to fix a few extra digits at 2 to determine $dT_{l_i}+jl_i\bmod8$. Combine the choices at the different primes by the Chinese remainder theorem.

### 2. Row weights and local sampling

Work in one fixed class $\mathcal A$. Start with all rows in the specified intervals and residue classes with $bc$ squarefree, and assign weight
```math
 w_i=1/\tau(n_i)=2^{-\omega(b)-\omega(c)} .
```
Here $\tau$ counts positive divisors and $\omega$ counts distinct prime factors. The total weight is $\asymp B^2/\log B$. Sample a row according to its weight. At any finite collection of primes $\ell>p_0$ the residue classes of $(b,c)$ converge in distribution to the following model, independent across primes. For each $\ell$ first take two independent variables with probabilities of valuations 0 and 1 in the ratio $1:1/(2\ell)$ and with uniform unit parts, then condition on the sum of the valuations being at most 1. This excludes only simultaneous divisibility by $\ell$ and allows both variables to be units.

Here is a justification. Put $f(a)=\mu^2(a)2^{-\omega(a)}$, where $\mu$ is the Möbius function. In each unit class of a fixed modulus $q$ the sum of $f$ has the same positive leading term of order $x/\sqrt{\log x}$. Follow the logarithmic derivative proof in [Section 5 of the article on the uniform upper bound](growing-exception-bounds.md). Specifically, put
$\Lambda_f(\ell^j)=(-1)^{j-1}2^{-j}\log\ell$ and use zero elsewhere. By the [prime number theorem for a fixed modulus, Section 2](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2), in each unit class $\sum_{a\le x}\Lambda_f(a)$ has main term $x/(2\varphi(q))$ and error $O_q(xe^{-c_q\sqrt{\log x}})$. Sum $`f\log=f*\Lambda_f`$ over the unit class $r\bmod q$, accumulating the error over dyadic intervals for $x/m$. This gives
```math
 \log x\sum_{\substack{a\le x\\a\equiv r\ (q)}} f(a)
 =\frac{x}{2\varphi(q)}\sum_{\substack{m\le x\\(m,q)=1}}\frac{f(m)}m+O_q(x).
```
After summing over unit classes, put $F(x)=\sum_{a\le x,(a,q)=1} f(a)$ and $V(u)=\int_1^{e^u}F(y)y^{-2}dy$. Then $V'=V/(2u)+O_q(1/u)$. Integration gives $V=c_q'\sqrt u+O_q(1)$ with $c_q'>0$ since the sum of reciprocals over primes diverges. Substitution proves the stated main term.

Since $f(\ell a)=f(a)/2$ for $\ell\nmid a$, the weight ratio of valuation 1 to valuation 0 at a fixed prime tends to $1/(2\ell)$, and the unit parts are independent by the Chinese remainder theorem. Exclude common divisibility first at a finite set of primes and then enlarge that set. The probability of a common prime divisor larger than $z$ is $O(1/z)+o(1)$ by direct application of earlier (9). For $\ell>B^{1/3}$ count without weights. The loss of a factor $O(\log B)$ is still negligible. This proves the limiting distribution and the total weight estimate.

### 3. Removing rows of negligible total weight

Write $\mathcal L_i=L(1,\psi_{n_i})$. We can discard weight $o(B^2/\log B)$ so that the remaining rows satisfy
```math
 \begin{gathered}
 \tau(n_i)\ge(\log B)^{11/20},\qquad
 (\log B)^{-6}\le\mathcal L_i\ll\log B,\\[0pt]
 W=\sum_i w_i\asymp B^2/\log B,\qquad
 \frac1W\sum_i w_i(\mathcal L_i+\mathcal L_i^{-1})\ll1 .
 \end{gathered} \tag{6}
```
For the restriction on $\tau$ see Section 3 of the earlier article. Here we cannot afford to discard a fixed proportion of the rows to keep $\mathcal L_i$ in a fixed positive interval. Use the short sums $P_\pm$ in [Sections 3 and 4, equations (5) and (6), of the article on the uniform upper bound](growing-exception-bounds.md), with parameter bound $2B$ and $\sigma=1$. Remove rows with $|P_-|>(\log B)^2$ and then rows satisfying
```math
 |1-P_+P_-|>1/2\quad\text{or}\quad
 |\mathcal L_i-P_+^2|>1/(8(\log B)^4)
```
The weighted mean square bound in the first step and the squared error bound $O((2B)^{194/100})$ for ordered pairs in the second make both losses negligible. The remaining rows satisfy $\mathcal L_i\ge P_+^2/2\ge1/(8|P_-|^2)$, so the weighted mean of the reciprocals is bounded as well. The upper bound $\mathcal L_i\ll\log B$ requires only truncation at one period. Removing the rows leaves the limiting distribution on fixed prime sets unchanged.

Also put $E_C(n)=\prod_{\ell\mid n}(1+C/\ell)$. For any fixed $C>0$,
```math
 \frac1W\sum_i w_i E_C(n_i)^2\ll_C1 . \tag{7}
```
After expansion each squarefree $a\mid n_i$ has weight at most $C_1^{\omega(a)}/a$. For moduli $a\le B^{1/3}$, earlier (9) bounds the probability of this divisibility by $O(C_2^{\omega(a)}/a)$. Simply assign each prime factor to $b$ or $c$. For larger $a$ the tail of the expansion for each row is at most $B^{-1/3}(1+C_1)^{\omega(n_i)}=o(1)$.

## 3. Using the upper inclusion–exclusion polynomial directly

Use the nonnegative smooth weight $w$ of Section 5 of the earlier article. Write the weighted representation count for row $i$ at deficit $h$ as
```math
 \mathcal R_i(h)=\sqrt{bc}\sum_{A_i(u,v)=h}w(u\sqrt{b/Y})w(v\sqrt{c/Y}).
```
Let $J$ denote the density of $d(x^2+y^2)/2$ under $`w(x)w(y)\,dx\,dy`$ and put $\mathcal I=\int J^2$. The function $J$ has a positive lower bound on $[1,2]$. On the fixed class $\mathcal A$ write $\langle f\rangle=(Q_0/Y)\sum_{h\in\mathcal A}f(h)$, using this notation only for functions of bounded support.

We use earlier (17). For either $\mathcal R_i(h)J(h/Y)$ or $\mathcal R_i(h)\mathcal R_{i'}(h)$ with $D_i\ne D_{i'}$, summing over any class modulo $m$ and dividing by $Y$ gives $\mathcal I$ times the product of the corresponding local masses, plus
```math
 O((Bm)^{C_0}Y^{-c_0}). \tag{8}
```
The masses at each prime are respectively the integrals of $`\sigma_{i,\ell}\,dh`$ or $`\sigma_{i,\ell}\sigma_{i',\ell}\,dh`$ on the specified class, where $dh$ is uniform $\ell$-adic probability measure. The constants $C_0,c_0>0$ are absolute. The nonzero shift difference in the second count is essential. The last section of the proof details the range of validity of the error in earlier (17) used here.

### 1. A fixed prime cutoff and partition into blocks

Fix an integer $P>p_0$. Eventually we will let $P\to\infty$. In all estimates taking $Y\to\infty$ first assume $z=Y^\delta>P$. Choose a sufficiently small absolute constant $\beta>0$ so that
```math
 8(C_0+2)\beta \lt c_0,\qquad 8\beta<1/4 .
```
Then take a sufficiently small fixed $\delta>0$ and put $z=Y^\delta$. For $\ell>p_0$ set
```math
 X_{i,\ell}(h)=\mathbf1_{\ell\mid m_i(h)},\qquad
 \lambda_{i,\ell}=\frac{1+\psi_{n_i}(\ell)}\ell-
                  \frac{\psi_{n_i}(\ell)}{\ell^2}.
```
The number $\lambda_{i,\ell}$ is the probability of the event indicated by $X_{i,\ell}$ under the local density of one row, as explained just before earlier (11). For $\ell\le P$ use $1-X_{i,\ell}/2$ directly, starting only at $\ell>p_0$. Divide the larger primes into blocks
```math
 \mathcal P_k=\{\ell>P:z^{2^{-k-1}}<\ell\le z^{2^{-k}}\},
 \qquad d_k=2(1+\lceil\sqrt{k}\rceil),\quad k\ge0
```
and define for each block
```math
 U_k(X)=\sum_{A\subseteq\mathcal P_k,\ |A|\le d_k}
          (-1/2)^{|A|}\prod_{\ell\in A}X_\ell .
```
Even-order inclusion–exclusion ensures $U_k(X)\ge\prod_{\ell\in\mathcal P_k}(1-X_\ell/2)>0$. Put
```math
 G_i=\prod_{p_0<\ell\le P}(1-X_{i,\ell}/2)\prod_k U_k(X_i),
 \qquad Z_i=\mathcal R_i G_i/p_i,\qquad Z=\frac1W\sum_i w_i Z_i .
```
Here $p_i$ is the exact expectation of $G_i$ with independent prime events of probabilities $\lambda_{i,\ell}$. Choose $\delta$ so that $\delta\sum_k d_k2^{-k}\le\beta$. Then in each expanded product $\prod_k U_k$ every term uses only divisibility conditions of modulus at most $Y^\beta$, there are at most $Y^\beta$ terms and all coefficients have absolute value at most 1.

### 2. Bounds for block expectations

For independent prime events with probabilities $\lambda_\ell\le C/\ell$ and fixed $C$, we have for $j=1,2$,
```math
 \mathbb E U_k^j
 \asymp \prod_{\ell\in\mathcal P_k}
 (1-(1-2^{-j})\lambda_\ell), \tag{9}
```
Even after multiplication over arbitrarily many blocks the comparison constants remain bounded in terms of $C$ alone. Indeed, if $N$ events occur in the block and $\sum\lambda_\ell\le C'$, then $\Pr(N=a)\le(C')^a/a!$. For $N\le d_k$ we have $U_k=2^{-N}$, and otherwise use $U_k\le(3/2)^N$. Thus the difference between the two sides of (9) is nonnegative and at most
$\sum_{a>d_k}(9C'/4)^a/a!$, which is summable over $k$. The product on the right also has a uniform positive lower bound. If some events are forced to occur, the original upper bound increases by a factor of at most $C_3^u$, where $u$ is the total number of forced primes. Indeed, use $(3/2)^N$ only in blocks containing forced primes. The other random events in each such block contribute a constant, and at most $u$ blocks are affected. At forced primes simply set the random indicator to 1 without assigning it a probability.

By (6) and the Euler product comparison in earlier (11), we now have the sharper estimate
```math
 \sum_{p_0<\ell\le x}\lambda_{i,\ell}
 =\log\log x+\log\mathcal L_i+O(1)
 \qquad(\log x\ge(\log B)^{10}). \tag{10}
```
Indeed, since $|L'(\sigma,\psi_n)|\ll(\log(2n))^2$, the difference between $L(1+1/\log x,\psi_{n_i})$ and $\mathcal L_i$ is $O((\log B)^{-8})$, less than half the latter. Thus
```math
 p_i\asymp (L\mathcal L_i)^{-1/2}. \tag{11}
```
The constants in (9)–(11) are independent of $P$.

## 4. Factors that cancel local fluctuations

For each $\ell>p_0$ define on the $\ell$-adic integers
```math
 f_{i,\ell}(h)=\sigma_{i,\ell}(h)
 \frac{1-X_{i,\ell}(h)/2}{1-\lambda_{i,\ell}/2},\qquad
 \alpha_\ell(h)=\mathbb E_i f_{i,\ell}(h).
```
Here $\mathbb E_i$ uses the **limiting local distribution** of Section 2. Interpret $D_i,b,c$ in (4) over the $\ell$-adic numbers. Since $\ell\nmid2d$ we need only the local values of $b,c$. Let $\alpha_{\ell,a}$ be the average of $\alpha_\ell$ on each residue class modulo $\ell^a$. All three functions integrate to 1.

### 1. Local means are bounded away from zero

The following constants are independent of $a$. We have
```math
 \alpha_{\ell,a}\ge1-C/\ell,\qquad
 \int|\alpha_\ell-1|^2\,dh\ll\ell^{-2}. \tag{12}
```
We may choose $p_0$ sufficiently large at the outset to make the first lower bound at least $1/2$. Indeed, under the local row distribution the probability of $\ell\mid n_i$ or $\ell\mid m_i(h)$ is $O(1/\ell)$. The latter bound follows by counting roots of a linear or quadratic polynomial in $b$. In the remaining cases earlier (13) gives $f_{i,\ell}=1+O(1/\ell)$.

For the mean square bound expand using two independent rows. Earlier (13) and (14) give the following local estimate, suppressing the index $\ell$,
```math
 \left|\int f_i f_{i'}\,dh-1\right|
 \ll \ell^{-2}
 +\ell^{-1}\mathbf1_{\ell\mid n_i n_{i'}(D_i-D_{i'})}
 +\mathbf1_{\ell\mid(n_i,n_{i'})}. \tag{13}
```
When both rows have unit coefficients and their nonunit sets are disjoint, the integral of the absolute value of $f_i-1$ is $O(1/\ell)$, and on its nonunit set $f_{i'}-1=O(1/\ell)$. Apply this argument symmetrically. For identical nonunit sets use the square integrals. When only one row satisfies $\ell\mid n_i$ use boundedness of its density. When both do, a fixed upper bound suffices. The indicator in the second term has mean $O(1/\ell)$, and the last indicator has mean $O(1/\ell^2)$. This gives (12).

These estimates also justify passing between limits and finite moduli. For fixed $\ell$ the local density can be approximated in mean square by its averages on classes modulo $\ell^a$, uniformly over all rows. Indeed, away from $v_\ell(m_i)\ge a-2$ both the unit-coefficient density in earlier (13) and the density when one coefficient is divisible by $\ell$ in Section 4 of the earlier article are determined by residues modulo $\ell^a$. On the remaining part, at valuation $v$ the density is $O(v+1)$ and the measure is at most $\ell^{-v}$. Thus for row averages involving integrals of two densities at finitely many primes, we may first take limits modulo finite powers, then recover the full integrals by these uniform bounds.

### 2. Quantities to check after weighting

Put
```math
 M_{P,a}(h)=\prod_{p_0<\ell\le P}\alpha_{\ell,a}(h),\qquad
 T_\ell(h)=\alpha_{\ell,a}(h)^{-2}.
```
For fixed $P,a$ both $M_{P,a}$ and its reciprocal are bounded periodic functions. By (12) and Taylor estimates for $x^{-2}$ on $x\ge1/2$,
```math
 0 \lt T_\ell\le1+C/\ell,\qquad
 \int T_\ell\,dh=1+O(\ell^{-2}),\qquad
 \int|T_\ell-1|^2\,dh\ll \ell^{-2}. \tag{14}
```
We will prove
```math
 \begin{aligned}
 \lim_{P\to\infty}\lim_{a\to\infty}\limsup_{Y\to\infty}
 \left|\left\langle J(h/Y)\frac Z{M_{P,a}}\right\rangle
          -\Gamma\mathcal I\right|&=0,\\[0pt]
 \limsup_{P\to\infty}\limsup_{a\to\infty}\limsup_{Y\to\infty}
 \frac1{W^2}\sum_{D_i\ne D_{i'}}w_iw_{i'}
 \left\langle\frac{Z_iZ_{i'}}{M_{P,a}^2}\right\rangle
 &\le\Gamma^2\mathcal I,\\[0pt]
 \frac1{W^2}\sum_i w_i^2
 \left\langle\frac{Z_i^2}{M_{P,a}^2}\right\rangle
 &\ll \sqrt L/W+o_{P,a,t}(1).
 \end{aligned} \tag{15}
```
The implied constant in $\ll$ in the third line is independent of $P,a,t$. For the first two lines it suffices to fix $P,a$, let $Y\to\infty$ and then take the remaining limits. Uniformity in the third line needs a separate proof here.

## 5. Main terms and local errors for distinct shifts

Fix $P,a$. Expand $G_i$. At $\ell\le P$ all functions use a fixed modulus, and at $\ell>P$ each product uses at most $Y^\beta$ terms. Combining two products gives modulus at most $O_{P,a}(Y^{2\beta})$ in each term and at most $O_{P,a}(Y^{2\beta})$ terms. Subdivision into classes at the fixed modulus costs only a fixed factor. By (8) the total error even after multiplication by $1/(p_i p_{i'})$ is $o_{P,a,t}(1)$. Thus all main terms can be computed directly in the local model with independent primes. In multiplying the two block polynomials, two different congruence requirements at the same prime give zero if their intersection is empty and otherwise combine into a single class.

### 1. The first moment and finitely many primes

The normalizer $p_i$ cancels the single-row main term at $\ell>P$ directly. At $\ell\le p_0$ the contribution is $\Gamma$, since the factor $Q_0$ in the average cancels the measure of the class. Thus
```math
 \left\langle J(h/Y)\frac Z{M_{P,a}}\right\rangle
 \longrightarrow \Gamma\mathcal I
 \prod_{p_0<\ell\le P}\int \alpha_\ell/\alpha_{\ell,a}\,dh
 =\Gamma\mathcal I.
```
The limit uses the row distribution from Section 2. The last step simply groups by classes modulo $\ell^a$. For two rows write
```math
 B_\ell(i,i')=\int f_{i,\ell}f_{i',\ell}T_\ell\,dh,\qquad
 B_*(i,i')=\prod_{p_0<\ell\le P}B_\ell(i,i').
```
Let $\mathbb E_{i,i'}^{(Y)}$ denote the average over two rows drawn independently with probabilities $w_i/W$. By Sections 2 and 4,
```math
 \lim_{Y\to\infty}\mathbb E_{i,i'}^{(Y)}B_*
   =\prod_{p_0<\ell\le P}\int\alpha_\ell^2/\alpha_{\ell,a}^2\,dh
   \longrightarrow 1\qquad(a\to\infty).
```
We also need
```math
 \limsup_{Y\to\infty}\mathbb E_{i,i'}^{(Y)}B_*^2\ll1 \tag{16}
```
uniformly in $P,a$. By (14) we have $B_\ell\le(1+C/\ell)\int f_{i,\ell}f_{i',\ell}$. The terms on the right of (13) are bounded by a fixed constant and have mean $O(1/\ell^2)$. Thus under the limiting row distribution $\mathbb E B_\ell^2\le1+C'/\ell$. To bound the product we must save another power of the prime. If $\ell\nmid n_i n_{i'}$, then $\int f_{i,\ell}f_{i',\ell}=1+O(1/\ell)$. Outside the nonunit sets of both rows $f_{i,\ell}f_{i',\ell}=1+O(1/\ell)$, and on their union the product has integral $O(1/\ell)$. Equation (14) gives $B_\ell=1+O(1/\ell)$. If the prime divides a coefficient in just one row use the bounded density of that row and $\int|T_\ell-1|\ll1/\ell$. The other row is bounded on its unit set and has integral $O(1/\ell)$ on its nonunit set, giving the same conclusion. If the prime divides coefficients in both rows use $B_\ell\ll1$, an event of probability $O(1/\ell^2)$. Hence $\mathbb E(B_\ell-1)^2\ll1/\ell^2$. Also,
```math
 \mathbb E B_\ell=\int\alpha_\ell^2/\alpha_{\ell,a}^2\,dh
 =1+\int(\alpha_\ell-\alpha_{\ell,a})^2/\alpha_{\ell,a}^2\,dh
 =1+O(\ell^{-2}).
```
Combining these gives $\mathbb E B_\ell^2=1+O(\ell^{-2})$, so independence and multiplication give (16).

### 2. Comparing the remaining primes block by block

For $D_i\ne D_{i'}$ put
```math
 e_\ell=\ell^{-2}
 +\ell^{-1}\mathbf1_{\ell\mid n_i n_{i'}(D_i-D_{i'})}
 +\mathbf1_{\ell\mid(n_i,n_{i'})}.
```
At each $\ell>P$ compare the actual local measure $`\sigma_{i,\ell}\sigma_{i',\ell}\,dh`$ with the measure from sampling $h$ independently for the two rows. For the four test functions
```math
 1,\quad X_{i,\ell},\quad X_{i',\ell},\quad X_{i,\ell}X_{i',\ell},
```
the corresponding integrals differ by $O(e_\ell)$. For the first function use the proof of (13), which works equally well without sieving. When $\ell\nmid n_i n_{i'}(D_i-D_{i'})$ the two nonunit sets are disjoint and each has mass $O(1/\ell)$. On either nonunit set the other density is $1+O(1/\ell)$, giving the claim for the remaining three functions. At the other primes use directly the density bounds from the earlier article cited in (13) and (14). When the prime divides coefficients in at most one row, the product integral on the nonunit sets is $\ll 1/\ell$. If it divides coefficients in both rows, a constant upper bound suffices.

In a block $\mathcal P_k$ write the four integrals at each prime as their independent-model integrals plus errors and expand the product of the two $U_k$. Taking all independent parts gives exactly the product of the two independent expectations. If errors are taken on a nonempty subset $D$, then for each $\ell\in D$ the four choices have absolute values summing to $\ll e_\ell$. Even after dropping the degree restrictions and taking absolute values of all coefficients, the remaining primes contribute at most
```math
 \prod_{\ell\in\mathcal P_k}(1+\lambda_{i,\ell}/2)
 (1+\lambda_{i',\ell}/2)\ll1.
```
Divide by the product of the two independent expectations, which has a uniform positive lower bound by (9). Thus the normalized main term for this block is at most
$1+\sum_{\varnothing\ne D\subseteq\mathcal P_k}\prod_{\ell\in D}C e_\ell=\prod_{\ell\in\mathcal P_k}(1+C e_\ell)$.
Any constant can be absorbed into the factor at one prime of $D$ since $D$ is nonempty. At $\ell>z$ there is no sieve, so use the first test function directly. Combining all blocks, the main term is at most
```math
 \Gamma^2\mathcal I\, B_*(i,i')\,V_P(i,i'),\qquad
 V_P=\prod_{\ell>P}(1+C e_\ell). \tag{17}
```
The key point is that no extra constant multiplies the independent main term in any block.

### 3. Averaging the error factor over rows

When $D_i=D_{i'}$ define $V_P=1$. We have
```math
 \limsup_{Y\to\infty}\mathbb E_{i,i'}^{(Y)}(V_P-1)^2\ll 1/P. \tag{18}
```
This follows the proof of earlier (10). We give the details needed for uniformity. Bound $V_P$ by four products corresponding to $\ell^{-2}$, $\ell\mid n_i n_{i'}$, $\ell\mid D_i-D_{i'}$ and $\ell\mid(n_i,n_{i'})$. Only the last product has factors $1+O(1)$. The middle two have factors $1+O(1/\ell)$. For each product, the mean of any fixed positive integer power is at most $1+O(1/P)+o(1)$.
Sum the first directly. For the second proceed as in (7). Expanding the nonconstant terms gives only moduli whose prime factors all exceed $P$, contributing $O(1/P)+o(1)$. Set the third product to 1 at equal shifts. At different shifts expand it. For each pair the tail with $a>B^{1/3}$ is at most $B^{-1/3}(1+C')^{\omega(|D_i-D_{i'}|)}=o(1)$. For $a\le B^{1/3}$ fix $c,b',c'$. The congruence $D_i\equiv D_{i'}\bmod a$ gives at most $2^{\omega(a)}$ classes of $b$. Earlier (9) bounds their probability by a constant times $C''^{\omega(a)}/a$, summable after multiplication by the expansion weights. The last product requires $a\mid bc$ and $a\mid b'c'$, so multiply the two row probabilities. For small moduli proceed as in (7). For larger $a$ count unweighted pairs. The probability for a single row is at most $O(2^{\omega(a)}\log B/a)$. After squaring and summing, even with weight $C^{\omega(a)}$ the tail is $o(1)$. These estimates use fixed $Q_0$ and are independent of $P$. Hölder's inequality gives $\mathbb E V_P^2\le1+O(1/P)+o(1)$. Since $V_P\ge1$ this proves (18).

Equations (16), (18) and Cauchy–Schwarz give $`\mathbb E B_*(V_P-1)\ll P^{-1/2}+o(1)`$. Equation (17) and the limit in the first subsection now give the second line of (15).

## 6. A bound independent of $P$ for the sum of squares within one row

This is the last line of (15). Earlier (22) factors the common form value $m=m_i(h)$ of two different representations in one row as
```math
 4m=Q_1Q_2,\qquad
 Q_1=b_0\mu x^2+c_0\lambda y^2,\qquad
 Q_2=\lambda\mu g^2+b_0c_0 k^2,\qquad
 b=\lambda b_0,\quad c=\mu c_0. \tag{19}
```
Here $\lambda\mid b,\mu\mid c$, giving $\tau(n_i)$ choices. The forms have separate variables and each has coefficient product $n_i$. By the difference-of-squares factorization in the earlier article, each collision of positive coordinates is counted at most twice after allowing for the order of the two representations. For an upper bound we may drop the coprimality and direction restrictions. Identical representations involve only the single form $m=b x^2+c y^2$.

For each odd prime $\ell>p_0$ we can evaluate $G_i(h)$ and $M_{P,a}(h)$ directly in these positive integer boxes using $h=(m+D_i)/(8d)$, whose denominator is invertible at all primes used. The weights remain nonnegative after relaxing the original congruence conditions, so bounding rectangles give upper bounds.

### 1. Estimates at fixed primes

At $\ell$ take the variables of the forms to be independent and uniform. Let $\nu$ be the density of $h$ induced by one form value $m$ or by the product of two form values divided by 4. Let $X=\mathbf1_{\ell\mid m}$. Its unweighted probabilities in these two cases are respectively
```math
 \lambda=\lambda_{i,\ell},\qquad
 \lambda'=2\lambda-\lambda^2 .
```
When $\ell\nmid n_i$ we have $`\int|\nu-1|^2\,dh\ll1/\ell`$, and when $\ell\mid n_i$ we have $`\int\nu^2\,dh\ll1`$. For the first estimate with one form see earlier (13) and (14). With two forms, at valuation $v$ each form has density $\ll v+1$ and their product at valuation $v$ has density at most
$\sum_{j=0}^v O((j+1)(v-j+1))=O((v+1)^3)$, 
while on units the density is $1+O(1/\ell)$. Here we integrate according to the valuation $j$ of the first factor. The change-of-variables factor $\ell^j$ for multiplying uniform variables is canceled by the measure $\le\ell^{-j}$ of that layer. If $\ell\mid n_i$ the same argument using the density bound 2 for each form gives product density $\ll v+1$.

For $p_0<\ell\le P$, (14) and Cauchy–Schwarz give
```math
 \int T_\ell(h)4^{-X}\nu(h)\,dh
 =1-\tfrac34\Pr(X=1)+
 \begin{cases}
 O(\ell^{-3/2}),&\ell\nmid n_i,\\[0pt]
 O(1/\ell),&\ell\mid n_i .
 \end{cases} \tag{20}
```
Indeed, in the first case $`\|4^{-X}\nu-1\|_2\ll\ell^{-1/2}`$. In the second case this norm is bounded by a fixed constant. Treat the constant part of $T_\ell-1$ separately. Since $1-\tfrac34\Pr(X=1)\ge1/4$, the product of all extra ratios is at most $C E_C(n_i)$ independently of $P,a$.

### 2. Errors in the independent model for integer boxes

Expanding the blocks of the squared weight $G_i^2$ gives moduli and a number of terms both at most $Y^{2\beta}$. The factors for fixed $P,a$ can be treated separately with fixed modulus $m_0$. In a rectangle with both side lengths at least $N^{1/4}$, suppose a single expansion of the blocks involved uses moduli and a number of terms each at most $N^\beta$. Replacing the rectangle average by the independent model after expanding the square then costs a total error
```math
 \ll_{P,a} N^{4\beta-1/4}\ll_{P,a} N^{-1/8}. \tag{21}
```
Each term is averaged over a period at most $m_0 N^{2\beta}$, so it suffices to discard incomplete periods. This bound remains uniform if the variables of the other form are fixed first, since the test functions and coefficients are bounded by fixed constants. Although $`0\le U_k\le(3/2)^{\#\text{events occurring}}`$, in (21) we estimate each expanded term separately and need no bound for the full polynomial.

For a single form both sides of the bounding rectangle have length $\asymp\sqrt{Y/B}$ and its area is $\ll Y/B$. Take $N=Y$. By (9), (10) and (20) the rectangle average of $G_i^2/M_{P,a}^2$ is at most
```math
 \ll E_C(n_i)(L\mathcal L_i)^{-3/4}+O_{P,a}(Y^{-1/8}). \tag{22}
```
Here and below the fixed constant $C$ may be increased. The omitted primes $\ell\le p_0$ affect only the absolute constant.

### 3. Two forms, integrating over the larger rectangle first

As after earlier (22), take $2^j\le Q_1<2^{j+1}$ with the two bounding rectangles given by
```math
 Q_1\le Z_1=2^{j+1},\qquad Q_2\le Z_2=C_4Y/2^j .
```
The product of the two point counts is at most $O(Y/B^2)$. Put $S=\min(Z_1,Z_2)$. The parameter for the larger rectangle is at least a fixed multiple of $\sqrt Y$, and each side has length at least $Y^{1/5}$ for sufficiently large $Y$. First fix the value $m_0'$ of the smaller form and average over the variables of the larger form using the full block expansion. Replacing exponent $1/4$ by $1/5$ in (21) still gives an error $O_{P,a}(Y^{-c})$ for fixed $c>0$.

If $S\le B^6$, the smaller form forces at most $\omega(m_0')$ events. Since $m_0'\ll B^6$, the additional loss allowed by (9) is $C^{\omega(m_0')}\le B^{o(1)}$. At the fixed primes use a bound depending on $P$. Thus the sum of the rectangle averages over these $O(\log B)$ blocks is at most
```math
 O_{P,a}\big(B^{o(1)}(L\mathcal L_i)^{-3/4}\big)
 =o_{P,a,t}\big(L^{-1/2}\mathcal L_i^{-3/2}\big). \tag{23}
```
Here $\log B$ can be absorbed into $B^{o(1)}$. For the last step use $B\asymp t L^{1/4}\sqrt{\log L}$ and (6).

Now suppose $S>B^6$. Each side of the smaller rectangle has length at least $S^{1/4}$ since the coefficients are at most $4B^2$. Take the smallest nonnegative integer $k$ satisfying
```math
 \delta L\sum_{j'\ge k}d_{j'}2^{-j'}\le \beta\log S,\qquad
 z_*=\exp(\delta L 2^{-k}) . \tag{24}
```
If $`k=0`$ we have $`\log S\ll L`$ directly. If $`k>0`$, the failure of the condition at the preceding step and
$`\sum_{j'\ge k}d_{j'}2^{-j'}\asymp(1+\sqrt k)2^{-k}`$ give
```math
 \frac{\log S}{\log z_*}\ll1+\sqrt k,\qquad
 k\ll1+\log(L/\log S).
```
The second bound follows from $2^{k}/(1+\sqrt k)\ll L/\log S$. Hence $`z_*\to\infty`$ uniformly and we may assume $`z_*>P`$.

The smaller form forces at most $O(1+\sqrt k)$ prime factors above $`z_*`$. In the independent model for the larger rectangle, (9) bounds the expected squared weight over blocks $`j'<k`$ by
```math
 \exp(O(1+\sqrt k))\prod_{z_*<\ell\le z}
       (1-\tfrac34\lambda_{i,\ell}). \tag{25}
```
This step leaves the smaller primes untouched. The conditional expectations of the remaining blocks and the factors at $p_0<\ell\le P$ are nonnegative, so we may continue by averaging over the smaller rectangle. By (24) the moduli and term counts for these blocks meet the requirements of (21) with $N=S$. After replacing the smaller form by its independent model too, the prime events for the two forms combine with probability $\lambda'=2\lambda-\lambda^2$. This gives another factor bounded by
```math
 \ll E_C(n_i)\prod_{p_0<\ell\le z_*}
       (1-\tfrac34(2\lambda_{i,\ell}-\lambda_{i,\ell}^2))
       + O_{P,a}(S^{-1/8}) . \tag{26}
```
Here we used (9) and (20). In the two replacements by independent models, take the absolute value of the first error pointwise before averaging. Multiply the second error by (25). The error $S^{-1/8}$ may be absorbed into the product since $`\sum_{\ell\le z_*}\lambda_{i,\ell}\ll\log\log(3S)`$ and $S>B^6\to\infty$ while $P,a$ are fixed.

### 4. Summing over the blocks

Since $\sum_\ell\lambda_{i,\ell}^2\ll1$, the product of (25) and (26) is at most
```math
 \ll E_C(n_i)\exp(C_5\sqrt k)(L\mathcal L_i)^{-3/4}
       \prod_{p_0<\ell\le z_*}(1-\tfrac34\lambda_{i,\ell}). \tag{27}
```
For $`\log S\le(\log B)^{12}`$ simply bound the last product by 1. There are at most $`O((\log B)^{12})`$ such blocks and $`\exp(C_5\sqrt k)=L^{o(1)}`$, so as in (23) this part is negligible. For the remaining blocks (24) gives $`\log z_*\ge(\log B)^{10}`$, and by (10) the last product is at most
```math
 \ll(\mathcal L_i\log z_*)^{-3/4}
 \ll (\mathcal L_i\log S)^{-3/4}(1+\sqrt k)^{3/4}.
```
If there are $j_0$ blocks to the nearer endpoint then $\log S\asymp1+j_0$. Group the blocks with $\log S$ in $[2^{-v-1}L,2^{-v}L]$. We have $k\ll 1+v$, hence
```math
 \sum_j\exp(C_5\sqrt k)(1+\sqrt k)^{3/4}(\log S)^{-3/4}
 \ll L^{1/4}\sum_{v\ge0}2^{-v/4}\exp(O(\sqrt{1+v}))
 \ll L^{1/4}.
```
We sum here only over the range $\log S>(\log B)^{12}$ under consideration. Restoring the other factors of (27), for fixed $(\lambda,\mu)$ the sum of the rectangle averages over all blocks is at most
```math
 \ll E_C(n_i)L^{-1/2}\mathcal L_i^{-3/2}.
```
The implied constant is independent of $P,a,t$, though the threshold for $Y$ may depend on all three. The product of the point counts in each block is $O(Y/B^2)$. Multiply by this and then by $\tau(n_i)$ to bound the weighted count of collisions of two distinct representations.

Finally include identical representations using (22). Restore the factor $bc$ from the square of $\mathcal R_i$, the factor $p_i^{-2}$ from (11) and the factor $Q_0/Y$ from $\langle\cdot\rangle$, relaxing the congruence restriction on $h$. This gives
```math
 \left\langle (Z_i/M_{P,a})^2\right\rangle
 \ll E_C(n_i)\left(\tau(n_i)\sqrt L\,\mathcal L_i^{-1/2}
                  +B L^{1/4}\mathcal L_i^{1/4}\right).
```
Multiply by $w_i^2$ and sum over rows. For the first term use $w_i\tau(n_i)=1$, (6), (7) and Cauchy–Schwarz. For the second proceed similarly, using also $w_i\le(\log B)^{-11/20}$ and hence $B L^{-1/4}w_i=o_t(1)$. Dividing by $W^2$ gives the third line of (15).

## 7. Equal shifts and the full probability estimates

### 1. Overlaps at equal shifts can still be removed

Put $`\mathcal H_i=\{h:\mathcal R_i(h)>0\}`$. Only for $r=s$ can we have $D_i=D_{i'}$ and $i\ne i'$, in which case $S_i=S_{i'}$ and $n_i\ne n_{i'}$, as in Section 1 of the earlier article. Let $E_i(h)$ indicate that $h\in\mathcal H_i$ and that it also occurs in a different row with the same shift. We need
```math
 \sum_i\langle E_i\rangle
 \ll\frac{WB}{L^{3/4}(\log B)^{3/4}}(\log\log(10B))^{C_7}. \tag{28}
```
The constant in earlier (23) does not apply directly to the present rows, since we no longer assume fixed upper bounds for both $\mathcal L_i$ and $\sum_{\ell\mid n_i S_i}1/\ell$. We make the following adjustments.

Use the large sieve in Section 7 of the earlier article. The product of the proportions retained at primes dividing $n_i n_{i'}$ is at most
```math
 w_iw_{i'}2^{\omega((n_i,n_{i'}))} E_C(n_i n_{i'}).
```
Among the other primes, the indicator of being inert in at least one row is $(3-\psi_{n_i}-\psi_{n_{i'}}-\psi_{n_i}\psi_{n_{i'}})/4$. Each such prime is forbidden to divide $8dh-D_i$ to exponent exactly one. As in earlier (23), truncation at $\ell\le Y^{1/64}$ gives
```math
 \frac{C}{L^{3/4}}
 \big(\mathcal L_i\mathcal L_{i'}\log B\big)^{1/4}
 E_C(n_i n_{i'}).
```
Here we used (10) and the fact that the product character is nonprincipal with period $O(B^4)$. Truncating the series at one period gives an $L$-value at $1+64/L$ of size $\ll\log B$. We cannot use the crude replacement of $\mathcal L_i^{1/4}$ by $(\log B)^{1/4}$ for each row separately. First use
$(\mathcal L_i\mathcal L_{i'})^{1/4}\le(\sqrt{\mathcal L_i}+\sqrt{\mathcal L_{i'}})/2$
and symmetry to put this weight on the row in the outer sum.

All $a\le B^{O(1)}$ satisfy $E_C(a)\ll(\log\log(10B))^{C'}$ by separating primes $\ell\le\log B$ from larger primes. The one-dimensional sieve of Section 7 of the earlier article for $b'+c'=S_i$ gives
```math
 \sum_{S_{i'}=S_i}w_{i'}2^{\omega((n_i,n_{i'}))}
 \ll (B/\log B) E_C(n_i S_i).
```
In the outer sum use $\sum_i w_i\sqrt{\mathcal L_i}\ll W$ from (6). Together these give exactly (28).

Put $`Z^*=W^{-1}\sum_i w_i Z_i(1-E_i)`$. By the third line of (15) and (28), for fixed $`P,a,t`$,
```math
 \left\langle \frac{Z-Z^*}{M_{P,a}}\right\rangle
 \le\left(\frac1{W^2}\sum_i w_i^2
       \left\langle\frac{Z_i^2}{M_{P,a}^2}\right\rangle
      \sum_i\langle E_i\rangle\right)^{1/2}
 =o(1).
```
Indeed, since $B\asymp t L^{1/4}\sqrt{\log L}$, the quantity under the square root is at most
$O_t((\log B)^{-1/4}(\log\log(10B))^{C_7})+o(1)$.
Thus removing overlaps at equal shifts leaves the first-moment limit unchanged and eliminates all off-diagonal terms at equal shifts.

### 2. From the sum of squares to the mean reciprocal

Let $`U=Z^*/M_{P,a}`$ and $U_i=w_i Z_i(1-E_i)/(W M_{P,a})$, so $U=\sum_iU_i$. From (15) we obtain
```math
 \limsup_{P\to\infty}\limsup_{a\to\infty}\limsup_{Y\to\infty}
 \left(\langle (U-\Gamma J(h/Y))^2\rangle
       +\sum_i\langle U_i^2\rangle\right)\ll t^{-2}. \tag{29}
```
Indeed, $J$ is bounded and $\langle J(h/Y)^2\rangle\to\mathcal I$, so after expansion (15) controls the nonconstant error terms. The implied constant in $\sqrt L/W\ll t^{-2}$ is independent of $P,a,t$.

On $Y\le h\le2Y$ the function $\Gamma J(h/Y)$ has a fixed positive lower bound. If $U$ is smaller than half this bound then $(1+N(h))^{-1}\ll(U-\Gamma J(h/Y))^2$. Otherwise use
```math
 U^2\le \#\{i:U_i>0\}\sum_i U_i^2.
```
Apart from $O(B^2\sqrt{Y/B})=o(Y)$ values of $h$ for which $u=v$ is possible, each $U_i>0$ gives a distinct admissible multiplicity pair. Thus in the latter case $(1+N(h))^{-1}\ll\sum_iU_i^2$. The left-hand side is independent of $P,a$, so taking limits in the order of (29) gives (5). There are only a fixed number of classes $\mathcal A$, so combining them preserves the form of the upper bound.

### 3. Returning to all targets

As in Section 8 of the earlier article, targets outside the six lattices and targets with $h<2X^{1/4}$ together number $O(X^{3/4})$. Divide the remaining $h$ into dyadic intervals with $X^{1/4}\le Y\ll\sqrt X$. The value of $B$ at the outset lies uniformly in the range of (5). Each constructed row has $u,v\asymp\sqrt{Y/B}$, both exceptional numerators differ from the main numerator, and the exceptional numerator sum is $O(\sqrt{BY})=o(p)$. Thus we can complete the sum with copies of the main numerator, whose multiplicity is much larger than $B$. Each deficit on a given plateau corresponds to at most one target. The interval lengths sum to $O(\sqrt X)$ and there are $O(\sqrt X)$ plateaus, so for $t\ge1$ we obtain
```math
 \limsup_{X\to\infty}\mathbb E_X(1+N_t)^{-1}\ll1/t^2.
```
For $0<t<1$ the bound 1 suffices.

We also need the mean of $N_t$ itself. The upper bound follows from [Sections 2–4 of the article on the uniform upper bound](growing-exception-bounds.md). That bound already sums over all multiplicity pairs, so it controls the total row count here. The small targets and special plateaus omitted there, and the $O(B)$ boundary targets per plateau including those with main value at least $\sqrt8$, contribute $o(X)$ even if each is counted for $O(B^2)$ pairs. The original bound also covers the branch with main value 2 on integer plateaus. Thus
```math
 \mathbb E_X N_t\ll B^2/(\log B\sqrt{\log X})+o(1)\ll t^2+o(1).
```
By Cauchy–Schwarz the mean reciprocal is at least $1/(1+\mathbb E_X N_t)$, proving the lower bound in the second line of (2).

The lower bound in the first line follows directly from the single-row estimates of the earlier article without controlling overlap between rows. Take $Y=\lfloor\sqrt X/30\rfloor$ and $d=1$, using the rows from earlier (8) in the chosen multiplicity intervals. In earlier (18) replace $J$ by a fixed nonnegative nonzero smooth function supported in $(1,2)$. Together with the single-row proof of earlier (20), this gives $\gg Y/(\tau(n_i)\sqrt L)$ distinct deficits in $Y\le h\le2Y$ for each row. Indeed, after normalization the first moment has a fixed positive lower bound and the sum of squares has upper bound $O(\tau(n_i)\sqrt L)$. The constants are independent of the fixed $t>0$. Summing over rows gives $\gg YB^2/(\log B\sqrt L)$. There are at most $O(\sqrt{Y/B})$ deficits with $u=v$ per row, and discarding them preserves the lower bound. For each integer $k$ in $\sqrt X/2\le k\le\sqrt X$, since $2h\le4k/15$, the strict comparison of minimum sums in Section 8 of the earlier article applies directly. Different $(k,h)$ give different targets and different rows give different multiplicity pairs. Thus $\liminf_X\mathbb E_X N_t\gg t^2$. This completes the proof of (2) and (3).

## 8. Matching orders of probability on every interval near the left endpoint

We now prove the interval estimates stated at the outset. Write $H=H(X)$ and fix $0\le s<t$. Put
```math
 C=tH,\qquad \alpha=1-s/t .
```
In this section $s$ no longer denotes a numerator residue. The constants in all main estimates are independent of $s,t$. Below $B'$ denotes any sufficiently large parameter, and $\rho(n)=\prod_{\ell\mid n,\ell\ge11}(\ell+1)/(2(\ell-1))$ as in the [article on the uniform upper bound](growing-exception-bounds.md).

### 1. Restricting the uniform upper bound to a narrow interval

For each $1\le b\le B'$ choose an interval $I_b\subseteq[1,B']$ of length at most $D\le B'$. Then for $1\le\sigma\le2$,
```math
 \sum_{\substack{b\le B'\\c\in I_b}}\rho(bc)
 \left(1+L(\sigma,\psi_{bc})+|P_-(bc)|^2\right)
 \ll \frac{B'D}{\log B'}+(B')^{1.98}. \tag{30}
```
Here $P_-$ uses parameters $B',\sigma$. To verify uniformity in $D$ we detail the length dependence in the original proof. Select each prime $11\le\ell\le (B')^{1/128}$ independently with probability $1-\rho(\ell)$. For a fixed selected set write $`d_0=\prod_{\ell\text{ selected}}(1-1/\ell)`$. The upper sieve weight in Section 4 of that article is supported up to $D_0=(B')^{1/10}$ and sums to $\ll Dd_0+D_0^4$ over any interval of length $D$, since the error in counting common multiples is uniform in the endpoints. When expanding $|P_\pm|^2$ this bounds the square terms. For nonsquare terms complete periods cancel, leaving an error still of size $O((B')^{1/5}D_0^4)$ independent of interval length. Sum first over $c\in I_b$, then multiply by the bound $O(B'd_0+D_0^4)$ for the number of admissible $b$ to get
```math
 \ll B'D d_0^2+(B')^{1.6}.
```
Taking expectations gives $\mathbb E d_0^2\ll1/\log B'$. Now use the ordered-pair error following (5) of that article and Cauchy–Schwarz to replace $|P_+|^2$ by $L$ with error $O((B')^{1.97})$. This proves (30).

If $sH<R_3\le tH$, apart from the $o(X)$ targets already omitted in the proof of the uniform upper bound, the multiplicities in the count must satisfy $sH<b+c\le C$. Count each row using (4) of that article, then apply (30) with $B'=C,D=\alpha C$. Since $\sqrt L\le(1+L)/2$ we obtain
```math
 \limsup_{X\to\infty}\Pr_X(sH \lt R_3\le tH)
 \ll \lim_{X\to\infty}\frac{\alpha C^2}{\log C\sqrt{\log X}}
 \ll t^2-s^2. \tag{31}
```

### 2. Selecting new rows in the narrow interval

For the reverse bound use only integer plateaus. Put $Y=\lfloor\sqrt X/30\rfloor,L=\log Y$ and take
```math
 C/4\le b\le 3C/10,\qquad
 C-b-\alpha C/4\le c\le C-b-\alpha C/8 .
```
Then $sH<b+c\le C$, both multiplicities are comparable to $C$ and $b<c$. We can choose a collection of these rows such that
```math
 \begin{gathered}
 n_i=bc\text{ squarefree},\quad
 \tau(n_i)\ge(\log C)^{11/20},\quad
 \sum_{\ell\mid n_i S_i}1/\ell\le A,\quad
 A^{-1}\le\mathcal L_i\le A,\\[0pt]
 W_1=\sum_i w_i\asymp \alpha C^2/\log C,\qquad w_i=1/\tau(n_i).
 \end{gathered} \tag{32}
```
Here $A$ is an absolute constant. We explain why the main estimates do not deteriorate as the interval narrows. First require both $b,c$ to be units at all primes up to a sufficiently large fixed constant, each in a fixed unit class. Apply the sieve of Section 2 of the earlier article, first fixing $b$ and weighting $c$ in the indicated interval by $2^{-\omega(c)}$. Its total weight is $\asymp \alpha C/\sqrt{\log C}$ with constants uniform in the starting point. For fixed $\alpha>0$ the length eventually exceeds $C^{3/4}$. Even after prescribing a class modulo $a\le C^{1/4}$ the subinterval still has more than $C^{1/3}$ terms. Thus the probability bound in earlier (9) holds uniformly for $c$ given $b$. For the marginal distribution of $b$ we also lose only a constant factor. Following Section 3 of the earlier article, remove rows with square factors, common factors or excessively large $\sum_{\ell\mid n_i S_i}1/\ell$. A fixed proportion remains. For primes larger than $C^{1/8}$ in square or common divisibility conditions use the unweighted bound over the full interval. Even after a loss of a factor $O((\log C)/\alpha)$ this tends to zero. The weight for excessively small $\tau$ is $o(C^2/\log C)$, negligible for fixed $\alpha$. Finally (30) and its short sum replacement allow a fixed $A$ to control both ends of the range of $\mathcal L_i$, just as in earlier (8). In all these steps only the threshold depends on $\alpha$.

Let $\mathcal H_i$ consist of the deficits $Y\le h\le2Y$ obtained in this row within the support of the earlier smooth weight. Then
```math
 |\mathcal H_i|\gg Y w_i/\sqrt L. \tag{33}
```
No quaternary count between rows is needed here. Take $u,v\asymp\sqrt{Y/C}$ and choose the box $u\sqrt{b/Y},v\sqrt{c/Y}\in[1.1,1.3]$, so $h=bT_u+cT_v$ lies in $[Y,2Y]$. Apply Section 2 of the earlier article and earlier (11) directly to the representations of $m=8h+S_i$ with weight $2^{-\omega(m)}$. The first moment is $\gg Y/(C\sqrt L)$. The collision factorization used in earlier (21) bounds the sum of squares by $\ll Y\tau(n_i)/(C^2\sqrt L)$, since $b,c$ need only be comparable to $C$ and for fixed $t$ we have $C/(L^{1/4}\tau(n_i))=o(1)$. Cauchy–Schwarz gives (33).

### 3. Removing deficits already covered by a smaller cap

For each fixed new row $i$ let the other row range over all $1\le b',c'\le C$, without any squarefreeness or coprimality assumptions. Write $n'=b'c',S'=b'+c'$ and put
```math
 \mathcal V_{b',c'}=\{h\in[Y,2Y]:8h+S'=b'U^2+c'V^2\text{ has an integer solution}\}.
```
If $S'\ne S_i$, the same upper-bound sieve as in Section 7 gives
```math
 |\mathcal H_i\cap\mathcal V_{b',c'}|
 \ll \frac YL\,w_i\rho(n')\sqrt{L(1+64/L,\psi_{n'})}
      \,2^{\omega((n_i,n'))} E_{C_8}(n')E_{C_8}(|S_i-S'|). \tag{34}
```
More explicitly, at an odd prime dividing either coefficient we are restricted to at most one nonzero square class and zero. A prime common to the two rows is used just once, giving the extra factor $2^{\omega((n_i,n'))}$. At the other primes the two inert forbidden sets are disjoint when $\ell\nmid S_i-S'$. If $\ell\mid S_i-S'$ the loss is at most $1+O(1/\ell)$. Convert the Euler products separately to two $L$-values as in (4) of the article on the uniform upper bound. By (32) we may absorb the $L$-value of the current row and $\rho(n_i)/w_i$ into the constant. When a prime divides a coefficient in the second row, temporarily drop the inert condition of the first row there. Each such prime costs at most $1+O(1/\ell)$, included in $E_{C_8}(n')$. The necessary conditions still hold even if the second row has square factors, and the upper bound used here allows imprimitive characters.

We check the average of (34) carefully to retain all logarithmic factors. For squarefree $a\le C^{1/3}$,
```math
 \sum_{\substack{b',c'\le C\\a\mid b'c'}}\rho(b'c')
 +\sum_{\substack{b',c'\le C\\a\mid S_i-b'-c'}}\rho(b'c')
 \ll\frac{C^2}{\log C}\,\frac{C_9^{\omega(a)}}a . \tag{35}
```
In the first sum assign each prime factor of $a$ to one of the two variables. In the second fix $b'$ first and then take a class for $c'$. Following the random selection of primes in (30), omit sieving primes dividing $a$. On each arithmetic progression the bound remains $O(\text{number of terms}\cdot d_0+D_0^4)$. Since every progression has length at least a constant times $C^{2/3}$, the error is absorbed. Here $d_0$ is defined using only the remaining sieving primes, increasing its second moment by a factor of at most $\prod_{\ell\mid a}(1+O(1/\ell))$. This gives (35) for both sums.

Consequently,
```math
 \sum_{\substack{b',c'\le C\\S'\ne S_i}}\rho(n')
 \left(2^{6\omega((n_i,n'))}+E_{C_8}(n')^6+E_{C_8}(|S_i-S'|)^6\right)
 \ll C^2/\log C . \tag{36}
```
Expanding the first term gives the conditions $a\mid n_i$ and $a\mid n'$ with coefficient $63^{\omega(a)}$. For small moduli (35) gives a factor $E_{C_{10}}(n_i)\ll1$, using (32) in the last step. For larger $a$ use the unweighted bound $O(2^{\omega(a)}C^2/a)$. Since $a\mid n_i$, the sum is at most $C^{2-1/3+o(1)}$. For the other two terms each expanded term has an additional factor $1/a$. The small-modulus part converges directly by (35), and the large-modulus part is at most $C^{-1/3+o(1)}$ per pair.

Apply Hölder's inequality with exponents $2,6,6,6$ to the respective factors on the right of (34). Equations (30) and (36) then give
```math
 \sum_{\substack{b',c'\le C\\S'\ne S_i}}
     |\mathcal H_i\cap\mathcal V_{b',c'}|
 \ll \frac{Yw_i}{\sqrt L}\frac{C^2}{\sqrt L\log C}
 \ll t^2\frac{Yw_i}{\sqrt L}. \tag{37}
```
Since $L=\log Y\sim(\log X)/2$, the final implied constant is independent of the fixed $s,t$.

If $S'=S_i$, a row from a smaller cap would require $S'\le sH<S_i$, which is impossible. We need only remove same-shift overlaps within the current collection. By the count between earlier (23) and (24) the total intersection size over distinct new rows with equal shifts is
```math
 \ll\frac{YW_1 C}{L^{3/4}(\log C)^{3/4}}
 =o_t(YW_1/\sqrt L).
```
Here we use $b<c$ and squarefreeness of $bc$, so distinct rows with equal sums have distinct quadratic characters. Choose $t_0>0$ small enough that (37) is at most half the lower bound in (33). Removing all the above overlaps leaves $\gg YW_1/\sqrt L$ distinct deficits.

### 4. Verifying that the targets first enter coverage in this interval

For each integer $k$ in $\sqrt X/2\le k\le\sqrt X$ convert the retained $h$ back to $M=T_k-h$.

Put $q=\lfloor\sqrt2 k\rfloor$. From $h\le2\lfloor\sqrt X/30\rfloor$ and $k\ge\sqrt X/2$ we get $2h\le 4k/15$, so $4h\le k$ and for sufficiently large parameters $2h+1/2<(\sqrt2-1)k$. Hence
```math
T_k-h>\frac{(\sqrt2 k-1)^2}{4}\ge \left\lfloor\frac{(q-1)^2}{4}\right\rfloor.
```
By [Two possible minimum sums near triangular numbers](../../01-minimum-sum/near-triangular-numbers.md) the minimum sum is $k$, and after zeros are removed all optimizers contain only positive integers.

Suppose another optimizer has at most $sH$ exceptions and at most three distinct positive values. By $\sum x_j^2=k+2h$ the exceptional entries sum to at most $\sqrt{sH(k+2h)}=o(k)$. A mode of at least 2 would give sum of squares at least $2(k-o(k))$, a contradiction. Thus the mode is 1. With only one exceptional value $h=b'T_u$, giving at most $O(C\sqrt Y)$ such deficits per plateau, which we may discard. Two exceptional values would give one of the sets $\mathcal V_{b',c'}$ already removed in (37). All remaining targets satisfy $sH<R_3\le tH$.

Multiply by the number of admissible integers $k$ and divide by $X$. Equation (32) gives
```math
 \liminf_{X\to\infty}\Pr_X(sH \lt R_3\le tH)
 \gg\alpha t^2\gg t^2-s^2\qquad(0\le s \lt t\le t_0). \tag{38}
```
This proves the uniform lower bound for intervals near the left endpoint.

### 5. Implications for the limiting distribution

Regard $R_3/H(X)$ as a random variable taking values in $[0,\infty]$. Every sequence with $X\to\infty$ has a subsequence converging in distribution. For instance, first map $x$ to $x/(1+x)$ and take a subsequence on the compact interval. Equation (1) ensures zero limiting mass at infinity. By the original coverage upper bound the upper limit of the proportion with $R_3\le tH(X)$, including zero, is $\ll t^2$, so there is no mass at the origin either. Apply (31) and the open-set inequality for weak convergence to open intervals. Every subsequential limit assigns mass at most $C(t^2-s^2)$ to $(s,t)$. This also excludes atoms on the positive real axis. Hence probabilities of intervals with finite endpoints converge, and (38) passes to the limit as well. The distribution function is Lipschitz on every bounded interval. Its derivative gives the density, and difference quotients give the stated bounds.

If we could still choose a value depending on $X$ with probability bounded below by a fixed positive constant, take a further subsequence along which both the distribution and the ratio of this value to $H(X)$ converge. Every closed neighborhood of the limiting ratio would have mass at least that positive constant under the limiting distribution, a contradiction.

## 9. Checking the references and the range of the error estimates

We list the sources and key hypotheses for the counting estimates.

- Section 9 of the [article on the median](median-and-coverage-bounds.md) gives the quaternary count in earlier (17). For a prescribed class modulo $m$ Fourier inversion inserts its indicator only in the first row. When the values agree, the second row satisfies the condition automatically. In the full modulus $q=q_0q_1$, the factor $q_0$ contains only primes dividing $2dn_i n_{i'}m$. Completing the squares modulo $q_1$ gives linear phase coefficient $(D_i-D_{i'})(8dq_0)^{-1}$. The nonzero integer shift difference ensures its greatest common divisor with $q_1$ is at most $O(B^2)$. Earlier (27) gives the exponent $3/4$ by a fourth moment of finite sums. The factor $q^{1/8}$ retained in earlier (29) combines with $\min(1,q/\sqrt Y)$ in earlier (30). Thus in (8) we can take fixed $c_0=1/16$ by increasing the fixed power $C_0$. All moduli used here are $O_{P,a}(Y^{2\beta})$, so the choice of $\beta$ in Section 3 suffices. This proof uses no representation theorem for quadratic forms requiring a fixed discriminant.
- The collision factorization in earlier (22) needs only squarefreeness of $bc$. Starting with $bxy=cz_0t$ write $x=g u,z_0=g v,(u,v)=1$ and put $\lambda=(b,v),\mu=(c,u)$. Then $b_0(u/\mu)$ and $c_0(v/\lambda)$ are coprime, so $y=c_0(v/\lambda)k,\ t=b_0(u/\mu)k$. Substitution in $4m=b(x^2+y^2)+c(z_0^2+t^2)$ gives (19). Both forms in (19) have coefficient product $bc$, allowing us to use the same $\mathcal L_i$ twice.
- The external inputs for (5) and (6) of the [article on the uniform upper bound](growing-exception-bounds.md) are the [prime number theorem for a fixed modulus, Section 2](https://www.math.tau.ac.il/~rudnick/courses/sieves2015/fixed%20progressions.pdf#page=2) and the [Pólya–Vinogradov inequality for nonprincipal characters in Pomerance, equation (1)](https://math.dartmouth.edu/~carlp/pvrev.pdf#page=1). Section 2 here uses the prime number theorem only for fixed moduli. Although the moduli in the mean square expansion grow, the required finite exponential sum estimate was proved directly in earlier (27).

## 10. Details of the sieve weight errors and normalization

### Two replacements by independent models

We may take $\beta=1/2048,\ \delta=1/16384$. Then $8(8+2)\beta<1/16$ and $8\beta<1/4$, while $d_j\le2(1+j)$ gives $\delta\sum d_j2^{-j}\le8\delta=\beta$. In the sum of squares for different shifts the product of the two short polynomials uses moduli and a number of terms both of size $O_{P,a}(Y^{2\beta})$. Thus the total quaternary counting error is at most
```math
 O_{P,a}\!\left(B^8\,Y^{-1/16+18\beta}/(p_i p_{i'})\right)=o_{P,a,t}(1).
```
Here $p_i^{-1}\ll\sqrt{L\mathcal L_i}\ll \sqrt{L\log B}$, leaving ample room in the error estimate.

We detail the second replacement by an independent model between (25) and (26). Fix the smaller form first and replace the average over the larger rectangle. The blocks separate in this independent model. Equation (25) controls the conditional expectation of the first $k$ blocks uniformly, and the product over the remaining blocks is nonnegative. Thus we can discard the dependence of the first $k$ blocks on the smaller form. Expand the squared polynomials of the remaining blocks term by term, combining repeated primes. For each $\ell> P$ in a term, let $x_\ell$ indicate divisibility of the smaller form by that prime. After integration over the larger form the local factor is exactly
```math
 \lambda_{i,\ell}+(1-\lambda_{i,\ell})x_\ell .
```
It lies between 0 and 1 and has period $\ell$. There is no need to expand this expression further. Retain the entire fixed-prime part modulo $\prod_{p_0<\ell\le P}\ell^a$. Its absolute value has a bound depending only on $P,a$. Thus the smaller rectangle still uses only $S^{2\beta}$ terms, each with additional period at most $S^{2\beta}$, giving total error $O_{P,a}(S^{4\beta-1/4})$. After the second averaging, since $x_\ell$ also has mean $\lambda_{i,\ell}$, we obtain $2\lambda_{i,\ell}-\lambda_{i,\ell}^2$. The error from the first rectangle replacement was already bounded by $O_{P,a}(Y^{4\beta-1/5})$ for each value of the smaller form, with no need to multiply it by any further sieve weight polynomial.

### Normalization and multiplicity pairs

The second-order cancellation needed in (16) has the following short proof. If $\ell$ does not divide both $n_i,n_{i'}$, then the local density formula and (14) give $B_\ell=1+O(1/\ell)$. When the prime divides coefficients in exactly one row, use boundedness of that row's density on the unit set of the other row and $`\|T_\ell-1\|_1\ll1/\ell`$. The nonunit set of the other row also has mass $O(1/\ell)$. If the prime occurs in both rows use only $B_\ell=O(1)$, an event of probability $O(1/\ell^2)$ under the limiting independent model. Hence $\mathbb E(B_\ell-1)^2\ll1/\ell^2$. The conditional average cancels the first-order term exactly,
```math
 \mathbb E B_\ell-1
 =\int (\alpha_\ell-\alpha_{\ell,a})^2/\alpha_{\ell,a}^2\,dh
 \ll1/\ell^2.
```
Combining the two estimates gives $\mathbb E B_\ell^2\le1+C/\ell^2$. Together with (18) the tail loss is $O(P^{-1/2})$. Throughout we fix $P,a,t$ first, let $Y\to\infty$ and then take the limits $a,P\to\infty$ in that order.

When combining the two forms in one row at fixed primes, the density for unit coefficients has root mean square deviation $O(\ell^{-1/2})$ from 1. Equation (14) gives the summable error $O(\ell^{-3/2})$. If $\ell\mid n_i$ we obtain only $O(\ell^{-1})$, accounted for by $E_C(n_i)$ in (7). Equations (6) and (7) give
```math
 \frac1W\sum_i w_i E_C(n_i)
 (\mathcal L_i^{-1/2}+\mathcal L_i^{1/4})\ll1,
```
so no row selection or exceptional set depending on $P$ is needed. All the key estimates above are compatible with uniformity in the critical parameter $t$.
