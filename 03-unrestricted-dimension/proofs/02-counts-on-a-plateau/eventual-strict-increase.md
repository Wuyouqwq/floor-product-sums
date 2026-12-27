# The counting correction on integer plateaus increases strictly from coefficient index two million onward

Suppose $g(M)=k$ is an integer with $k\ge12$, and set $h=\binom k2-M$ and $L=2h-k$. We study the [net correction to the triangular partition count](two-step-differences.md). Here $J(L)$ counts half-integral solutions with nonintegral entries, and $S(u)$ counts partitions of $u$ into parts $j(j-2)$ for $j\ge3$, with $S(0)=1$. Set
```math
 B(L)=\sum_{0\le u \lt L} S(u),\qquad Q(L)=J(L)-B(L).
```

**Theorem.** Interleave the even and odd columns and index each adjacent difference $Q(L+1)-Q(L)$ by $N=L+2$. Then
```math
 \boxed{N\ge2\,000\,000\ \Longrightarrow\ Q(L+1)>Q(L).}
```
The two-million threshold applies to the coefficient index $N$, corresponding to left index $`L=1\,999\,998`$. These adjacent differences cross between parity columns. For adjacent targets on the same plateau, decreasing $M$ by 1 increases $L$ by 2.

An [earlier direct estimate](two-step-differences.md) also handles adjacent differences but only from $N=10^{16}$ onward. We still use Section 4.1 of that paper for $v=1$. For the remaining levels, first use a part-deletion inequality to compare sums of truncated powers. Then sum over paired indices of the nonintegral entries to reduce the contributions of fourth and eighth roots of unity. Together these steps lower the provable threshold enough to meet the [finite verification](the-only-repeated-correction.md). The appendix checks only periodic polynomials and rational constants.

## 1. Levels indexed by the number of nonintegral entries

By the [half-integral counting formula](injections-and-step-sizes.md), the difference $Q(L+1)-Q(L)$ is coefficient $N$ of $(1-x)x\sum_u Q(u)x^u$. For $J$ fix the number $2v$ of nonintegral entries, with $r,s$ even and odd indices respectively, where $r+s=2v$. After extracting $x^{(v-1)^2+rs}$, the remaining exponent is
```math
 n=N-(v-1)^2-rs.
```
The remaining partition at this level uses three classes of parts.

- $g_k=k(k-1)$ for $k\ge0$. Take exactly $r$ terms from the even indices and exactly $s$ from the odd indices. The zero-weight indices in the two classes are 0 and 1 respectively.
- $w_i=4i(i+1)$ for $i\ge1$, with unrestricted multiplicities.
- $p_i=2v-1+4i^2$ for $i\ge0$, with unrestricted multiplicities.

Denote the combined count for these three classes by $C_{v,r,s}(n)$, taking zero at negative indices. The adjacent difference for $v=1$ already covers the entire subtraction from $B$. We therefore consider only $v\ge2$.

Separate $w_1,\ldots,w_{31}$ from the second class and put
```math
 W_j(x)=\prod_{i=1}^j(1-x^{w_i})^{-1},\quad A_j=\prod_{i=1}^j w_i,\qquad
 D=\frac12\sum_{i=1}^{31}w_i=21824 .
```
Denote a partition using the remaining parts of all three classes by $\lambda\in R$ and its weight by $a(\lambda)$. For $j>0$ put
```math
 f_j(u)=\frac{u_+^j}{\Gamma(j+1)},\qquad
 M_j=\sum_{\lambda\in R} f_j(n+D-a(\lambda)).
```

**Level lemma.** For $`N\ge 2\,000\,000`$ and $n\ge0.30N$,
```math
 A_{31}\big(C_{v,r,s}(n)-C_{v,r,s}(n-1)\big)\ \ge\ \tfrac1{10} M_{29}. \tag{1}
```
Two different indices occur here. The index $N$ labels the full difference sequence, whereas $n$ is the remaining weight after fixing $(v,r,s)$ and subtracting $(v-1)^2+rs$. Sections 2 to 5 prove the level lemma for $n\ge0.30N$. Section 6 selects a positive contribution among these levels to cover all possible negative terms with $n<0.30N$.

## 2. Comparing moments by deleting parts

Put $`A=\sqrt{\pi}\,\zeta(3/2)/2<2.32`$. The key estimate is
```math
 nM_j\le A M_{j+3/2},\qquad 1\le j\le29. \tag{2}
```
First let $R(b)$ count the partitions in $R$ of total weight $b$. For each positive part type of weight $g$ and each $\ell\ge1$, remove $\ell$ identical parts from every partition with multiplicity at least $\ell$. In the first class fill the vacancies with the zero index of the same group. Knowing the type and $\ell$ makes the operation reversible. Weighting by the original total weight gives
```math
 bR(b)\le\sum_{g}\sum_{\ell\ge1}g R(b-\ell g).
```
Hence
```math
 (n+D) M_j \le (j+1) M_{j+1}
 +\sum_{\lambda\in R}\sum_g U_j(g,n+D-a(\lambda)),\qquad
 U_j(g,u)=g\sum_{\ell\ge1}f_j(u-\ell g).
```

For $j\ge1$, the function $U_j(g,u)$ is nonincreasing in $g>0$. For $j=1$ it equals $lgu-l(l+1)g^2/2$ on each piece, where $l=\lfloor u/g\rfloor$, with nonpositive derivative. It vanishes for $u\le0$. For $j>1$ write $f_j$ as a convolution of $f_1$ with a nonnegative kernel. Temporarily restoring $w_1,\ldots,w_{31}$, the three classes of positive parts apart from $p_0$ admit the respective lower bounds $i^2,4i^2,4i^2$ for $i\ge1$. Bounding the sum above by an integral from zero gives
```math
 2\int_0^\infty U_j(t^2,u)\,dt=A f_{j+3/2}(u).
```
This follows termwise by the substitution $y=\ell t^2$ in the beta integral. The $p_0$ term is at most $f_{j+1}(u)$. Now subtract the 31 part types again. For each, the trapezoidal rule for convex functions gives
```math
 U_j(w_i,u)\ge f_{j+1}(u)-\tfrac12 w_i f_j(u).
```
Thus the right side is at most $(j+2-31)M_{j+1}+D M_j+A M_{j+3/2}$, proving (2).

In what follows write
```math
 Z=(N/2\,000\,000)^{1/12}\ge1,\qquad S=4050 Z^8 .
```
Here $S$ denotes a positive real scale, distinguished by parentheses from the partition count $S(u)$. Under the hypotheses of the lemma $n\ge 2.32 S^{3/2}$, so $M_{j+3/2}\ge S^{3/2}M_j$. We need the following consequence for integer orders,
```math
 M_j\le 1.15\,S^{j-29} M_{29},\qquad 10\le j<29. \tag{3}
```
When $29-j\ge2$, write the difference as a sum of copies of $3/2$ plus one of $0,2,5/2$. Take this remaining step first, starting at $j$. Assign probabilities proportional to $u^j$ to the positive values $u=n+D-a(\lambda)$. Equation (2) gives
```math
 \mathbb E u^{3/2}\ge \frac{\Gamma(j+5/2)}{\Gamma(j+1)}S^{3/2}\ge ((j+1)S)^{3/2}.
```
The last inequality uses convexity for a gamma distribution with shape $j+1$ and scale 1. By the power mean inequality the losses after shifts of 2 and $5/2$ are at most $(j+2)/(j+1)$ and $(j+5/2)/(j+1)$ respectively, both less than $1.15$. For $j=28$ it suffices to use $M_{28}^2\le(29/28)M_{27}M_{29}$.

## 3. An integral representation for the 31 even parts

First use seven part types at integer points with $8\mid u$. Taking coefficients at negative indices to be zero, we have
```math
 \left|\tfrac{A_7}{8}[x^u]W_7-(f_6-4256 f_4)(u+336)\right|
 \le150000 f_3(u+336). \tag{4}
```
For $u\ge0$ all seven weights divide 3360, so within a fixed residue class the coefficient is a polynomial of degree at most six in the quotient. Give $W_7$ the common denominator $(1-x^{3360})^7$. Since its numerator has degree less than $7\cdot3360$, each binomial coefficient agrees with its polynomial starting in the first period. The appendix checks forward differences of orders zero to six at quotient zero for the differences on both sides. For $u<0$ it suffices to verify $|z^3/120-1064z|\le150000$ on $0<z\le336$.

Define the integration operator $`I f(u)=\int_0^\infty f(u-y)\,dy`$ and the midpoint summation operator
```math
 T_w f(u)=w\sum_{l\ge0} f(u-(l+1/2)w).
```
All operators act only on functions with support bounded below. Put $T=\prod_{i=8}^{31}T_{w_i}$. Restoring the remaining even parts in (4) gives
```math
 A_{31}[x^u]W_{31}=8\mathbf{1}_{8\mid u}\big(T(f_6-4256 f_4)(u+D)+e_u\big),
 \qquad |e_u|\le150000 f_{27}(u+D).
```
Here $T_w f_j\le f_{j+1}$ holds for $j\ge1$ by convexity. At most one of two adjacent positions is divisible by 8, so the remainder contributes an error of at most $8\cdot150000 M_{27}$ to the left side of (1).

Take $\omega=e^{\pi\mathrm i/4}$ and write $`8\mathbf{1}_{8\mid u}=\sum_{\nu=0}^7\omega^{\nu u}`$. First consider $\nu=0$. The midpoint error has the exact representation
```math
 (I-T_w)f_j(u)=\int_0^\infty K_w(y)f_{j-2}(u-y)\,dy,\qquad
 K_w(y)=\tfrac12\operatorname{dist}(y,w\mathbb Z)^2\quad(y\ge0)
```
for $j\ge3$, by integrating by parts on each half of each interval of width $w$. For $h\ge1$ we have
```math
 0\le K_w*f_h\le \frac{w^2}{24} f_{h+1}. \qquad (5)
```
because on each interval the symmetric average of $f_h$ about the midpoint is nondecreasing in the distance from the midpoint, whereas the kernel is nonincreasing. Hence the mean of the product is at most the product of the means. Telescoping the replacements of $T_w$ by $I$ one at a time gives $T f_5\ge f_{29}-(\sum_{i=8}^{31}w_i^2/24)f_{27}$. Using also
```math
 f_6(u)-f_6(u-1)\ge f_5(u)-\tfrac12 f_4(u),\qquad
 f_4(u)-f_4(u-1)\le f_3(u),
```
we find that the constant frequency after deducting the remainder contributes at least
```math
 M_{29}-\tfrac12 M_{28}-
 \left(8\cdot150000+\sum_{i=1}^{31} w_i^2/24\right) M_{27}, \tag{6}
```
where the sum of the first seven squares divided by 24 is exactly 4256.

## 4. Cancellation at the seven nontrivial frequencies

Write each frequency as $\xi=\omega^\nu\ne1$. Fix $N,n$. When a variable of weight $w$ occurs $l$ times in the remaining partition, it carries the factor $\xi^{-lw}$. The following two transformations give positive upper bounds after summation.

### 1. Odd parts

Let $z=\omega^k$ or its conjugate be the phase, with $c_k=1.4,0.75,0.6,0.5$ for $k=1,2,3,4$ respectively. For real $y$,
```math
 \left|\sum_{l\ge0} z^l (y-l)_+^2\right|\le 2c_k\sum_{l\ge0}(y-l)_+. \tag{7}
```
Write $`y=b+h`$ with $`b`$ a nonnegative integer and $`0\le h\le1`$. With weights $`(1-h)^2,2h(1-h),h^2`$, express $`(b-l+h)^2`$ as a weighted average of $`(b-l)^2,(b-l)(b-l+1),(b-l+1)^2`$. The linear expression on the right corresponds to midpoint linear interpolation. Thus it suffices to check
```math
 \left|\sum_{j=0}^b z^j j(j+t)\right|\le c_k(b+1)(b+t),\qquad t=0,1 .
```
Once $b\bmod8$ is fixed, the expression inside the absolute value on the left is a polynomial of degree at most two in the quotient, since the leading coefficients in each block of eight terms sum to zero. Square and verify by forward differences through order four, as in the appendix.

By (7), for one odd part $p$,
```math
 \left|\sum_{l\ge0} z^l f_2(u-lp)\right|\le c_k p\sum_{l\ge0} f_1(u-lp).
```
This works simultaneously for several variables. Assign each variable a copy of $f_2$ and use $`f_a*f_b=f_{a+b+1}`$ to reconstruct the original power function. After the transformation the right side retains a positive sum over the same variable, with the exponent lowered by one and an extra factor $c_k p$. Each variable requires three orders of integration. For $q$ variables acting on $f_t$ require $3q\le t$ and use $t-3q$ more integrations. All convolutions are on the nonnegative real axis, and $f_0$ may be interpreted as the indicator of the positive half-line.

For $\xi=-1$ use $c_4=1/2$ for each odd part. For the other six frequencies use the first $q$ odd parts $p_0,\ldots,p_{q-1}$. For the four primitive eighth roots, $c_k$ alternates between the two values $1.4,0.6$, with two roots for each starting value. For the two primitive fourth roots the value is always $0.75$. Since $1.4\cdot0.6<0.92^2$, the sum of the products of these factors over the six frequencies is at most $7\cdot0.92^q$, with the additional factor $\prod_{i<q}p_i$.

### 2. The first four pairs of indices for nonintegral entries

For primitive fourth or eighth roots we can also apply the following transformation to the group with more slots. Choose the larger of $r,s$. The indices of that group start at $\epsilon=0$ or 1 and increase by 2. Consider only the first $M$ indices and fix their total occupancy $c$. The first four pairs are
```math
 (\epsilon+4j,\epsilon+4j+2),\quad 0\le j<4 .
```
In each pair the weights differ by $2\bmod4$. Fix a total of $l$ slots for the pair. As the occupancy of the second index runs from 0 to $l$, the phases form a geometric progression of ratio $-1,\mathrm i$ or $-\mathrm i$. Thus the absolute partial sums are at most $\sqrt2$. Summing against $f_0$ gives an upper bound by removing the second index, assigning all slots in this pair to the first index and multiplying by $1.415$. Assign one $f_0$ to each pair. Using these with the $q$ odd parts requires only $3q+4\le t$. After taking this absolute bound, we must restore the four removed indices successively to apply (3).

Specifically, fix a total slot count $c>0$. Let $F_{A,h}(u)$ sum $f_h$ of the remaining weight over choices of $c$ terms from the index set $A$. To restore index $b$, use
```math
 F_{A,h}\le\frac{|A|}{c}F_{A\cup\{b\},h}
  +\sum_{i\in A}(g_b-g_i)_+\,F_{A\cup\{b\},h-1}. \tag{8}
```
To prove this, take an old partition. Let $c_i$ be the multiplicity of index $i$ and $u'$ the remaining weight. Replace $l$ copies of $i$ by $b$ and put $u_l=u'-l(g_b-g_i)$. Comparing successive terms gives
```math
 c_i f_h(u')\le\sum_{l=1}^{c_i}f_h(u_l)+c_i(g_b-g_i)_+\sum_{l=0}^{c_i-1}f_{h-1}(u_l).
```
For fixed $i$ the multiplicity of $b$ in the new partition is $l$, so we can recover the old partition. Increase $c_i$ in the second term to $c$, sum and divide by $c$ to obtain (8). Thus whenever we restore an index, both terms on the right of (8) sum over the enlarged set of partitions. The first term gains only a constant factor, and the second has exponent one lower.

## 5. Reduction to seven rows of rational comparisons

We describe the quantities that the second program in the appendix computes term by term. Suppose $v/Z^6$ lies in the interval $[l,h]$. From $n\ge0.30N$ we have $v/Z^6\le1185$. The intervals and parameter $B$ are
```math
\begin{array}{c|rrrrrrr}
l&0&452&636&777&919&1018&1103\\[0pt]
h&452&636&777&919&1018&1103&1185\\[0pt]
B&0&55&44&38&32&27&24
\end{array}
```
The first column uses no pairing. The remaining columns use four pairs and set $M=\lceil B Z^3\rceil$. Every contributing configuration has total weight at most $n+D$. Outside the first $M$ indices each slot weighs at least $2B(2B-1)Z^6$, so the first $M$ indices occupy at least
```math
 c\ge c_* Z^6,\qquad
 c_* = l-\frac{2\,000\,000-(l-1)^2+D}{2B(2B-1)}>0 .
```
slots, since the larger group has at least $v$ slots. Pairing fixes $c$, so groups violating this bound can be discarded in full before transformation. Restore them in the positive upper bound afterward.

For $T f_6$ and $4256 T f_4$ of Section 3, write each $T_w$ in turn as $I-(I-T_w)$. Track the exponent $t$ and current number $z$ of kernels in each term. Start at $(6,0)$ or $(4,0)$. A factor $I$ gives $(t+1,z)$, and a factor $I-T_w$ gives $(t-2,z+1)$ with a convolution by $K_w$. Each kernel ultimately uses (5), contributing a relative error factor $w^2/(24S^2)$. Stop expanding if $z=6$ or $t\le2$ and use the midpoint upper bound for every remaining $T_w$. At this point $z\ge1$ and $t\ge1$. Take absolute values directly for all seven frequencies and both adjacent positions.

For fully expanded terms use $r'=\lfloor t/3\rfloor$ odd parts for $\xi=-1$. For the other six frequencies use $k=0$ or 4 pairs of indices and $q=\lfloor (t-k)/3\rfloor$ odd parts. Here $r'$ is just a temporary count of odd part types. The appendix checks that after restoration every exponent lies between $10$ and $28$ and that the exponent is at least 1 whenever (5) is applied.

To explain the normalization, put
```math
 U(k,q)=
 \prod_{i=0}^{q-1}\frac{2h+4i^2}{4050}
 \prod_{j=0}^{k-1}\left[
 1.415\left(\frac{B+1}{c_*}+
 \frac{\sum_{i=1,3,\ldots,b-2}(g_b-g_i)}{4050}\right)\right],
 \qquad b=4j+3.
```
For $k=0$ the second product is empty. Using the group starting at an odd index to sum the weight differences also bounds the case starting at an even index. Under normalization the second term of (8) has one lower exponent, so divide by an extra $S$. Similarly divide by an extra $S$ per odd part.

First divide the error by $M_{29}$, temporarily omitting the common factor $1.15$ in (3). The two losses in (6) give $\mathrm{main}$ in the program. For every other term an initial $f_4$ carries the additional factor $4256/S^2$ relative to $f_6$. Include each kernel as described above. For a term where expansion stops early use $16\cdot4050$. For a fully expanded term use
```math
 4050\left(2\cdot2^{-r'} U(0,r')+14\cdot0.92^q U(k,q)\right).
```
Indeed the highest degree before cancellation is 30, one above that of the main term, giving an extra factor $S$. Use the positive upper bound at the larger of the adjacent positions for both, giving a factor of 2. It suffices to estimate every expression at $Z=1$. In fact $S=4050 Z^8$, each odd part contributes at least the decay $Z^{-2}$, each index pair gives at least $Z^{-3}$ and each kernel or initial $f_4$ gives a further $Z^{-16}$. An early stop already has a kernel. Starting from $f_6$ with no kernels gives at least eight odd part types. Thus every combined exponent of $Z$ is nonpositive.

With $1.15$ included, the appendix gives respective total losses in the seven rows of less than
```math
 0.488,\ 0.638,\ 0.608,\ 0.686,\ 0.703,\ 0.767,\ 0.868 .
```
This proves (1).

## 6. One positive level absorbs all negative terms at small remaining weights

Write $X=N^{1/3}\ge125$.

### 1. A volume lower bound for the positive contribution

Take $v=\lfloor\sqrt N/5\rfloor$ and sum over $r+s=2v$. All these levels satisfy $n\ge N-2v^2\ge0.92N$. Equation (1) also gives a lower bound in terms of the total number of partitions. Fix the remaining partition and put $u=n+D-a(\lambda)$. The number of partitions using $w_1,\ldots,w_{31}$ with total weight at most $u-2D$ is at most $f_{31}(u)/A_{31}$, since adjoining a positive unit cube to each lattice point increases the weight by at most $2D$. Also
```math
 f_{29}(u)\ge\frac{30\cdot31}{(N+D)^2} f_{31}(u).
```
Thus the sum of differences at these levels is at least $90/N^2$ times the number of the following choices. Use the three classes of positive parts, with total weight at most $0.909N$ and at most $2v$ positive parts from the first class. Indeed $n-D\ge0.909N$. Fill every unused first-class slot with the even index 0. Each choice can be recovered uniquely.

Set $t=2\lfloor0.4 X\rfloor$, $d=2t$, $\sqrt\eta=2.34\sqrt X$ and $R_0=0.909N$. Use only the following $d$ weights,
```math
 k(k-1)+\eta\quad (2\le k\le t+1),\qquad
 4i(i+1)\quad(1\le i\le t/2),\qquad
 p+4i^2\quad(0\le i \lt t/2),\quad p=2v-1 .
```
artificially increasing the first-class weights. The simplex of nonnegative real coordinates with weighted sum at most $R_0$ has volume $R_0^d/(d!\prod w)$, where the product includes all the displayed weights. For the uniform volume distribution, the expected sum of first-class coordinates is at most
```math
 \frac{R_0}{d+1}\sum_{i\ge1}\frac1{i^2+\eta}
 \le\frac{R_0}{d+1}\frac{\pi}{2\sqrt\eta}\le0.98\cdot2v .
```
The last step uses $t\ge0.784X$ and $v\ge0.199\sqrt N$. By Markov's inequality at least $0.02$ of the volume satisfies the slot constraint. Round each coordinate down. Each lattice point has preimage volume at most 1, giving the desired lower bound on the number of choices.

For simple constants use the decreasing-function integral
```math
 \sum_{i\ge1}\log(1+a^2/i^2)\le\int_0^\infty \log(1+a^2/y^2)\,dy=\pi a.
```
Factor $k(k-1)$ out of the first class and $4i^2$ out of the third except at $i=0$. Write $b=t/2$. The product of all three classes of weights is at most
```math
 \frac{p(t+1)(t+2)}{2t^2}\,4^t(t!)^2(b!)^4
 \exp\!\left(\pi\sqrt\eta+\tfrac{\pi}{2}\sqrt p\right).
```
Substituting $`j!\le2.512\sqrt j\,(j/e)^j`$ for $j\ge49$, by Stirling's bound with remainder, gives a logarithm of the positive contribution greater than
```math
 4.60 X-7.36\sqrt X-X^{3/4}-11\log X-3.5 .\tag{9}
```
Specifically, the main term $2t(3+\log(R_0/(2t^3)))$ decreases on $0.784 X\le t\le0.8 X$ and still exceeds $4.60 X$ at the right endpoint. Use $p\le0.4X^{3/2}$ for the two radical terms. For the smaller logarithmic terms use $t\le X$ and $2t^2/((t+1)(t+2))\ge1.9$. The constant lower bound is
```math
 \log\left(\frac{2^{3/2}\cdot1.9\cdot0.02\cdot90}{2.512^7\cdot0.4}\right)>-3.5 .
```

### 2. A uniform upper bound for small remaining weights

If $n<0.30N$, then $2v^2>0.70N$, so $p_0\ge1.18\sqrt N$. Each level can contribute negatively by at most $C_{v,r,s}(n-1)$. Drop the slot constraint on positive parts in the first class. Take $\lambda=4/X^2$, evaluate the geometric series at $x=e^{-\lambda}$ and multiply by $e^{0.30\lambda N}$. This gives an upper bound for each level. Write
```math
 F_\lambda(t)=-\log(1-e^{-\lambda t^2}),\qquad
 u=4.72/\sqrt X .
```
The first two classes contribute at most
```math
 \int_{0.9}^{\infty}(F_\lambda(t)+F_{4\lambda}(t))\,dt
 \le\frac{1.5 A}{\sqrt\lambda}-
 0.9\big(4-2\log\lambda-\log4-4\log0.9\big).
```
to the logarithm. Indeed $i(i+1)\ge(i+0.4)^2$ for $i\ge1$, and $F_\lambda$ is decreasing and convex, so the midpoint integral applies. Then use $F_\lambda(t)\ge-\log(\lambda t^2)$ to subtract the portion from zero to $0.9$.

For the third class separate $i=0$ and use a Gaussian integral for the remaining terms. Its logarithmic contribution is at most
```math
 \log(1+1/u)+\frac{A}{2\sqrt\lambda}
 -\frac{\sqrt\pi}{4\sqrt\lambda}\sum_{j\ge1}\frac{1-e^{-uj}}{j^{3/2}} .
```
To estimate the effect of the last term on the upper bound, observe that $f(t)=(1-e^{-ut})t^{-3/2}$ is decreasing and convex, since it can be written as $`\int_0^u t^{-1/2}e^{-st}\,ds`$. By the trapezoidal rule,
```math
 \sum_{j\ge1}f(j)\ge\int_0^\infty f(t)\,dt-\int_0^1 f(t)\,dt+\tfrac12 f(1)
 \ge 2\sqrt{\pi u}-2u+\tfrac12(u-u^2/2)
 \ge 2\sqrt{\pi u}-1.61u ,
```
where $u<0.423$.

There are at most $4N$ contributing triples $(v,r,s)$, since $v\le1+\sqrt N$. Combining the bounds for the three classes, the sum of all potential negative terms has absolute value at most
```math
 \exp\!\left(3.52X-1.70 X^{3/4}+1.70\sqrt X-0.1\log X+0.1\right). \tag{10}
```
Here we used $\log(1+1/u)\le0.5\log X-\log3.3$ and $A<2.32$. Subtracting the exponent in (10) from that in (9) gives
```math
 1.08X+0.70X^{3/4}-9.06\sqrt X-10.9\log X-3.6>0 .
```
This exceeds 3 already at $X=125$ and its derivative is positive thereafter. The selected positive level therefore covers all the negative terms, proving the theorem.

## Appendix. Reproducing the constants

The following Python programs use only the standard library. The first checks the upper bound for $A$ and equations (4) and (7). The series for $A$ is estimated by an integral from term 101 onward. The real and imaginary parts of roots of unity are doubled before storage in the form $a+b\sqrt2$. The final program combines the relative losses as in Section 5. Decimal outputs are for readability only. All assertions use rational arithmetic.

~~~python
from fractions import Fraction as F
from math import isqrt,prod
from functools import lru_cache
def wt(i):return 4*i*(i+1)

# A < 2.32
assert F(887,1000)*(F(1,5)+sum(F(isqrt(10**12//(i**3))+1,10**6) for i in range(1,101)))<F('2.32')

def diff(f):
    while f:
        yield f[0]
        f=[v-u for u,v in zip(f,f[1:])]

d=[wt(i) for i in range(1,8)]
a=[1]+[0]*(3360*7-1)
for w in d:
    for i in range(w,len(a)):a[i]+=a[i-w]
for r in range(0,3360,8):
    for s in (-1,1):
        f=[]
        for n in range(r,len(a),3360):
            u=n+336
            f.append(120*150000*u**3+s*(90*prod(d)*a[n]-u**6+30*4256*u**4))
        assert min(diff(f))>=0

# A number pair (a,b) means a+b*sqrt(2).
def nonneg(x,y):
    return (x>=0 and (y>=0 or x*x>=2*y*y)) or (y>=0 and 2*y*y>=x*x)
cos2=[(2,0),(0,1),(0,0),(0,-1),(-2,0),(0,-1),(0,0),(0,1)]
for k,c in enumerate([F('1.4'),F('.75'),F('.6'),F('.5')],1):
    for t in (0,1):
        a=b=g=h=0
        scores=[]
        for j in range(120):
            z=j*(j+t)
            e,f=cos2[k*j%8]
            a+=e*z
            b+=f*z
            e,f=cos2[(k*j-2)%8]
            g+=e*z
            h+=f*z
            score=((2*c*(j+1)*(j+t))**2-a*a-g*g-2*(b*b+h*h),-2*(a*b+g*h))
            assert nonneg(*score)
            scores.append(score)
        for r in range(8):
            x,y=zip(*scores[80+r::8])
            assert all(nonneg(u,v) for u,v in zip(diff(x),diff(y)))
print("basic estimates OK")

N0=2000000
S=4050
m=30
D=sum(wt(i) for i in range(1,m+2))//2
assert D==21824
assert S**3 <= (N0*F('.30')/F('2.32'))**2
assert (1185-1)**2>=F('.70')*N0
main=F(8*150000,S**2)+F(1,2*S)+sum(F(wt(i)**2,24*S**2) for i in range(1,m+2))
for lo,hi,A in [(0,452,0),(452,636,55),(636,777,44),(777,919,38),
                (919,1018,32),(1018,1103,27),(1103,1185,24)]:
    def term(k,q):
        u=prod(F(2*hi+4*i*i,S) for i in range(q))
        if k==0:return u
        c=lo-F(N0-(lo-1)**2+D,2*A*(2*A-1))
        assert c>0 and A>=8
        for j in range(k):
            b=4*j+3
            cost=sum(b*(b-1)-i*(i-1) for i in range(1,b,2))
            u*=F('1.415')*(F(A+1,c)+F(cost,S))
        return u
    @lru_cache(None)
    def err(i,t,z):
        if z>=6 or t<=2:
            assert z>=1
            return 16*S
        if i<=m+1:
            return err(i+1,t+1,z)+F(wt(i)**2,24*S**2)*err(i+1,t-2,z+1)
        r=t//3
        k=4 if lo else 0
        q=(t-k)//3
        assert t+z-r>=10 and t+z-q-k>=10 and q>=2
        return S*(2*term(0,r)*F(1,2)**r+14*term(k,q)*F('.92')**q)
    e=err(8,6,0)+F(4256,S*S)*err(8,4,0)
    loss=(main+e)*F('1.15')
    assert loss<F('.90')
    print(lo,hi,float(loss))
~~~
