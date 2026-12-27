# Estimates and limiting distribution of the count with at most three distinct positive values

This supplements the [main article on counts and typical orders for at most three distinct positive values](counting-with-at-most-three-values.md). We retain its Classes A, B and C. The minimum sum is $T=g(M)$, and $h$ denotes the lattice baseline minus the target. All estimates with $O_\epsilon$ hold for every fixed $\epsilon>0$.

**Pointwise estimates.** For each sufficiently large deficit $h$ arising on a lattice, the count is $\asymp h$ in Class A and $\asymp h^{3/4}$ in Class B. Both classes admit leading coefficients that depend on residues. Class C has typical order $h^{1/2}$. Section 2 first proves an elementary upper bound $O_\epsilon(h^{2/3+\epsilon})$. The subsequent [lower bound](three-values-square-root-lower-bound.md) and [improved upper bound](two-nonmultiple-numerators.md) give $\sqrt h\ll K_3\ll_\epsilon h^{7/11+\epsilon}$.

**Limiting distribution.** Under uniform sampling from $1\le M\le X$, $K_3(M)/\sqrt X$ converges in distribution to the random variable in Section 6, and all fixed positive moments converge. The law has mass about $`40.9661\%`$ at zero and is otherwise continuous, with a unique strictly positive median. The median count divided by $\sqrt X$ has a limit between $0.0527$ and $0.0531$, about 29% of the normalized mean.

The atom at zero comes from Classes B and C, whose counts tend to zero after division by $\sqrt X$. Far fewer targets actually admit no optimizer meeting the restriction. Of the first $X$ targets, [only  ≍ √X do so](fixed-restricted-counts.md), a vanishing proportion.

## 1. Two elementary tools

We repeatedly use $\tau(n)\ll_\epsilon n^\epsilon$, where $\tau$ counts divisors. For a fixed positive integer $m$, the solutions of $x^2\equiv C\bmod m$ are a union of $O_\epsilon(m^\epsilon)$ arithmetic progressions with common differences at least $\sqrt m$. The number of roots modulo $m$ is at most
```math
O_\epsilon\bigl(m^\epsilon\sqrt{\gcd(C,m)}\bigr).
\tag{1}
```
This follows prime power by prime power. Modulo $p^a$, if $p^a\mid C$ we need $p^{\lceil a/2\rceil}\mid x$. Otherwise solvability requires $v_p(C)=2b<a$. After cancellation of $p^{2b}$ there are at most four unit square roots, so $x$ lies in at most four classes modulo $p^{a-b}$. Combine the conditions by the Chinese remainder theorem.

The second tool is the following estimate for $|x|,|y|,|D|,|N|\le h^{O(1)}$ and $DN\ne0$,
```math
\#\{(x,y):x^2+Dy^2=N\}\ll_\epsilon h^\epsilon.
\tag{2}
```
First absorb the square factors of $D$ into $y$, then divide out the greatest common divisor of $x,y$, for which there are at most $\tau(|N|)$ possibilities. Continue to denote the reduced equation by (2). Now $y$ is invertible modulo $|N|$ and $x/y$ is a square root of $-D$. Since $D$ is squarefree, there are at most four roots modulo each prime power and hence $O_\epsilon(h^\epsilon)$ residue classes in all. For modulus 1 use a single class.

The determinant of any two vectors in the same class is divisible by $N$. When $D>0$, multiply the second coordinate by $\sqrt D$. The transformed vectors lie on a circle of radius $\sqrt N$. Divide the circle into eight equal angular sectors. Within a sector the original determinant has absolute value strictly less than $N$ and must vanish. When $D<0$ put $w=x+\sqrt{-D}y$, so $x-\sqrt{-D}y=N/w$. Divide the solutions into $O(\log(2h))$ groups by the sign of $w$ and dyadic intervals for its absolute value. The absolute determinant of two vectors in the same group is
```math
\frac{|N|}{2\sqrt{-D}}\left|\frac{w}{w'}-\frac{w'}{w}\right|<|N|.
```
Thus the solutions in each group are collinear, and each line contains at most two solutions. This proves (2).

## 2. A pointwise upper bound for two numerators not divisible by the lattice parameter

Use equation (2) of the main article. Fix the residues of both numerators and put
```math
a=q_b>0,\quad e=q_c>0,\quad s=bc\bmod d,\qquad Q=2dh-j(d-j).
```
We use only $Q\asymp h$, $b^2u+c^2v+u^2+v^2\ll h$ and
```math
a u^2+2suv+e v^2+L_bu+L_cv=Q,\qquad L_b=b(b-d)-a,\quad L_c=c(c-d)-e .
\tag{3}
```
Thus the proof also applies to $d=4$ with $b,c$ odd. We may assume $b\ge c$.

If $b>h^{1/3}$, work in a range $B\le b<2B$ and first fix $u\ll h/B^2$ and $c\le2B$. Equation (3) becomes
```math
(2ev+2su+L_c)^2+eu(2b-d)^2
=e(4Q-4au^2+(d^2+4a)u)+(2su+L_c)^2 .
```
By (2) there are at most $O_\epsilon(h^\epsilon)$ pairs $b,v$, and at most one if the right-hand side vanishes. Each interval contributes at most $O_\epsilon(h^{1+\epsilon}/B)$ solutions.

Now put $B=h^{1/3}$ and assume neither numerator exceeds $B$. Write
```math
U=2au+2sv+L_b,\quad A=aL_c-sL_b,\quad D=ae-s^2,\quad Z_b=4aQ+L_b^2 .
```
Then
```math
U^2+4Dv^2+4Av=Z_b.
\tag{4}
```

- For $D\ne0$ we have $(2Dv+A)^2+DU^2=DZ_b+A^2$. If the right-hand side is nonzero, apply (2) for each pair $b,c$. If the right-hand side vanishes and $-D$ is not a square, then $U=2Dv+A=0$, giving at most one solution.
- In the remaining case of a vanishing right-hand side, or if $D=A=0$ and a solution exists, $Z_b$ must be a square. Write $Z_b=t^2$. Then $(t-L_b)(t+L_b)=4aQ$, giving at most $O_\epsilon(h^\epsilon)$ choices of $b$. Each $b$ allows at most two values of $A$, which determine a bounded number of choices of $c$. Allow all $v\ll\sqrt h$. Each $v$ gives at most two values of $u$.
- For $D=0,\ A\ne0$ we have $U^2\equiv Z_b\bmod |A|$ and $||U|-\sqrt{Z_b}|\ll |A|$, since $v\ll\sqrt h$ and $\sqrt{Z_b}\gg\sqrt h$. Each $U$ determines $v,u$. By (1) each pair $b,c$ gives at most $O_\epsilon(h^\epsilon\sqrt{\gcd(A,Z_b)})$ solutions.

We can sum the last bound over $c$. Fix $b$ and bound the square root by the sum of $\sqrt k$ over $k\mid Z_b,\ k\mid A$. Since $0<|A|\ll B^2$ we may restrict to $k\ll B^2$. The condition $k\mid aL_c-sL_b$ is a quadratic congruence in $c$. Cancel the bounded common factor of the leading coefficient and the modulus, complete the square and use the progression form of (1). This gives at most $O_\epsilon(h^\epsilon(B/\sqrt k+1))$ choices of $c$. After multiplication by $\sqrt k$ each $k$ contributes only $O_\epsilon(Bh^\epsilon)$. Sum over $k\mid Z_b$ and then over $b\le B$.

Combining these bounds gives the total contribution from two nonmultiples of the lattice parameter,
```math
\boxed{O_\epsilon(h^{2/3+\epsilon}).}
\tag{5}
```
To separate the classes below we need only $2/3<3/4$, so (5) suffices. For fluctuations within Class C, the [estimate by ranges of the two multiplicities](two-nonmultiple-numerators.md) reduces the exponent from $2/3$ to $7/11$.

Here and below we absorb finitely many arbitrarily small positive exponents into $\epsilon$. If there is just one numerator not divisible by the lattice parameter and no other special numerator, $F_b(u)=Q$ gives $u\mid Q$ and hence at most $O_\epsilon(h^\epsilon)$ optimizers.

## 3. The pointwise leading term for Class B

For each $r=1,\ldots,d-1$ put $q=r^2\bmod d$ and $`I_q=\int_0^{1/\sqrt q}\sqrt{1/t-qt}\,dt`$. Let $W_\ell=2d^2T_\ell$ and write $\delta_{\ell,r}$ for the proportion of all $W_\ell^2$ pairs $(b,u)$ modulo $W_\ell$ that satisfy the following congruences.
```math
b\equiv r,\quad bu\equiv j\pmod d,\qquad
qu^2+\bigl(b(b-d)-q\bigr)u\equiv Q\pmod{W_\ell}
\tag{6}
```
Put
```math
\Xi_{d,j}(h)=\sum_{\ell\ge2}\sum_{r=1}^{d-1}I_{r^2\bmod d}\,\delta_{\ell,r}.
```
This series converges uniformly, and in Class B the term with $\ell=2$ gives a uniformly positive lower bound. For every Class B target with nonintegral minimum sum,
```math
\boxed{
K_3(M)=Q^{3/4}\Xi_{d,j}(h)+O_\epsilon(h^{7/10+\epsilon}) .
}
\tag{7}
```
For a Class A target with nonintegral minimum sum, the same formula with the same error term counts optimizers with exactly one nonmultiple and one multiple of the lattice parameter among the special numerators.

**Proportion of admissible residues.** Put $W=W_\ell$. For fixed $b$, completing the square and applying (1) bounds the number of $u\bmod W$ satisfying (6) by $O_\epsilon(W^\epsilon\sqrt{\gcd(W,Z_b)})$, where $Z_b=4qQ+(b(b-d)-q)^2$. For $k\mid W$, the condition $k\mid Z_b$ first requires $b(b-d)-q$ to lie in $O_\epsilon(k^\epsilon)$ progressions of common difference at least $\sqrt k$. Completing the square in $b$ and applying (1) again gives progressions of common difference at least a constant times $k^{1/4}$. Thus modulo $k$ the number of possible $b$ is at most $O_\epsilon(k^{3/4+\epsilon})$. Hence
```math
W^2\delta_{\ell,r}
\ll_\epsilon W^\epsilon\sum_{k\mid W}\sqrt k\,\frac Wk\,k^{3/4+\epsilon}
\ll_\epsilon W^{5/4+\epsilon},
```
Thus $\delta_{\ell,r}\ll_\epsilon\ell^{-3/2+\epsilon}$ independently of $h$.

**Small $\ell$.** For fixed $\ell,r$, whenever (6) holds and $F_b(u)<Q$, the multiplicity $w=(Q-F_b(u))/W$ is a positive integer. Each admissible residue class contributes
```math
I_q Q^{3/4}/W^2+O(\sqrt Q/W+1)
```
points in this region. Indeed, start with $qu^2+b^2u<Q$ in the first quadrant. Substituting $`u=\sqrt Q\,t`$ gives area $I_q Q^{3/4}$. The original region replaces $b$ by $b-d/2$ and the right-hand side by $Q+(d^2/4+q)u$, with $u\ll\sqrt Q$. The translation, the change of the right-hand side to $Q+O(\sqrt Q)$ and removal of $0<u<1$ together change the area by $O(\sqrt Q)$. The remaining boundary consists of a fixed number of monotone curves of total length $O(\sqrt Q)$. Counting by squares of side $W$ gives an error at most the number of squares crossed by the boundary.

Take $R=h^{1/10}$. For $\ell\le R$ multiply the error per class by the number of admissible classes and sum, obtaining
```math
O_\epsilon\bigl(h^\epsilon(\sqrt h\,R^{3/2}+R^{7/2})\bigr).
```
Extending the series in the main term to infinity costs $O_\epsilon(h^{3/4}R^{-1/2+\epsilon})$.

**Large $\ell$.** We also need to truncate the actual count. Put $B=h^{3/10}$ and $V=h^{2/5}$.

1. For $b>B$ first choose $b$ and $u\ll h/b^2$. The remaining positive integer $Q-F_b(u)$ has at most $O_\epsilon(h^\epsilon)$ possible divisors $T_\ell$, each determining $w$. The total is $O_\epsilon(h^{1+\epsilon}/B)$.
2. For $\ell>V$ first choose $w\ll h/V^2$ and $u\ll\sqrt h$. Completing the square gives
   $`\displaystyle u(2b-d)^2+d^2w(2\ell-1)^2 =4Q-4qu^2+(d^2+4q)u+d^2w .`$
   Multiply by $u$ and apply (2) for a total of $O_\epsilon(h^{3/2+\epsilon}/V^2)$.
3. It remains to consider $b\le B$ and $R<\ell\le V$. Split into intervals $J<\ell\le2J$. Fix $b$ and put $U_b=\min(\sqrt h,h/b^2)$. By (1), for a given $\ell$ the number of $u\ll U_b$ is at most
   $`\displaystyle O_\epsilon\left(h^\epsilon(1+U_b/J^2)\sqrt{\gcd(W_\ell,Z_b)}\right)`$
   For $k\mid Z_b,\ k\ll J^2$, since $W_\ell=d^2\ell(\ell-1)$, the condition $k\mid W_\ell$ selects at most $O_\epsilon(h^\epsilon(J/k+1))$ choices of $\ell$. This follows by distributing the prime powers of $k/\gcd(k,d^2)$ between the coprime integers $\ell,\ell-1$. Multiplication by $\sqrt k$ gives $O_\epsilon(Jh^\epsilon)$. There are only $O_\epsilon(h^\epsilon)$ divisors $k\mid Z_b$. Sum over $b$ and use $\sum_b U_b\ll h^{3/4}$ to bound this interval's contribution by $O_\epsilon(h^\epsilon(BJ+h^{3/4}/J))$.

All contributions fit within the error term of (7). Combining this with (5) and the absence of Class B optimizers using only multiples proves the assertion.

## 4. The pointwise leading term for Class A

For either sequence $P_b=T_b\ (b\ge2)$ or $P_b=S_b\ (b\ge3)$ define
```math
U_P(x)=\sum_{b \lt c}\frac{g_{bc}}{P_b P_c}\mathbf1_{g_{bc}\mid x},
\qquad g_{bc}=\gcd(P_b,P_c).
```
Both series converge uniformly, with tail $O_\epsilon(R^{-1+\epsilon})$ when truncated at $c\le R$. Indeed, if $k\mid P_b$, then $b\gg\sqrt k$ and the condition involves only $O_\epsilon(k^\epsilon)$ residue classes modulo $2k$. For $T_b$ distribute the prime powers of $2k$ between $b,b-1$. For $S_b$ the common divisor of $b,b-2$ is at most 2, so the extra power of 2 also admits only a bounded number of allocations. Bounding each progression by its first term plus an integral gives $\sum_{k\mid P_b}k/P_b\ll_\epsilon k^\epsilon$, where the summation index is $b$. Bound $g_{bc}$ by the sum of common divisors. For fixed $c$ sum first over $k\mid P_c$ and then use $\sum_{c>R}c^{-2+\epsilon}\ll_\epsilon R^{-1+\epsilon}$.

For every $x\ge1$ we have
```math
\sum_{b \lt c}\#\{u,v\ge1:P_bu+P_cv=x\}
=xU_P(x)+O_\epsilon(x^{2/3+\epsilon}).
```
Truncate at $R=x^{1/3}$. Each numerator pair in the initial sum contributes only $O(1)$ rounding error. In the tail, fix $c,v$. Then $P_b$ must divide $x-P_cv>0$, leaving only $O_\epsilon(x^\epsilon)$ choices. Now use $\sum_{c>R}x/P_c\ll x/R$.

**Nonintegral minimum sums.** In Class A put $x=h/d$. Including optimizers with at most two positive values and only multiples of the lattice parameter adds just $O_\epsilon(h^\epsilon)$ terms. The preceding two sections yield a sharper two-term formula,
```math
\boxed{
K_3(M)=xU_T(x)+Q^{3/4}\Xi_{d,0}(h)+O_\epsilon(h^{7/10+\epsilon}) .
}
\tag{8}
```
where the contribution to $U_T$ from $b=2$ alone equals 1.

**Integer minimum sums.** Put $k=T,\ L=2h-k$. Then
```math
\boxed{
K_3(M)=hU_T(h)+L_+\bigl(U_S(L)-3/4\bigr)+O_\epsilon(h^{3/4+\epsilon}).
}
\tag{9}
```
The integer count in Section 5 of the main article applies pointwise. Use $U_T$ to drop the coordinate sum constraint for $1,2,c$ temporarily, then subtract $L_+/S_c+O(1)$. It suffices to sum up to $T_c\le h$. Truncation and rounding cost $O(\sqrt h)$ in total. When 1 is absent use $U_S$ instead. For integer optimizers with at most two distinct positive values we need only check single divisors and the vector consisting entirely of 2s.

To bound the error from half-integer optimizers with nonintegral entries, take $d=4,p=2k$. Write $h'=h-\lfloor k/2\rfloor$ for the deficit here and use $Q'=8h'-j(4-j)$. By the main article, when the minimum sum is sufficiently large the main numerator 4 occurs, as does at least one odd numerator $b$, say with multiplicity $u$. If the other special numerator is also odd apply (5) directly. If there is an even numerator $c\ne4$ with multiplicity $v$, then
```math
Q'-F_b(u)=\bigl(c(c-4)+2u(bc\bmod4)\bigr)v .
```
Here $u$ is positive and even, and the parenthesis is strictly positive even for $c=2$. Thus fixing $b,u$ leaves only $O_\epsilon(h^\epsilon)$ choices. The number of possible pairs $b,u$ is $O((1+\max(h',0))^{3/4})$. For bounded $h'$ the half-integer loss formula gives a uniform bound on the count without the main entry. This proves (9).

## 5. Comparing the three classes and bounding all counts

The main article gives the pointwise lower bounds for Classes A and B. The upper bounds follow from uniform convergence in (7)–(9). Equation (5) alone separates Class C from Class B. For sufficiently large realized deficits $h$, $K_3(M)>h^{7/8}$ characterizes Class A, $h^{17/24}<K_3(M)\le h^{7/8}$ characterizes Class B and the remaining cases belong to Class C. Including bounded deficits, positive offsets and the other cases gives $K_3(M)\ll\sqrt M$ for every target.

**How large can the ratio of counts be at targets 210 apart on the same plateau?** Require $K_3$ positive at both targets and divide the larger count by the smaller. Bounded deficits and positive offsets give only bounded ratios. For large deficits, $h$ and $h-210$ are comparable and the two positions on the same plateau have the same class. In Classes A and B the pointwise upper and lower bounds match in order, giving a constant bound on the ratio. In Class C, among the first $X$ targets we use $h\ll\sqrt X$ to obtain
```math
 \frac{\max(K_3(M),K_3(M+210))}{\min(K_3(M),K_3(M+210))}
 \ll_\epsilon h^{7/11-1/2+\epsilon}
 =h^{3/22+\epsilon}\ll_\epsilon X^{3/44+\epsilon}.
```
Improving the pointwise upper bound in Class C to $O(\sqrt h)$ would bound this ratio by an absolute constant. Both questions remain open. For other step sizes see the [classification of maximal ratios](../../05-few-distinct-values/ratios-at-adjacent-targets.md).

## 6. The overall limiting distribution and median

Use $H,L$ for two independent systems of random residues. First truncate the following series to finitely many terms, take the least common multiple of all moduli involved, and draw two independent uniform residues modulo this number. Letting the cutoff tend to infinity defines the joint distribution of the series. Put
```math
G_1(z)=zU_T(H)+(2z-1)_+\bigl(U_S(L)-3/4\bigr),\qquad
G_d(z)=zU_T(H)/d\quad(d>1).
```
The quantities $h,2h-k$ in the main article are independent and uniform modulo any fixed modulus because the transformation from $k,h$ is invertible. In Class A cells of other lattices, $h/d$ is likewise uniform modulo every fixed modulus. Take an independent variable $V$ uniform on $[0,1]$. The following procedure gives the overall limiting law.

- Choose $d,z$ with the weights $`\rho_d(z)\,dz`$ from the main article.
- With probability $1/d^2$ take the value $`\sqrt{2V}\,G_d(z)`$, and otherwise take 0.

Indeed, after division by $\sqrt X$ the counts for Classes B and C tend uniformly to zero. For Class A apply (8), (9) and Section 2 of the main article. Uniform convergence of the series justifies interchanging the limits. Since $K_3(M)/\sqrt X$ is uniformly bounded, all fixed positive moments converge as well. As a check, $\mathbb E U_T(H)=A,\ \mathbb E U_S(L)=B$, recovering the mean in the main article.

For $`0<z\le c_*-a_d`$ we have $G_d(z)>0$. In the integer case use $G_1(z)\ge z-3(2z-1)/4>0$ when $z>1/2$. Thus the mass at zero is exactly $1-\sum_d J_d(0)/d^2$. On the positive half-line the factor $\sqrt{2V}$ makes the distribution function continuous and strictly increasing between zero and the essential supremum. The mass at zero is less than one half, so the median is unique. Writing $m(X)$ for the median count over the first $X$ targets, we have
```math
m(X)\sim \lambda\sqrt X,\qquad
\sum_{d\in\mathcal D}\frac1{d^2}
\int \rho_d(z)\,\mathbb E\left(1-\frac{\lambda^2}{2G_d(z)^2}\right)_+\,dz
=\frac12 .
\tag{10}
```
Similarly, $K_3(M)/h^{3/4}$ has a limiting distribution within Class B. Use the residue cell to determine $d,j$, choose a uniform lift of the fixed residue $h\bmod d$, and multiply $\Xi_{d,j}(h)$ by $(2d)^{3/4}$. This follows directly from (7) and uniform convergence of the series.

## 7. Numerical bounds on the median

The constant in (10) satisfies
```math
\boxed{0.0527<\lambda<0.0531.}
```
Thus the ratio of the median count to the mean count tends to approximately 29%. We enclose the left-hand side of (10) between rational numbers to obtain reproducible bounds.

**Triangular number contribution.** Write $U=U_T(H)$ and construct $U_0\le U$. Keep only terms with $c\le4000$ and $g_{bc}\mid720720$, rounding each coefficient down to a multiple of $10^{-14}$. Add the full contribution $2/4000$ from $b=2,\ c>4000$. The value of $U_0$ depends only on $\gcd(H,720720)$. The program checks $U_0>1.1$ in each case, and
```math
\mathbb E(U-U_0)<1.420264-\mathbb E U_0 .
```
Here we use $A=8-4\zeta(2)<1.420264$.

First consider every $d>1$ and the portion $z\le1/2$ of integer plateaus. The probability in the integrand of (10) is
```math
\left(1-\frac{w^2}{z^2U^2}\right)_+,\qquad w=\lambda d/\sqrt2.
```
Replacing the variable by $U_0$ gives a lower bound. For any $u\ge1.1$ the derivative of this expression with respect to $u$ is nonzero only on $z>w/u$, apart from the boundary. Multiplying by $\rho_d(z)/d^2$ and integrating bounds it by
```math
\frac{\sqrt d}{d^2}\int_{w/u}^\infty\frac{2w^2}{z^2u^3}\,dz
=\frac{\sqrt2\lambda}{\sqrt d\,u^2}.
```
Piecewise integration or monotonicity handles the truncation point directly. Since $\sqrt2\sum_d1/\sqrt d<5$, adding $\frac{500}{121}\lambda(1.420264-\mathbb E U_0)$ to the lower estimate gives an upper bound.

**Integer plateaus with $z>1/2$.** On the one hand,
```math
G_1(z)\ge\min\bigl(U_0/2,\ 0.915U_0-0.6225\bigr)
```
follows from the endpoints of the linear function $zU_0-3(2z-1)/4$ on $z\in[1/2,0.915]$. On the other hand, $\mathbb EG_1(z)=Az+(B-3/4)(2z-1)<1$. At the two tested values of $\lambda$ the truncation is inactive. By convexity of $x^{-2}$ the probability in the integrand is at most $1-\lambda^2/2$. For a lower bound substitute the minimum above and average.

**Integration.** Take $N=100000$. The density $\rho_d(z)$ is nonincreasing, while the probability in the first part is nondecreasing. Use the two endpoint bounds on each subinterval of length $1/N$. Bound each square root by integers after scaling by $10^{14}$, rounding the support length $\sqrt2-\sqrt d/2$ outward in the appropriate direction as well. In the program $S$ is the scale, $Q$ the fixed truncation modulus and $B$ the cutoff index. Add the classes exceeding the threshold in decreasing order of $U_0$, accumulating just their weights and the corresponding weighted sums of reciprocal squares. All calculations use integers or rationals except for display.

~~~python
from math import isqrt,gcd
from fractions import Fraction as F
D=(1,2,3,5,6,7)
S=10**14
Q=720720
B=4000
N=100000
T=[i*(i-1)//2 for i in range(B+1)]
W={1:2*S//B}
for b in range(2,B):
    x=T[b]
    for c in range(b+1,B+1):
        y=T[c]
        g=gcd(x,y)
        if Q%g==0:W[g]=W.get(g,0)+S*g//(x*y)
def phi(n):
    for p in (2,3,5,7,11,13):
        if n%p==0:n=n//p*(p-1)
    return n
Z=sorted(((sum(w for g,w in W.items() if r%g==0),phi(Q//r)) for r in range(1,Q+1) if Q%r==0),reverse=True)
assert sum(p for u,p in Z)==Q
assert Z[-1][0]*10>11*S
tail=F(1420264,10**6)-sum(F(u*p,S*Q) for u,p in Z)
R={d*e:isqrt(d*e*S*S) for d in D for e in D}
def test(q,top):
    def den(d,i):
        a=R[d]+top
        for e in D:
            if e==d:continue
            b=((2+e)*S*N-(R[e*d]+1-top)*N-2*i*(R[e]+1-top))//(2*N)+top
            a=a*max(0,min(S,b))//S+top
        return a
    val=F(0)
    for d in D:
        n=(N*(2*(R[2]+top)-(R[d]+1-top))+top*(2*S-1))//(2*S)
        m=N//2 if d==1 else n
        num=(q.numerator*N*d)**2
        k=mass=inv=t=0
        for i in range(top,m+top):
            if i==0:continue
            bot=2*(q.denominator*i)**2
            while k<len(Z) and Z[k][0]**2*bot>num*S*S:
                u,p=Z[k]
                mass+=p
                inv+=p*(S**3//(u*u)+1-top)
                k+=1
            surv=(mass*S-(num*inv//bot+1-top))//Q+top
            t+=den(d,i+1-2*top)*surv
        val+=F(t,S*S*N*d*d)
        if d==1:
            prob=1-q*q/2 if top else 1-sum(F(p,Q)*q*q/(2*min(F(u,2*S),F(183,200)*F(u,S)-F(249,400))**2) for u,p in Z)
            high=sum(den(1,i+1-2*top) for i in range(m+top,n+top))
            val+=prob*F(high,N*S)
    if top:val+=F(500,121)*q*tail
    return val
print('tail',float(tail))
for q,top in [(F(527,10000),0),(F(531,10000),1)]:
    ans=test(q,top)
    print(q,top,float(ans))
    if top:assert ans<F(499906,10**6)
    else:assert ans>F(500029,10**6)
~~~
