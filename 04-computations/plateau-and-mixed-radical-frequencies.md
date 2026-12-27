# Counts of plateaus, mixed square classes and targets without exact optimizers

**Theorem.** Let $x$ be any nonnegative real vector of arbitrary finite dimension, with $T(x)=\sum_i x_i$ and $\Phi(x)=\sum_{i<j}\lfloor x_ix_j\rfloor$. For a positive integer $M$ let $g(M)$ be the minimum sum subject to $\Phi(x)\ge M$. Each count $A(X)$ in the table and the exact coefficient $C$ in the same row satisfy the following formula for any fixed $\epsilon>0$.
```math
A(X)=C\sqrt X+O_\epsilon(X^\epsilon).
```
All seven counts divided by $X$ tend to zero. Under uniform sampling over plateaus, the probability that $g$ takes a value involving mixed radicals on the chosen plateau tends to $M_{\mathrm{mix}}/(Z+R+M_{\mathrm{mix}})$, approximately **2.12%**.

| Objects counted for $1\le M\le X$ | Exact limiting coefficient | Approximate value |
|---|---|---:|
| Distinct values of $g$, equivalently the number of plateaus | $Z+R+M_{\mathrm{mix}}$ | 5.258407246476 |
| Targets for which none of the six basic families can attain $\Phi\ge M$ under $T\le g(M)$ | $H+R+M_{\mathrm{mix}}+G$ | 0.841291235353 |
| Right endpoints with exactly six exact optimizers | $C_6$ | 0.140695803363 |
| Plateaus on which $g$ involves mixed radicals | $M_{\mathrm{mix}}$ | 0.111372656782 |
| Targets for which $g(M)$ involves mixed radicals | $M_{\mathrm{mix}}+G$ | 0.112912145261 |
| Those targets in the preceding row with an exact optimizer | $M_{\mathrm{mix}}$ | 0.111372656782 |
| Targets without an exact optimizer | $G$ | 0.001539488479 |

A plateau is a maximal interval on which $g$ is constant. Its right endpoint satisfies $g(M)<g(M+1)$. We count a plateau if it intersects $[1,X]$, but count a right endpoint only if it is at most $X$. These conventions differ by at most 1 in the count. The square root of a squarefree positive integer and all its positive rational multiples form a square class. If the positive coordinates of an optimizer belong to two different square classes, the minimum sum is a sum of one number from each class. We call such sums mixed radicals. An exact optimizer satisfies $T(x)=g(M)$ and $\Phi(x)=M$. Their number up to permutation and deletion of zeros is $N(M)$.

**Finite comparison.** The [minimum-sum table for M ≤ 10¹²](corrections-through-one-trillion.md) has **5,258,430 plateaus**. Of these, 111,389 have minimum sums involving mixed radicals and cover 112,954 targets. Among them 1,565 targets satisfy $N(M)=0$, while the other $112{,}954-1{,}565=111{,}389$ all admit exact optimizers. The leading term in the first row predicts about 5,258,407 plateaus, some 23 below the actual count. This difference applies only to that particular limit.

**Basis of the proof.** The [unified formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md) gives the minimum sum, [All optimizers at right endpoints](../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/classification-at-right-endpoints.md) identifies the right endpoints with $N(M)=6$, and the [existence criterion for exact optimizers](../03-unrestricted-dimension/01-minimum-sum/when-exact-optimizers-do-not-exist.md) identifies the targets with $N(M)=0$. Below we derive the leading terms and an $o(\sqrt X)$ remainder by elementary methods. The [error bound for plateau frequencies](../01-bounds/frequencies-and-counting-errors.md) proves the stronger estimate stated above, without giving a directly usable error constant.

## Plateau frequencies for fixed residue and offset

Take $`D=\{1,2,3,5,6,7\}`$. For $d\in D$ write $p=dn+j$ with $0\le j<d$. The basic vector consisting of $n$ copies of $\sqrt d$ and one entry $j/\sqrt d$ has $T=p/\sqrt d$ and its value of $\Phi$ is
```math
H_d(p)=d\binom n2+nj.
```
Under $T\le t$ the largest value of $\Phi$ among the six basic families is $F_0(t)=\max_{d\in D}H_d(\lfloor t\sqrt d\rfloor)$. The second row in the table counts targets satisfying $F_0(g(M))<M$.

Classify the 52 families in the unified formula by $d$ and residue $j$. Each fixed offset $0\le x<1$ (denoted by $\delta$ in that formula) gives $T=(p+x)/\sqrt d$ and $\Phi=H_d(p)+K$ with fixed $K$. Order by increasing $x$ and keep only entries whose $K$ strictly exceeds the previous maximum. After assigning the families with repeated coordinate 2 to $d=1$, odd and even numerators have identical offsets and increments and can be counted together. The individual correction at $M=213$ and the restrictions on families with too few repeated coordinates affect only finitely many targets.

Let $[u]_0^1=\min(1,\max(0,u))$. **Fix $d$, residue $j$ and offset $x$.** The number of plateaus for which the corresponding $T$ is the minimum sum, divided by $\sqrt X$, tends to

```math
w_d(x)=\sqrt{\frac2d}
\prod_{\substack{e\in D\\e\ne d}}
\left[1+\frac e2-\sqrt e\left(\frac{\sqrt d}2+\frac{x}{\sqrt d}\right)\right]_0^1.
```

For $t=(p+x)/\sqrt d$ to be a minimum sum, the objective $\Phi$ must exceed every value attained at $T<t$. For the same $d$, candidates with numerator below $p$ fall short of the current value by at least a constant times $p$, and candidates with numerator $p$ and smaller offset have already been handled by ordering the increments $K$. For distinct $d,e$ two fixed-offset sequences of sums can agree at most once. Otherwise subtracting the two equalities would make $\sqrt{e/d}$ rational. Apart from finitely many coincidences, for $e\ne d$ the maximum of $\Phi$ under $T<t$ is $H_e(\lfloor t\sqrt e\rfloor)+O(1)$, since every residue admits zero offset and the increments are uniformly bounded.

By $H_d(p)=p^2/(2d)-p/2+j(d-j)/(2d)$, the current value of $\Phi$ minus the preceding maximum is

```math
\frac{t}{\sqrt e}\left(\{t\sqrt e\}-\tau_e\right)+O(1),
\qquad
\tau_e=\sqrt e\left(\frac{\sqrt d}2+\frac{x}{\sqrt d}\right)-\frac e2.
```

Outside the narrow bands $`|\{t\sqrt e\}-\tau_e|\le A/p`$, the function $g$ takes the value $t$ if and only if $`\{t\sqrt e\}>\tau_e`$ for every $e\ne d$. We may take the constant $A$ large enough that whenever this condition holds, the values of $\Phi$ from all competing families lie below $H_d(p)$. Thus if an offset for a given numerator yields a plateau, all earlier retained offsets for that numerator also yield plateaus. The length of a positive-offset plateau is exactly the increase in $K$ over the preceding offset.

Along $p=dn+j$ the increments of the five fractional parts are $\sqrt{de}$. Together with 1 they are linearly independent over the rationals, since dividing any relation by $\sqrt d$ gives a rational relation among six distinct squarefree radicals. Thus for every nonzero integer frequency vector the exponential sum is a finite geometric sum with ratio different from 1, and its average tends to zero. By the equidistribution criterion, the five fractional parts are jointly equidistributed in the unit cube. The product of the lengths of the five admissible intervals gives the limiting proportion of candidates that are minimum sums. Multiplying by the $\sqrt{2X/d}+O(1)$ candidates in this class with $\Phi\le X$ gives the coefficient $w_d(x)$.

Only $O(\log X)$ cases in the narrow bands require separate checks. Each increment $\alpha=\sqrt{de}$ is a quadratic irrational. Taking $k$ to be a nearest integer to $q\alpha$, we have $|q^2de-k^2|\ge1$ and hence $|q\alpha-k|\ge c/q$. Thus for $N\le n<2N$ any two distinct fractional parts are separated by at least $c/N$, so a band of width $O(1/N)$ contains only $O(1)$ points. Now double $N$ successively. This estimate controls only the narrow bands. The elementary argument above still gives an overall error of $o(\sqrt X)$.

## Computing the seven coefficients

**Zero offset.** Each $d$ has $d$ residues, giving the plateau coefficient $`Z=\sum_{d\in D}d\,w_d(0)`$. Outside the narrow bands, whenever a zero offset yields a plateau, the largest $\Phi$ among the six basic families is $H_d(p)$. The $K$ targets on this plateau above that value all require other vectors. For $d=5$ only residue 0 has $K=1$. For $d=6,7$ residue 0 has $K=2$ and every other residue has $K=1$. In the remaining cases $K=0$. Summing gives

```math
H=w_5(0)+7w_6(0)+8w_7(0).
```

For $M\ge381$, right endpoints with $N(M)=6$ come only from $d=5,6,7$ at zero offset and residue $1$ or $d-1$. Thus
```math
C_6=2\big(w_5(0)+w_6(0)+w_7(0)\big).
```

**Positive offsets in a single square class.** Each increases the value by 1 over the previous offset. There are two for $d=1$ and one for each of the three residues for $d=3$. For $d=5$ the offset $1/4$ occurs at residues 1 through 4 and the offset $1/2$ at residues 0, 2 and 3. For $d=6$ the offset $2/5$ occurs at residues 1 through 5. The coefficients for plateaus and targets are both

```math
R=w_1(2/3)+w_1(5/6)+3w_3(1/2)+4w_5(1/4)+3w_5(1/2)+5w_6(2/5).
```

**Nine families mixing two square classes.** Write $a=\sqrt{10}-3,\ b=7\sqrt2-9$. The table groups the families by $d$. The second column gives $p\bmod d$ and the third the sum of the entries other than the repeated $\sqrt d$. The last column gives the increase in $K$ over the preceding offset for the same numerator.

| $d$ | Residue | Sum of other entries | Offset $x$ | Increase in $K$ |
|---:|---|---|---|---:|
| 2 | 0 | $17/\sqrt5$ | $(17a+1)/5$ | 1 |
| 2 | 0 | $6\sqrt5$ | $6a$ | 2 |
| 2 | 1 | $5\sqrt5$ | $5a$ | 1 |
| 2 | 1 | $22/\sqrt5$ | $(22a+1)/5$ | 1 |
| 3 | 0 | $14/\sqrt6$ | $b$ | 1 |
| 5 | 4 | $3\sqrt2$ | $3a$ | 1 |
| 5 | 1 | $3\sqrt2+2/\sqrt5$ | $3a$ | 1 |
| 5 | 2 | $4\sqrt2$ | $4a$ | 1 |
| 5 | 4 | $4\sqrt2+2/\sqrt5$ | $4a$ | 1 |

Counting each of the nine rows once gives the coefficient for plateaus with mixed radicals,

```math
\begin{aligned}
M_{\mathrm{mix}}={}&w_2((17a+1)/5)+w_2(6a)+w_2(5a)+w_2((22a+1)/5)\\[0pt]
&+w_3(b)+2w_5(3a)+2w_5(4a).
\end{aligned}
```

The only offset with increment 2 corresponds to $s$ copies of $\sqrt2$ and six of $\sqrt5$. Here $p=2s+18$, the right endpoint is $S_s=s^2+17s+75=H_2(p)+3$ and the preceding offset with the same numerator gives $H_2(p)+1$. If the plateau contains two targets, $N(S_s-1)=0$ and $N(S_s)>0$. If another vector of smaller sum already satisfies $\Phi\ge S_s-1$, the plateau consists solely of its right endpoint. [Such exceptions exist](../03-unrestricted-dimension/01-minimum-sum/singleton-plateaus-with-six-root-5-entries.md), but they occur only within the narrow bands above and do not affect the leading term. Every other plateau with mixed radicals contains a single target. Thus

```math
G=w_2(6a),\qquad
\text{coefficient for targets with mixed radicals}=M_{\mathrm{mix}}+G,\qquad
\text{coefficient for those admitting exact optimizers}=M_{\mathrm{mix}}.
```

Outside the narrow bands, every target on a positive-offset plateau exceeds the maximum of $\Phi$ among the six basic families at that sum. Inside the bands the number of targets per plateau satisfying $F_0(g(M))<M$ has a constant upper bound, as does the length of a plateau with mixed radicals. Truncating the last plateau at $X$ likewise affects only a bounded number of terms in the counts. Summing the contributions from zero offsets, positive offsets in a single square class and positive offsets mixing two classes gives all the coefficients at the start.

## Reproducing the coefficients in Python

The following standalone program uses only the Python standard library. It evaluates the seven coefficients approximately in the order of the opening table. The actual number of plateaus and the number of targets with mixed radicals can be computed [one plateau at a time from the source code](corrections-through-one-trillion.md). Neither calculation requires the historical archive.

~~~python
from math import sqrt, prod
S = (1, 2, 3, 5, 6, 7)
a, b = sqrt(10)-3, 7*sqrt(2)-9

def w(d, x=0):
    v = sqrt(d)/2 + x/sqrt(d)
    return sqrt(2/d)*prod(min(1, max(0, 1+e/2-sqrt(e)*v))
                          for e in S if e != d)

Z = sum(d*w(d) for d in S)
H = w(5) + 7*w(6) + 8*w(7)
R = (w(1,2/3) + w(1,5/6) + 3*w(3,1/2)
     + 4*w(5,1/4) + 3*w(5,1/2) + 5*w(6,2/5))
M = (w(2,(17*a+1)/5) + w(2,6*a) + w(2,5*a)
     + w(2,(22*a+1)/5) + w(3,b) + 2*w(5,3*a) + 2*w(5,4*a))
G = w(2,6*a)
C6 = 2*(w(5)+w(6)+w(7))

for x in (Z+R+M, H+R+M+G, C6, M, M+G, M, G):
    print(f"{x:.12f}")
~~~

[Computations for M ≤ 10¹²](corrections-through-one-trillion.md) · [Distribution of exact optimizer counts under uniform sampling over targets](limiting-distribution-of-counts.md) · [Conjectures and progress](../conjectures-and-results.md)
