# Positive numerator constructions on the lattice with denominator √6

This article groups the parameter families settled by earlier work according to the construction used. The four-entry proofs covering every nonnegative deficit are divided by residue into three articles, for [0 and 3](../07-three-and-four-term-constructions/root-6-residues-0-and-3.md), [1 and 5](../07-three-and-four-term-constructions/root-6-residues-1-and-5.md) and [2 and 4](../07-three-and-four-term-constructions/root-6-residues-2-and-4.md).

Write $H_6(6n+j)=6\binom n2+nj$ for $0\le j<6$. We ask which parameters $(j,h)$ admit at most eight nonnegative integer numerators taking at most three distinct values and satisfying

```math
W=\sum b_i\equiv j\pmod6,\qquad H_6(W)-\sum_{i \lt k}\lfloor b_ib_k/6\rfloor=h.
```

Each row below holds for every listed deficit. Their union gives the coverage. Of the early proofs covering entire columns, [residues 1 and 5](root-6-residues-1-and-5-seven-terms.md) use Sections 3 and 5, while [residues 2 and 4](root-6-residues-2-and-4-eight-terms.md) use Sections 1 and 6. The [six-entry proof for residues 0 and 3](root-6-residues-0-and-3-six-terms.md) independently covers all nonnegative deficits. Sections 2 and 4 below use just five entries in some cases.

| $j$ | Values of $h\ge0$ covered here | Upper bound on number of numerators | Section |
|---|---|---:|---|
| $0,3$ | $h\equiv0,2\pmod3$ | 5 | Section 2 |
| $3$ | $h\equiv4\pmod8$ | 5 | Section 4 |
| $1,5$ | $h\equiv4\pmod8$ or $3h-5=4^a(24k+13)$, $a,k\ge0$ | 5 | Sections 3 and 5 |
| $2,4$ | Odd $h$ | 5 | Section 1 |
| $2,4$ | $h\equiv2\pmod8$ | 8 | Section 6 |

In every row the numerators take at most three distinct values. We also use the two transformations in Section 1 later on. Both compute nonnegative roots directly and recheck the residues at each step, so we never simply take the absolute value of a negative root with a prescribed residue.

## 1. Residue 2 or 4 with odd deficit

**Theorem.** For every positive odd $h$, each of $j=2,4$ admits positive integer numerators of the form
```math
(3+z,3+z,3+z,3+x,3+y),\qquad z,x,y\ge0 .
```
Thus at most five exceptional entries taking at most three distinct values suffice. Numerators equal to 6 can be removed.

**A common goal for both residues.** Put $N=12h+1$. Take $R=1$ for $j=2$ and $R=-1$ for $j=4$. We seek
```math
x^2+y^2+3z^2=N,\qquad x,y,z\ge0.
```
It suffices that $(z,x,y)$ modulo 6 be any row of the following table multiplied by $R$.

| $z$ | $x$ | $y$ |
|---:|---:|---:|
| 0 | 5 | 0 |
| 0 | 2 | 3 |
| 4 | 5 | 0 |
| 4 | 2 | 3 |
| 1 | 5 | 3 |

Indeed, let $t=(z,z,z,x,y)$ and $r_i=(3+t_i)\bmod6$. Then
```math
12h=\sum_i t_i^2-45+j(6-j)+2\sum_{i \lt k}(r_ir_k\bmod6).
```
All five rows give $\sum r_i\equiv2\pmod6$ and the final sum equals 18 in each. Simultaneous negation also negates all $r_i$, preserving the product residues and changing the numerator sum to residue 4. Negation here serves only to describe the target residues.

**Starting point.** By [Dickson's theorem as quoted by Meng and Sun on p. 243, equation (4.2)](https://www.impan.pl/shop/publication/transaction/download/product/92360#page=15), the nonnegative integers missed by $x^2+y^2+3z^2$ are precisely $9^k(9l+6)$. Since $N\equiv1\pmod3$, a representation exists. Take any such representation and first take absolute values. For $u=x$ or $y$ we can use the two transformations
```math
P(u,z)=\left(\frac{u+3z}2,\frac{|u-z|}2\right),\qquad
Q(u,z)=\left(\frac{|u-3z|}2,\frac{u+z}2\right).
```
Both preserve $u^2+3z^2$ and are available when $u,z$ have the same parity. Since $N\equiv5\pmod8$, if the three entries are not all odd then $z$ and exactly one entry $u$ among $x,y$ are even, with $u^2+3z^2\equiv4\pmod8$. Thus $u/2,z/2$ have opposite parity and $P$ gives an all-odd representation. By $N\equiv1\pmod3$ we can interchange $x,y$ to ensure $3\nmid x,3\mid y$.

From here on consider only representations by positive odd integers with $3\nmid x,3\mid y$. For any pair of odd integers $(u,z)$ exactly one of $P,Q$ gives two odd outputs and the other gives two even outputs.

**Suppose none of the five rows can be realized.** Congruences below are modulo 3 unless indicated otherwise.

1. Every all-odd representation must have $x\equiv R$. If $x\equiv-R$ and $z\equiv R$, the last row already holds. If $z\equiv-R$, use $Q(y,z)$ to obtain a new $z\equiv R$, with either parity pattern covered by the table. If $z\equiv0$, choose the all-even transformation on $(y,z)$. The new $z\equiv0$ still holds, giving the first row.
2. Consider $P(x,z)$. The new $x$ is congruent to $-R$, so the outputs must both be even and the new $z=|x-z|/2\equiv-R$ must hold, or the table would apply. Hence $x\equiv z\pmod4$ and $|x-z|\equiv R\pmod3$. The other transformation $Q(x,z)$ gives two odd outputs and the new $x$ must still be congruent to $R$, so $x<3z$. Thus every representation has one of the following two types.
   $`\displaystyle A:\ z\equiv0,\quad z \lt x<3z,\qquad B:\ z\equiv-R,\quad x \lt z .`$
   The transformation $Q(x,z)$ interchanges $A$ and $B$.
3. For type $B$ the all-odd transformation of $(y,z)$ must again give type $B$ because $3\mid y$ and $3\nmid z$. Using $Q$ would change the residue of $z$ to $R$. Thus we must use $P$ and have $y>z$ to obtain $|y-z|/2\equiv-R$. The new $z$ must exceed $x$, giving $y>z+2x$. For type $A$ first apply $Q(x,z)$ to pass to type $B$. Substitution into the inequality just proved gives
   $`\displaystyle y>\frac{x+z}{2}+3z-x=\frac{7z-x}{2}>2z .`$
   If $Q$ on $(y,z)$ in type $A$ gave two odd outputs, the result would still have type $A$, but $|y-3z|/2<(y+z)/2$ would contradict the bound $y>2z$ just established. Hence type $A$ also requires $P$ and gives $y>z$.

**Descent.** On every all-odd representation we can now apply the following two transformations without absolute values, obtaining all-odd representations in the same set.
```math
(x,z)\longmapsto((3z-x)/2,(x+z)/2),\qquad
(y,z)\longmapsto((y+3z)/2,(y-z)/2).
```
Put $u=x-z,\ v=y-3z$. Both are even and $u\ne0$. The two transformations act respectively by
```math
(u,v)\longmapsto(-u,v-3u/2),\qquad
(u,v)\longmapsto(u-v/2,-v).
```
Among representations with all entries odd, choose one minimizing the largest common exponent $k$ for which $2^k\mid u,v$. If $u/2^k$ is odd, use the first transformation. Otherwise $v/2^k$ is odd, so use the second. Either choice reduces the exponent to $k-1$, a contradiction proving the theorem.

## 2. Residue 0 or 3 with deficit incongruent to 1 modulo 3

**Theorem.** For $j=0,3$ and $h\ge0$ with deficit congruent to 0 or 2 modulo 3, a construction exists with at most five positive numerators taking at most three distinct values.

First treat three cases given directly by Legendre's three-square theorem. Express $N$ in the table as $a^2+b^2+c^2$, take nonnegative roots and use the three numerators $3+3a,3+3b,3+3c$.

| $j$ | $h$ | $N$ | Odd roots | Numerator residues up to order |
|---:|---:|---:|---:|---|
| 0 | $3k$, $k$ even | $4k+3$ | 3 | $0,0,0$ |
| 0 | $3k-1$ | $4k+1$ | 1 | $0,3,3$ |
| 3 | $3k$ | $4k+2$ | 2 | $0,0,3$ |

The first row has $N\equiv3\pmod8$ and the last two have $N\equiv1,2\pmod4$, so representations exist in each case. The number of odd roots is determined modulo 4. Substitute the residues and $\sum_i (b_i-3)^2=9N$ into
```math
12h=\sum_i (b_i-3)^2-9m+j(6-j)+2\sum_{i \lt l}(b_ib_l\bmod6)
```
to verify the claim, where $m$ is the number of numerators.

**Residue 0, $h=3k$ with $k$ odd.** Since $2k\equiv2\pmod4$, it is a sum of two odd squares and an even square. Take absolute values of half the sum and half the difference of the odd roots and half the even root to obtain $k=a^2+b^2+2c^2$. Use the four numerators
```math
3+6a,\quad 3+6b,\quad 3+6c,\quad 3+6c.
```
All have residue 3, the sum of centered squares is $36k$ and the product residues sum to 18, giving $h=3k$.

**Residue 3, $h=3k+2$.** Use Dickson's theorem from Section 1 to represent $9k+3=X^2+Y^2+3Z^2$. Reduction modulo 3 gives $3\mid X,Y$, hence
```math
3k+1=3u^2+3v^2+z^2,\qquad u=|X|/3,\quad v=|Y|/3,\quad z=|Z|.
```
with $3\nmid z$. Use three copies of $3+2z$ and one each of $3+6u,3+6v$. The first three numerators all have residue 1 or all have residue 5, and the last two both have residue 3. Thus $j=3$, the product residues sum to $3+18+3=24$ and the sum of centered squares is $12(3k+1)$, giving $h=3k+2$.

## 3. Arithmetic progressions for residues 1 and 5

**Theorem.** When $3h-5=4^a(24k+13)$ with $a,k\ge0$, both $j=1,5$ require only five numerators taking at most three distinct values. The case $a=0$ covers $h\equiv6\pmod8$.

Take $N=24k+13$ in Section 1. For both $R=\pm1$ we obtain a representation with $x\equiv-R,\ y\equiv0,\ z\equiv0$ or $R\pmod3$ for the last residue. Multiply $(z,x,y)$ by $2^{a+1}$ to get $(Z,X,Y)$. Choose $R$ so that $-2^{a+1}R\equiv1\pmod3$. Then $(Z,X,Y)\bmod6$ equals $(0,4,0)$ or $(2,4,0)$. The opposite choice of $R$ gives the two opposite residue patterns.

Use three copies of $3+Z$ and one each of $3+X,3+Y$. The first two patterns give $j=1$ and their opposites give $j=5$. The product residues sum to 30 for all four patterns, so
```math
3Z^2+X^2+Y^2=4(3h-5)=12h-20
```
as required.

## 4. Residue 3 with deficit congruent to 4 modulo 8

**Theorem.** For $h\equiv4\pmod8$ and $h\ge0$, residue $j=3$ requires only five numerators taking at most three distinct values.

Take $n=3h-7\equiv5\pmod8$ with $n\equiv2\pmod3$. Dickson's theorem and the parity adjustment in Section 1 give a representation in positive odd integers $x^2+y^2+3z^2=n$. Here neither of $x,y$ is divisible by 3.

Double the roots and adjust them using $P,Q$ from Section 1. The goal is to obtain nonnegative roots $(Z,X,Y)$ satisfying
```math
3Z^2+X^2+Y^2=4n=12h-28,\quad X\equiv-Y\not\equiv0\pmod3,
```
and one of the two conditions below.

- $Z$ is a multiple of 6 and $X,Y$ are both even.
- $Z$ is odd and prime to 3, and $X,Y$ have opposite parity.

The corresponding residues of $(Z,X,Y)$ modulo 6, up to interchange of the last two entries, are $(0,2,4)$, $(1,1,2)$, $(1,4,5)$, $(5,1,2)$ or $(5,4,5)$. Use three copies of $3+Z$ and one each of $3+X,3+Y$. All five patterns give $j=3$ and the product residues sum to 32 in every case, so the deficit is exactly $h$.

**It suffices to have one all-odd representation with $x,y$ opposite modulo 3.** If $3\mid z$, simply double the roots. Otherwise order $x,y$ as $u,v$ so that $u\equiv z\equiv-v\pmod3$. If $v<3z$, apply $Q$ to $(2v,2z)$ to get $(3z-v,v+z)$. The new root $3z-v$ and $2u$ are opposite modulo 3, and $v+z$ is a multiple of 6, satisfying the first condition.

If $v>3z$, first apply whichever of $P$ and $Q$ gives two even outputs on $(v,z)$ and write the result as $(V,T)$. Either choice gives $V\equiv-v\equiv u\pmod3$, with $T$ congruent to $v$ or 0 modulo 3. Next apply $P$ to $(2u,2T)$ to obtain $(u+3T,|u-T|)$. Both roots are odd. The latter is prime to 3 and the former is opposite to $2V$ modulo 3, satisfying the second condition. We cannot have $v=3z$ since $3\nmid v$.

**Remaining case.** Suppose every representation by positive odd integers has $x\equiv y\pmod3$. The all-odd transformation of $(x,z)$ cannot change the residue of $x$ modulo 3. Thus $P$ is impossible, leaving only $Q$ with $x<3z$. The same argument applies to $y$. The transformations are
```math
(x,z)\longmapsto((3z-x)/2,(x+z)/2),\qquad
(y,z)\longmapsto((3z-y)/2,(y+z)/2).
```
Let $a=x-z,b=y-z$. They send $(a,b)$ to $(-a,b-a/2)$ and $(a-b/2,-b)$, respectively. If $(a,b)\ne(0,0)$ is possible, choose a representation minimizing the common exponent of 2 as in Section 1 and decrease it strictly, a contradiction. Thus $x=y=z$. Applying $P$ to $(2x,2z)$ gives $(4x,0)$, with $4x$ and $2y$ opposite modulo 3, again satisfying the first condition.

## 5. Residue 1 or 5 with deficit congruent to 4 modulo 8

**Theorem.** For $h\equiv4\pmod8$ and $h\ge0$, each of $j=1,5$ requires at most five numerators taking at most three distinct values. The descent here may end on a line. Switching to three numerators completes that case.

Put $n=3h+1\equiv5\pmod8$. Take $R=1$ for $j=1$ and $R=-1$ for $j=5$. Congruences without a modulus are modulo 3. For
```math
x^2+y^2+3z^2=n,\qquad x\not\equiv0,\quad y\equiv0
```
first choose a representation in positive odd integers, which exists as in Section 1. We again use the transformations $P,Q$ of Section 1.

Our goal is to find nonnegative roots
```math
X^2+Y^2+3Z^2=4n=12h+4,\qquad X\equiv R,\quad Y\equiv0,\quad Z\equiv(-1)^Z R.
```
The parity restrictions modulo 4 force $(Z,X,Y)\bmod6$ to equal one of $(4,4,0),(5,1,0),(5,4,3)$ multiplied by $R$. Use three copies of $3+Z$ and one each of $3+X,3+Y$. These residues give the prescribed $j$ and the product residues sum to 18 in every case, yielding exactly the deficit $h$.

### Conditions giving immediate success

Suppose the stated goal is unattainable. First transform the roots at level $n$, doubling them later as needed. Below $x,y,z$ are nonnegative roots representing $n$, still with $3\mid y,3\nmid x$.

1. If $x\equiv-R,z\equiv-R$, doubling immediately works. If $x\equiv-R,z\equiv R$ with $y,z$ of the same parity, first applying $Q(y,z)$ reduces to the preceding case. If $y,z$ have opposite parity and $y>z$, applying $P$ to $(2y,2z)$ gives odd $Z=y-z$ with $Z\equiv-R$, again succeeding. Hence
   $`\displaystyle x\equiv-R,\ z\equiv R\ \Longrightarrow\ y,z\ \text{have opposite parity and}\ y \lt z. \tag{5.1}`$
2. If $x,z$ have opposite parity and $x\equiv-R,z\equiv0$, then for $x<3z$ applying $Q$ to $(2x,2z)$ succeeds. Thus $x>3z$.
3. If $x,z$ have opposite parity and $x\equiv R,z\equiv-R$, then for $x>z$ applying $P$ to $(2x,2z)$ succeeds. Thus $x<z$.

### Reducing all-odd representations to a single type

By the first condition an all-odd representation can have only the following four residue patterns.

| Type | $x$ | $z$ |
|:---:|:---:|:---:|
| A | $-R$ | $0$ |
| B | $R$ | $0$ |
| C | $R$ | $-R$ |
| D | $R$ | $R$ |

**Eliminating B.** Apply $P(x,z)$ in B or C. The new $x$ is congruent to $-R$ and the new $z=|x-z|/2$ is prime to 3. By (5.1) the new $z$ must be congruent to $R$, both outputs must be even and $y<|x-z|/2$. This also gives $x\equiv z\pmod4$. According to the original residue of $z$ we obtain
```math
B:\ z>x+2y,\qquad C:\ x>z+2y. \tag{5.2}
```
In B apply the all-odd transformation to $(y,z)$. The result is still of type B. But $y<z$, so both transformations make the new $y$ greater than the new $z$, a contradiction.

**Excluding $x<z$ in A and then eliminating C.** In A suppose $x<3z$. Applying $Q(x,z)$ makes the new $x$ congruent to $-R$ and the new $z$ congruent to $R$. By (5.1) both outputs are even and $y<(x+z)/2$. If also $x<z$, then $y<z$. Applying $Q$ to $(y,z)$ gives
```math
y'=(3z-y)/2>z,\qquad z'=(y+z)/2,\qquad z/2 \lt z' \lt z.
```
Two even outputs violate the second condition since $x<3z'$. Two odd outputs still give A, so $x<3z'$ would imply $y'<(x+z')/2<z$, again a contradiction. Thus A requires $x>z$. In C the outputs of $Q(x,z)$ are both odd. For $x<3z$ we obtain B, and for $x>3z$ we obtain A with $x'<z'$. This also eliminates C.

**Two restrictions on D.** Apply the all-odd transformation to $(y,z)$. Since $x$ is unchanged we still obtain D, so only $P$ is possible, with $y>z$. The other transformation $Q$ makes $y,z$ even and gives $z'=(y+z)/2\equiv-R$. The third condition yields $x<z'$ and hence $y>2x-z$. If $x>3z$, the output of $Q(x,z)$ must satisfy $y<(x+z)/2$ by (5.1), a contradiction. Thus
```math
D:\quad x<3z,\qquad y>\max(z,2x-z). \tag{5.3}
```

**Eliminating A completely.** If $z<x<3z$, we showed above that $Q(x,z)$ gives two even outputs. Thus $P(x,z)$ gives two odd outputs, producing D with $(x+3z)/2>3(x-z)/2$, contrary to (5.3). Hence A requires $x>3z$.

In A apply $Q$ to $(y,z)$. Whether the outputs are both odd or both even, the restriction just proved or the second condition, respectively, gives $x>3(y+z)/2$. Returning to the original A, apply the all-odd transformation to $(x,z)$ to obtain D. If the choice is $P$, (5.3) gives $y>(x+7z)/2$. If it is $Q$, we get $y>(x+z)/2$. Thus
```math
x>3(y+z)/2,\qquad y>(x+z)/2,\qquad x>9z.
```
But applying the all-odd transformation to $(y,z)$ in the original A gives A again, with new $z'\ge(y-z)/2>(x-z)/4>x/9$, a contradiction.

### One line remains

Every all-odd representation now has type D. On $(x,z)$ the all-odd transformation must be $Q$, since $P$ would make the new $x$ congruent to $-R$. On $(y,z)$ only $P$ is possible. By (5.3) these are exactly the two linear transformations at the end of Section 1. Apply the descent there to the common exponent of 2 in $x-z,y-3z$. This gives a contradiction unless both vanish.

Therefore $x=z=t,\ y=3t,\ t\equiv R\pmod3$ and $n=13t^2$. Switch to the three numerators
```math
3+6t,\qquad 3+4t,\qquad 3 .
```
Their sum is $9+10t\equiv j\pmod6$, their sum of centered squares is $\sum_i(b_i-3)^2=52t^2=12h+4$ and their product residues sum to 9. Direct substitution gives the desired result.

## 6. Residue 2 or 4 with deficit congruent to 2 modulo 8

**Theorem.** If $h\equiv2\pmod8$, both $j=2,4$ can be realized with at most eight numerators taking at most three distinct values. The multiplicities used here are $4,3,1$.

Take $n=3h+7\equiv5\pmod8$. Use $R=1$ for $j=2$ and $R=-1$ for $j=4$. Again consider a representation in positive odd integers
```math
x^2+y^2+3z^2=n,\qquad 3\nmid x,\qquad 3\mid y.
```
Unspecified congruences are again modulo 3. We seek nonnegative roots
```math
X^2+Y^2+3Z^2=4n=12h+28,\qquad Y\ \text{is even},
```
such that $(Y/2,Z,X)\bmod6$ equals one of $(0,3,5),(3,0,2),(3,1,5),(3,4,2)$ multiplied by $R$. Use four copies of $3+Y/2$, three of $3+Z$ and one of $3+X$. The four patterns all give the specified $j$ for the total numerator and the product residues sum to 18 in every case, as required.

Suppose this goal is unattainable. If any nonnegative representation of $n$ has $y$ an odd multiple of 3, $x\equiv R$ and $z\equiv0$ or $-R$, doubling immediately succeeds. A second useful goal has $Y/2$ divisible by 6, $Z$ an odd multiple of 3 and $X$ odd and congruent to $-R$.

### Only two types of all-odd representation remain

First exclude all-odd representations with $x\equiv-R,z\not\equiv0$.

- If $z\equiv-R$, applying $P(x,z)$ gives new $x\equiv R$ and $z\equiv0$. Simply double the result.
- If $z\equiv R$, the outputs of $Q(y,z)$ cannot both be odd, since the new $z$ would be congruent to $-R$, reducing to the preceding case. Thus both outputs $(y',z')$ are even and $z'\equiv-R$. Apply $P$ to $(2x,2z')$ to obtain $X=x+3z'\equiv-R$ and $Z=|x-z'|\equiv0$, both odd. Since $Y/2=y'$ is a multiple of 6, this again succeeds.

Thus only two types remain.
```math
A:\ x\equiv-R,\ z\equiv0,\qquad D:\ x\equiv R,\ z\equiv R.
```

**Type D.** Apply the all-odd transformation to $(y,z)$. The new $z$ must still be congruent to $R$. Thus only $P$ is possible, with $y>z$. Applying $Q$ gives two even outputs with $z'=(y+z)/2\equiv-R$. If $x<3z'$, applying $Q$ to $(2x,2z')$ gives $X=3z'-x\equiv-R$ and $Z=x+z'\equiv0$, both odd, with $Y/2$ divisible by 6, a contradiction. Therefore
```math
D:\quad y>z,\qquad x>3(y+z)/2>3z. \tag{6.1}
```
Now if $Q(x,z)$ gave two odd outputs, the new $x\equiv-R,z\equiv R$ would hold, which we have excluded. Thus $P(x,z)$ gives two odd outputs, producing A.

**Type A.** If $x<z$, applying $P(x,z)$ gives new $x\equiv R,z\equiv-R$ and doubling succeeds. Thus $x>z$. If $x>3z$, either all-odd choice among $P,Q$ gives D and violates $x>3z$ in (6.1). Hence $z<x<3z$. If $Q(x,z)$ now gave two odd outputs, the result $x\equiv-R,z\equiv R$ has already been excluded. Thus $P(x,z)$ gives two odd outputs, producing D.

Substituting the result of $P(x,z)$ into (6.1) gives
```math
A:\quad z \lt x<3z,\qquad \frac{x-z}2 \lt y<\frac{9z-x}6<\frac{4z}3.
```
Apply the all-odd transformation to $(y,z)$. This again gives A. Choosing $P$ makes the new $z$ less than $z/2$ while the new $y$ exceeds $3z/2$, a contradiction. Thus only $Q$ is possible.

### Two reflections restrict counterexamples to $61t^2$

Now $P(x,z)$ interchanges A and D, and $x>z$ holds in both types. Restricting the transformations to A gives the following choices.

- Apply $Q(y,z)$ directly.
- Apply $P(x,z)$ to pass to D, then $P(y,z)$ and finally $P(x,z)$ to return to A.

Put $a=y-z,\ b=y-3(x-z)/2$. Both are integers. Removing absolute values using the proved inequalities gives the two transformations
```math
(a,b)\longmapsto(-a,b-3a/4),\qquad
(a,b)\longmapsto(a-b/4,-b).
```
If $(a,b)\ne(0,0)$ is possible, choose a representation with the least common exponent of 2 as in Section 1. Applying the corresponding transformation should decrease the exponent by 2. If the exponent were below 2, the result would even fail to be integral. Both alternatives are contradictions. Hence A requires
```math
x=5t,\quad y=z=3t,\qquad n=61t^2.
```
The invertible transformation $P$ also gives D from an A of this form. Here $t$ is a positive integer coprime to 6.

For $t=1$ we have $h=18$. Use $(4,4,18)$ for residue 2 and $(5,5,18)$ for residue 4. For $t>1$ take a prime $p\mid t$. The lemma below represents $61p^2$ with roots not all divisible by $p$. The parity adjustment in Section 1 uses only invertible transformations with denominator 2, so the resulting odd roots are still not all divisible by $p$. Multiplying by $t/p$ gives an all-odd representation of $n$ whose roots are not all divisible by $t$. This can neither be the preceding A nor transform into it by $P$, a contradiction.

### An elementary lattice lemma

**Lemma.** For every prime $p\ge5$ the integer $61p^2$ has a representation by $x^2+y^2+3z^2$ with roots not all divisible by $p$.

Give $L=\mathbb Z^3$ the inner product matrix $\operatorname{diag}(1,1,3)$ and write $q(v)=(v,v)$. Take $w=(5,3,3)$, so $q(w)=61$. Modulo $p$ we can choose a nonzero vector $v$ satisfying $q(v)=0$ and $(v,w)\ne0$. Indeed, the two sets of square residues each have size $(p+1)/2$, so $a^2+b^2=-3$ has a solution modulo $p$. Changing signs of the coordinates of $(a,b,1)$ and interchanging the first two gives vectors spanning the whole space. They cannot all be perpendicular to $w$. Lift $v$ to an integer vector. By adding a suitable multiple of $p$ to some coordinate nonzero modulo $p$, arrange that $p^2\mid q(v)$.

Set
```math
K=\{u\in L:(u,v)\equiv0\pmod p\},\qquad
L'=K+\mathbb Z(v/p).
```
The index of $K$ in both $L$ and $L'$ is $p$. The inner product on $L'$ is still integral and its Gram determinant is still 3. Since only $p$ occurs in the denominators and the change-of-basis matrix between the lattices has determinant $\pm1$, their Gram matrices remain equivalent modulo 3.

We prove directly that $L'$ and $L$ are isometric. In any planar lattice of Gram determinant $D$, the squared norm of a shortest nonzero vector is at most $2\sqrt{D/3}$. Complete a shortest vector to a basis and reduce the projection of the other basis vector onto it to at most half its length. The area formula gives the bound. Let $m$ be the shortest squared norm in $L'$. The projection lattice perpendicular to a shortest vector has Gram determinant $3/m$. Lift a shortest vector of the projection lattice and reduce the component along the original shortest vector to at most half its length. This gives
```math
m\le 2/\sqrt m+m/4.
```
Thus the positive integer $m$ must be 1. Split off a unit vector orthogonally. The remaining planar integral lattice has determinant 3 and shortest squared norm at most 2. If it is 1, splitting again gives $\operatorname{diag}(1,1,3)$. If it is 2, planar reduction as above forces the Gram matrix to be
```math
\begin{pmatrix}2&\pm1\\\pm1&2\end{pmatrix}.
```
Adding the previous unit vector to the first basis vector of this planar lattice now gives a vector of norm zero modulo 3 that is not perpendicular to the unit vector. But in the original lattice every vector of norm zero modulo 3 is perpendicular modulo 3 to the entire lattice, a contradiction.

Finally $pw\in K\subset L'$ but $w\notin L'$ since $L\cap L'=K$ and $(w,v)\not\equiv0\pmod p$. Thus $pw\notin pL'$. Mapping it isometrically to $L$ gives the required representation.

[Tradeoffs among the three measures](../../04-structure/simultaneous-constraints.md) · [Minimizing exceptions with at most four distinct positive values](../05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) · [Four-entry constructions for all denominators](deviations-from-equal-splitting.md)
