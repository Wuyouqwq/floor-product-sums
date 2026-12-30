# Arithmetic of the multiplicities and scores

Choose a uniform target through $X$ and let $X$ grow. On a typical
nonpure piece of the [minimum-sum curve](score-law.md), write $R_d,u_d$
for the counts of $\sqrt{d-c}$ and $(1-c)/\sqrt{d-c}$. Its score is
```math
 B_d=d\binom{R_d}2+R_du_d .
```
The results below apply after fixing any one of the 32 typical
paths containing the indicated labels. They are unchanged by
specifying any strict ordering of the nonpure scores on that path.

## 1. How often do the two counts have a common factor?

For $d\gt1$ on the path, the gcds $G_d=\gcd(R_d,u_d)$ have
independent limiting distributions
```math
 \boxed{\displaystyle \Pr(G_d=g)=\frac6{\pi^2g^2},\qquad g\ge1 .}
```
In particular the two counts are coprime on a fraction $6/\pi^2$
of the targets for a prescribed piece. On the full path the
probability that **all five pairs** are coprime is $(6/\pi^2)^5$.
The result holds jointly with the continuous variables of the
score law. It concerns distinct labels at the same target.

For any fixed finite set of primes this follows from the
[residue law](score-law.md#2-independent-uniform-variables).
The condition $h\mid R_d,u_d$ has probability $1/h^2$.
Here is a tail estimate to justify using all primes.
Put $K=\sqrt X$. The counts satisfy $R_d\ll K$,
$u_d\ll\sqrt K$. We can ignore $u_d=0$, a density-zero set.
The number of positive pairs with both components divisible
by $h$ is $O(K^{3/2}/h^2)$. A given pair has fixed digit sum
and can represent at most $u_d$ targets, since the previous pair
with the same digit sum scores exactly $u_d$ less.
The count with gcd greater than $H$ is therefore
$O(X\sum_{h\gt H}h^{-2})=O(X/H)$.
A finite union covers all rows. Let $H$ tend to infinity and
use the Euler product for $1/\zeta(2)$. Equivalently apply
Möbius inversion directly to the absolutely summable divisibility
probabilities.

## 2. The score and its excess have different residues

The excess $B_d-M$ is uniform modulo every fixed $Q$ in the
limit. The actual score has a bias toward multiples of odd primes.
For example
```math
 \Pr(3\mid B_d)=5/9,\qquad
 \Pr(2\mid B_d)=
 \begin{cases}
  3/4 & d=2,6,\\
  1/2 & d=3,5,7 .
 \end{cases}
```
All the nonpure scores are independent modulo $Q$ in the limit,
and independent of $M\bmod Q$. In particular the individual
excesses are uniform, but sharing the subtracted residue of $M$
can make them dependent.

Indeed use the residue law with modulus $2Q$. For any odd prime
power, or any prime power if $d$ is even, $B_d$ has the law
of a product of two independent uniform residues. Just add
$d(R_d-1)/2$ to $u_d$ in that ring, dividing $d$ first if
the modulus is even. Thus for an odd prime $p$,
$\Pr(p\mid B_d)=2/p-1/p^2$.
At powers of 2 for odd $d$ the score is uniform. If $R_d$
is odd this follows by varying $u_d$. If $R_d=2r$, then
$B_d=r(d(2r-1)+2u_d)$, a bijection in $r$ for fixed $u_d$
since a difference factors as the input difference times
an odd integer. Use the Chinese remainder theorem for general $Q$.

An exact consequence for distinct nonpure labels is
```math
 \Pr(B_d\equiv B_e\bmod Q)
   =\frac1Q\sum_{n\mid Q'}\frac{\varphi(n)}{n^2},
```
where $\varphi$ is Euler's totient and $Q'=Q$ if both labels
are even, the odd part of $Q$ otherwise. To check it, average
a character of order $n$ on a product of two uniform residues.
Averaging over the second factor gives one if the first is a
multiple of $n$ and zero otherwise. Thus the mean is $1/n$.
On a uniform 2-part any nontrivial character
has mean zero. Sum the products of the two character means
over all frequencies and divide by $Q$.
