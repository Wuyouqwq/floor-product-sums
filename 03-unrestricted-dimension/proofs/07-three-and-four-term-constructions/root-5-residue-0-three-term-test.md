# Three-term criteria for residue 0 on the square-root-of-5 lattice and the limits of finite sieves

On the square-root-of-5 lattice three terms suffice for every nonnegative deficit in [residue classes 1 and 4](root-5-residues-1-and-4.md) and [residue classes 2 and 3](root-5-residues-2-and-3.md). A [four-term construction](root-5-residue-0-four-terms.md) is known for residue 0. Combined with the earlier three-term constructions, the sufficient conditions in Section 3 cover a set of deficits of lower density greater than $`99.45\%`$.

For a given $h\ge0$ we seek three positive integer numerators satisfying
```math
\sum b_i=5n,\qquad
5\binom n2-\sum_{i \lt k}\lfloor b_i b_k/5\rfloor=h .
```
Appending a numerator 5 preserves both the residue and the deficit, so this includes constructions with fewer than three terms. The [finite verification and the theorem for sufficiently large deficits](effective-three-term-threshold.md) confine any possible failures of the three-term construction to a finite interval.

**Obstruction for a finite list of primes.** For any preassigned finite set of primes, there is an infinite arithmetic progression of deficits on which each admissible three-square norm has at most one splitting prime in the set, necessarily 5. The conclusion remains true if we first remove square factors from the norm. Thus no method based on preselected primes that requires at least two splitting primes per graph can cover all deficits. This obstruction does not rule out the three-term construction itself.

## 1. Four constants that must be considered together

Write $t_i=2b_i-5$, allowing negative values. Set $r_i=b_i\bmod5$, so $r_i\equiv3t_i\bmod5$. Expanding the original formula gives
```math
\sum t_i^2=40h+c,\qquad c=75-8\sum_{i \lt k}(r_ir_k\bmod5).
```
Enumerating the residues $t_i\bmod5$ in nondecreasing order gives seven patterns with sum zero modulo 5.

| Root residues | 000 | 113 or 244 | 122 or 334 | 023 | 014 |
|:---:|---:|---:|---:|---:|---:|
| $c$ | 75 | 11 | 19 | 43 | 67 |

The pattern 000 requires $25\mid40h+75$, or equivalently $5\mid h$. Conversely, for $h=5m$ represent $8m+3$ as a sum of three positive odd squares and multiply the roots by 5. Henceforth assume $5\nmid h$, so only $`D=\{11,19,43,67\}`$ need be considered.

For $N=40h+c$ call an odd prime $p$ splitting if $-N$ is a nonzero square modulo $p$. Each representation then has two available isotropic lines modulo $p$, allowing repeated reflections of denominator $p$. If $p\mid N$ and the representation is nonzero modulo $p$, there is only one such line. To prevent splitting even after square factors are removed, it suffices that $v_p(N)$ be odd, or that it be even and $-N/p^{v_p(N)}$ be a nonsquare modulo $p$.

## 2. Deficits missed by any finite list of primes

First impose $h\equiv14\pmod{27}$ and $h\equiv1\pmod5$. Consider the constants in $D$ in the order given above.

- Modulo 3 the values of $-N$ are $2,0,0,0$ respectively. The 3-adic valuations of the last three norms are $1,2,1$ respectively. After division by 9 the middle one gives the residue of $67\equiv1\bmod3$, whose negative is still a nonsquare.
- Modulo 5 the values of $-N$ are $4,1,2,3$ respectively. Only the first two split. Modulo 8 all satisfy $-N\equiv5$, so none is a square in the 2-adic field.

Now suppose $p\ge7$ and let $\chi$ denote the Legendre symbol modulo $p$ with $\chi(0)=0$. Consider
```math
S_p=\sum_{x\bmod p}\prod_{c\in D}\bigl(1-\chi(x-c)\bigr).
```
We use the following estimate only for $p\ge173$, when the four roots are distinct. After expansion the linear character sums vanish and each quadratic sum is $-1$. To see the latter, for $x\ne b$ replace $\chi((x-a)(x-b))$ by $\chi((x-a)/(x-b))$. For a cubic $F$ without repeated roots the [Hasse bound](https://math.mit.edu/classes/18.783/2015/LectureNotes8.pdf#page=1) applied to $y^2=F(x)$ gives
```math
\left|\sum_x\chi(F(x))\right|\le2\sqrt p .
```
For the quartic term set $y=1/(x-67)$ to obtain
```math
\sum_y\chi((1+56y)(1+48y)(1+24y))-1 .
```
Hence $S_p\ge p-7-10\sqrt p$. For $p\ge173$ the lower bound exceeds 32, while the total contribution from $x$ at the four roots is at most $4\cdot8=32$. Thus some $x$ makes all four $x-c$ nonzero nonsquares. Take $-40h\equiv x\bmod p$.

Among the small primes only $7,13,17,29,41$ fail to admit four nonzero nonsquares in this way. For these five primes take $h$ modulo $p^2$ to be $9,9,3,28,26$ respectively. Whenever $p\mid N$ the prime divides exactly once, and all remaining $-N$ are still nonsquares. The following Python code checks all small primes.

~~~python
from math import isqrt
D=(11,19,43,67)
R={7:9,13:9,17:3,29:28,41:26}
for p in range(7,173):
    if any(p%i==0 for i in range(2,isqrt(p)+1)):continue
    if p in R:
        v=[40*R[p]+c for c in D]
        assert all(pow(-n,(p-1)//2,p) in (0,p-1) and n%(p*p) for n in v)
    else:
        assert any(all(pow(x-c,(p-1)//2,p)==p-1 for c in D) for x in range(p))
print("OK")
~~~

Combining all the conditions by the Chinese remainder theorem gives an entire arithmetic progression. The proof also shows that on this progression, before removing square factors, only the odd primes in the following table can supply additional lines. The table is restricted to the preassigned primes augmented by the five small primes above and by 3 and 5.

| $c$ | Splitting primes | Primes dividing the norm |
|---:|:---:|:---|
| 11 | 5 | 7, 29 |
| 19 | 5 | 3 |
| 43 | None | 3, 13 |
| 67 | None | 3, 7, 17, 41 |

One could therefore use repeated reflections at 5 alone with finitely many additional lines, or choose primes dynamically according to the deficit and derive uniform estimates. Both approaches require further proof.

## 3. Extending the three-term construction with a line modulo 3

**Positive result.** Suppose $h\equiv2\pmod3$ and $N=40h+19$. If
```math
p\in\{3,7,11,13,17,19,23\},\qquad
N=p^{2a}M,\quad a\ge0,\quad -M\ \text{is a nonzero square modulo }p,
\tag{1}
```
then three positive integer numerators realize $h$. We allow $a>0$. For example, the first arithmetic progression from $p=3$ is $h\equiv2\pmod{27}$.

**Proof.** Seek a three-square representation of $M$ such that multiplying the absolute values of the three coordinates by $f$ and sorting their residues modulo 5 gives 113 or 244, where $f=2p^a$. Multiply the absolute values by $p^a$. The resulting positive roots have residues 122 or 334 modulo 5. Since $M\equiv3\bmod8$, all positive roots are odd, and taking $b_i=(5+t_i)/2$ gives the equation of Section 1.

Here $f^2M\equiv1\bmod5$. For $p=3$ use the type-111 sieve graph from the [proof for the entire residue-0 column](../08-earlier-constructions-and-lemmas/root-5-residue-0-six-terms.md). The only conditions it needs on $M$ are $M\equiv3\bmod8$, $M\equiv2\bmod3$ and the normalization modulo 5 just given. For $p>3$ we have $3\mid M$. Use the two families of reflections of denominators 5 and $p$ from the [three-term construction for residues 2 and 3](root-5-residues-2-and-3.md) and record an extra isotropic line modulo 3. It is the only such line modulo 3. We may reflect a primitive representation once along it without requiring the resulting representation to be primitive.

The new graph has two modifications. When testing successful directions, check 113 directly and then check 113 after negating the whole real direction, thereby accepting 244 as well. For $p=19,23$, after lifting to $5^4$ use the same commuting-square lemma to test whether the two routes for 5 and $p$ can have the same endpoint label. The two graph primes have indices 0 and 1, and there is exactly one auxiliary line. All other clipping, transition, mixed-cycle and primitive-axis tests are unchanged.

| $p$ | Lifting order | Final graph labels | Distinct axis norms | Largest axis norm |
|---:|:---:|---:|---:|---:|
| 3 | Original type 111 | 1152 | 74 | 26729891 |
| 7 | `-00101` | 572 | 35 | 4182699 |
| 11 | `-00101` | 261 | 30 | 13371 |
| 13 | `-00101` | 637 | 49 | 10558011 |
| 17 | `-0010` | 700 | 58 | 8300571 |
| 19 | `-000g1` | 1160 | 84 | 61400811 |
| 23 | `-000g1` | 1324 | 85 | 747156579 |

As in the original program, 0 increases the precision at 5, 1 increases it at $p$, and g inserts a commuting-square check.

For the finitely many axis norms $M$ we need only check $a=0,1,2$ directly. Indeed, for $a\ge3$ take $e=1$ or $2$ of the same parity as $a$. Since $p^4\equiv1\bmod40$ and $p^4\equiv1\bmod3$ (when $p\ne3$), we still have $p^{2e}M$ congruent to 99 modulo 120. The same holds for $p=3$ since $e\ge1$ ensures divisibility by 3. If we find positive roots with residues 122 or 334 for $p^{2e}M$, multiplying by $p^{a-e}$ changes the three residues at most by simultaneous negation, so they still work.

In each row check only candidates satisfying (1) and $p^{2e}M\equiv99\bmod120$. All pass for $e=1,2$. For $e=0$ only $h=20,23,74$ remain in total. Take $(2,7,16),(1,7,17),(2,3,30)$ respectively.

**Density of coverage.** Include also the earlier three-term constructions for $h\equiv0,1\bmod3$ and the case $5\mid h$ from Section 1. These explicit conditions alone show that the set of deficits attainable with three terms has lower density at least
```math
1-\frac7{24}\,\frac45
\prod_{p\in\{7,11,13,17,19,23\}}\frac{p+2}{2(p+1)}
=1-\frac{8645}{1572864}>99.45\%.
```
Indeed, within $h\equiv2\bmod3$ the condition for $p=3$ contributes total density $\sum_{a\ge1}3^{-2a-1}=1/24$, leaving density $1/3-1/24=7/24$. For each $p>5$ the proportion satisfying (1) is
```math
\sum_{a\ge0}\frac{p-1}{2p^{2a+1}}=\frac{p}{2(p+1)} .
```
After truncating the exponents at each prime we can multiply the proportions by the Chinese remainder theorem. Geometric tails tending to zero bound the upper density lost to truncation. Whether all remaining deficits have three-term solutions is still open.

## 4. Reproducing the checks for the three-term sufficient conditions

Run the following Python 3.9 or later code in [lab/native/joint](../../../lab/native/joint) with assertions enabled and a C++17-capable g++. The program reads the two existing sieves, using the compiler flag -DD5_ZERO to enable both sign orientations and the corresponding commuting-square parameters in the second. It compiles in a temporary directory and rebuilds seven graphs in a single thread. The last output line is `OK [20, 23, 74]`.

~~~python
from math import isqrt
from pathlib import Path
from runpy import run_path
from subprocess import run
from tempfile import TemporaryDirectory
from os import name

A=run_path('d523three.py')
B=run_path('d5verify.py')

def good(n):
    for x,y,z in ((1,7,7),(3,3,9)):
        if x*x+y*y+z*z>n:continue
        Z={k*k for k in range(z,isqrt(n)+1,10)}
        for a in range(x,isqrt(n-y*y-z*z)+1,10):
            d=n-a*a
            if any(d-b*b in Z for b in range(y,isqrt(d-z*z)+1,10)):
                return True
    return False

bad=set()
def check(p,E,L):
    print(p,len(E),len(L),max(L),flush=True)
    for e in (0,1,2):
        for m in L:
            n=p**(2*e)*m
            if n%120!=99 or pow(-m,(p-1)//2,p)!=1:continue
            if e==2 and good(m):continue
            if not good(n):
                assert e==0
                bad.add((n-19)//40)

with TemporaryDirectory() as tmp:
    exe=Path(tmp)/('proof.exe' if name=='nt' else 'proof')
    opts=['g++','-std=c++17','-O3','-o',str(exe)]
    run(opts+['d5proof.cpp'],check=True)
    E=B['edges'](run([str(exe),'111'],stdout=-1,check=True).stdout.decode('ascii'))
    check(3,E,B['norms'](E,5))
    run(opts+['-DD5_ZERO','d523three.cpp'],check=True)
    g=Path(tmp)/'graph.txt'
    for p in (7,11,13,17,19,23):
        steps='-000g1' if p>17 else '-0010' if p==17 else '-00101'
        with g.open('wb') as out:run([str(exe),'113',str(p),'-3',steps],stdout=out,check=True)
        E=A['edges'](g)
        assert all(len(row)==4 and all(row) for row in E.values())
        check(p,E,A['mixed'](E,[5,p]))
assert bad=={20,23,74}
print('OK',sorted(bad))
~~~
