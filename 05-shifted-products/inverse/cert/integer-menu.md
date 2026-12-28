# Two integer evaluations per main value

The 38 integer profiles of the [uniform catalogue](../stability/uniform-catalogue.md)
reduce to one score and a named witness for each $`d\in\{2,3,5,6,7\}`$ and each
$`M\in\{\lfloor X\rfloor,\lfloor X\rfloor+1\}`$. This leaves **39 scores**
including the stable term and the 28 fixed tails. The reduction preserves the
profile maximum even for finite budgets when $`0<c<2/3`$. Global optimality
still has the hypotheses of the catalogue theorem.

## Evaluation

Set $Q=\sqrt{a_d}$, $X=dS/Q$ and
```math
Y=\max\!\left(0,\frac{(M-X)(d-c)}{c(d-1)}\right),\qquad
N=\min\{j\in\mathbb Z:j\ge Y,\ j\equiv M\pmod d\}.
```
Skip the row if $`N>M`$. Put
```math
R=(M-N)/d,\qquad L=\left\lfloor\frac{(d-1)(N-Y)}d\right\rfloor
\in\{0,\ldots,d-2\}.
```
For $X\ge M$ this gives $N=M\bmod d$ and $L=\max(0,N-1)$.

The score is $d\binom R2+RN+B$. A word $I$ lists digits $i$ with
$p=\sum i$. Given $I$ and $m$, use **$R-m$ copies of $Q$,
$N+md-p$ copies of $1/Q$, and one $a_i/Q$ per digit**.
The empty word at $m=0$ gives $B=0$.

* For $d=2,3$ use the empty word.
* For $d=5$ use `23` for $B=1$ if $N=0,R\ge1$ (take $m=1$)
  or if $N\ge5,L=3$ (take $m=0$). Otherwise take $B=0$.
* For $d=6,7$ and $R\ge2$, the bonus is the number of thresholds
  in this table that do not exceed $L$, counting repetitions.
  This table also suffices when $M\ge18$, since then $N\le10$
  implies $R\ge2$ and larger $N$ never needs $`m>0`$.

| $N$ | Thresholds for $d=6,7$ |
|---|---|
| $0$ | $0,0$ |
| $1,\ldots,d-1$ | $\min(N-3,d-5)$ |
| $d,d+1$ | $d-4,d-3$ |
| $d+2$ | $d-3,d-3,d-2$ |
| $d+3,\ldots,10$ | $d-3,d-2,d-2$ |
| $\ge11$ | $d-3,d-2$ |

### Witnesses and the rule for all $R$

For $d=6,7$ read the appropriate cell from left to right.
A word followed by $(B,T)$ earns $B$ if $L\ge T$ and
$m=\lceil(p-N)/d\rceil\le R$. Use the first eligible word.
Here $m$ is 1 or 2, and $N+md-p=0$ except for the second word at $N=0$.

| $N$ | $d=6$ | $d=7$ |
|---:|---|---|
|0|`2334` (2,0), `23` (1,0)|`2444` (2,0), `24` (1,0)|
|1|`223` (1,0)|`224` (1,0)|
|2|`233` (1,0)|`333` (1,0)|
|3|`23334` (1,0), `234` (1,1)|`33335` (1,0), `244` (1,1)|
|4|`2233` (1,1)|`24444` (1,1), `335` (1,2)|
|5|`223334` (1,1), `2234` (1,2)|`2244` (1,2)|
|6|`2334` (2,3), `22233` (1,2)|`224444` (1,2)|
|7|`22333` (2,3), `2223334` (1,2)|`2444` (2,4), `22244` (1,3)|
|8|`22334` (3,4), `2233334` (2,3)|`33333` (2,4), `2224444` (1,3)|
|9|`222333` (3,4)|`22444` (3,5), `3333335` (2,4)|
|10|`22233334` (3,4)|`2244444` (3,5)|

If no word qualifies, including $N\ge11$, take $m=0$ and
```math
B=\mathbf1_{\{N\ge d-1,\ L\ge d-3\}}+
  \mathbf1_{\{N\ge d+1,\ L=d-2\}}.
```
For $B=1$ take `23` or `24` respectively. For $B=2$ take `223` or `224`.
In particular for $X\ge M$ and $R\ge2$, the bonus is
$`1+\mathbf1_{\{d\mid M\}}`$ in both rows.

## Proof

For $`h=p-|I|`$, $`z=\sum_{i<j}\lfloor b_i b_j/d\rfloor`$ over digits,
write $p+\ell=N+md$ where $\ell$ counts unit labels.
The budget is equivalent to $p+\ell-dh/(d-1)\ge Y$, since the
left side is nonnegative. Thus $m\ge0$, and the exact conditions and gain are
```math
m\le R,\qquad p\le N+md,\qquad h\le L+(d-1)m,\qquad
B=z-mN-d\binom m2.
```
The last identity follows by expanding the main-block scores.
For each pair of labels in a word, including unit labels, write
$r=d-(ij\bmod d)$. The shifted score remains $\lfloor ij/d\rfloor$
when $`c<dr/((d-i)(d-j)+r)`$. The smallest such thresholds in the five
lists are $1,1,1,2/3,3/4$ respectively, by substitution.

The cases $d\le5$ follow directly. For $d=6,7$ the $m=0$ options
give the fallback rule. Every word satisfies
$z\le\min(30,3d+3(p-3d)_+)$, so $m\ge3$ cannot yield positive gain.
For $m=1,2$ start at $N_0=\max(0,p-md)$, $T=\max(0,h-(d-1)m)$.
Keep $T\le d-2$ and $`B_0=z-mN_0-d\binom m2>0`$.
These are exactly the cells above except for three redundant $m=2$
options at $N_0=0,1,2$ in each row, all with $B_0=1,T=0$.

At $`N>N_0`$ the gain falls by $m(N-N_0)$. For $m=1$, a starting bonus
of 2 requires $N_0\ge d,T\ge d-3$, and a starting bonus of 3 requires
$N_0\ge d+2,T=d-2$. For $m=2$, only a starting bonus of 3 can remain
positive, and then $N_0=10,T=d-2$. The fallback covers every such
later gain. In each displayed cell the first eligible option also
matches or beats the fallback, as direct comparison shows.

## Reproduction

Run this block in [the catalogue directory](../stability) with Python 3.
It prints the two witness columns as triples of word, bonus and required slack.

~~~python
from itertools import combinations
from residue_profiles import TABLE

for d, words in TABLE.items():
    rows = [[] for _ in range(11)]
    for word in words:
        I = list(map(int, word))
        for i,j in combinations([1,1]+I, 2):
            r = d-i*j%d
            assert 2*((d-i)*(d-j)+r) <= 3*d*r
        if d < 6 or not I:
            continue
        p = sum(I)
        h = p-len(I)
        z = sum(i*j//d for i,j in combinations(I,2))
        assert z <= min(30, 3*d+3*max(0,p-3*d))
        if h <= d-2:
            assert word in ("2"+str(d-3), "22"+str(d-3))
        for m in (1,2):
            N = max(0,p-m*d)
            T = max(0,h-m*(d-1))
            B = z-m*N-d*m*(m-1)//2
            if T > d-2 or B <= 0:
                continue
            if m == 2 and N <= 2 and B == 1:
                assert T == 0
                continue
            assert m == (p-N+d-1)//d
            rows[N].append((-B,T,word))
    if d >= 6:
        for N,row in enumerate(rows):
            print(d,N,[(s,-b,t) for b,t,s in sorted(row)])
~~~
