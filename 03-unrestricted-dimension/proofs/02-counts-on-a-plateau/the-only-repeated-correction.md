# The only repeated value of the counting correction on integer plateaus is 5

Suppose $g(M)=k$ is an integer with $k\ge12$ and set $h=\binom k2-M$ and $L=2h-k$. By the [partition formula for integer plateaus](injections-and-step-sizes.md), the exact optimizer count starts with all triangular partitions of $h$, adds the number $J(L)$ of half-integral solutions with nonintegral coordinates, and subtracts the number $B(L)$ of partitions whose corresponding coordinate sum exceeds $k$. Denote the net correction by $Q(L)$. Let $S(t)$ count partitions of $t$ into parts $j(j-2)$ with $j\ge3$. Set $S(0)=1$ and take zero at negative indices. Then
```math
 B(L)=\sum_{0\le t \lt L}S(t),\qquad Q(L)=J(L)-B(L).
```

**Theorem.** For integers $L\ge-1$, the inequality $Q(L+1)<Q(L)$ holds precisely at $L=0,3$. Every other step gives a strict increase. In particular,
```math
 \boxed{Q(0)=Q(2)=5\ \text{is the only equality at distinct indices.}}
```

Adjacent indices $L,L+1$ belong to different parity columns. Within one integer plateau, decreasing $M$ by 1 increases $L$ by 2. The [two-step comparison](two-step-differences.md) has an independent proof. Thus the two decreases at adjacent indices are consistent with $N(M-1)\ge N(M)$ on a single plateau.

The first seven terms are
```math
 Q(-1),Q(0),\ldots,Q(5)=2,5,3,5,11,8,12.
```
Already $Q(5)=12$ exceeds all six preceding terms. To exclude other repetitions, it suffices to prove strict increase at every step from $L=4$ onward. Index the adjacent differences by $N=L+2$.

| Coefficient index $N$ | How to prove $Q(L+1)-Q(L)>0$ |
|---|---|
| $6\le N\le6000$ | Section 1 computes generating function coefficients directly and compares rigorous upper and lower bounds |
| $`6000\le N\le2\,000\,000`$ | Sections 2 to 4 bound each level and show that the positive lower bound exceeds four times the negative upper bound in magnitude |
| $`N\ge2\,000\,000`$ | Covered by the [infinite tail estimate](eventual-strict-increase.md) |

Here we verify the first two rows. Both neighboring methods cover each transition point.

## 1. Direct computation of the first six thousand terms

Put $`M=2\,000\,000`$. Starting from the [count for the half-integral branch](injections-and-step-sizes.md), use three classes of weights
```math
 t_k=k(k-1),\qquad w_i=4i(i+1),\qquad p_{v,i}=2v-1+4i^2 .
```
Let $E_r$ generate unordered sums of exactly $r$ terms drawn with repetition from the $t_k$ for even $k\ge0$. Define $O_s$ similarly for odd $k\ge1$. Both classes include a zero weight. Also put
```math
 W_a=\prod_{i=1}^{a}(1-x^{w_i})^{-1},\qquad
 P_{v,b}=\prod_{i=0}^{b-1}(1-x^{p_{v,i}})^{-1}.
```
Omitting the cutoff or writing $\infty$ means that all factors are used. For $r+s=2v$ let
```math
 d_{v,r}=(v-1)^2+rs,\qquad
 \mathcal J(x)=x\sum_L J(L)x^L
   =W_\infty\sum_{v\ge1}P_{v,\infty}
       \sum_{r+s=2v}x^{d_{v,r}}E_r O_s.
```
Negative indices have coefficient zero. The difference to be estimated is
```math
 Q(L+1)-Q(L)=[x^N]\,(1-x)\mathcal J(x)-S(N-2). \tag{1}
```

The routine $\texttt{direct}$ in the [verification program](../../../lab/native/qbridge.cpp) computes directly through $N=6000$. Both slot tables $E_r,O_s$ have only even exponents and store them divided by 2. Initialize every slot count with the constant 1, representing the all-zero choice. To add a positive weight $t$, process slot counts in increasing order, adding to each table the previous table shifted by $t/2$. Split the convolutions by the parity of $d_{v,r}$, multiply by the corresponding $P_{v,\infty}$ and sum, then multiply by $W_\infty$. We need $v$ only up to $1+\lfloor\sqrt{6000}\rfloor$.

The program gives exact values for the first seven terms and verifies term by term on $6\le N\le6000$ that
```math
 [x^N]\mathcal J>[x^{N-1}]\mathcal J+S(N-2).
```
Beyond this point, direct pairwise convolution for all slot counts becomes time-consuming. Instead we bound the negative part of each level above and extract positive lower bounds from a few specified levels.

## 2. Treating all slot counts at once for each $v$

Fix $v\ge2$. Throughout this section indices are measured from the start of the level, so $n=N-d_{v,r}$. Take
```math
 D=(1-x)W_aP_{v,b},\qquad
 R=E_rO_s\,\frac{W_\infty}{W_a}\frac{P_{v,\infty}}{P_{v,b}},
```
and write $D_i,R_i$ for their coefficients. Use only $(a,b)=(20,22)$ or $(\infty,\infty)$. Once the negative values of $D_i$ have been eliminated, the remaining nonnegative coefficients can be multiplied by a simpler lower bound for $R$.

### Deleting parts

The positive weights in $R$, counted by type, consist of all $t_k$ for $k\ge2$ and those $w_i,p_{v,i}$ not yet included in $D$. Even if a class has no slots, we can keep all its types for an upper bound. Put
```math
 \sigma(d)=\sum_{g\mid d} g\qquad(d>0),
```
where $g$ ranges over these positive weights, counting equal weights from different types separately. Remove $\ell$ parts of a single type and fill the vacant slots with zeros. Given the type and $\ell$, this is reversible, whence
```math
 jR_j\le\sum_{d=1}^j \sigma(d)R_{j-d},\qquad
 \sum_{d=1}^j\sigma(d)\le2j^{3/2}. \tag{2}
```
The second relation follows since the three classes contain at most $\sqrt j,\sqrt j/2,\sqrt j/2$ types of weight at most $j$ respectively, and each type contributes at most $j$ in total.

### Coefficientwise elimination

Consider the range $T\le n\le m$ and take $0<h<T$. The local notation $h$ denotes the cutoff for eliminating negative coefficients and is unrelated to the deficit $\binom k2-M$ defined at the start. For $i=0$ through $h-1$ in order set
```math
 a_i=D_i-\sum_{k \lt i}u_k\sigma(i-k),\qquad
 u_i=\frac{\max(0,-a_i)}{T-i}.
```
If the current coefficient $a_i$ is negative, set it to zero and subtract $u_i\sigma(j-i)$ at every $j>i$. By (2) and $n-i\ge T-i$ this can only decrease convolution coefficient $n$. A positive $a_i$ may also be set to zero.

If $U\ge\max_{i<h}u_i$, the total subtraction at $j\ge h$ is at most $2Uj^{3/2}\le c j^2$, where
```math
 c=\frac{2U}{\lfloor\sqrt h\rfloor}.
```
Thus it suffices to verify $\min_{h\le j\le m}D_j/j^2>c$ to obtain
```math
 [x^n]DR\ge [x^n]YR\ge0,\qquad
 Y_j=\begin{cases}
 D_j-cj^2,&h\le j\le m,\\[0pt]
 0,&\text{otherwise}.
 \end{cases} \tag{3}
```
Here we may replace all $D_j$ by any known lower bounds. This can only decrease the initial convolution.

### Bounding all $u_i$ in a block at once

The routine $\texttt{bound}$ uses a block length $b_0$ such that $h$ is a multiple of $b_0$. Write block $i$ as $I_i=[ib_0,(i+1)b_0)$, considering only integer indices. Set $\sigma(d)=0$ for $d\le0$ and precompute
```math
 d_i=\min_{j\in I_i}D_j,\qquad
 s_i=\max_{j\in I_i}\sum_{\ell=0}^{b_0-1}\sigma(j-\ell).
```
Choose $T>h+s_0$ and use the recurrence
```math
 U_i=\frac{\max(0,\ \sum_{k \lt i}s_{i-k}U_k-d_i)}
 {T-(i+1)b_0-s_0}. \tag{4}
```
Then $u_j\le U_i$ for each $j\in I_i$. Indeed, the subtraction from $a_j$ due to earlier blocks is at most the sum in the numerator. By induction the earlier positions in the current block subtract at most another $s_0 U_i$. Substitute in the definition of $u_j$ and use $T-j\ge T-(i+1)b_0$. Thus we can take $U=\max_i U_i$. The same formula applies for $b_0=1$.

The parameters appear below. Round $h$ up to a multiple of the block length $b_0$. Set $T=Kv+40$ and try the listed $K$ in order, up to 700. Each candidate must pass the checks in (3) and (4).

| Use | $b_0$ | Initial $h$ | Candidates for $K$ |
|---|---:|---:|---|
| $v<242$ or a separate positive lower bound | 1 | $\max(130,83v)$ | 90, 100, 110, … |
| Otherwise | $\lceil v/4\rceil$ | $110v$ | 160, 180, 200, … |

If $h>m$ or the next candidate satisfies $T>m$, take $T=m+1$ directly and cover the whole level by the negative-part bound. For levels used for positive lower bounds the program also requires $T<m$.

## 3. An upper bound on all possible losses

For $2\le v\le1415$ take $a=20,b=22$ and set $m=M-(v-1)^2$. Larger $v$ contribute nothing. Equation (3) gives a threshold $T_v$ for each level, so for each $(v,r,s)$ only $0\le n<T_v$ needs consideration. Both bounds below drop the slot limits. Write
```math
 H=\prod_{k\ge2}(1-x^{t_k})^{-1}.
```

**Small $v$.** For $2\le v\le241$ recompute with all factors of $W_\infty,P_{v,\infty}$ to obtain
```math
 D_i^*=[x^i]\,(1-x)W_\infty P_{v,\infty}.
```
The loss at index $n$ is at most the convolution of the negative part with $H$. Since $H$ has only even powers and includes weight 2, it is nondecreasing along even indices. For $n\le y$ with $y$ a multiple of 24, an upper bound is
```math
 \sum_{0\le i\le y}\max(0,-D_i^*)\,
 [x^{2\lfloor(y-i)/2\rfloor}]H \qquad (5)
```
Thus only every 24th position needs computation. The program rounds the final position up to a multiple of 24 as well.

**Large $v$.** Starting at 242, group consecutive values of $v$ in blocks of 20, possibly fewer in the last block. Let $g$ be the first in the block. The loss is at most term $n-1$ of the original count, itself at most
```math
 [x^{n-1}]W_\infty P_{g,\infty}H. \tag{6}
```
because each $p_{v,i}$ can be replaced by $p_{g,i}$ and $v-g$ copies of weight 2. To invert, first count the parts of type $p$ to determine how many 2s to remove. The types are always counted separately. The program then takes the maximum coefficient on the right side of (6) through index $n$ as an upper bound.

**Combining the bounds.** Partition $0,\ldots,M$ into consecutive intervals of integers. The interval starting at $a$ ends at
```math
 b=\min\{M,a+\max(1,\lfloor a/500\rfloor)\}.
```
For each $r+s=2v$, if the interval meets $[d_{v,r},d_{v,r}+T_v-1]$, evaluate the bound above for $n\le\min(T_v-1,b-d_{v,r})$. In (5) the rounded-up range is allowed. Interchanging $r,s$ leaves the bound unchanged. When they are distinct count the loss twice.

For $v=1$ a factor $1/(1-x)$ cancels the difference factor $1-x$, so this entire nonnegative branch can be discarded. Add the maximum of $S(N-2)$ on the same interval to the negative-part bound. Denote the result by $U(N)$, constant on each interval.

## 4. Retaining selected positive contributions

Now take $(a,b)=(\infty,\infty)$ so $R=E_rO_s$. Repeat the elimination in Section 2 with the new $T$, $h$ and $Y$. Use the following positive contributions only for $T\le n\le m$.

- For $2\le v\le12$ take $m=22000$ and $k=v-\lfloor v/4\rfloor$.
- For $v=14,16,18,20,23,26,28,32$ take $m=65000$ and $k=v-\lfloor v/5\rfloor$.

In both groups use $[x^n]Y E_k O_k$ whenever $r,s\ge k$. This bounds (3) from below, since both classes allow zero padding and $Y$ is nonnegative. The routine $\texttt{slots}$ starts the slot recurrence directly with $Y$, avoiding a separate product convolution.

Also take $v=r=s=30$ and $m=M$. Put $Z_i=\min_{i\le j\le M}Y_j$ and $n_0=250\lfloor N/250\rfloor-d_{30,30}$. If $n_0\ge T$ add
```math
 \sum_{k=0}^{\min(n_0,120000)} Z_{n_0-k}[x^k]E_{30}O_{30}.
```
This remains a lower bound since $Y_{n-k}\ge Z_{n_0-k}$. This branch supplies a sufficient positive contribution for large $N$.

These selected levels are disjoint. Denote the sum of the lower bounds by $V(N)$. Even if Section 3 reserved a loss for a selected level, its upper bound remains valid. We can subtract an extra nonnegative quantity on any level with a positive lower bound and charge the remaining levels as in Section 3. Thus
```math
 Q(L+1)-Q(L)\ge V(N)-U(N).
```
Checking each index from $N=6000$ through $M$ gives
```math
 \boxed{V(N)>4U(N)>0.}
```
This completes the finite range.

## 5. Rounding directions and reproduction

The source [qbridge.cpp](../../../lab/native/qbridge.cpp) uses directed rounding in IEEE 754 binary double precision and runs on a single thread. The proof uses outward-rounded bounds. The decimals at the end only report the margin of comparison.

- All partition counts use nonnegative additions and multiplications from 0 and 1. Round lower bounds down and upper bounds up. Run $\texttt{kernel}$ twice, subtract the upper bound for the preceding coefficient from the lower bound for the current coefficient, and round down to obtain a lower bound for $D_i$. The integers in the first seven terms are small enough to be exactly representable.
- The prefix sums of $\sigma$ are integers smaller than $2^{53}$ by (2), so subtraction is exact. In $\texttt{bound}$ round the numerator of (4), the division, subsequent subtractions charged to other positions, and $c$ upward. Denominators are exact positive integers. Round $\min_{h\le j\le m}D_j/j^2$ down. In $\texttt{smooth}$ first compute $cj^2$ upward and then subtract downward. Every array used as a positive lower bound is checked for nonnegativity.
- In (5) negate the lower bound for $`D_i^*`$. Round the entire negative-part calculation and the subtracted terms up. Round the recurrences, products and sums for positive contributions down. The final comparison is $V>4U$, with multiplication by 4 exact. The program verifies the rounding mode at the outset and rules out overflow, invalid operations and division by zero at the end.

Open PowerShell in the project's [lab/native](../../../lab/native) directory and run the commands below one line at a time. These results were obtained with MinGW-w64 GCC 16.1 on x86-64. Keep the compiler options and assertions, and leave fast-math optimizations disabled. The run requires only the source and reads no historical tables.

~~~powershell
g++ -std=c++17 -O3 -march=native -ffp-contract=off -frounding-math qbridge.cpp -o qbridge.exe
.\qbridge.exe
~~~

The program first reports the check by `direct`. Every 100 values of $v$ it reports the first value in the group, the group's maximum $T_v-1$ and elapsed time. Finally it reports the result of `bridge`. The following are the two key output lines from a successful run. The proof requires the minimum ratio on the second line to exceed 4 strictly.

~~~text
direct OK: N=6..6000
bridge OK: N=6000..2000000; min ratio 4.932666 at 6000
~~~
