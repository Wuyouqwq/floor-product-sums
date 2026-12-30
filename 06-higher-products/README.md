# What changes when products have more than two factors?

[Main problem](../README.md) · [Proof guide](proof-guide.md) · [Calculations](reproduce.md) · [Offline reader](reader.html) · [中文全文](zh/README.md)

Let $`x_1,\ldots,x_n\ge0`$ have sum $`t`$. Choose an integer $`r\ge2`$. Multiply the coordinates in each set of $`r`$ distinct indices, round each product down, then add. How large can this sum be if we allow **any finite number of coordinates**?

```math
F_r(t)=
\max_{\substack{n\ge1,\ x_i\ge0\\\sum_i x_i=t}}
\sum_{\substack{I\subseteq\{1,\ldots,n\}\\ |I|=r}}
\left\lfloor\prod_{i\in I} x_i\right\rfloor .
```

The case $`r=2`$ is the [original problem in six rows](../05-shifted-products/forward/six-rows.md). Try triples first.

## Which scores occur just before 5?

| Total $`t`$ | $`4.95`$ | $`4.99999`$ | $`5`$ |
|---|---:|---:|---:|
| Maximum $`F_3(t)`$ | 6 | 7 | 10 |

For six points take $`(a,a,a/2,a/2)`$ with $`a^3=4`$. The four products are $`2,2,1,1`$. For seven, take $`(b,2b/3,2b/3,2b/3)`$ with $`b^3=9/2`$. Now the products are $`2,2,2,4/3`$. In both cases we can add any remaining amount to one coordinate. Five ones give ten points.

So where did eight and nine go? The [first two intervals](higher-orders.md) give the exact thresholds. Seven points first occur at $`3\sqrt[3]{9/2}`$, and the next increase is straight to ten at $`5`$. A maximum can skip integers even though each product is rounded separately.

## What holds for every order?

Write $`g_r(M)`$ for the least total needed to attain **at least** $`M`$ points.

* **Integer totals.** For $`t\ge r`$ one has $`F_r(t)\le\binom tr`$. At every integer $`t=N\ge r`$, equality holds only for $`N`$ ones, up to zeros and permutation.
* **First jumps.** The first point occurs at $`r`$. For $`2\le M\le r+1`$ one has $`g_r(M)=r(M/(M-1))^{(M-1)/r}`$.
* **Any target.** The [finite method](higher-orders.md) bounds the number of positive coordinates and reduces each jump to a finite collection of algebraic comparisons. This proves computability. The calculator implements the short formulas and selected constructions.
* **Large totals.** For $`r\ge3`$, an [exact table](higher-orders.md) compares at most six branches, or five when $`r\ge6`$. The triple case supplies 59 fixed tails. Four sequences of thresholds account for the growing part of the table. One of them first appears at **order 360**.

The same first jump also answers a question about every later jump. If the score is already positive, what increase in total guarantees another $`h`$ points? For each positive integer $`h`$, the worst case occurs at the first point.

```math
 \max_{t\ge r}\min\{u\ge0:F_r(t+u)\ge F_r(t)+h\}=g_r(h+1)-r .
```

For $`h=1`$ this gives the longest plateau, of length $`r(2^{1/r}-1)`$. The [sharp waiting theorem](gaps.md) gives all ties and explains why the same quantity defines a distance on the integers.

## Can we use the short table everywhere?

Take $`r=1000`$ and $`t=5600/3`$. Even retaining earlier scores in the table gives only $`\binom{1866}{1000}`$. A different construction gives at least

```math
 \binom{1866}{1000}+\binom{1862}{1000},
```

an improvement of about **4.62%**. The exact maximum at this input does not follow from that comparison.

Let $`\tau_r`$ be the infimum of the totals beyond which the stated table is always correct. The [linear onset theorem](linear.md) gives

```math
 23.08017013381525\ldots\ \le\
 \liminf_{r\to\infty}\frac{\tau_r}{r}
 \ \le\ \limsup_{r\to\infty}\frac{\tau_r}{r}\lt\infty .
```

The constant on the left is a **lower bound**. A sufficient condition with explicit constants is $`t\ge 2^{10^7 r^6}`$. Finding a useful explicit linear bound remains open here. The [calculator](reproduce.md) labels a feasible score as a lower bound whenever its optimality checks are inconclusive.

## Three paths out of the product problem

| Question | Where to start |
|---|---|
| Just below an integer total, must all scoring subsets contain the same few indices? Can this pattern lose and then become optimal again? | [Complete stars and their returns](stars.md) |
| What if the omitted coordinates behave like independent draws? Which distribution makes their sum cross a threshold most often? | [Finite samples](probability.md), [Poisson limits](limits.md) and [power moments](moments.md). The unrestricted power-moment problem is still open here for part of $`1\lt p\lt2`$. |
| What if a positive amount is subtracted before rounding each pair product, with negative scores clipped to zero? | [Half a point per pair](deductions.md) and [irrational parameters and sampling](arithmetic.md) |

The English papers give the statements, constructions and main arguments. The [proof guide](proof-guide.md) links every Chinese source, including the longer technical proofs, finite exclusions and verification notes. These are research manuscripts. The computational checks cover the specified finite steps. They do not certify the analytic arguments.

## 中文导读

从两两乘积改成三重积，在总和 $`4.95`$ 时最多得 6 分，接近 5 时能得 7 分，一到 5 就直接跳到 10 分。为什么跳过 8 和 9？先看[最初两段的证明](zh/proofs/finite.md)，再看[各阶共用的一张表](zh/proofs/all_orders.md)。其中一列新门槛直到第 360 阶才出现。

**任意阶都有有限算法。** 总和充分大时，还可以只比较五六个候选值。[线性起点定理](zh/proofs/linear.md)证明存在统一常数，但尚未给出可直接使用的线性充分界。中间区间要留意程序标注的“精确”与“构造下界”。

[中文首页](zh/README.md) · [研究导读](zh/discovery.md) · [全部证明](zh/guide.md) · [计算与复核](zh/verification.md) · [离线读本与五个互动实验](reader.html)
