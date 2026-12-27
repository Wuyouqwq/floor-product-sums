# Comparing the numbers of targets requiring three and two exceptions

[All 39 changes in the cumulative difference from nonpositive to positive](../reader.html#compare/lead) · [Optimal choice versus random sampling](../03-unrestricted-dimension/06-random-sampling/extremal-and-random-optimizers.md)

Fix a target $M$ and consider exact optimizers satisfying $T(x)=g(M)$ and $\Phi(x)=M$. Delete zeros, choose a most frequent positive value and delete all its occurrences. The remaining entries are called exceptions. If several values tie for the mode, the choice does not affect the number of exceptions. Let $E(M)$ be the minimum number of exceptions among all exact optimizers. Count each target only once and list targets without exact optimizers separately.

Compare the cumulative counts $`A_j(X)=\#\{1\le M\le X:E(M)=j\}`$ for $j=2,3$. The first limit at which $A_3>A_2$ is **966,580,524**. For $X\le10^{12}$ the last limit at which the two counts agree is **966,776,014**.

For example, at [M = 1,003](../reader.html#score/1003) the minimum sum is $65/\sqrt2$. Taking 23 copies of $\sqrt2$, five of $3/\sqrt2$ and four of $1/\sqrt2$ gives nine exceptions. Taking 25 copies of $\sqrt2$, one $7/\sqrt2$ and one $8/\sqrt2$ reduces the count to 2. The [criterion for the minimum number of exceptions](../03-unrestricted-dimension/04-structure/simultaneous-constraints.md) gives $E(1{,}003)=2$, so this target contributes to $A_2$.

## The first crossing of the cumulative counts

Among the first million targets, 545,398 have $E(M)=2$ and 383,483 have $E(M)=3$. The order of the cumulative counts first reverses as $X$ approaches one billion.

| Limit $X$ | $A_2(X)$ | $A_3(X)$ | $A_3(X)-A_2(X)$ |
|---:|---:|---:|---:|
| 966,580,522 | 477,174,042 | 477,174,041 | −1 |
| 966,580,523 | 477,174,042 | 477,174,042 | 0 |
| [966,580,524](../reader.html#score/966580524) | 477,174,042 | 477,174,043 | 1 |
| 966,580,525 | 477,174,043 | 477,174,043 | 0 |
| [966,776,014](../reader.html#score/966776014) | 477,270,844 | 477,270,844 | 0 |
| [966,776,015](../reader.html#score/966776015) | 477,270,844 | 477,270,845 | 1 |

After the first crossing the difference fell as low as $-1{,}696$ and later rose to $4{,}726$. For $X\le10^{12}$ it changed from nonpositive to positive **39 times**. The last row records the 39th such change, after which the difference remained positive through $10^{12}$.

**The first occurrences of $A_3>A_2$ and $A_3>X/2$ differ.** At $X=1{,}696{,}806{,}242$ we have $A_3=X/2$. At the [next target 1,696,806,243](../reader.html#score/1696806243), $A_3$ first exceeds half the total, reaching 848,403,122. It stays above half through $10^{12}$. The denominator $X$ includes targets with no exact optimizer.

## Hand calculations for the adjacent targets at the last tie

The targets 966,776,014 and 966,776,015 both have minimum sum 43,973. With all coordinates equal to 1 we have $\Phi=966{,}790{,}378$, so the respective deficits $h$ are 14,364 and 14,363. Merging $a$ ones into one $a$ decreases $\Phi$ by $\binom a2$.

- **$h=14{,}364$.** Form two exceptions, 84 and 148, giving $`3\,486+10\,878=14\,364`$. A single exception cannot realize this deficit because $`8\times14\,364+1=114\,913`$ is not a perfect square.
- **$h=14{,}363$.** Take three exceptions, 96, 98 and 101, giving $`4\,560+4\,753+5\,050=14\,363`$. If $h=\binom a2+\binom b2$ then $4h+1=(a+b-1)^2+(a-b)^2$. Here $`4h+1=57\,453`$ is divisible by 3 but not by 9. A sum of two integer squares divisible by 3 requires both integers to be divisible by 3, making the sum divisible by 9, a contradiction.

These calculations first consider integral solutions with mode 1. By the [complete criterion for at most two exceptions](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-two-exceptions.md), the remaining candidates either have mode 2 or include nonintegral half-integers. All require $`2h-43\,973\ge-2`$, which neither deficit satisfies. This determines only $E(M)$ for the two targets. Verifying the cumulative tie still requires counting all preceding targets.

## Distribution of the minimum number of exceptions for $M\le10^{12}$

In each column the nine classes with minimum exception counts from 0 through 8 and the class without exact optimizers sum to the indicated limit. For the number of distinct positive values needed to attain the minimum exception count, see the [joint distribution of three statistics](simultaneous-minima.md).

| Minimum exceptions | $X=10^4$ | $X=10^6$ | $X=10^8$ | $X=10^{10}$ | $X=10^{12}$ |
|---:|---:|---:|---:|---:|---:|
| 0 | 281 | 2,974 | 29,945 | 299,656 | 2,996,873 |
| 1 | 1,928 | 67,746 | 2,200,476 | 70,136,644 | 2,222,729,592 |
| 2 | 5,281 | 545,398 | 51,257,073 | 4,746,727,056 | 440,892,902,290 |
| 3 | 2,472 | 383,483 | 46,508,610 | 5,182,797,669 | 556,880,982,436 |
| 4 | 20 | 201 | 1,979 | 19,784 | 198,059 |
| 5 | 16 | 168 | 1,658 | 16,484 | 164,193 |
| 6 | 2 | 29 | 247 | 2,503 | 24,834 |
| 7 | 0 | 0 | 0 | 8 | 83 |
| 8 | 0 | 0 | 0 | 8 | 75 |
| No exact optimizer | 0 | 1 | 12 | 188 | 1,565 |

The first targets for $E(M)=7,8$ are [211,470,054](../reader.html#score/211470054) and [1,984,658,083](../reader.html#score/1984658083), respectively, almost a factor of ten apart. The cumulative counts have the [same leading asymptotic coefficient](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-eight-exceptions.md). At $X=10^{10}$ each class has eight examples, while at $X=10^{12}$ the respective counts are 83 and 75.

**Asymptotic proportions.** The ratio $A_2(X)/X$ has the same order as $1/\sqrt{\log X}$, while $A_3(X)/X$ tends to 1 very slowly. Even at $X=10^{12}$ the latter is only $`55.6881\%`$. The [asymptotic proof](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-two-exceptions.md) gives no effective threshold, so another tie for $X>10^{12}$ has not been ruled out.

## Counting by plateaus through $10^{12}$

Generate the 5,258,430 plateaus in order using the [unified minimum-sum formula](../03-unrestricted-dimension/01-minimum-sum/minimum-sum-formula.md). For $M\le381$ check the [counts and vectors of exact optimizers](exact-results-through-381.md) individually. For the other targets split the computation into two cases according to the minimum sum.

**Positive offset.** For each plateau consult the [table of exception counts at right endpoints](../03-unrestricted-dimension/proofs/05-values-and-exceptions/minimum-eight-exceptions.md). Only the right endpoint admits an exact optimizer. For a plateau of length 2, count the left endpoint separately in the class without exact optimizers.

**Zero offset, so $g(M)=p/\sqrt d$.** Here $`d\in\{1,2,3,5,6,7\}`$. Write $p=dn+j$ with $0\le j<d$. Taking $n$ numerators equal to $d$ and one equal to $j$ gives the objective $H_d(p)=d\binom n2+nj$. Write the deficit as $h=H_d(p)-M$.

- For $d>1$ precompute all pairs of nonnegative numerators $a,b$ and mark $h=H_d(a+b)-\lfloor ab/d\rfloor$ in column $j=(a+b)\bmod d$. A zero numerator denotes an empty position. Record separately whether zero, one or two exceptions suffice for each deficit. Once cumulative counts are available in each column, only the two endpoints of a plateau need to be queried. For $M\le10^{12}$ the nonnegative deficits needed are at most one million. A [finite verification of coverage by three entries](../03-unrestricted-dimension/proofs/05-values-and-exceptions/four-values-suffice-for-minimum-exceptions.md) shows that the remaining deficits require only three exceptions, except that for $d=6,7$ the case $j=0,h=-2$ requires four. This check does not cover arbitrarily large deficits.
- For $d=1$ mark the cases of modes 1 and 2 separately. The former depends only on $h$. Once the parity of $p$ is fixed, the latter depends only on $h-\lfloor p/2\rfloor$. Align the indices and take the union of the two rows of binary indicators to avoid double counting. If neither case realizes the target with at most two exceptions, exactly three are required.

Write $D(X)=A_3(X)-A_2(X)$. Whenever $X$ increases by 1, the absolute change in $D$ is at most 1. If the absolute values of $D$ at the two endpoints of an interval sum to more than the distance between them, there is no zero in the interval. Otherwise bisect recursively until the test decides the interval or only adjacent terms remain. Using $2A_3(X)-X$ instead locates the first strict majority in the same way.

## Reproducing the cumulative counts

The [counting program](../lab/math_ai/theory/exception_counts.py) keeps only deficit indicators and cumulative counts in memory and needs no historical archive. Run the lines separately in PowerShell in the [lab](../lab/README.md) directory. The first computes only $X=10^4,10^6$. The second checks the other three columns of the full table and the crossings, and takes longer.

~~~powershell
python -B -X utf8 -m math_ai.theory.exception_counts 10000 1000000
python -B -X utf8 -m math_ai.theory.exception_counts 100000000 10000000000 1000000000000 --changes
~~~

The option `--changes` counts every change in the truth value of an inequality. For $X\le10^{12}$ the inequality $A_3>A_2$ changes truth value 77 times, 39 from false to true and 38 from true to false. The inequality $2A_3>X$ changes truth value only once.
