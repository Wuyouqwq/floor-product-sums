# One target that visits all seven main values

Use the single integer

```math
k=10^{150}+14\,333\,732\,705,\qquad
M=\frac{k(k-1)}{2}+2 .
```

As $c$ increases, the minimum sum for a score of at least $M$ changes main value six times. Write $\lambda=ck$. In original units, row $d$ has a repeated coordinate $\sqrt{d-c}$. For readability the table displays the small quantity $S_c(M)/\sqrt{1-c}-k$. Its quoted decimal is a **lower bound with error at most $2\cdot10^{-12}$**. The last column is a lower bound on the excess of the second cheapest row over the first, in the same units.

| $\lambda$ | Winning $d$ | Normalized sum minus $k$ | Gap to the next row |
|---:|---:|---:|---:|
| $0.02$ | 7 | 0.835983573917 | 0.000346507346 |
| $0.08$ | 6 | 0.861330081265 | 0.000367778365 |
| $0.12$ | 5 | 0.877738384453 | 0.000258363476 |
| $0.15$ | 4 | 0.889583333333 | 0.000155051118 |
| $0.20$ | 3 | 0.906522785888 | 0.001810547443 |
| $0.30$ | 2 | 0.939352249347 | 0.000503869873 |
| $0.34$ | 1 | 0.944271909999 | 0.005080339346 |

At the fourth sample $k$ is odd. The winning normalized vector has $(2k-10)/4$ copies of $Q_4$, three copies of $`a_3/Q_4`$ and two of $`Q_4/a_3`$. Its score is exactly $M$. At the seventh sample four copies of $Q_5$ and $k-8$ ones win. Here $Q_i=\sqrt{(i-c)/(1-c)}$.

### Why this is a proof at a finite target

The [seven-row theorem](seven-rows.md) with the [effective catalogue](stability/quantitative-tails.md) reduces the comparison to finitely many explicit vectors. Since $k$ exceeds the cutoff, no assumption concerning the frequency of any path is needed. Strictly ordered derivatives of the row costs then imply the full sequence $7\to6\to5\to4\to3\to2\to1$ with no intervening returns. These main labels do not record later tail changes within row 1.

For integer-arithmetic reproduction run `python -B -X utf8 inverse.py --seven` in this directory. The [implementation](inverse.py) stores a coordinate by its rational square and multiplicity. It retains the full word table in order to perform the inverse quadratic test. Each listed vector's cost reduces to $\sqrt x+\sqrt y$ for nonnegative rational $x,y$. To compare with $\sqrt u+\sqrt v$ interchange the two vectors if needed to arrange $D=x+y-u-v\ge0$. The desired comparison is then between $D+2\sqrt{xy}$ and $2\sqrt{uv}$. Squaring once reduces it to comparing $4D\sqrt{xy}$ with $4(uv-xy)-D^2$. Check the sign of the latter before squaring again. Each displayed decimal bound instead uses two integer square roots on a grid of step $10^{-12}$. Each candidate is rescored on its actual pair products.

There is an additional independent route to the example. All five noninteger grid distances here satisfy the margin in [the direct pure-row proof](plusone/explicit-pure-row.md). At any strictly smaller cost the ordinary grid rows miss the target. Apply [effective concentration](scaling/finite-concentration.md) with $\epsilon=10^{-13}$ to a minimum-sum maximizer at that cost. The pure-row argument or [the integer argument](maxgain/integer-catalogue.md) excludes an improvement. This route avoids the near-equality projection for noninteger rows.

### How the example was found

For $d=2,3,5,6,7$ put $b_d=(\sqrt d-1)/2$. The limiting line intercept attached to a trial $k$ is

```math
b_d+\frac{\{-\sqrt d(k+b_d)\}}{\sqrt d}.
```

The desired inequalities put these five fractional parts in a small box. Write $k=10^{150}+200000j+i$ with $`0\le i<200000`$. Bin the five phases of the $i$'s once. Each $j$ then requires looking up only boxes intersecting the translated target box. This finds the sample without enumerating all earlier $k$. Rounding in the discovery step has no role in its verification. No minimality claim is made for this example.
