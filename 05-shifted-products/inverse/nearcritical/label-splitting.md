# Splitting an oversized label at any scale

Write $f(v)=\lfloor(1-c)v+c\rfloor$, $a_b=(b-c)/(1-c)$ for $b\ge1$,
and $Q=\sqrt{a_d}$ for any positive integer $d$. Work in normalized
coordinates and omit zeros. The value $Q$ need not occur in the list.

**Lemma.** Suppose $`0<c<1`$ and all coordinates are exact labels
$`x_j=a_{b_j}/Q`$. If any $`b_i>d`$, there is a list of **strictly smaller
sum** with **at least $b_i-d$ more points**. Thus labels above $d$ are
excluded both for maximizing score under a budget and for minimizing
sum subject to scoring at least a target. There is no condition on the
shift times the budget, the dimension, or the other labels.

Indeed put $`R=\max(\{Q\}\cup\{x_j:j\ne i\})`$ and replace $x_i$ by

```math
Q,\qquad x_i-Q-\varepsilon,\qquad
\varepsilon=\frac{c}{(1-c)R}.
```

The second entry is at least $1/Q$. For each neighbor $y=x_j$ we
have $(1-c)(Q+\varepsilon)y\le b_j=f(Qy)$. Hence

```math
f((x_i-Q-\varepsilon)y)\ge f(x_i y)-b_j .
```

All old contributions are preserved or increased. The new internal
edge earns $`\lfloor b_i-d+c-(1-c)Q\varepsilon\rfloor=b_i-d`$.

At $c=0$ take $\varepsilon=0$. This still rules out an oversized label
for the budget maximum. For the inverse problem $(2,1,1)$ is a
counterexample at $d=1$. Its sum four is minimal for target five,
yet splitting the two gives six points at the same sum. To see
minimality, below four the largest vertex earns at most three points
in total, by the product bound. If two others score and a fourth is
active, the sum is at least $x+1/x+2\ge4$ with $x$ the largest.
On three vertices the third edge earns at most one.

## A local obstruction for arbitrary coordinates

For $`0<c<1`$ let

```math
b_j=f(Qx_j),\qquad
\theta_j=\{(1-c)Qx_j+c\},\qquad
\rho_{ij}=\{(1-c)x_i x_j+c\}.
```

Fix any $`x_i>Q`$. At fixed sum, splitting off $Q$ changes the score by
exactly

```math
b_i-d+\lfloor\theta_i+c\rfloor
  +\sum_{j\ne i}\lfloor\rho_{ij}+c-\theta_j\rfloor.
```

This must be nonpositive at a budget maximum. In particular at least
$`b_i-d+\lfloor\theta_i+c\rfloor`$ neighbors must have
$`\theta_j>c+\rho_{ij}`$.

For a minimum-sum list scoring $B\ge M$ against target $M$, instead
shrink the second split entry by an arbitrarily small positive amount.
Every floor in the display is then evaluated at its left limit.
The resulting score must be at most $M-1$. Consequently

```math
\#\{j\ne i:\theta_j\ge c+\rho_{ij}\}
\ \ge\ b_i-d+1+(B-M)+\mathbf1_{\{\theta_i+c\gt 1\}}
       +\#\{j\ne i:\theta_j\lt c+\rho_{ij}-1\}.
```

Only scoring neighbors can count on the left. In particular if all
other $`\theta_j<c`$, no minimum-sum list can contain this $`x_i>Q`$.
The weak inequality on the left matters for this inverse problem.

## A rounding consequence for the seven rows

Let $1\le d\le7$ and $`0<c<5-2\sqrt6`$. If all $\theta_i\le c$ and
$b_i\le d$, rounding each $x_i$ down to $`a_{b_i}/Q`$ preserves every
edge score. Thus for a budget maximum it suffices to assume
$\theta_i\le c$ throughout, since the local obstruction already gives
$b_i\le d$. For a minimum-sum list, $`\theta_i<c`$ throughout suffices
to force exact labels in $`\{1,\dots,d\}`$.

Indeed positivity and $\theta_i\le c$ give $b_i\ge1$. For two labels
$i,j\le d$ the rounded pair has score at least $\lfloor ij/d\rfloor$,
since its argument before flooring is

```math
\frac{ij}{d}+\frac{c(d-i)(d-j)}{d(d-c)}.
```

The original argument is at most $ij/(d-c)+c$. It is below the next
integer $q=\lfloor ij/d\rfloor+1$ if $`dq-ij>c(d+q)-c^2`$. A gap of
two suffices since $d+q\le15$. For gap one and $d\le5$ we have
$d+q\le10$ (including $d=1$). For $d=6,7$ the unordered pairs
giving gap one are respectively $(1,5)$ and $(1,6),(2,3),(4,5)$.
Again $d+q\le10$, and $`10c-c^2<1`$ proves the claim.
