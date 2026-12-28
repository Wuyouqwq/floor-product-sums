# Two jumps in every sufficiently late unit interval

Let $`0<c<1`$. Among arbitrary finite lists of nonnegative reals with sum $t$, how large can

```math
\sum_{i\lt j}\lfloor x_i x_j+c\rfloor
```

be? Write the answer as $F_c(t)$. Allowing a smaller sum gives the same maximum by monotonicity. Put

```math
y_i=\frac{x_i}{\sqrt{1-c}},\qquad
\widehat F_c(s)=F_c(\sqrt{1-c}\,s),\qquad
f_c(v)=\lfloor(1-c)v+c\rfloor .
```

A pair earns at least $j\ge1$ precisely when its normalized product is at least

```math
a_j=\frac{j-c}{1-c}=j+(j-1)\delta,\qquad \delta=\frac{c}{1-c}.
```

The first threshold stays at $1$. The others move at different speeds. Write $s=k+u$ with $k$ a nonnegative integer and $`0\le u<1`$. The $k$ ones give $C(k)=k(k-1)/2$.

## A tempting guess and a counterexample

Four copies of $\sqrt{a_5}$ score $30$, beating eight ones by two. Their excess over the sum $8$ is less than one exactly for $`c<1/65`$. At $c=1/65$ they reach $9$, where nine ones already score $36$. Does the second extra point disappear?

Try three coordinates instead. Write $q=\sqrt{a_2}$ and take

```math
(q,q,a_3/q).
```

At $c=1/65$ their three pair scores are $2,3,3$. They beat four ones by two, and their sum is

```math
2q+a_3/q=\frac{113}{2\sqrt{129}}=4.9745476207\ldots\lt 5.
```

Against a further $1$ they score $1+1+2=4$, exactly as four ones would. Thus the example persists after adjoining any number of ones. This is the configuration that determines the true endpoint.

## The formula

Define four offsets, with $p=\sqrt{a_5}$,

```math
\begin{aligned}
P&=2q-2,& T&=2p+a_3/p-5,\\
U&=2q+a_3/q-4,& V&=4p-8,\\
h_1&=\min(P,T),& h_2&=\min(U,V).
\end{aligned}
```

**Theorem 1.** For each $`0<c<1`$ and all sufficiently large integers $k$, simultaneously for every $`0\le u<1`$,

```math
\boxed{\displaystyle
\widehat F_c(k+u)=C(k)+P_c(u),\qquad
P_c(u)=\mathbf 1_{\{u\ge h_1\}}+\mathbf 1_{\{u\ge h_2\}}.}
```

An explicit sufficient condition is $k\ge5$ and $ck\ge6-2\sqrt2$ by the [sharp stability bound](nearcritical/sharp-uniform-bound.md) and its [small-row proof](sharp/small-stability.md). For $`0<c\le1/65`$ the [refined bound](nearcritical/refined-bound.md) even permits subtracting $3.626757375\ldots$ from $(6-2\sqrt2)/c$ before rounding up. The constant in each bound is best possible. In particular $k_0(1/65)=203$. Section 2 below gives a short proof of eventual stability by itself. The first jump is present exactly for $`c<1/5`$. The second is present exactly for

```math
\boxed{\displaystyle c\lt c_2=\frac{33-5\sqrt{41}}{32}=0.0307618379011\ldots .}
```

There is no third jump. An offset of exactly $1$ is excluded. At a jump one may take the indicated list and $k-A$ ones.

| Offset | List | $A$ | Internal pair scores | Extra points |
|:---:|:---|---:|:---|---:|
| $T$ | $(a_3/p,p,p)$ | 5 | $3,3,5$ | 1 |
| $P$ | $(q,q)$ | 2 | $2$ | 1 |
| $V$ | $(p,p,p,p)$ | 8 | six copies of $5$ | 2 |
| $U$ | $(q,q,a_3/q)$ | 4 | $2,3,3$ | 2 |

The list applies when its offset is the winning one and is below $1$. For sufficiently large $k$ these are **all** the vectors at the first occurrence of the specified value, up to permutation and zero padding. When offsets tie, both lists occur.

Let $c_B$ be the crossing $U=V$ in $(0,1/65)$ and $c_A$ the crossing $P=T$ in $(0,1/5)$. The entire diagram for the value is

| Shift | First jump | Second jump |
|:---|:---:|:---:|
| $`0<c<c_B=0.002750303122\ldots`$ | $T$ | $V$ |
| $`c_B<c<c_A=0.010096269261\ldots`$ | $T$ | $U$ |
| $`c_A<c<c_2`$ | $P$ | $U$ |
| $`c_2\le c<1/5`$ | $P$ | — |
| $`1/5\le c<1`$ | — | — |

At $c_B$ and $c_A$ read the two adjoining rows. The value has no special change at $1/65$, even though one family of maximizers disappears there.

### 1. Reduction to a finite list of extra coordinates

For any list $y$ with internal score $B$, put

```math
b_i=f_c(y_i),\qquad e_i=y_i-b_i,\qquad A=\sum_i b_i,\qquad
E=\sum_i e_i,\qquad K=B-C(A).
```

Because $0\le f_c(v)\le v$, the errors are nonnegative. If $`E<1`$, each $b_i$ is exactly $\lfloor y_i\rfloor$. Adjoining $k-A$ ones increases the sum to $k+E$ and the score to

```math
C(k-A)+(k-A)A+B=C(k)+K.
```

We call the initial list a tail. It may be empty. Two elementary tail theorems supply the classification. Their proofs have no numerical search.

* [First jump](plusone/first-jump.md). A tail with $K\ge1$ and $`E<1`$ exists precisely for $`c<1/5`$. Its least possible $E$ is $\min(P,T)$. The proof contracts the errors and reduces to an ordinary-floor inequality.
* [Second jump](maxgain/two-point-bound.md). Every tail with $`E<1`$ has $K\le2$. Delete entries as long as this does not lower $K$. If $K=2$, the integer parts left over are $112$ or $2222$. Their minimum errors are $U,V$, respectively, when below one. There is also an [independent proof](sharp/two-points.md).

Both proofs give the equality cases. In particular the maximum of $K$ under $E\le u$ equals $P_c(u)$, and for $k\ge8$ the table supplies the lower bound for $\widehat F_c$. For example, on the range $`U<1`$ or $`V<1`$ we have $`P<0.851`$ and $`\min(U,V)\ge4\sqrt5-8>0.944`$. The two jumps are strictly separated.

### 2. Why an arbitrary number of coordinates cannot do better

Here is a direct proof for $k\ge256/c$. Its role is to explain why the previous tail estimates apply to a maximizer even if its coordinates are initially all different from $1$.

Take a maximum-score vector of least sum, removing zeros. Existence follows from the finite set of possible integer scores $B\le(k+u)^2/2$. At fixed $B$, after removal of isolated vertices the positive demands $`m_{ij}=f_c(y_i y_j)`$ use at most $2B$ vertices. There are finitely many graphs of these integer demands, and the required inequalities $`y_i y_j\ge a_{m_{ij}}`$ on positive edges are closed. The argument also works upon minimizing the sum separately for the demand graph of any maximizer.

In logarithmic variables the objective is $`\sum_i\exp z_i`$ and the constraints are linear. Strict feasibility holds by taking all $z_i$ large. The multiplier conditions give nonnegative weights on tight positive edges such that

```math
y_i=\sum_{j\ne i}w_{ij},\qquad
w_{ij}=w_{ji},\qquad w_{ij}\gt 0\Longrightarrow y_i y_j=a_{m_{ij}}.
```

In particular the total mass of an independent set of tight edges' vertices is at most the mass of its neighbors. Here independence means that no two vertices in the set share a tight edge.

Write $`T_0=\sum_i y_i`$ and

```math
D=T_0^2-2B=\sum_i y_i^2+
  2\sum_{i\lt j}(y_i y_j-f_c(y_i y_j))\le 3k+1.
```

Every summand is nonnegative. The bound uses $B\ge C(k)$ and $`T_0<k+1`$. Also $T_0\ge\sqrt{k(k-1)}\ge k-1$.

Let $S$ be the mass of entries below $1$. They score zero among themselves, so $S^2\le D$ and $`S<0.11k`$. The other $h$ entries have total mass $`Q=h+r>0.88k`$. For $v\ge1$ the pair loss is at least $c(v-1)$. Counting the high pairs and their diagonal terms yields

```math
D\ge c\bigl(Q^2-h(h-1)\bigr)\ge cQr,\qquad r\lt 3.5/c.
```

The mass $W$ of entries at least $7/5$ is at most $7r/2$. Any two entries strictly between $1$ and $7/5$ have product strictly between $1$ and $2$, as does one such entry paired with a $1$. None of these edges is tight. The multiplier identity therefore bounds the mass in $(1,7/5)$ by $S+W$.

Let $Z$ be the mass of all entries other than $1$, and $N$ the number of ones. We have

```math
Z\le2(S+W)\lt 0.22k+24.5/c\lt k/3,\qquad
N=T_0-Z\gt 0.66k .
```

Apply the preceding tail notation to the $Z$ part only. The cross losses give $2NE\le D$, so $`E<2.3`$. Even without $`E<1`$,

```math
K\le\sum_{i\lt j}(y_i y_j-b_i b_j)
\le AE+E^2/2\le ZE\lt k-1.
```

The actual score is $C(N+A)+K$, where $N+A\le k$. If $N+A\le k-1$ this is below $C(k)$, a contradiction. Thus $N+A=k$ and $`E\le u<1`$, completing the reduction. At the first occurrence of either jump no smaller total sum works, since $C(k)$ is the maximum at $k$. A maximizing vector there already has minimum sum, so the tail equality statements apply to the entire vector.

### 3. The endpoints and crossings

The crossing for the first jump is obtained in the [first-jump proof](plusone/first-jump.md). Its $\delta$ is the unique positive root of

```math
441\delta^4+1662\delta^3+2083\delta^2+861\delta-9=0.
```

For the second jump one has

```math
U=\frac{7+4\delta}{\sqrt{2+\delta}}-4,\qquad
U\lt 1\iff16\delta^2+31\delta-1\lt 0,\qquad
V\lt 1\iff\delta\lt 1/64.
```

Substitution gives $c_2$ as above. On $0\le\delta\le1/64$,

```math
V'=\frac{8}{\sqrt{5+4\delta}}\gt
\frac{9+4\delta}{2(2+\delta)^{3/2}}=U'.
```

At zero $`V<U`$, and at $1/64$ we have $`V=1>U`$. This proves uniqueness of $c_B$ in the relevant interval. Direct substitution brackets $c_B$ between $0.00275$ and $0.00276$, and $c_A$ between $0.01009$ and $0.01010$.

## Inverting the answer

Let $S_c(M)$ be the least **original** sum for a score at least the integer $M$. Write $M=C(k)+j$ with $1\le j\le k$. In any row covered by either stability bound above,

```math
S_c(M)=\sqrt{1-c}\left(k+
\begin{cases}
\min(1,h_1),&j=1,\\
\min(1,h_2),&j=2,\\
1,&3\le j\le k .
\end{cases}\right).
```

Indeed the [sampling inequality](finite-method.md) prevents a smaller interval from reaching $M$, and $k+1$ ones always suffice. Thus for fixed $`c>0`$ all but at most two targets between consecutive triangular numbers have the same least sum. For the distinction between reaching and hitting a target see [exact scores](tailopt/exact-targets.md). For $M$ fixed and $c$ varying see [the seven competing curves](seven-rows.md).

## Limits of the statement

The result concerns the maximum over **all finite dimensions**. It does not require a fixed number of coordinates. At $c=0$ the tail theorems remain true but the reduction to ones is no longer valid. For arbitrarily small positive shifts the initial exceptional region is long. See the [last competing constructions](stability/stability-window.md), the [effective two-value test](two-value-cutoff.md) and [the fluctuations of the last exception](last-exception.md). For the geometry throughout a plateau see [the three cores](tailopt/three-cores.md).
