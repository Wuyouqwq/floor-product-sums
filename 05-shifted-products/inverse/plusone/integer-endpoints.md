# All ties at the integer prices in rows 7 through 11

Use $`e=c/(1-c)>0`$, $a=2+e$, $b=3+2e$, $s=\sqrt a$,
$q=\sqrt b$, and $C(k)=\binom k2$. Let $T_c(M)$ be the minimum
normalized sum at score **at least** $M$. Fix $7\le k\le11$,
$`C(k)<M\le C(k+1)`$, and put $N=k+1$. Ignore zeros and permutations.

**Theorem.** When $T_c(M)=N$, the $N$ ones are always optimal. The
table gives **all other minimizers**. Each line applies only at the
unique positive $e$ making the displayed list cost exactly $N$.
The last column locates this value and uses open intervals. Tests
on the same line are simultaneous.

Write
```math
\begin{aligned}
 R_p(m,\ell)&=(p^{[m]},(1/p)^{[\ell]}),&
 J_k&=(s^{[2]},1^{[k-2]}),\\
 D_5&=(q^{[5]},(a/q)^{[2]}),&
 Y&=(q^{[5]},(a/q)^{[2]},q/a),\\
 Z&=((a/h)^{[2]},h^{[4]},1/h),&
 h&=\sqrt{2a+1}/2 .
\end{aligned}
```

| $k$ | Targets $M$ | Additional minimizers | $1000e$ |
|---:|:---|:---|:---|
| 7 | 22–24 | $R_s(4,3)$, also $J_7$ for 22 only | 250 |
| 7 | 25 | $R_s(5,1)$ | $(141,142)$ |
| 8 | 29–30 | $R_s(5,2)$ | $(372,373)$ |
| 8 | 31 | $Z$ | $31.25$ |
| 9 | 37 | $J_9$ | 250 |
| 9 | 38 | $R_q(4,5)$ | $(136,137)$ |
| 9 | 39–40 | $R_s(5,4)$ | $(94,95)$ |
| 9 | 41–42 | $R_s(6,2)$ | $(57,58)$ |
| 10 | 46–48 | $R_s(6,3)$, also $J_{10}$ for 46 only | 250 |
| 10 | 49 | $R_s(7,1)$ | $(174,175)$ |
| 10 | 50 | $R_q(5,4)$ | $(14,15)$ |
| 10 | 51 | $R_q(6,1)$ and $D_5$ | $(9,10)$ |
| 11 | 56 | $R_s(7,2)$ | $(332,333)$ |
| 11 | 57 | $R_q(6,2)$ | $(149,150)$ |
| 11 | 58 | $Y$ | $(52,53)$ |

Each $R_p$ scores the largest target on its line. The other lists
score the indicated target exactly. The price of $D_5$ equals that
of $R_q(6,1)$ since $2a=b+1$. For $R_p(m,\ell)$ use
$p=(N+\sqrt{N^2-4m\ell})/(2m)$ to check the endpoints. For $Y$ use
$(12a^2-3a-1)^2=144a^2(2a-1)$. For $Z$ the entries at equality
are two $65/36$, four $9/8$ and one $8/9$.

## Moving an endpoint list into the open interval

The following observation works for every integer $N\ge8$.
Suppose a positive list other than $N$ ones costs $N$ and scores
$`B>C(N-1)`$ at a positive shift. For every sufficiently close smaller
positive shift it can be modified to cost **strictly less** than $N$,
preserving every pair score and the comparisons of entries with one.

Indeed, let $m$ count the ones and put $`R=N-m>0`$. If the masses above
and below one were equal, each would be $`R/2>1`$, so $R\ge3$.
A one earns at most $\lfloor R/2\rfloor$ against the nonunits.
The high-low pairs earn at most $R^2/4$, and the high-high pairs
earn strictly less than $R^2/8-R/4$ since the sum of high squares
exceeds the high mass. Hence
```math
\begin{aligned}
 C(N-1)-B
 &\gt m(R-1-\lfloor R/2\rfloor)+R^2/8-5R/4+1\\
 &\ge N-73/8+(R-9)^2/8\ge-1 .
\end{aligned}
```
The last step uses $R\le8$ if $N=8$. This contradicts integrality.

Now lower $c$ slightly. All demands of two or more have strict slack,
and every upper threshold remains strict by continuity. Multiply all
entries above one by $t$ and divide those below one by $t$, keeping
the ones fixed. Every tight unit demand is preserved. The derivative
of the sum at $t=1$ is the nonzero mass difference, so a sufficiently
small change in the cheaper direction proves the observation.

## Applying the existing certificates

Take a nonunit optimizer at $T_c(M)=N$, of actual score $B\ge M$.
Then $T_c(B)=N$ too, and both targets cost less than $N$ at all
sufficiently close smaller shifts. Thus both must reach $N$ for the
first time at the current shift. The strictly increasing prices of
[rows 7 and 8](early-jumps.md) and [rows 9 through 11](ninth-row.md)
give precisely the table's parameter values. In particular $M,B$
must be on the same line. All candidate switches in rows 7 and 9
occur before the corresponding prices reach $N$.

The modified list shows that the original score pattern occurs in
the open-interval enumeration, including its high and low markings.
No further box search is needed. We specify why the certificates
still eliminate every pattern outside the stated equality cases.

* **Rows 7 and 8.** Trim demands to 22, 23, 25, 29 or 31 as in
  [the early verification](early-jumps.md#finite-reduction), using
  23 also for 24 and 29 also for 30. These triangles occur below $N$
  after the modification. On each line the endpoint lies within
  the certified parameter interval. Every discarded triangle has
  a strict lower bound above the comparison price at positive $e$,
  including the last parameter. At our endpoint that comparison
  price is $N$, except at 22 where $`4q+1/q>8`$. For the residual
  triangles the same AM–GM and tangent bounds force the indicated
  lists, leaving no room for discarded positive vertices. In the
  final triangle at 22 the bound $2s+5$ now equals 8. Equality on
  the leading pair and on the five-clique gives precisely $J_7$.
* **Rows 9 through 11, except 56.** Use the full score $B$ in the
  [three-row verification](ninth-row.md#one-certificate-for-a-whole-interval).
  Any elimination by the constant bound $N$ at $e=0$ is already
  incompatible with the modified list. Every other certified
  elimination is strict at positive $e$ up to and including the
  right endpoint of its comparison interval. On the relevant
  interval the squared majorant is at least $N^2$ at our parameter.
  Thus only the residual patterns remain. Their mean bounds apply
  unchanged at equality. In particular for the price of $Y$ the
  leading mean $u\le12/5$ still gives $`a/u>1/\sqrt2`$. The deficient
  patterns force the full reciprocal lists, and the complete graph
  with a single double edge gives $J_9$ or $J_{10}$. At $s=3/2$
  the latter and $R_s(6,3)$ both cost 11.
* **Target 56.** Here the shift exceeds $1/5$. A sufficiently close
  smaller shift still exceeds $1/5$, and the modified list maximizes
  score at its own budget below 12, since 57 is impossible there.
  By the [positive-gain pattern classification](../nearcritical/finite-window.md#optimizers-when-the-gain-is-positive)
  it realizes the full $R_s(7,2)$ demands. They persist in the
  original list. The leading mean $u\ge s$ gives cost at least
  $7u+2/u\ge7s+2/s=12$, forcing the stated list.

For a **rational shift** only $c=1/5$ and $c=1/33$ in the table
can give a tie. Indeed rational $p^2$ in $mp+\ell/p=N$ forces
rational $p$, so the discriminant must be a square. The polynomial
for $Y$ has integer coefficients and constant term one, excluding
a rational root $`a>2`$. In particular the rational query must keep
$R_s(6,3)$ at $c=1/5$ for targets 46 through 48 even though this
list never fits strictly below 11 at that shift.
