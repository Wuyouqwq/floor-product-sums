# One inverse word per row and lattice index

For a positive target $M$, a row $`d\in\{2,3,5,6,7\}`$ and a nonnegative
index $p$, the following rule picks a cheapest feasible word from the
[38 integer profiles](../stability/uniform-catalogue.md) in constant many
integer operations. It uses at most one integer square root. It applies to
$`0<c<2/3`$ and preserves the exact-score preference among these profiles.
Use it at $`p_d-1,p_d`$ in [the inverse construction](../seven-rows.md).
The rule concerns only the integer words within one index.

For word $I$ let $b=\sum_{i\in I}i$, $`h=b-|I|`$ and
$`z_I=\sum_{s<t}\lfloor i_s i_t/d\rfloor`$ over its positions. A returned
pair $(I,\ell)$ specifies $a=(p-b-\ell)/d$ copies of $Q=Q_d$,
$\ell$ copies of $1/Q$, and a copy of $a_i/Q$ for each digit $i$.
Set $n=b+\ell$, $r=p\bmod d$ and
```math
B_n=\frac{p(p-d)-n(n-d)}{2d},\qquad H=H_d(p)=B_r.
```
The score is $`B_n+z_I`$ and the normalized cost multiplied by $Q$ is
$p+\delta((d-1)a+h)$, where $`\delta=c/(1-c)>0`$.

## The case $H\ge M$

Choose the largest $N\equiv p\pmod d$ in $`[0,p]`$ with $B_N\ge M$.
Put $R=(p-N)/d$ and $g=M-B_{N+d}$. Then $R\ge1$, $N\ge1$ and
$1\le g\le N$, since $`B_{N+d}=B_N-N`$ and $B_p=0$.
Start with the empty word and $\ell=N$.

| Row | Test | Word | $\ell$ |
|---|---|---|---:|
| 5 | $g=1$ | `23` | $N$ |
| 6 or 7 | $g=1$ | `23` or `24` respectively | $N+1$ |
| 6 or 7 | $g=2$ | `223` or `224` respectively | $N-1$ |
| 6 or 7 | $`g=3,\ N>3`$ | `233` or `333` respectively | $N-2$ |

The **overrides** below take priority. All have $\ell=0$.
A dash keeps the preceding rule.

| Test | Row 6 | Row 7 |
|---|---|---|
| $`N=g=1,\ R\ge3`$ | `2223334` | `2224444` |
| $`N=g=2,\ R\ge3`$ | `2233334` | `3333335` |
| $`N=g=3,\ R\ge2`$ | `222333` | — |
| $`N=10-d,\ g=3,\ R\ge3`$ | `22233334` | `2244444` |

For a list covering targets of **at least** $M$, the regular $g=3$
line can be dropped while retaining the overrides. It only breaks a cost
tie with the empty word to give the exact score. Thus for large $\ell$
one needs at most the empty word in rows 2 and 3, also `23` in row 5,
and the two strict bonus words in rows 6 and 7. In row 7, `33` can
replace `24` at the same score and price. For each fixed $\ell\bmod d$,
the index residue is $\ell$ for the empty word and row 5's `23`,
$\ell-1$ for the single bonus in rows 6 and 7, and $\ell+1$ for the
double bonus, all modulo $d$.

## The case $`H<M`$

Now use $R=\lfloor p/d\rfloor$ and $g=M-H$.
Rows 2 and 3 are infeasible. Row 5 works only for $r=0$, $R\ge1$,
$g=1$, with `23` and $\ell=0$.
In rows 6 and 7, $g=2$ is possible precisely for $r=0$ and $R\ge2$,
using `2334` or `2444` respectively and $\ell=0$. Higher $g$ is
impossible. For $g=1$ use `SHORT` below with $\ell=0$, except that
$r=0,R=1$ uses $\ell=1$.

## Proof by inverting the forward thresholds

Write the integer cost allowance as $(d-1)s+L$ with $0\le L\le d-2$.
Its maximum score is $B_U$ plus the bonus of the
[forward menu](integer-menu.md) at $U=p-ds,L,s$.
Indeed a word with $a=s-m$ has $n=U+md$ and needs
$h\le L+(d-1)m$. The maximal allowance needed is at most
$\lfloor(d-1)p/d\rfloor$, since $d(i-1)\le(d-1)i$ for every digit.

In both cases above $`B_{N+d}<M`$ if one sets $N=r$ in the second case.
For $s\le R-2$ the score is at most $`B_{N+d}-(N+d)+3<M`$ for $d\ge5$.
Rows 2 and 3 have zero bonus. For $`s>R`$ either the baseline already
works more cheaply, or $`U<0`$. Hence it suffices to check $s=R-1$
when nonnegative, followed by $s=R$, using the smallest successful $L$.

When $H\ge M$ the first test needs bonus $g$ at $U=N+d$.
At $m=0$ the positive bonuses cost $L=3$ in row 5 and
$L=d-3,d-2$ in rows 6 and 7. Inspecting the forward cells $U\ge d+1$
with $m\le R-1$ and $g\le N$ gives exactly the four overrides.
If this test fails, the baseline has optimal cost. A nonempty tie with
the exact target must have $h=m(d-1)$ and
$g=z_I-(m-1)N-d\binom m2$ at $s=R$. In the original list this allows
$m=1,g=3$ or $m=2,g=7-N$ in rows 6 and 7. When $`N>g`$ and the
first test failed, the latter also forces $g=3,N=4$. The regular
$g=3$ tie rule therefore suffices. For $`H<M`$ the same two forward
cells are $U=r+d$ with required bonus $g+r$, then $U=r$ with
required bonus $g$. Their first successful slack gives the short table.

## Reference implementation

~~~python
from math import isqrt

# Rows indexed by r, columns by min(p//d, 2). Blank means infeasible.
SHORT = {
    6: [("", "23", "22233"), ("", "223", "22333"),
        ("", "233", "22334"), ("", "234", "23334"),
        ("", "2233", "2233"), ("23", "2234", "223334")],
    7: [("", "24", "22244"), ("", "224", "33333"),
        ("", "333", "22444"), ("", "244", "33335"),
        ("", "335", "24444"), ("", "2244", "2244"),
        ("24", "24", "224444")],
}


def inverse_word(d, p, M):
    """Return (digits, count of 1/Q) or None for an infeasible index."""
    R, r = divmod(p, d)
    H = d*R*(R-1)//2 + R*r
    if M > H:
        g = M-H
        if d == 5 and g == 1 and r == 0 and R:
            return "23", 0
        if d not in (6, 7):
            return None
        if g == 2 and r == 0 and R >= 2:
            return ("2334" if d == 6 else "2444"), 0
        if g != 1:
            return None
        word = SHORT[d][r][min(R, 2)]
        return (word, int(r == 0 and R == 1)) if word else None

    z = (d + isqrt((2*p-d)**2 - 8*d*M))//2
    N = z - (z-p) % d
    R = (p-N)//d
    g = M - d*R*(R-1)//2 - (R-1)*N
    if d == 5 and g == 1:
        return "23", N
    if d in (6, 7):
        if R >= 3:
            if N == g == 1:
                return ("2223334" if d == 6 else "2224444"), 0
            if N == g == 2:
                return ("2233334" if d == 6 else "3333335"), 0
            if N == 10-d and g == 3:
                return ("22233334" if d == 6 else "2244444"), 0
        if d == 6 and R >= 2 and N == g == 3:
            return "222333", 0
        if g == 1:
            return ("23" if d == 6 else "24"), N+1
        if g == 2:
            return ("223" if d == 6 else "224"), N-1
        if g == 3 and N > 3:
            return ("233" if d == 6 else "333"), N-2
    return "", N
~~~
