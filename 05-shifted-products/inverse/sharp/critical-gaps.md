# Long gaps between runs of early changes

Let $0\lt h\lt1/3$ be fixed. Mark every target $M\gt66$ whose
[first change of label](early-switches.md) occurs by $h/M$.

**Separation theorem.** For every $\epsilon\gt0$, if one maximal
run ends at $M$ and the next begins at $N$, then
```math
                    N-M\gt M^{1-\epsilon}
```
for all sufficiently large $M$. Within a run the picture is
quite different.

* Below $1/8$ every sufficiently late run is a singleton or a pair.
  A pair requires the same $A_6$ correction at both targets.
* At $1/8$ every sufficiently late run of at least three targets
  is a whole interval of the ordinary price $p/\sqrt7$ from
  [one recurrence](critical.md#4-one-recurrence-and-four-fractional-parts).
  Its first change is $7\to3$ throughout.
* For $1/8\lt h\lt1/3$ every sufficiently late run of length
  at least three is again a whole interval at one ordinary price.
  The [five equations](critical.md#2-why-five-equations-appear)
  specify the possibilities.

The cutoff is ineffective. At $1/3$ two different tests can have
**exactly the same initial price difference**. Section 3 exhibits
a 427-digit example. It does not decide whether the separation
theorem itself fails at $1/3$.

## 1. Encoding a near equality

At a marked target use the higher and lower labels at the first
switch, with their zero-shift prices. Write $t=\sqrt{2M}$. By
[the strip bound](critical-count.md#2-which-indices-could-meet)
the difference is $O_h(1/t)$. Each price is
$p/\sqrt i+\gamma$ where $i\in\{1,2,3,5,6,7\}$ and
$p=\sqrt i\,t+O(1)$. For label 4 use base $i=1$, index $k$
and offsets $2/3,5/6$. Label 1 at these two positions cannot
participate for large $M$ since label 4 is cheaper by a fixed
amount at zero, and all prices move by only $O_h(1/t)$ here.
The bases in a pair are therefore distinct.

A fixed correction in base $i$ requires
$M=H_i(p)+O(1)$, including $H_1(k)=C(k)$. Its price is then
$t+\sqrt i/2+\gamma+O(1/t)$. Here are the constants
$\sqrt i/2+\gamma$, rounded to six places.

| Base | Corrections | Constants in order |
|:---:|:---|:---|
| 1 | two positions of label 4 | 1.166667, 1.333333 |
| 2 | $A_3,A_4,A_5,A_6$ | 1.238670, 1.353418, 1.280845, 1.395593 |
| 3 | $B,G$ | 1.154701, 1.385349 |
| 5 | $B,D,E_3,E_4$ | 1.229837, 1.341641, 1.335752, 1.408325 |
| 6 | $D$ | 1.388044 |

These differ by more than $0.002$, so **at most one** member
of the pair is a fixed correction for large targets. This also
follows by direct comparison of the
[exact offsets](critical-count.md#2-which-indices-could-meet).
Order the two bases as $i\gt j$, irrespective of which wins.
Write the near equality as
```math
 p/\sqrt i-q/\sqrt j+\beta=O_h(1/t),\qquad
 \beta=\gamma_i-\gamma_j .                                    \tag{1}
```

## 2. What can recur nearby?

Suppose infinitely many pairs of marked targets $M\lt N$ satisfy
$N-M\le M^{1-\epsilon}$. Decrease $\epsilon$ to at most $1/2$
if necessary. Pass to a subsequence with fixed bases and
corrections for each. Write $r,s$ and $u,v$ for the second
pair's bases and indices, and $\beta'$ for its offset.
Use [Schmidt's Subspace Theorem, statement 10.1.2](https://pub.math.leidenuniv.nl/~evertsejh/Subspace.pdf#page=3)
on the integer vector $(p,q,u,v,1)$ and the five forms
```math
 \begin{gathered}
 p,\quad p/\sqrt i-q/\sqrt j+\beta\cdot1,\quad
 u/\sqrt r-v/\sqrt s+\beta'\cdot1,\quad
 u/\sqrt r-p/\sqrt i,\quad 1 .
 \end{gathered}
```
They are independent. Their product is $O_h(t^{-2\epsilon})$
since $|\sqrt{2N}-t|=O(t^{1-2\epsilon})$. One fixed proper
rational subspace therefore contains an infinite subsequence.

**All four bases distinct.** Divide a nonzero rational relation
by $t$. Independence of the four square roots eliminates every
coefficient except the constant, which must then also vanish.

**One shared base.** Reorder and change signs in (1) if necessary
to put $r=i$. The limiting relation now forces $u-p$ to be
constant. Eliminate $u$ using that constant. Apply the theorem
again to $p$, the two adjusted small forms and 1 on $(p,q,v,1)$.
Their product is $O_h(1/t)$. The three remaining bases are
distinct, giving the previous contradiction.

**Both bases shared.** Now $r=i,\ s=j$. The rational relation
must be a nontrivial relation between $u-p$, $v-q$ and 1.
If $|u-p|$ were unbounded on this subsequence, subtraction of
(1) at the two targets would give
$(v-q)/(u-p)\to\sqrt{j/i}$ along a further subsequence,
impossible for this rational relation. Hence both differences
are bounded. Pass to constant differences $a=u-p,\ b=v-q$.
It follows that
```math
                 \beta-\beta'=a/\sqrt i-b/\sqrt j .             \tag{2}
```

The remaining check is finite. In the radical expansion of
$\beta-\beta'$ only $\sqrt i,\sqrt j$ may occur. Their
coefficients times $i,j$ must be integers. Distinct correction
choices can coincide modulo (2) only in the following two groups.
Here $I,I$ means two digit prices.

| Bases | Tests equivalent to $I,I$ |
|:---:|:---|
| $5,2$ | $E_3,E_4$ in base 5 or $A_3,A_4,A_5,A_6$ in base 2 |
| $6,3$ | $G$ in base 3 |

Here is the exact check in `05-shifted-products/inverse`.

~~~python
from itertools import combinations
from early import _offsets, ROOT, F

D = _offsets()
D[1] = {'first': ROOT[1]*F(2,3), 'second': ROOT[1]*F(5,6)}
del D[4]
collisions = {}
for j,i in combinations(sorted(D),2):
    opts = [('II',0*ROOT[1])]
    for k,sign in ((i,1),(j,-1)):
        opts += [(str(k)+w,x*sign) for w,x in D[k].items() if w != 'I']
    for (a,x),(b,y) in combinations(opts,2):
        z = (x-y).terms
        if all(k in (i,j) and (k*v).denominator == 1 for k,v in z.items()):
            collisions.setdefault((i,j), set()).update((a,b))
assert collisions == {(5,2): {'II','5E3','5E4','2A3','2A4','2A5','2A6'},
                      (6,3): {'II','3G'}}
~~~

All these possibilities are excluded when $h\lt1/3$.
Indeed absorb the two integral shifts into the indices to
write the zero-price difference as $P/\sqrt i-Q/\sqrt j$.
These bases are the actual labels in both groups, so the higher
one wins first. Thus $\Delta'=iQ^2-jP^2$ is positive and bounded.
At shifts $c=O_h(1/M)$ the original price of label $l$ changes
by $-tc/(2l)+O_h(c\sqrt t)$. This follows from the
[digit length bound](../roots.md#2-no-lengths-until-the-squared-prices-are-close)
or from the main entries and bounded correction. Rationalizing
the initial difference and equating the prices gives
```math
 M\tau_1(M)=\frac{\Delta'}{2(i-j)}+O_h(t^{-1/2}).
```
For $5,2$ the value $\Delta'=1$ is impossible modulo 5, and for
$6,3$ the positive integer $\Delta'$ is divisible by 3. The
respective lower limits are $1/3$ and $1/2$.

We are left with identical tests and $\beta=\beta'$. Equation
(2) then forces $a=b=0$. A fixed correction covers one position
or two consecutive ones, the latter only for $A_6$.
For two digit tests the [threshold analysis](critical.md#3-what-happens-at-equality)
gives either a whole ordinary interval or at most its last
target throughout $h\lt1/3$. Thus the two marked targets belong
to the same run. Taking successive distinct runs in the
contradiction argument proves the separation theorem.

At $h=1/8$ a sufficiently large ordinary interval from $7,3$
cannot contain a change to another first successor. Indeed the
same argument applies to two close comparisons **at the same
target**, using (1) for the first switch and for the $7,3$
comparison at $h/M$. The cases of three or four distinct bases
are already impossible. Label 7 has no correction and the
competing test of label 3 is fixed by the selected index.
This proves the assertion about the first successor.

## 3. A repeated difference at one third

Start at $(p,q)=(3,2)$ and apply
$(p,q)\mapsto(19p+30q,12p+19q)$ **135 times**.
Then $5q^2-2p^2=2$ and $p\equiv2\pmod5$.
Look at the two targets
```math
 B=H_5(p),\qquad N=H_5(p+9)+2,\qquad
 N-B=\frac{9(p+3)}5 .
```
Both targets have 427 digits. The difference has 214 digits.
The following are the two competing prices at zero.

| Target | Label 5 | Label 2 |
|:---:|:---:|:---:|
| $B$ | $p/\sqrt5$ | $q/\sqrt2$ |
| $N$ | $p/\sqrt5+3\sqrt2$ | $q/\sqrt2+3\sqrt2$ |

At $N$ the first price comes from $E_{3,1}$ at index $p+9$.
The other index increases by six. **Both prices translate
by the same amount.** Nevertheless one target ends a long run
and the other is isolated.

The following exact comparisons verify this at $h=1/3$.
They check the label at zero and at $1/(3M)$ for each target.
The [quadratic cuts](critical-count.md#two-quadratic-cuts)
verify the preceding interval of length 213 digits using the
digit pair alone. The comparisons outside the interval and at
the neighbors of $N$ include all corrections.

~~~python
from early import F, H, _domain, _hit, _lattice, _merge
from compact import solve
from curves import minimum, tests

p,q = 3,2
for _ in range(135):
    p,q = 19*p+30*q, 12*p+19*q
assert 5*q*q-2*p*p == 2 and p % 5 == 2
B,N = H(5,p), H(5,p+9)+2
A = solve(B).first
assert 5*(N-B) == 9*(p+3)
assert [len(str(m)) for m in (B,N,N-B,B-A+1)] == [427,427,214,213]
for M,x,y in [(B,(5,p,'I'),(2,q,'I')),
              (N,(5,p+9,'E3+'),(2,q+6,'I'))]:
    z = tests(M)
    assert minimum(z,F(0))[:3] == x
    assert minimum(z,F(1,3*M))[:3] == y
for d,i in ((5,p),(2,q)):
    l,r = _domain(d,i,'I')
    assert l <= A <= B <= r
assert _merge(_lattice(5,p,2,q,A,B,F(1,3))) == [(A,B)]
assert not any(_hit(M,F(1,3)) for M in (A-1,B+1,N-1,N+1))
~~~

[First long run](critical.md) · [Counting algorithm](critical-count.md) · [Path theorem](all-paths.md)
