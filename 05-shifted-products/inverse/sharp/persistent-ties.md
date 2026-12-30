# Which large ties persist as the shift varies?

Fix the target $M$, let $0\lt c\lt1$, and count minimizing lists
for score at least $M$, up to order and zeros. Write $A$ for their
number, $E$ for the number scoring exactly $M$, and $v$ for the
largest number of distinct positive entries in any of them.
Look first on an open piece of the [price curve](../queries.md).
At a switch one takes a union, which is a different question.

**Theorem.** If $A\ge4$, $E\ge3$ or $v=5$ on an open piece,
then this is the **first** piece and $E\ge3$. The same counts
hold at every sufficiently small positive shift for that target.
There are exactly 19 possibilities below. In particular the largest
persistent counts of all lists, exact lists and lists at a right
endpoint are **9, 6, 5**, respectively. All are attained infinitely
often. Compare the [bounds at isolated switches](../ties.md).

The first large persistent tie occurs at $M=1898$.
There are four minimizers. Three score 1898 and the fourth reaches
1899, the [first simultaneous worst loss from restricting values](../../forward/first-four-values.md).

## 1. The 19 possibilities

Write $C(R)=R(R-1)/2$, $p=dR+r$ and
```math
M=dC(R)+rR+h.
```
For each line take $R\ge4$. In addition to this equation require
the ordinary minimum to be $p/\sqrt d$. This last test is essential.
The two rightmost columns give the first actual example.

| $d$ | $r$ | $h$ | $A$ | $E$ | $v$ | First $R$ | First $M$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6 | 0 | $-3$ | 8 | 6 | 4 | 73 | 15765 |
| 6 | 0 | 1 | 3 | 3 | 4 | 73 | 15769 |
| 6 | 1 | $-5$ | 5 | 4 | 4 | 128 | 48891 |
| 6 | 2 | $-1$ | 6 | 5 | 4 | 109 | 35533 |
| 6 | 3 | $-2$ | 4 | 4 | 4 | 106 | 33706 |
| 6 | 3 | $-1$ | 5 | 3 | 5 | 106 | 33707 |
| 6 | 4 | $-2$ | 4 | 3 | 4 | 25 | 1898 |
| 6 | 4 | 0 | 4 | 4 | 4 | 25 | 1900 |
| 6 | 5 | $-3$ | 3 | 3 | 4 | 71 | 15262 |
| 6 | 5 | $-2$ | 9 | 5 | 5 | 71 | 15263 |
| 6 | 5 | $-1$ | 4 | 3 | 4 | 71 | 15264 |
| 7 | 1 | 1 | 3 | 3 | 3 | 1667 | 9721945 |
| 7 | 2 | $-1$ | 7 | 6 | 4 | 310 | 335884 |
| 7 | 3 | $-2$ | 5 | 5 | 4 | 235 | 193168 |
| 7 | 4 | $-1$ | 7 | 3 | 4 | 318 | 354092 |
| 7 | 4 | 0 | 4 | 4 | 3 | 318 | 354093 |
| 7 | 5 | $-2$ | 8 | 5 | 4 | 305 | 326043 |
| 7 | 5 | 1 | 3 | 3 | 3 | 305 | 326046 |
| 7 | 6 | $-3$ | 6 | 5 | 4 | 992 | 3446701 |

**Five values.** Even allowing individual switches, there are
only two possible forms for an optimizer with five values.
Write digit $i$ for $(i-c)/\sqrt{6-c}$. Attach $R-2$ copies of
digit 6 to one of the following tails.

| $M$ | Tail | Score of this list | A score at the same sum |
|---|---|---:|---:|
| $3R^2-1$ | `122334` | $M$ | $M+1$ |
| $3R^2+2R-2$ | `1222334` | $M$ | $M+2$ |

Thus at a given target and shift at most one optimizer uses five
values. It always hits the target exactly and **never maximizes
the score at its own sum**. At a switch another price could give
an even higher score. The two displayed words remain optimal up
to and including the first switch whenever the ordinary test holds.

## 2. Proof of the table

The [open-piece and switch rule](../queries.md#scores-on-open-pieces)
exhausts the minimizers. Noninteger tests and the extra endpoint
lists cannot give one of the indicated open-piece counts or a
five-value list. Only digit labels 6 and 7 remain by the
[longest partition bounds](longest-ties.md). In particular
the smaller digit alphabets in the winning table have no five-value
word, as is also clear from the short lists of words in
[the partition routine](longest.py).

Use the cell notation of [the longest partition proof](longest-ties.md#1-a-necessary-condition-that-keeps-ties-with-extra-score).
If $U\ge13$, the table in its Section 4 gives $A\le3,E\le2$
and $v\le4$. Otherwise the winning bonus $b$ is at least
$1-U$ when the slack is zero, and positive otherwise. Since
```math
h=b-\frac{U(U-d)+r(d-r)}{2d},
```
we have $-20\le h\le2$. The upper bound uses the digit maximum.
For $R\ge32$ all these tests are independent of $R$.
Indeed the main count in a cell is $R-(U-r)/d$ before subtracting
the word's main weight, and the tests use that count and its
predecessor only up to 5. Alternatively the longest routine
uses $U$ determined by $(2r-d)^2-8dh$, with $U\le 22$ for this
range of $h$. Every surviving main multiplicity stays positive.
Checking one $R$ therefore gives the entire table.

A label 7 winner must come first by
[descent](all-paths.md). For each indicated label 6 price with
$R\ge32$, at zero the label 7 competitor costs at least
```math
\frac{7+\sqrt{56M-63}}{2\sqrt7}\gt\frac p{\sqrt6}.
```
Indeed $M\ge p(p-6)/12-5$ and
$28p(\sqrt{7/6}-1)\gt392$. Hence label 7 cannot precede this
label 6 winner, by descent. The exceptional initial label at
213 is irrelevant. Conversely, when the ordinary minimum is
$p/\sqrt d$, the [continuation theorem](../stability/infinitesimal-integers.md)
selects exactly the longest lists on this lattice for all
sufficiently small shifts. There is no ambiguity of the ordinary
label here. The ordinary offset table has distinct square classes
or a nonzero second radical at these large indices.

The following check runs in [the inverse directory](../README.md).
The largest target with $R\lt32$ in the two labels is at most
$7C(31)+6\cdot31+2=3443$. The last output contains just 1898
and 1900, both with the first price indicated. For those two
lines it supersedes the first search starting at 32.

~~~python
from curves import C, F, tests, minimum, pieces
from sharp.longest import longest

def digits(d,p,M):
    w=longest(d,p,M)
    if not w:return (0,0,0)
    def score(v):
        return sum((i*j//d)*m*(n-(i==j)) for i,m in enumerate(v,1)
                   for j,n in enumerate(v,1))//2
    return len(w),sum(score(v)==M for v in w),max(sum(m>0 for m in v) for v in w)

def big(A,E,v):
    return A>=4 or E>=3 or v>=5

def profiles(d,R):
    for r in range(d):
        p=d*R+r
        for h in range(-20,3):
            M=d*C(R)+r*R+h
            A,E,v=digits(d,p,M)
            if big(A,E,v):yield r,h,A,E,v

for d in (6,7):
    for r,h,A,E,v in profiles(d,32):
        R=32
        while True:
            M=d*C(R)+r*R+h
            x=minimum(tests(M),F(0))
            if x[:3]==(d,d*R+r,'I'):break
            R+=1
        print(d,r,h,A,E,v,R,M)

small=[]
for M in range(1,3444):
    for x in tests(M):
        d,p,w,n=x
        if w!='I' or d not in (6,7) or p>=32*d:continue
        A,E,v=digits(d,p,M)
        if big(A,E,v) and x in pieces(M)[0]:
            small.append((M,d,*divmod(p,d),A,E,v))
            assert x==pieces(M)[0][0]
print(small)
~~~

To check the five-value assertion, read off the unique such word
in each of the two lines using `longest`. At a switch one takes the
two neighboring sets and the four possible isolated additions.
None of the additions uses five values, and only the first piece
can contain a five-value list.

**A further consequence.** Every open piece with at least two
minimizers has an exact hit. For the noninteger lists the only
persistent extra list is the exact one at 4. For digit tests, the
large-$U$ word table gives the assertion at $U\ge13$. Below that
cutoff the [finite reduction](longest-ties.md#2-finite-reduction-in-all-three-parameters)
stabilizes at cell quotient 6. It therefore suffices to check
$p\le6d+12$. The digit maximum is at most $H_d(p)+2$.
Append the following check to the preceding code.

~~~python
for d in (2,3,5,6,7):
    for p in range(1,6*d+13):
        for M in range(1,(2*p-d)**2//(8*d)+3):
            A,E,_=digits(d,p,M)
            assert A<2 or E>0
~~~

## 3. A frequency for every line

For a fixed line the number of its targets up to $X$ passing the
ordinary minimum test is
```math
w_d\sqrt X+O_\epsilon(X^\epsilon),\qquad
w_d=\sqrt{2/d}\prod_{\substack{i\in\{1,2,3,5,6,7\}\\ i\lt d}}
 \left(1-\frac{\sqrt{di}-i}{2}\right).
```
Here $w_6=0.01227735455\ldots$ and $w_7=0.00105081739\ldots$.
The lines are disjoint after the ordinary test. For fixed $d$
the ordinary sum determines $p$, hence $R,r,h$, and the two
ordinary lattices have disjoint positive prices.

Indeed at $g=p/\sqrt d$ every other row $i$ has reference score
```math
g^2/2-g(\sqrt i/2+\{\sqrt i\,g\}/\sqrt i)+O(1).
```
In its own row at sums strictly below $g$ a full index is lost.
By the [three-point bound](../six-pairs.md) and feasibility at
$g$, the ordinary minimum test is therefore equivalent to
$\{\sqrt i\,g\}\gt(\sqrt{di}-i)/2$ for all lower $i$,
apart from strips of width $O(1/R)$ around the faces.
The phases have steps $\sqrt{di}$, rationally independent with 1.
Apply the [algebraic box discrepancy estimate](../../forward/24-count.md#2-an-algebraic-polytope-estimate)
on dyadic intervals of $R$, including to those strips.
Taking a smaller exponent absorbs the logarithm. This error
term need not be effective. Ordinary equidistribution suffices
for the leading term.

For example, the leading coefficients of $\sqrt X$ for
persistent $E\ge3$, persistent $A\ge4$, and five values anywhere
are respectively
```math
11w_6+8w_7=0.14345744\ldots,\quad
9w_6+6w_7=0.11680110\ldots,\quad
2w_6=0.02455471\ldots .
```
