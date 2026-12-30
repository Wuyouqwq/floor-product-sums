# Counting the scores where two or three values lose the most

We prove the frequency assertions and infinite sharpness in
[the theorem on distinct positive values](few-values.md).
Put $\mathcal D=\{1,2,3,5,6,7\}$ and
```math
(d,r)\in\{(6,2),(6,3),(6,4),(7,2)\},\quad
p=dR+r,\quad N=R+r+1,\quad M=dC(R)+Rr+3-r,\quad g=p/\sqrt d .
```
In each progression the fraction of $R$ giving the worst two-value
loss at some $c,t$ tends to
```math
\omega_d=\prod_{j\in\mathcal D,\ j\lt d}
\left(1-\frac{\sqrt{jd}-j}{2}\right).
```
For $(6,4)$ this same fraction gives the worst losses simultaneously.
We prove necessity outside shrinking boundary intervals, then show
sufficiency by ruling out competitors of arbitrary real coordinates.

## 1. The phase test

Let $\eta_j=\{\sqrt j\,g\}$, $b_j=(\sqrt{jd}-j)/2$.
At sum $g$ the reference pair in row $j$ at zero shift gives
```math
H_j(\lfloor\sqrt j\,g\rfloor)
 =g^2/2-g(\sqrt j/2+\eta_j/\sqrt j)+O(1),\qquad
M=g^2/2-g\sqrt d/2+O(1).
```
Fix $\epsilon\gt0$. Ignore a strip $|\eta_j-b_j|\le\epsilon$
for each $j\lt d$ in $\mathcal D$.

**Necessity.** If $\eta_j\lt b_j-\epsilon$ then the row $j$ pair
beats $M$ for large $R$. The same counts still do so at the shifted
price $(p-cN)/s_d$, for every $0\le c\lt1$, where $s_i=\sqrt{i-c}$.
Indeed their price is at most $\lfloor\sqrt j\,g\rfloor s_j/j$.
The ratio of $(p-cN)/s_d$ to $s_j$ is increasing, since its
logarithmic derivative has the sign of
```math
\frac{d-j}{j-c}-\frac{2(dN-p)}{p-cN},
```
positive uniformly for large $R$. Thus the exceptional winner
required in [the upper bound](few-values.md#1-the-upper-bounds-and-the-four-necessary-progressions)
cannot occur for this index.

**Sufficiency at zero.** Suppose $\eta_j\gt b_j+\epsilon$ for all
these $j$. For $j\gt d$ the coefficient already loses strictly.
In row $d$ a sum below $g$ loses a full index. Hence every reference
pair of sum below $g$ loses order $R$ points against $M$.
By [the three-point bound](../inverse/six-pairs.md) we have
$S_0(M-2)=g$ for all sufficiently large $R$. The upper bound here
uses the word in the progression table, evaluated at zero.
The same argument works at $r=0$, with the different score
$M=dC(R)+2$ and $g=R\sqrt d$, using `2334` for $d=6$ and `2444`
for $d=7$, each with $R-2$ mains. In that case $S_0(M-1)=S_0(M)=g$.

## 2. What a low number of values permits at the ordinary minimum

Here $R\ge25$ and the minimum in Section 1 equals $g$.
By the [ordinary classification](../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/reduction-to-integer-partitions.md)
every ordinary minimizer is a list of positive integer digits
$b_i$ divided by $\sqrt d$, with digit sum $p$. Digits above $d$
are allowed. For $i\ne d$ let $m_i$ be their multiplicities and
$q=\sum_{i\ne d} i m_i$. The digit $d$ occurs $(p-q)/d$ times.
Expanding the score $B$ gives
```math
\begin{aligned}
L&=p^2-dp-2dB\\
 &=\sum_{i\ne d}P(i,m_i)+
 2\sum_{\substack{i\lt j\\i,j\ne d}} (ij\bmod d)m_i m_j,\\
P(i,m)&=i(i-d)m+(i^2\bmod d)m(m-1).
\end{aligned}
```
To score at least $dC(R)+Rr+z$ one needs
$L\le r(r-d)-2dz$. For positive shifts we will start with
$z=1-r$, corresponding to $M-2$. At zero use $z=2$ for row 6
and $z=1$ for row 7, with $r=0$.

For all cases needed, after allowing for the negative minima of
all the other $P$ terms, each individual $P$ is at most 100.
Indeed the sum of negative minima is $-46$ or $-96$ in rows
6 or 7. For $i\lt d$ each quadratic coefficient is positive
and $P(i,m)\gt100$ for $m\ge20$. For $i\gt d$ use
$P(i,m)\ge i(i-d)m$. Thus $i\le15$, $m\lt20$ suffice.
The following check takes $k$ to be the bound on the number of
distinct values. An empty tail is impossible when $r\ne0$,
and at $r=0$ would give no gain.

~~~python
from itertools import combinations, product
def tails(d,r,z,k):
 def P(i,m):
  return i*(i-d)*m+(i*i%d)*m*(m-1)
 B=r*(r-d)-2*d*z
 neg=sum(min(P(i,m) for m in range(20)) for i in range(1,d))
 assert B-neg<=100
 digits=[i for i in range(1,16) if i!=d]
 ranges={i:[m for m in range(1,20) if P(i,m)<=B-neg] for i in digits}
 for size in range(1,k+1):
  for a in combinations(digits,size):
   for mult in product(*(ranges[i] for i in a)):
    pairs=list(zip(a,mult))
    q=sum(i*m for i,m in pairs)
    if q%d!=r:continue
    L=sum(P(i,m) for i,m in pairs)
    L+=2*sum(i*j%d*m*n for (i,m),(j,n) in combinations(pairs,2))
    if L<=B:yield q,L,size,sum(mult)-(q-r)//d
for d,r,z,k in ((6,2,-1,2),(6,3,-2,2),(6,4,-3,3),(7,2,-1,2),
                (6,0,2,3),(7,0,1,2)):
 for q,L,size,e in tails(d,r,z,k):
  assert q<=40 and (r*(r-d)-L)//(2*d)-z<=4
  if size<k:
   assert r>0
   if e>=r+1:assert (d,r,L,size)==(6,4,28,2)
~~~

In particular $q\le40$, so there is a main digit $d$, and the number
of distinct tail digits is strictly less than $k$. The total length is
$R+e$ in the code. In the four progressions any ordinary competitor
with at most two values has length below $N$. For $(6,4)$ with
three values, length at least $N$ forces $L=28$, hence exactly $M-2$
points. At $r=0$ there are no ordinary competitors at all satisfying
the indicated support and score bounds. Thus in row 6 three values
miss $M$ and in row 7 two values miss $M-1$. The upper bounds at zero
then force $F=M$ with the asserted sharp losses.

## 3. Why shifting cannot rescue a shorter low-support list

Use the four positive-shift progressions and set
```math
0\lt c\le 10^{-42}(g+1)^{-8},\qquad t=(p-cN)/s_d .
```
The displayed word always scores at least $M$ at sum $t$.
Suppose a competitor at sum at most $t$ scores at least $M-2$ with
at most two values, or at least $M-1$ with three values for $(6,4)$.
Discard isolated entries and record its full pair scores $h_{ij}$.
Dividing by $s_1$ meets these demands at zero with sum at most
$g(1+c)$ since $t\le g$. The [ordinary gap theorem](../inverse/stability/ordinary-gap.md)
at $M-2$ makes the ordinary minimum for this record exactly $g$.
The ordinary minimizer for the fixed record is unique, by strict
convexity of the sum of exponentials in logarithmic coordinates.
Permuting equal original entries preserves the record, so the
ordinary minimizer has at most as many distinct values.
Section 2 applies to it.

Its ordinary score exceeds the sum of demands by at most four,
by the check above. Thus at most four edges incident to main digits
have lost their full ordinary demand. On every remaining such edge
the shifted competitor has product at least the product of
$(b_i-c)/s_d$ and $(b_j-c)/s_d$, since one digit is $d$.

We can assign nonnegative weights on these remaining edges with
incident sums $b_i-c$. Indeed there are $n=(p-q)/d\ge19$ mains.
Distribute the required weight of each other digit equally among
its at least $n-4$ remaining main neighbors. Every main has remaining
requirement between $d-c-40/(n-4)$ and $d-c$. The main clique is
missing at most four edges, so every nonempty independent set has
size at most three and at least $n-5$ neighbors. The lower bound
times $n-5$ exceeds $3(d-c)$. Thus the
[independent-set criterion](../inverse/stability/infinitesimal-integers.md#1-what-may-happen-to-a-demand-graph-at-zero)
fills the remaining requirements.

Divide the competitor entries by $(b_i-c)/s_d$. The sum of the two
ratios on any weighted edge is at least two by AM–GM. Summing with
the weights bounds the competitor sum below by $(p-c\ell)/s_d$,
where $\ell$ is the length. Hence $\ell\ge N$, contradicting Section 2.
For $(6,4)$ with three values the only possible ordinary score would
be $M-2$, smaller than the demands. We conclude $F_2\le M-3$, so
$F=M$ by the upper bound. On the third progression also $F_3=M-2$.

## 4. Counting distinct scores

For fixed $d,r$ the steps of the phases in Section 1 are $\sqrt{jd}$.
These numbers for $j\lt d$ in $\mathcal D$ and 1 are linearly independent
over the rationals, by their distinct square classes.
The geometric sum for every nonzero integer frequency therefore
gives joint equidistribution. Letting $\epsilon$ decrease to zero
gives the stated fraction $\omega_d$. Each progression has
$\sqrt{2X/d}+O(1)$ terms up to $X$.

The three row 6 progressions interlace strictly for large $R$.
An intersection of a row 6 and a row 7 progression would force
the row 7 parameter to equal $\sqrt{6/7}\,R+$ a fixed constant
$+O(1/R)$, by completing the squares. Equidistribution of this
irrational rotation shows that these overlaps have density zero
in $R$. Thus we may add the four main terms. The same argument
at $r=0$ gives infinitely many examples for the two ordinary
sharp bounds.
