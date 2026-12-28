# No irrational three-row ties from row size one thousand

**Theorem.** Let $C(k)=\binom{k}{2}$, $`C(k)<M\le C(k+1)`$, $k\ge1000$,
and $`0<kc\le1.91`$. Use the analytic representatives selected by
[the first-index rule](switch-thousand.md). If $c$ is irrational,
no three distinct labels have equal prices, even above the lower
envelope.

We use a real conjugate for triples of integer prices. All other
triples involve a fixed tail, so only a sparse set of targets needs
a finite check below [the previous cutoff](irrational-small.md).
The proof concerns the price formulas and does not assume any
classification of the original minimizers.

## 1. A derivative gap at an integer crossing

Include the pure-ones price among the integer rows. For each such
row write $\pi_i$ for its selected index, $n_i$ for its length and
$`W_i=i n_i-\pi_i`$. Use $`\pi_1=n_1=k+1`$ for pure ones.
Use normalized prices $T_i$ and the notation
$`L,x_i,g_i,u_i`$ of [the comparison proof](switch-thousand.md),
with derivatives in $c$. At any tie of labels $`h<d`$,
```math
T_h(0)\ge T_d(0).
```
Indeed the higher label crosses strictly upwards and cannot have
crossed earlier. For two integer rows with $h\ge5$ this gives
```math
x_h-x_d\ge(\sqrt d-\sqrt h)/2\gt .098
```
by comparing the intercepts $\pi_i/\sqrt i$. We claim in this case
```math
g_du_d-g_hu_h\lt 1.4t,\qquad t=\sqrt{k/1000}.
```

Put $A=\sqrt{2Lx_h}$. The index bounds give $`x_d>-.0031`$,
$`13t<A<30t`$, and
```math
A^2-(2Lx_d+x_d^2+6)\gt 188t^2 .
```
Thus the square root in (5) of the comparison proof is less than
$A-3t$, by dividing the difference of squares by at most $2A$.
For the lower row its argument with just labels $1,h$ applies
since $`x_h>.094`$. Indeed one can take the largest $\ell\equiv \pi_h\bmod h$ within distance $`\sqrt{h(2Lx_h+x_h^2)}`$ of $h/2$.
It satisfies $`\ell>\sqrt h A-h/2`$, so the winning saving
$W_h$ is at least $(h-1)\ell$. Consequently
```math
g_du_d-g_hu_h
\le1.003\frac{d-1}{d}(A-3t+\sqrt d/2)
       -\frac{h-1}{h}(A-\sqrt h/2).
```
Dividing by $t$ and substituting $A/t=30$, $t=1$ gives upper
bounds $.486,1.245,.371$ for $(h,d)=(5,6),(5,7),(6,7)$.

For an integer row put
```math
G_i(s)=\frac{(\pi_i-n_i s)^2}{k^2(i-s)},\qquad
D_i(s)=\frac{G_i(c)-G_i(s)}{s-c},\qquad y_i=\frac{W_i}{k(i-c)} .
```
At $s=c$ take the continuous value. Here $`G_i(c)=(1-c)T_i(c)^2/k^2`$
and direct division gives
```math
D_i(c)=(n_i/k)^2-y_i^2,\qquad
D_i(s)=D_i(c)-y_i^2\frac{s-c}{i-s},\qquad
0\le y_i\lt .0261\sqrt i .                                      \tag{1}
```
The last bound uses $`y_i=(1-c/i)\sqrt i\,u_i/k`$ and the integer
estimates in the comparison proof. For $`i>1`$ we have $`W_i>0`$,
since a partition consisting only of main labels can replace one
of them by $i$ unit labels with unchanged score and greater length.

At the common price $`T=T_d(c)=T_h(c)>k`$,
```math
\begin{aligned}
D_h(c)-D_d(c)&=2(1-c)T(T_d'-T_h')/k^2,\\
T_d'-T_h'&\ge\frac{d-h}{2dh}k-g_du_d+g_hu_h .
\end{aligned}
```
For $h\le3$ use $(d-h)/(2dh)\ge1/15$ among integer labels,
$`g_du_d<.0261k`$ and $`g_hu_h\ge0`$. For $h\ge5$ use the improved
bound above and $t/k\le1/1000$. Since $`2(1-c)>1.996`$, we obtain
```math
D_h(c)-D_d(c)\gt
\begin{cases}
.080 & h\le3,\\
.030 & (h,d)=(5,6),\\
.0209 & (h,d)=(5,7),(6,7).
\end{cases}                                                   \tag{2}
```
In particular $`n_h>n_d`$ by (1).

## 2. Three integer rows

Suppose $`i<j<l`$ tie at an irrational $c$. First consider the
outer difference $`G_i-G_l`$. It has negative derivative at $c$
by (2). If $`i>1`$, it tends to $+\infty$ as $s\to i^-$, giving
a second root in $(c,i)$. It also tends to $+\infty$ as
$s\to l^+$ and to $-\infty$ as $s\to+\infty$, giving a root
above $l$. After clearing denominators the degree is at most
three, so this exhausts its roots. For $i=1$, cancel $1-s$
first. The degree is at most two, with the roots $c$ and one
above $l$.

Thus $c$ is algebraic and any other conjugate $s$ is real, lies
in one of the indicated intervals and gives the same three equal
squared prices. In particular $`D_i(s)=D_j(s)=D_l(s)`$.

* If $`c<s<i`$, the decrease of $D_j$ from its value at $c$ is
  less than $`6(.0261)^2\cdot5<.0205`$, since $j\le6$ and
  $`(s-c)/(j-s)<i/(j-i)\le5`$. But $`D_l(s)\le D_l(c)`$,
  contradicting (2).
* If $`s>l`$, the increase of $D_j$ is less than
  $`6(.0261)^2\cdot7<.029`$ since $`(s-c)/(s-j)<l/(l-j)\le7`$.
  Here $i\le5$, $j\le6$, so $`D_i(s)\ge D_i(c)>D_j(c)+.030`$,
  again impossible.

## 3. Triples containing a fixed tail

We need only $`1000\le k<10000`$ by
[the earlier theorem](irrational-small.md). If label 1 uses $T,V$
or label 4 occurs, then $M=C(k)+1$ or $C(k)+2$. Otherwise every
fixed tail comes from one of the positive-offset cells of
[the seven-row table](../seven-rows.md) at $p=p_d-1$, where
$p_d$ is the first baseline index. Hence $M=H_d(p)+g$ with
$1\le g\le3$. In the code, `cells` gives the selection for each
such gain in increasing order, indexed first by the label and
then by the residue. Missing gains use the next index.
`I` means the integer test, `B` and `D` denote the one- and
two-low reciprocal tails, and `+` marks the additional low of
an $E$ tail. The starting point of `first` is a lower bound on
$p_d$ by $H_d(p)\le(p-d/2)^2/(2d)$.

For every marked target we use the [original prices](row-ties.md),
with the chosen multiplicities held fixed. Write such a price as
$(\sqrt L+\sqrt R)/\sqrt D$, where $L,D,R$ now denote polynomials
in $s$ with integer coefficients. The denominators are positive
throughout the interval. At zero, the sum $v$ of the floors of
the two terms multiplied by $10^7$ gives the scaled intercept in
$`[v,v+2)`$. This permits rejecting triples whose intercepts cannot
be weakly decreasing in label order.

Every remaining triple contains at least one row with $R=0$,
as checked below. Write its squared price as $a/b$. For a
second row put $H=aD-b(L+R)$. At a tie the polynomial
```math
\begin{cases}
H & R=0,\\
H^2-4b^2LR & R\ne0
\end{cases}
```
must vanish. The two polynomials from the other rows must therefore have $c$
as a common root. The check uses ordinary polynomial division
with integer scaling and removal of the coefficient gcd at each
step. No factoring or numerical algebraic root tests are needed.

Run the following block in this directory with Python 3.9 or later
and assertions enabled. It uses [longest.py](longest.py) for the
integer lengths. Of 60,571 triples, 60,552 give a constant gcd and
19 give $(s-5)^2$, excluding every tie in the stated interval
for these triples.

~~~python
from itertools import combinations
from math import gcd, isqrt
from longest import longest

# Coefficients in ascending order
def add(*args):
    out = [0]*max(map(len,args))
    for a in args:
        for i,v in enumerate(a):
            out[i] += v
    return out

def mul(*args):
    out = [1]
    for a in args:
        if type(a)==int:
            a = [a]
        t = [0]*(len(out)+len(a)-1)
        for i,v in enumerate(out):
            for j,w in enumerate(a):
                t[i+j] += v*w
        out = t
    return out

def sq(a):
    return mul(a,a)

def primitive(a):
    while a and a[-1]==0:
        a.pop()
    if not a:
        return []
    g = gcd(*a)*(1 if a[-1]>0 else -1)
    return [v//g for v in a]

def pgcd(a,b):
    a,b = primitive(a),primitive(b)
    while b:
        while len(a)>=len(b):
            c = [0]*(len(a)-len(b)) + mul(-a[-1],b)
            a = primitive(add(mul(b[-1],a),c))
        a,b = b,a
    return a

def equation(base,other):
    a,b,z = base
    assert z==[0]
    l,d,r = other
    h = add(mul(a,d),mul(-1,b,add(l,r)))
    return h if r==[0] else add(sq(h),mul(-4,b,b,l,r))

# Each entry is indexed by g-1 at the preceding index.
cells = {
    2: ('A3 A6 A6','A5 A4'),
    3: ('B4 G','B3','B2'),
    5: ('I D7','B5 E3+','B4 D5 E4','B3 D4','B2 E3 E4+'),
    6: ('I I','I D7','I D6','I D5','I D4','I D3'),
    7: ('I I','I','I','I','I','I','I')
}

def H(d,p):
    q,r = divmod(p,d)
    return q*(p+r-d)//2

def first(d,M):
    p = (d+isqrt(8*d*M))//2
    while H(d,p)<M:
        p += 1
    return p

def marks():
    A,B = 1000*999//2,10000*9999//2
    for k in range(1000,10000):
        for j in (1,2):
            yield k*(k-1)//2+j
    for d in (2,3,5,6):
        for p in range(first(d,A+1)-1,first(d,B)):
            for g,w in enumerate(cells[d][p%d].split(),1):
                M = H(d,p)+g
                if w!='I' and A<M<=B:
                    yield M

def rows(M):
    k = (1+isqrt(8*M-7))//2
    j = M-k*(k-1)//2
    yield 1,k,('T' if j==1 else 'V' if j==2 else 'P')
    for d in range(2,8):
        if d==4:
            if j<=2:
                yield 4,2*k+1,('B' if j==1 else 'D')+str(j+(1 if k%2 else 3))
            continue
        p = first(d,M)-1
        g = M-H(d,p)
        cell = cells[d][p%d].split()
        if g<=len(cell):
            yield d,p,cell[g-1]
        else:
            yield d,p+1,'I'

# Return L,D,R for (sqrt(L)+sqrt(R))/sqrt(D).
u = [[i,-1] for i in range(8)]
def formula(M,d,p,w):
    x,y = u[d],u[5]
    if w=='P':
        return mul((p+1)**2,x),[1],[0]
    if w=='I':
        n = sum(longest(d,p,M)[0])
        return sq([p,-n]),x,[0]
    if w[0] in 'BD':
        h = u[d-1]
        a,j = int(w[1]),1+(w[0]=='D')
        m,r = divmod(p-(d-1)*a-j,d)
        assert r==0
        z = add(mul(m,x,h),mul(a,h,h),mul(j,x,u[1]))
        return sq(z),mul(x,h,h),[0]
    if w=='G':
        m,r = divmod(p-9,3)
        assert r==0
        D = mul(u[1],u[2],u[3])
        z = add(mul(u[2],x),mul(2,u[1],x),mul(u[1],u[2]))
        return mul(m*m,x,D),D,sq(z)
    if w[0]=='E':
        a,b = int(w[1]),int('+' in w)
        m,r = divmod(p-3*a-2*b,5)
        assert r==0
        return sq(add(mul(m,y),mul(b,u[2]))),y,mul(a*a,y,u[2])
    if w=='T':
        m,a,b,v = p-5,2,1,u[3]
    elif w=='V':
        m,a,b,v = p-8,4,0,u[3]
    else:
        a = int(w[1])
        b = int(a<=4)
        m,r = divmod(p-3*a-b,2)
        assert r==0
        v = u[2]
    return mul(m*m,x,y),y,sq(add(mul(a,y),mul(b,v)))

count = poles = 0
for M in sorted(set(marks())):
    V = []
    for d,p,w in rows(M):
        L,D,R = formula(M,d,p,w)
        v = sum(isqrt(t[0]*10**14//D[0]) for t in (L,R))
        V.append((v,w,(L,D,R)))
    for a,b,c in combinations(V,3):
        if a[0]+2<=b[0] or b[0]+2<=c[0]:
            continue
        if all(t[1] in ('P','I') for t in (a,b,c)):
            continue
        x,y,z = sorted((t[2] for t in (a,b,c)),key=lambda t:t[2]!=[0])
        g = pgcd(equation(x,y),equation(x,z))
        assert g in ([1],[25,-10,1])
        count += 1
        poles += g!=[1]
assert (count,poles)==(60571,19)
print(count,poles)
~~~
