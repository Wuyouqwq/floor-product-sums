# The thirtieth family at the 34 test budgets

Use the [34 targets](forced.md), with the same normalized prices
and family convention. The test budget for a target is the least sum
at which its score is reached or exceeded. Put $\bar c=347/10^8$.
Define $c_{30}=c^\dagger$ as the unique root in $`(0,\bar c]`$ of
```math
\begin{aligned}
P(c)={}&(29086-14662c)^2(5-c)^2(6-c)\\
       &-(251892-92375c+8399c^2)^2(2-c).
\end{aligned}
```
In particular
```math
3.4639896\cdot10^{-6}\lt c_{30}\lt 3.4639897\cdot10^{-6}.
```

**Theorem.** For $`0<c<c_{30}`$ the minimum number of two-multiplicity
families for all budgets with $k\ge10000$ is **30**. Adding $k\le8$
and the test budget for 213 gives **36**. In particular every cover
of all budgets needs at least 36 families in this range.

On the 34 test budgets alone the minimum is $`29+[c<c_{30}]`$ for
$`0<c\le\bar c`$. Only the target with the row-6 fixed tail changes
its winning label. The count of 29 at and above the switch concerns
these tests only.

## 1. One comparison left open

Repeat the proof in [forced.md](forced.md) with $\bar c$ in place of
$c_0$. All 32 bounded-row tests satisfy $`ck\le30000\bar c<0.105`$.
The allowance $100c$ in (1) there still suffices since
```math
S_0\bar c+30(2-\bar c)/(1-\bar c)^2\lt 61 .
```
The support comparison still holds since $`8192\bar c<1`$. The
two stable targets use $k=\lceil4/c\rceil$ as before.

In the Python block of Section 3 set `c = F(347,10**8)` and replace
only the assertion `assert (a+1)**2>j*L**2` by

~~~python
if (d,j,B) != (6,2,211470054):
    assert (a+1)**2>j*L**2
~~~

All other assertions pass, including the score test at the preceding
index for this pair. The integer group counts remain $1,1,2,12,7$.
Thus the old strict separations hold on the entire enlarged interval,
except for the one comparison treated next.

## 2. The crossing

The exceptional target is
```math
B=H_6(50378)+2=211470054=C(20566)+159 .
```
At residue 2 the integer bonus is at most one. The fixed tail with
six highs and two lows gives the unique row-6 choice, with price
```math
Y=8391 Q_6+6a_5/Q_6+2Q_6/a_5 .
```
It scores exactly $B$. For row 2,
$H_2(29085)=211469764$ and $H_2(29086)=211484306$.
The first qualifying index is therefore $p=29086$. With $\ell$ unit
labels the score is $`[p(p-2)-\ell(\ell-2)]/4`$. At $\ell=238,240$
the excess over $B$ is $210,-28$ respectively. Hence the unique
longest qualifying partition has 14424 main entries and 238 unit
labels, with price
```math
R=14424 Q_2+238/Q_2 .
```

By the [selection and slope bounds](switch-small.md), $Y-R$ is
strictly increasing in $kc$ with $k=20566$. Substituting
$a_i=(i-c)/(1-c)$ gives
```math
P(c)=(1-c)(2-c)(5-c)^2(6-c)(R^2-Y^2).
```
The bracket above follows by exact substitution, for example by
appending these lines to the modified block.

~~~python
def poly(t):
    return ((29086-14662*t)**2*(5-t)**2*(6-t)
            -(251892-92375*t+8399*t*t)**2*(2-t))
assert poly(F(34639896,10**13)) > 0 > poly(F(34639897,10**13))
~~~

This proves existence and uniqueness of the switch. At equality
both lists minimize the cost of reaching $B$. Only the row-2 list
maximizes the score at this budget, since it scores $B+210$ and
every maximizer must also minimize the cost of reaching $B$.

## 3. Counting the families

The other tests still force nineteen integer families, eight
fixed-tail families and two stable families by Section 4 of
[the separation proof](forced.md). Below $c_{30}$ the row-6 test
forces one more, and the [thirty-family cover](../ten-thousand.md)
applies throughout $k\ge10000$. At and above $c_{30}$ through
$\bar c$ the row-2 reciprocal family already supplies $R$.
For these 34 budgets one may therefore omit the family with fixed
part $`(l_6,l_6)`$ and free values $`Q_6,h_6`$ from the
[original thirty](two-multiplicities.md).

Finally the [five small tests](small-families.md) and the
[unique list at 213](../tailopt/small-shift-continuation.md)
remain disjoint from the forced large-budget supports. As in the
original proof they require six additional families and those
six suffice on the stated enlarged domain.
