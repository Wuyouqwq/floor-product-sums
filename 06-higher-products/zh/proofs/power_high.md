# 幂矩交点的三至五次抽样，最大取值和均值一起移动

[幂矩预算和交点变分](power_tail.md) · [负向倾斜与矩比较](power_low.md) · [二点分布的全部幂次](power_binomial.md)

## 1　排除的情形

**命题。** 若 $`k\in\{3,4,5\}`$，$`2\le p\le4`$，则不存在满足[幂矩交点变分式 (35)](power_tail.md)的额外极大者。这里允许任意支撑。命题使用的是沿幂次也达到最坏值的必要条件，单独使用时不能将它视为一个固定幂次的完备判据。

我们采用[负向倾斜稿](power_low.md)第 1 至 4 节的记号和式 (1) 至 (7)，在两个地方保留更精确的信息。其一，从对数矩的差额得到最大支撑点 $`A`$ 的上界。其二，用这个上界确定一对移动的展开点，减小双样本积分的误差。下文的数值核验覆盖方差差额的整个闭区间，包括差额趋于零的端点。

写 $`q=p-1,\ t=1/k`$，一次命中候选的低、高值及高值概率为 $`a,H,r`$。对应的交点参数满足
```math
 \begin{gathered}
 R=1+T,\quad z=R^{-q},\quad g=1-t+tz,\quad m=kr=z/g,\\
 a=(1+tT)^{-1},\quad H=aR,\quad L=H-a,\quad
 d=1-a=tL,\quad B=H-1=(1-t)L,\\
 v=a^q/g,\qquad P_*=1-(1-r)^k=v^k,\qquad \omega=P_*/m .
 \end{gathered}                                                    \tag{1}
```
反设存在上述极大者。以 $`\mu`$ 表示其单项分布，以 $`W`$ 表示单项，令
```math
 d\nu=W^q\,d\mu/v,\quad \mathbb E_\nu W=1,\quad
 \mathcal L=\mathbb E_\nu W\log W,\quad V=\operatorname{Var}_\nu W,\quad
 \delta=1-V/V_* .
```
星号表示一次命中候选的相应量。$`V_*=Bd=t(1-t)L^2`$，$`0<\delta<1`$。写
```math
 f(w)=\frac{w\log w}{w-1},\qquad F_0=f[H,a]=\mathcal L_*/V_* ,
```
方括号表示通常的差商，重复节点用导数延拓。在 $`x>y`$ 上取概率测度 $`d\Pi=(x-y)^2\,d\nu(x)d\nu(y)/V`$。由负向倾斜稿的式 (3)、(7)，令 $`u=Ls`$，$`N_u=e^{-ds}\mathbb E_\mu e^{-s(W-1)}`$，得到
```math
 \begin{aligned}
 0&\ge\mathbb E_\Pi f[x,y]
  +\pi\int_0^\infty e^{-u}N_u^{-k}
       \left(\frac{\mathbb E_\Pi G_u(x,y)}{N_u}-1\right)du,\\
 G_u(x,y)&=v y x^{-q} K_u(x,y),\\
 K_u(x,y)&=\frac1L\int_0^u
   \exp\left(-\frac{x-a}{L}j-\frac{y-a}{L}(u-j)\right)dj,\\
 \pi&=k\eta/L=B F_0\frac{1-P_*}{H\omega-1}>0 .
 \end{aligned}                                                     \tag{2}
```
末式用 $`h_*=(1-P_*)m/[P_*(H-m)]`$。在一次命中候选上，$`\Pi`$ 集中于 $`(H,a)`$，式 (2) 取等。

## 2　一个更精确的支撑上界

令
```math
 E=\frac{1-z-zqT/R}{qT+z-1},\qquad
 C=a\,\frac{T-\log R-E(R\log R-T)}{1-E}.
```
则有
```math
 \boxed{\quad
 \mathcal L_*-\mathcal L\ge C\frac{V_*-V}{L^2},\qquad
 A\le X:=H(1-\theta\delta)^{1/p},\qquad
 \theta=\left(1-\frac1{H\omega}\right)\frac C{L^2F_0}.
 \quad}                                                            \tag{3}
```

为证第一式，沿用负向倾斜稿第 3 节的余项 $`\mathcal R_\phi`$，即从 $`\phi`$ 减去 $`1,w^q,w^p`$ 的线性组合，使其在 $`a`$ 有二重零点，在 $`H`$ 有零点。取 $`\phi=w^p\log w`$、$`\psi=w^{p+1}`$，则
```math
 \mathcal R_\phi-\frac{\mathcal R'_\phi(H)}{\mathcal R'_\psi(H)}
                        \mathcal R_\psi\le0\qquad(0\le w\le H).
```
事实上，在坐标 $`w^q`$ 中取二阶导数，再除以 $`w^p`$ 的二阶导数后，得到 $`\log w`$ 加一个仿射函数。这是 $`w`$ 的严格凹函数。由 $`a,H`$ 两处的二重零点和 Rolle 定理，它在两点之间有两个零点，区间外为负。故原差在 $`a`$ 的两侧为负，不能再有其他零点，连续延拓到 0 仍成立。

比值可在 $`j=(w-a)/L`$ 坐标下计算。把余项先除以 $`w^q`$，插值空间成为 $`1,j,(1+Tj)^{-q}`$ 的张成空间。减去 0 处切线后，第三个函数为
```math
 D(j)=(1+Tj)^{-q}-1+qTj,\qquad D'(1)/D(1)=1+E .
```
$`\phi/w^q`$ 和 $`\psi/w^q`$ 减去切线后分别为 $`a[(1+Tj)\log(1+Tj)-Tj]`$ 与 $`L^2j^2`$。各自再减去相应倍数的 $`D`$ 令其在 1 处为零，所得导数之比恰为 $`C/L^2`$。取期望即得 (3) 第一式。第二式由负向倾斜稿式 (2) 和 $`(1-v/H^p)(1-h_*)=1-1/(H\omega)`$ 给出。

还需要负向倾斜稿式 (5)、(6) 的等价写法
```math
 \begin{aligned}
 N_u&\ge n_u:=g_u+\delta j_u,\qquad g_u=1-r+r e^{-u},\quad j_u\ge0,\\
 j_u&=j_0D_0(u)+j_1D_1(u)+j_2D_2(u),\\
 D_0(u)&=u,\quad D_1(u)=u-1+e^{-u},\quad D_2(u)=u-2+(u+2)e^{-u},\\
 (j_0,j_1,j_2)&=\frac{t(1-t)}{g(1-E)}
   \left((1-z)E-\frac{zqT}R,\ z\left(E-1+\frac{qT}R\right),\ z\right).
 \end{aligned}                                                     \tag{4}
```
也可在刚才的插值空间里对 $`e^{-uj}(1+Tj)^{-q}`$ 减去切线与 $`D`$ 的倍数，在 1 处取负导数。所得量为 $`Eu-z(1+E+qT/R)(1-e^{-u})+zu e^{-u}`$，乘 $`t(1-t)/[g(1-E)]`$ 后即是 $`j_u`$。

## 3　随方差差额移动展开点

定义
```math
 b=1-\frac{V}{X-1},\qquad c=L-a,\qquad
 D_*=\frac{k\eta\,v}{X^q(1-r)^{k+1}(X+c)} .
```
由负向倾斜稿式 (7)，$`\mathbb E_\Pi y\le1-V/(A-1)\le b`$。下列标量条件留到第 5 节一并核验，
```math
 \begin{gathered}
 0<\theta<1,\qquad X>1,\qquad a\le b\le1,\\
 -f[X,b,b]>\frac{D_*}{b+c},\qquad
 f[X,X,b,b]>\frac{D_*}{(b+c)^2},\\
 \frac{vb}{X^q(X-a)(1-r)}<\frac{k}{k+1},\qquad
 \frac{m}{T(1-r)}<\frac{k}{k+2}.
 \end{gathered}                                                     \tag{5}
```

在 (2) 中把 $`x`$ 换成 $`X`$ 只会减小右端。事实上，$`K_u`$ 对 $`x`$ 非增，且
```math
 f[x,y]=\int_0^\infty\frac{t\,dt}{(1+t)(x+t)(y+t)}.
```
这个积分同时给出 $`(-1)^{j-1}`$ 乘 $`j`$ 阶差商为正，对各节点递减。因 $`y\le X`$，
```math
 f[X,y]\ge f[X,b]+f[X,b,b](y-b)+f[X,X,b,b](y-b)^2 .
```
对 $`K=K_u(X,b)`$，以 $`K'`$ 表示关于第二个参数的导数，指数函数的切线给出
```math
 y K_u(X,y)\ge bK+(K+bK')(y-b)+K'(y-b)^2 .
```
这里 $`K'<0`$ 对 $`u>0`$ 成立。利用 $`N_u\ge1-r`$ 和
```math
 \int_0^\infty e^{-u}K\,du=\frac{L}{(X+c)(b+c)},\qquad
 \int_0^\infty e^{-u}(-K')\,du=\frac{L}{(X+c)(b+c)^2},
```
可知代回 (2) 后，$`\mathbb E_\Pi(y-b)`$ 的系数至多为 $`f[X,b,b]+D_* /(b+c)<0`$，而 $`\mathbb E_\Pi[(y-b)^2]`$ 的系数至少为 $`f[X,X,b,b]-D_* /(b+c)^2>0`$。因此可在 (2) 中把 $`(x,y)`$ 直接换成 $`(X,b)`$。

最后 $`K_u(X,b)\le1/(X-a)`$，故 $`G_u(X,b)/n_u<k/(k+1)`$。函数 $`N^{-k}(G_u(X,b)/N-1)`$ 在 $`N\ge n_u`$ 上递增，故也可把 $`N_u`$ 换成 $`n_u`$。得到
```math
 0\ge f[X,b]+\pi\int_0^\infty e^{-u}n_u^{-k}
                  \left(\frac{G_u(X,b)}{n_u}-1\right)du .
 \tag{6}
```
当 $`\delta=0`$ 时 $`X=H,\ b=a`$，此式右端恰为零。下面将证明只要 $`\delta>0`$，右端就严格为正。

## 4　先除去零因子，再划分区间

记
```math
 \alpha=\frac{H-X}{\delta},\qquad
 \beta=\frac{b-a}{\delta}=d\,\frac{B-\alpha}{X-1},\qquad
 \xi=\frac{\alpha}{L},\qquad \psi=\frac{\beta}{L}.
```
令 $`w_0=m/T,\ w=vb/(X^q L)`$，并置
```math
 \zeta=\frac{(1-\theta\delta)^{-q/p}-1}{\delta},\qquad
 \dot w=\frac{w-w_0}{\delta}
        =w_0\left[\frac\beta a(1+\delta\zeta)+\zeta\right].
```
所有商在 $`\delta=0`$ 按连续性延拓。则
```math
 \begin{aligned}
 G^0_u&=G_u(H,a)=w_0(1-e^{-u}),\\
 \frac{G_u(X,b)-G^0_u}{\delta}&=\dot w(1-e^{-u})+w\,h(u),\\
 h(u)&=\int_0^u e^{-s}
 \frac{\exp(\delta[\xi s-\psi(u-s)])-1}{\delta}\,ds.
 \end{aligned}
```
再写
```math
 T_i(g,n)=\sum_{j=1}^i g^{-j} n^{j-i-1}
        =i\int_0^1((1-x)g+xn)^{-i-1}dx .
```
在 (6) 中减去 $`\delta=0`$ 时的等式，除以 $`\delta`$，其右端变成
```math
 \begin{aligned}
 Q={}&\alpha(-f[X,H,b])-\beta(-f[H,b,a])+\pi J,\\
 J={}&\int_0^\infty e^{-u}\left\{
  j_u[T_k-G^0_u T_{k+1}]+
  n_u^{-k-1}[\dot w(1-e^{-u})+w\,h(u)]\right\}du ,
 \end{aligned}                                                     \tag{7}
```
其中 $`T_i`$ 取在 $`(g_u,n_u)`$。因此只须证明 $`Q>0`$。式 (5) 的末项保证 $`T_k-G^0_u T_{k+1}`$ 为正，且在 $`g,n\ge1-r`$ 上随两个变量分别递减。直接比较积分表示的被积函数及导数即可。

### 4.1　怎样给每一段积分作下界

固定 $`k`$ 和 $`(q,\delta)`$ 一个闭矩形。对 $`[0,16]`$ 取长度为 $`1/6`$ 的小段 $`I`$。记 $`[f]=\int_I e^{-u}f(u)\,du`$，下标 $`-,+`$ 表示包含所需范围的下、上端点，允许取外侧舍入值。

* $`D_i`$ 在正半轴非负递增。用端点和 (4) 得 $`j_u,g_u,n_u,G^0_u`$ 的界。由 (7) 的单调性，第一项的积分下界可用 $`[j]_- [T_k(g_+,n_+)-G^0_+T_{k+1}(g_+,n_+)]`$。$`[j]_-`$ 直接用 $`\sum_i j_i[D_i]`$ 取下界，再与 0 取最大值。计算 $`T_i`$ 时使用 $`T_{i+1}=(T_i+n^{-i-1})/g`$，同一个 $`T_k`$ 在差值中的系数 $`1-G^0_+/g_+`$ 为正。
* $`h`$ 随 $`\xi,\delta`$ 增加，随 $`\psi`$ 减小，因为指数函数的割线斜率递增。故把 $`\xi,\psi,\delta`$ 换成 $`\xi_-,\psi_+,\delta_-`$ 得下界 $`h_0`$。又 $`h_0\ge-\psi_+ D_1`$。取 $`l\le n_u^{-k-1}\le h_1`$，第二项的积分下界为
```math
 l\left(\dot w_- [1-e^{-u}]+w_- [h_0]\right)
       -(w_+h_1-w_-l)\psi_+[D_1].
```
实际上，只要在 $`w n_u^{-k-1}`$ 中先取出 $`w_-l`$，再用 $`-\psi_+D_1`$ 估计余项。
* 当 $`u\ge16`$ 时只需保留 $`h`$ 的负部。用 $`D_1(u)\le u`$，损失至多 $`17e^{-16}w_+\psi_+/(1-r_+)^{k+1}`$。

所有小段上的积分均可直接算出。置 $`z'=e^{-u}`$，则 $`D_0,D_1,D_2,1-z'`$ 在 $`[u,\infty)`$ 上乘 $`e^{-s}`$ 后的积分依次为
```math
 z'(u+1),\quad z'u+(z')^2/2,\quad
 z'(u-1)+(z')^2(2u+5)/4,\quad z'-(z')^2/2 .
```
对 $`[h_0]`$，若 $`\delta_-=0`$，取 $`\xi_-([D_1]-[D_2])-\psi_+[D_1]`$。否则令 $`x=1+\psi_+\delta_-,\ y=2-\xi_-\delta_-`$，并记 $`Z(c)=\int_I e^{-cu}\,du`$。则
```math
 [h_0]=\frac1{\delta_-}
       \left[\frac{Z(x)-Z(y)}{y-x}-[1-e^{-u}]\right].
```
程序检验 $`y-x`$ 有正下界。相邻两段的 $`Z(c)`$ 只差因子 $`e^{-c/6}`$，无需重复计算指数。

## 5　有理区间证书

对每个 $`k`$，下面的证书都把 $`q\in[1,3]`$ 分成 265 个闭区间，在 $`\delta\in[0,1]`$ 上自动二分。每一个成功的矩形都同时满足 (5) 及 $`Q>10^{-6}`$。实际输出如下，最后一列为各矩形中 $`10^6Q`$ 的最小下界向下取整。

| $`k`$ | 幂次段数 | 成功的闭矩形数 | 最小下界取整 |
|---:|---:|---:|---:|
| 3 | 265 | 1502 | 6 |
| 4 | 265 | 1415 | 20603 |
| 5 | 265 | 1886 | 34664 |

**参数端点。** 由[幂矩稿](power_tail.md)第 11.3、12.1 节，固定 $`k`$ 时交点的 $`r`$ 随 $`p`$ 递减，$`m<0.35`$。故 $`z`$ 也递减。程序在 $`q=3`$ 验证 $`T>1`$。在任一 $`T\ge1`$ 的交点上，$`P_+/P_-`$ 对 $`q`$ 的对数偏导为
```math
 k\log(1+T/k)-(m/P_*)\log(1+T)>0.
```
这是因为 $`m/P_*\le1/(1-m/2)`$，而 $`k\log(1+T/k)/\log(1+T)\ge3\log(4/3)/\log2>1/0.825`$。该比值对 $`k,T`$ 都递增，对 $`T`$ 可比较分子分母的导数比。由于交点处对 $`T`$ 的偏导严格为正，向左延拓便知 $`T`$ 对 $`q`$ 递减且一直大于 1。因此只需包住两个端点的 $`T`$。程序中的浮点二分只猜端点位置，之后重新用有理区间检验严格异号。

**舍入。** 除以 $`S=10^{28}`$ 得实际值。除开猜根，所有决定证书是否通过的计算均为整数运算。区间类 `I` 的乘、除、非负整数幂均向外舍入。对数用 $`y=(x-1)/(x+1)`$ 展开到 $`2y^{257}/257`$，$`|y|\le3/4`$。余项小于 $`1/S`$，每层乘加向下舍入，误差按至多 $`0.57`$ 的比率累积。具体地，$`y`$ 和 $`y^2`$ 的绝对误差至多 $`1/S,3/S`$，内层和小于 3，故每一层新增误差至多 $`11/S`$。最后给出 $`10^4/S`$ 的双侧余量。指数先将参数除以 64，绝对值至多 $`1/4`$，取 25 次 Taylor 多项式后再作 64 次幂。求幂前的余项小于 $`1/S`$，逐层误差由 $`1/4`$ 的公比控制，保留 $`30/S`$ 的双侧余量即可。`sec` 中两个割线商分别是 $`[1-(1-wD)^P]/D`$ 和 $`[(1-wD)^{-P}-1]/D`$，在使用的 $`0<P<1`$ 下都随 $`w,P,D`$ 递增。

以下程序可直接用 Python 运行，无外部依赖。

```python
from functools import lru_cache

S=10**28
class I:
    def __init__(self,l,r=None): self.l,self.r=l,l if r is None else r
    def __neg__(a): return I(-a.r,-a.l)
    def __add__(a,b):
        b=ic(b)
        return I(a.l+b.l,a.r+b.r)
    __radd__=__add__
    def __sub__(a,b): return a+(-b)
    def __rsub__(a,b): return b+(-a)
    def __mul__(a,b):
        b=ic(b)
        if min(a.l,b.l)>=0: return I(a.l*b.l//S,up(a.r*b.r,S))
        y=a.l*b.l,a.l*b.r,a.r*b.l,a.r*b.r
        return I(min(y)//S,up(max(y),S))
    __rmul__=__mul__
    def __truediv__(a,b):
        b=ic(b)
        assert b.l>0
        return a*I(S*S//b.r,up(S*S,b.l))
    def __rtruediv__(a,b): return ic(b)/a
    def __pow__(a,n):
        assert n>=0 and a.l>=0
        if n==0: return ic(1)
        d=S**(n-1)
        return I(a.l**n//d,up(a.r**n,d))

def ic(x): return x if type(x)==I else I(x*S)
def up(a,b): return -(-a//b)
def box(a,b):
    assert a.l<=b.r
    return I(a.l,b.r)
def lg0(x):
    assert S<=7*x and x<=7*S
    y=(x-S)*S//(x+S)
    z=y*y//S
    a=0
    for j in range(128,-1,-1): a=S//(2*j+1)+z*a//S
    c=2*y*a//S
    return I(c-10000,c+10000)
def lg(x): return box(lg0(x.l),lg0(x.r))
def ex0(x):
    assert abs(x)<=16*S
    t=x//64
    y=S
    for i in range(25,0,-1): y=S+y*t//(i*S)
    return I(y-30,y+30)**64
def ex(x): return box(ex0(x.l),ex0(x.r))

@lru_cache(None)
def ff(X):
    x=I(X)
    if X==S: return ic(1),ic(1)/2
    h=lg0(X)
    z=abs(X-S)
    return x*h*(1 if X>S else -1)/I(z),(x-1-h)/(I(z)**2)
def fd(X,Y):
    if X==Y: return ff(X)[1]
    if X<Y: X,Y=Y,X
    return (ff(X)[0]-ff(Y)[0])/I(X-Y)
def neg(X,Y,Z):
    x,y,z=sorted((X,Y,Z))
    return (fd(x,y)-fd(y,z))/I(z-x)
def R2(X,Y):
    return (fd(X,X)+fd(Y,Y)-2*fd(X,Y))/(I(X-Y)**2)

@lru_cache(None)
def root(k,Q):
    q=Q/S
    l,h=1.,4.
    for i in range(52):
        x=(l+h)/2
        z=(1+x)**(-q)
        g=(k-1+z)/k
        if (g**k-((k-1)/k)**k)*(1+x/k)**(q*k)>1: h=x
        else: l=x
    N=int(x*S)
    a,b=I(N-10**16),I(N+10**16)
    assert S<a.l<b.l<4*S
    out=[]
    for x in (a,b):
        z=ex(-I(Q)*lg(1+x))
        g=(k-1+z)/k
        out.append((g**k-(ic(k-1)/k)**k)*ex(k*I(Q)*lg(1+x/k)))
    assert out[0].r<S<out[1].l
    return box(a,b),ex(-I(Q)*lg(1+box(a,b)))

def prepare(k,q):
    t=ic(1)/k
    l,zl=root(k,q.r)
    h,zh=root(k,q.l)
    T,z=box(l,h),box(zl,zh)
    R=1+T
    g=1-t+t*z
    m=z/g
    r=m/k
    a=1/(1+t*T)
    H=k-(k-1)*a
    L=H-a
    ratio=sum((1-r)**i for i in range(k))/k
    F=box(fd(H.r,a.r),fd(H.l,a.l))
    d=1-a
    pi=(H-1)*F*(1-m*ratio)/(H*ratio-1)
    qt=q*T
    E=(1-z-z*qt/R)/(qt+z-1)
    C=a*(T-lg(R)-E*(R*lg(R)-T))/(1-E)
    theta=(1-1/(H*ratio))*C/(L**2*F)
    c=t*(1-t)/(g*(1-E))
    j0=c*((1-z)*E-z*qt/R)
    j1=c*z*(E-1+qt/R)
    j2=c*z
    assert (k+2)*(m/T).r < k*(S-r.r) and pi.l>0
    return a,H,L,m,r,d,pi,theta,j0,j1,j2,m/T

def sec(N,P,D,minus):
    if not D: return I(N)*I(P)
    b=I(D)
    y=I(P)*lg(1-I(N)*b)
    return (1-ex(y))/b if minus else (ex(-y)-1)/b
def bounds(q,w,delta,minus):
    return box(sec(w.l,q.l,delta.l,minus),sec(w.r,q.r,delta.r,minus))

@lru_cache(None)
def setup(N):
    e=ex(-ic(1)/N)
    def val(i):
        u=ic(i)/N
        z=e**i
        D=[u,u-1+z,u-2+(u+2)*z]
        Y=[z*(u+1),z*u+z*z/2,z*(u-1)+z*z*(2*u+5)/4,z-z*z/2]
        return z,D,Y
    cells=[]
    z,D,Y=val(0)
    for i in range(1,16*N+1):
        w,F,G=val(i)
        cells.append((S-z.r,S-w.l,[(max(x.l,0),y.r,(a-b).l,(a-b).r)
                    for x,y,a,b in zip(D,F,Y,G)],Y[3]-G[3]))
        z,D,Y=w,F,G
    return cells,z.r

def integrate(k,N,delta,r,j,w0,w,dw,xi,psi):
    # scaled integer lower bound
    cells,e16=setup(N)
    u,b=delta.l,delta.r
    den=S-((xi.l+psi.r)*u//S)
    assert den>S//10
    if u:
        x=1+I(psi.r)*I(u)
        y=2-I(xi.l)*I(u)
        rx,ry=ex(-x/N),ex(-y/N)
        ix=((1-rx)/x).l
        iy=((1-ry)/y).r
    val=0
    S2=S*S
    for a,c,R,Z in cells:
        jl=ju=J=0
        for h,(l,z,L,U) in zip(j,R):
            jl+=h.l*(l if h.l>=0 else z)
            ju+=h.r*(z if h.r>=0 else l)
            J+=h.l*(L if h.l>=0 else U)
        jl=max(0,jl//S)
        ju=max(0,up(ju,S))
        J=max(0,J//S)
        g0=S-up(r.r*c,S)
        g1=S-r.l*a//S
        b0=g0+u*jl//S
        b1=g1+up(b*ju,S)
        p=S2//g1
        t=S2//b1
        T=0
        tm=S
        for j1 in range(k):
            T=(T+tm)*p//S
            tm=tm*t//S
        T=T*t//S
        low=tm*t//S
        high=up(S**(k+2),b0**(k+1))
        # T_{k+1}=(T_k+b1^{-k-1})/g1
        T-=up(up(w0.r*c,S)*(T+up(S**(k+2),b1**(k+1))),g1)
        assert T>0
        val+=J*T//S
        if u:
            H=(max(0,ix-iy)*S*S//den-Z.r*S)//u
            ix=ix*rx.l//S
            iy=up(iy*ry.r,S)
        else:
            # integral of 1-(1+s)exp(-s) against exp(-s)
            L2,U2=R[2][2:]
            L1,U1=R[1][2:]
            H=(xi.l*(L1-U2)-psi.r*U1)//S
        B=dw.l*max(0,Z.l)//S+w.l*H//S
        val+=low*B//S
        val-=up((w.r*high-w.l*low)*psi.r*R[1][3],S**3)
    return val-up(w.r*psi.r*17*e16*S**(k-1),(S-r.r)**(k+1))

def check(k,q,delta,data,N):
    a,H,L,m,r,d,pi,theta,j0,j1,j2,w0=data
    if not 0<theta.l<=theta.r<6*S//7: return -10
    alpha=H*bounds(1/(1+q),theta,delta,True)
    A=H-alpha*delta
    if A.l<=S: return -10
    beta=d*(H-1-alpha)/(A-1)
    b=a+delta*beta
    b.r=min(b.r,S)
    c=L-a
    if alpha.l<=0 or beta.l<=0 or b.l<=0 or b.l>b.r or A.l<=b.r: return -10
    p=1-1/(1+q)
    rise=bounds(p,theta,delta,False)
    ratio=1+delta*rise
    w=w0*b/a*ratio
    dw=w0*(beta/a*ratio+rise)
    if ((k+1)*w*L).r>=(k*(1-r)*(A-a)).l: return -20
    C=pi*L*m*ratio/(1-r)**(k+1)/(A+c)
    f1=neg(A.r,b.r,b.r)
    f2=R2(A.r,b.r)
    if (f1*(b+c)-C).l<=0: return -30
    if (f2*(b+c)**2-C).l<=0: return -40
    f=alpha*neg(A.r,H.r,b.r)-beta*neg(H.l,b.l,a.l)
    J=integrate(k,N,delta,r,(j0,j1,j2),w0,w,dw,alpha/L,beta/L)
    return (f+pi*I(J)).l

def certify(k,q,data,l,r):
    h=check(k,q,I(l,r),data,6)
    if h>S//1000000: return 1,h
    assert r-l>S//512,(k,q.l/S,l/S,r/S,h)
    u=(l+r)//2
    n,x=certify(k,q,data,l,u)
    m,y=certify(k,q,data,u,r)
    return n+m,min(x,y)

for k in (3,4,5):
    n,total,bound,old=0,0,S,1000
    for stop,step in [(1050,1),(1100,2),(1200,2),(1400,5),(1800,10),(3000,20)]:
        for j in range(old,stop,step):
            q=I(j*S//1000,(j+step)*S//1000)
            z,y=certify(k,q,prepare(k,q),0,S)
            n+=1
            total+=z
            bound=min(bound,y)
        old=stop
    print(k,n,total,bound*10**6//S)
```

这样 (6) 的右端必严格为正，产生矛盾，命题得证。与[负向倾斜稿](power_low.md)的其余参数范围合并，就排除了 $`k\ge3,\ p\ge2`$ 的全部额外驻点。结合[幂矩稿](power_tail.md)的交点变分和传播结论，整个范围内的最优分布只能是团或一次命中候选。
