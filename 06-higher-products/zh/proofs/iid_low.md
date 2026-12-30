# 有限个独立同分布变量的交点，小正跳端的唯一性

[交点与接触条件](iid_small.md) · [无穷可分模型的双向倾斜](id_tilt.md)

## 1　定理

沿用[交点稿](iid_small.md)的记号。令 $`n\ge3`$，$`C=C_n`$ 为该稿式 (1) 两条候选曲线相等的参数，$`c=C/n`$。单项 $`X`$ 均值为零、方差为 $`c`$，$`S_j`$ 是 $`j`$ 份独立同分布的 $`X`$ 之和。写
```math
 p=\Pr(S_n\ge C),\qquad F(x)=\Pr(S_{n-1}\ge C-x).
```
假设 $`p\ge(1+c)^{-n}`$，并有 $`h>0`$ 满足
```math
 F(x)\le p[1+h(x(2+x)-c)]\quad(x\in\mathbb R),\qquad
 F(x)=p[1+h(x(2+x)-c)]\quad(x\in\operatorname{supp} X).              \tag{1}
```
极大者一定有此性质。支撑包含在 $`[-1,A]`$，其中 $`A`$ 是最大值，且 $`h\le1/(1+c)`$。

**定理。** 在上述假设下，若
```math
 A\le A_0,\qquad
 A_0=\begin{cases}
 1.23,&n=3,\\
 1.02,&n=4,\\
 0.62+c,&n\ge5 ,
 \end{cases}                                                        \tag{2}
```
则必为负跳候选，
```math
 \Pr(X=-1)=\frac c{1+c},\qquad
 \Pr(X=c)=\frac1{1+c},\qquad p=(1+c)^{-n}.
```
允许任意支撑。下面的数值环节只验证两个确定的单变量积分与一个共同上界的严格比较，所有 $`n\ge5`$ 用同一组参数区间。

## 2　将负跳候选的较大值平移到零

令
```math
 q=\frac1{1+c},\qquad a=1-q,\qquad H=(1+c)h,\qquad
 Y=q(X-c),\qquad B=q(A_0-c),\qquad R=(1+c)^n-1.
```
则 $`0<H\le1`$，$`-1\le Y\le B`$，$`\mathbb E Y=-a`$，$`\mathbb E Y^2=a`$。各项通过的条件变为和非负。记 $`P`$ 为 $`Y`$ 的分布，$`U`$ 为 $`n-1`$ 份 $`Y`$ 的和，则
```math
 \Pr(U\ge-x)=p[1-H+H(1+x)^2/q]\qquad(x\in\operatorname{supp}P).
```
取三个概率测度
```math
 \begin{aligned}
 d\nu(x,y)&=\mathbf1_{\{x>y\}}\frac{(x-y)^2}{qa}\,dP(x)dP(y),\\
 d\eta(x)&=\frac{1+x}{q}\,dP(x),\qquad
 d\omega(x)=\frac{x^2}{\gamma}\,d\eta(x),\qquad
 \gamma=\mathbb E_\eta x^2.
 \end{aligned}                                                       \tag{3}
```
这里 $`\nu`$ 的总质量为 1，因为 $`\operatorname{Var}Y=qa`$。$`\eta`$ 的均值为零，且在 $`-1`$ 处无质量。若 $`\gamma=0`$，则 $`\eta=\delta_0`$，原分布 $`P`$ 只取 $`-1,0`$，已是结论。以下反设 $`\gamma>0`$，因此 $`\omega`$ 也有定义。置
```math
   \delta=\gamma/a,\qquad Z=\frac{\mathbb E_\omega(1+x)}{1+B}\in[0,1].
```
$`\delta`$ 衡量离开负跳候选的程度。后面两边积分都将减去负跳候选的贡献，剩余量除以 $`\delta`$，所得界直到 $`\delta`$ 趋于零也有效。

记 $`\langle\cdot\rangle`$ 为在 $`\nu`$ 下积分。对 $`s\in\mathbb R`$ 写
```math
 \begin{aligned}
 M(s)&=\mathbb E e^{sY},\qquad L(s)=M(s)^{-n},\\
 k_s(x,y)&=\frac{e^{sx}-e^{sy}}{x-y},\qquad
 b_s(x,y)=(2+x+y)e^{sy},\\
 D_s&=M(s)-q\langle k_s\rangle .
 \end{aligned}
```
对称展开可得
```math
 qa\langle k_s\rangle=M'(s)+aM(s),\qquad
 L'(s)=naM(s)^{-n-1}D_s.                                            \tag{4}
```
另有一个把有限样本中的二点差商变回三阶矩的恒等式，
```math
 \boxed{\quad \langle b_s\rangle-D_s
       =\delta M(s)+\langle(1+y)^2 k_s\rangle .\quad}                  \tag{5}
```
为验证，先由 $`\mathbb E Y=-a`$、$`\mathbb E Y^2=a`$ 展开得
$`\langle e^{sy}-(1+y)k_s\rangle=-M'(s)/a=D_s`$。于是左端减去 $`\langle(1+y)^2k_s\rangle`$，等于
```math
 \big\langle (1+x+y)e^{sy}-y(1+y)k_s\big\rangle
 =\left\langle\frac{x(1+x)e^{sy}-y(1+y)e^{sx}}{x-y}\right\rangle .
```
把差商按 (3) 展开，分子积分变为 $`\mathbb E[Y^2(1+Y)]M(s)-\mathbb E[Y(1+Y)]M'(s)=q\gamma M(s)`$，再除以 $`qa`$ 就是 (5)。

用 $`e^{sY}/M(s)`$ 倾斜每一项，记通过概率为 $`p(s)`$。对它求导得到 $`n`$ 倍的单项与通过指标的协方差。对该项取两个独立样本做差，得
```math
 p'(s)=n M(s)^{-n-1}\int_{x>y}
 (x-y)\mathbb E[e^{s(U+x+y)}\mathbf1_{\{-x\le U<-y\}}]dP(x)dP(y).
```
在此区间 $`U+x+y\ge y`$，事件概率由 (1) 恰为 $`pH(x-y)(2+x+y)/q`$。所以
```math
 p'(s)\ \begin{cases}
 \ge pHna M(s)^{-n-1}\langle b_s\rangle,&s\ge0,\\
 \le pHna M(s)^{-n-1}\langle b_s\rangle,&s\le0.
 \end{cases}                                                        \tag{6}
```
有界支撑保证所有微分都合法，门槛上的原子已按闭端点计入。

## 3　负向与正向的两条界

由 $`M(-s)\ge e^{as}`$ 对 $`s\ge0`$ 成立，$`p(-s)\le L(-s)\to0`$。负向用 (5) 中 $`k_s\le0`$，在 $`(-\infty,0]`$ 积分 (4)、(6)，得到
```math
 \frac1H\le 1+na\delta\int_0^\infty M(-s)^{-n}ds .                     \tag{7}
```

正向令 $`s\ge0`$，并置
```math
 v=e^{-s},\qquad w=1+cv,\qquad \beta=w^{n-1}.
```
由于 $`e^{sx}\ge1+sx+x^2(e^{-s}-1+s)`$ 在 $`x\ge-1`$ 成立，有 $`M(s)\ge q+av`$。故 $`L(s)`$ 有界，$`L(s)(w^n-1)`$ 从 $`R`$ 变到零。对其求导，将结果加到 (6) 的正向积分中，可得
```math
 \begin{aligned}
 \frac RH\ \ge\ \frac{1-p}{pH}
  &\ge R+na\int_0^\infty M(s)^{-n-1}\mathcal H_s\,ds,\\
 \mathcal H_s&=\langle b_s\rangle+(w^n-1)D_s-\beta vM(s)/q .
 \end{aligned}                                                       \tag{8}
```
这就减掉了纯负跳的贡献。可以先在有限区间上积分，(6) 的正向积分有界而全导数有有限原函数极限。

### 3.1　将 $`\mathcal H_s`$ 化为两个概率平均

令
```math
 \phi_s(x)=\frac{e^{sx}-v}{1+x},\quad
 g_s(x)=\frac{\phi_s(x)-\phi_s(0)}x,\qquad
 f_s(x)=\frac{e^{sx}-1-sx}{x^2},
```
所有端点按连续极限理解。另取
```math
 d\widehat\nu(x,y)=\mathbf1_{\{x>y\}}\frac{(x-y)^2}{\gamma}
                             d\eta(x)d\eta(y),\qquad
 J_s(x,y)=\left(\frac1{1+x}+\frac1{1+y}\right)(e^{sy}-v).
```
$`\widehat\nu`$ 是概率测度，且 $`-1<y<x`$ 几乎处处。核心化简是
```math
 \boxed{\quad
 \frac{\mathcal H_s}\delta
   =v+q\mathbb E_{\widehat\nu}J_s
       -\mathbb E_\omega\big[q(\beta-1)g_s(x)+a v\beta f_s(x)\big].
 \quad}                                                              \tag{9}
```

为证明它，记 $`E=\mathbb E_\eta e^{sx}`$、$`K=\langle k_s\rangle`$。由 (3)、(4) 得到
```math
 E=M+aK,\quad D_s=E-K,\quad
 M=v+q\mathbb E_\eta\phi_s,\qquad
 G:=K-(1-v)E=v(E-1)+\frac qa\mathbb E_\eta[x\phi_s(x)] .
```
因此 $`wD_s-vM/q=-G`$，由 (5) 有
```math
 \mathcal H_s=\delta M+\langle(1+y)^2k_s\rangle-\beta G.
```
中间一项用 (3) 换到 $`\eta`$，得到
```math
 \frac aq\langle(1+y)^2k_s\rangle
   =\mathbb E_\eta[x\phi_s(x)]-\gamma\mathbb E_\eta\phi_s
                         +\gamma\mathbb E_{\widehat\nu}J_s .
```
确实，将左边写在 $`x>y`$ 上对 $`\eta\otimes\eta`$ 的积分中，核为
$`(x-y)(1+y)(e^{sx}-e^{sy})/(1+x)`$。减去 $`(x-y)^2J_s`$ 后化为
$`(x-y)[(1+y)\phi_s(x)-(1+x)\phi_s(y)]`$，展开并用 $`\mathbb E_\eta x=0`$ 即得前两项。最后 $`E-1=\gamma\mathbb E_\omega f_s`$、$`\mathbb E_\eta[x\phi_s(x)]=\gamma\mathbb E_\omega g_s`$，代回即为 (9)。

### 3.2　只剩一个标量 $`Z`$

先看 (9) 的减项。对 $`s\ge0`$，
```math
 f_s(x)=\int_0^s(s-u)e^{ux}\,du,\qquad
 g_s(x)=\int_0^s e^{-u}\int_0^{s-u}e^{tx}\,dt\,du .
```
二者非负，随 $`s,x`$ 各自递增，关于 $`x`$ 凸，且 $`g_s\le f_s`$。故在 $`[-1,B]`$ 上用端点连线，两个平均均至多为在 $`-1,B`$ 两点按 $`1-Z,Z`$ 配置所得的平均。

再看正项。由 $`\eta`$ 的定义，
```math
 \mathbb E_\eta\frac{x^2}{1+x}\le c.
```
确实，$`\mathbb E_\eta(1+x)^{-1}=P(Y>-1)/q\le1+c`$，且 $`\mathbb E_\eta x=0`$。用带权柯西不等式可得
```math
 \begin{aligned}
 \gamma^2
  &=\big(\mathbb E_\eta[x(x-\gamma)]\big)^2
   \le c\mathbb E_\eta[(1+x)(x-\gamma)^2]
   =c\gamma[(1+B)Z-\gamma],\\
 \mathbb E_{\widehat\nu}[(1+x)(1+y)]
  &=(1+B)Z-\gamma\ \ge q(1+B)Z .
 \end{aligned}
```
第二行的等式只需按 $`\widehat\nu`$ 的定义展开。由于 $`1+x\le1+B`$，得到
$`\mathbb E_{\widehat\nu}(1+y)\ge qZ`$。这一步让正项与减项共用同一个 $`Z`$。

定义非负、递增且凸的函数
```math
 \Phi_s(u)=\left(1+\frac u{1+B}\right)\int_0^s e^{tu}\,dt\qquad(u\ge0).
```
由 $`J_s(x,y)\ge v\Phi_s(1+y)`$，对 $`\Phi_s`$ 在任意 $`d>0`$ 取切线即得
```math
 \mathbb E_{\widehat\nu}J_s\ge v\big[\Phi_s(d)+(qZ-d)\Phi_s'(d)\big] .
```
对于 $`i=0,1`$，分别令 $`x_0=-1`$、$`x_1=B`$，并写
```math
 \begin{aligned}
 K_i(s)&=\Phi_s(d)+(qi-d)\Phi_s'(d),\\
 H_i(s)&=v(1+q K_i(s))-q(\beta-1)g_s(x_i)-a v\beta f_s(x_i).
 \end{aligned}                                                       \tag{10}
```
于是 (9) 给出 $`\mathcal H_s/\delta\ge (1-Z)H_0(s)+Z H_1(s)`$。现在只须验证
```math
 \boxed{\qquad
 \int_0^\infty M(s)^{-n-1} H_i(s)\,ds
      >R\int_0^\infty M(-s)^{-n}ds\quad (i=0,1).
 \qquad}                                                             \tag{11}
```
因为它会让 (8) 的下界严格大于 (7) 乘以 $`R`$ 所给的上界，矛盾。这说明 $`\gamma=0`$ 是唯一可能。

## 4　对任意支撑一致的积分估计

以下选 $`n=3`$ 时 $`d=0.21`$，其余时 $`d=0.13`$。由[交点稿式 (14)](iid_small.md)，当 $`n\ge5`$ 时有
```math
 0<c<0.28,\qquad
 1.225+c/3<C<1.226+0.65c,\qquad R<2.408.                              \tag{12}
```
下界用 $`C=(T^2+c)/(1+T)`$ 和 $`1.8785748<T<1.987`$，上界用 $`0.784/n=0.784c/C`$。当 $`n=3,4`$ 时直接将两个有理数代入交点方程夹住 $`T`$，再由 $`c=T^2/[n(1+T)-1]`$ 得到 $`c`$ 的区间。所有情形均有 $`0<c<0.5`$ 和 $`0<B\le0.62`$。

### 4.1　截断

由 $`M(s)\ge q+av`$，$`M(s)^{-n-1}\le(1+c)^{n+1}<6`$。又有
```math
 0\le\beta-1\le e^{1.226v}-1<2.41v,\qquad
 f_s(x_i)\le f_s(0.62)<e^{0.62s}/0.62^2 .
```
第一式用 $`C-c<1.226`$ 和指数函数的凸性。在 (10) 中
$`d\Phi_s'(d)\le(1+d/(1+B))s e^{ds}`$，故
```math
 H_i(s)\ge -1.3s e^{-0.78s}-9 e^{-0.38s}.
```
从 $`s=32`$ 到无穷的左侧积分至多损失
$`6\int_{32}^\infty(1.3s e^{-0.78s}+9e^{-0.38s})ds<0.001`$。右侧因 $`na=C/(1+c)>0.8`$，同段至多 $`2.408\int_{32}^\infty e^{-0.8s}ds<0.001`$。只须在闭区间 $`[0,32]`$ 得到超过 $`0.002`$ 的严格余量。

### 4.2　矩母函数的两侧界

由 $`\mathbb E[(X+1)(A-X)]\ge0`$ 有 $`A\ge c`$。对任意 $`D\ge A`$，考虑取值为 $`D,-c/D`$ 的中心二点分布。其 $`Y`$ 坐标下的矩母函数为
```math
 M_D(s)=\frac{c e^{(D-c)qs}+D^2 e^{-c(1+1/D)qs}}{D^2+c}.
```
对 $`s\ge0`$ 有 $`M(s)\le M_D(s)`$、$`M(-s)\ge M_D(-s)`$。事实上在 $`-c/D`$ 处按值和导数、在 $`D`$ 处按值插值 $`e^{uX}`$，由二次插值余项，差的符号由 $`u^3(X+c/D)^2(X-D)`$ 决定。两分布对二次多项式给出相同的期望。对 $`n=3,4`$ 直接取 $`D=A_0`$，在每个积分小区间用 $`M_D`$ 的端点最大值和 $`M_D(-s)`$ 的左端值即可，后者随 $`s`$ 非减。

对 $`n\ge5`$，把 $`c`$ 取在 $`[\ell,b]\subset[0,0.28]`$，用 $`D=0.62+b`$。写 $`u=qs`$，则
```math
 \begin{aligned}
 M_D(\pm s)&=e^{\mp cu}(1+cG_\pm),\\
 G_\pm&=\frac{D^2 f_{\pm u}(D)+c f_{\pm u}(-c/D)}{D^2+c},\\
 G_+&\le V_+(u),\qquad G_-\ge V_-(u),\qquad
 V_\pm(u)=\frac{D^2 f_{\pm u}(D)+\ell u^2/2}{D^2+\ell}.
 \end{aligned}
```
这里 $`f_{-u}(x)=(e^{-ux}-1+ux)/x^2`$。末行先以 $`u^2/2`$ 界住第二项中的函数值，再将 $`c`$ 向下放宽为 $`\ell`$。两种 $`V_\pm`$ 都随 $`u`$ 非减。用
```math
 \frac{2x}{2+x}\le\log(1+x)\le x-\frac{x^2}{2(1+x)}\quad(x\ge0)
```
得到可直接代入的界，
```math
 \begin{aligned}
 M(s)^{-n-1}&\ge\exp\left((C+c)
              \left[u-V_+(u)+\frac{\ell V_+(u)^2}{2(1+\ell V_+(u))}\right]\right),\\
 M(-s)^{-n}&\le\exp\left(-C\left[u+\frac{2V_-(u)}{2+cV_-(u)}\right]\right).
 \end{aligned}                                                       \tag{13}
```
第一行右端方括号随单独的 $`V_+`$ 减小，第二行用单独的 $`V_-`$ 下界。因此在小区间上，$`u`$ 项用下端，$`V_+`$ 用上端，$`V_-`$ 用下端即可。

### 4.3　核与舍入

记 $`E=(e^{ds}-1)/d`$、$`W=s e^{ds}-E`$，二者随 $`s`$ 非减。直接求导即有
```math
 \begin{aligned}
 K_0(s)&=E-\left(1+\frac d{1+B}\right)W,\\
 K_1(s)&=\left(1+\frac q{1+B}\right)E+
          \left(1+\frac d{1+B}\right)(q/d-1)W .
 \end{aligned}
```
因此 $`E`$ 总是用下端，$`W`$ 在第一式用上端、第二式用下端。减项中的 $`f_s,g_s`$ 统一用 $`s`$ 和 $`x_i`$ 的上端，公式为
```math
 g_s(-1)=1-(1+s)e^{-s},\qquad
 g_s(B)=\frac{B f_s(B)+f_s(-1)}{1+B}.
```
当 $`n\ge5`$ 时只在减项中把 $`\beta`$ 放宽为 $`\exp((1.226-0.35c)v)`$，由 (12) 可行。乘 $`M(s)^{-n-1}`$ 时保留整个区间，因此 $`H_i`$ 即使为负也有正确的乘积下界。

## 5　整数证书

下面程序以 $`10^{24}`$ 为分母，在乘除和求幂时向外舍入。指数用
$`(1+x/N)^N\le e^x\le(1-x/N)^{-N}`$，其中 $`N=2^{24}`$、$`-60\le x<40`$，逐次平方，若 $`x<-60`$ 则直接放入 $`[0,10^{-24}]`$。所有比较均在整数或分数上完成。

函数 $`\mathrm{verify}`$ 的 $`n=0`$ 代表统一检查 $`n\ge5`$。按 $`s`$ 分割 $`[0,4]`$、$`[4,12]`$、$`[12,32]`$，步长分别为 $`0.005,0.02,0.08`$。每格在整条闭区间上估计，未使用数值积分误差的猜测。输出为两个左侧积分下界中较小者减右侧积分上界，再乘 $`1000`$ 向下取整。

~~~python
from functools import lru_cache
from fractions import Fraction as Rat

M=10**24
def up(x,y):
    return -(-x//y)
class I:
    def __init__(x,l,r=None):
        if r is None:
            z=Rat(l)*M
            x.l=z.numerator//z.denominator
            x.r=up(z.numerator,z.denominator)
        else:
            x.l,x.r=l,r
    def __neg__(x): return I(-x.r,-x.l)
    def __add__(x,y):
        y=iv(y)
        return I(x.l+y.l,x.r+y.r)
    __radd__=__add__
    def __sub__(x,y): return x+(-iv(y))
    def __rsub__(x,y): return iv(y)+(-x)
    def __mul__(x,y):
        y=iv(y)
        z=x.l*y.l,x.l*y.r,x.r*y.l,x.r*y.r
        return I(min(z)//M,up(max(z),M))
    __rmul__=__mul__
    def inv(x):
        assert x.l>0
        return I(M*M//x.r,up(M*M,x.l))
    def __truediv__(x,y): return x*iv(y).inv()
    def __rtruediv__(x,y): return iv(y)*x.inv()
    def __pow__(x,n):
        assert n>=1 and x.l>0
        return I(x.l**n//M**(n-1),up(x.r**n,M**(n-1)))
    def lo(x): return I(x.l,x.l)
    def hi(x): return I(x.r,x.r)
@lru_cache(None)
def number(x): return I(x)
def iv(x): return x if isinstance(x,I) else number(x)
@lru_cache(200000)
def power(x):
    if x < -60*M: return 0,1
    assert x < 40*M
    d=1<<24
    a=M+x//d
    b=up(M*M*d,M*d-x)
    for i in range(24):
        a=a*a//M
        b=up(b*b,M)
    return a,b
def exp(x): return I(power(x.l)[0],power(x.r)[1])
def max2(x,y): return I(max(x.l,y.l),max(x.r,y.r))
def f(x,t): return (exp(t*x)-1-t*x)/(x*x)
def moment(c,A,q,t):
    return (c*exp((A-c)*q*t)+(A*A)*exp(-c*(1+1/A)*q*t))/(A*A+c)

def verify(n,c):
    q=1/(1+c)
    if n:
        A=I('1.23' if n==3 else '1.02')
        R=(1+c)**n-1
        B=(A-c)*q
    else:
        A=I('.62')+c.hi()
        R=I('2.408')
        B=I('.62')*q
    a=1-q
    d=I('.21' if n==3 else '.13')
    B0=B.hi()
    J=1+d/(1+B)
    ca=c.lo()
    C=I((I('1.225')+ca/3).l,(I('1.226')+I('.65')*c).r)
    def corr(s):
        return ((A*A)*f(A,s)+ca*s*s/2)/(A*A+ca)
    def kern(t):
        w=exp(t*d)
        u=(w-1)/d
        return u,t*w-u
    P0=P1=N=0
    S=0
    for h,m in [(5,800),(20,400),(80,250)]:
        for i in range(m):
            s=I(S*M//1000,S*M//1000)
            S+=h
            t=I(S*M//1000,S*M//1000)
            y=I(exp(-t).l,exp(-s).r)
            beta=(1+c*y)**(n-1) if n else exp((I('1.226')-I('.35')*c)*y)
            u,w=kern(s)
            z=kern(t)[1]
            g=f(-1,t)
            L0=y*(1+q*(u-J*z))-q*(beta-1)*(1-(1+t)*exp(-t))-a*y*beta*g
            K=(1+q/(1+B))*u+J*(q/d-1)*w
            v=f(B0,t)
            L1=y*(1+q*K)-q*(beta-1)*(B0*v+g)/(1+B0)-a*y*beta*v
            if n:
                U=moment(c,A,q,s)
                V=moment(c,A,q,t)
                low=(max2(U,V)**(n+1)).inv()
                high=(moment(c,A,q,-s)**n).inv()
            else:
                j=s*q.lo()
                u=corr(t*q.hi())
                low=exp((C+c)*(j-u+ca*u*u/(2*(1+ca*u))))
                v=corr(-j)
                high=exp(-C*(j+2*v/(2+c*v)))
            w=I(low.l,((1+R)*(1+c)).r)
            P0+=h*(w*L0).l
            P1+=h*(w*L1).l
            N+=h*(R*high).r
    assert S==32000
    gap=(min(P0,P1)-N)//M
    assert gap>2, (n,c.l,gap)
    return gap

def bracket(n,l,r):
    def H(t):
        c=t*t/(n*(1+t)-1)
        return (1+c)**(-n)+(1-Rat(1,n)/(1+t))**n-1
    l,r=Rat(l),Rat(r)
    assert H(l)>0>H(r)
    def c(t): return I(t*t/(n*(1+t)-1))
    return I(c(l).l,c(r).r)
print(verify(3,bracket(3,'1.98601','1.98602')))
print(verify(4,bracket(4,'1.95814','1.95815')))
print(min(verify(0,I(i*M//200,(i+1)*M//200)) for i in range(56)))
~~~

输出依次为 $`97,257,38`$，第三个数已对 $`56`$ 个 $`c`$ 区间取最小值。全都大于截尾所需的 $`2`$。这就完成了 (11) 及定理的证明。
