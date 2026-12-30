# 正负两种不同幅度的泊松跳跃不能提高上包络

[无穷可分极值问题](dense_edge.md) · [单个泊松尾与双向等幅比较](id_single.md) · [完整星的相变](star_scale.md)

## 1　结论

取 $`z>0`$，记
```math
 \rho(x)=\left(\frac{\sqrt{x^2+4}-x}{2}\right)^2,\quad
 f(x)=1-e^{-\rho(x)},\quad H(z)=\max\{e^{-z^2},f(z)\}.
```
这里的 $`f`$ 定义在**整条实轴**上。过渡函数 $`W_1(d)`$ 是中心化、方差为 1 的无穷可分变量在 $`z=\sqrt{2d}`$ 处的右尾概率上确界。

**定理一。** 设 $`P_a,Q_b`$ 是独立泊松变量，均值分别为 $`a,b>0`$。对任意 $`u,v>0`$，
```math
 \boxed{\displaystyle
 \Pr\left(\frac{u(P_a-a)-v(Q_b-b)}{\sqrt{u^2a+v^2b}}\ge z\right)<H(z).}
 \tag{1}
```
因而允许某个方向消失后，这一类的最大值恰为 $`H(z)`$。等号只可能由单个负跳方向 $`b=z^2`$ 或单个正跳方向 $`a=\rho(z)`$ 给出，取决于哪条曲线较高。两条曲线在 $`z^2=1.2259690\ldots`$ 相交。特别地，当 $`d=\log 2`$，这一类的精确最大值为
```math
 1-e^{-\rho(\sqrt{2\log 2})}=0.278813525877\ldots .
```

**定理二。** 将 (1) 中的 $`(Q_b-b)/\sqrt b`$ 换成任意中心化、方差为 1、只有正跳且跳幅至多 $`1/8`$ 的无穷可分变量 $`V`$，仍有严格上界。允许 $`V`$ 另含任意高斯部分，甚至完全是高斯。两部分仍须独立。也就是说，(1) 里的负向部分还可以由任意多种较小的负跳组成，大小限制按负向部分自身的标准差衡量。

统一写成
```math
 Z=\frac{X-\theta V}{\sqrt{1+\theta^2}},\qquad
 X=\frac{P_a-a}{\sqrt a},\qquad\theta>0.
```
对 (1)，这里 $`V=(Q_b-b)/\sqrt b`$，$`\theta=v\sqrt b/(u\sqrt a)`$。由[单跳比较](id_single.md)第 2 节，两条曲线的取等与交点已知。以下只证严格上界。

## 2　条件化的两个工具

### 2.1　正跳的第一条曲线

由[全实轴单跳比较](id_single.md)式 (2)，若整数 $`k\ge1`$，则
```math
 \Pr(P_a\ge k)\le f((k-a)/\sqrt a).
```
给定 $`V`$，事件是 $`X\ge T`$，其中
```math
 T=z\sqrt{1+\theta^2}+\theta V.
 \tag{2}
```
只要 $`T>-\sqrt a`$，所需的正跳次数至少为 1，条件概率即可用 $`f(T)`$ 控制。若 $`T\le-\sqrt a`$，条件概率为 1。下文会单独处理这个跳点。

这个工具还给出一个正态比较。若 $`Q_b`$ 是泊松变量，$`j\ge0`$ 为整数，则
```math
 \Pr(Q_b\le j)\le\Phi((j+1-b)/\sqrt b).
 \tag{3}
```
这里 $`\Phi`$ 为标准正态分布函数。事实上令 $`x=(j+1-b)/\sqrt b`$，则左侧为 $`1-U_{j+1}(x)`$，其中 $`U_k`$ 是单跳稿第 2 节的正向尾函数。由该节的严格单调性及泊松中心极限定理，$`U_k(x)\downarrow1-\Phi(x)`$。

### 2.2　多种小跳也有相同的正态比较

若 $`V`$ 只有正跳，最大跳幅至多为 $`h`$，那么
```math
 \Pr(V\le t)\le\Phi(t+h)\quad(t\in\mathbb R),\qquad
 \mathbb E e^{-sV}\le e^{s^2/2}\quad(s\ge0).
 \tag{4}
```
只须先证有限个中心化泊松变量与高斯的线性组合。一般情形按[无穷可分表示](dense_edge.md)式 (20)，将方差测度用具有相同总质量、支撑仍在 $`[0,h]`$ 中的有限原子逼近即可。第一式对开半轴先取弱极限，再从右逼近闭半轴，第二式用下半连续性。第二式在有限情形只须用 $`e^{-x}\le1-x+x^2/2`$，$`x\ge0`$。

为证第一式，按各分量的方差作概率抽一种跳幅，乘一个独立的 $`[0,1]`$ 均匀数，得到 $`U`$。抽到高斯时令 $`U=0`$。这个 $`U`$ 与 $`V`$ 独立。对有界且导数有界的光滑函数 $`g`$，
```math
 \mathbb E[Vg(V)]=\mathbb E g'(V+U).
```
这直接来自高斯分部积分和泊松恒等式 $`\mathbb E[P_a G(P_a)]=a\,\mathbb E G(P_a+1)`$。令 $`\varphi`$ 为标准正态密度，对实数 $`s`$ 取
```math
 g_s(x)=
 \begin{cases}
 (1-\Phi(s))\Phi(x)/\varphi(x),&x\le s,\\
 \Phi(s)(1-\Phi(x))/\varphi(x),&x>s .
 \end{cases}
```
它连续且分段有界可导，$`g_s'(x)-xg_s(x)=\mathbf1_{\{x\le s\}}-\Phi(s)`$ 在 $`x\ne s`$ 时成立。上面的恒等式仍可用，因 $`V+U`$ 无原子，或直接在每段积分。函数 $`xg_s(x)`$ 递增。确实正半轴上 $`x(1-\Phi(x))/\varphi(x)`$ 的导数为正，用
```math
 \frac{1-\Phi(x)}{\varphi(x)}>\frac{x}{1+x^2}\qquad(x>0)
```
即可，此式由分部积分得出。负半轴对称，其余两段直接求导。故
```math
 \Pr(V+U\le s)-\Phi(s)
 =\mathbb E[Vg_s(V)-(V+U)g_s(V+U)]\le0 .
```
因 $`0\le U\le h`$，取 $`s=t+h`$ 即得 (4)。

### 2.3　零次正跳已经足够时的一个特例

在定理一中，若 $`P_a=Q_b=0`$ 也通过，且 $`b\le2`$，则对所有 $`z>0`$ 直接有严格上界 $`e^{-z^2}`$。事实上事件可写成
```math
 Q_b\le J(P_a),\qquad
 J(P_a)=b+\frac{\sqrt b}{\theta}(X-z\sqrt{1+\theta^2}).
```
此时 $`J(P_a)\ge0`$。对任意实数 $`t\ge0`$，因 $`b^j/j!\le b`$ 对 $`j\ge1`$ 成立，有 $`\Pr(Q_b\le t)\le e^{-b}(1+bt)`$。所以
```math
 \Pr(Z\ge z)\le e^{-b}(1+b\mathbb E J)
 <e^{-b}\big(1+b(b-z\sqrt b)\big)\le e^{-z^2}.
 \tag{5}
```
末步写 $`x=z/\sqrt b\in[0,1)`$，$`\delta=b-z^2`$。由 $`b\le2`$ 得 $`b/(1+x)\le1+\delta/2`$，清分母后关于 $`b`$ 仿射，在 $`b=0,2`$ 分别代入即可。因此括号至多为 $`1+\delta+\delta^2/2`$。

此后在 $`b\le2`$ 时只须处理原点不通过的情况，即 (2) 中始终 $`T>-\sqrt a`$。

## 3　负向标准差较小时，控制一次指数矩就够

设 $`0<\theta\le1`$。关键不等式是
```math
 \frac{f''(x)}{-f'(x)}
 =\frac{(1-\rho)\sqrt\rho(3+2\rho)}{(1+\rho)^2}<0.85 .
 \tag{6}
```
这里 $`\rho=\rho(x)`$。右侧最大点满足 $`3-12\rho-9\rho^2-2\rho^3=0`$，位于 $`(0.2139,0.2141)`$，代入端点作上界即得。因此 $`f(x)`$ 作为 $`e^{-Kx}`$ 的函数对 $`K\ge0.85`$ 严格凹，有切线上界
```math
 f(t)\le L_{K,u}(t):=f(u)+\frac{-f'(u)}K\big(e^{K(u-t)}-1\big).
```
若
```math
 u\le\min\{z,\sqrt2 z-K/2\},
```
由 (4) 和 $`s\mapsto z\sqrt{1+s}-Ks/2`$ 在 $`[0,1]`$ 上的凹性，$`\mathbb E L_{K,u}(T)\le f(u)`$。若 $`L_{K,u}(-h)>1`$ 且 $`\sqrt a\ge h`$，那么在 $`T\le-\sqrt a`$ 处它也严格盖过条件概率。因此只要始终至少需一次正跳，或 $`\sqrt a\ge h`$，都有
```math
 \Pr(Z\ge z)< f(u).
 \tag{7}
```
严格性来自 $`T`$ 非常数，切线仅在 $`t=u`$ 处接触 $`f`$。

对所有 $`z>0`$，用下面这组数即可。第三列是切点，第四列是刚才的 $`h`$。

| $`z`$ 区间 | $`K`$ | $`u`$ | $`h`$ | $`L_{K,u}(-h)`$ 下界 | 余下情形的概率上界 |
|---|---:|---:|---:|---:|---:|
| $`(0,0.4)`$ | 0.85 | −0.43 | 0.96 | 1.0005 | 0.771 |
| $`[0.4,0.6)`$ | 0.85 | 0.14 | 0.67 | 1.004 | 0.569 |
| $`[0.6,0.8)`$ | 0.85 | 0.42 | 0.57 | 1.0006 | 0.466 |
| $`[0.8,0.95)`$ | 0.85 | 0.70 | 0.51 | 1.002 | 0.370 |
| $`[0.95,1.03)`$ | 0.85 | 0.91 | 0.48 | 1.001 | 0.302 |
| $`[1.03,1.15)`$ | 0.85 | $`z`$ | 0.47 | 1.002 | 0.274 |
| $`[1.15,1.25)`$ | 0.95 | $`z`$ | 0.39 | 1.009 | 0.210 |
| $`[1.25,1.65)`$ | 1.03 | $`z`$ | 0.32 | 1.015 | 0.153 |
| $`[1.65,\infty)`$ | 1.35 | $`z`$ | 0 | 1.040 | 无 |

第五列只需用 $`u`$ 的最小值，因为切点向右移动时左侧切线值增加。前五行分别有 $`f(-0.43)<0.784<e^{-0.4^2}`$、$`f(0.14)<0.581<e^{-0.6^2}`$、$`f(0.42)<0.483<e^{-0.8^2}`$、 $`f(0.70)<0.396<e^{-0.95^2}`$、$`f(0.91)<0.340<e^{-1.03^2}`$，以后直接用 $`f(z)\le H(z)`$。

最后一列处理 $`\sqrt a<h`$ 且不能直接用 (7) 的情况。定理一此时有 $`b>2`$，因为 (5) 已经处理较小的 $`b`$。在 $`P_a=0`$ 时通过要求
```math
 -V\ge z\sqrt{1+1/\theta^2}+\sqrt a/\theta
 \ge y:=\sqrt2 z+\sqrt a .
```
若 $`V`$ 来自 $`Q_b`$，这要求 $`b\ge y^2`$，故由 (3) 其概率至多为
```math
 G(y)=\Phi\left(1/\max(\sqrt2,y)-y\right).
```
定理二在前八行也可用此界，因为 $`1/8<1/\max(\sqrt2,y)`$。允许 $`P_a\ge1`$ 时一律通过，总上界为 $`1-e^{-a}(1-G(y))`$。为复算最后一列，令 $`z_0`$ 为各行左端点，$`w`$ 依次取 $`0,0.1,\ldots`$ 中小于 $`h`$ 的值，逐项取
```math
 1-e^{-\min(w+0.1,h)^2}\big(1-G(\sqrt2 z_0+w)\big)
```
的最大值。各行都严格小于行末的 $`H`$。表中小数可用指数级数和 $`\Phi`$ 在 0 处的积分级数核验。后一处的自变量绝对值小于 2（最后一段实际只用到 $`\sqrt2\cdot1.25+0.3`$ 再减去其倒数），取到 16 项用交错余项即可。


## 4　负向标准差较大时的单调包络

以下设 $`0<t=1/\theta\le1`$，从而
```math
 T=\frac{z\sqrt{1+t^2}-Y}{t},\qquad Y=-V .
 \tag{8}
```
条件于 $`Y`$ 后，对任意 $`a>0`$，只须用以下三种**非增**函数控制通过概率。
```math
 \begin{aligned}
 F_0(x)&=f(x),\\
 F_1(x)&=\begin{cases}1,&x\le-1/2,\\f(x),&x>-1/2,\end{cases}\\
 F_2(x)&=\begin{cases}1,&x\le0,\\\min(f(x),0.222),&x>0.\end{cases}
 \end{aligned}
 \tag{9}
```
定理一中若 $`b\le2`$，由 (5) 只须处理 $`F_0`$。其余情形若 $`a\ge1/4`$，取 $`F_1`$。若 $`a<1/4`$，取 $`F_2`$，因为 $`T>0`$ 时至少要求一次正跳，概率不超过 $`1-e^{-1/4}<0.222`$。因此每一组参数只须检查 $`F_0`$，或检查 $`F_1,F_2`$ 各自的期望。不能对每个 $`Y`$ 单独取两者的最大值。

### 4.1　两个无界端点

首先若 $`z\ge16`$，由 (4)，$`\Pr(Y\ge z/4)\le e^{-z^2/32}`$。其余情况下，
```math
 T\ge (\sqrt2-1/4)z ,
```
因为 $`(\sqrt{1+t^2}-1/4)/t`$ 在 $`0<t\le1`$ 递减。用 $`f(x)\le x^{-2}`$（$`x>0`$），得
```math
 \Pr(Z\ge z)\le e^{-z^2/32}+((\sqrt2-1/4)z)^{-2}<f(z).
```
事实上左端上界乘以 $`z^2`$ 后递减，在 16 处小于 $`0.83`$，而 $`f(z)\ge\rho(z)/(1+\rho(z))\ge1/(z^2+3)`$。

其次处理定理一的 $`b\le2`$、$`0<t\le0.001`$，且 $`z\ge0.8`$ 或 $`\sqrt b\le0.89`$ 的情形。记 $`w=\sqrt b`$。在 $`Q_b=j`$ 时 $`Y=w-j/w`$。若 $`z\ge2`$，则 $`T\ge(z-\sqrt2)/t>500`$，于是 $`f(T)<f(16)`$，足够。以下 $`z<2`$。

若 $`w\le z-6t`$，则 $`T\ge6`$，直接用 $`f(6)<f(2)`$。余下 $`w>z-6t`$ 时，$`j\ge1`$ 的贡献如下。

* 当 $`z\ge0.8`$，有 $`T\ge(0.8-1/\sqrt2)/t>0.09/t`$，贡献至多为 $`124t^2`$。
* 当 $`w\le0.89`$，有 $`T\ge(1-w^2)/(wt)>0.2/(wt)`$，贡献至多为 $`25w^2t^2`$。

若 $`w\ge z+t`$，用 $`e^{-z^2}-e^{-b}\ge e^{-2}(w+z)t`$，它严格大于上面适用的贡献界，所以 $`j=0`$ 即使取满也不够。若 $`z-6t<w<z+t`$，则 $`j=0`$ 时 $`T>-1`$，故总概率至多
```math
 f(-1)e^{-b}+124t^2\le 0.93e^{0.024}e^{-z^2}+124t^2<e^{-z^2}.
```
两种情况都严格成立。

### 4.2　将其余范围封闭成三个比较

只剩 $`0<z\le16`$。第 5 节将以下三个比较化成有理数和整数运算，均得到 $`\mathbb E F_i(T)<H(z)`$。

* **模式 0。** 定理一的 $`0<b\le2`$，比较 $`F_0`$。只用 $`0.001\le t\le1`$，另加 $`0<t\le0.001,\ z\le0.8,\ \sqrt b\ge0.89`$。
* **模式 1。** 定理一的 $`2\le b\le64`$，分别比较 $`F_1,F_2`$，使用全部 $`0<t\le1`$。
* **模式 2。** 定理一的 $`b\ge64`$ 以及定理二。由 (3)、(4)，对每个实数 $`y`$，
  $`\displaystyle \Pr(Y\ge y)\le \Phi(1/8-y). `$
  这是 $`G+1/8`$ 的上尾，$`G`$ 是标准正态。由于 (9) 代入 (8) 后随 $`Y`$ 非减，直接把 $`Y`$ 换成 $`G+1/8`$ 作上界。仍须分别比较 $`F_1,F_2`$，使用全部 $`0<t\le1`$。

## 5　覆盖每个连续参数的整数核验

以下计算只需递归二分。说明每个矩形参数箱如何得到严格上界，以便核验程序本身。

1. 设 $`z\in[z_0,z_1]`$、$`t\in[l,h]`$。在右边用 $`H(z_1)`$ 作下界。给定 $`Y\le y`$，在式 (8) 中代入 $`z_0,y`$，按 $`t`$ 求最小值。若 $`y\le z_0/\sqrt{1+h^2}`$ 则取 $`h`$，若 $`y\ge z_0/\sqrt{1+l^2}`$ 则取 $`l`$，剩余情形取内部极小值 $`\sqrt{z_0^2-y^2}`$。第二种情形若 $`l=0`$，直接将函数上界取为 1。这样处理的 $`t=0`$ 仅为参数箱端点，不用给 (8) 在此处赋值。
2. 泊松模式再分 $`w=\sqrt b\in[w_0,w_1]`$。$`Y=w-j/w`$ 随 $`w`$ 递增，将其放宽为 $`w_1-j/w_1`$。条件得分上界仍随 $`j`$ 非增，故可将 $`Q_b`$ 改为 $`Q_{w_0^2}`$。这个变量条件于 $`Q_{w_0^2}\le m`$ 时更小，截掉上尾后**重新归一化**即可，任意 $`m\ge0`$ 都正确。程序用 $`m=\lfloor w_0^2\rfloor+4\lceil w_0\rceil+8`$，连同 $`w_0=0`$ 也适用。
3. 正态模式分割 $`[-6,6]`$ 为长度 $`1/400`$ 的小区间，各区间用最靠近零处的密度上界 $`0.399e^{-x^2/2}`$，并用最有利的 $`Y`$。两侧区间之外的总概率至多 $`2e^{-18}<10^{-7}`$。
4. 代码中各参数及概率按 $`S=10^{10}`$ 定点表示。平方根向下取整，参数箱的每项贡献分别向有利方向取整。子程序 $`\mathrm{expo}`$ 通过
   $`\displaystyle (1-x/N)_+^N\le e^{-x}\le (1+x/N)^{-N},\qquad N=2^{16}, `$
   逐次平方，所有中间量按 $`R=10^{20}`$ 定点朝相应方向取整。函数 $`\mathrm f`$ 还把 $`\rho`$ 向上圆整到万分位，不影响上界。
5. 通过要求左右两端的有理界严格分开。若深度超过 40 尚未通过，程序直接报错。实际输出的两数是叶子箱数和最大深度。模式 0 两行分别得到 $`(5329,33)`$、$`(6,4)`$，模式 1 得到 $`(10554,22)`$，模式 2 得到 $`(311,21)`$。

```python
from math import factorial, gcd, isqrt
from functools import lru_cache
cache = lru_cache(None)
S = 10**10
R = 10**20
N = 2**16

def up(a,b):
    return -(-a//b)

# 输入 x/y 非负。返回 exp(-x/y) 乘 S 的单侧界。
def expo(x,y,upper):
    if upper:
        p=up(R*N*y,N*y+x)
        for _ in range(16):
            p=up(p*p,R)
        return up(p*S,R)
    p=max(0,R-up(R*x,N*y))
    for _ in range(16):
        p=p*p//R
    return p*S//R

@cache
def tail(i):
    return S-expo(i,10000,False)

def f(t):
    a=isqrt(t*t+4*S*S)+1-t
    return tail(up(10000*a*a,4*S*S))

@cache
def target(z):
    a=isqrt(z*z+4*S*S)-z
    return max(expo(z*z,S*S,False),S-expo(a*a,4*S*S,True))

@cache
def poisson(w):
    d=gcd(w,S)
    u,v=(w//d)**2,(S//d)**2
    m=u//v+4*up(w,S)+8
    p=factorial(m)*v**m
    a=[p]
    for i in range(1,m+1):
        p=p*u//(i*v)
        a.append(p)
    total=sum(a)
    return [up(p*S,total) for p in a]

def normal():
    m=400
    for i in range(-6*m,6*m):
        j=i+int(i<0)
        yield up(S,8)-i*S//m, up(399*expo(j*j,2*m*m,True),1000*m)
gauss=list(normal())

# 参数 z, t, w 分别在 [z,Z], [l,h], [w,W]，量纲均为 S。
def check(mode,z,Z,l,h,w,W):
    safe=S*target(Z)
    a=b=(S*S//10**7 if mode==2 else 0)
    if mode==2:
        law=gauss
    else:
        law=((up(W*W-i*S*S,W),p) for i,p in enumerate(poisson(w)))
    for y,p in law:
        if not p:
            continue
        if y<=0 or y*y*(S*S+h*h)<=z*z*S*S:
            t=(z*isqrt(S*S+h*h)-y*S)//h
        elif y*y*(S*S+l*l)>=z*z*S*S:
            t=(z*isqrt(S*S+l*l)-y*S)//l if l else -100*S
        else:
            t=isqrt(z*z-y*y)
        v=S if t<=-100*S else f(t)
        a+=p*(S if mode and 2*t<=-S else v)
        if mode:
            b+=p*(S if t<=0 else min(v,222*S//1000))
        if max(a,b)>=safe:
            return False
    return True

def prove(mode,z,Z,l,h,w,W,depth=0):
    if depth>40:
        raise ArithmeticError
    if check(mode,z,Z,l,h,w,W):
        return (1,depth)
    dz,dt,dw=13*(Z-z),7*(h-l),18*(W-w)
    if dz>=max(dt,dw):
        m=(z+Z)//2
        left=(z,m,l,h,w,W)
        right=(m,Z,l,h,w,W)
    elif dt>=dw:
        m=(l+h)//2
        left=(z,Z,l,m,w,W)
        right=(z,Z,m,h,w,W)
    else:
        m=(w+W)//2
        left=(z,Z,l,h,w,m)
        right=(z,Z,l,h,m,W)
    a,d=prove(mode,*left,depth+1)
    b,e=prove(mode,*right,depth+1)
    return (a+b,max(d,e))

print(prove(0,0,16*S,S//1000,S,0,1415*S//1000))
print(prove(0,0,4*S//5,0,S//1000,89*S//100,1415*S//1000))
print(prove(1,0,16*S,0,S,1414*S//1000,8*S))
print(prove(2,0,16*S,0,S,0,0))
```

因此两种不同幅度的反向跳跃也不能在两条曲线之外给出新值。这里尚未控制负向部分同时具有多种大跳幅的情形，也未把正向泊松变量替换为任意非负跳幅的无穷可分分量。
