# 四种整数跳幅的精确过渡函数与一般分布的有限逼近

[满阶附近的过渡函数](dense_edge.md) · [完整星的两条泊松曲线](star_scale.md)

令 $`C=2d>0`$，$`x=\sqrt C`$。以 $`\mathcal W(C)=W_1(C/2)`$ 表示[过渡函数](dense_edge.md)式 (5) 的第一条。换号并优化尺度可得
```math
 \mathcal W(C)=\sup\Pr(X\ge x),
 \qquad \mathbb E X=0,\qquad \mathbb E X^2=1,\qquad X\text{ 无穷可分}.
 \tag{1}
```
确实，对固定标准化分布 $`X`$，原式取 $`Y=-\sigma X`$ 的门槛为 $`d/\sigma+\sigma/2`$，在 $`\sigma=\sqrt{2d}`$ 处最小。记
```math
 \tau(C)=\frac{2}{C+2+\sqrt{C^2+4C}},\qquad
 G(C)=\max\{e^{-C},1-e^{-\tau(C)}\}.
 \tag{2}
```
这里 $`(1-\tau)^2=C\tau`$，$`0<\tau<1`$。两条曲线分别来自一次也不允许发生的负跳，以及至少发生一次的正跳。两条曲线的交点是[完整星尺度稿第 7 节](star_scale.md)的 $`C_*=1.2259690\ldots`$。

**定理一。** 令 $`Z_a`$ 相互独立，服从参数为 $`\lambda_a\ge0`$ 的泊松分布，取
```math
 S=\sum_{a\in\{-2,-1,1,2\}}aZ_a,\qquad
 \mu=\sum a\lambda_a,\qquad V=\sum a^2\lambda_a>0 .
```
对所有 $`C>0`$ 和任意四个强度都有
```math
 \boxed{\displaystyle \Pr(S\ge \mu+\sqrt{CV})\le G(C).}                    \tag{3}
```
等号必须只有一个非零强度。负跳的强度为 $`C`$，正跳的强度为 $`\tau(C)`$，并且相应曲线须在 (2) 中取到最大值。跳幅全部乘以同一个正数当然也适用。

证明用到两段有限整数计算，代码和输出在第 5 节。不限制跳幅时的完整结果见[变分稿第 7 节](id_variation.md)。本篇保留独立的整数核验。第 6 节另给出适用于全部分布的两侧逼近，只对有限个有理强度、有限整数跳幅、有限跳数求和，误差在枚举前已知。

## 1　固定一层做极值

令 $`k=\lceil\mu+\sqrt{CV}\rceil`$，记 $`Q_k(\lambda)=\Pr(S\ge k)`$。可将 $`C`$ 增加到 $`(k-\mu)^2/V`$，概率不变，$`G`$ 严格递减。因此只需处理
```math
 k-\mu>0,\qquad C=(k-\mu)^2/V,\qquad s=(k-\mu)/V.
 \tag{4}
```
两种特殊的单跳直接取等于对应曲线的数值。若只用 $`-b`$ 且 $`k=0`$，则 $`C=\lambda_{-b}`$。若只用 $`b>0`$ 且 $`k=b`$，则 $`\lambda_b=\tau(C)`$。其余情况将严格低于 $`G(C)`$。常用的下界为
```math
 G(C)\ge 1-e^{-\tau(C)}\ge\frac{\tau(C)}{1+\tau(C)}
       \ge\frac1{C+3}.                                                     \tag{5}
```

对固定的 $`C,k`$，把强度限制在
```math
 F(\lambda)=\mu+\sqrt{CV}-k=0 .
```
在局部极大点只沿正强度所在的面变动。若该面上的梯度非零，泊松概率逐项求导及拉格朗日乘子条件给出
```math
 \partial_a Q_k=\Delta_a Q_k:=Q_{k-a}-Q_k
     =H(2as+a^2s^2),\qquad \lambda_a>0 .                                  \tag{6}
```
其中 $`H`$ 为常数。继续求导有
```math
 \partial_a\partial_b Q_k=\Delta_{a+b} Q_k-\Delta_a Q_k-\Delta_b Q_k .
```
在 (3) 的四种跳幅下，若有至少两种正强度且 $`Q_k>0`$，则 $`H>0`$，并有 $`2+as>0`$ 对每个活跃 $`a`$ 成立。确实，混合正负号时支撑是全体整数，或在只用 $`\pm2`$ 时是全体偶数，故各 $`\Delta_a Q_k`$ 的符号都与 $`a`$ 相同。正跳可先确定 $`H>0`$。只有正号时 $`k>0`$ 且每个导数为正。只有负号时 $`k\le0`$，$`s\le1`$，活跃的 $`-1`$ 确定 $`H>0`$，两个导数均为负。这些情形的约束梯度都有非零分量。只用单一负跳时 $`Q_k>0`$ 也有 $`2+as>0`$。

**一个适用于更多跳幅的排除法。** 若 $`H>0`$，则活跃支撑不能含两个不同的非零数 $`a,b`$ 和 $`2a,a+b,2b`$ 的全部非零值。否则在 $`a,b`$ 两个坐标上，(6) 给出的二阶导数矩阵是
```math
 2Hs^2\binom a b (a,b).
```
任意非零约束切向量 $`w`$ 都有 $`(a,b)w\ne0`$，因为梯度方向为 $`(2a+sa^2,2b+sb^2)`$，与 $`(a,b)`$ 不平行。沿此切向的二阶型严格为正，而 $`F`$ 是凹的，故 $`Q_k-2Hs F`$ 的相应二阶型也严格为正，违反约束极大点的二阶必要条件。特别地，取 $`a=-1,b=1`$ 排除了四种强度全正的极大点。

## 2　小方差和很远的整数层

**若 $`V\le1/10`$。** 因 $`|\mu|\le V`$，有 $`k\ge0`$。

当 $`k=0`$，记两种符号的总强度为 $`\Lambda_\pm`$，绝对一阶矩为 $`\mu_\pm`$，方差为 $`V_\pm`$。有 $`\mu_->\mu_+`$。由柯西不等式及 $`V_-\le2\mu_-`$，
```math
 C\le\frac{(\mu_--\mu_+)^2}{V_-}
   \le\Lambda_--\frac{\mu_-\mu_+}{V_-}\le\Lambda_--\Lambda_+/2 .
```
没有负跳，或两种跳都发生，才可能通过。因此
```math
 Q_0\le e^{-\Lambda_-}\left(1+(e^{\Lambda_-}-1)\Lambda_+\right)
       \le e^{-C}.
```
其中 $`e^{1/10}-1<1/2`$，取等要求没有正跳，且柯西取等只允许一种负跳。

当 $`k\ge1`$，沿删去负跳强度的整个过程有 $`s\ge9`$，且 $`\partial_a C=-s(2a+sa^2)<0`$ 对 $`a<0`$ 成立。删去负跳使 $`Q_k`$ 不减、$`C`$ 严格增大。若只剩零方差，则原来就没有正分事件。其余只须看正跳，写 $`u=\lambda_1,\ v=\lambda_2`$。

* $`k=1`$ 时 $`Q_k=1-e^{-t}`$，$`t=u+v`$，有 $`\mu\ge t,V\ge t`$。
* $`k=2`$ 时 $`Q_k=1-e^{-t}`$，$`t=v+u-\log(1+u)\le v+u^2/2\le v+u/4`$，有 $`\mu\ge2t,V\ge4t`$。

两式都有 $`C\le(1-t)^2/t`$，故 $`t\le\tau(C)`$，取等时只剩幅度 $`k`$ 的跳。若 $`k\ge3`$，令 $`j=\lceil k/2\rceil\ge2`$。通过至少要有 $`j`$ 次跳，用泊松变量的下降阶乘矩，
```math
 Q_k\le V^j/j!<V/(k^2+3V)\le1/(C+3).
```
中间的不等式用 $`(4j^2+0.3)10^{1-j}<j!`$，从 $`j=2`$ 起递推即可。

**若 $`1/10\le V\le16`$ 且 $`k\ge48`$。** 由 $`e^{a/2}-1\le2a^2/3`$，
```math
 Q_k\le e^{32/3-k/2}<\frac1{10(k+16)^2+3}\le\frac1{C+3}.
```
严格不等式在 48 处直接成立，此后左边的对数下降更快。在这个方差范围 $`k`$ 不可能低于 $`-16`$。

## 3　大方差

本节设 $`\sigma=\sqrt V\ge4`$，$`x=(k-\mu)/\sigma=\sqrt C`$。先看 $`C\ge6`$。对 $`t\ge0`$，
```math
 \log\mathbb E e^{t(S-\mu)}
 \le \frac V4(e^{2t}-1-2t)
```
由 $`(e^{ta}-1-ta)/a^2=t^2\int_0^1(1-y)e^{tay}\,dy`$ 随 $`a`$ 递增。优化指数矩得
```math
 Q_k\le\exp[-\eta h(\sqrt{C/\eta})],
 \quad \eta=V/4,\quad h(z)=(1+z)\log(1+z)-z .
```
因 $`h(z)/z^2=\int_0^1(1-y)/(1+zy)\,dy`$ 递减，指数中的正数至少为 $`4h(\sqrt C/2)`$。在 $`C=6`$ 处它大于 $`2.20>\log9`$，此后导数至少为 $`1/(2+\sqrt C)>1/(C+3)`$。用 (5) 得严格上界。

### 3.1　一个有统一余量的傅里叶界

仅剩 $`0<x<\sqrt6`$。令
```math
 A(t)=\sum_a\lambda_a(1-\cos(at)),\qquad
 \theta(t)=(\sigma x-1/2)t+\sum_a\lambda_a(at-\sin(at)).
```
对整数 $`j`$，在 $`[0,\pi]`$ 上对 $`\sin((j+1/2)t)/\sin(t/2)`$ 积分，结果在 $`j\ge0`$ 时为 $`\pi`$，否则为 $`-\pi`$。令 $`j=S-k`$ 取期望，得到
```math
 Q_k=\frac12-\frac1{2\pi}\int_0^\pi
              e^{-A(t)}\frac{\sin\theta(t)}{\sin(t/2)}\,dt.                \tag{7}
```
交换积分与期望可用比值绝对值不超过 $`2|j|+1`$。由于 $`|a|=1,2`$，有
```math
 \frac{\sigma^2}2\sin^2 t\le A(t)\le\frac{\sigma^2t^2}2,\qquad
 \left|\theta(t)-(\sigma x-1/2)t\right|\le\sigma^2 t^3/3 .
 \tag{8}
```

把 $`u=\sigma t`$。式 (7) 在 $`u>4`$ 的部分连同系数，绝对值小于 $`0.06`$。以下给出细节，便于整个计算只用有理数。

* $`t\le\pi/2`$ 时 $`\sin t\ge2t/\pi`$、$`t/(2\sin(t/2))\le1.12`$。所求绝对值至多
```math
 \frac{1.12}\pi\int_4^\infty e^{-2u^2/\pi^2}\frac{du}u
 \le\frac{1.12}\pi\frac{\pi^2}{64}e^{-32/\pi^2}<0.0023 .
```
* $`t\ge\pi/2`$ 时，令 $`y=\pi-t`$，所求绝对值至多
```math
 \frac1{2\pi}\int_0^{\pi/2}\frac{e^{-8\sin^2 y}}{\cos(y/2)}\,dy .
```
在 $`v=\sin y\le4/5`$ 部分，改成对 $`v`$ 积分，雅可比乘 $`1/\cos(y/2)`$ 不超过 $`1+3v^2/2`$。事实上
$`(1-w)^{-1/2}(2/(1+\sqrt{1-w}))^{1/2}`$ 在 $`0\le w\le16/25`$ 上递增且凸，两端均不超过 $`1+3w/2`$。其余部分直接用 $`\cos(y/2)\ge1/\sqrt2`$。总计不超过
```math
 \frac1{2\pi}\left(\frac{\sqrt\pi}{4\sqrt2}(1+3/32)
                          +\frac{\pi\sqrt2}2 e^{-5}\right)<0.0571 .
```
这里用 $`e^{-5}<1/140`$、$`e^{-32/\pi^2}<1/24`$ 已足够。

### 3.2　有限个有理区间

取 $`x\in[X,Y]=[i/50,(i+1)/50]`$，$`0\le i\le122`$。对 $`u\in[a,b]\subset[0,4]`$，置
```math
 P=\min(X-1/8,\ 3.1415/b-Y)-b^2/12 .
```
由 (8) 和 $`\sigma\ge4`$，有 $`uP\le\theta\le\pi-uP`$。当 $`P\ge0`$ 时 $`0\le bP\le\pi/2`$，且 $`\sin\theta/u\ge\sin(bP)/b`$。当 $`P<0`$ 时 $`\sin\theta/u\ge\max(P,-1/a)`$，$`a=0`$ 时用 $`P`$。最后一个结论可直接用正弦的 Lipschitz 常数 1。

于是，计入换元后的系数，被减积分在这一小段的被积函数有如下下界。写 $`w=(bP)^2`$，
```math
 \begin{cases}
 \displaystyle\frac{P(1-w/6+w^2/120-w^3/5040)e^{-b^2/2}}{3.1416},
        &P\ge0,\\[5pt]
 \displaystyle\frac{\max(P,-1/a)e^{-a^2(1-b^2/96)^2/2}}
           {3.1415(1-b^2/384)},&P<0 .
 \end{cases}                                                             \tag{9}
```
这里用到 $`t/(2\sin(t/2))\in[1,(1-b^2/384)^{-1}]`$ 及
$`\sigma\sin t\ge a(1-b^2/96)`$。将 $`[0,4]`$ 平分成 512 段，按 (9) 求积分下界 $`J_i`$。第 5 节代码逐个核验
```math
 G(Y^2)-(0.56-J_i)\ge0.003476 .
```
由于 $`G`$ 递减，这证明 $`V\ge16`$ 时总有严格不等式。

## 4　中间方差的驻点检验

假定除第 1 节两种单跳以外，还存在满足 $`Q_k\ge G(C)`$ 的情形。固定此 $`k,C`$，在 $`F=0`$ 上最大化 $`Q_k`$。为确保取得的点仍需检验，注意若原来就是等号且全局最大值也等于它，可以沿用原点。若最大值更大，它必非以上两种单跳。最大值确能达到，因为第 2、3 节给出 $`1/10\le V\le16`$ 以外的严格排除，除非已是候选等号。对超过候选的序列可直接限制在这个紧集上。约束和 $`Q_k`$ 连续。

由第 1 节，至多三种强度非零，且必有 $`-16\le k<48`$。对每个非空支撑 $`I\subsetneq\{-2,-1,1,2\}`$ 取强度盒
```math
 \lambda_a\in[l_a,u_a],\qquad [l_a,u_a]=[0,16/a^2]\quad(a\in I)
```
作为起点，其余强度固定为零。以下三类排除各自只给必要条件，允许盒子包含更小支撑的边界。对候选单跳的两个特殊层直接略去，其他情况按下述方法二分。

1. 以区间算术求 $`V`$ 和 $`k-\mu`$ 的上下界，分别与 $`[1/10,16]`$ 和正半轴相交。由此得 $`s`$ 的界 $`s_L,s_U`$。若不可能有 $`2+as>0`$，直接略去。
2. 令 $`C_U`$ 为 $`(k-\mu)^2/V`$ 的上界。把正跳强度取到上端，负跳强度取到下端，耦合可知 $`Q_k`$ 只会增大。若这时的失败概率大于 $`1-G(C_U)`$，排除该盒。
3. 若有至少两个活跃方向，令 $`\Lambda=\sum_a\lambda_a`$，
```math
 d_a=e^\Lambda|\Delta_a Q_k|,\qquad b_a=|a|(2+as).
```
由 (6)，全部 $`d_a/b_a`$ 必须相同。各 $`b_a`$ 的界直接用 $`s_L,s_U`$。每个 $`d_a`$ 是长度 $`|a|`$ 的整数区间上各点的**未归一化**概率和，故它在所有强度上的幂级数系数均非负，适于直接用盒子的下、上角点夹逼。若有一对 $`a,b`$，使 $`d_a`$ 的下界乘 $`b_b`$ 的正下界严格超过 $`d_b`$ 的上界乘 $`b_a`$ 的上界，就排除该盒。

计算未归一化点质量，只需两次使用
```math
 [X^n]\exp(aX+bX^2)=p_n,\qquad
 p_0=1,\quad p_1=a,\quad np_n=a p_{n-1}+2b p_{n-2}.
 \tag{10}
```
正、负部分分别保留 $`0\le n\le160`$。失败概率只需下界。对 $`d_a`$ 求上界时，未计入部分需要至少 81 次跳。实际强度 $`\Lambda\le V\le16`$，故未归一化余项至多
```math
 \sum_{n\ge81}16^n/n!\le\frac{82}{66}\frac{16^{81}}{81!}<2^{-64}.
```
即使盒子的上角点超过方差界，仍可先对实际强度截断，再用上角点上界这个有限和。

## 5　可复核的整数证书

以下完整代码可直接用 Python 3 运行，无第三方依赖。所有固定点数均以 $`1/D,\ D=2^{64}`$ 为单位。函数 `expo` 给出 $`e^{-x/D}`$ 乘 $`D`$ 的下界或上界，依据
```math
 \max(0,1-y/M)^M\le e^{-y}\le(1+y/M)^{-M}
```
逐次向外舍入。`goal` 返回 $`G(c/D)`$ 乘 $`D`$ 的下界，$`\tau`$ 用二次方程小根向下舍入。`fail` 是失败概率乘 $`D^3`$ 的下界，`deriv` 输出截断的 $`d_a`$ 乘 $`D^2`$ 的下界或上界。`D//10` 将方差下界略向下放宽。全部比较均为整数或有理数比较，断言只用于核验，不用浮点数决定分支。

~~~python
from math import isqrt, factorial
from functools import lru_cache
from fractions import Fraction as R

D = 1 << 64
J = (-2,-1,1,2)
L = 160
assert 82*D*16**81 < 66*factorial(81)

def up(a,b):
    return (a+b-1)//b

def expo(x,hi=False):
    # x nonnegative, units 1/D
    M = 1 << 22
    a = up(D*D*M,D*M+x) if hi else max(0,D-up(x,M))
    r = (D-1) if hi else 0
    for _ in range(22):
        a = (a*a+r)//D
    return a

def goal(c):
    tau = (2*D+c-isqrt(c*c+4*D*c)-1)//2
    return max(expo(c),D-expo(tau,True))

@lru_cache(1024)
def pm(a,b,hi=False):
    u = [D,a]
    for n in range(2,L+1):
        u.append((a*u[-1]+2*b*u[-2]+(n*D-1 if hi else 0))//(n*D))
    return u

def fail(k,l,u):
    a=pm(l[1],l[0])
    b=pm(u[2],u[3])
    v=w=j=0
    for i in range(max(0,1-k),L+1):
        while j<=L and j<i+k:
            v+=b[j]
            j+=1
        w+=v*a[i]
    return w*expo(l[0]+l[1]+u[2]+u[3])

def deriv(k,t,hi):
    a=pm(t[1],t[0],hi)
    b=pm(t[2],t[3],hi)
    def mass(z):
        return sum(a[i]*b[i+z] for i in range(max(0,-z),min(L,L-z)+1))
    x,y=mass(k),mass(k-1)
    return (x+mass(k+1),x,y,y+mass(k-2))

stat=[0]*4
depth=0
def box(k,I,l,u,h):
    global depth
    stat[0]+=1
    depth=max(depth,h)
    vl=max(D//10,sum(J[i]**2*l[i] for i in I))
    vu=min(16*D,sum(J[i]**2*u[i] for i in I))
    rl=max(0,k*D-sum(J[i]*(u[i] if i>=2 else l[i]) for i in I))
    ru=k*D-sum(J[i]*(l[i] if i>=2 else u[i]) for i in I)
    if vl>vu or ru<=0:
        stat[1]+=1
        return
    sl=rl*D//vu
    su=up(ru*D,vl)
    if any(2*D+J[i]*sl<=0 for i in I):
        stat[1]+=1
        return
    c=up(ru*ru,vl)
    if fail(k,l,u)>(D-goal(c))*D*D:
        stat[2]+=1
        return
    if len(I)>1:
        lo=deriv(k,l,False)
        hi=deriv(k,u,True)
        for i in I:
            p=abs(J[i])*(2*D+J[i]*(sl if i<2 else su))
            for j in I:
                q=abs(J[j])*(2*D+J[j]*(su if j<2 else sl))
                if q>0 and lo[i]*q>(hi[j]+D)*p:
                    stat[3]+=1
                    return
    i=max(I,key=lambda j:u[j]-l[j])
    a,b=l[i],u[i]
    m=(a+b)//2
    assert h<36 and a<m<b,(k,I,l,u,h)
    u[i]=m
    box(k,I,l,u,h+1)
    u[i]=b
    l[i]=m
    box(k,I,l,u,h+1)
    l[i]=a

def small():
    for mask in range(1,15):
        I=[i for i in range(4) if (mask>>i)&1]
        l=[0]*4
        u=[16*D//(J[i]**2) if i in I else 0 for i in range(4)]
        for k in range(-16,48):
            if len(I)==1 and k==max(0,J[I[0]]):
                continue
            box(k,I,l,u,0)
    print(stat,depth)


def big():
    n=128
    margin=D
    pi0,pi1=R(31415,10000),R(31416,10000)
    for i in range(123):
        x,y=R(i,50),R(i+1,50)
        total=0
        for l in range(4*n):
            a,b=R(l,n),R(l+1,n)
            p=min(x-R(1,8),pi0/b-y)-b*b/12
            if p>=0:
                w=(b*p)**2
                g=p*(1-w/6+w**2/120-w**3/5040)
                v=g*expo(-((-D*b*b)//2))/pi1
            else:
                g=max(p,-1/a) if l else p
                v=g*expo((D*a*a*(1-b*b/96)**2)//2,True)/((1-b*b/384)*pi0)
            total+=v//1
        diff=goal(-((-D*y*y)//1)) + total//n - up(56*D,100)
        assert diff>0,(i,diff)
        margin=min(margin,diff)
    print(10**6*margin//D)
big()
small()
~~~

输出为

~~~text
3476
[225346, 15351, 95268, 2500] 26
~~~

第一行是第 3 节所有格的最小余量下界乘 $`10^6`$ 后向下取整。第二行依次是访问盒数、由三类排除结束的盒数及最深的二分层数。共 $`14\cdot64-4=892`$ 个根盒，叶盒数 $`113119`$，满足 $`2\cdot113119-892=225346`$。没有未决叶盒。定理一得证。

## 6　不限制跳幅的有限逼近

这里将整数跳幅的枚举与 (1) 的全部无穷可分分布联系起来。先记录不失连续模量的一个方向。对任意 $`C>0,\ a\ge0`$，
```math
  e^{-a}\mathcal W(C)\le\mathcal W(C+a)\le\mathcal W(C).                   \tag{11}
```
给任一合格 $`X`$ 加上独立的 $`-(\mathrm{Pois}(a)-a)/\sqrt C`$，其方差成为 $`1+a/C`$。当没有额外跳跃时，原来的通过事件恰能保证新随机量在标准化后至少为 $`\sqrt{C+a}`$。这也适用于原方差小于 1、仍以 $`\sqrt C`$ 为门槛的情形，此时新方差只会更小。特别地，要证明 $`\mathcal W(C)=e^{-C}`$ 在 $`0<C\le C_*`$ 上成立，证明最右端一点就够了。

**定理二。** 固定 $`x=\sqrt C>0`$，任取整数 $`n`$ 使 $`2/n^2<x`$。记
```math
 \epsilon=n^{-2},\quad R=n^2,\quad h=\frac1{8n^5},\quad
 B=8n^7,\quad M=64Bn^6,\quad J=8h^{-2}.
```
在 $`0<|j|\le B`$ 上枚举非负整数 $`m_j`$，要求 $`\sum m_j\le M`$。取独立泊松变量 $`Z_j`$，均值为 $`\lambda_j=m_j/(M j^2 h^2)`$，令
```math
 P_n=\max_{(m_j)}
 \Pr\left\{\sum_j jh(Z_j-\lambda_j)\ge x-2\epsilon,\quad\sum_j Z_j\le J\right\}.
```
这是有限个有限和的最大值，且有
```math
 \boxed{\qquad
 e^{-4x\epsilon+4\epsilon^2}P_n\le\mathcal W(C)
                  \le P_n+3\epsilon .\qquad}                             \tag{12}
```
因而总误差不超过 $`(4x+3)/n^2`$。当 $`C`$ 为正有理数时，门槛比较只需有理数和一次平方根，指数函数值可以向外有理逼近。为得到数值区间，无须判断两个含指数的有限和是否恰相等。这里的网格用来保证有限性，实际规模很大。

### 6.1　量化跳跃测度的代价

用[无穷可分分布的方差测度表示](dense_edge.md)式 (20)。对均值零、方差不超过 1 的分布，记其方差测度为 $`\nu`$，令 $`X_\nu`$ 服从该分布。对有界、前三阶导数有界且三阶导数 Lipschitz 的函数 $`f`$，置
```math
 K_y f(t)=\frac{f(t+y)-f(t)-yf'(t)}{y^2}
       =\int_0^1(1-u)f''(t+uy)\,du ,
```
在 0 处用右式定义。若 $`\nu'`$ 是另一测度，则
```math
 \left|\mathbb E f(X_{\nu'})-\mathbb E f(X_\nu)\right|
 \le\sup_t\left|\int K_y f(t)\,d(\nu'-\nu)(y)\right| .                    \tag{13}
```
先对有限原子且不含零的测度，沿 $`(1-b)\nu+b\nu'`$ 对 $`b`$ 求导。对一个跳幅 $`y`$ 的泊松强度求导，增加一次跳跃的差分与中心化漂移的导数合为 $`y^2 K_y`$，再换算成方差测度即消掉 $`y^2`$。对 $`b`$ 从 0 到 1 积分得 (13)。在有界支撑上用有限分割并取非零代表点，分布弱收敛，核对 $`y`$ 一致 Lipschitz，故 (13) 仍成立，包括原点处的高斯质量。无界支撑时再用 $`\|K_yf\|_\infty\le\|f''\|_\infty/2`$ 截尾即可。

取
```math
 f(t)=\phi((t-x+2\epsilon)/\epsilon),\qquad
 \phi(v)=\int_0^{\min(1,\max(0,v))}140u^3(1-u)^3\,du .
```
有 $`\mathbf1_{\{t\ge x-\epsilon\}}\le f(t)\le\mathbf1_{\{t\ge x-2\epsilon\}}`$。直接求导给出
```math
 \|f''\|_\infty\le27\epsilon^{-2},\qquad
 \operatorname{Lip}(f''')\le840\epsilon^{-4}.
```
后一式用 $`|1-12v+30v^2-20v^3|\le1`$ 对 $`0\le v\le1`$ 成立。在 $`y`$ 变量上，$`K_yf(t)`$ 的一阶导数的 Lipschitz 常数至多为 $`840\epsilon^{-4}\int_0^1(1-u)u^2\,du=70\epsilon^{-4}`$。

现在设 $`\nu`$ 支撑在 $`[-R,R]`$。将每一份质量线性插到相邻的两个非零格点 $`jh`$，包括在 $`-h,h`$ 之间插值。最大格距为 $`2h`$，故对 (13) 的影响至多为 $`70\epsilon^{-4}(2h)^2/8`$。这是一次导数 Lipschitz 时的线性插值误差，也可用上下两个二次函数夹逼。再把每个格点的质量向下取到 $`1/M`$ 的整数倍，影响至多为 $`(27/2)\epsilon^{-2}\cdot2B/M`$。总计
```math
 35h^2\epsilon^{-4}+27B\epsilon^{-2}/M
   =\frac{62}{64}\epsilon <\epsilon .                                    \tag{14}
```

### 6.2　两侧夹逼

从 (1) 的任意方差为 1 的分布出发。先删去 $`|y|>R`$ 的跳跃，其总强度至多为 $`R^{-2}=\epsilon^2`$，补偿漂移的绝对值至多为 $`R^{-1}=\epsilon`$。因此原通过概率至多为 $`\epsilon^2`$ 加上删后分布在 $`x-\epsilon`$ 处的通过概率。用 $`f`$ 覆盖此事件，再用 (14)，至多另付 $`\epsilon`$ 即可换成枚举的某个分布在 $`x-2\epsilon`$ 处的通过概率。它的总强度至多 $`h^{-2}`$，故总跳数超过 $`J`$ 的概率至多为 $`e^{-J}`$，由泊松指数矩和 $`8>e^2`$ 即得。合计不超过 $`P_n+3\epsilon`$。反向应用 (11) 的加跳构造，令原门槛为 $`x-2\epsilon`$，新增强度 $`x^2-(x-2\epsilon)^2`$，即得 (12) 的下界。

因此任一严格违反两曲线猜想的无穷可分分布，都能在某个有限有理强度与整数跳幅的模型中给出严格反例。还可保持原来的 $`C`$ 不变。在新增强度上预留任意小的正增量，就能在无新增跳跃时让标准化后的门槛严格通过。继而把新增强度和跳幅同时逼近为有理数，通分后跳幅均为整数，严格反例仍保留。有限误差证书本身不保证在猜想取等时有限步识别等号。定理一之所以能精确到等号，还用了候选点和其他驻点的分离。
