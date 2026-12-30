# 同一无穷可分分布的两道门槛

[单门槛](id_variation.md) · [至少三道门槛](id_multiple.md) · [合并两组样本](iid_two_pair.md) · [原乘积的第二道分界](fixed_window.md)

## 1　答案和全部等号

设 $`C>0`$。允许同时选择无穷可分随机变量 $`X`$ 及两个实数 $`s_1\ge s_2`$，要求
```math
 \mathbb E X=0,\qquad \operatorname{Var}X=1,\qquad
 s_1+s_2=2\sqrt C .
```
最大化 $`F=\Pr(X\ge s_1)+\Pr(X\ge s_2)`$。门槛上的原子计入通过。

**定理。** 令
```math
 \lambda=\frac{1+C-\sqrt{C^2+2C}}2,\qquad
 0<\lambda<\frac12,\qquad
 C=\frac{(1/2-\lambda)^2}{\lambda}.
```
则
```math
 \boxed{\displaystyle
 U_{\infty,2}(C)=\max F
 =\max\{P,Q\},\qquad P=2e^{-C},\qquad Q=2-e^{-\lambda}.}
 \tag{1}
```
全部最优者都来自下表。记 $`N_y`$ 为均值 $`y`$ 的泊松变量。

| 分数 | $`X`$ | 高门槛 $`s_1`$ | 低门槛 $`s_2`$ |
|---|---|---:|---:|
| $`P`$ | $`(C-N_C)/\sqrt C`$ | $`\sqrt C`$ | $`\sqrt C`$ |
| $`Q`$ | $`(N_\lambda-\lambda)/\sqrt\lambda`$ | $`(1-\lambda)/\sqrt\lambda`$ | $`-\sqrt\lambda`$ |

第一行要求没有跳跃，第二行只在没有跳跃时失去一分。故两行都直接可达。两支唯一相交于
```math
 0.53718123<C^\dagger<0.53718124 .
```
$`C<C^\dagger`$ 时只有第一行最优，$`C>C^\dagger`$ 时只有第二行，在交点处两行都是最优者，忽略门槛的排列。事实上 $`C\le1/4`$ 时 $`P>Q`$，$`C\ge\log2`$ 时 $`P<Q`$。在其间 $`\lambda\le1/4`$，故 $`|Q'|=e^{-\lambda}\lambda^2/(1/4-\lambda^2)\le1/3`$，而 $`P'\le-1`$。小数界可将两个端点代入，用平方夹逼根号，再以指数的 15、16 阶交错和夹逼。

式 (1) 是纯概率问题。[原乘积的过渡函数](dense_edge.md)允许先保住整整一分，再处理一道门槛。故在 $`C>0`$ 时
```math
 U_{\infty,2}(C)< W_2(C/2)=1+W_1(C/2).
```
确实高门槛至少为 $`\sqrt C`$，若它严格更高，直接用单门槛最优率严格递减。若两门槛相同，则 $`2W_1(C/2)<1+W_1(C/2)`$。$`C=0`$ 时上确界是 2 且不可达，先令 $`C`$ 从正侧趋零，再将两道门槛降到平均零即可。若真能全过，则 $`X\ge0`$ 几乎处处，与其均值方差矛盾。

## 2　合并两份样本后只剩一小段

沿用[两次抽样稿第 2 节](iid_two_pair.md)的合并方法。设 $`F\ge \max(P,Q)`$，写
```math
 c=\Pr(X\ge s_1),\qquad a=\Pr(X<s_2),\qquad
 F=1+c-a,\qquad F-1\le c\le F/2 .
```
有 $`1<F<2`$。令 $`X'`$ 为独立副本，则 $`(X+X')/\sqrt2`$ 仍然无穷可分。一份过高门槛而另一份过低门槛即足够，故由[单门槛定理式 (26)](id_variation.md)，
```math
 g(c):=2Fc-3c^2
 =2c(1-a)-c^2\le
 \Pr\left(\frac{X+X'}{\sqrt2}\ge\sqrt{2C}\right)
 \le\max\left\{\frac{P^2}4,\ 1-(2-Q)^2\right\}. \tag{2}
```
第二项用到了 $`2C=(1-2\lambda)^2/(2\lambda)`$。单门槛的两支在参数 $`C_*=1.225969\ldots`$ 相交。单门槛取等推出 $`X`$ 本身的分布时，只需对特征函数开平方。目标泊松分布的特征函数无零点，连续且在原点等于 1 的平方根唯一。

若 $`2C\ge C_*`$，上界为 $`1-(2-Q)^2\le e^{-C_*}<0.36`$，所以 $`Q<6/5`$。凹二次函数 $`g`$ 在两个端点的值为
```math
 g(F-1)=1-(2-F)^2\ge1-(2-Q)^2,\qquad
 g(F/2)=F^2/4\ge Q^2/4>1-(2-Q)^2 .
```
只能 $`F=Q,\ c=F-1,\ a=0`$，且 (2) 全取等。单门槛的正跳解恰给出定理的第二行分布。因 $`a=0`$，低门槛至多取其最小值，高门槛至少是一次跳跃处的值，$`c=1-e^{-\lambda}`$ 迫使两个门槛都取等。若在单门槛交点选负跳解，$`X`$ 的最大值仅为 $`\sqrt C`$，$`c>0`$ 迫使两门槛相同，违反 $`a=0`$。

若 $`2C<C_*`$，上界为 $`P^2/4`$。由于
```math
 g(c)-F^2/4=3(c-F/6)(F/2-c),
```
$`c\ge F/6`$ 时只能 $`F=P`$ 且 (2) 全取等，恰得第一行。剩下只须考虑
```math
 \boxed{\displaystyle
 \log(5/3)< C<C_*/2,\qquad F<6/5,\qquad
 1-e^{-\lambda}\le c<F/6<0.2.}
 \tag{3}
```
这是因为 $`F-1\le c<F/6`$ 给出 $`P\le F<6/5`$。后面证明 (3) 下所有竞争者恰为第二行。

下文有限小数均为精确有理数。由 (3) 得
```math
 0.1735<\lambda<0.191,\qquad H:=1-e^{-\lambda}>0.159,\qquad
 0\le a\le c-H<0.041 .
 \tag{4}
```
例如 $`C_*/2<0.613`$，而 $`\lambda=0.1735,\ 0.191`$ 时对应的 $`C`$ 分别大于 $`0.614`$ 和小于 $`0.5`$。下面的指数常数都只用到 $`|x|<1`$ 的 $`e^x`$，可用 12 阶泰勒和及首个漏项绝对值的两倍作误差界。

## 3　确定高门槛的位置

改用
```math
 Z=\sqrt\lambda X,\qquad t=\sqrt\lambda\,s_1,\quad t'=\sqrt\lambda\,s_2,\qquad
 t+t'=1-2\lambda=2q,\qquad q=1/2-\lambda>0.309 .
```
我们证明
```math
 0.745<t<1 . \tag{5}
```
由单侧方差界，$`t^2\le\lambda(1-c)/c\le\lambda/(e^\lambda-1)<1`$。为了从下方控制 $`t`$，设 $`y=\mathbb E(Z\mid Z\ge t)\ge t`$。在 $`Z<t`$ 的条件下，均值为 $`-cy/(1-c)`$，方差至多为 $`(\lambda-cy^2/(1-c))/(1-c)`$，低门槛的失败率为 $`a/(1-c)`$。在该条件下再次用单侧方差界，代入 $`a\le c-H`$ 及 $`y\ge t`$，有
```math
 1-2\lambda\le
 \frac{1-2c}{1-c}t+
 \sqrt{\frac{c-H}{(1-c)(1-2c+H)}}
 \sqrt{\lambda-\frac c{1-c}t^2}. \tag{6}
```
根号乘积小于 $`\sqrt{0.041\cdot0.191/(0.8\cdot0.759)}<0.114`$，故 $`t>0.5`$。

置 $`s=c/(1-c)-(e^\lambda-1)\ge0`$。第一根号的平方是 $`s(1-H)/(1-2c+H)\le1.12s`$，第一项的系数为 $`2-e^\lambda-s`$。放宽第二根号后，对 $`\sqrt s`$ 的二次式取最大值，得到
```math
 1-2\lambda\le (2-e^\lambda)t+
 \frac{0.28}{t}\left[\lambda-(e^\lambda-1)t^2\right].
```
右端在 $`t\ge0.5`$ 严格递增，因其导数至少为
$`2-e^{0.191}-0.28(4\cdot0.191+e^{0.191}-1)>0`$。在 $`t=0.745`$ 处，右端减左端随 $`\lambda`$ 递增，代入 $`0.191`$ 仍小于 $`-0.001`$。这就证明 (5)。

## 4　分出大正跳，保留恰好一次跳跃的失败概率

以下沿用[多门槛稿第 3、4 节](id_multiple.md)的分解，但把截断位置改到补偿后高门槛的 $`5/8`$，并加强对余项的估计。

将 $`Z`$ 写成独立和
```math
 Z=Z_0+J-A,\qquad
 \mathbb E Z_0=0,\quad \operatorname{Var}Z_0=v,\quad
 J\text{ 为跳跃测度 }\Pi\text{ 的复合泊松变量},\qquad
 A=\int x\,d\Pi .
```
这里 $`\Pi`$ 取出原跳跃测度中大于 $`\eta`$ 的全部正跳，可再取等于 $`\eta`$ 的一部分。使得
```math
 b=t+A,\qquad b_2=t'+A,\qquad \eta=5b/8 .
```
这是可行的，因为 $`\int_{x>\eta} x\,d\Pi_{\rm all}`$ 随 $`\eta`$ 递减到零，$`8\eta/5-t`$ 连续递增，从负处出发，交于原子时拆分原子即可。于是 $`Z_0`$ 的全部正跳不超过 $`\eta`$。记
```math
 \begin{gathered}
 \mu=\int d\Pi,\qquad \int x^2d\Pi=\lambda-v,\qquad
 E=\int(x-1)^2d\Pi,\qquad B=b-q,\\
 \delta=\mu-\lambda,\qquad K=\frac{\delta}{e^\delta-1},\qquad
 D=(1-K)B ,
 \end{gathered}
```
在零点取 $`K=1`$。由 $`x\ge\eta`$ 及 $`b>0.745+A`$，
```math
 A\le\frac{\lambda-v}{\eta},\qquad
 A<0.295,\qquad \mu\le A/\eta<0.64,\qquad
 1-\delta/2\le K<1.1 . \tag{7}
```
其中 $`A(0.745+A)<0.191/0.625`$，而 $`K`$ 随 $`\delta`$ 递减，下界来自 $`y\coth y\ge1`$。

令
```math
 p=\Pr(Z_0<b_2),\qquad R=\Pr(Z_0\ge b),\qquad
 r(x)=\Pr(Z_0+x<b),\qquad J_1=\int r(x)d\Pi(x).
```
在无大跳时低门槛的失败概率贡献为 $`e^{-\mu}p`$，故 $`p\le e^\mu a<0.08`$。把无大跳和恰有一次大跳时高门槛的失败也算入，由 $`2-F\le e^{-\lambda}`$ 有
```math
 e^{-\mu}(1-R+p+J_1)\le e^{-\lambda},
 \qquad K(p+J_1-R)\le\delta .
```
又 $`A-\lambda(b+b_2)=2q(A-\lambda)=q(\delta-E-v)`$，故
```math
 \begin{aligned}
 B\delta-\lambda b_2+q(E+v)&=\mu b-A=\int(b-x)d\Pi(x),\\
 b-x&\le\mathbb E(b-x-Z_0)_+\\
 &\le (b-x)r(x)+\sqrt{v r(x)(1-r(x))}.
 \end{aligned}
```
最后一步是用指示变量与 $`Z_0`$ 的协方差。合并并用 $`b-x-q(x-1)^2=B-h(x)`$，得到
```math
 \begin{aligned}
 KB(p-R)+qv&\le\lambda b_2-\int G(x,r(x))d\Pi(x),\\
 h(x)&=2\lambda x+qx^2,\\
 G(x,r)&=(h(x)-D)r+q(x-1)^2(1-r)-\sqrt{v r(1-r)} .
 \end{aligned}\tag{8}
```

### 4.1　用大跳的一次矩控制误差

我们需要
```math
 G(x,r)\ge -0.8xv\qquad(x\ge\eta,\ 0\le r\le1).
 \tag{9}
```
由 $`\mu\le(\lambda-v)/\eta^2`$ 和 (7)，
```math
 D\le\frac{b-0.309}{2}\left(\frac1{(5b/8)^2}-1\right)_+(\lambda-v)
 \le0.8(\lambda-v).
```
系数在 $`0.745\le b<8/5`$ 上递减，起点小于 $`0.788`$。故 $`x\ge1`$ 时 $`h(x)-D\ge1/2`$，而 $`0.465<x\le1`$ 时
```math
 h(x)-D\ge x^2/2+(2x-x^2-0.8)\lambda+0.8v
 \ge x^2/2-0.017+0.8v>0 .
```
将 (9) 看作关于 $`\sqrt r,\sqrt{1-r}`$ 的二次型，只须证明
```math
 (h(x)-D+0.8xv)(q(x-1)^2+0.8xv)\ge v/4 .
```
$`x\ge1`$ 时已足够。其余情况下，由柯西不等式，左端的平方根至少为
```math
 \sqrt v\left[
 \sqrt{0.8x(x^2/2-0.017)}
 +(1-x)\sqrt{0.309(0.8+0.8x)}
 \right]\ge \sqrt v/2 .
```
事实上第二个根号大于 $`0.6`$，第一个根号的导数至少为 $`1.5\sqrt{0.4x}>0.6`$，故方括号下界可取第一个根号加 $`0.6(1-x)`$ 在 $`x=0.465`$ 处的值，大于 $`0.505`$。式 (9) 得证。

## 5　无大跳时通过高门槛的代价

暂设 $`v>0`$。对 $`f(y)=(y-b_2-\eta)_+`$ 有
```math
 \eta\,\mathbb E[Z_0 f(Z_0)]\le
 v\left[\mathbb E(Z_0-b_2)_+-\mathbb E f(Z_0)\right].
 \tag{10}
```
这里保留了右边最后一项。事实上若余项是有限复合泊松，把一次跳跃移出期望，每个跳幅 $`x`$ 贡献其方差乘
```math
 \mathbb E\frac{f(Z_0+x)-f(Z_0)}x
 \ \le\ \mathbb E\frac{f(Z_0+\eta)-f(Z_0)}\eta .
```
不等式用到 $`f`$ 凸且 $`x\le\eta`$。高斯部分由分部积分得到导数，也有相同上界。一般情形先舍去绝对值过小的补偿跳跃，再取均方极限即可，因为 $`f`$ 为 Lipschitz 函数，且至多线性增长。

令
```math
 L=\left(1+\frac{\eta b}{v}\right)R .
```
单侧方差界给出
```math
 0\le L\le\frac{v+\eta b}{v+b^2}
 \le\frac{0.191+(5/8)\cdot0.745^2}{0.191+0.745^2}<0.73 .
```
由 (5)，$`b_2> -2\lambda>-\eta`$。将 (10) 中最后一项移到左侧，合并后的被积函数非负。在 $`Z_0\ge b`$ 上用下界，再用指示变量的方差，得
```math
 L(b-\eta-b_2)\le\mathbb E(Z_0-b_2)_+
 \le \sqrt{v p(1-p)}-b_2(1-p).
```
若 $`b_2\le b-\eta`$，除以 $`1-p`$ 后把左边的 $`L/(1-p)`$ 放宽为 $`L`$。若 $`b_2>b-\eta`$，直接用 $`b_2\le\sqrt{vp/(1-p)}`$。两者都得到
```math
 (1-L)b_2\le\sqrt{vp/(1-p)}-\frac38 bL . \tag{11}
```

将 (9)、(11) 代入 (8)，对 $`\sqrt p`$ 的二次式取最大值，其中 $`1/(1-p)`$ 暂当作已知的系数。再除以 $`v`$，置 $`z=v/\lambda\in(0,1]`$，得
```math
 q\le 0.8A+
 \frac{\lambda^2}{4KB(1-p)(1-L)^2}
 +L\left[\frac{KB}{v+5b^2/8}-\frac{3b}{8z(1-L)}\right].
 \tag{12}
```
我们给右端作以下放宽。
- 由 (7)，$`K\ge1-0.8A/b`$，故 $`KB\ge(0.2+0.596/b)(b-0.5+\lambda)\ge0.245+\lambda`$。最后一步用该乘积随 $`b`$ 递增。于是 $`\lambda^2/[4KB(1-p)]\le0.191^2/(4\cdot0.436\cdot0.92)<0.023`$。
- 由 $`K<1.1`$，
```math
 \frac{KB}{v+5b^2/8}
 \le\frac{1.1(b-0.5+\lambda)}{\lambda z+5b^2/8}
 \le\frac{1.1(b-0.309)}{0.191z+5b^2/8}
 \le 1.385-0.447z .
```
中间式随 $`\lambda`$ 递增，因为 $`5b^2/8>b-0.5`$。最后一个分式关于 $`z`$ 凸，故只须检查 $`z=0,1`$。在零点时对 $`b\ge0.745`$ 递减，最大值小于 $`1.383`$。在 1 时极大点为 $`0.309+\sqrt{0.309^2+0.191/0.625}`$，极大值小于 $`0.934`$。
- 由 $`t>0.745`$ 及 (7)，$`3b/8>0.279+0.375A`$，且 $`0\le A\le\min(0.295,0.411(1-z))`$。

于是 (12) 和 $`q>0.309`$ 要求下式严格为负，
```math
 \begin{aligned}
 \mathcal D(z,L,A)
 &=z\left[(0.309-0.8A-L(1.385-0.447z))(1-L)^2-0.023\right]\\
 &\quad +(0.279+0.375A)L(1-L).
 \end{aligned} \tag{13}
```
第 6 节以有理数验证该式非负。故 $`v=0`$。

### 5.1　取等

此时 $`Z_0=0`$，$`p<1`$ 强迫 $`b_2\le0`$，又 $`R=0`$。式 (8) 的左端非负，右端非正，因为第 4.1 节已证 $`h(x)-D>0`$。于是 $`b_2=0`$，且 $`\Pi`$ 几乎处处有 $`r(x)=0,\ x=1`$。全部方差为 $`\lambda`$，故 $`J=N_\lambda,\ A=\lambda`$，从而 $`t'=-\lambda,\ t=1-\lambda`$。这正是第二行，与第 2 节合起来证明了定理。

## 6　式 (13) 的有理验证

固定 $`z,L`$ 时，$`\mathcal D`$ 关于 $`A`$ 仿射。只须检查 $`A=0`$ 及一个上界，在 $`0\le z\le1/4`$ 取 $`0.295`$，在 $`1/4\le z\le1`$ 取 $`0.411(1-z)`$。代入后关于 $`z,L`$ 的次数分别至多为 2 和 3。在单位长度参数下，三次多项式的伯恩斯坦系数为两个端点值及由端点导数确定的两个内系数。二次多项式的中系数等于中点值的两倍减去两端平均值。由于基函数非负，只须验证这些系数均非负。

下列代码将 $`[0,1]`$ 四等分、$`[0,0.73]`$ 三等分，每格验证两个 $`A`$ 的取法。

~~~python
from fractions import Fraction as Q
def values(z,l,j):
    a = [0, Q('.295'), Q('.411')*(1-z)][j]
    s = Q('.309') - Q('.8')*a
    t = Q('1.385') - Q('.447')*z
    u = Q('.279') + Q('.375')*a
    w = 1-l
    return (z*((s-l*t)*w*w - Q('.023')) + u*l*w,
            z*(-t*w*w - 2*(s-l*t)*w) + u*(1-2*l))
h = Q('.73')/3
positive = []
zeros = []
for i in range(4):
    for j in [0,1 if i == 0 else 2]:
        for r in range(3):
            rows = []
            for v in range(3):
                z = Q(2*i+v,8)
                f,u = values(z,r*h,j)
                g,w = values(z,(r+1)*h,j)
                rows.append([f,f+h*u/3,g-h*w/3,g])
            for y in range(4):
                a,b,c = [row[y] for row in rows]
                for x,d in enumerate([a,2*b-(a+c)/2,c]):
                    if d > 0:
                        positive.append(d)
                    else:
                        assert d == i == r == x == y == 0
                        zeros.append((i,j,r,x,y))
print(len(positive), len(zeros), min(positive), float(min(positive)))
~~~

288 个系数中只有两个为零，均对应 $`z=L=0`$，其余最小值为 $`2266631/3375000000>0.00067`$。
