# 多门槛的完整公式、最优分布与切换窗口

**结论。** 对所有整数 $`m\ge3`$ 和所有 $`d>0`$，多门槛的极值只有两种泊松构造。第一种把失分均分给全部门槛，第二种让其中 $`m-1`$ 道必过。随 $`d`$ 增大，最优构造只切换一次。交点上恰有两种最优分布，任何其他门槛组合都不能追平。第 6 节给出完整公式及全部等号。

第 1、2 节不依赖单门槛的全局公式，直接覆盖全部充分大的 $`m`$ 和整个切换窗口。第 3 节独立计算 $`d=\mu_m`$。第 4、5 节把任意 $`m\ge3`$ 的情形归约到一个单门槛上界，再用[单门槛定理](id_variation.md)式 (26) 完成证明。

沿用[末端过渡稿](dense_edge.md)式 (5) 的记号。对 $`m\ge3`$ 和 $`d>0`$，令
```math
 u=2md,\quad a=\frac{u+\sqrt{u^2+4u}}2,\quad
 \theta=\frac1{1+a},\quad \lambda=\frac{\theta}m .
```
于是 $`0<\theta<1`$，$`u=(1-\theta)^2/\theta`$。将损失记为 $`Q=m-W_m(d)`$。

## 1　统一于整个正半轴的二选一

**定理一。** 存在绝对整数 $`m_0`$，使得对所有 $`m\ge m_0`$ 和所有 $`d>0`$，
```math
 \boxed{Q=\min\{m(1-e^{-u/m}),\, e^{-\theta/m}\}.} \tag{1}
```
每个达到最小值的分支恰给出一族等号，忽略阈值的排列后如下。

* 第一支取 $`Y=\operatorname{Pois}(u/m)-u/m`$，每个 $`c_i=-u/m`$。
* 第二支取 $`Y=-a(\operatorname{Pois}(\lambda)-\lambda)`$，$`c_1=a(\lambda-1)`$，其余 $`c_i=a\lambda`$。

这两个构造对每个 $`m\ge3`$ 都成立。两支同值时，全部等号就是这两个构造。

**归一化。** 对任何能和上述构造竞争的方案，$`\sigma^2=\operatorname{Var}Y>0`$，因为零方差时总通过数至多为 $`m-1`$。令 $`b=\sqrt{2d}/\sigma`$，将随机变量与阈值同时乘以 $`b`$，则新阈值的平均值为 $`-b(d+\sigma^2/2)\le-2d`$。再将阈值等量调高使其平均值恰为 $`-2d`$，通过概率不会下降。因此可以规定
```math
 \operatorname{Var}Y=u/m,\qquad \sum c_i=-u,\qquad c_1\le\cdots\le c_m. \tag{2}
```
两个构造的每个阈值都处在相应分布的正质量原子上，所以若归一化后只能是它们，原方案取等必有 $`b=1`$。

**证明。** 反设有 $`m\to\infty`$ 的反例，取满足 (2) 的方案，其损失至多为式 (1) 的右端，且不属于取等构造。由[末端过渡稿](dense_edge.md)定理三，两端 $`u\to0,\infty`$ 已排除。取子列使 $`u\to u_*\in(0,\infty)`$。置
```math
 q_i=\Pr(Y>c_i),\qquad L=\sum q_i\le\min(u,1).
```
再取子列使 $`q_1`$ 有极限。

### 1.1　第一道的失败概率离 1 有正距离

若 $`q_1\le1-\varepsilon`$，由单侧二阶矩界及柯西不等式，
```math
 \begin{aligned}
 u\le\sum_i(-c_i)_+
 &\le\sqrt{u/m}\sum_i\sqrt{q_i/(1-q_i)}\\
 &\le \sqrt{u(L-q_1)}+O_\varepsilon(m^{-1/2}).
 \end{aligned}
```
这里将第一项单独计入误差，其余项使用 $`(1-q_i)^{-1/2}-1\le C_\varepsilon q_i`$ 与 $`\sum q_i\le1`$。由于 $`L\le u`$，必有 $`q_1=o(1)`$、$`\sum(c_i)_+=o(1)`$。同一单侧二阶矩界还给出 $`\max_i(-c_i)_+=o(1)`$。

现在可直接套用末端过渡稿第 6.1 节从式 (34) 到式 (37) 的论证。为说明其一致性，固定该节截断幅度 $`10^{-3}`$。由 $`\operatorname{Var}Y=u/m`$，大跳强度及补偿量均为 $`O(1/m)`$，小跳方差 $`V_0=O(1/m)`$。无大跳时各条件失败概率至多为 $`e^{O(1/m)}q_1=o(1)`$，补偿后的阈值绝对值一致为 $`o(1)`$。这些正是式 (35) 和 (37) 的小量条件。式 (37) 中各系数严格正，平均通过率又至少为 $`e^{-2d}`$，故只能取第一支。

### 1.2　第一道的失败概率趋于 1

令 $`Z=-Y/a,\ t_i=-c_i/a`$，则
```math
 \operatorname{Var}Z=\lambda,\qquad \sum t_i=1-\theta,\qquad
 t_1\ge\cdots\ge t_m.
```
记 $`P=\Pr(Z\ge t_1)=1-q_1=o(1)`$。其余各阈值的总失败概率至多为 $`P`$。故
```math
 \sum_{i\ge2}(t_i)_+\le \sqrt{\frac{\lambda(m-1)P}{1-P}}=o(1),\qquad
 t_1\ge1-\theta-o(1).
```
由于 $`\theta\to\theta_*\in(0,1)`$，
```math
 1-e^{-\lambda}\le P\le\lambda/(\lambda+t_1^2)=O(\lambda),\qquad t_1\le1+o(1).
```
此处 $`m\lambda`$ 有非零极限，需重新检查末端过渡稿第 6.2 节的吸收估计。

设 $`q=(1-\theta)/2`$，固定小常数 $`\eta>0`$。分离 $`Z`$ 中大于 $`\eta`$ 的正跳得 $`Z=Z_0+J-A`$，其中 $`J`$ 的跳跃测度为 $`\Pi`$，$`Z_0`$ 独立且中心化。记
```math
 \mu=\int d\Pi,\quad A=\int x\,d\Pi,\quad E=\int(x-1)^2d\Pi,\quad
 V_0=\operatorname{Var}Z_0,\quad b_i=t_i+A.
```
有 $`\mu\le\lambda/\eta^2,\ A\le\lambda/\eta`$，因而 $`b_1-q\ge q-o(1)`$，$`b_1\le1+o(1)`$。定义
```math
 p=\sum_{i\ge2}\Pr(Z_0<b_i),\quad
 J_1=\int\Pr(Z_0+x<b_1)d\Pi(x),\quad R_0=\Pr(Z_0\ge b_1).
```
由无大跳事件得 $`p\le e^\mu P=O(\lambda)`$。式 (40) 及其后第一个移项不等式仍成立，
```math
 \begin{aligned}
 A-\lambda\sum_i b_i&=q(\mu-\lambda-E-V_0),\\
 (b_1-q)(\mu-\lambda)&\le
 (b_1-q-q\eta^2)J_1+\sqrt{\mu V_0J_1}
 +\lambda\sqrt{2mV_0p}-qV_0 .
 \end{aligned}
```
其中两个根号项之和至多为 $`qV_0/2+O_{u_*}(\mu J_1+m\lambda^2p)`$。由于 $`q`$、$`b_1-q`$ 有正下界，$`\mu+m\lambda^2=o(1)`$，故存在只依赖 $`u_*`$ 的 $`c>0`$，对固定小 $`\eta`$ 及充分大的 $`m`$，
```math
 \mu-\lambda\le (1-c\eta^2)J_1+o(1)p-cV_0. \tag{3}
```
分离 $`Z_0`$ 中小于 $`-\eta`$ 的跳跃，它们中心化后至多贡献 $`V_0/\eta=o(1)`$。余项的四阶矩至多为 $`(\eta^2+3V_0)V_0`$，所以
```math
 R_0\le C_{u_*}(\eta^2+3V_0)V_0 .
```
先选定 $`\eta`$ 使 $`C_{u_*}\eta^2<c/4`$，再令 $`m`$ 充分大。考虑无正大跳及恰一次正大跳两个事件，得到
```math
 J_1+p-R_0\le e^{\mu-\lambda}-1=(1+o(1))(\mu-\lambda).
```
与式 (3) 比较，只可能 $`J_1=p=V_0=0`$、$`\mu=\lambda`$。这时 $`b_1\le x`$ 对 $`\Pi`$ 几乎处处成立，且其余 $`b_i\le0`$。于是 $`A\ge\mu b_1\ge\lambda\sum b_i`$，由上面的恒等式知 $`E=0`$。故每个正大跳都恰为 1，$`\sum b_i=1`$，只能有 $`b_1=1`$、其余 $`b_i=0`$。得到第二支，矛盾。定理得证。

## 2　切换点和临界窗口

对所有 $`m\ge3`$，两条候选曲线恰有一个交点 $`u_m`$。当 $`u\le1/2`$ 时第一支损失至多为 $`1/2`$，第二支至少为 $`e^{-1/3}`$。当 $`u\ge2`$ 时第一支损失大于 1。在 $`[1/2,2]`$ 上，第一支损失的导数至少为 $`e^{-2/3}`$，第二支至多为 $`1/(3m)`$，因为 $`\theta\le1/2`$ 且 $`-\theta'=\theta^2/(1-\theta^2)`$。

由泰勒展开，写 $`\theta_1=\theta(1)=(3-\sqrt5)/2`$，得
```math
 u_m=1+\frac{1/2-\theta_1}{m}+O(m^{-2}).
```
特别地，$`m\to\infty`$，若 $`2md=1+\xi/m+o(1/m)`$，则
```math
 W_m(d)=m-1+\frac{\max\{1/2-\xi,\theta_1\}}m+o(1/m).
```
两个构造的方差相同，但通过概率的分配发生突变。跨过临界点后，原先均分给全部门槛的损失集中到一道门槛上。定理一排除了在这个窗口中再插入其他最优分布的可能性。

## 3　对每个 $`m\ge3`$ 计算 $`d=\mu_m`$

**定理二。** 只要 $`m\ge3`$ 且
```math
 2md\ge 289/60,\qquad\text{即}\quad\theta\le 0.15,
```
就有 $`W_m(d)=m-e^{-\lambda}`$，第二支为唯一最优方案。特别地，对 $`\mu_m=(m-1)\log(m/(m-1))`$，
```math
 \boxed{W_m(\mu_m)=m-\exp\!\left[-\frac{\theta(2m\mu_m)}m\right]\quad(m\ge3).}
```
事实上 $`\mu_m`$ 递增，$`2m\mu_m\ge12\log(3/2)>289/60`$。这里用 $`\theta(u)`$ 表示开头给出的函数。随 $`m`$ 增长，这个值为 $`m-1+1/(2m^2)+O(m^{-3})`$。

本节证明对小门槛数也适用。下文全部有限小数都表示精确有理数。

### 3.1　有上界的跳跃如何比较

设 $`X`$ 是中心化无穷可分随机变量，方差为 $`v`$，所有正跳不超过 $`\eta>0`$。对任意 $`z`$，
```math
 \mathbb E(X-z)_+^2
 \le\mathbb E\left(\eta\operatorname{Pois}(v/\eta^2)-v/\eta-z\right)_+^2. \tag{4}
```
为证此式，先取有限多个跳幅 $`x_j\ne0`$，方差贡献为 $`v_j`$。将各跳强度同时乘以 $`1-s`$，另加独立的幅度 $`\eta`$、强度 $`sv/\eta^2`$ 的跳跃，保持中心化，所得随机变量记为 $`X_s`$。设 $`f(y)=(y-z)_+^2`$，对泊松级数逐项求导，得
```math
 \frac{d}{ds}\mathbb E f(X_s)
 =\sum_j v_j\mathbb E\left[D_\eta f(X_s)-D_{x_j}f(X_s)\right],
 \qquad
 D_xf(y)=\frac{f(y+x)-f(y)-xf'(y)}{x^2}.
```
各级数和导数在 $`0<s<1`$ 的紧子区间上由泊松系列乘多项式控制。由于
$`D_xf(y)=2\int_0^1(1-h)\mathbf1_{\{y+hx>z\}}dh`$ 随 $`x`$ 递增，导数非负。一般情形将[末端过渡稿](dense_edge.md)式 (20) 的有限方差测度用总质量相同、支撑于 $`(-\infty,\eta]\setminus\{0\}`$ 的有限原子测度弱逼近。该稿的特征函数公式给出依分布收敛，左端的下半连续性即得式 (4)。

取 $`z=2\eta-v/\eta`$，用 $`(k-2)_+^2\le k(k-1)(k-2)/6`$ 对非负整数 $`k`$ 成立，得
```math
 \Pr(X\ge b)\le \frac{v^3}{6\eta^4(b-2\eta+v/\eta)^2}\qquad(b>2\eta). \tag{5}
```

### 3.2　第一道门槛的位置

按式 (2) 归一化，设总损失不超过 $`e^{-\lambda}`$，仍用第 1.2 节的记号。现在
```math
 \lambda\le0.05,\quad (m-1)\lambda^2\le0.005,\quad
 0.425\le q=(1-\theta)/2\le0.5.
```
令 $`H=1-e^{-\lambda}`$，则 $`P\ge H`$，其余各道的总损失不超过 $`P-H`$。任一其余门槛的损失还至多为 $`\min(P,1-P)\le1/2`$。由单侧二阶矩界，
```math
 t_1\ge0.85-\sqrt{2(m-1)\lambda P}>0.30,\qquad P\le\frac{\lambda}{\lambda+t_1^2}.
```
代入第二式又得 $`t_1\ge0.85-0.10/t_1`$，所以 $`t_1>0.70`$。故
```math
 P-H\le\lambda(1/0.70^2-0.975)<1.066\lambda<0.054,
```
从而
```math
 0.77<0.85-\sqrt{\frac{1.066(m-1)\lambda^2}{0.946}}
 \le t_1\le \sqrt{\lambda/(e^\lambda-1)}\le1. \tag{6}
```
左侧再次使用其余门槛的总损失限制。

### 3.3　保留一次跳跃中的方差

沿用第 1.2 节的分解，取 $`\eta=0.37`$。为简写置 $`v=V_0,\ B=b_1-q,\ \delta=\mu-\lambda`$。由式 (6)，
```math
 \mu\le\frac{\lambda-v}{\eta^2}<0.366,\quad
 0.27<B\le0.575+0.05/\eta,\quad p\le e^\mu(P-H)<0.08 .
```
置 $`k=\delta/(e^\delta-1)`$，在零处取 1。由于 $`-0.05\le\delta<0.316`$，
```math
 0.84<k<1.026,\qquad k\ge 1-\delta/2.
```
后一式由 $`y\coth y\ge1`$ 得到。记 $`D=(1-k)B`$。于是
```math
 D\le(2.241\lambda-2.59v)_+ . \tag{7}
```
确实，当 $`\delta>0`$ 时，用 $`D\le B\delta/2`$ 及上面对 $`\mu,B`$ 的界即可。

令 $`r(x)=\Pr(Z_0+x<b_1)`$，$`h(x)=\theta x+qx^2`$。在第 1.2 节估计 $`\mu b_1-A`$ 时，对每个跳幅保留指示变量的精确方差，
```math
 b_1-x\le\mathbb E(b_1-x-Z_0)_+
 \le (b_1-x)r(x)+\sqrt{v r(x)(1-r(x))}.
```
用该节恒等式及 $`J_1+p-R_0\le e^\delta-1`$，得到
```math
 \begin{aligned}
 kB(p-R_0)+qv
 &\le\lambda\sum_{i\ge2}b_i-\int G(x,r(x))\,d\Pi(x),\\
 G(x,r)&=(h(x)-D)r+q(x-1)^2(1-r)-\sqrt{v r(1-r)} .
 \end{aligned}\tag{8}
```
这里使用 $`b_1-x-q(x-1)^2=B-h(x)`$。

下节将验证
```math
 G(x,r)\ge-2x^2v \qquad (x\ge0.37,\ 0\le r\le1). \tag{9}
```
先由它结束证明。利用 $`p<0.08`$，
```math
 \lambda\sum_{i\ge2}b_i
 \le\lambda\sqrt{(m-1)vp/0.92}\le0.21p+0.007v .
```
另一方面，式 (5) 与 $`b_1>0.77`$ 给出
```math
 kBR_0
 \le\frac{1.026(b_1-0.425)v^2}{6\eta^4(b_1-2\eta+v/\eta)^2}\,v
 \le0.29 v.
```
中间系数在此范围内随 $`v`$ 递增、随 $`b_1`$ 递减，故代入 $`v=0.05,\ b_1=0.77`$ 即可。将这些界代回式 (8)，得
```math
 0.84\cdot0.27p+0.425v\le0.21p+(0.007+0.29+0.10)v .
```
所以 $`p=v=0`$。下节还会证明 $`h(x)-D>0`$，于是式 (8) 强迫 $`J_1=E=0`$。与第 1.2 节结尾相同，得到第二支且唯一。

### 3.4　式 (9) 的有理数验算

令 $`H_x=h(x)-D`$，$`L_x=0.425(x-1)^2`$。只需验证 $`H_x>0`$ 及
```math
 (H_x+2x^2v)(L_x+2x^2v)\ge v/4 .
```
这样即可对 $`\sqrt r,\sqrt{1-r}`$ 用二次型非负性。当 $`x\ge1`$ 时，$`H_x\ge0.425x^2-0.1121>0.31`$，显然成立。以下限于 $`0.37\le x\le1`$。

若 $`D\le0`$，则 $`H_x\ge x^2/2`$。若 $`D>0`$，由 $`\theta\ge3\lambda`$ 及式 (7)，
```math
 H_x\ge \frac{x^2}2+(3x-1.5x^2-2.241)\lambda+2.59v
 \ge 0.425x^2+0.15x-0.1121+2.59v .
```
两个下界均写作 $`g(x)+cv`$，其中 $`g(x)>0`$。由于 $`v\le0.05`$，只需
```math
 F(x)=(20g(x)+c+2x^2)L_x+2x^2g(x)-1/4\ge0 .
```
当 $`c=0`$ 时，$`F(x)=5.1x^2(1-x)^2+x^4-1/4`$，在该区间上递增且左端为正。当 $`c=2.59`$ 时，置 $`x=0.37+0.63y`$，将 $`F`$ 展成基底 $`\binom4j y^j(1-y)^{4-j}`$，由低到高的系数为
```math
 0.238845033125,\quad 0.301170815,\quad
 0.23393438,\quad 0.069173,\quad 0.6758 .
```
它们全部为正，完成式 (9) 的验证。

## 4　所有 $`m\ge3`$ 的集中失分情形

**定理三。** 设 $`m\ge3`$，$`d>0`$，某方案的损失至多为式 (1) 右端。若有一道门槛的失败概率达到 $`1-1/m`$，则该方案只能是第二支。

先在归一化条件 (2) 下证明。若原方案的方差并非 $`2d`$，可先同步缩放，再仅调高其余 $`m-1`$ 道阈值直到满足式 (2)，保持第一道失败率不变。由归一化后的唯一性和第二支的原子位置，原方案也必须已经归一化。

### 4.1　条件化后排除中间位置

取第 1.2 节的 $`Z,t_i,P,q`$，此时 $`P\le1/m`$。记 $`H=1-e^{-\lambda}`$。仍有 $`P\ge H`$，其余门槛的总失分至多为 $`P-H`$。由于 $`u\ge1-1/m\ge2/3`$，$`\theta<0.46`$。事实上 $`m(1-e^{-u/m})\ge1-1/m`$，故
```math
 u\ge 1-\frac1m+\frac{(1-1/m)^2}{2m}\ge\frac{20}{27},\qquad\theta<0.45 .
```
设 $`y=\mathbb E(Z\mid Z\ge t_1)\ge t_1>0`$。在 $`Z<t_1`$ 的条件下，均值为 $`-Py/(1-P)`$，方差至多为 $`(\lambda-Py^2/(1-P))/(1-P)`$，其余门槛的总失分至多为 $`(P-H)/(1-P)`$。条件化后使用单侧二阶矩界，得
```math
 \begin{aligned}
 1-\theta
 &\le t_1-\frac{(m-1)P}{1-P}y+
 \sqrt{\frac{(m-1)(P-H)}{(1-P)(1-2P+H)}}
 \sqrt{\lambda-\frac P{1-P}y^2}\\
 &\le\frac{1-mP}{1-P}t_1+
 \sqrt{\frac{(m-1)(P-H)}{(1-P)(1-2P+H)}}
 \sqrt{\lambda-\frac P{1-P}t_1^2}.
 \end{aligned}\tag{10}
```
因此由柯西不等式，
```math
 \frac{(1-\theta)^2}\lambda\le F(P):=
 \frac{(1-mP)^2}{P(1-P)}
 +\frac{(m-1)(P-H)}{(1-P)(1-2P+H)} .
```
后者在 $`[H,1/m]`$ 上凸。第一项等于 $`1/P+(m-1)^2/(1-P)-m^2`$，第二项是三个非负递增凸函数之积。

下面验证 $`P<\lambda(1+\lambda)`$。若右端大于 $`1/m`$ 则显然。否则由凸性，只须在 $`1/m`$ 和 $`\lambda(1+\lambda)`$ 两点证明 $`F`$ 严格小于左端。第一点有
```math
 F(1/m)/m=\frac{1-mH}{m-2+mH}\le\frac{1-0.925\theta}{1+0.925\theta}
 <\frac{(1-\theta)^2}\theta .
```
最后一式可分 $`\theta\le1/3`$ 与 $`1/3\le\theta\le0.45`$ 两段直接看出。第二点处，左端减去 $`F`$ 第一项等于
```math
 \frac{2\theta(1-\theta)-\lambda[(2+\lambda)(1-\theta)^2+\theta^2]}
 {(1+\lambda)(1-\lambda-\lambda^2)}>0.8\theta ,
```
这里用 $`\lambda\le\theta/3`$、$`\theta\le0.45`$。而第二项至多为
$`1.5\theta\lambda/((1-\lambda-\lambda^2)(1-\lambda-2.5\lambda^2))<0.35\theta`$。

现在 $`1-P>1-0.5175/m`$。若 $`u\le0.955`$，则 $`m(1-e^{-u/m})\le0.955-0.407/m<1-0.5175/m`$，矛盾。综上，
```math
 \theta<0.39,\quad \lambda<0.13,\quad P<0.147,\quad P-H\le1.5\lambda^2<0.026 . \tag{11}
```
再由式 (10)，其根号乘积小于 $`0.121`$，故 $`t_1>0.48`$。记 $`s=(m-1)(P-H)/((1-P)(1-H))`$，则式 (10) 中第一项系数为 $`1-(m-1)(e^\lambda-1)-s`$，第一个根号的平方为 $`s(1-H)/(1-2P+H)\le1.1s`$。对 $`s\ge0`$ 极大化，得
```math
 1-\theta\le
 [1-(m-1)(e^\lambda-1)] t_1
 +1.1\frac{\lambda-(e^\lambda-1)t_1^2}{4t_1}.
```
右端在 $`t_1\ge0.48`$ 递增。若 $`t_1\le x=0.82`$，用 $`e^\lambda-1\ge\lambda(1+\lambda/2)`$，将右端减去左端后至多为
```math
 x[1-(\theta-\lambda)(1+\lambda/2)]
 +\frac{1.1\lambda}{4x}[1-(1+\lambda/2)x^2]-1+\theta<0 .
```
该式对 $`\theta,\lambda`$ 分别递增，代入 $`0.39,0.13`$ 即得。故 $`t_1>0.82`$。

### 4.2　将截断位置选在补偿后门槛的中点

分离正大跳时，取截断 $`\eta`$ 恰使
```math
 b=b_1=t_1+A=2\eta .
```
这是可行的，因为 $`\int_{x>\eta}x\,d\Pi_{\rm all}`$ 随 $`\eta`$ 递减到零，$`2\eta-t_1`$ 连续递增，若在原子处相交，则将该原子的强度拆成两份。于是分离出的跳幅均至少为 $`\eta`$，余项 $`Z_0`$ 的正跳均不超过 $`\eta`$。

仍用第 3.3 节的 $`v,B,\delta,k,D`$。式 (8) 原样成立。现在
```math
 \mu\le\min\!\left(\frac{4(\lambda-v)}{b^2},\,\frac{2(b-0.82)}b\right)<0.5 .
```
第一项来自方差，第二项来自 $`A=b-t_1`$，最后一个界按 $`b\ge1.09`$ 或 $`b<1.09`$ 即得。由此及式 (11)，
```math
 0.75\le k\le1.07,\quad p\le e^\mu(P-H)<0.042,\quad
 D\le1.275(\lambda-v).
```
最后一式用 $`D\le (b-0.305)(4/b^2-1)_+(\lambda-v)/2`$，其中系数在 $`b\ge0.82`$ 上递减。

式 (9) 可以加强为
```math
 G(x,r)\ge -1.5 x^2v,\qquad x\ge b/2>0.41 . \tag{12}
```
事实上当 $`x\ge1`$ 时，$`h(x)-D\ge0.5-1.275\cdot0.13>1/6`$，二次型判据立即给出。若 $`0.41\le x\le1`$，则由 $`\theta\ge3\lambda`$，
```math
 h(x)-D\ge x^2/2+(3x-1.5x^2-1.275)\lambda+1.275v
 \ge x^2/2-0.04+1.27v>0 .
```
由柯西不等式，
```math
 \begin{aligned}
 &\sqrt{(h(x)-D+1.5x^2v)(q(1-x)^2+1.5x^2v)}\\
 &\ge\sqrt v\left[x\sqrt{0.75x^2-0.06}
 +(1-x)\sqrt{0.305(1.27+1.5x^2)}\right]\ge \sqrt v/2 .
 \end{aligned}
```
最后一行的第一项在 $`x=0.41`$ 大于 $`0.105`$，导数至少为 $`2\sqrt{0.75}x>0.70`$，第二项至少为 $`0.68(1-x)`$。这就验证了式 (12)。

### 4.3　用其余门槛支付无大跳时的通过概率

设 $`v>0`$。余项满足如下不等式，对任何实数 $`z`$ 都有
```math
 \eta\,\mathbb E[Z_0(Z_0-z-\eta)_+]\le v\mathbb E(Z_0-z)_+. \tag{13}
```
对跳幅为 $`x_j\le\eta`$、方差贡献为 $`v_j`$ 的有限复合泊松，令 $`f(y)=(y-z-\eta)_+`$，逐项移去一次跳跃得
```math
 \mathbb E[Z_0 f(Z_0)]
 =\sum_j v_j\,\mathbb E\frac{f(Z_0+x_j)-f(Z_0)}{x_j}.
```
由凸性，该差商至多为 $`(Z_0-z)_+/\eta`$。一般情形用式 (4) 的同方差逼近。左端的连续被积函数有下界，右端由一致二阶矩界收敛，故不等式保持。

记 $`L=b^2R_0/(2v)`$，由单侧二阶矩界 $`0\le L<1/2`$。对 $`i\ge2`$，设 $`p_i=\Pr(Z_0<b_i)`$。若 $`b_i\ge-\eta`$，则式 (13) 左端被积函数非负，在 $`Z_0\ge b`$ 上至少为 $`\eta b(b-\eta-b_i)`$。故
```math
 L(b/2-b_i)\le\mathbb E(Z_0-b_i)_+
 \le \sqrt{v p_i(1-p_i)}-b_i(1-p_i).
```
由于 $`p_i<1/2`$ 而 $`L<1/2`$，移项后可以写成
```math
 (1-L)b_i\le\sqrt{v p_i/(1-p_i)}-Lb/2 . \tag{14}
```
当 $`b_i\le b/2`$ 时这是将左端第一式除以 $`1-p_i`$ 后放宽。若 $`b_i>b/2`$，则由单侧二阶矩界 $`b_i\le\sqrt{vp_i/(1-p_i)}`$ 即得。若 $`b_i<-\eta`$，式 (14) 自动成立。

将式 (14) 求和，代入式 (8)，用式 (12) 及 $`R_0=2vL/b^2`$，再极大化关于 $`\sqrt p`$ 的二次式，得到
```math
 q\le 1.5(\lambda-v)
 +\frac{\lambda(\theta-\lambda)}{4 kB(1-p)(1-L)^2}
 +\left[\frac{2kB}{b^2}-\frac{(\theta-\lambda)b}{2v(1-L)}\right]L.
```
这里极大化时把 $`1-p`$ 的倒数看作已知系数。由 $`B\ge0.32+\theta/2`$，$`\lambda(\theta-\lambda)\le2\theta^2/9`$，有
```math
 \frac{\lambda(\theta-\lambda)}{4 kB(1-p)}\le
 \frac{2\cdot0.39^2/9}{4\cdot0.75\cdot0.515\cdot0.958}<0.023,
 \qquad \frac{2kB}{b^2}\le\frac{2\cdot1.07\cdot0.515}{0.82^2}<1.64 .
```
置 $`z=v/\lambda\in(0,1]`$，利用 $`\theta-\lambda\ge2\lambda`$，故
```math
 q\le 0.205(1-z)+4\cdot0.023+
 \left[1.64-\frac{0.82}{z(1-L)}\right]L
 \le0.297 .
```
最后一步来自
$`0.205z+0.82L/[z(1-L)]\ge2\sqrt{0.205\cdot0.82L/(1-L)}\ge1.64 L`$。
这与 $`q\ge0.305`$ 矛盾。因此 $`v=0`$，此时 $`p<1`$ 给出其余 $`b_i\le0`$，且 $`R_0=0`$。再由式 (8) 和 $`h(x)-D>0`$ 得 $`J_1=E=0`$，只可能为第二支。定理三得证。

## 5　所有门槛数的结论只依赖一个单门槛值

**定理四。** 若 $`W_1(0.24)=e^{-0.48}`$，则定理一对每个 $`m\ge3`$ 都成立，包括全部等号。

### 5.1　分散失分迫使所有失分很小

设某一归一化方案的总损失 $`L=\sum q_i`$ 不高于式 (1) 右端，且 $`q_1<1-1/m`$。仍记 $`Z=-Y/a,\ t_i=-c_i/a`$，故 $`q_i=\Pr(Z<t_i)`$，$`\operatorname{Var}Z=\lambda`$，$`\sum t_i=1-\theta`$。下面证明
```math
 q_m\ge \frac{u}{m+u}. \tag{15}
```
这一结论只用均值和方差。

令 $`J`$ 是失败道数，$`\Pr(J\ge j)=q_j`$。记 $`z_j=\mathbb E(Z\mid J=j)`$，空层向上复制，即 $`z_j=z_{j-1}`$。由于 $`q_1<1`$，最上层非空。于是 $`z_0\ge\cdots\ge z_m`$ 且 $`t_i\le z_{i-1}`$。设 $`h_j=z_{j-1}-z_j`$，则
```math
 z_J=\sum_{j=1}^m h_j(q_j-\mathbf1_{\{J\ge j\}}),\qquad
 1-\theta\le\sum_{i=1}^m z_{i-1}
 =\sum_{j=1}^m (m q_j-m+j)h_j. \tag{16}
```
各中心化指示变量的协方差非负，且 $`\operatorname{Var} z_J\le\lambda`$。在右端，$`j=1`$ 的系数非正。对于 $`2\le j\le m-2`$，由 $`jq_j\le L<1`$ 及 $`j(m-j)\ge m`$，系数也非正。只须考虑最后两项。

写 $`s=q_{m-1},\ r=q_m`$。若 $`ms-1\le(m-1)r`$，则 $`ms-1\le mr(1-s)/(1-r)`$。因此式 (16) 右端至多为
```math
 \frac{mr}{1-r}\sum_{j=1}^m(1-q_j)h_j
 =\frac m{1-r}\mathbb E[Z\mathbf1_{\{J<m\}}]\le m\sqrt{\frac{\lambda r}{1-r}} .
```
平方移项便得式 (15)。

若 $`ms-1>(m-1)r`$，则 $`(m-1)s+r\le L<1`$，所以 $`0\le r<1/(m^2-m+1)`$。从 $`z_J`$ 的表示中只保留最后两项，所得中心化随机变量 $`Z'`$ 的方差不增，且在 $`J<m-1,\ J=m-1,\ J=m`$ 上分别为常数。将前两常数按 $`m-1,1`$ 加权相加，恰为式 (16) 右端的最后两项。用柯西不等式，
```math
 m u=\frac{(1-\theta)^2}{\lambda}\le
 \operatorname{Var}\left[
 \frac{m-1}{1-s}\mathbf1_{\{J<m-1\}}+\frac1{s-r}\mathbf1_{\{J=m-1\}}
 \right]=\frac{(m-1)^2}{1-s}+\frac1{s-r}-m^2 .
```
在当前范围右端随 $`s`$ 递增，代入 $`s=(1-r)/(m-1)`$ 后关于 $`r`$ 凸。两个端点 $`r=0,\ 1/(m^2-m+1)`$ 分别给出 $`1/(m-2),\ m/(m-1)`$，均小于 $`m-1`$。但 $`m u\ge mL\ge m(m-1)s>m-1`$，矛盾。故式 (15) 总成立。

进一步，
```math
 u<\frac m{m-1},\qquad
 q_1\le \min\{m(1-e^{-u/m}),e^{-\theta/m}\}
 -\frac{(m-1)u}{m+u}<0.38 . \tag{17}
```
第一式来自 $`mq_m\le L<1`$。为验证后一式，置 $`U=1.08`$。若 $`u\le U`$，取第一支，所得上界随 $`u`$ 递增，因为 $`e^x\le(1+x)^2`$ 对 $`0\le x\le1`$ 成立。代入 $`U`$ 并作三阶泰勒上界得到
```math
 q_1\le \frac{U(1+U)}{m+U}-\frac{U^2}{2m}\left(1-\frac{U}{3m}\right)<0.38 .
```
直接代入 $`m=3,4`$ 可验，$`m\ge5`$ 时只取第一项就够。若 $`u>U`$，对 $`m\ge4`$ 用 $`q_1\le1-3U/(4+U)<0.38`$。对 $`m=3`$，由 $`u<1.5`$ 得 $`\theta>0.31`$，故 $`q_1\le e^{-0.31/3}-2U/(3+U)<0.38`$。

**无条件推论。** 若 $`m\ge3`$ 且 $`d\ge1/[2(m-1)]`$，则 $`W_m(d)=m-e^{-\lambda}`$ 且第二支唯一。此时 $`u\ge m/(m-1)`$，式 (17) 已经排除分散失分，直接用定理三即可。这个范围覆盖第 3 节的全部结论，包括 $`d=\mu_m`$。第 3 节给出另一种不依赖分层估计的证明。

### 5.2　单门槛内点的等号自动唯一

设 $`C_0>0`$，只假设 $`W_1(C_0/2)=e^{-C_0}`$。由第 1 节的归一化，$`W_1(C/2)`$ 等价于在中心化、方差为 $`C`$ 的无穷可分随机变量中最大化 $`\Pr(Y\le-C)`$。对 $`0<C<C_0`$，给 $`Y`$ 加独立的中心化单位跳，强度 $`C_0-C`$。若没有新跳，原成功事件仍然成功。故
```math
 \Pr(Y\le-C)\le e^{-C}.
```
若取等，则 $`\Pr(Y\le-C-1)=0`$，否则恰有一次新跳也能有正概率成功。因此没有高斯部分或负跳，任何这样的独立成分都会使分布向下无界。已有的单位跳可以全部剥去。确实，写 $`Y=Y'+N-\alpha`$，其中 $`N\sim\operatorname{Pois}(\alpha)`$，则 $`Y'\le-(C-\alpha)-1`$ 的概率为零，故
```math
 \Pr(Y'\le-(C-\alpha))=e^{-(C-\alpha)} .
```
若尚有方差，重记剩余的随机变量和方差为 $`Y,C`$，此时没有幅度 1 的跳。

设 $`\Pi`$ 为其跳跃测度。取远离 0 和 1 的有界集合 $`A`$，使 $`w=\int_A x^2d\Pi>C/2`$。令 $`h(x)=x/(1-x)`$，将 $`A`$ 上的跳跃测度乘以 $`e^{sh(x)}`$，保持原来的补偿量不变。所得随机变量记为 $`Y_s`$，置
```math
 p_s=\Pr(Y_s\le-C),\quad
 B_s=C+\int_A x(e^{sh}-1)d\Pi,\quad
 V_s=C+\int_A x^2(e^{sh}-1)d\Pi.
```
中心化后，事件是通过阈值 $`-B_s`$，方差为 $`V_s`$。对充分小的 $`|s|`$，由 $`0<B_s^2/V_s<C_0`$，故 $`\log p_s+B_s^2/V_s`$ 在零点取极大。然而写 $`N`$ 为原跳跃计数测度，泊松测度变换的权重为 $`\exp(s\int_A h\,dN-\int_A(e^{sh}-1)d\Pi)`$，所以
```math
 \left.\frac{d^2}{ds^2}\right|_{s=0}
 \left(\log p_s+\frac{B_s^2}{V_s}\right)
 =
 \operatorname{Var}\left(\int_A h\,dN\,\Big|\,Y\le-C\right)
 -\int_A (1-x)^2 h^2\,d\Pi
 +\frac{2}{C}\left(\int_A x(1-x)h\,d\Pi\right)^2
 \ge -w+\frac{2w^2}C>0 .
```
这里 $`A`$ 上强度有限且 $`h`$ 有界，求导由泊松指数矩保证。矛盾说明原分布只能有单位跳，证明了内点唯一性。

### 5.3　严格凹性锁定全部阈值

令 $`C_0=0.48`$。按假设和第 5.2 节，单门槛在 $`0<C<C_0`$ 上取值 $`e^{-C}`$ 且等号唯一。对第 5.1 节的各个阈值，式 (17) 给出 $`q_i<0.38<1-e^{-C_0}`$。因此
```math
 \frac{t_i}{\sqrt\lambda}\le f(q_i),\qquad
 f(x)=\sqrt{-\log(1-x)} .
```
事实上 $`t_i\le0`$ 时显然，否则先由单门槛在 $`C_0`$ 处的界得 $`t_i^2/\lambda<C_0`$，再用内点结论。函数 $`f`$ 在 $`[0,0.38]`$ 上严格凹，因为 $`-\log(1-0.38)<1/2`$，故
```math
 \sqrt{u/m}=\frac{\sum t_i}{m\sqrt\lambda}
 \le\frac1m\sum f(q_i)
 \le f(L/m)\le\sqrt{u/m}.
```
于是全部取等，失败概率全部相同，阈值也全部相同，且单门槛只能取单位跳等号。还原第 1 节的尺度，恰为第一支。结合定理三和归一化前的等号讨论，定理四得证。

## 6　任意门槛数的完整公式

**定理五。** 对每个整数 $`m\ge3`$ 和任意实数 $`d`$，有
```math
 \boxed{\displaystyle
 W_m(d)=
 \begin{cases}
 m,& d\le0,\\[2pt]
 \max\{m e^{-2d},\ m-e^{-\lambda}\},&d>0,
 \end{cases}
 \qquad
 \lambda=\frac{1}{m(1+md+\sqrt{m^2d^2+2md})}\quad(d>0).
 }\tag{18}
```
对 $`d>0`$，置 $`a=md+\sqrt{m^2d^2+2md}`$，令 $`u_m`$ 为第 2 节的唯一交点。忽略阈值的排列，全部取等方案如下。

| 范围 | 最优分布 $`Y`$ | 阈值 |
|---|---|---|
| $`2md<u_m`$ | $`\operatorname{Pois}(2d)-2d`$ | 全部为 $`-2d`$ |
| $`2md>u_m`$ | $`-a(\operatorname{Pois}(\lambda)-\lambda)`$ | 一个 $`a(\lambda-1)`$，其余为 $`a\lambda`$ |
| $`2md=u_m`$ | 上述两种分布均可 | 须用相应一行的阈值 |

若 $`d=0`$，唯一等号是 $`Y=0`$ 且所有阈值为零。若 $`d<0`$，在原均值、方差和阈值约束下，等号恰好要求 $`\operatorname{ess\,sup}Y\le\min_i c_i`$。

**证明。** [单门槛定理第 7 节](id_variation.md)式 (26) 对整个正半轴成立。取 $`C=0.48<C_*`$，得 $`W_1(0.24)=e^{-0.48}`$，恰为定理四的假设。故式 (1) 及第 1 节的等号分类对每个 $`m\ge3`$ 成立，结合第 2 节的唯一交点即得正半轴结论。对 $`d\le0`$，取 $`Y=0`$、$`c_i=-d`$ 即可全部通过。等号要求每道门槛都以概率 1 通过，所以必须且只须满足上述本质上确界条件。特别地，$`d=0`$ 时每个 $`c_i\ge\mathbb EY=0`$，但平均值为 $`-\operatorname{Var}(Y)/2\le0`$，故只能全为零且方差为零。
