# 固定无理扣减的整数行，损失指数能落在哪里？

固定无理数 $`a>0`$，$`N`$ 为正整数，令
```math
t=N\sqrt{2aN},\qquad
E_N=\frac a2N(N-1)(2N-1)-
\max_{\sum x_i=t,\ x_i\ge0}\sum_{i<j}\max(0,\lfloor x_ix_j-a\rfloor).
```
允许任意有限多项。本文证明，对每个 $`\eta>0`$，
```math
\boxed{\qquad
\frac1X\#\{1\le N\le X:E_N\le N^{1/2-\eta}\}
\longrightarrow0 .\qquad} \tag{1}
```

在另一端，我们证明对每个固定无理数和每个 $`\eta>0`$，
```math
\boxed{\qquad
\frac1X\#\{1\le N\le X:E_N>N^{3/4+\eta}\}\longrightarrow0 .
\qquad} \tag{2a}
```
所以将 $`N`$ 在 $`2,\ldots,\lfloor X\rfloor`$ 内均匀抽样，$`\log(1+E_N)/\log N`$ 的任何弱子列极限都支撑在 $`[1/2,3/4]`$。由[有理逼近给出的子列](even_law.md)可知某些固定无理数确能达到 $`1/2`$。这两个结论均不要求 $`a`$ 的无理性指数有限。

第 13 节还会给出 (2a) 的例外比例上界，它在任意固定正紧区间内对扣减参数一致，包含有理数。若要求逐行成立，第 14 节给出同样对参数一致的 $`6/7`$ 次幂上界，且允许实数 $`N`$。

令 $`\mu=\mu(a)`$ 为使 $`|a-p/q|<q^{-\nu}`$ 有无穷多组既约分数解的 $`\nu`$ 的上确界。若 $`\mu<\infty`$，对 $`0<\eta<1/20`$，式 (1) 中的比例至多为
```math
X^{-\min(\eta/2,\,3/(4(\mu-1)))+o(1)}.
```
还有一个更强的上界
```math
\boxed{\qquad
\mu(a)\le35/13\quad\Longrightarrow\quad
\frac1X\#\{1\le N\le X:E_N>N^{2/3+\eta}\}\longrightarrow0
\quad(\eta>0).\qquad} \tag{U}
```
因此这类固定参数的所有弱子列极限都支撑在 $`[1/2,2/3]`$。例如所有二次无理数都满足条件，直接在其整系数二次多项式中代入 $`p/q`$ 即得 $`|a-p/q|\gg_a q^{-2}`$。

## 1　小损失迫使两个取整条件同时成立

只需考虑 $`0<\eta<1/20`$，并在 $`X\le N\le2X`$ 内计数。置
```math
K=X^{1/4},\qquad \Delta=X^{-\eta}.
```
常数可依赖固定的 $`a,\eta`$。由[结构引理](../rigidity.md)的第 5、6 节，若 $`E_N\le N^{1/2-\eta}`$，则存在正整数 $`d,n`$ 满足
```math
k=N-n,\qquad |k|\ll K\sqrt\Delta,\qquad
M=N+2k,\qquad v_a=d-a(2M-1),\qquad |v_a|\ll\Delta,
\qquad \|t\sqrt{d+a}-na\|\ll \Delta/K^2 . \tag{2}
```
这里 $`\|u\|`$ 是到最近整数的距离。确实，令 $`W=1+E_N`$、$`r_a=d+a-2aN`$。结构引理中 $`|k|+|r_a|\ll\sqrt W`$、$`|t-n\sqrt{d+a}|\ll W`$、$`\{t\sqrt{d+a}-na\}\ll W/N`$ 只用扣减的正性。展开 $`t/\sqrt{d+a}`$ 给出 $`k=r_a/(4a)+O(W/\sqrt N)`$，即得 (2)。

为便于更换参数，对 $`u>0`$ 记
```math
v_u=d-u(2M-1),\qquad
F_u=N\sqrt{2uN(d+u)}-n(d+u).
```
对于 $`u\asymp_a1`$、$`|v_u|\ll1`$，将 $`d+u=2uN+4uk+v_u`$ 代入，得
```math
F_u=3uk^2+\frac{k-N}{2}v_u-\frac{v_u^2}{16u}
 +\frac{(4uk+v_u)^3}{64u^2 N}+O_a(K^{-4}). \tag{3}
```
三次项为 $`O_a(K^{-1})`$。因 $`d`$ 是整数，令
```math
P(M,k)=2M^2-M-6Mk+3k+6k^2,
```
则
```math
2F_u\equiv uP(M,k)-v_u^2/(8u)+O_a(K^{-1})\pmod1 . \tag{4}
```
后面有时只用 (4)，需要更高精度时再用 (3)。

## 2　两个计数工具

记 $`e(y)=\exp(2\pi\mathrm i y)`$。所有 $`X^{o(1)}`$ 因子都可由 $`X`$ 的任意固定正次幂最终控制。我们用到约数函数 $`\tau(j)=j^{o(1)}`$，它由对每个 $`\epsilon>0`$ 将素数幂上的 $`s+1`$ 与 $`\ell^{\epsilon s}`$ 比较即得。

### 2.1　二次和的平均平方

设 $`|u-b|\le q^{-2}`$，$`b=p/q`$ 既约，$`B`$ 是固定非零整数，$`L\ge1`$ 且 $`L,q`$ 均不超过 $`X`$ 的某个固定次幂。令
```math
T_h(L)=\sup_{\xi,\mathcal J}
\left|\sum_{j\in\mathcal J}e(Bhu j^2+\xi j)\right|,
```
其中 $`\xi`$ 为实数，$`\mathcal J`$ 是至多含 $`L`$ 个整数的连续整数区间。则
```math
\sum_{1\le h\le K} T_h(L)^2
\ll X^{o(1)}\left[KL+(KL/q+1)(L+q)\right]. \tag{5}
```
平方展开，按两个下标的差 $`l`$ 分组。几何级数估计给出
```math
T_h(L)^2\ll L+\sum_{1\le l\le L}\min(L,\|2Bhul\|^{-1}).
```
合并乘积 $`j=2|B|hl`$，每个 $`j`$ 至多出现 $`X^{o(1)}`$ 次。把 $`1\le j\le 2|B|KL`$ 分成长度至多 $`q/2`$ 的段。每段内 $`\{uj\}`$ 相互间距至少 $`1/(2q)`$，这是因为 $`p/q`$ 的对应间距至少为 $`1/q`$。每段的和至多为 $`O(L+q\log(2q))`$。这就得到 (5)，$`q=1`$ 时每段取单个整数即可。

### 2.2　对很小的 $`v_u`$ 做光滑截断

给定任意固定 $`C`$，在模一圆周上以 $`v\in[-1/2,1/2)`$ 表示相位。取非负光滑函数 $`\psi`$ 在 $`[-C,C]`$ 上至少为 1，在 $`[-2C-1,2C+1]`$ 外为零。对 $`u`$ 在 $`a`$ 附近和整数 $`h\ge1`$，令
```math
W_h(v)=\psi(v/\Delta)e(-hv^2/(8u)).
```
其傅里叶系数满足
```math
\sum_j|\widehat W_h(j)|\ll_a 1+\Delta\sqrt h. \tag{6}
```
确实，$`\|W_h\|_2\ll\sqrt\Delta`$，$`\|W_h'\|_2\ll\Delta^{-1/2}+h\Delta^{3/2}`$。用帕塞瓦尔等式和柯西不等式，在 $`|j|\le \Delta^{-1}+h\Delta`$ 及余下频率上分别估计即可。

若需同时要求
```math
|v_u|\le C\Delta,\qquad
\|uP(M,k)-v_u^2/(8u)+\beta\|\le C/K, \tag{7}
```
则 $`v_u`$ 是 $`-u(2M-1)`$ 的中心余数。取 $`J=\lfloor c_0 K\rfloor`$，$`c_0=c_0(C)>0`$ 充分小。对第二个条件的相位 $`y`$ 使用上界
```math
\mathbf1_{\{\|y\|\le C/K\}}
\ll_C J^{-2}\left|\sum_{j=0}^{J-1}e(j y)\right|^2.
```
这来自等比级数公式。在其右侧再乘 $`\psi(v_u/\Delta)`$。零频率的逐点上界为 $`O_C(1/K)`$。对 $`1\le|h|\le K`$，余项是 $`O_C(1/K)`$ 的系数乘 $`e(huP+h\beta)W_h(v_u)`$，负频率用共轭。展开 $`W_h`$ 时只会再引入 $`M`$ 的线性相位。式 (6) 中的 $`\Delta`$ 在后面可吸收任意 $`X^{o(1)}`$ 的损失。

## 3　存在合适的中间分母

若有既约分数 $`p/q`$ 满足
```math
K^3\le q\le K^6,\qquad |a-p/q|\le q^{-2},
```
则对每个固定 $`k`$，在 $`X\le N\le2X`$ 用 (4)、(7)，取 $`u=a,\ \beta=0`$。因 $`M=N+2k`$，在 $`M`$ 上的二次系数为 $`2ha`$。故满足 (2) 的行数除以 $`X`$ 至多
```math
\ll \frac1K+
\frac{1+\Delta\sqrt K}{KX}\sum_{1\le h\le K} T_h(2X)
```
其中 (5) 取 $`B=2`$。由 $`X=K^4`$ 和分母范围，(5) 右端至多为 $`K^6 X^{o(1)}`$。用柯西不等式后，上一式为
```math
\ll K^{-1}+X^{o(1)}(K^{-3/2}+\Delta/K).
```
对 $`|k|\ll K\sqrt\Delta`$ 相加可得 $`o(1)`$。

## 4　分母跳过了中间范围

剩下的情形可由抽屉原理取既约 $`b=p/q`$，使
```math
q<K^3,\qquad \epsilon=a-b,\qquad
|\epsilon|\ll 1/(qK^6).
\tag{8}
```
具体地，取分母至多 $`\lfloor K^6\rfloor`$ 且 $`|a-p/q|\le 1/(q\lfloor K^6\rfloor)`$ 的分数并约分。所得分母若至少为 $`K^3`$ 已属第 3 节。因 $`a`$ 无理，(8) 中 $`q\to\infty`$，但不要求任何增长下界。

写 $`J=qv_b=qd-p(2M-1)`$，由 (2) 有 $`|J|\ll q\Delta`$。在 $`a,b`$ 间对 $`F_u`$ 求导，由 $`d=2uN+O_a(K)`$、$`n\asymp X`$ 得 $`F_u'=N^2+O_a(XK)`$。因而
```math
F_a=F_b+\epsilon N^2+O_a(1/(qK)). \tag{9}
```
我们先证一个适合短 $`k`$ 区间的估计。

### 4.1　完整剩余系与短区间

假设 $`q>K`$，将 $`X\le N\le2X`$ 分成长度为 $`q`$ 的整块，末尾不完整的一块可舍去，比例为 $`O(q/X)=o(1)`$。每一块各自指定一个连续整数区间 $`\mathcal J`$，只看 $`k\in\mathcal J`$，其长度满足
```math
L=|\mathcal J|\ll K\sqrt\Delta+1,\qquad KL\ll q. \tag{10}
```
则每块内满足 (2) 的行所占比例一致为 $`o(1)`$。

在块内可把 $`2\epsilon N^2`$ 固定在块首的值 $`\beta`$，因为变化量为 $`O_a(|\epsilon| Xq)=O_a(K^{-2})`$。所以对 $`u=b`$ 用 (4)、(7) 即可。对固定 $`k`$，$`M`$ 走满一个模 $`q`$ 的完整剩余系。将 $`k=2l+e_0`$ 按奇偶拆开，并置 $`M=z+3l`$，则
```math
P=2z^2-(1+6e_0)z+6l^2+(3+6e_0)l+3e_0+6e_0^2.
```
从 $`W_h`$ 引入的每个线性相位也在 $`z,l`$ 间分离。对 $`z`$ 的和是模 $`q`$ 的完整二次和，除以 $`q`$ 后绝对值至多为 $`\sqrt{\gcd(4h,q)/q}`$。这是将平方按差值展开，只有 $`4h`$ 乘差值被 $`q`$ 整除时内和才非零。对 $`l`$ 的和由 (5) 中 $`u=b,B=6`$ 的 $`T_h(L)`$ 控制。于是该块的比例至多
```math
\ll \frac LK+
\frac{1+\Delta\sqrt K}{K\sqrt q}
\left(\sum_{h\le K}\gcd(4h,q)\right)^{1/2}
\left(\sum_{h\le K}T_h(L)^2\right)^{1/2}
\ll\frac LK+X^{o(1)}(K^{-1/2}+\Delta).
```
这里 $`\sum_{h\le K}\gcd(4h,q)\le4K\tau(q)`$，而由 (10) 知 (5) 的右侧至多 $`q X^{o(1)}`$。上述上界为 $`o(1)`$，证毕。特别地，$`q\ge K^2`$ 时可取全部允许的 $`k`$，已经完成。

## 5　小分母时的同余限制

以下 $`q<K^2`$。将 (3)、(9) 与 $`\|F_a\|\ll\Delta/K^2`$ 合并，令
```math
V=3bk^2+\frac{k-N}{2q}J-\frac{J^2}{16pq},\qquad
\Omega=|\epsilon|X^2\ll K^2/q.
```
必有整数 $`m`$ 满足
```math
\left|\frac m{16pq}-\epsilon N^2
      -\frac{b(k+J/(4p))^3}{N}\right|
\ll_a K^{-2}+(qK)^{-1}, \tag{11}
```
以及
```math
m\equiv J^2\pmod p,\qquad
3p^2(2N-1)^2\equiv4pJ-m\pmod q . \tag{12}
```
事实上取 $`m=16pq(l-V)`$，$`l`$ 为距 $`F_a`$ 最近的整数。第二个同余式直接用 $`J\equiv p(1-2N-4k)\bmod q`$ 展开即可。

先去掉 $`\gcd(2N-1,q)>T`$ 的行，其中
```math
T=\min(q^{1/2},X^{\eta/2}).
```
枚举 $`q`$ 的约数可知去掉的比例至多为 $`O(\tau(q)(1/T+1/X))=o(1)`$。对每个给定的 $`J,m`$，(12) 的第二式在余下行中至多给出 $`O(T\tau(q))`$ 个 $`N\bmod q`$ 类。确实，先约去 $`\gcd(3,q)`$，再用模 $`Q`$ 的平方同余 $`y^2\equiv z`$ 的根数至多为 $`2\tau(Q)\sqrt{\gcd(z,Q)}`$。这个估计由素数幂上约去公共平方因子得到，奇素数幂的单位根数至多为 2，二次幂上至多为 4，后者也可由两个奇根的和与差中恰有一个只含一个因子 2 得出。若存在留下的根，则 $`\sqrt{\gcd(z,Q)}\le\gcd(2N-1,q)\le T`$。约去 3 和从 $`2N-1`$ 换回 $`N`$ 均只多出有界倍数。

### 5.1　$`q\le K`$

此时 (11) 中的三次项为 $`O_a(K^{-1})=O_a(1/q)`$。只保留
```math
|m/(16pq)-\epsilon N^2|\ll_a1/q.
```
对每个 $`J`$，由 $`m\bmod p`$ 已定，可能的 $`m`$ 至多有 $`O_a(1+q\Omega)`$ 个。对每个 $`m`$，上述不等式把 $`N`$ 限制在长 $`O_a(X\min(1,1/(q\Omega)))`$ 的区间内。每个模 $`q`$ 类贡献的行数除以 $`X`$ 至多是
```math
\ll_a\frac1q\left(\min(1,1/(q\Omega))+q/X\right).
```
乘上 $`1+q\Omega`$ 后仍为 $`O_a(1/q)`$，因为 $`q^2\Omega/X\ll q/K^2`$。最后按 $`J,m`$ 和余类求和，比例至多为
```math
\ll_a (\Delta+1/q)T\tau(q)=o(1).
```
这一步只用 $`q\to\infty`$ 和 $`\tau(q)=q^{o(1)}`$。

### 5.2　$`K<q<K^2`$

写 $`\kappa=\sqrt[3]{2\epsilon/b}`$，取实立方根，令 $`\lambda=q/K^2`$。先处理
```math
|k-\kappa N|\le 2q/K . \tag{13}
```
若存在这样的 $`k,N`$，则 $`|\kappa|\ll_a K/X`$。故在每个长 $`q`$ 的整块内，$`\kappa N`$ 的变化量为 $`O_a(Kq/X)=o(1)`$。将 (13) 中所有可能的 $`k`$ 用长 $`O_a(q/K)`$ 的整数区间包住，再与 $`|k|\ll K\sqrt\Delta`$ 相交，满足 (10)。第 4.1 节说明这部分行的比例趋于零。

余下的行按 $`1+|k|\asymp L`$ 分成 $`O(\log X)`$ 个倍增段。置
```math
\Lambda=\Omega+L^3/X,\qquad
F(N)=\epsilon N^2+\frac{b(k+J/(4p))^3}{N}.
```
对固定 $`J`$，每段所需的 $`m`$ 至多有 $`O_a(1+q\Lambda)`$ 个，因为 (11) 的容差为 $`O_a(K^{-2})\le O_a(1/q)`$ 且 $`m\bmod p`$ 已定。一旦 $`N\bmod q`$ 和 $`J`$ 固定，$`4pk\equiv p(1-2N)-J\bmod q`$ 只给出有界多个 $`k`$，这里用 $`|k|\ll K\sqrt\Delta<q`$。

固定这些 $`k,J`$，在 (13) 以外有
```math
|F'(N)|
=\frac b{N^2}\left|(\kappa N)^3-(k+J/(4p))^3\right|
\gg_a\lambda\Lambda/X. \tag{14}
```
为见此，记 $`U=\kappa N`$、$`V_0=k+J/(4p)`$。由于 $`J/(4p)=O_a(\Delta)`$，有 $`|U-V_0|\ge q/K=\lambda K`$。若 $`|U|\gg K`$ 且大到支配 $`|V_0|`$，直接由 $`|U|^3`$ 控制。否则 $`|U|+|V_0|\ll_a K`$，且 $`|U|+|V_0|\gg_a L`$，包括 $`k=0`$ 时也成立。由 $`|U^3-V_0^3|\gg|U-V_0|(|U|+|V_0|)^2`$ 即得 (14)。

在 (13) 以外的至多两段区间上应用单调性，(11) 将每个模 $`q`$ 类的行数除以 $`X`$ 后限制到
```math
\ll_a\frac1q\left(\min(1,K^{-2}/(\lambda\Lambda))+q/X\right).
```
乘上 $`1+q\Lambda`$ 后仍为 $`O_a(1/q)`$。这是因为 $`K^{-2}/\lambda=1/q`$，且
```math
q^2\Lambda/X\ll_a q^2(K^2/q+K^{-1})/X\ll1.
```
与第 5.1 节同样求和，现只多出 $`O(\log X)`$ 个倍增段。因 $`q>K`$，总比例
```math
\ll_a(\Delta+1/q)T\tau(q)\log X=o(1).
```
这就涵盖了全部情形，证明每个二进区间中的例外比例趋于零。向下求和即得 (1)。

**例外比例。** 第 3 节与第 4.1 节的比例均为 $`O(X^{-\eta/2+o(1)})`$。本节连同去掉大公因子的例外，至多为 $`X^{o(1)}(X^{-\eta/2}+q^{-1/2})`$。若 $`\mu<\infty`$，则 $`|a-p/q|\ge q^{-\mu-o(1)}`$。由 (8) 得 $`q^{\mu-1+o(1)}\gg K^6=X^{3/2}`$，从而得到文首所述的幂次。该幂次小于 1，向下按二进区间求和不改变它。

## 6　上界的第一次逼近，整数行在二维圆面上的分布

本节起重新取尺度。固定 $`0<\xi<1/20`$，在 $`X\le N\le2X`$ 内令
```math
K=X^{1/3},\qquad D=K^{3/5},\qquad H=K^{2/5},\qquad \rho=K^{-1+\xi}.
```
以下先假设 $`\mu\le35/13`$。我们将以 $`1-o(1)`$ 的比例找到 $`d,n`$，使 $`z=\sqrt{d+a}`$ 满足
```math
|d+a-2aN|\ll D,\qquad
H\le t/z-n\le 4H,\qquad \{tz-na\}\le 3\rho. \tag{15}
```

### 6.1　连续模型

用两维模一坐标
```math
\alpha_N=\{a(N-1/2)\},\qquad \beta_N=\{a(N^2-N/2)\}.
```
取 $`1\le j\le D`$ 的偶数，及
```math
k=\left\lfloor j/(4a)\right\rfloor+\lceil 2H\rceil+l,
\quad 1\le l\le H,\qquad
d=2\lfloor a(N-1/2)\rfloor+j,\qquad n=N-k.
```
此时 $`r=d+a-2aN=j-2\alpha_N`$，且 $`t/z=N-r/(4a)+O_a(D^2/X)`$，故 (15) 的前两项都成立。把 $`tz`$ 展开到二次，利用 $`d`$ 为偶数，得
```math
tz-na\equiv\beta_N+ak-\frac{(j-2\alpha_N)^2}{16a}
 +O_a(D^3/X)\pmod1 . \tag{16}
```
这里 $`D^3/X=K^{-6/5}=o(\rho)`$。

先让 $`\alpha,\beta`$ 在 $`[0,1)^2`$ 内独立均匀。记 $`Y`$ 为使
```math
\left\{\beta+ak-\frac{(j-2\alpha)^2}{16a}\right\}\in[\rho,2\rho]
```
的 $`(j,l)`$ 个数。则 $`\mathbb E Y\asymp DH\rho=K^\xi`$。同一 $`j`$ 下的不同 $`l`$ 不会同时命中，因为
```math
\min_{1\le l\le H}\|la\|\ge H^{-22/13-o(1)}\gg\rho.
```
对不同的 $`j,j'`$，两个相位之差关于 $`\alpha`$ 为斜率 $`(j-j')/(4a)`$ 的仿射函数。先对 $`\beta`$ 求交弧长度，再对 $`\alpha`$ 积分。交弧长度作为差值的非负周期函数，整周期积分为 $`\rho^2`$，故这两项同时命中的概率至多为 $`\rho^2(1+O_a(1/|j-j'|))`$。求和得
```math
\Pr(Y=0)\le\frac{\operatorname{Var}Y}{(\mathbb E Y)^2}
\ll_a K^{-\xi}+\frac{\log D}{D}=o(1). \tag{17}
```

### 6.2　把连续模型转回整数行

令 $`L_1=\lceil D/\rho\rceil`$、$`L_2=\lceil 1/\rho\rceil`$。给 $`(\alpha_N,\beta_N)`$ 分别加上独立的模一随机数，密度为费耶核
```math
\mathcal F_L(v)=\frac1L\left|\sum_{j=0}^{L-1}e(jv)\right|^2,\qquad L=L_1,L_2.
```
让 $`N`$ 在本段整数内均匀抽取，得到的联合密度记为 $`P`$。我们证明
```math
\int_{[0,1)^2}P^2\ll_a 1 . \tag{18}
```

两个核的傅里叶系数绝对值至多为 1，频率分别小于 $`L_1,L_2`$。先看第二坐标的零频率。因 $`L_1\ll K^{8/5}`$，有
```math
\min_{1\le j\le 2L_1}\|ja\|
\ge K^{-176/65-o(1)}\gg X^{-1}.
```
将各 $`\|ja\|`$ 从小到大排列，几何级数上界 $`\min(1,O(1/(X\|ja\|)))`$ 的平方和因此为 $`O(1)`$。

对第二坐标的非零频率 $`h`$，取既约分数 $`p/q`$ 使
```math
1\le q\le K^{22/5},\qquad
|a-p/q|\le1/(q\lfloor K^{22/5}\rfloor).
```
由 $`\mu\le35/13`$ 得 $`q\ge K^{13/5-o(1)}`$。对任一第一坐标频率 $`j`$，指数和的二次项系数为 $`ha`$，其余只影响线性项。使用 (5) 的证明，令其中频率上限换为 $`L_2`$，求和长度换为 $`2X`$，$`B=1`$。由帕塞瓦尔等式，这些非零频率在 (18) 中的总贡献至多为
```math
X^{o(1)}\frac{L_1}{X^2}
\left[L_2X+(L_2X/q+1)(X+q)\right]
\ll X^{o(1)}\left(\frac{L_1L_2}{X}+
\frac{L_1L_2}{q}+\frac{L_1q}{X^2}\right)=o(1).
```
最后一步用 $`L_1\asymp K^{8/5-\xi}`$、$`L_2\asymp K^{1-\xi}`$ 和刚得到的分母范围。这就证明了 (18)。

由 (17)、(18) 和柯西不等式，加上这两个随机数后落入 $`Y=0`$ 的概率趋零。另一方面，每个坐标的扰动有固定的正概率落在 $`[-c/L_i,c/L_i]`$ 的任一半边，因为费耶核在此区间内 $`\gg L_i`$。第一坐标选不跨过端点的一边，第二坐标允许模一环绕。取 $`c=c(a)>0`$ 充分小，由 (16)，扰动后若 $`Y>0`$，则原整数行必满足 (15)，其中保留了正的单侧余量。因此不满足 (15) 的整数行比例趋零。

## 7　上界的第二次逼近和向量构造

令 $`S=K^{1/5}`$、$`\delta=K^{-1/5+\xi}`$。本节不需要 $`a`$ 的无理性指数假设。我们先证明，除了比例 $`o(1)`$ 的行，存在正整数 $`s\in[S,2S]`$ 使
```math
\{\sqrt{2aNs}\}\in[1-3\delta,1-2\delta]. \tag{19}
```
只试无平方因子的 $`s`$。它们有 $`\gg S`$ 个，因为被某个 $`j^2`$ 整除的个数之和至多为 $`S\sum_{j\ge2}j^{-2}+O(\sqrt S)`$，且该级数小于 1。

取一个固定的非负光滑函数 $`\psi`$，支撑在 $`(0,1)`$ 且积分为 1。令 $`W(v)`$ 为 $`\psi((v-1+3\delta)/\delta)`$ 的模一周期化，均值为 $`\delta`$，系数满足
$`|\widehat W(h)|\ll_A\delta(1+\delta|h|)^{-A}`$。这些系数的绝对值之和有界，且 $`|h|>K^{1/2}`$ 的尾和为 $`O(K^{-2})`$，只需 $`A`$ 充分大。

对于不同的无平方因子数 $`s,s'`$，若 $`|h|,|h'|\le K^{1/2}`$ 且不全为零，令
$`\lambda=\sqrt{2a}(h\sqrt s+h'\sqrt{s'})`$。由 $`h^2s-(h')^2s'`$ 为非零整数，
```math
K^{-3/5}\ll_a|\lambda|\ll_a K^{3/5}.
```
把整数和与积分比较，再以 $`u=\sqrt N`$ 换元并分部积分，有
```math
\left|\mathbb E_N e(\lambda\sqrt N)\right|
\ll_a X^{-1}+\frac{|\lambda|}{\sqrt X}+\frac1{|\lambda|\sqrt X}
\ll_a K^{-9/10}.
```
同样的界适用于单个非零频率。因此 $`W(\sqrt{2aNs})`$ 的均值是 $`\delta+O_a(K^{-9/10})`$，不同 $`s`$ 的乘积均值是 $`\delta^2+O_a(K^{-9/10})`$。平方均值由有界性控制为 $`O(\delta)`$。对全部 $`s`$ 求和，方差除以均值平方为
```math
O_a\big((S\delta)^{-1}+K^{-9/10}\delta^{-2}\big)=o(1),
```
证明了 (19)。

现在同时选到 (15)、(19)。由
```math
|z\sqrt s-\sqrt{2aNs}|\ll_a D\sqrt S/\sqrt X\ll_a K^{-4/5}=o(\delta)
```
可取整数 $`c=\lceil z\sqrt s\rceil`$ 使 $`0\le c-z\sqrt s\le4\delta`$。沿用[无理扣减稿第 7 节的构造](irrational.md)，令 $`u=tz-nz^2`$、$`j=\lfloor u/c\rfloor`$。从 $`n`$ 个 $`z`$ 出发，将 $`j`$ 项各增加 $`c/z`$，另一项增加 $`(u-jc)/z`$。总和恰为 $`t`$。此时
```math
j\asymp_a H\sqrt X/\sqrt S=K^{9/5}.
```
项数损失和偏差平方和共为 $`O_a(D^2+jS)=O_a(K^2)`$。未动项与完整改动项之间、未动项彼此之间的余数均为零。两项均完整改动时余数为 $`c^2/z^2-s\ll_a\sqrt S\,\delta/\sqrt X`$。最后一项与未动项的余数为 $`\{tz-na\}\le3\rho`$。故
```math
E_N\ll_a K^2+j^2\sqrt S\,\delta/\sqrt X+j+X\rho\ll_a K^{2+\xi}.
```
取 $`\xi<3\eta`$，按二进区间求和即得 (U)。

## 8　无条件上界。尺度和分母的划分

从本节起证明 (2a)。重新记
```math
K=X^{1/16},\qquad H=K^3,\qquad
\rho=K^{-4+\xi},\qquad Y=K^{4-\xi/2},\qquad 0<\xi<1/20.
```
仍在 $`X\le N\le2X`$ 内工作。目标是除了比例 $`o(1)`$ 的行，都能找到 $`d,n`$，令 $`z=\sqrt{d+a}`$，使
```math
|d+a-2aN|\ll_a K^6,\qquad
0\le t/z-n\ll_a H,\qquad
\{tz-na\}\ll_a\rho. \tag{20}
```

为什么 (20) 足够？重复第 7 节的 (19)，这次取 $`S=K^2`$、$`\delta=K^{-1+\xi}`$。频率截断取 $`K^2`$，则 $`K^{-3}\ll_a|\lambda|\ll_a K^3`$，平均指数和至多 $`O_a(K^{-5})=o(\delta^2)`$，截尾可取到 $`O(K^{-4})`$。故 (19) 仍在比例 $`1-o(1)`$ 的行上成立，且换成 $`z\sqrt s`$ 的误差为 $`O_a(K^{-1})=o(\delta)`$。第 7 节构造只需改动 $`O_a(H\sqrt X/\sqrt S)=O_a(K^{10})`$ 项，项数损失与偏差平方和为 $`O_a(K^{12})`$。改动项之间的余数总和至多为 $`O_a(K^{20}\sqrt S\,\delta/\sqrt X+K^{10})=O_a(K^{12+\xi})`$，其余余数也不超过这一量级。

由抽屉原理取既约 $`b=p/q`$，记
```math
\epsilon=a-b,\qquad
q\le\lfloor K^{20-\xi/4}\rfloor,\qquad
|q\epsilon|\le1/\lfloor K^{20-\xi/4}\rfloor,\qquad
\Omega=|\epsilon| X^2 . \tag{21}
```
令 $`q_0=K^{4-\xi/4}`$、$`q_1=K^{12-\xi/4}`$，按下表证明 (20)。

| 情形 | 关键估计 |
|---|---|
| $`q\le H`$ | 第 9 节，逐行调节三次曲线 |
| $`q\ge q_1`$ | 第 10 节，两维圆面上的稀疏命中 |
| $`q_0\le q<q_1`$ 且 $`\Omega\ge1`$ | 第 10 节，固定行号余类后扫过至少一个周期 |
| $`H<q<q_0`$ | 第 11、12 节，稀少的频率和三阶导数 |
| $`q_0\le q<q_1`$ 且 $`\Omega<1`$ | 第 11、12 节，在离开原点的窄区间内选取 $`d`$ |

## 9　小分母。局部有理逼近与三次漂移

设 $`q\le H`$，令 $`\lambda=q/K^4=o(1)`$。取 $`d_0`$ 为离 $`2aN-a`$ 最近的整数，令
```math
d=d_0+16p j,\qquad
f(j)=q\left(t\sqrt{d+a}-N\epsilon\right)+16p q^2 j^2.
```
最后一项在整数上不改变分数部分。设 $`\gamma=q^4/X`$。在 $`|j|\le C K^6/q`$ 内，对任意固定 $`C>0`$，有
```math
|f''(0)|\ll_a q^3|\epsilon|+q^3/X\ll_a\lambda^3,\qquad
f'''(j)\asymp_a\gamma=\lambda^4 .
```
确实，$`t\sqrt{d+a}`$ 关于 $`d`$ 的二阶导数在 $`d_0`$ 处为 $`-1/(8a)+O_a(X^{-1})`$，将 $`a`$ 换为 $`p/q`$ 后主项被二次多项式恰好抵消。三阶导数在上述范围内为 $`\asymp_a X^{-1}`$。

取互素 $`v,l`$ 使 $`1\le l\le1/\lambda`$ 且 $`|lf'(0)-v|\le2\lambda`$，记 $`G(u)=f(u)-vu/l`$。取充分大的常数 $`A=A(a)`$，令 $`s>0`$ 满足
```math
\max(|f''(0)|s^2,\gamma s^3)=A/l .
```
于是 $`s\ge l`$ 且 $`s\ll_a(\gamma l)^{-1/3}\ll_a K^6/q`$。在 $`[-3s,3s]`$ 上，$`G`$ 的值域长度至少是 $`2/l`$。为见此，若 $`\gamma s^3\ge c_a A/l`$，在 $`0,s,2s,3s`$ 作三阶差分即可。否则以 $`-s,0,s`$ 作二阶差分，得到 $`f''(0)s^2+O_a(\gamma s^3)`$，其中 $`c_a`$ 取充分小，再取 $`A`$ 充分大。另一方面
```math
l\sup_{|u|\le4s}|G'(u)|
\ll_a \lambda+l|f''(0)|s+l\gamma s^2\ll_a\lambda,
```
因为后两项分别至多为 $`O_a(\sqrt{l|f''(0)|})`$、$`O_a((l\gamma)^{1/3})`$。

在上述值域内选一个 $`C_1\lambda+k/l`$，$`k\in\mathbb Z`$。取相应实数 $`u`$，再取离 $`u`$ 最近且满足 $`vj\equiv-k\bmod l`$ 的整数 $`j`$。由导数界，只要 $`C_1`$ 取充分大，便有
```math
2\lambda\le\{q(tz-N\epsilon)\}\ll_a\lambda,\qquad
|d+a-2aN|\ll_a K^6 .
```
选 $`n`$ 为 $`\lfloor t/z\rfloor`$ 及其前面 $`q-1`$ 个整数之一，使 $`np\equiv\lfloor q(tz-N\epsilon)\rfloor\bmod q`$。有 $`|N-n|\ll_a K^6`$，所以 $`|q\epsilon(N-n)|\ll_a K^{-14+\xi/4}=o(\lambda)`$。由此 $`\{tz-na\}\ll_a1/K^4`$，得到 (20)。

## 10　能在第二坐标上取平均时

本节假设 $`q\ge q_0`$，且 $`q\ge q_1`$ 或 $`\Omega\ge1`$。取 $`D=K^4`$，$`1\le j\le D`$。下面的连续模型中取 $`u=a`$ 或 $`u=b`$，令
```math
k_j=\lfloor j/(2u)\rfloor+3,\qquad
\Phi_j(\alpha,\beta)=\beta+u k_j-(j-\alpha)^2/(4u).
```
在 $`[0,1)^2`$ 中以 $`\mathcal B`$ 表示所有 $`j`$ 均不满足 $`\{\Phi_j\}\in[\rho,2\rho]`$ 的集合。由 (17) 的同一证明，这里每个 $`j`$ 只取一个 $`k_j`$，故不需分离条件，
```math
|\mathcal B|\ll_a (D\rho)^{-1}+\log D/D=o(1). \tag{22}
```

### 10.1　第一坐标可以只在一张有限格网上分布

我们还需要两种非均匀抽样。其中 $`\beta`$ 仍均匀且与 $`\alpha`$ 独立，$`\alpha`$ 的分布记为 $`\nu`$。

- $`u=b`$，$`\nu`$ 在某个平移后的 $`q`$ 点均匀网格上均匀分布。
- $`u=a`$，$`\nu`$ 为 $`\alpha_N=\{a(N-1/2)\}`$ 的经验分布与任一费耶核的卷积，$`N`$ 在本段内均匀。

两种情形均有
```math
\int_{\mathcal B}d\nu(\alpha)\,d\beta=o(1). \tag{23}
```
为证此式，取支撑在 $`(1,2)`$ 内、积分为 1 的非负光滑函数 $`w`$，将 $`\rho^{-1}w(v/\rho)`$ 周期化为 $`W(v)`$。其常数项为 1，其他傅里叶系数绝对值至多为 1，且 $`|h|>Y`$ 的系数绝对值之和为 $`O(K^{-20})`$，由任意次分部积分可得。令
```math
Z(\alpha,\beta)=\lfloor D\rfloor^{-1}\sum_{j\le D} W(\Phi_j(\alpha,\beta)).
```
在 $`\mathcal B`$ 内 $`|Z-1|=1`$。取任一支撑在 $`(0,1)`$ 的固定光滑函数 $`0\le\chi\le1`$，先按 $`\beta`$ 作帕塞瓦尔估计，再展开平方，得
```math
\begin{aligned}
\int\chi(\alpha)|Z-1|^2\,d\nu(\alpha)\,d\beta
&\ll_a K^{-20}+\frac YD\\
&\quad+\frac1D\sum_{h\le Y}\sum_{l\le D}
\left|\int_0^1\chi(\alpha)e(hl\alpha/(2u))\,d\nu(\alpha)\right|.
\end{aligned}
```
这里 $`l`$ 是两个不同 $`j`$ 的正差，关于 $`\alpha`$ 的二次项相消。

在第一种情形 $`\widehat\nu(v)`$ 只在 $`q\mid v`$ 时非零。第二种情形则有 $`|\widehat\nu(v)|\ll\min(1,1/(X\|va\|))`$，分母为零时取上界 1。于是两种情形均有
```math
\sum_{|v|\le L}|\widehat\nu(v)|\ll_a(1+L/q)(1+(q/X)\log(2q)).
```
第二种情形用第 2.1 节的分段间距论证即可，因为 $`|a-p/q|\le q^{-2}`$。在上式之前的二重和中，把积分按模一傅里叶级数展开，系数绝对值至多为 $`C_{\chi,A}(1+|v-hl/(2u)|)^{-A}`$。合并相同乘积 $`hl`$，代价至多为 $`K^{o(1)}`$，对不同乘积的权重求和为 $`O_{\chi,A,a}(1)`$。故该二重和除以 $`D`$ 后至多为
```math
K^{o(1)}(1/D+Y/q)(1+q/X)=o(1).
```
这里 $`|v|\gg_a YD`$ 且常数充分大时可用权重的衰减直接求和。最后一步用 $`q_0\le q\le K^{20-\xi/4}`$。两种 $`\nu`$ 都弱收敛到均匀分布，只需对每个固定非零频率验证。令 $`\chi`$ 在端点的任意小邻域外为 1 便得 (23)。

### 10.2　大分母

若 $`q\ge q_1`$，取 $`u=a`$，$`d=2\lfloor a(N-1/2)\rfloor+2j`$、$`n=N-k_j`$。如第 6 节，$`tz-na\equiv\Phi_j(\alpha_N,\beta_N)+O_a(D^3/X)\pmod1`$，且 $`D^3/X=K^{-4}=o(\rho)`$。用第 6.2 节的两个费耶核扰动 $`\alpha_N,\beta_N`$，仍取 $`L_1=\lceil D/\rho\rceil`$、$`L_2=\lceil1/\rho\rceil`$。把所得密度写成 $`P_0(\alpha)+P_*(\alpha,\beta)`$，第一项是 $`\alpha`$ 的边缘密度。用 (21) 的分母，照第 6.2 节估计所有第二坐标非零的频率，得到
```math
\int |P_*|^2\ll_a K^{o(1)}
\left(\frac{L_1L_2}{X}+\frac{L_1L_2}{q}+\frac{L_1q}{X^2}\right)=o(1).
```
故 $`\int_{\mathcal B}P_* =o(1)`$。对 $`P_0`$ 用 (23)，再按第 6.2 节转回原行即可。

### 10.3　一个余类内的相位已经走过一圈

若 $`\Omega\ge1`$，取 $`u=b`$，$`d=2\lfloor b(N-1/2)\rfloor+2j`$、$`n=N-k_j`$。在每个 $`N\bmod 2q`$ 类上，
```math
\alpha=\{b(N-1/2)\},\qquad \beta_0=\{b(N^2-N/2)\}
```
是常数。与 (9) 同样作参数展开，
```math
tz-na\equiv\Phi_j(\alpha,\beta_0+\epsilon N^2)
+O_a(D^3/X+|\epsilon|XD+|\epsilon|^2X^2)\pmod1 .
```
由 (21) 和 $`q\ge q_0`$ 知误差为 $`o(\rho)`$。在上述两种选法中 $`t/z-n=k_j-(j-\alpha)/(2u)+o(1)`$，所以只需处理余数条件。

在本余类每个不满足 (20) 的整数行后加上长度 $`q`$ 的实区间，这些区间互不相交。在每个这样的区间内，$`\epsilon N^2`$ 变化 $`O(|q\epsilon|X)=o(\rho)`$。所以沿整个区间，$`(\alpha,\{\beta_0+\epsilon N^2\})`$ 一直在 $`\mathcal B`$ 中。这里将该余类的 $`\alpha,\beta_0`$ 固定，只把 $`N^2`$ 当作实函数。在 $`[X,3X]`$ 上，这个相位扫过 $`O(\Omega)`$ 圈，导数绝对值 $`\asymp\Omega/X`$。故每类的例外数至多为
```math
O_a\left((X/q)\int_0^1\mathbf1_{\mathcal B}(\alpha,\beta)\,d\beta\right).
```
注意 $`\Omega\ge1`$ 本身就使 $`q\ll K^{12+\xi/4}\ll X`$。对所有余类平均时，$`\alpha`$ 恰在平移后的 $`q`$ 点均匀网格上各取两次，故由 (23) 得到所需结论。

## 11　剩余两种情形。分离周期平均与振荡积分

本节与下一节用以下两组参数。
```math
\begin{array}{lll}
\mathrm{I} & H<q<q_0,& D_0=D=K^6,\\
\mathrm{II}& q_0\le q<q_1,\quad\Omega<1,
& D_0=\min\big(K^6,(K^{28}/q)^{1/3}\big),\quad
 D=K^{16+\xi/8}/D_0^2 .
\end{array}
```
在 I 中，取 $`D_0\le j\le D_0+D`$ 的所有整数。在 II 中，取
```math
D_0\le |j|\le D_0+D,\qquad \operatorname{sgn}(j)=-\operatorname{sgn}(\epsilon).
```
此处 $`D/D_0\le K^{-\xi/8}`$。窄区间的方向在第 12.2 节起作用，它会使绝大多数频率对的积分很小。两种情形都有 $`K^4\le D\le D_0\le K^6`$。令 $`\mathcal J`$ 为这些 $`j`$ 的集合，$`|\mathcal J|\asymp D`$。

### 11.1　项数的选择与活跃频率

写 $`\alpha=\{b(N-1/2)\}`$，令
```math
d=2\lfloor b(N-1/2)\rfloor+2j,\qquad
k_j=\lfloor j/(2b)\rfloor+2\lceil H\rceil,\qquad n=N-k_j-l,\qquad 0<l<H .
```
取整数 $`l`$。有 $`t/z-n=k_j+l-(j-\alpha)/(2b)+O_a(X|\epsilon|+D_0^2/X)`$，故满足 (20) 的前两项。置
```math
\begin{aligned}
P_j(N)&=b(N^2-N/2)+ak_j-(j-\alpha)^2/(4b),\\
\Phi_j(N)&=P_j(N)+\epsilon N^2+\frac{j^3}{8b^2N}
+\mathbf1_{\mathrm{I}}\,\frac{\epsilon Nj}{2b}.
\end{aligned}
```
则
```math
tz-na\equiv\Phi_j(N)+al+o(\rho)\pmod1 . \tag{24}
```
为验证它，先在 $`b`$ 处将 $`N\sqrt{2bN(d+b)}`$ 展开到三次项，$`d+b-2bN=2(j-\alpha)`$。这一表达式对参数的导数为
$`N^2+Nj/(2b)+O_a(X+D_0^2)`$，二阶导数为 $`O_a(X^2)`$。因此保留线性扰动项 $`\epsilon Nj/(2b)`$ 时，总误差至多为
```math
O_a(D_0^2/X+D_0^4/X^2+|\epsilon|(X+D_0^2)+|\epsilon|^2X^2)=o(\rho).
```
在 II 中 $`\Omega<1`$，所以该线性扰动项也为 $`o(\rho)`$。

取支撑在 $`(0,1)`$、积分为 1 的非负光滑函数 $`\psi`$，对 $`l`$ 赋予与 $`\psi(l/H)`$ 成正比的概率权重 $`w_l`$。由重复求差分或周期化公式，
```math
B_h=\sum_l w_l e(hal),\qquad
|B_h|\ll_r (1+H\|ha\|)^{-r}
```
对每个固定 $`r>0`$ 成立。令 $`W`$ 如第 10.1 节，只需证明
```math
\mathbb E_N\left|
|\mathcal J|^{-1}\sum_{j\in\mathcal J}\sum_l w_l W(\Phi_j(N)+al)-1
\right|^2=o(1). \tag{25}
```
零频率恰好消去。其余频率的系数是 $`\widehat W(h)B_h`$，绝对值至多为 1。由衰减估计，可以舍去以下集合以外的所有频率，逐点总误差为 $`O(K^{-10})`$，
```math
\mathcal H=\{0<|h|\le Y:\|ha\|\le K^{-3+\xi/8}\},\qquad J=|\mathcal H|.
```
由于 $`Y|\epsilon|=o(K^{-3})`$，这些频率满足 $`\|hp/q\|\le 2K^{-3+\xi/8}`$，故
```math
J\ll (1+Y/q)(1+qK^{-3+\xi/8}),\qquad
\begin{cases}
J\ll K^{1-\xi/8} & \mathrm{I},\\
J\ll\min(Y,qK^{-3+\xi/8}) & \mathrm{II}.
\end{cases} \tag{26}
```

### 11.2　固定剩余类上的慢变化

只估计截断后级数的均方。以支撑在 $`(1/2,3)`$ 且在 $`[1,2]`$ 上至少为 1 的固定非负光滑函数 $`\chi`$ 加权，将均值从上方放宽为 $`X^{-1}\sum_N\chi(N/X)`$ 所给的加权和。展开平方，对 $`h,h'\in\mathcal H`$ 和 $`j,j'\in\mathcal J`$，记
```math
A=(h-h')\epsilon X^2,\qquad
B=\frac{h j^3-h'(j')^3}{8b^2 X},\qquad
C=\mathbf1_{\mathrm{I}}\frac{\epsilon X(hj-h'j')}{2b},
\qquad
I(A,B,C)=\int\chi(v)e(Av^2+B/v+Cv)\,dv.
```
则 $`e(h\Phi_j-h'\Phi_{j'})`$ 的加权平均为
```math
\left(\frac1{2q}\sum_{N\bmod 2q} e(hP_j(N)-h'P_{j'}(N))\right) I(A,B,C)
+O_a(K^{-20}). \tag{27}
```
事实上 $`P_j`$ 模一以 $`2q`$ 为周期。在每个余类上，把 $`v\mapsto\chi(v)e(Av^2+B/v+Cv)`$ 周期化，步长 $`2q/X`$。其 $`r`$ 阶导数为 $`O_{a,r}((1+|A|+|B|+|C|)^r)`$，故周期平均的非零频率之和由常数乘下式控制，
```math
\left(\frac{2q}X(1+|A|+|B|+|C|)\right)^r
\ll_{a,r}\left(\frac qX+Yq|\epsilon|X+\frac{YqD_0^3}{X^2}\right)^r .
```
由 (21) 和 $`D_0`$ 的选取，括号内为 $`O_a(K^{-\xi/4})`$。取 $`r`$ 充分大即可。

### 11.3　周期部分仍是二次和

若 $`h=h'`$，周期平均只用绝对值至多为 1。设 $`l=h-h'\ne0`$，取 $`c`$ 满足 $`cp\equiv1\bmod q`$。令 $`r`$ 为 $`pN\bmod q`$ 的最小非负代表。则 $`\alpha=\{r/q-p/(2q)\}`$，可在有界多个整数段上写为 $`r/q`$ 加常数。每个 $`r`$ 对应 $`N=cr`$ 和 $`cr+q`$ 两个模 $`2q`$ 的余类。代入 $`hP_j-h'P_{j'}`$，在每段上对 $`r`$ 的二次项系数模一为
```math
l\left(\frac c q-\frac1{4bq^2}\right),
```
因为 $`pc^2\equiv c\bmod q`$。其余项都是仿射的，故 (27) 中周期平均的绝对值至多为 $`U_{|l|}`$，其中
```math
U_l=\frac{C_a}{q}\sup_{\beta,\mathcal I}
\left|\sum_{r\in\mathcal I}e\left(l\left(\frac c q-\frac1{4bq^2}\right)r^2+\beta r\right)\right|,
```
$`\mathcal I`$ 为至多含 $`q`$ 个整数的连续区间。第 2.1 节的 (5) 仍适用，近似误差变为 $`O_a(q^{-2})`$ 时只须把分段长度改为充分小的常数乘 $`q`$。故一致于 $`1\le Z\le 2Y`$，
```math
\sum_{1\le l\le Z}U_l^2\ll_a K^{o(1)} Z/q . \tag{28}
```

## 12　两个频率的联合贡献

令 $`h_*=\max(|h|,|h'|)`$。固定较小频率所配的下标，另一个下标变化时，$`B`$ 的相邻值间距 $`\gg_a h_*D_0^2/X`$。以下一直先对 $`j,j'`$ 求平均，再对所有频率对求和。

### 12.1　情形 I，三阶导数

对任意 $`A,B,C`$ 有
```math
|I(A,B,C)|\ll (1+|B|)^{-1/3}.
```
当 $`|B|\ge1`$ 时，相位三阶导数的绝对值在积分区间上 $`\asymp |B|`$。二阶导数绝对值小于 $`|B|^{2/3}`$ 的部分长 $`O(|B|^{-1/3})`$。其余部分再去掉一阶导数绝对值小于 $`|B|^{1/3}`$ 的区间，总长度仍为 $`O(|B|^{-1/3})`$，剩下作一次分部积分即可。

由 $`B`$ 的间距估计，$`D=D_0`$，按到零距离依次相加得
```math
\frac1{|\mathcal J|^2}\sum_{j,j'} |I(A,B,C)|
\ll_a \frac1D+\left(\frac X{h_*D^3}\right)^{1/3}.
```
对角频率 $`h=h'`$ 的总贡献至多为 $`O_a(J/D+(X/D^3)^{1/3}J^{2/3})=o(1)`$，这里用了 (26)。非对角频率按 $`Z/2<h_*\le Z`$ 作倍增分段。对每个 $`h`$，可用的 $`h'`$ 至多有 $`J`$ 个，由柯西不等式和 (28)，该段 $`U_{|h-h'|}`$ 的总和至多为 $`K^{o(1)}J^{3/2}\sqrt{Z/q}`$。于是非对角频率总贡献至多为
```math
\ll_a K^{o(1)}\frac{J^{3/2}}{\sqrt q}
\left(\frac{\sqrt Y}D+\left(\frac X{D^3}\right)^{1/3} Y^{1/6}\right)=o(1).
```
最后一步由 $`q> K^3`$、$`J\ll K^{1-\xi/8}`$、$`Y\le K^4`$、$`D=K^6`$ 得到。

### 12.2　情形 II，通过窄区间消去远频率

此时 $`C=0`$。先记录两个估计，
```math
|I(A,B,0)|\ll(1+|A|)^{-1/2},\qquad
|I(A,B,0)|\ll |B|^{-1}\quad\text{若 } |B|\ge 200(1+|A|).
```
第二式用一次分部积分。第一式只需看 $`|A|\ge1`$。若 $`A,B`$ 异号或 $`B=0`$，相位导数的绝对值至少为 $`|A|`$，分至多两个单调段即可。若同号，相位二阶导数绝对值至少 $`2|A|`$，导数小于 $`\sqrt{|A|}`$ 的部分长 $`O(|A|^{-1/2})`$，其余仍作一次分部积分。

由 $`B`$ 的间距，在 $`|B|<200(1+|A|)`$ 时用第一式，余下对 $`|B|`$ 作倍增分段并用第二式，合起来得到
```math
\frac1{|\mathcal J|^2}\sum_{j,j'}|I(A,B,0)|
\ll_a K^{o(1)}\left(\frac1D+
\frac{X\sqrt{1+|A|}}{h_* D D_0^2}\right). \tag{29}
```
对角频率 $`h=h'`$ 此时 $`A=0`$，求和贡献至多为
$`K^{o(1)}(Y/D+X/(D D_0^2))=o(1)`$。

令 $`\lambda=D/D_0`$。若 $`|h-h'|\ge 100h_*\lambda`$ 且 $`h\ne h'`$，由 $`j,j'`$ 的取值范围，
```math
h j^3-h'(j')^3=-\operatorname{sgn}(\epsilon)D_0^3
\big((h-h')+O(14h_*\lambda)\big),
```
其中误差绝对值至多 $`14h_*\lambda`$。于是 $`A`$ 与 $`B`$ 异号，且 $`|B|\gg_a D_0^3/X\ge K^{\xi/4}`$。积分相位的一阶导数绝对值 $`\gg|A|+|B|`$，更高阶导数均为 $`O_r(|A|+|B|)`$。反复分部积分给出任意幂次的衰减，这些频率的总贡献为 $`o(1)`$。

剩下只有 $`0<|h-h'|\le100 h_*\lambda`$。对 $`Z/2<h_*\le Z`$，每个 $`h`$ 对应的 $`U_{|h-h'|}`$ 之和，由 (28) 和柯西不等式，至多为 $`K^{o(1)}Z\lambda/\sqrt q`$。若上界 $`100Z\lambda<1`$，则没有这样的频率。此时 $`|A|\le100Z\lambda`$，因为 $`\Omega<1`$。用 (29) 再对 $`Z`$ 作倍增求和，得到非对角频率的总贡献至多为
```math
\ll_a \frac{K^{o(1)} J}{\sqrt q}
\left(\frac Y{D_0}+\frac X{D_0^3}(1+\sqrt{Y\lambda})\right)=o(1).
```
当 $`q\le K^{10}`$ 时，$`D_0=K^6`$，$`\lambda=K^{-2+\xi/8}`$，由 (26) 有 $`J/\sqrt q\ll K^{1/2-3\xi/16}`$，足够得到最后一步。当 $`q>K^{10}`$ 时，$`D_0^3=K^{28}/q`$，$`\lambda=qK^{-12+\xi/8}`$。用 $`J\le 2Y`$，只看含 $`\sqrt{Y\lambda}`$ 的那项至多为 $`K^{o(1)}q K^{-12-11\xi/16}=o(1)`$，其他两项也直接趋零。这就证明了 (25)。

第 9 至 12 节覆盖了所有分母情形，故 (20) 在 $`[X,2X]`$ 中除去比例 $`o(1)`$ 的行后成立。由第 8 节的构造，$`E_N\ll_a K^{12+\xi}`$。取 $`\xi<16\eta`$，按二进区间向下求和便得到 (2a)。

## 13　把上界做成一致估计

对任意固定紧区间 $`I\subset(0,\infty)`$ 和固定 $`\eta>0`$，还有
```math
\boxed{\quad
\sup_{a\in I}\frac1X\#\{1\le N\le X:E_N(a)>N^{3/4+\eta}\}
\le X^{-\min(\eta/12,\,1/3840)+o(1)} .\quad} \tag{30}
```
这里允许有理参数。第 8 至 12 节中，所有平滑函数及其导数上界均可固定，关于 $`a,b`$ 的大小估计只用紧区间的正下界与有限上界。若 $`\epsilon=0`$，在第 11 节的 II 中只取正 $`j`$。此时 $`A=0`$，第 12.2 节消去远频率时仍有 $`|B|\gg_a D_0^3/X`$，同样可反复分部积分。

需要改变的是第 10.1 节去掉第一坐标端点的步骤。对 $`\tau=0,1/2`$ 各作一遍，把 $`\alpha`$ 换为
```math
\alpha_\tau=\{u(N-1/2)+\tau\},\qquad
d=2\lfloor u(N-1/2)+\tau\rfloor+2j .
```
在 $`\Phi_j,k_j`$ 中相应把 $`j`$ 换成 $`j+\tau`$。由于 $`d`$ 仍为偶数，第二坐标保持不变。第 10.1 节计算差分时 $`j-j'`$ 也不变。对每个整数行，至少有一种选择使 $`\alpha_\tau\in[1/4,3/4]`$。固定 $`\chi`$ 在 $`[1/8,7/8]`$ 上等于 1，只估计这两个带 $`\chi`$ 权的坏集概率。第 10.2 节中只使用 $`O_a(1/L_1)`$ 的小扰动，第 10.3 节中第一坐标固定，故坏行比例由两种选择的带权坏集概率之和乘常数控制。这样就不用固定参数下的弱收敛。

具体地，在双倍区间 $`[X,2X]`$ 内，第 8 节第二次逼近的例外比例为 $`O_I(K^{-1-\xi})`$，第 9 节无例外。第 10.1 节带 $`\chi`$ 权的坏集概率由
```math
K^{o(1)}\left(Y/D+(1/D+Y/q)(1+q/X)\right)
\ll_I K^{-\xi/4+o(1)}
```
控制。第 10.2 节的 $`\int |P_*|^2`$ 为 $`O_I(K^{-7\xi/4+o(1)})`$，取平方根也足够。第 12.1 节的同频和异频估计分别为 $`O_I(K^{-\xi/12})`$、$`O_I(K^{-13\xi/48+o(1)})`$。第 12.2 节同频误差为 $`O_I(K^{-\xi/8+o(1)})`$，其余项更小。故本段内除去比例至多 $`K^{-\xi/12+o(1)}`$ 的行，都有 $`E_N\ll_I K^{12+\xi}`$。所有隐含常数可依赖固定的 $`\xi`$。

由 $`K=X^{1/16}`$，先固定任意 $`0<\xi<\min(16\eta,1/20)`$，按二进区间向下求和，再令 $`\xi`$ 逼近上端点，即得 (30)。

固定无理参数能否一律将这里的 $`3/4`$ 换成 $`2/3`$，仍未解决。

## 14　每个实数行都成立的上界

把开头 $`E_N(a)`$ 的定义直接用于实数 $`N`$。对于任意紧区间 $`I\subset(0,\infty)`$，有
```math
\boxed{\qquad
 \sup_{a\in I} E_N(a)\le N^{6/7+o(1)}
 \qquad(N\to\infty,\ N\in\mathbb R).\qquad} \tag{31}
```
这里允许 $`a`$ 随 $`N`$ 任意变化。对于固定有理数，[逐行估计](uniform.md) 则可给到 $`3/4`$。

### 14.1　向量构造和逼近尺度

另取
```math
 K=N^{1/21},\quad H=K^5,\quad D=K^6,\quad
 \rho=K^{-3+\xi},\quad Y=K^{3-\xi/2},\qquad 0<\xi<1/20 .
```
记
```math
 r=d+a-2aN,\quad z=\sqrt{d+a},\quad
 g(d)=tz,\quad m(d)=N-r/(4a).
```
下文隐含常数可依赖 $`I,\xi`$。只需找正整数 $`d,n`$ 使
```math
 |r|\ll_I K^7,\qquad 0\le t/z-n\ll_I H,\qquad
 \{g(d)-na\}\ll_I\rho. \tag{32}
```
事实上 $`t/z=m(d)+O_I(r^2/N)`$，故 $`n-N=O_I(K^7)`$。第 7 节的构造这次直接取 $`s=\lceil H\rceil`$、$`c=\lceil z\sqrt s\rceil`$，不需要第二次逼近。令 $`u=tz-nz^2`$，则 $`j=\lfloor u/c\rfloor\ll_I\sqrt{NH}=K^{13}`$。从 $`n`$ 个 $`z`$ 出发，给其中 $`j`$ 项各加上 $`c/z`$，另一项加上 $`(u-jc)/z`$。

由[损失的精确拆分](../rigidity.md)第 2 节，项数损失为 $`O_I(K^{14})`$，偏差平方和至多为 $`(j+1)c^2/z^2\ll_I K^{18}`$。两项都完整改动时余数为 $`c^2/z^2-s\ll_I\sqrt{H/N}=K^{-8}`$，故这些数对的余数之和至多为 $`O_I(K^{18})`$。最后一项和未动项的余数是 $`\{u\}=\{g(d)-na\}`$，与完整改动项的余数之和至多为 $`j`$。其余数对余数均为零。由此
```math
 E_N(a)\ll_I K^{18}+N\rho\ll_I K^{18+\xi}.
```

由抽屉原理取既约 $`b=p/q`$，使
```math
 q\le\lfloor K^9\rfloor,\qquad |q\epsilon|\le 1/\lfloor K^9\rfloor,
 \qquad \epsilon=a-b.
```
于是 $`p\asymp_I q`$。若 $`Y\le q\le H`$，只取离 $`2aN-a`$ 最近的整数 $`d_0`$ 作 $`d`$，让 $`n`$ 从 $`\lfloor t/z\rfloor`$ 依次减小，共取 $`q`$ 个值。这些相位是步长 $`1/q`$ 的完整平移格网加上大小至多 $`q|\epsilon|`$ 的扰动，因为可以把第一个 $`n`$ 的误差并入整体平移。取格网上第一个不小于 $`q|\epsilon|`$ 的分数部分，扰动后落在 $`[0,1/q+2q|\epsilon|]\subset[0,O(\rho)]`$ 内。以下处理其余两端。

### 14.2　$`q<Y`$ 时用仿射函数抵消项数误差

令 $`d=d_0+16pj`$，取
```math
 f(j)=q\big(g(d)-\epsilon m(d)\big)+16pq^2j^2,\qquad
 \lambda=q/K^3=o(1),\qquad \gamma=q^4/N.
```
与第 9 节相同，在 $`|j|\le C K^7/q`$ 内，对任意固定 $`C`$ 都有
```math
 |f''(0)|\ll_I q^3|\epsilon|+q^3/N\ll_I q^2/K^9\le\lambda^3,\qquad
 f'''(j)\asymp_I\gamma,\qquad \gamma\le\lambda^4.
```
仿射项不影响这两个导数。第 9 节的实变量论证只用到 $`\gamma\le\lambda^4`$。具体地，仍取 $`l\le1/\lambda`$、$`|lf'(0)-v|\le2\lambda`$、$`(v,l)=1`$，以 $`\max(|f''(0)|s^2,\gamma s^3)=A/l`$ 定义 $`s`$。则 $`l\le s\ll_I\gamma^{-1/3}=K^7/q^{4/3}`$。差分仍给出 $`f(u)-vu/l`$ 在 $`[-3s,3s]`$ 上值域长度至少 $`2/l`$，其导数在 $`[-4s,4s]`$ 上的上界乘 $`l`$ 仍为 $`O_I(\lambda)`$。按该节选取整数 $`j`$，得到
```math
 |r|\ll_I K^7,\qquad 2\lambda\le\{q(g(d)-\epsilon m(d))\}\ll_I\lambda .
```
取 $`\lfloor t/z\rfloor`$ 及其前 $`q-1`$ 个整数中的一个 $`n`$，使
$`np\equiv\lfloor q(g(d)-\epsilon m(d))\rfloor\bmod q`$。
因为 $`|m(d)-n|\ll_I q+r^2/N\ll_I q`$，恒等式
```math
 q(g(d)-na)=q(g(d)-\epsilon m(d))-np+q\epsilon(m(d)-n)
```
右端末项至多为 $`O_I(q/K^9)=o(\lambda)`$。于是 $`\{g(d)-na\}\ll_I\lambda/q=K^{-3}`$，得到 (32)。

### 14.3　$`q>H`$ 时同时利用项数和二次和

令 $`\mathcal D`$ 为离 $`2aN-a`$ 最近的 $`\lfloor D\rfloor`$ 个整数。取两个积分为 1 的非负光滑函数 $`\psi,\varphi`$，分别紧支撑在 $`(-1/2,1/2)`$ 和 $`(0,1)`$ 内。设
```math
 W_\rho(x)=\rho^{-1}\sum_{l\in\mathbb Z}\varphi((x-l)/\rho),\qquad
 n_*(d)=m(d)-2H.
```
若
```math
 \frac1{DH}\sum_{d\in\mathcal D}\sum_{n\in\mathbb Z}
 \psi((n-n_*(d))/H)\, W_\rho(g(d)-na)>0, \tag{33}
```
则能取到 $`H\le t/z-n\le4H`$、$`\{g(d)-na\}<\rho`$，因为 $`t/z=m(d)+O_I(D^2/N)`$。按[无理扣减稿第 9.1 节](irrational.md)的两个周期化公式，(33) 左端等于
```math
 \sum_{h,l\in\mathbb Z}\widehat\varphi(\rho h)\widehat\psi(H(l+ha))
 \frac1D\sum_{d\in\mathcal D}e\big(hg(d)-(l+ha)n_*(d)\big).
```
其中 $`h=0`$ 贡献 $`1+o(1)`$。由任意次分部积分，$`\rho Y=K^{\xi/2}`$，故只需保留
```math
 1\le h\le Y,\qquad \|ha\|\le K^{-5+\xi/4}
```
及其共轭项，每个 $`h`$ 只留使 $`|l+ha|`$ 最小的 $`l`$。其余项的绝对值之和为 $`o(1)`$。设保留的正频率个数为 $`L`$。因 $`Y=o(q)`$ 且 $`|\epsilon|\le q^{-2}`$，$`\{ha\}`$ 连同零点彼此至少相距 $`1/(2q)`$，故
```math
 L\ll\min(Y,qK^{-5+\xi/4}).
```

在 $`\mathcal D`$ 上写
```math
 g(d)=2aN^2+Nr/2-r^2/(16a)+G(d),\qquad
 |G'(d)|\ll_I D^2/N .
```
因 $`YD^3/N=K^{-\xi/2}`$，乘子 $`e(hG(d))`$ 的总变差一致有界。又 $`n_*(d)`$ 对 $`d`$ 为仿射函数，分部求和把上述内层和的绝对值控制在 $`O_I(T_h(D)/D)`$，其中 $`T_h`$ 按第 2.1 节取 $`B=1`$、$`u=-1/(16a)`$。

用 $`-q/(16p)`$ 逼近 $`u`$，约分后的分母 $`\asymp_I q`$，误差为 $`O_I(q^{-2})`$。式 (5) 对这种常数倍的误差仍适用，只需把分块长度改为充分小的固定倍数乘以分母。于是
```math
 \sum_{h\le Y}T_h(D)^2
 \ll_I K^{o(1)}\big[YD+(YD/q+1)(D+q)\big]
 \ll_I K^{o(1)}(K^9+K^{15-\xi/2}/q).
```
由柯西不等式，保留的非零频率贡献的绝对值平方至多为
```math
 O_I\!\left(K^{o(1)}
 \big(LK^{-3}+LK^{3-\xi/2}/q\big)\right)
 \ll_I K^{o(1)}(K^{-\xi/2}+K^{-2-\xi/4})=o(1).
```
这就证明了 (33)，从而三种情形都得到 (32)。最后令 $`\xi`$ 任意小即得 (31)。
