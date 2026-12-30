# 任意阶主群归约的一个可计算起点

[任意阶定理](higher.md) 的第 3 节先抽子列找出主项，第 4、5 节再控制偏差和半项。这里给出不必抽子列的版本。常数取值只求易于逐项检查。最重要的一步是将坐标按质量分箱，先把每个重箱的代表换成整数的 $`r`$ 次根。混合乘积的 $`r`$ 次方也是整数，于是一个足够小的误差就迫使所有重箱属于同一格点族。

## 1　定量结论

固定整数 $`r\ge3`$，写 $`h=r-1,\ \beta=h/2`$。对总和为 $`t`$ 的任意有限个非负实数 $`x_i`$，记不同下标的 $`r`$ 重乘积分别向下取整后相加的最高分为 $`F_r(t)`$。定义
```math
 A=2^{100r^2},\qquad C=A^{100r^2},\qquad
 t_0=C^{1000r^2}=2^{10^7r^6}.
```
下列断言对 $`t\ge t_0`$ 和**每个最优向量**成立。记
```math
 \mathcal Q=\{q\in\mathbb N:1\le q<2(r/h)^r\},\qquad
 s_q=q^{1/r},\quad a_q=s_q/q,\quad \eta_q=\beta(s_q-1).
```
这里 $`\mathcal Q`$ 在 $`r=3,4,5`$ 时是 $`1,\ldots,6`$，其后为 $`1,\ldots,5`$。存在 $`q\in\mathcal Q`$，使得以该支为单位，
```math
 u_i=x_i/a_q,\qquad T=t/a_q,\qquad J=\lfloor T\rfloor,\qquad p=T-J,
```
可找到非负整数 $`v_i`$ 及主群 $`M`$，满足以下条件。

1. $`\sum_i v_i=J`$，$`\max_i v_i\le C`$，$`\sum_i|u_i-v_i|\le2`$。
2. $`i\in M`$ 时，$`v_i=q\le u_i`$。有 $`|M|\ge T/12`$，$`\sum_{i\notin M}u_i\le A^{-90}T`$，$`\sum_{i\notin M}v_i\le A^{-90}T`$。
3. 从 $`M`$ 均匀选取 $`h`$ 个不同下标组成 $`B`$。至少 $`1-A^{-80}`$ 的比例同时满足
```math
  \left\lfloor u_i\prod_{j\in B}(u_j/q)\right\rfloor=v_i
  \qquad(i\notin M).
\tag{1}
```
4. 可先删去 $`v_i=0`$ 且不参与任何正分边的部分坐标。其余下标可分成不超过 $`C`$ 个例外项和普通项，其中 $`M`$ 的下标都是普通项。普通项的整数值均为 $`q`$，只在 $`q=1,4`$ 时允许额外的整数值 $`2`$，其个数 $`m\le C\sqrt T`$。只含普通项的每条边，按 $`v`$ 替换 $`u`$ 都不会掉分。删除后总量按不超过 $`T`$ 理解，$`T,J,p`$ 仍用原值。
5. 若 $`q=4`$，则 $`p<4/5`$。这时 $`J`$ 为奇数有 $`m\le A^{3r}T^{1/3}`$，为偶数有
```math
 \left|m-\sqrt{T/(2(h-1))}\right|\le A^{5r}T^{1/4}.
```

同时，[任意阶定理](higher.md) 式 (1) 可取显式误差。令
```math
 E_r(t)=\frac{h!}{t^h}\left(\binom tr-F_r(t)\right),\qquad
 H_q(t)=\eta_q+a_q\{t/a_q\},\qquad
 \kappa_r=\frac{4h\,a_4^{3/2}}{3\sqrt{2(h-1)}} .
```
则
```math
\boxed{\displaystyle
 \left|E_r(t)-\min_{q\in\mathcal Q}
 \left(H_q(t)-\frac{\kappa_r}{\sqrt t}
 \mathbf1_{\{q=4,\ \lfloor t/a_4\rfloor\ {\rm even}\}}\right)\right|
 \le\frac{A^{9r}}{t}.}
\tag{2}
```

这里的 $`t_0`$ 先用于上述断言。将例外项换成固定尾部表，见[尾部的定量归约](effective_tail.md)，该稿沿用同一个 $`t_0`$。

## 2　碰撞界和两个构造

记 $`e_j`$ 为初等对称多项式。若非负向量 $`v`$ 的总和为 $`J=T-p`$，$`0\le p<1`$，写 $`B_2=\sum v_i^2/T`$，有
```math
\begin{aligned}
 p+\beta B_2-\frac{\beta(1+(r-2)B_2)+r^3 B_2^2}{T}
       -\frac{r^3\sum v_i^3}{T^2}
 &\le \frac Tr-\frac{h!e_r(v)}{T^h}
 \le p+\beta B_2 .
\end{aligned}
\tag{3}
```
确实，取 $`r`$ 次独立抽样，各下标权重为 $`v_i/J`$。无碰撞概率为 $`r!e_r(v)/J^r`$。把至少一次碰撞的概率用碰撞对数的期望估计，下界还需扣除两对碰撞的交集。共用下标的交集概率为 $`\sum v_i^3/J^3`$，分离的交集概率为 $`(\sum v_i^2)^2/J^4`$，后一类只在 $`r\ge4`$ 时存在。每类至多 $`r^4`$ 项。乘上 $`J^r/(rT^h)`$，再用
```math
 p-\beta/T\le(T/r)(1-(J/T)^r)\le p,\qquad
 (J/T)^{r-2}\ge1-(r-2)/T
```
即得 (3)。下文只在 $`T\ge t_0`$ 时使用此式。

先不固定最优向量所在支，任取正整数 $`q`$。设
```math
 D=\frac{h!}{t^h}\left(\frac{t^r}{r!}-F_r(t)\right),\qquad
 \mathcal D=\frac D{a_q}=\frac Tr-\frac{h!q^h}{T^h}F_r(t).
```
原得分单位下每条边是 $`\lfloor\prod u_i/q^h\rfloor`$。用若干 $`q`$ 和一个小于 $`q`$ 的非负余项凑出 $`J`$，乘积除以 $`q^h`$ 都是整数，且 $`\sum v_i^2\le qJ`$。补足剩余总和不会掉分，故由 (3)
```math
 \mathcal D\le\beta q+p,\qquad
 D\le \beta+c_r<r,\qquad c_r=\eta_2+a_2 .
\tag{4}
```
第二个不等式取 $`q=2`$ 得到，$`c_r<1`$ 由 $`(1+1/r)^r>2`$ 得到。

当 $`q=4`$ 且 $`J`$ 偶，令 $`m_*=\sqrt{T/(2(h-1))}`$，取与 $`J/2`$ 同奇偶且离 $`m_*`$ 最近的非负整数 $`m'`$，有 $`|m'-m_*|\le1`$。取 $`n=(J-2m')/4`$ 个 $`4`$ 和 $`m'`$ 个 $`2`$。定义
```math
 \phi_T(m)=-2hm+\frac{4h(h-1)m^3}{3T}.
```
则
```math
 T(\mathcal D-4\beta-p)
 \le\phi_T(m_*)+2A,\qquad
 \phi_T(m_*)=-\frac{4h\sqrt T}{3\sqrt{2(h-1)}}.
\tag{5}
```
事实上，二阶矩总和是 $`4J-4m'`$。在 $`T\mathcal D`$ 中，恰含三个 $`2`$ 的边损失为
```math
 \frac{h!4^h}{2T^{h-1}}\binom{m'}3\binom n{h-2}
 \le \frac{4h(h-1)m'^3}{3T}.
```
至少含四个 $`2`$ 时，每条边的取整损失小于一，由 $`m'\le2\sqrt T,\ n\le T`$，归一化后对 $`T\mathcal D`$ 的总影响至多 $`h!4^h3^r<A`$。最后用恒等式
```math
 \phi_T(m)-\phi_T(m_*)=
 \frac{4h(h-1)}{3T}(m-m_*)^2(m+2m_*)
\tag{6}
```
控制取最近允许整数的误差即可。

## 3　按质量分箱，找出同一个根式格点族

以概率 $`x_i/t`$ 取一个下标，所见坐标记为 $`X`$。独立抽 $`r`$ 次，记碰撞事件为 $`\mathcal C`$，乘积为 $`Y`$。设 $`f(y)=\{y\}/y`$ 对 $`y>0`$ 成立，并令 $`f(0)=1`$。则
```math
 D=\frac tr\left(\Pr(\mathcal C)+
     \mathbb E[\mathbf1_{\mathcal C^c}f(Y)]\right).
```
由 $`0\le f\le1`$ 和 (4)，
```math
 \mathbb E f(Y)\le r^2/t,\qquad
 \mathbb E X=\sum_i x_i^2/t\le r^2 .
\tag{7}
```
最后一个不等式只计前两个下标相同的事件。

取
```math
 R=A^{204},\qquad d_0=A^{-2000r^2},\qquad
 \alpha=A^{-3000r^2},\qquad \xi=A^{-1900r^2}.
```
大于 $`R`$ 的质量比例至多 $`A^{-203}`$。若第一次取到的坐标小于 $`R^{-h}`$，其余都不超过 $`R`$，便有 $`Y<1`$。故小于 $`R^{-h}`$ 的质量比例至多 $`r^2/[t(1-A^{-203})^h]\le2r^2/t`$。将 $`[R^{-h},R]`$ 划成不超过 $`A^{2100r^2}`$ 个直径至多 $`d_0`$ 的区间，只保留概率至少 $`\alpha`$ 的区间。至此丢掉的质量比例至多 $`A^{-202}`$。

每个保留区间选一个代表 $`c_i`$。任意指定 $`r`$ 个保留区间，允许重复，按顺序落入其中的概率至少为 $`\alpha^r`$。因 $`r^2/t<d_0\alpha^r`$，必有一次这样的抽样满足 $`f(Y)<d_0`$，因此 $`Y`$ 距某个正整数至多 $`d_0R^r`$。由逐因子替换，指定的代表之积距同一整数至多 $`(r+1)d_0R^r\le\xi`$。

特别地，对每个代表都有 $`|c_i^r-n_i|\le\xi`$，其中 $`n_i`$ 是正整数。记 $`z_i=n_i^{1/r}`$。用幂差分解有 $`|z_i-c_i|\le\xi`$，因为 $`z_i\ge1`$。再对 $`r-1`$ 个 $`i`$ 配一个 $`j`$，得到
```math
 |z_i^h z_j-b_{ij}|\le[1+r(R+1)^h]\xi\le A^{-1800r^2},
 \qquad b_{ij}\in\mathbb N_{>0}.
```
两边取 $`r`$ 次方，有
```math
 |n_i^h n_j-b_{ij}^r|
 \le r((R+1)^r+1)^h A^{-1800r^2}<1 .
```
左边是整数，必为零。于是 $`z_j/z_i=b_{ij}/n_i`$ 是有理数。将各 $`n_i`$ 的素因子指数模 $`r`$ 取余，所得正整数 $`q`$ 相同，故 $`z_i=k_i s_q`$，$`k_i`$ 为正整数。每个保留坐标都在相应的 $`k_i s_q`$ 的 $`2\xi`$ 邻域内。

接下来限制 $`q`$。在原坐标用 (3)、(7) 和 $`\max x_i\le r\sqrt t`$，有
```math
 D\ge \beta\sum_i x_i^2/t-A/\sqrt t
 \ge \beta(1-A^{-202})(s_q-2\xi)-A/\sqrt t.
```
与 (4) 比较，先得 $`s_q<3`$，再得 $`\beta s_q\le\beta+c_r+A^{-200}`$。若 $`q>2(r/h)^r`$，因 $`qh^r-2r^r\ge1`$ 且 $`(\beta+c_r)/\beta=(r/h)2^{1/r}`$，两根之差给出
```math
 \beta s_q-(\beta+c_r)\ge\frac{\beta}{h^r r3^h}>A^{-1},
```
矛盾。等号 $`q=2(r/h)^r`$ 会要求 $`h^r\mid2`$，也不成立。因此 $`q\in\mathcal Q`$。

以下固定这个 $`q`$，转用 $`u,T`$ 单位。现在 $`t\le T\le6t`$，$`\mathcal D\le6r`$，$`\sum u_i^2/T\le6r^2`$。对保留下来的坐标，记 $`v_i^*=qk_i`$，则
```math
 |u_i-v_i^*|\le A^{-1800r^2},\qquad v_i^*\le A^{205}.
```
还要删掉落在格点左侧的项。若有 $`b`$ 个这样的下标，其中任意 $`r`$ 个对应的格点乘积除以 $`q^h`$ 是正整数。真实乘积除以 $`q^h`$ 严格更小，差不超过 $`r(A^{205}+1)^h A^{-1800r^2}<1/2`$。归一化取整损失至多是 $`\mathcal D`$，因此
```math
 \binom br\le\frac{12rT^h}{h!q^h},\qquad
 b\le r+(12r^2)^{1/r}T^{1-1/r}.
```
这些下标的总质量比例小于 $`A^{-202}`$。记剩下的下标集为 $`M_*`$，则
```math
 W_*=\sum_{i\notin M_*}u_i\le A^{-200}T,\qquad
 e_i=u_i-v_i^*\in[0,A^{-1800r^2}]\quad(i\in M_*).
\tag{8}
```
同一幂差估计保证，任意 $`r`$ 个 $`M_*`$ 内的项按 $`v^*`$ 替换时得分不变。

## 4　从同一格点族到同一主项

### 4.1　相位估计

记 $`\mathcal R`$ 为 $`\mathcal D`$ 中的取整损失，即
```math
 \mathcal R=\frac{h!q^h}{T^h}\sum_{|I|=r}
 \left\{\prod_{i\in I}u_i/q^h\right\}.
```
在 (3) 对 $`u`$ 取 $`p=0`$，由 $`\sum u_i^2/T\le6r^2`$ 得
```math
 \mathcal D\ge\mathcal R+\frac\beta T\sum u_i^2-A/\sqrt T .
\tag{9}
```
置 $`E_*=\sum_{i\in M_*}e_i`$，$`\rho=\sum_{i\in M_*}v_i^*/T`$。由 (8) 与 $`|M_*|\le T`$，有 $`\rho\ge1-A^{-199}`$。对 $`M_*`$ 的 $`h`$ 元集 $`B`$ 定义
```math
 w_B=\frac{h!}{T^h}\prod_{i\in B} v_i^*,\qquad
 K_B=\prod_{i\in B}k_i,\qquad
 1+\delta_B=\prod_{i\in B}u_i/v_i^* .
```
下列按 $`\rho`$ 表示的估计也适用于将 $`M_*`$ 换成后面的主群，具体误差按第 5 节重算。对 $`i\in M_*`$，
```math
 \sum_{B\not\ni i}w_B
 \ge1-h(1-\rho)-h\max v_i^*/T-\binom h2\sum(v_i^*)^2/T^2
 \ge1-A^{-198}.
```
可按权重 $`v_i^*/T`$ 独立抽样，不足一的概率给一个废点，扣除取到废点、指定点、重复点的概率即得。又有 $`\sum w_B\le1`$。只计 $`M_*`$ 内部边的取整损失，展开乘积的线性项，得到
```math
 \mathcal R_{M_*}\ge\sum_{i\in M_*}e_i\sum_{B\not\ni i}w_B
 \ge(1-A^{-198})E_*,\qquad E_*\le12r .
```
另一方面，
```math
 \sum w_B\delta_B=\frac{h!}{T^h}(e_h(u_{M_*})-e_h(v^*_{M_*}))
 \le hE_*/T .
```
上界由标出一个增量因子得到。故 $`W_*\delta_B>E_*`$ 的 $`B`$ 总权重不超过 $`hW_*/T`$，在 $`E_*=0`$ 时这组为空。

对其余 $`B`$ 有
```math
 \sum_{i\notin M_*}\lfloor u_iK_B(1+\delta_B)\rfloor
 \le\lfloor K_B(W_*+E_*)\rfloor .
```
由于 $`T-W_*-E_*`$ 是整数，右边取整所用小数部分就是 $`\{K_BT\}`$。恰有一个外项的边给出的取整损失至少为
$`w_B(\{K_BT\}/K_B-E_*)`$。将它与内部损失相加，得到
```math
 \mathcal R\ge\sum_B w_B\frac{\{K_BT\}}{K_B}-A^{-196}.
\tag{10}
```
这里减去的误差只需覆盖 $`A^{-198}E_*+hW_*/T`$。此步没有在相位靠近整数时对小数部分作连续近似。

### 4.2　多种格点必须付出的代价

令
```math
 a=\sum_{i\in M_*}\frac{v_i^*}T(1-1/k_i),\qquad
 b=\sum_{i\in M_*}\frac{v_i^*}T(k_i-1).
```
有 $`b\ge2a`$，且 $`\sum u_i^2/T\ge q(\rho+b)`$。对正整数 $`k`$ 有 $`\{kT\}/k\ge p-(1-1/k)`$。按权重 $`v_i^*/(Tk_i)`$ 独立抽样并扣除碰撞，得
```math
 \sum_B w_B/K_B\ge(\rho-a)^h-\binom h2\sum (v_i^*)^2/T^2 .
```
由 (10)，
```math
 \mathcal R\ge p-1+(1-a)^h-A^{-194}.
```
将其和 (9) 代入 (4)，
```math
 a^2\le ha-1+(1-a)^h\le A^{-192}.
```
第一个不等式在 $`h=2`$ 是等式，将 $`h`$ 增加一时右边增加 $`a(1-(1-a)^h)\ge0`$。所以 $`a\le A^{-96}`$，对应 $`k_i>1`$ 的格点总质量至多为 $`2A^{-96}T`$。另由 (9) 和 (4) 直接得到 $`\mathcal R\le p+A^{-195}`$。

## 5　能同时读对所有外项的测试组

现在选取
```math
 L=A^2,\qquad \tau=\frac1{2r(L+1)^r},\qquad
 M=\{i:q\le u_i\le q+\tau\}.
```
注意 $`A^{-3r}\le\tau\le A^{-2r}`$。在 $`M`$ 上令 $`v_i=q`$，并写
```math
 N=|M|,\quad E=\sum_{i\in M}(u_i-q),\quad
 W=\sum_{i\notin M}u_i,\quad j=J-qN .
```
$`M`$ 包含全部 $`M_*`$ 中 $`k_i=1`$ 的项，故 $`W\le A^{-94}T`$。先由 $`E\le\tau T`$ 得 $`qN/T\ge1-A^{-5}`$，按第 4.1 节的内部损失估计即有 $`E\le12r`$。再用此界得到 $`qN/T\ge1-A^{-93}`$，特别是 $`N\ge T/12`$。均匀抽取 $`B\subset M`$，$`|B|=h`$，定义
```math
 1+\delta_B=\prod_{i\in B}(u_i/q),\qquad
 Z_B=\sum_{i\notin M}\lfloor u_i(1+\delta_B)\rfloor,\qquad
 w=\frac{h!q^h}{T^h}\binom Nh .
```
由第 4.1 节同样的估计，$`1\ge w\ge1-A^{-92}`$，$`\mathbb E\delta_B\le2hE/T`$，且内部损失至少为 $`(1-A^{-92})E`$。

若 $`W\delta_B\le E`$，则 $`Z_B\le j`$，总有 $`Z_B-j\le1+W\delta_B`$。故
```math
 \mathbb E(Z_B-j)_+\le2h(1+E)W/T\le A^{-92}.
```
计内部和一个外项的损失，再用 $`W+E-j=p`$，有
```math
\begin{aligned}
 \mathcal R
 &\ge (1-A^{-92})E+w\mathbb E[W(1+\delta_B)-Z_B]\\
 &\ge p+w\mathbb E(j-Z_B)_+-A^{-90}.
\end{aligned}
```
与 $`\mathcal R\le p+A^{-195}`$ 比较，因 $`Z_B,j`$ 是整数，得到
```math
 \Pr(Z_B\ne j)\le A^{-88}.
```
可选定一个 $`Z_B=j`$ 且 $`\delta_B\le4hE/T`$ 的测试组，记其 $`\delta_B`$ 为 $`\delta`$。对 $`i\notin M`$ 令
```math
 v_i=\lfloor u_i(1+\delta)\rfloor,\qquad d_i=u_i(1+\delta)-v_i.
```
在 $`M`$ 内则令 $`d_i=u_i-q`$。任意另一个 $`Z_B=j`$ 的组都读出完全相同的整数向量，因为所有取整式关于 $`\delta_B`$ 同向单调。这就证明了 (1)。

由 $`W\delta\le E/2`$ 及 $`W+E-j=p`$，
```math
\begin{gathered}
 \sum v_i=J,\qquad u_i\le v_i+d_i,\qquad
 \sum_{i\notin M}v_i=j\le A^{-93}T,\qquad
 \sum v_i^2/T\le24r^2,\\
 \sum_{i\notin M}d_i=p-E+W\delta\le p-E/2,\qquad
 \sum d_i=p+W\delta\le2,\qquad
 \sum |u_i-v_i|\le p+2W\delta\le2 .
\end{gathered}
\tag{11}
```
这里 $`E\le2p`$ 来自外项的偏差和非负。最后一式还用了 $`W\delta\le4hEA^{-94}`$。

## 6　将杂项整体取整

将下标分成
```math
 \mathcal A=\{i:v_i\le L,\ d_i\le\tau\},\quad
 \mathcal P=\mathcal A^c,\qquad
 V=\sum_{i\in\mathcal P}v_i,\quad d=\sum_{i\in\mathcal P}d_i .
```
由 $`M\subset\mathcal A`$ 和 (11)，有
```math
 d<1,\qquad \sum_{i\in\mathcal A}d_i\le2(1-d),\qquad
 \#\{i\in\mathcal P:v_i\le L\}\le2/\tau .
\tag{12}
```
第二式可从 $`\sum d_i=p+W\delta`$ 及 $`W\delta\le E/2\le1-d`$ 得到。先以 $`v_i+d_i`$ 替换 $`u_i`$，得分不会下降。全在 $`\mathcal A`$ 的边只用 $`v_i`$ 就给出同样的取整值，因为 $`(L+\tau)^r-L^r\le r(L+1)^{r-1}\tau<1`$，格点乘积和分母 $`q^h`$ 都是整数。

定义
```math
 R_{\mathcal A}=\frac{h!q^h}{T^h}
  \sum_{\substack{I\subset\mathcal A\\|I|=r}}\left\{\prod_{i\in I}v_i/q^h\right\}.
```
对 $`B\subset\mathcal A,\ |B|=h`$，令
```math
 z_B=\prod_{i\in B}v_i/q^h,\quad
 w'_B=\prod_{i\in B}(v_i+d_i)/q^h-z_B,\quad
 g_V(z)=\lceil(V+1)z\rceil-1-Vz\quad(z>0),\quad g_V(0)=0,
```
以及 $`G_{\mathcal A}=(h!q^h/T^h)\sum_B g_V(z_B)`$。恰有一个 $`\mathcal P`$ 中下标的边按 $`B`$ 合并，给出
```math
\begin{aligned}
 \sum_{i\in\mathcal P}\lfloor(v_i+d_i)(z_B+w'_B)\rfloor-Vz_B
 &\le\lfloor(V+d)(z_B+w'_B)\rfloor-Vz_B\\
 &\le g_V(z_B)+(1+q^h)\frac{(V+1)w'_B}{1-d}.
\end{aligned}
```
若 $`z_B>0`$ 且 $`(V+1)w'_B<(1-d)z_B`$，取整自变量严格小于 $`(V+1)z_B`$。其余 $`z_B>0`$ 时，$`z_B\ge q^{-h}`$，最后一项能支付 $`1+(V+1)w'_B`$。当 $`z_B=0`$ 时不等式直接成立。

由 (12)，$`\sum_B w'_B\le2(1-d)(T+2)^{h-1}/(q^h(h-1)!)`$。因此上述误差在 $`\mathcal D`$ 中至多是 $`2h(1+6^h)3^{h-1}(V+1)/T`$。至少两个 $`\mathcal P`$ 下标的边直接按未取整的乘积估计。与 $`v`$ 相比，增量展开后可以标出一个 $`d_i`$ 和另一个 $`\mathcal P`$ 中的因子。故归一化误差至多为
```math
 \frac{h!}{T^h}\frac{2(V+d)(T+2)^{h-1}}{(h-1)!}
 \le 2h3^{h-1}(V+1)/T .
```
两种误差合计至多 $`A(V+1)/T`$。

在 (3) 取 $`B_2\le24r^2`$，并用 $`\sum v_i^2=qJ+\sum v_i(v_i-q)`$，得到
```math
 \boxed{\displaystyle
 T(\mathcal D-\beta q-p)\ge
 \beta\sum_{i\in\mathcal A}v_i(v_i-q)
 +T(R_{\mathcal A}-G_{\mathcal A})+V-A^{6r}.}
\tag{13}
```
具体的常数核算如下。乘上 $`T`$ 后，(3) 的固定误差加上 $`\beta qp`$ 至多为 $`A`$。立方和中 $`v_i\le L`$ 的部分至多 $`24r^5L`$。其余部分由 $`\max v_i\le5r\sqrt T`$，至多为 $`(\beta/4)\sum_{v_i>L}v_i^2`$。而 $`v_i>L`$ 时 $`v_i(v_i-q)\ge v_i^2/2`$，故还留下至少 $`(\beta L/4)\sum_{v_i>L}v_i`$，足以支付这些项的 $`(A+1)\sum_{v_i>L}v_i`$。至于 $`\mathcal P`$ 中 $`v_i\le L`$ 的项，用 (12) 的个数界。所有未支付的误差最多为
```math
 2A+24r^5L+(\beta q+A+1)2L/\tau<A^{6r}.
```

## 7　主群之外能有多少项

记 $`N_b=\#\{i\in\mathcal A:v_i=b\}`$，$`n=N_q`$。对 $`0\le j\le h`$，
```math
 \alpha_j=\frac{q^j n(n-1)\cdots(n-j+1)}{T^j},\qquad
 1\ge\alpha_j\ge1-j(1-qn/T)-j^2q/T\ge1-A^{-90},
\tag{14}
```
其中 $`\alpha_0=1`$，最后用了 $`n\ge |M|`$。

### 7.1　第一支

若 $`q=1`$，则正的 $`z_B`$ 是整数，$`g_V(z_B)=z_B-1`$，且
```math
 z_B-1\le z_B\sum_{i\in B}(1-1/v_i)
 \le\tfrac12 z_B\sum_{i\in B}(v_i-1).
```
按 $`B`$ 求和，固定一个 $`i`$ 后其余因子乘积之和至多 $`T^{h-1}/(h-1)!`$。于是最右边在 $`TG_{\mathcal A}`$ 的单位下总和至多为 $`\beta\sum_{i\in\mathcal A}v_i(v_i-1)`$。含一个 $`b\ge3`$ 和 $`h-1`$ 个 $`1`$ 的组，最右边比最左边至少多 $`1`$。含两个 $`2`$ 和 $`h-2`$ 个 $`1`$ 的组也至少多 $`1`$。设 $`m=N_2`$，保留这些差值，利用 (14) 和 $`h\ge2`$，由 (13) 得
```math
 0\ge T(\mathcal D-\beta-p)\ge
 V+\sum_{b\ge3}N_b+\binom m2/T-A^{6r}.
\tag{15}
```
因此 $`V+\sum_{b\ge3}N_b\le A^{6r}`$，$`m\le 3A^{3r}\sqrt T`$。

### 7.2　第二至第六支

现在 $`q\ge2`$。只看 $`1\le b\le L`$，令
```math
 \mathcal B=\{b:q\nmid b^2\},\quad
 B_0=\sum_{b\in\mathcal B} N_b,\qquad
 H=\sum_{b>q,\ q\mid b^2}N_b,\qquad
 m=\mathbf1_{\{q=4\}}N_2 .
```
对这些 $`q`$，$`1\le b<q`$ 且 $`q\mid b^2`$ 仅有 $`(q,b)=(4,2)`$。所以 $`U=H+B_0+m`$ 是 $`\mathcal A`$ 中正整数值异于 $`q`$ 的总个数，且 $`U+V\le A^{-93}T`$。

在 $`TG_{\mathcal A}`$ 中全为 $`q`$ 的组贡献零。含一个异值 $`b`$、其余均为 $`q`$ 的组贡献
$`hq\alpha_{h-1}N_b g_V(b/q)`$。至少有两个异值的组，由 $`g_V(z)\le z`$，通过指定其中两个异值的位置，贡献至多为 $`h^2L^2U^2/T`$。对单个异值，
```math
 \frac{b(b-q)}2-q\alpha_{h-1}g_V(b/q)
 \ge\begin{cases}
  1,& b>q,\ q\mid b^2,\\
  -8,& b\in\mathcal B .
 \end{cases}
```
第一行用了 $`b\ge q+2`$ 和 $`qg_V(b/q)\le b-1`$。第二行可用 $`b(b-q)/2-b\ge-8`$。对每个 $`b\in\mathcal B`$，$`TR_{\mathcal A}`$ 中两个 $`b`$ 配 $`h-1`$ 个 $`q`$ 的贡献是
```math
 hq\alpha_{h-1}\binom{N_b}2\{b^2/q\}\ge \frac h2\binom{N_b}2 .
```
故这些值的总贡献至少为
```math
 \frac h2\sum_{b\in\mathcal B}\binom{N_b}2-8hB_0
 \ge\frac{h B_0^2}{8L}-200hL .
```

对 $`q=4`$，有 $`g_V(1/2)=-\tfrac12\mathbf1_{\{V\ {\rm odd}\}}`$。平方项与单异值组共给出
$`-2hm+2hm\alpha_{h-1}\mathbf1_{\{V\ {\rm odd}\}}`$。每个 $`2`$ 与一个奇数及 $`h-1`$ 个主项组合又会损失半分，它们对 $`TR_{\mathcal A}`$ 额外贡献 $`2hm\alpha_{h-1}\sum_{b\ {\rm odd}} N_b`$。若 $`J`$ 奇，由 $`J=V+\sum bN_b`$，两个奇数来源必有其一。三个 $`2`$ 与 $`h-2`$ 个主项的边还给出 $`8h(h-1)\alpha_{h-2}\binom m3/T`$。这些边与前面计入的边互不重复。

令 $`Z=V+H+B_0^2`$。将上述估计代入 (13)，得到
```math
\begin{aligned}
 T(\mathcal D-\beta q-p)\ge{}&
 A^{-3}Z-A^{7r}
 -2hm(1-\alpha_{h-1}\mathbf1_{\{J\ {\rm odd}\}})\\
 &+\frac{8h(h-1)}T\alpha_{h-2}\binom m3
 - A^5m^2/T.
\end{aligned}
\tag{16}
```
这里用 $`U^2\le3(H^2+B_0^2+m^2)`$。因 $`H/T\le A^{-93}`$ 且 $`L=A^2`$，有 $`3h^2L^2H^2/T\le H/2`$ 和 $`3h^2L^2 B_0^2/T\le B_0^2/(16L)`$，足以保留所写的 $`A^{-3}Z`$。

### 7.3　半项数和奇偶位

由 (4) 知 (16) 左侧非正。若 $`m\ge\sqrt T`$，用 $`\binom m3\ge m^3/24`$、$`\alpha_{h-2}\ge1/2`$ 和 $`A^5m^2/T\le m`$，得 $`m^3/(3T)\le (2h+1)m+A^{7r}`$。因此一律有
```math
 m\le A\sqrt T,\qquad
 Z\le A^3((2h+1)m+A^{7r})\le A^6\sqrt T .
```
这给出更精确的 (14)。因 $`T-qn\le1+V+LU`$，有 $`1-\alpha_j\le A^{10}/\sqrt T`$。将它代回 (16)，再用 $`\binom m3\ge m^3/6-m^2/2`$，得到
```math
 T(\mathcal D-\beta q-p)\ge
 A^{-3}Z-A^{8r}
 -2hm\mathbf1_{\{J\ {\rm even}\}}
 +\frac{4h(h-1)}{3T}m^3 .
\tag{17}
```
例如，将两处 $`\alpha_j`$ 替换为 $`1`$ 的误差之和至多为
$`2h A^{11}+4h(h-1)A^{13}/3`$，另有 $`4h(h-1)A^2+A^7`$ 可覆盖二次误差。

若 $`q\ne4`$ 则 $`m=0`$。若 $`q=4`$ 且 $`J`$ 为奇数，最后两项为非负的三次项。两种情况用 (4) 即得 $`Z\le A^{10r}`$，后一种还得 $`m\le A^{3r}T^{1/3}`$。若 $`q=4`$ 且 $`J`$ 偶，将 (17) 和 (5) 比较，得到
```math
 A^{-3}Z+\phi_T(m)-\phi_T(m_*)\le A^{8r}+2A .
```
由 (6)，$`Z\le A^{10r}`$ 且 $`|m-m_*|\le A^{5r}T^{1/4}`$。

最后用 (17)、(4) 给第四支的相位一个上界，
```math
 p\le\frac{c_r-\eta_4}{a_4}
      +\frac{4h}{3\sqrt{2(h-1)T}}+\frac{A^{8r}}T<4/5 .
```
事实上第一项等于 $`2-2r(1-2^{-1/r})`$，随 $`r`$ 递减，在 $`r=3`$ 时小于 $`0.77`$。其余两项之和小于 $`0.01`$。

## 8　交给有限尾部归约的参数

在 $`\mathcal A`$ 中，把 $`v_i=q`$ 以及当 $`q=1,4`$ 时的 $`v_i=2`$ 定为普通项。只由普通项组成的边按 $`v`$ 替换不会掉分，已在第 6 节证明。由 (15)、(17)，所有正整数值的例外项个数至多为 $`A^{10r}`$，且 $`\max v_i\le\max(L,V)\le A^{10r}`$。第 5 节给出 $`u_i\le v_i+1`$，故凡是
```math
 v_i=0,\qquad u_i<(1+A^{10r})^{-h}
```
的坐标，所参与的任意边都严格不足一分，可以直接删除。其余 $`v_i=0`$ 的个数由 (11) 至多为 $`2(1+A^{10r})^h`$。正整数例外和这些项合计小于 $`C=A^{100r^2}`$。删除时只删了测试组外且读数为零的坐标，(1) 仍成立。由此第 1 节所列的全部构型条件均已得到。

为得到 (2)，将 (15)、(17) 的下界及 (4)、(5) 的上界按 $`\mathcal D=D/a_q`$ 换回原单位。下界用刚找到的支，上界可在全部支上取最小。由 $`a_q\le1`$，误差在 $`D`$ 中至多为 $`A^{8r}/t`$。再由
```math
 D-E_r(t)=\frac tr\left(1-\prod_{j=0}^{r-1}(1-j/t)\right)
 \in[\beta-r^3/t,\beta]
```
即得 (2)。这里没有假定 $`p`$ 离行首或行尾有正距离。

## 9　极限分布也有可计算的误差

本节补充[任意阶定理第 6 节](higher.md)。这里只需要一个保守的收敛速度，不使用带有非有效常数的数论估计。与[跳点计数稿](higher_jumps.md)中的平方根项和较小余项分开使用。

给定偶数 $`K\ge2`$，取
```math
 Y\ge \max\{t_0^2,\ K^{100(r^3+10)}\}.
\tag{18}
```
设 $`U_q`$ 独立均匀分布在 $`[0,1)`$，$`Z_q=\eta_q+a_q U_q`$，$`\varepsilon`$ 为独立公平的 $`0,1`$ 变量。记
```math
 Z=\min_q Z_q,\qquad
 Z'=\kappa_r\,\varepsilon\,\mathbf1_{\{Z_4=Z\}},\qquad
 H(t)=\min_q H_q(t).
```
有以下三种显式估计。

* 在 $`[r,Y]`$ 上均匀抽取 $`t`$ 时，$`E_r(t)`$ 与 $`Z`$ 的分布函数之差一致不超过 $`200/K`$。更精确地，对任意 $`|\Phi|\le1`$ 且关于两坐标距离之和的 Lipschitz 常数至多为 1 的函数，
```math
 \left|\mathbb E\Phi(E_r(t),\sqrt t(H(t)-E_r(t)))
          -\mathbb E\Phi(Z,Z')\right|\le10^4/K .
\tag{19}
```
* 若 $`Y`$ 为整数，在 $`r\le n\le Y`$ 的整数中均匀抽取 $`n`$，取固定 $`0\le\theta<1`$ 和 $`t=n+\theta`$，则 (19) 仍成立，右侧模型改用 $`Z_1=\theta`$。这里第一坐标的极限可以有原子，所以只对连续测试给出统一保证。
* 令 $`P(y)=\binom yr`$，$`L_r(M)`$ 为 $`P(y)=M`$ 在 $`[r,\infty)`$ 的解，$`S_r(M)`$ 为取得至少 $`M`$ 分的最小总和。取 $`Y=L_r(X)`$，$`X`$ 为正整数，在 $`1\le M\le X`$ 的整数中均匀抽取。则 $`S_r(M)-L_r(M)`$ 与第一种抽样的 $`Z`$ 的分布函数之差也一致不超过 $`200/K`$。

### 9.1　相位盒的误差

用频率 $`\alpha_q=1/a_q`$，但将 $`\alpha_4`$ 改为 $`1/(2a_4)`$，使第四支的奇偶位直接由一个相位的两个半区读出。固定小数部分时略去 $`q=1`$。考虑相位 $`(\{\alpha_q t\})_q`$，第三种抽样取 $`t=L_r(M)+x`$，其中 $`x`$ 可任意固定。下面证明对任意轴平行盒，三种抽样的落入概率与盒体积之差都至多为 $`16/K^8`$。

设 $`N=K^{16}`$，取非零整数向量 $`b`$，$`\max|b_q|<N`$，写 $`\omega=\sum b_q\alpha_q`$。[任意阶定理第 6 节](higher.md)已证这些频率有理线性无关。连续抽样和第三种抽样取 $`l=0`$，整数抽样则取 $`l`$ 为离 $`\omega`$ 最近的整数。由于后一种已去掉频率 1，三种情形都有 $`\omega-l\ne0`$。数 $`2(\omega-l)`$ 是 $`\mathbb Q(2^{1/r},3^{1/r},5^{1/r})`$ 中的代数整数。域次数至多 $`r^3`$，各共轭的绝对值均不超过 $`150N`$，因为 $`|\omega|\le36N`$ 且 $`|l|\le36N+1`$，换共轭后各单项模长不变。因此非零整数域范数给出
```math
 |\omega-l|\ge(200N)^{-r^3}.
```
由直接积分或等比求和，前两种抽样中 $`|\mathbb E \exp(2\pi i\omega t)|\le2(200N)^{r^3}/Y`$。

第三种抽样用积分替代从 1 到 $`X`$ 的和，未归一化的误差至多为 $`1+2\pi|\omega|Y`$，这是复指数沿 $`L_r`$ 走过的总变差再加一个端点。积分令 $`M=P(y)`$，对 $`\exp(2\pi i\omega y)P'(y)`$ 分部积分。因 $`P'`$ 在 $`[r,Y]`$ 非负递增，积分模长至多 $`P'(Y)/(\pi|\omega|)`$。用 $`P'(Y)/X\le2r/Y`$ 和 $`X\ge(Y/2)^r/r!`$，三种情形统一有
```math
 |\mathbb E\exp(2\pi i\omega t)|
 \le A(200N)^{r^3+1}/Y .
```

在每个圆周上取核 $`N^{-1}|\sum_{j=0}^{N-1}\exp(2\pi ijv)|^2`$，它非负、积分为 1，距离原点至少 $`\delta=N^{-1/2}`$ 的部分积分至多为 $`1/(2N\delta)`$，后者由 $`|\sin\pi v|\ge2\|v\|`$ 得到，其中 $`\|v\|`$ 是距最近整数的距离。对所给盒先在各方向扩张或收缩 $`\delta`$，再将指示函数与各圆周核之积卷积。扩张结果加 $`3/(N\delta)`$ 是原指示函数的上界，收缩结果减去同一数是下界，因维数至多为六。各卷积的非零频率至多 $`(2N)^6`$ 个，每个系数模长至多 1。故盒概率的误差至多
```math
 12\delta+\frac3{N\delta}+(2N)^6 A(200N)^{r^3+1}/Y
 \le 16/K^8.
\tag{20}
```
最后一步由 $`\sqrt Y\ge t_0\ge2^6 A\,200^{r^3+1}`$ 及 $`\sqrt Y\ge K^{50(r^3+10)}`$ 得到。该估计对相位平移和盒的开闭端点都一致。

### 9.2　从相位回到得分

将 $`t<\sqrt Y`$ 的部分丢开，前两种抽样中它的概率至多 $`2/\sqrt Y`$。在其余部分，(18) 给出 $`A^{10r}/\sqrt t\le1/K`$。由 (2)，$`|E_r(t)-H(t)|\le2/K`$。第一种抽样中事件 $`H(t)>x`$ 由至多两个盒给出，拆分只来自第四支的奇偶位。均匀相位下 $`Z`$ 的密度至多为 $`\sum_q1/a_q\le36`$。结合 (20)，即得第一种抽样的分布函数误差。

为证明 (19)，在每个相位方向等分为 $`K`$ 个半开区间，第四支的半区边界恰好是分点。每一小盒内，各行价变化至多为 $`2/K`$。若盒中某处有两行价差的绝对值不超过 $`8/K`$，就称其为坏盒。这样的盒内对应两行价在各处都相差不超过 $`12/K`$。均匀相位下，每对不同的行价至少有一个独立且密度不超过 6，故坏盒体积之和至多 $`\binom62\cdot24\cdot6/K=2160/K`$。对全部至多 $`K^6`$ 个盒累加 (20)，概率与体积的绝对差之和至多 $`16/K^2`$。

在其余盒中，行价最小的支固定，第四支的平方根修正也不足以改变胜负。由 (2)，第二坐标 $`\sqrt t(H-E_r)`$ 和本盒对应的 $`Z'`$ 相差至多 $`1/K`$。第一坐标 $`E_r(t)`$ 与同一盒内任意相位对应的 $`Z`$ 相差至多 $`4/K`$。故可逐盒比较测试函数，未能配对的质量、坏盒和被丢开的初始区间用 $`|\Phi|\le1`$ 处理。总误差至多
```math
 5/K+2\cdot2160/K+3\cdot16/K^2+4/\sqrt Y\le10^4/K .
```
固定小数部分时只将第一行价固定为 $`\theta`$，相同证明仍然成立。

最后看第三种抽样。写 $`y=L_r(M)`$，由连续上界及整数点取等，$`y\le S_r(M)\le\lceil y\rceil`$。最小总和可达到，见[任意阶定理第 6 节](higher.md)。因此只需考虑 $`0\le x\le1`$，且
```math
 S_r(M)>y+x
 \quad\Longleftrightarrow\quad
 E_r(y+x)>\frac{h!}{(y+x)^h}\bigl(P(y+x)-P(y)\bigr).
```
对 $`z\ge r`$，有 $`(z-r+1)^h\le h!P'(z)\le z^h`$，逐项微分乘积即可。因此右侧门槛在 $`[x-hr/y,x]`$ 内。事件 $`y<\sqrt Y`$ 的概率至多为 $`P(\sqrt Y)/P(Y)\le Y^{-r/2}`$。其余情况下门槛与 $`x`$ 的误差不超过 $`1/K`$。再用 (2)、(20) 和 $`Z`$ 的密度上界，得到分布函数误差至多 $`3\cdot36/K+32/K^8+Y^{-r/2}\le200/K`$。
