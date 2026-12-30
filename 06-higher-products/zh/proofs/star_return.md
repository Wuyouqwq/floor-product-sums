# 完整星被超过以后，还会回来几次？

[固定漏项数的逐分表](star_fixed_second.md) · [漏两项的直接证明](star_pair_second.md) · [增长漏项数的次项](star_secondary.md) · [两相位独立](quadratic_edges.md)

设 $`r=n-k`$，每个 $`r`$ 元乘积单独向下取整，允许任意有限个非负项。想象从整数总和 $`n`$ 开始一点点往下减。最初，要拿分的 $`r`$ 元组都必须用到某些指定项。总和越小，所需的指定项越多。这样的得分族叫完整星。

在完整星第一次被超过后，再把总和往下减，**完整星有时会重新成为唯一最优的得分族**。只漏两项时，这件事发生的频率约为 $`29.12\%`$。这里求出每个漏项数的回归规律。

## 1　结论

用精确的总和门槛来编号。对 $`0\le h<r`$ 置
```math
 B=\binom nk,\qquad D_h=\binom{n-h}k,\qquad
 T_h=r\left(\frac{n-h}{r-h}\right)^{(r-h)/r}.
```
完整 $`h`$ 星要求所得分的 $`r`$ 元组恰好为某 $`n`$ 项中包含全部 $`h`$ 个指定项的那些元组，每个得一分。它花费的最小总和是 $`T_h`$。检验第 $`h`$ 层时，预算**严格小于** $`T_{h-1}`$，$`1\le h<r`$。此时完整 $`h`$ 星能拿 $`D_h`$ 分。

把 $`F_r(T_{h-1}-)>D_h`$ 记为「新」，否则记为「星」。若有别的形状追平完整星，暂归入「星」。首个「新」的下标为 $`h_0`$。把追平也归入「新」时首个下标为 $`h_1`$。

**定理一。** 对 $`n\to\infty,\ 2\le k=o(n)`$，以下断言最终成立。

* $`h_0`$ 和 $`h_1`$ 都在同样四个整数中，设 $`y_k`$ 是第 2 节定义的连续交点参数，则这四个整数为
  $`\displaystyle \boxed{\lfloor ny_k\rfloor-2,\quad\lfloor ny_k\rfloor-1,\quad \lfloor ny_k\rfloor,\quad\lfloor ny_k\rfloor+1.} `$
* 无论中途有无追平，$`h_0+3\le h<r`$ 每一层都是严格的「新」。事实上 $`h\ge h_1+3`$ 就够了。若 $`2\le k\le5`$，可把 $`3`$ 改成 $`2`$。
* 更精确地，对 $`j=0,1`$ 都有
  $`\displaystyle -2.6139347368\ldots-o(1)\le h_j-ny_k \le 0.9946007333\ldots+o(1). \tag{1} `$
  两个常数都是尖锐的。

这就把回归的可能性压缩到三种。下表从第一个「新」写起，最后的「新」以后全是「新」。固定 $`k`$，在任意长度趋于无穷的连续整数区间里均匀选 $`n`$，表中是三类事件的极限百分比。到处只认严格胜负也得到相同频率。

| 漏项数 $`k`$ | 新星新 | 新新星新 | 新星星新 | 合计 |
|---:|---:|---:|---:|---:|
| 2 | 29.1246 | 0 | 0 | 29.1246 |
| 3 | 17.8595 | 0 | 0 | 17.8595 |
| 4 | 11.2829 | 0 | 0 | 11.2829 |
| 5 | 8.3981 | 0 | 0 | 8.3981 |
| 6 | 6.5221 | 0 | 0.7924 | 7.3145 |
| 7 | 6.6787 | 0 | 0.8584 | 7.5371 |
| 8 | 6.6403 | 0.1106 | 0.6627 | 7.4137 |
| 9 | 5.8369 | 0.5903 | 0.7228 | 7.1500 |
| 10 | 5.0720 | 0.8817 | 0.8817 | 6.8353 |
| 20 | 1.9024 | 1.1918 | 1.1918 | 4.2860 |
| 100 | 0.3400 | 0.2988 | 0.2988 | 0.9377 |

**定理二。** 第一类对所有 $`k\ge2`$ 有正频率。第三类恰从 $`k=6`$ 开始有正频率，第二类恰从 $`k=8`$ 开始。$`k\ge10`$ 时，后两类频率**严格相等**。总频率 $`P_k`$ 随 $`k`$ 严格下降，唯一例外是 $`P_6<P_7`$。有
```math
 \boxed{P_k=\frac{0.9578657193\ldots}{k}+O(k^{-2}).}
```
后两类各自的分子为 $`0.3137933335\ldots`$。这里先对每个 $`k`$ 求频率，再令 $`k`$ 增大。第 7 节另给出两者同时增大时，观察多长的整数区间才足够恢复极限分布。

## 2　每往下一层，圆周上走一步

以下常数只依赖 $`k`$。用 $`C_k`$ 表示[独立同分布尾概率两支的唯一交点](iid_binomial.md)，置
```math
 \begin{gathered}
 \zeta=1/k,\qquad M=m_k(C_k),\qquad T=1/M-1,\qquad
 \lambda=M/k,\qquad s=1-\lambda,\\
 q=\frac{k}{k+C_k},\quad y_k=1-q,\quad
 D=1+\zeta(T-1)=s/q,\qquad X=D^{k-1}.
 \end{gathered}
```
也可以只由 $`s^{-k}-D^{-k}=1`$ 的相应正根 $`T`$ 算出各量，$`M=1/(1+T)`$。为与[固定漏项数次项式 (29) 到 (31)](star_fixed_second.md)一致，记
```math
 \begin{gathered}
 R=1+\frac T{1-\zeta},\qquad J=\lfloor R\rfloor,\qquad
 G=R^2-1,\qquad b=\frac{D^2}{(1-\zeta)^2},\qquad
 e=\frac{T^2}{3(1-\zeta)},\\
 Y=\frac{1-\zeta}{2(1+T)},\qquad
 A=1-\frac{Xb}G,\qquad H_0=\frac{YT^2}D+X\left(\frac{b+e}G+Y\right).
 \end{gathered}
```
$`A>0`$。把长度为 $`G`$ 的圆周写成 $`[0,G)`$，用 $`[v]_G=v-G\lfloor v/G\rfloor`$ 表示在圆上取值。在 $`0,1,\ldots,J-1`$ 每处放质量 $`X/R`$，在 $`J`$ 放剩下的 $`X(1-J/R)`$，合计 $`X`$。把质量沿整条实轴周期延拓，得到测度 $`\nu`$。定义右连续周期函数
```math
 H(u)=H_0+\frac{Xu}G-X\min\left(1,\frac{\lfloor u\rfloor+1}R\right),
 \qquad 0\le u<G . \tag{2}
```
每过一个点就向下跳对应的质量，两点之间以斜率 $`X/G`$ 上升。对 $`h-ny_k=x=O(1)`$，令
```math
 u=[b(x-1)-e-Gn\lambda]_G,\qquad S_h=Ax+H(u). \tag{3}
```

**比较规则。** 固定 $`k`$，离开各跳点时，若 $`S_h`$ 大于固定正数则最终是「新」，若小于固定负数则最终只有完整星能取等。这里及下文说离开，指沿所讨论的子列有固定的正距离。在跳点可能用到任一侧值。

具体地，令 $`m`$ 是在 $`T_{h-1}-`$ 下第一张买不起的纯小中心表的中心数，令 $`\delta_n`$ 为式 (29) 的成本差。由该式，
```math
 \delta_n=b(x-1)-e+G(m-n\lambda)+O_k(1/n).
```
$`\delta_n`$ 和所需大中心数 $`j_*`$ 满足该稿式 (30)。因此除跳点外 $`\delta_n=u+O_k(1/n)`$，式 (31) 中的扣减就是式 (2) 的扣减，超出 $`J`$ 后截到 $`1`$。在 $`u`$ 趋于 $`0`$ 时 $`\delta_n`$ 也可能趋于 $`G`$，恰对应 $`H(0-)`$。故第二相最高分减去 $`D_h`$ 后除以 $`kBq^{k-1}/n`$，与 $`S_h`$ 相差 $`o(1)`$，在断点处允许两侧极限。这里用到逐分表的分类，保证即使第二相败了，仍可比较它单独的最好成绩。

$`k\to\infty,\ k/n\to0`$ 时也有同一条正负判别规则，只需在 (3) 中保留精确的 $`ny_k,n\lambda`$，其余有界系数取极限。为核对，记
```math
 M_*=0.34739412469\ldots,\quad T_*=1/M_*-1,\quad C_*=(1-M_*)^2/M_*,
 \qquad e^{-C_*}+e^{-M_*}=1 .
```
此时 $`k y_k=c_k,\ k\lambda=l_k`$ 正是[增长阶稿式 (17)](star_secondary.md)的两个解。极限量记下标 $`\infty`$，有
```math
 R_\infty=1+T_*,\quad G_\infty=R_\infty^2-1,\quad
 X_\infty=e^{T_*-1}=e^{-M_*}/e^{-C_*},\quad b_\infty=1 .
```
增长阶稿的 $`2g=G_\infty`$，$`b_*-u_*=-1-e_\infty`$。把该稿式 (20) 除以 $`\beta e^{-C_*}`$，有
```math
 2d=[x-1-e_\infty-G_\infty\{n\lambda\}]_{G_\infty}+o(1)
```
其中误差按圆周距离计，右端趋于 $`0`$ 时左端也可能趋于 $`G_\infty`$。其定理二正给出所需判别。增长阶不需要已经知道第二相逐分表。

现在关键的约消是 $`A+Xb/G=1`$。往回看 $`j`$ 层，直接得到
```math
 \boxed{\displaystyle S_{h-j}-S_h=\nu((u-jb,u])-j .} \tag{4}
```
回归完全取决于走过的短弧上有多少质量。

## 3　为什么不会第二次回归

先看有界的 $`x`$。$`G>J+2b`$，$`X<3`$。固定 $`k\ge3`$ 时有 $`3b<G`$，故前进三步，最多漏掉一整圈的质量，净增量至少为 $`3-X>0`$。$`k=2`$ 时，两步净增量至少 $`2-X>0`$，三步由[二项稿式 (22)](star_pair_second.md)也严格为正。这些估计允许把两端的跳跃同时算入。$`k\to\infty`$ 时 $`3<G_\infty`$ 且 $`X_\infty<3`$，同样成立。对 $`2\le k\le5`$ 还有 $`X<2,\ 2b<G`$，两步便有严格增益。

对更远的层，先用[固定阶式 (32)、(33)](star_fixed_second.md)或[增长阶式 (21)](star_secondary.md)。若某层已可追平，$`x\ge-2.62-o(1)`$。往后四步，$`x\ge1.38-o(1)`$，最不利的扣减也必然严格胜出。故有界窗口中，一旦星形之外的构造至少追平，三层后必然严格胜出，从此不再回落。对 $`2\le k\le5`$，同理从两层后算起。

这里补足无界的部分，避免只在交点附近成立。设 $`x=h-ny_k\to+\infty`$，令 $`l=n-h`$，$`\beta=k/n`$。

1. 固定 $`k`$ 且 $`l/n`$ 有正下界，直接用[第一相定理](star_fixed.md)。$`k\to\infty`$ 且 $`\beta h`$ 有界时，若 $`\beta h\to C_*`$，用[增长阶式 (20)](star_secondary.md)，因为 $`\beta x\gg\beta`$。若极限大于 $`C_*`$，用同稿式 (4) 对比两条主项即可。
2. 余下只须考虑固定 $`k`$ 而 $`l/n\to0`$，或 $`k\to\infty`$ 而 $`\beta h\to\infty`$。若 $`l/k`$ 有界，利用
   $`\displaystyle T_{h-1}-r\ge(l+1-k)\log\left(1+\frac{k}{l+1-k}\right). `$
   固定 $`k`$ 时右端至少 $`2\log(1+k/2)>1`$，$`r+1`$ 个 1 的得分 $`r+1`$ 已超过有界的 $`D_h`$。若 $`k\to\infty,\ l/k\to1`$，右端大于 $`l-k`$，用 $`r+l-k`$ 个 1 即可，因为 $`r>k`$ 时 $`\binom{r+l-k}{l-k}>\binom l{l-k}`$。若 $`l/k`$ 趋于大于 1 的有限数，右端至少为某个正常数乘 $`k`$，可用 $`r+\lfloor c k\rfloor`$ 个 1，取 $`c>0`$ 充分小。得分的对数远大于 $`k`$，而 $`D_h\le2^l`$。
3. 若 $`l/k\to\infty`$，置 $`\phi_j(u)=j-(u-j)\log(u/(u-j))`$。用 $`-\phi'_k(u)=k^2/(2u^2)(1+O(k/u))`$ 在 $`[l+1,n]`$ 积分，得到
   $`\displaystyle \Delta=r\log(n/T_{h-1})=\phi_k(l+1)-\phi_k(n) \sim\frac{k^2 h}{2nl},\qquad \Delta/\beta\to\infty . `$
   若 $`\Delta\to0`$，取 $`m=\lfloor1/(4\Delta)\rfloor`$。用[纯小中心门槛 $`Q_m`$](star_fixed_second.md)，
   $`\displaystyle r\log(n/Q_m)=\phi_1(m)+\phi_{k-1}(n-m)-\phi_k(n) \ge\frac1{2m}-O(\beta)>\Delta . `$
   这里 $`\phi_j(n)`$ 对 $`j`$ 的导数为 $`-\log(1-j/n)`$。$`m\beta\to0`$，而且 $`m=o(n/k)`$，小中心组确比其余坐标小，所以得分至少为 $`B-\binom{n-m}k\sim Bm\beta`$。写 $`z=l/n`$，则
   $`\displaystyle \frac{D_h}{Bm\beta}\le\frac{z^k}{m\beta} \sim 2k(1-z)z^{k-1}\to0 . `$
   若 $`\Delta`$ 有正下界，则必有 $`k\to\infty`$。取 $`d=\lfloor n-T_{h-1}\rfloor+1=O(\Delta)=o(k)`$。$`n-d`$ 个 1 得到 $`\binom{n-d}r`$ 分，除以 $`B`$ 至少为 $`(\beta/2)^d`$。它严格大于 $`z^k`$，因为
   $`\displaystyle \frac{d\log(2/\beta)}{k\log(1/z)} \ll \frac{\beta(1/z-1)\log(2/\beta)}{\log(1/z)}=o(1). `$
   确实，$`1/z\le\beta^{-1/2}`$ 时用 $`(u-1)/\log u\le u`$，否则直接用 $`\beta/z=k/l\to0`$。

任意反例序列都能取到以上某种子列。这就证明了一次回归的上限，包括所有后续层。

## 4　首层的分布与最窄统一范围

设
```math
 d_j(u)=(\nu((u-jb,u])-j)_+,\qquad
 \widehat H(u)=H(u)+\max(d_1(u),d_2(u)).
```
由 (4)，$`\widehat H(u)`$ 也等于 $`H(u), H(u-b)-A, H(u-2b)-2A`$ 三者中的最大值。第 3 节说明，判断给定层之前是否已有「新」，只需回看当前及前两层。所有端点的单侧取值都可以用于夹逼。固定 $`k`$ 时各错开的跳点互不重合，见第 8 节。增长阶时直接用原来 $`H`$ 的端点界即可。

记
```math
 L_k=\inf_u\frac{\widehat H(u)}A,\qquad
 U_k=\sup_u\frac{\widehat H(u)}A=\frac{H_0}A .
```
最后一步用 $`H(0-)=H_0`$ 且 $`H\le H_0`$。$`\widehat H`$ 只有向下的跳跃，其余各段以正斜率上升，故其值域的闭包没有空隙。第 8 节将验证
```math
 \begin{aligned}
 L_k&>L_\infty
    =\frac{H_{0,\infty}-X_\infty+2X_\infty/G_\infty}{A_\infty}
    =0.0053992667\ldots,\\
 U_k&<U_\infty=\frac{H_{0,\infty}}{A_\infty}
    =2.6139347368\ldots .
 \end{aligned} \tag{5}
```
由此得到 (1)。具体地，$`x<-U_k`$ 且有固定余量时，连单层都不能追平。$`x>-L_k`$ 且有固定余量时，三层中必有一层已严格胜出。把第二个判断用于首层的前一层即可。增长阶的 $`H`$ 在 $`u=2+`$ 取下确界，$`u=G_\infty-`$ 取上确界，两个端点与 (5) 相同。

**定理三。** 固定 $`k`$，按定理二选 $`n`$，取独立均匀随机变量 $`U\in[0,1],V\in[0,G]`$，则
```math
 \boxed{\displaystyle h_j-ny_k\ \Longrightarrow\
                U-\widehat H(V)/A,\qquad j=0,1 .} \tag{6}
```
支撑是整个 $`[-U_k,1-L_k]`$，四个整数偏移各有正频率。先令 $`n`$ 取长区间再令 $`k\to\infty`$，就得到 (1) 两端的尖锐性。

**证明。** 由[超图稿定理五](quadratic_edges.md)，$`1,y_k,\lambda`$ 在有理数上线性无关。对每个非零整数频率求等比数列和即得 $`(\{ny_k\},\{n\lambda\})`$ 在单位方形上等分布，结论对任意起始位置一致。写 $`h=\lfloor ny_k\rfloor+i`$。给定第一相位后，该层的 $`u`$ 在圆上均匀。固定有限多个 $`i`$ 的断点和 $`S_h=0`$ 都是零测事件，所以极限只须比较正负，出现同分的频率趋零。

给定实数 $`x`$，取 $`i=\lfloor x+\{ny_k\}\rfloor`$，则 $`h-ny_k=x-\{x+\{ny_k\}\}`$。判断首层不超过这个 $`h`$，由 (4) 和三层回看规则，只需比较 $`A(x-U)+\widehat H(V)`$ 与零，证明了 (6)。同理，首层不超过 $`\lfloor ny_k\rfloor+i`$ 的极限概率为
```math
 \frac1G\int_0^G\left[i+\frac{\widehat H(u)}A\right]_{[0,1]}\,du,
 \qquad [s]_{[0,1]}=\min(1,\max(0,s)).
```
第 8 节中 $`U_k>2`$，直接代入各跳点可见 $`L_k<1`$。上式取相邻差，或直接用 $`\widehat H/A`$ 的支撑，即知四个偏移全有正频率。

## 5　一次回归有三种长度

以 $`P^{(1)},P^{(2)},P^{(3)}`$ 按表中三列顺序记频率。对圆周函数写 $`\langle f\rangle=G^{-1}\int_0^G f(u)\,du`$。有
```math
 \boxed{\begin{aligned}
 P_k&=\langle d_1\rangle/A,\\
 P^{(2)}&=\langle\min(d_1,d_2)\rangle/A,\qquad
 P^{(3)}=\langle(d_2-d_1)_+\rangle/A,\\
 P^{(1)}&=P_k-P^{(2)}-P^{(3)} .
 \end{aligned}} \tag{7}
```
**证明。** 每次回归只有一个由「新」变回「星」的相邻对。以后一层为当前层，记 $`s=Ax+H(u)`$。该事件等价于 $`-d_1(u)<s<0`$。对每一个整数偏移 $`i`$ 积分再求和，$`x=i-\{ny_k\}`$ 的各单位区间恰好铺满实轴，给定 $`x`$ 后 $`u`$ 均匀。故这个事件的总频率就是第一式。

若当前为「星」、前两层全是「新」，发生的恰是第二类，积分区间长度是 $`\min(d_1,d_2)`$。若当前为「星」、前一层也是「星」、再前一层是「新」，发生的恰是第三类，长度是 $`(d_2-d_1)_+`$。这些等价都用了三层后严格胜出。换元 $`ds=A\,dx`$ 即得 (7)。

还有一个不需区分三类的恒等式。把组别暂时忽略，单用当前层的成绩会把首层偏移的平均值高估
```math
 \frac{\langle\widehat H-H\rangle}A=P_k+P^{(3)} .
```
右边恰好是回归期间完整星占据的平均层数。

## 6　为什么恰在 6、8 和 10 发生变化

若 $`k\le5`$，两步的总质量小于 $`2`$，所以 $`d_2=0`$。单步质量大于 $`1`$ 的区间有正长度，见第 8 节的有理证书。

若 $`k\ge6`$，令
```math
 z=X/R,\quad w=X\min(1,3/R),\quad E=(w-2)_+,\quad K=G-Xb=GA .
```
有 $`1<b<2,\ J\in\{2,3\},\ z<1<2z`$。长度 $`b`$ 的弧上，能让质量超过 $`1`$ 的只有两对相邻点。第一对 $`0,1`$ 给出 $`2z`$。第二对 $`1,2`$ 给出 $`w-z>1`$。若还有 $`2,3`$，它们合计 $`X-2z<1`$。各个配对对应的右端点区间长度都是 $`b-1`$。所以
```math
 \boxed{\displaystyle
 P_k=\frac{(b-1)(z+w-2)}K.} \tag{8}
```

长度 $`2b`$ 的弧上，至少要覆盖三个点才可能超过 $`2`$。若 $`J=3`$，覆盖 $`1,2,3`$ 也不够，因为 $`X-z<2`$。覆盖 $`0,1,2`$ 会得到 $`w`$，若再覆盖第 4 点就得到 $`X`$。由此直接列出
```math
 \begin{aligned}
 K P^{(2)}&=(b-1)E,\\
 K P^{(3)}&=
 \begin{cases}
 (2-b)E+(2b-3)(X-2),&6\le k\le9,\\
 (b-1)E,&k\ge10 .
 \end{cases}
 \end{aligned} \tag{9}
```
例如 $`2b<3`$ 时，$`d_2>0`$ 对应 $`2<u<2b`$，其中一半在 $`2<u<1+b`$ 上，$`d_1\ge d_2`$，另一半 $`d_1=0`$。$`2b>3`$ 时，$`2<u<1+b`$ 不变，$`1+b<u<3`$ 只占长度 $`2-b`$，还要加上 $`3<u<2b`$ 的四点总质量。

首次可能跨过总质量 $`2`$ 的阶数为 $`6`$，因为 $`X`$ 在这里跨过 $`2`$。只靠前三点就能超过 $`2`$ 要等到 $`k=8`$，即 $`w`$ 首次超过 $`2`$。到了 $`k=10`$，$`2b`$ 已经小于 $`3`$，所以后两列恰好相等。式 (8) 减去式 (9) 的两列对每个 $`k`$ 都严格为正。对 $`k\ge10`$，只需用 $`2+z>w`$。

当 $`k\to\infty`$，$`b-1=2T_*/k+O(k^{-2})`$，$`J=2`$。因此 (8)、(9) 的两个首项分子分别是
```math
 \begin{aligned}
 \lim_{k\to\infty} kP_k
   &=\frac{2T_*\,[X_\infty(1+1/R_\infty)-2]}{G_\infty-X_\infty},\\
 \lim_{k\to\infty} kP^{(2)}=\lim_{k\to\infty} kP^{(3)}
   &=\frac{2T_*\,(X_\infty-2)}{G_\infty-X_\infty}.
 \end{aligned}
```
余项由[增长阶稿式 (18)](star_secondary.md)或第 8 节的隐函数求导得到。频率趋零的原因可以直接读图。极限时一步的长度恰等于相邻跳点的距离，得以一次跨过两点的区间正好消失。

## 7　漏项数也增长时，观察多长才够

**定理四。** 令 $`k\to\infty`$，从连续正整数区间 $`N_k,\ldots,N_k+L-1`$ 中均匀选 $`n`$，其中 $`N_k/k\to\infty`$。要使 $`h_j-ny_k`$ 收敛到[增长阶稿式 (23)](star_secondary.md)的极限分布，充要条件恰是
```math
                      L/k\longrightarrow\infty .
```
此时回归概率趋零。若 $`L/k`$ 趋于任一有限正数，回归概率仍趋零，但首层偏移的任何子列极限都有分段常数的密度。

**充分性。** 由 [Lindemann–Weierstrass 定理](https://encyclopediaofmath.org/wiki/Lindemann_theorem)，$`T_*`$ 超越。否则 $`0,-C_*,-M_*`$ 是三个互异的代数数，指数的关系 $`1=e^{-C_*}+e^{-M_*}`$ 不可能成立。特别地 $`C_*/M_*=T_*^2`$ 无理。对任意固定非零整数对 $`(a,c)`$，
```math
 a y_k+c\lambda=\frac{a C_*+c M_*+o(1)}k
```
的分子趋于非零常数。故等比和给出两相位等分布，所需的长度从 $`L/k^2\to\infty`$ 降为 $`L/k\to\infty`$。极限时一步长度为 1，除零测端点外只会跨过至多一个跳点，向下跳最多 $`X_\infty/R_\infty<1`$。所以判别式严格上升，极限中无回归，$`\widehat H=H`$ 几乎处处。(6) 的极限就是增长阶稿的分布。

**必要性。** 若 $`L/k`$ 不趋于无穷，取子列令 $`L/k\to a<\infty`$，并令起始的两相位分别趋于 $`u_0,v_0`$。若 $`a=0`$，偏移取模 1 收敛到一个点，目标分布取模 1 却均匀。若 $`a>0`$，极限相位恰是
```math
 (\{u_0+C_* t\},\{v_0+M_* t\}),\qquad 0\le t\le a
```
其中 $`t`$ 均匀。确实这是等距为 $`1/k`$ 的黎曼和。固定四个偏移中的任一个 $`i`$，沿这条线把 (3) 写成
```math
 x=i-\{u_0+C_*t\},\qquad
 u=[x-1-e_\infty-G_\infty(v_0+M_*t)]_{G_\infty}.
```
除有限多个点，$`u`$ 斜率为 $`-C_*-G_\infty M_*<0`$，判别式 $`A_\infty x+H(u)`$ 的斜率为 $`-C_*-X_\infty M_*<0`$。故只有有限多个跳点或零点，黎曼和中的例外可忽略。若要检验回归，再多取后两层同样成立。每一小段上的首个胜出整数偏移 $`i`$ 都固定，真实偏移 $`x`$ 的斜率是 $`-C_*`$。这给出有限分段常数密度。

目标分布是一个均匀变量减去独立的分段均匀变量。它有连续、紧支撑且非常数的密度，因而不可能等于上面的分段常数密度。必要性得证。

## 8　端点、分界与单调性的有理核验

给出一份只用有理数的证书，避免在 $`k=5,6,8,19`$ 附近把符号看错。$`2\le k\le31`$ 对 $`T`$ 二分，再把 $`0,\ldots,J`$ 的三个平移组 $`i+jb`$（$`j=0,1,2`$）及 $`G`$ 排序。核对相邻点严格分开。由于 $`G>J+2b`$，没有跨圈的额外跳点。每段上 $`d_1,d_2`$ 是常数，$`\widehat H`$ 的最小值只需看左端右极限。程序核验 $`L_k>0.007,\ U_k<2.61`$、各次跨越、三列的正负和 $`P_k`$ 相邻大小。

大阶把 $`\zeta`$ 看作 $`[0,1/31]`$ 上的实变量。由[交点夹逼证明](iid_small.md)式 (15) 后的两条直线计算，整个连续区间都有
```math
 1.8785748<T<1.8785749+0.35\zeta .
```
在此带内，$`J=2,\ 1\le b<1.4`$，$`2b<G-2`$，式 (8) 有效。$`0<u<2b`$ 按 $`0,1,b,2,1+b,2b`$ 划分。把各段的 $`\widehat H-H_0`$ 用左端值从下方控制，依次为
```math
 -z,\quad X/G-1,\quad bX/G-2z,\quad
 2X/G-z-1,\quad (1+b)X/G-2 .
```
它们都大于 $`2bX/G-X`$。在 $`2b<u<G`$ 两个额外修正均为零。因此 $`L_k=(H_0-X+2bX/G)/A`$。

最后对 $`\zeta`$ 求导。令 $`m=T-1,\ P=1+XD`$，写
```math
 V(w)=w^2\int_0^1\frac{s\,ds}{(1+\zeta w s)^2}.
```
交点方程给出
```math
 T'=\frac{V(m)-PV(-M)}{D^{-1}-PM^2/(1-\zeta M)},\qquad
 \frac{X'}X=\frac{(1-\zeta)T'}D-V(m)-\frac mD .
```
两处 $`V`$ 都只需用分母的端点夹逼。把 $`\log(1+\zeta m)/\zeta`$ 夹在 $`m/D,m`$ 之间，再用正指数泰勒和即可夹住 $`X`$。下方程序中函数 `tail` 的三个判别式分别核验 $`U'_k<0,L'_k>0,P'_k>0`$，导数都关于 $`\zeta`$。这样 (5)、大阶单调性和前面的有限核验就接上了。区间类的端点向外舍入到 $`10^{-17}`$ 的网格，最后显示十进制才使用浮点数。

~~~python
from fractions import Fraction as Q
from math import floor, ceil, factorial

class I:
    d = 10**17
    def __init__(s,a,b=None):
        if isinstance(a,I):
            s.l,s.u = a.l,a.u
        else:
            s.l = Q(floor(Q(a)*s.d),s.d)
            s.u = Q(ceil(Q(a if b is None else b)*s.d),s.d)
    def __add__(s,t):
        t=I(t)
        return I(s.l+t.l,s.u+t.u)
    __radd__=__add__
    def __neg__(s):
        return I(-s.u,-s.l)
    def __sub__(s,t):
        return s+(-I(t))
    def __rsub__(s,t):
        return I(t)-s
    def __mul__(s,t):
        t=I(t)
        w=[a*b for a in (s.l,s.u) for b in (t.l,t.u)]
        return I(min(w),max(w))
    __rmul__=__mul__
    def __truediv__(s,t):
        t=I(t)
        assert t.l>0
        return s*I(1/t.u,1/t.l)
    def __rtruediv__(s,t):
        return I(t)/s
    def __pow__(s,m):
        assert m>=0 and s.l>=0
        return I(s.l**m,s.u**m)
    def __lt__(s,t):
        return s.u<I(t).l
    def __gt__(s,t):
        return s.l>I(t).u

def parts(z,T,k=None):
    M=1/(1+T)
    D=1+z*(T-1)
    R=1+T/(1-z)
    G=R**2-1
    b=(D/(1-z))**2
    if k:
        X=D**(k-1)
    else:
        w=(1-z)*(T-1)*I(1/D.u,1)
        assert 0<w<1
        X=sum(w**i/factorial(i) for i in range(18))+I(0,Q(2,factorial(18)))
    e=T**2/(3*(1-z))
    Y=(1-z)*M/2
    a=Y*T**2/D
    H=a+X*((b+e)/G+Y)
    A=1-X*b/G
    assert A>0 and H/A>2
    return M,D,R,G,b,X,e,Y,a,H,A

def tail(z,T):
    M,D,R,G,b,X,e,Y,a,H,A=parts(z,T)
    assert I('2.87')<R<3 and 2<X<I('2.5') and 0<b<I('1.4')
    assert 0<X/R<1 and 1<X*(1-1/R)<2 and G>2+2*b
    m=T-1
    P=1+X*D
    v=m**2/2 * I(1/D.u**2,1)
    u=M**2/2 * I(1,1/(1-z.u*M.u)**2)
    t=(v-P*u)/(1/D-P*M**2/(1-z*M))
    assert 0<t<1
    d=m+z*t
    r=(t+T/(1-z))/(1-z)
    g=2*R*r
    x=X*((1-z)*t/D-v-m/D)
    p=2*b*(d/D+1/(1-z))
    y=-M/2-Y*M*t
    h=a*(2*t/T-1/(1-z)-M*t-d/D)
    h+=x*((b+e)/G+Y)+X*((p+e*(2*t/T+1/(1-z))-(b+e)*g/G)/G+y)
    a1=-(x*b+X*(p-b*g/G))/G
    assert h*A-H*a1<0
    assert (h-x-2*a1)*A-(H-X+2*b*X/G)*a1>0
    N=X*(1+1/R)-2
    assert N>0
    assert p+(b-1)*((x*(1+1/R)-X*r/R**2)/N-(g-x*b-p*X)/(G-X*b))>0
    U=X/R
    assert 2*U>1
    for value in (-U,X/G-1,b*X/G-2*U,
                  2*X/G-U-1,(1+b)*X/G-2):
        assert value>2*b*X/G-X

def finite(k):
    z=Q(1,k)
    def h(t):
        return (1-z/(1+t))**(-k)-(1+z*(t-1))**(-k)-1
    l,u=Q(3,2),Q(5,2)
    for _ in range(55):
        m=(l+u)/2
        if h(m)>0:
            u=m
        else:
            l=m
    assert h(l)<0<h(u)
    M,D,R,G,b,X,e,Y,a,H,A=parts(I(z),I(l,u),k)
    J=floor(R.l)
    assert J<R<J+1 and X<3 and J+2*b<G
    assert k==2 or 3*b<G
    assert H/A<I('2.61')
    assert (X<2 if k<6 else X>2)
    if k>=6:
        assert 1<b<2 and J in (2,3)
        assert (2*b>3 if k<=9 else 2*b<3)
        assert X/R<1<2*X/R and X*(1-2/R)<1
        assert 1<X*(1-1/R)<2
        assert (3*X/R<2 if k<8 else 3*X/R>2)
    points=sorted([I(i)+j*b for j in range(3)
                   for i in range(J+1)]+[G],key=lambda x:x.l)
    out=[I(0)]*3
    hit=False
    for a,c in zip(points,points[1:]):
        assert a<c
        v=(a.u+c.l)/2
        def mass(w):
            if w<0:
                return I(0)
            assert 0<w<G and floor(w.l)==floor(w.u)
            return ((floor(w.l)+1)/R if w<J else I(1))
        r=mass(I(v))
        def drop(j):
            w=I(v)-j*b
            if w<0:
                assert w+G>J
            d=X*(r-mass(w))-j
            assert d>0 or d<0
            return d if d>0 else I(0)
        d,f=drop(1),drop(2)
        if d>0 and f>0:
            assert d<f or f<d
        lb=(H+X*(a/G-r)+max(d,f))/A
        assert lb>I('.007')
        hit |= lb<1
        for i,x in enumerate((d,min(d,f),f-min(d,f))):
            out[i]+=(c-a)*x/(G*A)
    p,u,v=out
    assert hit and p>u+v
    assert (u>0 if k>=8 else u.u==0)
    assert (v>0 if k>=6 else v.u==0)
    return p

rates=[finite(k) for k in range(2,32)]
for k,(r,s) in enumerate(zip(rates,rates[1:]),2):
    assert r<s if k==6 else r>s
for i in range(4):
    z=I(Q(i,124),Q(i+1,124))
    tail(z,I('1.8785748',Q('1.8785749')+Q('.35')*z.u))
print([round(float(r.l),9) for r in rates[:9]])
def expbounds(v):
    assert 0<v<1
    a=sum(v**i/factorial(i) for i in range(25))
    return I(a,a+Q(2,factorial(25)))
l,u=Q("1.878574877655620"),Q("1.878574877655625")
def eq(t):
    return expbounds(1/(1+t))-1/expbounds(t-1)-1
assert eq(l)<0<eq(u)
T=I(l,u)
M,D,R,G,b,X,e,Y,a,H,A=parts(I(0),T)
for v in [(H-X+2*X/G)/A,H/A,
          2*T*(X*(1+1/R)-2)/(G-X),2*T*(X-2)/(G-X)]:
    assert floor(v.l*10**10)==floor(v.u*10**10)
    print(float(v.l),float(v.u))
~~~
