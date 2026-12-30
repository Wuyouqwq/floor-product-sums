# 三阶第二支的完整常数表

接续[三阶余项表](triple.md)第 2 节。把实际坐标除以 $`2^{-2/3}`$，写成

```math
T=2^{2/3}t,\qquad J=\lfloor T\rfloor=2N+s,\qquad
p=T-J,\quad s\in\{0,1\}.
```

下文给出第 $`q=2`$ 支在 $`0\le p<1`$ 上的**全部最优常数**。先根据余类 $`s`$ 查表，取首列门槛不超过 $`p`$ 的最后一行。其贡献为

```math
\boxed{\displaystyle 2\binom N3+s\binom N2+N\Delta+R.}
\tag{1}
```

这是大总和精确归约里的一支，最后仍需与其他支比较。表中的尾部 $`y`$ 以本稿单位表示，$`a^{[h]}`$ 表示 $`h`$ 个 $`a`$。在它之前放 $`N-k`$ 个 $`2`$，其中 $`k=(\sum\lfloor y_i\rfloor-s)/2`$。余下预算最后补足即可。这里的极值比较按 $`(\Delta,R)`$ 的字典序，整数部分总和只固定奇偶。由 [一般阶归约](higher.md) 可知大总和下只需做这一比较。

## 1. 直接查表

令

```math
z=\sqrt{10},\qquad w=\sqrt[3]{32},\qquad u=2\sqrt2-2.
```

**偶数行 $`s=0`$。**

| $`p`$ 的下端点，包含等号 | 近似值 | $`\Delta`$ | $`R`$ | 一种尾部 |
|---|---:|---:|---:|---|
| $`0`$ | 0 | 0 | 0 | 空 |
| $`3z+4/z-10`$ | 0.751744 | 1 | $`-9`$ | $`(4/z,z^{[3]})`$ |
| $`3w+4/w-10`$ | 0.784327 | 1 | $`-8`$ | $`(4/w,w^{[3]})`$ |
| $`u`$ | 0.828427 | 1 | $`-1`$ | $`(\sqrt2,\sqrt2)`$ |
| $`6z-18`$ | 0.973666 | 3 | $`-55`$ | $`(z^{[6]})`$ |

**奇数行 $`s=1`$。**

| $`p`$ 的下端点，包含等号 | 近似值 | $`\Delta`$ | $`R`$ | 一种尾部 |
|---|---:|---:|---:|---|
| $`0`$ | 0 | 0 | 0 | $`(1)`$ |
| $`5z-15`$ | 0.811388 | 1 | $`-28`$ | $`(z^{[5]})`$ |
| $`u`$ | 0.828427 | 1 | $`-2`$ | $`(\sqrt2,\sqrt2,3)`$ |
| $`4z+4/z-13`$ | 0.914022 | 2 | $`-21`$ | $`(4/z,z^{[4]})`$ |
| $`10/w+17w/5-13`$ | 0.944130 | 2 | $`-20`$ | $`(2w/5,10/w,w^{[3]})`$ |
| $`2z+4/z+2\sqrt{32/z}-13`$ | 0.951632 | 2 | $`-19`$ | $`(4/z,z,z,\sqrt{32/z},\sqrt{32/z})`$ |
| $`3z+4/z+16/5-13`$ | 0.951744 | 2 | $`-18`$ | $`(4/z,z,z,z,16/5)`$ |
| $`4w+4/w-13`$ | 0.959129 | 2 | $`-17`$ | $`(4/w,w^{[4]})`$ |

这两张表的第一层门槛，也就是 $`\Delta`$ 发生变化的位置，来自项目的[二次第二支定理](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-2.md)。本稿解决同一 $`\Delta`$ 下如何把最后几分取满。尤其奇数行中间相邻的两道门槛只差约 $`0.000112`$，确实是两步。

## 2. 把尾部分成两组

对任意有限尾部，写

```math
\begin{gathered}
y_i=b_i+e_i,\qquad b_i=\lfloor y_i\rfloor,\qquad
V=\sum b_i=2k+s,\quad E=\sum e_i\le p<1,\\
D=\sum_{i<j}\lfloor y_i y_j/2\rfloor,\qquad
C=\sum_{i<j<l}\lfloor y_i y_j y_l/4\rfloor,\\
\Delta=D-k(k-1+s),\qquad
R=C-2\binom k3-s\binom k2-k\Delta .
\end{gathered}
\tag{2}
```

由 [三阶余项表](triple.md) 的 (2) 即得 (1)。以下假设 $`\Delta`$ 已达二次表中给出的最大值，目标是让 $`R`$ 尽可能大。

**至多保留一个 $`b_i=0`$。** 可先用 [三阶余项表](triple.md) 第 4 节给出的 $`q=2`$ 整数部分上界 $`15`$。事实上只需其式 (6) 至 (8) 的 $`M`$ 界。两个整数部分为零的坐标乘积小于 $`1/4`$，与任一小于 $`16`$ 的坐标再相乘也得零分。合并两者不会使 $`D,C`$ 下降，且 $`V,E`$ 不变。反复做即可。若某一项在二次和三次计算中都完全不贡献，且其整数部分为零，可直接删除。

**暂时移开一部分 $`2`$。** 称一个 $`b_i=2`$ 的坐标为中性项，若对每个 $`j\ne i`$ 都有

```math
\lfloor y_i y_j/2\rfloor=b_j.
```

将所有中性项移开，留下的向量称为核心。每移开一项，$`V`$ 减少 $`2`$，$`D`$ 减少 $`V-2`$，所以 $`\Delta`$ 不变。剩余 $`b_i=2`$ 的坐标仍然各有一条二次得分严格大于 $`b_j`$ 的边，因为中性项不可能是这种边的另一端。此时暂不比较 $`R`$，最后会把需要的中性项加回去。

## 3. 核心的整数部分有多大

此节只对核心计数，仍用 (2) 的字母。记 $`n_j`$ 为 $`b_i=j`$ 的个数，$`m=\max b_i`$，空向量取 $`m=0`$。定义非负整数

```math
g_{ij}=\lfloor y_i y_j/2\rfloor-\lfloor b_i b_j/2\rfloor ,
\qquad G_i=\sum_{j\ne i}g_{ij}.
```

**逐点必要条件。** 删除一个偶整数部分 $`b_i`$ 后，余类不变，$`\Delta`$ 不可能提高。因此

```math
4G_i\ge b_i(b_i-2),\qquad b_i=2\text{ 时还需 } G_i\ge1 .
\tag{3}
```

若删除一个奇整数部分，设 $`o`$ 是奇整数部分个数，$`\Delta'`$ 为删除后的二次增量。相减得

```math
4G_i=b_i(b_i-2)+2(o-1)+2s-1+4(\Delta-\Delta').
\tag{4}
```

对 $`\Delta'`$ 用相反余类在剩余预算 $`E-e_i`$ 下的二次上界。注意这个比较应用在核心上，因为它自身的 $`\Delta`$ 已经达到原预算下的最大值。

对 $`j=2,4`$，选同类小数部分最小的坐标 $`i`$，记 $`e_i=u_0`$。由 (3) 可从其邻居的增量中选出共 $`K=j/2`$ 个单位，分配 $`c_l`$ 个给选中的邻居 $`l`$。记选中者中另有 $`a`$ 个整数部分为 $`j`$。由 $`(j+u_0)e_l\ge2c_l-b_lu_0`$，

```math
1>E\ge (n_j-a)u_0+
\frac{j-u_0\sum_{l:\ c_l>0} b_l}{j+u_0}.
```

于是 $`u_0>0`$，整理得

```math
2n_2<1+\max(4,m),\qquad
4n_4<1+2\max(8,m).
\tag{5}
```

若 $`m\le3`$ 且 $`n_2=2`$，两个 $`2`$ 之间必须得至少 $`3`$ 分。否则选中的邻居只能有 $`b_l\le3`$ 且不同类，此时上式要求 $`4<1+3`$。

**整体必要条件。** 令 $`\rho_{il}=y_i y_l-2\lfloor y_i y_l/2\rfloor`$。展开平方，

```math
4\Delta<\sum_i b_i(4-b_i)+1-s
-2\sum b_i e_i-\sum e_i^2-2\sum_{i<l}\rho_{il}.
```

整数部分为 $`1`$ 的两项若得正分，其小数部分之和至少为 $`u=2\sqrt2-2`$。这样的边至多一条。两条互不相交的边显然不行，若共享一个小数部分为 $`x`$ 的坐标，则另外两个小数部分各至少为 $`(1-x)/(1+x)`$，合计预算超过 $`1`$。因此同为 $`1`$ 的配对给出至少 $`\binom{n_1}2-\mathbf1_{\{E\ge u\}}`$ 的余数和。

同为 $`3`$ 时，写 $`v=3(e_i+e_l)+e_i e_l`$，则 $`\rho_{il}\ge1-v`$。对这样的边求和，并计入这组的 $`-6\sum e_i`$，再用 $`2\sum_{i<l}e_i e_l<1`$，得到

```math
\begin{aligned}
4\Delta <{}& n_1(4-n_1)+2\mathbf1_{\{E\ge u\}}+4n_2
+n_3(4-n_3)+6(n_3-2)_+\\
&+2-s-\sum_{j\ge5}j(j-4)n_j .
\end{aligned}
\tag{6}
```

第一类连同指标至多为 $`6`$，第三类连同正部至多为 $`13`$。若 $`m\ge9`$，右侧至多 $`21+2m-m(m-4)<0`$，故 $`m\le8`$。例如，若 $`n_3\ge11`$，由 (5) 有 $`n_2\le4`$，于是 (6) 右边至多为 $`6+16-23+2-s=1-s`$。这排除了 $`\Delta\ge1`$。当 $`\Delta=0`$ 且已在本行取到最大增量时，又知 $`E<u`$，右边还要减去 2，同样矛盾。这样由 (5)、(6) 逐项可取

```math
(n_0,\ldots,n_8)\le(1,8,4,10,4,7,3,1,1).
\tag{7}
```

这里未合并一般的零分配对。它们对三次得分仍可能有用。

## 4. 两轮整数区间筛选

本节的筛选是计算机辅助证明，完整的纯整数程序见第 6 节。它只用于严格排除不可能的整数部分模式，不据某个小区间的存在断言有实数解。

### 4.1 第一轮只用二次得分

对 $`E<r_0/1000`$ 取网格分母 $`d=256`$，记 $`a_i=\lfloor d e_i\rfloor`$，则 $`\sum a_i\le M_0=\lceil d r_0/1000\rceil-1`$。同一整数部分内按小数部分非降排序。在一个节点上令 $`l_i\le a_i\le u_i`$，用排序和总量限制收紧区间。若 $`i`$ 在同类中的最后一个下标为 $`j`$，则 $`(j-i+1)a_i`$ 不超过 $`M_0`$ 减去区间 $`[i,j]`$ 外的下界之和。

置 $`L_i=d b_i+l_i,\ U_i=d b_i+u_i+1`$。于是 $`d y_i\in[L_i,U_i)`$。对一对下标，两个放大后的坐标之和严格小于

```math
A=\min(U_i+U_j,L_i+L_j+M_0-\sum l_h+1).
```

在闭区间内将总和增到 $`A`$，乘积的最大值在最接近均分的位置。把 $`A/2`$ 截到 $`[\max(L_i,A-U_j),\min(U_i,A-L_j)]`$ 得 $`x`$，写 $`h=2x`$，则 $`h`$ 为整数。此边的二次得分在以下整数区间内，

```math
\left[\left\lfloor\frac{L_iL_j}{2d^2}\right\rfloor,\
\left\lfloor\frac{h(2A-h)-1}{8d^2}\right\rfloor\right].
```

上界减一是因为实际总和严格小于 $`A`$，所有待算的正坐标都能在闭矩形内至少增大一个。零坐标可预先删去。用这些区间检查 $`D`$ 是否可能等于目标，以及 (3)、(4) 能否成立。程序按 $`E-e_i<(M_0+1-l_i)/d`$，用 $`0.751,0.973,0.811,0.914`$ 作为第 1 节四个二次门槛的向下近似来放宽 $`\Delta'`$ 上界。无法排除时，二分最长的 $`a_i`$ 区间。所有区间只剩一个整数而仍未排除，就保留该整数部分模式。

第一轮结果如下。上界 $`r_0/1000`$ 略大于该行的实际预算上端或等于 $`1`$。即使粗区间伸到实际预算外，我们只需覆盖仍处于给定最大增量的真解。

| $`s`$ | $`\Delta`$ | $`r_0`$ | 保留的核心模式数 | 其中最大的 $`b_i`$ |
|---:|---:|---:|---:|---:|
| 0 | 0 | 752 | 17 | 3 |
| 1 | 0 | 812 | 11 | 3 |
| 0 | 1 | 974 | 23 | 5 |
| 1 | 1 | 915 | 10 | 3 |
| 0 | 3 | 1000 | 2 | 3 |
| 1 | 2 | 1000 | 2 | 3 |

### 4.2 至多需要还原两个中性项

若中性项 $`i`$ 对所有不同的 $`j,k`$ 都满足

```math
\left\lfloor y_i y_j y_k/4\right\rfloor
=\lfloor y_j y_k/2\rfloor ,
```

就能把它改成 $`2`$ 并移入主体，不影响 $`\Delta,R`$。不断做这个操作，也删掉对二、三次得分都无用的零整数部分坐标。对每个剩余中性项，必有某个配对满足

```math
\left\lfloor y_i y_j y_k/4\right\rfloor
>\lfloor y_j y_k/2\rfloor .
\tag{8}
```

这时 $`y_j,y_k`$ 都必须大于 $`2`$。事实上，若 $`y_j\le2`$，将 $`i`$ 降到 $`2`$，将小数部分 $`e_i`$ 全给 $`j`$。整数部分都不变，且不损失任何二次分。现在 $`y_j`$ 至少增大到 $`y_j(1+e_i/2)`$，故 $`j,k`$ 之间多得二次分，违背 $`\Delta`$ 最大。

三个中性项本身不能满足 (8)。否则三个小数部分之和至少为 $`3\sqrt[3]{12}-6>0.86`$。$`\Delta=0`$ 时整行预算不足 $`0.812`$，$`\Delta>0`$ 时核心本身至少消耗 $`0.751`$，都不可能。

若至少有三个中性项，在其中选 $`e_i`$ 最小者及相应的 $`j,k`$，设 $`y_j\le y_k`$。若 $`j,k`$ 都在核心，第一轮已证 $`y_j<6`$，将所有中性项降到 $`2`$ 省下至少 $`3e_i`$。若其中一项中性，则 $`y_j<3`$，保留这一项，降低其他中性项可省下至少 $`2e_i`$。两种情形都足够将 $`y_j`$ 增大到 $`y_j(1+e_i/2)`$，又与 $`\Delta`$ 最大矛盾。所以至多剩两个中性项。

### 4.3 第二轮直接检查三次得分

对每个保留核心分别还原零、一、两个中性项。它们的小数部分不大于同类中有二次增益的坐标，否则由单调性也会得到二次增益。因此同类排序时把中性项置前即可。任何含中性项的配对二次得分必须等于另一项的整数部分。

在第一轮的区间检查之外，再用

```math
\lfloor y_i y_j y_l/4\rfloor
\le\left\lfloor\frac{U_i U_j U_l-1}{4d^3}\right\rfloor
```

检查三次得分上界是否够到指定 $`R`$，并要求每个中性项都可能满足 (8)。在 (8) 右侧，除了配对本身的下界，还可以用目标 $`D`$ 减去其他配对上界之和。若有整数部分为零的坐标，则要求它仍有可能在至少一条二次或三次边上得分。

下表列出所有未被排除的模式。数字串逐位表示整数部分，所有留下的模式中都没有中性项。

| $`s`$ | $`\Delta`$ | 另要求 $`E`$ 小于 | 另要求 $`R`$ 至少为 | 未排除的模式 |
|---:|---:|---:|---:|:---|
| 0 | 0 | $`0.752`$ | 1 | 无 |
| 1 | 0 | $`0.812`$ | 1 | 无 |
| 0 | 1 | $`0.974`$ | 0 | 无 |
| 0 | 1 | $`0.829`$ | $`-7`$ | 11，1133 |
| 0 | 1 | $`0.785`$ | $`-8`$ | 1333 |
| 1 | 1 | $`0.915`$ | $`-1`$ | 无 |
| 1 | 1 | $`0.829`$ | $`-27`$ | 113 |
| 0 | 3 | $`1`$ | $`-54`$ | 无 |
| 1 | 2 | $`1`$ | $`-20`$ | 13333 |

## 5. 解开最后五个模式

### 5.1 两个整数部分为 $`1`$ 的坐标

在 $`E<0.829`$ 内，$`1`$ 配 $`3`$ 至多得两分，$`3`$ 配 $`3`$ 至多得五分。在模式 11、113 中，二次得分目标分别是 $`1,5`$，都要求两个 $`1`$ 的乘积至少为 $`2`$，故 $`E\ge u`$。在 1133 中，二次得分目标为 $`13`$。若两个 $`1`$ 的乘积小于 $`2`$，两大项之积必须至少为 $`10`$，且每个大小配对乘积都至少为 $`4`$。设两大项均值为 $`b\ge z`$，两小项各至少为 $`4/b`$，故

```math
E\ge2(b+4/b)-8\ge2(z+4/z)-8>0.829.
```

于是这些模式都要到 $`u`$ 才可能有效。直接取表首两组中含两个 $`\sqrt2`$ 的构造，就能在此处达到对应行的上限。

### 5.2 一个整数部分为 $`1`$ 和三个整数部分为 $`3`$

在模式 1333 中只需考虑 $`E<0.785`$，二次目标是 $`21`$。于是三大项中任意两项乘积至少为 $`10`$，小项与任一大项的乘积至少为 $`4`$。小项小于 $`1.30`$，因为三大项之和至少为 $`3z`$。任意两大项的和小于 $`6.8`$，所以小项配两大项的三次得分恰为 $`3`$，其乘积在 $`[12,16)`$。

因此 $`R\ge-8`$ 要求三大项之积至少为 $`32`$。设它们的均值为 $`b`$，则 $`b\ge w`$，小项至少为 $`4/b`$，故

```math
E\ge3b+4/b-10\ge3w+4/w-10 .
```

取三大项相同即可达到。这证明了偶数行中间多出一分的精确门槛。

### 5.3 一个整数部分为 $`1`$ 和四个整数部分为 $`3`$

记五项为 $`x,a,b,c,d`$，其中 $`3\le a\le b\le c\le d<4`$。二次目标是 $`38`$。仍有所有大项配对恰得 $`5`$ 分，所有大小配对恰得 $`2`$ 分。验证如下。若某个大项配对得 $`6`$ 分，其小数部分之和至少为 $`2\sqrt{12}-6>0.92`$。其余三个坐标间的三条边都达不到上述目标值。又至多有一对得 $`6`$ 分，因为若有共同端点且该端点小数部分为 $`v`$，另外两项的小数部分各至少为 $`3(1-v)/(3+v)>(1-v)/2`$。所以总分必达不到 $`38`$，矛盾。

现有 $`x\ge4/a`$，$`ab\ge10`$，$`x<1.36`$，且任意两大项之和小于 $`6.8`$。所以含 $`x`$ 的三次得分恰为 $`3`$。任意三大项的乘积至少为 $`10^{3/2}>28`$，且其和小于 $`14-(3+4/3)`$，故乘积小于 $`36`$。若有 $`j`$ 个大项三元组的乘积至少为 $`32`$，则

```math
C=6\cdot3+4\cdot7+j,\qquad R=-21+j .
```

以下逐个计算达到 $`j\ge1,2,3,4`$ 的最小总和。固定 $`a`$ 后必有 $`b\ge B=\max(a,10/a)`$，小项只需取 $`x=4/a`$。四个三重乘积从大到小为 $`bcd,acd,abd,abc`$。

* $`j\ge1`$ 时要求 $`bcd\ge32`$。其余三大项的和至少为 $`3\max(B,w)`$，取相等可达。故总和最小值在 $`a=10/w`$，等于 $`10/w+17w/5`$。事实上在该点左侧 $`a+34/a`$ 递减，右侧 $`a+4/a`$ 和 $`\max(B,w)`$ 都不减。
* $`j\ge2`$ 时要求 $`acd\ge32`$。固定 $`a`$ 的最小总和为 $`a+4/a+B+2\max(B,\sqrt{32/a})`$。在 $`a\le z`$ 上，$`a+14/a`$ 和余下的最大值都递减。在 $`a\ge z`$ 上，$`2a+4/a+2\sqrt{32/a}`$ 与 $`4a+4/a`$ 均递增。故最小值在 $`a=z`$，等于 $`2z+4/z+2\sqrt{32/z}`$。
* $`j\ge3`$ 时要求 $`abd\ge32`$。固定 $`a,b`$ 时可取 $`c=b`$ 和 $`d=\max(b,32/(ab))`$。因 $`2b+32/(ab)`$ 对 $`b\ge3`$ 严格递增，取 $`b=B`$ 即可。对 $`a\le z`$，所得 $`a+24/a+\max(10/a,16/5)`$ 递减。对 $`a\ge z`$，$`3a+4/a+32/a^2`$ 与 $`4a+4/a`$ 都递增。因此最小值在 $`a=z`$，等于 $`3z+4/z+16/5`$。
* $`j\ge4`$ 时要求 $`abc\ge32`$。固定 $`a,b`$ 时可取 $`c=d=\max(b,32/(ab))`$。在 $`b\le\sqrt{32/a}`$ 上，$`b+64/(ab)`$ 递减。故可取 $`b=c=d=\max(B,\sqrt{32/a})`$。对 $`a\le w`$，$`a+4/a+3\sqrt{32/a}`$ 递减，$`a+34/a`$ 也递减。对 $`a\ge w`$，所得 $`4a+4/a`$ 递增。因此最小值在 $`a=w`$，等于 $`4w+4/w`$。

减去 $`13`$ 即为表中四道门槛。每个最小点的坐标都在所需整数部分内，并已列为表中见证。由第 4.3 节的所有空行与本节五种模式的比较，表中没有遗漏其他提升常数的相位。根式的数值顺序可用 $`3.16227766<z<3.16227767`$，$`3.17480210<w<3.17480211`$ 和 $`3.1810829<\sqrt{32/z}<3.1810830`$ 直接夹逼。

## 6. 整数证书

下面的 Python 程序只用标准库。每次输出首先给出 $`(s,\Delta)`$、第一轮保留核心个数、最大整数部分。随后每行给 $`1000`$ 倍的预算上界、要求的常数下界、保留的核心数字串和还原的中性项个数。区间搜索遇到第一个不能排除的叶子就返回，因为只需保留该整数模式。完整输出与第 4 节两表一致。

~~~python
from itertools import product, combinations
from math import comb

D = 256

def feasible(b, neutral, s, delta, r, target):
    # b is ordered. Neutral 2s precede the active 2s.
    n, k = len(b), sum(b)//2
    M = (D*r-1)//1000
    o = sum(a%2 for a in b)
    pair_goal = k*(k-1+s) + delta
    triple_goal = None if target is None else (
        2*comb(k,3) + s*comb(k,2) + k*delta + target)
    last = [n-b[::-1].index(a) for a in b]
    pairs = [(i,j) for i in range(n) for j in range(i)]
    triples = list(combinations(range(n),3)) if target is not None else []
    main = {i for i in range(n) if b[i] == 2} - neutral
    need22 = len(main) == 2 and b[-1] <= 3

    def visit(l,u):
        for i in range(1,n):
            if b[i] == b[i-1]:
                l[i] = max(l[i],l[i-1])
        spare = M-sum(l)
        if spare < 0:
            return False
        for i in range(n-1,-1,-1):
            j = last[i]
            u[i] = min(u[i],(spare+sum(l[i:j]))//(j-i))
            if j > i+1:
                u[i] = min(u[i],u[i+1])
            if u[i] < l[i]:
                return False
        L = [D*a+x for a,x in zip(b,l)]
        U = [D*a+x+1 for a,x in zip(b,u)]
        high, low = {}, {}
        gain = [0]*n
        upper = lower = 0
        for i,j in pairs:
            t = min(U[i]+U[j], L[i]+L[j]+spare+1)
            h = max(2*L[i],2*(t-U[j]),min(t,2*U[i],2*(t-L[j])))
            z = (h*(2*t-h)-1)//(8*D*D)
            a = L[i]*L[j]//(2*D*D)
            base = b[i]*b[j]//2
            if i in neutral or j in neutral:
                z = min(z,base)
            if a > z or (need22 and i in main and j in main and z<3):
                return False
            gain[i] += z-base
            gain[j] += z-base
            upper += z
            lower += a
            if target is not None:
                high[j,i], low[j,i] = z,a
        if upper < pair_goal or lower > pair_goal:
            return False
        for i,x in enumerate(b):
            z = x*(x-2)
            if x%2:
                room = (M+1-l[i])*1000
                if s:
                    other = 3 if room>973*D else int(room>751*D)
                else:
                    other = 2 if room>914*D else int(room>811*D)
                z += 2*(o-1)+2*s-1+4*(delta-other)
            if 4*gain[i]<z or (i in main and not gain[i]):
                return False

        if target is not None:
            need = set(neutral)
            if b and b[0] == 0 and gain[0] == 0:
                need.add(0)
            tot = 0
            for i,j,h in triples:
                val = (U[i]*U[j]*U[h]-1)//(4*D**3)
                tot += val
                if b[i] == 0 and val > 0:
                    need.discard(i)
                for a,j1,j2 in ((i,j,h),(j,i,h),(h,i,j)):
                    if a in neutral and b[j1]>=2 and val > max(
                            low[j1,j2],high[j1,j2]+pair_goal-upper):
                        need.discard(a)
            if tot < triple_goal or need:
                return False
        if l == u:
            return True
        i = max(range(n), key=lambda i:u[i]-l[i])
        h = (l[i]+u[i])//2
        return (visit(l[:],u[:i]+[h]+u[i+1:]) or
                visit(l[:i]+[h+1]+l[i+1:],u[:]))

    return visit([0]*n,[M]*n)

def patterns(s,delta,r):
    for count in product(*(range(m+1) for m in (1,8,4,10,4,7,3,1,1))):
        z,a,b,c,d,f,g,h,j = count
        if (a+c+f+h)%2 != s:
            continue
        if (a*(4-a)+2*(r>=829)+4*b+c*(4-c)+6*max(c-2,0)
                +2-s-5*f-12*g-21*h-32*j <= 4*delta):
            continue
        v = [u for u,k in enumerate(count) for _ in range(k)]
        if 2*b >= 1+max(4,v[-1] if v else 0):
            continue
        if feasible(v,set(),s,delta,r,None):
            yield v

jobs = [(0,0,752,[(752,1)]), (1,0,812,[(812,1)]),
        (0,1,974,[(974,0),(829,-7),(785,-8)]),
        (1,1,915,[(915,-1),(829,-27)]),
        (0,3,1000,[(1000,-54)]), (1,2,1000,[(1000,-20)])]
for s,delta,r,tests in jobs:
    roots = list(patterns(s,delta,r))
    print((s,delta), len(roots), max(max(v,default=0) for v in roots),flush=True)
    assert all(max(v,default=0)<=5 and v.count(5)<=1 for v in roots)
    for limit,R in tests:
        out = []
        for v in roots:
            i = sum(x<2 for x in v)
            for k in range(3):
                b = v[:i]+[2]*k+v[i:]
                if feasible(b,set(range(i,i+k)),s,delta,limit,R):
                    out.append((''.join(map(str,v)),k))
        print(limit,R,sorted(out),flush=True)
~~~
