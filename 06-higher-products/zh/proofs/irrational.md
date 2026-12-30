# 无理扣减的典型损失为什么是 $`N^{14/23}`$？

这里的“典型”有两种严格含义。一种是固定正整数 $`N`$，在任一紧区间 $`I=[a_-,a_+]\subset(0,\infty)`$ 上均匀选 $`a`$，其中 $`a_-<a_+`$。另一种是先选定几乎处处的 $`a`$，再让 $`N`$ 跑过正整数，只允许丢掉自然密度为零的例外。以下推导自含。符号与[结构引理](../rigidity.md)一致。

设
```math
t=N\sqrt{2aN},\quad f_a(w)=\max(0,\lfloor w-a\rfloor),\qquad
E_N(a)=\frac a2 N(N-1)(2N-1)
 -\max_{\sum_i x_i=t}\sum_{i<j} f_a(x_i x_j).
```
向量长度可取任意正整数，各项非负。以下概率和期望均对 $`I`$ 上的均匀分布，隐含常数只依赖 $`I`$。记 $`\|u\|=\min_{k\in\mathbb Z}|u-k|`$。

## 1　结论

令 $`P=N^{1/46}`$，$`U=P^{28}=N^{14/23}`$。存在常数 $`C=C_I`$，使充分大的正整数 $`N`$ 满足
```math
\begin{array}{ll}
\Pr(E_N\le U/L)\ll L^{-23/12},&1\le L\le P,\\[2mm]
\Pr(E_N>C L U)\ll L^{-23/12}
       +\dfrac{\log P}{P^{14}\sqrt L},&1\le L\le P^{18}.
\end{array} \tag{1}
```
特别地，$`E_N/U`$ 和 $`U/E_N`$ 依概率有界，而且
```math
\boxed{\quad\mathbb E_{a\in I} E_N(a)\asymp_I N^{14/23}.\quad}
```
对几乎所有固定 $`a>0`$，存在自然密度一的正整数集合，使沿此集合
```math
\boxed{\quad E_N(a)=N^{14/23+o(1)}.\quad}
```
这个指数介于奇分母一般行的 $`1/2`$ 和偶分母的 $`2/3`$ 之间。定理不声称给出每一个无理数的逐行阶或极限分布。

还可以认出最优向量里的第二群坐标。对典型的 $`a`$，把零分对合并完，任一最优向量都能选出一个主群和一个次群。次群有约 $`N^{13/23}`$ 项，每项偏离主群约 $`N^{1/46}`$。次群内部每对都得同一个整数分，单是这部分取整余数相加，就已达到 $`N^{14/23}`$ 量级。精确的概率表述及证明见第 10 节。

还有两条对指定参数成立的逐行上界，见第 9 节。若 $`\inf_{j\ge1}j\|ja\|>0`$，则每个 $`\eta>0`$ 都有 $`E_N(a)\ll_{a,\eta}N^{22/29+\eta}`$。若 $`a`$ 是二次无理数，则 $`E_N(a)\ll_a N^{3/4}`$。这些上界不排除更强的逐行估计。

### 两次整数逼近

把损失预算写成 $`W`$。主群取值 $`z=\sqrt{d+a}`$，其中 $`d`$ 是整数。项数 $`n`$ 与理想项数 $`t/z`$ 的距离允许达到 $`H`$。固定 $`d`$ 后，调整 $`n`$ 使 $`\{tz-na\}`$ 很小，便能让主群和其余项的得分合适。主群门槛有约 $`\sqrt W`$ 个候选，想命中一个长度为 $`W/N`$ 的区间，候选数和区间长度的乘积约为
```math
\sqrt W\cdot H\cdot W/N.
```
但当 $`|t-nz|`$ 达到 $`H\sqrt N`$ 时，还需要一群偏离主群的项。若它们每项偏离约 $`K`$，则项数约为 $`H\sqrt N/K`$，平方损失约为 $`HK\sqrt N`$。它们彼此的乘积也要过关。偏移量要接近某个 $`\sqrt s`$，还要让 $`z\sqrt s`$ 接近整数。候选 $`s`$ 约有 $`K^2`$ 个，允许的误差约为 $`WK/(H^2\sqrt N)`$。

因此有三条平衡关系
```math
HK\sqrt N=W,\qquad
\sqrt W\cdot H\cdot W/N=1,\qquad
K^2\cdot WK/(H^2\sqrt N)=1.
```
解为 $`W=P^{28},H=P^4,K=P`$。最需要证明的是，第二群的整数逼近在任意最优向量里都逃不掉。第 3 节给出这个逆向论证。两次命中的充分性分别用二阶矩证明，不需要假定两事件独立。

## 2　对主群只需无方向的刚性

每对零分项可以合并，因为 $`f_a(u+v)\ge f_a(u)+f_a(v)`$。得分是有上界的非负整数，故最大值存在，并可选一个每对都得正分的最优向量。固定 $`N`$ 时，在 $`I`$ 上有 $`n(n-1)(1+a)\le t^2`$，故这种向量的长度和每对得分都有统一上界。任意给定整数得分下限可由有限多组闭的乘积不等式表示，向量和参数都在紧集内，投影到参数轴仍是闭集。因此本稿所用的最优得分可测。记
```math
\mu=t/n,\quad V=\sum_i(x_i-\mu)^2,\quad
r_{ij}=\{x_ix_j-a\},\quad R=\sum_{i<j}r_{ij}.
```
展开得
```math
E_N=a(n-N)^2(N/n+1/2)-a(n-N)/2+V/2+R. \tag{2}
```
由于 $`n,N`$ 都是整数，前两项之和非负，并且当 $`|n-N|\ge2`$ 时至少为 $`a(n-N)^2/4`$。同一式也适用于任一每对正分的构造，把左边改成它距上界的损失即可。

若 $`E_N\le W`$，$`1\le W=o(N)`$，则存在正整数 $`d`$，置 $`z=\sqrt{d+a}`$，$`y_i=x_i-z`$，满足
```math
\begin{gathered}
 |n-N|+|d+a-2aN|\ll\sqrt W,\qquad \sum_i y_i^2\ll W,\\
 \|tz-na\|\le\sum_i\|zy_i\|\ll W/N,\qquad
 \sum_{i<j}\|y_i y_j\|\ll W. \tag{3}
\end{gathered}
```

由 (2) 知 $`|n-N|\ll\sqrt W`$，$`V+R\ll W`$。取 $`J_0=\{i:|x_i-\mu|\le1/10\}`$，只漏掉 $`O(W)`$ 项。在 $`J_0`$ 中取四个互异下标，有
```math
 |(x_i-x_j)(x_k-x_l)|
 =\|(x_i-x_j)(x_k-x_l)\|
 \le r_{ik}+r_{il}+r_{jk}+r_{jl}.
```
记 $`S=\sum_{i,j\in J_0}|x_i-x_j|`$，求和得 $`S^2\ll N^2W+NS`$，其中重复下标项固定第一对后只有 $`O(N)`$ 种第二对。于是 $`S\ll N\sqrt W`$，可选 $`c_0\in\{x_i:i\in J_0\}`$ 使 $`\sum_{J_0}|x_i-c_0|\ll\sqrt W`$。

只保留 $`|x_i-c_0|\le\eta/\sqrt N`$ 的项，再删去一切 $`r_{ij}>1/100`$ 的边的端点，留下 $`|J|=N-o(N)`$ 个点。选只依赖于 $`I`$ 的小常数 $`\eta>0`$，则 $`J`$ 中各乘积互差小于 $`1/2`$。它们的整数得分必相同，记为 $`d`$。此时 $`z\asymp\sqrt N`$，且 $`u_j=zy_j=O(1)`$ 对 $`j\in J`$ 成立。至多一个 $`u_j`$ 为负，若为 $`-b`$，其余各个 $`u_j`$ 至少为 $`b`$，因为每对乘积至少为 $`z^2`$。故 $`T=\sum_J u_j\ge0`$，$`\sum_J|u_j|\ll T`$。由
```math
 \sum_{i<j,\ i,j\in J}r_{ij}
  =(|J|-1)T+(T^2-\sum_J u_j^2)/(2z^2)
```
得到 $`T\ll W/N`$。在 $`J`$ 上比较 $`\mu`$ 和 $`z`$，用 $`V\ll W`$ 得 $`|\mu-z|^2\ll W/N`$，故 $`\sum y_i^2\ll W`$ 且 $`|z^2-2aN|\ll\sqrt W`$。

对全体 $`i`$ 有 $`x_i/z=O(1)`$。对 $`j\in J`$ 且 $`j\ne i`$，有 $`\|zy_i\|\le r_{ij}+(x_i/z)|u_j|`$。先对 $`j`$ 平均再对 $`i`$ 求和，得到 $`\sum_i\|zy_i\|\ll W/N`$。最后用
```math
 \sum_i zy_i=tz-n(d+a),\qquad
 \|y_i y_j\|\le r_{ij}+\|zy_i\|+\|zy_j\|
```
即得 (3)。

## 3　若项数能多调几次，偏移量自身也必须接近一道门槛

下文把尺度统一写成
```math
\begin{gathered}
W=L P^{28},\qquad D=\sqrt W=L^{1/2}P^{14},\qquad
H=L^{5/12}P^4,\qquad K=L^{7/12}P,\\
\epsilon=W/N=L P^{-18},\qquad
\delta=WK/(H^2\sqrt N)=L^{3/4}P^{-2}.
\end{gathered} \tag{4}
```
有
```math
 W=HK\sqrt N,\qquad D H\epsilon=K^2\delta=L^{23/12}.
```
本节和第 4 节取 $`P^{-1}\le L\le1`$。假设 $`E_N\le W`$ 并已取 (3) 中的 $`n,z`$。若
```math
 |t-nz|\ge H\sqrt N=:M,
```
则必存在正整数 $`s`$ 满足
```math
 \boxed{\quad 1\le s\ll K^2,\qquad
          \|\sqrt{2aNs}\|\ll\delta.\quad} \tag{5}
```

**找出一组大小相近的偏移量。** 记 $`b_i=|y_i|`$。有 $`\sum b_i\ge M`$。对 $`b_i\le1/4`$ 的子集，任意两项的乘积都等于其到最近整数的距离，故由 (3) 这部分的和为 $`O(\sqrt W)=o(M)`$。另一方面，$`b_i>C K`$ 的和至多为 $`\sum b_i^2/(CK)\ll M/C`$。取 $`C`$ 充分大，在 $`[1/4,CK]`$ 内按倍增区间分组。必有某个区间 $`[Y,2Y)`$ 含有
```math
 m\gg M/\sqrt{K Y}
```
项，否则将各组的和相加，用 $`\sum_Y\sqrt{Y/K}\ll1`$ 得到矛盾。设 $`\Delta=W/m^2`$，则
```math
 \Delta\ll\delta Y/\sqrt N,\quad
 \Delta Y^2\ll P^{-22},\quad m\gg M/K\ge P^{26}.
```

**从两条参考边推出某一项的平方也接近整数。** 在这 $`m`$ 项中记 $`e_{ij}=\|b_i b_j\|`$，由 (3) 知总和为 $`O(W)`$。至少四分之三的点满足 $`\sum_{j\ne i}e_{ij}\ll W/m`$。在这些点中取两个点 $`1,2`$ 使 $`e_{12}\ll\Delta`$，再用这两点的行和，选出至少 $`m/2`$ 个其余点 $`i`$ 使 $`e_{1i},e_{2i}\ll\Delta`$。

记 $`k_{12},k_{1i},k_{2i}`$ 为对应乘积的最近整数，均为正数且 $`\asymp Y^2`$。对这些 $`i,j`$，包括 $`i=j`$，有
```math
 b_i b_j=\frac{k_{1i}k_{2j}}{k_{12}}+O(\Delta). \tag{6}
```
若某个 $`i`$ 满足 $`k_{12}\mid k_{1i}k_{2i}`$，就得到 $`|b_i^2-s|\ll\Delta`$，其中 $`s\asymp Y^2`$ 为正整数。

若无这样的 $`i`$，给每点指定一个素数 $`p\mid k_{12}`$，使
```math
 v_p(k_{1i})+v_p(k_{2i})<v_p(k_{12}).
```
同一素数对应的两个不同点 $`i,j`$，至少有一个交叉乘积 $`k_{1i}k_{2j},k_{1j}k_{2i}`$ 不能被 $`k_{12}`$ 整除，直接把两个赋值不等式相加即可。由 (6) 和 $`\Delta Y^2=o(1)`$ 得 $`e_{ij}\gg Y^{-2}`$。素数种类至多 $`O(\log N)`$，因此至少有 $`\gg m^2/\log N`$ 对同类点。总和下界与 $`\Delta Y^2\ll P^{-22}`$ 矛盾。这一步也覆盖 $`k_{12}=1`$ 的情形，此时每点都满足所需整除。

取已经得到的 $`s`$。由 (3) 得
```math
 \|z\sqrt s\|\ll W/N+\sqrt N\,\Delta/Y\ll\delta.
```
把 $`z`$ 换成 $`\sqrt{2aN}`$ 的额外代价至多为 $`O(KD/\sqrt N)=O(L^{13/12}P^{-8})=o(\delta)`$，故 (5) 成立。

## 4　下尾

由 (5)，上述大偏移的情形在 $`a`$ 上的概率至多为 $`O(K^2\delta)`$。事实上对每个 $`s`$，$`a\mapsto\sqrt{2aNs}`$ 的导数在 $`I`$ 上处处 $`\asymp\sqrt{Ns}`$，故命中长度为 $`O(\delta)`$ 的圆周区间的概率为 $`O(\delta)`$。

若 $`|t-nz|<H\sqrt N`$，则 $`|n-t/z|\ll H`$。把 $`I`$ 等分为长度 $`\asymp1/N`$ 的小段。在每段上，由 (3) 至多有 $`O(D)`$ 个候选 $`d`$，固定 $`d`$ 后 $`t/z`$ 的变化是 $`O(1)`$，故至多 $`O(H)`$ 个候选 $`n`$。固定这两个整数，令
```math
 \Phi_{d,n}(a)=\sqrt{2N^3 a(d+a)}-na .
```
有 $`\Phi'_{d,n}\asymp N^2`$。因此该段中 $`\|\Phi_{d,n}\|\ll\epsilon`$ 的相对测度为 $`O(\epsilon)`$。由 (3) 和并集界，这种情形的概率为 $`O(DH\epsilon)`$。相加得 $`\Pr(E_N\le L U)\ll L^{23/12}`$，把 $`L`$ 换成倒数便是 (1) 的第一行。

## 5　上尾的第一次命中，给主群选择 $`d,n`$

本节起取 $`1\le L\le P^{18}`$，尺度仍用 (4)。令 $`\rho=\epsilon/10`$。下面证明，除了概率为
```math
 O\left((D H\epsilon)^{-1}+\frac{\log D}{D}\right) \tag{7}
```
的例外外，存在正整数 $`d,n`$ 满足
```math
 |d+a-2aN|\ll D,\qquad H\le t/z-n\le 4H,\qquad
 0\le\{\Phi_{d,n}\}<\rho,\qquad z=\sqrt{d+a}. \tag{8}
```

仍把 $`I`$ 等分为长度 $`\asymp1/N`$ 的小段 $`J`$。在每段的中点 $`a_0`$ 选离 $`2a_0N-a_0`$ 最近的 $`\lfloor D\rfloor`$ 个整数 $`d`$。各取
```math
 n=\left\lfloor t(a_0)/\sqrt{d+a_0}\right\rfloor
     -\lceil 2H\rceil -h,\qquad 1\le h\le\lfloor H\rfloor.
```
由于 $`t/z`$ 在 $`J`$ 中变化 $`O(1)`$，这些选择全部满足 (8) 的前两项，且 $`n=N+O(D)`$。在各段上数命中 (8) 最后一项的候选个数，拼成随机变量 $`X`$。令 $`B=\lfloor D\rfloor\lfloor H\rfloor`$。由 $`\Phi'\asymp N^2`$，$`\Phi''=O(N^2)`$，在一段内相位走过 $`\asymp N`$ 圈，导数相对变化 $`O(1/N)`$。故每一候选的命中率是 $`\rho(1+O(1/N))`$，即
```math
 \mathbb E X=B\rho(1+O(1/N)).
```

**不同门槛的交叠。** 取同一段内的两个候选，$`d\ne d'`$，$`\ell=|d-d'|`$。记 $`F=\Phi_{d,n}`$，$`G=F-\Phi_{d',n'}`$。在整段有
```math
 F'\asymp N^2,\quad F''=O(N^2),\qquad
 |G'|\asymp N\ell,\quad G''=O(N\ell).
```
确实，对于 $`g=\sqrt{2N^3a(d+a)}`$ 有
```math
 \partial_a\partial_d g=
 \frac{\sqrt{2N^3}\,d}{4\sqrt a\,(d+a)^{3/2}}\asymp N,\qquad
 \partial_a^2\partial_d g=O(N).
```
而 $`|n-n'|=O(D)=o(N)`$。下面证这两个候选的交叠概率至多为
```math
 \rho^2\left(1+O\left(\frac1\ell+\frac1N+
                                    \frac{\ell}{N\rho}\right)\right). \tag{9}
```
这里概率在小段 $`J`$ 内计算。

把 $`J`$ 依 $`F`$ 走完的每个整圈分开。两头不完整圈的命中测度总计 $`O(\rho/N^2)`$，换成段内概率为 $`O(\rho/N)`$。完整圈内 $`G`$ 变化不超过 $`\eta=C\ell/N=o(\rho)`$，最后一步用 $`D/(N\rho)=10/D`$。在模一圆周上定义
```math
 w(v)=\big|[0,\rho)\cap(v+[0,\rho))\big| .
```
对这一圈中任意 $`a`$，双命中的 $`F`$ 余数都落在 $`[0,\rho)`$ 和 $`G(a)+[-\eta,\rho+\eta]`$ 的交中。这个交的长度至多为
```math
 w(G(a))+2\eta\,\mathbf1_{\{\|G(a)\|\le\rho+2\eta\}} .
```
一圈内 $`F'`$ 的相对变化为 $`O(N^{-2})`$，所以把上式在圈中平均再乘 $`1+O(N^{-2})`$，即为该圈双命中率的上界。

合并各圈。$`G`$ 在 $`J`$ 中走过 $`\asymp\ell`$ 圈，导数绝对值的相对变化 $`O(1/N)`$。任意非负周期函数在 $`G`$ 上的均值至多为其整圈均值乘 $`1+O(1/\ell+1/N)`$，由换元并把两头补成整圈即可。由于 $`\int_0^1 w(v)\,dv=\rho^2`$，上式第二项的整圈均值为 $`O(\eta\rho)`$，再加两头不完整 $`F`$ 圈的代价就得 (9)。

**同一门槛的交叠。** 若 $`d=d'`$ 但 $`h\ne h'`$，两相位之差为 $`\pm j a`$，$`j=|h-h'|`$。在有双命中点的小段中，整段都满足 $`\|ja\|\le\rho+O(j/N)`$。这些段合起来的相对测度至多为 $`O(\rho+j/N)=O(\rho)`$，因为 $`H/(N\rho)=o(1)`$。各段双命中率至多是单命中率 $`O(\rho)`$。因此对固定的候选序号和 $`h,h'`$，把各段平均，双命中率为 $`O(\rho^2)`$。这里 $`d`$ 可以随段变动。

每个 $`\ell\ge1`$ 至多对应 $`O(DH^2)`$ 对候选。同一门槛不同 $`h`$ 的共有 $`O(DH^2)`$ 对。加上对角项，由 (9) 得
```math
 \frac{\operatorname{Var}X}{(\mathbb E X)^2}
 \ll (D H\rho)^{-1}+\frac{\log D}{D}
                  +\frac{D}{N\rho}+\frac1N
 \ll (D H\epsilon)^{-1}+\frac{\log D}{D}.
```
切比雪夫不等式给出 (7)。

## 6　上尾的第二次命中，给偏移量选择 $`s`$

除去概率 $`O((K^2\delta)^{-1})`$ 的例外，对满足 (8) 的任意 $`d`$，都存在正整数 $`s,c`$ 使
```math
 s\asymp K^2,\qquad 0\le c-z\sqrt s\ll\delta. \tag{10}
```
当 $`\delta\ge1/10`$ 时直接取 $`s=\lceil K^2\rceil`$，$`c=\lceil z\sqrt s\rceil`$ 即可。以下设 $`\delta<1/10`$，这保证 $`L\le P^{8/3}`$。

在 $`[K^2,4K^2]`$ 中取所有无平方因子的整数，记作 $`\mathcal S`$，则 $`|\mathcal S|\asymp K^2`$。这是因为有平方因子的整数至多为 $`3K^2\sum_{j\ge2}j^{-2}+O(K)`$ 个，且该级数小于 1。令 $`v=\sqrt{2aN}`$。我们寻找一个 $`s\in\mathcal S`$ 满足
```math
 1-3\delta/4\le\{v\sqrt s\}\le1-\delta/4. \tag{11}
```
若找到，则 $`|(z-v)\sqrt s|\ll KD/\sqrt N=o(\delta)`$，因为该上界与 $`\delta`$ 之比为 $`O(P^{-6}L^{1/3})`$。于是取 $`c=\lceil v\sqrt s\rceil`$ 就得到 (10)，且同一选择可用于所有这些 $`d`$。

取一周期的三角形函数 $`w`$，支撑在 (11) 的区间内，正中高度为 1，两侧线性降至 0。其均值 $`b=\delta/4`$，傅里叶系数满足
```math
 |\widehat w(k)|\ll\delta(1+\delta |k|)^{-2},\qquad
 \sum_k |\widehat w(k)|\ll1 .
```
这由两个长度为 $`\delta/4`$ 的区间指示函数卷积后平移、归一化直接得到。截到 $`|k|\le Q=\lfloor P^{11}\rfloor`$，一致误差是 $`O((Q\delta)^{-1})`$。对 $`\omega\ne0`$，换元 $`x=\sqrt{2a}`$ 再分部积分，有
```math
 |\mathbb E e^{2\pi i \omega v}|\ll 1/(\sqrt N\,|\omega|).
```
若 $`s,s'\in\mathcal S`$ 不同，$`|k|,|k'|\le Q`$ 且不全为零，则
```math
 |k\sqrt s+k'\sqrt{s'}|\gg 1/(QK).
```
只需在异号时乘以共轭因子，利用 $`k^2s-k'^2s'`$ 是非零整数。于是每个单项均值与 $`b`$、每个异项乘积均值与 $`b^2`$ 的误差都至多为
```math
 O\left(\frac1{Q\delta}+\frac{QK}{\sqrt N}\right)
 = O\left(P^{-9}L^{-3/4}+P^{-11}L^{7/12}\right)
 \ll \delta/K^2.
```
令 $`Z=\sum_{s\in\mathcal S}w(v\sqrt s)`$。由于 $`0\le w\le1`$，有 $`\mathbb E Z\asymp K^2\delta`$，$`\operatorname{Var}Z\ll K^2\delta`$，故 $`\Pr(Z=0)\ll(K^2\delta)^{-1}`$。这就证明了 (10)。

## 7　把两个命中组合成具体向量

令 (8) 和 (10) 同时成立。记
```math
 u=tz-nz^2,\qquad j=\lfloor u/c\rfloor,\qquad b=u-jc.
```
取 $`n`$ 个 $`z`$，其中 $`j`$ 项各增加 $`c/z`$，另取一项增加 $`b/z`$。总和恰好为 $`t`$。由于 $`u\asymp HN`$，$`c\asymp K\sqrt N`$，有 $`j\asymp H\sqrt N/K=o(N)`$，且 $`j\to\infty`$。向量各项至少为 $`z`$，故每对都得正分。

- 由 $`|n-N|\ll D`$，(2) 中与项数有关的损失为 $`O(D^2)=O(W)`$。偏差平方和 $`V\ll (j+1)K^2\ll HK\sqrt N=W`$。
- 两个原值之间、原值与完整增加项之间的余数均为零。最后一项与原值之间的余数为 $`\{b\}=\{\Phi_{d,n}\}<\rho`$，贡献 $`O(N\epsilon)=O(W)`$。它与其余改动项的余数总和至多为 $`j=O(W)`$。
- 两个完整增加项之间的余数至多为 $`c^2/z^2-s\ll K\delta/\sqrt N`$。这里必须从上方接近。总贡献为
  $`\displaystyle O(j^2 K\delta/\sqrt N)=O(H^2\sqrt N\,\delta/K)=O(W). `$

由 (2) 得 $`E_N\ll W`$。两次命中的例外概率相加，用 $`DH\epsilon=K^2\delta=L^{23/12}`$、$`\log D=O(\log P)`$ 即得 (1) 第二行。

## 8　从概率到平均，再到固定的几乎每个 $`a`$

先注意 $`E_N\ll N`$ 一致成立。取 $`d`$ 为离 $`2aN-a`$ 最近的整数，$`n=\lfloor t/z\rfloor=N+O(1)`$，在 $`n`$ 个 $`z`$ 中把最后一项增加 $`t-nz<z`$，在 (2) 中直接估计即可。增大 (1) 中的 $`C`$ 后，$`C P^{18}U`$ 已覆盖这个上界。对上尾积分，
```math
 \mathbb E E_N\ll U\left(1+\int_1^{P^{18}}
    \left[L^{-23/12}+\frac{\log P}{P^{14}\sqrt L}\right]\,dL\right)
 \ll U .
```
下尾取充分大的固定 $`L`$ 就得 $`\mathbb E E_N\gg U`$。

最后在 (1) 中取 $`L=(\log N)^2`$。把 $`E_N`$ 落在 $`[U/L,CLU]`$ 之外记为例外。每个二进区间 $`[2^j,2^{j+1})`$ 内的例外比例，对 $`a`$ 的期望为 $`O(j^{-23/6})`$，按 $`j`$ 可求和。故对几乎每个 $`a\in I`$，这些比例的和有限，尤其趋于零。由二进分段可知全体例外整数的自然密度为零。用可数多个这样的 $`I`$ 覆盖正半轴即得第 1 节的固定参数结论。证明还给出了密度一集合上的上下界 $`U/(\log N)^2`$ 与 $`CU(\log N)^2`$。

## 9　指定的坏逼近数与二次无理数

本节固定 $`a`$，不再对 $`a`$ 平均。称 $`a`$ 为坏逼近数，如果对一切正整数 $`j`$ 有 $`\|ja\|\gg_a1/j`$。这时 $`\alpha=1/(8a)`$ 也坏逼近。事实上，取最接近 $`j/(8a)`$ 的整数 $`m`$，则 $`8a\|j/(8a)\|=|j-8ma|\ge\|8ma\|\gg_a1/j`$，这里只需考虑充分大的 $`j`$。每个二次无理数都是坏逼近数，因为在其整系数二次多项式中代入分母为 $`j`$ 的附近有理数，多项式值绝对值至少为 $`1/j^2`$，再用中值定理即可。

以下证明对所有充分大的 $`N`$ 都有
```math
 \boxed{\quad
 E_N(a)\ll_{a,\eta}N^{22/29+\eta}\quad(a\text{ 坏逼近},\ \eta>0),
 \qquad
 E_N(a)\ll_a N^{3/4}\quad(a\text{ 二次无理}).
 \quad} \tag{12}
```

### 9.1　只需估计带线性项的一元和

本节重新选尺度，取 $`D=N^{1/3}`$，$`\mathcal D`$ 为离 $`2aN-a`$ 最近的 $`\lfloor D\rfloor`$ 个整数。记
```math
 g(d)=t\sqrt{d+a},\quad e(x)=e^{2\pi i x},\quad
 T_h=\frac1D\sup_{\xi\in\mathbb R}
 \left|\sum_{d\in\mathcal D}e(hg(d)+\xi d)\right|,\qquad
 \theta_h=\|ha\|.
```
给定 $`1\ll H=o(D)`$ 且 $`H\to\infty`$，希望找到 $`d\in\mathcal D`$ 和整数 $`n`$，使
```math
 H\le t/z-n\le4H,\qquad \{g(d)-an\}<\rho,\qquad z=\sqrt{d+a}.
```
一旦找到，取 $`K=\sqrt H`$，$`s=\lceil K^2\rceil`$，$`c=\lceil z\sqrt s\rceil`$，在第 7 节构造中使用 $`c-z\sqrt s\le1`$，即可得
```math
 E_N\ll_a D^2+\sqrt N\,H^{3/2}+N\rho. \tag{13}
```

对任意预先固定的大整数 $`A`$，只需保证
```math
 \sum_{h\ge1}(1+\rho h)^{-A}(1+H\theta_h)^{-A}T_h
```
充分小，所需小常数只依赖于 $`A`$ 和下面两个固定函数。为此取两个非负、光滑、紧支撑且积分为 1 的函数 $`\psi,\varphi`$，支撑分别在 $`(-1/2,1/2)`$ 和 $`(0,1)`$ 中。令
```math
 n_*(d)=N-\frac{d+a-2aN}{4a}-2H,
 \qquad w_\rho(x)=\sum_{m\in\mathbb Z}\varphi((x-m)/\rho).
```
因为 $`t/z=n_*(d)+2H+O_a(D^2/N)`$，只要下式为正就找到所需候选
```math
 \sum_{d\in\mathcal D}\sum_{n\in\mathbb Z}
  \psi\big((n-n_*(d))/H\big)\, w_\rho(g(d)-an). \tag{14}
```
按 $`\widehat\psi(u)=\int\psi(x)e(-ux)\,dx`$ 记傅里叶变换，两个周期化公式为
```math
\begin{aligned}
 w_\rho(x)&=\rho\sum_h\widehat\varphi(\rho h)e(hx),\\
 \sum_n\psi((n-u)/H)e(-ha n)
 &=H\sum_{\ell\in\mathbb Z}\widehat\psi(H(\ell+ha))e(-(\ell+ha)u).
\end{aligned}
```
第二式对 $`x\mapsto\psi((x-u)/H)e(-ha x)`$ 作周期化并在零点取值即得。任意次分部积分保证这些傅里叶级数绝对收敛。在 (14) 中频率 $`h=0`$ 给出 $`(1+o(1))D H\rho`$。其余项中 $`n_*(d)`$ 为仿射函数，故对 $`d`$ 的和至多为 $`D T_{|h|}`$。又有 $`\sum_\ell|\widehat\psi(H(\ell+ha))|\ll_A(1+H\theta_h)^{-A}`$，由此得到上述充分条件。

坏逼近性还给出一个反复使用的计数式。对 $`X\ge1`$，$`h\le X`$ 的点 $`\{ha\}`$ 彼此以及到零点的距离均 $`\gg_a X^{-1}`$。把 $`\theta_h`$ 从小到大排列，第 $`j`$ 个至少为 $`c_a j/X`$，所以对 $`A>1`$，
```math
 \sum_{1\le h\le X}(1+H\theta_h)^{-A}\ll_{a,A} X/H. \tag{15}
```
用 $`X=1/\rho`$ 起作倍增分组，便有
```math
 \sum_{h\ge1}(1+\rho h)^{-A}(1+H\theta_h)^{-A}\ll_{a,A}1/(\rho H)
```
对 $`A>1`$ 成立。

### 9.2　两个初等振荡估计

令
```math
 B(h,k)=D^{-1}
 \left|\sum_{d,d+k\in\mathcal D} e\big(h(g(d+k)-g(d))\big)\right|.
```
对正整数 $`b,J`$ 且 $`bJ\le D`$，有
```math
 T_h^2\ll J^{-1}\left(1+\sum_{1\le k\le J}B(h,bk)\right). \tag{16}
```
把原和的被加项在 $`\mathcal D`$ 外延拓为零，求其平移 $`b,2b,\ldots,Jb`$ 后的平均。对外层下标用柯西不等式，再展开内层平方，非对角项中的线性相位变成常数因子，即得 (16)。

若某实函数 $`F`$ 的导数单调且与所有整数相距至少 $`0<\lambda<1/2`$，那么区间内整数点上的和 $`\sum e(F(d))`$ 为 $`O(1/\lambda)`$。确实，相邻增量 $`u_d=F(d+1)-F(d)`$ 单调，落在同一个 $`[m+\lambda,m+1-\lambda]`$ 内。把 $`e(F(d))`$ 写成相邻指数之差除以 $`e(u_d)-1`$ 再分部求和，利用 $`1/(e(u)-1)`$ 在此区间的上界和总变差均为 $`O(1/\lambda)`$ 即可。

这里用到的导数在 $`\mathcal D`$ 附近为
```math
 g''(d)=-\alpha+O_a(D/N),\qquad g'''(d)\asymp_a1/N.
```
记 $`l=hk`$，$`F(d)=h(g(d+k)-g(d))`$。则
```math
 F'=-l\alpha+O_a(l/D^2),\qquad F''\asymp_a l/N. \tag{17}
```
在 $`l=o(D^2)`$ 时，有两种估计
```math
\begin{aligned}
 B(h,k)&\ll_a\frac1{D\|l\alpha\|}
       &&\text{若 }\|l\alpha\|\ge C_a l/D^2,\\
 B(h,k)&\ll_a \min(1,\sqrt{D/l})
       &&\text{总成立}.
\end{aligned} \tag{18}
```
第一行由单调导数估计立即得到。第二行取 $`\lambda=\sqrt{l/N}`$，$`F'`$ 的值域长度为 $`o(1)`$。靠近整数距离 $`\lambda`$ 内的部分总长为 $`O_a(\sqrt{N/l})`$，其余部分由单调导数估计也是该阶，除以 $`D`$ 即得。

### 9.3　所有坏逼近数

只需证固定 $`0<\eta<1/29`$。取
```math
 H=N^{5/29},\qquad \rho=N^{-7/29+\eta},\qquad
 Q=\lfloor N^{7/29}\rfloor,\qquad J=\lfloor N^{4/29}\rfloor.
```
关键是把不同 $`h,k`$ 的差分按乘积 $`l=hk`$ 合并。对任意 $`\gamma>0`$ 有
```math
 \sum_{1\le h\le Q}\sum_{1\le k\le J} B(h,k)
       \ll_{a,\gamma} N^{2/29+\gamma}. \tag{19}
```
给定 $`l`$ 的分解数为 $`O_\nu(l^\nu)`$，任意 $`\nu>0`$ 均可。对充分大的素数 $`p`$ 有 $`r+1\le p^{\nu r}`$，有限个其余素数各补一个固定常数，按素因子相乘即可。因此只需对不同的 $`l`$ 求和，允许损失任意小的幂。

在 $`Y\le l<2Y`$ 中，$`\{l\alpha\}`$ 的间距以及到零的距离 $`\gg_a1/Y`$。由 (18) 第一行，远离整数的部分之和 $`\ll_a Y\log(2Y)/D`$。余下 $`\|l\alpha\|< C_a l/D^2`$ 的整数至多 $`O_a(Y^2/D^2)`$ 个，这里用到与零的间距，故不需要额外的常数项。由 (18) 第二行，其贡献至多为 $`O_a((Y/D)^{3/2})`$。按倍增区间相加，最大 $`Y`$ 为 $`QJ\le N^{11/29}`$，于是 $`(QJ/D)^{3/2}\le N^{2/29}`$，得到 (19)。

记 $`w_h=(1+\rho h)^{-A}(1+H\theta_h)^{-A}`$。由 (15) 得 $`\sum w_h\ll_{a,A}N^{2/29-\eta}`$。柯西不等式、(16) 取 $`b=1`$ 和 (19) 给出
```math
 \left(\sum_{h\le Q} w_h T_h\right)^2
 \ll_{a,A,\gamma}
 \frac{N^{2/29-\eta}}{J}
 \left(N^{2/29-\eta}+N^{2/29+\gamma}\right)=o(1),
```
其中取 $`\gamma=\eta/2`$。尾部平凡估计为 $`O_A(\rho^{-1}(\rho Q)^{1-A})=o(1)`$，只需预先选 $`A`$ 充分大。由 (13) 得 (12) 第一式。

### 9.4　二次无理数

此时存在固定整数 $`p,r,b`$，$`b\ge1`$，$`r\ne0`$，使 $`\alpha=(p+ra)/b`$。取
```math
 H=N^{1/6},\qquad \rho=C N^{-1/4},\qquad Q=\lfloor N^{3/10}\rfloor.
```
对 $`1\le h\le Q`$ 有更精确的估计
```math
 T_h\ll_a\sqrt{\theta_h}. \tag{20}
```
若 $`\theta_h`$ 大于固定小常数，平凡估计足够。否则取 $`J=\lfloor c_a/\theta_h\rfloor`$，使 $`|r|J\theta_h\le1/4`$。由 $`\theta_h\gg_a1/h`$ 知 $`bJ\ll_a Q=o(D)`$。在步长 $`bk`$ 的 (17) 中，导数主项为 $`-hk(p+ra)`$，到整数的距离恰为 $`|r|k\theta_h`$。导数误差是 $`O_a(hk/D^2)=o(k\theta_h)`$，因为 $`Q^2/D^2=o(1)`$。故单调导数估计给出
```math
 B(h,bk)\ll_a (D k\theta_h)^{-1},\qquad
 T_h^2\ll_a \theta_h+\log N/D\ll_a\theta_h
```
并证明了 (20)。

取固定 $`A=12`$。用 (15)、(20) 和 $`\sqrt{\theta_h}\le H^{-1/2}(1+H\theta_h)^{1/2}`$ 得
```math
 \sum_{h\le Q} w_h T_h\ll_a (\rho H^{3/2})^{-1}=1/C
 \quad\text{左侧的隐含常数与 }C\text{ 无关}.
```
尾部仍为 $`O(\rho^{-1}(\rho Q)^{1-A})=o(1)`$。先选 $`C`$ 充分大，再令 $`N`$ 充分大，便满足 (14) 为正的充分条件。由 (13) 得 (12) 第二式。

## 10　最优向量里也必须长出第二群坐标

回到第 1 节的概率空间和 $`P=N^{1/46}`$。给定任意 $`\tau>0`$，以下所有比较常数都可以只依赖于 $`I,\tau`$，使对充分大的 $`N`$，以至少 $`1-\tau`$ 的概率，**每个合并完零分对的最优向量**都具有如下结构。

存在整数 $`d,p,s`$，其中 $`d,s>0`$，以及互不相交的两个指标集 $`C_0,C_1`$。记 $`z=\sqrt{d+a}`$，则
```math
\begin{array}{c|c|c}
 &\text{项数}&\text{坐标}\\ \hline
 C_0 & n-\Theta(P^{26}) & z+O(P^{-41})\\
 C_1 & \Theta(P^{26}) & z+p/z+O(P^{-53})
\end{array}
```
这里 $`|p|\asymp P^{24}`$，$`s\asymp P^2`$。两群内部及群间的每对得分依次为
```math
 \begin{array}{c|cc}
 & C_0 & C_1\\ \hline
 C_0 & d & d+p\\
 C_1 & d+p & d+2p+s
 \end{array},
 \qquad
 p^2/z^2-s\asymp P^{-24}>0.
```
次群 $`C_1`$ 内每对的取整余数都 $`\asymp P^{-24}`$。此外
```math
 |n-N|\asymp P^{14},\qquad |t/z-n|\asymp P^4,\qquad
 V\asymp R\asymp E_N\asymp P^{28}.
```
任一所有边得分都相同的指标集，至少要漏掉 $`\gg P^{26}`$ 项。定理没有断言两个群覆盖整个向量，或次群唯一。

### 10.1　控制偏移量的数目

先由 (1) 取得 $`E_N\le C_*P^{28}`$，损失任意小的固定概率。下文常数可以依赖 $`C_*`$。取 (3) 的 $`z`$，记 $`b_i=|x_i-z|`$。我们先证明，除去任意小的额外概率，有
```math
 \#\{i:b_i\ge1/4\}\ll P^{26}. \tag{21}
```
对 $`b_i\ge P`$ 由平方和立即得到。对 $`1/4\le Y\le P`$ 的倍增区间 $`[Y,2Y)`$，若其中的数目 $`m`$ 满足
```math
 m\ge B P^{26}(Y/P)^{1/4}
```
且 $`B`$ 是充分大的固定常数，则 $`\Delta=C_*P^{28}/m^2`$ 满足 $`\Delta Y^2\ll P^{-22}`$。因此第 3 节从两条参考边推出 (6) 的论证原样适用，得到某个 $`s\asymp Y^2`$，有
```math
 \|\sqrt{2aNs}\|\ll P^{-18}+\sqrt N\,\Delta/Y+Y P^{-9}
 \ll B^{-2} P^{-1/2}Y^{-3/2}.
```
最后一步对每个固定 $`B`$ 在充分大 $`N`$ 时成立，隐含常数与 $`B`$ 无关。对 $`s`$ 求并集，概率为 $`O(B^{-2}(Y/P)^{1/2})`$。对倍增区间相加为 $`O(B^{-2})`$。选好 $`B`$ 后，在剩下的事件上将各带的数目上界相加，即得 (21)。这些排除事件都只用 $`a`$ 和 $`N`$ 表示，所以同时适用于全部最优向量。

由 (3)，$`b_i<1/4`$ 的偏移量之和 $`\ll P^{14}`$，证明同第 3 节。对其余项应用 (21) 和柯西不等式，得到
```math
 |t-nz|\le\sum_i b_i\ll P^{27}.
```
反过来，若 $`|t-nz|<cP^{27}`$，用第 4 节的分段计数，候选 $`d`$ 至多有 $`O(P^{14})`$ 个，每个 $`d`$ 的候选 $`n`$ 至多有 $`O(cP^4)`$ 个，相位区间长度为 $`O(P^{-18})`$，总概率 $`O(c)`$。先取 $`c>0`$ 充分小。同样在 $`|t-nz|\ll P^{27}`$ 下，把候选 $`d`$ 限制到 $`|d+a-2aN|<c'P^{14}`$ 内，概率为 $`O(c')`$。再取 $`c'`$ 充分小，得到
```math
 |t/z-n|\asymp P^4,\qquad |d+a-2aN|\asymp P^{14}.
```
由 $`t/z=N-(d+a-2aN)/(4a)+O(P^{28}/N)`$ 得 $`|n-N|\asymp P^{14}`$。

现在偏移量之和至少为常数倍 $`P^{27}`$。由 (21)，$`1/4\le b_i<c_1P`$ 的和至多为 $`O(c_1P^{27})`$。由平方和，$`b_i>C_1'P`$ 的和至多为 $`O(P^{27}/C_1')`$。先取 $`c_1`$ 充分小，再取 $`C_1'`$ 充分大，得到
```math
 \#\{i:c_1P\le b_i\le C_1'P\}\asymp P^{26}. \tag{22}
```
由于 $`|\mu-z|=|t-nz|/n\ll P^{-19}`$，仅这些项就已给出 $`V\gg P^{28}`$。

### 10.2　从同一尺度找到同一整数偏移

写 $`z(x_i-z)=p_i+v_i`$，$`p_i`$ 为最近整数。由 (3)，$`\sum|v_i|\ll P^{-18}`$。在 (22) 的带内再用第 3 节两条参考边的论证，取 $`Y\asymp P`$，$`m\asymp P^{26}`$，$`\Delta\ll P^{-24}`$。这里区间长宽比只需是固定常数。所得至少 $`m/2`$ 个点中，除了 $`o(m)`$ 个以外，全都有 $`|b_i^2-s_i|\ll P^{-24}`$，其中 $`s_i\asymp P^2`$ 为整数。确实，若不满足整除的点有 $`u`$ 个，按素因子分组至少有 $`\gg u^2/\log N-O(u)`$ 对同类点，每对贡献 $`\gg P^{-2}`$，由总和 $`O(P^{28})`$ 得 $`u=o(m)`$。

这些点都满足
```math
 \|\sqrt{2aNs_i}\|\ll P^{-2},\qquad
 \big|\,|p_i|-z\sqrt{s_i}\,\big|\ll P^{-2}.
```
在 $`1\le s\le C P^2`$ 内，满足第一式的 $`s`$ 的期望数是 $`O(1)`$，由第 4 节的导数估计即可。由马尔可夫不等式，除去任意小的固定概率，只有有界多个这样的 $`s`$。同时，在同一范围内 $`\|\sqrt{2aNs}\|\ge c_2 P^{-2}`$ 可对全部 $`s`$ 成立，例外概率为 $`O(c_2)`$。以上 $`C`$ 和第一式隐含常数只由前面选好的常数决定。取 $`c_2`$ 充分小，又有 $`|(z-\sqrt{2aN})\sqrt s|\ll P^{-8}`$，便得
```math
 \big|\,|p_i|-z\sqrt{s_i}\,\big|\asymp P^{-2}.
```
因此有 $`\gg P^{26}`$ 个点取同一个 $`s_i=s`$ 和同一个 $`p_i=p`$，因为绝对值由最近整数唯一决定，符号只有两种。再删去 $`|v_i|>P^{-30}`$ 的至多 $`O(P^{12})`$ 个点。其余点满足
```math
 |p|\asymp P^{24},\quad |p^2/z^2-s|\asymp P^{-24},\quad
 x_i=z+p/z+O(P^{-53}).
```
这些点两两相乘再减 $`a`$，得到
```math
 d+2p+s+(p^2/z^2-s)+O(P^{-30}).
```
若括号中为负，每条边的余数都超过 $`1/2`$，总和超过允许的 $`O(P^{28})`$。故必为正，得到所需的次群内得分和余数。仅这一部分已有 $`R\gg P^{52}P^{-24}=P^{28}`$。

### 10.3　主群与交叉得分

我们要取几乎全部 $`p_i=0`$ 的项。对 $`b_i\le1/(3C_1'P)`$ 和 (22) 中的每项 $`j`$，有 $`\|y_i y_j\|=b_i b_j`$。由 (3) 和 (22) 得这些小项的 $`b_i`$ 之和为 $`O(P)`$。其中 $`p_i\ne0`$ 的每项至少有 $`b_i\ge1/(2z)`$，故只有 $`O(P^{24})`$ 项。中间 $`1/(3C_1'P)<b_i<1/4`$ 的项由偏移量之和 $`O(P^{14})`$ 得至多 $`O(P^{15})`$ 项。再用 (21)，共至多 $`O(P^{26})`$ 项 $`p_i\ne0`$。

在 $`p_i=0`$ 的各项里，若两项都小于 $`z`$，则该对余数超过 $`1/2`$，故小于 $`z`$ 的至多 $`O(P^{14})`$ 项。余下的构成主群初选，每项介于 $`z`$ 和 $`z+O(P^{-41})`$ 之间，任意两项恰得 $`d`$ 分。它与次群初选每条交叉边的乘积减 $`a`$ 都是 $`d+p+O(P^{-18})`$，少得一分时余数必超过 $`1/2`$。

把次群初选按坐标排好，只保留较大的一半为 $`C_1`$。若某个主群点对这上半部分有一条边少得一分，则它对下半部分的每条边也都少得一分。这样的主群点至多 $`O(P^{28}/P^{26})=O(P^2)`$ 个。删去后便得 $`C_0`$。于是三类边的得分全部确定。任意同分团若含有两个 $`C_0`$ 的点，便不能含 $`C_1`$ 的点，因为 $`p\ne0`$。若连两个主群点都没有，则漏掉的项更多。这也证明了同分团大小的上界。

证明中只有限次排除可任意缩小概率的事件。依次选取常数，使各次例外概率总和小于 $`\tau`$，即得本节开头的同时性结论。
