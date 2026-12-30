# 阶数与总和一起增长时，为什么只剩一个根式单位

[固定阶的主群归约](effective_bulk.md) · [主群抽样与整数标签](linear_labels.md) · [另一条鞍点证明](linear_saddle.md) · [线性尺度上的反例](dense_order.md)

设 $`r\to\infty`$，$`z=r/t\to0`$，不要求 $`r^2/t\to0`$。在这个范围，重复下标的概率可以接近 1。这里直接比较最优分数与连续二项式上界。随机选择一个 $`r`$ 元组之后，乘积在第一步可能趋于一个**有随机整数倍数的整数**。第二步用同支的取整损失消去所有随机倍数。

## 1　结论

记 $`F_r(t)`$ 为总和 $`t`$ 的任意有限非负实数列上，不同下标的 $`r`$ 重乘积逐项取整后的最大总分。写
```math
 B=\binom tr,\qquad b_q=q^{1/r},\qquad a_q=b_q/q,\qquad
 H_q(t)=\frac{r-1}{2}(b_q-1)+a_q\{t/a_q\}.
```

**定理。** 在上述双极限下，一致有
```math
 \boxed{\displaystyle
 \frac{1-F_r(t)/B}{z}
 =\min_{1\le q\le5} H_q(t)+o(1).}
 \tag{1}
```
右侧可将 $`H_q(t)`$ 换成 $`(\log q)/2+\{t/a_q\}/q`$。括号内计算相位时须保留准确的 $`a_q`$。用 $`\binom t{r-1}`$ 除绝对缺口也得到相同结论，因为它与 $`zB`$ 之比趋于 1。

取**任一**最优向量 $`(x_i)`$，略去零坐标。有某个 $`q\in\{1,\ldots,5\}`$ 使左侧等于 $`H_q(t)+o(1)`$。用每次按剩余质量抽一个下标、不放回地抽 $`r`$ 次所得的集合 $`I`$，有
```math
 \sum_{i\in I}\log x_i=\log q+o_{\mathbb P}(1),\qquad
 \sum_{i\in I}(x_i-1)=\log q+o_{\mathbb P}(1).
 \tag{2}
```
按每个集合所得分数为权重抽取，也有同样的结论。两种抽样下均有 $`\lfloor X_I\rfloor=q`$ 的概率趋于 1，这里 $`X_I`$ 表示抽中坐标的乘积。

下面给出能继续读出整数标签的版本。用该支单位记
```math
 T=t/a_q=J+p,\quad J=\lfloor T\rfloor,\quad u_i=x_i/a_q,\quad
 y_i=\log(u_i/q).
```
存在主群 $`M`$ 和非负整数 $`v_i`$，满足 $`v_i=q`$ 对 $`i\in M`$ 成立。写
```math
 n=|M|,\qquad A=\sum_{i\in M}(u_i-q),\qquad W=\sum_{i\notin M}u_i .
```
令 $`Y_j`$ 为从 $`M`$ **均匀无放回**抽 $`j`$ 项得到的 $`y_i`$ 之和。则
```math
\begin{gathered}
 n\sim t,\quad W=o(1/z),\quad \max_M |y_i|=o(1),\quad
 \sum_M y_i^2=o(1),\qquad 0\le A=O(1),\\
 \mathbb P(Y_r<0)=o(z),\qquad
 \max_{j\le r}\mathbb E|Y_j|\le C z A,\qquad
 \max_{j\le r}\mathbb E Y_j^2=o(z),\\
 \sum_i v_i=J,\qquad
 \sum_{i\notin M}(v_i-u_i)_+=o(A),\qquad
 A+\sum_{i\notin M}|u_i-v_i|=p+o(A).
 \tag{3}
\end{gathered}
```
$`o(A)`$ 表示绝对值至多 $`\epsilon A`$，$`\epsilon\to0`$，包含 $`A=0`$。同时保留[抽样引理一](linear_labels.md)中逐个保留点的条件负概率上界。另有
```math
 \boxed{\displaystyle
 \mathbb E\sum_{i\notin M}
 \left|\lfloor u_i e^{Y_{r-1}}\rfloor-v_i\right|=o(1).}
 \tag{4}
```
特别地，同一测试组以概率 $`1-o(1)`$ 读对全部外项。这里控制主群偏差的代数和与随机抽样和，未断言每个 $`y_i`$ 都非负。

这给出了线性起算点问题的一道必要归约。要证明[精确表](all_orders.md)从某个绝对常数乘 $`r`$ 起恒成立，仍需在 (3) 之下控制影响分数的少数坐标和所有可能的高阶进位。

## 2　连续上界的两笔损失

对固定 $`q`$，写 $`t/a_q=qN+s+p`$，$`s\in\{0,\ldots,q-1\}`$。放 $`N`$ 个 $`b_q`$ 和一个 $`s a_q`$，剩余总和任意补足。补足前得分 $`G_q=q\binom Nr+s\binom N{r-1}`$。直接相除有
```math
 \frac{q\binom Nr}{B}
 =\prod_{j=0}^{r-1}
 \left(1-\frac{a_q(s+p)+j(b_q-1)}{t-j}\right).
```
各分子的大小为 $`O_q(1)`$，因而乘积等于 $`1-z(a_qs+H_q(t))+O_q(z^2)`$。第二项相对于第一项的比为 $`sr/[q(N-r+1)]=zs a_q+O_q(z^2)`$。故
```math
 D:=\frac{1-F_r(t)/B}{z}\le H_q(t)+O_q(z),
 \qquad D\le (1+\log 2)/2+o(1).
 \tag{5}
```

按剩余质量不放回抽样的集合概率记为 $`P_I`$，令
```math
 X_I=\prod_{i\in I}x_i,\quad L_I=\log X_I,\quad
 d_I=\sum_{i\in I}(x_i-1),\quad
 \gamma=\frac1r\sum_{j=0}^{r-1}\frac{j}{t-j}\sim z/2 .
```
由于最优分数为正，正坐标数至少 $`r`$。把一个给定 $`I`$ 的所有排列等权平均，前 $`j`$ 项的和均值为 $`j(1+d_I/r)`$。对各步的负对数分母用凸性，再在 $`d_I=0`$ 处取切线，最后对指数用凸性，如[固定阶证明第 2 节](higher.md)，得到对**所有**集合的估计
```math
 P_I\ge \frac{X_I}{B}e^{\gamma d_I}.
 \tag{6}
```
写 $`\mu_I=\lfloor X_I\rfloor/B`$。当 $`\mu_I>0`$ 时 $`d_I\ge L_I\ge0`$，所以 $`P_I\ge\mu_I`$，且
```math
 \sum_I(P_I-\mu_I)=zD,\qquad
 D=\frac{\gamma}{z}\sum_I\mu_I d_I+\mathcal R,\qquad
 \mathcal R=\frac1z\sum_I R_I,\quad
 R_I=P_I-\mu_I(1+\gamma d_I).
 \tag{7}
```
逐项有 $`R_I\ge0`$，还可用
```math
 R_I\ge\frac{\{X_I\}}B\exp(-\gamma(d_I)_-)
       \ge\frac{\{X_I\}}B(1-\gamma(d_I)_-).
 \tag{8}
```
这里 $`a_-=\max(-a,0)`$。正分边直接由 (6) 和 $`e^v\ge1+v`$ 得到，零分边用 $`\{X_I\}=X_I`$。

由于 $`P`$ 和 $`\mu`$ 只差总质量 $`O(z)`$，在 $`P`$ 下 $`d_I,L_I`$ 以及
```math
 d_I-L_I=\sum_{i\in I}\psi(x_i),\qquad \psi(x)=x-1-\log x
```
都紧。事实上在 $`\mu`$ 下它们非负且期望有界。任何弱极限都满足 $`L\in\log\mathbb N_{>0}`$，因为在 $`1\le X_I\le K`$ 且 $`\{X_I\}\ge\epsilon`$ 上，$`\mu_I\le K R_I/\epsilon`$，最后可让 $`K\to\infty`$。

## 3　从不放回抽样到独立的稀有事件

取任意序列，以下允许抽子列。给每个下标独立放一个速率 $`x_i`$ 的指数钟。把各钟第一次响铃的时间从早到晚排列，前 $`r`$ 个恰有分布 $`P`$。这是指数分布的无记忆性。记
```math
 w(x)=\min((x-1)^2,1).
```

### 3.1　总体估计

前 $`r`$ 个中至少取到一次 $`i`$ 的概率不小于 $`1-(1-x_i/t)^r\ge1-e^{-zx_i}`$。结合 $`\sum_{i\in I}\psi(x_i)`$ 的紧性，有 $`\max_i zx_i=o(1)`$。在时刻 $`z/2`$ 已响的钟数均值至多 $`r/2`$，方差至多均值，故以概率 $`1-o(1)`$ 它们都在前 $`r`$ 个里。此时各钟已经响的概率一致为 $`(1+o(1))zx_i/2`$。因为 $`w\le C\psi`$，这些独立选中点的 $`w`$ 之和也紧，方差至多均值，于是
```math
 z\sum_i x_i w(x_i)=O(1),\qquad
 \lim_{K\to\infty}\limsup z\sum_{x_i\notin[1/K,K]} x_i=0.
 \tag{9}
```
后式由 $`\psi`$ 在两端趋于无穷得到。若这些点的 $`zx_i`$ 之和不趋于零，至少一个在时刻 $`z/2`$ 前响的概率便有正下界。

因 $`\max_i zx_i=o(1)`$ 且 $`\sum_i zx_i=r`$，正坐标数与 $`r`$ 之比趋于无穷。取唯一的时刻 $`a`$ 使 $`\sum p_i=r`$，其中 $`p_i=1-e^{-a x_i}`$。由 $`\max zx_i=o(1)`$ 知 $`a\sim z`$，$`p_i\sim zx_i`$ 一致成立。记此时各钟的独立示性变量为 $`\xi_i`$。

### 3.2　改用固定时刻不改变极限

取有界连续函数 $`g`$，在 1 的邻域内等于 $`x-1`$，在 $`[1/2,3/2]`$ 外为零。则
```math
 \sum_{i\in I}g(x_i)-\sum_i\xi_i g(x_i)=o_{\mathbb P}(1),
 \qquad m_r:=\sum_i p_i g(x_i)=O(1).
 \tag{10}
```

证明如下。对固定 $`H>0`$，第 $`r`$ 次响铃的时刻以至少 $`1-O(H^{-2})`$ 的概率落在 $`a\pm Hz/\sqrt r`$ 之间。确实，均值函数的导数 $`\sum_i x_i e^{-u x_i}\sim t`$ 在这段内一致成立，计数的方差至多 $`O(r)`$。在整个窗口内，响铃的 $`|g|`$ 之和期望为
```math
 O(H/\sqrt r)\,z\sum_i x_i|g(x_i)|=O(H)
```
（用 (9) 与柯西不等式）。原抽样和因 $`|g(x)-(x-1)|\le C\psi(x)`$ 而紧，故定时和也紧。其方差至多 $`\sum p_i g(x_i)^2=O(1)`$，得到 $`m_r=O(1)`$。

窗口内任一确定子区间，带符号的和方差至多 $`O(H/\sqrt r)`$，均值为 $`o(1)`$。后者因在 $`g`$ 的支撑上
```math
 z x e^{-u x}=(z/a)(1-e^{-a x})(1+O(z))
```
一致成立，故均值绝对值至多 $`O(H/\sqrt r)(|m_r|+O(z\sqrt r))`$。把窗口等分为 $`d`$ 段，固定 $`d,H`$ 时各分点之间的带符号和依概率趋零。每小段绝对值之和的期望至多 $`O(H/d)`$，方差同样趋零。先取 $`H`$ 大，再取 $`d`$ 大，便可控制随机终点，证毕。

对 $`(\log x,x-1)`$ 分别减去 $`g(x)`$，在 $`[1/K,K]`$ 上两个余函数均为 $`O_K(w(x))`$。它们在窗口内的绝对和期望至多 $`O_K(H/\sqrt r)`$。区间外有钟在窗口内响的概率也趋于零，由 (9) 即得。因此
```math
 (L_I,d_I)=\sum_i \xi_i(\log x_i,x_i-1)+o_{\mathbb P}(1).
 \tag{11}
```
这一步没有将所有坐标作有放回抽取。

## 4　为什么只能有整数倍的泊松跳

由 (9)、(10) 再取子列，使 $`m_r\to m`$ 且有限测度
```math
 \nu_r=\sum_i p_i w(x_i)\delta_{x_i}
```
弱收敛到 $`(0,\infty)`$ 上的有限测度 $`\nu`$。记 $`v(x)=(\log x,x-1)`$，$`e=(1,1)`$。固定 $`h=(h_1,h_2)\in\mathbb R^2`$，则 (11) 的极限特征函数是
```math
 \exp\left(
 i m h\cdot e+
 \int \frac{e^{i h\cdot v(x)}-1-i(h\cdot e)g(x)}{w(x)}
 \,d\nu(x)\right).
 \tag{12}
```
被积函数在 1 处取连续延拓 $`-ih_1/2-(h_1+h_2)^2/2`$，在整个正半轴有界。确实，把独立特征函数相乘后取对数，舍去二次以上的误差为
$`O_h(\sum_i p_i^2w(x_i))=o(1)`$。这也说明 (12) 确实对应前面已经紧的二维随机量的任一子列极限。

设 $`x_0\ne1`$ 属于 $`\nu`$ 的支撑。取一个含 $`x_0`$、闭包远离 $`0,1,\infty`$ 且端点无原子的开区间 $`U`$。来自 $`U`$ 的部分
```math
 \exp\left(\int_U (e^{i h\cdot v(x)}-1)\frac{d\nu(x)}{w(x)}\right)
```
是一个复合泊松分量的特征函数。具体地，次数为均值 $`\int_U d\nu/w`$ 的泊松变量，每次独立依概率正比于 $`d\nu/w`$ 选一个 $`v(x)`$ 相加。剩余部分也是独立极限，因为在原数组中将 $`U`$ 内外分开，去掉这部分后带符号均值仍然收敛，特征函数的同一展开成立。于是取剩余部分第一坐标支撑中的任一点 $`b`$，对所有整数 $`l\ge0`$ 都有
```math
 b+l\log x_0\in\log\mathbb N_{>0}.
```
这是因为恰有 $`l`$ 次跳且每次都落在 $`x_0`$ 的任意小邻域的概率为正，而总支撑是闭集。取 $`l=0,1`$ 得 $`e^b`$ 为整数、$`x_0`$ 为有理数。其最简分母的任意次幂整除 $`e^b`$，故 $`x_0`$ 只能是至少为 2 的整数。

现在 $`\nu`$ 只可能集中在 $`1,2,\ldots`$，而 $`\nu(\{1\})`$ 由 (12) 在第一坐标给出同方差的独立高斯分量及一个常数平移。若方差为正便与离散支撑矛盾。故 $`\nu(\{1\})=0`$。由 $`g(k)=0,\ w(k)=1`$ 对 $`k\ge2`$ 成立，得到
```math
 \begin{aligned}
 (L_I,d_I)&\ \Longrightarrow\
 \left(\log q+\sum_{k\ge2} Z_k\log k,\
       \log q+\sum_{k\ge2}(k-1)Z_k\right),\\
 Z_k&\ \text{相互独立},\qquad
 Z_k\sim{\rm Poisson}(\lambda_k),\quad
 \lambda_k=\nu(\{k\}),\quad \Lambda=\sum_{k\ge2}\lambda_k<\infty .
 \end{aligned}
 \tag{13}
```
这里没有跳跃的概率为 $`e^{-\Lambda}>0`$，所以 $`m=\log q`$，$`q`$ 是正整数。由 (5)、(7) 及非负截断后再取极限，
```math
 \liminf\frac{\gamma}{z}\sum_I\mu_I d_I
 \ge\frac12\left(\log q+\sum_{k\ge2}(k-1)\lambda_k\right),
 \qquad
 \log q+\sum_{k\ge2}(k-1)\lambda_k\le1+\log2 .
 \tag{14}
```
特别地，$`q\le5`$。这一段仅用到与第二支构造相比的粗上界，尚未使用最优向量在本支上的优势。

## 5　主群与带符号偏差

以下固定 (13) 的子列与 $`q`$，用第 1 节的单位。可取 $`\delta\downarrow0`$ 充分慢，令
```math
 M=\{i:|x_i-1|\le\delta\},\qquad
 C_k=\{i:|x_i/b_q-k|\le\delta\}\quad(k\ge2).
```
对每个固定 $`k`$，由 (9)、(12)、(13) 及 $`p_i\sim zx_i`$，
```math
 z\sum_{i\notin M}x_i\to\Lambda,\qquad
 zk|C_k|\to\lambda_k,\qquad
 z\sum_{i\in M}(x_i-1)^2\to0,\qquad
 z\sum_{i\in M}(x_i-1)\to\log q .
 \tag{15}
```
为说明选择次序，先固定小 $`\delta`$，在 $`|x-1|>\delta`$ 上将 $`\nu_r`$ 除以 $`w`$，所得极限为 $`\sum_{k\ge2}\lambda_k\delta_k`$。此处 $`\delta_k`$ 表示点质量。主群内的二次结论由 $`\nu(\{1\})=0`$ 和邻域无其他支撑得到。外面 $`g`$ 的加权和极限为零，里面
$`p_i=(1-e^{-a})+O(z|x_i-1|)`$ 且 $`g(x_i)=x_i-1`$，故最后一式由 (10) 得出。让 $`\delta`$ 分段缓慢下降就可同时满足以上各式。

由 (15) 有 $`n\sim t`$，$`zW\to q\Lambda`$。又
```math
 z\sum_M y_i^2=o(1),\qquad
 z\sum_M y_i=o(1),\qquad zA=o(1).
 \tag{16}
```
后二式用了 $`zn\log b_q\to\log q`$。特别地，$`Y_r`$ 的均值和方差均趋于零。记 $`c_l=\binom n{r-l}/B`$。对任意固定非负整数 $`l`$ 有
```math
 c_l=(c+o(1))z^l,\qquad c=e^{-\Lambda}/q .
 \tag{17}
```
事实上 $`z(t-n)\to\log q+\Lambda`$，由 $`c_0=\prod_{j<r}(1-(t-n)/(t-j))`$ 得 $`c_0\to c`$，相邻比值给出其余各式。

### 5.1　从乘积权改回均匀权

对主群内的 $`r`$ 元集，$`X_I=q e^{Y_r}`$，$`d_I\ge Y_r`$。取充分小的固定 $`d>0`$，使 $`q e^{[-d,d]}`$ 内只有 $`q`$ 一个整数且 $`q(1-e^{-d})\le1/2`$。在 $`-d\le Y_r<0`$ 时小数部分至少为 $`1/2`$，在 $`0\le Y_r\le d`$ 时至少为 $`qY_r`$。由 (7)、(8)、(17)，
```math
 \mathbb P(-d\le Y_r<0)+
 \mathbb E[|Y_r|\mathbf1_{\{|Y_r|\le d\}}]=O(z).
 \tag{18}
```

余下两尾可以用停步控制。在均匀随机排列中看前 $`j\le r`$ 个 $`y_i`$ 的和。首次跌到 $`-d/2`$ 或更低就停，若从未发生则不计。这时的和为 $`-d/2+o(1)`$，因为 $`\max_M|y_i|=o(1)`$。给定停步前的历史，补至 $`r`$ 项的余下和条件均值为
```math
 \frac{r-j}{n-j}\left(\sum_M y_i-Y_j\right)=o(1),
```
方差至多 $`O(z\sum_M y_i^2)=o(1)`$，对所有历史一致。故条件于停步，至少 $`1-o(1)`$ 的概率在 $`[-3d/4,-d/4]`$ 结束，且落在 $`(-\infty,-d)`$ 时对绝对值期望的条件贡献为 $`o(1)`$。向上跨过 $`d/2`$ 同理。两类停步的概率都由 (18) 控制为 $`O(z)`$，故
```math
 \mathbb P(Y_r<0)=O(z),\qquad \mathbb E|Y_r|=O(z).
 \tag{19}
```
对任意更小的固定 $`d`$，相同论证还给出 $`\mathbb E[Y_r^2\mathbf1_{\{|Y_r|>d\}}]=o(z)`$。在 $`|Y_r|\le d`$ 上用 $`d\,\mathbb E|Y_r|`$，再令 $`d\downarrow0`$，得 $`\mathbb E Y_r^2=o(z)`$。

### 5.2　把平均偏差变成可支付的量

调用[主群抽样引理一](linear_labels.md)第 1 节。该引理只依赖 (19) 与 $`\max_M|y_i|=o(1)`$。将其中条件负概率过大的 $`O(1)`$ 个点移出 $`M`$，仍用原记号。这一改动不影响 (15) 至 (19)，因为新的均匀抽样相当于条件化在不抽到这些点的事件上。得
```math
 \sum_M y_i\ge0,\qquad
 \sup_{j\le r}\big(\mathbb E|Y_j|+\mathbb E|e^{Y_j}-1|\big)
 \le C\,\mathbb E Y_r,\qquad
 \mathbb E Y_r=\frac rn\sum_M y_i=O(z).
 \tag{20}
```
还可用该引理的尾界 $`\sup_{j\le r}\mathbb E[e^{2|Y_j|}\mathbf1_{\{|Y_j|>d\}}]=o(z)`$，对每个固定 $`d>0`$ 成立。

无放回方差公式给出
```math
 \frac{r(n-r)}{n(n-1)}
 \sum_M(y_i-\mathbb E Y_r/r)^2=\operatorname{Var}(Y_r)=o(z).
```
所以 $`\sum_M y_i^2=o(1)`$，从而 $`\sup_{j\le r}\mathbb E Y_j^2=o(z)`$。由 $`u_i=q e^{y_i}`$，
```math
 0\le q\sum_M y_i\le A=q\sum_M y_i+o(1)=O(1),\qquad
 \mathbb E Y_{r-l}=z A/q+o(z)
 \tag{21}
```
对每个固定 $`l`$ 成立。无论 $`A`$ 多小，(20) 右侧均为 $`O(z A)`$，这是接近相位右端时也能比较的原因。

## 6　给外项读整数，不能让小小的负差越过下一行

取充分大的固定常数 $`C_0`$，令
```math
 v_i=q\ (i\in M),\qquad
 v_i=\lfloor u_i e^{C_0 z A}\rfloor\ (i\notin M).
 \tag{22}
```
先证
```math
 \sum_{i\notin M}(u_i-v_i)_+=O(1),\qquad
 \sum_{i\notin M}(v_i-u_i)_+=o(A),\qquad
 \sum_i v_i\le J .
 \tag{23}
```

由 (20)、(21)，均匀抽 $`r-1`$ 个主群点有至少 $`3/4`$ 的概率满足 $`|Y_{r-1}|\le C_0 z A`$。记此事件为 $`G`$。在 $`G`$ 上，对每个外项
```math
 (u_i-v_i)_+\le \{u_i e^{Y_{r-1}}\}+u_i |e^{Y_{r-1}}-1|.
```
这些乘积来自恰有一个外项的集合，其 $`d_I\ge-1+Y_{r-1}`$。将 (8) 限于 $`G`$，用 (17) 中的 $`c_1\asymp z`$，第一项对所有外项求和取截断期望为 $`O(1)`$。第二项总计至多 $`O(W z A)=O(1)`$。这证明第一式。

每项的负差至多 $`C z A u_i`$。由 (15)，要将总负差压到 $`o(A)`$，只需证明每个固定 $`C_k`$ 上的负差为 $`o(A)`$，再令截断的 $`k`$ 趋于无穷。若 $`A=0`$，结论已经成立。若在某子列 $`A>0`$ 且某个 $`C_k`$ 上的负差和至少为 $`\epsilon A`$，则因 $`|C_k|=O(1/z)`$，有至少 $`\epsilon'/z`$ 个点满足
```math
 v_i=qk,\qquad u_i\le qk e^{-\epsilon' z A}
```
（缩小固定正数 $`\epsilon'`$ 即可）。从这些点中任取固定的 $`l`$ 个，再均匀取 $`r-l`$ 个主群点。由 (20)、(21)，选 $`l`$ 充分大而固定，可使 $`|Y_{r-l}|\le l\epsilon' z A/2`$ 的概率至少为 $`1/2`$。事件内乘积严格小于 $`q k^l`$，又一致趋于它，小数部分至少 $`1/2`$。这些集合对 $`\sum_I R_I`$ 的贡献由 (8)、(17) 至少是常数倍的
```math
 z^l\binom{\lfloor\epsilon'/z\rfloor}{l},
```
与 $`\sum_I R_I=O(z)`$ 矛盾。于是总负差为 $`o(A)`$。因 $`T-\sum_i v_i\ge A-o(A)\ge0`$，整数总量不超过 $`J`$。这里没有用任何相位与整数之间的距离下界。

## 7　保留全部泊松跳时的相位下界

若只统计没有大坐标的集合，会白白损失一个 $`e^{-\Lambda}`$ 因子。本节把抽到大坐标的情形按数目分层，在每层都保留相位。目标是
```math
 \liminf\left[\mathcal R-\frac1q
 \left(p-1+\exp\left(-\sum_{k\ge2}\lambda_k(1-1/k)\right)\right)\right]\ge0.
 \tag{24}
```

先固定整数 $`K\ge2`$，取 $`C`$ 为 $`2\le k\le K`$ 的 $`C_k`$ 中满足 $`v_i=qk`$ 的所有点。记 $`k_i=k`$，$`\delta_i=u_i-qk_i`$。每个 $`C_k`$ 被排除的点至多 $`O(1)`$，因为对这样的点 $`(u_i-v_i)_+\ge1/2`$，可用 (23)。把外项中不属 $`C`$ 的点记作 $`E`$。置
```math
 H=A+\sum_C\delta_i,\qquad W_E=\sum_E u_i,\qquad
 \Lambda_K=\sum_{k=2}^K\lambda_k,\quad
 \Lambda'_K=\sum_{k=2}^K\lambda_k/k .
```
由 (15)、(21)、(23)，
```math
\begin{gathered}
 0\le(1-o(1))A\le H=O(1),\quad
 A+\sum_C|\delta_i|\le 2H,\quad
 \max_C|\delta_i|=o(1),\\
 z W_E\to q(\Lambda-\Lambda_K),\qquad
 W_E+H=T-qn-\sum_C q k_i .
 \tag{25}
\end{gathered}
```
若 $`H=0`$，则 $`A=0`$ 且全部 $`\delta_i=0`$。对每个 $`D_0\subset C`$，写
```math
 l=|D_0|,\qquad K_{D_0}=\prod_{i\in D_0}k_i,\qquad
 R_{D_0}^*=\sum_{i\in D_0}\log\left(1+\frac{\delta_i}{q k_i}\right),
 \qquad w_{D_0}=z^l K_{D_0}.
```
空集取积为 1、和为 0。对固定 $`l`$，
```math
 \sum_{|D_0|=l}w_{D_0}\to\frac{\Lambda_K^l}{l!},\qquad
 \sum_{|D_0|=l}\frac{w_{D_0}}{K_{D_0}}\to\frac{(\Lambda'_K)^l}{l!}.
 \tag{26}
```
确实 $`\sum_C zk_i\to\Lambda_K,\ \sum_C z\to\Lambda'_K`$，最大单项趋零，展开固定次幂时所有重复下标的部分趋零。删去任意一个点后也一致有此式。

下文固定一个正整数 $`L`$，记 $`S_j(x)=\sum_{l=0}^j x^l/l!`$。所有 $`o(1)`$ 均先在 $`K,L`$ 固定时取极限。出现 $`O_L`$ 时常数不依赖 $`K`$。

### 7.1　无 $`E`$ 项的损失支付 $`H`$

对 $`D_0`$ 和 $`r-l`$ 个主群点组成的边，乘积为 $`X=q K_{D_0}\exp(Y_{r-l}+R_{D_0}^*)`$。利用
```math
 \{X\}\ge X-qK_{D_0}
             -X\mathbf1_{\{X\ge qK_{D_0}+1\}},
```
最后一项的期望为 $`o(z)`$。这是由于 $`K,L`$ 固定，$`R_{D_0}^*=o(1)`$ 一致成立，故要额外进位，$`Y_{r-l}`$ 至少是某个固定正常数，再用 (20) 后的指数尾界。又 $`d_I\ge Y_{r-l}`$，在 (8) 中舍去指数因子造成每组期望至多 $`\gamma\mathbb E |Y_{r-l}|=O(z^2)`$ 的损失。由 (21) 及 $`e^v\ge1+v`$，可计入的平均小数部分下界为
```math
 K_{D_0}\left(zA+\sum_{i\in D_0}\frac{\delta_i}{k_i}
                 -O\left(\sum_{i\in D_0}\delta_i^2\right)\right)+o(z).
```
将它乘 $`c_l/z`$ 并对 $`0\le l\le L`$ 的 $`D_0`$ 求和。对线性项逐个指定 $`i`$，余下 $`l-1`$ 个点用 (26)，二次误差同样求和为 $`O_{K,L}(\sum_C\delta_i^2)=o(1)`$。总计这部分对 $`\mathcal R`$ 的贡献至少为
```math
 c\{ A S_L(\Lambda_K)+(H-A)S_{L-1}(\Lambda_K)\}+o(1)
 \ge c H S_{L-1}(\Lambda_K)+o(1).
 \tag{27}
```

### 7.2　恰一个 $`E`$ 项的损失读出相位

对 $`l\le L-1`$，取 $`D_0`$、$`r-l-1`$ 个主群点和一个 $`i\in E`$。记
```math
 \Delta=Y_{r-l-1}+R_{D_0}^*,\qquad
 V=|\Delta|.
```
这些乘积为 $`u_iK_{D_0}e^\Delta`$。若 $`W_E(e^\Delta-1)\le H`$，把所有 $`i\in E`$ 的整数得分相加，至多为 $`\lfloor K_{D_0}(W_E+H)\rfloor`$。由 (25)，这个数的小数损失由 $`\{K_{D_0}T\}`$ 控制。无论上述条件是否成立，都有
```math
 \frac1{K_{D_0}}\sum_{i\in E}\{u_i K_{D_0}e^\Delta\}
 \ge \frac{\{K_{D_0}T\}}{K_{D_0}}-H-W_E V
       -\mathbf1_{\{W_E(e^\Delta-1)>H\}} .
 \tag{28}
```
确实条件成立时用 $`e^\Delta-1\ge -V`$，不成立时右侧非正。

由 (20)、(21)、(25)、(26)，
```math
 \sum_{|D_0|\le L-1} w_{D_0}\,\mathbb E V
 \le O_L\left(zA+z\sum_C|\delta_i|\right)=O_L(zH).
 \tag{29}
```
这里 $`|R_{D_0}^*|\le C\sum_{i\in D_0}|\delta_i|/k_i`$，故指定一个点时恰好消去权重中该点的 $`k_i`$。若 $`H>0`$，坏事件的示性函数至多为 $`V+e W_E V/H`$，分别考虑 $`V>1`$ 和 $`V\le1`$ 即可。若 $`H=0`$，(29) 给出 $`V=0`$ 几乎处处。于是 (28) 最后两项按 $`w_{D_0}`$ 加权的总误差为 $`O_L(z+z W_E)`$。

再看 (8) 中的指数因子。此时 $`(d_I)_-\le1+(Y_{r-l-1})_-`$。用 $`\{X\}\le X`$ 并对 $`i\in E`$ 求和，除以 $`K_{D_0}`$ 后平均额外误差至多
```math
 \gamma W_E\,\mathbb E\!\left[e^\Delta(1+(Y_{r-l-1})_-)\right]
 =O(z W_E).
```
此处 $`R_{D_0}^*=o(1)`$，且 $`e^y y_-\le1`$ 与 (20) 保证常数有界。将 (28) 乘 $`K_{D_0}c_{l+1}/z`$ 求和，由 (17)、(26) 及
$`\{kT\}/k\ge p-1+1/k`$，本段对 $`\mathcal R`$ 的贡献至少为
```math
 c\left[(p-1-H)S_{L-1}(\Lambda_K)+S_{L-1}(\Lambda'_K)\right]
 -O_L(z+zW_E)+o(1).
 \tag{30}
```
应用 (17) 替代相对误差时可直接在右端逐项代入，因为已保留项的加权绝对值总和为 $`O_L(1)`$。

### 7.3　相消

把 (27)、(30) 相加，$`H`$ 恰好消去。先令原序列趋于极限，再令 $`K\to\infty`$，这时 $`zW_E`$ 的上极限趋于零。最后让 $`L\to\infty`$，由 $`c=e^{-\Lambda}/q`$ 得 (24)。若 $`p`$ 本身不收敛，可以先取 $`p`$ 收敛的任一子列，也可以直接用 $`0\le p<1`$ 控制有限指数和的尾部。

令 $`b=\sum_{k\ge2}\lambda_k(1-1/k)`$。用 (14)、(24) 与本支构造 (5) 比较，得
```math
 \frac12\sum_{k\ge2}(k-1)\lambda_k
 \le\frac{1-e^{-b}}q .
```
若 $`b>0`$，右侧严格小于 $`b`$，而左侧不小于 $`b`$，矛盾。因此所有 $`\lambda_k=0`$。由 (13)、(14)、(24)、(5)，
```math
 D=H_q(t)+o(1),\qquad
 \mathcal R=p/q+o(1),\qquad zW\to0.
 \tag{31}
```
至此 (1)、(2) 都成立。特别地，(14) 中的随机变量在极限中不再有逃向无穷的期望，因为第一项实际已经取到其下界。由 (2)，$`X_I\to q`$ 依概率成立。在 $`q-1/2<X_I<q`$ 的集合上有 $`\mu_I\le2qR_I`$，故这部分的 $`\mu`$ 质量和 $`P`$ 概率均为 $`O(z)`$。于是两种抽样下取整后的乘积均以概率 $`1-o(1)`$ 等于 $`q`$。

## 8　一个测试组同时读对所有标签

只需处理已经没有泊松跳的情形。记
```math
 Z=\sum_{i\notin M}\lfloor u_i e^{Y_{r-1}}\rfloor,\qquad j_0=J-qn.
```
有 $`A+W=j_0+p`$。若 $`W(e^{Y_{r-1}}-1)\le A`$ 则 $`Z\le j_0`$，否则 $`Z-j_0\le1+W|e^{Y_{r-1}}-1|`$。由 (20)、(21) 与 $`zW=o(1)`$，坏事件概率为 $`O(zW)=o(1)`$，且
$`\mathbb E(Z-j_0)_+=o(1)`$。当 $`A=0`$ 时没有坏事件。

由 (27) 的空集项还可多保留一项。对所有实数 $`Y`$ 都有
```math
 \{qe^Y\}\ge qY+\mathbf1_{\{Y<0\}}-qe^Y\mathbf1_{\{qe^Y\ge q+1\}},
```
因为 $`Y<0`$ 时至多取到整数 $`q-1`$。用 (20) 后的尾界和 (21)，如 (27) 的证明，主群内部对 $`\mathcal R`$ 的贡献至少为
```math
 A/q+(1/q+o(1))\,\mathbb P(Y_r<0)/z+o(1).
```
恰含一个外项时用 (8)、(17)，如 (30) 前的估计，指数因子的总误差为 $`O(zW)=o(1)`$。这部分的平均小数和为
```math
 \mathbb E[W e^{Y_{r-1}}-Z]
 =p-A+\mathbb E(j_0-Z)+o(1).
```
它有界，因为对应的 $`\mathcal R`$ 有界且 $`c_1/z\to1/q`$。故 (31) 强制 $`\mathbb E|Z-j_0|=o(1)`$ 及 $`\mathbb P(Y_r<0)=o(z)`$。同时，至少含两个外项的边对 $`\mathcal R`$ 的合计贡献为 $`o(1)`$。由 (23) 有 $`\sum_{i\notin M}v_i\le j_0`$，而在概率至少 $`3/4`$ 的事件 $`G`$ 上，这个和至少为 $`Z`$。因此整数和最终必定等于 $`j_0`$。由 (22) 的共同倍率，所有 $`\lfloor u_i e^{Y_{r-1}}\rfloor-v_i`$ 同号或为零，故绝对值之和恰为 $`|Z-j_0|`$，得到 (4)。再用 (23) 即得 (3) 最后一式。

证明中对任一序列都能抽出这样的子列，且 (1) 的右侧及 $`q`$ 的可选范围与取子列无关。故由反证法得到一致的主项公式。其余存在性结论同理，可逐次将各个 $`o(1)`$ 的要求收紧，或在应用中直接沿子列选取 $`q`$ 与 $`M`$。
