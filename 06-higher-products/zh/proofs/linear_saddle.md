# 典型乘积能偏离多少？随阶数增长的精确稳定性

这里处理允许任意有限多项时的
```math
 F_r(t)=\max_{\sum x_i=t,\ x_i\ge0}\sum_{|I|=r}
      \left\lfloor\prod_{i\in I}x_i\right\rfloor .
```
当 $`r\to\infty`$、$`r/t\to0`$ 时，从所有得正分的 $`r`$ 元组中等概率抽取一个。对最优向量，沿子列看，几乎所有这样的组都得同一个整数分。若比例 $`b`$ 的组得其他分，最少要牺牲多少总分？

以 $`\binom t{r-1}`$ 为单位，第 12 节给出的最小极限损失在 $`b`$ 很小时为 $`b^2/2+O(b^3)`$，对全部 $`0\le b<1`$ 也有精确公式。达到这个界只需若干个 1、若干个 2 和一个余项。余项大小在 $`b\approx0.61890528`$ 处从 $`(1+\log2)/2`$ 切换为 $`7/8`$。这里的 $`b`$ 严格按极限分布中最小支撑点以外的概率定义。

第 1、2 节给[整数标签稿](linear_labels.md)所需的二阶比较与尺度换算，允许例外标签无界。第 3 至 8 节从独立伯努利变量出发证明典型乘积集中与整数标签归约。第 9 至 12 节求出上述稳定性界。第 13 节进一步分类所有能同时出现的得分极限分布和归一化损失。全文不要求 $`r^2/t`$ 很小。

## 1　整数标签的连续得分

写 $`h=r-1\ge2`$，$`q`$ 为正整数。令 $`v_i`$ 为非负整数，总和为 $`J`$，记
```math
 y_i=v_i/q,\quad N=J/q,\quad
 W=\sum_{v_i\ne q}v_i,\quad
 \lambda=h/N,\quad
 \lambda_*=\frac h{N-h+1},\quad
 B=\binom Nh .
```
二项式系数按实上标的下降阶乘定义。设 $`\lambda\to0`$、$`\lambda W/q\to0`$。记 $`e_j`$ 为初等对称多项式，未取整得分 $`S_{\rm cont}=e_r(v)/q^{r-1}=q e_r(y)`$。

**系数比较。** 当 $`0<\lambda_*\le1/4`$、$`\lambda_* W/q\le1/4`$ 时，
```math
 \boxed{
 \left|\frac{S_{\rm cont}-q\binom Nr}{q B}
      +\frac{\lambda_*}2\sum_i y_i(y_i-1)\right|
 \le 2\lambda_*^2\sum_i y_i|y_i-1|(1+y_i).
 } \tag{1}
```
这里 $`\lambda_*=\binom N{r-2}/B`$ 是精确系数。特别地，若 $`q`$ 在固定有限范围内，对固定 $`L>q`$，
```math
 \begin{aligned}
 \frac{S_{\rm cont}-q\binom Nr}{B}
 &=-\frac{\lambda_*}{2q}\sum_i v_i(v_i-q)\\
 &\quad+O_L\left(\lambda^2\sum_{v_i\le L,\ v_i\ne q}v_i\right)
     +o\left(\lambda\sum_{v_i>L} v_i^2\right).
 \end{aligned} \tag{2}
```
空和视为零。最后一个误差来自 $`\lambda\max_{v_i>L}v_i\le\lambda W=o(1)`$。若将主项中的 $`\lambda_*`$ 换成 $`\lambda`$，这两个误差界仍成立。

**证明。** 令 $`A=\sum_i y_i|y_i-1|`$、$`D=\sum_i y_i|y_i-1|(1+y_i)`$、$`M=\max(1,\max_i y_i)`$。对形式幂级数 $`P(w)=\sum c_j w^j`$，记 $`\|P\|_\rho=\sum |c_j|\rho^j`$。有
```math
 \prod_i(1+y_i w)=(1+w)^N\exp G(w),\qquad
 G(w)=\sum_{j\ge2}\frac{(-1)^{j-1}}j\sum_i(y_i^j-y_i)w^j .
```
一次项自动消失，二次系数为 $`g_2=-\sum_i y_i(y_i-1)/2`$。取 $`\rho=\lambda_*`$，则 $`\rho M\le1/4`$。对 $`j\ge3`$ 由等比和得
```math
 |[w^j]G|\le D M^{j-3},\qquad |[w^j]G|\le A M^{j-2}.
```
所以
```math
 \|G-g_2 w^2\|_\rho\le\tfrac43 D\rho^3,\quad
 \|G\|_\rho\le\tfrac43 A\rho^2\le1/12 ,
```
其中用到了 $`A\le M W/q`$。由柯西不等式 $`A^2\le (W/q)D`$，故
```math
 \|\exp G-1-g_2w^2\|_\rho
 \le\tfrac43 D\rho^3+\|G\|_\rho^2
 \le2D\rho^3 .
```
最后对 $`2\le j\le r`$，
```math
 0\le\binom N{r-j}/B\le\rho^{j-1}.
```
提取 $`w^r`$ 的系数，余项最多为 $`2D\rho^2 B`$，得到 (1)。此证明对非负实数 $`v_i`$ 也适用。

### 1.1　删掉一定质量时的精确比值

设 $`n=N-W/q`$，$`0\le i\le h`$，则
```math
 \frac{\binom n{h-i}}B
 =\frac{(h)_i}{\prod_{j=1}^i(N-h+j)}
 \prod_{j=0}^{h-i-1}\left(1-\frac{W/q}{N-j}\right), \tag{3}
```
其中 $`(h)_i=h(h-1)\cdots(h-i+1)`$。若 $`\lambda W/q=o(1)`$，后一乘积为
```math
 1-\frac Wq\sum_{j=0}^{h-i-1}\frac1{N-j}+O((\lambda W/q)^2)
 =1-\frac{(h-i)W}{N q}
   +O\left(\lambda^2\left(W/q+(W/q)^2\right)\right).
```
这是因为各因子扣掉的非负数之和至多 $`\lambda_* W/q`$，展开后的高次项由其平方控制。对固定 $`i`$，前一因子为
```math
 \lambda_*^i\frac{(h)_i}{h^i}\big(1+O_i(1/N)\big).
```
因此可按需保留 $`(h)_i/h^i`$ 或精确式 (3)，尤其在需要抵消一阶项时，$`i=1`$ 的前一因子恰为 $`\lambda_*`$。

## 2　格点构造与连续上界的换算

设 $`q`$ 在固定的有限范围内，$`s_q=q^{1/r}`$、$`a_q=s_q/q`$、$`T=t/a_q=J+p`$，其中 $`J=\lfloor T\rfloor`$，$`0\le p<1`$。记 $`N=J/q`$、$`\chi=r/t`$。当 $`\chi\to0`$ 时，
```math
 \begin{aligned}
 \frac{\binom tr-q\binom Nr}{\binom th}
   &=\frac{r-1}{2}(s_q-1)+a_q p+O(\chi),\\
 \frac{\binom Nh}{\binom th}&=a_q(1+O(\chi)).
 \end{aligned} \tag{4}
```
事实上
```math
 \frac{q\binom Nr}{\binom tr}
   =\prod_{j=0}^{r-1}\left(1-\frac{a_qp+(s_q-1)j}{t-j}\right).
```
各分子均为 $`O(1)`$，故乘积为
$`1-\chi(a_qp+(r-1)(s_q-1)/2)+O(\chi^2)`$。乘以 $`\binom tr/\binom th`$ 得第一式，第二式只需将同一乘积截在 $`j=h-1`$。用若干个 $`q`$ 和一个小于 $`q`$ 的整数凑成 $`J`$，以 $`a_q`$ 为单位时所有乘积均为整数。由 (1) 可知其得分为 $`q\binom Nr+O(\chi\binom th)`$，故 (4) 也给出了这支可行构造的首阶误差。

## 3　独立伯努利变量给出的粗归约

以下固定任意一列 $`r\to\infty,\ \chi=r/t\to0`$ 和相应最优向量，删去零坐标。将给出一条与[主群集中稿](linear_bulk.md)不同的证明。最后的抽样修整使用[整数标签稿第 1 节](linear_labels.md)，该节独立于本文。

**目标。** 抽取子列后，存在固定 $`q\in\{1,\ldots,5\}`$ 和主群 $`M`$，使得
```math
 \max_{i\in M}|\log(x_i/s_q)|\to0,\qquad
 \sum_{i\notin M}x_i=o(1/\chi).
```
对 $`1\le j\le r`$，令 $`Y_j`$ 为从 $`M`$ 均匀抽取 $`j`$ 个不同下标时 $`\log(x_i/s_q)`$ 的和。可使 $`\mu=\mathbb E Y_r\ge0`$、$`\mu=O(\chi)`$、$`\mathbb E|Y_j|\ll\mu`$、$`\mathbb P(Y_r<0)=O(\chi)`$。在 $`u_i=x_i/a_q`$ 单位下，能取整数标签 $`v_i`$，满足
```math
 \begin{gathered}
 v_i=q\ (i\in M),\qquad \sum_i v_i=J=\lfloor t/a_q\rfloor,\\
 A=\sum_{i\in M}(u_i-q)\asymp\mu/\chi,\qquad
 \sum_{i\notin M}(v_i-u_i)_+=o(A),\qquad
 \sum_{i\notin M}(u_i-v_i)_+\le p-A/2 .
 \end{gathered} \tag{5}
```
$`A=0`$ 时相应的负偏差界理解为零。由此得到的 $`r`$ 元组集中既适用于主群内均匀抽样，也适用于下文的条件独立伯努利抽样。对任意多个无关的极小坐标一视同仁地均匀抽下标，并不在结论中。

### 3.1　选择指数

令
```math
 \tau=-\log(1-\chi),\quad b=\tau/\chi,\quad z=\chi/(1-\chi),\quad
 L_i=\log(1+z x_i^b),\qquad p_i=1-e^{-L_i}.
```
令 $`B_i`$ 为独立伯努利变量，成功概率是 $`p_i`$，$`K=\sum B_i`$，$`Y=\sum B_i\log x_i`$。给定 $`K=r`$，抽中的下标集 $`I`$ 的概率正比于 $`\prod_{i\in I} x_i^b`$。记
```math
 G_i=\tau x_i-L_i,\qquad G=\sum_i G_i,\qquad
 d(x)=x-1-\log x .
```
选择 $`b`$ 的理由是下面的逐点不等式，
```math
 G_i\ge\frac\chi2 L_i d(L_i/\tau)\ge0 . \tag{6}
```
为证此式，以 $`L`$ 为变量，令 $`x=((e^L-1)/z)^{1/b}`$、$`A(L)=\log(\tau x/L)`$、$`f(L)=L/(1-e^{-L})`$。有 $`A(\tau)=0`$、$`f(\tau)=b`$ 以及
```math
 A'(L)=\frac{f(L)-f(\tau)}{bL},\qquad f'(L)\ge1/2 .
```
最后一个不等式等价于 $`e^L-e^{-L}\ge2L`$。从 $`\tau`$ 向任一方向积分可得 $`A(L)\ge\chi d(L/\tau)/2`$，再用 $`e^{A(L)}-1\ge A(L)`$ 即得 (6)。

### 3.2　控制取系数时的代价

记 $`P_0=e^{-r}r^r/r!`$，$`P_*=\binom tr\chi^r(1-\chi)^{t-r}`$。实数 $`t`$ 情形下仍有
```math
 0\le\log(P_*/P_0)
 =\sum_{j=0}^{r-1}\log(1-j/t)-\int_0^r\log(1-x/t)\,dx
 \le\tau .
```
这是单调函数的左右黎曼和界。按伯努利抽样的定义，
```math
 \frac{e_r(x_i^b)}{\binom tr}=e^{-G}\frac{\mathbb P(K=r)}{P_*}.
 \tag{7}
```
由于 $`\lfloor y\rfloor\le y^b`$ 且全用 1 再补余数给出
$`F_r(t)\ge\binom{\lfloor t\rfloor}r\ge(1-O(\chi))\binom tr`$，
先由 $`P_0\asymp r^{-1/2}`$ 得 $`G=O(\log r)`$。

当 $`L_i\le4\tau`$ 时 $`L_i^2\le4\tau L_i`$，否则由 (6) 得 $`L_i^2\ll G_i`$。因此
```math
 \sum_i L_i^2\ll r\chi+G,\qquad
 \sum_i p_i(1-p_i)=r+O(r\chi+G)\sim r .
```
第二式用了 $`\sum_i L_i=\tau t-G`$ 和 $`p_i=L_i+O(L_i^2)`$。令 $`m=\sum p_i`$。有比仅使用局部中心极限定理更适合本题的误差，
```math
 \left|\mathbb P(K=r)-e^{-m}m^r/r!\right|
 \ll r^{-3/2}\sum_i p_i^2 . \tag{8}
```
具体地，令 $`u=e^{\mathrm i\theta}-1`$，在 $`[-\pi,\pi]`$ 上将 $`\prod(1+p_i u)`$ 逐因子替换成 $`\prod\exp(p_i u)`$。每次的差为 $`O(p_i^2\theta^2)`$ 乘其余因子的积。每个其余因子的模都至多为 $`\exp(-c p_j(1-p_j)\theta^2)`$，所以总差至多为常数乘 $`\theta^2 e^{-c' r\theta^2}\sum_i p_i^2`$。作傅里叶反演即得 (8)。这里没有单独的 $`O(1/r)`$ 相对误差，因而也适用于 $`\chi\ll1/r`$。

用 $`e^{-m}m^r/r!\le P_0`$，由 (7)、(8) 得
```math
 1-O(\chi)\le e^{-G}(1+O(\chi+G/r)).
```
取对数并吸收 $`O(G/r)`$，得到 $`G=O(\chi)`$。特别地，
```math
 \begin{gathered}
 \mathbb P(K=r)\asymp r^{-1/2},\quad
 \max_i L_i\ll\sqrt\chi,\quad
 \max_i x_i\ll\chi^{-1/2},\quad
 \sum_i p_i d(x_i)\ll1,\\
 \mathbb E\left[1-e^{-bY}\lfloor e^Y\rfloor\mid K=r\right]\ll\chi .
 \end{gathered} \tag{9}
```
其中 $`x_i=L_i/\tau+G_i/\tau`$，且 $`d(x_i)\le d(L_i/\tau)+G_i/\tau`$，所以第四项由 (6) 得到。最后一项是 $`1-F_r(t)/e_r(x_i^b)`$，由 (7)、(8) 与可行下界得到。

## 4　条件和的极限只能在整数的对数上

由 (9) 最后一项，条件概率 $`\mathbb P(Y<0\mid K=r)=O(\chi)`$。当 $`Y\ge R>0`$ 时，损失至少是 $`1-e^{-(b-1)R}`$，而 $`b-1\sim\chi/2`$。故对每个固定 $`R`$，条件上尾概率的上极限为 $`O(1/R)`$。条件分布紧，任一弱极限都支撑在 $`\log\mathbb N_{>0}`$ 上，因为在远离这些点的有界闭集上损失有固定正下界。

### 4.1　去掉条件不改变弱极限

记 $`y_i=\log x_i`$。由 (9)，
```math
 \sum_{|y_i|\le1}p_i y_i^2+
 \sum_{|y_i|>1}p_i(1+x_i+|y_i|)\ll1.
```
我们还有
```math
 \sum_i p_i y_i=O(1). \tag{10}
```
为见此，取 $`a_i=y_i\mathbf1_{|y_i|\le1}`$。对 $`u=\pm1`$，给伯努利分布乘权 $`\exp(u\sum B_i a_i)`$ 并归一化，仍为独立伯努利变量，新的单项方差与原方差相差有界倍数。由傅里叶反演，新的 $`K=r`$ 概率至多为 $`O(r^{-1/2})`$。原来无条件的中心化指数矩至多为 $`\exp(C\sum p_i a_i^2)`$，所以给定 $`K=r`$ 时，
```math
 \mathbb E\left[\exp\left(u\sum_i(B_i-p_i)a_i\right)\mid K=r\right]\ll1.
```
同样删去任意单个因子，余下的和取任一整数值的概率均为 $`O(r^{-1/2})`$。因此 $`\mathbb P(B_i=1\mid K=r)\ll p_i`$，条件分布下被截去的绝对和期望有界。结合 $`Y`$ 的条件紧性就得到 (10)。无条件的 $`Y`$ 也紧。

固定实数 $`w`$，对 $`K`$ 做傅里叶反演。相应的联合特征函数在 $`|\theta|\le\pi`$ 时满足
```math
 \left|\prod_i\big(1+p_i(e^{\mathrm i(\theta+w y_i)}-1)\big)\right|
 \le C_w e^{-c r\theta^2}.
```
这由 $`|e^{\mathrm i(\theta+w y_i)}-1|^2\ge\tfrac12|e^{\mathrm i\theta}-1|^2-|e^{\mathrm i w y_i}-1|^2`$ 及
$`\sum p_i |e^{\mathrm i w y_i}-1|^2=O_w(1)`$ 得到。在 $`|\theta|\le C/\sqrt r`$ 内，将此联合特征函数除以 $`K`$ 的特征函数，取各因子的近零对数后求和，结果为
```math
 \begin{aligned}
 \sum_i\frac{p_i e^{\mathrm i\theta}(e^{\mathrm i w y_i}-1)}
                {1+p_i(e^{\mathrm i\theta}-1)}+o(1)
 =\sum_i p_i(e^{\mathrm i w y_i}-1)+o(1).
 \end{aligned}
```
第一次误差由 $`\max p_i=o(1)`$ 和上述平方和界控制。第二次用到 (10) 给出的 $`\sum p_i(e^{\mathrm i w y_i}-1)=O_w(1)`$，以及
$`\sum p_i^2|e^{\mathrm i w y_i}-1|\ll_w (\max p_i)\sqrt r`$。
先固定 $`C`$ 再令 $`C\to\infty`$，结合 (9) 中 $`K=r`$ 的概率下界，说明有条件和无条件的特征函数均为
```math
 \exp\left(\sum_i p_i(e^{\mathrm i w y_i}-1)\right)+o(1). \tag{11}
```

### 4.2　跳跃大小的整数性

抽取子列，使 $`Y`$ 弱收敛，并使 $`\sum p_i\delta_{y_i}`$ 在远离零点的集合上有极限测度 $`\nu`$。具体可在 $`|y|\ge1/j`$ 上逐次利用有界质量与一致尾界，再对远离零点的连续紧支撑函数取极限。对任意避开 $`\nu`$ 的原子的正数 $`\delta`$ 和 $`-\delta`$，只保留 $`|y_i|>\delta`$ 的无条件和。由独立性、$`\max p_i=o(1)`$ 与 (11) 同样的乘积展开，这一部分收敛到跳跃测度为 $`\nu|_{|y|>\delta}`$ 的复合泊松分布。剩余部分紧，沿子列也有弱极限，两部分相互独立。

若 $`y`$ 是该跳跃测度的支撑点，取剩余极限分布的任意支撑点 $`a`$。泊松变量恰跳 $`m`$ 次的概率为正，故 $`a+my\in\log\mathbb N_{>0}`$ 对每个整数 $`m\ge0`$ 成立。于是 $`e^y`$ 是有理数，且其任意次幂的分母均能整除同一个正整数 $`e^a`$。因此 $`e^y`$ 必是正整数。让 $`\delta`$ 下降，得到
```math
 \nu=\sum_{k\ge2}\lambda_k\delta_{\log k},
 \qquad \sum_{k\ge2}k\lambda_k<\infty .
```
后一式用 (9) 及 $`d(k)\gg k`$ 对 $`k\ge2`$ 成立。

取固定 $`0<\delta<\log2`$。此时小跳部分的加权三阶绝对矩趋零，因任意 $`\delta'\le |y_i|\le\delta`$ 上的权重趋零，而 $`|y_i|<\delta'`$ 的三阶矩至多为二阶矩乘 $`\delta'`$。于是 (11) 中小跳部分展开至二次，极限为某个正态分布或单点。前者与总极限为离散分布矛盾，故小跳二阶矩趋零，小跳均值趋于某个 $`\log q`$，其中 $`q`$ 为正整数。综上得到
```math
 Y\ \Longrightarrow\ \log q+\sum_{k\ge2} Z_k\log k,\qquad
 Z_k\ \text{独立且服从参数为 }\lambda_k\text{ 的泊松分布}.
 \tag{12}
```
这也适用于 $`K=r`$ 的条件分布。

## 5　回到未倾斜的连续得分

这一步把极小坐标的质量也按原样计入。置
```math
 M_2=\sum_i x_i(x_i-1),\qquad M_3=\sum_i x_i(x_i-1)^2.
```
由 (9)、(10)，$`\sum p_i(x_i-1)=O(1)`$。在 $`1/2\le x_i\le2`$ 上，
$`p_i=\chi+O(\chi|x_i-1|)`$ 且 $`\sum\chi(x_i-1)^2=O(1)`$。在其余部分，
$`\chi x_i\le L_i+G_i\le 2p_i+G_i`$，结合 $`\max x_i\ll\chi^{-1/2}`$，得
$`\sum_{\rm 其余}\chi x_i(1+x_i)=O(1)`$。于是
```math
 |M_2|\ll1/\chi,\qquad M_3\ll\chi^{-3/2}.
```

在第 1 节的生成函数中直接用 $`x_i`$、$`N=t`$，取 $`\rho=h/(t-h+1)\sim\chi`$。这里总的绝对偏差可能较大，故保留二次系数的符号。对 $`j\ge3`$ 有恒等式
```math
 x^j-x=(j-1)x(x-1)+
 x(x-1)^2\sum_{\ell=0}^{j-3}(j-2-\ell)x^\ell .
```
由 $`\rho\max x_i=o(1)`$，得
```math
 \|G(w)+M_2w^2/2\|_\rho\ll \rho^3(|M_2|+M_3)=O(\chi^{3/2}),
 \qquad \|G(w)\|_\rho=O(\chi).
```
这里 $`G(w)`$ 是第 1 节的形式幂级数，区别于第 3 节的非负实数 $`G`$。提取系数后，记 $`\mathcal R=\binom th^{-1}\sum_{|I|=r}\{\prod_{i\in I}x_i\}`$，便有
```math
 \frac{\binom tr-F_r(t)}{\binom th}
 =\frac{\chi}2 M_2+\mathcal R+o(1). \tag{13}
```
这里 $`\rho/\chi=1+O(\chi+1/r)`$，所以代换带来的误差也趋零。由 (4)，$`\mathcal R=O(1)`$。

### 5.1　计数和主群

取 $`\delta\in(0,\log2)`$ 如第 4 节。由小跳二阶矩趋零，可令 $`\delta`$ 沿子列充分缓慢地趋零，使 $`M=\{i:|\log x_i|\le\delta\}`$ 仍满足
```math
 \sum_M p_i\log x_i\to\log q,\quad
 \sum_M p_i(\log x_i)^2\to0,\quad
 \sum_{i\notin M}p_i\to\Lambda=\sum_{k\ge2}\lambda_k .
```
在 $`M`$ 上，$`p_i=\chi+O(\chi|\log x_i|)`$，故 $`\chi\sum_M(x_i-1)\to\log q`$，$`\chi\sum_M(x_i-1)^2\to0`$。在 $`M`$ 外，因 $`\max L_i=o(1)`$、$`G=O(\chi)`$，有 $`\chi\sum_{i\notin M}x_i\to\Lambda`$。从而 $`n=|M|`$ 满足
```math
 \chi(t-n)\to\log q+\Lambda,\qquad n/t\to1.
```
对每个 $`\lambda_k>0`$，取 $`\log k`$ 的互不相交且缓慢缩小的邻域，令 $`M_k`$ 为其中的下标集。可同时使
```math
 \max_{i\in M_k}|\log(x_i/k)|\to0,\qquad
 \chi |M_k|\to \lambda_k/k. \tag{14}
```
这是因为 $`p_i/\chi\to k`$ 在该邻域内一致成立。对 $`\lambda_k=0`$ 取 $`M_k=\varnothing`$。固定一个截断整数 $`D\ge2`$，令 $`\Lambda_D=\sum_{2\le k\le D}\lambda_k`$、$`\tau_D=\Lambda-\Lambda_D`$。其余坐标满足
```math
 \chi\sum_{i\notin M\cup\bigcup_{k\le D}M_k}x_i\to\tau_D .
```
用 $`x(x-1)\ge-x`$ 处理其余坐标，令 $`D\to\infty`$，得到
```math
 \liminf \chi M_2\ \ge\ \log q+\sum_{k\ge2}\lambda_k(k-1). \tag{15}
```
由 (4) 取第二支，结合 (13)，可知 $`\tfrac12\log q\le(1+\log2)/2`$，所以 $`q\le5`$。

### 5.2　主群抽样

在 $`M`$ 上记 $`e_i=\log(x_i/s_q)`$，按第 3 节的方式定义 $`Y_j`$。均值及无放回抽样的方差公式给出 $`Y_r\to0`$ 于均方。又
```math
 \binom nr/\binom tr\to e^{-\Lambda}/q ,
```
因为 $`(t-n)\chi\to\Lambda+\log q`$，在乘积 $`\prod_{j<r}(1-(t-n)/(t-j))`$ 中取对数即可。由 $`\mathcal R=O(1)`$，
$`\mathbb E\{q e^{Y_r}\}=O(\chi)`$。要将此改成 $`\mathbb E|Y_r|=O(\chi)`$，还需排除在其他整数附近的远尾。

令 $`\epsilon=\max_{i\in M}|e_i|\to0`$，$`Z=Y_r-\mathbb E Y_r`$。由[均匀无放回抽样的四阶矩](left_gap.md)式 (8)，
```math
 \mathbb E Z^4\ll (\mathbb E Z^2)^2+\epsilon^2\mathbb E Z^2 .
```
由 $`(\mathbb E Z^2)^3\le(\mathbb E|Z|)^2\mathbb E Z^4`$，得到
$`\mathbb E Y_r^2\ll(\mathbb E|Y_r|)^2+\epsilon\mathbb E|Y_r|=o(\mathbb E|Y_r|)`$，
零值时直接理解。故任意固定小邻域外的绝对一阶矩为 $`o(\mathbb E|Y_r|)`$。在充分小的邻域内，$`\{q e^y\}`$ 在 $`y\ge0`$ 时至少为常数乘 $`y`$，在 $`y<0`$ 时有固定正下界。因此
```math
 \mathbb E|Y_r|=O(\chi),\qquad
 \mathbb P(Y_r<0)=O(\chi),\qquad
 \mathbb E Y_r^2=o(\chi).
```
用[整数标签稿第 1 节](linear_labels.md)引理一删去 $`O(1)`$ 个下标，仍记剩余集合为 $`M`$，用 $`n`$ 表示其大小。上述界保留，并有
```math
 \mu=\mathbb E Y_r\ge0,\quad
 \max_{j\le r}\mathbb E|Y_j|\ll\mu=O(\chi),\qquad
 \sum_{i\in M}e_i^2\ll(\mu/\chi)^2.
```
由 $`\mathbb E Y_r^2=o(\chi)`$ 及方差公式还知 $`\sum_M e_i^2=o(1)`$。因此
```math
 A_0=\sum_M(u_i-q)\asymp\mu/\chi,\qquad
 A_0=q\mu/\chi+o(1). \tag{16}
```
事实上 $`\sum_M e_i=n\mu/r`$，而 $`e^{e_i}\ge1+e_i`$，余项之和为 $`O(\sum_M e_i^2)`$。当 $`\mu=0`$ 时主群偏差均为零。

## 6　有限跳跃类及其总超额

固定 $`D`$，只考虑 $`2\le k\le D`$ 且 $`\lambda_k>0`$ 的类。记 $`n_k=|M_k|`$、$`e_i=\log(x_i/(k s_q))`$ 对 $`i\in M_k`$ 成立。任取固定非负整数组成 $`\boldsymbol m=(m_k)`$，记
```math
 m=\sum m_k,\qquad K_{\boldsymbol m}=\prod k^{m_k},\qquad
 \pi_{\boldsymbol m}=\prod\lambda_k^{m_k}/m_k! .
```
对 $`j=r,r-1`$，按该组成在各类独立均匀抽取 $`m_k`$ 项，再从主群均匀抽取 $`j-m`$ 项。记所有 $`e_i`$ 的和为 $`Y_{j,\boldsymbol m}`$。由 (14) 及二项式系数的比值，
```math
 \frac{\binom n{j-m}\prod_k\binom{n_k}{m_k}}{\binom tj}
 \ \longrightarrow\
 \frac{e^{-\Lambda}}{q K_{\boldsymbol m}}\pi_{\boldsymbol m}. \tag{17}
```
具体地 $`\binom n{j-m}/\binom nj\sim\chi^m`$，这里 $`m`$ 固定且 $`r\to\infty`$。式 (17) 在各类中再删去有界多个点后仍成立。以下常数除非特别说明，允许依赖固定组成。

### 6.1　负的跳跃偏差可以忽略

取 $`j=r`$，由 (17) 和 $`\mathcal R=O(1)`$，
```math
 \mathbb E\{qK_{\boldsymbol m}\exp(Y_{r,\boldsymbol m})\}=O_{\boldsymbol m}(\chi).
```
在跳跃类中只抽固定多个点，偏差上界趋零；主群的任一固定远尾由整数标签稿引理一式 (3) 控制为任意高次幂小量。因此
```math
 \mathbb E|Y_{r,\boldsymbol m}|=O_{\boldsymbol m}(\chi),\qquad
 \mathbb P(Y_{r,\boldsymbol m}<0)=O_{\boldsymbol m}(\chi).
 \tag{18}
```
取恰有一个 $`k`$ 类下标的组成，知类内平均绝对偏差为 $`O_k(\chi)`$。由 $`\mathbb E|Y_{r-1}|\le C\mu`$，当类内偏差小于 $`-2C\mu`$ 时，条件总偏差为负的概率至少为 $`1/2`$。故这样的下标只有 $`O_k(1)`$ 个，删去并归入其余坐标。

对余下的类内平均，有
```math
 \frac1{n_k}\sum_{i\in M_k}(-e_i)_+=o(\mu)\qquad (2\le k\le D). \tag{19}
```
若 $`\mu=0`$，负项已全部删去。否则对每个固定 $`\delta>0`$，若有正比例的类内偏差小于 $`-\delta\mu`$，取固定整数 $`m>2C/\delta`$，在 $`k`$ 类抽 $`m`$ 项，其余从主群抽。因为 $`n_k\to\infty`$，同时抽到 $`m`$ 个这样的点有固定正概率。主群偏差不超过 $`2C\mu`$ 的概率至少为 $`1/2`$，与 (18) 矛盾。因此低于 $`-\delta\mu`$ 的类内比例趋零，再用删去后的下界 $`-2C\mu`$ 得 (19)。

### 6.2　总超额和内部取整损失

令 $`\mathcal M=M\cup\bigcup_{2\le k\le D} M_k`$，给 $`M`$ 的标签为 $`q`$，给 $`M_k`$ 的标签为 $`qk`$。记标签和为 $`J_D`$，
```math
 A_D=\sum_{\mathcal M}u_i-J_D,\qquad
 W_D=\sum_{i\notin\mathcal M}u_i,\qquad
 T=J_D+A_D+W_D,\qquad \chi W_D\to q\tau_D .
```
由 (16)、(19) 及 $`e^y\ge1+y`$，对每个固定 $`D`$，充分靠后有
```math
 A_D\ge c\left(\frac{\mu}{\chi}
           +\sum_{k\le D} k \sum_{i\in M_k}(e_i)_+\right)\ge0 ,
 \tag{20}
```
$`c>0`$ 与 $`D`$ 无关。事实上负项总量为 $`o_D(\mu/\chi)`$。若 $`A_D=0`$，所有保留下来的偏差均为零。又由各类的 $`O_k(\chi)`$ 平均绝对偏差、最大偏差趋零得
```math
 A_D/q=\frac1\chi\left(\mu+\sum_{k\le D}\lambda_k\bar e_k\right)+o_D(1),
 \qquad \bar e_k=\frac1{n_k}\sum_{i\in M_k} e_i .
 \tag{21}
```
特别地 $`A_D=O_D(1)`$。只对正强度的跳跃类使用平均值记号。

记 $`\mathcal R_D`$ 为 $`\mathcal R`$ 中下标全在 $`\mathcal M`$ 内的部分。对每个固定组成，在偏差和充分接近零时，
```math
 \{qK_{\boldsymbol m}\exp(Y_{r,\boldsymbol m})\}
 \ge qK_{\boldsymbol m} Y_{r,\boldsymbol m}.
```
负偏差时右边非正，正偏差时用 $`\exp(y)-1\ge y`$。遗漏的正远尾的期望为 $`o_{\boldsymbol m}(\chi)`$。由 (17) 和 $`\binom tr/\binom th\sim1/\chi`$，该组成贡献至少为
```math
 \frac{e^{-\Lambda}}{\chi}\pi_{\boldsymbol m}
 \left((1-m/r)\mu+\sum_k m_k\bar e_k\right)+o_{\boldsymbol m}(1).
```
先在有限多个组成上求和，再放开上限。由于 $`\mu/\chi`$、$`\bar e_k/\chi`$ 对固定 $`D`$ 有界，而 $`\sum\pi_{\boldsymbol m}(1+m)<\infty`$，下界的尾项一致可控。用 $`\sum\pi_{\boldsymbol m}=e^{\Lambda_D}`$、
$`\sum\pi_{\boldsymbol m}m_k=e^{\Lambda_D}\lambda_k`$ 及 (21)，得到
```math
 \mathcal R_D\ge e^{-\tau_D} A_D/q-o_D(1). \tag{22}
```
因 $`\mathcal R=O(1)`$，沿当前子列取上极限后，$`A_D`$ 的上界还可对 $`D`$ 一致选取。

## 7　只含一个其余坐标的边读出相位

令 $`\mathcal R_D'`$ 是恰含一个 $`\mathcal M`$ 以外下标的边给出的取整损失。取 $`j=h=r-1`$ 的固定组成，令 $`Y'=Y_{h,\boldsymbol m}`$、$`K'=K_{\boldsymbol m}`$。同一测试组接上所有其余下标，得
```math
 \sum_{i\notin\mathcal M}\{K'u_i e^{Y'}\}
 \ge K' W_D e^{Y'}-\lfloor K' W_D e^{Y'}\rfloor .
```
在 $`|Y'|\le1`$ 且 $`2W_D(Y')_+\le A_D`$ 上，由 $`W_D e^{Y'}\le W_D+A_D=T-J_D`$ 以及 $`K'J_D`$ 为整数，还得到
```math
 \sum_{i\notin\mathcal M}\{K'u_i e^{Y'}\}
 \ge \{K'T\}-K'A_D-K' W_D |Y'| . \tag{23}
```
这一步使用了取整自变量的方向，因而对 $`\{K'T\}`$ 任意接近 1 的行也成立。

用概率 $`e^{-\Lambda_D}\pi_{\boldsymbol m}`$ 在组成上取平均，记相应泊松乘积为 $`K_D`$。在下式左边只对 $`m\le h`$ 求和，由三角不等式、主群抽样引理及 (19)、(20)，
```math
 \sum_{\boldsymbol m:\,m\le h}
 e^{-\Lambda_D}\pi_{\boldsymbol m}\mathbb E|Y_{h,\boldsymbol m}|
 \le C\mu+\sum_{k\le D}\lambda_k\,\frac1{n_k}\sum_{i\in M_k}|e_i|
 \le C'\chi A_D . \tag{24}
```
若有 $`m_k>n_k`$ 的不可行组成，左边也略去。末步用了 $`\lambda_k\le2\chi k n_k`$ 对固定 $`D`$ 充分靠后成立，故 $`C'`$ 与 $`D`$ 无关。若 $`A_D=0`$，(23) 的条件必满足。否则，由 (24) 和马尔可夫不等式，取不到 (23) 所需事件的加权概率至多 $`C'\chi A_D+2C'\chi W_D`$。

因此由 (17)、(23)，
```math
 \mathcal R_D'
 \ge \frac{e^{-\tau_D}}q
 \left(\mathbb E\frac{\{K_D T\}}{K_D}-A_D\right)
 -O(\tau_D)-o_D(1). \tag{25}
```
为说明极限次序，先只取 $`m`$ 有固定上限的组成。用 (17) 除掉 $`K'`$ 后，(23) 中首项至多为 1，故删去坏事件只损失其概率。最后一项的加权期望至多 $`C'\chi W_D A_D`$。由 (22)，先沿当前子列取上极限后，此项和坏事件概率都是 $`O(\tau_D)`$，常数不依赖 $`D`$。最后放开组成上限，漏去的首项由泊松尾概率控制，负的 $`-A_D`$ 项直接将权重放宽到全部组成即可。

将 (22)、(25) 相加，令 $`D\to\infty`$。写 $`K_\infty=\prod_{k\ge2} k^{Z_k}`$，其中 $`Z_k`$ 如 (12)；该乘积几乎必然有限，且 $`K_D\ne K_\infty`$ 的概率至多为 $`\tau_D`$。所以
```math
 \liminf\left(\mathcal R-\frac1q\mathbb E\frac{\{K_\infty T\}}{K_\infty}\right)\ge0 .
 \tag{26}
```
这里 $`T`$ 仍沿子列变化，未对小数部分取连续极限。

### 7.1　跳跃必全部消失

由 (4) 对同一个 $`q`$ 的可行构造，最优得分的归一化首差至多为
$`\tfrac12\log q+p/q+o(1)`$。将 (13)、(15)、(26) 代入，利用每个正整数 $`k`$ 都满足 $`\{kT\}/k\ge p-1+1/k`$，得到
```math
 \frac12\sum_{k\ge2}\lambda_k(k-1)
 \le\frac1q\left(1-\exp\left(-\sum_{k\ge2}\lambda_k(1-1/k)\right)\right).
```
若存在非零强度，右边严格小于
$`q^{-1}\sum_{k\ge2}\lambda_k(1-1/k)\le\tfrac12\sum_{k\ge2}\lambda_k(k-1)`$，矛盾。因此 (12) 的全部 $`\lambda_k`$ 都为零，$`Y`$ 的条件与无条件分布均集中于 $`\log q`$。由 (14) 之前的质量换算，$`\sum_{i\notin M} x_i=o(1/\chi)`$。并且
```math
 \mathcal R=p/q+o(1) .
```

## 8　读出精确的整数标签和

现在只需第 5 节的主群 $`M`$。置 $`A=A_0`$、$`W=\sum_{i\notin M}u_i=o(1/\chi)`$、$`j_0=J-qn`$。对主群均匀的 $`h`$ 元测试组，定义
```math
 Z=\sum_{i\notin M}\lfloor u_i e^{Y_h}\rfloor .
```
因为 $`A+W=j_0+p`$，在 $`W(e^{Y_h}-1)\le A`$ 时有 $`Z\le j_0`$。由[整数标签稿第 1 节](linear_labels.md)式 (3) 及 (16)，$`\mathbb E|e^{Y_h}-1|\ll\chi A`$。故
```math
 \mathbb E(Z-j_0)_+
 \le\mathbb P(W(e^{Y_h}-1)>A)+W\mathbb E|e^{Y_h}-1|=o(1).
```
其中 $`A=0`$ 时主群全无偏差。另一方面由 (22) 及 $`\binom nh/\binom th\to1/q`$，
```math
 \begin{aligned}
 \mathcal R
 &\ge A/q-o(1)+\frac{\binom nh}{\binom th}\mathbb E(W e^{Y_h}-Z)\\
 &=\frac1q\big(p+\mathbb E(j_0-Z)_+\big)+o(1).
 \end{aligned}
```
第二行允许把比值换成极限，因为第一行中的非负期望本身由 $`\mathcal R=O(1)`$ 控制。与 $`\mathcal R=p/q+o(1)`$ 比较，得 $`\mathbb P(Z=j_0)\to1`$。

遂可选取一个测试组使 $`Z=j_0`$ 且 $`|Y_h|\ll\chi A`$。将外部整数标签取为 $`v_i=\lfloor u_i e^{Y_h}\rfloor`$，主群取 $`v_i=q`$。总和恰为 $`J`$，而
```math
 \sum_{i\notin M}(v_i-u_i)_+\ll W\chi A=o(A),\qquad
 \sum_{i\notin M}(u_i-v_i)_+\le p-A+o(A)\le p-A/2 .
```
这就得到了 (5)。每个外部读数 $`\lfloor u_i e^y\rfloor`$ 都随同一个 $`y`$ 单调不减，故两个测试组只要都有 $`Z=j_0`$，就必然逐项读出相同的标签。于是均匀测试组以概率 $`1-o(1)`$ 同时读对所有外部标签。另外，外部标签和为 $`j_0\le A+W=o(1/\chi)`$，故第 1 节的系数比较可直接用于这些标签。其后的二阶得分和大标签估计见[整数标签稿](linear_labels.md)。

## 9　接近最优时还能保留多少结构

沿用 $`r\to\infty`$、$`\chi=r/t\to0`$。设一列向量的实际得分是 $`S`$，并且
```math
 \frac{F_r(t)-S}{\binom t{r-1}}\longrightarrow\delta<\infty .
```
则第 4 节的极限分类 (12) 仍成立，抽取子列后的 $`q`$ 和泊松强度满足
```math
 q\le 2e\,e^{2\delta},\qquad
 a-1+e^{-a}\le\delta,\qquad
 a=\sum_{k\ge2}\lambda_k(1-1/k),\qquad
 \Lambda=\sum_{k\ge2}\lambda_k\le2a .
```
特别地，当 $`\delta`$ 很小时，出现任意跳跃的极限概率至多为 $`1-e^{-\Lambda}=O(\sqrt\delta)`$。若 $`\delta=0`$，则第 3 节列出的全部结论以及第 8 节逐项同时读对标签的结论保持成立。

事实上第 3 至 7 节只在与可行构造比较时用到最优性。第 3.2 节仍有 $`S\ge(1-O_\delta(\chi))\binom tr`$。第 5.1 节在 (15) 后与第二支比较只多出 $`\delta`$，得到 $`\log q\le1+\log2+2\delta`$，所以仍只需有限多个 $`q`$。将 (13) 左侧的 $`F_r(t)`$ 换成 $`S`$，在第 7.1 节与同支构造比较，得到
```math
 a\le\tfrac12\sum_{k\ge2}\lambda_k(k-1)
 \le\delta+\frac{1-e^{-a}}q .
```
这就给出了所述界。$`\delta=0`$ 时 $`a=0`$，第 8 节的证明可原样使用。

## 10　固定跳跃强度时的最小损失

上节的强度界在 $`\delta\downarrow0`$ 时给出正确的首常数。还可以求出**每个固定强度下的精确极限代价**。

令 $`\gamma=(1+\log2)/2`$。对 $`\Lambda\ge0`$，取 $`Z\sim{\rm Poisson}(\Lambda)`$，记
```math
 g_p(k)=\frac{\lfloor kp\rfloor}k\qquad(0\le p<1,\ k\in\mathbb N_{>0}).
```
考虑第 9 节的全部向量列，要求 (12) 中的强度总和恰为 $`\Lambda`$。换言之，极限乘积的最小支撑点为某个正整数 $`q`$，其概率为 $`e^{-\Lambda}`$，其余概率都在这个整数的更大整数倍上。则归一化损失 $`\delta`$ 的最小可达值为
```math
 \boxed{\quad
 \mathcal D(\Lambda)=\frac{\Lambda}{2}
   +\inf_{0\le p<1}\left((p-\gamma)_+
       -\mathbb E\,g_p(2^Z)\right).
 \quad} \tag{27}
```
只需 $`1`$、$`2`$ 和至多一个余项即可达到这个极限值。这里允许自由选择 $`r,t`$ 的序列，固定一个事先给定的相位序列可能产生更大的代价。

### 10.1　为何只需跳到两倍

保留 (26) 中的完整相位。由 (4)、(13)、(15)，相对于同支构造的损失至少给出
```math
 \delta\ \ge\
 \frac12\sum_{k\ge2}(k-1)\lambda_k
 -\frac1q\mathbb E\,g_p(K_\infty)+o(1),\qquad
 K_\infty=\prod_{k\ge2}k^{Z_k}. \tag{28}
```
这里 $`p=\{t/a_q\}`$ 随参数变化。若 $`q=1`$，还可与第二支构造比较，使右端再加 $`(p-\gamma)_+`$。事实上同支与第二支分别给出最优得分归一化首差的上界 $`p+o(1)`$ 和 $`\gamma+o(1)`$。

固定一次泊松结果，把其中一个 $`k\ge3`$ 改为 2，其余跳跃的积记为 $`M`$。连续代价降低 $`(k-2)/2`$，而取整收益的减少量满足
```math
 g_p(kM)-g_p(2M)<1/(2M)\le (k-2)/2 .
```
这是因为 $`g_p(kM)\le p`$ 且 $`g_p(2M)>p-1/(2M)`$。所以 (28) 的下界只会降低。每个结果只有有限次跳跃，逐一替换后取期望即可。跳跃总数服从 $`\operatorname{Poisson}(\Lambda)`$，从而 $`q=1`$ 的情形得到 (27) 的下界。

若 $`q\ge2`$，替换后用 $`g_p(2^Z)\le\mathbf1_{\{Z\ge1\}}`$，即得下界
$`\Lambda/2-(1-e^{-\Lambda})/2`$。在 (27) 中取 $`p=3/4<\gamma`$，有 $`g_p(2^Z)\ge\mathbf1_{\{Z\ge1\}}/2`$，故这个下界已足够。

### 10.2　达到下界

先固定 $`p\in[0,1)`$。可取 $`r\to\infty`$ 和 $`t=J+p`$，$`J`$ 为整数，$`t/r\to\infty`$，使得
```math
 \frac{\binom tr-F_r(t)}{\binom th}\longrightarrow\min(p,\gamma).
 \tag{29}
```
事实上对每个固定 $`r\ge6`$，$`1`$ 与 $`1/a_k`$（$`2\le k\le5`$）在有理数域上线性无关，见[任意阶定理第 6 节](higher.md)。因此在任意大的整数 $`J`$ 中都能使四个 $`\{(J+p)/a_k\}`$ 同时落在 $`(1-1/r,1)`$ 内。对非零整频率直接求几何级数即可验证所用的等分布。选 $`J\ge r^2`$。由第 7.1 节对最优向量的结论及 (4)，最优归一化首差是五支 $`H_k(t)=(r-1)(s_k-1)/2+a_k\{t/a_k\}`$ 的最小值加 $`o(1)`$。这是因为任一子列都能抽取达到某支首差的子列，而所有支都有可行构造。函数 $`(\log x)/2+1/x`$ 在 $`x=2`$ 处最小，故 (29) 成立。

令 $`m=\lfloor\Lambda/(2\chi)\rfloor`$，取 $`m`$ 个 2、$`n=J-2m`$ 个 1，并补上一个 $`p`$。令 $`v`$ 表示未补余项的整数向量。由第 1 节的系数提取方法，
```math
 \frac{e_r(v)-\binom Jr}{\binom th}
 =-\frac{\Lambda}2+o(1).
```
为避免误用 (1) 的小量条件，注意这次 $`m\chi`$ 只要求有界。在 $`(1+w)^J`$ 后的修正指数是
$`G(w)=m(\log(1+2w)-2\log(1+w))`$。取 $`\rho=h/(J-h+1)\sim\chi`$，有 $`\|G+mw^2\|_\rho=O(m\rho^3)`$、$`\|G\|_\rho=O(m\rho^2)`$。除以 $`\binom Jh`$ 后，二次项以外的误差为 $`O(m\rho^2+m^2\rho^3)=o(1)`$，而 $`\binom Jh/\binom th\to1`$。

补余项增加的得分除以 $`\binom th`$，等于
```math
 \sum_{j=0}^h
 \frac{2^j\binom mj\binom n{h-j}}{\binom th}\,g_p(2^j)
 \ \longrightarrow\ \mathbb E\,g_p(2^Z).
```
对固定 $`j`$，权重由 (17) 同样的二项式比值趋于 $`e^{-\Lambda}\Lambda^j/j!`$。全部权重之和为 $`e_h(v)/\binom th\le1`$，因为将所有 2 都拆成两个 1 只会提高连续得分。故权重在绝对和意义下收敛。再用 $`\binom tr-\binom Jr=(p+o(1))\binom th`$ 与 (29)，得到该序列的归一化损失恰趋于
```math
 \Lambda/2+(p-\gamma)_+-\mathbb E\,g_p(2^Z).
```
同时，在第 3 节的伯努利抽样中，2 的个数服从均值趋于 $`\Lambda`$ 的二项分布，余项被选中的概率趋零，故乘积极限正是 $`2^Z`$。由 (11) 加上 $`K=r`$ 条件仍有同一极限。

最后取一列 $`p`$ 使右端趋于下确界，对每个 $`p`$ 从上述构造中取足够靠后的一项，作对角选择。于是 (27) 的值确能作为一个极限达到，即使下确界不在单独某个 $`p`$ 处取得也成立。

### 10.3　小强度时的锋利常数与数值计算

由 (27) 及 $`g_p(2^Z)\le1-2^{-Z}`$，得
```math
 \frac{\Lambda}2-1+e^{-\Lambda/2}
 \le \mathcal D(\Lambda)
 \le \frac{\Lambda}2-\frac34+
       \left(\frac34+\frac{\Lambda}4\right)e^{-\Lambda}.
```
上界仍取 $`p=3/4`$，这时 $`g_p(2)=1/2`$，$`g_p(2^j)=3/4`$ 对 $`j\ge2`$ 都成立。因此
```math
 \mathcal D(\Lambda)=\Lambda^2/8+O(\Lambda^3).
```
在归一化损失至多为 $`\delta`$ 的极限中，乘积落在最小支撑点以外的最大可能概率为
$`2\sqrt{2\delta}+O(\delta)`$，这里令 $`\delta\downarrow0`$。这给出了第 9 节界中的最优首常数。

式 (27) 还是一个可带误差计算的一维问题。把期望截在 $`Z\le m`$，所得结果是上界，误差至多 $`\mathbb P(Z>m)`$。在每个 $`[j/2^m,(j+1)/2^m)`$ 上，截断期望是常数，$`(p-\gamma)_+`$ 单调不减，所以只需检查 $`2^m`$ 个左端点。

## 11　相位只需在两个值之间选择

还可以把 (27) 中的一维下确界去掉。令
```math
 R_j(p)=p-2^{-j}\lfloor2^j p\rfloor,\qquad
 H_\Lambda(p)=\mathbb E\, R_Z(p),\qquad Z\sim\operatorname{Poisson}(\Lambda).
```

**定理。** 对任意 $`\Lambda\ge0`$，
```math
 \boxed{\quad
 \mathcal D(\Lambda)=\frac{\Lambda}{2}-\gamma+
 \min\left(H_\Lambda(\gamma),\
 e^{-\Lambda}\left(\frac78+\frac38\Lambda+\frac1{16}\Lambda^2\right)\right).
 \quad} \tag{30}
```
第二个值是 $`H_\Lambda(7/8)`$，因为 $`R_0,R_1,R_2`$ 在 $`7/8`$ 处依次为 $`7/8,3/8,1/8`$，从 $`R_3`$ 起全部为零。在 $`0<\Lambda<\Lambda_c`$ 时取 $`p=\gamma`$，在 $`\Lambda>\Lambda_c`$ 时取 $`p=7/8`$。两个值只在一个正强度处相等，且
```math
 1.929414634026<\Lambda_c<1.929414634027 .
```
因此 (27) 的下确界确实能取到。

### 11.1　从所有小数到两个候选

在 $`p\le\gamma`$ 时，(27) 括号内的量随 $`p`$ 单调不增。对 $`p\ge\gamma`$，它等于 $`H_\Lambda(p)-\gamma`$。若 $`p\ge7/8`$，逐项都有 $`R_j(p)\ge R_j(7/8)`$，因为当 $`j\ge3`$ 时右边为零，当 $`j<3`$ 时二进截断保持不变。

设 $`\gamma<p<7/8`$。以终止后补零的方式表示二进小数，令 $`j`$ 是 $`p,\gamma`$ 首次不同的位数。因 $`27/32<\gamma<7/8`$，有 $`j\ge6`$。记
```math
 p_j=2^{-j}\lceil2^j\gamma\rceil,\qquad
 \delta_j=\lceil2^j\gamma\rceil-2^j\gamma .
```
当 $`i<j`$ 时，$`p_j,p,\gamma`$ 的 $`i`$ 位截断相同。当 $`i\ge j`$ 时，$`R_i(p_j)=0`$。故 $`H_\Lambda(p)\ge H_\Lambda(p_j)`$，并且
```math
 H_\Lambda(p_j)-H_\Lambda(\gamma)
 \ge 2^{-j}\big(\delta_j-\mathbb P(Z\ge j)\big).
```
这里用了 $`i\ge j`$ 时 $`g_{p_j}(2^i)-g_\gamma(2^i)\le2^{-j}`$。由下节的算术引理，
```math
 \delta_j> 2^j/j!\qquad(j\ge6). \tag{31}
```
若 $`\Lambda\le2`$，则 $`\mathbb P(Z\ge j)\le\mathbb E\binom Zj=\Lambda^j/j!`$，故整个开区间 $`(\gamma,7/8)`$ 都可排除。

对任意固定 $`p\in[\gamma,7/8)`$，
```math
 e^\Lambda\big(H_\Lambda(p)-H_\Lambda(7/8)\big)=
 (p-7/8)(1+\Lambda+\Lambda^2/2)
 +\sum_{j\ge3}R_j(p)\frac{\Lambda^j}{j!}. \tag{32}
```
除以 $`\Lambda^2`$ 后，右边在正半轴严格递增。取 $`p=\gamma`$，在 $`\Lambda=0`$ 时 (32) 为负，在 $`\Lambda=2`$ 时只计 $`j=3,4`$ 两项就已为正。后者由 $`\gamma>0.846`$ 及 $`R_3(\gamma)=\gamma-3/4`$、$`R_4(\gamma)=\gamma-13/16`$ 可核验。因此两条曲线在 $`(0,2)`$ 中只交一次。又由上一段，每个 $`p\in[\gamma,7/8)`$ 在 $`\Lambda=2`$ 处都满足 $`H_2(p)\ge H_2(\gamma)>H_2(7/8)`$，用 (32) 知这组比较对 $`\Lambda\ge2`$ 始终有 $`H_\Lambda(p)>H_\Lambda(7/8)`$。这就证明了 (30)。

### 11.2　一个只需有限核验的二进逼近界

先证明 (31) 的大指标部分。令 $`D_n`$ 为 $`1,\ldots,n`$ 的最小公倍数，则 $`D_n\le4^n`$。事实上对 $`n=2m`$ 有 $`D_{2m}\mid D_m\binom{2m}m`$，对 $`n=2m+1`$ 有 $`D_{2m+1}\mid D_{m+1}\binom{2m+1}m`$。逐个素数检查即可，每次扩大范围后新增的素数幂至多提高一次指数，对应素数在二项式系数中出现。再用 $`\binom{2m}m\le 2^{2m}`$、$`\binom{2m+1}m\le2^{2m}`$ 归纳。

考虑正积分
```math
 I_n=\int_1^2 (3-x-2/x)^n\frac{dx}{x}
 \le (3-2\sqrt2)^n .
```
将括号展开为洛朗多项式，常数项为正，系数绝对值之和至多 $`6^n`$，负幂 $`x^{-k}`$ 的系数被 $`2^k`$ 整除。故
```math
 D_n I_n=A_n\log2-B_n,\qquad
 A_n,B_n\in\mathbb Z,\qquad 0<A_n\le24^n .
```
令 $`n=2j`$。因为 $`2(4(3-2\sqrt2))^2<1`$，有 $`0<2^{j-1}D_n I_n<1/2`$。于是
```math
 A_n\delta_j+2^{j-1}D_n I_n
 = A_n(\lceil 2^j\gamma\rceil-2^{j-1})-2^{j-1}B_n
```
是正整数，从而 $`\delta_j>1/(2\cdot576^j)`$。当 $`j>4000`$ 时，$`j!\ge(j/e)^j>2\cdot1152^j`$，故 (31) 成立。

对 $`6\le j\le4000`$，可用下列纯整数核验。由
$`\log2=2\sum_{k\ge0}3^{-(2k+1)}/(2k+1)`$，取 $`F=2^{4096}`$，逐项向下取整，前 4096 项共损失小于 4096，乘 $`F`$ 后的剩余尾和小于 1。故代码中的 $`L,U`$ 严格夹住 $`F\log2`$。从而 $`2^j\gamma`$ 介于同一整数加上 $`L/Q,U/Q`$，其中 $`Q=2^{4097-j}`$。核验时 3995 个指标均通过，向下取整后的最小比值为 9，在 $`j=6`$ 处达到。

~~~python
from math import factorial

F = 1 << 4096
L = sum((2*F) // ((2*k+1) * 3**(2*k+1)) for k in range(4096))
U = L + 4097
checks = []
for j in range(6, 4001):
    Q = 1 << (4097-j)
    assert L//Q == U//Q
    gap = (L//Q+1)*Q-U
    checks.append(((gap*factorial(j))//(Q*(1 << j)), j))
assert len(checks) == 3995 and min(checks) == (9, 6)
~~~

### 11.3　相变位置的有理数核验

对 (32) 取 $`p=\gamma`$，使用上面的 $`L,U`$，并将和截到 $`j=30`$。在 $`0<\Lambda<2`$ 时尾项非负且总和至多 $`2/31!`$，因为 $`0\le R_j(\gamma)<2^{-j}`$。对上述两个端点，(32) 的有理数上界和下界分别严格小于零、大于零。以下代码接在前一段后即可复核。

~~~python
from fractions import Fraction

def bounds(n):
    x = Fraction(n, 10**12)
    lo = hi = Fraction(0)
    for j in range(31):
        Q = (2*F) >> j
        assert (F+L)//Q == (F+U)//Q
        b = (7*F//4) % Q
        weight = x**j / (factorial(j)*2*F)
        lo += ((F+L) % Q-b) * weight
        hi += ((F+U) % Q-b) * weight
    return lo, hi+Fraction(2, factorial(31))

assert bounds(1929414634026)[1] < 0
assert bounds(1929414634027)[0] > 0
~~~

## 12　将稳定性写成正分边的比例

以上概率结论也可不用第 3 节的辅助抽样来叙述。记 $`X_I=\prod_{i\in I}x_i`$，$`s_I=\lfloor X_I\rfloor`$，仍假设第 9 节的归一化损失有有限极限。以下在 (12) 的子列上讨论。

若以得分 $`s_I`$ 为权，或以连续乘积 $`X_I`$ 为权，或按每次从剩余下标中依剩余质量抽取的方式不放回抽 $`r`$ 个下标，则
```math
 (X_I,s_I)\ \Longrightarrow\ (Q,Q),\qquad
 Q=q\prod_{k\ge2} k^{Z_k},\qquad
 Z_k\sim\operatorname{Poisson}(\lambda_k)\ \text{相互独立}.
```
事实上，第 3 节给定 $`K=r`$ 的分布为 $`X_I^b/e_r(x_i^b)`$。由 (9) 它与得分权重分布的总变差距离至多为 $`1-S/e_r(x_i^b)=O(\chi)`$，且在该分布下 $`X_I-s_I\to0`$ 依概率成立。后者可先将紧的 $`X_I`$ 限制在有界区间，$`X_I<1`$ 的概率为 $`O(\chi)`$，其余用 $`1-s_I/X_I\le1-s_I/X_I^b`$。同样，连续乘积权重分布与得分权重分布的总变差距离至多为 $`1-S/e_r(x)=O(\chi)`$，这里用到了 (13)。按剩余质量抽样的每条边的概率至少为 $`s_I/\binom tr`$，见[连续上界的证明](higher.md)，故与得分权重分布的总变差距离也为 $`O(\chi)`$。

现在改为**在所有正分边中等概率抽取**。这只需将得分权重分布乘以 $`1/s_I`$ 再归一化。因 $`1/s_I\le1`$、$`\mathbb E(1/Q)>0`$，取极限后等于将上面的分布按 $`1/Q`$ 倾斜。独立泊松概率逐项相乘可见
```math
 (X_I,s_I)\ \Longrightarrow\ (Q_+,Q_+),\qquad
 Q_+=q\prod_{k\ge2} k^{Z_k^+},\qquad
 Z_k^+\sim\operatorname{Poisson}(\lambda_k/k)\ \text{相互独立}.
```
无限多个因子的情形由 $`\sum\lambda_k<\infty`$ 截断后取极限即得。因此最小极限分数 $`q`$ 以外的正分边比例趋于
```math
 b_+=1-\exp\left(-\sum_{k\ge2}\lambda_k/k\right).
```

**锐利的比例公式。** 给定 $`0\le b_+<1`$，相应的最小可达归一化损失恰为
```math
 \boxed{\qquad
 \mathcal D\big(-2\log(1-b_+)\big)
   =\tfrac12 b_+^2+O(b_+^3)\qquad(b_+\downarrow0).
 \qquad} \tag{33}
```
确实，$`\Lambda\ge2\sum\lambda_k/k=-2\log(1-b_+)`$，而 (30) 中的两条候选曲线都严格递增。对任意固定 $`p`$，由泊松级数逐项求导，
```math
 \frac{d}{d\Lambda}\left(\Lambda/2+H_\Lambda(p)\right)
 =\frac12+\mathbb E(R_{Z+1}(p)-R_Z(p))
 \ge\frac{1-e^{-\Lambda/2}}2 ,
```
因为 $`0\le R_j(p)-R_{j+1}(p)\le2^{-j-1}`$。故两条曲线取小后也严格递增。第 10.2 节的构造只有两倍跳跃，正好达到所需的 $`b_+`$ 与损失。由 (30)，两个最优余数切换时 $`b_+=1-e^{-\Lambda_c/2}\approx0.61890528`$。

当 $`b_+>0`$ 时，达到锐界的**极限分布唯一**。若某个 $`k>2`$ 的 $`\lambda_k>0`$，则 $`\Lambda>-2\log(1-b_+)`$，严格单调性已排除取等。若 $`q\ge2`$，第 10.1 节的下界也严格大于 $`\mathcal D(\Lambda)`$，因为 $`p=3/4`$ 的构造在 $`Z\ge2`$ 时有 $`g_p(2^Z)=3/4>1/2`$，且该事件有正概率。故必有 $`q=1`$，正分边均匀抽样的得分极限为 $`2^{Z^+}`$，其中 $`Z^+\sim\operatorname{Poisson}(-\log(1-b_+))`$。这里没有要求达到锐界的有限向量本身唯一。

## 13　给定整条极限分布时，哪些损失可以出现

最后，连每一类跳跃强度都可以预先指定。考虑按得分加权抽取的整数得分 $`s_I`$，或第 12 节开头列出的另两种等价抽法。令 $`r\to\infty`$、$`r/t\to0`$，允许总和序列自由变化。

**分类定理。** 一对极限
```math
 s_I\Longrightarrow Q,\qquad
 \frac{F_r(t)-S}{\binom t{r-1}}\longrightarrow\delta<\infty
```
可以同时实现，当且仅当存在正整数 $`q`$ 和非负数 $`\lambda_k`$（$`k\ge2`$），满足
```math
 \begin{gathered}
 \sum_{k\ge2} k\lambda_k<\infty,\qquad
 Q=qK_\infty,\qquad K_\infty=\prod_{k\ge2} k^{Z_k},\\
 Z_k\ \text{相互独立},\qquad Z_k\sim\operatorname{Poisson}(\lambda_k),\\
 \delta\ \ge\ \mathcal D_{q,\lambda}:=
 \frac12\sum_{k\ge2}(k-1)\lambda_k+
 \inf_{0\le p<1}
 \left[\left(\frac{\log q}{2}+\frac pq-\gamma\right)_+
       -\frac1q\mathbb E\,g_p(K_\infty)\right].
 \end{gathered} \tag{34}
```
这里 $`Q`$ 表示分布，$`\gamma=(1+\log2)/2`$。若改为在正分边中均匀抽取，只须将目标乘积里的泊松强度换成 $`\lambda_k/k`$，损失公式仍用原 $`\lambda_k`$。参数由分布唯一决定。确实，$`q`$ 是最小支撑点，而 $`\mathbb P(Q=qk)/\mathbb P(Q=q)`$ 等于 $`\lambda_k`$ 加上只涉及 $`\lambda_2,\ldots,\lambda_{k-1}`$ 的多项式，逐项即可恢复。

**必要性。** 由第 9、12 节，任一可达极限都有上述表示。将 (28) 的比较同时用于本支构造和第二支构造，所得上界分别为 $`(\log q)/2+p/q+o(1)`$ 和 $`\gamma+o(1)`$。取较优构造，在 (28) 右边多出 $`((\log q)/2+p/q-\gamma)_+`$，即得 (34)。

**构造。** 先假定只有有限多个非零强度，固定 $`0\le p<1`$ 和 $`c\ge0`$。取
```math
 t=a_q(qN+p),\qquad N\in\mathbb N,\qquad N\ge r^2 .
```
对所有 $`1\le j\le5`$、$`j\ne q`$，可同时令 $`\{t/a_j\}\in(1-1/r,1)`$。这是因为 $`s_q/a_j=q(1/a_j)/(1/a_q)`$ 与 1 有所需的有理线性无关性。[任意阶定理第 6 节](higher.md)的证明适用于任意固定有限个相异正整数，只要 $`r`$ 充分大使全部整数都小于 $`2^r`$，从而任意两者之比都不是有理数的 $`r`$ 次幂。与 (29) 相同，得到
```math
 \frac{\binom tr-F_r(t)}{\binom th}
 \longrightarrow \min\left(\frac{\log q}2+\frac pq,\gamma\right). \tag{35}
```
若 $`q=2`$，本支自身就不超过 $`\gamma`$。若 $`q>5`$，本支首差大于 $`\gamma`$，此时仍由第二支达到右端。

以 $`s_q`$ 为单位，先放 $`m_k=\lfloor\lambda_k/(k\chi)\rfloor`$ 个 $`k`$，若 $`c>0`$ 再放一个
```math
 b_\chi=\left\lfloor\sqrt{2c/\chi}\right\rfloor .
```
用 1 凑足整数总和 $`N`$，所得整数向量记为 $`y`$。这是可行的，因为 $`\chi N\sim r\to\infty`$。最后补上一个实际大小为 $`p a_q`$ 的余项。若 $`c=0`$，以下涉及 $`b_\chi`$ 的项均略去。

未用余项的所有边得分都等于其乘积，总计 $`q e_r(y)`$。有
```math
 \chi\sum_i y_i(y_i-1)\longrightarrow
 \sum_k(k-1)\lambda_k+2c,\qquad
 \sum_{y_i\ne1}(y_i^3+y_i)=O(\chi^{-3/2}).
```
取 $`\rho=h/(N-h+1)\sim\chi`$。第 1 节的修正级数满足
$`\|G\|_\rho=O(\chi)`$、$`\|G-g_2 w^2\|_\rho=O(\chi^{3/2})`$，因为 $`\rho\max y_i\to0`$。由 $`q\binom Nh/\binom th\to1`$ 和系数比较，
```math
 \frac{q\binom Nr-q e_r(y)}{\binom th}
 \longrightarrow \frac12\sum_k(k-1)\lambda_k+c . \tag{36}
```
特别地，单个 $`b_\chi`$ 给出了任意指定的额外损失 $`c`$。

补余项增加的得分为 $`\sum_{|I|=h}\lfloor p\prod_{i\in I}y_i\rfloor`$。除以 $`\binom th`$，极限为 $`q^{-1}\mathbb E\,g_p(K_\infty)`$。具体地，按每个 $`k`$ 的抽取个数分组，只计算未抽中 $`b_\chi`$ 的组。在 $`\prod_{i\in I} y_i/\binom th`$ 权重下，每个固定组成的质量如 (17) 一样趋于对应泊松概率除以 $`q`$，因为 $`\chi b_\chi\to0`$。全部权重之和至多为 $`\binom Nh/\binom th\to1/q`$，故没有遗漏的极限质量。同样对 $`r`$ 元组按 $`q\prod_{i\in I} y_i/\binom tr`$ 加权，各固定组成的极限质量恰为相应泊松概率，全部质量趋于 1。由此得分加权的整数得分极限正是 $`Q`$，单个 $`b_\chi`$ 不影响极限分布。

结合 (4)、(35)、(36)，此构造达到 (34) 中给定 $`p`$ 对应的值再加 $`c`$。现取 $`c=\delta-\mathcal D_{q,\lambda}`$，让 $`p`$ 趋近下确界所需的一列相位。若强度有无穷多个非零项，先截断到 $`k\le D`$，再让 $`D\to\infty`$。级数尾部因一阶矩有限而趋零，截断改变期望的量至多为 $`\sum_{k>D}\lambda_k`$，一致于 $`p`$。由对角选择即可同时达到目标分布和任意给定的 $`\delta\ge\mathcal D_{q,\lambda}`$，证毕。
