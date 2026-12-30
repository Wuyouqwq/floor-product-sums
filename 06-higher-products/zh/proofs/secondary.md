# 典型无理扣减的三层变分公式

工作稿。沿用[无理扣减稿](irrational.md)的概率空间和第 10 节的结构定理。下面把该定理中的一个大次群提升为几乎唯一的主导偏移量，并算出两次更细的修正。没有假设各阶段的命中相互独立。

固定非退化紧区间 $`I\subset(0,\infty)`$，在 $`I`$ 均匀取 $`a`$，令正整数 $`N\to\infty`$。记

```math
P=N^{1/46},\quad Z=\sqrt{2aN},\quad t=NZ,\quad A=\frac a2N(N-1)(2N-1),
```
```math
F=\max_{\substack{n\ge1,\ x_i\ge0\\\sum_i x_i=t}}
\sum_{i<j}\max(0,\lfloor x_i x_j-a\rfloor),\qquad E_N=A-F .
```

这里 $`O_{\mathbb P}(P^j)`$ 表示除以 $`P^j`$ 后依概率有界。所有高概率估计的确切含义是，给定任意 $`\tau>0`$，可依 $`I,\tau`$ 选好比较常数，使对充分大的 $`N`$，各估计在一个概率至少为 $`1-\tau`$ 的事件上同时成立。以下不涉及固定无理数的逐行断言。

## 1　结论

枚举三个正整数 $`d,n,s\le N^2`$。定义

```math
\begin{gathered}
z=\sqrt{d+a},\quad X=z^2-Z^2,\quad h=t/z-n,\quad L=\{tz-na\},\\
\theta_s=\lceil Z\sqrt s\rceil-Z\sqrt s,\quad c=\lceil z\sqrt s\rceil,\qquad
s=b k^2,\quad b\text{ 无平方因子}.
\end{gathered}
```

只保留 $`\gcd(c,k)=1`$ 的三元组。主项为

```math
\boxed{\displaystyle
\mathcal E_0(d,n,s)=
\frac{3X^2}{32a}+N L+
Z\left(\frac{|h|\sqrt s}{2}+\frac{h^2\theta_s}{\sqrt s}\right).}
\tag{1}
```

记 $`M_0=\min\mathcal E_0`$，并令 $`\mathcal C`$ 为满足 $`\mathcal E_0\le M_0+P^{27}`$ 的保留三元组。这给出了与未知最优值无关的有限搜索范围。实际上 $`|\mathcal C|=O_{\mathbb P}(1)`$。再对 $`\mathcal C`$ 中的每一项计算

```math
T=\lfloor tz-nz^2\rfloor,\quad Q=|T|/c,\quad \xi=\{sQ\},
```
```math
\rho(c,k)=\max_{1\le j<k}
\frac{(j/k)(1-j/k)}{\lceil cj/k\rceil-cj/k},
\qquad \rho(c,1)=0.
```

**定理。**

```math
\boxed{\displaystyle
 E_N=\min_{\mathcal C}
 \left[\mathcal E_0+Q\xi-\frac{c\xi}{2}\rho(c,k)\right]
 +O_{\mathbb P}(P^{22}).}
\tag{2}
```

各项的量级分别为 $`P^{28}`$、$`P^{26}`$、至多 $`P^{24}`$，最后的余项为 $`P^{22}`$。若只需最前面一层，

```math
E_N=M_0+O_{\mathbb P}(N^{13/23}),\qquad
E_N/M_0\ \longrightarrow\ 1\quad\text{依概率}.
```

公式 (2) 还说明了要用几种坐标。

1. 限制为一个主群、一个次群和一个补足总和的单点，最优损失至多多出 $`O_{\mathbb P}(P^{24})`$。对每个 $`\mathcal C`$ 中的候选，由这三部分组成的具体构造，其损失为 $`\mathcal E_0+Q\xi+O_{\mathbb P}(P^{22})`$。
2. 若 $`k>1`$，同一候选下再加一个小群，坐标偏移约为次群的 $`j/k`$ 倍，项数约为 $`P^{22}`$，就能节省 $`(c\xi/2)\rho(c,k)+O_{\mathbb P}(P^{22})`$。若 $`k=1`$，这一层修正为零。这里没有声称哪个 $`k`$ 赢得全局竞争的概率。
3. 每个合并完零分对的最优向量，都有一个候选使其达到式 (2) 的精度。若 $`p_i`$ 是 $`z(x_i-z)`$ 的最近整数，$`\sigma=\operatorname{sgn}T`$，则除去 $`O_{\mathbb P}(P^{22})`$ 项，全部 $`p_i`$ 都在 $`\{0,\sigma c\}`$ 内。取 $`\sigma c`$ 的有 $`Q+O_{\mathbb P}(P^{22})`$ 项。

关键在于量级的先后。大次群内部的取整余数决定式 (1) 的最后一项。该群与其他所有尾项的交叉边，再按每一行求和，留下不能拆掉的余数 $`\xi`$。较小的分数偏移可以分用这份余数，因而在第三层节省平方损失。

## 2　典型事件与三种相位

本节建立后面所有概率估计。以下 $`\|\cdot\|`$ 表示到最近整数的距离。

### 2.1　从任一最优向量出发

由[无理扣减稿](irrational.md)第 2、10 节，在高概率事件上，每个合并完零分对的最优向量都有主群门槛 $`d`$，并满足

```math
\begin{gathered}
|X|\asymp P^{14},\quad |h|\asymp P^4,\quad
V+R\ll P^{28},\\
z(x_i-z)=p_i+v_i,\qquad p_i\in\mathbb Z,\quad
\sum_i |v_i|\ll P^{-18},\\
J=\{i:p_i\ne0\},\qquad |J|\ll P^{26},\qquad
\sum_i p_i^2/z^2\ll P^{28}.
\end{gathered}
\tag{3}
```

$`V`$ 是以均值为中心的平方和，$`R`$ 是逐对余数和。还有正整数 $`p,s_*`$，使至少常数乘 $`P^{26}`$ 个 $`p_i`$ 取同一个有符号的值，绝对值为 $`p`$，且

```math
p\asymp P^{24},\quad s_*\asymp P^2,\qquad
p^2/z^2-s_*\asymp P^{-24}>0.
\tag{4}
```

特别地 $`p-z\sqrt{s_*}\asymp P^{-2}`$。本节还要用到 $`L=\sum_i v_i\ge0`$。为验证方向，先注意 $`J`$ 外两个 $`v_i<0`$ 的点之间余数超过 $`1/2`$，故全体负项至多 $`O(P^{26})`$ 个。对任一固定 $`i`$，在 $`J`$ 外有 $`N-o(N)`$ 个 $`j\ne i`$ 满足 $`v_i+(x_i/z)v_j\ge0`$，否则该边余数超过 $`1/2`$。在这些 $`j`$ 中挑 $`|v_j|`$ 最小的一个，便得每个 $`v_i\ge-O(\sum_j |v_j|/N)`$。负部总量为 $`o(\sum_j |v_j|)`$，因此 $`\sum v_i\ge0`$。又其绝对值小于 1，从而

```math
\sum_i v_i=L,\qquad \sum_i p_i=T.
```

### 2.2　局部候选的大小与个数

对于任意固定 $`C`$，所有满足 $`\mathcal E_0\le C P^{28}`$ 的三元组同时有

```math
\begin{gathered}
|X|\ll P^{14},\quad L\ll P^{-18},\quad |h|\asymp P^4,\quad
\sqrt s\asymp P,\quad \theta_s\asymp P^{-2},\\
c=\lceil Z\sqrt s\rceil,\qquad
\Delta=c^2/z^2-s\asymp P^{-24}>0,\qquad
k\ll1,\qquad Q\asymp P^{26}.
\end{gathered}
\tag{5}
```

这些结论也在高概率事件上表述。先由 (1) 得前两个上界和 $`|h|\sqrt s\ll P^5`$。把 $`I`$ 等分成长度 $`\asymp1/N`$ 的小段。每段内 $`d`$ 有 $`O(P^{14})`$ 个选择，若 $`|h|\le uP^4`$，对每个 $`d`$ 有 $`O(1+uP^4)`$ 个 $`n`$。固定 $`d,n`$ 后

```math
\Phi=tz-na,\qquad \partial_a\Phi\asymp N^2,
```

故 $`L\ll P^{-18}`$ 的段内相对测度为 $`O(P^{-18})`$。取固定小 $`u>0`$，排除 $`O(u)`$ 的概率，即得 $`|h|\gg P^4`$。于是 $`\sqrt s\ll P`$。又由式 (1) 得 $`\theta_s\ll P^5\sqrt s/h^2\ll P^{-2}`$。

由上段确定 $`s\le C'P^2`$ 后，再取一个充分小的固定 $`u'>0`$。排除 $`O_{C'}(u')`$ 的概率后，对所有 $`1\le s\le C'P^2`$ 都有 $`\|Z\sqrt s\|\ge u'P^{-2}`$。这是因为每个 $`s`$ 的命中概率为 $`O(u'P^{-2})`$，由 $`Z\sqrt s`$ 对 $`a`$ 的导数 $`\asymp\sqrt{Ns}`$ 可知。代回式 (1) 即得 $`|h|\ll P^4`$ 和 $`\sqrt s\gg P`$。因 $`|(z-Z)\sqrt s|\ll P^{-8}`$，上取整不变，且 $`\Delta`$ 如 (5) 所示。

满足 $`\theta_s\ll P^{-2}`$ 的这些 $`s`$ 的期望数为 $`O(1)`$。其中 $`k>B`$ 的期望数为 $`O(\sum_{j>B} j^{-2})=O(1/B)`$，只需数 $`s`$ 被 $`j^2`$ 整除的情形。故 $`k`$ 依概率有界。同样，由小段计数，满足前述窗口的 $`(d,n)`$ 的期望数为 $`O(1)`$。两个计数各自依概率有界，乘积仍依概率有界。

现在将 (4) 约分。写 $`s_*=b k_*^2`$，其中 $`b`$ 无平方因子，令

```math
\gamma=\gcd(p,k_*),\qquad
c=p/\gamma,\quad s=s_*/\gamma^2,\quad k=k_*/\gamma .
\tag{6}
```

上面的 $`s`$ 计数同样给出 $`k_*\ll1`$，因为 (4) 和 $`|(z-Z)\sqrt{s_*}|\ll P^{-8}`$。于是 $`c=\lceil z\sqrt s\rceil`$，$`\gcd(c,k)=1`$，且这个候选的 $`\mathcal E_0\ll P^{28}`$。故 $`M_0=O_{\mathbb P}(P^{28})`$，(5) 同时适用于 $`\mathcal C`$ 和由任意最优向量得到的候选，$`|\mathcal C|=O_{\mathbb P}(1)`$。

### 2.3　第三相位不会过分接近整数

对上述候选还可以同时要求

```math
\xi\asymp1,\qquad 1-\xi\asymp1.\tag{7}
```

仍取长度 $`\asymp1/N`$ 的小段。在每段中标记所有可能满足 $`\sqrt s\asymp P`$、$`\theta_s\ll P^{-2}`$ 的 $`s`$。因为 $`Z\sqrt s`$ 在一段内仅变化 $`O(P^{-22})`$，标记数对各段的平均为 $`O(1)`$，每个标记只有有界多个可能的 $`c`$。固定 $`d,n,s,c`$，令 $`\beta=s/c\asymp P^{-22}`$。有 $`T=\lfloor\Phi\rfloor-nd`$。相位 $`\Phi`$ 在每段中走过 $`\asymp N`$ 个整圈。对于长度为 $`O(N)`$ 的整数区间，满足 $`\|\beta(l-nd)\|\le u`$ 的整数 $`l`$ 至多有

```math
O\big((1+N\beta)(1+u/\beta)\big)=O(N(u+P^{-22})).
```

这是把 $`\beta(l-nd)`$ 的值域按整圈分开计数。每个这样的 $`l`$ 再要求 $`\Phi\in[l,l+O(P^{-18})]`$，所以两条件同时成立的段内相对测度至多 $`O(P^{-18}(u+P^{-22}))`$。对段内的 $`O(P^{18})`$ 个 $`(d,n)`$ 及标记求和，最后对各段平均，例外概率为 $`O(u+P^{-22})`$。取固定小 $`u`$ 即得 (7)。

以下均在已经选好的高概率事件上工作，隐含常数允许依赖这些窗口，但与具体最优向量无关。

## 3　把整数得分和主项对齐

固定任一上述候选，记

```math
F_0=\binom n2 d+(n-1)T,\qquad C_*=\frac s2(Q^2-Q),
\qquad m_*=\lfloor Q\rfloor,\quad r=Q-m_* .
```

我们先验证

```math
A-F_0-C_*=\mathcal E_0+O(P^{22}).\tag{8}
```

令 $`B(l)=t^2/(2l)+a l(l-1)/2`$。直接展开有

```math
A-F_0-\frac{T^2}{2z^2}
=B(n)-B(N)-\frac{(t-nz)^2}{2n}+(n-1)L+
\frac{(T+L)^2-T^2}{2z^2}.
```

由 $`n-N=-X/(4a)-h+O(P^{-18})`$，右侧为 $`3X^2/(32a)+NL+O(P^{18})`$。另一方面

```math
\frac{T^2}{2z^2}-C_*=\frac{sQ}{2}+\frac{\Delta Q^2}{2}.
```

写 $`\theta'=c-z\sqrt s=\theta_s+O(P^{-8})`$。因 $`T=h z^2-L`$，有 $`Q=|h|z/\sqrt s+O(1)`$，且 $`\Delta=2\sqrt s\,\theta'/z+(\theta'/z)^2`$。代入后第一项为 $`Z|h|\sqrt s/2+O(P^2)`$，第二项为 $`Zh^2\theta_s/\sqrt s+O(P^{22})`$。这就证明 (8)。

从 $`n`$ 个 $`z`$ 出发，把 $`m_*`$ 项换成 $`z+\sigma c/z`$，最后一项换成 $`z+(\sigma c r+L)/z`$。其中 $`c r`$ 是整数。总和为 $`t`$，各项都大于 $`z/2`$。把每对得分中的 $`d`$ 和两个整数增量先提出，它们的总和是 $`F_0`$。两个完整尾项之间再得 $`s`$ 分，一个完整尾项对最后一项再得

```math
\lfloor s r+\Delta r+L(1+\sigma c/z^2)\rfloor=\lfloor s r\rfloor,
```

最后一步用 $`\{sr\}=\xi`$ 和 (7)。故实得

```math
F_0+s\binom{m_*}2+m_*\lfloor s r\rfloor
=F_0+C_*+\tfrac s2 r(1-r)-m_*\xi .
\tag{9}
```

这给出了第一个构造。要知道它能改进多少，需要控制所有其他尾项。

## 4　为什么几乎所有整数偏移都相同

以下取任一最优向量，使用它在 (6) 给出的候选。记

```math
Y_i=\sigma p_i/c,\qquad \sum Y_i=Q,\quad
\sum Y_i^2\ll P^{26},\quad \sum|Y_i|\ll P^{26}.
```

对任意两点有

```math
x_i x_j-a=d+p_i+p_j+(s+\Delta)Y_iY_j+\eta_{ij},
\qquad |\eta_{ij}|\ll |v_i|+|v_j|.
```

此处用了 $`|p_i|/z^2\ll1`$。若至少一点不在 $`J`$ 中，最后两项的和向下取整至多为 0。在 $`J`$ 内则有

```math
\sum_{i<j,\ i,j\in J}|\eta_{ij}|\ll P^8,\qquad
\sum_{i<j,\ i,j\in J}\|(s+\Delta)Y_iY_j\|\ll P^{28}.
\tag{10}
```

第二式由 $`R\ll P^{28}`$ 得到。为简洁，以下群和只在 $`J`$ 内计算。

### 4.1　有理比例的强制性

从 (4) 取一个含 $`\gg P^{26}`$ 项的参考群，群内 $`Y_i`$ 都等于同一个 $`\pm\gamma`$。令

```math
e_i=\|\gamma(s+\Delta)Y_i\|.
```

由 (10) 对参考群求和得 $`\sum e_i\ll P^2`$。取一个充分小的固定常数 $`\epsilon>0`$，把 $`J`$ 分成四部分。

* $`B_3`$ 是 $`|Y_i|>P^{1/2}`$ 的点。
* 在其余点中，$`B_1`$ 是 $`e_i>\epsilon P^{-22}`$ 的点。
* 对仍余下的点，取 $`j_i`$ 为 $`\gamma(s+\Delta)Y_i`$ 的最近整数。若 $`s_*\nmid j_i^2`$，归入 $`B_2`$。
* 剩下的集合记为 $`G`$。记 $`B=B_1\cup B_2\cup B_3`$。

参考群在 $`G`$ 中，因为对应的 $`j_i=\pm s_*`$。对 $`B_2\cup G`$ 中的任意两点有

```math
(s+\Delta)Y_iY_l
=\frac{j_i j_l}{s_*}+O(P^{-21}).
```

事实上分子两因子的误差均为 $`O(P^{-22})`$，除去分母后系数是 $`O(P^{1/2})`$，把分母 $`\gamma^2(s+\Delta)`$ 换成 $`s_*`$ 的误差是 $`O(P\Delta)`$。对 $`B_2`$ 中每点选一个素数 $`q\mid s_*`$，使 $`2v_q(j_i)<v_q(s_*)`$。选到同一素数的两点满足 $`s_*\nmid j_i j_l`$，故在 (10) 中贡献 $`\gg P^{-2}`$。素数种类至多 $`O(\log P)`$，于是

```math
|B_2|\ll P^{15}\sqrt{\log P}.\tag{11}
```

对 $`i\in G`$，由 $`s_*\mid j_i^2`$，分数 $`j_i/s_*`$ 的既约分母整除 $`k_*`$。又

```math
\left|\sigma p_i-\frac{p j_i}{s_*}\right|
\ll \frac p{s_*}\big(\epsilon P^{-22}+\gamma\Delta |Y_i|\big)
\ll \epsilon+P^{-3/2}.
```

因为 $`k_*`$ 已有固定上界，选 $`\epsilon`$ 足够小，右侧小于 $`1/k_*`$。左侧只可能是 0。由 $`p=\gamma c,\ k_*=\gamma k,\ \gcd(c,k)=1`$，可知 **$`Y_i`$ 是整数**。特别地，$`G`$ 中任意两点的额外得分至多为 $`s Y_iY_l`$，因为 $`\Delta|Y_iY_l|+|\eta_{il}|<1`$。这个结论容许两项异号。

### 4.2　第一轮计数

定义额外得分 $`C=F-F_0`$。对含有 $`B`$ 中一点的边，先用未取整值作上界，再扣去该边的余数。对 $`B_1`$ 与参考群之间的边，余数至少为 $`e_i-|\eta_{ij}|`$，故这部分能扣去至少常数乘 $`P^4|B_1|`$ 再减 $`O(P^8)`$。把 $`G`$ 内的上界一起相加，得

```math
C\le C_*-\frac s2\sum_{i\in J}(Y_i^2-Y_i)
+O\left(P^2\sum_B|Y_i|+P^8\right)-c_0P^4|B_1|.
\tag{12}
```

这里 $`c_0>0`$，误差中的线性项来自 $`\Delta\sum_J|Y_i|\ll P^2`$。因 $`s\asymp P^2`$，对 $`B`$ 中每点都可以用二次项吸收所有线性项，保留负的常数乘 $`P^2Y_i^2`$，代价至多为 $`O(P^2)`$。对 $`B_3`$ 完全不需代价，对 $`B_1`$ 的代价被末项吸收。用 (11) 和最优性给出的 $`C\ge C_*-O(P^{26})`$，得到

```math
\sum_G(Y_i^2-Y_i)+\sum_B Y_i^2\ll P^{24},
\qquad |B_1|\ll P^{22}.
\tag{13}
```

$`G`$ 中的非零整数除 1 外，均有 $`Y_i^2-Y_i\gg1+Y_i^2`$。因此参考群本身只能取 $`Y_i=1`$，特别有 $`\gamma=1`$，其方向也是正确的。令 $`M=\{i\in G:Y_i=1\}`$，$`m=|M|`$。由 (13) 及 $`|B_3|\ll P^{23}`$ 得

```math
\sum_B|Y_i|\ll P^{23.5},\quad
\sum_{G\setminus M}|Y_i|\ll P^{24},\quad
m=Q+O(P^{24})\asymp P^{26}.
\tag{14}
```

## 5　逐行取整把例外数再压低两个幂次

对 $`i\in M`$ 定义整数

```math
D_i=\left\lfloor s\sum_{j\in B}Y_j\right\rfloor
-\sum_{j\in B}\lfloor(s+\Delta)Y_j+\eta_{ij}\rfloor,\qquad
e_i'=\sum_{j\in B}|\eta_{ij}|.
```

因 $`G`$ 中全是整数，$`s\sum_B Y_j`$ 的分数部分恰为 $`\xi`$。又由 (14) 得 $`\Delta\sum_B|Y_j|=o(1)`$。用 $`\sum\lfloor u_j\rfloor\le\lfloor\sum u_j\rfloor`$ 和 (7)，只要 $`e_i'`$ 小于固定的充分小常数，就有 $`D_i\ge0`$。其余行的负部为 $`O(e_i')`$，故

```math
\sum_M (D_i)_-\ll P^8,\qquad u_-=\max(0,-u).
```

重新求和。$`M`$ 与 $`B`$ 间的总得分现在精确地扣去 $`m\xi+\sum_M D_i`$。除 $`G`$ 内部外，尚未处理的边均在 $`J\setminus M`$ 内，涉及 $`\Delta`$ 的误差至多为常数乘 $`\Delta(\sum_{J\setminus M}|Y_i|)^2`$。由 (14) 得

```math
C\le C_*-\frac s2\sum_{i\in J}(Y_i^2-Y_i)
-m\xi-\sum_M D_i+O(P^{24}).
\tag{15}
```

由 (9)，$`C\ge C_*-m_*\xi`$。因为 $`m-m_*=O(P^{24})`$，把两式合并，用 $`|B_1|+|B_2|\ll P^{22}`$ 吸收这两群的线性项，可得

```math
\sum_G(Y_i^2-Y_i)+\sum_B Y_i^2\ll P^{22},\qquad
\sum_M (D_i)_+\ll P^{24}.
\tag{16}
```

这里 $`u_+=\max(0,u)`$。于是 $`|B_3|\ll P^{21}`$，并有

```math
|J\setminus M|+\sum_{J\setminus M}|Y_i|\ll P^{22},
\qquad m=Q+O(P^{22}).
\tag{17}
```

这就证明了整数偏移的集中性。重用 (15) 的求和，借助 (17)，其误差已可改为 $`O(P^{20}+P^8)`$。忽略不可能节省平方损失的点，便有

```math
C\le C_*-Q\xi+
\frac s2\sum_{\substack{j\in B\\0<Y_j<1}} Y_j(1-Y_j)+O(P^{22}).
\tag{18}
```

特别地，只用 (17) 和 (18) 就知道第一个构造距最优至多 $`O(P^{24})`$。要算出这一层的系数，还需分辨 $`B`$ 中非整数偏移的具体位置。

## 6　较小的分数偏移能节省多少

### 6.1　下界所需的最后一道约束

因为 $`D_i`$ 为整数，(16) 和负部估计表明 $`M`$ 内仅 $`O(P^{24})`$ 行的 $`D_i\ne0`$。而 $`\sum_M e_i'\ll P^8`$，故可选一行 $`D_i=0`$ 且 $`e_i'\ll P^{-18}`$。对这一行取

```math
a_j=\lfloor(s+\Delta)Y_j+\eta_{ij}\rfloor\qquad(j\in B).
```

此时有精确等式及其推论

```math
\sum_{j\in B}(sY_j-a_j)=\xi,\qquad
\sum_{j\in B}|sY_j-a_j|\le \xi+O(P^{-2}).
\tag{19}
```

第二式因负部总和至多为 $`\Delta\sum_B |Y_j|+e_i'\ll P^{-2}`$。这里把几乎所有完整尾项对剩余项的取整约束，化成一份总量为 $`\xi`$ 的预算。

只考虑 (18) 求和中的点。以下依次略去对该式影响不超过 $`O(P^{22})`$ 的项。

1. 若 $`|sY_j-a_j|>1/(10s)`$，由 (19) 仅有 $`O(s)`$ 项。每项对式 (18) 至多贡献 $`O(s)`$。
2. 对余下的点，$`0\le a_j\le s`$。若 $`s\nmid a_j^2`$，按第 4 节同样的素因子方法分组。同组两项满足 $`s\nmid a_j a_l`$，而 $`|(s+\Delta)Y_jY_l-a_ja_l/s|\le1/(5s)+\Delta`$。由 (10)，这类点至多 $`O(P^{15}\sqrt{\log P})`$ 项。
3. 现在有 $`a_j/s=t_j`$，其中 $`t_j\in\{0,1/k,\ldots,1\}`$。若 $`Y_j<t_j`$，由于 $`cY_j`$ 是整数，有 $`s(t_j-Y_j)\ge s/(kc)\gg P^{-22}`$。根据 $`a_j`$ 的定义，这需要 $`|\eta_{ij}|\gg P^{-22}`$，而 $`e_i'\ll P^{-18}`$，故这类点至多 $`O(P^4)`$ 项。若 $`t_j=0`$，则 $`sY_j(1-Y_j)\le sY_j`$，由 (19) 这些项的总贡献为 $`O(1)`$。

剩下的 $`t_j`$ 都是严格介于 0 和 1 的 $`1/k`$ 倍数。因 $`\gcd(c,k)=1`$，有 $`r_j=\lceil ct_j\rceil-ct_j\ge1/k`$。并且 $`Y_j\ge t_j+r_j/c`$。由 (19) 得

```math
\sum_j\frac{s r_j}{c}\le\sum_j s(Y_j-t_j)\le\xi+O(P^{-2}).
```

在 $`[0,1]`$ 上，函数 $`y(1-y)`$ 的利普希茨常数为 1。故

```math
\sum_j sY_j(1-Y_j)
\le\sum_j s t_j(1-t_j)+O(1)
\le c\,\rho(c,k)(\xi+O(P^{-2}))+O(1).
```

若 $`k=1`$，这里的求和为空。由于 $`c\ll P^{24}`$ 且 $`\rho(c,k)\le k/4\ll1`$，由 (18) 得到

```math
F\le F_0+C_*-Q\xi+\frac{c\xi}2\rho(c,k)+O(P^{22}).
\tag{20}
```

### 6.2　第三群构造

给定任一典型候选。$`k=1`$ 时直接用 (9)。否则取使 $`\rho(c,k)`$ 达到最大值的 $`w=j/k`$。记

```math
c'=\lceil cw\rceil,\quad r'=c'-cw,\quad
l=\left\lfloor\frac{\xi c}{s r'}\right\rfloor,\quad
m'=\left\lfloor\frac{|T|-l c'}c\right\rfloor,\quad
r''=\frac{|T|-l c'-m' c}c .
```

有 $`l\asymp P^{22}`$，$`m'=Q+O(P^{22})`$，$`0\le r''<1`$。从 $`n`$ 个 $`z`$ 开始，分别把 $`m'`$ 项与 $`l`$ 项改成 $`z+\sigma c/z`$ 和 $`z+\sigma c'/z`$。最后一项取 $`z+(\sigma c r''+L)/z`$。总和为 $`t`$，所有项均大于 $`z/2`$。

扣去 $`F_0`$ 后的各类额外得分有以下下界。

* 两个完整尾项至少得 $`s`$。完整尾项与第三群的一项至少得 $`sw`$，第三群内部至少得 $`sw^2`$。这三个量都是整数。
* 对末项，前两类分别至少得 $`\lfloor s r''\rfloor`$ 和 $`\lfloor s w r''\rfloor`$。含有 $`L`$ 的附加量非负，因为 $`1+\sigma c/z^2`$ 和 $`1+\sigma c'/z^2`$ 都为正。

令 $`v=c'/c=w+r'/c`$。若把两类尾项与末项分别视为大小 $`1,v,r''`$ 的数，以 $`s`$ 倍的两两乘积相加，得到

```math
C_*+\frac{s}2\left(l v(1-v)+r''(1-r'')\right).
```

与上述实际得分下界比较，对每个完整尾项，与第三群和末项相接的边一共只少

```math
l s(v-w)+\{s r''\}=\xi .
```

这是因为 $`sQ=s m'+l s w+l s r'/c+s r''`$，且 $`0\le l s r'/c\le\xi`$。第三群内部少去的总量为 $`O(l^2 s/c)=O(P^{22})`$，第三群与末项之间的损失为 $`O(l)`$。又

```math
s l v(1-v)=c\xi\,\rho(c,k)+O(P^2).
```

这些下界也足以确定构造的实际得分。完整尾项、第三群内部和两群之间的乘积在提出整数部分后的剩余量均为 $`O(s/c+\Delta)=o(1)`$ 且非负。完整尾项对末项有 $`\{s r''\}=\xi-l s r'/c<s r'/c=o(1)`$，加入 $`\Delta r''+L(1+\sigma c/z^2)`$ 后仍小于 1。只有第三群对末项的边可能多得一分，至多影响 $`O(l)`$。因此该构造的得分为

```math
F_0+C_*-Q\xi+\frac{c\xi}2\rho(c,k)+O(P^{22}).\tag{21}
```

## 7　完成变分公式

对任一最优向量诱导的候选，(8)、(20) 给出

```math
E_N\ge\mathcal E_0+Q\xi-\frac{c\xi}2\rho(c,k)-O(P^{22}).
```

对 $`\mathcal C`$ 中的每个候选，(8)、(21) 给出反向上界。特别地，由式 (9) 的第一个构造，$`E_N\le M_0+O(P^{26})`$。合并可知每个最优向量诱导的候选都满足 $`\mathcal E_0\le M_0+O(P^{26})`$，充分大时确在 $`\mathcal C`$ 内。于是得到 (2)，并由[无理扣减稿](irrational.md)的下尾估计得到比值收敛。

**搜索上的简化。** 只想知道 $`E_N`$ 的相对渐近值时，可先枚举相位 $`\{tz-na\}`$ 小的 $`(d,n)`$ 和 $`\theta_s`$ 小的 $`s`$，再做两表配对。窗口 (5) 以任意预先给定的高概率覆盖真最优候选。这里证明了变分近似和有效候选数的概率界，尚未确定这些候选组成的随机点集有无唯一极限分布。
