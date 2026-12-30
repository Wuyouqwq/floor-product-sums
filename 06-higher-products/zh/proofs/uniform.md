# 有理扣减在实参数上的最坏误差

固定既约正分数 $`a=p/q`$，令 $`X=N^{1/3}`$、$`t=N\sqrt{2aN}`$。对任意实数 $`N>0`$，记

```math
E(N)=\frac a2N(N-1)(2N-1)-
\max_{\substack{n\ge1,\ x_i\ge0\\ \sum_i x_i=t}}
\sum_{i<j}\max(0,\lfloor x_ix_j-a\rfloor).
```

下文证明，对一切充分大的 $`Z`$，

```math
\boxed{\quad Z^{2/3}(\log Z)^{1/3}
\ \ll_a\ \sup_{Z\le N\le2Z} E(N)
\ \ll_a\ Z^{3/4}.\quad} \tag{U}
```

尤其是 $`a=1/2`$ 时，实数行的 $`E(N)/N^{2/3}`$ 无界，而[整数行](../half.md)的上极限有限。下界构造甚至可以取 $`N`$ 趋近整数，偏移量为 $`\asymp_a(\log Z/Z)^{1/3}`$。

在整数右侧的窄区间内，两端的量级可以匹配。存在 $`\kappa_a>0`$，使得对 $`1\le H\le\kappa_a(\log Z)^{1/3}`$ 一致有

```math
\boxed{\quad
\sup_{\substack{Z\le N\le 2Z\\ H/3\le N^{1/3}\{N\}\le H}}
 E(N)\asymp_a H Z^{2/3}.\quad} \tag{L}
```

## 1　只需研究一个带方向的分数部分

记 $`r=qd+p-2pN`$，$`P_N(d)=qt\sqrt{d+a}`$，

```math
M(N)=\min_{d\in\mathbb Z_{\ge1}}
\left(\frac{3r^2}{32pq}+\frac Nq\{P_N(d)\}\right).
```

由[结构引理及一维化](../rigidity.md)的式 (1)，

```math
E=M+O_a\left(\sqrt N+M^{3/2}/\sqrt N\right).
```

以下直接证明 (U) 中 $`M`$ 的上下界。统一上界 $`M\ll_a N^{3/4}`$ 还会推出 $`E=M+O_a(N^{5/8})`$，这项误差小于 $`N^{2/3}`$。

我们反复使用

```math
\begin{aligned}
P_N(d)&=2pN^2\sqrt{1+\frac r{2pN}}\\
&=2pN^2+\frac{Nr}2-\frac{r^2}{16p}
+\frac{r^3}{64p^2N}+O_a(r^4/N^2),\qquad |r|\le pN .
\end{aligned} \tag{1}
```

## 2　统一上界。先挑余数类，再调三次项

取 $`d_0`$ 使 $`|qd_0+p-2pN|\le q/2`$，令 $`d=d_0+16pj`$。在 $`|j|\le 3X`$ 上，二次项中 $`j^2`$ 的系数为整数，三次项中低次项的总量为 $`O_a(X^{-1})`$。故存在实数 $`\alpha,\beta`$ 使

```math
P_N(d)\equiv \beta+\alpha j+\lambda j^3/X^3+O_a(X^{-1})
\pmod1,\qquad \lambda=64pq^3.
```

由抽屉原理并约分，取互素整数 $`b,l`$ 使

```math
1\le l\le X^{3/4},\qquad |l\alpha-b|\le 2X^{-3/4}.
```

设 $`h=X/l^{1/3}`$，则 $`l\le h`$。令

```math
G(u)=(\alpha-b/l)u+\lambda u^3/X^3.
```

由 $`G(2h)-2G(h)=6\lambda/l`$ 和奇对称性，$`G([-2h,2h])`$ 包含 $`[-1/l,1/l]`$。对 $`|u|\le2h`$，若 $`|j-u|\le l/2`$，则

```math
|G(j)-G(u)|\ll_a X^{-3/4}+lh^2/X^3
=X^{-3/4}+l^{1/3}/X\ll_a X^{-3/4}.
```

取固定常数 $`D_a`$ 大到足以控制这一步及展开误差之和，令 $`\tau=2D_aX^{-3/4}`$。因 $`b,l`$ 互素，先选 $`j_0\bmod l`$ 及整数 $`k`$ 使
$`|k+\tau-\beta-bj_0/l|\le1/(2l)`$。再选 $`u\in[-2h,2h]`$ 使 $`G(u)`$ 等于这个带符号的差，取离 $`u`$ 最近的 $`j\equiv j_0\bmod l`$。由上述误差界，

```math
0\le\{P_N(d)\}\le3D_aX^{-3/4}.
```

此时 $`|r|\ll_a X`$，故 $`M\ll_a X^2+X^{9/4}\ll_a N^{3/4}`$。

## 3　下界构造。让每个可能的根都落在整数之间

记 $`\mu=1/(64p^2)`$。取大参数 $`K`$，取常数 $`D=D(a)`$ 充分大，具体下界稍后确定。我们将同时选择
```math
x\in[T,11T/10],\qquad V\in[D,2D],
```
其中 $`\log T\gg_a K^3`$。先取 $`n`$ 为离 $`x^3`$ 最近的偶数，再把 $`\theta`$ 取为满足
```math
3pn\theta\equiv\beta\pmod1,\qquad \beta=\frac1{64p}
```
且离 $`4VK/(3x)`$ 最近的实数。令 $`N=n+\theta`$，则
```math
\theta=\frac{4VK}{3x}+O_a(x^{-3}),\qquad
X=N^{1/3}=x+O(x^{-2}).
```

假定 $`M\le KX^2`$，则存在 $`d`$ 使 $`|r|\le\sqrt{32pq/3}\,\sqrt K X`$ 且 $`\{P_N(d)\}\le qK/X`$。置 $`s=qd+p-2pn\in\mathbb Z`$，$`u=s/x`$。当 $`T`$ 充分大时 $`|u|\le C_0\sqrt K`$，这里 $`C_0=2+\sqrt{32pq/3}`$ 与 $`D`$ 无关。把 $`r=s-2p\theta`$ 代入式 (1)，前三项恰为
```math
2pn^2+\frac{ns}2+3pn\theta+\frac{3p\theta^2}4
+\frac{3\theta s}4-\frac{s^2}{16p}.
```
因为 $`n`$ 为偶数，且 $`(r/X)^3=u^3+O_{a,D}(K^2/x^2)`$，可得
```math
P_N(d)\equiv\beta-\frac{s^2}{16p}+VK u+\mu u^3+O_{a,D}(K^2/x^2)\pmod1.
```
由此有某个整数 $`i`$ 满足
```math
\left|VK u+\mu u^3+\frac{i+1/4}{16p}\right|\le \frac{2qK}{x}. \tag{2}
```
实际的 $`i`$ 还满足 $`i\equiv-s^2\bmod 16p`$，以下放宽到所有整数。

取 $`B=32p(2C_0+\mu C_0^3+1)`$，令
```math
L=\lceil B D K^{3/2}\rceil,\qquad J=\{-L,\ldots,L-1\},\qquad m=|J|=2L .
```
由 (2) 和 $`|u|\le C_0\sqrt K`$ 可知 $`i\in J`$。对每个 $`i\in J`$，用 $`u_i(V)`$ 表示方程
```math
VK u_i+\mu u_i^3+\frac{i+1/4}{16p}=0 \tag{3}
```
的唯一实根。左边对 $`u_i`$ 的导数至少为 $`VK`$，故 (2) 给出
```math
|x u_i(V)-s|\le 2q/V<1/8,
```
最后一步取 $`D>16q`$ 即可。于是，要证 $`M>KX^2`$，只须在上述范围找到 $`x,V`$ 使
```math
\|x u_i(V)\|_{\mathbb R/\mathbb Z}>1/4\quad(i\in J). \tag{4}
```

## 4　三次函数的反函数与整数线性组合

以下证明当 $`\log T\ge A_a m^2`$ 时能同时满足 (4)。关键是让 $`V`$ 在区间内变化，这样就能统一估计所有整数频率，包括那些几乎抵消的频率。

### 4.1　引入一个解析参数

记
```math
R=\frac L{16p},\qquad y_i=\frac{i+1/4}{L},\qquad
z=\frac{\mu R^2}{V^3 K^3},\qquad
\tau=\frac{\mu R^2}{D^3 K^3}.
```
让 $`z`$ 在 $`I=[\tau/8,\tau]`$ 中变化，恰好对应 $`V\in[D,2D]`$。因为 $`\tau\asymp_a 1/D`$，可固定充分大的 $`D=D(a)`$ 使
```math
I\subset[0,\rho],\qquad \rho=1/512,\qquad |I|\gg_a1 .
```
这里 $`D`$ 的选取没有循环，$`B`$ 已经固定并且与 $`D`$ 无关。

对 $`|y|\le1`$，$`z\in I`$，令 $`H_z(y)`$ 为 $`H+zH^3=y`$ 的实根。于是
```math
u_i(V)=-\frac R{VK}H_z(y_i).
```
作为 $`z`$ 的函数，它在 $`|z|<1/16`$ 上有解析展开
```math
H_z(y)=\sum_{j\ge0}(-1)^j b_j y^{2j+1}z^j,\qquad
b_0=1,\qquad b_j=\sum_{r+s+t=j-1}b_rb_sb_t\quad(j\ge1).
```
确实，递推使每个 $`b_j\ge1`$，且部分和 $`S_j=\sum_{v=0}^j b_v16^{-v}`$ 满足
$`S_j\le1+S_{j-1}^3/16\le2`$，最后一步用归纳。故级数收敛且绝对值至多 $`2`$，代入方程即可验证。

### 4.2　低阶系数不可能全部太小

取任意实数向量 $`(a_i)_{i\in J}`$，$`\max_i|a_i|=1`$，置
```math
F(z)=\sum_{i\in J}a_i H_z(y_i).
```
则 $`|F(z)|\le 2m`$ 于 $`|z|<1/16`$。我们证明有绝对常数 $`C`$ 满足
```math
\max_{|z|\le\rho}|F(z)|\ge e^{-Cm}. \tag{5}
```

取 $`|a_h|=1`$，令 $`\lambda_i=y_i^2`$。格点平移 $`1/4`$ 保证这些平方互异，且
```math
\prod_{i\ne h}|\lambda_h-\lambda_i|
=\frac{\prod_{i\ne h}|h-i|\ \prod_{i\ne h}|h+i+1/2|}{L^{2(m-1)}}
\ge \frac{((m-1)!)^2}{(8L^2)^{m-1}}\ge e^{-C_1m}.
```
第一组因子按从小到大排列，第 $`j`$ 个至少为 $`j/2`$。第二组是非零半整数的绝对值，第 $`j`$ 个至少为 $`j/4`$。最后一步用 $`m=2L`$ 和 $`n!\ge(n/e)^n`$。

因此拉格朗日插值多项式 $`Q(v)=\prod_{i\ne h}\frac{v-\lambda_i}{\lambda_h-\lambda_i}`$ 的系数绝对值之和至多 $`e^{C_2m}`$。由
```math
\left|\sum_i a_i y_i Q(\lambda_i)\right|=|y_h|\ge\frac1{4L}
```
知某个 $`0\le j<m`$ 满足 $`|\sum_i a_i y_i^{2j+1}|\ge e^{-C_3m}`$。因 $`b_j\ge1`$，$`F`$ 的第 $`j`$ 阶幂级数系数绝对值也有此下界。用半径 $`\rho`$ 的柯西系数估计，便得 (5)。

### 4.3　解析插值控制小值集合

对 $`0<\varepsilon<1`$，令 $`\delta=|\{z\in I:|F(z)|<\varepsilon\}|`$。我们证明存在绝对常数 $`c>0`$ 使
```math
\frac{\delta}{|I|}\ll_a\varepsilon^{c/m}. \tag{6}
```

设 $`\delta>0`$，取 $`r=\lceil C_4 m\rceil`$，$`C_4`$ 为充分大的绝对常数。在小值集合中可选 $`r`$ 个实点 $`z_1<\cdots<z_r`$，彼此间距至少 $`\delta/(2r)`$，因为每选一点只须排除长度至多 $`\delta/r`$ 的区间。令 $`P`$ 为这些点上 $`F`$ 的次数至多 $`r-1`$ 的插值多项式。在 $`|w|\le\rho`$ 上，由拉格朗日公式
```math
|P(w)|\le\varepsilon\left(\frac{4r\rho}{\delta}\right)^{r-1}
\sum_{j=1}^r \frac1{(j-1)!(r-j)!}
\le \varepsilon(C_5/\delta)^{r-1}.
```

令 $`\omega(v)=\prod_j(v-z_j)`$，沿半径 $`1/32`$ 的圆积分。由留数公式，若 $`w`$ 不在插值点上，
```math
F(w)-P(w)=\frac1{2\pi\mathrm i}\oint_{|v|=1/32}
\frac{F(v)\omega(w)}{(v-w)\omega(v)}\,dv .
```
故 $`|F(w)-P(w)|\le 3m(2/15)^r`$，因为 $`2\rho/(1/32-\rho)=2/15`$。插值点上误差为零。把 $`C_4`$ 取大使此界小于 $`e^{-Cm}/2`$，则由 (5) 得
```math
\varepsilon(C_5/\delta)^{r-1}\ge e^{-Cm}/2.
```
解出 $`\delta`$，再用 $`r\asymp m`$、$`|I|\gg_a1`$ 即得 (6)。

## 5　平均所有频率，返回给定区间

让 $`x,z`$ 独立均匀分布于 $`[T,11T/10]`$ 和 $`I`$，由 $`z`$ 确定 $`V`$。对每个非零整数向量 $`\mathbf k=(k_i)_{i\in J}`$，取 $`a_i=k_i/\|\mathbf k\|_\infty`$。则
```math
\left|\sum_i k_i u_i(V)\right|
=\frac R{VK}\|\mathbf k\|_\infty |F(z)|\gg_a \sqrt K\, |F(z)|.
```
当 $`|F(z)|\ge T^{-1/2}`$ 时，先对 $`x`$ 积分。其余部分用 (6)。记 $`e(v)=\exp(2\pi\mathrm i v)`$，得到对所有 $`\mathbf k\ne0`$ 一致的界
```math
\left|\mathbb E\,e\left(x\sum_i k_i u_i(V)\right)\right|
\ll_a T^{-1/2}+T^{-c/(2m)}<\tfrac12\,4^{-m},
```
最后一步只须 $`\log T\ge A_a m^2`$ 且 $`A_a`$ 充分大。

圆上的函数 $`\psi(v)=(1-4\|v\|_{\mathbb R/\mathbb Z})_+`$ 是长 $`1/4`$ 的对称区间指示函数自卷积后乘以 $`4`$。故其傅里叶系数非负，常数项为 $`1/4`$，系数之和为 $`\psi(0)=1`$。逐项积分并用以上频率界，得
```math
\mathbb E\prod_{i\in J}\psi\left(xu_i(V)-\tfrac12\right)
\ge 4^{-m}-\tfrac12\,4^{-m}>0.
```
乘积取正值就给出 (4)，于是按第 3 节选择的 $`N`$ 满足 $`M>KX^2`$。

最后令 $`T=(5Z/4)^{1/3}`$，$`K=\kappa_a(\log Z)^{1/3}`$。由于 $`m\asymp_a K^{3/2}`$，固定充分小的 $`\kappa_a>0`$ 就有 $`\log T\ge A_a m^2`$。由 $`x\in[T,11T/10]`$ 及 $`N=x^3+O(1)`$ 得 $`Z\le N\le2Z`$。再用 $`E=M+O_a(N^{5/8})`$ 便得 (U)。

## 6　整数右侧的局部最坏误差

为证 (L) 的上界，注意第 2 节的线性系数可取
```math
\alpha=8pqN-2q(qd_0+p-2pN)\equiv12pq\{N\}\pmod1 .
```
因而可直接取 $`l=1`$ 并使 $`|\alpha-b|\le 12pq H/X`$。第 2 节的奇函数仍覆盖 $`[-1,1]`$，在 $`|j|\le3X`$ 内取最近整数的误差为 $`O_a(H/X)`$。同样把目标水平抬高这一误差的两倍，就得到 $`M\ll_a HX^2`$。

下界先看 $`H`$ 充分大的情形。取 $`K=H/(3D)`$，沿用第 3 至第 5 节的构造，仍有 $`\log T\ge A_a m^2`$，且
```math
X\{N\}=\frac{4V}{9D}H+o(1)\in[H/3,H].
```
因此 $`M>KX^2\gg_a HX^2`$。

剩下 $`1\le H\le H_0(a)`$ 的有界范围。取 $`x=T`$，按第 3 节选 $`n,\theta`$，在选择 $`\theta`$ 时把 $`VK`$ 换成 $`H/2`$，仍保留 $`3pn\theta\equiv 1/(64p)\pmod1`$。这样 $`X\{N\}=2H/3+o(1)`$。若 $`M\le bX^2`$，其中 $`0<b\le1`$ 为待选的小常数，则对应的 $`u`$ 满足 $`|u|\ll_a\sqrt b+o(1)`$，而同样的展开给出
```math
\left|\frac H2 u+\mu u^3+\frac{i+1/4}{16p}\right|=o(1)
```
对某个整数 $`i`$ 成立。但 $`|(i+1/4)/(16p)|\ge1/(64p)`$，故取 $`b=b(a)`$ 充分小即得矛盾。最后用第 1 节的统一误差估计就得到 (L)。

**有理中心的两侧。** 固定有理数 $`\gamma=b/c`$，$`c>0`$，并固定 $`\sigma\in\{1,-1\}`$。把 (L) 的偏移条件改成 $`N=n+\gamma+\theta`$，$`n\in\mathbb Z`$，$`H/3\le\sigma X\theta\le H`$，结论仍成立，常数可依赖 $`a,\gamma`$。上界取 $`b'/l=12pq\gamma`$ 的既约表示，沿用第 2 节，步长 $`l`$ 为常数。

下界仍选偶数 $`n`$，令 $`A=16pc`$，$`u=(s-2p\gamma)/x`$。把 $`\theta`$ 取为离 $`4\sigma VK/(3x)`$ 最近且满足
```math
3pn(\gamma+\theta)+3p(\gamma+\theta)^2/4+3p\gamma\theta/2
\equiv 1/(4A)\pmod1
```
的实数，因左侧导数为 $`3pn+O_{a,\gamma}(1)`$，微调量为 $`O_{a,\gamma}(x^{-3})`$。余下的定相位 $`3\gamma s/4-s^2/(16p)`$ 属于 $`A^{-1}\mathbb Z`$。式 (2)、(3) 中把 $`16p`$ 换成 $`A`$，把 $`VK`$ 换成 $`\sigma VK`$，并令 $`R=L/A`$、$`z=\sigma\mu R^2/(V^3 K^3)`$、$`u_i=-\sigma R H_z(y_i)/(VK)`$。式 (4) 的左端改为 $`\|xu_i+2p\gamma\|`$，固定平移不影响傅里叶估计。

为处理负号，先将 $`B`$ 按 $`A`$ 放大，以便式 (2) 仍推出 $`|i|<L`$，再取 $`D`$ 充分大。由 $`|H_z(y_i)|\le2`$ 可知 $`|u_i|\ll_{a,\gamma}\sqrt K`$，这里的常数与 $`D`$ 无关。在包含 $`u`$ 和 $`u_i`$ 的这段范围内，$`|\sigma VK+3\mu u^2|\ge VK/2`$。因此只用小根的解析分支即可，式 (4) 仍能排除 (2)。第 4 节的插值估计对 $`I`$ 换成 $`-I`$ 同样有效。有界 $`H`$ 时按第 6 节把 $`VK`$ 换为 $`H/2`$ 即可。

## 7　整数右侧的精确最坏常数

若 $`H=H(Z)\to\infty`$ 且 $`H^3=o(\log Z)`$，则 (L) 的首项常数可由有限个余数类直接算出。记
```math
P=\operatorname{lcm}(2,q),\qquad Q=\operatorname{lcm}(8p,q).
```
对 $`n\bmod P`$ 和 $`c\bmod16p`$，在周长 $`Q`$ 的圆上标记
```math
\mathcal A_{n,c}=\{s\bmod Q:s\equiv p-2pn\pmod q,\quad
8pns-s^2\equiv c\pmod{16p}\}.
```
对非空的标记集，令 $`G_{n,c}`$ 为最长相邻间距，只有一个标记时取 $`Q`$。记
```math
G_n=\min_{c:\mathcal A_{n,c}\ne\varnothing}G_{n,c},
\qquad G_*=\max_{n\bmod P}G_n .
```
则
```math
\boxed{\displaystyle
\lim_{Z\to\infty}
\sup_{\substack{Z\le N\le2Z\\ H/3\le N^{1/3}\{N\}\le H}}
\frac{E(N)}{HN^{2/3}}=\frac{3G_*}{4q}.} \tag{7}
```
例如，$`a=1/2`$ 时两组奇数的间距都是 $`2,6`$，故右边为 $`9/4`$。一般地，若 $`p=1`$ 且 $`q`$ 为偶数，所有非空标记集的最大间距相同。当 $`q`$ 模 $`4`$ 为 $`2`$ 时，四个相距 $`q`$ 的奇数候选点中有相邻两点命中，故 $`G_*=3q`$。当 $`q`$ 模 $`8`$ 为 $`4`$ 时，两个候选点中只有一点命中，$`G_*=2q`$。当 $`8\mid q`$ 时，$`G_*=q`$。三类常数依次为 $`9/4,3/2,3/4`$。

**上界。** 令 $`n=\lfloor N\rfloor`$、$`\theta=\{N\}`$、$`h=X\theta`$。仍写 $`s=qd+p-2pn`$。若 $`s\bmod Q\in\mathcal A_{n,c}`$ 且 $`|s|\ll_a\sqrt H X`$，由 (1) 得
```math
P_N(d)\equiv 3pn\theta+3p\theta^2/4+\frac c{16p}
+\frac{3h}4\,\frac sX+\mu(s/X)^3+O_a(H^2/X^2)\pmod1.
```
取 $`G_{n,c}=G_n`$ 的一类。先把 $`s/X`$ 看成连续变量 $`u`$，令上式的主项等于某个整数加 $`\Delta`$，其中 $`\Delta`$ 是展开误差上界的两倍。选离 $`u=0`$ 处主项最近的目标值，可使 $`|u|\le2/(3h)`$，因为主项的导数至少是 $`3h/4`$。从 $`Xu`$ 向右取第一个允许的 $`s`$，距离至多为 $`G_n`$，相位变化至多为 $`(3h/4+O_a(h^{-2}))G_n/X`$。分数部分从上方接近零，故
```math
M\le \frac{3hG_n}{4q}X^2+O_a(X^2/h^2+XH^2).
```
由 $`h\in[H/3,H]`$ 即得上界。

**解析估计的延伸。** 下界需要第 4 节的 (6) 在任意固定有界正区间上成立。具体地，设 $`I\subset[0,B_1]`$，$`|I|\ge b_1>0`$。则 (6) 对 $`H_z(y)`$ 的唯一实根仍成立，其中隐含常数和指数中的 $`c>0`$ 可依赖 $`B_1,b_1`$。

为证明这一点，对实数 $`t\in[0,B_1]`$、$`|y|\le1`$，实根 $`v`$ 满足 $`|v|\le1`$、$`1+3tv^2\ge1`$。由解析隐函数定理和紧致性，有固定的 $`\eta>0`$，使每个 $`H_z(y)`$ 在 $`|z-t|\le 32\eta`$ 内可解析延拓且绝对值不超过 $`2`$。各圆盘在实轴上的共同部分取同一实根，故这些延拓相容。取 $`\eta\le1/512`$。第 4.2 节在半径 $`\eta`$ 上仍给出 (5)，常数可依赖 $`\eta`$。若从中心 $`t`$ 移到距离不超过 $`\eta`$ 的相邻中心 $`t'`$，原来半径 $`\eta`$ 的圆盘包含于新中心半径 $`2\eta`$ 的圆盘。以 $`M_{t'}(s)`$ 记新中心半径 $`s`$ 上的最大模，三圆定理给出
```math
M_{t'}(\eta)\ge M_{t'}(2\eta)^2/M_{t'}(4\eta)\ge M_t(\eta)^2/(2m).
```
从 $`0`$ 移至任意 $`t\in[0,B_1]`$ 只需有界步数，故 $`M_t(\eta)\ge e^{-C_{B_1}m}`$。用有界多个半径 $`\eta`$ 的区间盖住 $`I`$，在每段内用第 4.3 节的插值论证，外圆半径换成 $`16\eta`$，仍得到 (6)。

**同时实现长间距。** 固定 $`0<\epsilon<1/10`$，取 $`G_{n_*}=G_*`$ 的余类。让 $`x\in[T,11T/10]`$，$`T=(5Z/4)^{1/3}`$，并令
```math
\tfrac34(1-2\epsilon)\le V\le\tfrac34(1-\epsilon).
```
取离 $`x^3`$ 最近的 $`n\equiv n_*\pmod P`$，再按第 3 节的方法选择 $`\theta`$，把 $`K`$ 换成 $`H`$。则 $`N=n+\theta`$ 在指定范围内，且 $`h=X\theta=4VH/3+o(1)`$。

只须讨论 $`M\le(1+3G_*/(4q))HX^2`$ 的情形。此时最小点满足 $`|s|\ll_a\sqrt H x`$。保留第 3 节的余数条件，令 $`\delta=\{P_N(d)\}`$。由于 $`ns/2-s^2/(16p)\equiv c/(16p)`$，存在 $`i\equiv c\pmod{16p}`$ 使
```math
\delta=VH(s/x)+\mu(s/x)^3+\frac{i+1/4}{16p}
 +O_a(H^2/x^2),\qquad s\bmod Q\in\mathcal A_{n_*,c}.
```
可选 $`L=\lceil C_a H^{3/2}\rceil`$ 保证 $`i\in J=\{-L,\ldots,L-1\}`$。以 $`u_i`$ 记对应的实根，满足 $`VHu_i+\mu u_i^3+(i+1/4)/(16p)=0`$。由 $`\delta\ge0`$ 及导数下界，
```math
s-xu_i\ge -C'_a H/x .
```

对 $`J`$ 中每个 $`i`$，若对应的 $`\mathcal A_{n_*,c}`$ 非空，在其最长间距上选定左端点 $`\ell_i`$，并要求
```math
xu_i\bmod Q\in(\ell_i+\epsilon,\ \ell_i+2\epsilon)\pmod Q. \tag{8}
```
若无对应标记，则任选同样长度的开弧。这些要求可同时满足。事实上，取 $`R=L/(16p)`$、$`z=\mu R^2/(V^3 H^3)`$，让 $`z`$ 在所给 $`V`$ 对应的区间上均匀变化。这个区间有仅依赖 $`a,\epsilon`$ 的长度下界和位置上界，前述延伸的 (6) 可用。第 5 节的频率估计对 $`xu_i/Q`$ 仍为 $`O_{a,\epsilon}(T^{-1/2}+T^{-c_{a,\epsilon}/(2m)})`$。对每个归一化的目标弧使用中心在弧中点、顶高为 $`1`$、底宽为 $`\epsilon/Q`$ 的三角形帐篷函数，常数项为 $`\epsilon/(2Q)`$，傅里叶系数绝对值之和为 $`1`$。因为 $`m^2\asymp_a H^3=o(\log T)`$，上述频率界为 $`o((\epsilon/(2Q))^m)`$。于是这些函数的乘积期望为正，证明了 (8)。

现在，左端点离 $`xu_i`$ 至少 $`\epsilon`$，故 $`s-xu_i\ge -C'_a H/x`$ 强制 $`s`$ 在右端点或更右侧。因此 $`s-xu_i\ge G_*-2\epsilon`$，由导数下界再次得到
```math
\delta\ge VH(G_*-2\epsilon)/x-O_a(H^2/x^2).
```
故 $`M/(HX^2)\ge \frac{3}{4q}(1-2\epsilon)(G_*-2\epsilon)-o(1)`$。先让 $`Z\to\infty`$，再令 $`\epsilon\downarrow0`$，由第 1 节的统一误差估计即得 (7)。

超过上述偏移范围后，统一最坏情形的幂指数是否等于 $`2/3`$ 仍待研究。
