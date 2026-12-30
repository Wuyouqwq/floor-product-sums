# 三阶第一支的四个常数与整数平台的完整分布

沿用[三阶余项表](triple.md)的第一支 $`q=1`$。对任意有限尾部 $`y_i=v_i+e_i`$，记 $`v_i=\lfloor y_i\rfloor`$，$`V=\sum v_i`$，$`E=\sum e_i`$。令
```math
 D=\sum_{i<j}\lfloor y_i y_j\rfloor,\quad
 C=\sum_{i<j<k}\lfloor y_i y_j y_k\rfloor,\quad
 \Delta=D-\binom V2,\qquad R=C-\binom V3-V\Delta .
```
给定 $`0\le p<9/10`$，只要求 $`E\le p`$。先最大化 $`\Delta`$，再最大化 $`R`$。写
```math
 A=3(\sqrt[3]2-1),\qquad B=13/\sqrt5-5,\qquad
 G=2\sqrt2-2 .
```
它们约为 $`0.779763,\ 0.813777,\ 0.828427`$。

## 1. 结果

| $`p`$ | 最大 $`\Delta`$ | 在此增量下的最大 $`R`$ | 可用尾部 |
|---|---:|---:|---|
| $`[0,A)`$ | 0 | 0 | 空 |
| $`[A,B)`$ | 0 | 1 | 三个 $`\sqrt[3]2`$ |
| $`[B,G)`$ | 1 | $`-9`$ | $`(3/\sqrt5,\sqrt5,\sqrt5)`$ |
| $`[G,9/10)`$ | 1 | $`-2`$ | 两个 $`\sqrt2`$ |

因此给定 $`t=n+p`$、$`n=\lfloor t\rfloor`$，第一支的精确候选为 $`\binom n3+n\Delta+R`$，还需与另外五支比较。上述尾部的比较定理本身没有对 $`n`$ 作渐近假设。作为全局六支归约的一部分使用时，仍只主张对充分大的 $`t`$ 成立。

二次增量列来自[原项目关于主项 1 的定理](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-1-or-2.md)，四个见证直接代入即可。本稿证明常数列的上界。证明包含两个有限整数检查，第 5 节列出全部复核代码。

## 2. 保留一个最大项，再排除所有整数部分至少为 3 的情形

设 $`\Delta=h`$ 已达到最大，故 $`h=0`$ 时 $`E<B<0.814`$，$`h=1`$ 时 $`E<0.9`$。令
```math
 T_i=\binom{v_i}2,\qquad d_{ij}=\lfloor y_i y_j\rfloor-v_i v_j,
 \qquad d_i=\sum_{j\ne i}d_{ij}.
```
于是 $`h=\sum_{i<j}d_{ij}-\sum_i T_i`$。删除一个坐标不会提高增量，故每个 $`d_i\ge T_i`$。

若有 $`m=\max v_i\ge3`$，重复删除 $`d_i=T_i`$ 的点，始终保留至少一个整数部分为 $`m`$ 的点。这个操作只要求保持 $`\Delta`$。删到最后，除至多一个整数部分为 $`m`$ 的点外，每点都满足 $`d_i\ge T_i+1`$。如果有多个最大项，则它们全部满足严格不等式。下文将证明连这样的向量都不存在，所以不需要在这一步控制 $`R`$。

设 $`P=0.814`$ 或 $`0.9`$ 为相应的严格预算上界，$`n_b`$ 为整数部分 $`b`$ 的重数。所有整数部分为零的点必须有正进位，故各自 $`e_i>1/(m+1)`$，有 $`n_0<P(m+1)`$。对每个 $`b\ge1`$，若该类全部满足严格条件，则有
```math
 n_b<P\max(m,2b)+P^2/K,\qquad K=1+\binom b2. \tag{1}
```
这与原项目的重数估计相同。为便于核对，取该类最小小数部分 $`u`$，从其邻点选出共 $`K`$ 单位的进位。每个被选邻点 $`j`$ 提供 $`c_j\ge1`$ 单位，故 $`(b+u)e_j\ge c_j-u v_j`$。若所选邻点中有 $`a`$ 个同类，则
```math
 P>(n_b-a)u+\frac{K-u\sum_{j\text{ 被选}}v_j}{b+u}.
```
由 $`K>bP`$ 得 $`u>0`$。展开并用 $`n_bu<P`$，即得
```math
 K n_b/P<P+\sum_{j\text{ 被选}}v_j+ab\le P+K\max(m,2b).
```
对 $`b=m`$，程序先放入一个最大项，只对剩余的 $`n_m-1`$ 用 (1)，总是安全。

把所有乘积的取整去掉得
```math
 2h < P^2+\sum_{b=1}^m b(1+2P-b)n_b. \tag{2}
```
若 $`m\ge7`$，由 (1) 有 $`n_1,n_2\le m`$。右侧至多 $`0.81+3.4m+m(2.8-m)<0`$，矛盾。只剩 $`3\le m\le6`$。应用 (1)、(2) 后的整数列数量如下，其中 (2) 在程序中允许等号。

| $`h`$ | $`m=3`$ | $`m=4`$ | $`m=5`$ | $`m=6`$ |
|---:|---:|---:|---:|---:|
| 0 | 240 | 70 | 5 | 0 |
| 1 | 380 | 375 | 78 | 0 |

第 5 节用网格分母 128 同时检验总进位数和各点需要的进位数，所有列均被排除。故原向量已满足 $`v_i\le2`$，这一结论对所有达到最大 $`\Delta`$ 的尾部成立。

## 3. 只含 0 和 1 的整数部分

若有一项的整数部分为零，含它的任意二重、三重乘积都小于 1。事实上，设这项为 $`u`$，另外两项至多以 1 为整数部分，则乘积至多
```math
 u(1+(E-u)/2)^2\le E<1.
```
最后一步由左侧在 $`[0,E]`$ 上递增得到，二重情形同理。所以可删去所有这样的点。剩余各项都在 $`[1,2)`$。每个三重乘积小于 $`(1+0.9/3)^3<3`$，故相对基线每条边只可能多一分。

当 $`h=0`$ 时，三项要多一分，至少要用 $`A`$ 的小数部分。若有两个不同的三元组都多一分，把各项按递减顺序排列，必有 $`y_1y_2y_4\ge2`$。于是
```math
 E\ge2\sqrt{2/y_4}+2y_4-4\ge2\sqrt2-2=G,
```
因为右侧在 $`y_4\ge1`$ 递增。这与 $`p<B`$ 矛盾。故前两段的上界成立。

当 $`h=1`$ 时，必有一对 $`y_1 y_2\ge2`$，所以 $`E\ge G`$。这对中的两项均大于 $`9/8`$，否则两项之和至少为 $`9/8+16/9>2.9`$。缺少其中任一项的三元组可用的小数部分不足 $`0.9-1/8<A`$，不能多得一分。恰有 $`V-2`$ 个三元组能多一分，故 $`R=(V-2)-V=-2`$。

## 4. 含有整数部分 2 的情形

设此时有反例。在所有反例中取坐标数最少的一个。这里的反例指 $`E\le p`$、$`\Delta=h`$ 且 $`R`$ 超过表中上界。第 3 节保证其中有整数部分为 2 的点。以下用 $`m`$ 表示这种点的个数，$`b`$ 表示整数部分为 1 的点的个数，$`V=2m+b`$。

**零至多一个。** 两个整数部分为零的点之间没有二次分，同时含它们的三元组乘积至多 $`0.9^2\cdot2.9/4<1`$。合并后整数部分之和不变，二次、三次得分均不降，二次增量已最大故也不变，违背最少性。

**与正进位边相邻的 1 至多 $`h+1`$ 个。** 若 $`d_{ij}\ge1`$，则
```math
 1\le 2(e_i+e_j)+e_i e_j,
 \qquad e_i+e_j\ge2\sqrt5-4.
```
两条不相交的正进位边至少要用 $`4\sqrt5-8>0.9`$ 的预算，所以所有正进位边两两相交。它们构成的图是连通的，边数至多 $`\sum d_{ij}=m+h`$，因而至多涉及 $`m+h+1`$ 个点。每个整数部分为 2 的点都在其中，因为它的 $`d_i\ge1`$。结论随即成立。

**没有正进位边的 1 至多四个。** 设 $`v_i=1,d_i=0`$，记 $`C_i`$ 为含 $`i`$ 的三次得分之和。删掉该点会保持 $`\Delta`$。为了防止删除后 $`R`$ 不降，必须有
```math
 C_i>\binom{V-1}2+h=\sum_{j<k,\ j,k\ne i}\lfloor y_j y_k\rfloor .
```
故某个 $`j,k`$ 满足 $`\lfloor y_i y_j y_k\rfloor>\lfloor y_j y_k\rfloor`$。若这样的 $`i`$ 至少有五个，先取其中 $`e_i`$ 最小的一个及相应的 $`j,k`$。将这些点中除 $`j,k`$ 外的小数部分都移给 $`j`$。转移量至少为 $`3e_i\ge y_j e_i`$。没有二次进位的点退回 1 不会损失任何二次分，$`j,k`$ 却多得至少一分，违背二次增量最大。故 $`b\le5+h`$。

**限制 $`m`$。** 直接按小数部分的次数展开未取整三次得分。整数项贡献比 $`\binom V3`$ 少 $`m(V-2)`$，一次项的系数至多为 $`\sum_{i<j}v_i v_j=(V^2-V-2m)/2`$。因此
```math
 R<-m(V-2)+\frac{P}2(V^2-V-2m)+\frac{P^2V}2+\frac{P^3}6-hV. \tag{3}
```
若 $`h=0,P=0.814,m\ge14`$，或 $`h=1,P=0.9,m\ge24`$，右侧随 $`V\in[2m,2m+5+h]`$ 递增。代入 $`V=2m+5+h`$，两个二次多项式在各自范围内递减，最大值分别小于 $`-4`$ 和 $`-13`$，均不构成反例。

只剩下表三个检验。第二列是对小数部分使用的严格有理上界。第三行允许 $`E`$ 覆盖整个 $`[0,0.9)`$，因此给出后段所需的上界。第一行特意直接排除含有整数部分 2 且 $`R\ge1`$ 的情形。

| 适用段 | $`P`$ | $`h`$ | 要排除的 $`R`$ | $`m`$ | 非降整数列数 |
|---|---:|---:|---:|---:|---:|
| $`p<B`$ | $`0.814`$ | 0 | $`\ge1`$ | 1 至 13 | 156 |
| $`B\le p<G`$ | $`0.829`$ | 1 | $`\ge-8`$ | 1 至 23 | 322 |
| $`G\le p<0.9`$ | $`0.9`$ | 1 | $`\ge-1`$ | 1 至 23 | 322 |

应注意第一行排除的是可以取坐标数最少的反例。若删掉一些点后只剩第 3 节的情形，则已由该节解决。第 5 节使用分母 256 对表内各行作整数检查，全部排除。

## 5. 两轮有限证书

下面的程序只做整数运算。代码中的 P 用千分之一作单位，D 表示网格分母。固定非降整数列 $`v`$ 后，将同一整数部分内的 $`e_i`$ 也非降排列，再令 $`a_i=\lfloor D e_i\rfloor`$。于是
```math
 \sum a_i\le\left\lceil DP/1000\right\rceil-1.
```
对每个 $`a_i`$ 维护整数区间 $`[l_i,u_i]`$。从某位置到同组末尾全部不小于该位置，故可用预算减掉其余点的下界，再除以这段的长度，更新上界。若所有当前位置的限制仍无法排除该盒子，就选最长区间从中点分开。只有一直分到每个区间都是单点仍不能排除时，才将整数列记作可能存活。

用 $`z_i=Dv_i+u_i+1`$，则 $`y_i<z_i/D`$。故一条三元组边的得分至多为 $`\lfloor(z_i z_j z_k-1)/D^3\rfloor`$，二次边同理。另对 $`v_i\ge v_j`$，二次乘积相对 $`v_i v_j`$ 的增量严格小于
```math
 v_i P/1000+\mathbf1_{\{v_i=v_j\}}(P/1000)^2/4 .
```
这是因为 $`v_i>v_j`$ 时 $`v_j+e_j<v_i`$。当预算标签为 $`814,829`$ 时，实际适用段都保证 $`E<G`$，故两个整数部分为 1 的点不能有二次进位。这里特别用到了精确的 $`G`$，不能只靠 $`0.829`$ 得到这个结论。

第一轮检查总进位数和第 2 节的各点进位数下界。第二轮只用各点 $`d_i\ge T_i`$，另检查三次总分下界。若某点的二次进位上界是零，它的整数部分只能是 0 或 1。其三次行和必须严格大于 $`v_i(\binom{V-1}2+h)`$，否则删去它即可。若任何一个整数列通过了所有必要条件，程序就会触发断言。两轮实际检查了 $`1148`$ 与 $`800`$ 个整数列，无一通过。

~~~python
from itertools import combinations
from math import comb

def large(P,h,m):
    def gen(j,v,r):
        if j>m:
            if r>=0:
                yield v+[m]
            return
        K=1+comb(j,2)
        cap=(P*1000*K*max(m,2*j)+P*P-1)//(10**6*K)
        if j==0:
            cap=P*(m+1)//1000
        A=1000*j*(1000+2*P-1000*j)
        if A<0:
            cap=min(cap,r//(-A))
        for n in range(cap+1):
            yield from gen(j+1,v+[j]*n,r+A*n)
    yield from gen(0,[],P**2+1000*m*(1000+2*P-1000*m)-2*h*10**6)

def survives(v,P,h,target=None):
    coarse=target is None
    D=128 if coarse else 256
    R=(P*D-1)//1000
    V,n=sum(v),len(v)
    I=range(n)
    B=[comb(x,2) for x in v]
    need=h+sum(B)
    end=[v.index(x)+v.count(x) for x in v]
    pairs=[]
    for j,i in combinations(I,2):
        x,y=v[i],v[j]
        cap=(4000*P*x+(P*P if x==y else 0)-1)//(4*10**6)
        if x==y==1 and P<900:
            cap=0
        pairs.append((i,j,x*y,cap))
    if not coarse:
        tri=list(combinations(I,3))
        CT=comb(V,3)+V*h+target
        base=comb(V-1,2)+h
    def check(l,u):
        for i in range(1,n):
            if v[i]==v[i-1]:
                l[i]=max(l[i],l[i-1])
        free=R-sum(l)
        if free<0:
            return False
        for i in reversed(I):
            if i+1==end[i]:
                rem=free
            else:
                u[i]=min(u[i],u[i+1])
            rem+=l[i]
            u[i]=min(u[i],rem//(end[i]-i))
            if u[i]<l[i]:
                return False
        z=[D*v[i]+u[i]+1 for i in I]
        gain=[0]*n
        total=0
        for i,j,xy,cap in pairs:
            g=min(cap,(z[i]*z[j]-1)//(D*D)-xy)
            total+=g
            gain[i]+=g
            gain[j]+=g
        if total<need or any(gain[i]<B[i]+(coarse and i<n-1) for i in I):
            return False
        if not coarse:
            row=[0]*n
            total=0
            for i,j,k in tri:
                c=(z[i]*z[j]*z[k]-1)//(D**3)
                total+=c
                row[i]+=c
                row[j]+=c
                row[k]+=c
            if total<CT or any(gain[i]==0 and row[i]<=v[i]*base for i in I):
                return False
        i=max(I,key=lambda j:u[j]-l[j])
        if u[i]==l[i]:
            return True
        mid=(u[i]+l[i])//2
        left=u[:]
        left[i]=mid
        if check(l[:],left):
            return True
        l[i]=mid+1
        return check(l,u)
    return check([0]*n,[R]*n)

for P,h in [(814,0),(900,1)]:
    for m in range(3,7):
        rows=list(large(P,h,m))
        assert not any(survives(v,P,h) for v in rows)
        print(P,h,m,len(rows))

for P,h,target in [(814,0,1),(829,1,-8),(900,1,-1)]:
    rows=[[0]*a+[1]*b+[2]*m
          for a in range(2) for b in range(6+h)
          for m in range(1,14 if h==0 else 24)]
    assert not any(survives(v,P,h,target) for v in rows)
    print(P,h,target,len(rows))
~~~

## 6. 整数行的第一次跳跃

记
```math
 F_3(t)=\max_{\sum x_i=t}\sum_{i<j<k}\lfloor x_i x_j x_k\rfloor,\qquad
 \tau_n=\inf\{x\ge0:F_3(n+x)>\tbinom n3\}.
```
由[三阶余项表第 7 节](triple.md)的闭约束论证，$`\tau_n>x`$ 等价于 $`F_3(n+x)=\binom n3`$。第一节中三个 $`\sqrt[3]2`$ 的见证还说明对所有 $`n\ge3`$ 都有 $`\tau_n\le A`$。

对任意固定 $`x\ge0`$，写 $`[u]_0^1=\min(1,\max(0,u))`$。则
```math
 \boxed{\displaystyle
 \lim_{X\to\infty}\frac1X\#\{3\le n\le X:\tau_n>x\}=
 \begin{cases}
 \displaystyle\prod_{q=2}^5[1-q^{2/3}(x-(q^{1/3}-1))]_0^1,&0\le x<A,\\[4pt]
 0,&x\ge A .
 \end{cases}} \tag{4}
```
而且恰在 $`A`$ 跳跃的整数行本身就有自然密度
```math
 \boxed{\displaystyle\lim_{X\to\infty}\frac1X\#\{3\le n\le X:\tau_n=A\}
 =\prod_{q=2}^5\left[1-q^{2/3}(A-(q^{1/3}-1))\right]_0^1
 =0.02136008069895\ldots .} \tag{5}
```

证明沿用[任意阶归约](higher.md)的首项比较和整数采样等分布。第一支在 $`0\le x<A`$ 上恰给出 $`\binom n3`$。此时其他各支的首项代价为
```math
 H_q(n+x)=q^{1/3}-1+q^{-2/3}\{q^{2/3}(n+x)\}.
```
第六支的最小代价 $`6^{1/3}-1`$ 已超过 $`A`$。对第二至第五支，若所有 $`H_q(n+x)-x`$ 大于固定 $`\epsilon>0`$，第一支精确胜出。若有一个小于 $`-\epsilon`$，该支已能超过基线。固定正间隔足以压过第四支偶数行的低阶修正。四个相位渐近独立均匀，因 $`1,2^{2/3},3^{2/3},4^{2/3},5^{2/3}`$ 在有理数上独立。令 $`\epsilon`$ 趋零，即得 (4)。

要证 (5)，注意 $`H_q(n+x)-x`$ 关于 $`x`$ 在每个取整区间内恒定，越过整数边界时只会向下跳。因此若所有 $`H_q(n+A)-A>\epsilon`$，则相同的间隔对所有 $`x<A`$ 同时成立。充分大的这样的行必有 $`\tau_n=A`$。等分布及 $`\epsilon\downarrow0`$ 给出 (5) 的下界。上界直接从 (4) 令 $`x\uparrow A`$ 得到。这也证明了 $`\limsup\tau_n=A`$，且整数平台长度的全部子列极限组成 $`[\sqrt[3]2-1,A]`$。
