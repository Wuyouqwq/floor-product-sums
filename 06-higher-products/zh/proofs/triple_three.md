# 三阶精确常数表的第三支

沿用[三阶归约](triple.md)的单位和式 (2)。本节处理主定理需要的全部 $`0\le p<47/50`$，对任意有限尾部成立，不需要渐近假设。设

```math
u=\sqrt[3]9,\qquad
a=3u-6,\quad b=3u+3/u-7,\quad c=2\sqrt6-4,\quad d=7\sqrt2-9.
```

四数依次约为 $`0.24025147,0.68250104,0.89897949,0.89949494`$。下表先使二次增量 $`\Delta`$ 最大，再使三次常数 $`R`$ 最大。门槛处立即采用新值。

| $`s`$ | $`p`$ 的区间 | $`(\Delta,R)`$ | 一个达到者 |
|---:|---|---|---|
| 0 | $`[0,a)`$ | $`(0,0)`$ | 空 |
| 0 | $`[a,1/2)`$ | $`(0,1)`$ | $`(u,u,u)`$ |
| 0 | $`[1/2,d)`$ | $`(1,-1)`$ | $`(3/2,2)`$ |
| 0 | $`[d,47/50)`$ | $`(2,-5)`$ | $`(2,3,3,6)/\sqrt2`$ |
| 1 | $`[0,1/2)`$ | $`(0,0)`$ | $`(1)`$ |
| 1 | $`[1/2,b)`$ | $`(1,-3)`$ | $`(3/2,2,2,2)`$ |
| 1 | $`[b,c)`$ | $`(1,-2)`$ | $`(3/u,u,u,u)`$ |
| 1 | $`[c,47/50)`$ | $`(1,-1)`$ | $`(\sqrt6,\sqrt6)`$ |
| 2 | $`[0,1/2)`$ | $`(0,0)`$ | $`(2)`$ |
| 2 | $`[1/2,47/50)`$ | $`(1,-1)`$ | $`(3/2,2,2)`$ |

特别地，三个 $`\sqrt[3]9`$ 在二次增量仍为零时就多得一分。它们两两配对各得一分，三重乘积恰好越过第一道门槛。另一行中要兼顾同样的三重乘积和另外三条二次边，于是第四项恰取 $`3/u`$。

## 1　把实数任意长尾部化为小整数列

写 $`y_i=v_i+e_i,\ v_i=\lfloor y_i\rfloor,\ E=\sum e_i\le p`$。若 $`\sum v_i=3k+s`$，记

```math
D_2=\sum_{i<j}\lfloor y_i y_j/3\rfloor,\qquad
C_3=\sum_{i<j<l}\lfloor y_i y_j y_l/9\rfloor,\qquad
S=6\Delta+s(3-s).
```

于是
```math
\Delta=D_2-3\binom k2-sk,\qquad
R=C_3-3\binom k3-s\binom k2-k\Delta,\qquad
S=\sum v_i(3-v_i)+2\sum_{i<j}(3\lfloor y_i y_j/3\rfloor-v_i v_j).
```

表中 $`\Delta`$ 由[二次第三支](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md)给出，原结果适用到 $`E<19/20`$。以下只讨论 $`\Delta`$ 达到该行最大值的向量。

**整数部分至多为 6。** 为了证明这一个上界，可以先合并二次零分对。合并保持整数部分总和和 $`E`$，最大整数部分只会上升，二次得分不减。由二次第三支的式 (1) 和第一轮检查，小项部分连同补偿项的上界严格小于 18。若有 $`v_i\ge7`$，其括号项严格小于 $`7(4.9-7)+1/2<-14`$，其他大项的括号项都非正，故 $`S<6`$。当 $`E\ge1/2`$ 时，$`p\ge1/2`$，所研究的最优增量必有 $`\Delta\ge1`$，故 $`S\ge6`$。若 $`E<1/2`$，该括号项更小于 $`7(4-7)=-21`$，故 $`S<0`$。两种情况都矛盾。下面回到合并前的向量。

**区分是否有二次进位。** 对 $`v_i=0,3`$，若某个 $`j`$ 满足 $`3\lfloor y_i y_j/3\rfloor>v_i v_j`$，称 $`i`$ 有进位。所有整数部分为零的项可以合成一个，因为两项的乘积小于 1，和任何第三项的乘积都小于 $`7<9`$，合并时不会损失二次或三次分。故只需至多一个零标号。

有进位的 $`3`$ 至多两个。事实上，与标号 $`3`$ 进位的每条边都需两端小数部分之和至少 $`1/2`$。若另一标号为 $`6`$，产品增量在该预算下至多为 3，其他标号时更小。于是这些边两两相交。一个点 $`j`$ 的每个进位的 $`3`$ 邻居都需 $`e_i\ge3(1-e_j)/y_j`$，由于 $`y_j<7`$，至多两个。若 $`v_j=3`$，则至多一个。两两相交的边只能构成星或三角形，三个 $`3`$ 构成的三角形被后一条排除，故结论成立。

我们把全部无进位的 $`0,3`$ 暂时取出，剩下的称为核心。取出后 $`\Delta`$ 不变，原有进位也都保留。无进位的 $`0`$ 最后可补一个。无进位的 $`3`$ 最后至多补四个，理由如下。

- 某个这样的 $`3`$ 若改回精确的 $`3`$ 不少得三次分，就将其移入主体，这不改变 $`\Delta,R`$。若改回会丢分，必有 $`j,l`$ 满足
  $`\displaystyle \lfloor y_i y_j y_l/9\rfloor>\lfloor y_j y_l/3\rfloor. `$
  若 $`y_j\le3`$，把 $`e_i`$ 全转给 $`j`$ 就能让 $`j,l`$ 的二次得分提高，且不会减少其他二次分，矛盾。因此这样的三次增益只可能搭配两个标号至少为 3 的点。
- 若仍有五个无进位的 $`3`$，选其中 $`e_i`$ 最小者及上述 $`j,l`$。把其中除 $`j,l`$ 外的至少三项小数部分全给 $`j`$，转移量至少 $`3e_i>e_i y_j/3`$，仍能提高二次得分，矛盾。所有操作因 $`E<1`$ 都不改变各项整数部分。

## 2　证书为何覆盖全部实数

先按 $`v_i`$ 和 $`r_i=\lfloor10e_i\rfloor`$ 分组。$`r_i\ge1`$ 的项按 $`(r_i,v_i)`$ 降序列举，$`\sum r_i`$ 在 $`\Delta=0`$ 时至多 4，其余至多 9。对 $`r_i=0`$ 的剩余项，标号 0 不可能有进位。两项都在这组时，若整数部分均至多 4，产品增量小于 1。若一方为 5 或 6，直接检查 $`1,\ldots,6`$ 也不会进位。实际上最大增量在两个 6 时可超过 1，但它们离下一道门槛差 3。唯一需要格外注意的是标号 4 与 5，增量严格小于 $`0.91`$，仍无法进位。

令 $`g_b`$ 为一个剩余标号 $`b`$ 的自身项 $`b(3-b)`$ 加上与前缀各边的两倍贡献上界。可将 $`g_6`$ 截至 $`-6`$。因为 $`v_i=6,\ e_i<1/10`$ 时
```math
\sum_{j\ne i}\left\lfloor\frac{v_j e_i+(6+e_i)e_j}{3}\right\rfloor
\le\frac{(6+e_i)\sum_{j\ne i} e_j}{3-6e_i}<3 .
```
这里用了 $`\lfloor a+x\rfloor\le x/(1-a)`$，其中 $`0\le a<1`$。故最多进两分。标号 3 只有 $`g_3>0`$ 时才可保留。其余标号取自 $`1,2,4,5`$，彼此每条边对 $`S`$ 至少扣 2，所以 $`l`$ 个这样的项最多再加 $`l(M+1-l)`$，$`M=\max(g_1,g_2,g_4,g_5)`$。当 $`l>M+1`$ 时此上界严格递减。

第一轮只为得到一个**可能包含多余候选**的核心标号表。每个实数区间都是左闭右开，二次边的产品上界用给定总和下两数尽量相等得到。盒子若还不能排除，就二分影响未定边的区间。到达细分上限时整个整数列都保留。第二轮对每个保留下来的整数列从头覆盖完整的小数预算，并回填至多一个零及四个无进位的 $`3`$。补入的零可取值 0，补入的 $`3`$ 可取精确整数，故也覆盖项数不足的情形。

第二轮的 $`C_3`$ 从核心计算。补入的零若产生正分，另两项一定都大于 3，否则该零已有二次进位。补入的每个 $`3`$ 只需计算相对精确 $`3`$ 的额外得分。与两个核心项 $`i,j`$ 相配时，若各二次边的得分上下界为 $`L_{ij},U_{ij}`$，其实际得分还至少为
```math
\max(L_{ij},U_{ij}+D_*-{\textstyle\sum}U_{ab}),
\qquad D_*=3\binom k2+sk+\Delta .
```
因此从三次上界扣掉这个数仍是安全上界。若含至少两个补入的 $`3`$，扣去剩余标号即可。补零与补入的 $`3`$ 同时出现时不会有正分，前一节的转移论证已排除。三数在总和预算下的乘积上界，由把剩余预算优先补到最小项、追平后再均分得到。对正的总和余量采用严格上界，故整数运算可从分子减一再整除。若某一因子始终为零，计算仍可用区间右端点估计。

## 3　有限检查后只剩三种临界情况

核验 A 对 $`\Delta=0,1,2`$ 分别尝试 $`R\ge1,0,-4`$，只留下 $`\Delta=0,\ s=0`$ 的 $`(2,2,2)`$。核验 B 在 $`\Delta=s=1,\ E<0.899`$ 尝试 $`R\ge-1`$，只剩 $`(1,1,2),(2,2)`$。核验 C 在同一余类与斜率、$`E<0.683`$ 下尝试 $`R\ge-2`$，只剩 $`(1,2,2,2)`$。这些界都稍微放宽了实际的门槛。每种剩余情况都只有标号不超过 2 的核心项，所以补入项不会多赚三次分。三个补入的 $`3`$ 也不能多得分，因为核心已需 $`E\ge1/2`$ 或总预算本就小于 $`1/2`$，而 $`(3+1/6)^3<36`$。

- A 中三个数的乘积至少为 9 要求总和至少 $`3u`$，且总和小于 $`6.5`$ 时乘积不足 18。故 $`R=1`$ 的最小预算就是 $`a`$。
- B 中无论哪种形状，二次得分都要达到 2。两个标号 2 要求乘积至少为 6。对 $`(1,1,2)`$，两个标号 1 的乘积小于 3，故它们各自与末项 $`z`$ 的乘积至少为 3，总和至少 $`z+6/z\ge2\sqrt6`$。故门槛为 $`c`$。
- C 中二次得分要达到 6，记三个标号 2 的项为 $`x,y,z`$，标号 1 的项为 $`w`$。含 $`w`$ 的三元组总和小于 $`5.683<6`$，不可能得分。若 $`R\ge-2`$，必有 $`xyz\ge9`$。而两个标号 2 不能达到二次分 2，因为 $`E<0.683<c`$，故 $`w`$ 必须和三个标号 2 分别得一分。令 $`g=(xyz)^{1/3}\ge u`$，于是总和至少为 $`3g+3/g\ge3u+3/u`$，门槛正是 $`b`$。

把这些上界与开头表中的达到者逐一比较，得到全部常数。

## 4　可执行核验

以下代码只需 Python 标准库，启用断言。所有排除均用整数比较。第一轮有意把尚不能排除的盒子整列放行，第二轮同样把无法排除的盒子作为需手算的候选返回。

~~~python
from itertools import combinations, combinations_with_replacement
from math import comb
from collections import Counter

D=1000*2**10
Q=3*D**2
T=9*D**3

def cap(delta,s):
    if delta==2 and s:return 0
    return [500,900 if s==0 else 940,940][delta]*D//1000

def edge(x,y):
    a,p=x
    b,r=y
    return 3*(((10*a+p+1)*(10*b+r+1)-1)//300)-a*b

def core(v,H,d,P,need44=False):
    k,s=divmod(sum(v),3)
    target=3*comb(k,2)+s*k+d
    G={i for i,x in enumerate(v) if x in (0,3)}
    def keep(X,Y,depth):
        h=P+D*sum(v)-sum(X)
        if h<=0:return False
        want=G.copy()
        mx=0
        cut=[]
        for i,j in combinations(range(len(X)),2):
            L=min(X[i]+X[j]+h,Y[i]+Y[j])
            a=max(2*X[i],2*(L-Y[j]),min(L,2*Y[i],2*(L-X[j])))
            z=(a*(2*L-a)-1)//(4*Q)
            mx+=z
            if 3*z>v[i]*v[j]:
                want.discard(i)
                want.discard(j)
            if z>X[i]*X[j]//Q:cut.extend((i,j))
        if mx<target or want:return False
        if need44 and all(Y[i]*Y[j]<=18*D*D for i,j in combinations(range(len(v)),2)
                          if v[i]==v[j]==4):return False
        if not cut or depth==60:return True
        i=max(cut,key=lambda j:Y[j]-X[j])
        if Y[i]-X[i]==1:return True
        mid=(Y[i]+X[i])//2
        Z=Y.copy()
        Z[i]=mid
        if keep(X,Z,depth+1):return True
        Z=X.copy()
        Z[i]=mid
        return keep(Z,Y,depth+1)
    X=[(10*b+p)*D//10 for b,p in H]
    return keep(X,[x+D//10 for x in X],0)

def candidates(d,budget=cap):
    bound=6*d
    pool=(1,2,4,5)
    out=set()
    def head(H,left):
        sh=sum(a*(3-a) for a,p in H)+2*sum(edge(x,y) for x,y in combinations(H,2))
        g=[b*(3-b)+2*sum(edge((b,0),x) for x in H) for b in range(7)]
        g[6]=min(-6,g[6])
        n3=2-sum(a==3 for a,p in H) if g[3]>0 else 0
        M=max(g[b] for b in pool)
        top=sh+n3*g[3]
        l=0
        while l<=M+1 or top+l*(M+1-l)>=bound:
            if top+l*(M+1-l)>=bound:
                for t in combinations_with_replacement(pool,l):
                    u=sh+sum(g[b] for b in t)-2*sum(a*b%3 for a,b in combinations(t,2))
                    for i in range(n3+1):
                        for j in range(1+(u+i*g[3]-bound)//(-g[6])):
                            Y=H+tuple((a,0) for a in t+(3,)*i+(6,)*j)
                            v=tuple(a for a,p in Y)
                            key=tuple(sorted(v))
                            s=sum(v)%3
                            if key in out or u+i*g[3]+j*g[6]<bound+s*(3-s):continue
                            P=budget(d,s)
                            if not P:continue
                            need44=budget!=cap and d==2 and key in (
                                (1,2,2,4,4),(1,2,2,4,4,4),(1,2,2,4,4,4,4))
                            if core(v,Y,d,P,need44):out.add(key)
            l+=1
        for p in range(1,left+1):
            for b in range(7):
                if H and (p,b)>(H[-1][1],H[-1][0]):continue
                if b in (0,3) and sum(a==b for a,r in H)>=(1 if b==0 else 2):continue
                head(H+((b,p),),left-p)
    head((),4 if d==0 else 9)
    return out

def upper(a,b,c,h):
    a,b,c=sorted((a,b,c))
    if a+h<=b:return ((a+h)*b*c-1)//T
    if a+b+h<=2*c:return ((a+b+h)**2*c-1)//(4*T)
    return ((a+b+c+h)**3-1)//(27*T)

def possible(v,d,r,P):
    n=len(v)
    w=v+(0,)+(3,)*4
    k,s=divmod(sum(v),3)
    D0=3*comb(k,2)+s*k+d
    C0=3*comb(k,3)+s*comb(k,2)+k*d+r
    same=[i for i in range(1,n+5) if i!=n and w[i]==w[i-1]]
    G={i for i,x in enumerate(v) if x in (0,3)}
    triples=[(i,j,l) for i,j,l in combinations(range(n+5),3)
             if l<n or min(w[i],w[j])>=3]
    def check(X,Y):
        for i in reversed(same):X[i-1]=max(X[i-1],X[i])
        for i in same:Y[i]=min(Y[i-1],Y[i])
        h=P+D*sum(w)-sum(X)
        if h<=0 or any(x>=y for x,y in zip(X,Y)):return False
        Y=[min(y,x+h) for x,y in zip(X,Y)]
        cut=[]
        pairs={}
        want=G.copy()
        lo=hi=0
        for i,j in combinations(range(n+5),2):
            a=X[i]*X[j]//Q
            if j>=n:
                if 3*a>w[i]*w[j]:return False
                continue
            U=X[i]+X[j]+h
            b=min((U**2-1)//(4*Q),(Y[i]*Y[j]-1)//Q)
            pairs[i,j]=(a,b)
            if 3*b>v[i]*v[j]:
                want.discard(i)
                want.discard(j)
            lo+=a
            hi+=b
            if a<b:cut.extend((i,j))
        if hi<D0 or lo>D0 or want:return False
        z=0
        for i,j,l in triples:
            a=X[i]*X[j]*X[l]//T
            b=min((Y[i]*Y[j]*Y[l]-1)//T,upper(X[i],X[j],X[l],h))
            if l>n:
                if j<n:
                    L,U=pairs[i,j]
                    b-=max(L,U+D0-hi)
                    a-=U
                else:
                    b-=w[i]
                    a-=w[i]
                if b<=0:continue
            z+=b
            if b>a:cut.extend((i,j,l))
        heavy=[key for key in pairs if min(v[i] for i in key)>=3]
        free=sum(U for key,(L,U) in pairs.items() if key not in heavy)
        paid=sum(max(pairs[key][0],pairs[key][1]+D0-hi) for key in heavy)
        z-=4*max(0,D0-free-paid)
        if z<C0:return False
        if not cut:return True
        count=Counter(cut)
        i=max(count,key=lambda i:(Y[i]-X[i]>1,count[i]*(Y[i]-X[i])))
        if Y[i]-X[i]==1:return True
        mid=(X[i]+Y[i])//2
        W=Y.copy()
        W[i]=mid
        if check(X.copy(),W):return True
        X[i]=mid
        return check(X,Y)
    X=[b*D for b in w]
    return check(X,[x+P for x in X])

def verify():
    hits=[]
    sizes=[]
    for d in (0,1,2):
        pool=candidates(d)
        sizes.append(len(pool))
        if d==2:assert pool=={(1,2,2,4)}
        for v in sorted(pool):
            s=sum(v)%3
            R=(0,-1,-5)[d]
            if possible(v,d,R+1,cap(d,s)):hits.append(('A',d,s,v))
            if d==s==1:
                if possible(v,d,-1,899*D//1000):hits.append(('B',v))
                if possible(v,d,-2,683*D//1000):hits.append(('C',v))
    assert sizes==[13,26,1]
    assert hits==[('A',0,0,(2,2,2)),('B',(1,1,2)),('C',(1,2,2,2)),('B',(2,2))]
    print(sizes,hits)
verify()
~~~

## 5　额外结果。把第三支单独延伸到 $`p<1`$

这个区间被其他支压住，不影响[三阶全局公式](triple.md)。只看第三支时，上表最后三条平台均可延续，直到 $`p=1`$ 或下列唯一的新门槛为止。

```math
s=1,\quad 12\sqrt2-16\le p<1
\quad\Longrightarrow\quad
(\Delta,R)=(2,-12).
```

达到者为 $`(3,3,6,6,6)/\sqrt2`$，它的整数部分为 $`(2,2,4,4,4)`$，二次得分 37，三次得分 38。门槛约为 $`0.9705627485`$。其余两行 $`s=0,2`$ 在 $`47/50\le p<1`$ 上依次为 $`(2,-5),(1,-1)`$。

### 5.1　扩大二次筛选

对[原二次第三支](../../../03-unrestricted-dimension/proofs/01-minimum-sum-and-all-optimizers/main-value-root-3.md)的第一个检查，将其末尾三次调用替换为 `verify(4,20,1,18)`。
结果为 $`[3664,1112,3760,0]`$。原文的覆盖证明仍有效。标号至多 4 时，每条与标号 3 相关的进位边仍需两端小数部分之和严格超过 $`1/2`$。同一点有两个这样的 3 邻居也仍不可能。于是二次原文的式 (1) 右侧，前两项之和严格小于 18，大项的括号至多为 $`v_i(5-v_i)+2e_i`$。若有一项 $`v_i\ge7`$，所有大项的括号和严格小于 $`-14+2=-12`$，不容许 $`\Delta\ge1`$。因此第 1 节中的标号上界、进位计数、核心化都继续适用。

以下用连写数字表示整数部分。二次筛选先取 $`\Delta\ge2`$，仍以 $`E<1`$ 为预算。核心程序只检查上界是否够到给定目标，不设二次分的上限，所以更高增量也一起覆盖。记一对的得分比 $`\lfloor v_i v_j/3\rfloor`$ 增加了多少为该对的进位数，以下涉及的边每条至多进一分。

两个 $`2`$ 进位需要乘积至少为 6。这种边至多一条。两条若共享一项 $`x<3`$，三项和至少为 $`x+12/x>7`$，若不相交则两边各需超过 $`1/2`$ 的预算。它也不能和 $`1,2`$ 的进位同时出现。共享一项 $`x`$ 时，三项和至少 $`x+9/x\ge6`$，不共享时预算同样不足。

先说明第 4 节中只在增补核验时启用的 `need44` 条件。对于 $`1,2,2,4^{[m]}`$，$`2\le m\le4`$，达到 $`\Delta\ge2`$ 需要 $`2+3m`$ 次进位。若两个 $`4`$ 没有进位，只能要求全部 $`1,2`$、$`1,4`$ 和 $`2,4`$ 对进位。设 $`t`$ 是最小的 $`4`$ 类项。其余两种大小分别至少为 $`6/t,9/t`$，所以
```math
E\ge m(t-4)+24/t-5\ge1.
```
末式用 $`t\ge4`$ 及右端递增。故只需保留至少一条 $`4,4`$ 边能进位的盒子。

### 5.2　只剩两种二次高分形状

增补程序留下 21 种核心整数列。逐类处理如下。

1. $`1,1,2^{[m]}`$，$`2\le m\le5`$，需要 $`2m`$ 次进位。只能要求全部 $`1,2`$ 进位，这包含两条不相交的边，各需至少 $`1/2`$。纯 $`2`$ 的 $`3`$ 至 $`6`$ 项需要至少两次进位，也不可能。
2. $`1,2^{[m]},4`$，$`2\le m\le5`$，需要 $`2m+1`$ 次进位，故所有 $`1,2`$、$`1,4`$、$`2,4`$ 均进位。写 $`t`$ 为该 $`4`$ 类项，$`z`$ 为最小的 $`2`$ 类项。由一条 $`1,2`$ 边耗费至少 $`1/2`$，有 $`t<4.5`$。又 $`z\ge9/t`$，$`1`$ 类项至少为 $`3/z`$。若 $`m\ge3`$，只看三个 $`2`$ 和另外两项，总和至少
   $`\displaystyle t+3z+3/z\ge4t/3+27/t\ge12, `$
   与 $`E<1`$ 矛盾。若 $`m=2`$，当 $`t\le\sqrt{18}`$ 时总和至少 $`t+24/t`$，当 $`t\ge\sqrt{18}`$ 时至少 $`4t/3+18/t`$。两段都不小于 $`7\sqrt2`$，恰由原表 $`1224`$ 达到，且只能取 $`\Delta=2`$。
3. $`22444`$ 需要九次进位。若两个 $`2`$ 进位，则两个 $`4`$ 不能进位，因为这两条边的预算至少为 $`(2\sqrt6-4)+(2\sqrt{18}-8)>1`$。故六条 $`2,4`$ 和三条 $`4,4`$ 必须全部进位，增量恰为 2。设最小的 $`4`$ 类项为 $`t`$，两个 $`2`$ 类项至少为 $`9/t`$。在 $`t\le\sqrt{18}`$ 和 $`t\ge\sqrt{18}`$ 两段，总和分别至少为 $`t+54/t`$ 与 $`3t+18/t`$，均不小于 $`12\sqrt2`$。本节开头的向量取等。
4. 剩下八种都含两个有进位的 $`3`$，另有一个 $`4`$ 或 $`5`$，其他项均为 $`2`$。两个 $`3`$ 必须彼此进位。事实上，两个 $`3`$ 不能同时与同一个标号至多 5 的点进位，因为两个 $`3`$ 的小数部分之和至少为 $`6(1-e_j)/y_j>1-e_j`$。而两条不相交的进位边也不可能。于是其他项小数部分之和小于 $`7-2\sqrt{12}<0.072`$，它们之间不可能进位。除两 $`3`$ 之间的一分，只可能再进一分，与这八种形状均需至少三次进位矛盾。

因此 $`E<1`$ 时 $`\Delta\ge2`$ 只有两种核心，得到新旧两道门槛。第 4 节的三次核验对 $`1224,22444`$ 分别排除了 $`R\ge-4,-11`$。

### 5.3　增量为一时的末段

现在 $`s=1`$ 只需验到 $`E<0.971`$，$`s=2`$ 验到 $`E<1`$。对 $`R\ge0`$ 的检查只留下八个形状，全部为 $`s=2`$。

**其中七个含两个有进位的 $`3`$。** 仍然是两个 $`3`$ 互相进位，令它们为 $`x\ge y`$。其他项总小数部分小于 $`0.072`$，故彼此不进位。每个 $`4,5`$ 至多与其中一个 $`3`$ 进位。因此 $`12335,222335,22334`$ 需要的至少三次进位无法实现。对余下的 $`1133,233,1334,3344`$，所有 $`4`$ 都需要与 $`x`$ 进位，若有 $`4`$，则 $`x\ge15/4.072`$，$`y<7-x<3.32`$。

先说明补入项无额外分数。补入的零至多为 $`0.072`$，没有三次分。补入的 $`3`$ 不超过 $`3.072`$。它与 $`x,y`$ 的三重乘积小于 $`45`$，与 $`x`$ 和一个 $`4`$ 的乘积小于 $`54`$，与 $`y`$ 和一个 $`4`$ 的乘积小于 $`45`$，与两个 $`4`$ 的乘积小于 $`54`$，都不会比精确的 $`3`$ 多得分。两个补入的 $`3`$ 与一个 $`4`$ 的乘积小于 $`45`$。对两个补入的 $`3`$ 与 $`x`$，令 $`\delta=4-x`$，由 $`y\ge12/x\ge3+3\delta/4`$，其余预算不足 $`\delta/4`$，故三重乘积至多 $`(4-\delta)(3+\delta/8)^2<36`$。三个补入项当然也不会多得分。

四种核心的 $`C_3`$ 上界依次为 $`2,2,8,24`$，而使 $`R\ge0`$ 所需的下界依次为 $`4,4,12,28`$。这些上界直接用 $`xy\le49/4`$ 和 $`1,2,4`$ 类各自的上界 $`1.072,2.072,4.072`$ 逐项计算即可。

**最后一种为 $`2234`$。** 标号 $`3`$ 的项只可能与 $`4`$ 进位，故两条 $`2,4`$ 也必须进位。记 $`4`$ 类项为 $`t`$，核心总和至少
```math
t+15/t+2\max(2,9/t)\ge 71/6,
```
在 $`t=4.5`$ 处取最小值，余下预算小于 $`1/6`$。补入的零没有三次分。补入的 $`3`$ 搭配核心 $`3,4`$ 时，乘积至多 $`3.5^2\cdot4<54`$。两个补入的 $`3`$ 搭配核心 $`3`$ 时，该核心项小于 $`4-(2\sqrt{18}-8)`$，因为两项 $`2`$ 和一项 $`4`$ 的总和至少为 $`2\sqrt{18}`$。故乘积小于 $`36`$。两个补入的 $`3`$ 搭配 $`t`$ 时，它们可用的预算小于
```math
5-t-(15/t-3)=(5-t)(1-3/t)\le0.4(5-t).
```
三数乘积至多 $`t(4-0.2t)^2<45`$。这些组合也全无额外分数。核心的 $`2,2,3`$ 和 $`2,2,4`$ 两条边各至多得 2 分，两个 $`2,3,4`$ 乘积均严格小于 $`3\cdot3\cdot4=36`$。故 $`C_3\le10<12`$，仍达不到 $`R\ge0`$。

### 5.4　补充核验代码

接在第 4 节同一个 Python 进程中执行。第二轮程序的 `heavy` 表示两端标号均至少为 3 的核心边。它们实际的二次得分总和至少是 $`D_*`$ 减去其余边上界之和。若此界超过已经逐边扣除的下界之和，针对四个补入的 $`3`$ 各再扣一次差额。这样可排除部分二次分上界相互矛盾的组合。

~~~python

def wide(d,s):
    if d==2:return D
    return (0,971*D//1000,D)[s]

def digits(v):
    return ''.join(map(str,v))

two=candidates(2,wide)
assert len(two)==21
assert set(map(digits,two))==set((
    '1122 11222 112222 1122222 222 2222 22222 222222 '
    '1224 12224 122224 1222224 22444 '
    '22222335 2222334 2222335 222334 222335 22334 22335 2334'
).split())
assert not possible((1,2,2,4),2,-4,D)
assert not possible((2,2,4,4,4),2,-11,D)
one=candidates(1,wide)
assert len(one)==49
todo={digits(v) for v in one if possible(v,1,0,wide(1,sum(v)%3))}
assert todo==set('1133 12335 1334 222335 22334 2234 233 3344'.split())
print(len(two),len(one),sorted(todo))
~~~
