// 闭预算验证。对所有门槛都按普通向下取整计分。
// 在 PowerShell 7 下编译本文件，依次调用 [PivotEqual]::Run(382) 等。
// 编译方式为 Add-Type -Path ./PivotEqual.cs -CompilerOptions '/checked','/optimize+'
// 382、444、535、787 另可用 [PivotEqual]::Roots() 读取上一次通过的合并后全部降序分子。
// 786 以混根号等号表收尾。所有门槛共用工作数组，须串行运行。
using System;
using System.Collections.Generic;
public static class PivotEqual {
    // C/F 是预算平方的上界。坐标乘 S√F，实际总和在 [U-pad, U] 内。
    // 在 (l,u] 内存放一组同区间、同枢轴边分 label 的项，重数为 m。
    static long D,C,F,H,U,one;
    static int M,pad,grid;

    const long S=1000000,Z0=16;
    const int size=44;
    static long stage,nodes,hits;
    static long aa,bb;
    static long[] l=new long[size],u=new long[size];
    static int[] m=new int[size], label=new int[size];
    static long Root(long z) {
        if (z<0)throw new ArithmeticException();
        long t=(long)Math.Sqrt(z);
        while ((t+1)*(t+1)<=z)t++;
        while (t*t>z)t--;
        return t;
    }

    // 去掉枢轴后，余项需得 M-K 分。对平方和与取整损失作线性下界。
    // ratio/Z0 是未定边的负斜率绝对值上限。w 为每个坐标的一阶系数的一半。
    static bool Reject(int g,long A,long B, long ratio, out int split,out long cut) {
        split=-1;cut=0;
        long T=U-A, L=0, Top=0, cost=0; int cap=0;
        Span<long> w=stackalloc long[g], h=stackalloc long[g];
        for (int i=0;i<g;i++) {
            L+=l[i]*m[i];Top+=u[i]*m[i];
            cost+=Z0*l[i]*m[i]*l[i];
            w[i]=Z0*l[i];
        }
        if (L>=T||Top<U-pad-B)return true;
        T=Math.Min(T,Top);
        long slack=T-L;
        long best=0;
        for (int i=0;i<g;i++) {
            long ui=Math.Min(u[i],l[i]+slack);
            h[i]=(ui-l[i])*m[i];
            for (int j=0;j<=i;j++) {
                long mult=(i==j?m[i]*(m[i]-1)/2:m[i]*m[j]);
                if (mult==0)continue;
                long uj=Math.Min(u[j],l[j]+slack);
                long initial=l[i]*l[j], f=initial%H;
                int k=(int)((ui*uj)/H);
                cap+=(int)(mult*k);
                // 边分已定时保留乘积的正线性项，未定时低估小数损失。
                if (k==initial/H) {
                    cost+=2*Z0*mult*f;
                    w[i]+=Z0*l[j]*(m[j]-(i==j?1:0));
                    if (i!=j)w[j]+=Z0*l[i]*m[i];
                } else {
                    long a=Math.Min(ratio,(Z0*f+H-1-f)/(H-f));
                    cost+=2*mult*Math.Min(Z0*f,a*(H-f));
                    w[i]-=(a*(l[j]+uj)+1)/2*(m[j]-(i==j?1:0));
                    if (i!=j)w[j]-=(a*(l[i]+ui)+1)/2*m[i];
                    long fi=(ui-l[i])*l[j],fj=(uj-l[j])*l[i];
                    int t=fi>=fj?i:j;
                    long quality=mult*Math.Max(fi,fj);
                    if (quality>best) {
                        best=quality;split=t;
                        cut=i==j?Root((initial/H+1)*H):(l[t]+(t==i?ui:uj))/2;
                        if (cut<=l[t]||cut>=u[t])cut=(l[t]+u[t])/2;
                    }
                }
            }
        }
        if (cap<M-K)return true;
        // 将余项总量放宽到 T，按 w 从小到大分配，得到全区间的下界。
        while (slack>0) {
            int t=-1;
            for (int i=0;i<g;i++) if (h[i]>0 && (t<0||w[i]<w[t]))t=i;
            if (t<0)throw new ArithmeticException("capacity");
            long v=Math.Min(slack,h[t]);
            cost+=2*v*w[t];h[t]=0;slack-=v;
        }
        return cost>=Z0*(T*T-2*H*(M-K));
    }

    static long exceptions;

    // 当参照向量的价格恰等于预算时，失分引理仅允许原向量等于它。
    // 逐坐标检验网格。若有一个坐标不在目标网格，就放弃这张证书，继续分支。
    // 最后只登记达到门槛且已合并的向量。即使不属于当前区间，它也是全局可行的构造。
    static readonly SortedSet<string> found = new SortedSet<string>(StringComparer.Ordinal);
    static bool verified;

    public static string[] Roots() {
        if (!verified)throw new InvalidOperationException("no completed proof");
        if (M==786)throw new InvalidOperationException("786 uses a mixed-radical proof");
        string[] rows = new string[found.Count];
        found.CopyTo(rows);
        return rows;
    }

    static bool Save(Span<int> q,int g,int d) {
        Span<int> r=stackalloc int[N];
        int total=0,p=0;
        for (int i=0;i<=g;i++) {
            long square=(long)grid*q[i]*q[i];
            int z=(int)Root(square/d);
            if ((long)z*z*d!=square)return false;
            for (int j=0;j<(i==g?1:m[i]);j++) {
                total+=z;
                r[p++]=z;
            }
        }
        if (p!=N||F*total*total!=C*grid)throw new ArithmeticException("grid equality");
        r.Sort();
        if (r[0]*r[1]<grid)return true;
        int score=0;
        for (int i=1;i<N;i++)for (int j=0;j<i;j++)score+=r[i]*r[j]/grid;
        if (score>=M) {
            r.Reverse();
            found.Add(string.Join(",",r.ToArray()));
        }
        return true;
    }

    static long anchored;
    // 试取总价不低于候选价的 q/√d。图中每条边的分数上限至少为 q_i q_j/d。
    // 若所有不足组都必然损失超过 gap 分，实数解只能等于这一参照向量。
    static bool Anchor(int g,long a,long b,int gap,long room) {
        if (gap>=N-1)return false;
        Span<int> q=stackalloc int[g+1], deg=stackalloc int[g+1];
        Span<int> nn=stackalloc int[size],dd=stackalloc int[size];
        int mT=0;
        for (int i=1;i<g;i++)if(m[i]>m[mT])mT=i;
        long mid=(l[mT]+Math.Min(u[mT],l[mT]+room))/2;
        int typ=(int)((mid*mid+H/2)/H);
        for (int rep=0;rep<3;rep++) {
            int d=rep==0?(int)F:(rep==1?typ:4*(int)F);
            if (d<1||d>12||rep==1&&typ==F||rep==2&&(d==typ||gap>6))continue;
            long T=Root(d*H);
            int sum=0;
            for (int i=0;i<=g;i++) {
                long x=i==g?(a+b)/2:(l[i]+Math.Min(u[i],l[i]+room))/2;
                q[i]=Math.Max(1,(int)((x*T+H/2)/H));
                sum+=q[i]*(i==g?1:m[i]);deg[i]=0;
            }
            if (F*sum*sum<C*d)continue;
            int et=0;
            for (int i=0;i<g;i++) {
                int hi=q[i];
                if (hi*q[g]<=d*label[i]) {deg[i]++;deg[g]+=m[i];et+=m[i];}
                for (int j=0;j<=i;j++) {
                    if (hi*q[j]>d*((Math.Min(u[i],l[i]+room)*Math.Min(u[j],l[j]+room))/H))continue;
                    if (i==j) {
                        deg[i]+=m[i]-1;et+=m[i]*(m[i]-1)/2;
                    } else {
                        deg[i]+=m[j];deg[j]+=m[i];et+=m[i]*m[j];
                    }
                }
            }
            int full=0,nfull=0,least=100000;
            for (int i=0;i<=g;i++)if(deg[i]==N-1) {
                full+=q[i]*(i==g?1:m[i]);nfull+=i==g?1:m[i];least=Math.Min(least,q[i]);
            }
            int p=0;
            for (int i=0;i<=g;i++) {
                for (int z=0;z<(i==g?1:m[i]);z++) {nn[p]=q[i];dd[p++]=deg[i];}
            }
            if (p!=N)throw new ArithmeticException();
            nn.Slice(0,N).Sort();
            dd.Slice(0,N).Sort();
            int qs=0,qb=0,bn=0,dg=0;
            bool ok=true;
            for (int t=1;t<=N;t++) {
                qs+=nn[N-t];dg+=dd[t-1];
                while (bn<N && qb+nn[bn]<=qs)qb+=nn[bn++];
                // t 是不足组大小，bn 是富余组大小的上界。先数边，再扣除可保住的边。
                int omit=t*Math.Min(N-t,bn);
                int must=Math.Max(dg-t*(t-1)/2,et-(N-t)*(N-t-1)/2)-omit;
                // 分成不足组内有全邻接点、没有全邻接点两种情况。
                int fullOmit=Math.Min(sum-full,qs)/least;
                int plus=Math.Min(N-1-Math.Min(N-t,bn), t*(nfull-fullOmit));
                must=Math.Max(must,plus);
                if (must<=gap) {
                    // 若至多丢 gap 条，反推不足组可选顶点和富余组的最小总权。
                    int allowed=0,eligible=0,needed=0;
                    for (int i=0;i<=g;i++)if(deg[i]<=Math.Min(N-t,bn)+gap) {
                        eligible+=(i==g?1:m[i]);
                        allowed+=q[i]*(i==g?1:m[i]);
                    }
                    for (int j=0;j<dd[t-1]-gap;j++)needed+=nn[j];
                    if (eligible<t||needed>allowed)continue;
                    ok=false;break;
                }
            }
            if (ok && (M==786 || F*sum*sum>C*d || Save(q,g,d)))return true;
        }
        return false;
    }

    // 收窄枢轴范围，检查行分、取整损失及失分边数。未判明则二分一组。
    static void Visit(int g,long a,long b,int depth) {

        nodes++;

        long low=0,high=0;
        for (int i=0;i<g;i++) {
            int k=label[i];
            a=Math.Max(a,(H*k-1)/u[i]);
            b=Math.Min(b,(H*(k+1)+l[i]-1)/l[i]);
            low+=m[i]*l[i];high+=m[i]*u[i];
        }
        b=Math.Min(b,U-low);
        a=Math.Max(a,U-pad-high-1);
        if (a>=b)return;

        long tot=0;
        int cap=0;
        Span<int> deg=stackalloc int[g],top=stackalloc int[g];
        long room=U-a-low;
        for (int i=0;i<g;i++) {
            deg[i]=top[i]=label[i];
            for (int j=0;j<g;j++) {
                int n=m[j]-(i==j?1:0);
                deg[i]+=n*(int)(l[i]*l[j]/H);
                top[i]+=n*(int)((Math.Min(u[i],l[i]+room)*Math.Min(u[j],l[j]+room))/H);
            }
            cap+=m[i]*top[i];
        }
        int diff=(cap+K)/2-M;
        if (diff<0)return;
        // 786 的等号区域。三类项的所有边上限均须不超过手证表。
        if (M==786&&N==27&&K==55&&diff==0) {
            int lowCount=0,midCount=0,largeCount=0;
            bool ok=true;
            for (int i=0;i<g;i++) {
                if (label[i]==1)lowCount+=m[i];
                if (label[i]==2)midCount+=m[i];
                if (label[i]==3)largeCount+=m[i];
                for (int j=0;j<=i;j++) {
                    if (i==j&&m[i]==1)continue;
                    long upperEdge=(Math.Min(u[i],l[i]+room)*Math.Min(u[j],l[j]+room))/H;
                    if (upperEdge>(label[i]*label[j]+1)/2)ok=false;
                }
            }
            if (ok&&lowCount==1&&midCount==21&&largeCount==4) {hits++;return;}
        }
        // 枢轴的 行分/项值 最大。其余各行至少为 deg 及 top-diff 中的较大者。
        for (int i=0;i<g;i++) {
            long lim=Math.Max(l[i],Math.Max(a*Math.Max(deg[i],top[i]-diff)/K,(H*label[i]-1)/b));
            if (lim>=u[i])return;
            tot+=m[i]*lim;
        }
        if (tot+a>=U)return;

        if (Reject(g,a,b,16,out int t,out long cut))return;
        if (Reject(g,a,b,4,out t,out cut))return;
        if (Reject(g,a,b,64,out t,out cut))return;
        if (diff<N && Anchor(g,a,b,diff,room)) {anchored++;return;}
        if (t<0||cut<=l[t]||cut>=u[t]||depth>150) {
            if (exceptions++<3) {
                Console.Write($"{K} n={N} t={a}..{b} depth={depth} ");
                for (int i=0;i<g;i++)Console.Write($"{m[i]}*{label[i]}:{l[i]}..{u[i]},");
                Console.WriteLine();
            }
            return;
        }
        // 先查整组落在某一半，再查所有非平凡的两半重数。递归结束恢复原数组。
        int r=m[t],z=label[t];
        long x=l[t],y=u[t];
        u[t]=cut;
        Visit(g,a,b,depth+1);
        u[t]=y;l[t]=cut;
        Visit(g,a,b,depth+1);
        if (r>1) {
            for (int j=g;j>t+1;j--) {l[j]=l[j-1];u[j]=u[j-1];m[j]=m[j-1];label[j]=label[j-1];}
            for (int h=1;h<r;h++) {
                l[t]=x;u[t]=cut;l[t+1]=cut;u[t+1]=y;
                m[t]=h;m[t+1]=r-h;label[t+1]=z;
                Visit(g+1,a,b,depth+1);
            }
            for (int j=t+1;j<g;j++) {l[j]=l[j+1];u[j]=u[j+1];m[j]=m[j+1];label[j]=label[j+1];}
        }
        l[t]=x;u[t]=y;m[t]=r;
    }

    // 按枢轴边分构造连续区间。除最小一项外，合并后的每项都至少为 1。
    static void Init(int g,long a,long b) {
        int f=0;
        for (int i=0;i<g;i++) {
            int cnt=sizes[i],z=values[i];
            long low=(H*z-1)/b,high=(H*(z+1)+a-1)/a;
            if (low<one && i==0) {
                m[f]=1; l[f]=low;u[f]=high;label[f++]=z; cnt--;
            }
            if (cnt>0) {
                low=Math.Max(low,one);
                if (high<=low)return;
                m[f]=cnt;l[f]=low;u[f]=high;label[f++]=z;
            }
        }
        if (Reject(f,a,b,16,out int sp,out long ct))return;
        if (Reject(f,a,b,4,out sp,out ct))return;
        if (Reject(f,a,b,64,out sp,out ct))return;
        stage++; Visit(f,a,b,0);
    }

    static int K,N;
    static long Z,R,V;
    static long all, leaf;
    static int[] sizes=new int[50], values=new int[50];
    static long[,] P=new long[101,101],Q=new long[101,101],W=new long[101,101];
    // n 个整数和为 s 的最小平方和。
    static int Low(int n,int s) {
        int k=s/n,h=s%n;
        return k*k*n+(2*k+1)*h;
    }
    // 逐种枚举枢轴边分 k 的重数。u、v、w 对应斜率 1、1/4、4 三条余量。
    // 第二条已乘 4；每次更新都扣除新增项和前缀的全部已知损失下界。
    static void Gen(int g,int n,int s,int low,long u,long v,long w) {
        all++;
        if (n==0) {
            if (s!=0)return;
            leaf++; Init(g,aa,bb); return;
        }
        if (n*low>s || Low(n,s)*D>Math.Min(u,Math.Min(v/4,w)))return;
        for (int k=(n==1?s:low);k*n<=s;k++) {
            long p=0,q=0,r=0;
            for (int i=0;i<g;i++) {
                int z=values[i],m=sizes[i];
                p+=m*P[k,z];q+=m*Q[k,z];r+=m*W[k,z];
            }
            values[g]=k;
            int t=(k==1 && F*(K+4)*(K+4)>4*C?1:n);
            for (int m=1;m<=t;m++) {
                int h=n-m,j=s-k*m;
                if (h==0 && j!=0 || j<h*(k+1)) continue;
                long sq=(long)m*k*k*D;
                long a=u-m*p-(long)m*(m-1)/2*P[k,k]-sq;
                long b=v-m*q-(long)m*(m-1)/2*Q[k,k]-4*sq;
                long c=w-m*r-(long)m*(m-1)/2*W[k,k]-sq;
                if (Math.Min(a,Math.Min(b/4,c))<(h==0?0:Low(h,j)*D))continue;
                sizes[g]=m;
                Gen(g+1,h,j,k+1,a,b,c);
            }
        }
    }

    // 对混根号预算 22√2+22/√5，先用相邻有理数夹住 √10，再检查取整。
    static void Check786() {
        long x=316227766, y=x+1, s=S*S;
        if (x*x>=100000000000000000L || y*y<=100000000000000000L ||
            5*(U-1)*(U-1)>=5324*s+968*x*10000L ||
            5*U*U<=5324*s+968*y*10000L || U*U>=C*s)
            throw new ArithmeticException("budget interval");
    }
    public static void Run(int m0) {
        verified=false;
        found.Clear();
        M=m0;
        pad=M==786?1:0;
        switch (M) {
        case 382: C=2500;F=3;U=50*S;break;
        case 444: C=961;F=1;U=31*S;break;
        case 535: C=2304;F=2;U=48*S;break;
        case 786: C=1678;F=1;U=40951398;Check786();break;
        case 787: C=5041;F=3;U=71*S;break;
        default:throw new ArgumentException();
        }
        grid=M==786?0:M==444?4:(int)F;
        H=F*S*S; D=F*4*M*M; one=Root(H-1);
        long R0=C-2*M*F;
        int nmin=(int)((C+R0-1)/R0),nmax=(int)Root(C/F);
        int first=nmin-1,last=(int)(2*M*R0/C);
        if (nmax>=size||last>=P.GetLength(0))throw new ArithmeticException("size");
        all=leaf=stage=nodes=anchored=hits=exceptions=0;
        for (K=first;K<=last; K++) {
            Z=C*K*K;
            // decimal 仅作精确整数乘法。V 严格大于 Z 乘以余项实际总和的平方。
            long root=(long)(Z*Math.Sqrt(C*(C-4*F*K)));
            decimal lim=(decimal)Z*Z*C*(C-4*F*K);
            while ((decimal)root*root>lim)root--;
            while ((decimal)(root+1)*(root+1)<=lim)root++;
            V=(Z*(C-2*F*K)+root)/(2*F)+1;
            R=V-D*K*K;
            long slack=V-2*(M-K)*Z;
            for (int i=1;i<=K;i++)for(int j=1;j<=K;j++) {
                long h=D*i*j%Z;
                P[i,j]=2*Math.Min(h,Z-h);
                Q[i,j]=2*Math.Min(4*h,Z-h);
                W[i,j]=2*Math.Min(h,4*(Z-h));
            }
            aa=(U-Root(U*U-4*H*K)-1)/2;bb=(U*K+2*M-1)/(2*M);
            for (N=nmin;N<=nmax;N++)Gen(0,N-1,K,1,slack+R,4*slack+R,slack+4*R);
        }
        Console.WriteLine($"M={M} K={first}..{last} gen={all} parts={leaf} selected={stage} nodes={nodes} anchor={anchored} mixed={hits} grid={grid} roots={found.Count} exceptions={exceptions}");
        if (exceptions!=0 || (M==786?hits==0:found.Count==0))throw new ArithmeticException("unresolved");
        verified=true;
    }
}
