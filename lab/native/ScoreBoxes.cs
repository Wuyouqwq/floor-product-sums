using System;
using System.Collections.Generic;
// 逐段覆盖连续实数。由 verify_unrestricted.py 以 PowerShell 的 /checked 选项调用。
// G 内的 (a,b,m) 表示 m 项满足 a/D <= x^2 < b/D，组按坐标升序排列。
public static class ScoreBoxes {
    const int D=256;
    static HashSet<string> seen=new HashSet<string>();
    static int Width;
    // 最后仅送出每格的必要上下限。反向输出坐标，令上三角表按行列递减。
    static void Report(int g) {
        int[] l=new int[N], h=new int[N];
        int j=N;
        for(int i=0;i<g;i++) {
            var (a,b,m)=G[i];
            for(int z=0;z<m;z++) { --j; l[j]=a; h[j]=b; }
        }
        if(j!=0) throw new ArithmeticException("dimension");
        int e=N*(N-1)/2, k=0;
        byte[] row=new byte[2*e];
        for(int left=0;left<N;left++) for(int right=left+1;right<N;right++) {
            row[k]=(byte)Math.Max(1,R[l[left]*l[right]/(D*D)]);
            row[k+e]=(byte)R[(h[left]*h[right]-1)/(D*D)];
            k++;
        }
        string val=Convert.ToBase64String(row);
        if(seen.Add(val)) Console.WriteLine($"{M} {N} {val}");
        if(seen.Count>250000) throw new Exception("too many intervals");
    }
    const long S=100000, H=S*S;
    static int[] L=new int[128*D+1], R=new int[128*128+1];
    static (int a,int b,int m)[] G=new (int,int,int)[46];
    static int M,N;
    static long B,Q,roots,nodes,hits;

    static int Root(long z) {
        int l=0,u=1200000;
        while(l+1<u){
            int r=(l+u)/2;
            if((long)r*r<=z) l=r;
            else u=r;
        }
        return l;
    }

    static void Visit(int g) {
        nodes++;
        Span<long> w=stackalloc long[g], h=stackalloc long[g];
        long lo=0,hi=0,cost=0;
        int cap=0,p=0,p7=0,p11=0,p16=0;

        for(int i=0;i<g;i++) {
            var (a,b,m)=G[i];
            if(p<7) p7=b;
            if(p<11) p11=b;
            if(p<16) p16=b;
            p+=m;
            lo+=m*L[a];
            hi+=m*(L[b]+1);
            w[i]=m*L[a];
            h[i]=m*(L[b]+1-L[a]);
            cost+=w[i]*w[i];
            cap+=m*(m-1)/2*(a/D);
        }
        if(lo>B||hi<=B) return;

        // 两个特殊区域的等号由跨组乘积和确定，见《213 分和 381 分》。
        int top=G[g-1].b;
        if(M==213&&N==12&&p7<=3*D&&p11<=5*D&&top<=12*D ||
           M==381&&N==19&&G[0].b<=D&&p16<=3*D&&
           top<=6*D&&p16*top<=16*D*D) {
            hits++;
            return;
        }

        // cost 是已固定边的取整损失加平方和的下界，w 是余量的线性系数。
        cost-=2*cap*H;
        int s=-1,width=Width;

        for(int i=0;i<g;i++) for(int j=0;j<i;j++) {
            var (a,b,m)=G[i];
            var (c,d,r)=G[j];
            int k=R[(b*d-1)/(D*D)];
            if(k==0) return;
            cap+=m*r*k;

            if(a*c>=k*k*D*D) {
                cost+=2*m*r*((long)L[a]*L[c]-k*H);
                w[i]+=r*L[c];
                w[j]+=m*L[a];
            } else {
                if(b-a>width||b-a==width&&i<s){
                    s=i;
                    width=b-a;
                }
                if(d-c>width||d-c==width&&j<s){
                    s=j;
                    width=d-c;
                }
            }
        }

        if(cap<M||cost>Q) return;

        // 同组总量的剩余部分先放入权重最小的组，放宽二次约束仍能严格排除。
        while(lo<B) {
            int j=-1;
            for(int i=0;i<g;i++)
                if(h[i]>0&&(j<0||w[i]<w[j])) j=i;
            long z=Math.Min(B-lo,h[j]);
            h[j]=0;
            cost+=2*w[j]*z;
            lo+=z;
            if(cost>Q) return;
        }

        if(s<0) {
            if(M==213||M==381) throw new Exception("unresolved");
            Report(g);
            return;
        }

        // 一整组落在任一半区，或两半各有正项。递归后必须还原父组。
        var (l,u,t)=G[s];
        int v=(l+u)/2;
        G[s]=(l,v,t);
        Visit(g);
        G[s]=(v,u,t);
        Visit(g);

        if(t>1) {
            for(int j=g;j>s+1;j--) G[j]=G[j-1];
            for(int j=1;j<t;j++){
                G[s]=(l,v,j);
                G[s+1]=(v,u,t-j);
                Visit(g+1);
            }
            for(int j=s+1;j<g;j++) G[j]=G[j+1];
        }
        G[s]=(l,u,t);
    }

    static void Gen(int g,int n,int a,int q,long lo,long hi) {
        // 从整数平方部分之和不超过 Q/H 的所有分拆出发。最多一项小于 1。
        if(n==0){
            if(hi>B){
                roots++;
                Visit(g);
            }
            return;
        }

        for(int k=a;k*n<=q && lo+n*L[k*D]<=B;k++)
            for(int m=1;m<=(k==0?1:n);m++) {
                G[g]=(k*D,(k+1)*D,m);
                Gen(g+1,n-m,k+1,q-k*m,
                    lo+m*L[k*D],
                    hi+m*(1+L[(k+1)*D]));
            }
    }

    public static void Run(int m, long scaledBudget, long slack, int n0, int width) {
        for(int i=0;i<L.Length;i++) L[i]=Root(i*H/D);
        for(int i=0;i<R.Length;i++) R[i]=Root(i);
        M=m; B=scaledBudget; Q=slack; Width=width;
        if(Q<0 || Q>=128*H || B>=46*S || n0<2 || Width<1 || Width>D) throw new ArgumentException();
        roots=nodes=hits=0;
        seen.Clear();
        for(N=n0;N<=B/S;N++)
            Gen(0,N,0,(int)(Q/H),0,0);
        Console.WriteLine($"# {M} {roots} {nodes} {hits} {seen.Count}");
    }
}
