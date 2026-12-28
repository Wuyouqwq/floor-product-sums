// For the proof and the meaning of each bound see edge-graphs.md.
// Compile with checked arithmetic. No external data or saved certificates.
using System;
using System.Collections.Generic;
using System.Text;

public sealed class OrdinaryGraphs {
    const long S = 65536, H = S*S, P = 1000000;
    const int D = 65536;
    static long Root(long x) {
        if (x < 0) throw new ArgumentOutOfRangeException();
        long n = (long)Math.Sqrt(x);
        while (n*n > x) --n;
        while ((n+1)*(n+1) <= x) ++n;
        return n;
    }
    readonly struct Box {
        public readonly int a,b,m,s;
        public readonly long l,u;
        public Box(int a,int b,int m) {
            this.a=a; this.b=b; this.m=m; s=a/D;
            l=Root(a*(H/D)); u=Root(b*(H/D)-1)+1;
        }
    }
    static int Cap(int b,int d) { return (int)(Root((long)b*d-1)/D); }
    int h,k,B,excess;
    long T,Q,roots,nodes,leaves,mats,graphs;
    Box[] G=new Box[32];
    int[] allowance=new int[8];
    // Bounds for a low giving t cross points, with and without a share of the highs.
    long[] prices=new long[80],normal=new long[80],basic=new long[80];
    long[] dp=new long[256],basicDP=new long[256];
    int LowMax(int g,long budget) {
        int size=0;
        for(int i=0;i<g;++i) {
            var e=G[i];
            for(long z=S;z<e.u;z+=S)
                for(int j=0;j<e.m;++j) {
                    normal[size]=S*z/e.l;
                    prices[size++]=S*z/e.u;
                }
        }
        Array.Sort(prices,0,size); Array.Sort(normal,0,size);
        long denom=Math.Max(S,budget), rem=denom%S;
        int r=(int)(denom/S);
        long sum=0;
        for(int i=0;i<size;++i) {
            sum+=normal[i];
            if(i>=r) sum-=normal[i-r];
            basic[i]=prices[i];
            prices[i]=Math.Max(prices[i],(sum*S+(i>=r?rem*normal[i-r]:0))/denom);
        }
        int max=0;
        for(int t=1;t<=B;++t) {
            long v=budget+1,w=v;
            for(int i=1;i<=Math.Min(t,size);++i) {
                v=Math.Min(v,dp[t-i]+prices[i-1]);
                w=Math.Min(w,basicDP[t-i]+basic[i-1]);
            }
            if(v>budget) break;
            dp[t]=v; basicDP[t]=w; max=t;
        }
        return max;
    }
    // High squares in [a/D,b/D), with all equal intervals grouped.
    void Visit(int g) {
        ++nodes;
        Span<ulong> free=stackalloc ulong[g]; free.Clear();
        Span<long> w=stackalloc long[g],room=stackalloc long[g];
        long lo=0,cost=0;
        int cap=0,s=-1,width=0;
        for(int i=0;i<g;++i) {
            var e=G[i];
            long x=e.m*e.l; lo+=x;
            if(lo>T) return;
            room[i]=e.m*(e.u-e.l); w[i]=x;
            cost+=x*x-e.m*(e.m-1)*e.s*H;
            cap+=e.m*(e.m-1)/2*e.s;
        }
        for(int i=0;i<g;++i) for(int j=0;j<i;++j) {
            var a=G[i]; var b=G[j];
            long z=Cap(a.b,b.b); cap+=a.m*b.m*(int)z;
            if((long)a.a*b.a>=z*z*D*D) {
                cost+=2*a.m*b.m*(a.l*b.l-z*H);
                w[i]+=b.m*b.l; w[j]+=a.m*a.l;
            } else {
                free[i]|=1UL<<j;
                if(a.b-a.a>width){width=a.b-a.a;s=i;}
                if(b.b-b.a>width){width=b.b-b.a;s=j;}
            }
        }
        if(cost>Q) return;
        long rem=T-lo;
        for(int i=0;i<g;++i) if(w[i]>rem)
            for(int j=0;j<i;++j) if((free[i]&(1UL<<j))!=0 && w[j]>rem) {
                var a=G[i]; var b=G[j];
                long baseLoss=a.l*b.l%H,dist=H-baseLoss;
                long t=Math.Min(1024*baseLoss/dist,
                    Math.Min(1024*(w[i]-rem)/(b.m*b.u),1024*(w[j]-rem)/(a.m*a.u)));
                if(t<=0) continue;
                w[i]-=(t*b.m*b.u+1023)/1024;
                w[j]-=(t*a.m*a.u+1023)/1024;
                cost+=2*a.m*b.m*(t*dist/1024);
                if(cost>Q) return;
            }
        if(cap+(rem<=T/2?rem*lo/H:T*T/(4*H))<B) return;
        while(rem>0) {
            int j=-1; long best=rem;
            for(int i=0;i<g;++i) if(room[i]>0 && w[i]<best){best=w[i];j=i;}
            if(j<0) break;
            long t=Math.Min(room[j],rem-best);
            rem-=t;room[j]=0;cost+=2*t*best;
            if(cost>Q) return;
        }
        if(cost+rem*rem>Q) return;
        for(int d=1;d<=7;++d) {
            int L=allowance[d];
            for(int i=0;i<g;++i) L-=G[i].m*(int)Root((long)d*G[i].a/D);
            if(L<0) return;
        }
        int max=LowMax(g,T-lo), spare=cap+max-B;
        if(spare<0) return;
        int span=width;
        if(spare>0 || width==0)
            for(int i=0;i<g;++i) if(G[i].b-G[i].a>span){span=G[i].b-G[i].a;s=i;}
        if(spare<=3 || span<=D/8 || (spare<=5 && span<=D/2)) {
            Leaf(g,T-lo,max,spare);
            return;
        }
        var e0=G[s];
        int l=e0.a,r=e0.b,m=e0.m,v=(l+r)/2;
        G[s]=new Box(l,v,m); Visit(g); G[s]=new Box(v,r,m); Visit(g);
        if(m>1) {
            for(int j=g;j>s+1;--j) G[j]=G[j-1];
            for(int j=1;j<m;++j) {
                G[s]=new Box(l,v,j); G[s+1]=new Box(v,r,m-j); Visit(g+1);
            }
            for(int j=s+1;j<g;++j) G[j]=G[j+1];
        }
        G[s]=e0;
    }
    void Gen(int g,int n,int a,int q,long lo,long hi,int labels) {
        if(n==0) {
            if(hi<T && (T-hi)*(T-hi)>Q-h*H) return;
            ++roots; Visit(g); return;
        }
        for(int i=a;i*n<=q;++i) {
            var e=new Box(i*D,(i+1)*D,1);
            int b=(int)(e.l/S);
            if(lo+n*e.l>T || labels+n*b>=k) break;
            for(int m=1;m<=n;++m) {
                G[g]=new Box(i*D,(i+1)*D,m);
                Gen(g+1,n-m,i+1,q-m*i,lo+m*e.l,hi+m*e.u,labels+m*b);
            }
        }
    }
    static readonly int[] rho={0,0,1000,950,829,666,466,250};
    void RunRows(int n,int j,int u) {
        k=n; B=k*(k-1)/2+j; T=k*S+(u*S+999)/1000; Q=T*T-2*B*H;
        allowance[1]=k-1;
        for(int d=2;d<=7;++d)
            allowance[d]=(int)(((Root(d*T*T)+1)*1000-S*rho[d])/(1000*S));
        // 2(Phi-B) <= 13.1044 - sqrt(8) T/S + Q/H
        excess=(int)((131044*H-28284*T*S+10000*Q)/(20000*H));
        for(h=1;h<k;++h) if((h+1)*Q>=T*T) Gen(0,h,1,(int)(Q/H),0,0,0);
    }

    // Enumerate exactly the prescribed demands, not necessarily the ordinary scores.
    readonly struct Row {
        public readonly int[] x;
        public readonly int v;
        public readonly long money;
        public Row(int[] a,int v,long c) { x=(int[])a.Clone(); this.v=v; money=c; }
    }
    Box[] box=new Box[32];
    int[] hiScore=new int[1024],loScore=new int[1024];
    long[] L=new long[32],U=new long[32],needHigh=new long[32];
    List<Row> lows=new List<Row>();
    List<int[]> cross=new List<int[]>();
    void Leaf(int g,long budget,int max,int spare) {
        ++leaves;
        int q=0;
        for(int i=g-1;i>=0;--i) for(int j=0;j<G[i].m;++j){
            box[q]=G[i]; L[q]=G[i].l; U[q++]=G[i].u;
        }
        for(int i=0;i<h;++i) for(int j=i+1;j<h;++j) {
            hiScore[i*h+j]=Cap(box[i].b,box[j].b);
            loScore[i*h+j]=(int)(Root((long)box[i].a*box[j].a)/D);
        }
        // A cross row is weakly decreasing. Its charge also pays for high increments.
        int minT=Math.Max(0,max-spare);
        long den=Math.Max(S,budget);
        int[] a=new int[h]; long[] z=new long[h];
        long MinPrice(long cost,int n) {
            int r=(int)(den/S);
            long sum=0;
            for(int j=0;j<n;++j) z[j]=Math.Max(cost,a[j]*H/L[j]);
            Array.Sort(z,0,n);
            for(int j=0;j<r;++j) sum+=j<n?z[n-1-j]:cost;
            return (sum*S+den%S*(r<n?z[n-1-r]:cost))/den;
        }
        lows.Clear();
        void LowRows(int i,int last,int v,long cost) {
            if(i==h || last==0) {
                if(v>0) {
                    long lc=MinPrice(cost,last==0?i-1:i);
                    if(lc+dp[Math.Max(0,minT-v)]<=budget) lows.Add(new Row(a,v,lc));
                }
                return;
            }
            int lim=Math.Min(Math.Min(last,max-v),(int)((U[i]-1)/S));
            for(int m=0;m<=lim;++m) {
                long next=Math.Max(cost,m*H/U[i]);
                if(next>budget || next>=S) break;
                a[i]=m;
                if(m==0) Array.Clear(a,i,h-i);
                LowRows(i+1,m,v+m,next);
            }
        }
        LowRows(0,max,0,0);
        void Rows(int t,long money) {
            if(t==0) { Graph(); return; }
            for(int r=0;r<lows.Count;++r) {
                var row=lows[r];
                if(row.v>t || row.money+dp[t-row.v]>money) continue;
                if(cross.Count>0) {
                    var prev=cross[cross.Count-1]; int i=0;
                    while(i<h && row.x[i]<=prev[i]) ++i;
                    if(i<h) continue;
                } else {
                    int i=0;
                    while(i<h-1 && row.x[i]<=hiScore[i*h+h-1]) ++i;
                    if(i<h-1) continue;
                }
                cross.Add(row.x);
                Rows(t-row.v,money-row.money);
                cross.RemoveAt(cross.Count-1);
            }
        }
        // Starting with all high caps, decrement at removable corners.
        void Drop(int limit,int rem,int extra) {
            if(rem<=max) {
                ++mats;
                long avail=T;
                for(int i=0;i<h;++i) needHigh[i]=L[i];
                for(int i=0;i<h;++i) for(int j=i+1;j<h;++j) {
                    long m=hiScore[i*h+j]*H;
                    needHigh[i]=Math.Max(needHigh[i],m/U[j]);
                    needHigh[j]=Math.Max(needHigh[j],m/U[i]);
                }
                for(int i=h-1;i>=0;--i) {
                    if(i<h-1) needHigh[i]=Math.Max(needHigh[i],needHigh[i+1]);
                    avail-=needHigh[i];
                }
                int t=max-rem;
                if(avail>=basicDP[t]) {
                    ulong used=0;
                    for(int r=0;r<h/2;++r) {
                        long best=0; ulong edge=0;
                        for(int i=0;i<h;++i) if(((used>>i)&1)==0)
                            for(int j=i+1;j<h;++j) if(((used>>j)&1)==0) {
                                long inc=Root(4*hiScore[i*h+j]*H)-needHigh[i]-needHigh[j];
                                if(inc>best){edge=(1UL<<i)|(1UL<<j);best=inc;}
                            }
                        if(best==0) break;
                        avail-=best;
                        used|=edge;
                        if(avail<basicDP[t]) break;
                    }
                    if(avail>=basicDP[t]) Rows(t,budget);
                }
            }
            if(rem==0) return;
            for(int pos=limit;pos>=1;--pos) {
                int i=pos/h,j=pos%h;
                if(i>=j || hiScore[pos]==0) continue;
                int w=hiScore[pos];
                int use=w<=loScore[pos]?1:0;
                if(use>extra) continue;
                if((j+1<h && hiScore[pos+1]==w) || (i+1<j && hiScore[pos+h]==w)) continue;
                --hiScore[pos];
                Drop(pos,rem-1,extra-use);
                ++hiScore[pos];
            }
        }
        Drop(h*h-1,spare,excess);
    }

    readonly struct Edge {
        public readonly int i,j,m;
        public Edge(int i,int j,int m) { this.i=i; this.j=j; this.m=m; }
    }
    HashSet<string> seen=new HashSet<string>();
    List<Edge> edges=new List<Edge>();
    long passed;
    void Graph() {
        ++graphs;
        int n=h+cross.Count;
        var s=new StringBuilder(); s.Append(h).Append(':');
        edges.Clear();
        int sum=0;
        for(int j=0;j<n;++j) {
            if(j>0) s.Append('/');
            for(int i=0;i<Math.Min(j,h);++i) {
                int m=j<h?hiScore[i*h+j]:cross[j-h][i];
                s.Append((char)(65+m)); sum+=m;
                if(m>0) edges.Add(new Edge(i,j,m));
            }
        }
        if(sum!=B) throw new InvalidOperationException("Demand sum");
        string key=s.ToString();
        if(!seen.Add(key)) return;
        if(Eliminate(n)) return;
        ++passed;
        Classify(n,key);
    }
    // Floating point only suggests weights. The actual test is integral.
    double[] Guide(int n,bool constrained,int rounds,out double[] w) {
        var mass=new double[n]; var self=new double[h];
        w=new double[edges.Count];
        for(int it=0;it<rounds;++it) {
            double delta=0;
            for(int r=0;r<edges.Count;++r) {
                var e=edges[r]; int i=e.i,j=e.j;
                double x=mass[i],y=mass[j];
                double a=Math.Max(-w[r],(Math.Sqrt((x-y)*(x-y)+4.0*e.m)-x-y)/2);
                mass[i]+=a; mass[j]+=a; w[r]+=a;
                delta=Math.Max(delta,Math.Abs(a));
            }
            if(constrained) for(int i=0;i<h;++i) {
                double a=Math.Max(-self[i],1-mass[i]);
                self[i]+=a; mass[i]+=a;
                delta=Math.Max(delta,Math.Abs(a));
            }
            if(delta<1e-12) break;
        }
        return mass;
    }
    bool Eliminate(int n) {
        double[] w;
        var m=Guide(n,true,90,out w);
        long[] free=new long[n];
        for(int i=0;i<n;++i) free[i]=P;
        long cost=0;
        for(int r=0;r<edges.Count;++r) {
            var e=edges[r];
            long a=Math.Min(free[e.i],Math.Max(0,(long)(w[r]*P/m[e.i])));
            long b=Math.Min(free[e.j],Math.Max(0,(long)(w[r]*P/m[e.j])));
            free[e.i]-=a; free[e.j]-=b;
            cost+=Root(4*e.m*a*b);
        }
        for(int i=0;i<h;++i) cost+=free[i];
        return cost*S>T*P;
    }

    // Find and verify the unique ordinary minimum. No coordinate is fixed to one.
    static long Gcd(long a,long b) { while(b!=0) {long r=a%b; a=b; b=r;} return a; }
    static bool Flow(long[,] cap,int end,long target) {
        int[] prev=new int[end+1], queue=new int[end+1];
        while(target>0) {
            for(int i=1;i<=end;++i) prev[i]=-1;
            int size=1;
            for(int p=0;p<size && prev[end]<0;++p) {
                int v=queue[p];
                for(int i=1;i<=end;++i) if(cap[v,i]>0 && prev[i]<0) {
                    prev[i]=v; queue[size++]=i;
                }
            }
            if(prev[end]<0) return false;
            long d=target;
            for(int i=end;i>0;i=prev[i]) d=Math.Min(d,cap[prev[i],i]);
            for(int i=end;i>0;i=prev[i]) {cap[prev[i],i]-=d; cap[i,prev[i]]+=d;}
            target-=d;
        }
        return true;
    }
    long[] classes=new long[8];
    bool Classify(int n,string key) {
        double[] w;
        double[] mass=Guide(n,false,2000,out w);
        long[] p=new long[n],q=new long[n],rad=new long[n],unit=new long[n];
        long den=1;
        for(int i=0;i<n;++i) {
            for(long b=1;b<=512;++b) {
                double v=mass[i]*mass[i]*b;
                long a=(long)Math.Round(v);
                if(a<1 || Math.Abs(v-a)>0.000001) continue;
                p[i]=a; q[i]=b;
                break;
            }
            if(p[i]==0) throw new InvalidOperationException("No rational guess "+key);
            long x=p[i]*q[i];
            unit[i]=1;
            for(long r=2;r*r<=x;++r) while(x%(r*r)==0) {x/=r*r; unit[i]*=r;}
            rad[i]=x;
            den=den/Gcd(den,q[i])*q[i];
        }
        int end=2*n+1;
        long total=0;
        long[,] cap=new long[end+1,end+1];
        for(int i=0;i<n;++i) {
            unit[i]*=den/q[i];
            cap[0,i+1]=cap[n+i+1,end]=unit[i];
            total+=unit[i];
        }
        foreach(var e in edges) {
            int i=e.i,j=e.j;
            long diff=p[i]*p[j]-(long)e.m*e.m*q[i]*q[j];
            if(diff<0) throw new InvalidOperationException("Infeasible "+key);
            if(diff>0) continue;
            if(rad[i]!=rad[j]) throw new InvalidOperationException("Radical");
            cap[i+1,n+j+1]=cap[j+1,n+i+1]=total;
        }
        if(!Flow(cap,end,total)) throw new InvalidOperationException("No flow "+key);
        for(int i=0;i<n;++i) if((i<h)!=(p[i]>=q[i])) {++classes[0];return true;}
        for(int d=2;d<=7;++d) {
            long b=0,err=0;
            for(int i=0;i<n;++i) {
                long u=Root(d*p[i]/q[i]);
                b+=u; err+=Root(d*p[i]*P*P/q[i])+1-u*P;
            }
            if(d==4 && b!=2*k+1) continue;
            if(err*1000<rho[d]*P) {++classes[d];return true;}
        }
        CheckResidual(n,p,q);
        ++classes[1];
        return false;
    }

    // All inequalities used at the last hand comparison.
    void CheckResidual(int n,long[] p,long[] q) {
        long lower=0,lowMass=0;
        for(int i=0;i<n;++i) {
            long x=Root(p[i]*P*P/q[i]);
            lower+=x;
            if(p[i]<q[i]) lowMass+=x+1;
            if(p[i]==q[i] && B==93) throw new InvalidOperationException("One at 93");
        }
        if(B==93 && lower>14788*(P/1000) && 2*lowMass<2700*(P/1000)) return;
        if((B==157 && lower>18932*(P/1000)) || (B==212 && lower>21860*(P/1000))) {
            foreach(var e in edges) if(e.m<=2 && p[e.i]*p[e.j]==e.m*e.m*q[e.i]*q[e.j])
                throw new InvalidOperationException("Small tight edge");
            return;
        }
        if(B==213 && n==12) {
            for(int i=0;i<n;++i) {
                long wanted=i==0?35*35:(i<=4?21*21:15*15);
                if(105*p[i]!=wanted*q[i]) throw new InvalidOperationException("Special list");
            }
            return;
        }
        throw new InvalidOperationException("Unhandled residual");
    }
    public static string Probe(int k,int j,int u) {
        var v=new OrdinaryGraphs();
        v.RunRows(k,j,u);
        return $"{k}+{j} T={u} {v.roots} {v.nodes} {v.leaves} {v.mats} {v.graphs} {v.seen.Count} {v.passed} [{string.Join(",",v.classes)}]";
    }
    public static void Run() {
        int[,] data={{12,1,751},{12,2,713},{13,4,888},{14,2,857},{17,1,674},
                     {18,4,949},{21,2,907},{21,3,908},{21,4,918},{21,5,917}};
        for(int i=0;i<data.GetLength(0);++i)
            Console.WriteLine(Probe(data[i,0],data[i,1],data[i,2]));
    }
}
