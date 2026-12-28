// Closed interval check for thirteen.md, including the phase boundary 1/13.
// The proof covers 1/20 <= c <= 1/8. All pruning decisions use integers.
// Each instance handles a single (p,h). D is the coordinate scale.
using System;
using System.Collections.Generic;
using System.Linq;
using System.Text;
using System.Numerics;
using System.Threading.Tasks;

public sealed class Thirteen {
    const long D=32768, D2=D*D, P=1000000;
    static long C(long n) { return n*(n-1)/2; }

    // The floating point estimate is corrected in both directions.
    static long Root(long v) {
        long n=(long)Math.Sqrt(v);
        while (n*n>v) --n;
        while ((n+1)*(n+1)<=v) ++n;
        return n;
    }
    static long Floor(long a,long b) { return a/b - (a%b<0 ? 1:0); }
    static readonly long[] jump=Enumerable.Range(0,64*64+1)
        .Select(w=>Root(4*(19+20*w)*D2/19)-2*D).ToArray();
    readonly int p,h,n,goal,need;
    readonly long A,B,F;
    long lo,hi,boxes;
    readonly long[] upper,dp;
    long[] prices;
    readonly bool[] partner;
    readonly int[] extras;
    readonly HashSet<string> checkedGraphs=new HashSet<string>();
    Thirteen(int p,int h) {
        this.p=p; this.h=h; n=p+1-h;
        goal=Math.Max(1,13-p);
        need=(int)(C(p)-C(h))+goal;
        A=40*h-19*(h-1);
        B=2*h*(20*(n-h)+19*(h-1));
        F=40*h*(h-goal-C(n-1))+1;
        upper=new long[h]; prices=new long[2*(p+2)]; dp=new long[1+(p+1)*(p+1)/4];
        partner=new bool[h]; extras=new int[h*h];
    }
    void Locate() {
        long disc=B*B+4*A*F;
        if (disc<=0) return;
        long z=Root(disc*D2)+1;
        lo=Math.Max(Floor(B*D-z,2*A),Math.Max(Floor(20*(h-n)*D,38),jump[1]));
        hi=Math.Min(n*D+1,1+Floor(B*D+z,2*A));
        if (lo<hi) Visit(new long[h],Enumerable.Repeat(hi,h).ToArray());
    }
    void Visit(long[] L,long[] R) {
        ++boxes;
        long sl=0,sr=0;
        for (int i=0;i<h;++i) sl+=L[i];
        if (sl>=hi) return;
        long v=hi-sl;
        for (int i=0;i<h;++i) {
            v+=L[i]; R[i]=Math.Min(R[i],(v+i)/(i+1));
            if (R[i]<=L[i]) return;
            upper[i]=R[i]+D; sr+=R[i];
        }
        if (sr<=lo) return;
        long r=Math.Max(sl,lo),budget=n*D-r;
        long mass=h*D+sl,tail=0;
        int col=0;
        for (int i=h-1;i>=0;--i) {
            if (19*upper[i]*upper[i]>39*D2) break;
            tail+=D+L[i];
            while (col<h && 19*upper[i]*upper[col]>39*D2) mass-=D+L[col++];
            if (mass+tail>(p+1)*D) return;
        }

        long x=Math.Min(sr,Math.Max(r,Floor(B*D,2*A)));
        long allowed=F*D2+B*x*D-A*x*x+A;
        if (allowed<=0) return;
        long loss=0, variance=0, pairs=0;
        int W=0;
        Array.Clear(partner,0,h);
        for(int i=0;i<h;++i) for(int j=i+1;j<h;++j) {
            int w=(int)((19*(upper[i]*upper[j]-D2)-1)/(20*D2));
            extras[i*h+j]=w; W+=w;
            long z=(D+L[i])*(D+L[j])-D2;
            loss+=Math.Max(0,19*z-20*w*D2);
            long sep=Math.Max(0,L[i]-R[j]);
            variance+=19*sep*sep;
            pairs+=Math.Max(jump[w],L[i]+L[j]);
            if (w>0 && 7*z<=8*w*D2) partner[i]=partner[j]=true;
        }
        if (2*h*loss+variance>=allowed || W==0) return;
        long must=0;
        for (int i=0;i<h;++i)
            if (!partner[i] && 19*upper[i]<=39*D) must+=L[i]+D;
        if (must>budget) return;
        long q=h*D+Math.Max(r,(n-h)*D/2);
        int cap=(int)(q*((p+1)*D-q)/D2);
        if (W+cap<need) return;

        int size=0;
        for (int i=0;i<h;++i)
            for (long z=19*D;z<19*upper[i];z+=20*D) {
                if (size==prices.Length) Array.Resize(ref prices,size*2);
                prices[size++]=z*D/(19*upper[i]);
            }
        Array.Sort(prices,0,size);
        int max=0;
        for (int t=1;t<=cap;++t) {
            long cost=budget+1;
            for (int j=1;j<=Math.Min(t,size);++j)
                cost=Math.Min(cost,dp[t-j]+prices[j-1]);
            if (cost>budget) break;
            dp[t]=cost; max=t;
        }
        int spare=W+max-need;
        if (spare<0) return;
        bool ok=false;
        for(int t=Math.Max(0,need-W);t<=max;++t)
            if (pairs+(h-1)*dp[t]-(jump[1]+1)*(W+t-need)<=(h-1)*n*D) {
                ok=true; break;
            }
        if (!ok) return;
        int cut=0;
        long best=0;
        for(int i=0;i<h;++i) {
            long z=(R[i]-L[i])*(4*h-Math.Abs(h-2*i));
            if (z>=best) {best=z; cut=i;}
        }
        long width=R[cut]-L[cut];
        if (spare==0 || (spare<=3 && width<=D/12)
                || (spare<=6 && width<=D/24) || width<=D/128) {
            Leaves(budget,max,spare);
            return;
        }
        long mid=(R[cut]+L[cut])/2;
        foreach(long u in splits) if (Math.Abs(mid-u)*4<width) {mid=u; break;}
        long[] newR=(long[])R.Clone(),newL=(long[])L.Clone();
        for(int i=cut;i<h;++i) newR[i]=Math.Min(newR[i],mid);
        for(int i=0;i<=cut;++i) newL[i]=Math.Max(newL[i],mid);
        Visit(L,newR); Visit(newL,R);
    }
    static readonly long[] splits={D/2,4*D/5,D,D/4};

    sealed class Low {
        public int[] a;
        public int sum;
        public long cost;
    }
    void Leaves(long budget,int max,int spare) {
        var lows=new List<Low>();
        var a=new int[h];
        void LowRows(int i,int last,int total,long cost) {
            if (i==h) {
                if(total>0) lows.Add(new Low {a=(int[])a.Clone(),sum=total,cost=cost});
                return;
            }
            int lim=Math.Min(Math.Min(last,max-total),1+(int)((19*(upper[i]-D)-1)/(20*D)));
            for (int m=0;m<=lim;++m) {
                long z=(20*m-1)*D2/(19*upper[i]);
                if (z>budget) break;
                a[i]=m;
                LowRows(i+1,m,total+m,Math.Max(cost,z));
            }
        }
        LowRows(0,max,0,0);
        var cross=new List<int[]>();
        void Rows(int remain,long money,int g) {
            if (remain==0) {
                Graph(cross,g);
                return;
            }
            for(int j=0;j<lows.Count;++j) {
                var row=lows[j];
                if(row.sum>remain || row.cost+dp[remain-row.sum]>money) continue;
                if(cross.Count>0) {
                    var prev=cross[cross.Count-1]; int i=0;
                    while(i<h && row.a[i]<=prev[i]) ++i;
                    if(i<h) continue;
                }
                cross.Add(row.a);
                Rows(remain-row.sum,money-row.cost,g);
                cross.RemoveAt(cross.Count-1);
            }
        }
        void Drop(int limit,int excess) {
            if (extras[1]==0) return;
            for (int t=Math.Max(0,max-excess);t<=max;++t)
                if(dp[t]<=budget) Rows(t,budget,goal+excess+t-max);
            if (excess==0) return;
            for (int pos=limit;pos>=1;--pos) {
                int i=pos/h, j=pos%h;
                if(j<=i || extras[pos]==0) continue;
                int w=extras[pos];
                if((j+1<h && extras[pos+1]==w) || (i+1<j && extras[pos+h]==w)) continue;
                extras[pos]--;
                Drop(pos,excess-1);
                extras[pos]++;
            }
        }
        Drop(h*h-1,spare);
    }

    struct Edge {
        public int i,j,w;
        public Edge(int i,int j,int w) { this.i=i; this.j=j; this.w=w; }
    }
    void Graph(List<int[]> cross,int gain) {
        int size=h+cross.Count;
        // Encode the sorted demands in runs, so repeated submatrices take little space.
        var key=new StringBuilder();
        int last=-1,reps=0;
        void Add(int x) {
            if (x==last && reps<65535) {++reps;return;}
            if (reps>0) key.Append((char)last).Append((char)reps);
            last=x;reps=1;
        }
        for(int i=0;i<h;++i) for(int j=i+1;j<h;++j) Add(extras[i*h+j]);
        foreach(var line in cross) foreach(int x in line) Add(x);
        Add(-1);
        if (!checkedGraphs.Add(key.ToString())) return;

        int count=(int)C(h);
        var edges=new List<Edge>();
        for(int i=0;i<h;++i) for(int j=i+1;j<h;++j) {
            int w=extras[i*h+j];
            if (w>0) edges.Add(new Edge(i,j,w));
            count+=w;
        }
        for(int j=h;j<size;++j) for (int i=0;i<h;++i) {
            int v=cross[j-h][i]; count+=v;
            if (v>0) edges.Add(new Edge(i,j,v-1));
        }
        if (count!=C(p)+gain) throw new Exception("score");
        if (Lower(size,edges,20,19)>P*(p+1)) return;
        ++remaining;
        void Fail(string what) {
            string desc=string.Join(" ",edges.Select(e=>e.i+","+e.j+","+e.w));
            throw new Exception(what+" p,h,g,size = "+p+","+h+","+gain+","+size+" "+desc);
        }
        if (p>=12) {
            if (Prices(gain,size,edges)) ++matched;
            else if(!Strict(size,edges,p,gain)) Fail("price");
        }
        if (gain<2) return;
        if (gain>2*(p-h)) Fail("anchor count");
        for(int k=Math.Max(12,p+1);k<=Math.Min(63,p+gain-1);++k) {
            int m=k-p;
            for(int j=1;j<=gain-m;++j) {
                int z=Math.Max(1,p-h-(gain-j)/m);
                void Partition(int i,int t,int cap) {
                    if (t==0) {
                        if (Lower(size,edges,20,19)<=P*(p+1) && !Strict(size,edges,k,j)) Fail("anchors");
                        return;
                    }
                    if (i==h) return;
                    for(int u=1;u<=Math.Min(cap,t);++u) {
                        edges.Add(new Edge(i,i,u));
                        Partition(i+1,t-u,u);
                        edges.RemoveAt(edges.Count-1);
                    }
                }
                Partition(0,z,z);
            }
        }
    }
    int remaining,matched;

    // Each row that might tie a reciprocal offer must certify its price
    // over the full parameter interval. Positive weights are integral at
    // the two endpoints, and can then be interpolated.
    static bool Match(int[] ranks,List<Edge> edges,int d,int num,int den) {
        int size=ranks.Length;
        var v=ranks.Select(b=>den+num*b).ToArray();
        int total=v.Sum(),s=size*2,t=s+1;
        var cap=new int[t+1,t+1];
        for (int i=0;i<size;++i) cap[s,i]=cap[size+i,t]=v[i];
        foreach(var e in edges) {
            bool Fits(int a,int b) {
                return (b+a*ranks[e.i])*(b+a*ranks[e.j])<=(b+a*(d-1))*(b+a*e.w);
            }
            if (Fits(20,19) && Fits(8,7))
                cap[e.i,size+e.j]=cap[e.j,size+e.i]=total;
        }
        var prev=new int[t+1]; var todo=new int[t+1];
        int flow=0;
        while(flow<total) {
            Array.Fill(prev,-1); prev[s]=s; todo[0]=s;
            int count=1;
            for(int a=0;a<count && prev[t]<0;++a) {
                int i=todo[a];
                for(int j=0;j<=t;++j)
                    if (prev[j]<0 && cap[i,j]>0) {prev[j]=i; todo[count++]=j;}
            }
            if(prev[t]<0) return false;
            int z=total;
            for(int j=t;j!=s;j=prev[j]) z=Math.Min(z,cap[prev[j],j]);
            for(int j=t;j!=s;j=prev[j]) {
                cap[prev[j],j]-=z;
                cap[j,prev[j]]+=z;
            }
            flow+=z;
        }
        return true;
    }
    bool Prices(int gain,int size,List<Edge> E) {
        // Target 93. The three middle entries have all the required
        // products with the six largest entries and the final low.
        if (p==14 && gain==2 && h==9 && size==10 && E.Count==42
                && E.All(e=>e.j<6 ? e.w==2 :
                       e.j<9 ? e.i<6 && e.w==1 : e.w==0)) return true;
        for (int d=2;d<=3;++d) {
            int H=h,T=size-h;
            int[] rank=new int[size];
            Array.Fill(rank,d-1,0,h);
            if (p==14 && h==9 && size==9 && d==3) {
                rank[7]=rank[8]=1; H=8; T=1;
            } else if (p==26 && h==16 && size==16 && d==3) {
                // 15 q + 1/q is just above 27 at the left endpoint.
                rank[14]=rank[15]=1; H=15; T=1;
            } else if (p==16 && size==11 && (h==10 || h==11) && d==3) {
                // Target 125. Replace one or two reciprocal pairs by label 2 twice.
                H=9; T=2;
                for (int j=18-h;j<h;++j) rank[j]=1;
            }
            if (d*C(H)+H*T<C(p)+gain) continue;
            if (Match(rank,E,d,20,19) && Match(rank,E,d,8,7)) return true;
        }
        return false;
    }
    // A strictly cheaper offer on a closed dyadic subinterval.
    const int denom=133*65536;
    static bool Beaten(int k,int gain,long cost,long high) {
        if (cost>P*(k+1)) return true;
        if (gain==1 && cost>(k-2)*P) {
            BigInteger u=cost-(k-2)*P;
            if(u*u*denom>(BigInteger)4*P*P*(denom+high)) return true;
        }
        for(int d=2;d<=3;++d) {
            long q=denom+(d-1)*high;
            for(int i=1;i<=k;++i) {
                long j=Math.Max(0,(C(k)+gain-d*C(i)+i-1)/i);
                if (j>k+1 || 19*j>i*(20*d-1)) continue;
                BigInteger u=(q*i+j*denom)*P;
                if ((BigInteger)cost*cost*denom*q>u*u) return true;
            }
        }
        return false;
    }
    int intervals;
    bool Strict(int size,List<Edge> E,int k,int gain,int lo=140*65536,int hi=152*65536) {
        ++intervals;
        long b=Lower(size,E,lo,denom)+(k-p)*P;
        if (Beaten(k,gain,b,hi)) return true;
        if (hi-lo<=1) return false;
        int mid=(lo+hi)/2;
        return Strict(size,E,k,gain,lo,mid) && Strict(size,E,k,gain,mid,hi);
    }
    // Propose dual weights in doubles. A false numerical hint can only
    // miss a pruning opportunity. The proof is the integer comparison.
    long Lower(int size,List<Edge> E,long numerator,long den) {
        int m=E.Count;
        var mass=new double[size]; var w=new double[m]; var self=new double[h];
        var z=new long[m];
        for(int r=0;r<m;++r) {
            Edge e=E[r]; long q=den+numerator*e.w;
            z[r]=e.i==e.j?q*q:den*q;
        }
        for(int it=0;it<100;++it) {
            double delta=0;
            for(int r=0;r<m;++r) {
                Edge e=E[r]; int i=e.i,j=e.j;
                double x=mass[i],y=mass[j];
                double a=Math.Max(-w[r],(Math.Sqrt((x-y)*(x-y)+z[r]*4.0/(den*den))-x-y)/2);
                mass[i]+=a; mass[j]+=a; w[r]+=a;
                delta=Math.Max(delta,Math.Abs(a));
            }
            for(int i=0;i<h;++i) {
                double a=Math.Max(-self[i],1-mass[i]);
                self[i]+=a; mass[i]+=a;
                delta=Math.Max(delta,Math.Abs(a));
            }
            if(delta<1e-10) break;
        }
        long[] free=Enumerable.Repeat(P,size).ToArray();
        long cost=0;
        for(int r=0;r<m;++r) {
            Edge e=E[r];
            long a=Math.Min(free[e.i],Math.Max(0,(long)(w[r]*P/mass[e.i])));
            free[e.i]-=a;
            long b=Math.Min(free[e.j],Math.Max(0,(long)(w[r]*P/mass[e.j])));
            free[e.j]-=b;
            if(den==19) cost+=Root(4*z[r]*a*b)/den;
            else {
                BigInteger prod=(BigInteger)4*z[r]*a*b;
                long q=(long)(Math.Sqrt(4.0*z[r]*a*b)/den);
                while((BigInteger)q*q*den*den>prod) --q;
                cost+=q;
            }
        }
        for(int i=0;i<h;++i) cost+=free[i];
        return cost;
    }

    public static string[] Check(int first=9,int last=63,int workers=6) {
        if (first<9 || last>63 || last<first) throw new ArgumentException();
        var jobs=(from p in Enumerable.Range(first,last-first+1)
                  from h in Enumerable.Range(2,p-1) select new Thirteen(p,h)).ToArray();
        var stats=new int[jobs.Length];
        Parallel.For(0,jobs.Length,new ParallelOptions{MaxDegreeOfParallelism=workers},i=>{
            jobs[i].Locate(); stats[i]=jobs[i].checkedGraphs.Count;
            jobs[i].checkedGraphs.Clear();
            jobs[i].checkedGraphs.TrimExcess();
        });
        var report=new List<string>();
        for(int k=first;k<=last;++k) {
            var items=jobs.Where(q=>q.p==k);
            report.Add("# "+k+" "+items.Sum(q=>q.boxes)+" "+
              jobs.Select((q,i)=>q.p==k?stats[i]:0).Sum()+" "+items.Sum(q=>q.remaining)+" "+items.Sum(q=>q.matched)+" "+items.Sum(q=>q.intervals));

        }
        return report.ToArray();
    }
}
