using System;


// Fixed c = 1/65. See at381.md. Run with /checked, using one thread.
public sealed class At381 {
  const long S=1048576,H=S*S,T=(28941740*S+999999)/1000000,Q=T*T-762*H;
  const int D=65536;
  static long Root(long x) {
    long q=(long)Math.Sqrt(x);
    while(q*q>x)--q;
    while((q+1)*(q+1)<=x)++q;
    return q;
  }
  // m highs in [a/D,b/D) in the variable (64*x*x+1)/65.
  readonly struct Box {
    public readonly int a,b,m,s;
    public readonly long l,u,v,w;
    public Box(int a,int b,int m) {
      this.a=a; this.b=b; this.m=m; this.s=a/D;
      v=65L*a-D; w=65L*b-D;
      l=Root(v*(H/(64*D))); u=Root(w*(H/(64*D)))+1;
    }
  }
  Box[] G=new Box[32];
  static int Cap(long product) {return (int)((Root(product-1)+D)/(65*D));}
  int h;
  long roots,nodes,region;
  long[] prices=new long[80],normal=new long[80],dp=new long[382];
  // Lower prices against the upper endpoints and shared charges
  // against the lower endpoints. The two sorted orders may differ.
  int LowMax(int g,long budget) {
    int size=0;
    for(int i=0;i<g;++i) {
      var e=G[i];
      for(long z=S;z<e.u;z+=65*S/64)
        for(int j=0;j<e.m;++j){normal[size]=S*z/e.l;prices[size++]=S*z/e.u;}
    }
    Array.Sort(prices,0,size); Array.Sort(normal,0,size);
    long denom=Math.Max(S,budget), integral=denom/S, rem=denom%S;
    int r=(int)integral;
    long sum=0;
    for(int i=0;i<size;++i) {
      sum+=normal[i];
      if(i>=r)sum-=normal[i-r];
      prices[i]=Math.Max(prices[i],(sum*S+(i>=r?rem*normal[i-r]:0))/denom);
    }
    int max=0;
    for(int t=1;t<382;++t) {
      long cost=budget+1;
      for(int i=1;i<=Math.Min(t,size);++i)cost=Math.Min(cost,dp[t-i]+prices[i-1]);
      if(cost>budget)break;
      dp[t]=cost; max=t;
    }
    return max;
  }
  void Visit(int g) {
    ++nodes;
    Span<int> free=stackalloc int[g]; free.Clear();
    Span<long> w=stackalloc long[g],room=stackalloc long[g];
    long lo=0,cost=0;
    // Linear lower bound on 65 times the defect of the highs.
    int cap=0,s=-1,width=0;
    for(int i=0;i<g;++i) {
      var e=G[i];
      long x=e.m*e.l; lo+=x;
      if(lo>T)return;
      room[i]=e.m*(e.u-e.l); w[i]=65*x;
      cost+=65*(x*x-e.m*(e.m-1)*e.s*H);
      cap+=e.m*(e.m-1)/2*e.s;
    }
    for(int i=0;i<g;++i)for(int j=0;j<i;++j) {
      var a=G[i];var b=G[j];
      long k=Cap(a.w*b.w),z=65*k*D-D;
      cap+=a.m*b.m*(int)k;
      bool fixedPair=a.v*b.v>=z*z;
      long coeff=fixedPair?65:1;
      cost+=2*a.m*b.m*coeff*(a.l*b.l-(fixedPair?k:1)*H);
      w[i]+=coeff*b.m*b.l; w[j]+=coeff*a.m*a.l;
      if(!fixedPair) {free[i]|=1<<j;
        if(a.b-a.a>width){width=a.b-a.a;s=i;}
        if(b.b-b.a>width){width=b.b-b.a;s=j;}
      }
    }
    if(cost>65*Q)return;
    long rem=T-lo;
    // Retain part of the rounding loss on ambiguous group pairs.
    // Spend only slopes beyond 65*rem.
    for(int i=0;i<g;++i)if(w[i]>65*rem)for(int j=0;j<i;++j)if((free[i]&(1<<j))!=0 && w[j]>65*rem){
        var a=G[i];var b=G[j];
        long baseLoss=(64*a.l*b.l+H)%(65*H), dist=65*H-baseLoss;
        long t=Math.Min(64*baseLoss/dist,Math.Min((w[i]-65*rem)/(b.m*b.u),(w[j]-65*rem)/(a.m*a.u)));
        if(t<=0)continue;
        w[i]-=t*b.m*b.u;w[j]-=t*a.m*a.u;
        cost+=2*a.m*b.m*(t*dist/64);
        if(cost>65*Q)return;
    }
    if(cap+(rem<=T/2?rem*lo/H:211)<381)return;
    // Fill the cheapest slopes, allowing outward rounding at the last unit.
    while(rem>0) {
      int j=-1;long best=65*rem;
      for(int i=0;i<g;++i)if(room[i]>0&&w[i]<best){best=w[i];j=i;}
      if(j<0)break;
      long t=Math.Min(room[j],rem-best/65);
      rem-=t;room[j]=0;cost+=2*t*best-65;
      if(cost>65*Q)return;
    }
    if(cost+65*rem*rem>65*Q)return;
    int max=LowMax(g,T-lo); if(cap+max<381)return;
    // Only the region proved by hand may remain.
    if(h==18&&100*G[0].a>=199*D&&G[g-1].b<=6*D) {
      int large=0;bool all=true;
      for(int j=0;j<g;++j){
        if(100*G[j].a>=499*D)large+=G[j].m;else if(G[j].b*10>26*D)all=false;
      }
      if(large==3&&all){++region;return;}
    }
    if(width<=1)throw new Exception("Unresolved box at h="+h);
    // Split the selected group into two half-intervals with every occupancy.
    var e0=G[s];
    int l=e0.a,r=e0.b,m=e0.m,v=(l+r)/2;
    G[s]=new Box(l,v,m); Visit(g); G[s]=new Box(v,r,m); Visit(g);
    if(m>1){
      for(int j=g;j>s+1;--j)G[j]=G[j-1];
      for(int j=1;j<m;++j){G[s]=new Box(l,v,j);G[s+1]=new Box(v,r,m-j);Visit(g+1);}
      for(int j=s+1;j<g;++j)G[j]=G[j+1];
    }
    G[s]=e0;
  }
  // Enumerate nondecreasing integer parts with their multiplicities.
  void Gen(int g,int n,int a,int q,long lo,long hi,int labels) {
    if(n==0) {
      if(hi<T && (T-hi)*(T-hi)>Q-h*H)return;
      ++roots;Visit(g);return;
    }
    for(int i=a;i*n<=q;++i) {
      var e=new Box(i*D,(i+1)*D,1);
      int b=(int)((64*e.l+S)/(65*S));
      if(lo+n*e.l>T || labels+n*b>27)break;
      for(int m=1;m<=n;++m){
        G[g]=new Box(i*D,(i+1)*D,m);
        Gen(g+1,n-m,i+1,q-m*i,lo+m*e.l,hi+m*e.u,labels+m*b);
      }
    }
  }
  public static void Run() {
    long nr=0,nn=0,ok=0;
    for(int i=12;i<=27;++i) {
      var x=new At381(); x.h=i;
      int limit=(int)((Q+i*i*H/65-T*T/66+2)/H);
      x.Gen(0,i,1,limit,0,0,0);
      Console.WriteLine(i+" "+x.roots+" "+x.nodes+" "+x.region);
      nr+=x.roots; nn+=x.nodes; ok+=x.region;
    }
    Console.WriteLine("total "+nr+" "+nn+" "+ok);
  }
}
