// 整数预算修正量的有限段。需 -ffp-contract=off -frounding-math，保留断言，禁用 fast-math。
#include <algorithm>
#include <cfenv>
#include <cfloat>
#include <cassert>
#include <cmath>
#include <cstdio>

#include <limits>
#include <vector>
#include <ctime>
#if defined(NDEBUG) || defined(__FAST_MATH__)
#error "Use enabled assertions and strict floating-point arithmetic."
#endif
#pragma STDC FENV_ACCESS ON
using namespace std;
using Row=vector<double>;
const int M=2000000;
const int A=20,B=22;

static_assert(numeric_limits<double>::is_iec559 && FLT_EVAL_METHOD==0);
void mode(int d){
 assert(fesetround(d)==0 && fegetround()==d);
}
void up(){mode(FE_UPWARD);}
void down(){mode(FE_DOWNWARD);}
void sanity(){
 volatile double a=1,b=0x1p-54;
 up(); volatile double c=a+b;assert(c>a);
 down(); volatile double d=a+b;assert(d==a);
 assert(feclearexcept(FE_ALL_EXCEPT)==0);
}
int root(int n){int x=0;while((x+1)*(x+1)<=n)++x;return x;}
void geom(Row& f,int w){
 int n=f.size();
 for(int j=w;j<n;j++)f[j]+=f[j-w];
}
Row start(int n){Row f(n+1); f[0]=1; return f;}
int w(int i){return 4*i*(i+1);}
int p(int v,int i){return 2*v-1+4*i*i;}
int t(int k){return k*(k-1);}
int base(int v,int r){return (v-1)*(v-1)+r*(2*v-r);}
void W(Row& f,int a=M){
 for(int i=1;i<=a&&w(i)<int(f.size());i++)geom(f,w(i));
}
void P(Row& f,int v,int b=M){
 for(int i=0;i<b&&p(v,i)<int(f.size());i++)geom(f,p(v,i));
}
void H(Row& f){
 for(int i=2;t(i)<int(f.size());i++)geom(f,t(i));
}
// Lower bounds for [x^i](1-x) W P_v. Truncate W and P_v if supplied.
Row kernel(int n,int v,const Row& lower={},const Row& upper={}){
 down();
 Row f=lower.empty()?start(n):Row(lower.begin(),lower.begin()+n+1);
 if(lower.empty())W(f);
 P(f,v,lower.empty()?M:B);
 up();
 Row g=upper.empty()?start(n):Row(upper.begin(),upper.begin()+n+1);
 if(upper.empty())W(g);
 P(g,v,upper.empty()?M:B);
 down();
 for(int i=1;i<=n;i++)f[i]-=g[i-1];
 return f;
}
// A block bound for eliminating the low coefficients of the kernel.
struct Plan {int T,h;double c;};
Plan bound(int v,const Row& f,int a,int b,bool small=false){
 int n=f.size()-1;
 int step=small?1:max(1,(v+3)/4);
 int m=(max(130,v*(small?83:110))+step-1)/step, h=m*step;
 if(h>n)return {n+1,h,0};
 vector<double>d(m,1e300),s(m),g(h);
 auto put=[&](int w){for(int i=w;i<h;i+=w)g[i]+=w;};
 if(a<M)for(int i=a+1;w(i)<h;i++)put(w(i));
 if(b<M)for(int i=b;p(v,i)<h;i++)put(p(v,i));
 for(int i=2;t(i)<h;i++)put(t(i));
 for(int i=0;i<h;i++){
   if(i)g[i]+=g[i-1];
   d[i/step]=min(d[i/step],f[i]);
   s[i/step]=max(s[i/step],g[i]-(i>=step?g[i-step]:0));
 }
 down();
 double tail=1e300;
 for(int i=h;i<=n;i++)tail=min(tail,f[i]/(double(i)*i));
 if(!(tail>0))return {n+1,h,-1};
 up();
 for(int K=small?90:160;K<=700;K+=small?10:20){
   int T=K*v+40;
   if(T<=h+s[0])continue;
   if(T>n)return {n+1,h,0};
   double maxu=0;
   Row C(m);
   for(int i=0;i<m;i++){
     double r=C[i]-d[i];
     if(r<=0)continue;
     double u=r/(T-(i+1)*step-s[0]);
     maxu=max(maxu,u);
     if(!(maxu<1e200))break;
     for(int j=i+1;j<m;j++)C[j]+=s[j-i]*u;
   }
   if(maxu>=1e200)continue;
   double c=2*maxu/root(h);
   if(c<tail)return {T,h,c};
 }
 return {n+1,h,-2};
}

// Nonnegative post-elimination lower coefficients. Round the deduction up.
Row smooth(int v,int n,int& T0){
 Row D=kernel(n,v);
 Plan z=bound(v,D,M,M,true);assert(z.c>0&&z.T<n);
 T0=z.T;
 up(); Row deduct(n+1);
 for(int i=z.h;i<=n;i++)deduct[i]=z.c*i*i;
 down();
 for(int i=0;i<=n;i++){
   D[i]=i<z.h?0:D[i]-deduct[i];assert(D[i]>=0);
 }
 return D;
}
vector<int> lo,hi,idx;
Row bad,good;
void slots(Row& f,int cap,int parity){
 int n=f.size()-1;
 vector<Row> g(cap+1,f);
 for(int a=2+parity;t(a)<=n;a+=2){
   int d=t(a);
   for(int i=1;i<=cap;i++){
     auto& u=g[i]; auto& v=g[i-1];
     for(int j=d;j<=n;j++)u[j]+=v[j-d];
   }
 }
 f.swap(g[cap]);
}
void coarse(){
 int v=30,delta=base(v,v);
 int T0;Row D=smooth(v,M,T0);
 for(int i=M-1;i>=0;i--)D[i]=min(D[i],D[i+1]);
 const int C=120000,step=250;
 Row R=start(C);
 slots(R,v,0);slots(R,v,1);
 Row lower(M/step+1);
 for(int i=1;i<=M/step;i++){
   int n=i*step-delta;
   if(n<T0)continue;
   for(int k=0;k<=min(n,C);k++)lower[i]+=D[n-k]*R[k];
 }
 for(int i=0;i<=M;i++)good[i]+=lower[i/step];
}
void medium(int v,int n, int r){
 int T0;Row D=smooth(v,n,T0);
 slots(D,r,0);slots(D,r,1);
 for(int h=r;h<=v;h++){
   int s=base(v,h);
   for(int j=T0;j<=n;j++)good[j+s]+=D[j]*(h==v?1:2);
 }
}
void init(){
 idx.resize(M+1);
 for(int i=0;i<=M;){
   int k=min(M,i+max(1,i/500));
   lo.push_back(i);hi.push_back(k);
   for(;i<=k;i++)idx[i]=int(lo.size())-1;
 }
 bad.resize(lo.size());good.resize(M+1);
}
void charge(int v,int m,const Row& Q,int step=1){
 for(int r=0;r<=v;r++){
   int s=base(v,r);if(s>M)break;
   int a=idx[s],b=idx[min(M,s+m)];
   double mult=r<v?2:1;
   for(int j=a;j<=b;j++){
     int k=min(m,hi[j]-s);
     bad[j]+=Q[(k+step-1)/step]*mult;
   }
 }
}
void early(int v,int n,const Row& R){
 const int step=24;
 n=(n+step-1)/step*step;
 assert(n<int(R.size()));
 Row D=kernel(n,v);up();
 Row Q(n/step+1);
 for(int i=0;i<=n;i++)if(D[i]<0){
   for(int j=(i+step-1)/step;j<=n/step;j++)Q[j]+=-D[i]*R[(j*step-i)&~1];
 }
 charge(v,n,Q,step);
}
void losses(int low,int high){
 down();Row a=start(M);W(a,A);
 up();Row b=start(M);W(b,A);
 Row R=start(100000);H(R);
 for(int g=low;g<=high;g+=20){
   int cuts[20]={},m=0;
   int e=min(g+20,high+1);
   for(int v=g;v<e;v++){
     int n=M-base(v,0);assert(n>=0);
     Row F=kernel(n,v,a,b);
     Plan z=bound(v,F,A,B,v<242);
     assert(z.c>=0&&z.T<=500000);
     cuts[v-g]=z.T-1;m=max(m,z.T-1);
   }
   if(g<242){
     for(int v=g;v<e;v++)early(v,cuts[v-g],R);
   }else{
     up();Row U=start(m);W(U);P(U,g);H(U);
     for(int j=1;j<=m;j++)U[j]=max(U[j],U[j-1]);
     for(int v=g;v<e;v++)charge(v,cuts[v-g],U);
   }
   if(g%100==2)fprintf(stderr,"%d %d %.2f\n",g,m,double(clock())/CLOCKS_PER_SEC);
 }
}

// Direct positive computation at the beginning.
Row shortJ(int m){
 int d=2*(1+root(m)),k=m/2;
 vector<Row> a(d+1,start(k)),b=a;
 for(int i=2;t(i)<=m;i++){
   auto& c=i%2?b:a;
   int z=t(i)/2;
   for(int r=1;r<=d;r++)for(int j=z;j<=k;j++)c[r][j]+=c[r-1][j-z];
 }
 Row J(m+1);
 for(int v=1;2*v<=d;v++){
   Row f(m+1),buf[2]={Row(k+1),Row(k+1)};
   for(int r=0;r<=2*v;r++){
     int s=2*v-r,u=base(v,r);
     if(u>m)continue;
     int n=(m-u)/2;
     for(int i=0;i<=n;i++){
       double z=a[r][i];if(!z)continue;
       double *dest=buf[u&1].data()+u/2+i;
       const double *src=b[s].data();
       for(int j=0;j<=n-i;j++)dest[j]+=z*src[j];
     }
   }
   for(int i=0;i<=m;i++)f[i]=buf[i&1][i/2];
   P(f,v);
   for(int i=0;i<=m;i++)J[i]+=f[i];
 }
 W(J);return J;
}
Row S(int n){
 Row a=start(n);
 for(int i=3;i*(i-2)<=n;i++)geom(a,i*(i-2));
 return a;
}
void direct(int m){
 down();Row l=shortJ(m);
 up();Row u=shortJ(m),s=S(m);
 double prefix=0;
 int expected[]={2,5,3,5,11,8,12};
 for(int i=0;i<=6;i++){
   if(i>=2)prefix+=s[i-2];
   assert(l[i]==u[i] && u[i]-prefix==expected[i]);
 }
 for(int i=6;i<=m;i++)assert(l[i]>u[i-1]+s[i-2]);
 puts("direct OK: N=6..6000");
}

int main(){
 sanity();direct(6000);
 init();losses(2,1415);
 for(int v=2;v<=12;v++)medium(v,22000,v-v/4);
 for(int v: {14,16,18,20,23,26,28,32})medium(v,65000,v-v/5);
 coarse();
 up();Row s=S(M);
 for(int j=0;j<int(lo.size());j++){
   double v=0;
   for(int i=max(2,lo[j]);i<=hi[j];i++)v=max(v,s[i-2]);
   bad[j]+=v;
 }
 down();
 double worst=1e200;int at=0;
 for(int n=6000;n<=M;n++){
   double l=good[n],u=bad[idx[n]];
   assert(isfinite(l)&&isfinite(u)&&u>0&&l>4*u);
   if(l/u<worst){worst=l/u;at=n;}
 }
 assert(!fetestexcept(FE_OVERFLOW|FE_INVALID|FE_DIVBYZERO));
 mode(FE_TONEAREST);
 printf("bridge OK: N=6000..%d; min ratio %.6f at %d\n",M,worst,at);
}
