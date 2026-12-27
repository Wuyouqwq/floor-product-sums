#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
using i128=__int128_t;
struct Q{long long n=0,d=1;};
static Q q(long long n,long long d=1){long long g=std::gcd(n,d);return {n/g,d/g};}
static Q mul(Q a,Q b){return q(a.n*b.n,a.d*b.d);} static Q divq(Q a,Q b){return q(a.n*b.d,a.d*b.n);}
static long long fl(Q a){return a.n/a.d;}
struct X{Q c;int s;}; // c*sqrt(R)^s, s=+1 or -1
static Q prod(X a,X b,Q R){Q z=mul(a.c,b.c);if(a.s+b.s==2)z=mul(z,R);else if(a.s+b.s==-2)z=divq(z,R);return z;}
static int score5(const std::array<X,5>&x,Q R){int s=0;for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)s+=(int)fl(prod(x[i],x[j],R));return s;}
struct Best{long long n=0,d=1;int score=-1,topo=-1;std::array<int,5>w{};bool set=false;};
static bool lessq(long long n,long long d,long long a,long long b){return (i128)n*b<(i128)a*d;}
static void take(Best&z,int score,long long n,long long d,int topo,std::array<int,5>w,int target){if(score<target)return;auto r=q(n,d);if(!z.set||lessq(r.n,r.d,z.n,z.d))z={r.n,r.d,score,topo,w,true};}
int main(int argc,char**argv){if(argc!=7)return 2;int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),target=std::stoi(argv[3]);long long un=std::stoll(argv[4]),ud=std::stoll(argv[5]);std::string out=argv[6];Best z;long long counts[7]={};
 // star K1,4
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d){long long S=a+b+c+d;int sc=a+b+c+d+(a*b)/S+(a*c)/S+(a*d)/S+(b*c)/S+(b*d)/S+(c*d)/S;take(z,sc,4*S,1,0,{a,b,c,d,0},target);++counts[0];}
 // path P5
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d){Q R=q(1LL*a*a*c*(b+c),1LL*b*(a*c+b*c+b*d));std::array<X,5>x={X{q(1),1},X{q(a),-1},X{q(b,a),1},X{q(1LL*a*c,b),-1},X{q(1LL*b*d,1LL*a*c),1}};int sc=score5(x,R);take(z,sc,4LL*(a*c+b*c+b*d)*(b+c),1LL*b*c,1,{a,b,c,d,0},target);++counts[1];}
 // fork tree
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d){Q R=q(1LL*c*(a+b+c),c+d);std::array<X,5>x={X{q(1),1},X{q(a),-1},X{q(b),-1},X{q(c),-1},X{q(d,c),1}};int sc=score5(x,R);take(z,sc,4LL*(c+d)*(a+b+c),c,2,{a,b,c,d,0},target);++counts[2];}
 // C5 odd cycle
 for(long long a=lo;a<=hi;++a)for(long long b=lo;b<=hi;++b)for(long long c=lo;c<=hi;++c)for(long long d=lo;d<=hi;++d)for(long long e=lo;e<=hi;++e){int sc=(int)(a+b+c+d+e+c*e/d+d*a/e+e*b/a+a*c/b+b*d/c);long long N=a*c*e+a*b*d+b*c*e+a*c*d+b*d*e;take(z,sc,N*N,a*b*c*d*e,3,{(int)a,(int)b,(int)c,(int)d,(int)e},target);++counts[3];}
 // triangle with two leaves at same vertex / distinct vertices / length-two tail
 for(long long a=lo;a<=hi;++a)for(long long b=lo;b<=hi;++b)for(long long c=lo;c<=hi;++c)for(long long d=lo;d<=hi;++d)for(long long e=lo;e<=hi;++e){
  int s0=(int)(a+b+c+d+e+b*d/c+b*e/c+b*d/a+b*e/a+b*d*e/(a*c));long long N0=a*c+b*(a+c+d+e);take(z,s0,N0*N0,a*b*c,4,{(int)a,(int)b,(int)c,(int)d,(int)e},target);
  int s1=(int)(a+b+c+d+e+e*c/b+b*d/c+b*d/a+c*e/a+d*e/a);long long N1=a*c+a*b+b*c+b*d+c*e;take(z,s1,N1*N1,a*b*c,5,{(int)a,(int)b,(int)c,(int)d,(int)e},target);
  int s2=(int)(a+b+c+d+e+a*c*e/(b*d)+b*d/c+a*e/d+b*d/a+c*e/d);long long N2=a*c*d+a*b*d+b*c*d+b*d*d+a*c*e;take(z,s2,N2*N2,a*b*c*d*d,6,{(int)a,(int)b,(int)c,(int)d,(int)e},target);++counts[4];++counts[5];++counts[6];}
 bool below=z.set&&lessq(z.n,z.d,un,ud);std::ofstream o(out);o<<"{\n \"range\": ["<<lo<<","<<hi<<"], \"target\": "<<target<<", \"upper\": \""<<un<<"/"<<ud<<"\", \"counts\": [";for(int i=0;i<7;++i){if(i)o<<",";o<<counts[i];}o<<"], \"best_topology\": "<<z.topo<<", \"best_score\": "<<z.score<<", \"best_weights\": ["<<z.w[0]<<","<<z.w[1]<<","<<z.w[2]<<","<<z.w[3]<<","<<z.w[4]<<"], \"best_cost_square\": \""<<z.n<<"/"<<z.d<<"\", \"below_upper\": "<<(below?"true":"false")<<"\n}\n";std::cout<<"best topo="<<z.topo<<" score="<<z.score<<" cost2="<<z.n<<"/"<<z.d<<" below="<<below<<"\n";
}
