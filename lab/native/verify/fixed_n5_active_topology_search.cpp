#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

using V=std::array<long double,5>;
static int score(const V&x){int s=0;for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)s+=(int)floorl(x[i]*x[j]+1e-15L);return s;}
static long double cost2(const V&x){long double s=0;for(auto z:x)s+=z;return s*s;}
struct Best{int sc=-1; long double c2=1e100L; V x{}; std::array<int,5>w{};std::string topo;};
static void take(Best&z,const V&x,const std::array<int,5>&w,const char*t,int target){int s=score(x);if(s<target)return;auto c=cost2(x);if(c<z.c2){z={s,c,x,w,t};}}
int main(int argc,char**argv){if(argc!=7)return 2;int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),target=std::stoi(argv[3]);long double un=std::stold(argv[4]),ud=std::stold(argv[5]),upper=un/ud;std::string out=argv[6];Best z;long long counts[5]={};
 // Disconnected triangle plus an independently minimized edge.
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d){
  V x={sqrtl((long double)a*b/c),sqrtl((long double)a*c/b),sqrtl((long double)b*c/a),sqrtl((long double)d),sqrtl((long double)d)};
  take(z,x,{a,b,c,d,0},"triangle+edge",target);++counts[0];}
 // Path P5; optimize its single bipartite scaling degree.
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d){
  long double A=1+(long double)b/a+(long double)b*d/(a*c),B=a+(long double)a*c/b,t=sqrtl(B/A);
  V x={t,a/t,(long double)b*t/a,(long double)a*c/(b*t),(long double)b*d*t/(a*c)};
  take(z,x,{a,b,c,d,0},"path5",target);++counts[1];}
 // Star K1,4.
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d){
  long double t=sqrtl((long double)a+b+c+d);V x={t,a/t,b/t,c/t,d/t};
  take(z,x,{a,b,c,d,0},"star",target);++counts[2];}
 // Degree-3 tree: center has two leaves and a length-2 arm.
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d){
  long double A=1+(long double)d/c,B=a+b+c,t=sqrtl(B/A);V x={t,a/t,b/t,c/t,(long double)d*t/c};
  take(z,x,{a,b,c,d,0},"fork",target);++counts[3];}
 // Odd cycle C5, which uniquely determines all five coordinates.
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d)for(int e=lo;e<=hi;++e){
  long double x0=sqrtl((long double)a*c*e/(b*d));V x={x0,a/x0,(long double)b*x0/a,(long double)a*c/(b*x0),(long double)b*d*x0/(a*c)};
  take(z,x,{a,b,c,d,e},"cycle5",target);++counts[4];}
 std::ofstream o(out);o<<std::setprecision(18)<<"{\n  \"edge_range\": ["<<lo<<", "<<hi<<"],\n  \"target\": "<<target<<",\n  \"upper\": \""<<(long long)un<<"/"<<(long long)ud<<"\",\n  \"assignment_counts\": ["<<counts[0]<<", "<<counts[1]<<", "<<counts[2]<<", "<<counts[3]<<", "<<counts[4]<<"],\n  \"best_topology\": \""<<z.topo<<"\",\n  \"best_score\": "<<z.sc<<",\n  \"best_cost_square_float\": "<<(double)z.c2<<",\n  \"below_upper\": "<<(z.c2<upper?"true":"false")<<",\n  \"tight_weights\": ["<<z.w[0]<<","<<z.w[1]<<","<<z.w[2]<<","<<z.w[3]<<","<<z.w[4]<<"],\n  \"x_float\": ["<<(double)z.x[0]<<","<<(double)z.x[1]<<","<<(double)z.x[2]<<","<<(double)z.x[3]<<","<<(double)z.x[4]<<"]\n}\n";
 std::cout<<std::setprecision(16)<<"best "<<z.topo<<" score="<<z.sc<<" cost2="<<(double)z.c2<<" upper="<<(double)upper<<" weights=";for(auto w:z.w)std::cout<<w<<",";std::cout<<" x=";for(auto x:z.x)std::cout<<(double)x<<",";std::cout<<"\n";
}
