#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
struct Best{long double c2=1e100L;int score=-1,topo=-1;std::array<int,5>w{};};
static void test(Best&z,int target,long double r,const std::array<long double,5>&t,const std::array<int,5>&w,int topo){int M=0;for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)M+=(int)floorl(r*t[i]*t[j]+1e-14L);if(M<target)return;long double s=0;for(auto x:t)s+=x;long double c=r*s*s;if(c<z.c2)z={c,M,topo,w};}
int main(int argc,char**argv){if(argc!=7)return 2;int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),target=std::stoi(argv[3]);long double upper=std::stold(argv[4])/std::stold(argv[5]);std::string out=argv[6];Best z;long long n=0;
for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d)for(int e=lo;e<=hi;++e){long double r=(long double)a*c/b;std::array<int,5>w={a,b,c,d,e};test(z,target,r,{1,(long double)a/r,(long double)c/r,(long double)d/r,(long double)e/r},w,0);test(z,target,r,{1,(long double)a/r,(long double)c/r,(long double)d/r,(long double)e/a},w,1);test(z,target,r,{1,(long double)a/r,(long double)c/r,(long double)d/r,(long double)e/d},w,2);++n;}
std::ofstream o(out);o<<std::setprecision(18)<<"{\n \"range\": ["<<lo<<","<<hi<<"], \"target\": "<<target<<", \"upper_float\": "<<(double)upper<<", \"assignments_each\": "<<n<<", \"best_score\": "<<z.score<<", \"best_topology\": "<<z.topo<<", \"best_weights\": ["<<z.w[0]<<","<<z.w[1]<<","<<z.w[2]<<","<<z.w[3]<<","<<z.w[4]<<"], \"best_cost_square_float\": "<<(double)z.c2<<", \"below_upper\": "<<(z.c2<upper?"true":"false")<<"\n}\n";std::cout<<std::setprecision(16)<<"best score="<<z.score<<" topo="<<z.topo<<" cost2="<<(double)z.c2<<" upper="<<(double)upper<<" weights=";for(auto x:z.w)std::cout<<x<<",";std::cout<<"\n";}
