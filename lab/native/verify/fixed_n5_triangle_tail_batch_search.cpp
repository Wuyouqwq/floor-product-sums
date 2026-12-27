#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
struct Rec{long double c2=std::numeric_limits<long double>::infinity();std::array<int,5>w{};int topo=-1;};
static void test(std::vector<Rec>&best,int mmax,long double r,const std::array<long double,5>&t,const std::array<int,5>&w,int topo){int M=0;for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)M+=(int)floorl(r*t[i]*t[j]+1e-14L);if(M<1||M>mmax)return;long double s=0;for(auto z:t)s+=z;long double c2=r*s*s;if(c2<(long double)5*(M+1)/2&&c2<best[M].c2)best[M]={c2,w,topo};}
int main(int argc,char**argv){if(argc!=5)return 2;int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),mmax=std::stoi(argv[3]);std::string out=argv[4];std::vector<Rec>best(mmax+1);long long checked=0;
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c)for(int d=lo;d<=hi;++d)for(int e=lo;e<=hi;++e){
  long double r=(long double)a*c/b;std::array<int,5>w={a,b,c,d,e};
  // Triangle 01,12,20. Leaves d,e both attach at vertex0.
  test(best,mmax,r,{1,(long double)a/r,(long double)c/r,(long double)d/r,(long double)e/r},w,0);
  // Leaves attach at vertices0 and1.
  test(best,mmax,r,{1,(long double)a/r,(long double)c/r,(long double)d/r,(long double)e/a},w,1);
  // Length-two tail: 0--3--4.
  test(best,mmax,r,{1,(long double)a/r,(long double)c/r,(long double)d/r,(long double)e/d},w,2);++checked;
 }
 std::ofstream o(out);o<<std::setprecision(18)<<"{\n \"weight_range\": ["<<lo<<","<<hi<<"],\n \"assignments_checked_each_topology\": "<<checked<<",\n \"hits\": [\n";bool first=true;int n=0;for(int M=1;M<=mmax;++M)if(std::isfinite(best[M].c2)){if(!first)o<<",\n";first=false;++n;o<<"  {\"M\": "<<M<<", \"topology\": "<<best[M].topo<<", \"weights\": ["<<best[M].w[0]<<","<<best[M].w[1]<<","<<best[M].w[2]<<","<<best[M].w[3]<<","<<best[M].w[4]<<"], \"cost_square_float\": "<<(double)best[M].c2<<"}";}o<<"\n ]\n}\n";std::cout<<"checked/topology="<<checked<<" distinct="<<n<<"\n";
}
