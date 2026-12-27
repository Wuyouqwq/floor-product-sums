#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>
struct R{long double c2=std::numeric_limits<long double>::infinity();std::array<int,3>w{};};
int main(int argc,char**argv){if(argc!=5)return 2;int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),mmax=std::stoi(argv[3]);std::string out=argv[4];std::vector<R>best(mmax+1);long long n=0;
 for(int a=lo;a<=hi;++a)for(int b=lo;b<=hi;++b)for(int c=lo;c<=hi;++c){long double t=sqrtl((long double)a+b),u=sqrtl((long double)c);std::array<long double,5>x={(long double)a/t,t,(long double)b/t,u,u};int M=0;for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)M+=(int)floorl(x[i]*x[j]+1e-14L);if(M>=1&&M<=mmax){long double s=2*t+2*u,c2=s*s;if(c2<(long double)5*(M+1)/2&&c2<best[M].c2)best[M]={c2,{a,b,c}};}++n;}
 std::ofstream o(out);o<<std::setprecision(18)<<"{\n \"range\": ["<<lo<<","<<hi<<"], \"assignments\": "<<n<<", \"hits\": [\n";bool first=true;int k=0;for(int M=1;M<=mmax;++M)if(std::isfinite(best[M].c2)){if(!first)o<<",\n";first=false;++k;o<<" {\"M\": "<<M<<", \"weights\": ["<<best[M].w[0]<<","<<best[M].w[1]<<","<<best[M].w[2]<<"], \"cost_square_float\": "<<(double)best[M].c2<<"}";}o<<"\n ]\n}\n";std::cout<<"assignments="<<n<<" distinct="<<k<<"\n";
}
