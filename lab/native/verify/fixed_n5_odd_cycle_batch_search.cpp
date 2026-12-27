#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

struct Rec{long double c2=std::numeric_limits<long double>::infinity();std::array<int,5>e{};};
int main(int argc,char**argv){if(argc!=5)return 2;int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),mmax=std::stoi(argv[3]);std::string out=argv[4];std::vector<Rec>best(mmax+1);long long checked=0,hits=0;
 for(long long a=lo;a<=hi;++a)for(long long b=lo;b<=hi;++b)for(long long c=lo;c<=hi;++c)for(long long d=lo;d<=hi;++d)for(long long e=lo;e<=hi;++e){
  int M=(int)(a+b+c+d+e + c*e/d + d*a/e + e*b/a + a*c/b + b*d/c);++checked;
  if(M<1||M>mmax)continue;
  long double r=(long double)a*c*e/(b*d);
  long double t0=1, t1=(long double)a/r, t2=(long double)b/a, t3=(long double)c*a/(b*r), t4=(long double)e/r;
  long double s=t0+t1+t2+t3+t4,c2=r*s*s;
  if(c2<(long double)5*(M+1)/2 && c2<best[M].c2){if(!std::isfinite(best[M].c2))++hits;best[M]={c2,{(int)a,(int)b,(int)c,(int)d,(int)e}};}
 }
 std::ofstream o(out);o<<std::setprecision(18)<<"{\n  \"edge_range\": ["<<lo<<", "<<hi<<"],\n  \"assignments_checked\": "<<checked<<",\n  \"hits\": [\n";bool first=true;for(int M=1;M<=mmax;++M)if(std::isfinite(best[M].c2)){if(!first)o<<",\n";first=false;o<<"    {\"M\": "<<M<<", \"edges\": ["<<best[M].e[0]<<","<<best[M].e[1]<<","<<best[M].e[2]<<","<<best[M].e[3]<<","<<best[M].e[4]<<"], \"cost_square_float\": "<<(double)best[M].c2<<"}";}o<<"\n  ]\n}\n";
 std::cout<<"checked="<<checked<<" distinct strict M="<<hits<<"\n";
}
