#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
using i128=__int128_t;
static long long floorsqrtq(long long n,long long d){long long k=(long long)sqrtl((long double)n/d);while((i128)(k+1)*(k+1)*d<=n)++k;while((i128)k*k*d>n)--k;return k;}
static bool quad_below(long long bn,long long bd,long long rn,long long rd,long long un,long long ud){ // base + sqrt(rn/rd) < U
 long long dn=un*bd-bn*ud,dd=ud*bd;if(dn<=0)return false;return (i128)dn*dn*rd>(i128)rn*dd*dd;
}
static bool quad_equal(long long bn,long long bd,long long rn,long long rd,long long un,long long ud){long long dn=un*bd-bn*ud,dd=ud*bd;return dn>=0&&(i128)dn*dn*rd==(i128)rn*dd*dd;}
int main(int argc,char**argv){if(argc!=7)return 2;int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),target=std::stoi(argv[3]);long long un=std::stoll(argv[4]),ud=std::stoll(argv[5]);std::string out=argv[6];long long ntri=0,np3=0,belowtri=0,belowp3=0,equaltri=0,equalp3=0;int maxsc_tri=-1,maxsc_p3=-1;
 // K3 + K2: triangle edges a,b,c and isolated edge d.
 for(long long a=lo;a<=hi;++a)for(long long b=lo;b<=hi;++b)for(long long c=lo;c<=hi;++c)for(long long d=lo;d<=hi;++d){
  long long f0=floorsqrtq(d*a*c,b),f1=floorsqrtq(d*a*b,c),f2=floorsqrtq(d*b*c,a);int sc=(int)(a+b+c+d+2*(f0+f1+f2));if(sc<target)continue;++ntri;maxsc_tri=std::max(maxsc_tri,sc);
  long long N=a*c+a*b+b*c,Cn=N*N,Cd=a*b*c; // triangle component sum squared
  long long bn=Cn+4*d*Cd,bd=Cd; // radical squared is 16*C*d
  if(quad_below(bn,bd,16*Cn*d,Cd,un,ud))++belowtri;else if(quad_equal(bn,bd,16*Cn*d,Cd,un,ud))++equaltri;
 }
 // P3 + K2: path edges a,b and isolated edge c.
 for(long long a=lo;a<=hi;++a)for(long long b=lo;b<=hi;++b)for(long long c=lo;c<=hi;++c){long long S=a+b;long long f0=floorsqrtq(a*a*c,S),f1=floorsqrtq(S*c,1),f2=floorsqrtq(b*b*c,S);int sc=(int)(a+b+c+a*b/S+2*(f0+f1+f2));if(sc<target)continue;++np3;maxsc_p3=std::max(maxsc_p3,sc);long long base=4*(S+c);if(quad_below(base,1,64*S*c,1,un,ud))++belowp3;else if(quad_equal(base,1,64*S*c,1,un,ud))++equalp3;}
 std::ofstream o(out);o<<"{\n \"range\": ["<<lo<<","<<hi<<"], \"target\": "<<target<<", \"upper\": \""<<un<<"/"<<ud<<"\", \"k3_plus_k2_score_ge_target\": "<<ntri<<", \"k3_plus_k2_below_upper\": "<<belowtri<<", \"k3_plus_k2_equal_upper\": "<<equaltri<<", \"p3_plus_k2_score_ge_target\": "<<np3<<", \"p3_plus_k2_below_upper\": "<<belowp3<<", \"p3_plus_k2_equal_upper\": "<<equalp3<<"\n}\n";std::cout<<"tri below/equal="<<belowtri<<"/"<<equaltri<<" p3 below/equal="<<belowp3<<"/"<<equalp3<<"\n";
}
