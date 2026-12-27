#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <random>
#include <string>

using i64=std::int64_t;

static i64 ceil_sqrt(i64 n){i64 s=std::sqrt((long double)n);while(s*s<n)++s;while(s&&(s-1)*(s-1)>=n)--s;return s;}
static int score(const std::array<i64,5>&q,i64 D){int z=0;for(int i=0;i<5;++i)for(int j=i+1;j<5;++j)z+=q[i]*q[j]/D;return z;}
static i64 variance(const std::array<i64,5>&q,i64 S){i64 ss=0;for(auto v:q)ss+=v*v;return 5*ss-S*S;}

int main(int argc,char**argv){
 if(argc!=6 && argc!=8)return 2;
 int M=std::stoi(argv[1]);i64 minD=std::stoll(argv[2]),maxD=std::stoll(argv[3]);
 int samples=std::stoi(argv[4]);std::string output=argv[5];
 i64 upper_num=argc==8?std::stoll(argv[6]):5LL*(M+1),upper_den=argc==8?std::stoll(argv[7]):2LL;
 std::mt19937_64 rng(0x717ULL+M);
 int best=-1;i64 bd=0,bs=0;std::array<i64,5>bq{};i64 tested=0,admissible=0;
 for(i64 D=minD;D<=maxD;++D){
  i64 low4=10LL*M*D,slo=ceil_sqrt((low4+3)/4);while(4*slo*slo<low4)++slo;
  i64 upper_scaled=upper_num*D,shi=std::sqrt((long double)upper_scaled/upper_den);while(upper_den*(shi+1)*(shi+1)<upper_scaled)++shi;while(upper_den*shi*shi>=upper_scaled)--shi;
  for(i64 S=slo;S<=shi;++S){
   ++admissible;i64 budget=4*S*S-10LL*M*D;
   int R=std::max<int>(1,std::sqrt((long double)std::max<i64>(1,budget)/10));
   std::uniform_int_distribution<int> dist(-R,R);
   for(int z=0;z<samples;++z){
    std::array<i64,5>q{};i64 base=S/5,sum=0;
    for(int i=0;i<4;++i){q[i]=base+dist(rng);sum+=q[i];}
    q[4]=S-sum;if(q[4]<0||variance(q,S)>budget)continue;
    ++tested;int sc=score(q,D);if(sc>best){best=sc;bd=D;bs=S;bq=q;}
    if(sc>=M)goto done;
   }
  }
 }
done:
 std::ofstream out(output);out<<"{\n  \"target_M\": "<<M<<",\n  \"denominator_range\": ["<<minD<<", "<<maxD
 <<"],\n  \"samples_per_admissible_D_S\": "<<samples<<",\n  \"admissible_D_S\": "<<admissible
 <<",\n  \"variance_admissible_random_vectors\": "<<tested<<",\n  \"best_score\": "<<best
 <<",\n  \"best_D_S\": ["<<bd<<", "<<bs<<"],\n  \"best_numerators\": ["<<bq[0]<<", "<<bq[1]<<", "<<bq[2]<<", "<<bq[3]<<", "<<bq[4]
 <<"],\n  \"found_target_score\": "<<(best>=M?"true":"false")<<"\n}\n";
 std::cout<<"best="<<best<<" D="<<bd<<" S="<<bs<<" q=";for(auto v:bq)std::cout<<v<<",";std::cout<<" tested="<<tested<<"\n";
}
