#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>
#include <unordered_set>
#include <vector>

using W = std::array<int, 6>;
static const int E[6][2]={{0,1},{0,2},{0,3},{1,2},{1,3},{2,3}};

static W permute(const W& w,const std::array<int,4>& p){
  W z{};
  for(int e=0;e<6;e++){
    int a=p[E[e][0]],b=p[E[e][1]]; if(a>b)std::swap(a,b);
    int f=0; while(!(E[f][0]==a&&E[f][1]==b))f++;
    z[f]=w[e];
  }
  return z;
}
static W canonical(const W&w){
  std::array<int,4> p={0,1,2,3}; W best=w;
  do {best=std::min(best,permute(w,p));} while(std::next_permutation(p.begin(),p.end()));
  return best;
}
static std::uint64_t encode(const W&w,int base){
  std::uint64_t z=0;for(int x:w)z=z*base+x;return z;
}
static long double fractional_matching_lb(const W&w){
  long double s[6];for(int i=0;i<6;i++)s[i]=sqrtl((long double)w[i]);
  long double lb=0;
  lb=std::max(lb,2*(s[0]+s[5]));
  lb=std::max(lb,2*(s[1]+s[4]));
  lb=std::max(lb,2*(s[2]+s[3]));
  lb=std::max(lb,s[0]+s[1]+s[3]);
  lb=std::max(lb,s[0]+s[2]+s[4]);
  lb=std::max(lb,s[1]+s[2]+s[5]);
  lb=std::max(lb,s[3]+s[4]+s[5]);
  return lb;
}
static bool cut_possible(const W&w,long double u2quarter){
  int degree[4]={};
  for(int e=0;e<6;e++){degree[E[e][0]]+=w[e];degree[E[e][1]]+=w[e];}
  for(int i=0;i<4;i++)if((long double)degree[i]>u2quarter+1e-14L)return false;
  // The three distinct 2--2 cuts.
  const int cuts[3][4]={{1,2,3,4},{0,2,3,5},{0,1,4,5}};
  for(auto &cut:cuts){int sum=0;for(int j:cut)sum+=w[j];if((long double)sum>u2quarter+1e-14L)return false;}
  return true;
}
int main(int argc,char**argv){
  if(argc<5){std::cerr<<"usage: probe M U FLOOR_U2_OVER_4 OUT.csv\n";return 2;}
  int M=std::stoi(argv[1]);long double U=std::stold(argv[2]);int cut_bound=std::stoi(argv[3]);std::string out=argv[4];
  std::uint64_t labeled=0,cut_pruned=0,match_pruned=0,passed=0;
  std::unordered_set<std::uint64_t> seen;std::vector<W> reps;
  long double q=cut_bound;
  for(int a=0;a<=M;a++)for(int b=0;b<=M-a;b++)for(int c=0;c<=M-a-b;c++)
  for(int d=0;d<=M-a-b-c;d++)for(int e=0;e<=M-a-b-c-d;e++){
    int f=M-a-b-c-d-e;W w={a,b,c,d,e,f};labeled++;
    if(!cut_possible(w,q)){cut_pruned++;continue;}
    // Matching bound is retained as a diagnostic only.  The output keeps
    // every cut survivor, so the proof path relies solely on the exact
    // integer cut threshold floor(U^2/4).
    if(fractional_matching_lb(w)>U+1e-14L)match_pruned++;
    passed++;W z=canonical(w);auto key=encode(z,M+1);
    if(seen.insert(key).second)reps.push_back(z);
  }
  std::sort(reps.begin(),reps.end());std::ofstream os(out);os<<"w01,w02,w03,w12,w13,w23\n";
  for(auto&w:reps)os<<w[0]<<','<<w[1]<<','<<w[2]<<','<<w[3]<<','<<w[4]<<','<<w[5]<<'\n';
  std::cout<<std::setprecision(20)<<"{\"M\":"<<M<<",\"U\":"<<U<<",\"floor_U2_over_4\":"<<cut_bound<<",\"labeled\":"<<labeled
    <<",\"cut_pruned\":"<<cut_pruned<<",\"matching_prunable_after_cut_diagnostic\":"<<match_pruned
    <<",\"labeled_cut_survivors\":"<<passed<<",\"canonical_cut_survivors\":"<<reps.size()<<"}\n";
}
