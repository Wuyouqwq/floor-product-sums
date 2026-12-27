#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>

using W = std::array<int, 10>;
static const int E[10][2] = {
  {0,1},{0,2},{0,3},{0,4},{1,2},{1,3},{1,4},{2,3},{2,4},{3,4}
};

static int edge_index(int a, int b) {
  if (a > b) std::swap(a,b);
  for (int e=0;e<10;e++) if(E[e][0]==a && E[e][1]==b) return e;
  return -1;
}

static W permute_graph(const W& w, const std::array<int,5>& p) {
  W z{};
  for(int e=0;e<10;e++) z[edge_index(p[E[e][0]],p[E[e][1]])]=w[e];
  return z;
}

static W canonical(const W& w) {
  std::array<int,5> p={0,1,2,3,4};
  W best=w;
  do { best=std::min(best,permute_graph(w,p)); }
  while(std::next_permutation(p.begin(),p.end()));
  return best;
}

static std::uint64_t encode(const W& w, int base) {
  std::uint64_t value=0;
  for(int x:w) value=value*base+x;
  return value;
}

static bool cut_possible(const W& w, int cut_bound) {
  // Representatives of every nontrivial cut: subset sizes one and two.
  for(int mask=1;mask<(1<<5);mask++) {
    int size=__builtin_popcount((unsigned)mask);
    if(size>2) continue;
    int demand=0;
    for(int e=0;e<10;e++) {
      bool left=(mask>>E[e][0])&1;
      bool right=(mask>>E[e][1])&1;
      if(left!=right) demand+=w[e];
    }
    if(demand>cut_bound) return false;
  }
  return true;
}

// Exact comparison sqrt(A)+sqrt(B)>U, where U^2 <= u2_num/u2_den.
// The supplied rational is rounded upward, so pruning against it is safe.
static bool two_block_exceeds(std::int64_t A, std::int64_t B,
                              std::int64_t u2_num, std::int64_t u2_den) {
  __int128 dnum=(__int128)u2_num-(__int128)(A+B)*u2_den;
  if(dnum<0) return true;
  __int128 left=(__int128)4*A*B*u2_den*u2_den;
  return left>dnum*dnum;
}

static bool partition_possible(const W& w, std::int64_t u2_num, std::int64_t u2_den) {
  // All ten 2+3 partitions.  A two-block with internal demand p requires
  // coordinate sum >=2sqrt(p); a three-block with internal total t requires
  // sum >=sqrt(3t).
  for(int i=0;i<5;i++) for(int j=i+1;j<5;j++) {
    int pair=w[edge_index(i,j)];
    int tri=0;
    for(int a=0;a<5;a++) if(a!=i && a!=j)
      for(int b=a+1;b<5;b++) if(b!=i && b!=j) tri+=w[edge_index(a,b)];
    if(two_block_exceeds(4LL*pair,3LL*tri,u2_num,u2_den)) return false;
  }
  // All disjoint-edge pairs (the fifth vertex is free): 2sqrt(p)+2sqrt(q).
  for(int e=0;e<10;e++) for(int f=e+1;f<10;f++) {
    if(E[e][0]==E[f][0]||E[e][0]==E[f][1]||E[e][1]==E[f][0]||E[e][1]==E[f][1]) continue;
    if(two_block_exceeds(4LL*w[e],4LL*w[f],u2_num,u2_den)) return false;
  }
  return true;
}

struct State {
  int M, cut_bound;
  std::int64_t u2_num,u2_den;
  std::uint64_t labeled=0,cut_pruned=0,cut_feasible=0,partition_pruned=0,passed=0,prefix_nodes=0;
  std::array<int,15> cut_masks{};
  std::array<int,15> cut_sums{};
  std::unordered_set<std::uint64_t> seen;
  std::vector<W> reps;
};

static std::uint64_t binomial(int n,int k) {
  if(k>n-k) k=n-k;
  std::uint64_t value=1;
  for(int i=1;i<=k;i++) value=value*(n-k+i)/i;
  return value;
}

static void enumerate(State& state, W& w, int position, int remaining) {
  state.prefix_nodes++;
  int upper=remaining;
  for(int cut=0;cut<15;cut++) {
    int mask=state.cut_masks[cut];
    bool left=(mask>>E[position][0])&1;
    bool right=(mask>>E[position][1])&1;
    if(left!=right) upper=std::min(upper,state.cut_bound-state.cut_sums[cut]);
  }
  if(upper<0) return;
  int lower=0;
  if(position==9) {
    if(remaining>upper) return;
    lower=upper=remaining;
  }
  for(int value=lower;value<=upper;value++) {
    w[position]=value;
    for(int cut=0;cut<15;cut++) {
      int mask=state.cut_masks[cut];
      bool left=(mask>>E[position][0])&1;
      bool right=(mask>>E[position][1])&1;
      if(left!=right) state.cut_sums[cut]+=value;
    }
    if(position<9) {
      enumerate(state,w,position+1,remaining-value);
    } else {
      state.cut_feasible++;
      if(!partition_possible(w,state.u2_num,state.u2_den)) {
        state.partition_pruned++;
      } else {
        state.passed++;
        W z=canonical(w);
        auto key=encode(z,state.M+1);
        if(state.seen.insert(key).second) state.reps.push_back(z);
      }
    }
    for(int cut=0;cut<15;cut++) {
      int mask=state.cut_masks[cut];
      bool left=(mask>>E[position][0])&1;
      bool right=(mask>>E[position][1])&1;
      if(left!=right) state.cut_sums[cut]-=value;
    }
  }
}

int main(int argc,char**argv) {
  if(argc<7) {
    std::cerr << "usage: fixed_n5_prune_probe M U cut_bound U2_UP_NUM U2_UP_DEN OUT.csv\n";
    return 2;
  }
  State state;
  state.M=std::stoi(argv[1]);
  long double U=std::stold(argv[2]);
  state.cut_bound=std::stoi(argv[3]);
  state.u2_num=std::stoll(argv[4]);
  state.u2_den=std::stoll(argv[5]);
  int cut_index=0;
  for(int mask=1;mask<(1<<5);mask++) if(__builtin_popcount((unsigned)mask)<=2)
    state.cut_masks[cut_index++]=mask;
  state.labeled=binomial(state.M+9,9);
  W w{};
  enumerate(state,w,0,state.M);
  state.cut_pruned=state.labeled-state.cut_feasible;
  std::sort(state.reps.begin(),state.reps.end());
  std::ofstream out(argv[6]);
  out << "w01,w02,w03,w04,w12,w13,w14,w23,w24,w34\n";
  for(const auto& z:state.reps) {
    for(int e=0;e<10;e++) out << (e ? "," : "") << z[e];
    out << "\n";
  }
  std::cout << std::setprecision(20)
    << "{\"M\":" << state.M << ",\"U\":" << U
    << ",\"floor_U2_over_4\":" << state.cut_bound
    << ",\"u2_upper_numerator\":" << state.u2_num
    << ",\"u2_upper_denominator\":" << state.u2_den
    << ",\"labeled\":" << state.labeled
    << ",\"cut_pruned\":" << state.cut_pruned
    << ",\"cut_feasible\":" << state.cut_feasible
    << ",\"prefix_nodes_visited\":" << state.prefix_nodes
    << ",\"partition_pruned_after_cut\":" << state.partition_pruned
    << ",\"labeled_survivors\":" << state.passed
    << ",\"canonical_survivors\":" << state.reps.size() << "}\n";
}
