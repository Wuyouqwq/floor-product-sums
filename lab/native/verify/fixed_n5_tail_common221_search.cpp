#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>

using i64 = std::int64_t;

static i64 ceil_sqrt(i64 n) {
    i64 s = static_cast<i64>(std::sqrt(static_cast<long double>(n)));
    while (s * s < n) ++s;
    while (s && (s - 1) * (s - 1) >= n) --s;
    return s;
}

int main(int argc, char** argv) {
    if (argc != 5 && argc != 7) return 2;
    const int target = std::stoi(argv[1]);
    const i64 minD = std::stoll(argv[2]), maxD = std::stoll(argv[3]);
    const std::string output = argv[4];
    const i64 upper_num = argc == 7 ? std::stoll(argv[5]) : 5LL * (target + 1);
    const i64 upper_den = argc == 7 ? std::stoll(argv[6]) : 2LL;
    i64 sum_candidates = 0, vector_candidates = 0;
    int best = -1;
    i64 bd=0, bs=0, bp=0, br=0, bt=0;
    for (i64 D=minD; D<=maxD; ++D) {
        const i64 low4 = 10LL*target*D;
        i64 slo=ceil_sqrt((low4+3)/4);
        while (4*slo*slo<low4) ++slo;
        const i64 upper_scaled=upper_num*D;
        i64 shi=static_cast<i64>(std::sqrt(static_cast<long double>(upper_scaled)/upper_den));
        while (upper_den*(shi+1)*(shi+1)<upper_scaled) ++shi;
        while (upper_den*shi*shi>=upper_scaled) --shi;
        for (i64 S=slo; S<=shi; ++S) {
            ++sum_candidates;
            const i64 budget=4*S*S-10LL*target*D;
            const i64 radius=ceil_sqrt(2*D);
            const i64 mean_floor=S/5;
            const i64 p_lo=std::max<i64>(0,mean_floor-radius);
            const i64 p_hi=mean_floor+radius+1;
            for (i64 p=p_lo;p<=p_hi;++p) {
                const i64 r_lo=std::max<i64>(0,mean_floor-radius);
                const i64 r_hi=mean_floor+radius+1;
                for (i64 r=r_lo;r<=r_hi;++r) {
                    const i64 t=S-2*p-2*r;
                    if (t<0) continue;
                    const i64 variance=4*(p-r)*(p-r)+2*(p-t)*(p-t)+2*(r-t)*(r-t);
                    if (variance>budget) continue;
                    ++vector_candidates;
                    const int score=static_cast<int>(
                        (p*p)/D+(r*r)/D+4*((p*r)/D)+2*((p*t)/D)+2*((r*t)/D));
                    if (score>best) {best=score;bd=D;bs=S;bp=p;br=r;bt=t;}
                }
            }
        }
    }
    std::ofstream out(output);
    out << "{\n  \"target_M\": "<<target<<",\n  \"denominator_range\": ["<<minD<<", "<<maxD
        <<"],\n  \"shape\": \"(p,p,r,r,t)/sqrt(D)\",\n  \"admissible_integer_sums_checked\": "<<sum_candidates
        <<",\n  \"variance_pruned_vectors_checked\": "<<vector_candidates
        <<",\n  \"best_score\": "<<best<<",\n  \"best_parameters_D_S_p_r_t\": ["<<bd<<", "<<bs<<", "<<bp<<", "<<br<<", "<<bt
        <<"],\n  \"found_target_score\": "<<(best>=target?"true":"false")<<"\n}\n";
    std::cout<<"best="<<best<<" at "<<bd<<","<<bs<<","<<bp<<","<<br<<","<<bt
             <<" vectors="<<vector_candidates<<"\n";
}
