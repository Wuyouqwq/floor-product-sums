#include <array>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include "../workspace.hpp"

using I = std::int64_t;

struct Best {
    I four_c1 = std::numeric_limits<I>::max();
    std::array<int,5> d{};
    I count = 0;
};

int main(int argc, char** argv) {
    const int r = argc > 1 ? std::stoi(argv[1]) : 20;
    const std::string out = argc > 2 ? argv[2] :
        math_ai::default_output("patterns/fixed_n5_c5_asymptotic_residue_scan.json");
    std::map<std::pair<int,int>, Best> best; // (D, number negative remainders)
    std::uint64_t checked = 0;
    for (int a=-r;a<=r;++a) for (int b=-r;b<=r;++b)
    for (int c=-r;c<=r;++c) for (int d=-r;d<=r;++d)
    for (int e=-r;e<=r;++e) {
        std::array<int,5> z{a,b,c,d,e};
        ++checked;
        int D=0, neg=0;
        std::array<I,5> t{};
        for (int i=0;i<5;++i) {
            D += z[i];
            const I aa=z[(i+2)%5], bb=z[(i+4)%5], cc=z[(i+3)%5];
            const I rem=(aa-cc)*(bb-cc);
            if (rem<0) ++neg;
            t[i]=z[i]-z[(i+1)%5]+z[(i+2)%5]-z[(i+3)%5]+z[(i+4)%5];
        }
        // u_i=t_i/2 and C1=D^2/4-5*sum_i u_i*u_{i+1}; hence
        // 4*C1 = D^2-5*sum_i t_i*t_{i+1}.  We store 4*C1
        // (the historical JSON key keeps its old name for compatibility).
        I adjacent_t=0;
        for(int i=0;i<5;++i) adjacent_t += t[i]*t[(i+1)%5];
        const I four_c1=D*D-5*adjacent_t;
        auto &q=best[{D,neg}];
        ++q.count;
        if (four_c1<q.four_c1) {q.four_c1=four_c1;q.d=z;}
    }
    std::ofstream f(out);
    f<<"{\n  \"radius\": "<<r<<",\n  \"assignments\": "<<checked
     <<",\n  \"records\": [\n";
    std::size_t j=0;
    for (const auto &[key,v]:best) {
        const auto [D,neg]=key;
        f<<"    {\"sum_d\": "<<D<<", \"negative_remainders\": "<<neg
         <<", \"four_c1_min\": "<<v.four_c1<<", \"count\": "<<v.count
         <<", \"d\": [";
        for(int i=0;i<5;++i){if(i)f<<',';f<<v.d[i];}
        f<<"]}";
        if(++j!=best.size())f<<',';
        f<<'\n';
    }
    f<<"  ]\n}\n";
    std::cout<<"checked="<<checked<<" records="<<best.size()<<"\n";
    for (const auto &[key,v]:best) if(key.second==1 && v.four_c1<0) {
        std::cout<<"one-negative C1<0 D="<<key.first<<" 4C1="<<v.four_c1<<" d=";
        for(int x:v.d)std::cout<<x<<',';
        std::cout<<'\n';
    }
}
