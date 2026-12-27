#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

struct Result {
    long long best = -1;
    std::vector<long long> parts;
    unsigned long long leaves = 0, pruned = 0, nodes = 0;
};

static void dfs(int idx, long long rem, long long maxpart, long long scale,
                std::vector<long long>& prefix, long long prefix_sum,
                long long current_score, Result& out) {
    ++out.nodes;
    int slots = 9 - idx;
    long long den2 = scale * scale;
    if (slots == 0) {
        if (rem != 0) return;
        ++out.leaves;
        if (current_score > out.best) { out.best = current_score; out.parts = prefix; }
        return;
    }

    // Safe continuous upper bound for all future cross and internal pairs.
    // An integer improvement needs score >= best+1.
    __int128 lhs = static_cast<__int128>(out.best + 1) * den2 * 2 * slots;
    __int128 rhs = static_cast<__int128>(current_score * den2 + prefix_sum * rem) * 2 * slots
        + static_cast<__int128>(slots - 1) * rem * rem;
    if (lhs > rhs) { ++out.pruned; return; }

    long long hi = std::min(maxpart, rem);
    long long lo = (rem + slots - 1) / slots;
    for (long long v = hi; v >= lo; --v) {
        long long added = 0;
        for (long long u : prefix) added += (u * v) / den2;
        prefix.push_back(v);
        dfs(idx + 1, rem - v, v, scale, prefix, prefix_sum + v,
            current_score + added, out);
        prefix.pop_back();
    }
}

static long long balanced_score(int k) {
    int q = k / 9, r = k % 9;
    long long squares = 1LL * (9-r)*q*q + 1LL*r*(q+1)*(q+1);
    return (1LL*k*k - squares) / 2;
}

int main(int argc, char** argv) {
    int max_scale = argc > 1 ? std::stoi(argv[1]) : 12;
    std::string output = argc > 2 ? argv[2] : "fixed_n9_integer_budget_exact_grid.json";
    struct Row { int k, scale; long long baseline; Result result; };
    std::vector<Row> rows;
    bool any_improvement = false;
    for (int k : {13, 14}) {
        for (int scale = 1; scale <= max_scale; ++scale) {
            Row row; row.k = k; row.scale = scale; row.baseline = balanced_score(k);
            row.result.best = row.baseline;
            int q = k / 9, r = k % 9;
            row.result.parts.assign(9, 1LL*q*scale);
            for (int i=0;i<r;++i) row.result.parts[i] += scale;
            std::vector<long long> prefix;
            dfs(0, 1LL*k*scale, 1LL*k*scale, scale, prefix, 0, 0, row.result);
            if (row.result.best > row.baseline) any_improvement = true;
            std::cerr << "k=" << k << " scale=" << scale << " best=" << row.result.best
                      << " baseline=" << row.baseline << " leaves=" << row.result.leaves
                      << " pruned=" << row.result.pruned << "\n";
            rows.push_back(std::move(row));
        }
    }
    std::ofstream f(output);
    f << "{\n  \"scope\": \"complete nonincreasing rational grids with denominator scale m\",\n"
      << "  \"dimension\": 9,\n  \"budgets\": [13,14],\n"
      << "  \"scale_range\": [1," << max_scale << "],\n"
      << "  \"any_improvement_over_balanced\": " << (any_improvement?"true":"false") << ",\n"
      << "  \"rows\": [\n";
    for (size_t z=0; z<rows.size(); ++z) {
        const auto& r=rows[z];
        f << "    {\"k\":" << r.k << ",\"scale\":" << r.scale
          << ",\"baseline\":" << r.baseline << ",\"best\":" << r.result.best
          << ",\"nodes\":" << r.result.nodes << ",\"leaves\":" << r.result.leaves
          << ",\"pruned\":" << r.result.pruned << ",\"best_parts\":[";
        for (size_t i=0;i<r.result.parts.size();++i){if(i)f<<',';f<<r.result.parts[i];}
        f << "]}" << (z+1==rows.size()?"":",") << "\n";
    }
    f << "  ]\n}\n";
    std::cout << "rows=" << rows.size() << " improvement=" << any_improvement
              << " output=" << output << "\n";
    return any_improvement ? 2 : 0;
}
