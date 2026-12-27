#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <vector>

#include "mixed_grid_common.hpp"

using math_ai::integer_grid::floor_ratio_sqrt;
using math_ai::integer_grid::pairwise_floor_sum;
using math_ai::integer_grid::visit_partitions_desc;

// Exact K-local fixed-cost audit around
//   (sqrt(5))^r U (sqrt(2))^4,
// represented as partitions of 5r over sqrt(5) and 8 over sqrt(2).
// The left core removes exactly K copies of numerator 5 and repartitions 5K,
// excluding 5 from the core for a unique representation.  The right side is
// the complete set of 22 partitions of 8.

static void print_parts(const std::vector<int>& parts, int standard_count = 0) {
    std::map<int, int, std::greater<int>> counts;
    if (standard_count) counts[5] += standard_count;
    for (int part : parts) ++counts[part];
    std::cout << '[';
    bool first = true;
    for (const auto& [part, count] : counts) {
        if (!first) std::cout << ',';
        first = false;
        std::cout << '[' << part << ',' << count << ']';
    }
    std::cout << ']';
}

struct Witness {
    bool set = false;
    std::vector<int> left;
    std::vector<int> right;
};

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "usage: b4_fixed_cost_local r exact_K\n";
        return 2;
    }
    int r = std::atoi(argv[1]);
    int K = std::atoi(argv[2]);
    if (r < 1 || K < 0 || K > r) return 2;

    std::vector<std::vector<int>> rights;
    auto emit_right = [&](const std::vector<int>& parts) { rights.push_back(parts); };
    std::vector<int> prefix;
    visit_partitions_desc(8, 8, -1, prefix, emit_right);

    const long long top = (5LL * r * r + 19LL * r + 24) / 2;
    const long long target = top - 1;
    constexpr int radius = 30;
    std::map<long long, std::uint64_t, std::greater<long long>> nearby;
    std::map<long long, Witness, std::greater<long long>> witnesses;
    long long maximum = std::numeric_limits<long long>::min();
    std::uint64_t left_count = 0, combinations = 0, target_count = 0, top_count = 0;

    auto emit_left = [&](const std::vector<int>& core) {
        ++left_count;
        const int standard_count = r - K;
        const long long left_score = 5LL * standard_count * (standard_count - 1) / 2
            + 1LL * standard_count * 5 * K + pairwise_floor_sum(core, 5);
        for (const auto& right : rights) {
            long long score = left_score + pairwise_floor_sum(right, 2);
            for (int q : right) {
                score += 1LL * standard_count * floor_ratio_sqrt(5LL * q, 10);
                for (int p : core) score += floor_ratio_sqrt(1LL * p * q, 10);
            }
            ++combinations;
            maximum = std::max(maximum, score);
            if (score == top) ++top_count;
            if (score == target) ++target_count;
            if (score >= top - radius && score <= top + radius) {
                ++nearby[score];
                auto& witness = witnesses[score];
                if (!witness.set) {
                    witness.set = true;
                    witness.left = core;
                    witness.right = right;
                }
            }
        }
    };

    if (K == 0) {
        const std::vector<int> empty;
        emit_left(empty);
    } else {
        visit_partitions_desc(5 * K, 5 * K, 5, prefix, emit_left);
    }

    std::cout << "{\"r\":" << r << ",\"exact_K\":" << K
              << ",\"top\":" << top << ",\"target\":" << target
              << ",\"left_variant_count\":" << left_count
              << ",\"right_partition_count\":" << rights.size()
              << ",\"combination_count\":" << combinations
              << ",\"maximum_score\":" << maximum
              << ",\"top_count\":" << top_count
              << ",\"target_count\":" << target_count << ",\"nearby\":[";
    bool first = true;
    for (const auto& [score, count] : nearby) {
        if (!first) std::cout << ',';
        first = false;
        const auto& witness = witnesses[score];
        std::cout << "{\"score\":" << score << ",\"deficit\":" << top - score
                  << ",\"count\":" << count << ",\"left_counts\":";
        print_parts(witness.left, r - K);
        std::cout << ",\"right_counts\":";
        print_parts(witness.right, 0);
        std::cout << '}';
    }
    std::cout << "]}\n";
}
