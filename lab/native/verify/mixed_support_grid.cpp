#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

#include "mixed_grid_common.hpp"

using math_ai::integer_grid::floor_ratio_sqrt;
using math_ai::integer_grid::pairwise_floor_sum;
using math_ai::integer_grid::visit_partitions_desc;

// Search exact-cost two-square-class integer grids:
//   q_i/sqrt(5), sum q_i=L5; r_j/sqrt(2), sum r_j=L2.
// The cross floor floor(q*r/sqrt(10)) is evaluated using integer arithmetic.

struct QType {
    std::vector<int> parts;
    long long within{};
    std::vector<int> cross_by_r;
};

struct Best {
    long long maximum = std::numeric_limits<long long>::min();
    std::uint64_t combinations = 0;
    std::uint64_t exact_count = 0;
    std::uint64_t feasible_count = 0;
    std::vector<int> q;
    std::vector<int> r_counts;
};

static int M_target, L5, L2, min_support, max_support, max_r;
static std::vector<std::vector<QType>> q_by_support;
static std::vector<int> r_counts;
static std::vector<Best> best_by_support;

static void evaluate_r_leaf(int r_support, long long within_r) {
    const int a_min = std::max(1, min_support - r_support);
    const int a_max = std::min(L5, max_support - r_support);
    for (int a = a_min; a <= a_max; ++a) {
        const int total_support = a + r_support;
        Best& best = best_by_support[total_support];
        for (const QType& q : q_by_support[a]) {
            long long cross = 0;
            for (int r = 1; r <= max_r; ++r) {
                cross += static_cast<long long>(r_counts[r]) * q.cross_by_r[r];
            }
            const long long score = q.within + within_r + cross;
            ++best.combinations;
            if (score == M_target) ++best.exact_count;
            if (score >= M_target) ++best.feasible_count;
            if (score > best.maximum) {
                best.maximum = score;
                best.q = q.parts;
                best.r_counts = r_counts;
            }
        }
    }
}

static void enumerate_r(int value, int remaining, int support, long long partial_score) {
    if (value == 1) {
        const int c = remaining;
        const int final_support = support + c;
        if (final_support + L5 < min_support || final_support + 1 > max_support) return;
        long long cross_per = 0;
        for (int u = max_r; u > 1; --u) {
            cross_per += static_cast<long long>(r_counts[u]) * ((u * 1) / 2);
        }
        const long long score = partial_score + static_cast<long long>(c) * cross_per;
        r_counts[1] = c;
        evaluate_r_leaf(final_support, score);
        r_counts[1] = 0;
        return;
    }

    const int max_count = remaining / value;
    for (int c = 0; c <= max_count; ++c) {
        const int new_support = support + c;
        const int new_remaining = remaining - c * value;
        // The rest uses values 1..value-1.  Its support lies between
        // ceil(new_remaining/(value-1)) and new_remaining.
        const int min_rest = new_remaining ? (new_remaining + value - 2) / (value - 1) : 0;
        const int min_r_support = new_support + min_rest;
        const int max_r_support = new_support + new_remaining;
        if (max_r_support + L5 < min_support || min_r_support + 1 > max_support) continue;

        long long cross_per = 0;
        for (int u = max_r; u > value; --u) {
            cross_per += static_cast<long long>(r_counts[u]) * ((u * value) / 2);
        }
        const long long delta =
            static_cast<long long>(c) * cross_per +
            static_cast<long long>(c) * (c - 1) / 2 * ((value * value) / 2);
        r_counts[value] = c;
        enumerate_r(value - 1, new_remaining, new_support, partial_score + delta);
        r_counts[value] = 0;
    }
}

static void emit_int_vector(const std::vector<int>& values) {
    std::cout << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << values[i];
    }
    std::cout << ']';
}

int main(int argc, char** argv) {
    if (argc != 7) {
        std::cerr << "usage: mixed_support_grid M L5 L2 min_support max_support max_r\n";
        return 2;
    }
    M_target = std::atoi(argv[1]);
    L5 = std::atoi(argv[2]);
    L2 = std::atoi(argv[3]);
    min_support = std::atoi(argv[4]);
    max_support = std::atoi(argv[5]);
    max_r = std::atoi(argv[6]);
    if (M_target < 0 || L5 <= 0 || L2 <= 0 || min_support <= 0 ||
        max_support < min_support || max_r <= 0) {
        std::cerr << "invalid arguments\n";
        return 2;
    }
    q_by_support.resize(L5 + 1);
    r_counts.assign(max_r + 1, 0);
    best_by_support.resize(max_support + 1);
    auto emit_q = [&](const std::vector<int>& parts) {
        QType item;
        item.parts = parts;
        item.within = pairwise_floor_sum(parts, 5);
        item.cross_by_r.assign(max_r + 1, 0);
        for (int r = 1; r <= max_r; ++r) {
            for (int q : parts) item.cross_by_r[r] += floor_ratio_sqrt(1LL * q * r, 10);
        }
        q_by_support[item.parts.size()].push_back(std::move(item));
    };
    std::vector<int> prefix;
    visit_partitions_desc(L5, L5, -1, prefix, emit_q);
    enumerate_r(max_r, L2, 0, 0);

    std::uint64_t q_count = 0;
    for (const auto& group : q_by_support) q_count += group.size();
    std::cout << "{\"target_score\":" << M_target
              << ",\"L5\":" << L5 << ",\"L2\":" << L2
              << ",\"max_sqrt2_numerator\":" << max_r
              << ",\"sqrt5_partition_count\":" << q_count
              << ",\"support_records\":[";
    bool first = true;
    for (int n = min_support; n <= max_support; ++n) {
        const Best& best = best_by_support[n];
        if (!first) std::cout << ',';
        first = false;
        std::cout << "{\"support\":" << n
                  << ",\"combinations\":" << best.combinations
                  << ",\"maximum_score\":" << best.maximum
                  << ",\"gap_to_target\":" << (best.maximum - M_target)
                  << ",\"exact_count\":" << best.exact_count
                  << ",\"feasible_count\":" << best.feasible_count
                  << ",\"maximizer_sqrt5_partition\":";
        emit_int_vector(best.q);
        std::cout << ",\"maximizer_sqrt2_counts\":[";
        bool first_count = true;
        for (int r = max_r; r >= 1; --r) {
            if (!best.r_counts.empty() && best.r_counts[r]) {
                if (!first_count) std::cout << ',';
                first_count = false;
                std::cout << '[' << r << ',' << best.r_counts[r] << ']';
            }
        }
        std::cout << "]}";
    }
    std::cout << "]}\n";
    return 0;
}
