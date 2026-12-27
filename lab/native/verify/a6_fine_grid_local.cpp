#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <utility>
#include <vector>

#include "mixed_grid_common.hpp"

using math_ai::integer_grid::floor_ratio_sqrt;
using math_ai::integer_grid::pairwise_floor_sum;
using math_ai::integer_grid::visit_partitions_desc;

// Exact local repartition search around
//   (5*k5)^6 / sqrt(5*k5^2)  U  (2*k2)^s / sqrt(2*k2^2).
// An exact-K stratum removes K standard blocks and partitions their total
// mass arbitrarily, excluding the standard numerator itself so that every
// resulting construction has a unique extracted-core representation.

struct Variant {
    int core{};
    std::vector<int> tail;
    long long within{};
    std::vector<int> cross_feature;
};

struct Best {
    long long score = std::numeric_limits<long long>::min();
    int left = -1;
    int right = -1;
};

static std::vector<Variant> make_lefts(int k5, int k2, int replaced5, int max_right_part) {
    const int standard = 5 * k5;
    const int denominator = 5 * k5 * k5;
    const int core = 6 - replaced5;
    const long long cross_radicand = 10LL * k5 * k5 * k2 * k2;
    std::vector<Variant> result;
    auto emit = [&](const std::vector<int>& tail) {
        Variant item;
        item.core = core;
        item.tail = tail;
        item.within = 5LL * core * (core - 1) / 2;
        for (int q : tail) item.within += static_cast<long long>(core) * (standard * q / denominator);
        item.within += pairwise_floor_sum(tail, denominator);
        item.cross_feature.assign(max_right_part + 1, 0);
        for (int r = 1; r <= max_right_part; ++r) {
            int value = core * floor_ratio_sqrt(standard * r, cross_radicand);
            for (int q : tail) value += floor_ratio_sqrt(q * r, cross_radicand);
            item.cross_feature[r] = value;
        }
        result.push_back(std::move(item));
    };
    if (replaced5 == 0) {
        const std::vector<int> empty;
        emit(empty);
    } else {
        std::vector<int> prefix;
        visit_partitions_desc(standard * replaced5, standard * replaced5, standard, prefix, emit);
    }
    return result;
}

static std::vector<Variant> make_rights(int s, int k2, int replaced2) {
    const int standard = 2 * k2;
    const int denominator = 2 * k2 * k2;
    const int core = s - replaced2;
    std::vector<Variant> result;
    auto emit = [&](const std::vector<int>& tail) {
        Variant item;
        item.core = core;
        item.tail = tail;
        item.within = static_cast<long long>(core) * (core - 1);
        for (int r : tail) item.within += static_cast<long long>(core) * (standard * r / denominator);
        item.within += pairwise_floor_sum(tail, denominator);
        result.push_back(std::move(item));
    };
    if (replaced2 == 0) {
        const std::vector<int> empty;
        emit(empty);
    } else {
        std::vector<int> prefix;
        visit_partitions_desc(standard * replaced2, standard * replaced2, standard, prefix, emit);
    }
    return result;
}

static void emit_counts(const std::vector<int>& tail, int standard, int core) {
    std::map<int, int, std::greater<int>> counts;
    if (core) counts[standard] += core;
    for (int value : tail) ++counts[value];
    std::cout << '[';
    bool first = true;
    for (const auto& [value, count] : counts) {
        if (!first) std::cout << ',';
        first = false;
        std::cout << '[' << value << ',' << count << ']';
    }
    std::cout << ']';
}

static void emit_witness(const Best& best, const std::vector<Variant>& lefts,
                         const std::vector<Variant>& rights, int k5, int k2) {
    if (best.left < 0) {
        std::cout << "null";
        return;
    }
    std::cout << "{\"score\":" << best.score << ",\"left_counts\":";
    emit_counts(lefts[best.left].tail, 5 * k5, lefts[best.left].core);
    std::cout << ",\"right_counts\":";
    emit_counts(rights[best.right].tail, 2 * k2, rights[best.right].core);
    std::cout << '}';
}

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "usage: a6_fine_grid_local s k5 k2 exact_K5 exact_K2\n";
        return 2;
    }
    const int s = std::atoi(argv[1]);
    const int k5 = std::atoi(argv[2]);
    const int k2 = std::atoi(argv[3]);
    const int replaced5 = std::atoi(argv[4]);
    const int replaced2 = std::atoi(argv[5]);
    if (s < 1 || k5 < 1 || k2 < 1 || replaced5 < 0 || replaced5 > 6 ||
        replaced2 < 0 || replaced2 > s) return 2;

    const int max_right_part = std::max(2 * k2, 2 * k2 * replaced2);
    const auto lefts = make_lefts(k5, k2, replaced5, max_right_part);
    const auto rights = make_rights(s, k2, replaced2);
    const long long top = static_cast<long long>(s) * s + 17LL * s + 75;
    const long long target = top - 1;
    constexpr int radius = 4;
    std::uint64_t combinations = 0;
    std::uint64_t exact_count = 0;
    std::uint64_t top_count = 0;
    std::vector<std::uint64_t> histogram(2 * radius + 1, 0);
    std::vector<Best> near(2 * radius + 1);
    Best maximum;

    for (int li = 0; li < static_cast<int>(lefts.size()); ++li) {
        const auto& left = lefts[li];
        for (int ri = 0; ri < static_cast<int>(rights.size()); ++ri) {
            const auto& right = rights[ri];
            long long cross = static_cast<long long>(right.core) * left.cross_feature[2 * k2];
            for (int r : right.tail) cross += left.cross_feature[r];
            const long long score = left.within + right.within + cross;
            ++combinations;
            if (score == target) ++exact_count;
            if (score == top) ++top_count;
            if (score > maximum.score) maximum = Best{score, li, ri};
            if (score >= target - radius && score <= target + radius) {
                const int index = static_cast<int>(score - (target - radius));
                ++histogram[index];
                if (near[index].left < 0) near[index] = Best{score, li, ri};
            }
        }
    }

    std::cout << "{\"s\":" << s << ",\"k5\":" << k5 << ",\"k2\":" << k2
              << ",\"exact_K5\":" << replaced5 << ",\"exact_K2\":" << replaced2
              << ",\"left_variant_count\":" << lefts.size()
              << ",\"right_variant_count\":" << rights.size()
              << ",\"combination_count\":" << combinations
              << ",\"top_score\":" << top << ",\"target\":" << target
              << ",\"exact_target_count\":" << exact_count
              << ",\"top_count\":" << top_count
              << ",\"maximum_score\":" << maximum.score << ",\"maximum_witness\":";
    emit_witness(maximum, lefts, rights, k5, k2);
    std::cout << ",\"nearby\":[";
    bool first = true;
    for (int i = 0; i < 2 * radius + 1; ++i) {
        if (!histogram[i]) continue;
        if (!first) std::cout << ',';
        first = false;
        std::cout << "{\"score\":" << target - radius + i << ",\"count\":" << histogram[i]
                  << ",\"witness\":";
        emit_witness(near[i], lefts, rights, k5, k2);
        std::cout << '}';
    }
    std::cout << "]}\n";
    return 0;
}
