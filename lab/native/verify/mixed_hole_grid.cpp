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

// Independent exact integer-grid audit of the possible score hole at 58324
// under cost 30/sqrt(5)+466/sqrt(2)=6sqrt(5)+233sqrt(2).

struct Left {
    std::vector<int> parts;
    long long within{};
    std::vector<int> h;
};

struct Tail {
    int core_twos{};
    std::vector<std::pair<int, int>> counts;
    long long within_right{};
};

struct Witness {
    long long score = std::numeric_limits<long long>::min();
    int left_index = -1;
    int tail_index = -1;
};

static int max_replaced;
static int max_tail_part;
static std::vector<Left> lefts;
static std::vector<Tail> tails;
static void add_tail(const std::vector<int>& parts) {
    const int tail_sum = [&]() {
        int s = 0;
        for (int t : parts) s += t;
        return s;
    }();
    if (tail_sum % 2) return;
    const int n = 233 - tail_sum / 2;
    if (n < 0) return;
    Tail item;
    item.core_twos = n;
    for (int t : parts) {
        if (item.counts.empty() || item.counts.back().first != t) {
            item.counts.push_back({t, 1});
        } else {
            ++item.counts.back().second;
        }
    }
    item.within_right =
        static_cast<long long>(2) * n * (n - 1) / 2 +
        static_cast<long long>(n) * tail_sum + pairwise_floor_sum(parts, 2);
    tails.push_back(std::move(item));
}

static void emit_counts(const std::vector<int>& parts) {
    std::cout << '[';
    bool first = true;
    for (std::size_t i = 0; i < parts.size();) {
        std::size_t j = i + 1;
        while (j < parts.size() && parts[j] == parts[i]) ++j;
        if (!first) std::cout << ',';
        first = false;
        std::cout << '[' << parts[i] << ',' << (j - i) << ']';
        i = j;
    }
    std::cout << ']';
}

static void emit_witness(const Witness& w) {
    if (w.left_index < 0) {
        std::cout << "null";
        return;
    }
    const Left& left = lefts[w.left_index];
    const Tail& tail = tails[w.tail_index];
    std::cout << "{\"score\":" << w.score << ",\"left_counts\":";
    emit_counts(left.parts);
    std::cout << ",\"right_counts\":[";
    bool first = true;
    for (const auto& [part, count] : tail.counts) {
        if (!first) std::cout << ',';
        first = false;
        std::cout << '[' << part << ',' << count << ']';
    }
    if (tail.core_twos) {
        if (!first) std::cout << ',';
        std::cout << "[2," << tail.core_twos << ']';
    }
    std::cout << "]}";
}

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "usage: mixed_hole_grid max_replaced_twos\n";
        return 2;
    }
    max_replaced = std::atoi(argv[1]);
    if (max_replaced < 0 || max_replaced > 100) return 2;
    // The unmodified right core still contributes its standard numerator 2
    // even when the replacement window is K=0.
    max_tail_part = std::max(2, 2 * max_replaced);
    auto emit_left = [&](const std::vector<int>& parts) {
        Left item;
        item.parts = parts;
        item.within = pairwise_floor_sum(parts, 5);
        item.h.assign(max_tail_part + 1, 0);
        for (int t = 1; t <= max_tail_part; ++t) {
            for (int q : parts) item.h[t] += floor_ratio_sqrt(1LL * q * t, 10);
        }
        lefts.push_back(std::move(item));
    };
    std::vector<int> prefix;
    visit_partitions_desc(30, 30, -1, prefix, emit_left);
    auto emit_tail = [&](const std::vector<int>& parts) { add_tail(parts); };
    for (int sum = 0; sum <= 2 * max_replaced; sum += 2) {
        visit_partitions_desc(sum, sum, 2, prefix, emit_tail);
    }

    constexpr int target = 58324;
    constexpr int radius = 10;
    std::vector<std::uint64_t> histogram(2 * radius + 1, 0);
    std::vector<Witness> near_witness(2 * radius + 1);
    std::uint64_t exact_count = 0;
    std::uint64_t combinations = 0;
    Witness maximum;

    #pragma omp parallel
    {
        std::vector<std::uint64_t> local_hist(2 * radius + 1, 0);
        std::vector<Witness> local_witness(2 * radius + 1);
        std::uint64_t local_exact = 0;
        std::uint64_t local_combinations = 0;
        Witness local_max;
        #pragma omp for schedule(dynamic, 8)
        for (int li = 0; li < static_cast<int>(lefts.size()); ++li) {
            const Left& left = lefts[li];
            for (int ti = 0; ti < static_cast<int>(tails.size()); ++ti) {
                const Tail& tail = tails[ti];
                long long cross = static_cast<long long>(tail.core_twos) * left.h[2];
                for (const auto& [part, count] : tail.counts) {
                    cross += static_cast<long long>(count) * left.h[part];
                }
                const long long score = left.within + tail.within_right + cross;
                ++local_combinations;
                if (score == target) ++local_exact;
                if (score >= target - radius && score <= target + radius) {
                    const int index = static_cast<int>(score - (target - radius));
                    ++local_hist[index];
                    if (local_witness[index].left_index < 0) {
                        local_witness[index] = Witness{score, li, ti};
                    }
                }
                if (score > local_max.score) local_max = Witness{score, li, ti};
            }
        }
        #pragma omp critical
        {
            combinations += local_combinations;
            exact_count += local_exact;
            if (local_max.score > maximum.score) maximum = local_max;
            for (int i = 0; i < 2 * radius + 1; ++i) {
                histogram[i] += local_hist[i];
                if (near_witness[i].left_index < 0 && local_witness[i].left_index >= 0) {
                    near_witness[i] = local_witness[i];
                }
            }
        }
    }

    std::cout << "{\"target\":" << target
              << ",\"replace_b_max\":" << max_replaced
              << ",\"left_partition_count\":" << lefts.size()
              << ",\"right_local_partition_count\":" << tails.size()
              << ",\"combination_count\":" << combinations
              << ",\"exact_target_count\":" << exact_count
              << ",\"maximum_score\":" << maximum.score
              << ",\"maximum_witness\":";
    emit_witness(maximum);
    std::cout << ",\"nearby_histogram\":[";
    bool first = true;
    for (int i = 0; i < 2 * radius + 1; ++i) {
        if (!histogram[i]) continue;
        if (!first) std::cout << ',';
        first = false;
        const int score = target - radius + i;
        std::cout << "{\"score\":" << score << ",\"count\":" << histogram[i]
                  << ",\"witness\":";
        emit_witness(near_witness[i]);
        std::cout << '}';
    }
    std::cout << "]}\n";
    return 0;
}
