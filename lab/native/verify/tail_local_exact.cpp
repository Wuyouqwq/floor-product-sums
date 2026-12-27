#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <vector>

// Exact integer enumeration of all tails in a bounded core-shift window.
// Coordinates are q/sqrt(d).  A construction consists of n copies of the
// largest numerator p and an unrestricted integer partition of L-n*p using
// parts 1,...,p-1.

struct Witness {
    int core_count{};
    std::vector<int> tail;
};

static int target_M;
static int denominator_d;
static int core_p;
static int total_L;
static int max_shift_K;
static std::vector<std::vector<int>> pair_weight;
static std::vector<int> tail_prefix;
static std::vector<int> tail_counts;
static std::vector<Witness> exact_witnesses;
static std::vector<Witness> maximizers;
static std::uint64_t leaves = 0;
static long long maximum_score = std::numeric_limits<long long>::min();
static int active_core_count = 0;

static void visit_tail(int remaining, int maximum_part, long long partial_score) {
    if (remaining == 0) {
        ++leaves;
        if (partial_score == target_M) {
            exact_witnesses.push_back(Witness{active_core_count, tail_prefix});
        }
        if (partial_score > maximum_score) {
            maximum_score = partial_score;
            maximizers.clear();
            maximizers.push_back(Witness{active_core_count, tail_prefix});
        } else if (partial_score == maximum_score && maximizers.size() < 20) {
            maximizers.push_back(Witness{active_core_count, tail_prefix});
        }
        return;
    }
    const int upper = std::min(remaining, maximum_part);
    for (int head = upper; head >= 1; --head) {
        long long delta = static_cast<long long>(active_core_count) * pair_weight[core_p][head];
        for (int old = 1; old < core_p; ++old) {
            delta += static_cast<long long>(tail_counts[old]) * pair_weight[old][head];
        }
        tail_prefix.push_back(head);
        ++tail_counts[head];
        visit_tail(remaining - head, head, partial_score + delta);
        --tail_counts[head];
        tail_prefix.pop_back();
    }
}

static void emit_witness(const Witness& w) {
    std::cout << "{\"core_count\":" << w.core_count << ",\"tail\":[";
    for (std::size_t i = 0; i < w.tail.size(); ++i) {
        if (i) std::cout << ',';
        std::cout << w.tail[i];
    }
    std::cout << "]}";
}

int main(int argc, char** argv) {
    if (argc != 6 && argc != 8) {
        std::cerr << "usage: tail_local_exact M d p L K [start_shift end_shift]\n";
        return 2;
    }
    target_M = std::atoi(argv[1]);
    denominator_d = std::atoi(argv[2]);
    core_p = std::atoi(argv[3]);
    total_L = std::atoi(argv[4]);
    max_shift_K = std::atoi(argv[5]);
    if (target_M < 0 || denominator_d <= 0 || core_p <= 0 || total_L <= 0 || max_shift_K < 0) {
        std::cerr << "invalid numeric arguments\n";
        return 2;
    }

    pair_weight.assign(core_p + 1, std::vector<int>(core_p + 1, 0));
    tail_counts.assign(core_p + 1, 0);
    for (int a = 1; a <= core_p; ++a) {
        for (int b = 1; b <= core_p; ++b) {
            pair_weight[a][b] = (a * b) / denominator_d;
        }
    }

    const int n0 = total_L / core_p;
    const int final_shift = std::min(max_shift_K, n0);
    const int initial_shift = argc == 8 ? std::atoi(argv[6]) : 0;
    const int requested_end = argc == 8 ? std::atoi(argv[7]) : final_shift;
    const int ending_shift = std::min(requested_end, final_shift);
    if (initial_shift < 0 || initial_shift > ending_shift) {
        std::cerr << "invalid shift interval\n";
        return 2;
    }
    for (int shift = initial_shift; shift <= ending_shift; ++shift) {
        active_core_count = n0 - shift;
        const int tail_sum = total_L - active_core_count * core_p;
        const long long core_score =
            static_cast<long long>(active_core_count) * (active_core_count - 1) / 2 *
            pair_weight[core_p][core_p];
        visit_tail(tail_sum, core_p - 1, core_score);
    }

    std::cout << "{\"score\":" << target_M
              << ",\"denominator\":" << denominator_d
              << ",\"core_numerator\":" << core_p
              << ",\"total_numerator\":" << total_L
              << ",\"max_core_shift\":" << final_shift
              << ",\"enumerated_shift_start\":" << initial_shift
              << ",\"enumerated_shift_end\":" << ending_shift
              << ",\"enumerated_partitions\":" << leaves
              << ",\"same_cost_window_max_score\":" << maximum_score
              << ",\"exact\":[";
    for (std::size_t i = 0; i < exact_witnesses.size(); ++i) {
        if (i) std::cout << ',';
        emit_witness(exact_witnesses[i]);
    }
    std::cout << "],\"maximizers\":[";
    for (std::size_t i = 0; i < maximizers.size(); ++i) {
        if (i) std::cout << ',';
        emit_witness(maximizers[i]);
    }
    std::cout << "]}\n";
    return 0;
}
