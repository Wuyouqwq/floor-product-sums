#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <unordered_set>
#include <vector>

using i128 = __int128_t;
using W = std::array<int, 15>;

static const int E[15][2] = {
    {0,1},{0,2},{0,3},{0,4},{0,5},
    {1,2},{1,3},{1,4},{1,5},
    {2,3},{2,4},{2,5},
    {3,4},{3,5},{4,5}
};

static int edge_index(int a, int b) {
    if (a > b) std::swap(a, b);
    for (int e = 0; e < 15; ++e)
        if (E[e][0] == a && E[e][1] == b) return e;
    return -1;
}

static W permute_graph(const W& w, const std::array<int, 6>& p) {
    W z{};
    for (int e = 0; e < 15; ++e)
        z[edge_index(p[E[e][0]], p[E[e][1]])] = w[e];
    return z;
}

static W canonical(const W& w) {
    std::array<int, 6> p = {0,1,2,3,4,5};
    W best = w;
    do {
        best = std::min(best, permute_graph(w, p));
    } while (std::next_permutation(p.begin(), p.end()));
    return best;
}

struct ArrayHash {
    std::size_t operator()(const W& w) const noexcept {
        std::size_t h = 1469598103934665603ULL;
        for (int value : w) {
            h ^= static_cast<std::size_t>(value + 0x9e3779b9);
            h *= 1099511628211ULL;
        }
        return h;
    }
};

// Decide sqrt(an/ad)+sqrt(bn/bd) > sqrt(un/ud), exactly.
// All arguments are nonnegative and denominators positive.
static bool two_radicals_exceed(
    std::int64_t an, std::int64_t ad,
    std::int64_t bn, std::int64_t bd,
    std::int64_t un, std::int64_t ud) {
    i128 delta = (i128)un * ad * bd
               - (i128)ud * (an * bd + bn * ad);
    if (delta < 0) return true;
    i128 left = (i128)4 * an * bn * ud * ud * ad * bd;
    return left > delta * delta;
}

static std::int64_t integer_sqrt(std::int64_t value) {
    std::int64_t root = static_cast<std::int64_t>(std::sqrt((long double)value));
    while ((i128)(root + 1) * (root + 1) <= value) ++root;
    while ((i128)root * root > value) --root;
    return root;
}

static bool partition_possible(
    const W& w, std::int64_t u2_num, std::int64_t u2_den) {
    // Every 3|3 partition.  A three-coordinate block with internal integer
    // demand t needs coordinate sum at least sqrt(3t).
    for (int mask = 1; mask < (1 << 6); ++mask) {
        if (__builtin_popcount((unsigned)mask) != 3 || !(mask & 1)) continue;
        int left = 0, right = 0;
        for (int e = 0; e < 15; ++e) {
            bool a = (mask >> E[e][0]) & 1;
            bool b = (mask >> E[e][1]) & 1;
            if (a && b) left += w[e];
            if (!a && !b) right += w[e];
        }
        if (two_radicals_exceed(
                3LL * left, 1, 3LL * right, 1,
                u2_num, u2_den)) return false;
    }

    // Every 2|4 partition.  The pair needs 2sqrt(p); the four-block bound
    // P <= 3S^2/8 gives S >= sqrt(8t/3).
    for (int i = 0; i < 6; ++i) for (int j = i + 1; j < 6; ++j) {
        int pair = w[edge_index(i, j)];
        int four = 0;
        for (int a = 0; a < 6; ++a) if (a != i && a != j)
            for (int b = a + 1; b < 6; ++b) if (b != i && b != j)
                four += w[edge_index(a, b)];
        if (two_radicals_exceed(
                4LL * pair, 1, 8LL * four, 3,
                u2_num, u2_den)) return false;
    }


    // Every 2|2|2 partition.  Three disjoint demanded edges p,q,r force
    // sum(x) >= 2(sqrt(p)+sqrt(q)+sqrt(r)).  Fixed-point square-root floors
    // give a rigorous lower approximation, so pruning remains one-sided safe.
    static constexpr std::int64_t scale = 1000000;
    static constexpr std::int64_t scale_square = scale * scale;
    for (int a = 0; a < 6; ++a) for (int b = a + 1; b < 6; ++b) {
        int remaining[4], count = 0;
        for (int vertex = 0; vertex < 6; ++vertex)
            if (vertex != a && vertex != b) remaining[count++] = vertex;
        // Choose the partner of remaining[0].  Requiring the first selected
        // pair to contain vertex 0 lists each perfect matching exactly once.
        for (int choice = 1; choice < 4; ++choice) {
            int c = remaining[0], d = remaining[choice];
            int e = -1, f = -1;
            for (int index = 1; index < 4; ++index) if (index != choice) {
                if (e < 0) e = remaining[index]; else f = remaining[index];
            }
            if (a != 0) continue; // unique representative: pair containing vertex 0
            std::int64_t lower = 2 * (
                integer_sqrt((std::int64_t)w[edge_index(a,b)] * scale_square)
                + integer_sqrt((std::int64_t)w[edge_index(c,d)] * scale_square)
                + integer_sqrt((std::int64_t)w[edge_index(e,f)] * scale_square));
            if ((i128)lower * lower * u2_den
                    > (i128)u2_num * scale_square) return false;
        }
    }
    return true;
}

struct State {
    int M = 0;
    int cut_bound = 0;
    std::int64_t u2_num = 0, u2_den = 1;
    std::uint64_t labeled = 0, cut_feasible = 0;
    std::uint64_t partition_pruned = 0, passed = 0, prefix_nodes = 0;
    std::array<int, 31> cut_masks{};
    std::array<int, 31> cut_sums{};
    std::unordered_set<W, ArrayHash> seen;
    std::vector<W> reps;
};

static std::uint64_t binomial(int n, int k) {
    if (k > n - k) k = n - k;
    std::uint64_t value = 1;
    for (int i = 1; i <= k; ++i) value = value * (n - k + i) / i;
    return value;
}

static void enumerate(State& state, W& w, int position, int remaining) {
    ++state.prefix_nodes;
    int upper = remaining;
    for (int cut = 0; cut < 31; ++cut) {
        int mask = state.cut_masks[cut];
        bool left = (mask >> E[position][0]) & 1;
        bool right = (mask >> E[position][1]) & 1;
        if (left != right)
            upper = std::min(upper, state.cut_bound - state.cut_sums[cut]);
    }
    if (upper < 0) return;
    int lower = 0;
    if (position == 14) {
        if (remaining > upper) return;
        lower = upper = remaining;
    }
    for (int value = lower; value <= upper; ++value) {
        w[position] = value;
        for (int cut = 0; cut < 31; ++cut) {
            int mask = state.cut_masks[cut];
            bool left = (mask >> E[position][0]) & 1;
            bool right = (mask >> E[position][1]) & 1;
            if (left != right) state.cut_sums[cut] += value;
        }
        if (position < 14) {
            enumerate(state, w, position + 1, remaining - value);
        } else {
            ++state.cut_feasible;
            if (!partition_possible(w, state.u2_num, state.u2_den)) {
                ++state.partition_pruned;
            } else {
                ++state.passed;
                W z = canonical(w);
                if (state.seen.insert(z).second) state.reps.push_back(z);
            }
        }
        for (int cut = 0; cut < 31; ++cut) {
            int mask = state.cut_masks[cut];
            bool left = (mask >> E[position][0]) & 1;
            bool right = (mask >> E[position][1]) & 1;
            if (left != right) state.cut_sums[cut] -= value;
        }
    }
}

int main(int argc, char** argv) {
    if (argc < 7) {
        std::cerr << "usage: fixed_n6_prune_probe M U cut_bound U2_NUM U2_DEN OUT.csv\n";
        return 2;
    }
    State state;
    state.M = std::stoi(argv[1]);
    long double U = std::stold(argv[2]);
    state.cut_bound = std::stoi(argv[3]);
    state.u2_num = std::stoll(argv[4]);
    state.u2_den = std::stoll(argv[5]);
    int cut_index = 0;
    for (int mask = 1; mask < (1 << 6); ++mask) {
        int size = __builtin_popcount((unsigned)mask);
        if (size <= 2 || (size == 3 && (mask & 1)))
            state.cut_masks[cut_index++] = mask;
    }
    if (cut_index != 31) return 3;
    state.labeled = binomial(state.M + 14, 14);
    W w{};
    enumerate(state, w, 0, state.M);
    std::sort(state.reps.begin(), state.reps.end());
    std::ofstream out(argv[6]);
    out << "w01,w02,w03,w04,w05,w12,w13,w14,w15,w23,w24,w25,w34,w35,w45\n";
    for (const auto& z : state.reps) {
        for (int e = 0; e < 15; ++e) out << (e ? "," : "") << z[e];
        out << "\n";
    }
    std::cout << std::setprecision(20)
              << "{\"M\":" << state.M << ",\"U\":" << U
              << ",\"floor_U2_over_4\":" << state.cut_bound
              << ",\"u2_exact_numerator\":" << state.u2_num
              << ",\"u2_exact_denominator\":" << state.u2_den
              << ",\"labeled\":" << state.labeled
              << ",\"cut_feasible\":" << state.cut_feasible
              << ",\"prefix_nodes_visited\":" << state.prefix_nodes
              << ",\"partition_pruned_after_cut\":" << state.partition_pruned
              << ",\"labeled_survivors\":" << state.passed
              << ",\"canonical_survivors\":" << state.reps.size() << "}\n";
}
