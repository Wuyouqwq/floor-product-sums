// Generic incremental 4|5-cut streamer for n=9 shifted floor matrices.
// Usage: exe HEIGHT EXTRA_TOTAL EXTRA_CUT_LIMIT OUTPUT.bin

#include <array>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
constexpr int N = 9, E = 36, CUTS = 126;
std::array<std::pair<int, int>, E> edges{};
std::array<int, E> left_index{}, above_index{};
std::array<std::vector<int>, E> crossing_cuts{};
std::array<uint8_t, E> values{};
std::array<int, CUTS> cut_sums{};
int height = 0, target = 0, cut_limit = 0;
uint64_t nodes = 0, leaves = 0, residual = 0, cut_prunes = 0;
std::ofstream output;

int find_edge(int i, int j) {
    for (int e = 0; e < E; ++e)
        if (edges[e] == std::pair{i, j}) return e;
    return -1;
}

void initialize() {
    int p = 0;
    for (int i = 0; i < N; ++i)
        for (int j = i + 1; j < N; ++j) edges[p++] = {i, j};
    for (int e = 0; e < E; ++e) {
        auto [i, j] = edges[e];
        left_index[e] = j > i + 1 ? find_edge(i, j - 1) : -1;
        above_index[e] = i > 0 ? find_edge(i - 1, j) : -1;
    }
    int row = 0;
    for (int a = 0; a < 6; ++a)
        for (int b = a + 1; b < 7; ++b)
            for (int c = b + 1; c < 8; ++c)
                for (int d = c + 1; d < 9; ++d) {
                    std::array<bool, N> in{};
                    in[a] = in[b] = in[c] = in[d] = true;
                    for (int e = 0; e < E; ++e) {
                        auto [i, j] = edges[e];
                        if (in[i] != in[j]) crossing_cuts[e].push_back(row);
                    }
                    ++row;
                }
    if (row != CUTS) throw std::runtime_error("cut count mismatch");
}

void recurse(int index, int remaining) {
    ++nodes;
    if (index == E) {
        if (remaining == 0) {
            ++leaves;
            ++residual;
            output.write(reinterpret_cast<const char*>(values.data()), E);
        }
        return;
    }
    const int left = E - index;
    if (remaining < 0 || remaining > height * left) return;
    int upper = height;
    if (left_index[index] >= 0) upper = std::min<int>(upper, values[left_index[index]]);
    if (above_index[index] >= 0) upper = std::min<int>(upper, values[above_index[index]]);
    const int lower_value = std::max(0, remaining - height * (left - 1));
    const int upper_value = std::min(upper, remaining);
    for (int value = upper_value; value >= lower_value; --value) {
        bool exceeds = false;
        if (value) {
            for (int cut : crossing_cuts[index]) {
                cut_sums[cut] += value;
                if (cut_sums[cut] > cut_limit) exceeds = true;
            }
        }
        if (!exceeds) {
            values[index] = static_cast<uint8_t>(value);
            recurse(index + 1, remaining - value);
        } else {
            ++cut_prunes;
        }
        if (value)
            for (int cut : crossing_cuts[index]) cut_sums[cut] -= value;
    }
}
}  // namespace

int main(int argc, char** argv) {
    if (argc != 5) {
        std::cerr << "usage: HEIGHT EXTRA_TOTAL EXTRA_CUT_LIMIT OUTPUT.bin\n";
        return 2;
    }
    height = std::atoi(argv[1]);
    target = std::atoi(argv[2]);
    cut_limit = std::atoi(argv[3]);
    output.open(argv[4], std::ios::binary | std::ios::trunc);
    if (!output || height < 0 || target < 0 || cut_limit < 0) return 3;
    initialize();
    recurse(0, target);
    output.close();
    std::cout << "height=" << height << " target=" << target
              << " cut_limit=" << cut_limit << " nodes=" << nodes
              << " completed_residual_leaves=" << residual
              << " cut_prunes=" << cut_prunes << "\n";
    return 0;
}
