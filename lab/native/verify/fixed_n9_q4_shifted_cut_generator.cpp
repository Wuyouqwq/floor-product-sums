// Stream the common shifted matrices for n=9, k=40/41.
//
// In both cases the hypothetical one-point improvement has floor matrix
//   a_ij = base + b_ij,
// where b is a shifted upper-triangular array, 0<=b<=4, sum b=63.
// A 4|5 cut has 20 edges.  Both budgets survive the two-block test exactly
// when max_cut(sum b_ij)<=40, so the same residual file serves both cases.

#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "../workspace.hpp"

namespace {

constexpr int N = 9;
constexpr int E = 36;
constexpr int CUTS = 126;
constexpr int HEIGHT = 4;
constexpr int TARGET = 63;

std::array<std::pair<int, int>, E> edges{};
std::array<std::array<uint8_t, E>, CUTS> cut_incidence{};
std::array<uint8_t, E> values{};
std::array<int, 82> histogram{};
std::ofstream residual_out;
uint64_t matrix_count = 0;
uint64_t residual_count = 0;

void build_edges() {
    int p = 0;
    for (int i = 0; i < N; ++i) {
        for (int j = i + 1; j < N; ++j) edges[p++] = {i, j};
    }
}

void build_cuts() {
    int row = 0;
    for (int a = 0; a < 6; ++a)
        for (int b = a + 1; b < 7; ++b)
            for (int c = b + 1; c < 8; ++c)
                for (int d = c + 1; d < 9; ++d) {
                    std::array<bool, N> in{};
                    in[a] = in[b] = in[c] = in[d] = true;
                    for (int e = 0; e < E; ++e) {
                        const auto [i, j] = edges[e];
                        cut_incidence[row][e] = static_cast<uint8_t>(in[i] != in[j]);
                    }
                    ++row;
                }
    if (row != CUTS) throw std::runtime_error("4-cut count mismatch");
}

int edge_index(int i, int j) {
    // Only used at recursion nodes; E is tiny.
    for (int e = 0; e < E; ++e) {
        if (edges[e].first == i && edges[e].second == j) return e;
    }
    return -1;
}

void emit_matrix() {
    ++matrix_count;
    int maximum = 0;
    for (int cut = 0; cut < CUTS; ++cut) {
        int weight = 0;
        for (int e = 0; e < E; ++e) weight += cut_incidence[cut][e] * values[e];
        if (weight > maximum) maximum = weight;
    }
    ++histogram[maximum];
    if (maximum <= 40) {
        ++residual_count;
        residual_out.write(reinterpret_cast<const char*>(values.data()), E);
    }
}

void recurse(int index, int remaining) {
    if (index == E) {
        if (remaining == 0) emit_matrix();
        return;
    }
    const int left = E - index;
    if (remaining < 0 || remaining > HEIGHT * left) return;
    const auto [i, j] = edges[index];
    int upper = HEIGHT;
    if (j > i + 1) upper = std::min<int>(upper, values[edge_index(i, j - 1)]);
    if (i > 0) upper = std::min<int>(upper, values[edge_index(i - 1, j)]);
    const int lower_value = std::max(0, remaining - HEIGHT * (left - 1));
    const int upper_value = std::min(upper, remaining);
    for (int value = upper_value; value >= lower_value; --value) {
        values[index] = static_cast<uint8_t>(value);
        recurse(index + 1, remaining - value);
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string output = argc > 1
                                   ? argv[1]
                                   : math_ai::default_output(
                                         "verify/fixed_n9_q4_cut_residual.bin");
    build_edges();
    build_cuts();
    residual_out.open(output, std::ios::binary | std::ios::trunc);
    if (!residual_out) {
        std::cerr << "cannot open " << output << "\n";
        return 2;
    }
    recurse(0, TARGET);
    residual_out.close();
    std::cout << "matrices=" << matrix_count << " residual=" << residual_count << "\n";
    std::cout << "histogram=";
    bool first = true;
    for (int i = 0; i < static_cast<int>(histogram.size()); ++i) {
        if (!histogram[i]) continue;
        if (!first) std::cout << ',';
        first = false;
        std::cout << i << ':' << histogram[i];
    }
    std::cout << "\noutput=" << output << "\n";
    return matrix_count == 883241 ? 0 : 3;
}
