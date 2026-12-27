#include <algorithm>
#include <chrono>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

// Independent exact integer-partition audit for the one heavy low-cost point
// left by the Python scan: L=280, d=36, target score=1036.

namespace {
constexpr int L = 280;
constexpr int D = 36;
constexpr int TARGET = 1036;

std::vector<int> prefix;
std::vector<std::vector<int>> exact;
std::vector<std::vector<int>> overruns;
std::uint64_t leaves = 0;
std::uint64_t pruned = 0;
int maximum_score = TARGET;

void visit(int remaining, int maximum_part, int score) {
    if (remaining == 0) {
        ++leaves;
        maximum_score = std::max(maximum_score, score);
        if (score == TARGET) exact.push_back(prefix);
        if (score > TARGET && overruns.size() < 100) overruns.push_back(prefix);
        return;
    }

    int cross_upper = 0;
    for (int old : prefix) cross_upper += (old * remaining) / D;
    const int internal_upper = (remaining * (remaining - 1)) / (2 * D);
    if (score + cross_upper + internal_upper < TARGET) {
        ++pruned;
        return;
    }

    const int top = std::min(maximum_part, remaining);
    for (int head = top; head >= 1; --head) {
        int extra = 0;
        for (int old : prefix) extra += (head * old) / D;
        prefix.push_back(head);
        visit(remaining - head, head, score + extra);
        prefix.pop_back();
    }
}

void write_vector(std::ostream& out, const std::vector<int>& values) {
    out << '[';
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i) out << ',';
        out << values[i];
    }
    out << ']';
}
}  // namespace

int main(int argc, char** argv) {
    const std::string output = argc >= 2 ? argv[1] : "m1036_cpp_result.json";
    const auto start = std::chrono::steady_clock::now();
    visit(L, L, 0);
    const double seconds = std::chrono::duration<double>(
        std::chrono::steady_clock::now() - start).count();

    std::ofstream out(output, std::ios::binary);
    out << "{\n"
        << "  \"score\": 1036,\n"
        << "  \"L\": 280,\n"
        << "  \"d\": 36,\n"
        << "  \"maximum_score\": " << maximum_score << ",\n"
        << "  \"overrun\": " << (maximum_score > TARGET ? "true" : "false") << ",\n"
        << "  \"exact_count\": " << exact.size() << ",\n"
        << "  \"visited_relevant_leaves\": " << leaves << ",\n"
        << "  \"pruned_branches\": " << pruned << ",\n"
        << "  \"runtime_seconds\": " << seconds << ",\n"
        << "  \"exact_partitions\": [\n";
    for (std::size_t i = 0; i < exact.size(); ++i) {
        out << "    ";
        write_vector(out, exact[i]);
        out << (i + 1 == exact.size() ? "\n" : ",\n");
    }
    out << "  ],\n"
        << "  \"overrun_examples\": [\n";
    for (std::size_t i = 0; i < overruns.size(); ++i) {
        out << "    ";
        write_vector(out, overruns[i]);
        out << (i + 1 == overruns.size() ? "\n" : ",\n");
    }
    out << "  ],\n"
        << "  \"scope\": \"complete integer partitions of 280 in the d=36 base grid; exact integer arithmetic and the same safe continuous upper bound as the Python audit\"\n"
        << "}\n";
    out.close();
    std::cout << "exact=" << exact.size() << " maximum=" << maximum_score
              << " leaves=" << leaves << " pruned=" << pruned
              << " seconds=" << seconds << '\n';
    return maximum_score > TARGET ? 2 : 0;
}
