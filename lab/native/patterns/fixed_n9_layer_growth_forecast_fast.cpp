#include <array>
#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_map>
#include <vector>
#include "../workspace.hpp"

using Count = unsigned __int128;

static std::string CountString(Count value) {
  if (value == 0) return "0";
  std::string result;
  while (value > 0) {
    result.push_back(static_cast<char>('0' + value % 10));
    value /= 10;
  }
  std::reverse(result.begin(), result.end());
  return result;
}

class ShiftedCounter {
 public:
  ShiftedCounter(int height, int total) : height_(height), total_(total) {}

  Count Run() {
    std::array<int, 8> bounds{};
    bounds.fill(height_);
    return Visit(8, total_, bounds);
  }

 private:
  static std::uint64_t Encode(int length, int remaining,
                              const std::array<int, 8>& bounds) {
    std::uint64_t encoded = 0;
    for (int i = 0; i < length; ++i) encoded = encoded * 13 + bounds[i];
    return encoded | (static_cast<std::uint64_t>(remaining) << 32) |
           (static_cast<std::uint64_t>(length) << 56);
  }

  Count Visit(int length, int remaining,
                const std::array<int, 8>& bounds) {
    if (length == 0) return remaining == 0 ? Count(1) : Count(0);
    if (remaining < 0 || remaining > height_ * length * (length + 1) / 2)
      return 0;
    const auto key = Encode(length, remaining, bounds);
    if (auto found = memo_.find(key); found != memo_.end()) return found->second;

    Count answer = 0;
    std::array<int, 8> row{};
    GenerateRow(length, remaining, bounds, row, 0, height_, 0, answer);
    memo_.emplace(key, answer);
    return answer;
  }

  void GenerateRow(int length, int remaining,
                   const std::array<int, 8>& bounds,
                   std::array<int, 8>& row, int position, int previous,
                   int used, Count& answer) {
    if (position == length) {
      std::array<int, 8> next_bounds{};
      for (int i = 0; i + 1 < length; ++i) next_bounds[i] = row[i + 1];
      answer += Visit(length - 1, remaining - used, next_bounds);
      return;
    }
    const int maximum = std::min({previous, bounds[position], remaining - used});
    for (int value = maximum; value >= 0; --value) {
      row[position] = value;
      GenerateRow(length, remaining, bounds, row, position + 1, value,
                  used + value, answer);
    }
  }

  int height_;
  int total_;
  std::unordered_map<std::uint64_t, Count> memo_;
};

struct Row {
  int q, residue, budget, balanced, low, high, height, extra, cut;
  Count count;
};

static bool LowerGe(int k, int integer) {
  const long long gap = 1LL * k * k + 7 - 81LL * integer;
  return gap >= 0 && gap * gap >= 28LL * k * k;
}

static bool UpperGe(int k, int integer) {
  const long long gap = 81LL * integer - 1LL * k * k - 7;
  return gap <= 0 || gap * gap <= 28LL * k * k;
}

static int BalancedScore(int q, int residue) {
  return residue * (residue - 1) / 2 * (q + 1) * (q + 1) +
         (9 - residue) * (8 - residue) / 2 * q * q +
         residue * (9 - residue) * q * (q + 1);
}

int main(int argc, char** argv) {
  if (argc == 3 || argc == 4) {
    const int q = std::stoi(argv[1]);
    const int residue = std::stoi(argv[2]);
    const int budget = 9 * q + residue;
    int low = 0, high = 0;
    while (LowerGe(budget, low + 1)) ++low;
    while (UpperGe(budget, high + 1)) ++high;
    const int balanced = BalancedScore(q, residue);
    const int extra = balanced + 1 - 36 * low;
    ShiftedCounter counter(high - low, extra);
    const Count count = counter.Run();
    std::cout << "CASE q=" << q << " r=" << residue
              << " count=" << CountString(count) << std::endl;
    if (argc == 4) {
      std::ofstream output(argv[3], std::ios::binary | std::ios::trunc);
      if (!output) return 1;
      output << "{\n  \"q\": " << q << ",\n  \"residue\": " << residue
             << ",\n  \"shifted_matrix_count\": \"" << CountString(count)
             << "\",\n  \"status\": \"PASS\"\n}\n";
      return output ? 0 : 1;
    }
    return 0;
  }
  if (argc > 2) return 2;
  std::vector<Row> rows;
  for (int q = 1; q <= 10; ++q) {
    for (int residue : {4, 5}) {
      const int budget = 9 * q + residue;
      int low = 0, high = 0;
      while (LowerGe(budget, low + 1)) ++low;
      while (UpperGe(budget, high + 1)) ++high;
      const int balanced = BalancedScore(q, residue);
      const int extra = balanced + 1 - 36 * low;
      const int cut = budget * budget / 4 - 20 * low;
      ShiftedCounter counter(high - low, extra);
      Count count = counter.Run();
      rows.push_back({q, residue, budget, balanced, low, high, high - low,
                      extra, cut, count});
      std::cout << "q=" << q << " r=" << residue << " k=" << budget
                << " count=" << CountString(count) << std::endl;
    }
  }

  const std::string output_path = argc == 2 ? argv[1] :
      math_ai::default_output("patterns/fixed_n9_layer_growth_forecast.json");
  std::ofstream output(output_path,
                       std::ios::binary | std::ios::trunc);
  output << "{\n  \"rows\": [\n";
  for (std::size_t i = 0; i < rows.size(); ++i) {
    const Row& r = rows[i];
    output << "    {\n"
           << "      \"q\": " << r.q << ",\n"
           << "      \"residue\": " << r.residue << ",\n"
           << "      \"budget\": " << r.budget << ",\n"
           << "      \"balanced_score\": " << r.balanced << ",\n"
           << "      \"hypothetical_score\": " << r.balanced + 1 << ",\n"
           << "      \"floor_low\": " << r.low << ",\n"
           << "      \"floor_high\": " << r.high << ",\n"
           << "      \"height\": " << r.height << ",\n"
           << "      \"extra_total\": " << r.extra << ",\n"
           << "      \"extra_4x5_cut_limit\": " << r.cut << ",\n"
           << "      \"shifted_matrix_count\": " << CountString(r.count) << "\n"
           << "    }" << (i + 1 == rows.size() ? "\n" : ",\n");
  }
  output << "  ],\n  \"status\": \"PASS\",\n"
         << "  \"generator\": \"fixed_n9_layer_growth_forecast_fast.cpp\"\n}\n";
  return output ? 0 : 1;
}
