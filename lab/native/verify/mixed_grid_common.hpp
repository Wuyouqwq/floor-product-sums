#ifndef MATH_AI_MIXED_GRID_COMMON_HPP
#define MATH_AI_MIXED_GRID_COMMON_HPP

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace math_ai::integer_grid {

inline long long floor_ratio_sqrt(long long numerator, long long radicand) {
    if (numerator < 0 || radicand <= 0) {
        throw std::invalid_argument("floor_ratio_sqrt requires numerator >= 0 and radicand > 0");
    }
    const __int128 square = static_cast<__int128>(numerator) * numerator;
    long long value = static_cast<long long>(
        std::sqrt(static_cast<long double>(numerator) * numerator / radicand));
    while (static_cast<__int128>(radicand) * (value + 1) * (value + 1) <= square) ++value;
    while (static_cast<__int128>(radicand) * value * value > square) --value;
    return value;
}

inline long long pairwise_floor_sum(const std::vector<int>& parts, int denominator) {
    if (denominator <= 0) {
        throw std::invalid_argument("pairwise_floor_sum requires a positive denominator");
    }
    long long score = 0;
    for (std::size_t i = 0; i < parts.size(); ++i) {
        for (std::size_t j = i + 1; j < parts.size(); ++j) {
            score += static_cast<long long>(parts[i]) * parts[j] / denominator;
        }
    }
    return score;
}

template <class Emit>
void visit_partitions_desc(
    int remaining,
    int maximum_part,
    int excluded_part,
    std::vector<int>& prefix,
    Emit& emit) {
    if (remaining < 0) {
        throw std::invalid_argument("partition total must be nonnegative");
    }
    if (remaining == 0) {
        emit(prefix);
        return;
    }
    for (int part = std::min(remaining, maximum_part); part >= 1; --part) {
        if (part == excluded_part) continue;
        prefix.push_back(part);
        visit_partitions_desc(remaining - part, part, excluded_part, prefix, emit);
        prefix.pop_back();
    }
}

}  // namespace math_ai::integer_grid

#endif  // MATH_AI_MIXED_GRID_COMMON_HPP
