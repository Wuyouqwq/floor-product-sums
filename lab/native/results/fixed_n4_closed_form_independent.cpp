// Independent six-residue generator for the conjectural fixed-n=4 closed form.
//
// This program deliberately reads no candidate/frontier table.  It generates
// T_4^cand(M) directly through M_MAX, verifies monotonicity and the exact
// mod-6 plateau pattern in long double arithmetic, and audits the excess over
// the continuous four-variable lower bound sqrt(8M/3).

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

#include "../workspace.hpp"

namespace {

constexpr std::int64_t M_MAX = 100000000;

struct Value {
    long double cost;
    int branch;
    std::int64_t k;
};

std::int64_t integer_sqrt(std::int64_t q) {
    auto n = static_cast<std::int64_t>(std::sqrt(static_cast<long double>(q)));
    while ((n + 1) * (n + 1) <= q) ++n;
    while (n * n > q) --n;
    return n;
}

Value closed_cost(std::int64_t m) {
    const auto q = m / 6;
    const int r = static_cast<int>(m % 6);
    if (r == 0) return {4.0L * std::sqrt(static_cast<long double>(q)), 0, 0};
    if (r == 1) {
        const auto n = integer_sqrt(q);
        if (q <= n * (n + 1)) {
            return {
                2.0L * static_cast<long double>(2 * q + n + 1) /
                    std::sqrt(static_cast<long double>(q + n + 1)),
                11,
                n,
            };
        }
        return {
            2.0L * (
                std::sqrt(static_cast<long double>(q - n)) +
                std::sqrt(static_cast<long double>(q + n + 1))),
            12,
            n,
        };
    }
    if (r == 2) return {2.0L * std::sqrt(static_cast<long double>(4 * q + 2)), 2, 0};
    if (r == 3) {
        return {
            static_cast<long double>(4 * q + 3) /
                std::sqrt(static_cast<long double>(q + 1)),
            3,
            0,
        };
    }
    if (r == 4) {
        const auto n = integer_sqrt(q);
        if (q >= 1 && q < n * (n + 1)) {
            const auto k = n;
            const long double Q = static_cast<long double>(q + 1);
            const long double numerator =
                4.0L * Q * Q + 2.0L * static_cast<long double>(k) * Q -
                static_cast<long double>(k * k);
            return {
                numerator /
                    (Q * std::sqrt(static_cast<long double>(q + k + 1))),
                41,
                k,
            };
        }
        const auto k = n + 1;
        return {
            static_cast<long double>(4 * q + 2 * k + 3) /
                std::sqrt(static_cast<long double>(q + k + 1)),
            42,
            k,
        };
    }
    return {4.0L * std::sqrt(static_cast<long double>(q + 1)), 5, 0};
}

struct ResidueStats {
    std::int64_t count = 0;
    long double min_gap = std::numeric_limits<long double>::infinity();
    long double max_gap = -std::numeric_limits<long double>::infinity();
    std::int64_t min_gap_m = 0;
    std::int64_t max_gap_m = 0;
    long double last_gap = 0;
    long double tail_min_sqrtq_gap = std::numeric_limits<long double>::infinity();
    long double tail_max_sqrtq_gap = -std::numeric_limits<long double>::infinity();
};

void hash_mix(std::uint64_t& hash, std::uint64_t value) {
    for (int shift = 0; shift < 64; shift += 8) {
        hash ^= (value >> shift) & 0xffU;
        hash *= 1099511628211ULL;
    }
}

}  // namespace

int main(int argc, char** argv) {
    const std::string output = argc >= 2
                                   ? argv[1]
                                   : math_ai::default_output(
                                         "results/fixed_n4_closed_form_independent_1e8.json");

    std::array<ResidueStats, 6> stats{};
    std::array<std::int64_t, 6> forward_strict{};
    std::array<std::int64_t, 6> forward_equal{};
    std::array<std::int64_t, 6> forward_decrease{};
    std::array<std::int64_t, 2> r1_branches{};
    std::array<std::int64_t, 2> r4_branches{};
    std::int64_t monotonic_failures = 0;
    std::int64_t unexpected_plateaus = 0;
    std::int64_t missing_r5_plateaus = 0;
    std::int64_t r2_exact_square_certificates = 0;
    std::int64_t r2_numerically_unresolved = 0;
    long double most_negative_step = 0;
    long double smallest_strict_step = std::numeric_limits<long double>::infinity();
    std::uint64_t digest = 1469598103934665603ULL;

    Value previous = closed_cost(1);
    for (std::int64_t m = 1; m <= M_MAX; ++m) {
        const auto current = (m == 1 ? previous : closed_cost(m));
        const auto q = m / 6;
        const auto r = static_cast<int>(m % 6);
        const long double baseline =
            std::sqrt(8.0L * static_cast<long double>(m) / 3.0L);
        const long double gap = current.cost - baseline;
        auto& item = stats[r];
        ++item.count;
        if (gap < item.min_gap) item.min_gap = gap, item.min_gap_m = m;
        if (gap > item.max_gap) item.max_gap = gap, item.max_gap_m = m;
        item.last_gap = gap;
        if (q >= M_MAX / 6 - 1000000) {
            const long double scaled = std::sqrt(static_cast<long double>(q)) * gap;
            item.tail_min_sqrtq_gap = std::min(item.tail_min_sqrtq_gap, scaled);
            item.tail_max_sqrtq_gap = std::max(item.tail_max_sqrtq_gap, scaled);
        }

        if (current.branch == 11) ++r1_branches[0];
        if (current.branch == 12) ++r1_branches[1];
        if (current.branch == 41) ++r4_branches[0];
        if (current.branch == 42) ++r4_branches[1];

        // Digest branch/k and a scale-stable rounded cost integer.  This is a
        // reproducibility checksum, not an exact algebraic identity hash.
        const auto rounded = static_cast<std::uint64_t>(
            std::llround(current.cost * 1000000000000.0L));
        hash_mix(digest, static_cast<std::uint64_t>(m));
        hash_mix(digest, static_cast<std::uint64_t>(current.branch));
        hash_mix(digest, static_cast<std::uint64_t>(current.k));
        hash_mix(digest, rounded);

        if (m < M_MAX) {
            const auto next = closed_cost(m + 1);
            const long double delta = next.cost - current.cost;
            // The r=2 -> r=3 step is exceptionally small.  Direct subtraction
            // eventually loses it in double-like Windows long double, whereas
            // exact squaring gives
            //
            //   T_3^2-T_2^2 = 1/(q+1) > 0.
            //
            // Record that analytic certificate and use its cancellation-free
            // expression for the step size.
            if (r == 2) {
                ++r2_exact_square_certificates;
                ++forward_strict[r];
                if (delta <= 0) ++r2_numerically_unresolved;
                const long double exact_delta =
                    1.0L / (static_cast<long double>(q + 1) * (current.cost + next.cost));
                smallest_strict_step = std::min(smallest_strict_step, exact_delta);
            } else if (delta < 0) {
                ++monotonic_failures;
                ++forward_decrease[r];
                most_negative_step = std::min(most_negative_step, delta);
            } else if (delta == 0) {
                ++forward_equal[r];
                if (r != 5) ++unexpected_plateaus;
            } else {
                ++forward_strict[r];
                smallest_strict_step = std::min(smallest_strict_step, delta);
                if (r == 5) ++missing_r5_plateaus;
            }
        }
        previous = current;
    }

    std::ofstream stream(output);
    stream << std::setprecision(21);
    stream << "{\n";
    stream << "  \"scope\": {\"M_min\": 1, \"M_max\": " << M_MAX
           << ", \"source_tables_read\": 0, \"arithmetic\": \"long double\"},\n";
    stream << "  \"monotonic_failures\": " << monotonic_failures << ",\n";
    stream << "  \"unexpected_plateaus\": " << unexpected_plateaus << ",\n";
    stream << "  \"missing_residue5_plateaus\": " << missing_r5_plateaus << ",\n";
    stream << "  \"r2_exact_square_certificates\": " << r2_exact_square_certificates << ",\n";
    stream << "  \"r2_numerically_unresolved_but_exactly_positive\": "
           << r2_numerically_unresolved << ",\n";
    stream << "  \"most_negative_step\": " << most_negative_step << ",\n";
    stream << "  \"smallest_strict_forward_step\": " << smallest_strict_step << ",\n";
    stream << "  \"forward_step_counts_by_left_residue\": [\n";
    for (int r = 0; r < 6; ++r) {
        stream << "    {\"residue\": " << r << ", \"strict\": " << forward_strict[r]
               << ", \"equal\": " << forward_equal[r] << ", \"decrease\": "
               << forward_decrease[r] << "}" << (r == 5 ? "\n" : ",\n");
    }
    stream << "  ],\n";
    stream << "  \"branch_counts\": {\"r1_same_square\": " << r1_branches[0]
           << ", \"r1_two_square\": " << r1_branches[1]
           << ", \"r4_tight_cd\": " << r4_branches[0]
           << ", \"r4_slack_cd\": " << r4_branches[1] << "},\n";
    stream << "  \"gap_against_sqrt_8M_over_3_by_residue\": [\n";
    for (int r = 0; r < 6; ++r) {
        const auto& item = stats[r];
        stream << "    {\"residue\": " << r << ", \"count\": " << item.count
               << ", \"min_gap\": " << item.min_gap << ", \"min_gap_M\": "
               << item.min_gap_m << ", \"max_gap\": " << item.max_gap
               << ", \"max_gap_M\": " << item.max_gap_m << ", \"last_gap\": "
               << item.last_gap << ", \"tail_min_sqrt_q_times_gap\": "
               << item.tail_min_sqrtq_gap << ", \"tail_max_sqrt_q_times_gap\": "
               << item.tail_max_sqrtq_gap << "}" << (r == 5 ? "\n" : ",\n");
    }
    stream << "  ],\n";
    stream << "  \"fnv1a64_digest\": \"" << std::hex << std::setw(16)
           << std::setfill('0') << digest << std::dec << "\",\n";
    stream << "  \"status\": \"independent formula generation; not a global optimality proof\"\n";
    stream << "}\n";
    stream.close();

    std::cout << "wrote " << output << " monotonic_failures=" << monotonic_failures
              << " unexpected_plateaus=" << unexpected_plateaus
              << " missing_r5_plateaus=" << missing_r5_plateaus << "\n";
    return monotonic_failures || unexpected_plateaus || missing_r5_plateaus ? 1 : 0;
}
