// Aggressive candidate generator for the fixed-n=4 problem.
//
// This is deliberately a discovery engine, not a lower-bound proof.  It merges
// several exact-score construction classes and writes their threshold envelope:
//   1) balanced common-denominator quadruples q_i/sqrt(d);
//   2) two equal-coordinate cliques (sqrt(a))^2 U (sqrt(b))^2;
//   3) same-square-class 2+2 blocks (sqrt(a))^2 U (c/sqrt(a))^2;
//   4) 3+1 blocks (sqrt(a))^3 U (c/sqrt(a));
//   5) the exact fixed-n=3 formula as a support-at-most-three fallback.
// Scores are exact 64-bit integers; costs are long doubles for ranking.  Any
// especially close event should subsequently be compared with exact surds.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "../workspace.hpp"

struct Candidate {
    long double cost = std::numeric_limits<long double>::infinity();
    std::string description;
    std::int64_t exact_score = -1;
};

static void consider(std::vector<Candidate>& exact, std::int64_t score, long double cost,
                     const std::string& description) {
    if (score < 0) return;
    const std::size_t index = static_cast<std::size_t>(std::min<std::int64_t>(score, exact.size() - 1));
    if (cost + 1e-18L < exact[index].cost) {
        exact[index] = Candidate{cost, description, score};
    }
}

static std::int64_t common_score(const std::int64_t q[4], std::int64_t d) {
    std::int64_t result = 0;
    for (int i = 0; i < 4; ++i)
        for (int j = i + 1; j < 4; ++j) result += q[i] * q[j] / d;
    return result;
}

static std::int64_t floor_sqrt_product(std::int64_t a, std::int64_t b) {
    const long double estimate = std::sqrt(static_cast<long double>(a) * static_cast<long double>(b));
    std::int64_t value = static_cast<std::int64_t>(estimate);
    const __int128 product = static_cast<__int128>(a) * b;
    while (static_cast<__int128>(value + 1) * (value + 1) <= product) ++value;
    while (static_cast<__int128>(value) * value > product) --value;
    return value;
}

static long double g3_cost(std::int64_t m) {
    if (m <= 0) return 0;
    if (m == 1) return 2;
    if (m == 2) return 2 * std::sqrt(2.0L);
    const std::int64_t q = m / 3;
    switch (m % 3) {
        case 0: return 3 * std::sqrt(static_cast<long double>(q));
        case 1: return static_cast<long double>(3 * q + 2) / std::sqrt(static_cast<long double>(q + 1));
        default: return static_cast<long double>(3 * q + 1) / std::sqrt(static_cast<long double>(q));
    }
}

int main(int argc, char** argv) {
    const std::int64_t m_max = argc > 1 ? std::stoll(argv[1]) : 10000;
    const int d_max = argc > 2 ? std::stoi(argv[2]) : 300;
    const int defect = argc > 3 ? std::stoi(argv[3]) : 14;
    const std::string out_path = argc > 4 ? argv[4] : math_ai::default_output("common/fixed_n4_fast_candidates.csv");
    std::vector<Candidate> exact(static_cast<std::size_t>(m_max + 1));

    // Common denominator quadruples with bounded spread.  The base upper bound
    // is intentionally generous; scores above m_max are clamped and remain
    // valid candidates for the final threshold.
    for (int d = 1; d <= d_max; ++d) {
        const int base_max = static_cast<int>(std::sqrt(static_cast<long double>((m_max + 64) * d) / 6.0L)) + defect + 8;
        const long double root = std::sqrt(static_cast<long double>(d));
        for (int base = 1; base <= base_max; ++base) {
            for (int z = 0; z <= defect; ++z) {
                for (int y = z; y <= defect; ++y) {
                    for (int x = y; x <= defect; ++x) {
                        std::int64_t q[4] = {base + x, base + y, base + z, base};
                        const std::int64_t score = common_score(q, d);
                        if (score == 0 || score > m_max + 64) continue;
                        const std::int64_t sum = q[0] + q[1] + q[2] + q[3];
                        std::ostringstream desc;
                        desc << "common:d=" << d << ":q=" << q[0] << ',' << q[1] << ',' << q[2] << ',' << q[3];
                        consider(exact, score, static_cast<long double>(sum) / root, desc.str());
                    }
                }
            }
        }
    }

    // Two independent 2-cliques.  This contains the multiradical M=19 and M=43
    // mechanisms.  a+b already lower-bounds the score, so the triangular loop
    // is finite without an arbitrary radical cutoff.
    for (std::int64_t a = 1; a <= m_max + 64; ++a) {
        for (std::int64_t b = a; a + b <= m_max + 64; ++b) {
            const std::int64_t score = a + b + 4 * floor_sqrt_product(a, b);
            if (score > m_max + 64) continue;
            const long double cost = 2 * std::sqrt(static_cast<long double>(a)) + 2 * std::sqrt(static_cast<long double>(b));
            std::ostringstream desc;
            desc << "mixed_2x2:a=" << a << ":b=" << b;
            consider(exact, score, cost, desc.str());
        }
    }

    // Same square class 2+2 block.
    for (std::int64_t a = 1; a <= m_max + 64; ++a) {
        const long double root = std::sqrt(static_cast<long double>(a));
        for (std::int64_t c = 1; a + 4 * c <= m_max + 64; ++c) {
            const std::int64_t score = a + 4 * c + c * c / a;
            if (score > m_max + 64) continue;
            const long double cost = 2 * static_cast<long double>(a + c) / root;
            std::ostringstream desc;
            desc << "same_2x2:a=" << a << ":c=" << c;
            consider(exact, score, cost, desc.str());
        }
    }

    // Three equal large points and one same-class tail.
    for (std::int64_t a = 1; 3 * a <= m_max + 64; ++a) {
        const long double root = std::sqrt(static_cast<long double>(a));
        for (std::int64_t c = 1; 3 * (a + c) <= m_max + 64; ++c) {
            const std::int64_t score = 3 * (a + c);
            const long double cost = static_cast<long double>(3 * a + c) / root;
            std::ostringstream desc;
            desc << "same_3x1:a=" << a << ":c=" << c;
            consider(exact, score, cost, desc.str());
        }
    }

    // Deterministic residue families.  Keeping them explicit is important:
    // a bounded-d common-grid scan approximates some of these irrationally
    // scaled constructions extremely closely but need not represent them
    // exactly once q grows beyond d_max.
    for (std::int64_t q = 0; 6 * q <= m_max + 64; ++q) {
        if (q >= 1) {
            {
                std::ostringstream desc;
                desc << "formula_r0:q=" << q;
                consider(exact, 6 * q, 4 * std::sqrt(static_cast<long double>(q)), desc.str());
            }
        }
        {
            const std::int64_t score = 6 * q + 2;
            const long double cost = 2 * std::sqrt(static_cast<long double>(4 * q + 2));
            std::ostringstream desc;
            desc << "formula_r2:q=" << q;
            consider(exact, score, cost, desc.str());
        }
        {
            const std::int64_t score = 6 * q + 3;
            const long double cost = static_cast<long double>(4 * q + 3) /
                                     std::sqrt(static_cast<long double>(q + 1));
            std::ostringstream desc;
            desc << "formula_r3:q=" << q;
            consider(exact, score, cost, desc.str());
        }
        {
            const std::int64_t score = 6 * q + 6;
            const long double cost = 4 * std::sqrt(static_cast<long double>(q + 1));
            std::ostringstream desc;
            desc << "formula_r6:q=" << q;
            consider(exact, score, cost, desc.str());
        }
    }

    // Convert exact-score candidates to threshold candidates by a suffix minimum.
    std::vector<Candidate> threshold = exact;
    for (std::int64_t m = m_max - 1; m >= 0; --m) {
        if (threshold[static_cast<std::size_t>(m + 1)].cost < threshold[static_cast<std::size_t>(m)].cost) {
            threshold[static_cast<std::size_t>(m)] = threshold[static_cast<std::size_t>(m + 1)];
        }
    }
    for (std::int64_t m = 1; m <= m_max; ++m) {
        const long double fallback = g3_cost(m);
        if (fallback < threshold[static_cast<std::size_t>(m)].cost) {
            threshold[static_cast<std::size_t>(m)] = Candidate{fallback, "support3_exact", m};
        }
    }

    std::ofstream out(out_path);
    out << "M,cost,construction,construction_score\n";
    out << std::setprecision(21);
    for (std::int64_t m = 1; m <= m_max; ++m) {
        const Candidate& row = threshold[static_cast<std::size_t>(m)];
        out << m << ',' << row.cost << ',' << '"' << row.description << '"' << ',' << row.exact_score << '\n';
    }
    std::cerr << "{\"m_max\":" << m_max << ",\"d_max\":" << d_max << ",\"defect\":" << defect
              << ",\"out\":\"" << out_path << "\"}\n";
    return 0;
}
