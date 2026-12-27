// Deterministic parallel common-denominator scanner for fixed n=4.
//
// Enumerates q=(b+x,b+y,b+z,b), defect >= x >= y >= z >= 0,
// and records the minimum exact-score cost sum(q)/sqrt(d).  Pair products are
// cached for every (d,b), and denominators are distributed with OpenMP.  This
// is a candidate generator, not a global lower-bound proof.

#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "../workspace.hpp"

#ifdef _OPENMP
#include <omp.h>
#endif

struct CommonCandidate {
    long double cost = std::numeric_limits<long double>::infinity();
    std::int64_t score = -1;
    int d = 0;
    std::array<std::int64_t, 4> q{};
};

static void consider(std::vector<CommonCandidate>& best, std::int64_t score,
                     long double cost, int d,
                     const std::array<std::int64_t, 4>& q) {
    if (score <= 0 || score >= static_cast<std::int64_t>(best.size())) return;
    auto& current = best[static_cast<std::size_t>(score)];
    if (cost + 1e-18L < current.cost) current = CommonCandidate{cost, score, d, q};
}

int main(int argc, char** argv) {
    const std::int64_t m_max = argc > 1 ? std::stoll(argv[1]) : 10000;
    const int d_max = argc > 2 ? std::stoi(argv[2]) : 1200;
    const int defect = argc > 3 ? std::stoi(argv[3]) : 22;
    const std::string out_path = argc > 4 ? argv[4] : math_ai::default_output("common/fixed_n4_common_parallel.csv");
    const std::int64_t score_max = m_max + 64;
    std::vector<CommonCandidate> global(static_cast<std::size_t>(score_max + 1));

#pragma omp parallel
    {
        std::vector<CommonCandidate> local(static_cast<std::size_t>(score_max + 1));
        const int width = defect + 1;
        std::vector<std::int64_t> pair(static_cast<std::size_t>(width * width));

#pragma omp for schedule(dynamic, 1)
        for (int d = 1; d <= d_max; ++d) {
            const int base_max = static_cast<int>(
                std::sqrt(static_cast<long double>((m_max + 64) * d) / 6.0L))
                + defect + 8;
            const long double root = std::sqrt(static_cast<long double>(d));
            for (int base = 1; base <= base_max; ++base) {
                for (int u = 0; u <= defect; ++u) {
                    for (int v = 0; v <= defect; ++v) {
                        const auto product = static_cast<std::int64_t>(base + u)
                                             * static_cast<std::int64_t>(base + v);
                        pair[static_cast<std::size_t>(u * width + v)] = product / d;
                    }
                }
                const auto at = [&](int u, int v) -> std::int64_t {
                    return pair[static_cast<std::size_t>(u * width + v)];
                };
                for (int z = 0; z <= defect; ++z) {
                    for (int y = z; y <= defect; ++y) {
                        for (int x = y; x <= defect; ++x) {
                            const std::int64_t score =
                                at(x, y) + at(x, z) + at(x, 0)
                                + at(y, z) + at(y, 0) + at(z, 0);
                            if (score <= 0 || score > score_max) continue;
                            const std::array<std::int64_t, 4> q = {
                                base + x, base + y, base + z, base};
                            const std::int64_t sum = q[0] + q[1] + q[2] + q[3];
                            consider(local, score, static_cast<long double>(sum) / root, d, q);
                        }
                    }
                }
            }
        }

#pragma omp critical
        {
            for (std::size_t score = 1; score < local.size(); ++score) {
                const auto& candidate = local[score];
                if (candidate.score > 0) {
                    consider(global, candidate.score, candidate.cost, candidate.d, candidate.q);
                }
            }
        }
    }

    std::ofstream out(out_path);
    out << "score,cost,d,q0,q1,q2,q3\n";
    out << std::setprecision(21);
    std::size_t records = 0;
    for (std::size_t score = 1; score < global.size(); ++score) {
        const auto& candidate = global[score];
        if (candidate.score <= 0) continue;
        ++records;
        out << candidate.score << ',' << candidate.cost << ',' << candidate.d;
        for (const auto value : candidate.q) out << ',' << value;
        out << '\n';
    }

#ifdef _OPENMP
    const int threads = omp_get_max_threads();
#else
    const int threads = 1;
#endif
    std::cerr << "{\"m_max\":" << m_max << ",\"d_max\":" << d_max
              << ",\"defect\":" << defect << ",\"threads\":" << threads
              << ",\"records\":" << records << ",\"out\":\"" << out_path << "\"}\n";
    return 0;
}
