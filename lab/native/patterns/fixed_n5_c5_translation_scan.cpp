#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <tuple>
#include <vector>
#include "../workspace.hpp"

using I = std::int64_t;

static I floor_div(I a, I b) {
    // All denominators used here are positive.
    if (a >= 0) return a / b;
    return - ((-a + b - 1) / b);
}

static std::array<int, 5> canonical_dihedral(std::array<int, 5> d) {
    std::array<int, 5> best = d;
    for (int rev = 0; rev < 2; ++rev) {
        std::array<int, 5> z = d;
        if (rev) std::reverse(z.begin(), z.end());
        for (int s = 0; s < 5; ++s) {
            std::array<int, 5> w{};
            for (int i = 0; i < 5; ++i) w[i] = z[(i + s) % 5];
            best = std::min(best, w);
        }
    }
    return best;
}

static I score(const std::array<I, 5>& e) {
    I m = 0;
    for (I v : e) m += v;
    for (int i = 0; i < 5; ++i) {
        m += floor_div(e[(i + 2) % 5] * e[(i + 4) % 5], e[(i + 3) % 5]);
    }
    return m;
}

static long double cost2(const std::array<I, 5>& e) {
    const long double r = (long double)e[0] * e[2] * e[4] /
                          ((long double)e[1] * e[3]);
    const long double t0 = 1.0L;
    const long double t1 = (long double)e[0] / r;
    const long double t2 = (long double)e[1] / e[0];
    const long double t3 = (long double)e[2] * e[0] /
                           ((long double)e[1] * r);
    const long double t4 = (long double)e[4] / r;
    const long double s = t0 + t1 + t2 + t3 + t4;
    return r * s * s;
}

struct Hit {
    std::array<int, 5> d{};
    int first_k = 0;
    int last_bad_k = 0;
    long double margin_at_probe = 0;
};

struct FiniteHit {
    std::array<int, 5> d{};
    int k = 0;
    I score_value = 0;
    long double cost_square = 0;
    long double right_cost_square = 0;
};

static long double even_g5_cost2(I m_even) {
    // Proven 4+1 formula: for M=2N minimize (N+5a)^2/(4a)
    // over positive a congruent to N modulo 2.  A short neighbourhood of
    // N/5 is enough by convexity; use a deliberately wider exact parity scan.
    const I n = m_even / 2;
    const I centre = std::max<I>(1, n / 5);
    long double best = std::numeric_limits<long double>::infinity();
    for (I a = std::max<I>(1, centre - 20); a <= centre + 22; ++a) {
        if (((a - n) & 1LL) != 0) continue;
        const long double z = (long double)n + 5.0L * a;
        best = std::min(best, z * z / (4.0L * a));
    }
    return best;
}

int main(int argc, char** argv) {
    const int radius = argc > 1 ? std::stoi(argv[1]) : 20;
    const int k_probe = argc > 2 ? std::stoi(argv[2]) : 100000;
    const int k_check_hi = argc > 3 ? std::stoi(argv[3]) : 2000;
    const std::string out = argc > 4 ? argv[4] :
        math_ai::default_output("patterns/fixed_n5_c5_translation_scan.json");

    std::set<std::array<int, 5>> seen;
    std::vector<Hit> hits;
    std::map<int, FiniteHit> finite_best;
    std::uint64_t raw = 0, score_patterns = 0;
    for (int d0 = -radius; d0 <= radius; ++d0)
    for (int d1 = -radius; d1 <= radius; ++d1)
    for (int d2 = -radius; d2 <= radius; ++d2)
    for (int d3 = -radius; d3 <= radius; ++d3) {
        const int d4 = 4 - d0 - d1 - d2 - d3;
        if (d4 < -radius || d4 > radius) continue;
        ++raw;
        std::array<int, 5> d{d0,d1,d2,d3,d4};
        d = canonical_dihedral(d);
        if (!seen.insert(d).second) continue;

        const int k_min = std::max(1, 1 - *std::min_element(d.begin(), d.end()));

        // Finite windows can beat the exact even right-neighbour even when
        // they fail the asymptotic continuous lower-bound test.  This is how
        // the M=367 witness arises, so census all checked k before applying
        // the asymptotic filter.
        for (int k = k_min; k <= std::max(k_check_hi, k_min); ++k) {
            std::array<I, 5> e{};
            for (int i = 0; i < 5; ++i) e[i] = (I)k + d[i];
            const I m = score(e);
            if (m != 10LL * k + 7) continue;
            const long double c2 = cost2(e);
            const long double right = even_g5_cost2(m + 1);
            if (!(c2 + 1e-14L < right)) continue;
            auto it = finite_best.find(k);
            if (it == finite_best.end() || c2 < it->second.cost_square) {
                finite_best[k] = FiniteHit{d, k, m, c2, right};
            }
        }

        const int kp = std::max(k_probe, k_min);
        std::array<I, 5> ep{};
        for (int i = 0; i < 5; ++i) ep[i] = (I)kp + d[i];
        if (score(ep) != 10LL * kp + 7) continue;
        ++score_patterns;

        const long double targetp = 25.0L * kp + 20.0L;
        const long double marginp = targetp - cost2(ep);
        if (!(marginp > 1e-12L)) continue;

        int last_bad = 0;
        int first_good = 0;
        bool thereafter = true;
        for (int k = k_min; k <= std::max(k_check_hi, k_min); ++k) {
            std::array<I, 5> e{};
            for (int i = 0; i < 5; ++i) e[i] = (I)k + d[i];
            const bool good = score(e) == 10LL * k + 7 &&
                cost2(e) < 25.0L * k + 20.0L;
            if (!good) {
                last_bad = k;
                first_good = 0;
            } else if (!first_good) {
                first_good = k;
            }
        }
        if (!first_good) thereafter = false;
        if (thereafter) hits.push_back({d, first_good, last_bad, marginp});
    }

    std::sort(hits.begin(), hits.end(), [](const Hit& a, const Hit& b) {
        if (a.first_k != b.first_k) return a.first_k < b.first_k;
        if (a.margin_at_probe != b.margin_at_probe)
            return a.margin_at_probe > b.margin_at_probe;
        return a.d < b.d;
    });

    std::ofstream f(out);
    f << std::setprecision(20);
    f << "{\n  \"radius\": " << radius
      << ",\n  \"k_probe\": " << k_probe
      << ",\n  \"k_check_hi\": " << k_check_hi
      << ",\n  \"raw_sum4_patterns\": " << raw
      << ",\n  \"dihedral_patterns\": " << seen.size()
      << ",\n  \"asymptotic_score_patterns\": " << score_patterns
      << ",\n  \"strict_patterns\": [\n";
    for (std::size_t j = 0; j < hits.size(); ++j) {
        const auto& h = hits[j];
        f << "    {\"d\": [";
        for (int i = 0; i < 5; ++i) {
            if (i) f << ",";
            f << h.d[i];
        }
        f << "], \"first_good_through_check\": " << h.first_k
          << ", \"last_bad\": " << h.last_bad_k
          << ", \"probe_margin\": " << (double)h.margin_at_probe << "}";
        if (j + 1 != hits.size()) f << ',';
        f << '\n';
    }
    f << "  ],\n  \"finite_even_neighbour_hits\": [\n";
    std::size_t jj = 0;
    for (const auto& [k, h] : finite_best) {
        f << "    {\"k\": " << k << ", \"M\": " << h.score_value
          << ", \"d\": [";
        for (int i = 0; i < 5; ++i) {
            if (i) f << ',';
            f << h.d[i];
        }
        f << "], \"cost_square\": " << (double)h.cost_square
          << ", \"right_cost_square\": " << (double)h.right_cost_square
          << ", \"margin\": " << (double)(h.right_cost_square-h.cost_square)
          << "}";
        if (++jj != finite_best.size()) f << ',';
        f << '\n';
    }
    f << "  ]\n}\n";

    std::cout << "raw=" << raw << " canonical=" << seen.size()
              << " score_patterns=" << score_patterns
              << " strict_patterns=" << hits.size()
              << " finite_hits=" << finite_best.size() << '\n';
    if (!hits.empty()) {
        const auto& h = hits.front();
        std::cout << "best first k=" << h.first_k << " d=";
        for (int z : h.d) std::cout << z << ',';
        std::cout << " margin@probe=" << (double)h.margin_at_probe << '\n';
    }
}
