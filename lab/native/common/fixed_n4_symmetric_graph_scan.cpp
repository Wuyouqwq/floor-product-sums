// Direct near-balanced scan of symmetric integer demand graphs for n=4.
//
// For M=6q+4 enumerate
//   a + c + 2(b+e) = M, b >= e > 0,
// in deterministic windows around the balanced split.  Each graph value is
// evaluated by the exact one-dimensional reduction in double precision; the
// selected winners are re-evaluated with high-precision Decimal arithmetic by
// the Python merger before entering any candidate table.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

struct Winner {
    double cost = std::numeric_limits<double>::infinity();
    int a = 0;
    int b = 0;
    int e = 0;
    int c = 0;
};

static double reduced_cost(int a, int b, int e, int c) {
    if (b < e) std::swap(b, e);
    const double da = static_cast<double>(a);
    const double db = static_cast<double>(b);
    const double de = static_cast<double>(e);
    const double dc = static_cast<double>(c);
    const double root_a = std::sqrt(da);
    const double candidates[] = {
        root_a,
        std::sqrt((db + de) / 2.0),
        std::sqrt(db * de / dc),
        db / std::sqrt(dc),
        db / std::sqrt(2.0 * db + dc),
    };
    double best = std::numeric_limits<double>::infinity();
    for (double raw_a : candidates) {
        const double A = std::max(raw_a, root_a);
        const double lower_c = db / A;
        const double lower_d = de / A;
        double C;
        double D;
        if (lower_c * lower_d >= dc) {
            C = lower_c;
            D = lower_d;
        } else if (lower_c <= std::sqrt(dc)) {
            C = std::sqrt(dc);
            D = C;
        } else {
            C = lower_c;
            D = dc / lower_c;
        }
        best = std::min(best, 2.0 * A + C + D);
    }
    return best;
}

int main(int argc, char** argv) {
    if (argc != 6) {
        std::cerr << "usage: fixed_n4_symmetric_graph_scan M_MAX H_WINDOW J_WINDOW K_OFFSET OUT.csv\n";
        return 2;
    }
    const int m_max = std::stoi(argv[1]);
    const int h_window = std::stoi(argv[2]);
    const int j_window = std::stoi(argv[3]);
    const int k_offset = std::stoi(argv[4]);
    const std::string output_path = argv[5];
    if (m_max < 10 || h_window < 0 || j_window < 0 || k_offset < 0) {
        throw std::invalid_argument("invalid nonnegative scan bounds");
    }

    const int q_max = (m_max - 4) / 6;
    std::vector<Winner> winners(q_max + 1);

#pragma omp parallel for schedule(dynamic, 8)
    for (int q = 1; q <= q_max; ++q) {
        const int m = 6 * q + 4;
        if (m > m_max) continue;
        Winner best;
        const int central_s = 2 * q + 1;  // b+e
        for (int h = -h_window; h <= h_window; ++h) {
            const int s = central_s + h;
            const int endpoint_sum = m - 2 * s;  // a+c
            if (s < 2 || endpoint_sum < 2) continue;
            const int balanced_b = (s + 1) / 2;
            for (int j = 0; j <= j_window; ++j) {
                const int b = balanced_b + j;
                const int e = s - b;
                if (e <= 0) break;
                const int high0 = (endpoint_sum + 1) / 2;
                const int k_max = std::min(
                    endpoint_sum - high0 - 1,
                    3 * static_cast<int>(std::sqrt(static_cast<double>(q + 1))) + k_offset
                );
                for (int k = 0; k <= k_max; ++k) {
                    const int high = high0 + k;
                    const int low = endpoint_sum - high;
                    if (low <= 0) break;
                    const int endpoints[2][2] = {{high, low}, {low, high}};
                    for (const auto& endpoint : endpoints) {
                        const int a = endpoint[0];
                        const int c = endpoint[1];
                        const double value = reduced_cost(a, b, e, c);
                        if (value < best.cost) {
                            best = Winner{value, a, b, e, c};
                        }
                    }
                }
            }
        }
        winners[q] = best;
    }

    std::ofstream output(output_path);
    if (!output) throw std::runtime_error("cannot open output file");
    output << "M,a,b,e,c,cost\n" << std::setprecision(17);
    std::size_t records = 0;
    for (int q = 1; q <= q_max; ++q) {
        const int m = 6 * q + 4;
        const Winner& winner = winners[q];
        if (m > m_max || !std::isfinite(winner.cost)) continue;
        output << m << ',' << winner.a << ',' << winner.b << ',' << winner.e << ','
               << winner.c << ',' << winner.cost << '\n';
        ++records;
    }
    std::cout << "{\"m_max\":" << m_max
              << ",\"h_window\":" << h_window
              << ",\"j_window\":" << j_window
              << ",\"k_offset\":" << k_offset
              << ",\"records\":" << records
              << ",\"out\":\"" << output_path << "\"}\n";
    return 0;
}
