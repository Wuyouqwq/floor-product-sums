#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <mutex>
#include <numeric>
#include <random>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

struct Options {
    int d_max = 100;
    double t_min = 4.0;
    double t_max = 22.0;
    int restarts = 3;
    int iterations = 600;
    std::uint64_t seed = 20260819ULL;
    std::string out = "grid_raw.tsv";
    std::vector<int> d_list;
    double x_max = 0.0;
};

static std::uint64_t splitmix64(std::uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

static long long isqrt_ll(long long n) {
    long long q = static_cast<long long>(std::sqrt(static_cast<long double>(n)));
    while ((q + 1) * (q + 1) <= n) ++q;
    while (q * q > n) --q;
    return q;
}

static int h(int d, long long q) {
    if (d == 1) return static_cast<int>(q * (q - 1) / 2);
    if (d == 2) return static_cast<int>((q * (q - 2) + 3) / 4);
    return static_cast<int>((q * (q - 3) + 5) / 6);
}

static int classical_score(int L, int D) {
    int best = 0;
    for (int d : {1, 2, 3}) {
        const long long q = isqrt_ll(1LL * L * L * d / D);
        // Correct the integer-division shortcut at the boundary.
        long long qq = q;
        while ((qq + 1) * (qq + 1) * D <= 1LL * L * L * d) ++qq;
        while (qq * qq * D > 1LL * L * L * d) --qq;
        best = std::max(best, h(d, qq));
    }
    return best;
}

static int score(const std::vector<int>& q, int D) {
    int s = 0;
    for (int i = 0; i < static_cast<int>(q.size()); ++i)
        for (int j = i + 1; j < static_cast<int>(q.size()); ++j)
            s += q[i] * q[j] / D;
    return s;
}

static int transfer_delta(const std::vector<int>& q, int D, int i, int j, int amount) {
    const int ai = q[i], aj = q[j];
    if (i == j || amount <= 0 || aj <= amount) return -1000000000;
    int delta = (ai + amount) * (aj - amount) / D - ai * aj / D;
    for (int k = 0; k < static_cast<int>(q.size()); ++k) {
        if (k == i || k == j) continue;
        delta += (ai + amount) * q[k] / D - ai * q[k] / D;
        delta += (aj - amount) * q[k] / D - aj * q[k] / D;
    }
    return delta;
}

static std::vector<int> gap_seed(int L, int r, int high_count, int gap) {
    int base = (L - high_count * gap) / r;
    if (base < 1) return {};
    std::vector<int> q(r, base);
    for (int i = 0; i < high_count; ++i) q[i] += gap;
    int remainder = L - std::accumulate(q.begin(), q.end(), 0);
    // Put one unit first on the high block, then on the low block.  This seed
    // exactly includes all recorded H_r partitions for a suitable gap.
    for (int i = 0; remainder > 0; ++i, --remainder) q[i % r] += 1;
    return q;
}

static void steepest_unit_hill(std::vector<int>& q, int D, int& current, int max_q) {
    const int r = static_cast<int>(q.size());
    for (int round = 0; round < 4 * r + 20; ++round) {
        int best_delta = 0, best_i = -1, best_j = -1;
        for (int i = 0; i < r; ++i) {
            for (int j = 0; j < r; ++j) {
                if (i == j || q[j] <= 1 || (max_q > 0 && q[i] >= max_q)) continue;
                const int delta = transfer_delta(q, D, i, j, 1);
                if (delta > best_delta) {
                    best_delta = delta;
                    best_i = i;
                    best_j = j;
                }
            }
        }
        if (best_delta <= 0) break;
        ++q[best_i];
        --q[best_j];
        current += best_delta;
    }
}

static std::pair<int, std::vector<int>> optimize_case(
    int D, int L, int r, int restarts, int iterations, std::uint64_t seed, int max_q
) {
    int best_score = -1;
    std::vector<int> best_q;
    const int max_gap = std::max(2, static_cast<int>(std::ceil(2.5 * std::sqrt(D))));

    // A deterministic few-level sweep supplies much stronger seeds than a
    // balanced partition alone while remaining cheap.
    for (int gap = 0; gap <= max_gap; ++gap) {
        for (int high = 0; high <= r; ++high) {
            auto q = gap_seed(L, r, high, gap);
            if (q.empty()) continue;
            if (max_q > 0 && *std::max_element(q.begin(), q.end()) > max_q) continue;
            int s = score(q, D);
            if (s > best_score) {
                best_score = s;
                best_q = std::move(q);
            }
        }
    }
    // Three-level seeds with one exceptional tail.  This tiny extra sweep is
    // important: it contains the recorded rational R_s pattern
    // (12^3,9^s,4)/sqrt(36), which a two-block start can miss.
    if (r >= 3) {
        const int tail_max = std::min(L - (r - 1), std::max(1, static_cast<int>(std::ceil(std::sqrt(D)))));
        for (int tail = 1; tail <= tail_max; ++tail) {
            const int remaining_L = L - tail;
            for (int gap = 0; gap <= max_gap; ++gap) {
                for (int high = 0; high <= r - 1; ++high) {
                    auto core = gap_seed(remaining_L, r - 1, high, gap);
                    if (core.empty()) continue;
                    core.push_back(tail);
                    if (max_q > 0 && *std::max_element(core.begin(), core.end()) > max_q) continue;
                    int s = score(core, D);
                    if (s > best_score) {
                        best_score = s;
                        best_q = std::move(core);
                    }
                }
            }
        }
    }
    if (best_q.empty()) return {-1, {}};
    steepest_unit_hill(best_q, D, best_score, max_q);

    std::mt19937_64 rng(seed);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    for (int restart = 0; restart < restarts; ++restart) {
        std::vector<int> q = best_q;
        // Diversify by sum-preserving transfers.  Later restarts kick harder.
        const int kicks = (restart + 1) * (2 * r + 5);
        for (int z = 0; z < kicks; ++z) {
            int i = static_cast<int>(rng() % r);
            int j = static_cast<int>(rng() % r);
            if (i == j || q[j] <= 1 || (max_q > 0 && q[i] >= max_q)) continue;
            int cap = std::min(q[j] - 1, std::max(1, L / (3 * r)));
            if (max_q > 0) cap = std::min(cap, max_q - q[i]);
            if (cap <= 0) continue;
            int amount = 1 + static_cast<int>(rng() % cap);
            q[i] += amount;
            q[j] -= amount;
        }
        int current = score(q, D);
        std::vector<int> local_best = q;
        int local_best_score = current;
        for (int it = 0; it < iterations; ++it) {
            int i = static_cast<int>(rng() % r);
            int j = static_cast<int>(rng() % r);
            if (i == j || q[j] <= 1 || (max_q > 0 && q[i] >= max_q)) continue;
            int cap = std::min(q[j] - 1, std::max(1, L / (4 * r)));
            if (max_q > 0) cap = std::min(cap, max_q - q[i]);
            if (cap <= 0) continue;
            int amount = (rng() % 5 == 0) ? 1 + static_cast<int>(rng() % cap) : 1;
            int delta = transfer_delta(q, D, i, j, amount);
            const double progress = static_cast<double>(it) / std::max(1, iterations - 1);
            const double temperature = 1.75 * (1.0 - progress) + 0.04;
            if (delta >= 0 || uniform(rng) < std::exp(static_cast<double>(delta) / temperature)) {
                q[i] += amount;
                q[j] -= amount;
                current += delta;
                if (current > local_best_score) {
                    local_best_score = current;
                    local_best = q;
                }
            }
        }
        steepest_unit_hill(local_best, D, local_best_score, max_q);
        if (local_best_score > best_score) {
            best_score = local_best_score;
            best_q = std::move(local_best);
        }
    }
    std::sort(best_q.begin(), best_q.end(), std::greater<int>());
    return {best_score, best_q};
}

struct Row {
    int score, baseline, D, L, r;
    std::vector<int> q;
};

static Options parse_options(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        std::string key = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argc) throw std::runtime_error("missing value for " + key);
            return argv[++i];
        };
        if (key == "--d-max") o.d_max = std::stoi(value());
        else if (key == "--t-min") o.t_min = std::stod(value());
        else if (key == "--t-max") o.t_max = std::stod(value());
        else if (key == "--restarts") o.restarts = std::stoi(value());
        else if (key == "--iterations") o.iterations = std::stoi(value());
        else if (key == "--seed") o.seed = std::stoull(value());
        else if (key == "--out") o.out = value();
        else if (key == "--x-max") o.x_max = std::stod(value());
        else if (key == "--d-list") {
            std::stringstream ss(value());
            std::string item;
            while (std::getline(ss, item, ',')) o.d_list.push_back(std::stoi(item));
        }
        else throw std::runtime_error("unknown option " + key);
    }
    if (!(o.d_max >= 1 && o.t_min >= 2.0 && o.t_max >= o.t_min && o.restarts >= 0 && o.iterations >= 0))
        throw std::runtime_error("invalid option range");
    return o;
}

int main(int argc, char** argv) {
    try {
        const Options o = parse_options(argc, argv);
        std::vector<std::tuple<int, int, int>> cases;
        std::vector<int> denominators;
        if (o.d_list.empty()) {
            for (int D = 1; D <= o.d_max; ++D) denominators.push_back(D);
        } else {
            denominators = o.d_list;
            std::sort(denominators.begin(), denominators.end());
            denominators.erase(std::unique(denominators.begin(), denominators.end()), denominators.end());
        }
        for (int D : denominators) {
            if (D <= 0) throw std::runtime_error("denominators must be positive");
            int L0 = static_cast<int>(std::ceil(o.t_min * std::sqrt(D) - 1e-12));
            int L1 = static_cast<int>(std::floor(o.t_max * std::sqrt(D) + 1e-12));
            for (int L = L0; L <= L1; ++L) {
                const int baseline = classical_score(L, D);
                const int r_max = static_cast<int>(std::floor(L / std::sqrt(D) + 1e-12));
                const int max_q = o.x_max > 0.0
                    ? static_cast<int>(std::floor(o.x_max * std::sqrt(D) + 1e-12)) : 0;
                const int r_min = max_q > 0 ? std::max(2, (L + max_q - 1) / max_q) : 2;
                for (int r = r_min; r <= r_max; ++r) {
                    // Continuous upper bound at fixed support; skip cases that
                    // cannot possibly exceed the classical score.
                    const long double ub_real = static_cast<long double>(r - 1) * L * L /
                                                (2.0L * r * D);
                    const int ub = static_cast<int>(std::floor(ub_real + 1e-15L));
                    if (ub > baseline) cases.emplace_back(D, L, r);
                }
            }
        }

        std::vector<Row> rows;
        std::mutex rows_mutex;
        std::atomic<std::size_t> done{0};

        #pragma omp parallel for schedule(dynamic, 8)
        for (long long idx = 0; idx < static_cast<long long>(cases.size()); ++idx) {
            auto [D, L, r] = cases[static_cast<std::size_t>(idx)];
            const int baseline = classical_score(L, D);
            const std::uint64_t case_seed = splitmix64(o.seed ^ (static_cast<std::uint64_t>(D) << 40) ^
                                                       (static_cast<std::uint64_t>(L) << 16) ^ r);
            const int max_q = o.x_max > 0.0
                ? static_cast<int>(std::floor(o.x_max * std::sqrt(D) + 1e-12)) : 0;
            auto [s, q] = optimize_case(D, L, r, o.restarts, o.iterations, case_seed, max_q);
            if (s > baseline) {
                std::lock_guard<std::mutex> lock(rows_mutex);
                rows.push_back(Row{s, baseline, D, L, r, std::move(q)});
            }
            ++done;
        }

        std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b) {
            const long long left = 1LL * a.L * a.L * b.D;
            const long long right = 1LL * b.L * b.L * a.D;
            if (left != right) return left < right;
            if (a.score != b.score) return a.score > b.score;
            if (a.D != b.D) return a.D < b.D;
            return a.q < b.q;
        });

        std::ofstream out(o.out);
        if (!out) throw std::runtime_error("cannot open output " + o.out);
        out << "score\tcost_numerator\tcost_denominator\tcost\tfamily\tparameters\tstatus"
               "\tclassical_score_at_cost\tsurplus_over_classical\tr\tparts\n";
        out << std::setprecision(17);
        for (const Row& row : rows) {
            out << row.score << '\t' << row.L << '\t' << row.D << '\t'
                << row.L / std::sqrt(static_cast<double>(row.D)) << '\t'
                << "grid" << '\t' << "D=" << row.D << ",L=" << row.L << ",r=" << row.r << '\t'
                << (row.score <= 100 ? "known_range_support" : "heuristic_prediction") << '\t'
                << row.baseline << '\t' << row.score - row.baseline << '\t' << row.r << '\t';
            for (std::size_t i = 0; i < row.q.size(); ++i) {
                if (i) out << ',';
                out << row.q[i];
            }
            out << '\n';
        }
        std::cerr << "searched " << cases.size() << " support cases; wrote " << rows.size()
                  << " classical-beating rows to " << o.out << "\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << "error: " << e.what() << '\n';
        return 2;
    }
}
