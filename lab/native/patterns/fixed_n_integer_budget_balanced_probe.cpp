#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <mutex>
#include <random>
#include <string>
#include <thread>
#include <vector>

struct Task { int n, q, r, scale; };
struct Hit { Task t; long long baseline, best; std::vector<long long> parts; };

static long long score(const std::vector<long long>& x, long long den2) {
    long long s = 0;
    for (size_t i = 0; i < x.size(); ++i)
        for (size_t j = i + 1; j < x.size(); ++j)
            s += (x[i] * x[j]) / den2;
    return s;
}

static long long score_after_transfer(const std::vector<long long>& x, long long den2,
                                      int from, int to, long long amount,
                                      long long current_score) {
    const long long old_pair = (x[from] * x[to]) / den2;
    const long long new_pair = ((x[from] - amount) * (x[to] + amount)) / den2;
    long long result = current_score + new_pair - old_pair;
    for (int k = 0; k < static_cast<int>(x.size()); ++k) {
        if (k == from || k == to) continue;
        result += ((x[from] - amount) * x[k]) / den2 - (x[from] * x[k]) / den2;
        result += ((x[to] + amount) * x[k]) / den2 - (x[to] * x[k]) / den2;
    }
    return result;
}

static uint64_t mix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

int main(int argc, char** argv) {
    int nmax = argc > 1 ? std::stoi(argv[1]) : 15;
    int qmax = argc > 2 ? std::stoi(argv[2]) : 40;
    int mmax = argc > 3 ? std::stoi(argv[3]) : 60;
    int restarts = argc > 4 ? std::stoi(argv[4]) : 5;
    int steps = argc > 5 ? std::stoi(argv[5]) : 700;
    int nthreads = argc > 6 ? std::stoi(argv[6]) : 4;
    std::string out = argc > 7 ? argv[7] : "fixed_n_integer_budget_balanced_probe.json";
    if (nmax < 9 || qmax < 0 || mmax < 1 || restarts < 1 || steps < 1 || nthreads < 1) {
        std::cerr << "require nmax>=9, qmax>=0, mmax>=1, restarts>=1, steps>=1, nthreads>=1\n";
        return 2;
    }

    std::vector<Task> tasks;
    for (int n = 9; n <= nmax; ++n) {
        for (int r = 1; r < n; ++r) {
            if (r * (n - r) <= 2 * n) continue; // already rigorously settled
            for (int q = 0; q <= qmax; ++q)
                for (int m = 1; m <= mmax; ++m)
                    tasks.push_back({n, q, r, m});
        }
    }

    std::atomic<size_t> next{0};
    std::atomic<unsigned long long> states{0};
    std::mutex mu;
    std::vector<Hit> hits;

    auto worker = [&](int tid) {
        while (true) {
            size_t idx = next.fetch_add(1);
            if (idx >= tasks.size()) break;
            const Task t = tasks[idx];
            const long long k = 1LL * t.n * t.q + t.r;
            const long long square_sum = 1LL * (t.n - t.r) * t.q * t.q
                + 1LL * t.r * (t.q + 1) * (t.q + 1);
            const long long baseline = (k * k - square_sum) / 2;
            const long long den2 = 1LL * t.scale * t.scale;
            std::vector<long long> canonical(t.n, 1LL * t.q * t.scale);
            for (int i = 0; i < t.r; ++i) canonical[i] += t.scale;
            long long best = score(canonical, den2);
            std::vector<long long> best_x = canonical;
            std::mt19937_64 rng(mix64((uint64_t(idx) << 9) ^ uint64_t(tid) ^ 0xBA1A20260819ULL));
            std::uniform_real_distribution<double> unif(0.0, 1.0);

            for (int rr = 0; rr < restarts && best <= baseline; ++rr) {
                std::vector<long long> x = canonical;
                int kicks = 10 + int(rng() % 31);
                for (int z = 0; z < kicks; ++z) {
                    int i = int(rng() % t.n), j = int(rng() % t.n);
                    if (i == j || x[i] == 0) continue;
                    long long cap = std::min<long long>(x[i], std::max(1, t.scale));
                    long long a = 1 + static_cast<long long>(rng() % static_cast<uint64_t>(cap));
                    x[i] -= a; x[j] += a;
                }
                long long cur = score(x, den2);
                for (int st = 0; st < steps; ++st) {
                    int i = int(rng() % t.n), j = int(rng() % t.n);
                    if (i == j || x[i] == 0) continue;
                    long long cap = std::min<long long>(x[i], std::max(1, t.scale / 2 + 1));
                    long long a = 1 + static_cast<long long>(rng() % static_cast<uint64_t>(cap));
                    long long ns = score_after_transfer(x, den2, i, j, a, cur);
                    double temp = 1.8 * (1.0 - double(st) / steps) + 0.04;
                    bool accept = ns >= cur || unif(rng) < std::exp(double(ns - cur) / temp);
                    if (accept) {
                        x[i] -= a;
                        x[j] += a;
                        cur = ns;
                    }
                    if (cur > best) { best = cur; best_x = x; }
                    if (best > baseline) break;
                }
                states.fetch_add(steps);
            }
            if (best > baseline) {
                std::lock_guard<std::mutex> lock(mu);
                hits.push_back({t, baseline, best, best_x});
            }
        }
    };

    std::vector<std::thread> pool;
    for (int t = 0; t < nthreads; ++t) pool.emplace_back(worker, t);
    for (auto& th : pool) th.join();

    std::ofstream f(out);
    f << "{\n"
      << "  \"scope\": \"heuristic rational-grid local/annealing probe; not a proof\",\n"
      << "  \"n_range\": [9," << nmax << "],\n"
      << "  \"q_range\": [0," << qmax << "],\n"
      << "  \"scale_range\": [1," << mmax << "],\n"
      << "  \"only_unresolved_residues\": \"r(n-r)>2n\",\n"
      << "  \"tasks\": " << tasks.size() << ",\n"
      << "  \"nominal_anneal_states\": " << states.load() << ",\n"
      << "  \"improvements_over_balanced\": " << hits.size() << ",\n"
      << "  \"hits\": [\n";
    for (size_t z = 0; z < hits.size(); ++z) {
        const auto& h = hits[z];
        f << "    {\"n\":" << h.t.n << ",\"q\":" << h.t.q << ",\"r\":" << h.t.r
          << ",\"scale\":" << h.t.scale << ",\"baseline\":" << h.baseline
          << ",\"best\":" << h.best << ",\"parts\":[";
        for (size_t i = 0; i < h.parts.size(); ++i) { if (i) f << ','; f << h.parts[i]; }
        f << "]}" << (z + 1 == hits.size() ? "" : ",") << "\n";
    }
    f << "  ],\n  \"no_counterexample_found\": " << (hits.empty() ? "true" : "false") << "\n}\n";
    std::cout << "tasks=" << tasks.size() << " states=" << states.load()
              << " hits=" << hits.size() << " output=" << out << "\n";
    return 0;
}
