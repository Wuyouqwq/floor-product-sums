// Fast heuristic search on exact-weight n=4 integer demand graphs.
//
// The convex value of a candidate graph is evaluated only when a feasible KKT
// support of the observed triangle-plus-pendant type exists.  Every reported
// winner is subsequently reconstructed and certified with Decimal radicals by
// merge_fixed_n4_graph_local.py; unsupported graphs are simply skipped, so
// this restriction can lose discoveries but cannot create a false witness.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

using Weights = std::array<int, 6>;
static constexpr std::array<std::array<int, 2>, 6> PAIRS{{
    {{0, 1}}, {{0, 2}}, {{0, 3}}, {{1, 2}}, {{1, 3}}, {{2, 3}}
}};

static int edge_index(int u, int v) {
    if (u > v) std::swap(u, v);
    for (int index = 0; index < 6; ++index) {
        if (PAIRS[index][0] == u && PAIRS[index][1] == v) return index;
    }
    throw std::logic_error("bad edge");
}

struct GraphValue {
    double cost = std::numeric_limits<double>::infinity();
    std::array<double, 4> x{};
    std::array<int, 4> active{};
};

static GraphValue triangle_value(const Weights& weights) {
    GraphValue best;
    // Product feasibility is an absolute statement.  A former relative test
    // scaled 2e-9 by the edge weight; at weights around 10^7 that admitted
    // genuine deficits near 0.03 and created false high-M improvements with
    // actual floor score M-2.  Keep a small absolute roundoff allowance here;
    // every reported improvement is still reconstructed with Decimal.
    constexpr double feasibility_tolerance = 5e-8;
    constexpr double kkt_tolerance = 2e-9;
    for (int pendant = 0; pendant < 4; ++pendant) {
        for (int attachment = 0; attachment < 4; ++attachment) {
            if (attachment == pendant) continue;
            int other[2];
            int count = 0;
            for (int vertex = 0; vertex < 4; ++vertex) {
                if (vertex != pendant && vertex != attachment) other[count++] = vertex;
            }
            const int v = other[0];
            const int w = other[1];
            const int uv_index = edge_index(attachment, v);
            const int uw_index = edge_index(attachment, w);
            const int vw_index = edge_index(v, w);
            const int pu_index = edge_index(pendant, attachment);
            const double uv = weights[uv_index];
            const double uw = weights[uw_index];
            const double vw = weights[vw_index];
            const double pu = weights[pu_index];
            std::array<double, 4> x{};
            x[attachment] = std::sqrt(uv * uw / vw);
            x[v] = uv / x[attachment];
            x[w] = uw / x[attachment];
            x[pendant] = pu / x[attachment];

            bool feasible = true;
            for (int edge = 0; edge < 6; ++edge) {
                const auto [i, j] = PAIRS[edge];
                if (x[i] * x[j] + feasibility_tolerance < weights[edge]) {
                    feasible = false;
                    break;
                }
            }
            if (!feasible) continue;

            const double residual = x[attachment] - x[pendant];
            const double lambda_uv = (residual + x[v] - x[w]) / 2.0;
            const double lambda_uw = (residual - x[v] + x[w]) / 2.0;
            const double lambda_vw = (x[v] + x[w] - residual) / 2.0;
            if (std::min({x[pendant], lambda_uv, lambda_uw, lambda_vw}) < -kkt_tolerance) continue;

            const double cost = x[0] + x[1] + x[2] + x[3];
            if (cost < best.cost) {
                best.cost = cost;
                best.x = x;
                best.active = {uv_index, uw_index, vw_index, pu_index};
                std::sort(best.active.begin(), best.active.end());
            }
        }
    }
    return best;
}

struct Seed {
    int m = 0;
    Weights weights{};
    double cost = 0.0;
};

struct SearchResult {
    int m = 0;
    Weights start{};
    Weights best{};
    GraphValue value{};
    double initial_cost = 0.0;
    std::uint64_t evaluations = 0;
    int successful_restart = 0;
};

static GraphValue evaluate(const Weights& weights, std::uint64_t& evaluations) {
    ++evaluations;
    return triangle_value(weights);
}

static std::pair<Weights, GraphValue> descend(
    Weights current,
    int maximum_steps,
    std::uint64_t& evaluations
) {
    GraphValue current_value = evaluate(current, evaluations);
    if (!std::isfinite(current_value.cost)) return {current, current_value};
    for (int step = 0; step < maximum_steps; ++step) {
        Weights best = current;
        GraphValue best_value = current_value;
        for (int source = 0; source < 6; ++source) {
            if (current[source] <= 1) continue;
            for (int destination = 0; destination < 6; ++destination) {
                if (source == destination) continue;
                Weights candidate = current;
                --candidate[source];
                ++candidate[destination];
                GraphValue value = evaluate(candidate, evaluations);
                if (value.cost + 2e-12 < best_value.cost) {
                    best = candidate;
                    best_value = value;
                }
            }
        }
        if (best == current) break;
        current = best;
        current_value = best_value;
    }
    return {current, current_value};
}

static Weights kick(Weights weights, int moves, std::mt19937_64& generator) {
    for (int move = 0; move < moves; ++move) {
        std::array<int, 6> sources{};
        int source_count = 0;
        for (int edge = 0; edge < 6; ++edge) {
            if (weights[edge] > 1) sources[source_count++] = edge;
        }
        std::uniform_int_distribution<int> source_distribution(0, source_count - 1);
        const int source = sources[source_distribution(generator)];
        std::uniform_int_distribution<int> destination_distribution(0, 4);
        int destination = destination_distribution(generator);
        if (destination >= source) ++destination;
        --weights[source];
        ++weights[destination];
    }
    return weights;
}

static std::vector<Seed> load_seeds(const std::string& path) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("cannot open seed file");
    std::string line;
    std::getline(input, line);
    std::vector<Seed> seeds;
    while (std::getline(input, line)) {
        if (line.empty()) continue;
        std::stringstream stream(line);
        std::string field;
        std::vector<std::string> fields;
        while (std::getline(stream, field, ',')) fields.push_back(field);
        if (fields.size() != 8) throw std::runtime_error("bad seed row");
        Seed seed;
        seed.m = std::stoi(fields[0]);
        for (int edge = 0; edge < 6; ++edge) seed.weights[edge] = std::stoi(fields[edge + 1]);
        seed.cost = std::stod(fields[7]);
        seeds.push_back(seed);
    }
    return seeds;
}

int main(int argc, char** argv) {
    if (argc != 7) {
        std::cerr << "usage: fixed_n4_graph_fast_search SEEDS.csv RESTARTS KICK_MAX STEPS THREADS OUT.csv\n";
        return 2;
    }
    const std::string seed_path = argv[1];
    const int restarts = std::stoi(argv[2]);
    const int kick_max = std::stoi(argv[3]);
    const int steps = std::stoi(argv[4]);
    const int threads = std::stoi(argv[5]);
    const std::string output_path = argv[6];
    std::vector<Seed> seeds = load_seeds(seed_path);
    std::vector<SearchResult> results(seeds.size());

#ifdef _OPENMP
    omp_set_num_threads(threads);
#endif
#pragma omp parallel for schedule(dynamic, 4)
    for (int index = 0; index < static_cast<int>(seeds.size()); ++index) {
        const Seed& seed = seeds[index];
        SearchResult result;
        result.m = seed.m;
        result.start = seed.weights;
        result.best = seed.weights;
        result.initial_cost = seed.cost;
        auto [local_weights, local_value] = descend(seed.weights, steps, result.evaluations);
        if (std::isfinite(local_value.cost) && local_value.cost < seed.cost + 2e-7) {
            result.best = local_weights;
            result.value = local_value;
        } else {
            result.value.cost = seed.cost;
        }
        std::mt19937_64 generator(0x9E3779B97F4A7C15ULL ^ static_cast<std::uint64_t>(seed.m));
        for (int restart = 1; restart <= restarts; ++restart) {
            const int moves = 2 + (restart - 1) % std::max(1, kick_max - 1);
            Weights kicked = kick(result.best, moves, generator);
            auto [candidate_weights, candidate_value] = descend(kicked, steps, result.evaluations);
            if (candidate_value.cost + 2e-12 < result.value.cost) {
                result.best = candidate_weights;
                result.value = candidate_value;
                result.successful_restart = restart;
            }
        }
        results[index] = result;
    }

    std::ofstream output(output_path);
    if (!output) throw std::runtime_error("cannot open output file");
    output << "M,w01,w02,w03,w12,w13,w23,cost,initial_cost,evaluations,restart,active\n";
    output << std::setprecision(17);
    std::size_t improvements = 0;
    std::uint64_t evaluations = 0;
    for (const SearchResult& result : results) {
        if (!std::isfinite(result.value.cost)) continue;
        if (result.value.cost + 2e-10 < result.initial_cost) ++improvements;
        evaluations += result.evaluations;
        output << result.m;
        for (int weight : result.best) output << ',' << weight;
        output << ',' << result.value.cost << ',' << result.initial_cost << ',' << result.evaluations
               << ',' << result.successful_restart << ',';
        for (int edge : result.value.active) output << edge;
        output << '\n';
    }
    std::cout << "{\"seeds\":" << seeds.size()
              << ",\"restarts\":" << restarts
              << ",\"kick_max\":" << kick_max
              << ",\"steps\":" << steps
              << ",\"threads\":" << threads
              << ",\"evaluations\":" << evaluations
              << ",\"improvements\":" << improvements
              << ",\"out\":\"" << output_path << "\"}\n";
    return 0;
}
