#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

struct Template {
    int a = 0;
    int b = 0;
    int cross = 0;
    int r = 0;
    double formal_gap = 0.0;
};

struct Result {
    Template t;
    long long hit_count = 0;
    int first_s = 0;
    int last_s = 0;
    long long first_score = 0;
    double first_cost = 0.0;
};

static long long h(int d, long long q) {
    const long long blocks = q / d;
    const long long tail = q % d;
    return 1LL * d * blocks * (blocks - 1) / 2 + blocks * tail;
}

static std::vector<Template> read_templates(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("cannot open input " + path);
    std::string line;
    std::getline(in, line);  // header
    std::vector<Template> rows;
    while (std::getline(in, line)) {
        if (line.empty()) continue;
        std::stringstream ss(line);
        std::string item;
        Template t;
        std::getline(ss, item, ','); t.a = std::stoi(item);
        std::getline(ss, item, ','); t.b = std::stoi(item);
        std::getline(ss, item, ','); t.cross = std::stoi(item);
        std::getline(ss, item, ','); t.r = std::stoi(item);
        std::getline(ss, item, ','); t.formal_gap = std::stod(item);
        rows.push_back(t);
    }
    return rows;
}

int main(int argc, char** argv) {
    try {
        std::string input;
        std::string output;
        int s_max = 1000000;
        for (int i = 1; i < argc; ++i) {
            std::string key = argv[i];
            if (i + 1 >= argc) throw std::runtime_error("missing value for " + key);
            std::string value = argv[++i];
            if (key == "--input") input = value;
            else if (key == "--out") output = value;
            else if (key == "--s-max") s_max = std::stoi(value);
            else throw std::runtime_error("unknown option " + key);
        }
        if (input.empty()) throw std::runtime_error("--input is required");
        if (output.empty()) throw std::runtime_error("--out is required");
        if (s_max < 1) throw std::runtime_error("s-max must be positive");
        const auto templates = read_templates(input);
        std::vector<Result> results(templates.size());
        const std::array<int, 6> ds{1, 2, 3, 5, 6, 7};

        #pragma omp parallel for schedule(dynamic, 1)
        for (long long index = 0; index < static_cast<long long>(templates.size()); ++index) {
            const Template t = templates[static_cast<std::size_t>(index)];
            Result result;
            result.t = t;
            const long long fixed_score = 1LL * t.a * t.r * (t.r - 1) / 2;
            const double fixed_cost = t.r * std::sqrt(static_cast<double>(t.a));
            const double bulk_cost = std::sqrt(static_cast<double>(t.b));
            for (int s = 1; s <= s_max; ++s) {
                const long long score =
                    1LL * t.b * s * (s - 1) / 2 + 1LL * t.cross * t.r * s + fixed_score;
                const double cost = s * bulk_cost + fixed_cost;
                bool visible = true;
                for (const int d : ds) {
                    const long long q = static_cast<long long>(
                        std::floor(cost * std::sqrt(static_cast<double>(d)))
                    );
                    if (h(d, q) >= score) {
                        visible = false;
                        break;
                    }
                }
                if (!visible) continue;
                ++result.hit_count;
                if (result.first_s == 0) {
                    result.first_s = s;
                    result.first_score = score;
                    result.first_cost = cost;
                }
                result.last_s = s;
            }
            results[static_cast<std::size_t>(index)] = result;
        }

        std::sort(results.begin(), results.end(), [](const Result& left, const Result& right) {
            if (left.t.formal_gap != right.t.formal_gap)
                return left.t.formal_gap > right.t.formal_gap;
            if (left.t.a != right.t.a) return left.t.a < right.t.a;
            if (left.t.b != right.t.b) return left.t.b < right.t.b;
            return left.t.r < right.t.r;
        });
        std::ofstream out(output);
        if (!out) throw std::runtime_error("cannot open output " + output);
        out << "score,cost,family,parameters,status,a,b,cross_floor,r,formal_limit_gap,"
               "six_d_hit_count,first_s,last_s,s_max\n";
        out << std::setprecision(17);
        long long surviving_templates = 0;
        double best_gap = -1.0;
        for (const Result& result : results) {
            if (result.hit_count == 0) continue;
            ++surviving_templates;
            best_gap = std::max(best_gap, result.t.formal_gap);
            out << result.first_score << ',' << result.first_cost << ','
                << "two_homogeneous_square_classes" << ','
                << "a=" << result.t.a << ";b=" << result.t.b << ";r=" << result.t.r << ','
                << "six_d_hit_float_filter_needs_exact_validation" << ','
                << result.t.a << ',' << result.t.b << ',' << result.t.cross << ',' << result.t.r << ','
                << result.t.formal_gap << ',' << result.hit_count << ',' << result.first_s << ','
                << result.last_s << ',' << s_max << '\n';
        }
        std::cerr << "templates=" << templates.size() << "; s_max=" << s_max
                  << "; six-d surviving templates=" << surviving_templates
                  << "; maximum formal gap=" << best_gap << "\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << "error: " << error.what() << "\n";
        return 2;
    }
}
