// Multiplicity census for the certified odd product-step family.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>

int main(int argc, char** argv) {
    const std::int64_t limit = argc > 1 ? std::stoll(argv[1]) : 10000000LL;
    std::unordered_map<std::int64_t, int> multiplicity;
    multiplicity.reserve(static_cast<std::size_t>(limit / 8));
    std::int64_t parameter_pairs = 0;
    std::int64_t signed_occurrences = 0;
    for (std::int64_t u = 1; 10 * u * u - 8 * u + 1 <= limit; ++u) {
        const std::int64_t vmax = (limit + 4 * u - 1) / (10 * u - 4);
        for (std::int64_t v = u; v <= vmax; ++v) {
            if (u * u + v * v >= 3 * u * v) continue;
            ++parameter_pairs;
            const std::int64_t minus = 10 * u * v - 4 * (u + v) + 1;
            const std::int64_t plus = 10 * u * v + 4 * (u + v) + 1;
            if (minus > 0 && minus <= limit) {
                ++multiplicity[minus];
                ++signed_occurrences;
            }
            if (plus <= limit) {
                ++multiplicity[plus];
                ++signed_occurrences;
            }
        }
    }
    std::map<int, std::int64_t> histogram;
    int maximum = 0;
    for (const auto& [m, count] : multiplicity) {
        ++histogram[count];
        maximum = std::max(maximum, count);
    }
    std::vector<std::int64_t> examples;
    for (const auto& [m, count] : multiplicity) {
        if (count == maximum && examples.size() < 20) examples.push_back(m);
    }
    std::sort(examples.begin(), examples.end());
    std::cout << "{\n"
              << "  \"limit\": " << limit << ",\n"
              << "  \"admissible_unordered_pairs\": " << parameter_pairs << ",\n"
              << "  \"signed_parameter_occurrences\": " << signed_occurrences << ",\n"
              << "  \"distinct_M\": " << multiplicity.size() << ",\n"
              << "  \"maximum_representation_multiplicity\": " << maximum << ",\n"
              << "  \"histogram\": {";
    bool first = true;
    for (const auto& [count, number] : histogram) {
        if (!first) std::cout << ',';
        std::cout << "\n    \"" << count << "\": " << number;
        first = false;
    }
    std::cout << "\n  },\n  \"maximum_examples\": [";
    for (std::size_t i = 0; i < examples.size(); ++i) {
        if (i) std::cout << ", ";
        std::cout << examples[i];
    }
    std::cout << "],\n"
              << "  \"factor_identity\": \"(5M+3)/2=(5u+2sigma)(5v+2sigma)\"\n"
              << "}\n";
}
