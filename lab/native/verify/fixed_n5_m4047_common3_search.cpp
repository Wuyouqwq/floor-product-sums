#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>

using i64 = std::int64_t;

static i64 ceil_sqrt(i64 n) {
    i64 s = static_cast<i64>(std::sqrt(static_cast<long double>(n)));
    while (s * s < n) ++s;
    while (s > 0 && (s - 1) * (s - 1) >= n) --s;
    return s;
}

static i64 strict_upper_sqrt(i64 n) {
    // Largest s with s^2<n.
    i64 s = static_cast<i64>(std::sqrt(static_cast<long double>(n)));
    while ((s + 1) * (s + 1) < n) ++s;
    while (s * s >= n) --s;
    return s;
}

int main(int argc, char** argv) {
    if (argc != 5 && argc != 7) {
        std::cerr << "usage: search target_M min_den max_den output_json [upper_square_num upper_square_den]\n";
        return 2;
    }
    const int target = std::stoi(argv[1]);
    const int min_den = std::stoi(argv[2]);
    const int max_den = std::stoi(argv[3]);
    const std::string output = argv[4];
    const i64 upper_num = argc == 7 ? std::stoll(argv[5]) : 5LL * (target + 1);
    const i64 upper_den = argc == 7 ? std::stoll(argv[6]) : 2LL;
    i64 denominator_count = 0, sum_candidates = 0, vector_candidates = 0;
    int best_score = -1;
    i64 best_D = 0, best_S = 0, best_p = 0, best_r = 0, best_t = 0;

    for (i64 D = min_den; D <= max_den; ++D) {
        ++denominator_count;
        // Continuous pair sum must be at least target, while
        // cost^2 < (5/2)(target+1).
        const i64 lower_numerator = 10LL * target * D;
        i64 Slo = ceil_sqrt((lower_numerator + 3) / 4);
        while (4 * Slo * Slo < lower_numerator) ++Slo;
        const i64 upper_scaled = upper_num * D;
        i64 Shi = static_cast<i64>(std::sqrt(static_cast<long double>(upper_scaled) / upper_den));
        while (upper_den * (Shi + 1) * (Shi + 1) < upper_scaled) ++Shi;
        while (upper_den * Shi * Shi >= upper_scaled) --Shi;
        for (i64 S = Slo; S <= Shi; ++S) {
            ++sum_candidates;
            const i64 variance_budget = 4 * S * S - 10LL * target * D;
            if (variance_budget < 0) continue;
            // Sorted shape (p,p,p,r,t), but r/t may lie on either side of p.
            // Iterating r<=t and every p still covers the whole 3+1+1 family.
            for (i64 p = 0; 3 * p <= S; ++p) {
                const i64 R = S - 3 * p;
                const i64 half = R / 2;
                // Start at balanced tails and move apart; variance is monotone.
                for (i64 z = 0; z <= half; ++z) {
                    const i64 r = half - z;
                    const i64 t = R - r;
                    const i64 variance = 3 * (p - r) * (p - r)
                                       + 3 * (p - t) * (p - t)
                                       + (r - t) * (r - t);
                    if (variance > variance_budget) {
                        // It is monotone in z from the balanced pair.
                        if (z == 0) break;
                        break;
                    }
                    ++vector_candidates;
                    const int score = static_cast<int>(
                        3 * ((p * p) / D) +
                        3 * ((p * r) / D) +
                        3 * ((p * t) / D) +
                        ((r * t) / D));
                    if (score > best_score) {
                        best_score = score;
                        best_D = D; best_S = S; best_p = p; best_r = r; best_t = t;
                    }
                    if (score >= target) {
                        std::cout << "FOUND D=" << D << " S=" << S << " p=" << p
                                  << " r=" << r << " t=" << t << " score=" << score << "\n";
                    }
                }
            }
        }
    }
    std::ofstream out(output);
    out << "{\n"
        << "  \"denominator_range\": [" << min_den << ", " << max_den << "],\n"
        << "  \"target_M\": " << target << ",\n"
        << "  \"shape\": \"(p,p,p,r,t)/sqrt(D)\",\n"
        << "  \"strict_cost_square_bound\": \""<<upper_num<<"/"<<upper_den<<"\",\n"
        << "  \"denominators_checked\": " << denominator_count << ",\n"
        << "  \"admissible_integer_sums_checked\": " << sum_candidates << ",\n"
        << "  \"variance_pruned_vectors_checked\": " << vector_candidates << ",\n"
        << "  \"best_score\": " << best_score << ",\n"
        << "  \"best_parameters_D_S_p_r_t\": [" << best_D << ", " << best_S << ", "
        << best_p << ", " << best_r << ", " << best_t << "],\n"
        << "  \"found_target_score\": " << (best_score >= target ? "true" : "false") << "\n"
        << "}\n";
    std::cout << "best=" << best_score << " at " << best_D << "," << best_S << ","
              << best_p << "," << best_r << "," << best_t
              << " vectors=" << vector_candidates << "\n";
    return 0;
}
