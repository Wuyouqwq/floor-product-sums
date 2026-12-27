#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>

using i128 = __int128_t;

struct Best {
    std::int64_t numerator;
    std::int64_t denominator;
    int score = -1;
    int D = 1;
    std::array<int, 6> q{};
};

static bool less_fraction(std::int64_t a, std::int64_t b,
                          std::int64_t c, std::int64_t d) {
    return (i128)a * d < (i128)c * b;
}

static int score(const std::array<int, 6>& q, int D) {
    int total = 0;
    for (int i = 0; i < 6; ++i)
        for (int j = i + 1; j < 6; ++j)
            total += q[i] * q[j] / D;
    return total;
}

int main(int argc, char** argv) {
    if (argc != 4) return 2;
    int minimum = std::stoi(argv[1]);
    int maximum = std::stoi(argv[2]);
    int Dmax = std::stoi(argv[3]);
    std::array<Best, 128> best{};
    for (int m = minimum; m <= maximum; ++m) {
        best[m].numerator = (m == 31 ? 80 : 81);
        best[m].denominator = 1;
    }
    std::uint64_t partitions = 0;
    for (int D = 1; D <= Dmax; ++D) {
        int lower_sum = static_cast<int>(std::sqrt(2.4L * minimum * D));
        while ((std::int64_t)lower_sum * lower_sum <
               (std::int64_t)std::ceil(2.4L * minimum * D)) ++lower_sum;
        int upper_sum = static_cast<int>(std::sqrt(81.0L * D));
        while ((std::int64_t)(upper_sum + 1) * (upper_sum + 1) <= 81LL * D)
            ++upper_sum;
        while ((std::int64_t)upper_sum * upper_sum > 81LL * D) --upper_sum;
        for (int sum = lower_sum; sum <= upper_sum; ++sum) {
            for (int a = 0; a <= sum / 6; ++a)
            for (int b = a; b <= (sum - a) / 5; ++b)
            for (int c = b; c <= (sum - a - b) / 4; ++c)
            for (int d = c; d <= (sum - a - b - c) / 3; ++d)
            for (int e = d; e <= (sum - a - b - c - d) / 2; ++e) {
                int f = sum - a - b - c - d - e;
                if (f < e) continue;
                ++partitions;
                std::array<int, 6> q = {a,b,c,d,e,f};
                int achieved = score(q, D);
                for (int m = minimum; m <= maximum && m <= achieved; ++m) {
                    std::int64_t square = (std::int64_t)sum * sum;
                    if (less_fraction(square, D,
                                      best[m].numerator, best[m].denominator)) {
                        best[m] = {square, D, achieved, D, q};
                    }
                }
            }
        }
    }
    std::cout << "{\n  \"Dmax\": " << Dmax
              << ",\n  \"sorted_partitions_tested\": " << partitions
              << ",\n  \"rows\": [\n";
    for (int m = minimum; m <= maximum; ++m) {
        const auto& z = best[m];
        std::cout << "    {\"M\":" << m << ",\"cost_square\":\""
                  << z.numerator << "/" << z.denominator
                  << "\",\"score\":" << z.score << ",\"D\":" << z.D
                  << ",\"q\":[";
        for (int i = 0; i < 6; ++i)
            std::cout << (i ? "," : "") << z.q[i];
        std::cout << "]}" << (m == maximum ? "\n" : ",\n");
    }
    std::cout << "  ]\n}\n";
}
