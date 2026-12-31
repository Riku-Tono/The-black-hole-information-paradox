// Exact maximisation over all listed maximal commuting Pauli subgroups.
#include <algorithm>
#include <cmath>
#include <cstdint>

#if defined(_WIN32)
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

template<int M>
static double optimise(const double* x, int groups, const std::int16_t* code) {
    double best = 0;
    // The caller sets x[0] to zero. code stores +/- (Pauli index + 1).
    for (int k = 0; k < groups; ++k, code += M) {
        double y[M];
        double norm2 = 0;
        for (int t = 0; t < M; ++t) {
            int c = code[t];
            double v = x[std::abs(c)-1];
            y[t] = c > 0 ? v : -v;
            norm2 += v*v;
        }
        // Every signed observable has unit Euclidean norm in Pauli coordinates.
        if (norm2 * (M*M) < best*best * (1-1e-12)) continue;
        for (int bit = 1; bit < M; bit *= 2) {
            for (int base = 0; base < M; base += 2*bit) {
                for (int t = base; t < base+bit; ++t) {
                    double a = y[t], b = y[t+bit];
                    y[t] = a+b;
                    y[t+bit] = a-b;
                }
            }
        }
        double bound = 0;
        for (double z : y) bound += std::abs(z);
        if (bound < best * (1-1e-12)) continue;
        // Count each pair once, choosing the endpoint with leading delta-bit zero.
        for (int bit = 1; bit < M; bit *= 2) {
            for (int delta = bit; delta < 2*bit; ++delta) {
                double total = 0;
                for (int base = 0; base < M; base += 2*bit)
                    for (int t = base; t < base+bit; ++t)
                        total += std::abs(y[t]-y[t^delta]);
                best = std::max(best, total);
            }
        }
    }
    return best / M;
}

EXPORT void score(int m, int groups, const std::int16_t* code,
                  int rows, const double* x, double* out) {
    for (int r = 0; r < rows; ++r, x += m*m) {
        switch (m) {
            case 4: out[r] = optimise<4>(x,groups,code); break;
            case 8: out[r] = optimise<8>(x,groups,code); break;
            case 16: out[r] = optimise<16>(x,groups,code); break;
            case 32: out[r] = optimise<32>(x,groups,code); break;
        }
    }
}
