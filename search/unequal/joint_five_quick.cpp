// Proposal search only. The integer checker never calls this code.
#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <vector>

// Each row changes a single multiplier. At x = clip(ref + scale * r),
// the directional derivative of the smoothed box bound is the row dot x.
// Follow the descent sign and use safeguarded Newton steps on this monotone
// piecewise-linear derivative. Step limits and relaxation are heuristic.
extern "C" void cycles(int n, int m, int eq, const double* val, const int* ptr,
                       const int* idx, double* y, const double* floor, double* r,
                       const double* lo, const double* hi, const double* ref,
                       const double* scale, int iter, int seed) {
    std::vector<double> x(n);
    auto point = [&](int j) {
        return std::clamp(ref[j] + scale[j] * r[j], lo[j], hi[j]);
    };
    for (int j = 0; j < n; ++j) x[j] = point(j);
    std::vector<int> order(m);
    std::iota(order.begin(), order.end(), 0);
    std::mt19937 rng(seed);
    for (int it = 0; it < iter; ++it) {
        std::shuffle(order.begin(), order.end(), rng);
        for (int p : order) {
            const int a = ptr[p], b = ptr[p + 1];
            double g = 0, cap = 1e-6;
            for (int k = a; k < b; ++k) {
                g += val[k] * x[idx[k]];
                cap = std::min(cap, 1e-5 / std::abs(val[k]));
            }
            if (g == 0) continue;
            const double sign = g > 0 ? -1 : 1;
            if (p >= eq && sign < 0) cap = std::min(cap, y[p] - floor[p]);
            if (cap <= 0) continue;
            double t = 0, left = 0, right = cap;
            for (int sub = 0; sub < 10; ++sub) {
                g = 0;
                double h = 0, next = 1e100;
                for (int k = a; k < b; ++k) {
                    const int j = idx[k];
                    const double v = val[k] * sign;
                    const double z = ref[j] + scale[j] * (r[j] + t * v);
                    const double w = std::clamp(z, lo[j], hi[j]);
                    g += v * w;
                    if (w == z) {
                        h += v * v * scale[j];
                    } else if (scale[j] > 0 && ((v < 0 && z > hi[j]) || (v > 0 && z < lo[j]))) {
                        next = std::min(next, (w - z) / (scale[j] * v));
                    }
                }
                if (g == 0 || (t >= cap && g < 0)) break;
                if (g < 0) left = t;
                else right = t;
                double proposal = (h > 0) ? t - g / h
                    : ((g < 0) ? t + next * 1.001 : (left + right) * 0.5);
                if (proposal >= 1e90) {
                    t = 0;
                    break;
                }
                if (std::abs(proposal - t) < 1e-14 * std::max(std::abs(t), 1e-25)) break;
                if (proposal <= left || proposal > right) proposal = (left + right) * 0.5;
                t = std::min(cap, proposal);
            }
            if (t <= 0) continue;
            const double u = std::min(cap, t * 1.5) * sign;
            y[p] += u;
            for (int k = a; k < b; ++k) {
                const int j = idx[k];
                r[j] += val[k] * u;
                x[j] = point(j);
            }
        }
    }
}
