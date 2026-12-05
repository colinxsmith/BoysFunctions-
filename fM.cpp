#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>

class BoysChebyshev {
public:
    static constexpr int NUM_INTERVALS = 10;     //, [8,16], [16,24], [24,32]
    static constexpr double INTERVAL_WIDTH = 8.0;
    static constexpr double X_CRIT = 32.0;
    static constexpr int CHEB_DEGREE = 22;      // Achieves ~1e-16 accuracy

    explicit BoysChebyshev(int max_order)
        : n_max_(max_order),
          tables_(max_order + 1, std::vector<std::array<double, CHEB_DEGREE>>(NUM_INTERVALS)) {
        build_tables();
    }

    // Evaluates F_0(x), F_1(x), ..., F_{n_max}(x) simultaneously
    void evaluate(double x, std::vector<double>& F) const {
        if (F.size() < static_cast<std::size_t>(n_max_ + 1)) {
            F.resize(n_max_ + 1);
        }

        // Regime 1: Small to intermediate x -> Chebyshev for F_{n_max}(x) + Downward Recurrence
        if (x < X_CRIT) {
            const int idx = std::min(static_cast<int>(x / INTERVAL_WIDTH), NUM_INTERVALS - 1);
            const double x_a = idx * INTERVAL_WIDTH;
            const double u = (2.0 * (x - x_a) / INTERVAL_WIDTH) - 1.0;

            // Evaluate ONLY the highest required order via Clenshaw's algorithm
            F[n_max_] = clenshaw(tables_[n_max_][idx], u);

            // Step down cleanly to F_0(x)
            const double exp_minus_x = std::exp(-x);
            const double two_x = 2.0 * x;
            for (int n = n_max_ - 1; n >= 0; --n) {
                F[n] = (two_x * F[n + 1] + exp_minus_x) / (2.0 * n + 1.0);
            }
            return;
        }

        // Regime 2: Large x -> Asymptotic F_0(x) + Upward Recurrence
        constexpr double sqrt_pi_over_2 = 0.88622692545275801365;
        F[0] = sqrt_pi_over_2 / std::sqrt(x);

        const double exp_minus_x = (x < 36.0) ? std::exp(-x) : 0.0;
        const double inv_two_x = 0.5 / x;
        for (int n = 0; n < n_max_; ++n) {
            F[n + 1] = ((2.0 * n + 1.0) * F[n] - exp_minus_x) * inv_two_x;
        }
    }
// Evaluates F[0] .. F[n_max] directly into a stack-allocated array or buffer
void evaluate(double x, double* F) const noexcept {
    if (x < X_CRIT) {
        const int idx = std::min(static_cast<int>(x / INTERVAL_WIDTH), NUM_INTERVALS - 1);
        const double x_a = idx * INTERVAL_WIDTH;
        const double u = (2.0 * (x - x_a) / INTERVAL_WIDTH) - 1.0;

        F[n_max_] = clenshaw(tables_[n_max_][idx], u);

        const double exp_minus_x = std::exp(-x);
        const double two_x = 2.0 * x;
        for (int n = n_max_ - 1; n >= 0; --n) {
            F[n] = (two_x * F[n + 1] + exp_minus_x) / (2.0 * n + 1.0);
        }
        return;
    }

    constexpr double sqrt_pi_over_2 = 0.88622692545275801365;
    F[0] = sqrt_pi_over_2 / std::sqrt(x);

    const double exp_minus_x = (x < 36.0) ? std::exp(-x) : 0.0;
    const double inv_two_x = 0.5 / x;
    for (int n = 0; n < n_max_; ++n) {
        F[n + 1] = ((2.0 * n + 1.0) * F[n] - exp_minus_x) * inv_two_x;
    }
}

private:
    int n_max_;
    std::vector<std::vector<std::array<double, CHEB_DEGREE>>> tables_;

    static double clenshaw(const std::array<double, CHEB_DEGREE>& c, double u) noexcept {
        const double two_u = 2.0 * u;
        double b1 = 0.0, b2 = 0.0;
        for (int k = CHEB_DEGREE - 1; k >= 1; --k) {
            const double b0 = c[k] + two_u * b1 - b2;
            b2 = b1;
            b1 = b0;
        }
        return 0.5 * c[0] + u * b1 - b2;
    }

    // Reference F_n(x) used only once during table initialization
    static double boys_exact(int n, double x) {
        if (x < 1e-12) {
            return 1.0 / (2.0 * n + 1.0) - x / (2.0 * n + 3.0);
        }
        double term = 1.0 / (2.0 * n + 1.0);
        double sum = term;
        double denom = 2.0 * n + 1.0;
        for (int k = 1; k < 300; ++k) {
            denom += 2.0;
            term *= (2.0 * x) / denom;
            sum += term;
            if (term < 1e-17 * sum) break;
        }
        return std::exp(-x) * sum;
    }

    // Precomputes Chebyshev coefficients via Gauss-Chebyshev quadrature
    void build_tables() {
        constexpr int QUAD_PTS = 64;
        constexpr double PI = 3.14159265358979323846;

        for (int n = 0; n <= n_max_; ++n) {
            for (int idx = 0; idx < NUM_INTERVALS; ++idx) {
                const double x_a = idx * INTERVAL_WIDTH;
                const double x_b = x_a + INTERVAL_WIDTH;

                std::array<double, QUAD_PTS> f_vals{};
                for (int j = 0; j < QUAD_PTS; ++j) {
                    const double theta = PI * (j + 0.5) / QUAD_PTS;
                    const double u = std::cos(theta);
                    const double x = 0.5 * ((x_b - x_a) * u + (x_a + x_b));
                    f_vals[j] = boys_exact(n, x);
                }

                for (int k = 0; k < CHEB_DEGREE; ++k) {
                    double sum = 0.0;
                    for (int j = 0; j < QUAD_PTS; ++j) {
                        const double theta = PI * (j + 0.5) / QUAD_PTS;
                        sum += f_vals[j] * std::cos(k * theta);
                    }
                    tables_[n][idx][k] = (2.0 / QUAD_PTS) * sum;
                }
            }
        }
    }
};

int main() {
    BoysChebyshev boys(10); // Support up to F_10(x)
    std::vector<double> F(7);

    std::cout << std::scientific << std::setprecision(14);
    for (double x : {0.0, 1.25, 12.5, 28.0, 40.0}) {
        boys.evaluate(x, F);
        std::cout << "x = " << x << ":\n";
        for (int n = 0; n <= 10; ++n) {
            std::cout << "  F_" << n << " = " << F[n] << "\n";
        }
    }
    return 0;
}

