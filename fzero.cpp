#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>

namespace boys {

// Evaluates sum_{k=0}^{N-1}' c[k] * T_k(u) via Clenshaw's recurrence (where k=0 term is halved)
template <std::size_t N>
constexpr double clenshaw_eval(const std::array<double, N>& c, double u) noexcept {
    const double two_u = 2.0 * u;
    double b1 = 0.0;
    double b2 = 0.0;

    for (std::size_t k = N - 1; k >= 1; --k) {
        const double b0 = c[k] + two_u * b1 - b2;
        b2 = b1;
        b1 = b0;
    }
    return 0.5 * c[0] + u * b1 - b2;
}

/**
 * Evaluates the zeroth-order Boys function F_0(x) = \int_0^1 exp(-x t^2) dt
 * for any x >= 0 to full double precision (~1e-16) using Chebyshev expansions
 * and Clenshaw's algorithm (no std::erf required).
 */
inline double f0_chebyshev(double x) noexcept {
    // Region 1: x in [0, 8], mapped to u = (x / 4) - 1 in [-1, 1]
    // 22 terms ensure truncation error < 5e-17
    static constexpr std::array<double, 22> C_SMALL = {
         1.0761882250342096e+00, -3.0468270358136552e-01,  1.0709780959789595e-01,
        -3.5597473796921819e-02,  1.0721950237511565e-02, -2.9032072149789661e-03,
         7.0803072978279466e-04, -1.5632208636380706e-04,  3.1434115894087676e-05,
        -5.7918321861315313e-06,  9.8341402094928752e-07, -1.5467987288969180e-07,
         2.2644923302716246e-08, -3.0989305845751622e-09,  3.9796049760896423e-10,
        -4.8125602846779001e-11,  5.4979099381320532e-12, -5.9505121223458978e-13,
         6.1176456744389880e-14, -5.9886171721157051e-15,  5.5941295016773519e-16,
        -4.9966162971322132e-17
    };

    // Region 2: x in (8, 36), mapped to u = (16 / x) - 1 in (-1, 1)
    // Approximates g(x) = 2x * exp(x) * [0.5 * sqrt(pi/x) - F_0(x)]
    // 18 terms ensure truncation error < 2e-17
    static constexpr std::array<double, 18> C_TAIL = {
         1.9445968129323513e+00, -2.6636690605647502e-02,  1.0019076861053916e-03,
        -5.8134513558583452e-05,  4.4082642248468986e-06, -4.0388577175652156e-07,
         4.2734262475630497e-08, -5.0720073045580271e-09,  6.6178741854815775e-10,
        -9.3543792951110642e-11,  1.4165765787703365e-11, -2.2783773903808816e-12,
         3.8650956515489016e-13, -6.8768414318373266e-14,  1.2772553284404932e-14,
        -2.4667032326796209e-15,  4.9368800108563668e-16, -1.0210218802735289e-16
    };

    constexpr double sqrt_pi_over_2 = 0.88622692545275801365; // sqrt(pi) / 2

    if (x <= 8.0) {
        const double u = 0.25 * x - 1.0;
        return clenshaw_eval(C_SMALL, u);
    }

    if (x < 36.0) {
        const double u = 16.0 / x - 1.0;
        const double g = clenshaw_eval(C_TAIL, u);
        return (sqrt_pi_over_2 / std::sqrt(x)) - (std::exp(-x) / (2.0 * x)) * g;
    }

    // Region 3: x >= 36, exp(-x) < 2.3e-16 (below double precision epsilon)
    return sqrt_pi_over_2 / std::sqrt(x);
}

} // namespace boys

int main() {
    std::cout << std::scientific << std::setprecision(15);
    std::cout << "   x           | F0 (Chebyshev)        | F0 (Reference erf)    | Rel Error\n";
    std::cout << "---------------+-----------------------+-----------------------+----------\n";

    for (double x : {0.0, 1e-6, 0.5, 4.0, 8.0, 8.0001, 15.0, 35.9, 50.0}) {
        const double f_cheb = boys::f0_chebyshev(x);
        const double f_ref  = (x == 0.0)
                                  ? 1.0
                                  : (0.88622692545275801365 / std::sqrt(x)) * std::erf(std::sqrt(x));
        const double rel_err = std::abs(f_cheb - f_ref) / f_ref;

        std::cout << std::setw(14) << x << " | "
                  << std::setw(21) << f_cheb << " | "
                  << std::setw(21) << f_ref << " | "
                  << std::setprecision(2) << rel_err << std::setprecision(15) << "\n";
    }

    return 0;
}

