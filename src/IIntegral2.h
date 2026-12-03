#pragma once

#include "Common.h"
#include "Integral.h"

#include <boost/math/special_functions/ellint_rf.hpp>
#include <boost/math/special_functions/ellint_rj.hpp>

// radial anti-derivatives for case (2)
template<typename Real, typename Complex>
class IIntegral2 : public Integral<Real, Complex> {
private:
    Real ellint_sin_phi_rs2, ellint_sin_phi_ro2, ellint_k;
    Real E2_coeff, F2_coeff, Pi_12_ellint_n;

    Real E2, Pi_12, I1, I2;

    std::array<Real, 3> integral_rs;
    std::array<Real, 3> integral_ro;
public:
    explicit IIntegral2(ForwardRayTracing<Real, Complex> &data_) : Integral<Real, Complex>(data_,
                                                                                           TypeName<IIntegral2<Real, Complex>>::Get()) {
    }

    void pre_calc() {
        const Real &r1 = this->data.r1;
        const Real &r2 = this->data.r2;
        const Real &r3 = this->data.r3;
        const Real &r4 = this->data.r4;
        const Real &r_s = this->data.r_s;
        const Real &r_o = this->data.r_o;

        ellint_sin_phi_rs2 = ((r1 - r3) * (r_s - r4)) / ((r_s - r3) * (r1 - r4));
        if (isinf(r_o)) {
            ellint_sin_phi_ro2 = (r1 - r3) / (r1 - r4);
        } else {
            ellint_sin_phi_ro2 = ((r1 - r3) * (r_o - r4)) / ((r_o - r3) * (r1 - r4));
        }
        CHECK_VAR(ellint_sin_phi_rs2, ellint_sin_phi_rs2 >= 0 && ellint_sin_phi_rs2 <= 1);
        CHECK_VAR(ellint_sin_phi_ro2, ellint_sin_phi_ro2 >= 0 && ellint_sin_phi_ro2 <= 1);

        ellint_k = sqrt(((-r2 + r3) * (-r1 + r4)) / ((r1 - r3) * (r2 - r4)));
        CHECK_VAR(ellint_k, ellint_k > 0 && ellint_k < 1);

        E2_coeff = sqrt((r1 - r3) * (r2 - r4));
        F2_coeff = 2 / E2_coeff;
        Pi_12_ellint_n = (r1 - r4) / (r1 - r3);
    }

    void calc_x(std::array<Real, 3> &integral, const Real &ellint_sin_phi2, const Real &r) {
        const Real &a = this->data.a;
        const Real &lambda = this->data.lambda;
        const Real &rp = this->data.rp;
        const Real &rm = this->data.rm;
        const Real &r1 = this->data.r1;
        const Real &r2 = this->data.r2;
        const Real &r3 = this->data.r3;
        const Real &r4 = this->data.r4;

        const Real sin_phi = sqrt(ellint_sin_phi2);
        const Real d43 = r4 - r3;
        auto endpoint_ratio = [&](const Real &p) -> Real {
            return isinf(r) ? Real(1) : Real((r - p) / (r - r3));
        };
        // Form 1 - sin²(phi), 1 - k² sin²(phi) and 1 - n sin²(phi) from positive gaps.
        const Real x = d43 / (r4 - r1) * endpoint_ratio(r1);
        const Real y = d43 / (r4 - r2) * endpoint_ratio(r2);
        const Real scale = F2_coeff * sin_phi;
        const Real u = endpoint_ratio(r4);
        const Real rf = boost::math::ellint_rf(x, y, Real(1));
        const Real F2 = scale * rf;
        auto pole = [&](const Real &h) -> Real {
            const Real d = r4 - h, w = d43 / d, p = w * endpoint_ratio(h);
            // Combining the R_F terms of F and Pi removes both divisions by r3 - h.
            const Real rj = boost::math::ellint_rj(x, y, Real(1), p);
            return (scale / d) * (rf - (w * u / 3) * rj);
        };
        const Real Ip = pole(rp), Im = pole(rm);

#ifdef PRINT_DEBUG
        fmt::println("I2 - ellint_sin_phi2: {}, ellint_k: {}", ellint_sin_phi2, ellint_k);
        fmt::println("I2 - F2: {}, Ip: {}, Im: {}", F2, Ip, Im);
#endif

        // I_r
        integral[0] = F2;
        // I_phi
        integral[1] = a * ((2 * rp - a * lambda) * Ip - (2 * rm - a * lambda) * Im) / (rp - rm);
        if (this->data.calc_t_f && !isinf(this->data.r_o)) {
            // I_t
            const Real &eta = this->data.eta;

            const Real ellint_phi = asin(sin_phi);
            E2 = E2_coeff * boost::math::ellint_2(ellint_k, ellint_phi);
            Pi_12 = F2_coeff * boost::math::ellint_3(ellint_k, Pi_12_ellint_n, ellint_phi);
            I1 = r3 * F2 + (r4 - r3) * Pi_12;
            I2 = -E2 + sqrt(-((eta + MY_SQUARE(a - lambda)) * (MY_SQUARE(a) + (-2 + r) * r)) +
                            MY_SQUARE(MY_SQUARE(a) - a * lambda + MY_SQUARE(r))) / (r - r3) -
                 (F2 * (r2 * r3 + r1 * r4)) * half<Real>();
            integral[2] = 4 * F2 + 2 * I1 + I2 +
                          (-2 * a * Im * lambda * rm + 4 * Im * MY_SQUARE(rm) +
                           2 * Ip * (a * lambda - 2 * rp) * rp) /
                          (rm - rp);
#ifdef PRINT_DEBUG
            fmt::println("I2 - E2: {}, Pi_12: {}, I1: {}, I2: {}", E2, Pi_12, I1, I2);
#endif
        } else {
            integral[2] = std::numeric_limits<Real>::quiet_NaN();
        }
    }

    void calc(bool is_plus) {
        pre_calc();

        CHECK_DATA_STATUS

        const Real &r_s = this->data.r_s;
        calc_x(integral_rs, ellint_sin_phi_rs2, r_s);

        CHECK_DATA_STATUS

        const Real &r_o = this->data.r_o;
        calc_x(integral_ro, ellint_sin_phi_ro2, r_o);

        CHECK_DATA_STATUS

        auto &radial_integrals = this->data.radial_integrals;
        for (int i = 0; i < 3; ++i) {
            radial_integrals[i] = is_plus ? Real(integral_ro[i] + integral_rs[i]) : Real(integral_ro[i] - integral_rs[i]);
        }
#ifdef PRINT_DEBUG
        fmt::println("I2: {}, {}, {}", radial_integrals[0], radial_integrals[1], radial_integrals[2]);
#endif
    }
};

template<typename Real, typename Complex>
struct TypeName<IIntegral2<Real, Complex>> {
    static std::string Get() {
        return fmt::format("IIntegral2<{}, {}>", TypeName<Real>::Get(), TypeName<Complex>::Get());
    }
};
