#include "TestData.h"
#include "RadialReference.h"

#include <boost/multiprecision/cpp_int.hpp>

#include <algorithm>
#include <iostream>
#include <string>
#include <tuple>

using boost::multiprecision::cpp_int;
using boost::multiprecision::cpp_rational;

// the exact value of an input string: "p/q" of integers, or an integer or decimal with an optional exponent
inline cpp_rational exact_value(std::string s) {
    if (const auto slash = s.find('/'); slash != std::string::npos)
        return exact_value(s.substr(0, slash)) / exact_value(s.substr(slash + 1));
    int e10 = 0;
    if (const auto e = s.find_first_of("eE"); e != std::string::npos) {
        e10 = std::stoi(s.substr(e + 1));
        s.erase(e);
    }
    if (const auto dot = s.find('.'); dot != std::string::npos) {
        e10 -= int(s.size() - dot - 1);
        s.erase(dot, 1);
    }
    const bool negative = s[0] == '-';
    if (s[0] == '-' || s[0] == '+')
        s.erase(0, 1);
    s.erase(0, std::min(s.find_first_not_of('0'), s.size() - 1));  // cpp_int reads a leading 0 as octal
    const cpp_int scale = boost::multiprecision::pow(cpp_int(10), unsigned(std::abs(e10)));
    const cpp_rational v = e10 >= 0 ? cpp_rational(cpp_int(s) * scale) : cpp_rational(cpp_int(s), scale);
    return negative ? cpp_rational(-v) : v;
}

// "p/q" as one division at the working precision, an integer or decimal as one rounding
template<typename Real>
Real parse_input(const std::string &s) {
    if (s == "inf")
        return std::numeric_limits<Real>::infinity();
    const auto slash = s.find('/');
    if (slash == std::string::npos)
        return boost::lexical_cast<Real>(s);
    return boost::lexical_cast<Real>(s.substr(0, slash)) / boost::lexical_cast<Real>(s.substr(slash + 1));
}

// whether r lies strictly outside the outer horizon of spin a, both as represented in Real, in exact arithmetic
template<typename Real>
bool exterior(const Real &a, const Real &r) {
    if (boost::math::isinf(r))
        return true;
    const cpp_rational A(a), d = cpp_rational(r) - 1;
    return d > 0 && d * d > (1 - A) * (1 + A);
}

// Radial integrals (I_r, I_phi, I_t) of Kerr null rays against Gauss-Legendre references written by
// scripts/radial_reference.py: the original qualification of the retained-quadratic route
// (src/IIntegralQ.h: regions II and III and their boundary r3 = r4, the witnesses of both reviews of the earlier
// region-II fixes, region I and III controls), two rows of the earlier fixture, and the two witnesses of the review
// of the port (a near-extremal resolvent; a source outside r_+ by less than the rounding of r_s - r_+), plus the
// region-I regressions for a reflected horizon pole, the lower exterior component, and short and far intervals.
// The 26 near-horizon and near-critical rows cover the small pole residue and near-double-root conditioning.
// Six more near-extremal rows exercise the clustered turning roots and cancellation in the pole numerator.
// The certified-path regressions include an outward Ia leg, the lambda=2 family, and a rounded-root ambiguity.
// Two further pole rows make the small numerator test strict at binary64 and 113 bits.
// The two extremal-horizon rows check paths outside a shared horizon and potential root.
// The X1182 and S356 rows exercise the lower-turn product and the exact endpoint sign.
// The two II/III triple-root rows exercise shifted factors and the divided horizon poles.
// The S301, F0, F176, F275 and Y886 rows exercise the shifted polish and the certified radial decisions.
// The B409, B559 and F321 rows cover the split horizon-pole evaluation, and Z4110 covers the region-II turn product.
// Photon-ring crossings cover the small conjugate separation, Carlson mean, and a valid near-critical path.
// GE114 needs the corrected separation on a short leg wholly beyond the pair centre.

//
// Tolerance |I_i - I_ref| <= C max(1, kappa_i) eps(Real) |I_ref|. kappa_i sums |x dI_i/dx| / |I_i| (the script) over the
// inputs x of (a, lambda, eta, r_s, r_o) that reach the code rounded, so kappa_i eps bounds the effect of that rounding:
// an input exactly representable in Real is not rounded, and eta counts unless the code's eta = q * q is exact. C bounds
// the evaluation's own rounding, its rounding of sqrt((1 - a)(1 + a)) included (the horizon distance is formed to
// relative accuracy): 64 for the retained route, which targets eps / 64 in each Carlson series and makes a few dozen
// roundings in its arguments and assembly. Counting every input instead (the qualification's 64 max(1, kappa) eps)
// hides the loss of a stabiliser on the rows that need one, whose exact inputs make kappa eps large: dropping the W
// subdivision multiplies the error of the binary64 snap witness by 10^6, and forming 1/r_s - 1/r_o by subtraction
// loses every digit of the 2 -> 2 + 2^-51 row. The region-I direct route likewise measures a local interval
// at the precision of its represented endpoints, including where both endpoints are exactly representable.
//
// Refusals: a row with an endpoint at the computed r_+ ("rp") may be refused (R_OUT_OF_RANGE) or give finite values,
// as the rounding of 1 + sqrt(1 - a^2) falls against r_+ of the represented spin, whose side the route decides
// exactly. A row with a reference may be refused only where rounding the inputs to Real puts an endpoint at or inside
// r_+ (the same exact test on the represented values). The angular stage (GIntegral) can refuse a
// tiny-eta ray on its own; the radial stage succeeded iff tau_o was set.
TEMPLATE_TEST_CASE("Radial integrals against quadrature", "[radial]", TEST_TYPES) {
    using Real = std::tuple_element_t<0u, TestType>;
    using Complex = std::tuple_element_t<1u, TestType>;
    using std::abs;
    using std::sqrt;
    const Real eps = std::numeric_limits<Real>::epsilon();
    double worst = 0;
    std::string worst_row;

    for (const auto &ray : RADIAL_REFERENCE) {
        ForwardRayTracingParams<Real> params;
        params.a = parse_input<Real>(ray.a);
        params.lambda = parse_input<Real>(ray.lambda);
        params.q = ray.q_given ? parse_input<Real>(ray.x) : sqrt(parse_input<Real>(ray.x));
        const Real rp = 1 + sqrt(1 - params.a * params.a);
        const bool at_rp = std::string(ray.r_s) == "rp" || std::string(ray.r_o) == "rp";
        params.r_s = std::string(ray.r_s) == "rp" ? rp : parse_input<Real>(ray.r_s);
        params.r_o = std::string(ray.r_o) == "rp" ? rp : parse_input<Real>(ray.r_o);
        params.theta_s = boost::math::constants::half_pi<Real>();
        params.nu_r = ray.nu_r;
        params.nu_theta = Sign::POSITIVE;
        params.calc_t_f = true;

        auto forward = ForwardRayTracing<Real, Complex>::get_from_cache();
        std::string exception;
        try {
            forward->calc_ray(params);
        } catch (std::exception &ex) {
            exception = ex.what();
        }
        const RayStatus status = forward->ray_status == RayStatus::NORMAL || !boost::math::isnan(forward->tau_o)
                                         ? RayStatus::NORMAL
                                         : forward->ray_status;
        const auto &I = forward->radial_integrals;
        INFO(TypeName<Real>::Get() << " " << ray.name << ": status " << ray_status_to_str(status) << " (ray "
                                   << ray_status_to_str(forward->ray_status) << "), I = (" << I[0] << ", " << I[1]
                                   << ", " << I[2] << ")" << (exception.empty() ? "" : ", exception: " + exception));
        CHECK(exception.empty());
        if (!exception.empty())
            continue;
        if (at_rp) {
            CHECK((status == RayStatus::R_OUT_OF_RANGE || status == RayStatus::NORMAL));
            if (status == RayStatus::NORMAL)
                for (int i = 0; i < 3; ++i)
                    CHECK((params.r_s == params.r_o ? I[i] == 0 : boost::math::isfinite(I[i])));
            continue;
        }
        if (ray.status != RayStatus::NORMAL) {
            CHECK(std::string(ray_status_to_str(status)) == ray_status_to_str(ray.status));
            continue;
        }
        if (status == RayStatus::R_OUT_OF_RANGE) {
            CHECK(!(exterior(params.a, params.r_s) && exterior(params.a, params.r_o)));
            continue;
        }
        CHECK(std::string(ray_status_to_str(status)) == "NORMAL");
        if (status != RayStatus::NORMAL)
            continue;
        const Real C = 64;
        const auto exact = [](const Real &x, const char *s) {
            return std::string(s) == "inf" || cpp_rational(x) == exact_value(s);
        };
        const cpp_rational x = exact_value(ray.x);
        const bool rounded[5] = {!exact(params.a, ray.a), !exact(params.lambda, ray.lambda),
                                 cpp_rational(params.q * params.q) != (ray.q_given ? cpp_rational(x * x) : x),
                                 !exact(params.r_s, ray.r_s), !exact(params.r_o, ray.r_o)};
        for (int i = 0; i < 3; ++i) {
            // I_t of a ray to r_o = infinity diverges, and the code returns NaN for it
            if (std::string(ray.integrals[i]) == "nan") {
                CHECK(boost::math::isnan(I[i]));
                continue;
            }
            const Real ref = boost::lexical_cast<Real>(ray.integrals[i]);
            double kappa = 0;
            for (int j = 0; j < 5; ++j)
                kappa += rounded[j] ? ray.kappa[i][j] : 0;
            const Real err = abs(I[i] - ref);
            const Real tol = C * std::max(Real(1), Real(kappa)) * eps * abs(ref);
            INFO("integral " << i << ": |error| = " << err << ", tolerance = " << tol << ", kappa = " << kappa);
            CHECK(boost::math::isfinite(I[i]));
            CHECK(err <= tol);
            if (tol > 0 && double(err / tol) > worst) {
                worst = double(err / tol);
                worst_row = std::string(ray.name) + ", integral " + std::to_string(i);
            }
        }
    }
    std::cout << "radial " << TypeName<Real>::Get() << ": worst |error| / tolerance " << worst << " (" << worst_row
              << ")" << std::endl;
}
