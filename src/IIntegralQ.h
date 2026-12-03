#pragma once

#include "Common.h"
#include "Integral.h"
#include "RadialPath.h"
#include "Twofold.h"

#include <boost/math/special_functions/cbrt.hpp>
#include <boost/math/special_functions/ellint_rc.hpp>
#include <boost/math/special_functions/log1p.hpp>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>

#include <limits>
#include <stdexcept>
#include <type_traits>
#include <vector>

// Direct radial intervals in regions I, II and III of Gralla & Lupsasca 2020 (arXiv:1910.12881).
//
// R = r^4 + A r^2 + B r + C = (r^2 + 2 c r + b) ((r - c)^2 + sigma), A = a^2 - lambda^2 - eta,
// B = 2 (eta + (lambda - a)^2), C = -a^2 eta, from the largest zero z = 4 c^2 of the resolvent
// f(z) = z ((A + z)^2 - 4 C) - B^2 (read as a cubic in z - 4 near the extremal family z = 4, where the uncentred
// form cancels); b1 < 0 < b2 are the roots of the first factor. The pair r3, r4 = c +- sqrt(-sigma)
// is formed only to locate a turning endpoint: sigma < 0 (regions I and II), = 0 (a double root) and > 0
// (region III) use the same Carlson reduction. In u = 1/r, P(u) = u^4 R(1/u) = L1 L2 Q with
// L_i = 1 - b_i u and Q = (1 - c u)^2 + sigma u^2. The five moments with measure |du| / sqrt(P)
// have weights 1, u^-1, u^-2, u / (1 - h_+ u),
// u / (1 - h_- u). Carlson's two-point theorem (DLMF 19.29.4-9) for the four linear factors 1 - b_i u, with the pair
// written as c +- t, t^2 = -sigma, gives R_F and R_J arguments Z, m +- sqrt(v) with v polynomial in t^2. In Ia
// both pair factors have their sign flipped to make them positive, leaving their product and paired determinants
// unchanged. A small real-pair m uses positive linear factors with (2 t, 0) at a tagged turn. For a conjugate
// pair the small mean uses the conjugate products, rationalizing their sum for S < 0. Near a double root, the resolvent
// route uses exact residuals for both the centre and the signed separation. The shifted route instead deflates
// R(1+x) by the first real pair and evaluates the potential at the resulting centre, also for regions II and III.
// One real duplication on (m, v, Z) covers a real, a double and a complex-conjugate pair. A panel is
// admitted only with Z, m > 0, |v| < m^2 / 2 and each auxiliary R_J argument W > Z / 8, so every R_J and R_C below
// has a positive last argument (Boost's ellint_rc and ellint_rj return a Cauchy principal value for a negative one;
// none is passed); otherwise the panel is split at its midpoint in u. Short intervals enter as
// du = ((r_o - r_s) / r_o) / r_s, pole factors as the horizon distance over r (whose sign, and value where r - 1 and
// sqrt((1 - a)(1 + a)) cancel, come from an exactly formed numerator), and the edge of I_2 as a quotient.
// At a close inner turn, R(r_+) resolves the outer pole distance when the gap to b2 is well resolved. A small outer pole residue
// uses the difference of squares of 2 - a lambda and 2g in the azimuth and time assembly.
// The shifted factorisation retains the offset of the positive lower root and, for a real pair, both turns from r=1.
// Where (I_+ - I_-) / (r_+ - r_-) cancels it is carried as a divided difference (Secant below); where
// K_15 - I_0 cancels, the pole moment is a local series; a distant source uses the convergent expansion about
// u = 0. Derivation and qualification: the astra research run of 2026-12-02 (DaidalosWiki records,
// .scratch/2026-12-02-kerr-p2p/astra-ii-iii: derivation.md, radial.jl, stabilize.jl), ported here.
namespace retained {

using std::abs;
using std::max;
using std::min;
using std::sqrt;

inline Rational potential(const Rational &r, const Rational &a, const Rational &l, const Rational &e) {
    const Rational d = r - 1, p = r * r + a * a - a * l, al = l - a;
    return p * p - (d * d - (1 - a) * (1 + a)) * (e + al * al);
}

// a path the integrals are not defined on: an endpoint at or inside r_+, or a zero of R on it
struct Refusal : std::runtime_error {
    const RayStatus status;

    explicit Refusal(const char *reason, RayStatus status_ = RayStatus::R_OUT_OF_RANGE)
        : std::runtime_error(reason), status(status_) {}
};

// m + g d in the algebra g^2 = w: a function f evaluated on h = 1 + g gives f(1 + g) = M + g D and f(1 - g) = M - g D,
// so D = (f(r_+) - f(r_-)) / (r_+ - r_-) comes without subtracting the two; at w = 0 it is f'(1)
template<typename Real>
struct Secant {
    Real m, d, w;
};

template<typename Real>
Secant<Real> operator+(const Secant<Real> &x, const Secant<Real> &y) { return {x.m + y.m, x.d + y.d, x.w}; }

template<typename Real>
Secant<Real> operator-(const Secant<Real> &x) { return {-x.m, -x.d, x.w}; }

template<typename Real>
Secant<Real> operator-(const Secant<Real> &x, const Secant<Real> &y) { return {x.m - y.m, x.d - y.d, x.w}; }

template<typename Real>
Secant<Real> operator*(const Secant<Real> &x, const Secant<Real> &y) {
    return {x.m * y.m + x.w * x.d * y.d, x.m * y.d + x.d * y.m, x.w};
}

template<typename Real>
Secant<Real> inv(const Secant<Real> &x) {
    const Real det = x.m * x.m - x.w * x.d * x.d;
    return {x.m / det, -x.d / det, x.w};
}

template<typename Real>
Secant<Real> operator/(const Secant<Real> &x, const Secant<Real> &y) { return x * inv(y); }

template<typename Real, typename T>
using if_scalar = std::enable_if_t<std::is_arithmetic_v<T> || std::is_same_v<T, Real>, int>;

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator+(const Secant<Real> &x, const T &y) { return {x.m + Real(y), x.d, x.w}; }

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator+(const T &y, const Secant<Real> &x) { return x + y; }

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator-(const Secant<Real> &x, const T &y) { return {x.m - Real(y), x.d, x.w}; }

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator-(const T &y, const Secant<Real> &x) { return {Real(y) - x.m, -x.d, x.w}; }

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator*(const Secant<Real> &x, const T &y) { return {x.m * Real(y), x.d * Real(y), x.w}; }

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator*(const T &y, const Secant<Real> &x) { return x * y; }

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator/(const Secant<Real> &x, const T &y) { return {x.m / Real(y), x.d / Real(y), x.w}; }

template<typename Real, typename T, if_scalar<Real, T> = 0>
Secant<Real> operator/(const T &y, const Secant<Real> &x) { return Real(y) * inv(x); }

template<typename Real>
Secant<Real> sqrt(const Secant<Real> &x) {
    using std::sqrt;
    const Real m = sqrt((x.m + sqrt(x.m * x.m - x.w * x.d * x.d)) / 2);
    return {m, x.d / (2 * m), x.w};
}

// |f(1 + g)| and |f(1 - g)| are at most mag, at least lower
template<typename Real>
Real mag(const Real &x) {
    using std::abs;
    return abs(x);
}

template<typename Real>
Real mag(const Secant<Real> &x) {
    using std::abs;
    using std::sqrt;
    return abs(x.m) + sqrt(x.w) * abs(x.d);
}

template<typename Real>
Real lower(const Real &x) { return x; }

template<typename Real>
Real lower(const Secant<Real> &x) {
    using std::abs;
    using std::sqrt;
    return x.m - sqrt(x.w) * abs(x.d);
}

// the constant c in the algebra of like
template<typename Real>
Real lift(const Real &, const Real &c) { return c; }

template<typename Real>
Secant<Real> lift(const Secant<Real> &like, const Real &c) { return {c, Real(0), like.w}; }

template<typename T>
T sq(const T &x) { return x * x; }

// R_C(x, y), y > 0: Boost's closed form
template<typename Real>
Real rc(const Real &x, const Real &y, const Real &) { return boost::math::ellint_rc(x, y); }

// R_C on secant arguments: Carlson's duplication with its degree-5 series (Carlson 1979), truncation ~ tol^6
template<typename Real>
Secant<Real> rc(Secant<Real> x, Secant<Real> y, const Real &tol) {
    using std::sqrt;
    if (!(lower(x) >= 0 && lower(y) > 0))
        throw std::domain_error("retained: R_C argument");
    for (int it = 0; it < 1024; ++it) {
        const Secant<Real> mu = (x + 2 * y) / 3;
        const Secant<Real> s = (y - mu) / mu;
        if (mag(s) < tol)
            return (1 + s * s * (Real(3) / 10 + s * (Real(1) / 7 + s * (Real(3) / 8 + s * (Real(9) / 22))))) / sqrt(mu);
        const Secant<Real> lambda = 2 * sqrt(x) * sqrt(y) + y;
        x = (x + lambda) / 4;
        y = (y + lambda) / 4;
    }
    throw std::runtime_error("retained: R_C iterations");
}

// R_F(m + sqrt(v), m - sqrt(v), z) (rj false) or R_J(m + sqrt(v), m - sqrt(v), z, p) by Carlson's duplication on the
// symmetric data: the pair enters through m, v alone (real, double or complex conjugate), never through its members.
// Terminal series of degree 5 (DLMF 19.36.1-2), truncation ~ tol^6 = eps / 64.
template<typename Real, typename S>
S symmetric(Real m, Real v, Real z, S p, const Real &tol, bool rj) {
    using std::max;
    using std::sqrt;
    Real fac = 1;
    S acc = lift(p, Real(0));
    for (int it = 0; it < 512; ++it) {
        const Real sum = 2 * m + z;
        const S mu = rj ? S((sum + 2 * p) / 5) : lift(p, Real(sum / 3));
        const S X = (mu - m) / mu, Zd = (mu - z) / mu, P = rj ? S((mu - p) / mu) : lift(p, Real(0));
        const S V = v / (mu * mu);
        if (max(max(mag(X) + sqrt(mag(V)), mag(Zd)), mag(P)) < tol) {
            const S xy = X * X - V, eb = xy * Zd;
            if (!rj) {
                const S e2 = xy - Zd * Zd;
                return (1 - e2 / 10 + eb / 14 + e2 * e2 / 24 - 3 * e2 * eb / 44) / sqrt(mu);
            }
            const S ea = xy + 2 * X * Zd, ec = P * P, e2 = ea - 3 * ec, e3 = eb + 2 * P * (ea - ec);
            const S s1 = 1 + e2 * (Real(-3) / 14 + 9 * e2 / 88 - 9 * e3 / 52);
            const S s2 = eb * (Real(1) / 6 + P * (Real(-3) / 11 + 3 * P / 26));
            const S s3 = P * ea * (Real(1) / 3 - 3 * P / 22) - P * ec / 3;
            return 3 * acc + fac * (s1 + s2 + s3) / (mu * sqrt(mu));
        }
        const Real g = sqrt(m * m - v), pair = sqrt(2 * (m + g)), sz = sqrt(z), lambda = g + sz * pair;
        if (rj) {
            const Real ps = pair + sz, gs = g * sz;
            const S a = p * ps + gs, b = p + lambda;
            acc = acc + fac * rc(sq(a), S(p * sq(b)), tol);
            fac /= 4;
            p = (p + lambda) / 4;
        }
        m = (m + lambda) / 4;
        v /= 16;
        z = (z + lambda) / 4;
    }
    throw std::runtime_error("retained: R_F/R_J iterations");
}

template<typename Real>
struct Factors {
    Real b1, b2, c, sigma, offset;  // offset = c - 1, resolved in its own coordinate near c = 1
    Real correction;                // low part of c after the exact-residual Newton step
    Real b2_offset, b2_correction;
    Real lower_turn, upper_turn;
    bool shifted;

    Real b2_minus_c() const {
        return shifted ? Real((b2_offset-offset)+(b2_correction-correction)) : Real(b2-c);
    }

    Real quadratic_at_b2() const {
        if (shifted && sigma < 0)
            return ((b2_offset-lower_turn)+b2_correction)*((b2_offset-upper_turn)+b2_correction);
        return sq<Real>(b2_minus_c())+sigma;
    }
};

template<typename Real>
std::pair<Real,Real> shifted_turns(const Real &off, const Real &correction, const Real &product, const Real &sigma) {
    if (!(sigma < 0))
        return {};
    const Real gap = sqrt(-sigma);
    // Form the root farther from 1 by addition, then recover the smaller offset by Vieta's product.
    if (off >= 0) {
        const Real hi = off + (correction+gap);
        return {Real(product/hi), hi};
    }
    const Real lo = off + (correction-gap);
    return {lo, Real(product/lo)};
}

// Coefficients of R(1+x), and a sign test with exact fallback when the
// forward error of rounded Horner evaluation could change the sign.
template<typename Real>
class ShiftedQuartic {
    using Polynomial = std::array<Rational, 5>;
    const Polynomial exact;
    const std::array<Real, 5> coefficients;

    static Polynomial form(const Rational &a, const Rational &l, const Rational &e) {
        const Rational p = (1 - a) * (1 - a) + a * (2 - l);
        const Rational k = e + (l - a) * (l - a);
        return {p*p + (1-a)*(1+a)*k, 4*p, 4+2*p-k, 4, 1};
    }

    Rational value(const Rational &x) const {
        return (((x + 4)*x + exact[2])*x + exact[1])*x + exact[0];
    }

public:
    ShiftedQuartic(const Real &a, const Real &l, const Real &e)
        : exact(form(Rational(a), Rational(l), Rational(e))),
          coefficients{Real(exact[0]), Real(exact[1]), Real(exact[2]), Real(4), Real(1)} {}

    int sign(const Real &x) const {
        const Real ax = abs(x);
        Real y = 1, scale = 1;
        for (int i = 3; i >= 0; --i) {
            y = y*x + coefficients[i];
            scale = scale*ax + abs(coefficients[i]);
        }
        if (abs(y) > 16 * std::numeric_limits<Real>::epsilon() * scale)
            return y > 0 ? 1 : -1;
        const Rational r = value(Rational(x));
        return r > 0 ? 1 : r < 0 ? -1 : 0;
    }

    std::pair<Real, Real> root(Real lo, Real hi) const {
        const int low_sign = sign(lo), high_sign = sign(hi);
        if (low_sign * high_sign != -1)
            throw std::runtime_error("retained: shifted root bracket");
        for (int i = 0; i < 4096; ++i) {
            const Real mid = (lo + hi) / 2;
            if (mid == lo || mid == hi) {
                const Rational x(mid);
                const Rational slope = ((4*x + 12)*x + 2*exact[2])*x + exact[1];
                return {mid, Real(-value(x) / slope)};
            }
            const int s = sign(mid);
            if (s == 0)
                return {mid, Real(0)};
            if (s == low_sign)
                lo = mid;
            else
                hi = mid;
        }
        throw std::runtime_error("retained: shifted root iterations");
    }

    Factors<Real> factors(const Real &bracket_hi, bool exterior_pair) const {
        const Real bound = 6 + abs(coefficients[0]) + abs(coefficients[1]) + abs(coefficients[2]);
        const auto [b1_shift, b1_low] = root(-bound, Real(-1));
        const auto [b2_shift, b2_low] = root(Real(-1)/2, bracket_hi);
        const Rational x1 = Rational(b1_shift) + Rational(b1_low);
        const Rational x2 = Rational(b2_shift) + Rational(b2_low);
        // Deflate from the constant term to retain the small coefficients near r = 1.
        const Rational t0 = -exact[0]/x1;
        const Rational t1 = (t0 - exact[1])/x1;
        const Rational t2 = (t1 - exact[2])/x1;
        const Rational centre = -(t2 + x2)/2;
        const Real off(centre), correction(centre - Rational(off));
        const Rational cr = Rational(off) + Rational(correction);
        const Rational q0 = t0/(-x2);
        const Real sigma(value(cr) / ((cr-x1)*(cr-x2)));
        if (exterior_pair && !(sigma < 0))
            throw std::runtime_error("retained: shifted turning pair unresolved");
        const auto [lower, upper] = shifted_turns(off, correction, Real(q0), sigma);
        const Real b1(1+x1), b2(1+x2), c(1+cr);
        // The shifted factorisation must reconstruct the polynomial on its own coefficient scales.
        const Rational h0 = x1*x2, h1 = -(x1+x2), q1 = -2*cr;
        const Polynomial rebuilt{h0*q0, h1*q0+h0*q1, h0+h1*q1+q0, h1+q1, 1};
        const Polynomial scale{abs(h0*q0), abs(h1*q0)+abs(h0*q1), abs(h0)+abs(h1*q1)+abs(q0), abs(h1)+abs(q1), 1};
        const Rational bound_eps = Rational(std::numeric_limits<Real>::epsilon()) * 64;
        for (std::size_t i = 0; i < exact.size(); ++i)
            if (abs(rebuilt[i]-exact[i]) > bound_eps*scale[i])
                throw std::runtime_error("retained: shifted factor residual");
        return {b1,b2,c,sigma,off,correction,b2_shift,b2_low,lower,upper,true};
    }
};

template<typename Real>
struct ShiftedArithmetic {
    using Wide = boost::multiprecision::number<
        boost::multiprecision::cpp_bin_float<2*std::numeric_limits<Real>::digits, boost::multiprecision::digit_base_2>,
        boost::multiprecision::et_off>;

    static Real head(const Wide &x) { return Real(x); }
    static Real tail(const Wide &x) { return Real(x-Wide(head(x))); }
};

template<>
struct ShiftedArithmetic<double> {
    using Wide = Twofold;

    static double head(const Wide &x) { return x.hi; }
    static double tail(const Wide &x) { return x.lo; }
};

// Polish the rounded root seeds at twice the working precision before deflating R(1+x).
// Use an exact centre residual if its wide evaluation cancels, or reject an unresolved polish.
template<typename Real>
bool shifted_polish(Real a, Real l, const Real &e, const Real &b1, const Real &b2, bool exterior_pair, Factors<Real> &result) {
    using Arithmetic = ShiftedArithmetic<Real>;
    using Wide = typename Arithmetic::Wide;
    const auto head = Arithmetic::head;
    const auto tail = Arithmetic::tail;
    using std::ldexp;
    const Real eps = std::numeric_limits<Real>::epsilon();
    // Scale the binary64 guard to preserve the same fraction of the extra bits.
    const Real cancellation = ldexp(Real(1), -(30 * std::numeric_limits<Real>::digits / 53));
    // The simultaneous reversal keeps (1-a)^2 small without cancellation.
    if (a < 0) {
        a = -a;
        l = -l;
    }
    const Wide A(a), L(l), ma = 1-A, g2 = ma*(1+A), al = L-A;
    const Wide p = ma*ma+A*(2-L), k = Wide(e)+al*al;
    const Wide c0 = p*p+g2*k, c1 = 4*p, c2 = 4+2*p-k;
    const Real c0h = head(c0), c1h = head(c1), c2h = head(c2);
    const auto value = [&](Wide x) { return (((x+4)*x+c2)*x+c1)*x+c0; };
    const auto polish = [&](Wide x, const Real &lo, const Real &hi, Wide &out) {
        for (int i = 0; i < 3; ++i) {
            const Real xh = head(x);
            if (!(lo < xh && xh < hi))
                return false;
            const Wide slope = ((4*x+12)*x+2*c2)*x+c1;
            const Real ax = abs(xh);
            const Real bound = ((4*ax+12)*ax+2*abs(head(c2)))*ax+abs(head(c1));
            if (!(abs(head(slope)) > cancellation*bound))
                return false;
            const Wide dx = value(x)/slope;
            x = x-dx;
            if (abs(head(dx)) <= eps*abs(head(x))/2) {
                out = x;
                return lo < head(x) && head(x) < hi;
            }
        }
        return false;
    };
    Wide x1(0), x2(0);
    if (!polish(Wide(b1)-1, Real(-6-abs(c0h)-abs(c1h)-abs(c2h)), -1, x1) ||
        !polish(Wide(b2)-1, -.5, 0, x2))
        return false;
    const Wide t0 = -c0/x1, t1 = (t0-c1)/x1, t2 = (t1-c2)/x1;
    const Wide centre = -(t2+x2)*.5, q0 = -t0/x2;
    const Wide f = centre*(2+centre)+p, delta = centre*centre-g2;
    const Wide numerator = f*f-delta*k;
    const Real off = head(centre), cabs = abs(off), pbound = cabs*(2+cabs)+abs(head(p));
    const Real bound = pbound*pbound+(off*off+head(g2))*head(k);
    if (!(cabs > cancellation*(abs(head(t2))+abs(head(x2)))))
        return false;
    const Wide h = (centre-x1)*(centre-x2);
    const Real correction = tail(centre);
    Real sigma;
    if (abs(head(numerator)) > cancellation*bound) {
        sigma = head(numerator/h);
    } else {
        const Rational cr = 1+Rational(off)+Rational(correction);
        sigma = Real(potential(cr, Rational(a), Rational(l), Rational(e)))/head(h);
    }
    if (!(boost::math::isfinite(sigma) && (!exterior_pair || sigma < 0)))
        return false;
    const Real q0h = head(q0);
    const auto [lower, upper] = shifted_turns(off, correction, q0h, sigma);
    const Real h0 = head(x1*x2), h1 = -head(x1+x2), q1 = -2*off;
    if (!(abs(h0*q0h-c0h) <= 64*eps*abs(h0*q0h) &&
          abs((h1*q0h+h0*q1)-c1h) <= 64*eps*(abs(h1*q0h)+abs(h0*q1)) &&
          abs((h0+h1*q1+q0h)-c2h) <= 64*eps*(abs(h0)+abs(h1*q1)+abs(q0h)) &&
          abs((h1+q1)-4) <= 64*eps*(abs(h1)+abs(q1))))
        return false;
    result = {head(1+x1), head(1+x2), head(1+centre), sigma, off, correction,
              head(x2), tail(x2), lower, upper, true};
    return true;
}

// R = (r^2 + 2 c r + b) ((r - c)^2 + sigma) from the Kerr coefficients, without the individual roots of the pair
template<typename Real>
Factors<Real> factors(const Real &a, const Real &l, const Real &e, bool four_real, const Real &nearest,
                      const Real &b1_seed, const Real &b2_seed) {
    using std::abs;
    using std::max;
    using std::sqrt;
    if (abs(a) == 1 && l == 2*a) {
        // The exact double horizon factor also covers the extremal triple root.
        const Real d = sqrt(1+e), outside = (e-3)/(d+2);
        const Real b1 = -1-d, b2off = four_real ? Real(0) : outside;
        const Real c = four_real ? Real(outside/2) : Real(0);
        return {b1, 1+b2off, 1+c, -c*c, c, Real(0), b2off, Real(0),
                Real(0), four_real ? outside : Real(0), true};
    }
    if (abs(a) > Real(1)/2) {
        const Real aa = a*a, p_half = Real(1)/4 + aa - a*l;
        const Real r_half = p_half*p_half - (aa-Real(3)/4)*(e+sq<Real>(l-a));
        if (r_half < 0) {
            Factors<Real> result{};
            if (shifted_polish(a,l,e,b1_seed,b2_seed,four_real,result))
                return result;
            const ShiftedQuartic<Real> p(a,l,e);
            // Without exterior turns, R(1)>0 can close the lower-root bracket below the horizon.
            const Real bracket_hi = four_real ? Real(sqrt((1-a)*(1+a))) : Real(0);
            if (p.sign(-Real(1)/2) < 0 && p.sign(bracket_hi) > 0) {
                try {
                    return p.factors(bracket_hi, four_real);
                } catch (const std::runtime_error &) {
                    // Retry the established factorisation if the shifted roots cannot pass their residual checks.
                }
            }
        }
    }
    const Real eps = std::numeric_limits<Real>::epsilon();
    const Real A = a * a - l * l - e, B = 2 * (e + sq<Real>(l - a)), C = -a * a * e;
    auto f = [&](const Real &z) -> Real { return z * (sq<Real>(A + z) - 4 * C) - B * B; };
    // f(4 + y) = f4 + y (f1 + y (f2 + y)) with f4 formed from a - 1 and l - 2: near the extremal spherical family
    // (z = 4) the uncentred f loses its sign to cancellation, so the bracket reads the centred form there
    const Real al = a - 1, ll = l - 2, t = -2 * al - ll - al * ll, u = 2 * al - 3 * ll + al * ll - ll * ll;
    const Real f4 = 16 * ((a * a + t) * u - t * e), f1 = sq<Real>(A + 4) - 4 * C + 8 * (A + 4), f2 = 2 * A + 12;
    auto centred = [&](const Real &y) -> Real { return f4 + y * (f1 + y * (f2 + y)); };
    auto sign = [&](const Real &z) { return abs(z - 4) < Real(1) / 4 ? centred(z - 4) : f(z); };
    // largest zero: above the local minimum when f is not positive there, else the only positive crossing
    Real lo = 0, hi = 2 + abs(A) + abs(B) + abs(C);
    const Real disc = A * A + 12 * C;
    if (disc >= 0) {
        const Real zm = (-2 * A + sqrt(disc)) / 3;
        if (zm > 0 && sign(zm) <= 0)
            lo = zm;
    }
    for (int it = 0; sign(hi) < 0; ++it) {
        if (it > 4096)
            throw std::runtime_error("retained: resolvent bracket");
        hi *= 2;
    }
    for (int it = 0; it < 4096; ++it) {
        const Real mid = (lo + hi) / 2;
        if (mid == lo || mid == hi)
            break;
        if (sign(mid) > 0)
            hi = mid;
        else
            lo = mid;
        if (hi - lo <= eps * max(abs(hi), abs(lo)) / 2)
            break;
    }
    const Real z = (lo + hi) / 2;
    Real v = sqrt(z), c = v / 2, offset = c - 1, s = A + z;
    if (abs(z - 4) < Real(1) / 4) {
        // near the extremal spherical family resolve c - 1 in y = z - 4, even where 4 + y rounds to 4
        Real y = z - 4;
        for (int it = 0; it < 32; ++it) {
            const Real residual = f4 + y * (f1 + y * (f2 + y)), slope = f1 + y * (2 * f2 + 3 * y);
            if (residual == 0 || slope == 0)
                break;
            const Real next = y - residual / slope;
            if (abs(next - y) <= eps * abs(next)) {
                y = next;
                break;
            }
            y = next;
        }
        const Real shifted = centred(y);
        const Real bound = abs(f4) + abs(y) * (abs(f1) + abs(y) * (abs(f2) + abs(y)));
        // keep the refinement only in the basin of the bracketed zero
        if (abs(shifted) <= 64 * eps * bound && abs((z - 4) - y) <= sqrt(eps) * max(Real(1), abs(z))) {
            v = sqrt(4 + y);
            offset = y / (2 * (v + 2));
            c = 1 + offset;
            s = (A + 4) + y;  // one root throughout the reconstruction: the refined y, not the bracketed z
        }
    }
    const Real D = B / v;
    const Real b = s <= 0 ? Real((s - D) / 2) : Real(2 * C / (s + D));
    const Real b1 = -c - sqrt(c * c - b), b2 = b / b1;
    const Real H = (c - b1) * (c - b2);
    const Real d = s >= 0 ? Real((s + D) / 2) : Real(C / b);
    // sigma = d - c^2 = R(c) / H; R(c) centred on r = 1 keeps a small near-extremal numerator
    const Real f0 = offset * (2 + offset) + sq<Real>(1 - a) + a * (2 - l);
    const Real delta = offset * offset - (1 - a) * (1 + a);
    const Real k = e + sq<Real>(l - a);
    const Real numerator_scale = f0 * f0 + abs(delta) * k;
    Real sigma = abs(H) * (abs(d) + c * c) > numerator_scale
                     ? Real((f0 * f0 - delta * k) / H) : Real(d - c * c);
    Real correction = 0;
    const Real c2_scale = c * c, separation = abs(sigma);
    bool refine_pair = false;
    if (four_real) {
        // Keep the potential-numerator guard for real turning paths as well as the small-separation check.
        refine_pair = 16 * separation <= c2_scale || 16 * abs(sigma * H) < numerator_scale;
    } else if (32 * separation <= c2_scale && nearest < 2 * c) {
        // On the 53/113/237-bit photon-orbit sweep, unrefined errors exceeded 64 eps only below
        // 0.01 c^2 on this scale. The 1/32 margin still skips corrections on well-separated paths.
        const Real distance = max(Real(0), Real(nearest - c));
        refine_pair = 32 * (separation + distance * distance) <= c2_scale;
    }
    if (refine_pair) {
        // Resolve the sign and magnitude of a small separation before testing the interval.
        const Rational ar(a), lr(l), er(e);
        const Rational cr = abs(offset) < Real(1) / 4 ? Rational(1) + Rational(offset) : Rational(c);
        const Rational zr = 4 * cr * cr;
        const Rational Ar = ar * ar - lr * lr - er, Br = 2 * (er + (lr - ar) * (lr - ar)), Cr = -ar * ar * er;
        const Rational az = Ar + zr, q = az * az - 4 * Cr;
        const Rational slope = 8 * cr * (q + 2 * zr * az);
        if (slope != 0)
            correction = Real((Br * Br - zr * q) / slope);
        sigma = Real(potential(cr + Rational(correction), ar, lr, er)) / H;
    }
    // the factorisation checks itself: the resolvent residual and the reconstructed coefficients
    const Real scale = abs(z) * (sq<Real>(abs(A) + abs(z)) + 4 * abs(C)) + B * B;
    if (!(abs(f(z)) <= 64 * eps * scale))
        throw std::runtime_error("retained: resolvent residual");
    const Real c0 = b1 * b2 - 3 * c * c + sigma, c1 = 2 * c * (c * c + sigma - b1 * b2), c2 = b1 * b2 * (c * c + sigma);
    const Real norm = max(max(max(Real(1), abs(A)), max(abs(B), abs(C))), max(sq(sq(b1)), sq(sq(c))));
    if (!(max(max(abs(c0 - A), abs(c1 - B)), abs(c2 - C)) <= 128 * eps * norm))
        throw std::runtime_error("retained: factor reconstruction residual");
    return {b1, b2, c, sigma, offset, correction, b2-1, Real(0), Real(0), Real(0), false};
}

// I_0, I_1, I_2, I_+, I_-, D_h = (I_+ - I_-) / (r_+ - r_-) over one leg, the moments of 1, r, r^2, 1 / (r - r_+),
// 1 / (r - r_-), 1 / ((r - r_+) (r - r_-)) against dr / sqrt(R)
template<typename Real>
using Moments = std::array<Real, 6>;

template<typename Real>
Moments<Real> operator+(const Moments<Real> &x, const Moments<Real> &y) {
    Moments<Real> s;
    for (int i = 0; i < 6; ++i)
        s[i] = x[i] + y[i];
    return s;
}

template<typename Real>
class Evaluator {
    enum class Turn { none, lower_endpoint, upper_endpoint };

    const Real a, l, e, g, hp, hm, M, tol, eps;
    const bool four_real;
    const Factors<Real> F;
    const Real D1, D2;

    // r - r_+ (plus) or r - r_-. Where r - 1 and g nearly cancel, the sign and the small distance come from the
    // numerator (r - 1)^2 - (1 - a)(1 + a), formed exactly on the represented inputs, never from a rounded r_+
    Real dist(const Real &r, bool plus) const {
        using std::abs;
        using std::max;
        if (isinf(r))
            return r;
        const Real d = r - 1;
        if (!plus)
            return d + g;
        if (!(abs(d - g) <= max(abs(d), g) / 2 && d + g > 0))
            return d - g;
        const Rational dr = Rational(r) - 1, ar(a);
        return Real(Rational(dr * dr - (1 - ar) * (1 + ar))) / (d + g);
    }

    // r - c, from c - 1 where that offset is small
    Real cgap(const Real &r) const {
        using std::abs;
        const Real gap = F.shifted || abs(F.offset) < Real(1) / 4 ? Real((r - 1) - F.offset) : Real(r - F.c);
        return gap - F.correction;
    }

    Real b2gap(const Real &r) const {
        return F.shifted ? Real(((r-1)-F.b2_offset)-F.b2_correction) : Real(r - F.b2);
    }

    Real quadratic(const Real &r, const Real &offset, bool close_turn) const {
        if (F.shifted && F.sigma < 0) {
            const Real x = r-1, low = x-F.lower_turn, high = x-F.upper_turn;
            if (!close_turn && 16*abs(low) > abs(x)+abs(F.lower_turn) &&
                16*abs(high) > abs(x)+abs(F.upper_turn))
                return low*high;
        } else {
            const Real q = offset * offset + F.sigma;
            if (!close_turn && (F.sigma >= 0 || abs(q) * 16 > offset * offset - F.sigma))
                return q;
        }
        // Recover the small factor and its sign from the potential at the represented radius.
        return Real(potential(Rational(r), Rational(a), Rational(l), Rational(e))) / ((r - F.b1) * b2gap(r));
    }

    // the pole moment by the series of the weighted density on [mid - half, mid + half] in u (when K_15 - I_0 cancels)
    template<typename H>
    H localpole(const Real &mid, const Real &half, const H &h, int depth) const {
        using std::abs;
        using std::sqrt;
        const Real x1 = 1 - F.b1 * mid;
        const Real x2 = F.shifted ? Real((1-mid) - F.b2_offset*mid - F.b2_correction*mid) : Real(1-F.b2*mid);
        const Real a0 = F.shifted ? Real((1-mid) - F.offset*mid - F.correction*mid) : Real(1-F.c*mid);
        const Real q0 = a0 * a0 + F.sigma * mid * mid;
        const H lh = 1 - h * mid;
        const Real t1 = -F.b1 * half / x1, t2 = -F.b2 * half / x2;
        const Real q1 = 2 * half * (F.sigma * mid - F.c * a0) / q0, q2 = half * half * (F.c * F.c + F.sigma) / q0;
        const std::array<Real, 4> p{t1 + t2 + q1, t1 * t2 + (t1 + t2) * q1 + q2, t1 * t2 * q1 + (t1 + t2) * q2, t1 * t2 * q2};
        const H ell = -h * half / lh;
        auto safe = [&](const Real &R) {
            Real s = 0, Rj = 1;
            for (int j = 0; j < 4; ++j) {
                Rj *= R;
                s += abs(p[j]) * Rj;
            }
            return lower(lh) > 0 && s <= Real(1) / 2 && mag(ell) * R <= Real(1) / 2;
        };
        Real radius = 2;
        if (!safe(radius)) {
            if (depth >= 256)
                throw std::runtime_error("retained: local pole radius");
            const Real d = half / 2;
            return localpole(mid - d, d, h, depth + 1) + localpole(mid + d, d, h, depth + 1);
        }
        while (radius < 65536 && safe(2 * radius))
            radius *= 2;
        std::vector<Real> co{Real(1)};
        H pole = lift(h, Real(1)), total = lift(h, Real(1));
        Real bound = 8;
        for (int n = 1; n <= 4096; ++n) {
            Real gn = 0;
            for (int j = 1; j <= std::min(4, n); ++j)
                gn -= (2 * n - j) * p[j - 1] * co[n - j];
            gn /= 2 * n;
            co.push_back(gn);
            pole = gn - ell * pole;
            total = total + (n % 2 == 0 ? H(pole / (n + 1)) : H(pole * Real(half / mid) / (n + 2)));
            bound /= radius;
            if (bound < eps / 8)
                return Real(2 * half * mid) * total / (lh * Real(sqrt(x1 * x2 * q0)));
        }
        throw std::runtime_error("retained: local pole series");
    }

    // the convergent expansion about u = 0 for a source at r_s >= 8 M, both horizon poles included
    Moments<Real> far(const Real &rs, const Real &ro) const {
        const Real x = 1 / rs, v = isinf(ro) ? Real(0) : rs / ro;
        const Real du = isinf(ro) ? x : ((ro - rs) / ro) / rs;
        const Real A = (a * a - l * l - e) * x * x, B = 2 * (e + sq<Real>(l - a)) * x * x * x, C = -a * a * e * sq<Real>(x * x);
        const std::array<Real, 3> pc{A, B, C};
        const Real hpX = hp * x, hmX = hm * x;
        Real vpow = 1, vsum = 1;
        std::vector<Real> means{Real(1)}, u{Real(1)};
        Real fp = 0, fm = 0, fd = 0, J = 0, corr1 = 0, corr2 = 0, plus = 0, minus = 0, twice = 0;
        const Real rate = 4 * M * x;
        Real bound = 8;
        for (int n = 0; n <= 4096; ++n) {
            if (n > 0) {
                Real c = 0;
                for (int j = 2; j <= std::min(4, n); ++j)
                    c -= (2 * n - j) * pc[j - 2] * u[n - j] / (2 * n);
                u.push_back(c);
            }
            while (static_cast<int>(means.size()) < n + 3) {
                vpow *= v;
                vsum += vpow;
                means.push_back(vsum / Real(means.size() + 1));
            }
            const Real gn = u[n];
            fp = gn + hpX * fp;
            fm = gn + hmX * fm;
            fd = fp + hmX * fd;
            J += gn * means[n];
            if (n >= 1)
                corr1 += gn * means[n - 1];
            if (n >= 2)
                corr2 += gn * means[n - 2];
            plus += fp * means[n + 1];
            minus += fm * means[n + 1];
            twice += fd * means[n + 2];
            bound *= rate;
            if (bound < eps / 8) {
                const Real inf = std::numeric_limits<Real>::infinity();
                return {J * du,
                        isinf(ro) ? inf : boost::math::log1p((ro - rs) / rs) + (du / x) * corr1,
                        isinf(ro) ? inf : (ro - rs) + (du / x) * (corr2 / x),
                        du * x * plus, du * x * minus, (du * x) * x * twice};
            }
        }
        throw std::runtime_error("retained: far series");
    }

    Moments<Real> leg(const Real &rs, const Real &ro, int depth, Turn turn = Turn::none,
                      const Real &turn_distance = Real(0), const Real &turn_offset = Real(0)) const {
        using std::abs;
        using std::max;
        using std::min;
        using std::sqrt;
        const Real inf = std::numeric_limits<Real>::infinity();
        if (rs >= 8 * M) {
            if (rs == ro)
                return {};
            return far(rs, ro);
        }
        if (F.shifted && !four_real && rs - 1 <= 2 * g && abs(2 - a * l) > 8 * g) {
            // Inside this cut, (I_+ + I_-)/(I_+ - I_-) is bounded by (r_o - 1)/g.
            // Beyond it, the secant starts with a resolved outer-pole distance.
            const Real split = 1 + 4 * g;
            if (rs < split && split < ro)
                return leg(rs, split, depth + 1) + leg(split, ro, depth + 1);
        }
        const Real b1 = F.b1, b2 = F.b2, c = F.c, sigma = F.sigma;
        const Real cs = cgap(rs), co = cgap(ro);
        const bool at_s = F.shifted && turn == Turn::lower_endpoint, at_o = F.shifted && turn == Turn::upper_endpoint;
        const Real bs = at_s ? Real((turn_offset-F.b2_offset)-F.b2_correction) : b2gap(rs);
        const Real bo = at_o ? Real((turn_offset-F.b2_offset)-F.b2_correction) : b2gap(ro);
        if (!(bs > 0 && (sigma > 0 || (cs >= 0 && co >= 0) || (cs <= 0 && co <= 0))))
            throw Refusal("retained: R <= 0 on the path");
        if (!isinf(ro) && ro > max(65536 * rs, 64 * M)) {
            // keep the Carlson edge below a split at 32 M; the far expansion carries the logarithm beyond
            const Real mid = 32 * M;
            return leg(rs, mid, depth + 1, turn, turn_distance, turn_offset) + far(mid, ro);
        }
        Real width = ro - rs;
        const bool close_turn = turn != Turn::none && width <= rs / 8;
        const Real qs = turn == Turn::lower_endpoint ? Real(0) : quadratic(rs, cs, close_turn);
        const Real qo = isinf(ro) ? Real(1) : turn == Turn::upper_endpoint ? Real(0) : quadratic(ro, co, close_turn);
        if (!(qs >= 0 && qo >= 0 && (sigma < 0 || (qs > 0 && qo > 0))))
            throw Refusal("retained: R <= 0 on the path");
        if (close_turn) {
            // Divide Q by the distance to the other root to recover the width to the tagged turn.
            const Real gap = sqrt(-sigma);
            width = turn == Turn::lower_endpoint ? Real(qo / (co + gap)) : Real(qs / (gap - cs));
        }
        if (width == 0)
            return {};
        const Real x = 1 / rs, y = isinf(ro) ? Real(0) : 1 / ro, du = isinf(ro) ? x : (width / ro) / rs;
        auto rootfac = [&](const Real &q, const Real &r) { return isinf(r) ? Real(1) : (r - q) / r; };
        const Real x1 = sqrt(rootfac(b1, rs)), x2 = sqrt(bs/rs);
        const Real y1 = sqrt(rootfac(b1, ro)), y2 = isinf(ro) ? Real(1) : Real(sqrt(bo/ro));
        const Real qx = sqrt(qs) / rs;
        const Real qy = isinf(ro) ? Real(1) : sqrt(qo) / ro;
        const Real U = x1 * x2 * qy + y1 * y2 * qx, z = U * U;
        const Real du2 = du * du;
        const Real b2c = F.b2_minus_c();
        Real m = z - du2 * ((b1 - c) * b2c + sigma);
        if (four_real && sigma < 0 && m < z / 4) {
            // Carlson's two arguments are positive sums in the real linear factors.
            const Real gap = sqrt(-sigma);
            auto pair = [&](const Real &r, const Real &off, const Real &q, bool tagged) -> std::array<Real, 2> {
                if (isinf(r))
                    return {Real(1), Real(1)};
                const Real wide = tagged ? Real(2 * gap) : Real(abs(off) + gap);
                return {sqrt(wide / r), sqrt((q / wide) / r)};
            };
            const auto [x3, x4] = pair(rs, cs, qs, turn == Turn::lower_endpoint);
            const auto [y3, y4] = pair(ro, co, qo, turn == Turn::upper_endpoint);
            const Real u13 = x1 * x3 * y2 * y4 + y1 * y3 * x2 * x4;
            const Real u14 = x1 * x4 * y2 * y3 + y1 * y4 * x2 * x3;
            m = (u13 * u13 + u14 * u14) / 2;
        } else if (sigma > 0 && m < z / 4) {
            // Mean of the conjugate Carlson arguments. Rationalize Q+S when S<0.
            const Real L = x1 * y2, R = y1 * x2;
            const Real cx = cs / rs, cy = isinf(ro) ? Real(1) : Real(co / ro);
            const Real S = cx * cy + sigma * x * y;
            const Real Q = qx * qy;
            if (S >= 0)
                m = (L * L + R * R) * S + 2 * L * R * Q;
            else {
                // The product of these opposite terms is bounded by |v|/4.
                const Real diff = (b1 - b2) * du / (L + R);
                m = (2 * L * R) * ((sigma * du2) / (Q - S)) + diff * diff * S;
            }
        }
        const Real v = -sigma * sq<Real>((b1 - b2) * du2);
        const Real w0 = z - du2 * D2;
        const Real wscale = du2 * D1;
        const Real bp = F.shifted ? Real((F.b2_offset-g)+F.b2_correction) : Real(b2-hp);
        const Real bm = F.shifted ? Real((F.b2_offset+g)+F.b2_correction) : Real(b2-hm);
        const Real wp = z - wscale*bp/(b1-hp), wm = z - wscale*bm/(b1-hm);
        if (!(m > 0 && abs(v) < m * m / 2 && min(min(wp, wm), isinf(ro) ? z : w0) > z / 8)) {
            // a margin fails (an auxiliary W near zero, a turn nearby): split at the midpoint in u
            if (depth >= 256)
                throw std::runtime_error("retained: subdivision depth");
            const Real mid = isinf(ro) ? 2 * rs : rs / (Real(1) / 2 + (rs / ro) / 2);
            if (!(rs < mid && mid < ro))
                throw std::runtime_error("retained: no interior split");
            return leg(rs, mid, depth + 1, turn == Turn::lower_endpoint ? turn : Turn::none, turn_distance, turn_offset) +
                   leg(mid, ro, depth + 1, turn == Turn::upper_endpoint ? turn : Turn::none, turn_distance, turn_offset);
        }
        const Real J = 2 * du * symmetric(m, v, z, z, tol, false);
        // K_i5 = int L_i / L_5 du / sqrt(P) for the fifth factor L_5 with values fx, fy at the ends, d5 = d_i5
        auto ratio = [&](int i, const auto &d5, const auto &W, const auto &fx, const auto &fy)
                -> std::decay_t<decltype(W)> {
            using Value = std::decay_t<decltype(W)>;
            const Real xi = i == 1 ? x1 : x2, yi = i == 1 ? y1 : y2, xj = i == 1 ? x2 : x1, yj = i == 1 ? y2 : y1;
            const Real di = i == 1 ? D1 : D2, other = i == 1 ? b1 - b2 : b2 - b1;
            const Real sx = xj / xi * qx, sy = yj / yi * qy, xx = xi * xi, yy = yi * yi;
            const Value S = sx * fy + sy * fx, Q = (fx / xx) * (fy / yy) * W;
            const Value S2 = S * S;
            const Real scale = du2 * other * di, width = 2 * du;
            return width * (scale / (3 * d5) * symmetric(m, v, z, W, tol, true) + rc(S2, Q, tol));
        };
        auto cancels = [](const Real &K, const Real &J_) { return abs(K - J_) < (abs(K) + abs(J_)) / 32; };
        Real ip, im, dh;
        const Real rs_off = at_s ? turn_offset : Real(rs-1);
        // On a shifted monotone path this margin keeps r-r_+ at least half of r-1.
        const Real secant_limit = F.shifted && !four_real ? Real(rs_off/2) : Real(rs_off/8);
        if (g == 0 || (g < secant_limit && abs(2 - a * l) > 8 * g)) {
            // the horizons are close against the path: evaluate on h = 1 + g in the secant algebra
            const Real w = g * g;
            const Secant<Real> h{Real(1), Real(1), w};
            const Real ro_off = at_o ? turn_offset : Real(ro-1);
            const Secant<Real> hx{rs_off / rs, -1 / rs, w};
            const Secant<Real> hy = isinf(ro) ? Secant<Real>{Real(1), Real(0), w} : Secant<Real>{ro_off / ro, -1 / ro, w};
            const Secant<Real> b2h{F.shifted ? Real(F.b2_offset+F.b2_correction) : Real(b2-1), Real(-1), w};
            const Secant<Real> K = ratio(1, b1 - h, z-wscale*b2h/(b1-h), hx, hy);
            const Secant<Real> p = cancels(K.m, J) ? localpole(y + du / 2, du / 2, h, 0) : (K - J) / (h - b1);
            ip = p.m + g * p.d;
            im = p.m - g * p.d;
            dh = p.d;
        } else {
            auto pole = [&](const Real &h, const Real &w, bool plus) -> Real {
                const Real dt = plus ? turn_distance : Real(turn_distance + 2 * g);
                const Real hx = (turn == Turn::lower_endpoint ? dt : dist(rs, plus)) / rs;
                const Real hy = isinf(ro) ? Real(1) : Real((turn == Turn::upper_endpoint ? dt : dist(ro, plus)) / ro);
                const Real K = ratio(1, b1 - h, w, hx, hy);
                return cancels(K, J) ? localpole(y + du / 2, du / 2, h, 0) : (K - J) / (h - b1);
            };
            ip = pole(hp, wp, true);
            im = pole(hm, wm, false);
            dh = (ip - im) / (2 * g);
        }
        if (isinf(ro))
            return {J, inf, inf, ip, im, dh};
        const Real j1 = rs * ratio(2, rs, w0, Real(1), rs / ro) + b2 * J;
        const Real k21 = 2 * du * (du2 * D2 * symmetric(m, v, z, z, tol, true) / 3 + x2 * y2 / (x1 * y1 * U));
        // I_2 = E(r_o) - E(r_s) + ..., E = sqrt(R) / (r - b1), with the difference formed as a quotient; the identity
        // behind it needs a quartic without a cubic term, as Kerr's R is (r^4 + A r^2 + B r + C)
        const Real fs = sqrt(qs * bs / (rs - b1)), fo = sqrt(qo * bo / (ro - b1));
        const Real h1 = (b1 - b2) * D1;
        Real edge;
        if (at_s)
            edge = fo;
        else if (at_o)
            edge = -fs;
        else if (F.shifted)
            edge = width * (bo*(cs+co)/(ro-b1) + qs*(b2-b1)/((ro-b1)*(rs-b1))) / (fo+fs);
        else
            edge = width * ((ro + rs + 2 * b1) - h1 / ((ro - b1) * (rs - b1))) / (fo + fs);
        const Real j2 = edge + b1 * b1 * J + D1 * (k21 - J) / 2;
        return {J, j1, j2, ip, im, dh};
    }

public:
    Evaluator(const Real &a_, const Real &l_, const Real &e_, bool four_real_, const Real &nearest,
              const Real &b1_seed, const Real &b2_seed)
        : a(a_), l(l_), e(e_), g(sqrt((1 - a_) * (1 + a_))), hp(1 + g), hm(a_ * a_ / hp),
          M(std::max(std::max(std::max(Real(1), hp), Real(sqrt(abs(a_ * a_ - l_ * l_ - e_)))),
                     std::max(Real(boost::math::cbrt(2 * (e_ + sq<Real>(l_ - a_)))), Real(sqrt(sqrt(abs(a_ * a_ * e_))))))),
          tol(boost::math::cbrt(sqrt(std::numeric_limits<Real>::epsilon() / 64))),
          eps(std::numeric_limits<Real>::epsilon()), four_real(four_real_), F(factors(a_, l_, e_, four_real, nearest, b1_seed, b2_seed)),
          D1(sq<Real>(F.b1 - F.c) + F.sigma),
          D2(F.quadratic_at_b2()) {}

    Real gap() const { return g; }

    std::array<Real, 4> exterior_roots() const {
        const Real d = sqrt(-F.sigma);
        const Real c = F.c + F.correction;
        const Real lo = F.shifted ? Real(1 + F.lower_turn) : Real(c-d);
        const Real hi = F.shifted ? Real(1 + F.upper_turn) : Real(c+d);
        return {F.b1, F.b2, lo, hi};
    }

    Real residue(bool plus) const {
        const Rational k = 2 - Rational(a) * Rational(l);
        const Real kr(k), q = plus ? Real(2 * g) : Real(-2 * g);
        if ((q > 0 && kr < 0) || (q < 0 && kr > 0)) {
            const Rational ar(a);
            return Real(k * k - 4 * (1 - ar) * (1 + ar)) / (kr - q);
        }
        return kr + q;
    }

    // the signed moments from r_s to r_o (negative for r_o < r_s); both endpoints strictly outside r_+
    Moments<Real> moments(const Real &rs, const Real &ro) const {
        if (!(dist(rs, true) > 0 && dist(ro, true) > 0))
            throw Refusal("retained: endpoint not outside r_+");
        if (ro < rs) {
            Moments<Real> m = leg(ro, rs, 0);
            for (auto &x: m)
                x = -x;
            return m;
        }
        return leg(rs, ro, 0);
    }

    Moments<Real> four_real_moments(const Real &rs, const Real &ro, Sign direction, bool reflected, bool inner) const {
        if (!reflected && !inner)
            return moments(rs, ro);
        if (!(dist(rs, true) > 0 && dist(ro, true) > 0))
            throw Refusal("retained: endpoint not outside r_+");
        if (inner && direction == Sign::NEGATIVE && ro > rs)
            throw Refusal("retained: inward ray cannot return through Ia", RayStatus::FALLS_IN);
        if (!reflected)
            return leg(std::min(rs, ro), std::max(rs, ro), 0);
        if (!(F.sigma < 0))
            throw Refusal("retained: no simple turning point");
        const Real gap = sqrt(-F.sigma), shift = inner ? Real(F.correction - gap) : Real(F.correction + gap);
        const Real turn_offset = F.shifted ? (inner ? F.lower_turn : F.upper_turn) : Real(F.offset + shift);
        const Real rt = F.shifted || abs(F.offset) < Real(1) / 4 ? Real(1 + turn_offset) : Real(F.c + shift);
        const Real centre_distance = (F.offset - g) + F.correction;
        Real turn_distance = F.shifted ? Real(turn_offset-g) : (inner ? Real(centre_distance-gap) : Real(centre_distance+gap));
        const Real other = F.shifted ? Real(F.upper_turn-g) : Real(centre_distance+gap);
        const Real horizon_to_b2 = F.shifted ? Real((g-F.b2_offset)-F.b2_correction) : Real((1-F.b2)+g);
        if (inner && horizon_to_b2 > 0 && (F.shifted || 4 * horizon_to_b2 >= hp) &&
            other != 0 && 8 * abs(turn_distance) < abs(F.offset) + g + gap) {
            // R(r_+) supplies the small distance to r3 when cancellation in r_+ - b2 is bounded.
            const Real p = residue(true);
            turn_distance = (p / ((1 - F.b1) + g)) * (p / horizon_to_b2) / other;
        }
        if (!(turn_distance > 0))
            throw Refusal("retained: turning point outside the allowed component");
        if (inner)
            return leg(rs, rt, 0, Turn::upper_endpoint, turn_distance, turn_offset) +
                   leg(ro, rt, 0, Turn::upper_endpoint, turn_distance, turn_offset);
        return leg(rt, rs, 0, Turn::lower_endpoint, turn_distance, turn_offset) +
               leg(rt, ro, 0, Turn::lower_endpoint, turn_distance, turn_offset);
    }
};

}  // namespace retained

// Assemble the physical radial integrals from the shared interval moments.
template<typename Real, typename Complex>
class IIntegralQ : public Integral<Real, Complex> {
    void evaluate(bool four_real, bool reflected, bool inner) {
        using std::abs;
        auto &data = this->data;
        auto &I = data.radial_integrals;
        const Real &a = data.a, &lambda = data.lambda, &rs = data.r_s, &ro = data.r_o;
        const retained::Evaluator<Real> ev(a, lambda, data.eta, four_real, std::min(rs, ro),
                                           Real(real(data.r1_c)), Real(real(data.r2_c)));
        const auto m = four_real ? ev.four_real_moments(rs, ro, data.nu_r, reflected, inner) : ev.moments(rs, ro);
        const Real g = ev.gap(), approximate_k = 2 - a * lambda;
        // Round a small pole coefficient once before multiplying by the divided pole moment.
        const Real k = [&] {
            if (abs(approximate_k) >= Real(1) / 4)
                return approximate_k;
            if constexpr (std::is_floating_point_v<Real>)
                return std::fma(-a, lambda, Real(2));
            else
                return Real(retained::Rational(2) - retained::Rational(a) * retained::Rational(lambda));
        }();
        const Real &I0 = m[0], &I1 = m[1], &I2 = m[2], &Ip = m[3], &Im = m[4], &Dh = m[5];
        const bool time = data.calc_t_f && !isinf(ro);
        I[0] = I0;
        I[2] = std::numeric_limits<Real>::quiet_NaN();
        if (four_real && g > 0 && abs(k + 2 * g) < g / 8) {
            const Real up = ev.residue(true) * Ip / (2 * g), um = ev.residue(false) * Im / (2 * g);
            I[1] = a * (up - um);
            if (time)
                I[2] = 4 * I0 + 2 * I1 + I2 + 2 * ((1 + g) * up - (1 - g) * um);
        } else {
            I[1] = a * ((Ip + Im) + k * Dh);
            if (time)
                I[2] = 4 * I0 + 2 * I1 + I2 + (2 + k) * (Ip + Im) + 2 * (k + 2 * g * g) * Dh;
        }
        if (four_real && (!data.r34_is_real || !(data.r4 > data.rp))) {
            const auto roots = ev.exterior_roots();
            data.r1 = roots[0];
            data.r2 = roots[1];
            data.r3 = roots[2];
            data.r4 = roots[3];
            data.r1_c = Complex(data.r1);
            data.r2_c = Complex(data.r2);
            data.r3_c = Complex(data.r3);
            data.r4_c = Complex(data.r4);
            data.r12_is_real = data.r34_is_real = true;
        }
    }

    void calc_path(bool four_real, bool reflected, bool inner = false) {
        auto &data = this->data;
        const Real &a = data.a, &lambda = data.lambda;
        try {
            evaluate(four_real, reflected, inner);
        } catch (const retained::Refusal &ex) {
            data.ray_status = ex.status;
        } catch (const std::exception &ex) {
            fmt::println(std::cerr, "[{}] a = {}, r_s = {}, r_o = {}, lambda = {}, eta = {}: {}", this->child_class_name,
                         a, data.r_s, data.r_o, lambda, data.eta, ex.what());
            data.ray_status = RayStatus::INTERNAL_ERROR;
        }
#ifdef PRINT_DEBUG
        const auto &I = data.radial_integrals;
        fmt::println("IQ: {}, {}, {}", I[0], I[1], I[2]);
#endif
    }

public:
    explicit IIntegralQ(ForwardRayTracing<Real, Complex> &data_)
        : Integral<Real, Complex>(data_, TypeName<IIntegralQ<Real, Complex>>::Get()) {}

    void calc() { calc_path(false, false); }

    void calc_four_real(bool reflected, bool inner) { calc_path(true, reflected, inner); }

};

template<typename Real, typename Complex>
struct TypeName<IIntegralQ<Real, Complex>> {
    static std::string Get() {
        return fmt::format("IIntegralQ<{}, {}>", TypeName<Real>::Get(), TypeName<Complex>::Get());
    }
};
