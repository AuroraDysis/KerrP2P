#pragma once

#include "Common.h"

#include <boost/multiprecision/cpp_int.hpp>
#include <limits>
#include <vector>

namespace retained {

using Rational = boost::multiprecision::cpp_rational;

struct RadialPath {
    RayStatus status;
    bool exterior_pair = false;
    bool inner = false;
    bool reflected = false;
};

inline RadialPath turning_path(bool source_inner, bool observer_inner, bool inward, bool increasing, bool decreasing) {
    if (source_inner != observer_inner)
        return {RayStatus::R_OUT_OF_RANGE};
    if (source_inner && inward && increasing)
        return {RayStatus::FALLS_IN};
    return {RayStatus::NORMAL, true, source_inner, source_inner ? !inward && decreasing : inward};
}

// Sturm variations at x = r-1. The horizon is the exact quadratic surd sqrt(g2).
using Polynomial = std::vector<Rational>;

inline int rational_sign(const Rational &x) {
    return x > 0 ? 1 : x < 0 ? -1 : 0;
}

inline Rational polynomial_value(const Polynomial &p, const Rational &x) {
    Rational y = 0;
    for (auto i = p.rbegin(); i != p.rend(); ++i)
        y = y*x + *i;
    return y;
}

inline int horizon_sign(const Polynomial &p, const Rational &g2) {
    Rational even = 0, odd = 0;
    for (auto i = p.rbegin(); i != p.rend(); ++i) {
        const Rational next = g2*odd + *i;
        odd = even;
        even = next;
    }
    const int es = rational_sign(even), os = rational_sign(odd);
    if (g2 == 0 || os == 0)
        return es;
    if (es == 0 || es == os)
        return os;
    return es * rational_sign(even*even - g2*odd*odd);
}

inline std::vector<Polynomial> sturm_sequence(const Polynomial &p) {
    Polynomial d;
    for (std::size_t i = 1; i < p.size(); ++i)
        d.emplace_back(i*p[i]);
    std::vector<Polynomial> sturm{p, d};
    while (sturm.back().size() > 1) {
        Polynomial rem = sturm[sturm.size()-2];
        const auto &divisor = sturm.back();
        while (rem.size() >= divisor.size()) {
            const Rational ratio = rem.back()/divisor.back();
            const std::size_t start = rem.size()-divisor.size();
            for (std::size_t j = 0; j < divisor.size(); ++j)
                rem[start+j] -= ratio*divisor[j];
            while (!rem.empty() && rem.back() == 0)
                rem.pop_back();
        }
        if (rem.empty())
            break;
        for (auto &x: rem)
            x = -x;
        sturm.push_back(std::move(rem));
    }
    return sturm;
}

template<typename SignAt>
int variations(const std::vector<Polynomial> &sturm, const SignAt &at) {
    int last = 0, count = 0;
    for (const auto &p: sturm) {
        const int sign = at(p);
        if (sign != 0) {
            count += last != 0 && last != sign;
            last = sign;
        }
    }
    return count;
}

template<typename Real>
RadialPath classify_radial_path(const Real &a, const Real &l, const Real &e, const Real &rs, const Real &ro,
                               Sign direction, const Real &r3, const Real &r4) {
    using std::abs;
    using std::sqrt;
    const bool inward = direction == Sign::NEGATIVE, increasing = ro > rs, decreasing = ro < rs;
    const Real eps = std::numeric_limits<Real>::epsilon();
    const auto sign = [&](const Real &x, const Real &scale) {
        return abs(x) > 64*eps*scale ? (x > 0 ? 1 : -1) : 0;
    };
    const Real ma = 1-a, g2 = ma*(1+a), g = sqrt(g2), al = l-a;
    const Real p0 = ma*ma + a*(2-l), pscale = ma*ma + abs(a)*abs(2-l);
    const Real k = e + al*al, c2 = 4+2*p0-k, cscale = 4+2*pscale+k;
    const Real xs = rs-1, xo = ro-1;
    const bool exterior = (isinf(rs) || sign(Real(xs-g), abs(xs)+g) > 0) &&
                          (isinf(ro) || sign(Real(xo-g), abs(xo)+g) > 0);
    if (exterior) {
        const Real h2 = c2+12*g+6*g2, h1 = 4*p0+2*c2*g+12*g2+4*g2*g;
        // Descartes: all terms of R(r_++x) are nonnegative for x>0.
        if (sign(h2, cscale+12*g+6*g2) > 0 &&
            sign(h1, 4*pscale+2*cscale*g+12*g2+4*g2*g) > 0)
            return {inward ? RayStatus::FALLS_IN : RayStatus::NORMAL};
        const Real seed = (r3-1) + (r4-r3)/2;
        const auto potential_sign = [&](const Real &x) {
            const Real p = x*(2+x)+p0, pn = abs(x)*(2+abs(x))+pscale;
            const Real xx = x*x;
            return sign(Real(p*p-(xx-g2)*k), pn*pn+(xx+g2)*k);
        };
        const auto exact_sign = [&](const Rational &x) {
            const Rational aa(a), ll(l), ee(e);
            const Rational p = x*(2+x)+(1-aa)*(1-aa)+aa*(2-ll);
            return rational_sign(p*p-(x*x-(1-aa)*(1+aa))*(ee+(ll-aa)*(ll-aa)));
        };
        const auto endpoint_sign = [&](const Real &r, const Real &x) {
            if (isinf(r))
                return 1;
            const int s = potential_sign(x);
            return s != 0 ? s : exact_sign(Rational(r)-1);
        };
        const Real ph = p0+g*(2+g);
        // A certified negative sample above the horizon proves two exterior roots.
        // The rounded roots supply only a sample, without deciding its sign or side.
        if (sign(ph, pscale+g*(2+g)) != 0 && !isnan(seed) && !isinf(seed) &&
            sign(Real(seed-g), abs(seed)+g) > 0) {
            const int s_mid = potential_sign(seed);
            if (s_mid < 0 || (s_mid == 0 && exact_sign(Rational(seed)) < 0)) {
                const int s = endpoint_sign(rs, xs), o = endpoint_sign(ro, xo);
                if (s < 0 || o < 0)
                    return {RayStatus::R_OUT_OF_RANGE};
                if (s > 0 && o > 0 && xs != seed && xo != seed)
                    return turning_path(xs < seed, xo < seed, inward, increasing, decreasing);
            }
        }
        // Bound the quadratic remainder in P(x) about the proposed centre t
        // by its value at g. The resulting parabola can certify P(x)>0 for x>=g.
        if (!isnan(seed) && !isinf(seed)) {
            const Real t = seed > g ? seed : g, tt = t*t;
            const Real positive = (g+2*t)*g + 3*tt + 4*(g+2*t);
            const Real qmin = positive + c2 - 64*eps*(positive+cscale);
            const Real p = t*(2+t)+p0, pn = t*(2+t)+pscale;
            const Real pmin = p*p - (tt-g2)*k - 64*eps*(pn*pn+(tt+g2)*k);
            const Real slope_terms = ((4*t+12)*t)*t;
            const Real slope_max = abs(slope_terms+2*c2*t+4*p0) + 64*eps*(slope_terms+2*cscale*t+4*pscale);
            const Real discriminant = 4*qmin*pmin, slope2 = slope_max*slope_max;
            if (qmin > 0 && pmin > 0 && sign(Real(discriminant-slope2), abs(discriminant)+slope2) > 0)
                return {inward ? RayStatus::FALLS_IN : RayStatus::NORMAL};
        }
    }

    const Rational ar(a), lr(l), er(e), gr = (1-ar)*(1+ar);
    const Rational pa = (1-ar)*(1-ar)+ar*(2-lr), ka = er+(lr-ar)*(lr-ar);
    const Rational sr = isinf(rs) ? Rational(0) : Rational(rs)-1, rr = isinf(ro) ? Rational(0) : Rational(ro)-1;
    if ((!isinf(rs) && (sr <= 0 || sr*sr <= gr)) || (!isinf(ro) && (rr <= 0 || rr*rr <= gr)))
        return {RayStatus::R_OUT_OF_RANGE};
    const Polynomial p{pa*pa+gr*ka, 4*pa, 4+2*pa-ka, 4, 1};
    if (horizon_sign(p, gr) == 0) {
        if (gr != 0)
            return {RayStatus::R_OUT_OF_RANGE};
        // At the extremal horizon pole R(1+x) = x^2(x^2+4x+3-eta).
        if (er <= 3)
            return {inward ? RayStatus::FALLS_IN : RayStatus::NORMAL};
        const auto top = [&](const Rational &x) { return x*(x+4)+3-er; };
        if ((!isinf(rs) && top(sr) < 0) || (!isinf(ro) && top(rr) < 0))
            return {RayStatus::R_OUT_OF_RANGE};
        return turning_path(false, false, inward, increasing, decreasing);
    }
    const auto seq = sturm_sequence(p);
    const int infinity = variations(seq, [](const Polynomial &v) { return rational_sign(v.back()); });
    const int count = variations(seq, [&](const Polynomial &v) { return horizon_sign(v, gr); }) - infinity;
    if (count == 0)
        return {inward ? RayStatus::FALLS_IN : RayStatus::NORMAL};
    const int source = isinf(rs) ? 0 : variations(seq, [&](const Polynomial &v) {
        return rational_sign(polynomial_value(v, sr));
    }) - infinity;
    const int observer = isinf(ro) ? 0 : variations(seq, [&](const Polynomial &v) {
        return rational_sign(polynomial_value(v, rr));
    }) - infinity;
    const int source_sign = isinf(rs) ? 1 : rational_sign(polynomial_value(p, sr));
    const int observer_sign = isinf(ro) ? 1 : rational_sign(polynomial_value(p, rr));
    if (source_sign < 0 || observer_sign < 0)
        return {RayStatus::R_OUT_OF_RANGE};
    if (count == 1) {
        if (source_sign == 0 || observer_sign == 0 || source != observer)
            return {RayStatus::R_OUT_OF_RANGE};
        return {inward ? RayStatus::FALLS_IN : RayStatus::NORMAL};
    }
    const bool source_inner = source == 2 || (source == 1 && source_sign == 0);
    const bool observer_inner = observer == 2 || (observer == 1 && observer_sign == 0);
    return turning_path(source_inner, observer_inner, inward, increasing, decreasing);
}

} // namespace retained
