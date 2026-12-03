#pragma once

#include <cmath>

namespace retained {

struct Twofold {
    double hi, lo;

    Twofold(double value, double tail = 0) : hi(value), lo(tail) {}

    // Knuth TwoSum also covers cancellation and either operand order.
    static Twofold sum(double a, double b) {
        const double s = a + b, v = s - a;
        return {s, (a - (s-v)) + (b-v)};
    }

    friend Twofold operator-(Twofold a) { return {-a.hi, -a.lo}; }

    friend Twofold operator+(Twofold a, Twofold b) {
        const Twofold s = sum(a.hi, b.hi);
        return sum(s.hi, s.lo + (a.lo+b.lo));
    }

    friend Twofold operator-(Twofold a, Twofold b) { return a + (-b); }

    friend Twofold operator*(Twofold a, Twofold b) {
        const double p = a.hi*b.hi;
        return sum(p, std::fma(a.hi,b.hi,-p) + (a.hi*b.lo+a.lo*b.hi));
    }

    friend Twofold operator/(Twofold a, Twofold b) {
        const double q = a.hi/b.hi;
        const Twofold r = a - b*q;
        return sum(q, (r.hi+r.lo)/b.hi);
    }
};

} // namespace retained
