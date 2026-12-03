# /// script
# requires-python = ">=3.11"
# dependencies = ["mpmath==1.4.1"]
# ///
"""Reference radial integrals for tests/RadialTest.cpp, written to tests/RadialReference.h.

Rows: scripts/radial_rows.tsv, the retained-quadratic qualification (src/IIntegralQ.h;
DaidalosWiki records, .scratch/2026-12-02-kerr-p2p/astra-ii-iii/inputs.tsv), followed by radial regressions.
EXTRA adds the earlier fixtures and the two port-review witnesses. Columns: id, name, kind, three inputs, chart
sign, r_s, r_o, nu (1 outward, -1 turning at r4, -2 capture, -3 monotone inward in Ia, 2 turning at r3).
For nu = ±4 the chart sign column gives a radius witnessing a forbidden interval.
The kinds (physical() below, as astra's input.jl):

    lambda  a, lambda, eta (exact rationals or decimals)        q       a, lambda, q; eta = q^2
    gap     as q, r_s = r_+ + 2^-k                              qP      a, lambda, q, r_s, r_o rounded to P bits
    chart   a, r_c, log10|d| and the sign column: ForwardRayTracingParams::rc_d_to_lambda_q's map, exactly
    sphere  a, r_c, eta shift from the spherical orbit at r_c    cusp    a = sqrt(1 - (1 - r_c)^3), r_c = p/q, shift 2^-k

For each row (M = 1) the moments I_r = int dr / sqrt(R), I_phi = int a (2 r - a lambda) / (Delta sqrt(R)) dr and
I_t = int (r^2 + 2 r (r^2 + a^2 - a lambda) / Delta) / sqrt(R) dr from r_s to r_o (signed), R = (r^2 + a^2 -
a lambda)^2 - Delta (eta + (lambda - a)^2), Delta = r^2 - 2 r + a^2, by Gauss-Legendre quadrature of these integrands
(not of any closed form) on geometric panels resolving the horizon and the closest turning points. The infinite
tail uses u = 1/r, and reflected legs use r = r4 + v^2 or r = r3 - v^2.
Panels are refined until orders 96 and 144 at 260 digits agree to 1e-110 relatively.

kappa[i][x] = |x dI_i/dx| / |I_i| for x = a, lambda, eta, r_s, r_o: |r_s f(r_s)| and |r_o f(r_o)| for the endpoints,
|x int df/dx dr| for the parameters, the derivative under the integral (for a turning ray, a central difference of step
2^-160 in each parameter, which moves the turn too). The test's tolerance is 64 max(1, kappa_i) eps(Real) |I_ref|,
kappa_i the sum of the terms of the inputs that reach the code rounded: kappa eps bounds the effect of that rounding,
and 64 the evaluation's own (the route targets eps / 64 in each Carlson series and makes a few dozen roundings in its
arguments and assembly). A row whose path meets R < 0, or with an endpoint at r_+, has no reference.

Run from the repository root: uv run --script scripts/radial_reference.py [-j N]
"""
import pathlib
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal, getcontext
from fractions import Fraction

import mpmath as mp

DPS = 260
ORDERS = (96, 144)
mp.mp.dps = DPS  # also in the parent process, which unpickles the workers' results at its own precision
ROOT = pathlib.Path(__file__).resolve().parents[1]
EXTRA = [  # the earlier fixture's rows not among the qualification rows
    ["region II witness, inward (no turning point)", "lambda", "99/100", "1619/900", "5120000081/8100000000", "0", "2", "1000", "-2"],
    ["region II witness to infinity", "lambda", "99/100", "1619/900", "5120000081/8100000000", "0", "2", "inf", "1"],
    # the 2026-12-02 review of the port: a near-extremal region-III ray whose uncentred resolvent bracket missed the
    # centred root (a = 1 - 2^-53, eta = 3 + 2^-51), and a source 2^-106 / (2 g) outside r_+ whose rounded gap is zero
    ["near-extremal resolvent, a = 1 - 2^-53, eta = 3 + 2^-51", "lambda",
     "0.99999999999999988897769753748434595763683319091796875", "2",
     "3.000000000000000444089209850062616169452667236328125", "0", "5/4", "3", "1"],
    ["outer-horizon gap below the rounding, r_s = 1 + 2^-26", "q",
     "0.99999999999999988897769753748434595763683319091796875", "1", "1/2", "0", "1.00000001490116119384765625", "2",
     "1"],
]
getcontext().prec = 2000


def rows():
    rs = [line.rstrip("\n").split("\t")[1:] for line in open(ROOT / "scripts" / "radial_rows.tsv") if line.strip()]
    return rs + EXTRA


def number(s):
    if s == "inf":
        return mp.inf
    t = s.split("/")
    return mp.mpf(t[0]) if len(t) == 1 else mp.mpf(int(t[0])) / int(t[1])


def exact(x):
    """The exact decimal of a binary number."""
    m, e = mp.mpf(x).man_exp
    fr = Fraction(int(m) * 2 ** int(e)) if e >= 0 else Fraction(int(m), 2 ** int(-e))
    k = fr.denominator.bit_length() - 1
    assert fr.denominator == 1 << k
    return str((Decimal(fr.numerator) * Decimal(5) ** k).scaleb(-k)) if k else str(fr.numerator)


def digits(x):
    return mp.nstr(x, 150, min_fixed=-mp.inf, max_fixed=mp.inf)


def physical(row):
    """(a, lambda, eta, r_s, r_o) at the working precision, and the strings the test parses: (a, lambda, x, q_given,
    r_s, r_o), x = q (rounded once to Real) or eta (the test takes q = sqrt(eta))."""
    name, kind, s1, s2, s3, sign, srs, sro, _ = row
    if kind.startswith("q") and len(kind) > 1:  # an archived review input, P bits
        with mp.workprec(int(kind[1:])):
            a, l, q, rs, ro = (number(x) for x in (s1, s2, s3, srs, sro))
        strs = (exact(a), exact(l), exact(q), True, exact(rs) if mp.isfinite(rs) else "inf", exact(ro) if mp.isfinite(ro) else "inf")
        return (a, l, q * q, rs, ro), strs
    a, b, c = number(s1), number(s2), number(s3)
    strs = [s1, s2, s3, kind != "lambda", srs, sro]
    if kind == "cusp":
        rc = a / b
        a = mp.sqrt(1 - (1 - rc) ** 3)
        l = a + rc * (2 * a ** 2 + (rc - 3) * rc) / (a * (1 - rc))
        e = rc ** 3 * (4 * a ** 2 - (rc - 3) ** 2 * rc) / (a ** 2 * (rc - 1) ** 2) + (0 if c == 0 else mp.mpf(2) ** -int(c))
        strs[:3] = digits(a), digits(l), digits(mp.sqrt(e))
    elif kind in ("chart", "sphere"):
        lc = a + b * (2 * a ** 2 + (b - 3) * b) / (a * (1 - b))
        ec = b ** 3 * (4 * a ** 2 - (b - 3) ** 2 * b) / (a ** 2 * (b - 1) ** 2)
        if kind == "sphere":
            l, e = lc, ec + c
        else:
            n = mp.sqrt((b - 3) ** 2 / (a * (b - 1)) ** 2 + ec / b ** 4)
            d = int(sign) * mp.mpf(10) ** c
            l = lc + d * (3 - b) / (a * (b - 1) * n)
            e = (mp.sqrt(ec) * (1 + d / (b ** 2 * n))) ** 2
        strs[1:3] = digits(l), digits(mp.sqrt(e))
    else:
        l = b
        e = c * c if kind in ("q", "gap") else c
    h = 1 + mp.sqrt((1 - a) * (1 + a))
    rs = h if srs == "rp" else h + mp.mpf(2) ** -int(srs) if kind == "gap" else number(srs)
    ro = h if sro == "rp" else number(sro)
    if kind == "gap":
        strs[4] = digits(rs)
    return (a, l, e, rs, ro), tuple(strs)


def metric(a, l, e, r):
    gap = (1 - a) * (1 + a)
    dl = (r - 1) ** 2 - gap
    f = (r - 1) * (r + 1) + (1 - a) ** 2 + a * (2 - l)
    k = e + (l - a) ** 2
    return f * f - dl * k, (2 * f * (2 * a - l) - 2 * a * k + 2 * dl * (l - a), -2 * a * f - 2 * dl * (l - a), -dl), f, dl


def weights(a, l, r):
    f = (r - 1) * (r + 1) + (1 - a) ** 2 + a * (2 - l)
    d = (r - 1) ** 2 - (1 - a) * (1 + a)
    return (mp.mpf(1), a * (2 * r - a * l) / d, r * r + 2 * r * f / d), d


def dweights(a, l, r, w, d):
    """d w / d(a, lambda, eta) at fixed r."""
    return ((0, (2 * r - 2 * a * l - 2 * a * w[1]) / d, 2 * r * (2 * a - l) / d - 2 * a * (w[2] - r * r) / d),
            (0, -a * a / d, -2 * r * a / d), (0, 0, 0))


def turnroot(a, l, e, start):
    """Bracket the turn with a negative sample between the two outer roots."""
    A = a * a - l * l - e
    B = 2 * (e + (l - a) ** 2)
    lo, hi = mp.sqrt(-A / 6), mp.sqrt(-A) + 1
    for _ in range(mp.mp.prec + 6):
        forbidden = (lo + hi) / 2
        if metric(a, l, e, forbidden)[0] < 0:
            break
        if 4 * forbidden ** 3 + 2 * A * forbidden + B < 0:
            lo = forbidden
        else:
            hi = forbidden
    else:
        raise ArithmeticError("could not bracket the outer potential minimum")
    allowed = start
    for _ in range(mp.mp.prec + 6):
        m = (allowed + forbidden) / 2
        if m in (allowed, forbidden):
            break
        if metric(a, l, e, m)[0] > 0:
            allowed = m
        else:
            forbidden = m
    t = (allowed + forbidden) / 2
    assert abs(metric(a, l, e, t)[0]) < 128 * mp.eps * t ** 4
    return t


def legendre_pair(n, x):
    """(P_n(x), P_{n-1}(x)) by the three-term recurrence, stable on [-1, 1]."""
    p0, p1 = mp.mpf(1), x
    for k in range(1, n):
        p0, p1 = p1, ((2 * k + 1) * x * p1 - k * p0) / (k + 1)
    return p1, p0


def checked_rule(n):
    """mpmath's Gauss-Legendre rule (Golub-Welsch, a tridiagonal eigenproblem) with the residual of its defining
    equations, P_n(x_i) = 0 and w_i = 2 / ((1 - x_i^2) P_n'(x_i)^2), each within 10 n^2 u of its scale."""
    xs, ws = mp.gauss_quadrature(n, "legendre")
    tol = 10 * n * n * mp.eps / 2
    assert len(xs) == len(ws) == n
    for x, w in zip(xs, ws):
        p, q = legendre_pair(n, x)
        dp = n * (x * p - q) / (x * x - 1)
        if not (abs(p) <= tol * abs(dp) and abs(w - 2 / ((1 - x * x) * dp * dp)) <= tol * w):
            raise ArithmeticError("Gauss-Legendre node %s, weight %s: residual over %s" % (mp.nstr(x, 20), mp.nstr(w, 20), mp.nstr(tol, 3)))
    if not abs(mp.fsum(ws) - 2) <= 2 * tol:
        raise ArithmeticError("Gauss-Legendre weights do not sum to 2")
    return xs, ws


def integrate(inp, nu, rule, calcder=True, refinement=1):
    a, l, e, s, o = inp
    hp = 1 + mp.sqrt((1 - a) * (1 + a))
    inner_turn = nu == 2
    if s == o and not inner_turn:  # exact zeros, tolerance zero
        return [mp.mpf(0)] * 3, [[mp.mpf(0)] * 5 for _ in range(3)]
    if o < s and not inner_turn:
        v, k = integrate((a, l, e, o, s), nu, rule, calcder, refinement)
        return (v if nu == -3 else [-x for x in v]), [kk[:3] + [kk[4], kk[3]] for kk in k]
    v = [mp.mpf(0)] * 3
    der = [[mp.mpf(0)] * 3 for _ in range(3)]
    xs, ws = rule
    inf, turn = mp.isinf(o), nu == -1 or inner_turn
    side = -1 if inner_turn else 1
    t = turnroot(a, l, e, max(s, o) if inner_turn else s) if turn else mp.mpf(0)
    A, B = a * a - l * l - e, 2 * (e + (l - a) ** 2)

    def sample(r, jac, tv):
        R, gr, _, _ = metric(a, l, e, r)
        if tv is not None:  # R(t + side * v^2) / v^2 from the quartic's coefficients
            q = side * tv * tv
            fac = jac * 2 / mp.sqrt(side * (4 * t ** 3 + 2 * A * t + B + q * (6 * t * t + A + q * (4 * t + q))))
        else:
            assert R > 0, "inadmissible reference"
            fac = jac / mp.sqrt(R)
        w, d = weights(a, l, r)
        for i in range(3):
            if not (inf and i == 2):
                v[i] += fac * w[i]
        if calcder and not turn:
            dw = dweights(a, l, r, w, d)
            for j in range(3):
                b = -gr[j] / (2 * R)
                for i in range(3):
                    if not (inf and i == 2):
                        der[i][j] += fac * (dw[j][i] + w[i] * b)

    legs = ((s, t), (o, t)) if inner_turn else ((t, s), (t, o)) if turn else ((s, o),)
    for low, high in legs:
        tail = mp.isinf(high)
        stop = max(mp.mpf(16), 2 * low) if tail else high
        if turn:
            end = t - low if inner_turn else stop - t
            scale = abs(4 * t ** 3 + 2 * A * t + B) / (6 * t * t + abs(A))
            edge = mp.mpf(0)
            while edge < end:
                # Resolve the variation from the nearby root as well as the horizon pole.
                width = min(max(edge, scale), (t + side * edge - hp) / 2) / refinement
                en = min(end, edge + width)
                assert en > edge
                left, right = mp.sqrt(edge), mp.sqrt(en)
                half = (right - left) / 2
                for x, w in zip(xs, ws):
                    q = left + half * (1 + x)
                    sample(t + side * q * q, w * half, q)
                edge = en
        else:
            midpoint = (low + stop) / 2
            for edge, direction in ((low, 1), (stop, -1)):
                while direction * (midpoint - edge) > 0:
                    R, _, _, _ = metric(a, l, e, edge)
                    slope = 4 * edge ** 3 + 2 * A * edge + B
                    width = (edge - hp) / 2
                    if slope:
                        width = min(width, abs(R / slope))
                    half = min(width / refinement, abs(midpoint - edge)) / 2
                    assert half > 0
                    for x, w in zip(xs, ws):
                        sample(edge + direction * half * (1 + x), w * half, None)
                    edge += 2 * direction * half
        if tail:
            for x, w in zip(xs, ws):
                u = (1 + x) / (2 * stop)
                sample(1 / u, w / (2 * stop * u * u), None)
    if turn and calcder:  # a central difference moves the turn and both legs
        h = mp.mpf(2) ** -160
        for j in range(3):
            xp, xm = list(inp), list(inp)
            xp[j] *= 1 + h
            xm[j] *= 1 - h
            # At extremal spin the derivative is taken from inside the physical domain.
            one_sided = j == 0 and abs(a) == 1
            vp = v if one_sided else integrate(tuple(xp), nu, rule, False, refinement)[0]
            vm, _ = integrate(tuple(xm), nu, rule, False, refinement)
            for i in range(3):
                der[i][j] = (vp[i] - vm[i]) / ((1 if one_sided else 2) * h * inp[j])
    k = [[mp.mpf(0)] * 5 for _ in range(3)]
    if calcder:
        for i in range(3):
            if inf and i == 2:
                continue
            k[i] = [abs(inp[j] * der[i][j]) for j in range(3)] + [abs(s * weights(a, l, s)[0][i] / mp.sqrt(metric(a, l, e, s)[0])),
                    mp.mpf(0) if inf else abs(o * weights(a, l, o)[0][i] / mp.sqrt(metric(a, l, e, o)[0]))]
            k[i] = [x / abs(v[i]) for x in k[i]]
    if inf:
        v[2] = mp.inf
    return v, k


def forbidden(inp):
    a, l, e, s, o = inp
    hi = 2 * s if mp.isinf(o) else o
    return any(metric(a, l, e, r)[0] < 0 for r in (s, hi, (s + hi) / 2))


def reference(job):
    i, row = job
    mp.mp.dps = DPS
    rules = [checked_rule(n) for n in ORDERS]
    inp, strs = physical(row)
    nu = int(row[8])
    a, _, _, rs, ro = inp
    h = 1 + mp.sqrt((1 - a) * (1 + a))
    status = "NORMAL"
    if abs(nu) == 4:
        r = number(row[5])
        assert min(rs, ro) < r < max(rs, ro) and metric(*inp[:3], r)[0] < 0, row[0]
        return i, row, strs, None, None, None, "R_OUT_OF_RANGE"

    if nu == -2:
        status = "FALLS_IN"
    if row[6] == "rp" or row[7] == "rp" or (nu != -2 and forbidden(inp)) or rs <= h or ro <= h:
        return i, row, strs, None, None, None, status
    if nu == -2:
        return i, row, strs, None, None, None, status
    for refinement in (1, 2, 4, 8):
        v0, _ = integrate(inp, nu, rules[0], False, refinement)
        v, k = integrate(inp, nu, rules[1], True, refinement)
        delta = max((abs((x - y) / x) for x, y in zip(v, v0) if mp.isfinite(x) and x != 0), default=mp.mpf(0))
        if delta < mp.mpf("1e-110"):
            return i, row, strs, v, k, delta, status
    raise ArithmeticError((i, row[0], delta))


def main():
    jobs = int(sys.argv[sys.argv.index("-j") + 1]) if "-j" in sys.argv else 1
    rs = rows()
    with ProcessPoolExecutor(jobs) as ex:
        res = sorted(ex.map(reference, enumerate(rs)), key=lambda x: x[0])
    lines = []
    for i, row, strs, v, k, delta, status in res:
        a, l, x, qg, srs, sro = strs
        nu = "Sign::POSITIVE" if int(row[8]) > 0 else "Sign::NEGATIVE"
        if v is None:
            vals, kap = '"nan", "nan", "nan"', "{}"
            if status == "NORMAL":
                status = "R_OUT_OF_RANGE"  # an endpoint at r_+ or R < 0 on the path: no integral
        else:
            vals = ", ".join('"%s"' % ("nan" if not mp.isfinite(y) else mp.nstr(y, 90)) for y in v)
            kap = "{%s}" % ", ".join("{%s}" % ", ".join(mp.nstr(x, 4) for x in kk) for kk in k)
            worst = max(sum(kk) for kk, y in zip(k, v) if mp.isfinite(y))
            print(i, row[0], "kappa", mp.nstr(worst, 4), "refinement", mp.nstr(delta, 3), file=sys.stderr)
        lines.append('    {"%s", "%s", "%s", "%s", %s, "%s", "%s", %s, RayStatus::%s,\n     {%s},\n     %s},'
                     % (row[0].replace('"', "'"), a, l, x, "true" if qg else "false", srs, sro, nu, status, vals, kap))
    head = ROOT / "tests" / "RadialReference.h"
    head.write_text("""// Generated by scripts/radial_reference.py; do not edit.
// (I_r, I_phi, I_t) by Gauss-Legendre quadrature of the defining integrands at 260 digits (orders 96, 144 agree to 1e-110).
// kappa[i]: |x dI_i/dx| / |I_i| for x = a, lambda, eta, r_s, r_o.
#pragma once

#include "Common.h"

struct RadialReference {
    const char *name;
    const char *a, *lambda, *x;  // x is q (q_given) or eta (q = sqrt(eta)); "p/q" is one division, a decimal one rounding
    bool q_given;
    const char *r_s, *r_o;       // "rp": the computed outer horizon 1 + sqrt(1 - a^2); "inf"
    Sign nu_r;
    RayStatus status;            // R_OUT_OF_RANGE with an "rp" endpoint: either a refusal or finite NORMAL values
    const char *integrals[3];    // "nan": divergent (I_t to infinity) or no integral
    double kappa[3][5];          // |x dI_i/dx| / |I_i| for x = a, lambda, eta, r_s, r_o; zero without a reference
};

inline const RadialReference RADIAL_REFERENCE[] = {
""" + "\n".join(lines) + "\n};\n")
    print("wrote", head, len(lines), "rows", file=sys.stderr)


if __name__ == "__main__":
    main()
