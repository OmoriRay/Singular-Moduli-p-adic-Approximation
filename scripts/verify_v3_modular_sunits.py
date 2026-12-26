"""Exact finite checks for CM units, projection and truncated orbit averages.

Python 3.11+, standard library. Polynomials are in ascending order.
The class polynomials below are input data. No asymptotic constant is fitted.
"""
from fractions import Fraction as F
from math import comb

CLASS = {
    -3: [0, 1], -4: [-1728, 1], -7: [3375, 1],
    -8: [-8000, 1], -11: [32768, 1],
    -15: [-121287375, 191025, 1],
    -20: [-681472000, -1264000, 1],
    -24: [14670139392, -4834944, 1],
    -35: [-134217728000, 117964800, 1],
    -40: [9103145472000, -425692800, 1],
}
PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)


def mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def power(a, n):
    out = [1]
    for _ in range(n):
        out = mul(out, a)
    return out


def shift(a, b):
    return [sum(c * comb(i, k) * b**(i-k) for i, c in enumerate(a) if i >= k)
            for k in range(len(a))]


def pullback(h, a, b):
    # Product over all roots j of H of (A(t) - j B(t)).
    d = len(h) - 1
    out = [0] * (d * (len(a)-1) + 1)
    for i, c in enumerate(h):
        for k, x in enumerate(mul(power(a, i), power(b, d-i))):
            out[k] += c*x
    return out


def vp(x, p):
    assert x
    if isinstance(x, F):
        return vp(x.numerator, p) - vp(x.denominator, p)
    v = 0
    while x % p == 0:
        x //= p
        v += 1
    return v


def depths(poly, p):
    # Negative slopes of the lower Newton polygon, with multiplicities.
    assert poly[0] and poly[-1]
    hull = []
    for i, c in enumerate(poly):
        if not c:
            continue
        v = vp(c, p)
        while len(hull) >= 2:
            x, y = hull[-2]
            a, b = hull[-1]
            if (b-y)*(i-a) < (v-b)*(a-x):
                break
            hull.pop()
        hull.append((i, v))
    result = []
    for (x, y), (a, b) in zip(hull, hull[1:]):
        result.extend([F(y-b, a-x)] * (a-x))
    assert sum(result) == vp(poly[0], p) - vp(poly[-1], p)
    return result


LAMBDA = ([256*c for c in power([1, -1, 1], 3)], [0, 0, 1, -2, 1])
# t = (eta(tau)/eta(2*tau))^24 on X_0(2).
X02 = (power([256, 1], 3), [0, 0, 1])
MAPS = [
    ("j", ([0, 1], [1]), (0, 1, 1728, -1)),
    ("gamma2", ([0, 0, 0, 1], [1]), (0, 1, 12, -3)),
    ("X0(2)", X02, (-256, 1, 3, 8, 64)),
    ("lambda", LAMBDA, (-1, 2, 3, 5)),
]


def units():
    a, b = LAMBDA
    assert a[0] == a[-1] == 256 and b[0] == 0 and len(b) < len(a)
    # For ANY integral j both t and 1/t satisfy monic equations over
    # Z[1/2,j] by division by 256 and reversal. Every D therefore works.
    checked = 0
    for h in CLASS.values():
        g = pullback(h, a, b)
        assert g[0] == g[-1] == 256**(len(h)-1)
        for p in PRIMES[1:]:
            assert set(depths(g, p)) == {0}
            checked += 1
    assert any(v != 0 for v in depths(pullback(CLASS[-7], a, b), 2))
    print("lambda: universal endpoint identity and", checked, "odd-prime tests PASS")


def cancellation():
    c, b, _ = CLASS[-15]
    disc = b*b - 4*c
    assert disc == 5*85995**2
    # alpha = j1+1. H(alpha) = 1 + j1-j2, although j1-alpha = -1.
    assert 1-disc == -36975700124
    # u=(j-1)/(j+b+1). The two conjugates are reciprocal.
    h = CLASS[-15]
    num, den = shift(h, 1)[0], shift(h, -b-1)[0]
    assert F(num, den) == 1 and vp(num, 11) == 1 and (b+2) % 11
    # Substitute j=(1+(b+1)u)/(1-u) in H, clearing (1-u)^2.
    g = pullback(h, [1, b+1], [1, -1])
    assert depths(g, 11) == [1, -1]
    # For every real principal CM root j, (j-i)/(j+i) has |norm| one.
    # At j=1728 its two 5-adic valuations are opposite and nonzero.
    j = 1728
    q = [j*j+1, -2*(j*j-1), j*j+1]
    assert q[0] == q[-1] and depths(q, 5) == [1, -1]
    # Same J, different branches: t -> 1-t preserves J and inverts
    # (t-3)/(t+2). At J=1728 the two values have opposite 2-adic depths.
    a, b = LAMBDA
    for poly in (a, b):
        assert [(-1)**i * c for i, c in enumerate(shift(poly, 1))] == poly
    fibre = pullback(CLASS[-4], a, b)
    assert shift(fibre, 2)[:2] == shift(fibre, -1)[:2] == [0, 0]
    values = [F(t-3, t+2) for t in (2, -1)]
    assert values[0]*values[1] == 1 and [vp(x, 2) for x in values] == [-2, 2]
    print("Relative factor, rational norm and opposite valuations PASS")


def projection():
    total = truncated = strict = positive = skipped = 0
    for name, (a, b), centers in MAPS:
        checks = 0
        for h in CLASS.values():
            degree = len(h)-1
            g = pullback(h, a, b)
            for alpha in centers:
                den = shift(b, alpha)[0]
                beta = F(shift(a, alpha)[0], den)
                hj, gu = shift(h, beta), shift(g, alpha)
                assert gu[0] == den**degree * hj[0]
                if not hj[0]:
                    skipped += 1  # Entire diagonal D is set aside.
                    continue
                for p in PRIMES:
                    jvals = depths(hj, p)
                    uvals = depths(gu, p)
                    full = sum(max(0, v) for v in jvals)
                    mass = sum(max(0, v) for v in uvals)
                    # The constant coefficient minus the Gauss valuation
                    # gives the positive mass, even at primes of bad reduction.
                    gauss = min(vp(c, p) for c in gu if c)
                    assert mass == vp(gu[0], p) - gauss
                    assert mass <= degree*vp(den, p) + full
                    # When A has unit leading coefficient, each fibre is
                    # integral. At good den the positive masses then agree.
                    if vp(a[-1], p) == vp(den, p) == 0:
                        assert mass == full and min(uvals) >= 0
                    # Theorem E, after multiplying by h/log p. For a
                    # quadratic H, H'(z)^2 = disc(H) for either anchor.
                    if beta.denominator % p:
                        assert full == vp(hj[0], p)
                        rest = full - max(jvals)
                        anchor = F(vp(h[1]**2 - 4*h[0], p), 2) if degree == 2 else 0
                        assert 0 <= rest <= anchor
                        truncated += 1
                        strict += rest < anchor
                        positive += rest > 0
                    else:
                        assert full == 0
                    checks += 1
        total += checks
        print(name, "projection:", checks, "local tests PASS")
    assert (total, truncated, positive, strict, skipped) == (2430, 2400, 116, 267, 8)
    print("Theorem E deletion:", truncated, "tests,", positive, "positive,",
          strict, "strict;", skipped, "diagonal fibres excluded PASS")


if __name__ == "__main__":
    units()
    cancellation()
    projection()
    print("Modular S-unit checks PASS")
