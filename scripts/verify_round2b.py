"""Exact local checks for Theorem C and the positive-level descent in Theorem E, using only the standard library."""

from fractions import Fraction as F
from itertools import combinations
from math import gcd

from verify_cm_separation import DS, differences, factors, hilbert, j_series, valuations, vp


def check_local_counts():
    # Primitive form counts for q^j. Compare with (1-T^2) times the
    # local generating series for all invertible integral ideals.
    checks = 0
    for d in (-3, -4, -7, -8, -11, -15):
        for q in (2, 3, 5, 7):
            if q == 2:
                chi = 0 if d % 2 == 0 else (1 if d % 8 == 1 else -1)
            else:
                chi = pow(d, (q-1)//2, q)
                if chi == q-1:
                    chi = -1
            for e in range(3):
                D = d*q**(2*e)
                counts = []
                for j in range(6):
                    a = q**j
                    if j < 2*e:
                        ideals = q**(j//2) if j % 2 == 0 else 0
                    else:
                        index = (q-chi)*q**(e-1) if e else 1
                        ideals = index*sum(chi**i for i in range(j-2*e+1))
                    counts.append(ideals)
                    expected = ideals - (counts[j-2] if j >= 2 else 0)
                    actual = 0
                    for b in range(2*a):
                        c, rem = divmod(b*b-D, 4*a)
                        if not rem and gcd(a, b, c) == 1:
                            actual += 1
                    assert expected == actual, (d, q, e, j, expected, actual)
                    checks += 1
    print(f"Primitive ideal local factors passed for {checks} cases")


def check_separation(polys):
    pairs = 0
    for d, poly in polys.items():
        if len(poly) == 3:
            _, b, c = poly
            for p, exponent in factors(b*b - 4*c):
                assert p**exponent <= abs(d)**12, (d, p)
                assert p**exponent <= (4*d*d)**6, (d, p)
            pairs += 1
    for d, e in combinations(polys, 2):
        diff = differences(polys[d], polys[e])
        for p, exponent in factors(diff[0]):
            values = valuations(diff, p)
            assert sum(values) == exponent
            depth = max(values)
            assert p**depth.numerator <= (d*e)**(4*depth.denominator), (d, e, p)
            assert p**depth.numerator <= (4*d*e)**(3*depth.denominator), (d, e, p)
        pairs += len(diff) - 1
    print(f"Theorem C bounds passed for {pairs} pairs")


def phi2_other_roots(j):
    # At j = 8000 (D = -8), one horizontal 2-isogeny gives j itself.
    b = 1488*j - j*j - 162000
    c = 1488*j*j + 40773375*j + 8748000000
    d = j**3 - 162000*j*j + 8748000000*j - 157464000000000
    u, w = b + j, c + j*(b + j)
    assert d + j*w == 0
    return (1, u, w)


def distance(poly, center, p):
    depths = valuations(differences(poly, (1, -center)), p)
    assert len(set(depths)) == 1
    return depths[0]


def check_tower(poly, d, p, k, delta, base_j, units):
    # Base class number 1. All endpoints are in the same F_p residue disc.
    ramified = d % p == 0
    degree = len(poly) - 1
    assert units*degree == (p if ramified else p + 1)*p**(k-1)
    assert degree in (1, 2)

    def katz(level):
        return (F(1, 2) if ramified else F(p, p+1)) / p**level

    shell = delta*katz(k)
    assert distance(poly, base_j, p) == shell
    pair = F(vp(poly[1]**2 - 4*poly[2], p), 2) if degree == 2 else F(0)
    if degree == 2:
        assert pair >= shell
    # On the forward side a ramified horizontal first edge contributes
    # p^(k-1) additional roots at level k-1.
    forward = units*pair + (p**(k-1)*shell if ramified else 0)
    reverse = sum((p**j if j == k else (p-1)*p**(j-1))*delta*katz(2*j)
                  for j in range(1, k+1))
    source = F(2, 3)*distance(poly, 0, p) + F(1, 2)*distance(poly, 1728, p)
    if base_j == 0:
        target = F(3, 2)*vp(1728, p) - vp(27, p)
    elif base_j == 1728:
        target = F(4, 3)*vp(1728, p) - vp(4, p)
    else:
        target = F(2, 3)*vp(base_j, p) + F(1, 2)*vp(base_j-1728, p)
    # Numerical consistency check with the canonical differential valuation
    # sum_s (1-lambda_s). Only 0 <= v(a) <= k is used in the proof.
    va = sum(1-katz(s) for s in range(1, k+1))
    lead = target - units*source + units*(2*va - k)
    assert forward == lead + reverse, (d, p, k, forward, lead, reverse)
    print(f"D={d*p**(2*k)}, p={p}, k={k}, shell={shell}, "
          f"derivative={pair}, leading={lead}, product={forward}")


def main():
    check_local_counts()
    series = j_series(200)
    polys = {d: hilbert(d, series) for d in DS + (-48, -64, -75, -112)}
    polys[-32] = phi2_other_roots(8000)
    assert polys[-32] == (1, -52250000, 12167000000)
    assert polys[-48] == (1, -2835810000, 6549518250000)
    assert polys[-64] == (1, -82226316240, -7367066619912)
    assert polys[-75] == (1, 654403829760, 5209253090426880)
    assert polys[-112] == (1, -274917323970000, 1337635747140890625)
    check_separation(polys)
    for d, p, k, delta, base_j, units in (
        (-3, 2, 1, 12, 0, 3), (-3, 2, 2, 12, 0, 3),
        (-4, 2, 1, 12, 1728, 2), (-4, 2, 2, 12, 1728, 2),
        (-8, 2, 1, 12, 8000, 1), (-4, 3, 1, 6, 1728, 2),
        (-3, 5, 1, 3, 0, 3),
    ):
        check_tower(polys[d*p**(2*k)], d, p, k, delta, base_j, units)
    # Split ordinary example with two roots over the same residue class.
    _, b, c = polys[-112]
    assert distance(polys[-112], -3375, 2) == F(1, 2)
    assert vp(b*b - 4*c, 2) == 2
    print("Ordinary D=-112 check passed")


if __name__ == "__main__":
    main()
