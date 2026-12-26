"""Exact finite checks for Paper 5 v2.0.0. Run with assertions enabled."""

from fractions import Fraction
from itertools import product
from math import gcd


def check_weights():
    for p in (2, 3, 5, 7, 11, 13, 101, 1009):
        for k in range(1, 41):
            counts = [(p - 1) * p**(j - 1) for j in range(1, k)] + [p**k]
            assert 1 + sum(counts) == (p + 1) * p**(k - 1)
            assert sum(Fraction(c, p**(2*j)) for j, c in enumerate(counts, 1)) == Fraction(1, p)
    print("320 exact reverse weights passed")


def check_windows():
    for x in (2, 3, 7, 16, 65, 256, 1024):
        for p in (2, 3, 5, 7, 31):
            conductors = set()
            for f in range(x, 2*x):
                g = f
                while g % p == 0:
                    g //= p
                assert g not in conductors
                conductors.add(g)
        sums = [Fraction(0)] * (2*x)
        for r in range(1, 2*x):
            for f in range(r, 2*x, r):
                sums[f] += Fraction(1, r)
        # 13 < 8*zeta(2) and 3/5 < 1/zeta(2).
        assert 4 * sum(s <= 13 for s in sums[x:]) >= 3*x
        for f in range(x, 2*x):
            phi = sum(gcd(f, j) == 1 for j in range(1, f + 1))
            assert Fraction(phi, f) * sums[f] >= Fraction(3, 5)
    print("35 ordinary conductor windows and divisor bounds passed")


def quadratic_field(p, n):
    """Pairs represent a + b*i with i^2 = n. Count y^2 = x^3 + A*x + B."""
    assert pow(n, (p - 1)//2, p) == p - 1
    elements = list(product(range(p), repeat=2))

    def mul(x, y):
        a, b = x
        c, d = y
        return ((a*c + n*b*d) % p, (a*d + b*c) % p)

    squares = {mul(x, x) for x in elements}
    cubes = [mul(x, mul(x, x)) for x in elements]

    def trace(A, B):
        total = 0
        for x, (a, b) in zip(elements, cubes):
            c, d = mul(A, x)
            rhs = ((a + c + B[0]) % p, (b + d + B[1]) % p)
            if rhs != (0, 0):
                total += 1 if rhs in squares else -1
        return -total

    return elements, mul, trace


def check_frobenius():
    p = 43
    # X^3-3 has no root and X^2+1 is irreducible. Both degrees divide f_v.
    assert pow(3, (p - 1)//3, p) != 1
    _, mul, trace = quadratic_field(p, -1)
    t = (30, 3)
    assert t not in ((0, 0), (p - 1, 0))
    assert mul((12, 1), (31, 3)) == mul((1728, 0), t)
    a2 = trace(mul((3, 0), t), mul((2, 0), t))
    assert a2 == -86
    a6 = a2**3 - 3*p**2*a2
    assert a6 == -2*p**3
    print(f"p=43, residue degree 6, j=12+i, traces {a2} and {a6}")

    zero = (0, 0)
    for p, n, expected in [(5, 2, {-10, -5, 5, 10}), (7, 3, {-14, 0, 14})]:
        elements, _, trace = quadratic_field(p, n)
        values = {trace(zero, t) if p == 5 else trace(t, zero)
                  for t in elements if t != zero}
        assert values == expected
        print(f"F_{p*p} special-j traces {sorted(values)}")


def check_source_fiber():
    p = 19
    assert (1728**2 + 117964800*1728 - 134217728000) % p == 0
    assert pow(-35, 9, p) == 18 and -35 % 8 == 5

    def quotient_j(r):
        # Translate (r,0) on y^2=x^3-x to the origin and take the 2-quotient.
        a, b = 3*r, 3*r*r - 1
        A, B = -2*a, a*a - 4*b
        return Fraction(256*(A*A - 3*B)**3, B*B*(A*A - 4*B))

    values = [quotient_j(r) for r in (0, 1, -1)]
    assert values == [1728, 287496, 287496]
    assert [j % p for j in values] == [18, 7, 7]
    assert (-7*1728) % p == 7

    def target_trace(q):
        t = -7*pow(8, -1, q) % q
        squares = {i*i % q for i in range(q)}
        rhs = [(x**3 + 3*t*x + 2*t) % q for x in range(q)]
        return -sum(1 if z in squares else -1 for z in rhs if z)

    assert [target_trace(q) for q in (5, 11, 19)] == [1, -3, 0]
    print("d=-35, p=19: distinct kernels at +/-1 share target 7")


def check_numerators():
    # Multiplication by a+bi has columns (a,b), (-b,a) over Z.
    a, b = 2, 1
    c, d = 2, -1
    numerator_norm = a*a + b*b
    denominator_norm = c*c + d*d
    assert numerator_norm == denominator_norm == 5
    # The prime (2-i) does not divide (2+i), by evaluation at i=2.
    assert (c + 2*d) % 5 == 0 and (a + 2*b) % 5 != 0
    real = Fraction(a*c + b*d, denominator_norm)
    imag = Fraction(b*c - a*d, denominator_norm)
    field_norm = real**2 + imag**2
    assert field_norm == 1 and field_norm.numerator != numerator_norm
    for u in range(-12, 13):
        for v in range(2, 19):
            if gcd(u, v) == 1:
                for num in (u, u - 1728*v, u*u + 191025*u*v - 121287375*v*v):
                    assert gcd(num, v) == 1
    print("Gaussian numerator ideal norm 5, field norm 1, denominator checks passed")


if __name__ == "__main__":
    check_weights()
    check_windows()
    check_frobenius()
    check_source_fiber()
    check_numerators()
