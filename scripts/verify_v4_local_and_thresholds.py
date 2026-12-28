"""v4 finite arithmetic tests, Python 3.10+ standard library.

Rebuild class polynomials from q-series. No PARI, database or project imports.
Arithmetic samples cannot prove asymptotic or transcendence statements.
"""
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial, gcd, isqrt, log, pi, prod, sqrt

# Fixed-point complex balls with outward rounding.
SCALE = 10**520
TERMS = 420
# A ball (x,y,r) means |Re(z)*SCALE-x| + |Im(z)*SCALE-y| <= r.
def add(u, v):
    return u[0]+v[0], u[1]+v[1], u[2]+v[2]


def times(u, n):
    return u[0]*n, u[1]*n, u[2]*abs(n)


def divide(u, n):
    return u[0]//n, u[1]//n, u[2]//n+3


def mul(u, v):
    x, y, r = u
    a, b, s = v
    e = (abs(x)+abs(y)+r)*s + (abs(a)+abs(b))*r
    return (x*a-y*b)//SCALE, (x*b+y*a)//SCALE, e//SCALE+3


def atan_inv(n):
    a, k, val = n, 0, 0
    while a <= SCALE:
        val += (-1)**k * (SCALE//((2*k+1)*a))
        a *= n*n
        k += 1
    return val, 0, k+1


PI = add(times(atan_inv(5), 16), times(atan_inv(239), -4))
ONE = (SCALE, 0, 0)


def exp_ball(z):
    w = divide(z, 1024)
    assert 4*(abs(w[0])+abs(w[1])+w[2]) <= SCALE
    t = ONE
    for k in range(300, 0, -1):
        t = add(ONE, divide(mul(t, w), k))
    assert 2*SCALE < 4**301*factorial(301)
    t = add(t, (0, 0, 1))
    for _ in range(10):
        t = mul(t, t)
    return t


def convolution(a, b):
    return [sum(a[k]*b[i-k] for k in range(i+1)) for i in range(len(a))]


def j_series():
    # q*j(q) = E4(q)^3 / prod(1-q^n)^24
    n = TERMS+2
    e4, sigma = [1]+[0]*(n-1), [0]*n
    for k in range(1, n):
        for i in range(k, n, k):
            e4[i] += 240*k**3
            sigma[i] += k
    delta, coeff = [1], convolution(e4, convolution(e4, e4))
    for i in range(1, n):
        val = -24*sum(sigma[k]*delta[i-k] for k in range(1, i+1))
        assert val % i == 0
        delta.append(val//i)
        coeff[i] -= sum(delta[k]*coeff[i-k] for k in range(1, i+1))
    assert coeff[:4] == [1, 744, 196884, 21493760]
    return coeff[1:]


SERIES = j_series()


def j_ball(D, a, b):
    w = (-isqrt(-D*SCALE*SCALE), -b*SCALE, 1)
    z = divide(mul(PI, w), a)
    q = exp_ball(z)
    # On |q|=1/10, |q*j(q)|<10^12 by E4 and the Euler product.
    # On |q|<1/200 the tail after q^TERMS has l1 norm <1/SCALE.
    assert 200*(isqrt(q[0]**2+q[1]**2)+1+q[2]) < SCALE
    assert 4*10**13*SCALE < 20**(TERMS+1)
    v = (0, 0, 0)
    for c in reversed(SERIES):
        x, y, r = mul(v, q)
        v = x+c*SCALE, y, r
    return add(add(v, exp_ball(times(z, -1))), (0, 0, 1))


def forms(D):
    for a in range(1, isqrt(-D//3)+1):
        for b in range(-a, a+1):
            c, rem = divmod(b*b-D, 4*a)
            if rem or gcd(a, b, c) != 1 or c < a:
                continue
            if b >= 0 or abs(b) < a < c:
                yield a, b


def integer(u):
    x, y, r = u
    n = (x+SCALE//2)//SCALE
    assert abs(y)+abs(x-n*SCALE) <= r and 2*r < SCALE
    return n


@cache
def H(D):
    """Coefficients in increasing order. Certify every rounding."""
    c = [ONE]
    for a, b in forms(D):
        root = times(j_ball(D, a, b), -1)
        c = [add(x, y) for x, y in zip([(0, 0, 0)] + c,
                                       [mul(t, root) for t in c] + [(0, 0, 0)])]
    assert len(c) > 1
    return tuple(map(integer, c))


def val(n, p):
    if not n:
        return float("inf")
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def evaluate(c, t):
    z = 0
    for a in reversed(c):
        z = t*z + a
    return z


def shift(c, t):
    return tuple(sum(a*comb(i, j)*t**(i-j) for i, a in enumerate(c) if i >= j)
                 for j in range(len(c)))


def rational_roots(c, p, digits=18):
    """Separate all Z_p roots by removing content on each residue ball."""
    def visit(b, x, step):
        for i in range(p):
            if evaluate(b, i) % p:
                continue
            d = shift(b, i)
            if d[1] % p:
                r, modulus = i, p
                while modulus*step < p**digits:
                    r = (r - evaluate(b, r)*pow(d[1], -1, p)) % (modulus*p)
                    modulus *= p
                yield (x+step*r) % p**digits
            else:
                child = [a*p**j for j, a in enumerate(d)]
                content = gcd(*child)
                assert content and step < p**100
                yield from visit([a//content for a in child], x+step*i, step*p)
    roots = list(visit(c, 0, 1))
    assert all(evaluate(c, r) % p**digits == 0 for r in roots)
    return roots


def chi(d, p):
    if d % p == 0:
        return 0
    if p == 2:
        return 1 if d % 8 in (1, 7) else -1
    return 1 if pow(d, (p-1)//2, p) == 1 else -1


def prime_divisors(n):
    for p in range(2, isqrt(n)+1):
        if p*p > n:
            break
        if n % p == 0:
            yield p
            while n % p == 0:
                n //= p
    if n > 1:
        yield n


def field(D):
    for f in range(isqrt(-D//3), 0, -1):
        d, r = divmod(D, f*f)
        if not r and d % 4 in (0, 1):
            return d, f


def units(D):
    return {-3: 3, -4: 2}.get(D, 1)


def local(D, p):
    d, f = field(D)
    k, symbol = val(f, p), chi(d, p)
    D0 = D//p**(2*k)
    I = Fraction((p-symbol)*p**(k-1), units(D0)) if k else Fraction(1)
    assert I.denominator == 1
    r = 1
    if not symbol:
        principal = False
        for b in range(1, isqrt(4*p//-D0)+1):
            a2 = 4*p+D0*b*b
            principal |= isqrt(a2)**2 == a2 and (isqrt(a2)-D0*b) % 2 == 0
        r = 1 if principal else 2
    if symbol == 1:
        # Test the split cases below only at b-layer class number one.
        assert len(list(forms(D0))) == 1
    return int(I), r, k, symbol


def degree_checks(samples):
    count = wild = eisenstein = 0
    assert H(-15) == (-121287375, 191025, 1)
    assert H(-3) == (0, 1) and H(-4) == (-1728, 1)
    for D in samples:
        h = len(H(D))-1
        d, f = field(D)
        ratio = Fraction(f*units(D), units(d))
        for q in prime_divisors(f):
            ratio *= Fraction(q-chi(d, q), q)
        assert h == len(list(forms(d)))*ratio
        for p in (2, 3, 5, 7, 11, 13, 17, 19):
            D0 = D//p**(2*val(f, p))
            if chi(d, p) == 1 and len(list(forms(D0))) != 1:
                continue
            I, r, k, symbol = local(D, p)
            m = I*r
            assert h == I*len(list(forms(D0))) and h % m == 0
            roots = rational_roots(H(D), p)
            if m > 1:
                assert not roots
            if symbol == 1 and m == 1:
                assert len(roots) == h
            if symbol == -1 and roots:
                assert all(chi(-p, q) == 1 for q in prime_divisors(-D)
                           if q not in (2, p))
                assert len(roots) == gcd(h, 2) or h % 4 == 0
            if symbol != 1 and k:
                assert 3*I >= p**k
                wild += int(p in (2, 3))
            if symbol == 0 and -D0 > 4*p:
                assert r == 2
                factors = [q for q in prime_divisors(-D) if q not in (p, 2)]
                if any(chi(-1, q) < 0 for q in factors) and any(
                        chi(-p, q) < 0 for q in factors):
                    assert h % (4*I) == 0
            # Independent irreducibility witness: one Newton segment of
            # reduced slope denominator h after an integral translation.
            if h > 1:
                for x in range(p):
                    if evaluate(H(D), x) % p:
                        continue
                    c = shift(H(D), x)
                    s = val(c[0], p)
                    if gcd(s, h) == 1 and all(h*val(t, p) >= (h-i)*s
                                              for i, t in enumerate(c)):
                        assert h in ((m,) if symbol == 1 else (m, 2*m))
                        assert h % I == 0
                        eisenstein += 1
                        break
            count += 1
    assert wild > 20 and eisenstein > 5
    assert local(-3, 2)[:2] == (1, 1) and 20*log(2) > 6*log(3)
    assert local(-15, 5)[:2] == (1, 2)
    assert local(-20, 2)[:2] == (1, 2)
    print(f"1  local degrees: {count} cases, {wild} wild positive levels,"
          f" {eisenstein} irreducible Newton polygons")


def quartic_checks():
    """Exclude degree two factors over Q_2 without class field theory."""
    for D, k, m in ((-84, 9, 2), (-128, 1, 4), (-192, 1, 4)):
        c = H(D)
        I, r, _, _ = local(D, 2)
        assert I*r == m
        # Divide out common root digits, translating when necessary.
        for _ in range(k):
            assert all(a % 2**(4-i) == 0 for i, a in enumerate(c))
            c = tuple(a//2**(4-i) for i, a in enumerate(c))
            if c[0] % 2:
                c = shift(c, 1)
        assert not rational_roots(c, 2)
        a, b, w, d, leading = c
        assert leading == 1
        for u, v in product(range(16), repeat=2):
            # A monic factor X^2 + uX + v fixes both coefficients
            # of its monic cofactor. All roots are integral.
            h = d-u
            g = w-v-u*h
            assert (v*g-a) % 16 or (u*g+v*h-b) % 16
    # Opposite outcome at the same prime: the local field of a root
    # has degree two, half the local ring class field degree.
    assert len(H(-20)) == 3 and not rational_roots(H(-20), 2)
    assert local(-20, 2)[:2] == (1, 2)
    assert chi(-15, 2) == 1 and not rational_roots(H(-15), 2)
    print("1  Q_2 quartics -84, -128, -192 and quadratic -20, -15")


def unit_and_group_checks():
    count = 0
    for d in (-3, -4, -7, -8, -11, -15, -20, -24):
        for p in (2, 3, 5, 7):
            for k in range(1, 4 if p < 5 else 3):
                q, s = p**k, chi(d, p)
                # O_K = Z[w], w^2=t*w-n.
                t, n = d % 2, (d % 2-d)//4
                size = sum((a*a+t*a*b+n*b*b) % p != 0
                           for a, b in product(range(q), repeat=2))
                assert size == (q-q//p)*(p-s)*q//p
                for degree in (1, 2, 3, 6, 11, 20, 37):
                    k0 = 1
                    while p**k0 <= 3*degree:
                        k0 += 1
                    assert p**(k0-1) <= 3*degree < p**k0
                    assert (p+1)*p**(k0-1)/3 > degree
                    for delta in (1, 2, 3, 6, 12):
                        for M in (2*q, (p+1)*q//p):
                            assert ((degree*delta) % M == 0) == (
                                degree % (M//gcd(M, delta)) == 0)
                count += 1
    # Verify both reflection cosets in noncyclic as well as cyclic groups.
    for a, b in ((2, 2), (4, 2), (3, 5), (6, 4)):
        group = list(product(range(a), range(b)))
        for B in ([x for x in group if not x[0]], [(0, 0)], group):
            for u, x in product(group, repeat=2):
                orbit = {((i+y) % a, (j+z) % b) for i, j in B
                         for y, z in (x, (u[0]-x[0], u[1]-x[1]))}
                test = ((2*x[0]-u[0]) % a, (2*x[1]-u[1]) % b)
                assert len(orbit) == len(B)*(1 if test in B else 2)
    print(f"1  {count} finite unit counts, cosets, thresholds and layer denominators")


def katz_layers():
    # In each of these characteristics there is a single supersingular
    # disk. Use an inert level-zero anchor, not the residue representative.
    data = [
        (2, 0, 12, [-12, -48, -192, -4, -16, -64]),
        (3, 1728, 6, [-36, -324, -3, -27, -243]),
        (5, 0, 3, [-75, -20]),
        (7, 1728, 2, [-196, -7]),
        (13, -3375, 1, [-52, -1183]),
    ]
    count = 0
    for p, anchor, delta, ds in data:
        for D in ds:
            I, r, k, symbol = local(D, p)
            assert symbol == 0 or (symbol == -1 and k)
            M = 2*p**k if not symbol else (p+1)*p**(k-1)
            c = shift(H(D), anchor)
            h = len(c)-1
            assert h % (I*r) == 0
            assert val(c[0], p)*M == delta*h
            assert all(val(a, p)*M >= delta*(h-j) for j, a in enumerate(c))
            count += 1
    print(f"1  {count} Katz slopes from translated class polynomials")


def cm_lifts(samples):
    counts = []
    for p, d, t in [(2, -3, 1), (2, -3, 2), (2, -3, 3), (2, -3, 4),
                    (3, -4, 2), (5, -3, 1), (7, -4, 1)]:
        D = d*(1+(4 if d == -3 else 1)*p**3*t*t)
        base = 0 if d == -3 else 1728
        depth = 2+val(t, p)
        expected = {2: 3*depth+9, 3: 2*depth+4, 5: 3*depth, 7: 2*depth}[p]
        assert chi(D, p) == -1
        roots = rational_roots(H(D), p, 30)
        assert any(val(x-base, p) == expected for x in roots)
        counts.append((p, D, expected))
    # An actual non-F_p disk: two irreducible quadratic polynomials give
    # the same conjugate residues at 37, lifted in a quadratic unit ring.
    p = 37
    buckets = {}
    for D in samples:
        c = H(D)
        if len(c) == 3 and chi(D, p) == -1:
            disc = c[1]*c[1]-4*c[0]
            if chi(disc, p) == -1:
                assert not rational_roots(c, p)
                buckets.setdefault((c[0] % p, c[1] % p), []).append(D)
            if D == -60:
                # A repeated residue need not admit even one Q_p lift.
                assert disc % p == 0 and not rational_roots(c, p)
    assert buckets
    for (a, b), ds in buckets.items():
        assert chi(b*b-4*a, p) == -1
        # w^2 + b*w + a = 0. Hensel lift a square root of the unit
        # (B^2-4A)/(b^2-4a) congruent to 1.
        for D in ds:
            A, B, _ = H(D)
            disc = b*b-4*a
            m, s = p**8, 1
            ratio = (B*B-4*A)*pow(disc, -1, m) % m
            for _ in range(3):
                s = (s+ratio*pow(s, -1, m))*pow(2, -1, m) % m
            x, y = (s*b-B)*pow(2, -1, m) % m, s
            assert x % p == 0 and y % p == 1
            assert (x*x-a*y*y+B*x+A) % m == (2*x*y-b*y*y+B*y) % m == 0
    assert max(map(len, buckets.values())) >= 2
    print(f"2  CM disks (p, D, depth) {counts}; quadratic disks at 37: {buckets}")


def height_checks(samples):
    totals = {2**i: [0, 0.0] for i in range(2, 12)}
    checks = 0
    for D in samples:
        N, c = -D, H(D)
        h = len(c)-1
        W = sum(Fraction(1, a) for a, b in forms(D))
        assert h <= sqrt(N/3)*float(W)+1e-12
        ceiling = pi*sqrt(N)*float(W)
        for x, y in ((1, 1), (19, 4), (-37, 5)):
            value = abs(sum(a*x**i*y**(h-i) for i, a in enumerate(c)))
            assert value and gcd(value, y) == 1
            assert log(value) <= h*log(200*max(abs(x), y))+ceiling
            # Numerator product formula. Independently test the small
            # local factors at rational non-integral centers.
            small_cost, weighted, wang_count = 0., 0., 0
            for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
                s = val(value, p)
                U = s*log(p)
                small_cost += U
                if U > 7*log(N):
                    weighted += max(log(p), 7*log(N))
                if U > h*sqrt(log(p)):
                    wang_count += 1
                if y % p == 0:
                    assert s == 0
            assert max(small_cost, weighted, wang_count*h*sqrt(log(2))) <= log(value)+1e-10
            if N <= 24:
                fac = list(prime_divisors(value))
                assert prod(q**val(value, q) for q in fac) == value
            checks += 1
        # The local generating factor and its two endpoint evaluations.
        d, f = field(D)
        for q in prime_divisors(f):
            l, s = val(f, q), chi(d, q)
            x = Fraction(1, q)
            S = sum(q**i*x**(2*i) for i in range(l))
            assert (1-x)*(1-s*x)*S+q**l*(1-s*x)*x**(2*l) == 1-s*x
        X = 1 << (N-1).bit_length()
        totals[X][0] += float(W)
        totals[X][1] += ceiling
    for X, (W, bound) in totals.items():
        majorant = sum((2*a+1)*(1+X/(4*a))/a for a in range(1, isqrt(X)+1))
        assert W <= majorant <= 5*X*log(X)
        assert bound <= pi*sqrt(X)*majorant
    # Exact deletion identity on a fully split example in Q_11.
    D, p = -15, 11
    assert chi(5, p) == 1
    roots = rational_roots(H(D), p, 22)
    assert len(roots) == 2
    alpha = roots[0]+p**16
    depths = [val(alpha-x, p) for x in roots]
    T, U = max(depths), sum(depths)
    assert U == val(evaluate(H(D), alpha), p)
    assert T*log(p) > 6*log(-D)
    assert U-T == val(roots[0]-roots[1], p)
    for C in (0, 1, 6, 25):
        cut = C*log(-D)/log(p)
        assert abs(max(T-cut, 0) - (U-(U-T)-min(T, cut))) < 1e-10
    print(f"3  {checks} resultant/height bounds; dyadic sums and exact deletion")


def quaternion_checks():
    """O + O*Pi, Pi^2 = -p and Pi*w = conjugate(w)*Pi."""
    checked = 0
    for p in (2, 3, 5, 7, 13):
        t = 1 if p == 2 else 0
        n = 1 if p == 2 else next(i for i in range(1, p) if chi(-i, p) < 0)

        def multiply(x, y):
            a, b = x
            c, d = y
            return a*c-n*b*d, a*d+b*c+t*b*d

        def bar(x):
            return x[0]+t*x[1], -x[1]

        def norm(x):
            a, b = multiply(x, bar(x))
            assert not b
            return a

        def plus(x, y, k=1):
            return x[0]+k*y[0], x[1]+k*y[1]

        def qm(x, y):
            a, b = x
            c, d = y
            return (plus(multiply(a, c), multiply(b, bar(d)), -p),
                    plus(multiply(a, d), multiply(b, bar(c))))

        def nn(x):
            return norm(x[0])+p*norm(x[1])

        omega, zero = (0, 1), (0, 0)
        for a, b, m in product(range(-2, 3), range(-2, 3), range(5)):
            for i, j in ((1, 0), (1, 1), (0, -1)):
                x = omega, (a, b)
                y = omega, (a+i*p**m, b+j*p**m)
                ab, ba = qm(x, y), qm(y, x)
                c = tuple(plus(l, r, -1) for l, r in zip(ab, ba))
                assert nn(ab) == nn(x)*nn(y)
                assert qm(c, c) == ((-nn(c), 0), zero)
                assert val(nn(c), p) == 2*m+1
                assert min(val(z, p) for pair in c for z in pair) == m
                assert 4*nn(c) <= (4*nn(x)-t*t)*(4*nn(y)-t*t)
                checked += 1
        for e0 in range(1, 13):
            ell = 1 if e0 == 1 else 1+e0//(p-1)
            for i in range(ell, ell+8):
                if p == 2 and e0 == i == 1:
                    assert min(2*i+1, 3*i) > e0+i
                else:
                    assert p*i > e0+i
                for r in range(15):
                    a = ell-1
                    ceiling = (2*r+1 if r < a else (r-a)+2*a+1)
                    assert ceiling <= r+ell
        for m in range(1, 4):
            L = p**(m-1)
            chart = {(b*pow(a, -1, L) % L, c*pow(a, -1, L) % L)
                     for a in (1, p+1) for b, c in product(range(L), repeat=2)}
            assert len(chart) == p**(2*(m-1))
    # Independent arithmetic witness to the marked isometry in a generic supersingular
    # disk. Q(a,b) = 7(a^2 + 52 b^2), base CM value -3375 at p=13.
    p = 13
    u, v = (6, 1), (7, -1)
    A, B = [-7*(a*a+4*p*b*b) for a, b in (u, v)]
    x, y = [rational_roots(H(D), p) for D in (A, B)]
    assert x and y and all(val(z+3375, p) == 1 for z in x+y)
    m = 1+val(u[0]*v[1]-v[0]*u[1], p)
    assert m == 2 and any(val(i-j, p) == m for i in x for j in y)
    print(f"4  {checked} quaternion commutators; CM pair {A}, {B} at depth {m}")


def phi2(x):
    return (x**3-162000*x*x+8748000000*x-157464000000000,
            1488*x*x+40773375*x+8748000000,
            -x*x+1488*x-162000, 1)


def isogenies():
    x = 8000  # D=-8: one horizontal and two downward 2-isogenies.
    a, b, _ = H(-32)
    assert phi2(x) == (-a*x, a-b*x, b-x, 1)
    assert evaluate(phi2(x), x) == 0
    for p, m in product((31, 47), (1, 3, 7, 14, 21)):
        old = rational_roots(phi2(x), p, 26)
        assert len(old) == len({z % p for z in old}) == 3
        alpha = x+p**m
        new = rational_roots(phi2(alpha), p, 26)
        assert len(new) == 3
        for z in old:
            depths = [val(y-z, p) for y in new]
            # The coarse target has extra automorphisms on one branch at 31.
            expected = m + int(z % p == 1728 % p)
            assert max(depths) == sum(depths) == expected
            assert val(evaluate(phi2(alpha), z), p) == expected
            # Follow the inverse edge by symmetry.
            y = next(y for y in new if (y-z) % p == 0)
            assert evaluate(phi2(y), alpha) % p**26 == 0
    # Q-curve family from X0(2): t^2-S*t+4096=0.
    # The two j-values are conjugate and at a prescribed distance
    # from the horizontal CM loop 8000 at the inert prime 13.
    p = 13
    for m in (2, 5, 10, 18):
        S = 128+Fraction(2*p**(2*m), 3)
        disc = S*S-4*4096
        assert val(disc.numerator, p) == 2*m
        assert chi(disc.numerator*disc.denominator//p**(2*m), p) == -1
        # y(t)=(t+16)^3/t, write y(t) = A*t+B. Its conjugate
        # y(4096/t)=(t+256)^3/t^2 is the other endpoint.
        A, B = S+47, S+768-4096
        trace = A*S+2*B
        norm = 4096*A*A+A*B*S+B*B
        assert trace.denominator > 1  # algebraic non-integer, hence non-CM
        assert (trace**3-3*trace*norm-norm**2+1488*trace*norm
                -162000*(trace**2-2*norm)+40773375*norm
                +8748000000*trace-157464000000000) == 0
        distance = norm-x*trace+x*x
        assert val(distance.numerator, p)-val(distance.denominator, p) == 2*m
        if m*log(p) > 3*log(4*4*8**2):
            assert m in (10, 18) and chi(-8, 2) == 0
    for q in (3, 5, 7, 11, 17):
        for a, b in product(range(1, q), range(q)):
            # Anti-commuting upper triangular maps on the q-torsion.
            det = -a*a
            assert chi(-det, q) == 1
            if (det-2*p) % q == 0:
                assert chi(-2*p, q) == 1
    print("5  Phi_2: all three branches, reverse edges, and local quadratic conjugacy")


def recurrences():
    # Finite prefixes of two different limit constructions. Arbitrarily
    # fast Phi need not be computable. Test two explicit majorants.
    for p in (2, 3, 5, 13):
        for N in (3, 7, 99, 500, 10**5):
            for bound in (N**3, 2**N):
                # log(2)>1/2: integer upper choice avoids float overflow.
                exponent = 2*max(bound, N**3)+1
                assert exponent > 2*max(bound, N**3)
                assert exponent > N.bit_length()
        for A in (Fraction(11, 10), Fraction(2), Fraction(7)):
            t, previous, digits = 100, 0, []
            for _ in range(3):
                N = 3+12*p**3*t*t
                b = int((A+1)*log(N)/log(p))+2
                assert b > previous and b*log(p) > A*log(N)
                new = t+p**b
                M = 3+12*p**3*new*new
                assert M > N and log(M) > (2*A-1)*log(N)
                assert 0 < log(M)-2*(A+1)*log(N) < log(100*p**8)
                digits.append(b)
                t, previous = new, b
            assert all(val(t-100-sum(p**b for b in digits[:i]), p) == digits[i]
                       for i in range(3))
            C = 13
            fixed = C/(A-1)
            for j in range(1, 11):
                u = fixed+j
                w = (2*A-1)*u-2*C+1
                assert w-fixed > (2*A-1)*(u-fixed) and w > u
    # Cost of retaining the logarithmic excess and the Wang exponent.
    for mu, rho, N in product((.1, .5, .95), (.25, .5, 1.), (10**6, 10**30, 10**100)):
        L = log(N)
        assert abs((L**(1/mu))**mu/L-1) < 1e-12
        if L**2 < N**(rho/4):
            assert N**(rho/4)*L**2/N**rho < N**(-rho/2)
    print("2/3/4/5  nested digits, exponent thresholds, shifted gaps and counting powers")


def uniform_gap(samples):
    pairs = same_field = 0
    for p in (13, 17, 19, 23):
        roots = [(r, -D) for D in samples if chi(D, p) == -1
                 for r in rational_roots(H(D), p)
                 if r % p not in (0, 1728 % p)]
        for i, (x, N) in enumerate(roots):
            for y, M in roots[:i]:
                if (x-y) % p:
                    continue
                assert x != y
                n = val(x-y, p)
                assert N*M >= p**(2*n-1)
                if field(-N)[0] == field(-M)[0]:
                    assert isqrt(N*M)**2 == N*M
                    assert p**(2*n) <= N*M
                    same_field += 1
                pairs += 1
    assert pairs > 100 and same_field > 0
    # Check the extremal integer bounds for the initial and later ranges.
    for p in (5, 7, 13, 31, 101):
        assert p**4 < p**(2*3-1)
        for n in range(1, 20):
            largest = isqrt(p**n-1)
            assert largest*largest < p**(2*n-1)
            if largest > p*p:
                assert p**(2*(2*n-1)) > largest**7
    print(f"5  {pairs} CM pairs, {same_field} in the same field; uniform gap above p^2")


def boundary_checks():
    # A simple off-disc root survives in Q_23.
    f = H(-23)
    assert f == (12771880859375, -5151296875, 3491750, 1)
    assert evaluate(f, 3) % 23 == 0 and shift(f, 3)[1] % 23 == 3
    assert 1728 % 23 == 3 and 8000 % 23 == 19 * pow(24, -1, 23) % 23 == 19
    assert chi(-8, 23) == -1 and any(z % 23 == 3 for z in rational_roots(f, 23))

    # Both roots have valuation 15, below the center's valuation 20.
    assert H(-35) == (-125 * 2**30, 3600 * 2**15, 1)
    assert (1800**2 + 125) % 8 == 5 and not rational_roots(H(-35), 2)
    assert 2**15 > 35**2

    # On X_0(2) compare the two inverse images of the same target.
    def X(t):
        return Fraction((t+16)**3, t)

    def Y(t):
        return Fraction((t+256)**3, t*t)

    p, a = 31, 543
    assert X(512) == 287496 and Y(512) == 1728 and X(a).denominator > 1
    assert (X(512)-2) % p == 0 and chi(-4, p) == -1
    g = (-2**24*a, -196608*a-2**24, a*a)
    b, = [x for x in rational_roots(g, p, 24) if (x-512) % p == 0]
    assert val(a-b, p) == 1
    for m in range(2, 20):
        for t, src in ((a+p**m, m), (b+p**m, 1)):
            x, y = X(t), Y(t)
            assert evaluate(phi2(x), y) == 0
            assert val((x-X(a)).numerator, p) == src
            assert val((y-Y(a)).numerator, p) == m+1
    # Local conjugacy alone cannot force the return character.
    assert H(-11) == (32768, 1) and val(8000+32768, 13) == 1
    assert chi(-11, 13) == chi(-26, 11) == -1
    print("Boundaries: off-disc at 23, two exceptions at 2, reverse branch at 31")


def publication_checks():
    # In the Hurwitz basis 1,i,j,(1+i+j+k)/2, trace zero forces
    # the last coefficient to be -2 times the first.
    def det(a, b, c, d, e, f):
        return a*b*c + 2*d*e*f - a*f*f - b*e*e - c*d*d

    # Columns i, j, 1-2*(1+i+j+k)/2 in imaginary coordinates.
    basis = ((1, 0, 0), (0, 1, 0), (-1, -1, -1))
    gram = [[sum(x*y for x, y in zip(u, v)) for v in basis] for u in basis]
    (a, d, e), (_, b, f), (_, _, c) = gram
    assert det(a, b, c, d, e, f) == Fraction(2, 2)**2
    for a, b, c, d, e, f in product(range(3), repeat=6):
        assert det(2*a, 2*b, 2*c, d, e, f) % 2 == 0

    theta, split = Fraction(1, 2500), Fraction(1, 400)
    kappa, eta = Fraction(1, 10000), Fraction(1, 1000)
    saving = (1-2*split)/40
    assert split/3 > 2*theta and saving-60*theta == Fraction(7, 8000) > 2*theta
    assert split*(Fraction(1, 2)-Fraction(1, 12)) > eta >= theta
    assert 21*eta + split/1000 < saving
    assert theta/4 == kappa < theta/3-Fraction(1, 40000)
    # (R-3/2)/(R+2) increases for R >= 3.
    assert theta*Fraction(3, 10) >= kappa and 2*kappa <= 1

    # Full reductions split over F_p for these four primes. Check
    # multiplicities even in discs with no Q_p-rational lift.
    anchors = sharp = 0
    for ell, p in product((5, 7, 11, 13, 17, 19, 23, 29, 31), (3, 7, 11, 19)):
        if ell == p:
            continue
        poly = H(-4*ell*ell)
        h = len(poly)-1
        assert h == (ell-chi(-4, ell))//2
        mass = Fraction(12, p-1)
        discs = {}
        for j in range(p):
            m = next(i for i, x in enumerate(shift(poly, j)) if x % p)
            if not m:
                continue
            delta = 6 if p == 3 else 3 if j == 0 else 2 if j == 1728 % p else 1
            # Spectral estimate from the single starting class 1728.
            start = 6 if p == 3 else 2
            error = abs(Fraction(delta*m, h)-mass)
            horizontal = 1+chi(-4, ell)
            discs[j] = m, delta
            # Square twice to compare with (2*sqrt(ell)+horizontal)
            # times sqrt(delta*(start-mass)) using exact fractions.
            scale = delta*(start-mass)
            excess = (2*h*error)**2 - (4*ell+horizontal**2)*scale
            assert max(0, excess)**2 <= 16*ell*horizontal**2*scale**2
        assert sum(m for m, _ in discs.values()) == h
        for z in rational_roots(poly, p, 128):
            m, delta = discs[z % p]
            v = val(shift(poly, z)[1], p)
            assert delta*(m-1) <= v < 128
            anchors += 1
            sharp += v == delta*(m-1) and m > 1 and delta*m == h*mass
    assert sharp and anchors
    print(f"Publication checks: Hurwitz, parity, exponents, {anchors} anchors, {sharp} sharp")


def main():
    if not __debug__:
        raise RuntimeError("Checks require Python without -O")
    samples = [-n for n in range(3, 181) if n % 4 in (0, 3)]
    samples += [-243, -256, -324, -387, -432, -436, -867, -1376, -1503, -1539]
    unit_and_group_checks()
    degree_checks(samples)
    quartic_checks()
    katz_layers()
    cm_lifts(samples)
    height_checks(samples)
    quaternion_checks()
    isogenies()
    recurrences()
    uniform_gap(samples)
    boundary_checks()
    publication_checks()
    print("PASS: v4 finite checks")


if __name__ == "__main__":
    main()
