"""Independent Paper 5 checks, Python 3.11+, standard library, no files or network.
Run with python -B scripts/verify_round3_audit.py (assertions enabled).
Polynomials have ascending coefficients. Floating-point log checks, including assertions,
are auxiliary diagnostics. Integer and rational assertions provide the exact
verification independently of these comparisons.
"""
from collections import Counter
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, gcd, isqrt, log, prod

if not __debug__:
    raise RuntimeError("These checks require assertions")


def divisors(n):
    return [d for d in range(1, n+1) if n % d == 0]


def chi(d, p):
    if d % p == 0:
        return 0
    if p == 2:
        return 1 if d % 8 == 1 else -1
    return 1 if pow(d, (p-1)//2, p) == 1 else -1


def vp(n, p):
    assert n
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


def slopes(poly, p):
    """Multiset of individual root valuations, with horizontal lengths."""
    assert poly[0] and poly[-1]
    hull = []
    for i, a in enumerate(poly):
        if a:
            y = vp(a, p)
            while len(hull) > 1:
                (j, b), (k, c) = hull[-2:]
                if (c-b)*(i-k) < (y-c)*(k-j):
                    break
                hull.pop()
            hull.append((i, y))
    return [F(a-b, j-i) for (i, a), (j, b) in zip(hull, hull[1:])
            for _ in range(j-i)]


def unique(values):
    a, = set(values)
    return a


def mul(a, b):
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x*y
    return c


def sub(a, b):
    c = list(a)+[0]*max(0, len(b)-len(a))
    for i, y in enumerate(b):
        c[i] -= y
    while c and c[-1] == 0:
        c.pop()
    return c


def mod(a, h):
    a = a[:]
    assert h[-1] == 1
    d = len(h)-1
    for i in range(len(a)-1, d-1, -1):
        if a[i]:
            for j in range(d):
                a[i-d+j] -= a[i]*h[j]
    return a[:d]


def deriv(a, r=1):
    return [comb(i, r)*a[i] for i in range(r, len(a))]


def image_poly(h, a):
    """det(T-a(x)) on Z[x]/h, via integral power traces and Newton identities."""
    n = len(h)-1
    traces = [n]
    for k in range(1, n):
        traces.append(-k*h[n-k]-sum(h[n-i]*traces[k-i] for i in range(1, k)))
    a = mod(a, h)
    power, sums, c = [1], [0], [1]
    for k in range(1, n+1):
        power = mod(mul(power, a), h)
        sums.append(sum(u*v for u, v in zip(power, traces)))
        v, r = divmod(-sum(c[k-i]*sums[i] for i in range(1, k+1)), k)
        assert not r
        c.append(v)
    return c[::-1]


def forms(D):
    for a in range(1, isqrt(-D//3)+1):
        for b in range(1-a, a+1):
            c, r = divmod(b*b-D, 4*a)
            if not r and c >= a and (a < c or b >= 0) and gcd(a, b, c) == 1:
                yield a, b, c


# Complex enclosures in L1 norm. Each integer triple means (x+iy +/- e)/S.
# A uniform scale is local to one computation. No floating-point rounding
# enters a certificate (the initial choice of precision is immaterial).
class Ball:
    def __init__(self, x, y=0, error=0):
        self.x, self.y, self.e = x, y, error

    def __add__(self, b):
        return Ball(self.x+b.x, self.y+b.y, self.e+b.e)

    def __neg__(self):
        return Ball(-self.x, -self.y, self.e)

    def size(self):
        return abs(self.x)+abs(self.y)

    def __mul__(self, b):
        e = self.e*(b.size()+b.e)+b.e*self.size()
        return Ball((self.x*b.x-self.y*b.y)//S, (self.x*b.y+self.y*b.x)//S,
                    (e+S-1)//S+2)

    def div(self, n):
        return Ball(self.x//n, self.y//n, (self.e+n-1)//n+2)

    def exp(self):
        z, squarings = self, 0
        while 2*(z.size()+z.e) > S:
            z = z.div(2)
            squarings += 1
        term = result = Ball(S)
        k = 0
        while term.size() > 8:
            k += 1
            term = (term*z).div(k)
            result = result+term
        # Each successive Taylor term has norm at most half its predecessor.
        result.e += term.size()+term.e
        for _ in range(squarings):
            result = result*result
        return result

    def certified_integer(self):
        a = (self.x+S//2)//S
        assert abs(self.y) <= self.e and 2*(abs(self.x-a*S)+self.e) < S
        return a


def atan_inv(n):
    total, t, k = 0, n, 0
    while t <= S:
        total += (-1)**k*(S//(t*(2*k+1)))
        t *= n*n
        k += 1
    return Ball(total, 0, k+1)


@cache
def j_coefficients(N):
    # q*j = E4^3 times the generating function of 24-coloured partitions.
    sig, e = [0]*(N+1), [1]+[0]*N
    for d in range(1, N+1):
        for n in range(d, N+1, d):
            sig[n] += 24*d
            e[n] += 240*d**3
    part = [1]
    for n in range(1, N+1):
        part.append(sum(sig[i]*part[n-i] for i in range(1, n+1))//n)
    cube = mul(mul(e, e)[:N+1], e)[:N+1]
    return mul(cube, part)[:N+1]


@cache
def hilbert(D):
    global S
    reduced = list(forms(D))
    digits = 100+sum(8+2*isqrt(-D)//a for a, _, _ in reduced)
    S = 10**digits
    pi = Ball(16*S)*atan_inv(5)+Ball(-4*S)*atan_inv(239)
    root = Ball(isqrt(-D*S*S), 0, 1)
    N = (digits+44)//2
    coeff = j_coefficients(N)
    h = [Ball(S)]
    for a, b, _ in reduced:
        arg = (pi*(root+Ball(0, b*S))).div(a)
        q = (-arg).exp()
        # |q| < 1/200 on the fundamental domain. At 1/2, E4 < 40000
        # and log product(1-q^m)^(-24) <= 48. Positive coefficients
        # give tail <= 10^36 * 100^(-N-1) for q*j.
        val = Ball(0)
        for c in reversed(coeff):
            val = val*q+Ball(c*S)
        val.e += 1
        j = val*arg.exp()
        h = [x+(-j)*y for x, y in zip([Ball(0)]+h, h+[Ball(0)])]
    return [c.certified_integer() for c in h]


def shift(h, center):
    return [sum(comb(j, i)*h[j]*center**(j-i) for j in range(i, len(h)))
            for i in range(len(h))]


def single_root(h, p):
    # Requires, and proves, identical valuations at every anchor in this case.
    v = slopes(image_poly(h, deriv(h)), p)
    assert len(v) == len(h)-1
    return unique(v)


def primitive(a):
    content = gcd(*a)
    return [v//content for v in a] if content else []


def poly_gcd(a, b):
    while b:
        while a and len(a) >= len(b):
            k = len(a)-len(b)
            a = primitive(sub([b[-1]*x for x in a], [0]*k+[a[-1]*x for x in b]))
        a, b = b, a
    a = primitive(a)
    return [-x for x in a] if a[-1] < 0 else a


def compose(h, num, den_power):
    # t^(d deg(h)) h(num(t)/t^d)
    r = [1]
    for k, c in enumerate(h[-2::-1], 1):
        r = mul(r, num)
        r[k*den_power] += c
    return r


def edge(p):
    # t=(eta(tau)/eta(p*tau))^(24/(p-1)).
    # Source X(t)=u/t^p and target Y(t)=v/t.
    if p == 2:
        return [256**3, 3*256**2, 768, 1], [4096, 768, 48, 1]
    assert p == 3
    return (mul([27, 1], [243**3, 3*243**2, 729, 1]),
            mul([27, 1], [27, 27, 9, 1]))


def local_slope(h, z, p):
    return unique(slopes(shift(h, z), p))


def transfer_edge(h, prev, p, w, base):
    """Compute the actual leading Taylor valuation from the two rational maps.
    Pair it with H_prev'(Y) BEFORE taking slopes, even for nonuniform anchors.
    """
    u, v = edge(p)
    source, target = compose(h, u, p), compose(prev, v, 1)
    tpoly = poly_gcd(source, target)
    assert len(tpoly) == len(h) and tpoly[-1] == 1
    tv = unique(slopes(tpoly, p))
    # The normalized derivative in X has numerator t u'-p u.
    dx = sub([0]+deriv(u), [p*a for a in u])
    vx = unique(slopes(image_poly(tpoly, dx), p))-(p+1)*tv
    if w == 1:
        dy = sub([0]+deriv(v), v)
        den = 2
    else:
        # At an elliptic target the lower Taylor terms vanish.
        for i in range(1, w):
            assert not any(mod(deriv(sub(v, [0, base]), i), tpoly))
        dy, den = deriv(v, w), 1
    # dH/dY need not be monic. Clear its denominator by formal homogenization.
    dh = deriv(prev)
    pull = [dh[-1]]
    for i, c in enumerate(dh[-2::-1], 1):
        pull = mul(pull, v)
        pull[i] += c
    paired = unique(slopes(image_poly(tpoly, mul(dy, pull)), p))
    leading_plus_deriv = paired-(den+len(dh)-1)*tv-w*vx
    # Independently, 12 v(a)=12-(p-1)v(t) from the modular discriminants.
    va = 1-F(p-1, 12)*tv
    assert 0 <= va <= 1
    return leading_plus_deriv, va


def target_plus_deriv(h, p, w):
    if w == 3:
        return F(3, 2)*vp(1728, p)-vp(27, p)
    if w == 2:
        return F(4, 3)*vp(1728, p)-vp(4, p)
    # Joint certificate for 2*v(H')+v(j-1728). Neither need be constant.
    a = mul(mul(deriv(h), deriv(h)), [-1728, 1])
    return F(2, 3)*local_slope(h, 0, p)+unique(slopes(image_poly(h, a), p))/2


def tower(d, p, levels):
    h0 = hilbert(d)
    ram = d % p == 0
    assert chi(d, p) <= 0
    w = {-3: 3, -4: 2}.get(d, 1)
    delta = {2: 12, 3: 6}[p]
    base = 1728 if d == -4 else 0
    base_depths = slopes(image_poly(h0, deriv(h0)), p)
    print(f"base d={d} p={p} H'={[str(v) for v in base_depths]}")
    start = target_plus_deriv(h0, p, w)
    prev, previous_deriv = h0, None
    leading, va = None, F(0)
    for k in range(1, levels+1):
        D = d*p**(2*k)
        h = hilbert(D)
        n0, n = len(h0)-1, len(h)-1
        assert w*n == n0*(p-chi(d, p))*p**(k-1)
        deep = single_root(h, p)
        shell = local_slope(h, 0, p)
        assert shell == delta*(F(1, 2) if ram else F(p, p+1))/p**k
        inc, step = transfer_edge(h, prev, p, w if k == 1 else 1, base)
        va += step
        # Chain rule for the coefficient of order w of Y_0(X).
        leading = inc if k == 1 else leading+w*(inc-previous_deriv)
        source = F(2, 3)*shell+local_slope(h, 1728, p)/2
        assert leading == start-w*source+w*(2*va-k), (D, leading, start, va)
        # Ramified first horizontal step followed by k-1 down steps.
        extra = 0
        if ram:
            if prev[0]:
                assert local_slope(prev, 0, p) > shell
            extra = n0*p**(k-1)*shell
        forward = w*deep+extra
        # Reverse branches. At p=2,3 all reductions are the single ss j=0.
        # At each down step from j_s solve Y(t)=j_s: t has the small
        # slope v(X)/p for p children, and X(t) has valuation v(t).
        u, v = edge(p)
        depths = [None, delta*(F(1, 2) if ram else F(p, p+1))/p]
        for _ in range(1, 2*k):
            a = depths[-1]
            assert vp(v[1], p) > a
            assert vp(v[0], p) > a+a/p
            assert all(vp(v[i], p)+i*a/p > (p+1)*a/p for i in range(2, p+1))
            assert all(vp(u[i], p)+i*a/p > (p+1)*a/p for i in range(p+1))
            depths.append(a/p)
        if h0[0]:
            assert min(slopes(h0, p)) > depths[2]
        reverse = F(0)
        for j in range(1, k+1):
            count = p**j if j == k else (p-1)*p**(j-1)
            reverse += count*n0*depths[2*j]
        assert w*deep <= forward == leading+reverse, (D, deep, forward, leading, reverse)
        assert reverse <= F(12*n0, p-1)
        print(f"  k={k} D={D} h={n} each H'={deep} v(a)={va} "
              f"A+H0'={leading} reverse={reverse} C={forward}")
        prev, previous_deriv = h, deep


def check_towers():
    assert hilbert(-15) == [-121287375, 191025, 1]
    assert hilbert(-20) == [-681472000, -1264000, 1]
    for case in ((-3, 2, 3), (-4, 2, 3), (-3, 3, 2), (-15, 3, 2),
                 (-20, 2, 3), (-24, 2, 3), (-35, 2, 3), (-31, 3, 2)):
        tower(*case)
    # -23 is split at 2. Do not treat this as a supersingular tower.
    for k in range(4):
        h = hilbert(-23*4**k)
        assert single_root(h, 2) == max(0, k-1)
    print("ordinary -23, p=2, k=0..3 H' verified")


# Maximal orders of class number one. In 1,i,j,ij coordinates, i^2=-a,j^2=-b.
# Integral structure constants are checked, including the nonorthogonal basis at 5.
def inverse(mat):
    n = len(mat)
    a = [[F(x) for x in row]+[F(i == j) for j in range(n)]
         for i, row in enumerate(mat)]
    for j in range(n):
        k = next(i for i in range(j, n) if a[i][j])
        a[j], a[k] = a[k], a[j]
        a[j] = [x/a[j][j] for x in a[j]]
        for i in range(n):
            if i != j:
                a[i] = [x-a[i][j]*y for x, y in zip(a[i], a[j])]
    return [row[n:] for row in a]


def dot(u, v):
    return sum(x*y for x, y in zip(u, v))


def unit(i):
    return tuple(int(j == i) for j in range(4))


def det(m):
    if not m:
        return 1
    return sum((-1)**i*x*det([r[:i]+r[i+1:] for r in m[1:]])
               for i, x in enumerate(m[0]))


def apply(A, x, modulus):
    a, b, c, d = x
    return tuple((a*i+b*j+c*k+d*l) % modulus for i, j, k, l in A)


class Order:
    def __init__(self, p):
        self.p = p
        a, b, last = {
            2: (1, 1, [unit(1), unit(2), (1, 1, 1, 1)]),
            3: (1, 3, [unit(1), (1, 0, 1, 0), (0, 1, 0, 1)]),
            5: (3, 5, [(1, 1, 0, 0), unit(2), (3, 1, 3, 1)]),
        }[p]
        den = {2: (1, 1, 1, 2), 3: (1, 1, 2, 2), 5: (1, 2, 1, 6)}[p]
        basis = [tuple(F(t, s) for t in v) for v, s in zip([unit(0)]+last, den)]
        inv = list(zip(*inverse(basis)))

        def entry(x, y):
            t, i, j, k = x
            u, l, m, n = y
            z = (t*u-a*i*l-b*j*m-a*b*k*n, t*l+i*u+b*(j*n-k*m),
                 t*m+j*u+a*(k*l-i*n), t*n+k*u+i*m-j*l)
            r = [dot(row, z) for row in inv]
            assert all(v.denominator == 1 for v in r)
            return tuple(map(int, r))

        self.table = [[entry(x, y) for y in basis] for x in basis]
        self.tr = tuple(int(2*x[0]) for x in basis)
        self.G = [[int(2*dot(x, [t*w for t, w in zip(y, (1, a, b, a*b))]))
                   for y in basis] for x in basis]
        assert det(self.G) == p*p
        self.dual = inverse(self.G)
        self.units = self.elements(1)
        assert len(self.units) == 24//(p-1)
        self.gens = self.generators()

    def times(self, x, y):
        z = [0]*4
        for xi, row in zip(x, self.table):
            if xi:
                for yj, v in zip(y, row):
                    if yj:
                        c = xi*yj
                        for k in range(4):
                            z[k] += c*v[k]
        return tuple(z)

    def norm(self, x):
        return sum(t*dot(row, x) for t, row in zip(x, self.G))//2

    def conjugation(self, x):
        bar = (dot(self.tr, x)-x[0], -x[1], -x[2], -x[3])
        assert self.times(x, bar) == (self.norm(x), 0, 0, 0)
        # The omitted central divisor nrd(x) is a unit on projective lines.
        return tuple(zip(*(self.times(self.times(x, unit(i)), bar) for i in range(4))))

    @cache
    def elements(self, m):
        # Coordinate bound by dual Cauchy-Schwarz.
        limits = [isqrt(int(2*m*self.dual[i][i])) for i in range(4)]
        result = []
        for v in product(*(range(-b, b+1) for b in limits[1:])):
            # Solve for the scalar coordinate instead of scanning that interval.
            b = dot(self.tr[1:], v)
            disc = b*b+4*(m-self.norm((0,)+v))
            if disc < 0:
                continue
            t = isqrt(disc)
            if t*t == disc:
                result.extend(((s-b)//2,)+v for s in {t, -t})
        return result

    def generators(self):
        p = self.p
        all_units = {x for x in product(range(p), repeat=4) if self.norm(x) % p}
        assert len(all_units) == (p*p-1)*p*p
        gens, seen = [], {unit(0)}
        while seen != all_units:
            gens.append(min(all_units-seen))
            queue = list(seen)
            for x in queue:
                for g in gens:
                    y = tuple(t % p for t in self.times(x, g))
                    if y not in seen:
                        seen.add(y)
                        queue.append(y)
        # Generate kernel layer by layer through p^2 (8 at p=2 for norm signs).
        for e in range(1, 3 if p == 2 else 2):
            for i in range(4):
                gens.append(tuple(x+p**e*y for x, y in zip(unit(0), unit(i))))
        return [(self.conjugation(g), self.norm(g)) for g in gens]

    @cache
    def hecke(self, m):
        elements = set(self.elements(m))
        matrices = []
        while elements:
            g = min(elements)
            orbit = {self.times(u, g) for u in self.units}
            assert len(orbit) == len(self.units) and orbit <= elements
            elements -= orbit
            matrices.append(self.conjugation(g))
        assert len(matrices) == sum(divisors(m))
        return matrices

    def optimal(self, D):
        # w=2*x-tr(x), trace adjusted to b=0 or 1 by adding an integer to x.
        # Z[x] is optimal iff x is primitive modulo the scalar direction.
        b = D % 2
        return [(2*x[0]-b, 2*x[1], 2*x[2], 2*x[3])
                for x in self.elements((b-D)//4)
                if dot(self.tr, x) == b and gcd(*x[1:]) == 1]


def square_class(n, p):
    if p != 2:
        return int(chi(n, p) == -1)
    return {1: 0, 3: 1, 5: 2, 7: 3}[n % 8]


def sign(tag, c):
    return (-1)**((tag & c).bit_count())


def psd(A):
    """Exact Schur-complement test on symmetric integer matrices."""
    while A:
        d = A[0][0]
        assert d >= 0 and (d or not any(A[0]))
        if not d:
            A = [r[1:] for r in A[1:]]
        else:
            A = [[d*y-x*A[0][j] for j, y in enumerate(row) if j]
                 for row in A[1:] for x in [row[0]]]
            common = gcd(*(x for row in A for x in row)) or 1
            A = [[x//common for x in row] for row in A]


def mm(A, B):
    result = []
    for row in A:
        out = [0]*len(B[0])
        for x, v in zip(row, B):
            if x:
                for i, y in enumerate(v):
                    out[i] += x*y
        result.append(out)
    return result


def marked(R, r, d, lines):
    p, modr = R.p, R.p**r

    def line(x):
        u = next(t for t in x if t % p)
        inv = pow(u, -1, modr)
        return tuple(t*inv % modr for t in x)

    def move(g, l):
        return line(apply(g, l, modr))

    def embedding_lines(f):
        w = R.optimal(d*f*f)
        w0 = {-3: 3, -4: 2}.get(d*f*f, 1)
        assert len(w)*w0 == len(list(forms(d*f*f)))*len(R.units)//(2 if d % p == 0 else 1)
        # For even d use w/2, NOT w, also in residue characteristic 2.
        c = 2 if d % 2 == 0 else 1
        return [line(tuple(x//c for x in v)) for v in w]

    base = embedding_lines(1)
    start = base[0]
    queue = [(start, 0)]
    seen = set(queue)
    for l, tag in queue:
        for A, norm in R.gens:
            item = move(A, l), tag ^ square_class(norm, p)
            if item not in seen:
                seen.add(item)
                queue.append(item)
    orbit = {l for l, _ in queue}
    assert set(base) <= orbit <= lines
    stabilizer = {tag for l, tag in queue if l == start}
    size = 4 if p == 2 else 2
    assert len(queue) == len(orbit)*len(stabilizer)
    for x in range(1, 8 if p == 2 else p, p if p == 2 else 1):
        assert square_class(R.norm((x, 0, 0, 0)), p) in stabilizer
    assert p**max(0, 2*r-4) <= 4*len(orbit) <= 16*p**(2*r)
    aut = [R.conjugation(u) for u in R.units]
    states, weights, index = [], [], {}
    for l in sorted(orbit):
        if l in index:
            continue
        group = {move(A, l) for A in aut}
        assert group <= orbit and group.isdisjoint(index)
        for b in group:
            index[b] = len(states)
        states.append(l)
        weights.append(len(group))
    n, mass = len(states), sum(weights)
    assert mass == len(orbit)
    tags = {l: tag for l, tag in queue}
    chars = {c: [sign(tags[l], c) for l in states] for c in range(size)
             if all(sign(tag, c) == 1 for tag in stabilizer)}
    for c, v in chars.items():
        assert all(sign(t, c) == v[index[l]] for l, t in queue)
        for b, u in chars.items():
            assert sum(w*x*y for w, x, y in zip(weights, v, u)) == mass*(c == b)

    @cache
    def matrix(m):
        M = []
        total = sum(divisors(m))
        for l in states:
            row = Counter(index[move(A, l)] for A in R.hecke(m))
            M.append([row[j] for j in range(n)])
        assert all(sum(row) == total for row in M)
        for j in range(n):
            assert sum(weights[i]*M[i][j] for i in range(n)) == total*weights[j]
            assert all(weights[i]*M[i][j] == weights[j]*M[j][i] for i in range(n))
        for c, v in chars.items():
            assert [dot(row, v) for row in M] == [
                sign(square_class(m, p), c)*total*x for x in v]
        # PSD of W*(bound^2 I - T^2 + sigma^2 projection) times mass.
        # In particular this excludes all missing eigenvectors of modulus q+1.
        sq, bound2 = mm(M, M), len(divisors(m))**2*m
        psd([[weights[i]*(mass*(bound2*(i == j)-sq[i][j]) +
               total**2*weights[j]*sum(v[i]*v[j] for v in chars.values()))
              for j in range(n)] for i in range(n)])
        return M

    def counts(f):
        c = Counter(index[l] for l in embedding_lines(f))
        return [F(c[i], c.total()) for i in range(n)]

    start_mu = counts(1)
    pi = [F(w, mass) for w in weights]
    initial_norm2 = sum(x*x/y for x, y in zip(start_mu, pi))
    assert max(pi)*initial_norm2 <= 12
    primes = [q for q in (2, 3, 5, 7) if q != p]
    q, b = primes[:2]
    identity = matrix(1)
    assert mm(matrix(q), matrix(q)) == [
        [x+q*y for x, y in zip(row, col)] for row, col in zip(matrix(q*q), identity)]
    assert mm(matrix(q), matrix(b)) == matrix(q*b)
    for f in primes+[q*q, q*b]:
        mu = [F(0)]*n
        spectral_sum = 0
        for m in divisors(f):
            a = f//m
            rho = prod([1, -1-chi(d, t), chi(d, t)][vp(a, t)] for t in primes)
            mu = [x+rho*dot(col, start_mu) for x, col in zip(mu, zip(*matrix(m)))]
            spectral_sum += abs(rho)*len(divisors(m))*(isqrt(m-1)+1)
        degree = f*prod(1-F(chi(d, t), t) for t in primes if f % t == 0)
        output = [x/degree for x in mu]
        assert output == counts(f), (p, r, d, f)
        # Test the output-character projection in the Hecke transfer lemma, with a rational
        # upper bound for the divisor sum of the cuspidal norms.
        coefficients = [dot(output, v) for v in chars.values()]
        assert all(abs(c) <= 1 for c in coefficients)
        for i, y in enumerate(pi):
            proj = y*dot(coefficients, [v[i] for v in chars.values()])
            assert abs(proj) <= len(chars)*y
            assert (output[i]-proj)**2 <= y*initial_norm2*(spectral_sum/degree)**2
    print(f"p={p} r={r} d={d} lines={len(lines)} L={mass} states={n} "
          f"norm classes={sorted(stabilizer)} characters={len(chars)} "
          f"T={primes+[q*q, q*b]} exact PSD and CM transfer OK")


def check_orders():
    for p, ds in [(2, (-3, -4, -8)), (3, (-4, -3)), (5, (-3, -20))]:
        R = Order(p)
        for r in (1, 2):
            z = p**r
            lines = set()
            for i in range(4):
                for x in product(*([range(0, z, p)]*i+[(1,)]+[range(z)]*(3-i))):
                    if dot(R.tr, x) % z == 0:
                        lines.add(x)
            assert len(lines) == p**(2*(r-1))*(p*p+p+1)
            for d in ds:
                marked(R, r, d, lines)


# Exact prime certificates for the factors in the conductor batch.
@cache
def certify_prime(n):
    if n < 10**10:
        assert n >= 2 and all(n % a for a in range(2, isqrt(n)+1))
        return
    # Lucas criterion, checking every prime divisor of n-1 recursively.
    rest = n-1
    factors = []
    for a in range(2, 300001):
        if rest % a == 0:
            factors.append(a)
            while rest % a == 0:
                rest //= a
    if rest > 1:
        factors.append(rest)
    for q in factors:
        certify_prime(q)
        assert any(pow(a, n-1, n) == 1 and gcd(pow(a, (n-1)//q, n)-1, n) == 1
                   for a in range(2, 101))


def sublattices(f):
    # All HNF columns (r,0),(b,f/r) of the maximal -7 lattice.
    # Norm >= (x^2+y^2)/2, shortest squared norm <= 2f by reduction.
    lattice = [(r, b, f//r) for r in divisors(f) for b in range(r)]
    limit = isqrt(4*f)
    shortest = {L: 2*f+1 for L in lattice}
    short_sum = F(0)
    for x, y in product(range(-limit, limit+1), repeat=2):
        norm = x*x+x*y+2*y*y
        if not 0 < norm <= 2*f:
            continue
        containing = [L for L in lattice for r, b, c in [L]
                      if y % c == 0 and (x-b*(y//c)) % r == 0]
        assert len(containing) == sum(divisors(gcd(x, y, f)))
        short_sum += F(len(containing), norm)
        for L in containing:
            shortest[L] = min(shortest[L], norm)
    assert max(shortest.values()) <= 2*f
    exact = sum(F(1, v) for v in shortest.values())
    assert exact <= short_sum
    # 8m vectors of sup norm m and weight at most 2/m^2.
    assert short_sum <= 48*log(2*f)*sum(F(1, r) for r in divisors(f))
    return exact


def deletion(hs, J, primes):
    top = 7*max(hs)**2
    deleted = set()
    for p in primes:
        exceptional = []
        for f, h in hs.items():
            vals = slopes(shift(h, J), p)
            assert min(vals) >= 0
            exceptional.extend(f for a in vals
                               if p**a.numerator > top**(8*a.denominator))
        assert len(exceptional) <= 1
        deleted.update(exceptional)
    assert len(deleted) <= len(primes)
    for f in hs.keys()-deleted:
        for p in primes:
            vals = slopes(shift(hs[f], J), p)
            depth = sum(vals)
            assert p**depth.numerator <= top**(8*depth.denominator*sum(v > 0 for v in vals))
    return deleted


def check_batch():
    # E' : y^2=(x+1)(x^2-2), E its twist by 3*31.
    # Delta'=128 and c4'=112. Twist discriminant has valuations 7,6,6.
    J = 112**3//128
    assert J == 10976
    traces = {p: -sum(chi((x+1)*(x*x-2), p) for x in range(p))
              for p in (3, 5, 31)}
    # Two ordinary Frobenius fields Q(sqrt(-2)), Q(i) exclude CM.
    assert traces == {3: -2, 5: 2, 31: 0}
    assert chi(-7, 31) == -1
    bad, twisted_bad = {2, 3, 31}, {2}
    for p in (3, 31):
        assert 128 % p and vp(128*(3*31)**6, p) == 6
    # Auxiliary arithmetic witnesses only. Every listed prime is proved prime,
    # and the CLASS POLYNOMIAL and each exponent are recomputed independently.
    large = 2569695053216330886331601
    witnesses = [
        [113, 127],
        [31, 534529],
        [31, 79, 22639, 29507473, 864484657],
        [31, 137, 223, 383, 953, 4859521],
        [31, 3089, 98319391, 12713059039, large],
        [31, 1297, 222410879, 17106801566640927793],
    ]
    hs = {f: hilbert(-7*f*f) for f in range(1, len(witnesses)+1)}
    supports, ratios = {}, []
    for f, h in hs.items():
        shifted = shift(h, J)
        U, degree = abs(shifted[0]), len(h)-1
        factors = {}
        for p in witnesses[f-1]:
            certify_prime(p)
            values = slopes(shifted, p)
            assert min(values) >= 0 and sum(values) == vp(U, p) > 0
            factors[p] = int(sum(values))
        assert U % 2 and U == prod(p**v for p, v in factors.items())
        assert abs(log(U)/degree-sum(v*log(p) for p, v in factors.items())/degree) < 1e-11
        supports[f] = set(factors)
        sigma = sum(F(1, t) for t in divisors(f))
        s = sublattices(f)
        # log^+|j-J| <= 36 log 10 + log(1+J) + 2*pi*f*area/lambda^2
        # and lambda^2 <= 2f. Hence 210 suffices for this particular lattice.
        assert log(U) <= 210*f*s
        ratios.append(log(U)/(f*log(2*f)*sigma))
        print(f"f={f} h={degree} U={U} factors={factors} sublattice upper-bound ratio={ratios[-1]:.5f}")
    union = set.union(*supports.values())
    shared = {p: [f for f in hs if p in supports[f]] for p in union}
    shared = {p: rows for p, rows in shared.items() if len(rows) > 1}
    assert shared == {31: [2, 3, 4, 5, 6]}
    assert all(p <= 7*f*g for p, rows in shared.items() for f in rows for g in rows if f < g)
    assert not union & twisted_bad and union & bad == {31}
    assert not deletion(hs, J, shared)
    # Force a genuine deletion at the same shared prime; Jtest is only a
    # synthetic local centre. The row f=2 has H_-28(X)=X-16581375.
    assert hs[2] == [-16581375, 1]
    artificial = 16581375+31**30
    assert abs(shift(hs[2], artificial)[0]) == 31**30
    assert all(shift(hs[f], artificial)[0] % 31 == 0 for f in shared[31])
    assert deletion(hs, artificial, shared) == {2}
    # All-shared row 2 survives at a shallower centre, with witnesses
    # outside the selected subset. Never recompute privacy after deletion.
    shallow = 16581375+31**4
    assert shift(hs[2], shallow)[0] == 31**4 and shift(hs[3], shallow)[0] % 31 == 0
    assert not deletion(hs, shallow, shared)
    # Also check an empty prime set and a batch with no remaining row.
    assert not deletion(hs, J, [])
    assert deletion({2: hs[2]}, artificial, [31]) == {2}
    print(f"shared={shared} private rows={sorted(f for f in hs if supports[f]-shared.keys())} "
          f"bad E={sorted(bad)} E'={sorted(twisted_bad)} kept={len(union-bad)}/{len(union)} "
          "deleted=0 synthetic deleted=[2]")
    # Explicit fixed ell, increasing thickness a < ell in the height majorant.
    ell = 1009
    certify_prime(ell)
    print("ratios of sublattice upper bounds at a*ell versus ell:",
          [(a, round(sum(divisors(a))*log(2*a*ell)/log(2*ell), 3))
           for a in (1, 31, 31**2)])


if __name__ == "__main__":
    check_towers()
    check_orders()
    check_batch()
    print("Round 3: all checks passed.")
