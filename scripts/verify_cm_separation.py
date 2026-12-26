"""Small CM separation check, Python standard library only. N = |D|."""
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import combinations
from math import gcd, isqrt, log, prod

getcontext().prec = 80
PI = Decimal("3.141592653589793238462643383279502884197169399375105820974944592307816406286209")
DS = (-3,-4,-7,-8,-11,-12,-15,-16,-19,-20,-27,-28,-36,-43,-67,-163)


def j_series(n):
    # Integer coefficients of q*j = E4^3 / product (1-q^k)^24.
    e = [1] + [240 * sum(d**3 for d in range(1,k+1) if k%d == 0)
               for k in range(1,n+1)]
    c = e
    for _ in range(2):
        c = [sum(c[i]*e[k-i] for i in range(k+1)) for k in range(n+1)]
    for k in range(1,n+1):
        for _ in range(24):
            for i in range(k,n+1):
                c[i] += c[i-k]
    return c


def hilbert(D, series):
    # All reduced primitive forms here have real j and q/|q| in {1,-1,i,-i}.
    roots = []
    for a in range(1, isqrt(-D//3)+1):
        for b in range(-a+1,a+1):
            c, rem = divmod(b*b-D,4*a)
            if rem or c < a or (a == c and b < 0) or gcd(a,b,c) != 1:
                continue
            assert (2*b)%a == 0 and (b in (0,a) or a == c)
            r = (-PI*Decimal(-D).sqrt()/a).exp()
            v = Decimal(0)
            for i in reversed(range(len(series))):
                v = v*r + series[i]*(1,0,-1,0)[((i-1)*2*b//a)%4]
            roots.append(v/r)
    assert len(roots) in (1,2)
    coeff = [-sum(roots)] + ([prod(roots)] if len(roots)==2 else [])
    assert all(abs(x-round(x)) < Decimal("1e-35") for x in coeff)
    return (1, *map(round,coeff))


def differences(F,G):
    # Ascending coefficients of product (T - alpha + beta).
    if len(F) > len(G):
        return [(-1)**i*c for i,c in enumerate(differences(G,F))]
    b = F[1]
    if len(G)==2:
        return [b-G[1],1]
    _, d, e = G
    if len(F)==2:
        return [b*b-d*b+e,2*b-d,1]
    # Norm of F(T+beta) = U + V*beta, beta^2 = -d*beta-e.
    u, v = F[2]-e, b-d
    return [u*u-d*u*v+e*v*v, 2*b*u-d*(2*u+b*v)+4*e*v,
            b*b+2*u-d*(2*b+v)+4*e, 2*v, 1]


def factors(n):
    n = abs(n)
    assert n
    p = 2
    while p*p <= n:
        k = 0
        while n%p == 0:
            n //= p
            k += 1
        if k:
            yield p,k
        p += 1 if p == 2 else 2
    if n > 1:
        yield n,1


def vp(x,p):
    k = 0
    while x%p == 0:  # called only for nonzero coefficients
        x //= p
        k += 1
    return k


def valuations(poly,p):
    hull = []
    for i,c in enumerate(poly):
        if not c:
            continue
        y = vp(c,p)
        while len(hull) >= 2:
            (a,b),(s,t) = hull[-2:]
            if (t-b)*(i-s) < (y-t)*(s-a):
                break
            hull.pop()
        hull.append((i,y))
    return [Fraction(b-t,s-a) for (a,b),(s,t) in zip(hull,hull[1:])
            for _ in range(s-a)]


def main():
    series = j_series(200)
    H = {D:hilbert(D,series) for D in DS}
    # Independent exact reference values, in DS order, descending coefficients.
    cubes = (0,12,-15,20,-32,None,None,66,-96,None,None,255,None,-960,-5280,-640320)
    for D,z in zip(DS,cubes):
        if z is not None:
            assert H[D] == (1,-z**3), D
    assert H[-12] == (1,-54000)
    assert H[-27] == (1,12288000)
    assert H[-15] == (1,191025,-121287375)
    assert H[-20] == (1,-1264000,-681472000)
    assert H[-36] == (1,-153542016,-1790957481984)
    cases = []
    for D,F in H.items():
        print(f"H[{D}] = {F}")
        if len(F)==3:
            cases.append((D,D,[F[1]**2-4*F[2],1]))
    cases.extend((D,E,differences(H[D],H[E])) for D,E in combinations(DS,2))
    best = (0,)
    pairs = 0
    for D,E,poly in cases:
        pairs += len(poly)-1
        base = 4*D*E
        info = []
        for p,k in factors(poly[0]):
            vals = [Fraction(k,2)] if D==E else valuations(poly,p)
            assert sum(vals)*(2 if D==E else 1) == k
            v = max(vals)
            assert p**v.numerator <= base**(24*v.denominator)
            best = max(best,(float(v)*log(p)/log(base),D,E,p,v))
            info.append(f"{p}^{k}:[{','.join(map(str,vals))}]")
        print("disc" if D==E else "res",D,E,*info)
    ratio,D,E,p,v = best
    print(f"Preliminary 24 log(4P) bound passed: {pairs} pairs. max ratio = {ratio:.15f}, D={D},{E}, p={p}, v={v}")


if __name__ == "__main__":
    main()
