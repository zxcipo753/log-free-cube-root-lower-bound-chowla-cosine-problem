#!/usr/bin/env python3
"""Exact checks for A Log-Free Cube-Root Lower Bound for Chowla's Cosine Problem.

Run with Python 3.8 or later. These checks use integers and rational numbers.
They illustrate finite identities and check constants. The continuum
estimates and the general results are proved in the accompanying paper.
"""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, factorial


def check(test, detail="failed invariant"):
    if not test:
        raise AssertionError(detail)


def constant_checks():
    """Check the numerical slack in the proof without forming huge powers."""
    # Upper bounds for pi and e, and a lower bound for sqrt(2).
    pi_hi, e_hi, root_lo = Q(22, 7), 3, Q(7, 5)
    check(root_lo**2 < 2)
    check(2*(3*pi_hi/4) < 5)
    check(4*(3*pi_hi+(3*pi_hi/4)**2) < 64)
    check(4*64 == 256 and 4*2*pi_hi*(2*5+2*64) < 4096)
    check(256//16 == 16 and 4096//16 == 256)
    check(4*256 == 1024)
    c1 = 1 << 13
    check(8+3+4*(2*512+2*32) < c1)
    # Count modes by residue, using pi > 3.
    check(3*Q(4, 3)**2 < 3**2)
    check(2*8*e_hi < 64)
    delta, left, right = Q(1, 4096), 8, 14
    eps, radius = Q(1, 256), 1 << 14
    offsets = left+right+1
    check(34*delta <= Q(1, 8)**2)
    check(4*pi_hi/(1 << left)+Q(3, 1 << (right//2))/(root_lo-1) < Q(1, 8))
    check(offsets == 23 and offsets*eps <= Q(1, 8))
    check(Q(32, radius) == eps/2)
    check((1 << (right+1))+4*radius <= 1 << 17)
    check(delta/(1+2*radius*(1 << left)) >= Q(1, 1 << 36))
    check(3+2*radius*(1 << left) <= 1 << 24)
    r = 1 << 23
    check((64 << 36) == 1 << 42)
    check(2*(1 << 12)*(1+2*pi_hi*(1 << 17)) <= 1 << 34)
    check(2*pi_hi*e_hi*(1 << 17)/r <= Q(1, 2))
    check(34-r <= -9 and Q(1, 1 << 9) == eps/2)
    log_b, log_c0 = 12+42*r, 1 << 30
    check(Q(8, 5) <= 2 and 1+Q(16, 5) <= 5 and 4+25 <= 32)
    check(offsets <= 1 << 5)
    check(5+2*(5+log_b) == 39+84*r <= 128*r == log_c0)
    check(Q(16, 32) == Q(1, 2) and 20*32 == 640)
    check(8*(9+640*c1**2) < 1 << 40 and 40 < log_c0)
    # The scalar argument has N=2*n and m=2*M(A).
    check(7**2*150 == 7350 and 7350*2**3 == 2*29400)
    print("kernel, localization, absorption and scalar constants passed")


def resolvent_checks():
    """Exact checks of algebra in the resolvent arguments."""
    coeff = [Q(0)]*6
    for k, a in enumerate([1, 2, Q(2, 3), Q(1, 4)], 1):
        coeff[k-1] -= a
        coeff[k] += 2*a
        coeff[k+1] -= Q(k, k+2)*a
    check(coeff == [-1, 0, 3, Q(1, 12), Q(1, 10), -Q(1, 6)])
    check(coeff[-1] < 0 < min(coeff[3], sum(coeff[3:])))
    check(Q(1, 2)*Q(1, 4) == Q(3, 4)*Q(1, 6))
    check(36*(1-Q(1, 9)-Q(3, 4)) == 5)
    check(36*(1-Q(2, 9)) == 28 and 36*Q(1, 9) == 4)
    check(sum(Q(29, 10)**j/factorial(j) for j in range(9)) > 18)
    check(28*Q(29, 10)+Q(4*17, 18) < 5*17)
    check(3*17 == 51 and 51*2**3 == 204*2)
    # Check polynomial identities beyond their respective degrees.
    for i in range(6):
        s = Q(i, 5)
        check((1+2*s)*(2+s)-9*s == 2*(1-s)**2)
        check(2*(1-s)**4-3*s+18*s**3 ==
              Q(34, 27)-Q(23, 3)*s+12*s**2
              + 10*(s-Q(1, 3))**2*(s+Q(2, 3))+2*s**4)
        check((Q(1, 4)+Q(3, 4)/(1+4*s))/(1+s) == 1/(1+4*s))
    check(Q(23, 3)**2-4*12*Q(34, 27) < 0)
    root_hi = Q(99, 70)
    check(root_hi**2 > 2)
    check(Q(4, 27)-Q(1, 8) == Q(5, 216))
    check((1-Q(1, 1024))*Q(4, 27) > Q(1, 8)+(root_hi+Q(1, 18))/64)
    eps = Q(1, 65)
    check((1+eps)/(1-eps) == Q(33, 32))
    check(Q(33, 32)*eps**2/(1-eps**2) == Q(1, 64)**2)
    for a in product((64, 65, 66), repeat=5):
        mu = Q(sum(x*x for x in a), sum(a))
        c = [x/mu for x in a]
        mass = sum(x*x for x in c)
        check(sum(c) == mass)
        check(64**2*sum(x*x*(x-1)**2 for x in c) <= mass)
    print("resolvent, height, Hessian and coefficient checks passed")


def chain_checks():
    """A two-state reversible model of the conditional expectations."""
    def average(v, sign, multiplier):
        return (v[0]+v[1]+sign*multiplier*(v[1]-v[0]))/2

    def phi(a, x):
        return (x*x-max(x-a, 0)**2)/2

    times = [Q(1, 4), Q(1, 2), Q(1), Q(2), Q(4)]
    r = [1/(1+t*t) for t in times]
    p = [Q(1, 4)+Q(3, 4)*a for a in r[1:]]
    check(all(x*y == z for x, y, z in zip(r, p, r[1:])))
    for f, w in product([(0, 8), (1, 3), (2, 2)], [(1, 0), (0, 3), (2, 2)]):
        gap = actual = bound = total = 0
        for path in product((-1, 1), repeat=len(r)):
            prob = Q(1, 2)
            for x, y, b in zip(path, path[1:], p):
                prob *= (1+x*y*b)/2
            total += prob
            u = [average(f, x, a) for x, a in zip(path, r)]
            z = [average(w, x, a) for x, a in zip(path, r)]
            partial = 0
            for i, b in enumerate(p):
                level = 2*max(z[i+1:])
                values = [phi(level, average(f, x, r[i])) for x in (-1, 1)]
                conditional = average(values, path[i+1], b)-phi(level, u[i+1])
                check(conditional >= 0)
                gap += prob*conditional
                partial += phi(level, u[i])-phi(level, u[i+1])
            check(partial <= 2*u[0]*max(z))
            actual += prob*partial
            bound += prob*2*u[0]*max(z)
        check(total == 1 and 0 <= actual == gap <= bound)
    print("reverse conditional expectations and threshold telescoping passed")


def phase_checks():
    """Check the numerical estimates and the nonsymmetric triangle expansion."""
    check(Q(5, 24)**2*24 > 1 and 3**2 < 12)
    check(Q(1, 2)+Q(5, 24)+Q(1, 24*3) < Q(3, 4))
    for j in range(5):
        x = Q(j, 4)
        check(Q(1, 24)-x/3+2*x*x/3 == (1-4*x)**2/24)
        check((1-x*x/2)**2+x*x/4 == 1-x*x*(3-x*x)/4)
    check(Q(3, 8)+Q(1, 2) == Q(7, 8))
    check(Q(1, 64)/(Q(7, 8)+Q(1, 6)) == Q(3, 200))
    check(sum(Q(6)**j/factorial(j) for j in range(14)) > 401)
    check(6 == Q(3*400, 200) and Q(22, 7)**2 < 10)
    check(8000*4 == 4000*8 == 32000 < 14**4)
    # On Z/5 use counting measure, without normalizing by the group order.
    # The fields need no spectral constraints for the square expansion.
    u, H, r = (2, 3, 5, 1, 4), (7, 2, 3, 3, 2), (0, 1, -2, 2, -1)
    n = len(u)
    check(any(u[i] != u[-i] for i in range(n)))
    check(all(H[i] == H[-i] and r[i] == -r[-i] for i in range(n)))
    cases = nonzero = 0
    for q in product((-1, 0, 1), repeat=n):
        diag = pair = cross = third = 0
        direct = [0, 0, 0]
        for i, j in product(range(n), repeat=2):
            mass = u[i]*u[j]*H[i-j]
            diag += mass*q[i]**2
            pair += mass*q[i]*q[j]
            cross += mass*q[i]*r[i-j]
            third += mass*r[i-j]**2
            for k, z in enumerate((-1, 0, 1)):
                direct[k] += mass*(q[i]-q[j]-z*r[i-j])**2
        check(direct == [2*(diag-pair)-4*z*cross+z*z*third for z in (-1, 0, 1)])
        check(2*cross**2 <= (diag-pair)*third)
        cases += 1
        nonzero += int(cross != 0)
    check(cases == 243 and nonzero > 0)
    print("phase triangle tests", cases, "nonzero cross terms", nonzero)


def amplitude_checks():
    """Heights in a single smoothing and the fourth-moment normalization."""
    # 3(2+a)(1+a+a^2/2)-5(1+a)^2 = 1-a+a^2+3a^3/2.
    for a in (Q(0), Q(1, 4), Q(1, 2), Q(1)):
        check(3*(2+a)*(1+a+a*a/2)-5*(1+a)**2 == 1-a+a*a+3*a**3/2)
    check(4*Q(22, 7)**2*Q(3, 5)*Q(99, 70)*2 < 68)
    check(68+Q(1, 2) < 69)
    check(Q(1, 56)-Q(69, 4096) > Q(1, 1024))
    check(sum(Q(139, 200)**j/factorial(j) for j in range(6)) > 2)
    check(10001 < 2**14 and 14*Q(139, 200) < Q(10000, 1024))
    check(50000*16 < 30**4)
    cases = 0
    for p in product((16383, 16384, 16385), repeat=5):
        s2, s4, s6 = [sum(a**i for a in p) for i in (2, 4, 6)]
        # x_a is the square of a normalized amplitude.
        x = [Q(a*a*s2, s4) for a in p]
        check(sum(x) == sum(t*t for t in x))
        ratio = sum(t*(t-1)**2 for t in x)/sum(x)
        check(ratio == Q(s2*s6, s4*s4)-1 <= Q(1, 2**24))
        cases += 1
    # For the two consecutive sign polynomials the sum of autocorrelations
    # has no nonzero lags. The corresponding modulus bound holds for all x.
    p = q = [1]
    for j in range(9):
        size = 2**j
        check(len(p) == len(q) == size)
        for k in range(size):
            check(sum(p[i]*p[i+k]+q[i]*q[i+k] for i in range(size-k))
                  == (0 if k else 2*size))
        p, q = p+q, p+[-z for z in q]
    print("amplitude normalizations", cases, "and consecutive sign blocks through 256")


def autocorr(v):
    """Integer lag -> sum_j v[j] v[j+lag]."""
    r = Counter()
    for i, x in v.items():
        for j, y in v.items():
            r[j-i] += x*y
    return r


def rayleigh(a, v):
    r = autocorr(v)
    check(r[0] > 0 and all(x > 0 for x in a))
    numerator = -sum(r[x] for x in a)
    check(numerator > 0)
    return Q(numerator, r[0])


def controls():
    for k in range(1, 17):
        a = set(range(1, 2*k*k, 2))
        v = {i: 1 for i in a}
        v[0] = -k
        star = rayleigh(a, v)
        check(4*star**2 == len(a) and star == Q(k, 2))
        w = {s*k+i: b for s, b in [(0, 2), (2, -3), (4, 2)]
             for i in range(k)}
        # A star centred at zero has at most one independent positive
        # leaf in this interval. Signed leaves can include both endpoints.
        interval = set(range(1, 3*k+1))
        check(all(y-x in interval for x, y in combinations(sorted(interval), 2)))
        check({-3*k, 3*k} <= (interval | {-x for x in interval}))
        check(6*k not in interval)
        blocks = rayleigh(interval, w)
        check(blocks == Q(7*k+17, 34))
    for m in range(2, 13):
        d = [1 << j for j in range(m)]
        a = {y-x for x, y in combinations(d, 2)}
        check(len(a) == m*(m-1)//2)
        r = autocorr(dict.fromkeys(d, 1))
        check(r[0] == m and all(r[x] == r[-x] == 1 for x in a))
    print("star and interval tests k=1..16, powers of two r=2..12")


def block_checks():
    """Cross-check signed matrix entries against actual overlapping vectors."""
    cases = 0
    for a in ({1, 3, 7}, {1, 2, 3, 4, 5}, {3, 4, 10, 12}):
        s = a | {-x for x in a}
        for base in ({0, 1, 2, 3}, {-4, 0, 2, 4, 9}):
            r = autocorr(dict.fromkeys(base, 1))
            centers = (-3, -1, 0, 2, 4)
            for weights in product((-1, 0, 1), repeat=len(centers)):
                v = Counter()
                for u, b in zip(centers, weights):
                    for x in base:
                        v[u+x] += b
                rv = autocorr(v)
                gram = edge = 0
                for u, b in zip(centers, weights):
                    for w, c in zip(centers, weights):
                        gram += b*c*r[u-w]
                        edge += b*c*sum(r[u-w+t] for t in s)
                check((gram, edge) == (rv[0], 2*sum(rv[t] for t in a)))
                cases += 1
    print("overlapping signed block forms", cases)


def obstruction_checks():
    """Check the residues and counting bounds in the cubic-defect example."""
    for r in range(4, 19):
        p = r+1
        d = [p**j for j in range(r)]
        s = {x-y for x in d for y in d if x != y}
        check(len(s) == r*(r-1))
        check([x % (r*r) for x in d] == [1+r*j for j in range(r)])
        if r <= 9:
            # Independent counts, via signed pair sums and via multisets.
            pair = Counter(x+y for x in s for y in s)
            zero_quads = sum(n*pair[-x] for x, n in pair.items())
            full = Counter(sum(vals) for vals in product(d, repeat=4))
            check(zero_quads <= sum(n*n for n in full.values())
                  <= factorial(4)*r**4)
    print("exact zero and ordered differences r=4..18, fourth moments r=4..9")


def endpoint_checks():
    """Auxiliary Sidon examples from j -> 2*p*j + (j*j mod p)."""
    cases = 0
    for p in range(11, 258, 2):
        if any(p % k == 0 for k in range(2, p) if k*k <= p):
            continue
        d = [2*p*j + j*j % p for j in range(p)]
        a = set()
        wide = 0
        for i, j in combinations(range(p), 2):
            x = d[j]-d[i]
            check(0 < x < 2*p*p and (x+p)//(2*p) == j-i)
            check(x % p == (j-i)*(j+i) % p)
            a.add(x)
            if 4*i < p and 4*j >= 3*p:
                wide += 1
                check(2*x >= p*p)
        check(len(a) == p*(p-1)//2 and 32*wide >= p*p)
        check(Q(p*p, 2)-p >= Q(p*p, 3))
        cases += 1
    print("endpoint construction, primes in [11,257]", cases)


def sign_control():
    """Auxiliary two-frequency test for odd signs.

    For A={1,2} and t=cos(theta), f=4*(t+1/4)^2. Split the integrals
    of f and 2*t*f over [-1,1] at r, with opposite signs on each side.
    Their signed moments L1,L2 give V=L1^2+L2^2. Its derivative is
    -16*(r+1/4)^2*(L1+2*r*L2). Isolate its interior maximum, checking
    endpoints as well, and test three iterations r -> -L1/(2*L2).
    """
    def moments(r):
        return (2-Q(8, 3)*r**3-2*r**2-r/2,
                Q(9, 2)-4*r**4-Q(8, 3)*r**3-r**2/2)

    def value(r):
        x, y = moments(r)
        return x*x+y*y

    def derivative_factor(r):
        x, y = moments(r)
        return x+2*r*y

    c = (2, Q(17, 2), -2, -Q(11, 3), -Q(16, 3), -8)
    for j in range(6):  # Six points identify this degree-five polynomial.
        r = Q(j, 5)
        check(sum(b*r**i for i, b in enumerate(c)) == derivative_factor(r))
    for side in (1, -1):
        # Coefficients of (1+x)^5 B(side*x/(1+x)).
        b = [sum(c[k]*side**k*comb(5-k, j-k) for k in range(j+1))
             for j in range(6)]
        check(b[0] > 0 > b[5] and all(b))
        check(sum(a*d < 0 for a, d in zip(b, b[1:])) == 1)
    lo, hi = -Q(227111, 10**6), -Q(227110, 10**6)
    check(derivative_factor(lo) < 0 < derivative_factor(hi))
    # L_1 decreases and L_2 increases on the negative half.
    x, y = moments(lo)
    a, b = moments(hi)
    check(x > a > 0 and b > y > 0)
    low, high = a*a+y*y, x*x+b*b
    check(max(value(Q(-1)), value(Q(1))) < low)
    check(Q(2437155, 100000) < low < high < Q(2437156, 100000))
    r = Q(0)
    for j in range(3):
        x, y = moments(r)
        r_next = -x/(2*y)
        check(y > 0 and -1 < r_next < 1 and value(r_next) > value(r))
        r = r_next
    check(lo < r < hi)
    print("two-frequency polynomial test, 24.37155 < max V < 24.37156")


def dyadic_checks():
    """All ternary signed functions on eight atoms, and deeper thin examples."""
    tested = 0
    for v in list(product((-1, 0, 1), repeat=8)) + [
        tuple(((j*j + 3*j) % 11 - 4) if j % q == 1 else 0
              for j in range(1024)) for q in (37, 67, 173, 509)
    ]:
        # Track the Jensen gap and the Haar norm in unnormalized atom units.
        for den in ((4, 8) if len(v) == 8 else (64, 128, 256)):
            nodes = [(int(x != 0), x, 0, 0) for x in v]
            w = 1
            while len(nodes) > 1:
                up = []
                for (l, a, j, h), (r, b, k, g) in zip(nodes[::2], nodes[1::2]):
                    sparse = (l+r)*den <= 2*w
                    car = j+k+(Q((l-r)**2, 2*w) if sparse else 0)
                    haar = h+g+(Q((a-b)**2, 2*w) if sparse else 0)
                    check(den*car <= 4*(l+r))
                    up.append((l+r, a+b, car, haar))
                w *= 2
                nodes = up
            check(den*nodes[0][3] <= 34*sum(x*x for x in v))
            tested += 1
    check(tested == 13134)
    print("Haar and density tree checks", tested)


def group_checks():
    """Finite-group analogues of the convolution and triple inequalities.

    Z/4 x Z/4 makes character arithmetic rational. These are checks of
    algebraic identities, not discretizations certifying circle extrema.
    """
    pts = list(product(range(4), repeat=2))
    n = len(pts)
    neg = [pts.index(((-x) % 4, (-y) % 4)) for x, y in pts]
    diff = [[pts.index(((x-u) % 4, (y-v) % 4)) for u, v in pts]
            for x, y in pts]
    phase = [[(x*u+y*v) % 4 for x, y in pts] for u, v in pts]
    co = [[(1, 0, -1, 0)[p] for p in row] for row in phase]
    si = [[(0, 1, 0, -1)[p] for p in row] for row in phase]
    reps = [i for i in range(n) if i < neg[i]]
    sizes = [0, 0, 0, 0]
    backgrounds = 0

    def av(v):
        return Q(sum(v), n)

    def tail(v):
        # Parseval outside {0} union S, independent of convolution.
        total = 0
        for k in range(1, n):
            if k not in s:
                for row in (co[k], si[k]):
                    total += Q(sum(x*y for x, y in zip(row, v)), n)**2
        return total

    for mask in range(1, 1 << len(reps)):
        chosen = [k for j, k in enumerate(reps) if mask & (1 << j)]
        s = set(chosen) | {neg[k] for k in chosen}
        raw = [sum(co[k][i] for k in s) for i in range(n)]
        m = -min(raw)
        f = [x+m for x in raw]
        check(m >= 1 and av(f) == m and min(f) == 0)
        for i in range(n):
            check(av(f[j]*f[diff[i][j]] for j in range(n)) == f[i]+m*m-m)
        # The equal-sign indicator for a triple (x,y,z) is
        # (1 + xy + yz + zx)/4. Each pair contributes minus the energy
        # of the projection of f*w on S, by reflection and oddness.
        # At a fixed point of negation a sign has mean zero. Use a fresh
        # fair sign for every occurrence, so the pair products have that
        # conditional expectation. Count equal triples independently.
        tri = [(i, j, diff[neg[i]][j]) for i, j in product(range(n), repeat=2)]
        for choices in product((-1, 1), repeat=len(reps)):
            w = [0]*n
            for i, value in zip(reps, choices):
                w[i], w[neg[i]] = value, -value
            l8 = 0
            for i, j, k in tri:
                x, y, z = w[i], w[j], w[k]
                equal8 = ((1+x)*(1+y)*(1+z)+(1-x)*(1-y)*(1-z))
                l8 += f[i]*f[j]*f[k]*equal8
            jn2 = sum(sum(a*b*c for a, b, c in zip(row, f, w))**2
                      for h in s for row in (co[h], si[h]))
            check(l8 == 2*((m**3+len(s))*n*n - 3*jn2))
            backgrounds += 1
        # Odd vector in the projected subspace.
        g = [(sum(si[k][i] for k in chosen),
              sum((-1)**k*si[k][i] for k in chosen)) for i in range(n)]
        for case in range(2):
            # Rational parametrization with u^2=f^2+b_1^2+b_2^2.
            u, b = [], []
            for i, x in enumerate(f):
                v, w = (Q(z, 3*len(chosen)) for z in g[i])
                if case:
                    v, w = Q(si[1][i], 3), Q(si[4][i], 4)
                d = 1-v*v-w*w
                check(d > 0)
                u.append(x*(2-d)/d)
                b.append((2*x*v/d, 2*x*w/d))
            norm = [x*x+y*y for x, y in b]
            for i in range(n):
                check(u[i]**2 == f[i]**2+norm[i])
                check(b[neg[i]] == tuple(-x for x in b[i]))
            e = av(sum((x-y)**2 for x, y in zip(bi, gi))
                   for bi, gi in zip(b, g))
            qb = sum(tail(col) for col in zip(*b))
            qu = tail(u)
            D = Q(0)
            for i, j in product(range(n), repeat=2):
                dot = sum(x*y for x, y in zip(b[i], b[j]))
                bracket = u[i]*u[j]-f[i]*f[j]-dot
                check(bracket >= 0)
                D += f[diff[i][j]]*bracket
            D /= n*n
            cost = av(u)**2-m*m
            check(D == (m-1)*cost+qb-qu and 0 <= D <= m*cost+e)
            marginal = av(f[i]*(f[i]+m*m-m)*norm[i]/u[i]**2 if u[i] else 0
                          for i in range(n))
            overlap = av(min(x*x, y) for x, y in zip(f, norm))
            check(2*D >= marginal >= overlap/2)
            check(av(min(x*x, y*y+z*z) for x, (y, z) in zip(f, g))
                  <= 8*m*cost+10*e)
            sizes[0] += 1
            sizes[1] += int(qb > 0)
            sizes[2] += int(qu > 0)
            sizes[3] += int(marginal > 0)
    check(sizes == [126, 107, 126, 126] and backgrounds == 4032)
    print("finite-group forms (total, Qb nonzero, Qu nonzero, overlap)", *sizes)
    print("finite-group signed triangle backgrounds", backgrounds)


def deep_tree_checks():
    # 2^20 equal atoms. A nonempty path crosses the sparse cutoff eight times.
    n, den = 1 << 20, 4096
    counts = [256, 192, 64, 48, 16, 12, 4, 3, 1]
    e = [0]
    for k, (p, q) in enumerate(zip(counts, counts[1:])):
        half = n >> (k+1)
        e.extend(half+(i*half)//(p-q) for i in range(p-q))
    check(len(set(e)) == len(e) == counts[0])
    for k, count in enumerate(counts):
        check(sum(x < n >> k for x in e) == count)
        check((den*count <= n >> k) == (k % 2 == 0))
    for vals in ([1]*len(e), [(-1)**i for i in range(len(e))],
                 [(17*i+3) % 13-6 for i in range(len(e))]):
        # E need not be the minimal support. Scale energies by n in atom units.
        energy = sum(x*x for x in vals)
        full = sparse = 0
        car = Counter()
        for k in range(19, -1, -1):
            width = n >> k
            mass, diff, coef = Counter(), Counter(), Counter()
            for x, h in zip(e, vals):
                i, j = divmod(x, width)
                sign = 1 if j < width//2 else -1
                mass[i] += 1
                diff[i] += sign
                coef[i] += sign*h
            for i, size in mass.items():
                term = coef[i]**2*(n//width)
                full += term
                car[k, i] = car[k+1, 2*i]+car[k+1, 2*i+1]
                if den*size <= width:
                    sparse += term
                    car[k, i] += diff[i]**2*(n//width)
                check(den*car[k, i] <= 4*n*size)
        check(full+sum(vals)**2 == n*energy)
        ratio = Q(den*sparse, n*energy)
        check(0 < ratio <= 34)
        print("Haar sparse energy / (delta * energy)", ratio)


def truncation_checks():
    """A finite example with both a nonempty tail and discarded energy.

    The illustrative value L=32 is specific to this auxiliary field.
    The proof on the circle uses L=32*C_0*C_1 and G=Tf.
    """
    # Counting measure divided by n. S omits exactly the four characters
    # of Z/n factoring through Z/4. The nonconstant omitted modes form Q.
    n, m, scale = 1044, 4, 300
    N = n-4
    f = [n*(x == 0)+4*(x % 4 != 0) for x in range(n)]
    g = [0]*n  # g, b and u are stored multiplied by 300.
    for x, value in zip((1, 5, 9, 2, 6, 10), (179998, -89999, -89999, 16133, 79, 8)):
        g[x], g[-x] = value, -value
    check(min(f) == 0 and sum(f) == n*m and sum(t*t for t in f) == n*(m*m+N))
    check(all(sum(g[i::4]) == 0 for i in range(4)))
    check(sum(t*t for t in g) == n*scale**2*N)
    L = 32
    cutoff = L*m*m
    H = [i for i in range(n) if abs(g[i]) > scale*cutoff]
    check(H == [1, n-1])
    b = [t if i in H else 0 for i, t in enumerate(g)]
    u = [180002 if i in H else scale*f[i] for i in range(n)]
    check(all(t*t == (scale*x)**2+y*y for x, y, t in zip(f, b, u)))
    q = [1 if v > 0 else -1 if v < 0 else 0 for v in b]
    qscale = Q(179998, 180002)  # b/u equals q times qscale.

    def tail(v):
        # Orthogonal projection onto functions of the residue minus the mean.
        return Q(4*sum(sum(v[i::4])**2 for i in range(4))-sum(v)**2, (n*scale)**2)

    qb, qu = tail(b), tail(u)
    check(qb > 0 and qu > 0 and tail(g) == 0)
    cost = Q(sum(u), n*scale)**2-m*m
    err = Q(sum((x-y)**2 for x, y in zip(b, g)), n*scale**2)
    check(0 < err < N)
    for s in set(map(abs, g)):
        check(s*sum(abs(y) >= s for y in g) <= n*scale*m)
    check(err <= 2*m*cutoff and len(H)*cutoff <= m*n)
    check(m*cost <= m**3+Q(2*N, L))

    D = reflected = wrong = mass = pair = singleton = residual = 0
    for i in range(n):
        convolution = 0
        for j in range(n):
            k = (-i-j) % n
            weight = f[i]*f[j]*f[k]
            common = u[i]*u[j]-scale**2*f[i]*f[j]
            dot = b[i]*b[j]
            convolution += f[j]*f[i-j]
            D += f[i-j]*(common-dot)
            reflected += f[k]*(common+dot)
            wrong += f[k]*(common-dot)
            mass += weight
            pair += weight*(q[i]+q[j])**2
            singleton += weight*q[i]**2
            residual += weight*(q[i]+q[j]+q[k])**2
        check(convolution == n*(f[i]+m*m-m))
    check(mass == (m**3+N)*n*n)
    check(D == reflected and D != wrong)
    check(3*pair == 3*singleton+residual and residual > 0)
    check(singleton == n*sum(t*(t+m*m-m)*x*x for x, t in zip(q, f)))
    D = Q(D, (n*scale)**2)
    check(D == (m-1)*cost+qb-qu and D <= m*cost+err)
    check(D != m*cost+qb-qu and D != (m-1)*cost+qb)

    def overlap(v):
        return Q(sum(min((scale*x)**2, y*y) for x, y in zip(f, v)), n*scale**2)

    pair_mean = qscale**2*Q(pair, n*n)
    marginal = qscale**2*Q(singleton, n*n)
    check(2*D >= pair_mean >= marginal >= overlap(b)/2 > 0)
    check(0 < overlap(g) <= 8*m*cost+10*err)
    print("Z/1044", n*n, "ordered pairs, retained", len(H), "points")
    check(D == Q(50046769201, 1532722500))
    print("defect", D, "discarded energy", err)


if __name__ == "__main__":
    constant_checks()
    resolvent_checks()
    chain_checks()
    phase_checks()
    amplitude_checks()
    controls()
    block_checks()
    obstruction_checks()
    dyadic_checks()
    deep_tree_checks()
    group_checks()
    truncation_checks()
    endpoint_checks()
    sign_control()
    print("All checks passed.")
