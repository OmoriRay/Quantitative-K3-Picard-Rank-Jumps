"""Finite arithmetic certificates for Sections 4-7. Run with Python >= 3.11."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations, product
from math import factorial, gcd, isqrt, lcm, log, exp, prod
from random import Random

rng = Random(26)
checks = 0
primes = (3, 5, 11)


def check(condition, message="certificate failed"):
    global checks
    if not condition:
        raise AssertionError(message)
    checks += 1


def det(matrix):
    """Fraction-free Bareiss elimination, including late row interchanges."""
    a = [list(row) for row in matrix]
    sign = prev = 1
    for k in range(len(a) - 1):
        pivot = next((i for i in range(k, len(a)) if a[i][k]), None)
        if pivot is None:
            return 0
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            sign = -sign
        for row in a[k+1:]:
            for j in range(k+1, len(a)):
                row[j], rem = divmod(a[k][k]*row[j] - row[k]*a[k][j], prev)
                if rem:
                    raise ArithmeticError("inexact Bareiss division")
        prev = a[k][k]
    return sign * a[-1][-1]


def minors(a, k):
    for rows in combinations(a, k):
        for cols in combinations(range(len(a[0])), k):
            yield det([[r[j] for j in cols] for r in rows])


def smith_factors(a):
    # Determinantal divisors, independent of the row/column construction.
    prev = 1
    for k in range(1, min(len(a), len(a[0])) + 1):
        d = gcd(*minors(a, k))
        if not d:
            break
        yield d // prev
        prev = d


def diag(values):
    return [[x if i == j else 0 for j in range(len(values))]
            for i, x in enumerate(values)]


def add(x, c, y):
    return [a + c*b for a, b in zip(x, y)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def pairing(x, y):
    return x[0]*y[1] + x[1]*y[0] + dot(x[2:], y[2:])


def matrix(vectors, form):
    return [[form(x, y) for y in vectors] for x in vectors]


def hyperbolic_basis(b):
    # Alternate integral orthogonal transvections fixing opposite isotropic lines.
    w, eta, *comp = diag([1]*(b+2))
    for _ in range(4):
        u = [2*rng.choice((-2, -1, 1, 2)) for _ in comp]
        v = [dot(u, col) for col in zip(*comp)]
        w = add(add(w, 1, v), -dot(u, u)//2, eta)
        comp = [add(x, -c, eta) for x, c in zip(comp, u)]
        w, eta = eta, w
    return w, eta, comp


def crystal():
    for b in range(3, 20):
        for _ in range(3):
            w, partner, comp = hyperbolic_basis(b)
            e0 = add(partner, rng.randint(1, 9), w)
            eta = add(e0, -Fraction(pairing(e0, e0), 2), w)
            check(eta == partner and any(eta[2:]))
            check(pairing(w, w) == pairing(eta, eta) == 0 and pairing(w, eta) == 1)
            check(all(pairing(x, w) == pairing(x, eta) == 0 for x in comp))
            check(abs(det([w, eta, *comp])) == 1)
            check(matrix(comp, pairing) == diag([1]*b))
            for p, s in product(primes, range(1, 6)):
                c, d = rng.randint(-5, 5), rng.randint(1, 5)
                x = add(add(rng.choice(comp), c, w), p**s*d, eta)
                check(pairing(x, eta) == c and pairing(x, w) == p**s*d)
                check(pairing(add(x, 1, eta), w) % p**s != 0)


def divisible(g, b, q):
    return det(g) % q**max(0, len(g)-b) == 0


def gram():
    check(det([[1, 2, 0], [2, 4, 1], [0, 1, 0]]) == -1)
    check(det([[1, 1], [1, 1]]) == 0)
    for b, p, s, h in product(range(3, 20), primes, range(1, 6), (1, 2)):
        q = p**s
        # Saturation relative to <w,q*eta,U>. In ambient M a full
        # rank filtered sublattice necessarily has index at least q.
        v = diag([1, q] + [1]*b)
        if h == 1:
            v = [add(v[0], 1, v[1]), *v[2:]]
        t = b+h
        for _ in range(t):
            i, j = rng.sample(range(t), 2)
            v[i] = add(v[i], rng.choice((-2, -1, 1, 2)), v[j])
        for index in (1, p*p):
            rows = [[index*x for x in v[0]], *v[1:]]
            coords = [[x[0], x[1]//q, *x[2:]] for x in rows]
            check(all(x[1] % q == 0 for x in rows))
            # For h=1 columns 0 and 1 coincide, so a single minor suffices.
            check(abs(det([x if h == 2 else x[:1]+x[2:] for x in coords])) == index)
            g = matrix(rows, pairing)
            check(divisible(g, b, q))
            check(det(g) == (2*q if h == 1 else -q*q)*index**2)


def smith():
    for p, a, b in product(primes, range(3), range(3)):
        x, y = p**min(a, b), p**max(a, b)
        m = [[x, x], [2*x, 2*x+y], [3*x, 3*x+y]]
        check(list(smith_factors(m)) == [x, y])
        for s in range(1, 6):
            q = p**s
            # Image size modulo q from the cokernel of [m | qI].
            aug = [r+e for r, e in zip(m, diag([q]*3))]
            index = q**3 // gcd(*minors(aug, 3))
            check(index == p**sum(max(0, s-i) for i in (a, b)))
            if a == b == 2 and s <= 2:
                check(index == 1 < q)
            if a == b == 0:
                check(index > q)


def elementary(g, p):
    factors = list(smith_factors(g))
    return (len(factors) == len(g) and factors.count(p) >= 2
            and all(d in (1, p) for d in factors))


def artin():
    for p in primes:
        for n, sigma in ((5, 1), (6, 2), (6, 3)):
            d = [1]*(n-2*sigma) + [p]*(2*sigma)
            rows = diag([1]*n)
            for i in range(1, n):
                rows[i] = add(rows[i], 2, rows[i-1])
            g = matrix(rows, lambda x, y: dot([a*b for a, b in zip(d, x)], y))
            check(elementary(g, p) and list(smith_factors(g)) == d)
            for minor in minors(g, n-1):
                check(minor % p == 0)
        bad = diag([1]*5 + [p*p])
        check(det(bad) == p*p and not elementary(bad, p))
        check(any(m % p for m in minors(bad, 5)))


def gram_divisor(b, j, q):
    return (2 if j % 2 else 1)*q**(j-b)


def hadamard(j, divisor, delta2):
    return delta2 >= Fraction(divisor, 2**j)


def synthetic_bounds():
    # Rational thresholds for the numerical implication only.
    for b, h in product(range(3, 20), (1, 2)):
        j = b+h
        divisor = gram_divisor(b, j, 25)
        threshold = Fraction(25**h, 2**(j-j%2))
        check(hadamard(j, divisor, threshold))
        check(not hadamard(j, divisor, threshold/2))


def integral_bounds():
    # Orthogonal sums of A2 planes and a line of norm q. Each plane
    # has integral minimum 1 attained by both basis vectors.
    for b, p, s in product(range(4, 20, 2), primes, range(1, 6)):
        q = p**s
        g = diag([2]*b+[2*q])
        for i in range(0, b, 2):
            g[i][i+1] = g[i+1][i] = -1
        divisor = gram_divisor(b, b+1, q)
        check(divisor == 2*q and gcd(q, 2) == 1)
        check(det(g) == 3**(b//2)*divisor and det(g) % (4*q) != 0)
        check(det(g) <= 2**(b+1)*q and hadamard(b+1, divisor, q))
    # For b=3 an even integral Gram matrix can have odd determinant.
    g = [[2, -1, 0, 0], [-1, 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, 6]]
    check(det(g) == 33 and det(g) % gram_divisor(3, 4, 11) == 0)
    for b, h, p, s in product(range(3, 20), (1, 2), primes, range(1, 6)):
        j = b+h
        norms = [1]*b + [p**s]*h
        g = diag([2*x for x in norms])
        divisor = gram_divisor(b, j, p**s)
        check(det(g) % divisor == 0 and det(g) == 2**j*prod(norms))
        check(hadamard(j, divisor, prod(norms)))


def minkowski():
    # Enumerate skew binary forms Q=a(x+cy)^2+d*y^2 and their balls.
    for a, d, c in product(range(1, 5), (1, 3, 9, 25), (-2, 0, 1)):
        g = [[2*a, 2*a*c], [2*a*c, 2*(a*c*c+d)]]
        check(g[0][0] > 0 and det(g) == 4*a*d)
        points = []
        for y in range(-isqrt(32//d), isqrt(32//d)+1):
            for z in range(-isqrt(32//a), isqrt(32//a)+1):
                v = (z-c*y, y)
                q = dot(v, [dot(r, v) for r in g])//2
                if 0 < q <= 32:
                    points.append((q, v))
        points.sort()
        first, u = points[0]
        second = next(q for q, v in points if det([u, v]))
        check([first, second] == sorted((a, d)))
        for Y in range(1, 17):
            count = sum(q <= 2*Y for q, _ in points)
            # Squared summands avoid approximating radicals. The last
            # retained term alone suffices, by the enclosing box.
            terms = [Fraction(Y**j, prod((first, second)[:j]))
                     for j, m in enumerate((first, second), 1) if m <= 2*Y]
            check((not terms) == (count == 0))
            check(count**2 <= (18**len(terms)*terms[-1] if terms else 0))
            if all(isqrt(x)**2 == x for x in (Y, first, second)):
                truncated = sum(Fraction(isqrt(Y)**j, isqrt(prod((first, second)[:j])))
                                for j in range(1, len(terms)+1))
                check(count <= 18*truncated)
    synthetic_bounds()
    integral_bounds()


def vp(x, p):
    k = 0
    while x % p == 0:
        k += 1
        x //= p
    return k


def off_axis(A, p, m):
    # Count by u and common divisibility, with both signs of v.
    total = 0
    radius = isqrt(m//A)
    for u in range(-radius, radius+1):
        z, rem = divmod(m-A*u*u, p)
        v = isqrt(z)
        if not rem and v and v*v == z:
            total += 2*(1+vp(gcd(u, v), p))
    return total


def off_layers(A, p, m):
    # Independent enumeration by depth and nonzero |v| in scaled coordinates.
    step = 1
    while m % (step*step) == 0:
        target = m//(step*step)
        count = 0
        for v in range(1, isqrt(target//p)+1):
            z, rem = divmod(target-p*v*v, A)
            if not rem and isqrt(z)**2 == z:
                count += 4 if z else 2
        yield count
        step *= p


def model_ratio(a, k):
    # At log x = A^a log(2A) the count is A-1. The same limit
    # follows at either Bertrand endpoint. Evaluate in log coordinates.
    log_A = k*log(2)  # A = 2**k
    log_log_x = a*log_A + log(log_A+log(2))
    return (1-exp(-log_A))*exp(log_A-(log_log_x-log(log_log_x))/a)


def countermodel():
    # For m <= 512 and a=2, A>=3 has p_A > m. On the axis the
    # actual p_A is immaterial whenever d < (2A)^(A^2).
    ps = {1: 3, 2: 257}
    for A, p in ps.items():
        lo = (2*A)**(A*A)
        check(lo < p < 2*lo and all(p % i for i in range(2, isqrt(p)+1)))
    axis, off = Counter(), Counter()
    for A in range(1, 513):
        p = ps.get(A)
        radius = isqrt(512//A)
        height = isqrt(512//p) if p else 0
        step = 1
        while step <= radius:
            for u in range(-radius, radius+1):
                for v in range(-height, height+1):
                    m = A*u*u + (p or 0)*v*v
                    if 0 < m <= 512 and u % step == v % step == 0:
                        (off if v else axis)[m, A] += 1
            if not p:
                break
            step *= p
    for m in range(1, 513):
        expected = {}
        for d in range(1, isqrt(m)+1):
            if m % (d*d) == 0:
                A = m//(d*d)
                expected[A] = 2*(1 + (vp(d, ps[A]) if A in ps else 0))
        check({A: n for (k, A), n in axis.items() if k == m} == expected)
        check(sum(n*A*A for A, n in expected.items()) <= 4*m*m)
        for A, p in ps.items():
            radius = isqrt(m//A)
            check(off[m, A] == off_axis(A, p, m) <= 2*(2*radius+1)*m.bit_length())

    # Third actual Bertrand prime choice, plus deeper non-axis lifts.
    p3 = 10077721
    check(6**9 < p3 < 2*6**9 and all(p3 % i for i in range(2, isqrt(p3)+1)))
    for A, p, depth in ((1, 3, 6), (2, 257, 2), (3, p3, 1)):
        for u in (0, 1, 2):
            m = (A*u*u+p)*p**(2*(depth-1))
            counts = list(off_layers(A, p, m))
            check(len(counts) == depth and counts[-1] >= (4 if u else 2))
            check(sum(counts) == off_axis(A, p, m))
    for a in (1.5, 2, 2.5, 3, 9):
        limit = a**(1/a)
        errors = [abs(model_ratio(a, t)/limit-1) for t in (100, 1000, 20000)]
        check(errors[0] > errors[1] > errors[2] and errors[-1] < 0.0005)


def length(layers, m, start=1, exclude=None):
    return sum(layer[m] for layer in layers[start-1:] if not exclude or m % exclude)


def counting():
    # Divide local weights by log Nv. Q=3*x^2+219*z^2+729*y^2.
    # The sparse squarefree sample {219} uses a separate long axis.
    p = 3
    steps = (1, 1, 3, 3, 9, 9, 27)
    layers = [Counter(3*x*x + 219*z*z + 729*y*y
                      for x, y, z in product(range(-12, 13), range(-1, 2), range(-1, 2))
                      if x % step == 0 and 0 < 3*x*x+219*z*z+729*y*y <= 300)
              for step in steps]
    active = [(s, min(layer)) for s, layer in enumerate(layers, 1) if layer[219]]
    check([a for _, a in active] == [3, 3, 27, 27, 219, 219, 219])
    check(layers[2][27] == 2 and layers[2][3] == 0 and 219 % p == 0)
    for a, k in Counter(a for _, a in active).items():
        check(2*k <= length(layers, a))
    s, a = active[-1]
    check(2*s <= length(layers, a))
    # Change the sample to {246}. At depth four, +/-3 on the short
    # axis pay for A*=27 outside the sample. Their primitive parts
    # have already disappeared, and 246 is absent at depth five.
    depths = [i for i, layer in enumerate(layers, 1) if layer[246]]
    check(depths == [1, 2, 3, 4] and min(layers[depths[-1]-1]) == 27)
    check(length(layers, 3) < 2*max(depths) == length(layers, 27))
    bins = {}
    for s, a in active:
        U = 1 << (a.bit_length()-1)
        bins.setdefault(U, []).append((s, a))
    check(sum(map(len, bins.values())) == len(active))
    for U, group in bins.items():
        s, a = group[-1]
        check(U <= a < 2*U and 2*len(group) <= 2*s <= length(layers, a))
        check(sum(Fraction(150, m)**2 for _, m in group) <= s*Fraction(150, U)**2)
    for j in (5, 6):
        divisors = []
        for k in range(6):
            rows = diag([1]*4 + [p**k]*2)
            rows[0] = add(rows[0], 1, rows[-1])
            divisor = p**(k*(j-4))
            check(gcd(*minors(rows, j)) == divisor)
            divisors.append(divisor)
        for e in (1, 2, 4):
            decay = sum(Fraction(1, divisors[depth//e]) for depth in range(6*e))
            check(decay < e/(1-Fraction(1, p**(j-4))))
    countermodel()


def pd_value(p, j, s):
    return s*j - vp(factorial(j), p)


def pd():
    for p, j, s in product((3, 5, 7, 11), range(2, 129), range(1, 7)):
        value = pd_value(p, j, s)
        check(value == s*j-sum(j//p**i for i in range(1, 8)) and value >= s+1)
    for r in range(1, 11):
        check(pd_value(2, 2**r, 1) == 1)


def diagram(kind, m):
    # Directed edge weights retain the two root lengths in B.
    edges = {(i, i+1): 1 for i in range(m-1)}
    if kind == 'D':
        del edges[m-2, m-1]
        edges[m-3, m-1] = 1
    edges.update({(j, i): w for (i, j), w in edges.items()})
    if kind == 'B':
        edges[m-2, m-1] = 2
    leaves = [0, 2, 3] if kind == 'D' and m == 4 else [m-2, m-1]
    for perm in permutations(leaves):
        f = list(range(m))
        for i, j in zip(leaves, perm):
            f[i] = j
        if any(edges.get((f[i], f[j])) != w for (i, j), w in edges.items()):
            continue
        unseen = set(range(m))
        cycles = []
        while unseen:
            i, size = min(unseen), 0
            while i in unseen:
                unseen.remove(i)
                i, size = f[i], size+1
            cycles.append(size)
        yield lcm(*cycles), len(cycles)


def valid_tori(cases, m):
    return all(rank >= 1 and rank == m-order+1 for order, rank in cases)


def mul(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def power(a, n):
    result = diag([1]*len(a))
    while n:
        if n % 2:
            result = mul(result, a)
        n //= 2
        if n:
            a = mul(a, a)
    return result


def induced(perm, maps):
    # Column vectors in block i go to block perm[i] via maps[i].
    m = len(maps[0])
    a = [[0]*(len(perm)*m) for _ in range(len(perm)*m)]
    for i, j in enumerate(perm):
        for k, row in enumerate(maps[i]):
            a[j*m+k][i*m:(i+1)*m] = row
    return a


def block(a, i, m):
    return [row[m*i:m*(i+1)] for row in a[m*i:m*(i+1)]]


def twisted_returns():
    # Action on the simple root lines of D4. Node 1 is central.
    unit = diag([1]*4)
    triality = induced([2, 1, 3, 0], [[[1]]]*4)
    reflection = induced([0, 1, 3, 2], [[[1]]]*4)
    h = diag([1, 2, 3, 4])
    for theta, order in ((unit, 1), (reflection, 2), (triality, 3)):
        check(power(theta, order) == unit and
              all(power(theta, i) != unit for i in range(1, order)))
        for r in range(1, 5):
            # The twist is on the outgoing arrow, h on the returning arrow.
            arrows = [theta]+[unit]*(r-1)
            arrows[-1] = mul(h, arrows[-1])
            cycle = induced(list(range(1, r))+[0], arrows)
            check(block(power(cycle, r), 0, 4) == mul(h, theta))
            check(block(power(cycle, 6*r), 0, 4) == power(mul(h, theta), 6))
            fixed = diag([2, 1, 2, 2])
            arrows[-1] = mul(fixed, theta) if r == 1 else fixed
            cycle = induced(list(range(1, r))+[0], arrows)
            check(block(power(cycle, 6*r), 0, 4) == diag([64, 1, 64, 64]))


def torus(t):
    return diag([t, Fraction(1, t)])


def supports(a, d, D):
    raised = power(a, D)
    return [block(raised, i, 2) == diag([1, 1]) for i in range(d)]


def within_cutoff(p, d, x):
    return p**d <= x


def finite_quotient():
    # T^3 extended by signed permutations. Along each cycle an odd
    # number of inversions forces order two. With even parity, the
    # return at the multiplicatively independent sample is non-torsion.
    swap = [[0, 1], [1, 0]]
    contained = set()
    group = []
    for perm in permutations(range(3)):
        for signs in product((False, True), repeat=3):
            maps = [swap if sign else torus(1) for sign in signs]
            representative = induced(perm, maps)
            group.append(representative)
            g = induced(perm, [mul(torus(t), a) for t, a in zip(primes, maps)])
            flags = supports(g, 3, 720)
            for i in range(3):
                j, f, parity = perm[i], 1, signs[i]
                while j != i:
                    parity ^= signs[j]
                    j, f = perm[j], f+1
                ret = block(power(g, f), i, 2)
                check(flags[i] == parity == (power(ret, 120) == diag([1, 1])))
            if any(flags):
                contained.add(tuple(map(tuple, representative)))
    # For the identity, three transpositions and two 3-cycles, the
    # numbers of all-even sign assignments are respectively 1, 2, 4.
    check(len(contained) == len(group) - (1+3*2+2*4) == 33)
    # Conjugate a single inversion by the full finite quotient.
    inversion = induced([0, 1, 2], [swap, torus(1), torus(1)])
    orbit = {tuple(map(tuple, mul(mul(u, inversion), list(zip(*u))))) for u in group}
    check(len(orbit) == 3 and orbit <= contained)


def component_samples():
    # Split orthogonal plane, with three trivial coordinates suppressed
    # in each copy (n=5, R_5=120). A common parameter models dependence.
    swap = [[0, 1], [1, 0]]
    d, R = 3, 120
    D = factorial(d)*R
    for perm, f in (([0, 1, 2], 1), ([1, 2, 0], 3), ([2, 0, 1], 3)):
        for invert in (False, True):
            # Diagonal torus times C3 gives case 1. Adjoining inversion
            # adds components in Z, since every cycle has odd length.
            hits = []
            for t in (1, 2, 3):
                a = mul(torus(t), swap) if invert else torus(t)
                check(mul(mul(list(zip(*a)), swap), a) == swap)
                g = induced(perm, [a]*d)
                ret = power(g, f)
                check(all(block(ret, i, 2) == power(a, f) for i in range(d)))
                flags = supports(g, d, D)
                check(flags == [power(power(a, f), R) == diag([1, 1])]*d)
                hits.append(any(flags))
            check(hits == [True, invert, invert])
    # Two-cycle with noncommuting arrows and one infinite-order fixed block.
    a, b, c = torus(2), mul(torus(3), swap), torus(5)
    g = induced([1, 0, 2], [a, b, c])
    check(block(power(g, 2), 0, 2) == mul(b, a) != mul(a, b))
    check(supports(g, d, D) == [True, True, False])
    check(supports(induced([1, 0, 2], [a, b, swap]), d, D) == [True]*3)
    check(supports(induced([1, 0, 2], [a, a, swap]), d, D) == [False, False, True])
    for p in primes:
        x = p**d
        check(all(p**f <= x for f in range(1, d+1)) and not within_cutoff(p+1, d, x))


def density():
    twisted_returns()
    component_samples()
    finite_quotient()
    # Generic and exceptional sign components in dimension six.
    swap, identity = [[0, 1], [1, 0]], torus(1)
    for first, second, sign, jump in ((torus(2), torus(3), 1, 0),
                                      (swap, torus(3), -1, 2),
                                      (swap, identity, -1, 4)):
        g = induced([0, 1, 2], [first, second, torus(5)])
        fixed = power(g, 120)
        # Clear denominators for Bareiss. The powered matrix is diagonal.
        scaled = [[int(30*x) for x in row] for row in g]
        check(det(scaled) == sign*30**6)
        check(sum(row[i] == 1 for i, row in enumerate(fixed)) == jump)
    for m in range(2, 11):
        check(list(diagram('B', m)) == [(1, m)])
        if m >= 3:
            cases = list(diagram('D', m))
            check(valid_tori(cases, m))
            check(Counter(order for order, _ in cases) ==
                  ({1: 1, 2: 3, 3: 2} if m == 4 else {1: 1, 2: 1}))
    # phi(r)^2 >= r/2 by prime powers. Independently reconstruct R_n
    # from the maximal allowed powers of each prime.
    phi = [sum(gcd(k, r) == 1 for k in range(1, r+1)) for r in range(883)]
    for n in range(5, 22):
        orders = [r for r in range(1, 2*n*n+1) if phi[r] <= n]
        R = lcm(*orders)
        powers = [max(q**j for j in range(1, 8) if (q-1)*q**(j-1) <= n)
                  for q in range(2, n+2) if phi[q] == q-1]
        check(R == prod(powers))
        for d in range(1, 9):
            D = factorial(d)*R
            for f in range(1, d+1):
                check(D % (f*R) == 0 and (D//f) % 6 == 0)


def mutations():
    p, b = 3, 4
    layers = [Counter({3: 2}), Counter({3: 2})]
    g = diag([1]*b+[p, p])
    bad = diag([1]*b+[1, p*p])
    triality = list(diagram('D', 4))
    # Check the control and then change just one input or decision rule.
    def index_ok(rows):
        return gcd(*minors(rows, 2)) == p*p

    def orders_ok(cases):
        return {o for o, _ in cases} == {1, 2, 3}

    def torus_test(predicate):
        return predicate(triality) and not predicate([(3, 0)])

    def group_test(predicate):
        return predicate(g, p) and not predicate(bad, p)

    # Synthetic threshold only. Check the parity divisor independently.
    def bound(j):
        return hadamard(j, 9, Fraction(9, 64))

    def parity_test(divisor):
        return divisor == 2*11 and not hadamard(5, divisor, Fraction(11, 32))

    def cutoff_test(predicate):
        return predicate(p, 3, 30) and not predicate(p+1, 3, 30)

    omega, eta, comp = hyperbolic_basis(b)
    swap = [[0, 1], [1, 0]]
    mixed = induced([1, 0, 2], [torus(2), torus(2), swap])
    flags = supports(mixed, 3, 720)
    theta = induced([2, 1, 3, 0], [[[1]]]*4)
    h = diag([1, 2, 3, 4])
    cycle = induced([1, 0], [theta, h])
    ret = block(power(cycle, 2), 0, 4)
    target = 1.5**(1/1.5)
    ratio = model_ratio(1.5, 20000)
    off = sum(off_layers(2, 257, 257**3))
    inversion = induced([0, 1, 2], [swap, torus(1), torus(1)])
    rotation = induced([1, 2, 0], [torus(1)]*3)
    conjugate = mul(mul(rotation, inversion), power(rotation, 2))
    case2 = induced([1, 2, 0], [mul(torus(2), swap)]*3)

    paid = length(layers, p) >= 4
    mutants = {
        'lost column': (divisible(g, b, p), divisible(diag([1]*b+[1, p]), b, p)),
        'saturated witness': (index_ok(diag([1, p*p])), index_ok(diag([1, 1]))),
        'lost first layer': (paid, length(layers, p, start=2) >= 4),
        'excluded multiple': (paid, length(layers, p, exclude=p) >= 4),
        'norm for prime': (divisible(g, b, p), divisible(g, b, p*p)),
        'determinant only': (group_test(elementary), group_test(lambda a, q: det(a) % (q*q) == 0)),
        'dyadic PD': (pd_value(3, 2, 1) >= 2, pd_value(2, 2, 1) >= 2),
        'lost triality': (orders_ok(triality), orders_ok([x for x in triality if x[0] != 3])),
        'unchecked torus': (torus_test(lambda a: valid_tori(a, 4)),
                            torus_test(lambda a: all(o in (1, 2, 3) for o, _ in a))),
        'wrong dimension': (bound(6), bound(5)),
        'lost parity': (parity_test(gram_divisor(4, 5, 11)), parity_test(11)),
        'parity at odd b': (33 % gram_divisor(3, 4, 11) == 0, 33 % 22 == 0),
        'broken partner': (pairing(omega, eta) == 1, pairing(omega, comp[0]) == 1),
        'lost off-axis depth': (off == off_axis(2, 257, 257**3), off == 2),
        'unit asymptotic constant': (abs(ratio-target) < 0.001, abs(ratio-1) < 0.001),
        'reversed twist': (ret == mul(h, theta), ret == mul(theta, h)),
        'all orbits required': (any(flags), all(flags)),
        'case 2 missed by first return': (any(supports(case2, 3, 720)), any(supports(case2, 3, 3))),
        'single noncentral component': (
            any(supports(conjugate, 3, 720)), conjugate == inversion),
        'case 2 cutoff': (cutoff_test(within_cutoff), cutoff_test(lambda p, d, x: p <= x)),
    }
    for name, (control, accepted) in mutants.items():
        message = "surviving mutation: " if control else "invalid control: "
        check(control and not accepted, message + name)
    return len(mutants)


if __name__ == '__main__':
    for suite in (crystal, gram, smith, artin, minkowski, counting, pd, density, mutations):
        before = checks
        caught = suite()
        print(f'{suite.__name__}: {checks-before} assertions')
    print(f'PASS: {checks} assertions, {caught} mutations caught')
