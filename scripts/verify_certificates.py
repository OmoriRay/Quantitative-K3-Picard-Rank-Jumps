"""Finite arithmetic certificates for Sections 4-7. Run with Python >= 3.11."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, permutations, product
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
            check(det(g) == (2*q if h == 1 else -q*q)*index**2)


def smith():
    for p, (a, b) in product(primes, combinations_with_replacement(range(3), 2)):
        x, y = p**a, p**b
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
            check(list(smith_factors(g)) == d)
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
        check(det(g) <= 2**(b+1)*q)
    # For b=3 an even integral Gram matrix can have odd determinant.
    g = [[2, -1, 0, 0], [-1, 2, 0, 0], [0, 0, 2, 1], [0, 0, 1, 6]]
    check(det(g) == 33 and det(g) % gram_divisor(3, 4, 11) == 0)
    for b, h, p, s in product(range(3, 20), (1, 2), primes, range(1, 6)):
        j = b+h
        norms = [1]*b + [p**s]*h
        g = diag([2*x for x in norms])
        divisor = gram_divisor(b, j, p**s)
        check(det(g) % divisor == 0 and det(g) == 2**j*prod(norms))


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


def finite_models():
    # List all p_A <= 512. Above that cutoff only the first axis
    # layer can contribute. The A=1 lattice is common to both models.
    models = {1: {1: 3, 2: 17, 3: 223}, 2: {1: 3, 2: 257}}
    limit = 512
    off = {}
    for a, ps in models.items():
        k = len(ps)+1
        check((2*k)**(k**a) > limit)
        for A, p in ps.items():
            if (A, p) in off:
                continue
            lo = (2*A)**(A**a)
            check(lo < p < 2*lo and all(p % i for i in range(2, isqrt(p)+1)))
            counts = Counter()
            for u in range(-isqrt(limit//A), isqrt(limit//A)+1):
                for v in range(1, isqrt((limit-A*u*u)//p)+1):
                    m = A*u*u + p*v*v
                    step = 1
                    while u % step == v % step == 0:
                        counts[m] += 2
                        step *= p
            off[A, p] = counts
            for m in range(p, limit+1):
                check(counts[m] == off_axis(A, p, m) <= 2*(2*isqrt(m//A)+1)*m.bit_length())

        for m in range(1, limit+1):
            cost = sum(off[A, p][m]*log(p) for A, p in ps.items())
            if cost:
                check(cost <= 12*m**0.5*log(2*m)**(2+1/a))

    # For A > 1 even the first nontrivial multiple on the axis
    # exceeds the cutoff. Thus the axis counts agree in both models.
    check(all(A*p*p > limit for ps in models.values() for A, p in ps.items() if A > 1))
    axis = [Counter() for _ in range(limit+1)]
    for A in range(1, limit+1):
        for u in range(1, isqrt(limit//A)+1):
            axis[A*u*u][A] += 2
    step = 3
    while step*step <= limit:
        for u in range(step, isqrt(limit)+1, step):
            axis[u*u][1] += 2
        step *= 3
    for m in range(1, limit+1):
        expected = {}
        for d in range(1, isqrt(m)+1):
            if m % (d*d) == 0:
                A = m//(d*d)
                expected[A] = 2*(1 + (vp(d, 3) if A == 1 else 0))
        check(axis[m] == expected)
        # A/m <= 1, so the normalized sum is largest at a=1.
        check(sum(n*A for A, n in axis[m].items()) <= 6*m)


def countermodel():
    finite_models()
    # Integral bounds for the remaining tail at a=1 bracket the limit.
    left, right = 0, 4
    partial = 0
    for n in range(1, 4097):
        partial += (1+log(n))/n**2
        if n in (4, 16, 256, 4096):
            lower = partial+(2+log(n+1))/(n+1)
            upper = partial+(2+log(n))/n
            check(left < lower < upper < right)
            left, right = lower, upper

    # Third actual Bertrand prime choice, plus deeper non-axis lifts.
    p3 = 10077721
    check(6**9 < p3 < 2*6**9 and all(p3 % i for i in range(2, isqrt(p3)+1)))
    for A, p, depth in ((1, 3, 6), (2, 257, 2), (3, p3, 1)):
        for u in (0, 1, 2):
            m = (A*u*u+p)*p**(2*(depth-1))
            counts = list(off_layers(A, p, m))
            check(len(counts) == depth and counts[-1] >= (4 if u else 2))
            check(sum(counts) == off_axis(A, p, m))
    for a in (1, 1.5, 2, 2.5, 3, 9):
        endpoints = [A**a*log(2*A) for A in range(1, 65)]
        check(all(x+log(2) < y for x, y in zip(endpoints, endpoints[1:])))
        limit = a**(1/a)
        errors = [abs(model_ratio(a, t)/limit-1) for t in (100, 1000, 100000)]
        check(errors[0] > errors[1] > errors[2] and errors[-1] < 0.0005)


def length(layers, m, start=1, exclude=None):
    return sum(layer[m] for layer in layers[start-1:] if not exclude or m % exclude)


def maximal(edges):
    pairs = []
    U, P = set(), set()
    for m, p in edges:
        if m not in U and p not in P:
            pairs.append((m, p))
            U.add(m)
            P.add(p)
    return pairs, U, P


def matching():
    # Diagonal forms with coefficients in (Y, 2Y] represent precisely
    # those coefficients in this interval, via the signed unit vectors.
    Y = 20
    sample = [m for m in range(Y+1, 2*Y+1)
              if gcd(m, 6) == 1 and all(m % (d*d) for d in range(2, isqrt(m)+1))]
    # Two places above 41 and one over each other prime. Weights are
    # positive integers to keep the cover calculation exact.
    places = [(41, sample[:2]), (41, sample[2:4]), (43, sample[1:4]),
              (47, sample[::2]), (53, sample[-2:])]
    weights = Counter()
    for i, (p, form) in enumerate(places, 1):
        for vector in product((-1, 0, 1), repeat=len(form)):
            m = dot(form, [x*x for x in vector])
            if Y < m <= 2*Y:
                weights[m, p] += i
    for size in range(len(sample)+1):
        for subset in combinations(sample, size):
            edges = {e: w for e, w in weights.items() if e[0] in subset}
            pairs, U, P = maximal(edges)
            check(len(U) == len(P) == len(pairs) and
                  all(m in subset and any(p == q and m in form for q, form in places)
                      for m, p in pairs))
            check(all(m in U or p in P for m, p in edges))
            left = sum(w for (m, p), w in edges.items() if m in U)
            right = sum(w for (m, p), w in edges.items() if p in P)
            check(sum(edges.values()) <= left+right)
            remaining = [(p, form) for p, form in places if set(form) & (set(subset)-U)]
            check(len(remaining) <= 2*len(pairs) and all(p in P for p, _ in remaining))
    # A maximal matching need not have maximum size.
    path = [(23, 41), (23, 43), (29, 41)]
    check(len(maximal(path)[0]) == 1 and len(maximal(reversed(path))[0]) == 2)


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
    matching()


def pd_value(p, j, s):
    return s*j - vp(factorial(j), p)


def pd():
    for p, j, s in product((3, 5, 7, 11), range(2, 129), range(1, 7)):
        value = pd_value(p, j, s)
        check(value == s*j-sum(j//p**i for i in range(1, 8)) and value >= s+1)
    for r in range(1, 11):
        check(pd_value(2, 2**r, 1) == 1)


def cycle_lengths(perm):
    unseen = set(range(len(perm)))
    while unseen:
        i, size = min(unseen), 0
        while i in unseen:
            unseen.remove(i)
            i, size = perm[i], size+1
        yield size


def cartan(kind, m):
    # Row i pairs the simple root i with the simple coroots.
    a = diag([2]*m)
    for i in range(1, m):
        j = i-2 if kind == 'D' and i == m-1 else i-1
        a[i][j] = a[j][i] = -1
    if kind == 'B':
        a[-2][-1] = -2
    if kind == 'C':
        a[-1][-2] = -2
    return a


def positive_coroots(a):
    # Weyl closure in the simple coroot basis.
    todo = list(map(tuple, diag([1]*len(a))))
    seen = set(todo)
    while todo:
        x = todo.pop()
        for i, row in enumerate(a):
            y = list(x)
            y[i] -= dot(row, x)
            y = tuple(y)
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return {x for x in seen if min(x) >= 0}


def diagram(kind, m):
    a = cartan(kind, m)
    if kind == 'A':
        nodes = range(m)
        candidates = (nodes, reversed(nodes)) if m > 1 else (nodes,)
    else:
        nodes = [0, 2, 3] if kind == 'D' and m == 4 else [m-2, m-1]
        candidates = permutations(nodes)
    for perm in candidates:
        f = list(range(m))
        for i, j in zip(nodes, perm):
            f[i] = j
        if all(a[f[i]][f[j]] == a[i][j] for i, j in product(range(m), repeat=2)):
            yield f


def invariant_coroots():
    for kind, start in (('A', 1), ('B', 2), ('C', 2), ('D', 3)):
        for m in range(start, 11):
            a = cartan(kind, m)
            roots = positive_coroots(a)
            size = dict(A=m*(m+1)//2, B=m*m, C=m*m, D=m*(m-1))
            check(len(roots) == size[kind])
            lam = tuple(map(sum, zip(*roots)))
            check([dot(row, lam) for row in a] == [2]*m)
            actions = list(diagram(kind, m))
            orders = Counter(lcm(*cycle_lengths(f)) for f in actions)
            if kind == 'D' and m == 4:
                check(orders == {1: 1, 2: 3, 3: 2})
            else:
                check(orders == ({1: 1, 2: 1} if kind in 'AD' and m > 1 else {1: 1}))
            for f in actions:
                check({tuple(x[i] for i in f) for x in roots} == roots)
                # Two interchanged factors with diagram action on return.
                # Append a central torus, inverted on return (unitary case).
                def act(x):
                    left, right = x
                    return (tuple(right[i] for i in f) + (-right[-1],), left)

                cochar = (lam+(0,),)*2
                check(act(cochar) == cochar)
                # At t=2, exponents add. Track h^D on a regular test
                # tuple and (h lambda(2))^D on the identity separately.
                D = factorial(2)*120
                probe = (tuple(range(1, m+2)), tuple(range(m+2, 2*m+3)))
                image, shift = probe, ((0,)*(m+1),)*2
                for _ in range(D):
                    image = act(image)
                    shift = act(tuple(tuple(add(x, 1, y)) for x, y in zip(shift, cochar)))
                check(image == probe)
                for i, projection in enumerate(cochar):
                    check(any(projection[:-1]) and shift[i] == tuple(D*c for c in projection))


def cm_cycles():
    # An order-two element can act trivially on all embeddings of F.
    for d in range(1, 8):
        types = {tuple(sorted(cycle_lengths(f))) for f in permutations(range(d))
                 if all(f[f[i]] == i for i in range(d))}
        check(types == {(1,)*(d-2*k) + (2,)*k for k in range(d//2+1)})
        for cycles in types:
            check(all(within_cutoff(p, f, p*p) for f in cycles for p in primes))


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
            # The diagonal torus times C3 has no component in Z. Inversion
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
    invariant_coroots()
    cm_cycles()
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
    # phi(r)^2 >= r/2 by prime powers. Independently reconstruct R_n
    # from the maximal allowed powers of each prime.
    phi = [sum(gcd(k, r) == 1 for k in range(1, r+1)) for r in range(883)]
    for n in range(2, 22):
        orders = [r for r in range(1, 2*n*n+1) if phi[r] <= n]
        R = lcm(*orders)
        powers = [max(q**j for j in range(1, 8) if (q-1)*q**(j-1) <= n)
                  for q in range(2, n+2) if phi[q] == q-1]
        check(R == prod(powers))
    for d in range(1, 9):
        D = factorial(d)
        for f in range(1, d+1):
            check(D % f == 0)


def matrix_sum(a, b, scale=1):
    return [add(u, scale, v) for u, v in zip(a, b)]


def rank(a):
    # Small integral matrices, including rectangular projections.
    return next((k for k in range(min(len(a), len(a[0])), 0, -1)
                 if any(minors(a, k))), 0)


def differential(action, D):
    identity = diag([1]*len(action))
    total = diag([0]*len(action))
    for _ in range(D):
        total = matrix_sum(identity, mul(action, total))
    return total


def cycle_minimum(samples, D):
    # Each pair records the block matrix and its action on the actual Lie image.
    return min((rank(differential(action, D)) for x, action in samples
                if power(x, D) == diag([1]*len(x))), default=None)


def skew_blocks(v):
    # Cross product matrices for the two axial vectors.
    def skew(x, y, z):
        return [[0, -z, y], [z, 0, -x], [-y, x, 0]]

    return induced([0, 1], [skew(*v[:3]), skew(*v[3:])])


def cycle_codimension():
    # SO(3) acts on its Lie algebra as on axial vectors. With independent
    # blocks the adjoint action permutes the summands with the same arrows.
    # For diagonal blocks the action is restricted to the diagonal Lie algebra.
    identity = diag([1]*3)
    half = diag([-1, -1, 1])
    quarter = [[0, -1, 0], [1, 0, 0], [0, 0, 1]]
    third = induced([1, 2, 0], [[[1]]]*3)
    D = factorial(3)*12  # R_3 = 12
    samples = []
    for a, b in product((identity, half, quarter, third), repeat=2):
        x = induced([1, 0], [a, b])
        check(power(x, D) == diag([1]*6))
        # A fixed pair is determined by a vector fixed by the return ba.
        cases = [(x, 3 if mul(b, a) == identity else 1)]
        if a == b:
            check(mul(x, identity+identity) == a+a)
            cases.append((a, 3 if a == identity else 1))
        for action, expected in cases:
            m = len(action)
            unit = diag([1]*m)
            orbit = matrix_sum(unit, action, -1)
            dp = differential(action, D)
            check(mul(dp, dp) == [[D*v for v in row] for row in dp])
            check(mul(dp, orbit) == diag([0]*m))
            check(rank(dp) == m-rank(orbit) == expected)
            # Project away a third, independent Lie summand.
            projection = [row+[0]*3 for row in unit]
            check(rank(mul(dp, projection)) == expected)
            check(cycle_minimum([(x, action)], D) == expected)
        if a == b:
            samples.append((x, a))

    # Differentiate successive matrix products independently of averaging.
    x = induced([1, 0], [quarter, third])
    dp = differential(x, D)
    for v in diag([1]*6):
        dx = mul(skew_blocks(v), x)
        y, dy = diag([1]*6), diag([0]*6)
        for _ in range(D):
            y, dy = mul(y, x), matrix_sum(mul(dy, x), mul(y, dx))
        check(dy == skew_blocks([dot(row, v) for row in dp]))

    # Project the nonconsecutive cycle {0, 2} away from a non-torsion block.
    other = [[3, -4, 0], [4, 3, 0], [0, 0, 5]]
    other = [[Fraction(v, 5) for v in row] for row in other]
    g = induced([2, 1, 0], [quarter, other, third])
    indices = [0, 1, 2, 6, 7, 8]
    check([[g[i][j] for j in indices] for i in indices] == x)
    raised = power(g, D)
    check([block(raised, i, 3) == identity for i in range(3)] == [True, False, True])
    # A torus element can act trivially on its Lie algebra without being torsion.
    miss = (torus(2), [[1]])
    check(cycle_minimum([], D) is None)
    check(cycle_minimum([miss], D) is None)
    check(cycle_minimum([miss, samples[0]], D) == 3)
    check(cycle_minimum([miss, *samples], D) == 1)


def mutations():
    p, b = 3, 4
    layers = [Counter({3: 2}), Counter({3: 2})]
    g = diag([1]*b+[p, p])
    bad = diag([1]*b+[1, p*p])
    triality = list(diagram('D', 4))
    coroots = positive_coroots(cartan('D', 4))
    lam = tuple(map(sum, zip(*coroots)))
    # Check the control and then change just one input or decision rule.
    def index_ok(rows):
        return gcd(*minors(rows, 2)) == p*p

    def orders_ok(cases):
        return {lcm(*cycle_lengths(f)) for f in cases} == {1, 2, 3}

    def fixed_nonzero(x):
        return any(x) and all(tuple(x[i] for i in f) == x for f in triality)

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

    star = {(23, 41): 2, (23, 43): 3}
    _, U, P = maximal(star)
    covered = sum(w for (m, q), w in star.items() if q in P)
    left = sum(w for (m, q), w in star.items() if m in U)
    paid = length(layers, p) >= 4
    mutants = {
        'omitted norm endpoints': (covered+left >= sum(star.values()), covered >= sum(star.values())),
        'lost column': (divisible(g, b, p), divisible(diag([1]*b+[1, p]), b, p)),
        'saturated witness': (index_ok(diag([1, p*p])), index_ok(diag([1, 1]))),
        'lost first layer': (paid, length(layers, p, start=2) >= 4),
        'excluded multiple': (paid, length(layers, p, exclude=p) >= 4),
        'norm for prime': (divisible(g, b, p), divisible(g, b, p*p)),
        'determinant only': (group_test(elementary), group_test(lambda a, q: det(a) % (q*q) == 0)),
        'dyadic PD': (pd_value(3, 2, 1) >= 2, pd_value(2, 2, 1) >= 2),
        'lost triality': (orders_ok(triality), orders_ok([f for f in triality if 3 not in cycle_lengths(f)])),
        'zero projection': (fixed_nonzero(lam), fixed_nonzero((0,)*4)),
        'lost positive coroot': (fixed_nonzero(lam), fixed_nonzero(add(lam, -1, (1, 0, 0, 0)))),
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
    half = diag([-1, -1, 1])
    x = induced([1, 0], [half, half])
    diagonal = (x, half)
    independent = (x, x)
    dp = differential(half, 72)
    orbit = matrix_sum(diag([1]*3), half, -1)
    miss = (torus(2), [[1]])
    identity_pair = (induced([1, 0], [diag([1]*3)]*2), diag([1]*3))
    mutants.update({
        'ambient instead of diagonal': (cycle_minimum([diagonal], 72) == 1,
                                        cycle_minimum([independent], 72) == 1),
        'forget block permutation': (cycle_minimum([independent], 72) == 3,
                                     rank(differential(induced([0, 1], [half]*2), 72)) == 3),
        'truncate average': (rank(dp) == 1, rank(differential(half, 71)) == 1),
        'orbit rank as codimension': (rank(dp) == 1, rank(orbit) == 1),
        'test only adjoint power': (cycle_minimum([miss], 72) is None,
                                    cycle_minimum([(miss[1], miss[1])], 72) is None),
        'first attained only': (cycle_minimum([identity_pair, diagonal], 72) == 1,
                                cycle_minimum([identity_pair], 72) == 1),
    })
    for name, (control, accepted) in mutants.items():
        message = "surviving mutation: " if control else "invalid control: "
        check(control and not accepted, message + name)
    return len(mutants)


if __name__ == '__main__':
    for suite in (crystal, gram, smith, artin, minkowski, counting, pd, density,
                  cycle_codimension, mutations):
        before = checks
        caught = suite()
        print(f'{suite.__name__}: {checks-before} assertions')
    print(f'PASS: {checks} assertions, {caught} mutations caught')
