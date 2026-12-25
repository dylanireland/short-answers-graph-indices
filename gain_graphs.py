# Program for the section on gain graphs.
#
# Phi = (G, phi): every oriented edge has a complex number of modulus 1, the opposite direction the inverse. L(Phi) = I - D^(-1/2) A(Phi) D^(-1/2).
# The eigenvalues of L(Phi) are 1 - z for the eigenvalues z of B = D^(-1) A(Phi), and all z lie in [-1,1]. So the spectral radius is
# 1 - (smallest z), and all comparisons are comparisons of the smallest roots of characteristic polynomials with rational coefficients.
# The gains here are rational points of the unit circle, or lie in Q(sqrt -2). Everything is exact (fractions, Sturm sequences).
# Python 3, no packages.
from fractions import Fraction as F
from itertools import combinations, permutations, product


class Q:
    """numbers a + b sqrt(-m) with rational a, b"""
    __slots__ = ("a", "b", "m")

    def __init__(self, a, b=0, m=1):
        self.a, self.b, self.m = F(a), F(b), m

    def __add__(self, o):
        return Q(self.a + o.a, self.b + o.b, self.m)

    def __mul__(self, o):
        return Q(self.a * o.a - self.m * self.b * o.b, self.a * o.b + self.b * o.a, self.m)

    def conj(self):
        return Q(self.a, -self.b, self.m)

    def scale(self, r):
        return Q(self.a * r, self.b * r, self.m)


ONE = Q(1)


def circle(t):
    """rational point of the unit circle"""
    t = F(t)
    return Q((1 - t * t) / (1 + t * t), 2 * t / (1 + t * t))


def charpoly(n, gains):
    """characteristic polynomial of B, highest coefficient first; gains = {(u, v): gain of u -> v}, one orientation per edge"""
    m = next(iter(gains.values())).m
    deg = [0] * n
    for u, v in gains:
        deg[u] += 1
        deg[v] += 1
    zero = Q(0, 0, m)
    B = [dict() for _ in range(n)]
    for (u, v), g in gains.items():
        assert g.a**2 + m * g.b**2 == 1
        B[u][v] = g.scale(F(1, deg[u]))
        B[v][u] = g.conj().scale(F(1, deg[v]))
    coefficients, M = [F(1)], [[Q(int(i == j), 0, m) for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):                                 # Faddeev, Le Verrier
        P = [[zero] * n for _ in range(n)]
        for i in range(n):
            for l, b in B[i].items():
                for j in range(n):
                    P[i][j] = P[i][j] + b * M[l][j]
        assert sum(P[i][i].b for i in range(n)) == 0
        c = -sum(P[i][i].a for i in range(n)) / k
        coefficients.append(c)
        M = [[P[i][j] + Q(c, 0, m) if i == j else P[i][j] for j in range(n)] for i in range(n)]
    return coefficients


# polynomials: lists of coefficients, highest first
def value(p, x):
    r = F(0)
    for c in p:
        r = r * x + c
    return r


def divide(p, q):
    """quotient and remainder"""
    p, quot = p[:], []
    while len(p) >= len(q):
        f = p[0] / q[0]
        quot.append(f)
        for i in range(len(q)):
            p[i] -= f * q[i]
        p.pop(0)
    while p and p[0] == 0:
        p.pop(0)
    return quot, p


def gcd(p, q):
    while q:
        p, q = q, divide(p, q)[1]
    return p


def derivative(p):
    n = len(p) - 1
    return [c * (n - i) for i, c in enumerate(p[:-1])]


def sturm(p):
    p = divide(p, gcd(p, derivative(p)))[0]                   # every root once
    chain = [p, derivative(p)]
    while True:
        r = divide(chain[-2], chain[-1])[1]
        if not r:
            return chain
        chain.append([-c for c in r])


def changes(chain, x):
    s = [v for v in (value(q, x) for q in chain) if v]
    return sum(a * b < 0 for a, b in zip(s, s[1:]))


def roots_up_to(chain, x):
    """number of different real roots in (-2, x]; all roots are at least -1"""
    return changes(chain, F(-2)) - changes(chain, F(x))


def smallest(p):
    """interval (lo, hi] of length 2^-36 with the smallest root of p"""
    chain, lo, hi = sturm(p), F(-2), F(2)
    start = changes(chain, lo)
    for _ in range(38):
        mid = (lo + hi) / 2
        if start > changes(chain, mid):
            hi = mid
        else:
            lo = mid
    return lo, hi


def compare(p, q):
    """sign of (smallest root of p) - (smallest root of q)"""
    a, b = smallest(p), smallest(q)
    if a != b:                                                # intervals of the same grid: disjoint or equal
        return 1 if a > b else -1
    chain = sturm(gcd(p, q))                                  # equal: then there has to be a common root in the interval
    assert roots_up_to(chain, a[1]) - roots_up_to(chain, a[0]) == 1
    assert roots_up_to(sturm(p), a[1]) == roots_up_to(sturm(q), a[1]) == 1
    return 0


def check_four_vertices():
    """K_4 without the edge 34; the vertices 1, 2, 3, 4 of the paper are 0, 1, 2, 3 here"""
    names = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)]
    base = charpoly(4, {e: ONE for e in names})
    assert base == [1, 0, F(-7, 9), F(-2, 9), 0]              # z (z - 1)(z + 1/3)(z + 2/3)
    # the example w = (1 + 2 sqrt(-2))/3, gain w on 1 -> 3 and on 2 -> 4
    w, one = Q(F(1, 3), F(2, 3), 2), Q(1, 0, 2)
    p = charpoly(4, {(0, 1): one, (0, 2): w, (0, 3): one, (1, 2): one, (1, 3): w})
    left, right, prod = [3, -1, F(-4, 3)], [3, 1, F(-2, 3)], [F(0)] * 5
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            prod[i + j] += F(a) * b / 9
    assert p == prod and value(p, F(-2, 3)) == 0 and roots_up_to(sturm(p), F(-2, 3)) == 1 and compare(p, base) == 0
    # all gains: triangle 1 -> 3 -> 2 -> 1 with gain g, triangle 2 -> 4 -> 1 -> 2 with gain h
    points = [ONE, Q(-1)] + [circle(t) for t in sorted({F(a, b) for b in (1, 2, 3) for a in range(-5, 6) if a})]
    tested = {-1: 0, 0: 0, 1: 0}
    for g in points:
        for h in points:
            p = charpoly(4, {(0, 1): ONE, (0, 2): g, (0, 3): ONE, (1, 2): ONE, (1, 3): h})
            both = (g * h).a                                  # cos(s + t)
            assert p == [1, 0, F(-7, 9), -(g.a + h.a) / 9, (1 - both) / 18]
            K = 4 * (g.a + h.a) - 3 * both - 5
            assert value(p, F(-2, 3)) == K / 54
            below = roots_up_to(sturm(p), F(-2, 3))
            if K > 0:
                assert below == 0
            else:
                assert below >= 1 and (K < 0 or below == 1)
            tested[(K > 0) - (K < 0)] += 1
    print("K_4 minus an edge: the example has spectral radius 5/3 like its graph; %d pairs of gains: smaller %d, equal %d, larger %d times"
          % (len(points)**2, tested[1], tested[0], tested[-1]))


def connected_graphs(n):
    """one labeled copy of every connected graph with n vertices"""
    pairs, seen = list(combinations(range(n), 2)), set()
    for m in range(n - 1, len(pairs) + 1):
        for E in combinations(pairs, m):
            comp = list(range(n))
            for u, v in E:
                comp = [comp[u] if c == comp[v] else c for c in comp]
            if len(set(comp)) == 1 and E not in seen:
                for s in permutations(range(n)):
                    seen.add(tuple(sorted(tuple(sorted((s[u], s[v]))) for u, v in E)))
                yield E


def balanced(n, gains):
    pot, todo = {0: ONE}, [0]
    while todo:
        u = todo.pop()
        for (x, y), g in gains.items():
            for a, b, h in ((x, y, g), (y, x, g.conj())):
                if a == u:
                    val = pot[u] * h
                    if b not in pot:
                        pot[b] = val
                        todo.append(b)
                    elif (pot[b].a, pot[b].b) != (val.a, val.b):
                        return False
    return True


def check_signed():
    for n in (3, 4):
        tested = 0
        for E in connected_graphs(n):
            base = charpoly(n, {e: ONE for e in E})
            for signs in product((1, -1), repeat=len(E)):
                gains = {e: Q(s) for e, s in zip(E, signs)}
                if not balanced(n, gains):
                    tested += 1
                    assert compare(charpoly(n, gains), base) != 0
        print("signed graphs with %d vertices: %d unbalanced ones, none has the spectral radius of its graph" % (n, tested))
    E = [(0, 1), (0, 2), (1, 2), (1, 3), (2, 3), (0, 4)]
    gains = {e: Q(-1 if e == (2, 3) else 1) for e in E}
    p, base = charpoly(5, gains), charpoly(5, {e: ONE for e in E})
    assert [27 * c for c in p] == [27, 0, -27, 1, 6, -1] and [27 * c for c in base] == [27, 0, -27, -5, 4, 1]
    assert not balanced(5, gains) and compare(p, base) == 0
    print("signed example with 5 vertices: unbalanced, both spectral radii are %.6f" % (1 - smallest(p)[1]))


def check_true_cases():
    points = [Q(-1)] + [circle(F(a, b)) for a, b in ((1, 9), (1, 4), (1, 2), (1, 1), (3, 1), (-2, 3))]
    count = 0
    for n in (3, 4, 5, 6):
        for E in connected_graphs(n) if n < 6 else [((0, 1), (1, 2), (0, 2), (0, 3), (1, 4), (2, 5)), ((0, 1), (1, 2), (2, 3), (3, 4), (0, 4), (0, 5)),
                                                    ((0, 1), (1, 2), (0, 2), (2, 3), (3, 4), (4, 5)), ((0, 1), (1, 2), (0, 2), (2, 3), (2, 4), (2, 5))]:
            if len(E) != n:
                continue                                      # exactly one cycle
            core = list(E)
            while True:
                leaves = [v for v in range(n) if sum(v in e for e in core) == 1]
                if not leaves:
                    break
                core = [e for e in core if not set(e) & set(leaves)]
            base = charpoly(n, {e: ONE for e in E})
            for g in points:
                sign = compare(charpoly(n, {e: g if e == core[0] else ONE for e in E}), base)
                assert sign == (-1 if len(core) % 2 else 1)   # odd cycle: smaller root, so larger spectral radius
                count += 1
    print("graphs with exactly one cycle: %d unbalanced gain graphs, spectral radius larger for odd and smaller for even cycles" % count)
    count = 0
    for n in (3, 4, 5):
        E = list(combinations(range(n), 2))
        base = charpoly(n, {e: ONE for e in E})
        assert roots_up_to(sturm(base), F(-1, n - 1)) == 1 and value(base, F(-1, n - 1)) == 0
        for k in range(1, 41):
            gains = {e: ([ONE] + points)[(k * (3 * i + 1) + i * i + k // 7) % 8] for i, e in enumerate(E)}
            if not balanced(n, gains):
                assert compare(charpoly(n, gains), base) < 0
                count += 1
    print("complete graphs with 3 to 5 vertices: %d unbalanced gain graphs, all with larger spectral radius" % count)


def main():
    check_four_vertices()
    check_signed()
    check_true_cases()


if __name__ == "__main__":
    main()
    print("CONFIRMED")
