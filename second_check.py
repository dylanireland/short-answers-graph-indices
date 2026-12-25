# Second program for all four sections. It shares no code with the other programs and uses other methods.
#
# Section 2: all graphs with 7 vertices up to isomorphism (list in graphs.json), Mad by a recursion over all vertex sets.
# Section 3: characteristic polynomials from weighted matchings, every root enclosed by a change of sign, in whole numbers.
# Section 4: sums of several decreasing functions of the distance for all connected graphs with 7 vertices.
# Section 5: elimination in complex floating point arithmetic decides whether r - L(Phi) is positive definite.
# Python 3, no packages. The last line has to be CONFIRMED.
import cmath
import json
import math
import os
from decimal import Decimal, getcontext
from fractions import Fraction
from itertools import permutations, product

getcontext().prec = 250
DATA = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "graphs.json")))


# ---------------------------------------------------------------- the list of graphs with 7 vertices
def decode(text):
    """graph6 format, 7 vertices: neighborhoods as bit masks"""
    bits = "".join(format(ord(ch) - 63, "06b") for ch in text[1:])
    nb, k = [0] * 7, 0
    for j in range(1, 7):
        for i in range(j):
            if bits[k] == "1":
                nb[i] |= 1 << j
                nb[j] |= 1 << i
            k += 1
    return nb


def colors(nb):
    """vertex colors that do not depend on the numbering"""
    col = [bin(x).count("1") for x in nb]
    for _ in range(3):
        col = [hash((col[v], tuple(sorted(col[w] for w in range(7) if nb[v] >> w & 1)))) for v in range(7)]
    return col


def edge_counts(nb):
    e = [0] * 128
    for S in range(1, 128):
        v = S.bit_length() - 1
        e[S] = e[S ^ 1 << v] + bin(nb[v] & S).count("1")
    return e


def list_is_complete(graphs):
    """The graphs of the list are pairwise not isomorphic, and their isomorphism classes together have 2^21 members, so none is missing."""
    seen, total = set(), 0
    for nb in graphs:
        col = colors(nb)
        classes = [[v for v in range(7) if col[v] == c] for c in sorted(set(col))]
        best, times = None, 0                   # smallest code over all numberings that respect the colors, and how often it occurs
        for parts in product(*[list(permutations(c)) for c in classes]):
            order = [v for part in parts for v in part]
            code = 0
            for j in range(1, 7):
                for i in range(j):
                    code = 2 * code + (nb[order[j]] >> order[i] & 1)
            if best is None or code < best:
                best, times = code, 1
            elif code == best:
                times += 1
        seen.add((tuple(sorted(col)), best))
        total += 5040 // times                  # times = number of automorphisms
    assert len(seen) == len(graphs) == 1044 and total == 2**21


# ---------------------------------------------------------------- Section 2
def section2(graphs):
    size = [bin(S).count("1") for S in range(128)]
    products, sums = {}, {}
    for number, nb in enumerate(graphs):
        e = edge_counts(nb)
        p = max(Fraction(2 * e[S], size[S]) for S in range(1, 128))
        q = max(Fraction(size[S] * (size[S] - 1) - 2 * e[S], size[S]) for S in range(1, 128))
        products.setdefault(p * q, []).append(number)
        sums.setdefault(p + q, []).append(number)
    assert max(products) == Fraction(90, 7) and max(sums) == Fraction(51, 7)
    for table in (products, sums):              # these degrees belong only to K_4 with 3 isolated vertices and to its complement
        found = sorted(sorted(bin(x).count("1") for x in graphs[i]) for i in table[max(table)])
        assert found == [[0, 0, 0, 3, 3, 3, 3], [3, 3, 3, 3, 6, 6, 6]]
    print("Section 2: 1044 graphs with 7 vertices, largest product 90/7 and largest sum 51/7, both only for K_4 with 3 isolated vertices and its complement")


# ---------------------------------------------------------------- Section 3
def matchings(parent, weight):
    """coefficients: sum over the matchings with j edges of the product of the weights; vertices are numbered so that parent[v] < v"""
    n = len(parent)

    def times(a, b):
        r = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] += x * y
        return r

    free = [[1] for _ in range(n)]              # matchings of the subtree that miss its root
    used = [[] for _ in range(n)]               # matchings that contain the root
    for v in range(n - 1, 0, -1):
        both = list(free[v]) + [0] * max(0, len(used[v]) - len(free[v]))
        for i, x in enumerate(used[v]):
            both[i] += x
        p = parent[v]
        a, b = times(used[p], both) if used[p] else [], [0] + times(free[p], [weight[v] * x for x in free[v]])
        used[p] = [(a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0) for i in range(max(len(a), len(b)))]
        free[p] = times(free[p], both)
    r = [(free[0][i] if i < len(free[0]) else 0) + (used[0][i] if i < len(used[0]) else 0) for i in range(max(len(free[0]), len(used[0])))]
    while r[-1] == 0:
        r.pop()
    return r


def enclose(m, scale):
    """bounds for 2 * (sum of sqrt(z/scale)) over the roots z of p = z^k - m_1 z^(k-1) + m_2 z^(k-2) - ..., where all roots are real.
    For such a polynomial the number of roots above a, with multiplicity, is exactly the number of changes of sign in the
    coefficients of p(z + a) (rule of Descartes). This is computed in whole numbers for approximations of the roots."""
    unit = 10**12                               # the approximations are multiples of 1/unit
    p = [(-1)**j * x for j, x in enumerate(m)]
    big = [c * unit**j for j, c in enumerate(p)]

    def above(a):
        q = big[:]
        for end in range(len(q), 1, -1):
            for i in range(1, end):
                q[i] += a * q[i - 1]
        signs = [c > 0 for c in q if c]
        return sum(s != t for s, t in zip(signs, signs[1:]))

    low, high, found = Decimal(0), Decimal(0), 0
    d, x = [Decimal(c) for c in p], Decimal(-p[1] + 1)
    while len(d) > 1:                           # Newton from the right, then division by the linear factor
        small = False                           # one more step after the first tiny one, so that double roots stay real
        while True:
            f = g = Decimal(0)
            for c in d:
                g = g * x + f
                f = f * x + c
            step = f / g
            x -= step
            if small:
                break
            small = abs(step) < Decimal(10)**-60 * x
        nxt = [d[0]]
        for c in d[1:-1]:
            nxt.append(nxt[-1] * x + c)
        d, z, found = nxt, int(x * unit), found + 1
        assert above(z - scale) >= found > above(z + scale)
        low += (Decimal(z - scale) / unit / scale).sqrt()
        high += (Decimal(z + scale) / unit / scale).sqrt()
        x += Decimal(1) / 1000
    return 2 * low - Decimal(10)**-60, 2 * high + Decimal(10)**-60


def isi(parent, lcm):
    n = len(parent)
    deg = [0] * n
    for v in range(1, n):
        deg[v] += 1
        deg[parent[v]] += 1
    weight = [0] * n
    for v in range(1, n):
        a, b = deg[v], deg[parent[v]]
        assert a * b * lcm % (a + b) == 0
        weight[v] = (a * b * lcm // (a + b))**2
    return tuple(matchings(parent, weight)), max(deg)


def spine_tree(n):
    """A_n with parent[v] < v: the longer leg first, then the spine with its legs"""
    k, r = (n - 4) // 3, (n - 4) % 3
    parent, spine = [None], None
    for _ in range(1 + r):
        parent.append(len(parent) - 1)
    for i in range(k):
        parent.append(len(parent) - 1 if i == 0 else spine)
        spine = len(parent) - 1
        for _ in range(1 + (i == k - 1)):
            parent += [spine, len(parent)]
    assert len(parent) == n
    return parent


def section3():
    for n in range(4, 9):
        table = {}
        for choice in product(*[range(v) for v in range(1, n)]):                      # every tree has such a numbering
            m, top = isi([None] + list(choice), 420 if n < 8 else 840)
            table.setdefault(m, set()).add(top == 2)
        scale = (420 if n < 8 else 840)**2
        value = {m: enclose(m, scale) for m in table}
        order = sorted(value, key=lambda m: value[m][0], reverse=True)
        assert value[order[0]][0] > value[order[1]][1]
        assert table[order[0]] == ({False} if n == 7 else {True})
        if n == 7:
            exact = (40 + 8 * Decimal(67).sqrt()) / 15
            assert value[order[0]][0] < exact < value[order[0]][1]
            exact = 2 * (Decimal(13).sqrt() + (31 + 12 * Decimal(2).sqrt()).sqrt()) / 3
            assert value[order[1]][0] < exact < value[order[1]][1]
    smallest = None
    for n in list(range(9, 97)) + [97, 98, 99, 160]:
        a = enclose(isi(spine_tree(n), 30)[0], 900)[0]
        b = enclose(isi([None] + list(range(n - 1)), 30)[0], 900)[1]
        assert a > b
        if smallest is None or a - b < smallest[0]:
            smallest = (a - b, n)
        if n > 96:                               # the two estimates of the proof
            k, r = (n - 4) // 3, (n - 4) % 3
            S = sum(abs(math.cos(i * math.pi / (k + 1))) for i in range(1, k + 1))
            unit = lambda j: 2 * sum(abs(math.cos(i * math.pi / (j + 1))) for i in range(1, j + 1))
            below = 3.025 * k - .375 + 1.35 * S + 4 / 3 + (4 / 3, 2 * math.sqrt(13) / 3, 2 * math.sqrt(34) / 3)[r]
            above = 2 / 3 * unit(n) + 1 / 3 * unit(n - 2)
            assert float(a) > below > above > float(b)
    print("Section 3: the path is best for n = 4, 5, 6, 8 and not for 7; A_n is better for 9 <= n <= 96, smallest difference %.6f for n = %d"
          % smallest)


# ---------------------------------------------------------------- Section 4
def section4(graphs):
    functions = [[Fraction(i) * t**i for i in range(1, 7)] for t in (Fraction(1, 5), Fraction(2, 5), Fraction(499, 1000))]
    functions += [[Fraction(1, i) for i in range(1, 7)], [Fraction(1, 2**i) for i in range(1, 7)], [Fraction(-i) for i in range(1, 7)],
                  [Fraction(x) for x in (100, 99, 98, 2, 1, 0)], [Fraction(x) for x in (100, 3, 2, 1, 0, -90)]]
    count, equal = 0, [set() for _ in functions]
    for number, nb in enumerate(graphs):
        dist = [[0 if u == v else 1 if nb[u] >> v & 1 else 99 for v in range(7)] for u in range(7)]
        for k in range(7):
            for u in range(7):
                for v in range(7):
                    dist[u][v] = min(dist[u][v], dist[u][k] + dist[k][v])
        if max(map(max, dist)) > 6:
            continue
        count += 1
        central = min(range(7), key=lambda u: max(dist[u]))
        for f, places in zip(functions, equal):
            sums = [sum(f[d - 1] for d in row if d) for row in dist]
            cycle = 2 * (f[0] + f[1] + f[2])
            assert sums[central] >= cycle
            if max(sums) == cycle:
                places.add(number)
    assert count == 853
    for places in equal:
        assert len(places) == 2 and all(max(bin(x).count("1") for x in graphs[i]) == 2 for i in places)
    print("Section 4: 853 connected graphs with 7 vertices, 8 decreasing functions: at least the value of the cycle, equal only for the path and the cycle")


# ---------------------------------------------------------------- Section 5
def positive(n, gains, r):
    """is r - L(Phi) positive definite? Gaussian elimination without exchanges"""
    deg = [0] * n
    for u, v in gains:
        deg[u] += 1
        deg[v] += 1
    M = [[complex(r - 1) if i == j else 0j for j in range(n)] for i in range(n)]
    for (u, v), g in gains.items():
        M[u][v] = g / math.sqrt(deg[u] * deg[v])
        M[v][u] = g.conjugate() / math.sqrt(deg[u] * deg[v])
    for k in range(n):
        if M[k][k].real <= 0:
            return False
        for i in range(k + 1, n):
            f = M[i][k] / M[k][k]
            for j in range(k, n):
                M[i][j] -= f * M[k][j]
    return True


def radius(n, gains):
    lo, hi = 0.5, 2.5
    for _ in range(46):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if positive(n, gains, mid) else (mid, hi)
    return hi


def section5():
    turn = lambda degrees: cmath.exp(1j * math.radians(degrees))
    square = lambda g, h: {(0, 1): 1 + 0j, (0, 2): g, (0, 3): 1 + 0j, (1, 2): 1 + 0j, (1, 3): h}
    w = complex(1, 2 * math.sqrt(2)) / 3
    for gains in (square(1 + 0j, 1 + 0j), square(w, w)):
        assert abs(radius(4, gains) - 5 / 3) < 1e-9
    tested = 0
    for s in range(-180, 180, 6):
        for t in range(-180, 180, 6):
            K = 4 * (math.cos(math.radians(s)) + math.cos(math.radians(t))) - 3 * math.cos(math.radians(s + t)) - 5
            if abs(K) > 1e-6:
                assert positive(4, square(turn(s), turn(t)), 5 / 3) == (K > 0)
                tested += 1
    five = {(0, 1): 1 + 0j, (0, 2): 1 + 0j, (1, 2): 1 + 0j, (1, 3): 1 + 0j, (2, 3): 1 + 0j, (0, 4): 1 + 0j}
    for sign in (1, -1):
        five[2, 3] = complex(sign)
        assert abs(radius(5, five) - (7 + math.sqrt(13)) / 6) < 1e-9
    state, cases = 1, 0

    def rnd(m):
        nonlocal state
        state = (state * 69069 + 5) % 2**32
        return (state >> 8) % m
    for n in range(3, 10):
        for _ in range(40):
            c = {(u, v): turn(rnd(360)) for v in range(n) for u in range(v)}                  # complete graph
            if any(abs(c[0, u] * c[u, v] - c[0, v]) > 1e-9 for v in range(2, n) for u in range(1, v)):
                assert radius(n, c) > n / (n - 1) + 1e-6
                cases += 1
            length = 3 + 2 * rnd((n - 1) // 2)                                                # an odd cycle with trees
            edges = [(v - 1, v) for v in range(1, length)] + [(0, length - 1)] + [(rnd(v), v) for v in range(length, n)]
            plain = {e: 1 + 0j for e in edges}
            twisted = dict(plain)
            twisted[0, length - 1] = turn(10 + rnd(341))
            assert radius(n, twisted) > radius(n, plain) + 1e-9
            cases += 1
    print("Section 5: the examples; %d pairs of angles for K_4 minus an edge; %d complete graphs and graphs with one odd cycle" % (tested, cases))


graphs = [decode(text) for text in DATA["graphs7"]]
list_is_complete(graphs)
section2(graphs)
section3()
section4(graphs)
section5()
print("CONFIRMED")
