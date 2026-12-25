# Program for the section on the inverse sum indeg energy of trees (Theorem on the path P_n and the tree A_n).
#
# ISI matrix of a graph: entry d_u d_v / (d_u + d_v) for every edge uv, 0 elsewhere. Energy = sum of the absolute eigenvalues.
#
# How rounding is controlled: floating point numbers only propose approximations x of the positive eigenvalues, as
# multiples of 10^-9. For each of them the numbers of eigenvalues above x - 10^-7 and above x + 10^-7 are counted in whole
# numbers, by Gaussian elimination from the leaves to the root (Sylvester's law of inertia). So every eigenvalue is
# enclosed in an interval of length 2*10^-7, and the energy of a tree between two rational numbers.
#
# Checks: 1. all trees with 4 to 8 vertices; 2. A_n against P_n for 9 <= n <= 96; 3. the inequality of the lemma for 0 <= c <= 1;
# 4. the final inequality for k >= 31, that is n >= 97. Python 3, no packages.
from fractions import Fraction as F
from math import gcd

UNIT = 10**9                      # approximations are multiples of 1/UNIT
HALF = 100                        # half length of the enclosures, in the same unit


class Tree:
    """A tree with rational squared edge weights W/D, elimination order from the leaves to vertex 0."""

    def __init__(self, n, edges, weights=None):
        assert len(edges) == n - 1
        deg = [0] * n
        for u, v in edges:
            deg[u] += 1
            deg[v] += 1
        if weights is None:
            weights = [F(deg[u] * deg[v], deg[u] + deg[v]) for u, v in edges]
        squares = [w * w for w in weights]
        self.n, self.deg = n, deg
        self.D = 1
        for s in squares:
            self.D *= s.denominator // gcd(self.D, s.denominator)
        adj = [[] for _ in range(n)]
        for (u, v), s in zip(edges, squares):
            adj[u].append((v, int(s * self.D)))
            adj[v].append((u, int(s * self.D)))
        parent, order = [None] * n, [0]
        self.children = [[] for _ in range(n)]
        for u in order:
            for v, W in adj[u]:
                if v != parent[u]:
                    parent[v] = u
                    self.children[u].append((v, W))
                    order.append(v)
        assert len(order) == n     # connected, so it is a tree
        self.order = order[::-1]
        self.top = 2 * float(max(weights)) * max(deg)

    def above(self, X):
        """exact number of eigenvalues larger than X/UNIT (X must not hit an eigenvalue of a subtree)"""
        D, positive = self.D, 0
        num, den = [0] * self.n, [0] * self.n          # pivot of v = num[v]/den[v]
        for v in self.order:
            p, s = 1, 0                                # p = product of the num of the children, s/p = sum of W den/num
            for c, W in self.children[v]:
                s = s * num[c] + W * den[c] * p
                p *= num[c]
            num[v] = X * D * p - UNIT * s
            den[v] = UNIT * D * p
            if num[v] == 0:
                raise ZeroDivisionError("zero pivot")
            positive += (num[v] > 0) == (den[v] > 0)
        return self.n - positive                       # positive pivots of x - S are eigenvalues of S below x

    def above_float(self, x):
        D, positive, piv = self.D, 0, [0.0] * self.n
        for v in self.order:
            a = x
            for c, W in self.children[v]:
                a -= W / D / piv[c]
            piv[v] = a = a or 1e-200                   # a zero pivot counts as a tiny positive one
            positive += a > 0
        return self.n - positive

    def energy(self):
        """two rational numbers that enclose the sum of the absolute eigenvalues"""
        pos, total = self.above(HALF), 0               # eigenvalues above 10^-7; the others, of any sign, are at most 10^-7
        for i in range(1, pos + 1):                    # the i-th largest eigenvalue
            lo, hi = 0.0, self.top
            for _ in range(52):
                mid = (lo + hi) / 2
                if self.above_float(mid) >= i:
                    lo = mid
                else:
                    hi = mid
            X = round(lo * UNIT)
            assert self.above(X - HALF) >= i > self.above(X + HALF)
            total += X
        # trees are bipartite, so the spectrum is symmetric: energy = 2 * (sum of the positive eigenvalues)
        return F(2 * (total - pos * HALF), UNIT), F(2 * total + self.n * HALF, UNIT)


def path(n):
    return [(i, i + 1) for i in range(n - 1)]


def A(n):
    """spine 0..k-1, k = floor((n-4)/3); a leg of two vertices at every spine vertex, one more leg at both ends,
    and the additional leg at vertex 0 has n - 4 - 3k more vertices"""
    k, r = divmod(n - 4, 3)
    edges, new = path(k), k
    for start, length in [(i, 2) for i in range(k)] + [(0, 2 + r), (k - 1, 2)]:
        for _ in range(length):
            edges.append((start, new))
            start, new = new, new + 1
    assert new == n
    return edges


def canonical(n, edges):
    adj = [[] for _ in range(n)]
    for u, v in edges:
        adj[u].append(v)
        adj[v].append(u)
    code = lambda v, p: "(" + "".join(sorted(code(w, v) for w in adj[v] if w != p)) + ")"
    return min(code(v, -1) for v in range(n))


def all_trees(n):
    """all trees with n vertices: add a leaf to every tree with n-1 vertices in every way"""
    level = {canonical(1, []): []}
    for m in range(1, n):
        level = {canonical(m + 1, e + [(v, m)]): e + [(v, m)] for e in level.values() for v in range(m)}
    return level


def check_small():
    for n, number in ((4, 2), (5, 3), (6, 6), (7, 11), (8, 23)):
        trees = all_trees(n)
        assert len(trees) == number
        best = canonical(n, A(7) if n == 7 else path(n))
        value = {c: Tree(n, e).energy() for c, e in trees.items()}
        second = max(hi for c, (lo, hi) in value.items() if c != best)
        assert value[best][0] > second
        print("n = %d: %2d trees, largest energy %.6f for %s only, all others at most %.6f"
              % (n, number, value[best][0], "the spider A_7" if n == 7 else "the path", second))


def check_middle():
    worst = None
    for n in range(9, 97):
        low, high = Tree(n, A(n)).energy()[0], Tree(n, path(n)).energy()[1]
        assert low > high, n
        if worst is None or low - high < worst[0]:
            worst = (low - high, n)
    assert worst[0] > F(7, 1000)
    print("9 <= n <= 96: energy of A_n larger than that of P_n, smallest difference %.6f for n = %d" % worst)


# polynomials in c as lists of coefficients, lowest first
def add(*ps):
    return [sum(p[i] for p in ps if i < len(p)) for i in range(max(map(len, ps)))]


def mul(p, q):
    r = [F(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def times(a, p):
    return [a * x for x in p]


def check_lemma():
    q = [F(53, 40), F(-33, 40), F(15, 40)]
    c = [F(0), F(1)]
    # det(x - M(c)) = x^3 - 3c x^2 - (424/225) x + (4/3)c, by expansion of the 3 x 3 determinant
    a2, b2 = F(6, 5)**2, F(2, 3)**2
    assert a2 + b2 == F(424, 225) and 3 * b2 == F(4, 3)
    q2, q3 = mul(q, q), mul(mul(q, q), q)
    value = add(times(-1, q3), times(-3, mul(c, q2)), times(F(424, 225), q), times(F(4, 3), c))      # at x = -q(c)
    R = times(576000, value)
    assert R == [98315, -658389, 1488876, -1153197, 306180, -42525, -30375]
    V = R[:4] + [R[4] + R[5] + R[6]]                                    # c^5 and c^6 replaced by c^4, which is larger on [0,1]
    assert R[5] < 0 and R[6] < 0 and V[4] == 233280
    Q, s = [F(1534737, 2), F(-989901), F(233280)], F(7, 20)
    L = add(V, times(-1, mul(mul([-s, 1], [-s, 1]), Q)))
    assert L[2:] == [0, 0, 0] and L[0] > 4312 and L[1] > 31             # V = (c - 7/20)^2 Q(c) + L(c)
    assert sum(Q) == F(21495, 2) and Q[1] + 2 * Q[2] < 0                # Q decreases on [0,1] and Q(1) > 0
    print("lemma: 576000 det(-q(c) - M(c)) >= (c - 7/20)^2 Q(c) + %.4f + %.4f c with Q(1) = %s > 0" % (L[0], L[1], sum(Q)))


def check_large():
    p0, p1 = F(314159, 100000), F(31416, 10000)                         # p0 < pi < p1
    third = {0: F(4, 3), 1: 2 * F(36055, 10000) / 3, 2: 2 * F(58309, 10000) / 3}
    assert F(36055, 10000)**2 < 13 and F(58309, 10000)**2 < 34
    slope = F(3025, 1000) - F(93, 10) / p0
    assert slope > F(647, 10000)
    for r in range(3):
        constant = -F(375, 1000) - F(135, 100) + F(4, 3) + 2 - (F(439, 30) + 4 * r) / p0 + third[r]
        k = 31
        n = 3 * k + 4 + r
        error = F(135, 100) * p1 / (4 * (k + 1)) + p1 / 5 * (F(2, 3 * (n + 1)) + F(1, 3 * (n - 1)))
        assert slope * k + constant - error > F(4, 100)                 # increases with k, because the error decreases
        print("n = 3k + %d, k >= 31: difference at least %.4f k %+.4f - %.4f > 0" % (4 + r, slope, constant, error))


def main():
    check_small()
    check_middle()
    check_lemma()
    check_large()


if __name__ == "__main__":
    main()
    print("CONFIRMED")
