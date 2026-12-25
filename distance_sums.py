# Program for the section on sums of a decreasing function of the distance.
#
# For a connected graph with n vertices, N_j(v) = number of vertices other than v at distance at most j from v, and
# c_j = min(2j, n-1), the value for every vertex of the cycle. If f is nonincreasing, then the sum of f(d(u,v)) over v is a
# sum of nonnegative multiples of the N_j(u). So the theorem for all f follows from statements about the numbers N_j alone:
#   (A) a vertex u of least eccentricity has N_j(u) >= c_j for all j;
#   (B) in a graph that is neither a path nor a cycle some vertex v has N_j(v) >= c_j for all j, and > for some j;
#   (C) in a path and in a cycle N_j(v) <= c_j for all v and j, with equality for all j at some vertex.
# Checked for all labeled connected graphs with 3 to 6 vertices and for 10000 random graphs with 7 to 40 vertices.
# Also the closed forms of the value of the cycle for f(i) = i t^i, in fractions. Python 3, no packages.
from fractions import Fraction as F


def reach(adj, v, n):
    """N_1(v), ..., N_(n-1)(v), or None if the graph is not connected; adj = neighborhoods as bit masks"""
    seen, new, out = 1 << v, 1 << v, []
    for _ in range(n - 1):
        near, rest = 0, new
        while rest:
            low = rest & -rest
            near |= adj[low.bit_length() - 1]
            rest ^= low
        new = near & ~seen
        seen |= new
        out.append(bin(seen).count("1") - 1)
    return out if out[-1] == n - 1 else None


def check(adj, n):
    """0 if not connected, 1 for a path or a cycle, 2 for other graphs"""
    N = []
    for v in range(n):
        r = reach(adj, v, n)
        if r is None:
            return 0
        N.append(r)
    c = [min(2 * j, n - 1) for j in range(1, n)]
    ecc = [r.index(n - 1) + 1 for r in N]
    for v in range(n):
        if ecc[v] == min(ecc):
            assert all(x >= y for x, y in zip(N[v], c))                                      # (A)
    good = [r for r in N if all(x >= y for x, y in zip(r, c))]
    if max(bin(a).count("1") for a in adj) <= 2:                                             # path or cycle
        assert c in N and all(x <= y for r in N for x, y in zip(r, c))                       # (C)
        return 1
    assert any(r != c for r in good)                                                         # (B)
    return 2


def check_all(n):
    pairs = [(i, j) for i in range(n) for j in range(i)]
    count = [0, 0, 0]
    for G in range(1 << len(pairs)):
        adj = [0] * n
        for t, (i, j) in enumerate(pairs):
            if G >> t & 1:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
        count[check(adj, n)] += 1
    print("n = %d: %d connected labeled graphs, %d of them paths and cycles" % (n, count[1] + count[2], count[1]))


def check_random(number):
    state = 20261224

    def rnd(m):
        nonlocal state
        state = (state * 6364136223846793005 + 1442695040888963407) % 2**64
        return (state >> 33) % m

    for _ in range(number):
        n = 7 + rnd(34)
        adj = [0] * n

        def join(i, j):
            if i != j:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
        width = 1 + rnd(4)                      # long thin graphs are the interesting ones
        for i in range(1, n):
            join(i, i - 1 - rnd(min(width, i)))
        for _ in range(rnd(4)):
            i = rnd(n)
            join(i, max(0, i - 1 - rnd(5)) if rnd(3) else rnd(n))
        assert check(adj, n)
    print("%d random connected graphs with 7 to 40 vertices: no exception" % number)


def cycle_value(n, t):
    return sum((j + 1) // 2 * t**((j + 1) // 2) for j in range(1, n))


def check_closed_forms():
    for s in (F(1, 2), F(1, 3), F(2, 3), F(3, 5), F(1, 7)):                                  # s = square root of t
        t = s * s
        assert t < F(1, 2)
        for n in range(3, 25):
            c = cycle_value(n, t)
            odd = s * (2 * s + (n - 1) * s**(n + 2) - (n + 1) * s**n) / (1 - t)**2           # printed for odd n
            if n % 2:
                assert c == odd
            else:
                h = n // 2
                assert c == h * t**h + (2 * t - n * t**h + (n - 2) * t**(h + 1)) / (1 - t)**2
                assert h * t**h + odd > c                                                     # printed for even n: too large
    t, n = F(1, 4), 4
    printed = 2 * t**2 + F(1, 2) * (1 + 3 * t**3 - 5 * t**2) / (1 - t)**2
    assert (printed, cycle_value(4, t), 3 * t) == (F(7, 9), F(5, 8), F(3, 4))
    assert max(cycle_value(4, t), 3 * t) < printed
    for t in (F(51, 100), F(3, 4), F(99, 100)):
        assert 3 * t < cycle_value(4, t) and 4 * t < cycle_value(5, t)                       # complete graphs, t > 1/2
    for t in (F(1, 10), F(49, 100), F(1, 2)):
        assert 3 * t >= cycle_value(4, t) and 4 * t >= cycle_value(5, t)
    print("closed forms: right for odd n, corrected for even n; n = 4, t = 1/4: printed 7/9, cycle 5/8, complete graph 3/4")


def main():
    for n in range(3, 7):
        check_all(n)
    check_random(10000)
    check_closed_forms()


if __name__ == "__main__":
    main()
    print("CONFIRMED")
