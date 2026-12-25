# Program for the section on the maximum average degree of a graph and its complement.
#
# Mad(G) = largest value of 2 e(H) / |H| over the subgraphs H of G. M(n) = largest f(x) = (x-1)(n-x)(n+x-1)/n, x = 1..n.
# Checks, all in whole numbers or fractions:
# 1. all labeled graphs with 3 to 6 vertices, from the definition: largest product and largest sum, and which graphs reach them;
# 2. the bound of the proof for all pairs (a, b) of set sizes and all numbers of edges, 3 <= n <= 60: same maxima, reached once;
# 3. the inequalities of the proof for 3 <= n <= 400; 4. the formula for the best x and the n with two best x, n <= 60000.
# Python 3, no packages.
from fractions import Fraction as F
from math import isqrt


def f(n, x):
    return F((x - 1) * (n - x) * (n + x - 1), n)


def best(n):
    top = max(f(n, x) for x in range(1, n + 1))
    return top, [x for x in range(1, n + 1) if f(n, x) == top]


def best_sum(n):
    return n - 1 + F((n - 1)**2 // 4, n), sorted({(n + 1) // 2, (n + 2) // 2})


def check_graphs(n):
    pairs = [(i, j) for i in range(n) for j in range(i)]
    sets = []                                    # vertex sets with at least two vertices: mask of the pairs inside, pairs, weight
    for S in range(1, 1 << n):
        k = bin(S).count("1")
        if k > 1:
            mask = sum(1 << t for t, (i, j) in enumerate(pairs) if S >> i & S >> j & 1)
            sets.append((mask, k * (k - 1) // 2, 120 // k))       # 2e/k = e * (120/k) / 60, and k divides 120 for k <= 6
    cliques = {}                                 # edge sets of K_x with n - x isolated vertices
    for mask, m, w in sets:
        cliques[mask] = 120 // w
    everything = (1 << len(pairs)) - 1
    product, total = (0, []), (0, [])
    for G in range(1 << len(pairs)):
        p = q = 0
        for mask, m, w in sets:
            e = bin(G & mask).count("1")
            if e * w > p:
                p = e * w
            if (m - e) * w > q:
                q = (m - e) * w
        for value, store in ((p * q, "product"), (p + q, "sum")):
            old = product if store == "product" else total
            if value > old[0]:
                old = (value, [G])
            elif value == old[0]:
                old[1].append(G)
            if store == "product":
                product = old
            else:
                total = old
    for (value, graphs), scale, (target, xs) in ((product, 3600, best(n)), (total, 60, best_sum(n))):
        assert F(value, scale) == target
        wanted = {G for G, x in cliques.items() if x in xs}
        assert set(graphs) == wanted | {everything ^ G for G in wanted}
    print("all %5d graphs with %d vertices: largest product %s, largest sum %s, only for cliques with isolated vertices and their complements"
          % (1 << len(pairs), n, best(n)[0], best_sum(n)[0]))


def check_relaxation(limit):
    """largest (2 e1/a) * (2 e2/b) and largest 2 e1/a + 2 e2/b under the conditions that the proof uses"""
    two = lambda k: k * (k - 1) // 2
    for n in range(3, limit + 1):
        (top, xs), (stop, ys) = best(n), best_sum(n)
        reached, sreached = set(), set()
        for a in range(1, n + 1):
            for b in range(a, n + 1):
                both = two(a) + two(b) - two(max(0, a + b - n))       # pairs inside X or inside Y
                low, high = max(0, both - two(b)), two(a)             # e1 with e2 = min(C(b,2), both - e1)
                mid = both // 2                                       # e1 (both - e1) is largest next to both/2
                for e1 in {low, high, min(max(mid, low), high), min(max(mid + 1, low), high)}:
                    e2 = min(two(b), both - e1)
                    value = F(4 * e1 * e2, a * b)
                    assert value <= top
                    if value == top:
                        reached.add((a, b, e1, e2))
                    value = F(2 * e1, a) + F(2 * e2, b)               # linear in e1, so the ends low and high suffice
                    assert value <= stop
                    if value == stop:
                        sreached.add((a, b, e1, e2))
        assert reached == {(x, n, two(x), two(n) - two(x)) for x in xs}
        assert sreached == {(x, n, two(x), two(n) - two(x)) for x in ys}
    print("bound of the proof for 3 <= n <= %d: the maxima are M(n) and M(2,n), reached only by a = |clique|, b = n" % limit)


def check_inequalities(limit):
    for n in range(3, limit + 1):
        top = max((x - 1) * (n - x) * (n + x - 1) for x in range(1, n + 1))            # n M(n)
        assert 8 * top >= n * (n - 1) * (3 * n - 4)                                     # M(n) >= (n-1)(3n-4)/8
        assert 2 * (n - 1)**2 < (n - 1) * (3 * n - 4)                                   # case 1
        for a in range(1, n + 1):
            assert 5 * (2 * a * a + n * (n + 1)) >= 7 * (2 * n + 1) * a                 # case 2
        assert 25 * (n - 1) * (3 * n - 4) - 2 * (6 * n - 7)**2 == (3 * n - 1) * (n - 2) > 0
        assert 5 * (5 * n - 6) - 4 * (6 * n - 7) == n - 2 > 0                           # the same case for the sum
        for x in range(1, n + 1):
            if 2 * x * (x - 1) > n * (n - 1):
                assert x * (3 * n - 4) > 2 * n * (n - 1)                                # case 3
        for a in range(1, n + 1):
            for b in (a, (a + n) // 2, n):
                m = a + b - n
                assert a * (a - 1) + b * (b - 1) - m * (m - 1) == n * (n - 1) - 2 * (n - a) * (n - b)
    print("inequalities of the proof: right for 3 <= n <= %d" % limit)


def check_best_x(limit):
    double, x = [], 1
    for n in range(2, limit + 1):
        while 3 * x * x - x < n * n - n:         # f increases from x to x+1 exactly while 3x^2 - x < n^2 - n
            x += 1
        tie = 3 * x * x - x == n * n - n
        if tie:
            double.append((n, x, x + 1))
        assert (7 + isqrt(12 * n * n - 12 * n + 1)) // 6 == x + tie
        if n <= 300 and n > 2:
            assert best(n)[1] == ([x, x + 1] if tie else [x])
    assert [d[0] for d in double] == [2, 21, 286, 3977, 55386]
    print("best x = floor((7 + sqrt(12n^2 - 12n + 1))/6) for n <= %d; two best x for (n, x, x') =" % limit, double)


def main():
    for n in range(3, 7):
        check_graphs(n)
    check_relaxation(60)
    check_inequalities(400)
    check_best_x(60000)


if __name__ == "__main__":
    main()
    print("CONFIRMED")
