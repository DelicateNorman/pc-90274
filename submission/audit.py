"""Alternate row-pair generator, small weighted seams and moment checks."""

from fractions import Fraction as Q
from itertools import permutations, product

from collections import Counter, defaultdict

if not __debug__:
    raise RuntimeError("enable assertions")


def arms(p):
    if not p:
        return [list(range(14))]
    return [[0, 1, *range(4, p + 2), 2, 3], [0, 1, *range(p + 2, 2 * p), 2, 3]]


def build(p):
    paths = arms(p)
    w = 2 * p if p else 14
    links = {1 << i | 1 << j for path in paths for i, j in zip(path, path[1:])}
    tests = [
        (1 << v, sum(1 << x for x in path[max(0, k - 1) : k + 2]))
        for path in paths
        for k, v in enumerate(path)
        if not p or v not in (0, 3)
    ]
    legal = [not any(m & e == e for e in links) for m in range(1 << w)]
    rows = [m for m in range(1 << w) if legal[m]]
    need = {}
    for m in rows:
        r = 0
        for b, test in tests:
            if not m & test:
                r |= b
        need[m] = r
    graph = defaultdict(list)
    for y in rows:
        for x in rows:
            if x & y:
                continue
            t = need[y] & ~x
            if not legal[t]:
                continue
            options = y & need[x]
            r = options
            while True:
                graph[x, r].append((y, t))
                if not r:
                    break
                r = (r - 1) & options
    keys = set(graph).union(j for a in graph.values() for j in a)
    return {k: graph[k] for k in sorted(keys)}


def weight(x, q, d):
    return q ** x.bit_count() * d ** ((x & 9).bit_count() - (x & 6).bit_count())


def estimate(p):
    g = build(p)
    print("alternate", p, len(g), sum(map(len, g.values())), flush=True)
    ix = {k: i for i, k in enumerate(g)}
    a = [[ix[j] for j in js] for js in g.values()]
    for q, d, c, bound in (
        [(Q(1), Q(12, 5), 3600, Q(317, 20)), (Q(9, 4), Q(2), 4096, Q(432))]
        if p
        else [(Q(1), Q(1), 1, Q(24))]
    ):
        # Weight destinations, not sources; all tests relative to a fresh vector.
        m = [int(c * weight(x, q, d)) for x, r in g]
        f = [(3 + x.bit_count() + r.bit_count()) * int(bool(p) or not r) for x, r in g]
        for it in range(40):
            t = [v * w for v, w in zip(f, m)]
            h = [sum(t[j] for j in js) for js in a]
            if it < 39:
                f = h
        assert min(f) > 0
        r = (max if p else min)(Q(v, c * w) for v, w in zip(h, f))
        print("extreme", float(r))
        assert r < bound if p else r > bound
        assert r > bound - 1 if p else r < 25


def seam(n, p, q, d, g):
    full = (1 << n) - 1

    def cover(y):
        return y | (y << 1) | (y >> 1) | (y >> (n - 1)) | ((y & 1) << (n - 1))

    col = [x for x in range(1 << n) if not x & ((x << 1) | (x >> (n - 1)))]
    norm = raw = 0
    for x, y in product(col, repeat=2):
        if x & y:
            continue
        f = {(x, y): 1}
        for _ in range(p):
            h = Counter()
            for (u, v), val in f.items():
                for w in col:
                    if w & v == 0 and (u | cover(v) | w) & full == full:
                        h[v, w] += val * q ** v.bit_count()
            f = h
        for (u, v), val in f.items():
            raw += val**2
            norm += val**2 * (q * d) ** (
                x.bit_count() - y.bit_count() - u.bit_count() + v.bit_count()
            )
    trace = 0
    wt = {z: weight(z[0], q, d) for z in g}
    for start in g:
        f = {start: 1}
        for _ in range(n):
            h = Counter()
            for z, val in f.items():
                for y in g[z]:
                    h[y] += val * wt[z]
            f = h
        trace += f.get(start, 0)
    assert norm == trace and raw != trace


def moment():
    # Every order region: attach each square to the later coordinate;
    # integrate monomials from smallest to largest.
    ans = 0
    for order in permutations(range(4)):
        m = 0
        term = Q(1)
        for i, v in enumerate(order):
            m += 1 + 2 * sum((v + d) % 4 in order[:i] for d in [-1, 1])
            term /= m
        ans += term
    print("four-cycle", ans)
    assert ans == Q(2, 21)
    assert Q(1, 3) ** 2 > ans  # a two-edge cycle would violate this rate


if __name__ == "__main__":
    moment()
    g = build(3)
    for n in [4, 5, 6]:
        for q, d in [(Q(1), Q(12, 5)), (Q(9, 4), Q(2))]:
            seam(n, 3, q, d, g)
    print("6 weighted traces; 6 unscaled controls rejected")
    estimate(6)
    estimate(0)
