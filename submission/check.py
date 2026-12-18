"""Exact transfer checks. Run with Python 3.12, assertions enabled."""

from fractions import Fraction as Q
from functools import cache
from math import prod

if not __debug__:
    raise RuntimeError("assertions must be enabled")


def graph(twin, activity, seam):
    w = 12 if twin else 14
    full = (1 << w) - 1
    paths = (
        ([0, 1, 2, 3, 4, 5, 6, 7], [0, 1, 8, 9, 10, 11, 6, 7])
        if twin
        else (list(range(w)),)
    )
    near = [0] * w
    tests = []
    for path in paths:
        for i, v in enumerate(path):
            nbr = sum(1 << u for u in path[max(0, i - 1) : i + 2])
            near[v] |= nbr
            if not twin or i not in (0, len(path) - 1):
                tests.append((v, nbr))

    @cache
    def independent(z):
        if not z:
            return (0,)
        b = z & -z
        return independent(z - b) + tuple(
            x + b for x in independent(z & ~near[b.bit_length() - 1])
        )

    def missed(x):
        t = 0
        for v, nbr in tests:
            if x & nbr == 0:
                t |= 1 << v
        return t

    def forbid(r):
        z = 0
        while r:
            z |= near[r.bit_length() - 1]
            r ^= 1 << (r.bit_length() - 1)
        return z

    def weight(x):
        if not twin:
            return Q(1)
        return prod(
            activity * ({0: seam, 7: seam, 1: 1 / seam, 6: 1 / seam}.get(v, 1))
            for v in range(w)
            if x >> v & 1
        )

    free = {x: missed(x) for x in independent(full)}
    weights = {x: weight(x) for x in free}
    scale = 4096 if activity > 1 else 3600 if twin else 1
    states = [(x, r) for x in free for r in independent(free[x])]
    ix = {z: i for i, z in enumerate(states)}
    adj = []
    mult = []
    for x, r in states:
        a = []
        for extra in independent(full & ~(x | forbid(r))):
            y = r | extra
            j = ix.get((y, free[y] & ~x))
            if j is not None:
                a.append(j)
        adj.append(a)
        c = weights[x] * scale
        assert c.denominator == 1
        mult.append(c.numerator)
    return states, adj, mult, scale


def transfer(twin, activity=Q(1), seam=Q(12, 5)):
    states, adj, mult, scale = graph(twin, activity, seam)
    f = [int(twin or r == 0) for x, r in states]
    for k in range(33):
        g = [c * sum(f[j] for j in a) for c, a in zip(mult, adj)]
        if k != 32:
            f = g
    assert min(f) > 0
    n, e = len(states), sum(map(len, adj))
    ratios = [Q(b, a * scale) for a, b in zip(f, g)]
    print(
        "twin" if twin else "open",
        n,
        e,
        scale,
        "ratios (display only)",
        float(min(ratios)),
        float(max(ratios)),
    )
    if twin:
        assert (n, e) == (3420, 51278)
        assert max(ratios) < (432 if activity > 1 else Q(317, 20))
    else:
        assert (n, e) == (21845, 461611)
        assert min(ratios) > 24


def gap():
    # With logs multiplied by 8: d=B-H, B=log(21/2), H=log(9).
    B, H, A = Q(21, 2), 9, 25
    assert H < B < A and A**6 > B**5
    for k in (3, 4):
        assert (1 + Q(4, k)) ** 2 >= (B / H) ** (k // 2) * Q(A) ** (2 - k) * B ** (
            k - 1
        )
    assert (A**218 * B**485) ** 3 > Q(317, 20) ** 2000
    print("strict sparse and loop gaps checked")
    # log(432)/12 - log(24)/15 < .363 log(9/4).
    assert 432**250 < 24**200 * Q(9, 4) ** 1089
    # (1/4) log((33/32)(47/32)) < .137 log(9/4).
    assert Q(33 * 47, 32**2) ** 250 < Q(9, 4) ** 137
    print("strict static and kinetic gaps checked")


if __name__ == "__main__":
    for twin in (False, True):
        transfer(twin)
    transfer(True, Q(9, 4), Q(2))
    gap()
