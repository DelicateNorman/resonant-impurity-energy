"""Check the grid forms by full labelled sums and exact cell integration."""

from itertools import product
from grid import matrix, upper, Q, need

for n, p, k, m in [(1, 4, 3, 4), (2, 51, 17, 4), (3, 5, 4, 3)]:
    states, A, w = matrix(n, p, k, m)
    data = {s: (-1) ** j * (3 + j * j) for j, s in enumerate(states)}
    v = list(data.values())

    def val(z):
        return data.get(tuple(sorted(z)), 0)

    knet = Q(0)
    for z in product(range(m + 1), repeat=n):
        b = Q(1, p) ** z.count(0) * Q(1, k) ** (n - z.count(0))
        if z[0] == 0:
            knet -= n * (p + 1) * b * val(z) ** 2
        if z[0] < m:
            knet += (
                n
                * b
                * (p if z[0] == 0 else k)
                * k
                * (val(z) - val((z[0] + 1,) + z[1:])) ** 2
            )
    calc = sum(
        Q(1, p if z[0] == 0 else k)
        * Q(1, k) ** (n - 1)
        * int(x)
        * int(y)
        * sum(1 for a in product(range(m + 1), repeat=n) if tuple(sorted(a)) == z)
        for z, x, y in zip(states, v, A @ v)
    )
    need(knet == calc)
    energy = Q(0)
    norm = Q(0)

    def trace(z):
        for a in product(
            *[
                ([0] if x == 0 else ([x // 2] if x % 2 == 0 else [x // 2, x // 2 + 1]))
                for x in z
            ]
        ):
            yield val(a)

    def field(z):
        h = list(trace(z))
        return Q(sum(h), len(h))

    nodes = [(0, Q(1, p))]
    for s in range(m + 1):
        nodes.extend((2 * s + i, Q(j, 6 * k)) for i, j in enumerate([1, 4, 1]))
    for cell in product(range(len(nodes)), repeat=n - 1):
        b = Q(1)
        q = []
        for x in cell:
            b *= nodes[x][1]
            q.append(nodes[x][0])
        for x, h in nodes:
            norm += b * h * field([x] + q) ** 2
        energy -= n * b * (1 + Q(1, p)) * field([0] + q) ** 2
        for s in range(m + 1):
            energy += n * b * k * (field([2 * s] + q) - field([2 * s + 2] + q)) ** 2
    need(energy / norm == upper(states, v, n, p, k, m))
    print(n, "labels: direct edge sum and exact cell quadrature agree", energy / norm)
