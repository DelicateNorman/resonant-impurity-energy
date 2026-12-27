"""Integer energy brackets for the radial static impurity model."""

from fractions import Fraction as Q
from itertools import combinations_with_replacement, permutations
from math import comb, factorial
from collections import Counter
import argparse
import sys
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import eigsh


def need(x):
    if not x:
        raise ArithmeticError("not certified")


def matrix(n, p, k, m):
    # Atom 0, cells 1..m. Entries act on symmetric function values.
    states = [
        s for s in combinations_with_replacement(range(m + 1), n) if s.count(0) < 2
    ]
    index = {s: j for j, s in enumerate(states)}
    entries = []
    weights = []
    for a, s in enumerate(states):
        cnt = Counter(s)
        w = factorial(n)
        for r in cnt.values():
            w //= factorial(r)
        weights.append(w * (k / p if s[0] == 0 else 1))
        diag = -(p + 1) if s[0] == 0 else 0
        for slot, i in enumerate(s):
            cost = (p if i == 0 else k) * k
            for j in (i - 1, i + 1):
                if not 0 <= j <= m:
                    continue
                diag += cost
                b = index.get(tuple(sorted(s[:slot] + (j,) + s[slot + 1 :])))
                if b is not None:
                    entries.append((a, b, -cost))
        entries.append((a, a, diag))
    u, v, c = zip(*entries)
    A = coo_matrix(
        (np.array(c, dtype=np.int64), (u, v)), shape=(len(states), len(states))
    ).tocsr()
    return states, A, np.sqrt(np.array(weights))


def positive(A, weights):
    B = A.multiply(weights[:, None]).multiply(1 / weights[None, :]).tocsr()
    size = A.shape[0]
    data = eigsh(B, k=1, which="SA", v0=np.ones(size), tol=2e-14)[1][:, 0]
    data = abs(data / weights)
    return [max(1, round(float(x) * 10**25)) for x in data / data.max()]


def lower(A, v):
    need(len(v) == A.shape[0] and all(type(x) is int and x > 0 for x in v))
    vals = A.data.tolist()
    cols = A.indices.tolist()
    ptr = A.indptr.tolist()
    return min(
        Q(sum(vals[j] * v[cols[j]] for j in range(ptr[i], ptr[i + 1])), x)
        for i, x in enumerate(v)
    )


def upper(states, v, n, p, k, m):
    # Piecewise linear nodes j/k, j=0..m; one more endpoint fixed to zero.
    need(len(v) == len(states) and all(type(x) is int for x in v))
    X = np.zeros((m + 1,) * n, dtype=object)
    for s, h in zip(states, v):
        for u in set(permutations(s)):
            X[u] = h

    def apply(y, axis, kinetic):
        z = np.moveaxis(y, axis, 0)
        d, c, a = (
            (12 * p * k * k, -6 * p * k * k, 6 * p * k * k - 6 * k * (p + 1))
            if kinetic
            else (4 * p, p, 2 * p + 6 * k)
        )
        out = d * z
        out[0] = a * z[0]
        out[:-1] += c * z[1:]
        out[1:] += c * z[:-1]
        return np.moveaxis(out, 0, axis)

    B = X
    for j in range(1, n):
        B = apply(B, j, False)
    norm = int((X * apply(B, 0, False)).sum())
    need(norm > 0)
    energy = n * int((X * apply(B, 0, True)).sum())
    return Q(energy, norm)


def propose(states, n, p, k, m):
    from scipy.sparse import diags, kron

    S = len(states)
    R = m + 1
    # Build the symmetry embedding
    rows = []
    cols = []
    for j, s in enumerate(states):
        for a in set(permutations(s)):
            offset = 0
            for i in a:
                offset = offset * R + i
            rows.append(offset)
            cols.append(j)
    P = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(R**n, S)).tocsr()
    M = diags(
        [np.full(m, p), [2 * p + 6 * k] + [4 * p] * m, np.full(m, p)],
        [-1, 0, 1],
        dtype=float,
    ) / (6 * p * k)
    D = diags(
        [np.full(m, -k), [k - 1 - 1 / p] + [2 * k] * m, np.full(m, -k)],
        [-1, 0, 1],
        dtype=float,
    )
    A = M
    B = D
    for _ in range(n - 1):
        A = kron(A, M, format="csr")
        B = kron(B, M, format="csr")
    A = P.T @ A @ P
    B = n * (P.T @ B @ P)
    data = eigsh(B, M=A, k=1, sigma=-n - 1, v0=np.ones(S))[1][:, 0]
    return [round(float(x) * 10**22) for x in data / np.abs(data).max()]


def bracket(n, p, k, m, verbose=True):
    need(1 <= n <= 3 and p >= 1 and k >= 1 and m >= 2)
    need((4 * n * max(p, k) * k + p + 1) < 2**60)
    need((m + 1) ** n <= 2500000 and comb(m + n, n) <= 100000)
    lo = Q(0)
    for j in range(1, n + 1):
        states, A, w = matrix(j, p, k, m)
        v = positive(A, w)
        low = lower(A, v)
        lo = min(lo, low)
        if verbose:
            print("sector", j, len(states), float(low), flush=True)
    need(n <= 3 and (m + 1) ** n * 3**n <= 2500000 and len(states) <= 30000)
    v = propose(states, n, p, k, m)
    hi = upper(states, v, n, p, k, m)
    need(lo <= hi)
    return lo, hi


def controls():
    states, A, _ = matrix(2, 50, 3, 4)
    s = [1] * len(states)
    for f in (
        lambda: lower(A, [0] + s[1:]),
        lambda: lower(A, [-1] + s[1:]),
        lambda: lower(A, s[1:]),
        lambda: upper(states, [0] * len(states), 2, 50, 3, 4),
    ):
        try:
            f()
        except ArithmeticError:
            continue
        raise ArithmeticError("bad control accepted")
    print("four invalid vector controls rejected")
    for args, left, right in [
        ((1, 50, 12, 96), "-1.087", "-.999"),
        ((2, 33, 16, 192), "-1.225", "-1.061"),
        ((2, 200, 20, 160), "-1.613", "-1.162"),
        ((3, 200, 6, 36), "-2.835", "-1.073"),
    ]:
        a, b = bracket(*args)
        need(Q(left) < a <= b < Q(right))
        if args[0] == 1:
            need(a <= -1 <= b)
        print(args, "strict enclosure", left, right, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--grid", type=int, nargs=4, metavar=("N", "P", "K", "M"))
    parser.add_argument("--claim", type=Q, nargs=2, metavar=("LO", "HI"))
    args = parser.parse_args(
        [(" " + x) if x.startswith("-") and "/" in x else x for x in sys.argv[1:]]
    )
    try:
        if args.grid:
            a, b = bracket(*args.grid)
            print("enclosure", a, b)
            if args.claim:
                lo, hi = args.claim
                need(lo < a and b < hi)
                print("strict bracket verified")
        else:
            need(args.claim is None)
            controls()
    except (ArithmeticError, ValueError) as err:
        parser.exit(1, f"No certificate: {err}\n")
