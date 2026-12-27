"""Independent check of the N=2 sector via the molecular resolvent."""

from flint import arb as R, ctx
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq


def need(x):
    if not x:
        raise ArithmeticError("not certified")


def root(p):
    t = 1 / p

    def secular(a):
        def M(z):
            return t / (np.sqrt(z) + t * z - 1 - t)

        def f(k):
            return (
                2
                * t
                / np.pi
                * k
                * k
                / (k * k + (1 + t + t * k * k) ** 2)
                * M(a + k * k)
            )

        return (
            2 * t / (1 + 2 * t) * M(a - 1) + quad(f, 0, np.inf, epsabs=t * t * 1e-10)[0]
        )

    return brentq(secular, 1.0000001, 1.9999999)


def enclosure(p, a, cells):
    t = R(1) / p

    def M(z):
        return t / (z.sqrt() + t * z - 1 - t)

    need(a > 1 and a < 2)
    A = R(0)
    B = M(a)
    total = R(0)
    for j in range(1, cells + 1):
        if j < cells:
            k = (p + 1) * (R.pi() * j * j / (2 * cells * cells)).tan()
            C = k * k / (1 + k * k)
            D = M(a + k * k)
        else:
            C, D = R(1), R(0)
        total += (2 * j - 1) * (A * D).union(C * B)
        A, B = C, D
    return 2 * t / (1 + 2 * t) * M(a - 1) + total / (cells * cells * (1 + t))


if __name__ == "__main__":
    for p, a in [(33, 1068), (50, 1099), (200, 1207)]:
        y = root(p)
        for bits, cells in [(132, 16384), (196, 20000)]:
            ctx.prec = bits
            lo, hi = R(a - 2) / 1000, R(a + 2) / 1000
            need(enclosure(p, lo, cells) > 0 and enclosure(p, hi, cells) < 0)
            need(lo < y < hi)
            print(
                p,
                bits,
                cells,
                "certified endpoints (thousandths)",
                a - 2,
                a + 2,
                "estimate",
                y,
            )
