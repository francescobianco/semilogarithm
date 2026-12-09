"""Reference canonical semilogarithm s* = tet(slog(x) - 1/2) (Kneser).

slog is approximated with Robbins' method: slog(x) ~ -1 + sum_{k=1}^n a_k x^k,
with the coefficients fixed by imposing the Abel equation slog(e^x) = slog(x) + 1
on the powers x^0 .. x^{n-1}. The series converges for |x| < |L| ~ 1.374 (L the
complex fixed point of e^z), so it is used on [0, 1] and extended with the Abel
equation itself. With n = 80 the result agrees with Kneser to about 1e-7.
"""
from functools import lru_cache

import mpmath as mp

mp.mp.dps = 40


@lru_cache(maxsize=None)
def robbins_coeffs(n):
    with mp.workdps(max(mp.mp.dps, n + 20)):  # the system is ill-conditioned
        return tuple(+v for v in _robbins_solve(n))


def _robbins_solve(n):
    A = mp.matrix(n, n)
    b = mp.matrix(n, 1)
    for j in range(n):
        for k in range(1, n + 1):
            A[j, k - 1] = mp.mpf(k) ** j / mp.factorial(j)
        if j >= 1:
            A[j, j - 1] -= 1
    b[0] = 1
    return mp.lu_solve(A, b)


class Kneser:
    def __init__(self, n=80):
        self.a = robbins_coeffs(n)

    def _core(self, x):  # slog on [0, 1]
        return -1 + mp.fsum(ak * x ** (k + 1) for k, ak in enumerate(self.a))

    def slog(self, x):
        x = mp.mpf(x)
        shift = 0
        while x > 1:
            x, shift = mp.log(x), shift + 1
        while x < 0:
            x, shift = mp.e ** x, shift - 1
        return self._core(x) + shift

    def tet(self, y):
        """Inverse of slog, defined for y > -2."""
        y = mp.mpf(y)
        n = int(mp.ceil(y))  # bring y into (-1, 0]
        y0 = y - n
        x = mp.findroot(lambda t: self._core(t) - y0, (mp.mpf(0), mp.mpf(1)), solver="anderson")
        for _ in range(n):
            x = mp.e ** x
        for _ in range(-n):
            x = mp.log(x)
        return x

    def s(self, x, t=mp.mpf(1) / 2):
        """Canonical flow log^t(x) = tet(slog(x) - t); t = 1/2 is s*."""
        return self.tet(self.slog(x) - t)


def main():
    for n in (20, 40, 80):
        K = Kneser(n)
        c = K.tet(-mp.mpf(1) / 2)
        print(
            f"n={n:3d}  c*={mp.nstr(c, 12)}  s*(e)={mp.nstr(mp.e ** c, 12)}  "
            f"log c*={mp.nstr(mp.log(c), 12)}  1/2-c*={mp.nstr(mp.mpf(1) / 2 - c, 8)}"
        )
    print("slog(e) =", mp.nstr(K.slog(mp.e), 12), " slog(e^e) =", mp.nstr(K.slog(mp.e ** mp.e), 12))


if __name__ == "__main__":
    main()
