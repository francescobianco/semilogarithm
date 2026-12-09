"""Numerical check of the canonical semilogarithm s* = tet(slog(x) - 1/2).

slog is approximated with Robbins' method: slog(x) ~ -1 + sum_{k=1}^n a_k x^k,
with the coefficients fixed by imposing the Abel equation slog(e^x) = slog(x) + 1
on the powers x^0 .. x^{n-1}. The series converges for |x| < |L| ~ 1.374, where L
is the complex fixed point of e^z, so it is used on [0, 1] and extended with the
Abel equation itself.
"""
import mpmath as mp

mp.mp.dps = 60


def robbins_coeffs(n):
    A = mp.matrix(n, n)
    b = mp.matrix(n, 1)
    for j in range(n):
        for k in range(1, n + 1):
            A[j, k - 1] = mp.mpf(k) ** j / mp.factorial(j)
        if j >= 1:
            A[j, j - 1] -= 1
    b[0] = 1
    return mp.lu_solve(A, b)


def make_slog(n):
    a = robbins_coeffs(n)

    def slog_core(x):  # valid near [0, 1]
        return -1 + mp.fsum(a[k] * x ** (k + 1) for k in range(n))

    def slog(x):
        x = mp.mpf(x)
        shift = 0
        while x > 1:
            x, shift = mp.log(x), shift + 1
        while x < 0:
            x, shift = mp.e ** x, shift - 1
        return slog_core(x) + shift

    return slog_core, slog


def main():
    for n in (20, 40, 80):
        core, slog = make_slog(n)
        c = mp.findroot(lambda x: core(x) + mp.mpf(1) / 2, 0.5)  # tet(-1/2)
        print(
            f"n={n:3d}  c*={mp.nstr(c, 12)}  s*(e)={mp.nstr(mp.e ** c, 12)}  "
            f"log c*={mp.nstr(mp.log(c), 12)}  1/2-c*={mp.nstr(mp.mpf(1) / 2 - c, 8)}"
        )
    # sanity: Abel equation off the expansion point
    print("slog(e) =", mp.nstr(slog(mp.e), 12), " slog(e^e) =", mp.nstr(slog(mp.e ** mp.e), 12))


if __name__ == "__main__":
    main()
