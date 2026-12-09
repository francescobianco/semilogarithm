"""Derivative of the semilogarithm and the neutrality of log'.

Notation: theta = x d/dx (the logarithmic-derivative operator), l_k = log^k(x),
u = l_n in [0, 1] (n logarithms peel x down to the fundamental interval).

Descent formula (chain rule on s(x) = exp^n(s(u)), exact for any s that commutes
with log, Kneser included):

    x s'(x) = [u s'(u)] * prod_{k<n} s(l_k) / log(l_k)

For f = log every factor f(l)/log(l) is 1, so x log'(x) = 1: that is the
neutrality. For s each factor s(l)/log(l) > 1 is a "half-step surplus" and the
product does not collapse.

Usage: python3 scripts/derivative.py [--plot docs/derivative.png]
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import mpmath as mp

from semilog import Kneser, linear, mobius

mp.mp.dps = 30
K = Kneser(80)


def ds_star(x):
    return mp.diff(K.slog, x) / mp.diff(K.slog, K.s(x))


def descent(s, ds, x):
    """Right-hand side of the descent formula; ds = derivative on [0, 1]."""
    ls = [mp.mpf(x)]
    while ls[-1] > 1:
        ls.append(mp.log(ls[-1]))
    u = ls[-1]
    prod = mp.fprod(s(l) / mp.log(l) for l in ls[:-1])
    return u * ds(u) * prod


def mobius_core_slope(u):
    """Closed-form s' of the Möbius semilogarithm on [0, 1]."""
    if u >= mp.mpf(1) / 2:
        return 14 / (u + 3) ** 2
    return 14 / ((4 - u) * (3 * u + 2))


def main():
    M, Lin = mobius(), linear()
    print("== Descent formula check:  x s'(x)  vs  [u s'(u)] * prod s(l_k)/log l_k ==")
    for x in [mp.mpf("1.3"), mp.mpf("2.5"), mp.mpf("6"), mp.mpf("15"), mp.mpf("200"), mp.mpf("1e6")]:
        lhs = x * ds_star(x)
        rhs = descent(K.s, ds_star, x)
        lm = x * mp.diff(M, x)
        rm = descent(M, mobius_core_slope, x)
        print(f"  x={mp.nstr(x, 6):>8s}  Kneser: {mp.nstr(lhs, 10):>14s} {mp.nstr(rhs, 10):>14s}   "
              f"Möbius: {mp.nstr(lm, 10):>14s} {mp.nstr(rm, 10):>14s}")

    print("\n== Core: theta s = x s'(x) on the fundamental interval [0, 1] ==")
    print(f"  {'u':>6s} {'Kneser':>12s} {'Möbius':>12s} {'linear':>12s}")
    for i in range(0, 11):
        u = mp.mpf(i) / 10
        k = u * ds_star(u)
        m = u * mobius_core_slope(u)
        l = u * (1 if u >= 0.5 else 1 / (u + mp.mpf(1) / 2))
        print(f"  {mp.nstr(u, 2):>6s} {mp.nstr(k, 8):>12s} {mp.nstr(m, 8):>12s} {mp.nstr(l, 8):>12s}")

    print("\n== Neutrality defect theta f = x f'(x) along the tower ==")
    print(f"  {'x':>10s} {'theta id':>12s} {'theta s*':>12s} {'theta log':>10s}   surplus s*(x)/log x")
    for x in [mp.mpf(1), mp.e, mp.mpf(10), mp.e ** mp.e, mp.mpf(1e3), mp.mpf(1e6), mp.mpf(1e30)]:
        print(f"  {mp.nstr(x, 6):>10s} {mp.nstr(x, 6):>12s} {mp.nstr(x * ds_star(x), 8):>12s} {'1':>10s}"
              f"   {mp.nstr(K.s(x) / mp.log(x), 6) if x > 1 else '-':>8s}")

    print("\n== Slope signature of the Möbius formula vs Kneser ==")
    c = K.tet(-mp.mpf(1) / 2)
    for name, xk, xm in [("0", 0, 0), ("zero", c, mp.mpf(1) / 2), ("1", 1, 1),
                         ("unit", mp.e ** c, mp.sqrt(mp.e)), ("e", mp.e, mp.e)]:
        print(f"  s'({name:4s})  Kneser {mp.nstr(ds_star(xk), 8):>11s}   Möbius {mp.nstr(mp.diff(M, xm), 8):>11s}")

    print("\n== Max relative error of s' (Möbius vs Kneser) per section ==")
    chain = [mp.mpf(0), c, 1, mp.e ** c, mp.e, mp.e ** mp.e ** c, mp.e ** mp.e]
    for lo, hi in zip(chain, chain[1:]):
        pts = [lo + (hi - lo) * mp.mpf(i) / 30 for i in range(1, 30)]
        err = max(abs(mp.diff(M, x) / ds_star(x) - 1) for x in pts)
        print(f"  ({mp.nstr(lo, 5)}, {mp.nstr(hi, 5)}):  {mp.nstr(err, 3)}")

    if "--plot" in sys.argv:
        out = sys.argv[sys.argv.index("--plot") + 1]
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        xs = [mp.mpf(10) ** (mp.mpf(i) / 20) for i in range(-30, 81)]  # 0.03 .. 1e4
        fig, (a1, a2) = plt.subplots(1, 2, figsize=(12, 4.8))
        X = [float(x) for x in xs]
        a1.loglog(X, X, ":", c="gray", label=r"$\theta\,\mathrm{id}=x$  ($t=0$)")
        a1.loglog(X, [float(x * ds_star(x)) for x in xs], "k", lw=2, label=r"$\theta s^*$  ($t=\frac{1}{2}$)")
        a1.loglog(X, [float(x * mp.diff(M, x)) for x in xs], "--", c="tab:orange", label=r"$\theta\tilde s$ Möbius")
        a1.loglog(X, [1.0] * len(X), c="tab:blue", label=r"$\theta\log=1$  ($t=1$)")
        a1.set_xlabel("$x$"); a1.set_ylabel(r"$x\,f'(x)$"); a1.legend(); a1.grid(alpha=.3, which="both")
        a1.set_title("Neutrality: only the logarithm has a flat $x f'(x)$")
        us = [mp.mpf(i) / 200 for i in range(1, 201)]
        a2.plot([float(u) for u in us], [float(u * ds_star(u)) for u in us], "k", lw=2, label="Kneser")
        a2.plot([float(u) for u in us], [float(u * mobius_core_slope(u)) for u in us], "--", c="tab:orange", label="Möbius")
        a2.plot([float(u) for u in us], [float(u * (1 if u >= .5 else 1 / (u + .5))) for u in us], ":", c="tab:blue", label="linear")
        a2.set_xlabel("$u\\in[0,1]$"); a2.set_ylabel(r"$u\,s'(u)$"); a2.legend(); a2.grid(alpha=.3)
        a2.set_title("The core: everything else is the descent product")
        fig.tight_layout(); fig.savefig(out, dpi=120)
        print("plot ->", out)


if __name__ == "__main__":
    main()
