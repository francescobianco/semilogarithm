"""Section-by-section study of the approximate semilogarithms, and signatures.

Sections are the intervals between consecutive points of the canonical chain
    ... < log c* < 0 < c* < 1 < e^{c*} < e < e^{e^{c*}} < e^e < ...
s maps each section onto the previous one.

The natural error measure is the Abel-height deviation
    delta(x) = slog(s~(x)) - (slog(x) - 1/2),
which satisfies delta(log x) = delta(x): it is 1-periodic in theta = slog(x) and
identical in every section. The absolute error is roughly delta / slog'(s(x)) and
grows with the tower.

Usage: python3 scripts/sections.py [--plot docs/sections.png]
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import mpmath as mp

from semilog import Kneser, linear, mobius, polynomial

mp.mp.dps = 30
K = Kneser(80)
HALF = mp.mpf(1) / 2


def s_star_prime(x):
    """s*'(x) = slog'(x) / slog'(s*(x))."""
    return mp.diff(K.slog, x) / mp.diff(K.slog, K.s(x))


def signatures():
    c = K.tet(-HALF)
    rows = [
        ("zero      s(c*) = 0", c, 0),
        ("unit      s(e^c*) = 1", mp.e ** c, 1),
        ("s(1) = c*", 1, c),
        ("s(e) = e^c*", mp.e, mp.e ** c),
        ("s(0) = log c*", 0, mp.log(c)),
        ("s(e^e) = e^e^c*", mp.e ** mp.e, mp.e ** mp.e ** c),
    ]
    print("== Signatures of the canonical semilogarithm s* (Kneser) ==")
    for name, x, y in rows:
        print(f"  {name:24s} x = {mp.nstr(x, 12):>16s}   s*(x) = {mp.nstr(K.s(x), 12):>16s}   (expected {mp.nstr(y, 12)})")
    print(f"  singular point           s*(log c*) = -inf,  log c* = {mp.nstr(mp.log(c), 12)}")
    print(f"  gap                      1/2 - c* = {mp.nstr(HALF - c, 10)}")
    print(f"  half-step tower          H_n = tet(n + 1/2): ", ", ".join(mp.nstr(K.tet(n + HALF), 10) for n in range(3)))
    print("== Slope signature ==")
    a = s_star_prime(1)
    for name, x, formula in [("0", 0, a / c), ("c*", c, 1 / a), ("1", 1, a),
                             ("e^c*", mp.e ** c, 1 / (a * mp.e ** c)), ("e", mp.e, a * mp.e ** c / mp.e)]:
        print(f"  s*'({name:5s}) = {mp.nstr(s_star_prime(x), 10):>14s}   theory: {mp.nstr(formula, 10)}")
    L = mp.findroot(lambda z: mp.log(z) - z, mp.mpc(0.3, 1.3))
    print(f"  common complex fixed point of log and s*: L = {mp.nstr(L, 12)}")
    return c


def delta(s, x):
    return K.slog(s(x)) - K.slog(x) + HALF


def main():
    c = signatures()
    cands = [linear(), mobius(), polynomial(3), polynomial(6), polynomial(13)]

    print("\n== Abel-height deviation delta over one period (theta in [-1, 0], x in [0, 1]) ==")
    thetas = [mp.mpf(-1) + mp.mpf(i) / 100 for i in range(1, 100)]
    xs = [K.tet(t) for t in thetas]
    dmax = {}
    for s in cands:
        d = [delta(s, x) for x in xs]
        dmax[s.name] = max(abs(v) for v in d)
        # check periodicity in a far section: x -> e^x (theta + 1) and e^e^x (theta + 2)
        per = max(abs(delta(s, mp.e ** x) - v) for x, v in zip(xs[::10], d[::10]))
        per2 = max(abs(delta(s, mp.e ** mp.e ** x) - v) for x, v in zip(xs[::10], d[::10]))
        print(f"  {s.name:16s} max|delta| = {mp.nstr(dmax[s.name], 3):>9s}   periodicity check: {mp.nstr(per, 2)}, {mp.nstr(per2, 2)}")

    chain = [mp.log(c) + mp.mpf("1e-3"), 0, c, 1, mp.e ** c, mp.e, mp.e ** mp.e ** c, mp.e ** mp.e,
             mp.e ** mp.e ** mp.e ** c]
    names = ["(log c*, 0)", "(0, c*)", "(c*, 1)", "(1, e^c*)", "(e^c*, e)", "(e, e^e^c*)", "(e^e^c*, e^e)",
             "(e^e, e^e^e^c*)"]
    print("\n== Section table: max |s - s*| (relative in brackets) ==")
    print(f"  {'section':18s}" + "".join(f"{s.name:>24s}" for s in cands))
    for (lo, hi), nm in zip(zip(chain, chain[1:]), names):
        pts = [lo + (hi - lo) * mp.mpf(i) / 40 for i in range(1, 40)]
        ref = [K.s(x) for x in pts]
        line = f"  {nm:18s}"
        for s in cands:
            ab = max(abs(s(x) - r) for x, r in zip(pts, ref))
            rel = max(abs(s(x) - r) / abs(r) for x, r in zip(pts, ref) if r != 0)
            line += f"{mp.nstr(ab, 2):>13s} [{mp.nstr(rel, 2):>8s}]"
        print(line)

    if "--plot" in sys.argv:
        out = sys.argv[sys.argv.index("--plot") + 1]
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, (a1, a2) = plt.subplots(2, 1, figsize=(9, 8))
        th2 = [mp.mpf(-1) + mp.mpf(i) / 100 for i in range(1, 300)]
        x2 = [K.tet(t) for t in th2]
        for s in cands:
            a1.plot([float(t) for t in th2], [float(delta(s, x)) for x in x2], label=s.name)
        for t in range(-1, 3):
            a1.axvline(t, c="gray", lw=.5)
            a1.axvline(t + .5, c="gray", lw=.5, ls=":")
        a1.set_xlabel(r"Abel height $\theta=\mathrm{slog}(x)$  ($x$ from 0 to $e^e$)")
        a1.set_ylabel(r"$\delta=\mathrm{slog}(\tilde s(x))-\mathrm{slog}(x)+\frac{1}{2}$")
        a1.set_yscale("symlog", linthresh=1e-6); a1.legend(fontsize=8); a1.grid(alpha=.3)
        a1.set_title("Height deviation: the same 1-periodic profile in every section")
        for s in cands:
            a2.semilogy([float(t) for t in th2], [float(abs(s(x) - K.s(x))) + 1e-16 for x in x2], label=s.name)
        for t in range(-1, 3):
            a2.axvline(t, c="gray", lw=.5)
        a2.set_xlabel(r"$\theta=\mathrm{slog}(x)$"); a2.set_ylabel(r"$|\tilde s(x)-s^*(x)|$")
        a2.set_title("Absolute error grows with the tower"); a2.grid(alpha=.3)
        fig.tight_layout(); fig.savefig(out, dpi=120)
        print("plot ->", out)


if __name__ == "__main__":
    main()
