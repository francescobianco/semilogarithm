"""Compare fundamental-domain semilogarithms with Kneser's canonical s*.

Usage: python3 scripts/compare.py [--plot docs/compare.png]
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import mpmath as mp

from semilog import Kneser, linear, mobius, polynomial


def main():
    K = Kneser(80)
    cands = [linear(), mobius()] + [polynomial(k) for k in (3, 6, 9, 13)]
    grid = [mp.mpf(-0.69) + mp.mpf(i) / 50 for i in range(185)]  # (-0.69, 3]
    ref = {x: K.s(x) for x in grid}

    print(f"{'candidate':18s} {'c = s(1)':>12s} {'s(e)':>12s} {'max|s-s*| x>=0':>15s} {'max|s(s(x))-log x|':>19s}")
    print(f"{'Kneser s*':18s} {mp.nstr(K.tet(-0.5), 9):>12s} {mp.nstr(K.tet(0.5), 9):>12s}")
    for s in cands:
        err = max(abs(s(x) - ref[x]) for x in grid if x >= 0)
        fe = max(abs(s(s(x)) - mp.log(x)) for x in grid if x > 0.6)
        print(f"{s.name:18s} {mp.nstr(s.c, 9):>12s} {mp.nstr(s(mp.e), 9):>12s} "
              f"{mp.nstr(err, 3):>15s} {mp.nstr(fe, 3):>19s}")

    if "--plot" in sys.argv:
        out = sys.argv[sys.argv.index("--plot") + 1]
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        X = grid
        fig, (a1, a2) = plt.subplots(2, 1, figsize=(8, 8), sharex=True)
        a1.plot([float(x) for x in X], [float(ref[x]) for x in X], "k", lw=2, label="Kneser $s^*$")
        a1.plot([float(x) for x in X], [float(mp.log(x)) if x > 0.05 else None for x in X], "--", c="gray", label=r"$\log x$")
        a1.plot([float(x) for x in X], [float(x) for x in X], ":", c="gray", label="$x$")
        a1.set_ylim(-3, 2.5); a1.legend(); a1.set_ylabel("$s(x)$"); a1.grid(alpha=.3)
        for s in cands:
            a2.semilogy([float(x) for x in X], [float(abs(s(x) - ref[x])) + 1e-16 for x in X], label=s.name)
        a2.set_ylabel(r"$|s(x)-s^*(x)|$"); a2.set_xlabel("$x$"); a2.legend(fontsize=8); a2.grid(alpha=.3)
        fig.tight_layout(); fig.savefig(out, dpi=120)
        print("plot ->", out)


if __name__ == "__main__":
    main()
