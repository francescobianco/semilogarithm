"""Semilogarithms built from a fundamental domain.

Given c in (0, 1) and a strictly increasing g: [c, 1] -> [0, c] with g(c) = 0 and
g(1) = c, set s = g on [c, 1] and extend it by

    s(x) = log(g^{-1}(x))     for x in [0, c)      (from s(s(x)) = log x)
    s(x) = exp(s(log x))      for x > 1            (from s(log x) = log s(x))
    s(x) = log(s(exp x))      for log c < x < 0

The result satisfies s(s(x)) = log x EXACTLY on (log c, inf), whatever g is;
g only controls smoothness and closeness to Kneser's s*. One finds that

  * s is C^1 iff g'(c) g'(1) = 1,
  * s is C^2 iff in addition g''(c) = -g'(c)^3 g''(1) - g'(c)^2,

and in general s is C^k iff the k-jet of g at c equals the k-jet of
log o g^{-1} at c (the conditions at x = 1 then follow automatically).
"""
import mpmath as mp


class FundamentalSemilog:
    def __init__(self, c, g, ginv=None, name=""):
        self.c = mp.mpf(c)
        self.g = g
        self._ginv = ginv
        self.name = name

    def ginv(self, y):
        if self._ginv is not None:
            return self._ginv(y)
        return mp.findroot(lambda t: self.g(t) - y, (self.c, mp.mpf(1)), solver="anderson")

    def __call__(self, x):
        x = mp.mpf(x)
        if x > 1:
            return mp.e ** self(mp.log(x))
        if x >= self.c:
            return self.g(x)
        if x >= 0:
            return mp.log(self.ginv(x))
        if x <= mp.log(self.c):
            return mp.ninf if x == mp.log(self.c) else mp.nan
        return mp.log(self(mp.e ** x))


# --- Closed-form members -------------------------------------------------------

def linear():
    """g(x) = x - 1/2: the normalization s(1/2) = 0 with straight interpolation.
    It is C^1 (the C^1 condition forces c = 1/2 for a linear g)."""
    return FundamentalSemilog(
        mp.mpf(1) / 2, lambda x: x - mp.mpf(1) / 2, lambda y: y + mp.mpf(1) / 2, "linear (C1)"
    )


def mobius():
    """g(x) = (4x - 2)/(x + 3): the unique Möbius g giving a C^2 semilogarithm.
    Again c = 1/2, so s(1/2) = 0, s(1) = 1/2, s(0) = -log 2 exactly."""
    return FundamentalSemilog(
        mp.mpf(1) / 2,
        lambda x: (4 * x - 2) / (x + 3),
        lambda y: (3 * y + 2) / (4 - y),
        "mobius (C2)",
    )


# --- C^k polynomial members ----------------------------------------------------

def _mul(a, b, N):
    r = [mp.mpf(0)] * (N + 1)
    for i, ai in enumerate(a[: N + 1]):
        for j, bj in enumerate(b[: N + 1 - i]):
            r[i + j] += ai * bj
    return r


def _compose(q, R, N):
    out = [mp.mpf(0)] * (N + 1)
    out[0] = q[0]
    P = [mp.mpf(1)] + [mp.mpf(0)] * N
    for j in range(1, len(q)):
        P = _mul(P, R, N)
        out = [o + q[j] * pp for o, pp in zip(out, P)]
    return out


def _revert(q, N):
    R = [mp.mpf(0), 1 / q[1]] + [mp.mpf(0)] * (N - 1)
    for n in range(2, N + 1):
        R[n] -= _compose(q, R, N)[n] / q[1]
    return R


def _log1p_series(R, N):
    out = [mp.mpf(0)] * (N + 1)
    P = [mp.mpf(1)] + [mp.mpf(0)] * N
    for j in range(1, N + 1):
        P = _mul(P, R, N)
        out = [o + (-1) ** (j + 1) * pp / j for o, pp in zip(out, P)]
    return out


def _residual(v, k):
    c, p = v[0], [mp.mpf(0)] + list(v[1:])  # g(t) = sum_i p_i (t - c)^i
    d = 1 - c
    q = [mp.mpf(0)] * (k + 1)  # Taylor coefficients of g at 1
    for i in range(1, k + 1):
        for j in range(i + 1):
            q[j] += p[i] * mp.binomial(i, j) * d ** (i - j)
    L = _log1p_series(_revert(q, k), k)  # jet of log o g^{-1} at c
    return [q[0] - c] + [L[n] - p[n] for n in range(1, k + 1)]


def polynomial(k):
    """Degree-k polynomial g making s of class C^k. Solved by continuation in k.
    Both c and the coefficients are outputs: c is the predicted s(1)."""
    v = [mp.mpf(1) / 2, mp.mpf(1)]
    for j in range(1, k + 1):
        x0 = v + [mp.mpf(0)] * (j + 1 - len(v))
        v = list(mp.findroot(lambda *w: _residual(w, j), x0))
    c, p = v[0], v[1:]
    g = lambda x: mp.fsum(pi * (x - c) ** (i + 1) for i, pi in enumerate(p))
    s = FundamentalSemilog(c, g, name=f"poly k={k} (C{k})")
    s.coeffs = p
    return s
