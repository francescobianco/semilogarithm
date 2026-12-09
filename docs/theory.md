# The Semilogarithm

*May 23, 2026*

## Abstract

This paper studies a function $s$ satisfying the functional equation

$$s(s(x)) = \log x .$$

Such a function may be called a **semilogarithm**, because it is a compositional
square root of the natural logarithm. The goal is not only to define the object
formally, but also to map its values in a way that reveals known constants and
structural constraints. In particular, the equation implies that two successive
applications of $s$ move a value exactly as one application of $\log$ does.

## Definition

Let $I$ be a set on which the natural logarithm and the compositions involved are
meaningful. A semilogarithm on $I$ is a function $s : I \to I$ such that
$s(s(x)) = \log x$, i.e. $s \circ s = \log$.

Thus $s$ is a functional square root of the logarithm. This is different from the
numerical square root: in general $s(x) \neq \sqrt{\log x}$. The square root is
taken with respect to composition, not multiplication.

## Immediate consequences

$$s(s(e)) = 1,\qquad s(s(1)) = 0,\qquad s(s(e^a)) = a .$$

In particular $s(s(e^e)) = e$, $s(s(e^{e^e})) = e^e$. With the tower

$$E_0 = 1,\qquad E_{n+1} = e^{E_n},$$

we have $\log E_{n+1} = E_n$, hence $s(s(E_{n+1})) = E_n$: a natural discrete
skeleton for the function.

## A value map

Define the half-step values $H_n = s(E_{n+1})$. Then $s(H_n) = E_n$ and

$$E_{n+1} \longmapsto H_n \longmapsto E_n ,$$

e.g. $e \mapsto H_0 \mapsto 1$, $e^e \mapsto H_1 \mapsto e$,
$e^{e^e} \mapsto H_2 \mapsto e^e$. The $H_n$ are not determined by the equation
alone: a specific theory must decide where they lie.

## Non-uniqueness

$s \circ s = \log$ does not determine a unique function without extra assumptions
(monotonicity, analyticity, domain, normalization). Knowing $s(s(e)) = 1$ and
setting $s(e) = a$ only forces $s(a) = 1$. The semilogarithm is a *family* of
functions, not a single elementary function.

## Abel coordinates

If $\Phi(\log x) = \Phi(x) + 1$, define

$$s(x) = \Phi^{-1}\!\left(\Phi(x) + \tfrac12\right),$$

so that $s(s(x)) = \Phi^{-1}(\Phi(x)+1) = \log x$. The logarithm is a unit
translation, the semilogarithm a half-unit translation. If $\Phi(E_n) = c + n$
then $\Phi(H_n) = c + n + \tfrac12$.

## Commutation with the logarithm

Since $\log = s\circ s$, both $s(\log x)$ and $\log(s(x))$ equal $s(s(s(x)))$:

$$s(\log x) = \log(s(x)).$$

Consequences:

* $s(1) = s(\log e) = \log s(e) = \log H_0$, giving the chain
  $e \mapsto H_0 \mapsto 1 \mapsto \log H_0 \mapsto 0$.
* $s(e) = s(\log e^e) = \log s(e^e) = \log H_1$, so $H_1 = e^{H_0}$.
* In general $H_{n-1} = \log H_n$, i.e. $H_n = e^{H_{n-1}}$: the half-step
  constants form their own exponential tower. Once $H_0 = s(e)$ is chosen, all
  higher half-steps are forced.

## Derivative relations

Differentiating $s(s(x)) = \log x$:

$$s'(s(x))\,s'(x) = \frac1x .$$

Differentiating $s(\log x) = \log s(x)$:

$$\frac{s'(\log x)}{x} = \frac{s'(x)}{s(x)}
\quad\Longleftrightarrow\quad
s'(\log x) = \frac{x\,s'(x)}{s(x)} .$$

The first transports slope from $x$ to $s(x)$, the second from $x$ to $\log x$.

### Consequences at normalized values

Under $s(1/2) = 0$ we have $s(1) = 1/2$, $s(e) = \sqrt e$, $s(\sqrt e) = 1$.
With $a = s'(1)$:

| Point      | $s'$                  |
|------------|-----------------------|
| $0$        | $2a$                  |
| $1/2$      | $1/a$                 |
| $1$        | $a$                   |
| $\sqrt e$  | $1/(\sqrt e\, a)$     |
| $e$        | $a/\sqrt e$           |

The parameter $a$ remains free: the equation transports slopes but does not fix
the initial slope.

## A normalization through zero: $s(1/2) = 0$

* $s(0) = s(s(1/2)) = \log(1/2) = -\log 2$.
* $s(0) = \log s(1)$ gives $s(1) = 1/2$.
* $s(-\log 2) = s(s(0)) = \log 0 = -\infty$.
* $s(1) = \log s(e)$ gives $s(e) = \sqrt e$, hence $s(\sqrt e) = 1$.

Chain:

$$e \mapsto \sqrt e \mapsto 1 \mapsto \tfrac12 \mapsto 0 \mapsto -\log 2 \mapsto -\infty ,$$

and $H_0 = \sqrt e$, $H_1 = e^{\sqrt e}$, $H_2 = e^{e^{\sqrt e}}, \dots$

## Alternative normalization: $s(1/\sqrt e) = 0$

Since $\log(1/\sqrt e) = -1/2$: $s(0) = -1/2$, $s(1) = 1/\sqrt e$,
$s(-1/2) = -\infty$, $s(e) = e^{1/\sqrt e}$, $s(e^{1/\sqrt e}) = 1$:

$$e \mapsto e^{1/\sqrt e} \mapsto 1 \mapsto \tfrac1{\sqrt e} \mapsto 0 \mapsto -\tfrac12 \mapsto -\infty .$$

## Comparison; the general zero $s(c) = 0$

| Normalization       | $s(0)$     | point sent to $-\infty$ | $s(1)$        | $s(e)$          |
|---------------------|------------|-------------------------|---------------|-----------------|
| $s(1/2)=0$          | $-\log 2$  | $-\log 2$               | $1/2$         | $\sqrt e$       |
| $s(1/\sqrt e)=0$    | $-1/2$     | $-1/2$                  | $1/\sqrt e$   | $e^{1/\sqrt e}$ |

In general $s(c) = 0$ forces $s(0) = \log c$, $s(1) = c$, $s(\log c) = -\infty$:

$$1 \mapsto c \mapsto 0 \mapsto \log c \mapsto -\infty .$$

## Comparing $\log x$, $\log s(x)$, $\log\log x$

$\log\log x$ is real for $x>1$ and positive for $x>e$; $\log s(x)$ is real where
$s(x)>0$. For $x>e$, $\log\log x < \log x$, giving the band

$$\mathcal R = \{(x,y) : x>e,\ \log\log x < y < \log x\}.$$

Question: does $\log\log x < \log s(x) < \log x$ hold? (The reverse ordering is
impossible because the endpoints are already ordered.) Anchors under
$s(1/2)=0$:

* $x = e$: $0 < \tfrac12 < 1$.
* $x = e^{\sqrt e}$: $s(x) = e$, so $\tfrac12 < 1 < \sqrt e$.

### Graph caveat

The plotted $s(x)$ was a monotone **linear interpolation** through
$0\mapsto-\log2$, $\tfrac12\mapsto0$, $1\mapsto\tfrac12$, $\sqrt e\mapsto1$,
$e\mapsto\sqrt e$; the green curve is $\log s_{\text{interp}}(x)$, not an analytic
object.

### Two different descents to $-\infty$

1. $s(x) \to -\infty$ as $x \to -\log 2^{+}$ (a property of $s$).
2. $\log s(x) \to -\infty$ as $x \to \tfrac12$ because $s(1/2) = 0$ (a property
   of $\log s$).

The negative singular point of $s$ is $-\log 2$, not $-1/2$.

## Mapping around known values

| $x$         | $\log x$  | relation              |
|-------------|-----------|-----------------------|
| $1$         | $0$       | $s(s(1)) = 0$         |
| $e$         | $1$       | $s(s(e)) = 1$         |
| $e^e$       | $e$       | $s(s(e^e)) = e$       |
| $e^{e^e}$   | $e^e$     | $s(s(e^{e^e})) = e^e$ |
| $e^a$       | $a$       | $s(s(e^a)) = a$       |

## Relation with iteration

$s = \log^{\circ 1/2}$, and with fractional iterates
$\log^{\circ a}\circ\log^{\circ b} = \log^{\circ(a+b)}$.

## From the half-step to arbitrary steps (splinters)

An $n$-th splinter satisfies $s_n^{\circ n} = \log$ ($s_1 = \log$, $s_2 = s$).
Every splinter commutes with $\log$:
$s_n(\log x) = s_n^{\circ(n+1)}(x) = \log s_n(x)$.
In Abel coordinates $s_n = \Phi^{-1}(\Phi + 1/n)$ and the continuous flow is

$$\log^t(x) = \Phi^{-1}(\Phi(x) + t),\qquad \log^t\circ\log^u = \log^{t+u},$$

with $\log^0 = \mathrm{id}$, $\log^1 = \log$, $\log^{1/2} = s$. Splintering
identity: $\log = (\log^{1/n})^{\circ n}$ for every $n$. A choice of $\Phi$ is a
**canonical splintering**.

## The infinitesimal layer (generator)

$$\lambda(x) = \left.\frac{\partial}{\partial t}\log^t(x)\right|_{t=0} = \frac1{\Phi'(x)},
\qquad \partial_t \log^t(x) = \lambda(\log^t(x)).$$

From $\Phi'(\log x) = x\Phi'(x)$:

$$\lambda(\log x) = \frac{\lambda(x)}{x}.$$

Since $s'(x) = \lambda(s(x))/\lambda(x)$, both derivative relations follow in one
line. Under $s(1) = 1/2$, $a = s'(1) = \lambda(1/2)/\lambda(1)$.

Along the tower: $\lambda(E_n) = \lambda(1)\,E_1E_2\cdots E_n
= \lambda(1)\,e^{E_0+\dots+E_{n-1}}$, and $\lambda(0) = \lambda(1)$.
The only remaining freedom is $\lambda(1)$.

## Canonical splintering: the super-logarithm

If $\Phi$ is an Abel coordinate, so is $\Phi + p\circ\Phi$ for every 1-periodic
$p$: this is the full gauge freedom. A pointwise normalization does not fix the
gauge.

The canonical choice is the super-logarithm $\mathrm{slog}$ (inverse of
tetration $\mathrm{tet}$), with $\mathrm{slog}(1)=0$, $\mathrm{slog}(e)=1$,
$\mathrm{slog}(0)=-1$, $\mathrm{slog}(E_n)=n$. Kneser's construction selects the
unique real-analytic solution compatible with the complex fixed points of $e^z$
(analogue of Bohr–Mollerup for Gamma).

$$s^*(x) = \mathrm{tet}\!\left(\mathrm{slog}(x) - \tfrac12\right),\qquad
\log^t = \mathrm{tet}\circ(\mathrm{slog} - t).$$

$$1 \mapsto c^* \mapsto 0 \mapsto \log c^* \mapsto -\infty,\qquad
c^* = s^*(1) = \mathrm{tet}(-\tfrac12) \approx 0.4986,$$

$s^*(e) = e^{c^*} \approx 1.6464$, $\log c^* \approx -0.6960$.

| Quantity          | $s(1/2)=0$                 | canonical          | $s(1/\sqrt e)=0$          |
|-------------------|----------------------------|--------------------|---------------------------|
| $c = s(1)$        | $0.5$                      | $\approx 0.4986$   | $\approx 0.6065$          |
| $s(e)$            | $\sqrt e \approx 1.6487$   | $\approx 1.6464$   | $e^{1/\sqrt e}\approx1.8341$ |
| singular $\log c$ | $-\log 2 \approx -0.6931$  | $\approx -0.6960$  | $-0.5$                    |

$s(1/2)=0$ lies within about $0.3\%$ of the canonical splintering; the deviation
$\tfrac12 - c^* \approx 0.0014$ is a genuine new constant of the theory.

## The containment inequality as a flow theorem

$$\log x = \log^1(x),\quad \log s(x) = \log^{3/2}(x),\quad \log\log x = \log^2(x).$$

For a canonical splintering, $t\mapsto\log^t(x)$ is strictly decreasing wherever
the orbit stays in the domain (each layer pushes every point strictly down,
since $\log x < x$). Hence for $x > e$:

$$\log^2(x) < \log^{3/2}(x) < \log^1(x)
\iff \log\log x < \log s(x) < \log x .$$

## Onion functions: the limit of the splintering

(Ref.: *The Elementary Theory of the Infinite Application of a Function*.)

$F$ is an **onion function** if it admits a canonical splintering: a commuting
flow $F^t$ with $F^1 = F$. Layers are the splinters $F^{1/n}$,
$F = (F^{1/n})^{\circ n}$. The core is not a function but the generator

$$\lambda(x) = \lim_{n\to\infty} n\left(F^{1/n}(x) - x\right),\qquad
F = \lim_{n\to\infty}(F^{1/n})^{\circ n}.$$

For the logarithm: $\mathrm{GOL}^t = \log^t$, the first nontrivial layer is the
semilogarithm, and the germ is $\lambda = 1/\mathrm{slog}'$ with
$\lambda(\log x) = \lambda(x)/x$.

Destiny classes: $s^{\circ 2n} = \log^{\circ n}$, so all layers share one
attractor, $\mathcal A(F^t) = \mathcal A(F)$ for every $t>0$, and $t$ is a
canonical coordinate inside the class.

## Conclusion

The semilogarithm $s\circ s = \log$ generalizes to splinters, a commuting flow
$\log^t = \Phi^{-1}(\Phi + t)$ and a generator $\lambda = 1/\Phi'$ with
$\lambda(\log x) = \lambda(x)/x$. The non-uniqueness is the periodic gauge of
$\Phi$, removed canonically by the super-logarithm:

$$s^* = \mathrm{tet}\circ(\mathrm{slog} - \tfrac12),\qquad
s^*(1) = \mathrm{tet}(-\tfrac12) \approx 0.4986 .$$

---

## Numerical verification (added in this repo)

`semilog/kneser.py` (`python3 -m semilog.kneser`) computes $\mathrm{slog}$ with Robbins' linear-system
method (truncated Abel equation $\mathrm{slog}(e^x) = \mathrm{slog}(x)+1$ on a
power series around $0$), which converges to Kneser's solution. With 80 terms:

| Quantity                    | Value             |
|-----------------------------|-------------------|
| $c^* = \mathrm{tet}(-1/2)$  | $0.4985633$       |
| $s^*(e) = \mathrm{tet}(1/2)$| $1.6463543$       |
| $\log c^*$                  | $-0.6960247$      |
| $\tfrac12 - c^*$            | $0.0014367$       |

All the numbers stated in the theory are confirmed.
