# The derivative of the semilogarithm and the neutrality of $\log'$

Reproduce with `python3 scripts/derivative.py --plot docs/derivative.png`.

## The question

$\log'(x)=1/x$ contains no logarithm: the derivative of the logarithm is
**neutral** with respect to the logarithm itself. Compare $\exp'=\exp$, which is
fully self-referential, or $(\log\log x)'=1/(x\log x)$, which still contains
$\log$. Does the semilogarithm have a neutral derivative? And if not, what
form does $s'$ take?

The right instrument is the operator $\vartheta = x\,\dfrac{d}{dx}$. In this
language neutrality reads

$$\vartheta\log \equiv 1 .$$

## 1. Descent formula (exact)

Let $\ell_k=\log^{\circ k}x$ and let $n$ be the number of logarithms needed to
bring $x$ into the fundamental interval, $u=\ell_n\in[0,1]$. Any $s$ that commutes
with $\log$ (Kneser's $s^*$ and every fundamental-domain approximation) satisfies
$s(x)=\exp^{\circ n}(s(u))$. The chain rule then gives

$$\boxed{\;\vartheta s(x)=\vartheta s(u)\cdot\prod_{k=0}^{n-1}\frac{s(\ell_k)}{\log \ell_k}\;}$$

or equivalently $s'(x)=s'(u)\prod_{k<n} s(\ell_k)/\ell_k$.
It is verified numerically to all digits for Kneser and for the Möbius formula
at $x=1.3,\ 2.5,\ 6,\ 15,\ 200,\ 10^6$.

One step of it is the commutation identity of the theory, $s'(\log x)=x\,s'(x)/s(x)$, read as

$$\vartheta s(x)=\frac{s(x)}{\log x}\,\vartheta s(\log x).$$

## 2. Neutrality explained

Apply the same formula to $f=\log$: each factor becomes $\log\ell_k/\log\ell_k=1$
and the core is $\vartheta\log(u)=1$. The product **collapses**, so
$\vartheta\log\equiv1$.

So the neutrality of $\log'$ is not a coincidence of the formula $1/x$. It is the
statement that, along the logarithmic descent, the logarithm advances **exactly
one rung** at each step, so numerator and denominator cancel. For the whole flow
$\log^t$:

$$\vartheta\log^t(x)=\vartheta\log^t(u)\prod_{k<n}\frac{\log^t(\ell_k)}{\log\ell_k},$$

and the factors are identically $1$ only for $t=1$:

| layer      | $t$   | factor $f(\ell)/\log\ell$ | $\vartheta f$ |
|------------|-------|---------------------------|---------------|
| identity   | 0     | $\ell/\log\ell$ (large)   | $x$           |
| semilog    | ½     | $s(\ell)/\log\ell>1$      | grows slowly  |
| **log**    | **1** | **1**                     | **1**         |
| log∘log    | 2     | $\log\log\ell/\log\ell<1$ | $1/\log x$    |

The logarithm is the only layer of the onion whose derivative is neutral. Layers
with $t<1$ (such as $s$) lag behind the descent and accumulate a surplus; layers
with $t>1$ run ahead and accumulate a deficit.

## 3. The half-step surplus

For the semilogarithm the factor

$$\sigma(\ell)=\frac{s(\ell)}{\log\ell}$$

measures how far the half-step stays above a full step. It is the **non-neutral
residue** of $s'$:

| $x$       | $\vartheta\,\mathrm{id}$ | $\vartheta s^*$ | $\vartheta\log$ | $s^*(x)/\log x$ |
|-----------|---------|-----------|----|----------|
| $1$       | 1       | 0.8763    | 1  | —        |
| $e$       | 2.718   | 1.4428    | 1  | 1.6464   |
| $10$      | 10      | 2.3952    | 1  | 1.7888   |
| $e^e$     | 15.15   | 2.7536    | 1  | 1.9086   |
| $10^3$    | 1000    | 8.1417    | 1  | 3.8788   |
| $10^6$    | $10^6$  | 26.950    | 1  | 10.088   |
| $10^{30}$ | $10^{30}$ | 2251.3  | 1  | 522.48   |

$\vartheta s^*$ grows, but more slowly than any power of $x$: the semilogarithm
is "almost neutral", lying between $\vartheta\log=1$ and $\vartheta\,\mathrm{id}=x$
(left panel of the plot).

## 4. Induced form of $s'$

Combining section 1 with the generator of the theory ($s'=\lambda(s(x))/\lambda(x)$,
$\lambda=1/\mathrm{slog}'$):

**(a) Iterated-log product.** Let

$$P(x)=x\cdot\log x\cdot\log\log x\cdots\ell_{n-1}\quad(x\ge1),\qquad P=1 \text{ on }[0,1],\qquad P(x)=e^{-x}P(e^x)\ (x<0).$$

Then $P(x)=x\,P(\log x)$, so $\log'(x)=P(\log x)/P(x)=1/x$: one factor is peeled
off and the rest cancels.

**Theorem (linear normalization).** For the semilogarithm with $s(1/2)=0$
interpolated linearly,

$$s'(x)=\frac{P(s(x))}{P(x)}\qquad\text{exactly}$$

(verified to $10^{-40}$). Its generator is exactly $P$. So the semilogarithm's
derivative is the ratio of the iterated-log products at the **interlaced**
points

$$x > s(x) > \log x > s(\log x) > \log\log x > \cdots$$

while the logarithm's derivative is the same ratio at the **consecutive** points
$x>\log x>\cdots$. In the consecutive case the ratio telescopes, which is the
neutrality. In the interlaced case it does not.

**(b) Canonical form.** For Kneser, $\lambda^*=P\cdot\kappa$ with a 1-periodic
correction $\kappa$ fixed on $[0,1]$ ($\kappa=1/\mathrm{slog}'$ on $[0,1]$, which
varies by about ±5%). Hence

$$s^{*\prime}(x)=\frac{P(s^*(x))}{P(x)}\cdot\frac{\kappa(s^*(x))}{\kappa(x)} .$$

The non-neutral part is the interlaced product; the canonical choice only adds a
bounded periodic modulation.

**(c) Closed form (Möbius $C^2$).** On the core,

$$s'(u)=\begin{cases}\dfrac{14}{(4-u)(3u+2)} & 0\le u<\tfrac12\\[2mm]\dfrac{14}{(u+3)^2} & \tfrac12\le u\le1\end{cases}$$

and everywhere else via the descent formula. Its slope signature is rational:

| point | Kneser $s^{*\prime}$ | Möbius $s'$ |
|-------|------------|-------------|
| $0$   | 1.7577221  | $7/4$ |
| zero ($\sigma_0$ / ½) | 1.1411152 | $8/7$ |
| $1$   | 0.8763357  | $7/8$ |
| unit ($\sigma_1$ / $\sqrt e$) | 0.6931164 | $8/(7\sqrt e)=0.6931779$ |
| $e$   | 0.5307614  | $7/(8\sqrt e)=0.5307143$ |

The relative error of the Möbius $s'$ is about 0.9% and **the same in every
section** (0.91–0.97% from $0$ to $e^e$). This is consistent with the
periodicity of the height error proved in [sections.md](sections.md).

## Summary

* $\log'$ is neutral because, along the logarithmic descent, $\log$ advances by
  exactly one rung per step and the product of ratios telescopes to $1/x$.
* $s'$ is not neutral: it carries the product of half-step surpluses
  $\prod s(\ell_k)/\log\ell_k$, a slowly growing residue between $1$ and $x$.
* Structurally, $s'(x)=P(s(x))/P(x)$, the iterated-log product taken at interlaced
  rather than consecutive points. It is exact for the linear normalization and
  holds up to a bounded periodic factor for Kneser.

![derivative](derivative.png)
