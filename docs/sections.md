# The approximate semilogarithm across the logarithmic excursion

Reproduce with `python3 scripts/sections.py --plot docs/sections.png`.

## 1. The sections

The canonical chain cuts the real line into sections, each mapped by $s$ onto
the previous one:

$$\cdots \xrightarrow{s} e^e \xrightarrow{s} e^{e^{c}} \xrightarrow{s} e
\xrightarrow{s} e^{c} \xrightarrow{s} 1 \xrightarrow{s} c \xrightarrow{s} 0
\xrightarrow{s} \log c \xrightarrow{s} -\infty$$

In Abel height $\theta=\mathrm{slog}(x)$, the chain points sit at the half-integers
$\theta=\dots,2,\tfrac32,1,\tfrac12,0,-\tfrac12,-1,-\tfrac32$, and each section is a
half-unit of height.

## 2. The closed-form $C^2$ formula, section by section

Let $M(u)=\dfrac{4u-2}{u+3}$ and $M^{-1}(u)=\dfrac{3u+2}{4-u}$ (Möbius, see
[results.md](results.md)). For $x>0$ let $n\ge0$ be such that $u=\log^{\circ n}x\in[0,1]$.
Then

$$s(x)=\begin{cases}\exp^{\circ(n-1)}\!\big(M^{-1}(u)\big) & u\in[0,\tfrac12)\\[1mm]
\exp^{\circ n}\!\big(M(u)\big) & u\in[\tfrac12,1]\end{cases}$$

(with $\exp^{\circ(-1)}=\log$). Explicitly:

| section              | $s(x)$                                                         |
|----------------------|----------------------------------------------------------------|
| $(-\log2,\,0)$       | $\log\dfrac{4e^x-2}{e^x+3}$                                    |
| $[0,\,\tfrac12)$     | $\log\dfrac{3x+2}{4-x}$                                        |
| $[\tfrac12,\,1]$     | $\dfrac{4x-2}{x+3}$                                            |
| $(1,\,\sqrt e)$      | $\dfrac{3\log x+2}{4-\log x}$                                  |
| $[\sqrt e,\,e]$      | $\exp\dfrac{4\log x-2}{\log x+3}$                              |
| $(e,\,e^{\sqrt e})$  | $\exp\dfrac{3\log\log x+2}{4-\log\log x}$                      |
| $[e^{\sqrt e},\,e^e]$| $\exp\exp\dfrac{4\log\log x-2}{\log\log x+3}$                  |

The formula keeps the same structure everywhere: peel $n$ logarithms, apply one
Möbius map (which moves the height by about ½), and rebuild with $n$ or $n-1$
exponentials. The only difference between the two half-sections is whether
$M$ or $M^{-1}$ is applied.

## 3. The right error measure: Abel-height deviation

For an approximation $\tilde s$ define

$$\delta(x)=\mathrm{slog}(\tilde s(x))-\big(\mathrm{slog}(x)-\tfrac12\big),$$

i.e. how far, in tower height, $\tilde s$ lands from the exact half-step.

**Proposition.** For every fundamental-domain semilogarithm $\tilde s$:

1. $\delta(\log x)=\delta(x)$: $\delta$ is 1-periodic in $\theta$, the **same profile in every section**;
2. $\delta(\tilde s(x))=-\delta(x)$: half a period later the deviation flips sign.

*Proof.* (1) $\tilde s$ and $\mathrm{slog}$ both commute with $\log$ up to a shift:
$\mathrm{slog}(\tilde s(\log x))=\mathrm{slog}(\log\tilde s(x))=\mathrm{slog}(\tilde s(x))-1$.
(2) $\delta(x)+\delta(\tilde s(x))=\mathrm{slog}(\tilde s\tilde s x)-\mathrm{slog}(x)+1=0$
because $\tilde s\circ\tilde s=\log$ exactly. ∎

**Corollary.** $\delta$ has a zero in every half-section. So every approximation
**coincides with Kneser's $s^*$ at least once in every half-section** of the
excursion (the dips in the plot below).

Numerically (periodicity verified to $10^{-31}$):

| approximation     | $\max\lvert\delta\rvert$ (height units) |
|-------------------|------------------------------|
| linear ($C^1$)    | 1.7e-2 |
| Möbius ($C^2$)    | 1.5e-3 |
| poly $k=3$ ($C^3$)| 1.3e-3 |
| poly $k=6$        | 1.9e-4 |
| poly $k=13$       | 2.7e-5 |

## 4. Absolute and relative error per section

$|\tilde s-s^*|\approx|\delta|\,/\,\mathrm{slog}'(s^*(x))$, so the absolute error
follows the tower's own stretching:

| section            | linear       | Möbius        | poly 3        | poly 6        | poly 13       |
|--------------------|--------------|---------------|---------------|---------------|---------------|
| $(\log c^*,0)$     | 0.30 [6.5%]  | 0.17 [3.7%]   | 0.019 [0.4%]  | 0.018 [0.4%]  | 2.5e-3 [0.06%]|
| $(0,c^*)$          | 0.023        | 2.8e-3        | 1.7e-3        | 3.3e-4        | 4.7e-5        |
| $(c^*,1)$          | 0.017        | 1.6e-3        | 1.3e-3        | 2.0e-4        | 2.8e-5        |
| $(1,e^{c^*})$      | 0.017 [2.3%] | 1.6e-3 [0.27%]| 1.3e-3 [0.17%]| 1.9e-4 [0.03%]| 2.6e-5 [0.005%]|
| $(e^{c^*},e)$      | 0.021 [1.6%] | 2.4e-3 [0.16%]| 1.7e-3 [0.13%]| 2.4e-4 [0.02%]| 3.6e-5 [0.003%]|
| $(e,e^{e^{c^*}})$  | 0.035 [1.7%] | 4.4e-3 [0.16%]| 2.9e-3 [0.13%]| 4.6e-4 [0.02%]| 6.7e-5 [0.003%]|
| $(e^{e^{c^*}},e^e)$| 0.080 [2.1%] | 0.012 [0.24%] | 6.7e-3 [0.17%]| 1.3e-3 [0.03%]| 1.9e-4 [0.004%]|
| $(e^e,e^{e^{e^{c^*}}})$ | 0.32 [3.6%] | 0.067 [0.44%] | 0.029 [0.28%] | 7.1e-3 [0.05%]| 1.0e-3 [0.007%]|

Reading the table:

* **Near the singularity** $(\log c^*,0)$ every approximation is poor in absolute
  terms. The approximate singular point ($-\log2=-0.6931$ for linear and Möbius)
  differs from Kneser's $\log c^*=-0.69602$, and both functions plunge to $-\infty$
  there. This is the only region where higher smoothness does not help much
  until $c$ itself is right.
* **Around the unit** $(0,e)$ the absolute error is smallest. The relative error is
  large only near the zero $x=c^*$, where $s^*\to0$.
* **Going up the tower** the absolute error grows like $\lambda(s(x))$, while the
  relative error stays almost constant (Möbius ≈0.16–0.44%). The height error
  $\delta$ does not grow at all: in every section the approximation is equally
  good *in the coordinate that counts tower height*.

![sections](sections.png)
