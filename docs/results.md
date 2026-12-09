# Results: elementary approximations of the semilogarithm

## 1. Fundamental-domain construction (exact functional equation)

Pick $c\in(0,1)$ and an increasing $g:[c,1]\to[0,c]$ with $g(c)=0$, $g(1)=c$.
Define $s=g$ on $[c,1]$ and extend:

| region             | definition                 | source                     |
|--------------------|----------------------------|----------------------------|
| $[c,1]$            | $g(x)$                     | choice                     |
| $[0,c)$            | $\log g^{-1}(x)$           | $s(s(x))=\log x$           |
| $x>1$              | $\exp s(\log x)$           | $s(\log x)=\log s(x)$      |
| $\log c<x<0$       | $\log s(e^x)$              | $s(\log x)=\log s(x)$      |

**Every** such $s$ satisfies $s(s(x))=\log x$ exactly on $(\log c,\infty)$ (checked
numerically to $10^{-41}$). The point $c=s(1)$ is the zero of the theory
($s(c)=0$), and $g$ only controls the smoothness.

**Smoothness conditions** (derived by hand, confirmed numerically):

* $C^1 \iff g'(c)\,g'(1)=1$;
* $C^2 \iff$ also $g''(c) = -g'(c)^3 g''(1) - g'(c)^2$;
* $C^k \iff$ the $k$-jet of $g$ at $c$ equals the $k$-jet of $\log\circ g^{-1}$ at $c$.
  The conditions at $x=1$ then hold automatically.

## 2. The normalization $s(1/2)=0$ is the linear member, and it is $C^1$

For linear $g$, the $C^1$ condition forces $c=1/2$, and then

$$s(x)=\begin{cases}\log(x+\tfrac12) & 0\le x<\tfrac12\\ x-\tfrac12 & \tfrac12\le x\le 1\end{cases}$$

extended as above. This is exactly the "interpolated" normalization of the theory,
and it is already $C^1$ on the whole domain. Maximum error against Kneser for
$x\ge0$: $2.3\cdot10^{-2}$.

## 3. A closed-form $C^2$ semilogarithm (Möbius)

Among the Möbius maps, the $C^2$ conditions have the unique solution

$$\boxed{\,g(x)=\frac{4x-2}{x+3},\qquad g^{-1}(y)=\frac{3y+2}{4-y}\,}$$

with $c=1/2$ once again. So on $[0,1]$:

$$s(x)=\begin{cases}\log\dfrac{3x+2}{4-x} & 0\le x<\tfrac12\\[2mm] \dfrac{4x-2}{x+3} & \tfrac12\le x\le 1\end{cases}$$

This is elementary, $C^2$, exact for the functional equation, and has
$s(0)=-\log2$, $s(1)=\tfrac12$, $s(e)=\sqrt e$.
Maximum error against Kneser for $x\ge0$: $2.8\cdot10^{-3}$, about 8× better than the linear member.

## 4. $C^k$ polynomials converge to Kneser

A degree-$k$ polynomial $g$ with the $C^k$ conditions (k+1 equations in
$c, p_1..p_k$) is solved by continuation in $k$. Here $c$ is an **output**:

| k  | $c=s(1)$   | max $\lvert s-s^*\rvert$, $x\ge0$ |
|----|------------|-----------------------|
| 1  | 0.5        | 2.3e-2 |
| 2  | 0.502106   | — |
| 3  | 0.498807   | 1.7e-3 |
| 4  | 0.498011   | — |
| 6  | 0.498719   | 3.3e-4 |
| 9  | 0.498505   | 1.1e-4 |
| 13 | 0.498541   | 4.7e-5 |
| Kneser | **0.4985633** | 0 |

The predicted $c$ oscillates and converges toward Kneser's $c^*=\mathrm{tet}(-1/2)$.
This is numerical evidence that "maximally smooth on the fundamental domain"
selects the canonical semilogarithm, much as Robbins' method does for slog. The
naive value $c=1/2$ is the order-1 (and the Möbius order-2) truncation of this
process.

![comparison](compare.png)

Reproduce with `python3 scripts/compare.py --plot docs/compare.png`.

## Open directions

* A rational $g$ of higher degree with explicit inverse (e.g. degree (2,1),
  whose inverse uses a square root) giving an elementary $C^3$/$C^4$ formula.
* An asymptotic correction $c_k \to c^*$, to extrapolate the constant
  $\tfrac12-c^*\approx0.0014367$ from the sequence.
* A closed-form approximation of the generator $\lambda=1/\mathrm{slog}'$.
