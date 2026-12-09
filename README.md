# semilogarithm

Stima e ricerca di una funzione analitica approssimata al semilogaritmo, la funzione $s$ con $s(s(x)) = \log x$.

## Firme del semilogaritmo

Il logaritmo ha come firma $\log 1 = 0$ e $\log e = 1$. Il semilogaritmo canonico $s^*$ (Kneser) ha le sue due firme di metà passo:

| firma | logaritmo | semilogaritmo canonico $s^*$ | formula chiusa $C^2$ |
|---|---|---|---|
| **zero** | $1 \mapsto 0$ | $\sigma_0 = c^* = 0.4985633095 \mapsto 0$ | $\tfrac12 \mapsto 0$ |
| **unità** | $e \mapsto 1$ | $\sigma_1 = e^{c^*} = 1.6463542693 \mapsto 1$ | $\sqrt e \mapsto 1$ |
| pendenza in 1 | $\log'(1) = 1$ | $s^{*\prime}(1) = 0.8763357318$ | $7/8$ |

dove $c^* = \mathrm{tet}(-\tfrac12)$ e $e^{c^*} = \mathrm{tet}(\tfrac12)$. Altre firme conseguenti:

| | valore |
|---|---|
| $s^*(1)$ | $\sigma_0 = 0.4985633095$ |
| $s^*(e)$ | $\sigma_1 = 1.6463542693$ |
| $s^*(0)$ | $\log\sigma_0 = -0.6960246976$ |
| punto singolare | $s^*(\log\sigma_0) = -\infty$ |
| scarto dalla metà | $\tfrac12 - \sigma_0 = 0.0014366905$ |
| torre dei mezzi passi $H_n = \mathrm{tet}(n+\tfrac12)$ | $1.6463542693,\ 5.188031143,\ 179.1155526,\ \dots$ |
| pendenze | $s^{*\prime}(0)=1.757722069$, $s^{*\prime}(\sigma_0)=1.141115173$, $s^{*\prime}(\sigma_1)=0.6931164174$, $s^{*\prime}(e)=0.5307614016$ |
| punto fisso complesso (comune a $\log$ e $s^*$) | $L = 0.3181315052 + 1.3372357014\,i$ |

La catena delle firme: $\;e \mapsto \sigma_1 \mapsto 1 \mapsto \sigma_0 \mapsto 0 \mapsto \log\sigma_0 \mapsto -\infty$.

Le pendenze sono tutte determinate da $a = s^{*\prime}(1)$: $s'(0)=a/\sigma_0$, $s'(\sigma_0)=1/a$, $s'(e)=a\,\sigma_1/e$, $s'(\sigma_1)=1/(a\,\sigma_1)$ (verificato numericamente).

## Formula chiusa

Formula $C^2$ (esatta per l'equazione funzionale, errore ≈ 3·10⁻³ rispetto a Kneser su $x\ge0$), su $[0,1]$:

$$s(x)=\begin{cases}\log\dfrac{3x+2}{4-x} & 0\le x<\tfrac12\\ \dfrac{4x-2}{x+3} & \tfrac12\le x\le 1\end{cases}$$

estesa con $s(x)=e^{s(\log x)}$ per $x>1$ e $s(x)=\log s(e^x)$ per $-\log 2<x<0$.

## Documenti

- Teoria: [docs/theory.md](docs/theory.md)
- Approssimazioni elementari e convergenza a Kneser: [docs/results.md](docs/results.md)
- Studio per sezioni dell'escursione logaritmica: [docs/sections.md](docs/sections.md)
- Derivata del semilogaritmo e neutralità di $\log'$: [docs/derivative.md](docs/derivative.md)

```
python3 -m semilog.kneser                              # soluzione canonica (Kneser) via Robbins
python3 scripts/compare.py --plot docs/compare.png     # confronto delle approssimazioni
python3 scripts/sections.py --plot docs/sections.png   # firme e studio per sezioni
python3 scripts/derivative.py --plot docs/derivative.png  # derivata e neutralità
```

Requisiti: `mpmath`, `matplotlib` (solo per i grafici).
