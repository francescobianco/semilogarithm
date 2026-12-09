# semilogarithm

Stima e ricerca di una funzione analitica approssimata al semilogaritmo, la funzione $s$ con $s(s(x)) = \log x$.

- Teoria: [docs/theory.md](docs/theory.md)
- Risultati e approssimazioni elementari: [docs/results.md](docs/results.md)

Formula chiusa $C^2$ (esatta per l'equazione funzionale, errore ≈ 3·10⁻³ rispetto a Kneser) su $[0,1]$:

$$s(x)=\begin{cases}\log\dfrac{3x+2}{4-x} & 0\le x<\tfrac12\\ \dfrac{4x-2}{x+3} & \tfrac12\le x\le 1\end{cases}$$

estesa con $s(x)=e^{s(\log x)}$ per $x>1$ e $s(x)=\log s(e^x)$ per $-\log 2<x<0$.

```
python3 -m semilog.kneser                       # soluzione canonica (Kneser) via Robbins
python3 scripts/compare.py --plot docs/compare.png   # confronto delle approssimazioni
```

Requisiti: `mpmath`, `matplotlib` (solo per il grafico).
