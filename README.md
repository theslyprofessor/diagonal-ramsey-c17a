# C_17a Upper Bound Record: Diagonal Ramsey Growth Constant < 3.421156003

## Result

We prove the strict asymptotic upper bound on the diagonal Ramsey growth constant $C_{17} = \limsup_{k \to \infty} R(k, k)^{1/k}$:

$$C_{17} \le \exp\!\left(\frac{1229978506386289}{10^{15}}\right) = 3.421156002493860\ldots < \frac{3421156003}{10^9} = 3.421156003.$$

Comparison against prior records in `constants/17a.md`:

| Bound | Reference | Gain over previous |
| ----- | --------- | ------------------ |
| $3.4270852$ ($e^{615855045157931/5 \cdot 10^{14}}$) | [Gu2026] | baseline (CFW score) |
| $3.424434455$ ($e^{1230936335241469/10^{15}}$) | [NW2026-17a] | $-0.00265070$ |
| **$3.421156003$** ($e^{1229978506386289/10^{15}}$) | **This record** | **$-0.00327845$** |

## Mathematical Mechanism (Zero New Analytic Lemmas)

This record relies exclusively on the proved analytic lemmas of Gu (2026, Zenodo 25218092, based on the Chen-Fan-Wang two-set score): Lemma `lem:ub-start`, Lemma `lem:ub-step`, Lemma `lem:ub-density`, Lemma `lem:ub-log`, Proposition `prop:offdiag`, and the `From O to I` / `From I to O` arguments.

1. **Stage 0 (Gu baseline)**: Exact replay of Proposition `prop:offdiag` (26 intervals) establishing the unrestricted Ramsey exponent bounds $I_0(k, \ell) = 0.72 k + 0.525 \ell$ and $O_0(k, \ell) = 1.066 k + 0.32002 \ell$ with zero additive excess.
2. **Stages 1-3 (Iterated shallow-tangent off-diagonal bootstrap)**:
   In [NW2026-17a], the inner line $I_0$ (slope $a - b = 0.195$) was held fixed while optimizing $(s, X)$ in $\mathcal{H}(I_0, s, X, 192)$. Because the achievable off-diagonal envelope $f(y)$ in $y = (\ell - k)/(\ell + k)$ is concave with $f'(0) \approx 0$, choosing a much shallower tangent line $I_r(k, \ell) = a_r k + b_r \ell$ with $a_r - b_r = 0.035$ sits substantially below $I_0$ near $k \approx \ell$. Once $O_0$ is proved with zero additive excess, each stage proves a sharper unrestricted $I_r$ from $O_{r-1}$ via Gu's `From O to I` density-split argument (verifying both linear inequalities at both endpoints of every interval $[y_j, y_{j+1}]$ covering $[0, \mathrm{cap}_r]$ and confirming $O_{r-1}(1 - \mathrm{cap}_r, 1 + \mathrm{cap}_r) \le I_r(1 - \mathrm{cap}_r, 1 + \mathrm{cap}_r)$), and then applies `From I to O` ($\mathcal{H}(I_r, s_r, X_r, m_r)$ with blue-neighbourhood stripping and colour exchange) to obtain a sharper unrestricted $O_r$:
   - Stage 1: $O_0 \to I_1 = (0.633965, 0.598965)$ (21 intervals, $m=32$) $\to O_1 = (42452660157/40000000000, 320345702959/10^{12})$ ($m=192, s=0.186, X=0.346$).
   - Stage 2: $O_1 \to I_2 = (0.633285, 0.598285)$ (22 intervals, $m=48$) $\to O_2 = (132437660643/125000000000, 320785213923/10^{12})$ ($m=256, s=0.186, X=0.347$).
   - Stage 3: $O_2 \to I_3 = (0.63318, 0.59818)$ (22 intervals, $m=48$) $\to O_3 = (1059187732051/10^{12}, 160443937871/5 \cdot 10^{11})$ ($m=256, s=0.186, X=0.347$).
3. **Stage 4 (Diagonal recursion with quadratic seed schedule)**:
   Seeded with $O_3$ on the density grid $p_i = 1 - i/2500$ for $i = 850, \dots, 1250$ (401 rows, 55,038 weight increases) with quadratic seed curve $s_i = \frac{69}{200} + \frac{2}{5}(p_i - \frac{1}{2}) - \frac{1}{2}(p_i - \frac{1}{2})^2$ and $S_i = \{j : 850 \le j < i,\; j/2500 \ge s_i + 1/5000\}$, yielding exact terminal exponent $F = 1229978506386289/10^{15}$.
4. **Stage 5 (Dual zero-float exponential certification)**:
   Certifies $e^F < 3421156003/10^9$ via both Gu's exact rational logarithm upper bound ($F < -\mathcal{L}(1/B)$) and an independent outward-rounded exact rational Taylor enclosure for $e^F$.

## Verification

Run the standalone zero-dependency, zero-float verifier:

```bash
python3 -W error verify_c17a.py
```

- Pure Python 3 standard library (`fractions`, `functools`, `time` with integer `monotonic_ns`), AST-audited for zero float literals or floating-point modules.
- Runtime: ~26.3s on Apple Silicon (`python3 -W error`, zero warnings).
- Planted negative controls rejected: 7/7 (too-small target under both `log_hi` and `exp_enclosure`, tampered Gu baseline `O0`, interval coverage gap in `O -> I`, invalid `cap`, over-tightened `I3`, backward density edge in diagonal recursion, and invalid `advance` denominator).
