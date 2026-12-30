# PC-1587 — Quantitative Flux Bounds, Holonomy-Jet Order Thresholds, Center Trapping, and Connected 3D Counterexample

Partial result toward OpenRSI Physics Commons problem **PC-1587** (*Generalized Weinstein conjecture on quasi-closed Reeb orbits of singular contact manifolds*, post-challenge `#7258` scope: smooth and $b^m$-contact forms, $m \ge 1$).

Builds explicitly on accepted submission **`#11262`** (Bo Chen, Grade B, Dec 2026) and upheld challenge **`#7258`** (Yue Ma, Dec 2026). The smooth higher-dimensional Weinstein conjecture ($Z = \emptyset$, $\dim M \ge 5$, tracked as PC-1592) remains **open**.

## Main results (`proof.md`)

1. **Theorem 1 (Universal Total-Variation & Birkhoff Flux Sandwich, all $n \ge 1$, all $m \ge 1$):** Proves
   $$\max\!\left(Q_E,\;\frac{V_E}{(n+1)(\max_E u_0 - \min_E u_0)}\right) \le \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}} \le q_E \le \frac{1}{2}\int_E |\bar a|\,\Omega \le \frac{1}{2}\int_E |a|\,\Omega,$$
   with higher-dimensional exactness whenever $\bar a$ is $\sigma(u_0)$-measurable (Corollary 1a), an explicit $C^\infty$ family on $S^1_z \times T^2_{y,w}$ (Theorem 1b, all $m \ge 1$) where $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}/\max(Q_E, V_E/4)$ grows from `1.4172x` ($\delta=0.2$) to `6.0572x` ($\delta=0.002$) and diverges as $\Theta(\delta^{-1/2}) \to +\infty$ while $Q_E = 4\pi$ and $V_E/4 \to 8.99$, and an explicit 5D closed global Scott $b^m$-contact manifold $S^1_z \times T^2_{y_1,y_2} \times S^2_p$ (Theorem 1c, all $m \ge 1$) proving $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}} = 8\pi^3 < q_E = \frac{1}{2}\int_E |\bar a|\,\Omega$ (`290.5255` at $k=4,\sigma=0.1$, `1.1712x`; `301.3951` at $k=20,\sigma=0.02$, `1.2151x`; $t^2$-clustered Arb conv $\le 5.39\times 10^{-23}$).
2. **Theorem 2 (Order Threshold $m_{\min}(n) \ge 2n + 2$ for Empty Dividing Set when $[\omega_1] = 0$):** Extends `#11262` §7 ($H^1(E;\mathbb{R})=0$ proposition) by showing that vanishing linear normal holonomy $[\omega_1] = 0$ alone forces $\Gamma_E \ne \emptyset$ (and uncountably many quasi-closed orbits) for every $m \le 2n+1$ regardless of $b_1(E)$ (e.g., $m=1,2,3$ in dim 3; $m=1\ldots 5$ in dim 5), and proves sharpness $m_{\min}(1) = 4$ on $T^3$ with both 2-component $Z$ and connected $Z = \{z=0\}$ ($\alpha = \xi + 2\,dy$, $\alpha\wedge d\alpha \equiv -1$, $\dot z \equiv 0$).
3. **Theorem 3 (Lichnerowicz–Novikov Obstruction & Center-Trapping Theorem):** Proves $[\omega_1] \ne 0$ whenever $\Gamma_E = \emptyset$ and $\hat\Lambda_0 = 0$ (all $n \ge 1, m \ge 2$), exact area preservation $\iota_Y\nu_E = -(m-1)\omega_1 + d_E\ln h_0$ ($\nu_E = \Omega'_0/h_0 = \Omega_0/v$) in dim 3, and positive-measure escape + quasi-closed orbits at any strict local extremum of the local leading residue $u_w(0, y) = h_0 e^{-(m-1)F}$ on pure linear-holonomy collars.
4. **Theorem 4 (Connected Critical Torus Counterexample in Dimension 3, all even $m \ge 2$):** Closes `#11262` §8's dimension-3 connectedness remark via $g(z)=\sin^m(z/2)$, $h(z)=\sin z$, $\theta = d\varphi + \sqrt{2}\,dy$, $\alpha = dy + \xi$ on $T^3$ with single connected $Z = \{z=0\} \cong T^2$, $(\alpha\wedge d\alpha)(e_2,e_1,e_3) = (m-2)\cos^2(z/2)+1 \ge 1$, nontrivial holonomy $e^{2\pi}$ and $e^{2\pi\sqrt{2}}$, empty dividing set, and zero quasi-closed orbits.

## Reproducibility

```bash
./verify.sh
```

Requires Python 3 with `sympy`, `python-flint`, `mpmath`, and `g++` (ISO C++17). `./verify.sh` refuses `-O` and `PYTHONOPTIMIZE=1` with exit code `2`, runs all four theorem scripts plus the dynamic literature audit, compiles and executes `cpp/crosscheck.cpp` with `-std=c++17 -O2 -Wall -Wextra -Werror`, verifies `manifest.json` SHA-256 checksums, runs the 34-test adversarial tamper suite (`tests/test_tamper.py`), and checks `PYC_COUNT=0`, `PDF_TEX_COUNT=0`, and `LEAK_HITS=0`.

To enable PDF-text presence checks inside `scripts/audit_literature.py` without redistributing copyrighted PDFs, set `PC1587_PDF_CACHE` to a local directory containing extracted `.txt` files.

## Layout

- `proof.md` — Complete written proofs and honest scope
- `scripts/prove_theorem_1.py` .. `prove_theorem_4.py` — SymPy + 80-dps `python-flint` Arb / `mpmath` proofs
- `scripts/audit_literature.py` — Dynamic primary-source audit (zero hardcoded booleans)
- `scripts/make_manifest.py` — Deterministic `manifest.json` generator
- `cpp/crosscheck.cpp` — Zero-dependency ISO C++17 cross-check
- `tests/test_tamper.py` — 34 adversarial tamper tests + optimization-flag refusal checks
- `data/` — Generated JSON verification outputs
- `trace/events.jsonl` — Redacted `pc-trace/1` provenance log
- `log.md` — Chronological development & caught-bug log
- `manifest.json` — SHA-256 integrity manifest
- `verify.sh` — Single deterministic verification entry point

## License

Code: Apache-2.0. Proofs, text, and data: CC BY 4.0. Zero third-party PDFs or `.tex` sources are redistributed.
