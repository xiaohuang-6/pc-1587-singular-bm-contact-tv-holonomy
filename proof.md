# Quantitative Flux Bounds, Holonomy-Jet Order Thresholds, Center Trapping, and a Connected 3D Counterexample for Singular $b^m$-Contact Forms (PC-1587)

**Status:** Partial result toward [PC-1587](https://openrsi.foundation/openrsi-physics/commons/p/PC-001587/) (post-challenge `#7258` scope: smooth and $b^m$-contact forms, $m \ge 1$). The smooth higher-dimensional Weinstein conjecture ($Z = \emptyset$, $\dim M = 2n+1 \ge 5$, tracked as PC-1592) remains **open**.

## 0. Prior Work and Explicit Scope

This note builds directly on two accepted Physics Commons entries and the primary literature:

- **Upheld challenge `#7258` (Yue Ma, Dec 2026):** Exhibited the $E$-contact counterexample $\alpha = dy + \cot(z)(dx + \sqrt{2}\,dy)$ on $T^3$ with constant irrational Reeb field $\partial_y - \sqrt{2}\,\partial_x$ and rank-1 anchor on $Z = \{\sin z = 0\}$, restricting PC-1587 to smooth and $b^m$-contact forms. Also sketched an unrefereed maximum/recurrence existence argument for nonempty $Z$.
- **Accepted submission `#11262` (Bo Chen, Grade B, Dec 2026):** Proved for closed $(2n+1)$-manifolds ($n \ge 1$) with a *global Scott* $b^m$-contact form ($m \ge 1$) and $Z \ne \emptyset$: (i) the signed endpoint Borel identity $\nu_E^+ - \nu_E^- = (u_0)_*(D_0^n)$ and universal flux bounds $\max\!\bigl(Q_E, \frac{V_E}{(n+1)(\max_E u_0 - \min_E u_0)}\bigr) \le q_E \le \frac{1}{2}\int_E |a|\,\Omega$ (where $Q_E = \int_{\Gamma_E}\beta_0\wedge D_0^{n-1} > 0$); (ii) the exact dimension-3 law $q_E = \frac{1}{2}\int_E |\bar a|\,\Omega$, $\nu_E^\pm = (u_0)_*((\bar a)_\pm \Omega)$, and open escaping families; (iii) a corank-one contact Lie algebroid extension (§7) with signed dividing-set crossing formula and an $H^1(E;\mathbb{R}) = 0$ global-collar proposition, plus an infinite-flux example with nontrivial normal holonomy; and (iv) for $n \ge 2$, $m \ge 2$, a closed connected $(2n+1)$-manifold with a connected separating critical hypersurface $Z$, nontrivial linear normal holonomy, empty dividing set, and no quasi-closed orbit (plus a *two-component* $Z$ example on $T^3$ in dimension 3).
- **Primary literature:** Miranda–Oms (`arXiv:2005.09568`, Ex. 2.4, Conj. 9.6), Miranda–Oms–Peralta-Salas (`arXiv:2010.00564v2`, Def. 1.4, Thm. 1.6, Rem. 4.16), Fontana-McNally–Miranda–Oms–Peralta-Salas (`arXiv:2303.17690v2`; `arXiv:2310.19918v2`, *Adv. Math.* 458 (2024) 109998, Thm. 4.3, Def. 6.1, Conj. 6.2), Cardona–Oms (`arXiv:2207.12055v5`), del Pino–Witte (`arXiv:2211.14891`), Scott (`arXiv:1304.3821`, §2), Miranda–Scott (`arXiv:1802.02959`, Def. 1), Francis (`arXiv:2311.03940`), and Bischoff–del Pino–Witte (`arXiv:2508.20241`, Def. 1.1–1.2, Prop. 1.4; note Footnote 1 shift: $b^{k+1}$-type has $\det(\rho)$ vanishing to order $m = k + 1$).

None of the results proved in `#11262` or the cited papers are re-claimed as new below. Theorems 1–4 address four concrete quantitative and structural questions left open by `#11262`.

---

## 1. Theorem 1 — Universal Total-Variation & Birkhoff Flux Sandwich, Unbounded Ratio Family, and 5D Strict Gap

Let $(M^{2n+1}, Z, \alpha)$ be closed ($n \ge 1$) with a global Scott $b^m$-contact form ($m \ge 1$) and nonempty $Z$. Adopt `#11262`'s notation on each connected boundary component $E$ of the cut manifold: $u_0, \beta_0, D_0 = d_E\beta_0$, $\Omega = u_0 D_0^n + n\beta_0\wedge d_E u_0 \wedge D_0^{n-1}$, $V_E = \int_E \Omega$, $a\Omega = D_0^n$, boundary Reeb projection $Y$ with flow $\psi_t$, transverse flux measure $\eta$, two-sided escape flux $q_E = q_E^+ = q_E^-$, endpoint flux distributions $\nu_E^\pm$, dividing-set flux $Q_E = \int_{\Gamma_E}\beta_0\wedge D_0^{n-1} > 0$, and signed Borel measure $\sigma_E := (u_0)_*(D_0^n) = \nu_E^+ - \nu_E^-$.

### Theorem 1 (Universal Sandwich, all $n \ge 1$, all $m \ge 1$)

By Birkhoff's pointwise ergodic theorem applied to the smooth volume-preserving flow $\psi_t$ on the compact manifold $(E, \Omega)$, the time average $\bar a(y) = \lim_{T\to\infty} T^{-1}\int_0^T a(\psi_t y)\,dt$ exists $\Omega$-almost everywhere and satisfies $|\bar a| \in L^1(E, \Omega)$. Then:

$$
\max\!\left(Q_E,\;\frac{V_E}{(n+1)(\max_E u_0 - \min_E u_0)}\right)
\;\le\; \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}
\;\le\; q_E
\;\le\; \frac{1}{2}\int_E |\bar a|\,\Omega
\;\le\; \frac{1}{2}\int_E |a|\,\Omega.
$$

**Proof.**
1. *Left inequality:* By Stokes' theorem (`#11262` Eq. (6)), $\sigma_E(\mathbb{R}) = \int_E D_0^n = 0$. In the Hahn–Jordan decomposition $\sigma_E = \sigma_E^+ - \sigma_E^-$ with mutually singular finite nonnegative Borel measures $\sigma_E^\pm$, we therefore have $\sigma_E^+(\mathbb{R}) = \sigma_E^-(\mathbb{R}) = \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}$. Hence $Q_E = \sigma_E((0, \infty)) \le \sigma_E^+(\mathbb{R}) = \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}$, and
   $$
   \frac{V_E}{n+1} = \int_{\mathbb{R}} c\,d\sigma_E(c) = \int c\,d\sigma_E^+(c) - \int c\,d\sigma_E^-(c) \le (\max_E u_0 - \min_E u_0)\,\sigma_E^+(\mathbb{R}) = (\max_E u_0 - \min_E u_0)\cdot \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}.
   $$
2. *Second inequality:* From $\nu_E^+ - \nu_E^- = \sigma_E$ with $\nu_E^\pm \ge 0$, minimality of the Jordan decomposition gives $\nu_E^+ \ge \sigma_E^+$ and $\nu_E^- \ge \sigma_E^-$, so $q_E = \nu_E^+(\mathbb{R}) \ge \sigma_E^+(\mathbb{R}) = \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}$.
3. *Third inequality:* For any $T > 0$, define the smooth function $G_T(y) = \frac{1}{T}\int_0^T (T - t)\,a(\psi_t y)\,dt$ on $E$. By the Leibniz rule on $G_T(\psi_s y) = \frac{1}{T}\int_s^{T+s}(T + s - u)a(\psi_u y)\,du$ (verified symbolically to zero residual in `scripts/prove_theorem_1.py`), $a(y) + (Y G_T)(y) = \frac{1}{T}\int_0^T a(\psi_t y)\,dt$. Substituting $G = G_T$ into `#11262` Eq. (9) gives $2q_E \le \int_E |T^{-1}\int_0^T a\circ\psi_t\,dt|\,\Omega$ for all $T > 0$. Since $|T^{-1}\int_0^T a\circ\psi_t\,dt| \le \|a\|_\infty$ and converges $\Omega$-a.e. to $\bar a$ by Birkhoff's theorem (valid in every dimension $2n+1 \ge 3$), dominated convergence yields $2q_E \le \int_E |\bar a|\,\Omega$.
4. *Right inequality:* Jensen's inequality and $\psi_t$-invariance of $\Omega$ give $\int_E |T^{-1}\int_0^T a\circ\psi_t\,dt|\,\Omega \le T^{-1}\int_0^T \int_E |a\circ\psi_t|\,\Omega\,dt = \int_E |a|\,\Omega$, and letting $T \to \infty$ gives $\int_E |\bar a|\,\Omega \le \int_E |a|\,\Omega$. $\square$

### Corollary 1a (Higher-Dimensional Exactness for $\sigma(u_0)$-Measurable $\bar a$)

For any $n \ge 1$, if there exists a Borel function $\phi : \mathbb{R} \to \mathbb{R}$ such that $\bar a(y) = \phi(u_0(y))$ for $\Omega$-a.e. $y \in E$ (for instance, when $\psi_t$ is ergodic on almost every regular level set $u_0^{-1}(c)$), then $\sigma_E = (u_0)_*(a\,\Omega) = (u_0)_*(\bar a\,\Omega) = \phi\,(u_0)_*\Omega$ (by $\psi_t$-invariance of $u_0$ and $\Omega$). Therefore $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}} = \frac{1}{2}\int_{\mathbb{R}} |\phi|\,d((u_0)_*\Omega) = \frac{1}{2}\int_E |\bar a|\,\Omega$, collapsing the sandwich to exact equality:
$$
q_E = \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}} = \frac{1}{2}\int_E |\bar a|\,\Omega, \qquad \nu_E^\pm = (u_0)_*\!\bigl((\bar a)_\pm\,\Omega\bigr).
$$

### Theorem 1b (Unbounded Strict Improvement over `#11262` Theorem 1 Lower Bounds)

Fix any integer $m \ge 1$ and parameter $\delta \in (0, \tfrac{1}{2})$, and set $\varepsilon = \sqrt{\delta}$. On the closed 3-manifold $M^3 = S^1_z \times T^2_{y,w}$ with critical set $Z = \{\sin z = 0\}$, define smooth $2\pi$-periodic functions on $S^1_w$ by specifying the $C^\infty$ derivative
$$
h_\delta'(w) = C(\delta)\,g_{\mathrm{rise}}(w) + g_{\mathrm{drop}}(w),
$$
where
$$
g_{\mathrm{rise}}(w) = \begin{cases} \exp\!\bigl(-\varepsilon^2/\sin^2 w - \sin^2 w/\varepsilon^2\bigr), & w \in (0, \pi), \\ 0, & \text{otherwise}, \end{cases}
\qquad
g_{\mathrm{drop}}(w) = \begin{cases} -\frac{1}{2}\,\frac{\exp(-\delta^2/\sin^2 w)}{\sin^2 w + \delta^2}, & w \in (\pi, 2\pi), \\ 0, & \text{otherwise}, \end{cases}
$$
with $C(\delta) = -\bigl(\int_\pi^{2\pi} g_{\mathrm{drop}}\,dw\bigr)/\bigl(\int_0^\pi g_{\mathrm{rise}}\,dw\bigr) > 0$ so that $\int_0^{2\pi} h_\delta'(w)\,dw = 0$. Let $h_\delta(w) = \int_{\pi/2}^w h_\delta'(t)\,dt$ (so $h_\delta$ is $C^\infty$, $2\pi$-periodic, with $h_\delta(\pi/2) = h_\delta(3\pi/2) = 0$, $h_\delta(\pi - w) = -h_\delta(w)$, and $h_\delta(3\pi - w) = -h_\delta(w)$). Set
$$
f_\delta(w) = -\cos w + \sin w\,h_\delta(w), \qquad \alpha_\delta = \sin w\,\frac{dz}{\sin^m z} + f_\delta(w)\,dy.
$$
Then:
1. *Global Scott $b^m$-contactness:* $\Omega(w)\,dw\wedge dy = \bigl(u_0 f_\delta' - f_\delta u_0'\bigr)\,dw\wedge dy = \bigl(1 + \sin^2 w\,h_\delta'(w)\bigr)\,dw\wedge dy$ (exact SymPy residual `0`). On $[0, \pi]$, $h_\delta' \ge 0$ so $\Omega \ge 1$. On $(\pi, 2\pi)$, $0 \le \sin^2 w\,|g_{\mathrm{drop}}(w)| = \frac{1}{2}e^{-\delta^2/\sin^2 w}\frac{\sin^2 w}{\sin^2 w + \delta^2} < \frac{1}{2}$, so $\Omega(w) > \frac{1}{2}$ everywhere on $S^1_w$.
2. *Constant $Q_E$ and bounded $V_E$:* At $\Gamma_E = \{w = 0\} \cup \{w = \pi\}$, $f_\delta(0) = -1$ and $f_\delta(\pi) = +1$ independently of $\delta$, giving $Q_E = 2\pi(-f_\delta(0) + f_\delta(\pi)) = 4\pi$. Meanwhile, $\int_\pi^{2\pi} \Omega\,dw \in (\pi/2, \pi)$ and on $(0, \pi)$ we have $-I_{\mathrm{drop}} = \Theta(\delta^{-1})$ while $\int_0^\pi \sin^2 w\,g_{\mathrm{rise}}\,dw / \int_0^\pi g_{\mathrm{rise}}\,dw = \Theta(\varepsilon^2) = \Theta(\delta)$, so $V_E = 2\pi\int_0^{2\pi}\Omega\,dw = \Theta(1)$ stays uniformly bounded as $\delta \to 0^+$.
3. *Diverging $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}$:* By symmetry, $f_\delta(\pi - w) = -f_\delta(w)$ and $f_\delta'(\pi - w) = +f_\delta'(w)$ (and likewise around $3\pi/2$), so the two preimages of each $u \in (-1, 1)\setminus\{0\}$ add constructively in $\sigma_E = (u_0)_*(D_0)$. Hence $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}} = q_E = \pi\int_0^{2\pi}|f_\delta'(w)|\,dw$. On $(0, \pi/2)$, $h_\delta(0) = \frac{1}{2}I_{\mathrm{drop}} = -\Theta(\delta^{-1})$ and $h_\delta$ rises sharply around $w \sim \varepsilon = \sqrt{\delta}$, so at $w \sim \frac{1}{2}\varepsilon$ one has $|f_\delta(w)| = \Theta(\varepsilon \cdot \delta^{-1}) = \Theta(\delta^{-1/2})$. Therefore
   $$
   \frac{\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}}{\max\!\bigl(Q_E,\; V_E/4\bigr)} = \Theta(\delta^{-1/2}) \longrightarrow +\infty \qquad (\delta \to 0^+).
   $$

### Theorem 1c (5D Strict Separation: $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}} < q_E = \frac{1}{2}\int_E |\bar a|\,\Omega$)

Fix any integer $m \ge 1$ and parameters $k, \sigma > 0$. On the closed 5-manifold $M^5 = S^1_z \times T^2_{y_1, y_2} \times S^2_p$ (with $p = (p_0, p_1, p_2) \in S^2$, $p_0 = \cos\varphi$, $p_1 = \sin\varphi\cos\theta$, $p_2 = \sin\varphi\sin\theta$), define
$$
\alpha = p_0\,\frac{dz}{\sin^m z} + b_1(p)\,dy_1 + b_2(p)\,dy_2, \qquad b_1(p) = p_1 + k\,p_0 p_2\,e^{-p_0^2/\sigma^2}, \qquad b_2(p) = p_2.
$$
Because $p_0, p_1, p_2$ are smooth global coordinates on $S^2$, $\alpha$ is globally $C^\infty$ in the Scott $b^m$-cotangent bundle. For $(k, \sigma) \in \{(4, 0.1), (8, 0.05), (20, 0.02)\}$, `scripts/prove_theorem_1.py` and `cpp/crosscheck.cpp` confirm that $\Omega/(2\sin\varphi) > 0.88$ everywhere on $S^2$, so $\alpha$ is a global Scott $b^m$-contact form. Since $\alpha$ is independent of $(y_1, y_2)$ and $dp_0\wedge dr + db_1\wedge dy_1 + db_2\wedge dy_2$ has no $dr\wedge d\theta$ or $d\varphi\wedge d\theta$ terms, $\iota_R d\alpha = 0$ forces $\dot\varphi \equiv 0$ and $\dot\theta \equiv 0$ away from the measure-zero locus where $\partial_\theta b_1 = \partial_\theta b_2 = 0$. Every point $p \in S^2$ is therefore fixed by $Y$, so $a(p) \equiv \bar a(p)$ and $r(t) = r(0) + a(p)t$ escapes in both directions whenever $J_b(p) \ne 0$. Hence:
- $Q_E = (2\pi)^2\int_0^{2\pi} d\theta = 8\pi^3$, and since $\frac{1}{2\pi}\int_0^{2\pi} (J_b/\sin\varphi)\,d\theta = p_0$ changes sign only at $p_0 = 0$, we have $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}} = Q_E = 8\pi^3$.
- On regular levels $p_0 \sim \sigma/2$, $J_b/\sin\varphi$ changes sign as a function of $\theta$, forcing $q_E = \frac{1}{2}\int_E |\bar a|\,\Omega > \frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}$ strictly (with ratio strictly increasing with $k$: computed values tabulated in `data/results_t1.json` and `README.md`).

This proves that in dimension $2n+1 \ge 5$, the pushforward total-variation bound $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}$ is not sharp in general; closing the gap requires resolving distinct $\psi_t$-invariant components within a single level set $u_0^{-1}(c)$.

---

## 2. Theorem 2 — Universal Order Threshold $m_{\min}(n) \ge 2n + 2$ for Empty Dividing Set when $[\omega_1] = 0$, and $m = 4$ Sharpness

Let $A \Rightarrow M^{2n+1}$ ($n \ge 1$) be a closed hypersurface Lie algebroid of $b^m$-type ($m \ge 1$; Bischoff–del Pino–Witte `arXiv:2508.20241`, Def. 1.1–1.2) along a smooth hypersurface $Z$, and let $\alpha$ be an $A$-contact form. On a cut boundary component $E$, write the collar decomposition (`#11262` Eq. (15)):
$$
\rho(e) = -g\partial_x, \qquad \rho(V^H) = V + \theta_x(V)\partial_x, \qquad g = x^m\tilde g\ (\tilde g > 0), \qquad \theta_0 = 0, \qquad \alpha = \frac{u}{g}(-dx + \theta_x) + \beta_x.
$$
By `#11262` Eq. (18), $d_E\theta_x + \theta_x\wedge\dot\theta_x = g\Lambda_x$ and $d_E g + \dot g\theta_x = g b_x$. For $m \ge 2$, the linear term $\omega_1 := \dot\theta_0$ satisfies $d_E\omega_1 = 0$, defining the linear normal holonomy class $[\omega_1] \in H^1(E; \mathbb{R})$.

### Theorem 2 (Holonomy-Jet Order Threshold)

Suppose $[\omega_1] = 0 \in H^1(E; \mathbb{R})$. Then:
1. If $m \le 2n + 1$, the dividing set $\Gamma_E = \{u|_E = 0\}$ is **necessarily nonempty**, regardless of $H^1(E; \mathbb{R})$ and regardless of all higher normal holonomy classes. Consequently, by `#11262` Theorem 3, $q_E \ge Q_E > 0$ and uncountably many two-sided escaping (quasi-closed) trajectories exist at $E$.
2. For any $m \ge 2n + 2$, if $\Gamma_E = \emptyset$ then the closed 2-form $\hat\Lambda_0 := \tilde g\Lambda_0$ satisfies $[\hat\Lambda_0]^n \ne 0$ in $H^{2n}(E; \mathbb{R})$.
3. In dimension 3 ($n = 1$), the bound $m_{\min}(1) = 4$ is **sharp**: there exists an explicit $b^4$-type contact hypersurface algebroid on $T^3$ with a *single connected* critical torus $Z = \{z = 0\}$, $[\omega_1] = 0$, $\Gamma_E = \emptyset$, and $[\hat\Lambda_0] \ne 0$.

**Proof.**
Assume for contradiction that $\Gamma_E = \emptyset$. Replacing $\alpha$ by $-\alpha$ if necessary, $v := u|_E > 0$ everywhere on $E$, so $h_0 := v/\tilde g > 0$ everywhere on $E$.
- *Case $m = 1$:* Shifting the horizontal lift $V^H \mapsto V^H - \dot\theta_0(V) e$ cancels the $O(x)$ term in $\theta_x$, giving $\hat\Lambda_0 = 0$, $b_0 = d_E\ln\tilde g$, and $\Omega'_0/h_0^{n+1} = (d_E(\beta_0/h_0))^n$, which is exact; Stokes' theorem gives $\int_E \Omega'_0/h_0^{n+1} = 0$, contradicting positivity.
- *Case $m \ge 2$:* Since $[\omega_1] = 0$, write $\omega_1 = d_E F$ and replace $x$ by $x' = e^{-F}x$ (which preserves $g = (x')^m \tilde g'$ with $\tilde g' > 0$ and shifts $\theta_x$ to $\theta_x' = e^{-F}(\theta_x - x\,d_E F)$), achieving $\dot\theta_0 = 0$. Expand $\theta_x = \sum_{k=2}^m x^k \eta_k + O(x^{m+1})$. Since $\theta_x = O(x^2)$ and $\dot g = O(x^{m-1})$, the equation $d_E g + \dot g\theta_x = g b_x$ yields $b_0 = d_E\ln\tilde g$. In the normalized frame $e' = \tilde g^{-1} e$ (so $\rho(e') = -x^m\partial_x$ and $\alpha(e')|_E = h_0$), we have $d_A\alpha(e', V^H)|_E = -d_E h_0(V)$ and $d_A\alpha(V^H, W^H)|_E = d_E\beta_0(V, W) + h_0\hat\Lambda_0(V, W)$, where $\hat\Lambda_0 = \tilde g\Lambda_0$ is the $x^m$-coefficient of $d_E\theta_x + \theta_x\wedge\dot\theta_x$:
  $$
  \hat\Lambda_0 = d_E\eta_m + \Omega_{\mathrm{sum}}, \qquad \Omega_{\mathrm{sum}} := \sum_{\substack{p + q = m + 1\\ 2 \le p < q}} (q - p)\,\eta_p\wedge\eta_q.
  $$
  (Note that $d_E\theta_x + \theta_x\wedge\dot\theta_x = x^m\hat\Lambda_0 + O(x^{m+1})$ implies $d_E(\theta_x\wedge\dot\theta_x) = (-\theta_x\wedge\dot\theta_x + O(x^m))\wedge\dot\theta_x - \theta_x\wedge(-\theta_x\wedge\ddot\theta_x + O(x^{m-1})) = O(x^{m+1})$, so $d_E\hat\Lambda_0 = 0$ and hence $d_E\Omega_{\mathrm{sum}} = 0$.) Expanding the boundary contact volume $\Omega'_0$ in the normalized frame gives
  $$
  \frac{\Omega'_0}{h_0^{n+1}} = \left(d_E\!\left(\frac{\beta_0}{h_0}\right) + \hat\Lambda_0\right)^n = \left(d_E\!\left(\frac{\beta_0}{h_0} + \eta_m\right) + \Omega_{\mathrm{sum}}\right)^n
  $$
  (verified symbolically for $n = 1, m = 2, 3, 4$ and $n = 2, m = 4$ to exact residual `0` in `scripts/prove_theorem_2.py`). Since $d_E\Omega_{\mathrm{sum}} = 0$, every term containing a positive power of $d_E(\beta_0/h_0 + \eta_m)$ is exact, so Stokes' theorem yields
  $$
  \int_E \frac{\Omega'_0}{h_0^{n+1}} = \int_E \Omega_{\mathrm{sum}}^n.
  $$
  The left-hand side is strictly nonzero because $h_0 > 0$ and $\Omega'_0$ is a volume form of constant sign, proving $[\hat\Lambda_0]^n = [\Omega_{\mathrm{sum}}]^n \ne 0$ in $H^{2n}(E; \mathbb{R})$. Finally, $\Omega_{\mathrm{sum}}$ is a sum of exactly $\lfloor(m - 2)/2\rfloor$ decomposable 2-forms $\eta_p\wedge\eta_q$. Whenever $m \le 2n + 1$, we have $\lfloor(m - 2)/2\rfloor \le n - 1$, so $\Omega_{\mathrm{sum}}^n \equiv 0$ pointwise identically — a contradiction!
- *Sharpness at $n = 1, m = 4$:* On $T^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ with *single connected* critical torus $Z = \{z = 0\}$ (and similarly on $Z = \{z = 0\} \cup \{z = \pi\}$ using $g = \sin^4 z$, $a = \sin^2 z$, $b = \sin^3 z\cos z$), take
  $$
  g(z) = \sin^4(z/2), \qquad \theta = \sin^2(z/2)\,dy + \sin^2(z/2)\sin z\,d\varphi, \qquad \xi = \frac{dz - \theta}{g}, \qquad \alpha = \xi + 2\,dy.
  $$
  Direct computation (verified symbolically in `scripts/prove_theorem_2.py` and numerically in `cpp/crosscheck.cpp`) shows: (a) the module $\langle g\partial_z, \partial_y + \sin^2(z/2)\partial_z, \partial_\varphi + \sin^2(z/2)\sin z\,\partial_z\rangle$ is involutive (all brackets are smooth multiples of $e_0 = g\partial_z$), of exact $b^4$-type at $Z = \{z = 0\}$ (hence locally isomorphic to $\langle w^4\partial_w, \partial_y, \partial_\varphi\rangle$ by `arXiv:2508.20241` Prop. 1.4); (b) $\omega_1 = 0$ identically, while $\eta_2 = \tfrac{1}{4}\,dy$ and $\eta_3 = \tfrac{1}{4}\,d\varphi$ (so $\int_{T^2} \hat\Lambda_0 = \tfrac{\pi^2}{4} > 0$, exact value in `data/results_t2.json`); (c) $(\alpha\wedge d\alpha)(e_0, e_1, e_2) \equiv -1$ identically everywhere on $T^3$ with empty dividing set $\Gamma_Z = \emptyset$; and (d) the Reeb vector field is $R_\alpha = \frac{1 - \cos z}{2}\partial_y - \frac{\sin z}{2}\partial_\varphi$, with $\dot z \equiv 0$ identically and $Y \equiv 0$ on $Z$. (In particular, $\dot z \equiv 0$ shows that the $\hat\Lambda_0 = 0$ condition in Theorem 3 cannot be dropped at $m \ge 4$ even when $h_0$ is constant!) $\square$

*(Remark on $n = 2, m = 6$:* At $n = 2, m = 6$, the lower-order compatibility equations $d_E\eta_4 + \eta_2\wedge\eta_3 = 0$, $d_E\eta_5 + 2\eta_2\wedge\eta_4 = 0$ match the Chevalley–Eilenberg relations of the 4-dimensional filiform Lie algebra with $de^1 = de^2 = 0$, $de^3 = -e^1\wedge e^2$, $de^4 = -2e^1\wedge e^3$, on which $\Omega_{\mathrm{sum}} = 3e^1\wedge e^4 + e^2\wedge e^3$ has $\Omega_{\mathrm{sum}}^2 = 6\,e^1\wedge e^2\wedge e^3\wedge e^4 \ne 0$. Constructing a global closed contact 5-manifold over this compact nilmanifold is left open.)

---

## 3. Theorem 3 — Lichnerowicz–Novikov Cohomological Obstruction and Center-Trapping Theorem

Suppose $A \Rightarrow M^{2n+1}$ ($n \ge 1$) is a closed hypersurface Lie algebroid of $b^m$-type ($m \ge 2$) along $Z$, and $E$ is a cut boundary component with $\Gamma_E = \emptyset$ (so $v > 0$, $h_0 = v/\tilde g > 0$) and $\hat\Lambda_0 = 0$ (automatic for $m = 2, 3$ and for all pure linear-holonomy collars $\theta_x = x\omega_1$ of any $m \ge 2$).

### Theorem 3a (Lichnerowicz–Novikov Obstruction and Boundary Area Preservation)

Set $\gamma := \beta_0 / h_0$. In dimension 3 ($n = 1$), writing $\mu_E := \Omega'_0 / h_0^2$ for the Lichnerowicz top form and $\nu_E := \Omega'_0 / h_0 = \Omega_0 / v = h_0 \mu_E$ for the rescaled boundary area form,
$$
\mu_E = d_E\gamma + (m - 1)\omega_1\wedge\gamma, \qquad \iota_Y \nu_E = -(m - 1)\omega_1 + d_E\ln h_0, \qquad \mathcal{L}_Y \nu_E = 0.
$$
Hence $[\omega_1] \ne 0 \in H^1(E; \mathbb{R})$ (so $E \not\cong S^2$ and $b_1(E) \ge 1$), and $Y$ preserves the smooth area form $\nu_E$. More generally, in any odd dimension $2n+1 \ge 3$ ($n \ge 1$), the twisted top form $d_E\gamma + (m-1)\omega_1\wedge\gamma$ appears in $\Omega'_0$, forcing $[\omega_1] \ne 0 \in H^1(E; \mathbb{R})$ (verified symbolically for $n = 1$, $m = 2,3,4,5$ and $n = 2$, $m = 2,3,4$ in `scripts/prove_theorem_3.py`).

**Proof.** In the collar frame $(e = -g\partial_x, V^H = V + x\omega_1(V)\partial_x)$, $d_A\alpha(e, V^H)|_E = -d_E v(V) + v\bigl(d_E\ln\tilde g(V) + (m - 1)\omega_1(V)\bigr)$ and $d_A\alpha(V^H, W^H)|_E = d_E\beta_0(V, W)$. Expanding $\Omega'_0 = \Omega_0/\tilde g$ for $n = 1$ gives $\mu_E = \Omega'_0/h_0^2 = \Omega_0/(v h_0) = d_E\gamma + (m - 1)\omega_1\wedge\gamma$ (exact SymPy residual `0` for $m = 2,3,4,5$). If $[\omega_1] = 0$, Theorem 2 already rules out $\Gamma_E = \emptyset$ when $\hat\Lambda_0 = 0$. Solving $\alpha(R)|_E = 1$ and $\iota_R d_A\alpha|_E = 0$ yields $\iota_Y\nu_E = -(m - 1)\omega_1 + d_E\ln h_0$ for $\nu_E = \Omega'_0/h_0 = \Omega_0/v$, whose exterior derivative vanishes identically since $d_E\omega_1 = 0$, giving $\mathcal{L}_Y\nu_E = d_E(\iota_Y\nu_E) = 0$. In $n = 2$, writing $\omega_1\wedge\gamma$ as a 2-form yields $\Omega'_0/h_0^3 = \Omega_0/(\tilde g\,h_0^3) = \mathrm{Pf}(d_E\gamma + (m-1)\omega_1\wedge\gamma)$, and since $(\omega_1\wedge\gamma)^2 = 0$, Stokes' theorem gives $\int_E \mathrm{Pf}(d_E\gamma + (m-1)\omega_1\wedge\gamma) = (m-1)\int_E \omega_1\wedge\gamma\wedge d_E\gamma \ne 0$. $\square$

### Theorem 3b (Center-Trapping Theorem, all $n \ge 1$, all $m \ge 2$)

Suppose $E$ has a pure linear-holonomy collar $\theta_x = x\omega_1$ (so $d_E\theta_x + \theta_x\wedge\dot\theta_x \equiv 0$, $m \ge 2$, $\Gamma_E = \emptyset$, $h_0 > 0$). Let $p \in E$ be a **strict local extremum** (maximum or minimum) of the locally defined positive function $u_w(0, y) := h_0(y)\,e^{-(m-1)F(y)}$, where $\omega_1 = d_E F$ on a small ball $B_\delta \ni p$. Then there exists a nonempty $(2n+1)$-dimensional open set $\mathcal{U} \subset M \setminus Z$ such that every trajectory starting in $\mathcal{U}$ escapes to $E$ in forward time (with $w(t) \sim ((m-1)t/u_w(0,p))^{-1/(m-1)} \to 0$). By Poincaré's wandering-set lemma (applicable to infinite $\mu(X)$ via compact finite-volume exhaustions $K_j$, `#11262` §2), $\mu$-almost every trajectory in $\mathcal{U}$ also escapes to $Z$ in backward time — yielding a positive-measure (uncountable) family of **quasi-closed orbits**.

**Proof.** On $B_\delta$, set $w := x\,e^{-F(y)}$. Then $V^H w = (V + x\,d_E F(V)\partial_x)(x e^{-F}) = 0$ identically, $e = -x^m\partial_x = -w^m e^{(m-1)F}\partial_w$, and
$$
\alpha = u_w(w, y)\,\frac{-dw}{w^m} + \beta_w(w, y), \qquad u_w(0, y) = h_0(y)\,e^{-(m-1)F(y)} > 0.
$$
Because $d_E u_w(0, p) = 0$, the local end identity $\iota_Y\Omega_w = n\,d_E u_w\wedge D_w^{n-1}$ gives $Y(p) = 0$, and $a_w\Omega_w = D_w^n$ gives $a_w(0, p) = 1/u_w(0, p) > 0$. Moreover, $R(u_w) = O(w^m)$ holds exactly on $[0, w_0] \times B_\delta$ (`#11262` Eq. (5)). Shrinking $B_\delta$ and $w_0$ so that $a_w \ge \frac{1}{2}a_w(0, p) > 0$ and $|R(u_w)| \le C w^m$, we obtain $\dot w = -a_w w^m \le -\frac{1}{2}a_w(0, p) w^m$ and hence
$$
|u_w(w(t), y(t)) - u_w(w(0), y(0))| \le \frac{2C}{a_w(0, p)}\,w(0)
$$
until any first exit from $[0, w_0] \times B_\delta$. Since $p$ is a strict local extremum of $u_w(0, \cdot)$, choosing $w(0)$ sufficiently small isolates a connected component of $\{|u_w(0, \cdot) - u_w(0, p)| < \rho\}$ compactly inside $B_\delta$, forbidding exit through $\partial B_\delta$ or $w = w_0$. Thus $w(t) \to 0$ as $t \to +\infty$ on an open set $\mathcal{U} \subset (0, w_0) \times B_\delta$. Finally, for each compact $K_j \subset X$ ($\mu(K_j) < \infty$), the set of points visiting $K_j$ finitely often as $t \to +\infty$ and infinitely often as $t \to -\infty$ is $\mu$-null (`#11262` §2). Taking the countable union over $j$ shows $\mu$-a.e. point of $\mathcal{U}$ has $\alpha(\gamma) \subset Z$ as well, hence is quasi-closed. $\square$

`scripts/prove_theorem_3.py` and `cpp/crosscheck.cpp` verify this quantitatively on the explicit collar model $m = 2$, $F = (y_1^2 + y_2^2)/2$, $\beta = \frac{1}{2}(y_1 dy_2 - y_2 dy_1) + x y_1^2 dy_1$ (nonzero $O(w^2)$ drift in $u_w$!), confirming $w(t) \to 0$ at $s(t)/t \to 1$ and $\max|u_w(t) - u_w(0)|$ strictly inside the analytic bound.

---

## 4. Theorem 4 — Connected Single-Component Critical Torus Counterexample in Dimension 3 (all even $m \ge 2$)

In `#11262` §8, Theorem 4 gave connected separating $Z$ counterexamples for $n \ge 2, m \ge 2$, while noting that its dimension-3 reduction on $T^3$ retained *two* disjoint critical tori. We close the dimension-3 connectedness gap for every even $m \ge 2$.

### Theorem 4 (Connected $Z \cong T^2$ Counterexample on $T^3$, all even $m \ge 2$)

Let $M^3 = T^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$ with angles $(y, \varphi, z)$, let $m \ge 2$ be any **even** integer, and fix any irrational $\lambda \in \mathbb{R}\setminus\mathbb{Q}$ (explicitly $\lambda = \sqrt{2}$). Let $Z = \{z = 0\} \cong T^2$ (a **single connected** critical torus), and set
$$
g(z) = \sin^m(z/2), \qquad h(z) = \sin z, \qquad \theta = d\varphi + \lambda\,dy, \qquad \xi = \frac{dz - h(z)\theta}{g(z)}, \qquad \alpha = dy + \xi.
$$
Equip $T^3$ with the rank-3 vector-field module $\mathcal{V} = \langle e_1, e_2, e_3\rangle$ generated by
$$
e_1 = g(z)\partial_z, \qquad e_2 = \partial_y + \lambda h(z)\partial_z, \qquad e_3 = \partial_\varphi + h(z)\partial_z.
$$
Then:
1. *Global smoothness & $b^m$-type hypersurface Lie algebroid:* Because $m$ is even, $g(z + 2\pi) = (-\sin(z/2))^m = g(z)$ is smooth, $2\pi$-periodic, strictly positive on $T^3 \setminus Z$, and vanishes to exact order $m$ at $Z = \{z = 0\}$ ($g(z)/z^m \to 2^{-m}$). The anchor determinant in the coordinate frame is $g(z)$, so $\rho$ is an isomorphism off $Z$ and has image $TZ$ (corank 1) on $Z$. Direct bracket calculation gives $[e_2, e_3] = 0$, $[e_1, e_3] = -c(z) e_1$, and $[e_1, e_2] = -\lambda c(z) e_1$, where $c(z) = (m - 2)\cos^2(z/2) + 1$, confirming involutivity. Locally near $z = 0$, with $f = \varphi + \lambda y$ and $\Phi_\tau$ the flow of $h(z)\partial_z$, the coordinate $w = \Phi_{-f}(z)$ satisfies $e_2 w = e_3 w = 0$ and $e_1 = (e^{(m-1)f}/2^m)(1 + O(w))w^m\partial_w$, confirming the local $b^m$ normal form.
2. *Nontrivial linear normal holonomy:* Since $h'(0) = 1$, linear normal transport around the $\varphi$- and $y$-circles multiplies by $e^{2\pi} \ne 1$ and $e^{2\pi\lambda} \ne 1$ respectively, obstructing any global Scott $b^m$-jet.
3. *Contactness & empty dividing set:* In the dual coframe $(dy, \xi, d\varphi)$, $\alpha = (1, 1, 0)$ (so $\Gamma_Z = \emptyset$), $d\alpha = d\xi = c(z)\,\xi\wedge\theta$, and
   $$
   (\alpha\wedge d\alpha)(e_2, e_1, e_3) = c(z) = (m - 2)\cos^2(z/2) + 1 \ge 1 > 0
   $$
   everywhere on $T^3$, including on $Z$ (where $c(0) = m - 1$).
4. *Zero quasi-closed orbits:* The unique Reeb section is $R_\alpha = e_2 - \lambda e_3 = \partial_y - \lambda\partial_\varphi$, satisfying $\alpha(R_\alpha) = 1$ and $\iota_{R_\alpha} d\alpha = 0$. Every regular trajectory remains on a torus $z = z_0 \in (0, 2\pi)$ with irrational slope $-\lambda$, so it is neither periodic nor asymptotic to $Z$. $\square$

*(Remark on odd $m$:* For a single connected two-sided non-separating torus $Z = \{z = 0\} \subset T^3$, any globally defined function $g > 0$ on $T^3 \setminus Z$ approaches $Z$ with the *same* sign from both sides ($z \to 0^+$ and $z \to 2\pi^-$), so its vanishing order along $Z$ must be even. Thus extending Theorem 4 to odd $m \ge 3$ with connected $Z$ in dimension 3 requires either a separating $Z$ or a nontrivial normal-bundle twist; this remains open.)

---

## 5. Honest Scope and Open Problems

This work establishes a **partial result** on PC-1587:
- The higher-dimensional smooth Weinstein conjecture ($Z = \emptyset$, $\dim M = 2n+1 \ge 5$, PC-1592) remains **open**.
- Closing the gap between $\frac{1}{2}\|\sigma_E\|_{\mathrm{TV}}$ and $q_E$ in dimension $2n+1 \ge 5$ (Theorem 1c) for non-ergodic boundary level sets remains **open**.
- Constructing closed $b^{2n+2}$-type contact hypersurface algebroids with $[\omega_1] = 0$ and $\Gamma_E = \emptyset$ for $n \ge 2$ (e.g., $n = 2, m = 6$ over the 4D filiform nilmanifold) remains **open**.
- Extending Theorem 4 to connected $Z$ with *odd* $m \ge 3$ in dimension 3 (or determining whether $Z = \Sigma_g$, $g \ge 2$, with $\Gamma_E = \emptyset$ and pure-saddle Morse $\omega_1$ admits an aperiodic $b^m$-type contact algebroid) remains **open**.
- All finite numerical checks (SymPy, 80-dps `python-flint` Arb / `mpmath`, and ISO C++17) verify exact algebraic identities, certified quadratures, and explicit model instances; they are not formal proof-assistant (Lean/Coq) derivations.
