# Rigorous Computer-Assisted Proof of $L_{\gamma,2} > \max\{L^{(1)}_{\gamma,2}, L^{\mathrm{cl}}_{\gamma,2}\}$ on $[1.148, 1.165417]$

**Problem:** PC-002824 — *Sharp planar Lieb–Thirring constants for moment exponents $1 < \gamma < 3/2$*
**Claim type:** Partial result (improvement of the published/accepted certified interval of strict multi-body separation; does not determine the exact sharp values of $L_{\gamma,2}$ or settle whether $L_{\gamma,2} = L^{\mathrm{cl}}_{\gamma,2}$ on $(1.165417, 3/2)$).

---

## 1. Statement of the Main Theorem

For $1 < \gamma < 3/2$ and nonnegative $V \in L^{\gamma+1}(\mathbb{R}^2)$, let $\{-\varepsilon_j\}$ be the negative eigenvalues of $-\Delta - V$ on $L^2(\mathbb{R}^2)$ counted with multiplicity, and let
$$L_{\gamma,2} := \sup_{\substack{V \ge 0 \\ 0 < \int_{\mathbb{R}^2} V^{\gamma+1} < \infty}} \frac{\sum_j \varepsilon_j^\gamma}{\int_{\mathbb{R}^2} V(x)^{\gamma+1}\,dx}, \qquad L^{(1)}_{\gamma,2} := \sup_{\substack{V \ge 0 \\ 0 < \int_{\mathbb{R}^2} V^{\gamma+1} < \infty}} \frac{(-\lambda_1(-\Delta - V))_+^\gamma}{\int_{\mathbb{R}^2} V(x)^{\gamma+1}\,dx}, \qquad L^{\mathrm{cl}}_{\gamma,2} := \frac{1}{4\pi(\gamma+1)}.$$

**Theorem 1.** *Let $\gamma \in [1.148, 1.165417]$. Then*
$$L_{\gamma,2} > \max\!\bigl\{L^{(1)}_{\gamma,2},\; L^{\mathrm{cl}}_{\gamma,2}\bigr\}.$$
*More precisely, using eight explicit rational $D_6$-symmetric triangular-lattice trigonometric potentials (`witnesses.json`) and fully rigorous `python-flint` (`arb`) ball arithmetic (`verify.py`):*
1. *For every $\gamma \in [1.148, 1.165417]$, $L_{\gamma,2} > L^{(1)}_{\gamma,2}$, with certified global minimum $\log(L_{\gamma,2}/L^{(1)}_{\gamma,2}) \ge 0.000000223639$ and quantitative margins at every subinterval midpoint (Table 1 below).*
2. *For every $\gamma \in [1.148, 1.165417]$, $L_{\gamma,2} > L^{\mathrm{cl}}_{\gamma,2}$ directly, with certified global minimum $\log(L_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2}) \ge 0.000000031562$. In particular, at $\gamma = 1.1654$ ($m_{\mathrm{sub}} = 6$), $L_{1.1654,2} / L^{\mathrm{cl}}_{1.1654,2} \ge 1.0000056893$ while $L^{(1)}_{1.1654,2} / L^{\mathrm{cl}}_{1.1654,2} \le 0.9999915775$.*
3. *At $\gamma = 1.165379$ and $\gamma = 1.165417$, $L^{(1)}_{\gamma,2} / L^{\mathrm{cl}}_{\gamma,2} \le 0.99999967620 < 1$ and $\le 0.99998503063 < 1$, respectively. Since $\gamma \mapsto \log(L^{(1)}_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2})$ is convex (Lemma 1), it follows that $L^{(1)}_{\gamma,2} < L^{\mathrm{cl}}_{\gamma,2} < L_{\gamma,2}$ for every $\gamma \in [1.165379, 1.165417]$. (For every $\gamma \in [1.148, 1.165417]$, items 1 and 2 establish $L_{\gamma,2} > \max\{L^{(1)}_{\gamma,2}, L^{\mathrm{cl}}_{\gamma,2}\}$ directly without requiring any lower bound on $L^{(1)}_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2}$.)*

The certified interval width is $1.165417 - 1.148 = 0.017417$, which is:
- **$458\times$ wider** than the reviewed extension $[1.165379, 1.165417]$ (width $3.8 \times 10^{-5}$) in community review issue `#2683` of `#776`;
- **$5{,}805\times$ wider** than the accepted interval $[1.165400, 1.165403]$ (width $3 \times 10^{-6}$) in issue `#776` (submitted to PC-3299);
- the first rigorous computer-assisted proof giving explicit quantitative lower bounds on $L_{\gamma,2} / L^{(1)}_{\gamma,2} - 1$ inside the sub-critical regime $\gamma < \gamma_{1\cap\mathrm{sc}}(2) \approx 1.165378$ (where Frank–Gontier–Lewin, `arXiv:2109.05984v2`, Theorem 4 proves strict separation qualitatively without explicit margin, and `arXiv:2010.02981v2` reports only a floating-point simulation at $\gamma = 1.165300$).

---

## 2. Prior Issues and Literature Checked

**Physics Commons issues checked (all states):**
- No prior submissions or accepted entries exist for `PC-2824` / `PC-002824`.
- Related Lieb–Thirring issues checked: `#776` (PC-3299, accepted: exact rational proof of $L^{(1)}_{\gamma,2} < L^{\mathrm{cl}}_{\gamma,2} < L_{\gamma,2}$ on $[1.165400, 1.165403]$ with $L_{1.1654,2} > 1.00000633\,L^{\mathrm{cl}}_{1.1654,2}$), `#2683` (open community review confirming `#776` and extending the same potential to $[1.165379, 1.165417]$ with $L_{1.1654,2} > 1.00000656\,L^{\mathrm{cl}}_{1.1654,2}$), `#3854` (PC-2810, positive-density LT for $\gamma \ge 3/2$), `#804` (PC-579, 3D $\gamma=1$ upper bound), and `#2805` (PC-002809, fractional LT).
- Unlike `#776` and `#2683`, which operate solely above $\gamma_{1\cap\mathrm{sc}}(2)$, the present proof introduces eight new $D_6$-symmetric potentials, a self-contained Hölder concavity bound on $\log C_{\mathrm{GN}}(1/\gamma)$, a self-contained piecewise-linear $k\cdot p$ Rayleigh–Ritz verifier on the $1/12$ irreducible Brillouin zone, a grouped 10-mode analytic-strip positivity certificate, and a tangent-linearized strict-concavity reduction covering $[1.148, 1.165417]$.

**Sources opened and cited:**
1. R. L. Frank, D. Gontier, and M. Lewin, *The periodic Lieb–Thirring inequality*, `arXiv:2010.02981v2` (2020) — Eq. `(eq:LT_sc)`, Eq. `(eq:trace_unit_vol)`, Theorem 1.1 (`thm:LT_periodic`), and Section 3 Table 1 (numerical triangular-lattice critical value $1.165417$).
2. R. L. Frank, D. Gontier, and M. Lewin, *Optimizers for the finite-rank Lieb–Thirring inequality*, `arXiv:2109.05984v2` (2021) — Section 1 (paragraph following Eq. (5), `eq:GNS`, optimizer characterization for $N=1$), Corollary 2 (`cor:existence`), Theorem 3 (`thm:equation`), and Theorem 4 (`thm:existence`: qualitative strict increase $L^{(2N)}_{\gamma,2} > L^{(N)}_{\gamma,2}$ for $\gamma > \max(0, 2-d/2) = 1$).
3. R. L. Frank, *The Lieb–Thirring inequalities: Recent results and open problems*, `arXiv:2007.09326v1` (2020) — background and known bounds.
4. L. Read and M. R. Schulz, *The sharp one-dimensional Lieb–Thirring inequality for the sum of eigenvalues*, `arXiv:2609.10478v2` (2026) — Theorem 2 ($L_{1,d} \le \frac{2}{\sqrt{3}} L^{\mathrm{cl}}_{1,d}$, carried to $1 < \gamma < 3/2$ by Aizenman–Lieb monotonicity).
5. M. Baur, *On the blow-up of the one-particle Lieb–Thirring constant in dimension two*, `arXiv:2611.21347v1` (2026) — context on the 2D radial ground-state equation.
6. M. K. Kwong, *Uniqueness of positive solutions of $\Delta u - u + u^p = 0$ in $\mathbb{R}^n$*, Arch. Ration. Mech. Anal. **105**, 243–266 (1989), DOI: `10.1007/BF00251502` — Theorem 1 (uniqueness of the positive radial vanishing solution $Q_\gamma$).
7. L. N. Trefethen and J. A. C. Weideman, *The exponentially convergent trapezoidal rule*, SIAM Rev. **56**(3), 385–458 (2014), DOI: `10.1137/130932132` — periodic analytic-strip quadrature error bound.

---

## 3. Complete Mathematical Proof

### Lemma 1 (2D Gagliardo–Nirenberg Formula and Hölder Log-Concavity)
*For $\gamma > 0$, set $s := 1/\gamma$, $p := 1 + 2s$, $b := p + 1 = 2 + 2s$, and define*
$$C_{\mathrm{GN}}(\gamma) := \inf_{u \in H^1(\mathbb{R}^2)\setminus\{0\}} \frac{\|\nabla u\|_2^{2s}\,\|u\|_2^2}{\int_{\mathbb{R}^2} |u(x)|^b\,dx}.$$
*Then:*
1. *$L^{(1)}_{\gamma,2} = \frac{\gamma^\gamma}{(\gamma+1)^{\gamma+1}}\, C_{\mathrm{GN}}(\gamma)^{-\gamma}$.*
2. *If $Q_\gamma$ is the unique positive radial vanishing solution of $-\Delta Q + Q = Q^p$ in $\mathbb{R}^2$ (Kwong 1989, Theorem 1) and $I(\gamma) := \int_0^\infty r\,Q_\gamma(r)^b\,dr$, then*
   $$C_{\mathrm{GN}}(\gamma) = \frac{\gamma}{(\gamma+1)^{1+1/\gamma}}\bigl(2\pi I(\gamma)\bigr)^{1/\gamma}, \qquad \frac{L^{(1)}_{\gamma,2}}{L^{\mathrm{cl}}_{\gamma,2}} = \frac{2(\gamma+1)}{I(\gamma)}.$$
3. *For any $0 < \gamma_- \le \gamma \le \gamma_+$ with $\theta \in [0, 1]$ defined by $\frac{1}{\gamma} = \frac{1-\theta}{\gamma_-} + \frac{\theta}{\gamma_+}$,*
   $$\log C_{\mathrm{GN}}(\gamma) \ge (1-\theta)\log C_{\mathrm{GN}}(\gamma_-) + \theta \log C_{\mathrm{GN}}(\gamma_+).$$

*Proof.*
(1) Take any nonnegative $V \in L^{\gamma+1}(\mathbb{R}^2)$ with $-\lambda_1(-\Delta - V) > 0$. The quotient $(-\lambda_1(-\Delta - V))^\gamma / \int_{\mathbb{R}^2} V^{\gamma+1}$ is invariant under the scaling $V(x) \mapsto t^2 V(tx)$, so we may assume $\lambda_1(-\Delta - V) = -1$. For any $u \in H^1(\mathbb{R}^2)\setminus\{0\}$ with $\|u\|_2 = 1$, the variational principle and Hölder's inequality (with conjugate exponents $\gamma + 1$ and $\frac{\gamma+1}{\gamma} = \frac{b}{2}$) give
$$\|\nabla u\|_2^2 + \|u\|_2^2 \le \|V\|_{\gamma+1}\,\|u\|_b^2$$
for the ground state $u$ of $-\Delta - V$. For any $u \in H^1(\mathbb{R}^2)\setminus\{0\}$ and $\lambda > 0$, set $u_\lambda(x) := u(\lambda x)$; writing $A := \|\nabla u\|_2^2$, $B := \|u\|_2^2$, and $\beta := 4/b = 2\gamma/(\gamma+1) \in (0, 2)$, we have $\|\nabla u_\lambda\|_2^2 = A$, $\|u_\lambda\|_2^2 = \lambda^{-2} B$, and $\|u_\lambda\|_b^2 = \lambda^{-\beta}\|u\|_b^2$. Minimizing
$$\frac{\|\nabla u_\lambda\|_2^2 + \|u_\lambda\|_2^2}{\|u_\lambda\|_b^2} = \frac{\lambda^\beta A + \lambda^{\beta - 2} B}{\|u\|_b^2}$$
over $\lambda > 0$ gives the unique minimizer $\lambda_*^2 = \frac{2-\beta}{\beta}\frac{B}{A} = \frac{1}{\gamma}\frac{B}{A}$, with minimum value
$$\frac{2}{2-\beta}\,\lambda_*^\beta A = (\gamma+1)\gamma^{-\gamma/(\gamma+1)} \frac{A^{1/(\gamma+1)} B^{\gamma/(\gamma+1)}}{\|u\|_b^2}.$$
Hence
$$\|V\|_{\gamma+1} \ge (\gamma+1)\gamma^{-\gamma/(\gamma+1)} \left(\frac{A^s B}{\|u\|_b^b}\right)^{\gamma/(\gamma+1)} \ge (\gamma+1)\gamma^{-\gamma/(\gamma+1)}\,C_{\mathrm{GN}}(\gamma)^{\gamma/(\gamma+1)}.$$
Raising both sides to the power $\gamma + 1$ yields $\int_{\mathbb{R}^2} V^{\gamma+1} \ge \frac{(\gamma+1)^{\gamma+1}}{\gamma^\gamma} C_{\mathrm{GN}}(\gamma)^\gamma$, so $L^{(1)}_{\gamma,2} \le \frac{\gamma^\gamma}{(\gamma+1)^{\gamma+1}} C_{\mathrm{GN}}(\gamma)^{-\gamma}$ (equality is proved in (2)).

(2) First we show that $C_{\mathrm{GN}}(\gamma) \in (0, \infty)$ is attained and that, after rescaling, the unique positive radial vanishing solution $Q_\gamma$ of $-\Delta Q + Q = Q^p$ attains it (this also agrees with the $N=1$ optimizer characterization in Frank–Gontier–Lewin, `arXiv:2109.05984v2`, Section 1 following Eq. (5), `eq:GNS`, together with Corollary 2 and Theorem 3).

*Positivity of $C_{\mathrm{GN}}(\gamma)$:* For any $u \in C_c^\infty(\mathbb{R}^2, \mathbb{C})$ and integer $m \ge 2$, $|\partial_1(|u|^m)| \le m |u|^{m-1} |\partial_1 u|$ pointwise; averaging $|u(x_1, x_2)|^m = \int_{-\infty}^{x_1} \partial_1(|u|^m)\,dt$ and $|u(x_1, x_2)|^m = -\int_{x_1}^\infty \partial_1(|u|^m)\,dt$ yields $|u(x_1, x_2)|^m \le \frac{m}{2}\int_{\mathbb{R}} |u(t, x_2)|^{m-1}|\partial_1 u(t, x_2)|\,dt$, and symmetrically in $x_2$. Integrating the product over $\mathbb{R}^2$ and applying Cauchy–Schwarz and AM–GM gives $\|u\|_{2m}^{2m} \le \frac{m^2}{4}\|u\|_{2m-2}^{2m-2}\|\partial_1 u\|_2\|\partial_2 u\|_2 \le \frac{m^2}{8}\|u\|_{2m-2}^{2m-2}\|\nabla u\|_2^2$. By induction, $\|u\|_{2k}^{2k} \le \frac{(k!)^2}{8^{k-1}}\|u\|_2^2\|\nabla u\|_2^{2(k-1)}$ for every integer $k \ge 2$. Choosing an integer $k > b/2$ and applying Hölder's inequality with $\eta = \frac{b-2}{2k-2} = \frac{s}{k-1} \in (0, 1)$ gives
$$\int_{\mathbb{R}^2} |u|^b \le \left(\int_{\mathbb{R}^2} |u|^2\right)^{1-\eta}\left(\int_{\mathbb{R}^2} |u|^{2k}\right)^\eta \le \left(\frac{(k!)^2}{8^{k-1}}\right)^\eta \|u\|_2^2\,\|\nabla u\|_2^{2s},$$
which extends to all $u \in H^1(\mathbb{R}^2)$ by density of $C_c^\infty(\mathbb{R}^2)$ (and Fatou's lemma), proving $C_{\mathrm{GN}}(\gamma) > 0$ and the continuous embedding $H^1(\mathbb{R}^2) \hookrightarrow L^q(\mathbb{R}^2)$ for all $q \in [2, \infty)$.

*Attainment and identification with $Q_\gamma$:* Write $\mathcal{Q}(u) := \|\nabla u\|_2^{2s}\|u\|_2^2 / \|u\|_b^b$, and let $(u_n) \subset H^1(\mathbb{R}^2)\setminus\{0\}$ be a minimizing sequence with $\mathcal{Q}(u_n) \to C_{\mathrm{GN}}(\gamma)$. Replacing each $u_n$ by its Schwarz symmetric decreasing rearrangement $u_n^* \ge 0$ preserves $\|u_n^*\|_2 = \|u_n\|_2$ and $\|u_n^*\|_b = \|u_n\|_b$ and does not increase $\|\nabla u_n^*\|_2$ (Pólya–Szegő inequality), so we may take $u_n \ge 0$ radial and nonincreasing. Note that $\mathcal{Q}$ is invariant under both $u \mapsto \alpha u$ ($\alpha > 0$) and $u \mapsto u(\lambda\cdot)$ ($\lambda > 0$): under $u_\lambda(x) = u(\lambda x)$, $\|\nabla u_\lambda\|_2^2 = \|\nabla u\|_2^2$, $\|u_\lambda\|_2^2 = \lambda^{-2}\|u\|_2^2$, and $\|u_\lambda\|_b^b = \lambda^{-2}\|u\|_b^b$. Since $\|\nabla u_n\|_2 > 0$ (no nonzero constant lies in $L^2(\mathbb{R}^2)$), setting $\lambda_n = \|u_n\|_2/\|\nabla u_n\|_2$ and then dividing by $\|u_n\|_2$ normalizes $\|u_n\|_2 = \|\nabla u_n\|_2 = 1$ for every $n$, with $\|u_n\|_b^b = \mathcal{Q}(u_n)^{-1} \to C_{\mathrm{GN}}(\gamma)^{-1} \in (0, \infty)$.

Because $(u_n)$ is bounded in $H^1(\mathbb{R}^2)$, by reflexivity, Rellich–Kondrachov compactness on balls ($H^1(B_R) \hookrightarrow\hookrightarrow L^b(B_R)$ in 2D for all $b < \infty$), and a diagonal extraction over $R \in \mathbb{N}$, a subsequence satisfies $u_n \rightharpoonup u$ weakly in $H^1(\mathbb{R}^2)$, strongly in $L^b(B_R)$ for every $R > 0$, and pointwise a.e., where $u \ge 0$ is radial and nonincreasing. For every $r > 0$, monotonicity gives $1 = \|u_n\|_2^2 \ge \int_{B_r} u_n^2\,dx \ge \pi r^2 u_n(r)^2$, hence $0 \le u_n(x) \le (\sqrt{\pi}\,R)^{-1}$ for $|x| \ge R$. Since $b > 2$,
$$\int_{|x| \ge R} u_n(x)^b\,dx \le (\sqrt{\pi}\,R)^{-(b-2)} \int_{|x| \ge R} u_n(x)^2\,dx \le (\sqrt{\pi}\,R)^{-(b-2)},$$
and Fatou's lemma yields the same tail bound for $u$. Thus $\bigl|\int_{\mathbb{R}^2} u_n^b - \int_{\mathbb{R}^2} u^b\bigr| \le \bigl|\int_{B_R}(u_n^b - u^b)\bigr| + 2(\sqrt{\pi}\,R)^{-(b-2)}$; letting $n \to \infty$ and then $R \to \infty$ yields $\|u\|_b^b = C_{\mathrm{GN}}(\gamma)^{-1} > 0$, so $u \not\equiv 0$. By weak lower semicontinuity, $\|\nabla u\|_2 \le 1$ and $\|u\|_2 \le 1$, so
$$C_{\mathrm{GN}}(\gamma) \le \frac{\|\nabla u\|_2^{2s}\,\|u\|_2^2}{\|u\|_b^b} \le \frac{1}{\|u\|_b^b} = C_{\mathrm{GN}}(\gamma).$$
Hence all inequalities are equalities: $u$ attains $C_{\mathrm{GN}}(\gamma)$ with $\|\nabla u\|_2 = \|u\|_2 = 1$ and $\|u\|_b^b = C_{\mathrm{GN}}(\gamma)^{-1}$.

For any $\varphi \in C_c^\infty(\mathbb{R}^2)$, since $b > 2$ and $u, \varphi \in L^b(\mathbb{R}^2)$, differentiating $\log\mathcal{Q}(u + t\varphi)$ at $t = 0$ (justified by dominated convergence via Hölder's inequality) gives the weak Euler–Lagrange equation
$$s \int_{\mathbb{R}^2} \nabla u \cdot \nabla \varphi + \int_{\mathbb{R}^2} u \varphi = \frac{b}{2} C_{\mathrm{GN}}(\gamma) \int_{\mathbb{R}^2} u^p \varphi.$$
Define $Q(x) := \kappa\,u(\sqrt{s}\,x)$ with $\kappa := \bigl(\frac{b}{2} C_{\mathrm{GN}}(\gamma)\bigr)^{1/(p-1)} > 0$. Then $Q \in H^1(\mathbb{R}^2)$ is nonnegative, radial, nonincreasing, not identically zero, satisfies $\mathcal{Q}(Q) = \mathcal{Q}(u) = C_{\mathrm{GN}}(\gamma)$ by scale invariance, and weakly solves $-\Delta Q + Q = Q^p$ in $\mathbb{R}^2$. Since $Q \in H^1(\mathbb{R}^2) \hookrightarrow L^{2p}(\mathbb{R}^2)$, we have $Q^p \in L^2(\mathbb{R}^2)$, so $(1 + |\xi|^2)\hat{Q} = \widehat{Q^p} \in L^2(\mathbb{R}^2)$ and hence $Q \in H^2(\mathbb{R}^2)$. For any $\alpha \in (0, 1)$, $(1 + |\xi|^2)^{-2}(1 + |\xi|^{2\alpha}) \in L^1(\mathbb{R}^2)$, so Cauchy–Schwarz gives $(1 + |\xi|^\alpha)\hat{Q} \in L^1(\mathbb{R}^2)$; by Fourier inversion and the Riemann–Lebesgue lemma, $Q \in C_0(\mathbb{R}^2) \cap C^{0,\alpha}(\mathbb{R}^2)$ is bounded, continuous, and vanishes as $|x| \to \infty$. Since $p = 1 + 2/\gamma > 1$, $t \mapsto t^p$ is $C^1$ (hence locally Lipschitz on $[0, \|Q\|_\infty]$), giving $Q^p \in C^{0,\alpha}_{\mathrm{loc}}(\mathbb{R}^2)$, so interior Schauder regularity implies $Q \in C^{2,\alpha}_{\mathrm{loc}}(\mathbb{R}^2)$. As $(\Delta - 1)(-Q) = Q^p \ge 0$ with $-Q \le 0$ and $-Q \not\equiv 0$, Hopf's strong maximum principle forces $Q(x) > 0$ for all $x \in \mathbb{R}^2$. By Kwong (1989, Theorem 1), $Q = Q_\gamma$ is the unique positive radial vanishing solution of $-\Delta Q + Q = Q^p$ in $\mathbb{R}^2$.

Putting $M := \int_{\mathbb{R}^2} Q_\gamma^b\,dx = 2\pi I(\gamma)$, direct substitution using $\|u\|_2 = \|\nabla u\|_2 = 1$, $s = 1/\gamma$, $\frac{b}{2} = \frac{\gamma+1}{\gamma}$, and $\kappa^{p-1} = \frac{b}{2} C_{\mathrm{GN}}(\gamma)$ gives $\|\nabla Q_\gamma\|_2^2 = \kappa^2$, $\|Q_\gamma\|_2^2 = \kappa^2 \gamma$, and $M = \kappa^{p+1} s^{-1} \|u\|_b^b = \kappa^2 (\gamma + 1)$, so $\|\nabla Q_\gamma\|_2^2 = \frac{1}{\gamma+1} M$ and $\|Q_\gamma\|_2^2 = \frac{\gamma}{\gamma+1} M$ (matching the Pohozaev identity). Because $Q_\gamma$ attains $C_{\mathrm{GN}}(\gamma)$,
$$C_{\mathrm{GN}}(\gamma) = \frac{\|\nabla Q_\gamma\|_2^{2s}\,\|Q_\gamma\|_2^2}{\|Q_\gamma\|_b^b} = \frac{\left(\frac{1}{\gamma+1} M\right)^s \left(\frac{\gamma}{\gamma+1} M\right)}{M} = \frac{\gamma}{(\gamma+1)^{1+1/\gamma}}\bigl(2\pi I(\gamma)\bigr)^{1/\gamma}.$$
Finally, choosing the nonnegative trial potential $V = Q_\gamma^{p-1} = Q_\gamma^{2/\gamma} \in L^{\gamma+1}(\mathbb{R}^2)$ yields $\int_{\mathbb{R}^2} V^{\gamma+1} = M$ and $\lambda_1(-\Delta - V) \le \langle Q_\gamma, (-\Delta - V)Q_\gamma\rangle / \|Q_\gamma\|_2^2 = -1$ (in fact $\lambda_1(-\Delta - V) = -1$ since $Q_\gamma > 0$), so combining with (1) and the exact expression for $C_{\mathrm{GN}}(\gamma)$ gives
$$\frac{1}{M} \le \frac{(-\lambda_1(-\Delta - V))_+^\gamma}{\int_{\mathbb{R}^2} V^{\gamma+1}} \le L^{(1)}_{\gamma,2} \le \frac{\gamma^\gamma}{(\gamma+1)^{\gamma+1}}\,C_{\mathrm{GN}}(\gamma)^{-\gamma} = \frac{\gamma^\gamma}{(\gamma+1)^{\gamma+1}}\left(\frac{\gamma}{(\gamma+1)^{1+1/\gamma}}\,M^{1/\gamma}\right)^{-\gamma} = \frac{1}{M}.$$
Thus all inequalities are equalities: $L^{(1)}_{\gamma,2} = \frac{1}{2\pi I(\gamma)}$, $C_{\mathrm{GN}}(\gamma) = \frac{\gamma}{(\gamma+1)^{1+1/\gamma}}(2\pi I(\gamma))^{1/\gamma}$, and
$$\frac{L^{(1)}_{\gamma,2}}{L^{\mathrm{cl}}_{\gamma,2}} = \frac{4\pi(\gamma+1)}{2\pi I(\gamma)} = \frac{2(\gamma+1)}{I(\gamma)}.$$

(3) Write $s = (1-\theta) s_- + \theta s_+$ with $s_\pm = 1/\gamma_\pm$. Then $b = 2 + 2s = (1-\theta) b_- + \theta b_+$. For any $u \in H^1(\mathbb{R}^2)\setminus\{0\}$, Hölder's inequality with exponents $1/(1-\theta)$ and $1/\theta$ gives (trivially for $\theta \in \{0, 1\}$):
$$\int_{\mathbb{R}^2} |u|^b \le \left(\int_{\mathbb{R}^2} |u|^{b_-}\right)^{1-\theta} \left(\int_{\mathbb{R}^2} |u|^{b_+}\right)^\theta \le \left(\frac{\|\nabla u\|_2^{2s_-}\|u\|_2^2}{C_{\mathrm{GN}}(\gamma_-)}\right)^{1-\theta} \left(\frac{\|\nabla u\|_2^{2s_+}\|u\|_2^2}{C_{\mathrm{GN}}(\gamma_+)}\right)^\theta = \frac{\|\nabla u\|_2^{2s}\|u\|_2^2}{C_{\mathrm{GN}}(\gamma_-)^{1-\theta} C_{\mathrm{GN}}(\gamma_+)^\theta}.$$
Taking the infimum over $u$ and taking logarithms yields (3). In particular, setting $\phi(s) := \log C_{\mathrm{GN}}(1/s)$ shows that $\phi$ is concave, so $\gamma \mapsto \gamma \phi(1/\gamma)$ is concave on $(0, \infty)$ (directly without assuming $C^2$ regularity: for $\gamma = (1-t)\gamma_1 + t\gamma_2$ with $t \in [0, 1]$, put $\theta := t\gamma_2/\gamma \in [0, 1]$, so $1/\gamma = (1-\theta)/\gamma_1 + \theta/\gamma_2$ and $\gamma \phi(1/\gamma) \ge (1-t)\gamma_1 \phi(1/\gamma_1) + t\gamma_2 \phi(1/\gamma_2)$). Since $\gamma \mapsto \gamma\log\gamma - \gamma\log(\gamma+1)$ has second derivative $\frac{1}{\gamma(\gamma+1)^2} > 0$, it follows that $\gamma \mapsto \log\bigl(L^{(1)}_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2}\bigr) = \log(4\pi) + \gamma\log\gamma - \gamma\log(\gamma+1) - \gamma\phi(1/\gamma)$ is strictly convex on $(0,\infty)$. $\square$

---

### Lemma 2 (Rigorous Radial ODE Enclosure and Shooting Bracket)
*Fix rational $\gamma \in (1, 2)$, $p = 1 + 2/\gamma \in (2, 3)$, $b = p + 1 \in (3, 4)$. For $\alpha > 0$, let $q(r; \alpha)$ solve $(r q')' = r(q - q^p)$ on its maximal positive existence interval starting from $q(0) = \alpha$, $q'(0) = 0$. Define the mechanical energy $E(r) := \frac{1}{2}(q')^2 + \frac{q^{p+1}}{p+1} - \frac{q^2}{2}$ and, for $r > 0$, set $u(r) := \sqrt{r}\,q(r)$ and $E_u(r) := \frac{1}{2}\bigl((u')^2 - u^2\bigr)$. Define*
$$\mathcal{P} := \bigl\{\alpha > 0 : \exists r_1 > 0 \text{ with } q > 0 \text{ on } [0, r_1],\; q'(r_1) > 0,\; E(r_1) < 0\bigr\},$$
$$\mathcal{N} := \bigl\{\alpha > 0 : \exists r_1 > 0 \text{ with } q > 0 \text{ on } [0, r_1],\; q'(r_1) + \bigl(1 + \tfrac{1}{2r_1}\bigr) q(r_1) < 0\bigr\}.$$
*Then $\mathcal{P} \cap (1, \infty) = (1, \alpha^*)$ and $\mathcal{N} \cap (1, \infty) = (\alpha^*, \infty)$, where $\alpha^* = Q_\gamma(0) > 1$ is the central value of the unique positive radial vanishing solution.*

*Proof.*
Both $\mathcal{P}$ and $\mathcal{N}$ are open by continuous dependence on $\alpha$.
- If $\alpha \in \mathcal{P}$, note $E'(r) = -(q')^2/r \le 0$ on $(0, \infty)$ while $q > 0$, so $E(r) \le E(r_1) < 0$ for all $r \ge r_1$ as long as $q > 0$. At any putative first zero $r_0 > r_1$, one would have $E(r_0) = \frac{1}{2} q'(r_0)^2 \ge 0$, contradiction. Hence $q(r; \alpha) > 0$ for all $r \ge 0$.
- If $\alpha \in \mathcal{N}$, note $u'' = \bigl(1 - \frac{1}{4r^2} - q^{p-1}\bigr) u < u$ while $u > 0$. At $r_1$, $u'(r_1) = \sqrt{r_1}\bigl(q'(r_1) + \frac{q(r_1)}{2r_1}\bigr) < -\sqrt{r_1} q(r_1) = -u(r_1)$, so $u'(r_1) < 0$ and $E_u(r_1) > 0$. As long as $u > 0$ and $u' < 0$, $E_u'(r) = u'(u'' - u) > 0$, so $E_u(r) \ge E_u(r_1) > 0$. Hence $u'$ cannot hit $0$ while $u > 0$, so $u'(r) \le -\sqrt{2 E_u(r_1)} < 0$, forcing $q$ to hit $0$ in finite time. Thus $\mathcal{P} \cap \mathcal{N} = \emptyset$.
- Suppose $\alpha \in (1, \infty) \setminus (\mathcal{P} \cup \mathcal{N})$. Then $q(r; \alpha) > 0$ for all $r > 0$ (at a first zero $r_0 > 0$, Picard–Lindelöf uniqueness excludes $q'(r_0) = 0$, so $q'(r_0) < 0$, whence $u'(r_0) = \sqrt{r_0} q'(r_0) < 0 = -u(r_0)$ and by continuity $\alpha \in \mathcal{N}$). Moreover $q'(r) < 0$ for all $r > 0$: if $q'(r_1) = 0$ were the first zero of $q'$, then $q$ is decreasing on $[0, r_1]$, so $q(r_1) \neq 1$ (if $q(r_1) = 1$, uniqueness gives $q \equiv 1$, impossible for $\alpha > 1$), $q(r_1) \not> 1$ (else $q''(r_1) = q(r_1) - q(r_1)^p < 0$, impossible at a first return of $q'$ from negative to zero), and $q(r_1) \in (0, 1)$ implies $q''(r_1) > 0$ and $E(r_1) = \frac{q^{p+1}}{p+1} - \frac{q^2}{2} < 0$, so $q'(r_1 + \delta) > 0$ and $E(r_1 + \delta) < 0$, giving $\alpha \in \mathcal{P}$, contradiction. Since $0 < q(r) < \alpha$ and $(rq')' = r(q - q^p) \ge -r\alpha^p$, we have $-\frac{1}{2}\alpha^p r \le q'(r) < 0$, so $q$ exists globally on $[0, \infty)$ and is strictly decreasing and bounded below by $0$. Thus $L := \lim_{r\to\infty} q(r; \alpha) \in [0, 1]$ satisfies $L = L^p$, i.e., $L \in \{0, 1\}$. If $L = 1$, then $q(r) > 1$ for all $r$, so $(r q')' = r(q - q^p) < 0$ everywhere; fixing any $r_2 > 0$, $r q'(r) \le r_2 q'(r_2) =: -c < 0$ for $r \ge r_2$, implying $q(r) \le q(r_2) - c \log(r/r_2) \to -\infty$, contradiction. Hence $L = 0$, so $q(\cdot; \alpha)$ is a positive radial vanishing solution.
- By Kwong (1989, Theorem 1), there is a unique $\alpha^* > 1$ with this property, so $(1, \infty)\setminus\{\alpha^*\} = (\mathcal{P}\cap(1,\infty)) \sqcup (\mathcal{N}\cap(1,\infty))$ is a disjoint open partition. For $\alpha = 1 + \varepsilon$ with $\varepsilon > 0$ small, linearization around $q \equiv 1$ gives $q(r; 1+\varepsilon) = 1 + \varepsilon J_0(\sqrt{p-1}\,r) + o(\varepsilon)$ uniformly on compact intervals. Since $J_0$ attains a strictly negative local minimum at its first positive critical point $j_{1,1}$ with $J_0''(j_{1,1}) = -J_0(j_{1,1}) > 0$, choosing $r_1 = (j_{1,1} + \eta)/\sqrt{p-1}$ with small $\eta > 0$ gives $q'(r_1; 1+\varepsilon) > 0$ and $E(r_1; 1+\varepsilon) = \frac{1}{p+1} - \frac{1}{2} + O(\varepsilon) < 0$ for all sufficiently small $\varepsilon > 0$. Hence $(1, 1+\delta) \subset \mathcal{P}$. By connectedness of $(1, \alpha^*)$ and $(\alpha^*, \infty)$, together with $\alpha_+ \in \mathcal{N} \cap (1, \infty)$ verified numerically, we conclude $(1, \alpha^*) = \mathcal{P} \cap (1, \infty)$ and $(\alpha^*, \infty) = \mathcal{N}$. In particular, any verified pair $\alpha_- \in \mathcal{P} \cap (1, \infty)$ and $\alpha_+ \in \mathcal{N} \cap (1, \infty)$ satisfies $\alpha_- < \alpha^* < \alpha_+$. $\square$

**Interval Taylor enclosures implemented in `verify.py`:**
- **Origin $[0, h_0]$ ($h_0 = 1/8$, $K = 14$):** Exact series $P(r) = \sum_{n=0}^{K-1} c_n r^{2n}$ satisfies $P'' + P'/r - P + P^p = -R(r)$ with $|R(r)| \le M r^{2K-2}$, where $M$ is enclosed via Taylor's theorem with Lagrange remainder on $y = r^2 \in [0, h_0^2]$ using the power-series recurrence $n u_0 h_n = \sum_{k=1}^n (k(p+1) - n) u_k h_{n-k}$ for $U(y)^p$. Checking $L h_0^2 / 4 < 1$ (uniqueness on $X_0 = \{|w| \le \varepsilon h_0^{2K}\}$) and $(M + L \varepsilon h_0^2)/(4K^2) \le \varepsilon$ proves by Banach contraction that $|q(r) - P(r)| \le \varepsilon r^{2K}$ and $|q'(r) - P'(r)| \le \frac{M + L\varepsilon h_0^2}{2K} r^{2K-1}$ on $[0, h_0]$.
- **Regular step $[r_0, r_0 + h]$ ($r_0 \ge 1/8$, $h = 1/16$ for $r_0 < 1.5$ and $1/8$ thereafter, $K = 16$):** Taylor polynomial $P(t) = \sum_{n=0}^{K-1} a_n t^n$ centered at midpoint $(\bar{q}_0, \bar{d}_0)$ cancels $(r_0 + t) R_0(t)$ identically through $t^{K-3}$; the remaining terms plus $(r_0 + t) h_{K-2}(T) t^{K-2}$ give $|R_0(t)| \le M_R$. Since $\frac{r_0 + s}{r_0 + t} \le 1$ for $0 \le s \le t$, integrating $((r_0+t)w')' = (r_0+t)(w - (q^p - P^p) - R_0)$ gives $|w'(t)| \le w_1 + (M_R + L\varepsilon) h$ and $|w(t)| \le w_0 + w_1 h + \frac{1}{2}(M_R + L\varepsilon) h^2$, verified $\le \varepsilon$ with $\frac{1}{2} L h^2 < 1$.
- **Integral lower bound:** Running the enclosure on the entire initial bracket $\alpha \in [\alpha_-, \alpha_+]$ up to $r_{\mathrm{int}} = 7.0$ (keeping $q > 0$ throughout; on $[0, 1/8]$ we have $q > 1$ so $q$ is decreasing and $q(r) \le \alpha \le U(Y) \le P_{\max}$), integrating the Taylor expansion of $P^b$ minus the remainder and perturbation bound $b Q_{\max}^{b-1} \varepsilon$, and dropping the nonnegative tail $\int_{r_{\mathrm{int}}}^\infty r Q_\gamma^b\,dr \ge 0$ yields a certified lower bound $I_{\mathrm{lo}}(\gamma) \le I(\gamma)$ and hence $\log C_{\mathrm{GN},\mathrm{lo}}(\gamma) \le \log C_{\mathrm{GN}}(\gamma)$.

---

### Lemma 3 (Periodic Transfer and Triangular-Lattice Normalization)
Let $\mathbf{b}_1 = (1, 0)$, $\mathbf{b}_2 = (\frac{1}{2}, \frac{\sqrt{3}}{2})$, $\mathcal{L}^* = \mathbb{Z}\mathbf{b}_1 \oplus \mathbb{Z}\mathbf{b}_2$, and let $\mathcal{L} = \mathbb{Z}\mathbf{a}_1 \oplus \mathbb{Z}\mathbf{a}_2$ be its dual lattice ($\mathbf{a}_i \cdot \mathbf{b}_j = 2\pi\delta_{ij}$), with fundamental cell $C = \{u\mathbf{a}_1 + v\mathbf{a}_2 : (u, v) \in [0, 1)^2\}$. For each witness $V$ in `witnesses.json`,
$$V(u\mathbf{a}_1 + v\mathbf{a}_2) = \frac{1}{10^{12}} \sum_{(i_0, j_0, c) \in \mathcal{O}} c \sum_{(a, b) \in D_6 \cdot (i_0, j_0)} \cos\bigl(2\pi(au + bv)\bigr),$$
where $D_6$ is generated by $R = \bigl(\begin{smallmatrix}0 & -1\\ 1 & 1\end{smallmatrix}\bigr)$ and $S = \bigl(\begin{smallmatrix}1 & 1\\ 0 & -1\end{smallmatrix}\bigr)$ (checked to have order 12 and to close every orbit under $(a, b) \mapsto (-a, -b)$ and $(a, b) \mapsto (b, a)$). Therefore:
1. $V$ is real, smooth, $\mathcal{L}$-periodic, even ($V(-u, -v) = V(u, v)$), symmetric ($V(u, v) = V(v, u)$), and has exact Fourier coefficients $\hat{V}_{a\mathbf{b}_1 + b\mathbf{b}_2} = c/10^{12}$ (with $V > 0$ certified in Lemma 4).
2. Applying Frank–Gontier–Lewin (`arXiv:2010.02981v2`, Theorem 1.1 and Eq. `eq:trace_unit_vol`, with potential sign convention $-V \le 0$ matching $-\Delta - V$) and keeping only the lowest Bloch band $\varepsilon_1(\xi)$ gives
$$\frac{L_{\gamma,2}}{L^{\mathrm{cl}}_{\gamma,2}} \ge \frac{1}{L^{\mathrm{cl}}_{\gamma,2}} \cdot \frac{1}{(2\pi)^2} \cdot \frac{\sqrt{3}}{2} \cdot \frac{B(\gamma)}{D(\gamma)} = \frac{\sqrt{3}(\gamma+1)}{2\pi} \cdot \frac{B(\gamma)}{D(\gamma)},$$
where $B(\gamma) := \iint_{[0,1]^2} \bigl(-\varepsilon_1(s\mathbf{b}_1 + t\mathbf{b}_2)\bigr)_+^\gamma\,ds\,dt$ and $D(\gamma) := \iint_{[0,1]^2} V(u, v)^{\gamma+1}\,du\,dv$. (Sanity check: for $V \equiv \mu > 0$, summing over all bands gives $\frac{2}{\sqrt{3}}\frac{\pi\mu^{\gamma+1}}{\gamma+1}$, times $\frac{\sqrt{3}(\gamma+1)}{2\pi}$ equals $\mu^{\gamma+1}$, ratio $= 1$.)

---

### Lemma 4 (Analytic-Strip Quadrature Upper Bound on $D(\gamma)$)
Grouping terms by $m = |a|$ (at most 10 modes $m \in \{0, \dots, 9\}$), we write
$$\operatorname{Re} V(u + iy, v) = A_0(v) + \sum_{m \ge 1} \cosh(2\pi m y)\bigl(A_m(v)\cos(2\pi m u) + B_m(v)\sin(2\pi m u)\bigr).$$
Using adaptive 2nd-order centered Taylor interval bounds on $(u, v, y) \in [0, 1] \times [0, 1/2] \times [0, a]$ with $a = 1/32$ (which covers $[0, 1]^2 \times [-a, a]$ by $V(1-u, 1-v) = V(u, v)$, conjugation symmetry $\operatorname{Re} V(u - iy, v) = \operatorname{Re} V(u + iy, v)$, and evenness of $\cosh$), `verify.py` certifies $\operatorname{Re} V(u + iy, v) > 0$ on the entire closed strip with explicit `arb.is_finite()` checks at every subdivision (zero `NaN`, infinite, or skipped enclosures). To bound $|V(u + iy, v)|$ rigorously over the entire strip $|\operatorname{Im} u| \le a$, observe that for all real $x, z$,
$$|\cos(x + iz)|^2 = \cos^2 x \cosh^2 z + \sin^2 x \sinh^2 z = \cosh^2 z - \sin^2 x \le \cosh^2 z,$$
so $|\cos(x + iz)| \le \cosh z$. Applying the Fourier triangle inequality to $V(u, v) = c_0 + \sum_{(a', b', c_2)} c_2 \cos(2\pi(a'u + b'v))$ yields, for all $(u, v) \in \mathbb{R}^2$ and all $|y| \le a$,
$$|V(u + iy, v)| \le |c_0| + \sum_{(a', b', c_2)} |c_2|\,\cosh(2\pi |a'| a) =: V_{\max}$$
(evaluated directly in 192-bit `flint.arb` arithmetic with `is_finite()` assertion; since every witness Fourier coefficient in `witnesses.json` is positive, this bound is sharp and attained at $u = v = 0$, $y = \pm a$). By symmetry $V(u, v) = V(v, u)$ (explicitly asserted in `orbit_members` and `build_potential_terms`), the identical positivity and modulus bounds hold for $|\operatorname{Im} v| \le a$. Because $\operatorname{Re} V > 0$, the principal branch $f(u, v) := V(u, v)^{\gamma+1}$ is holomorphic on each strip and satisfies $|f| = |V|^{\gamma+1} \le M := V_{\max}^{\gamma+1}$ everywhere on the closed strip.

By the Fourier-aliasing bound for analytic periodic functions (Trefethen & Weideman 2014: $|\hat{g}_m| \le M e^{-2\pi |m| a}$, so $\bigl|\frac{1}{N}\sum_{p=0}^{N-1} g(p/N) - \int_0^1 g\bigr| \le \frac{2M}{e^{2\pi a N} - 1}$), telescoping in $u$ and $v$ with $N = 144$ ($2\pi a N = 9\pi$, $e^{-9\pi} \approx 5.25 \times 10^{-13}$) gives
$$D(\gamma) \le \frac{1}{N^2}\sum_{p,q=0}^{N-1} V(p/N, q/N)^{\gamma+1} + \frac{4 V_{\max}^{\gamma+1}}{e^{2\pi a N} - 1}.$$
(Evaluated rigorously on exact $D_6$ orbits of $(\mathbb{Z}/N\mathbb{Z})^2$.) Moreover, by Hölder's inequality, $\gamma \mapsto \log D(\gamma)$ is convex, so on any $[a, b]$ with $\alpha = (\gamma - a)/(b - a)$,
$$\log D(\gamma) \le (1-\alpha)\log D(a) + \alpha \log D(b).$$

---

### Lemma 5 (Piecewise-Linear $k\cdot p$ Rayleigh–Ritz Lower Bound on $B(\gamma)$)
By $D_6$ invariance, $B(\gamma)$ equals the average of $(-\varepsilon_1)_+^\gamma$ over the $1/12$ fundamental right triangle $\Gamma$–$M$–$K$ with vertices $\Gamma = (0, 0)$, $M = (\frac{1}{2}, 0)$, $K = (\frac{1}{2}, \frac{1}{2\sqrt{3}})$. We partition $\Gamma$–$M$–$K$ into $m_{\mathrm{sub}}^2$ congruent sub-triangles $T$ (with $m_{\mathrm{sub}} \in \{4, 5, 6, 8, 15\}$). On each $T$ with centroid $k_c$, we restrict the Bloch Hamiltonian $H(k)$ to the finite plane-wave basis $\mathcal{M} = \{i\mathbf{b}_1 + j\mathbf{b}_2 : i^2 + ij + j^2 \le R_{\mathrm{basis}}^2\}$ (which can only raise $\varepsilon_1(k)$ and hence only lower $(-\varepsilon_1(k))_+^\gamma$).

Using shifted inverse iteration and a single 2-RHS bordered solve (as untrusted numerical hints only) to form real vectors $u_0, v_1, v_2 \in \mathbb{R}^{\mathcal{M}}$, we evaluate the exact bivariate polynomial numerator $N(\xi, \eta) := c(\xi, \eta)^T (-H(k)) c(\xi, \eta)$ (degree 4) and denominator $D(\xi, \eta) := \|c(\xi, \eta)\|^2 = D_0(1 + z(\xi, \eta))$ (degree 2) for $c(\xi, \eta) = u_0 + \xi v_1 + \eta v_2$ in centered barycentric coordinates $(\xi, \eta) = (u - 1/3, v - 1/3)$ on $\Delta = \{u, v \ge 0, u+v \le 1\}$. Using the three covering squares $\Delta \subset ([0,\frac{1}{2}]^2) \cup ([0,\frac{1}{2}]\times[\frac{1}{2},1]) \cup ([\frac{1}{2},1]\times[0,\frac{1}{2}])$, `verify.py` verifies $z_{\min} > -1$ and $N_{\min} > 0$, then applies the exact algebraic identity
$$\frac{1}{1+z} = 1 - z + z^2 - \frac{z^3}{1+z} \ge 1 - z + \left(1 - \frac{\max(0, z_{\max})}{1 + z_{\min}}\right) z^2 \qquad \forall z \in [z_{\min}, z_{\max}],$$
producing a degree-8 polynomial $P(\xi, \eta) = t_0 + r(\xi, \eta)$ satisfying $0 < t_0 - R_T \le P(\xi, \eta) \le -\varepsilon_1(k)$ on $T$ (where $R_T \ge \sup_\Delta |r|$).

Fix any $\gamma_0 \in (1, 2)$. Since $f(t) = t^{\gamma_0}$ satisfies $f^{(4)}(t) = \gamma_0(\gamma_0-1)(\gamma_0-2)(\gamma_0-3) t^{\gamma_0-4} > 0$ for all $t > 0$, Taylor's theorem gives
$$P^{\gamma_0} \ge t_0^{\gamma_0} + \gamma_0 t_0^{\gamma_0-1} r + \frac{\gamma_0(\gamma_0-1)}{2} t_0^{\gamma_0-2} r^2 - \frac{\gamma_0(\gamma_0-1)(2-\gamma_0)}{6} t_0^{\gamma_0-3} R_T^3,$$
integrated exactly over $\Delta$ using the barycentric moments $\iint_\Delta (u-\frac{1}{3})^a (v-\frac{1}{3})^b \cdot 2\,du\,dv$ (degree $\le 16$). Similarly, bounding $P^{\gamma_0}\log P$ via its 2nd-order Taylor expansion around $t_0$ yields certified bounds $B_{1,\mathrm{lo}} \le \operatorname{mean}(P^{\gamma_0}\log P) \le B_{1,\mathrm{hi}}$. Since $\gamma \mapsto P^\gamma$ is convex and $t \mapsto t^\gamma$ is increasing for $\gamma > 0$, averaging over all $m_{\mathrm{sub}}^2$ triangles gives, for every $\gamma > 0$,
$$B(\gamma) \ge B_0 + (\gamma - \gamma_0) B_{1,\mathrm{lo}} \quad (\gamma \ge \gamma_0), \qquad B(\gamma) \ge B_0 + (\gamma - \gamma_0) B_{1,\mathrm{hi}} \quad (\gamma \le \gamma_0).$$

---

### Lemma 6 (Strict-Concavity Verification on Each Half-Interval)
Each interval $[a, b]$ in `witnesses.json` is split at $\gamma_0 = (a+b)/2$. On each half $[x, y]$ (with constant $B_1 = B_{1,\mathrm{hi}}$ for $[a, \gamma_0]$ and $B_1 = B_{1,\mathrm{lo}}$ for $[\gamma_0, b]$, after verifying $B_0 + (\gamma-\gamma_0)B_1 > 0$), Lemmas 1, 3, 4, and 5 imply $\log(L_{\gamma,2}/L^{(1)}_{\gamma,2}) \ge g(\gamma)$, where
$$g(\gamma) := \log\frac{\sqrt{3}}{2\pi} + \log(\gamma+1) + \log\bigl(B_0 + (\gamma-\gamma_0)B_1\bigr) - (1-\alpha)\log D(x) - \alpha\log D(y) - \log(4\pi) - \gamma\log\gamma + \gamma\log(\gamma+1) + \gamma(1-\theta)\log C_{\mathrm{GN},\mathrm{lo}}(x) + \gamma\theta\log C_{\mathrm{GN},\mathrm{lo}}(y).$$
Here $\alpha = (\gamma - x)/(y - x)$ is linear in $\gamma$, and since $\theta = (1/\gamma - 1/x)/(1/y - 1/x)$, both
$$\gamma(1 - \theta) = \frac{\gamma/y - 1}{1/y - 1/x} \qquad\text{and}\qquad \gamma\theta = \frac{1 - \gamma/x}{1/y - 1/x}$$
are **exactly linear** in $\gamma$! Differentiating twice gives
$$g''(\gamma) = -\frac{1}{(\gamma+1)^2} - \frac{B_1^2}{\bigl(B_0 + (\gamma-\gamma_0)B_1\bigr)^2} - \frac{1}{\gamma(\gamma+1)^2} < 0 \qquad \forall \gamma \in [x, y].$$
Therefore $g$ is strictly concave on $[x, y]$, so verifying $g(x) > 0$ and $g(y) > 0$ in `flint.arb` proves $g(\gamma) > 0$ for **all** $\gamma \in [x, y]$.

Similarly, comparing against $L^{\mathrm{cl}}_{\gamma,2}$ gives $\log(L_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2}) \ge h(\gamma)$ with $h''(\gamma) = -\frac{1}{(\gamma+1)^2} - \frac{B_1^2}{(B_0 + (\gamma-\gamma_0)B_1)^2} < 0$. Verifying $h(x) > 0$ and $h(y) > 0$ on both halves of every interval in `witnesses.json` directly proves $L_{\gamma,2} > L^{\mathrm{cl}}_{\gamma,2}$ throughout $[1.148, 1.165417]$. All printed decimal bounds in `verify.py` are extracted from exact zero-radius `flint.arb` endpoints via exact integer floor/ceiling division (`fmt_lb`/`fmt_ub`). $\square$

---

## 4. Certified Numerical Results

All values below are reproduced verbatim from `check_output.txt` (`python3 -B verify.py`, exit code `0`, runtime `662.67s`). Every lower bound is rounded strictly downward (`fmt_lb`) and every upper bound strictly upward (`fmt_ub`).

### Table 1: Certified Periodic Witnesses Covering $[1.148, 1.165417]$ (11 Intervals, 8 Potentials)

| Witness | $R_{\mathrm{basis}}$ | Strip $V_{\max}$ ($\le$) | Interval $[a, b]$ | $m_{\mathrm{sub}}$ | Midpoint $\gamma_0$ | $L_{\mathrm{per}}/L^{\mathrm{cl}}$ ($\ge$) | $L^{(1)}/L^{\mathrm{cl}}$ ($\le$) | Margin at $\gamma_0$ ($\ge$) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `W1_11485` | 9.0 | 4.4822 | `[1.148, 1.149]` | 8 | 1.1485 | 1.006599134 | 1.006598357 | +0.777 ppm |
| `W2_11497` | 8.5 | 4.3025 | `[1.149, 1.1505]` | 6 | 1.14975 | 1.006103904 | 1.006103215 | +0.689 ppm |
| `W3_11515` | 8.5 | 4.0693 | `[1.1505, 1.1525]` | 6 | 1.1515 | 1.005412970 | 1.005411779 | +1.191 ppm |
| `W4_1154` | 8.0 | 3.7867 | `[1.1525, 1.154]` | 6 | 1.15325 | 1.004723799 | 1.004722377 | +1.423 ppm |
| `W4_1154` | 8.0 | 3.7867 | `[1.154, 1.1555]` | 6 | 1.15475 | 1.004135170 | 1.004133082 | +2.089 ppm |
| `W5_1157` | 8.0 | 3.5132 | `[1.1555, 1.157]` | 5 | 1.15625 | 1.003547566 | 1.003545276 | +2.290 ppm |
| `W5_1157` | 8.0 | 3.5132 | `[1.157, 1.1585]` | 5 | 1.15775 | 1.002962244 | 1.002958954 | +3.291 ppm |
| `W6_1160` | 8.0 | 3.2528 | `[1.1585, 1.1615]` | 4 | 1.16 | 1.002085809 | 1.002082242 | +3.568 ppm |
| `W7_11628` | 8.0 | 3.0065 | `[1.1615, 1.164]` | 4 | 1.16275 | 1.001021621 | 1.001015185 | +6.436 ppm |
| `W8_11654` | 8.0 | 2.7726 | `[1.164, 1.1654]` | 4 | 1.1647 | 1.000270267 | 1.000261522 | +8.745 ppm |
| `W8_11654` | 8.0 | 2.7726 | `[1.1654, 1.165417]` | 15 | 1.1654085 | 1.000003288 | 0.999988302 | +14.987 ppm |

(Margins are computed from unrounded `arb` differences before conservative downward rounding, so they can be `0.001 ppm` tighter than the difference of the displayed 9-digit bounds.)

### Table 2: Key One-Particle and Spot-Check Certificates

| $\gamma$ | $I(\gamma)$ ($\ge$) | $L^{(1)}_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2}$ ($\le$) | Note |
| :---: | :---: | :---: | :--- |
| 1.148 | 4.26699843020 | 1.00679671443 | Left endpoint of certified interval |
| 1.165377 | 4.33075208586 | 1.00000044199 | Upper bound near $\gamma_{1\cap\mathrm{sc}}(2)$ |
| 1.165379 | 4.33075940233 | 0.99999967620 | Certified $L^{(1)}_{\gamma,2} < L^{\mathrm{cl}}_{\gamma,2}$ |
| 1.1654 | 4.33083647680 | 0.99999157743 | Spot check (`W8_11654`, $m_{\mathrm{sub}}=6$): $L_{\mathrm{per}}/L^{\mathrm{cl}} \ge 1.0000056893$ |
| 1.165417 | 4.33089883084 | 0.99998503063 | Right endpoint of certified interval |

**Global certified log-gaps across all 22 half-intervals covering $[1.148, 1.165417]$:**
- $\min_{\gamma \in [1.148, 1.165417]} \log(L_{\gamma,2}/L^{(1)}_{\gamma,2}) \ge 0.000000223639$
- $\min_{\gamma \in [1.148, 1.165417]} \log(L_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2}) \ge 0.000000031562$

---

## 5. Honest Scope and Remaining Open Questions

This result rigorously certifies strict multi-body separation $L_{\gamma,2} > \max\{L^{(1)}_{\gamma,2}, L^{\mathrm{cl}}_{\gamma,2}\}$ on $[1.148, 1.165417]$ (width $0.017417$). It does **not**:
1. Determine the exact sharp value of $L_{\gamma,2}$ for any $\gamma \in (1, 3/2)$.
2. Prove or disprove $L_{\gamma,2} = L^{\mathrm{cl}}_{\gamma,2}$ on $(1.165417, 3/2)$. (Our numerical lattice checks on oblique, square, honeycomb $K=2$, kagome $K=3$, and radial multi-bound-state SCF potentials all stayed below the triangular $K=1$ branch, which crosses $1$ near $\gamma \approx 1.16541715$.)
3. Provide certified quantitative lower bounds on $L_{\gamma,2} - L^{(1)}_{\gamma,2}$ for $\gamma \in (1, 1.148)$. (Unrigorous SCF probes of the triangular $K=1$ branch gave $+0.52$ ppm at $\gamma = 1.146$, $+0.26$ ppm at $\gamma = 1.144$, and $-0.007$ ppm at $\gamma = 1.142$ at $D = 0.86$.)
4. Improve the global upper bound $L_{\gamma,2} \le \frac{2}{\sqrt{3}} L^{\mathrm{cl}}_{\gamma,2}$ established by Read–Schulz (`arXiv:2609.10478v2`) and Aizenman–Lieb monotonicity.
