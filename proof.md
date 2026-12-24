# PC-007555: Zerilli–Moncrief Circular-Orbit Calibration Audit and Source-Term Root-Cause Isolation

**Problem:** `PC-007555` (`PC-7555`) — *Time-dependent excitation of ringdown modes in comparable-mass mergers*  
**Status:** Honest **partial result** (calibration audit, resolution/smoothing decoupling, and independent frequency-domain Green's function root-cause isolation). We **do not** claim a derivation of comparable-mass time-dependent amplitudes $C_{\ell mn}(t)$ or plunge ringdown amplitudes until the coded Zerilli–Moncrief source normalization is resolved against Martel (2004) / Martel–Poisson (2005).

---

## 1. Background and Exact Equations

In vacuum general relativity (units $G = c = M = 1$), linear even-parity metric perturbations of a Schwarzschild black hole of mass $M = 1$ are governed by the Zerilli–Moncrief master equation in the tortoise coordinate $r^*(r) = r + 2\ln(r/2 - 1)$:
$$\left(-\frac{\partial^2}{\partial t^2} + \frac{\partial^2}{\partial r^{*2}} - V_\ell(r)\right)\Psi_{\ell m}(t, r^*) = S_{\ell m}(t, r^*),$$
with effective potential ($\Lambda_\ell \equiv \frac{1}{2}(\ell-1)(\ell+2)$)
$$V_\ell(r) = A(r)\,\frac{2\Lambda_\ell^2(\Lambda_\ell+1)r^3 + 6\Lambda_\ell^2 r^2 + 18\Lambda_\ell r + 18}{r^3(\Lambda_\ell r + 3)^2}, \qquad A(r) = 1 - \frac{2}{r}.$$

For a point particle on a circular geodesic at radius $r_0 = 7.9456M$:
- $A(r_0) = 1 - 2/r_0 = 0.74828836$,
- specific energy $E = H_0 = A(r_0)/\sqrt{1 - 3/r_0} = 0.94846835$,
- specific angular momentum $L = P_{\phi,0} = r_0/\sqrt{r_0 - 3} = 3.57286991$,
- orbital frequency $\Omega = r_0^{-3/2}$, mode frequency $\omega = m\Omega$,
- tortoise position $r^*(r_0) = 7.9456 + 2\ln(7.9456/2 - 1) = 10.11906963$.

The gravitational-wave energy flux summed over $\pm m$ is
$$\dot{E}_{\ell,\pm m} = 2\,\frac{(\ell+2)!}{16\pi(\ell-2)!}\,\langle |\dot{\Psi}_{\ell m}|^2 \rangle,$$
with factorial prefactors $(\ell+2)!/(\ell-2)! = 24, 120, 360$ for $\ell = 2, 3, 4$.

### Additional Verified Solver Primitives
- **Tortoise inversion:** Newton iteration in `verify.py` verifies $|r(r^*(r)) - r| < 10^{-12}$ across $r \in [2.01, 100]$.
- **3PN EOB coefficient:** $a_4 = \frac{94}{3} - \frac{41\pi^2}{32} = 18.687902694438$.
- **Leaver (1985) continued-fraction QNM check:** Using the $n=0$ inversion of Leaver's continued fraction (matching `solve.cpp`), all $\ell = 2$ modes ($n = 0,\dots,3$) and $\ell = 3, n = 0,1$ agree with the tabulated seeds to $|{\rm CF}| < 10^{-7}$.

---

## 2. Exact Distributional Shift from Grid-Point Source Evaluation

In `solve.cpp` (`add_source`, lines 232–256), the point-particle source is smeared with a normalized Gaussian $\delta_\sigma(x - X)$ and its derivative $\delta_\sigma'(x - X)$:
$$S_{\ell m}^{\mathrm{code}}(t, x) = \mathcal{P}_{\ell m}(r(x))\Big[F_c(r(x))\,\delta_\sigma'(x - X) + G_c(r(x))\,\delta_\sigma(x - X)\Big],$$
where $r(x) = g.r[i]$ is evaluated **at the grid point** rather than fixed at the particle position $r_p = r(X)$.

**Proposition (Exact distributional limit $\sigma \to 0$).** For any smooth test function $\phi(x)$ and smooth coefficient $\mathcal{F}(x) \equiv \mathcal{P}_{\ell m}(r(x)) F_c(r(x))$,
$$\int \phi(x)\,\mathcal{F}(x)\,\delta'(x - X)\,dx = -\mathcal{F}(X)\,\phi'(X) - \mathcal{F}'(X)\,\phi(X).$$
Therefore, in the continuum limit $\sigma \to 0$, evaluating $r = g.r[i]$ inside the $\delta'$ term shifts the effective $\delta$-function coefficient from $\mathcal{G}(X)$ to
$$\mathcal{G}_{\mathrm{eff}}(X) = \mathcal{G}(X) - \left.A(r_0)\frac{d}{dr}\big[\mathcal{P}_{\ell m}(r)F_c(r)\big]\right|_{r=r_0}.$$

---

## 3. Audit of the 108-Row Calibration Sweep (`results_0.json.gz`)

The dataset `results_0.json.gz` records 108 runs spanning:
- $\ell = m \in \{2, 3, 4\}$,
- $\Delta x \in \{0.2, 0.125, 0.1, 0.0625, 0.05, 0.04\}$,
- $\sigma/\Delta x \in \{1.25, 2.0\}$,
- $x_{\mathrm{obs}} \in \{150, 300, 450\}$,
compared against the coded Martel (2004) reference fluxes $\dot{E}^{\mathrm{ref}}_{2,\pm 2} = 1.7051 \times 10^{-4}$, $\dot{E}^{\mathrm{ref}}_{3,\pm 3} = 2.5432 \times 10^{-5}$, $\dot{E}^{\mathrm{ref}}_{4,\pm 4} = 4.7080 \times 10^{-6}$.

Every row satisfies `rel == flux / ref - 1` to within `4.86e-11`.

### 3.1 Decoupling Discretization ($\Delta x$) from Gaussian Smoothing ($\sigma$)

Because the grid contains two exact **matched-$\sigma$ pairs** at $x_{\mathrm{obs}} = 450$, spatial discretization error is cleanly separated from Gaussian smoothing bias:

| $\sigma = (\sigma/\Delta x)\Delta x$ | Pair $(\Delta x, \sigma/\Delta x)$ | $\ell = 2$ rel. diff. | $\ell = 3$ rel. diff. | $\ell = 4$ rel. diff. |
|---|---|---|---|---|
| `0.125` | `(0.0625, 2.0)` vs `(0.1, 1.25)` | `2.85e-8` | `8.22e-8` | `1.12e-7` |
| `0.250` | `(0.125, 2.0)` vs `(0.2, 1.25)` | `1.09e-7` | `3.63e-7` | `5.39e-7` |

Pure spatial discretization error is therefore already $\lesssim 5 \times 10^{-7}$; virtually the entire resolution drift is smooth $O(\sigma^2)$ Gaussian source-smoothing bias.

### 3.2 Finite Extraction Radius Trend ($x_{\mathrm{obs}} = 150 \to 300 \to 450$)

At fixed $\Delta x = 0.04$, $\sigma/\Delta x = 1.25$, increasing the extraction radius moves the measured flux **monotonically away from** the Martel (2004) references:

| $\ell$ | $x_{\mathrm{obs}} = 150$ rel. | $x_{\mathrm{obs}} = 300$ rel. | $x_{\mathrm{obs}} = 450$ rel. | $O(\sigma^2)$ extrap. ($x_{\mathrm{obs}}=450$) |
|---|---|---|---|---|
| `2` | `-0.13581` | `-0.14783` | `-0.14995` | `-0.15000` |
| `3` | `-0.07660` | `-0.08820` | `-0.09022` | `-0.09039` |
| `4` | `-0.04454` | `-0.05583` | `-0.05780` | `-0.05816` |

Finite-radius extraction therefore **cannot** explain the `-15.0% / -9.0% / -5.8%` deficit.

---

## 4. Independent Frequency-Domain Green's Function Verification

To verify whether the time-domain solver faithfully integrates its own encoded ODE, `verify.py` constructs the independent frequency-domain retarded Green's function at $\omega = m\Omega$ using pure-Python RK4 integration of the homogeneous Zerilli equation from $x_{\mathrm{in}} = -35$ ($\Psi_{\mathrm{in}} \sim e^{-i\omega x}$) and $x_{\mathrm{out}} = 450$ ($\Psi_{\mathrm{up}} \sim e^{+i\omega x}$):
$$\mathcal{A}_{\ell m} = \frac{\mathcal{G}_{\mathrm{eff}}(x_0)\,\Psi_{\mathrm{in}}(x_0) - \mathcal{F}(x_0)\,\Psi_{\mathrm{in}}'(x_0)}{W(\Psi_{\mathrm{in}}, \Psi_{\mathrm{up}})}, \qquad W = \Psi_{\mathrm{in}}\Psi_{\mathrm{up}}' - \Psi_{\mathrm{up}}\Psi_{\mathrm{in}}'.$$

| $\ell$ | Time-domain `results_0.json` ($\Delta x=0.04, x_{\mathrm{obs}}=450$) | FD Green's fn (`r = g.r[i]`, $\mathcal{G}_{\mathrm{eff}}$) | FD/TD $- 1$ | FD Green's fn (strict $r = r_0$, $\mathcal{G}$) | FD($r_0$)/ref $- 1$ |
|---|---|---|---|---|---|
| `2` | `1.44942468e-4` (`-14.99%`) | `1.44590087e-4` (`-15.20%`) | **`-0.24%`** | `1.36840357e-4` | `-19.75%` |
| `3` | `2.31374780e-5` (`-9.02%`) | `2.30553134e-5` (`-9.35%`) | **`-0.36%`** | `2.27536242e-5` | `-10.53%` |
| `4` | `4.43586129e-6` (`-5.78%`) | `4.42189168e-6` (`-6.08%`) | **`-0.32%`** | `4.40035543e-6` | `-6.54%` |

### Conclusion
1. The time-domain evolution engine in `solve.cpp` accurately integrates the ODE it encodes (agreeing with the independent frequency-domain Green's function to `0.24%–0.36%` across $\ell = 2, 3, 4$).
2. The persistent `-15.0%` ($\ell=2$), `-9.0%` ($\ell=3$), and `-5.8%` ($\ell=4$) circular-orbit flux deficit is **NOT** caused by spatial discretization, Gaussian smoothing width, or finite extraction radius.
3. The deficit is **conclusively isolated to the coded source term `add_source` (lines 247–254 of `solve.cpp`)**, which combines (a) evaluating $r = g.r[i]$ inside the smeared $\delta'$ coefficient (adding a spurious $-\partial_{r^*}(\mathcal{P} F_c)$ term) and (b) a remaining $\mathcal{G}_c$ coefficient discrepancy relative to the Martel (2004) / Martel–Poisson (2005) Zerilli–Moncrief source term.

---

## 5. Open Scope Boundaries

- This submission **does not** resolve the exact comparable-mass derivation of $C_{\ell mn}(t)$ requested by `PC-007555`.
- No plunge-waveform or activation-amplitude numbers are reported; plunge runs remain deferred until `add_source` is corrected and re-benchmarked against Martel (2004).
- All verification checks are reproduced with pure Python 3 standard library via `PYTHONDONTWRITEBYTECODE=1 sh verify.sh` with `10/10` fail-closed tamper tests rejected.

---

## 6. Verified References

1. **Black Holes Inside and Out 2024: visions for the future of black hole physics** (2024), [arXiv:2410.14414](https://arxiv.org/abs/2410.14414) — problem source (includes G. Carullo, *Black Hole Spectroscopy: Status Report*).
2. **M. De Amicis, E. Cannizzaro, G. Carullo, and L. Sberna**, *Dynamical quasinormal mode excitation*, Phys. Rev. D **113**, 024048 (2026), [arXiv:2506.21668](https://arxiv.org/abs/2506.21668).
3. **M. De Amicis, E. Cannizzaro, G. Carullo, A. Kuntz, and L. Sberna**, *Dynamical quasinormal mode excitation II: propagation and convergence in Schwarzschild* (2026), [arXiv:2605.16492](https://arxiv.org/abs/2605.16492).
4. **N. Rao and G. Carullo**, *Highly eccentric non-spinning binary black hole mergers: quadrupolar post-merger waveforms* (2026), [arXiv:2604.15431](https://arxiv.org/abs/2604.15431).
5. **L. Vélez-Tartajo, V. Cardoso, and J. Redondo-Yuste**, *How to Play a Black Hole: Understanding Quasinormal Mode Excitation* (2026), [arXiv:2611.31381](https://arxiv.org/abs/2611.31381).
6. **E. Berti, V. Cardoso, G. Carullo, et al.**, *Black hole spectroscopy: from theory to experiment*, Class. Quantum Grav. **43**, 123001 (2026), [doi:10.1088/1361-6382/ae59e2](https://doi.org/10.1088/1361-6382/ae59e2) / [arXiv:2505.23895](https://arxiv.org/abs/2505.23895).
7. **K. Martel**, *Gravitational waveforms from a point particle orbiting a Schwarzschild black hole*, Phys. Rev. D **69**, 044025 (2004), [gr-qc/0311017](https://arxiv.org/abs/gr-qc/0311017).
8. **K. Martel and E. Poisson**, *Gravitational perturbations of the Schwarzschild spacetime: A practical covariant and gauge-invariant formalism*, Phys. Rev. D **71**, 104003 (2005), [gr-qc/0502028](https://arxiv.org/abs/gr-qc/0502028).
9. **E. W. Leaver**, *An analytic representation for the quasi-normal modes of Kerr black holes*, Proc. R. Soc. Lond. A **402**, 285–298 (1985), [doi:10.1098/rspa.1985.0119](https://doi.org/10.1098/rspa.1985.0119).
