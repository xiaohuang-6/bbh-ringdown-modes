# PC-007555: Zerilli–Moncrief Circular-Orbit Calibration Audit and Source-Term Root-Cause Isolation

Partial, machine-verified diagnostic contribution to Physics Commons problem **`PC-007555`** (*Time-dependent excitation of ringdown modes in comparable-mass mergers*).

## Summary of Verified Results

1. **108-row calibration dataset audit (`results_0.json.gz`):**
   - Verified SHA-256 digests of all 3 compressed source artifacts in `data/manifest.json`.
   - Verified all 108 `(l, dx, sigma_dx, xobs)` rows at $r_0 = 7.9456M$ satisfy `rel == flux/ref - 1` (max error `4.86e-11`).
2. **Resolution vs. smoothing decoupling (matched-$\sigma$ pairs at $x_{\mathrm{obs}} = 450$):**
   - At $\sigma = 0.125$, `(dx=0.0625, width=2.0)` and `(dx=0.1, width=1.25)` agree to `2.85e-8` ($\ell=2$), `8.22e-8` ($\ell=3$), and `1.12e-7` ($\ell=4$).
   - At $\sigma = 0.250$, `(dx=0.125, width=2.0)` and `(dx=0.2, width=1.25)` agree to `1.09e-7` ($\ell=2$), `3.63e-7` ($\ell=3$), and `5.39e-7` ($\ell=4$).
   - Spatial discretization error is negligible; resolution drift is pure $O(\sigma^2)$ Gaussian smoothing bias.
3. **Finite-radius trend rules out extraction-radius bias:**
   - Increasing $x_{\mathrm{obs}}$ from `150` to `300` to `450` moves the flux *away* from Martel (2004): `-13.58% -> -14.78% -> -14.99%` ($\ell=2$), `-7.66% -> -8.82% -> -9.02%` ($\ell=3$), `-4.45% -> -5.58% -> -5.78%` ($\ell=4$).
4. **Independent frequency-domain Green's function root-cause isolation:**
   - Pure-Python Wronskian Green's function integration of `solve.cpp`'s encoded source term (accounting for the exact $-\partial_{r^*}[\mathcal{P}(r) F_c(r)]|_{r_0}$ shift from evaluating `r = g.r[i]` inside `add_source`) reproduces the finest time-domain fluxes to `0.24%` ($\ell=2$), `0.36%` ($\ell=3$), and `0.32%` ($\ell=4$).
   - This proves the `-15.0% / -9.0% / -5.8%` deficit originates inside `add_source` (lines 247–254 of `solve.cpp`). Plunge ringdown amplitudes and comparable-mass $C_{\ell mn}(t)$ derivations remain **open and deferred**.
5. **Solver primitive checks:**
   - Tortoise inversion $|r(r^*(r)) - r| < 10^{-12}$, 3PN EOB coefficient $a_4 = \frac{94}{3} - \frac{41\pi^2}{32}$, and Leaver (1985) continued-fraction QNM checks.

## Reproduction

Pure Python 3 standard library only (zero external packages):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **10/10 fail-closed tamper tests** rejected.

## Repository Contents

- `proof.md` — full mathematical audit, distributional shift proof, frequency-domain Green's function check, scope boundaries, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 10/10 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `candidate.json` — machine-readable summary
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
