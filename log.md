# Verification Log — PC-007555

- Compressed 3 source artifacts (`problem.json`, `solve.cpp`, `results_0.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte counts in `data/manifest.json`.
- Omitted internal batch scripts and empty scheduler logs.
- Audited all 108 rows of `results_0.json.gz` (r0 = 7.9456, l = 2,3,4, 6 grid spacings, 2 smoothing widths, 3 extraction radii): verified `rel == flux/ref - 1` to `4.86e-11`, verified matched-`sigma` pairs agree to `2.8e-8`–`5.4e-7`, and confirmed the monotonic finite-radius trend moves away from Martel (2004).
- Verified the independent frequency-domain retarded Green's function (Wronskian method, `x_in = -35`, `x_out = 450`) reproduces the time-domain fluxes to `0.24%–0.36%` when including the exact `-d(pref * Fc)/dr*` shift caused by evaluating `r = g.r[i]` inside `add_source`.
- Verified tortoise coordinate inversion, 3PN EOB coefficient `a4c`, Leaver continued-fraction QNM roots (`n=0` inversion), and 10/10 fail-closed tamper tests in pure-stdlib `verify.py`.
- Verified every literature citation via web search.
- Confirmed byte-identical output across two consecutive runs of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`.
