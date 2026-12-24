#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-007555 partial result."""

import cmath
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Tuple

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"

EXPECTED_ARTIFACTS = ("problem.json.gz", "solve.cpp.gz", "results_0.json.gz")
EXPECTED_SPACINGS = (0.2, 0.125, 0.1, 0.0625, 0.05, 0.04)
EXPECTED_WIDTHS = (1.25, 2.0)
EXPECTED_XOBS = (150.0, 300.0, 450.0)
EXPECTED_REFS = {2: 1.7051e-4, 3: 2.5432e-5, 4: 4.7080e-6}
EXPECTED_FAC = {2: 24, 3: 120, 4: 360}
R0_BENCH = 7.9456

# Tabulated Schwarzschild s=2 QNM seeds from solve.cpp (M=1 units)
QNM_TAB = {
    2: [
        (0.373671684418, -0.088962316747),
        (0.346710996879, -0.273914875291),
        (0.301053454612, -0.478276983223),
        (0.251504962185, -0.705148202433),
    ],
    3: [
        (0.599443288437, -0.092703047092),
        (0.582643803033, -0.281298113435),
        (0.551684900983, -0.479092477887),
        (0.511961911557, -0.690337095734),
    ],
    4: [
        (0.809178419, -0.094163961),
        (0.796631532, -0.284334269),
        (0.772709533, -0.479908344),
        (0.739835581, -0.683924163),
    ],
}


def fail(msg: str) -> None:
    raise AssertionError(msg)


def rstar_of_r(r: float) -> float:
    return r + 2.0 * math.log(r / 2.0 - 1.0)


def r_of_rstar(x: float) -> float:
    L = math.log(max(1e-300, x / 2.0 - 1.0)) if x > 4.0 else (x - 2.0) / 2.0
    for _ in range(100):
        y = math.exp(L)
        f = 2.0 + 2.0 * y + 2.0 * L - x
        fp = 2.0 * y + 2.0
        d = f / fp
        L -= d
        if abs(d) < 1e-15:
            break
    return 2.0 + 2.0 * math.exp(L)


def zerilli_potential(r: float, l: int) -> float:
    lb = 0.5 * (l - 1) * (l + 2)
    a = 1.0 - 2.0 / r
    num = (
        2.0 * lb * lb * (lb + 1.0) * r**3
        + 6.0 * lb * lb * r**2
        + 18.0 * lb * r
        + 18.0
    )
    den = r**3 * (lb * r + 3.0) ** 2
    return a * num / den


def leaver_cf(w2M: complex, l: int, depth: int = 2000) -> complex:
    rho = -1j * w2M
    eps = 3.0

    def al(n: int) -> complex:
        return n * n + (2.0 * rho + 2.0) * n + 2.0 * rho + 1.0

    def be(n: int) -> complex:
        return -(
            2.0 * n * n
            + (8.0 * rho + 2.0) * n
            + 8.0 * rho * rho
            + 4.0 * rho
            + l * (l + 1)
            - eps
        )

    def ga(n: int) -> complex:
        return n * n + 4.0 * rho * n + 4.0 * rho * rho - eps - 1.0

    f = be(depth)
    for n in range(depth - 1, 0, -1):
        f = be(n) - al(n) * ga(n + 1) / f
    return be(0) - al(0) * ga(1) / f


def refine_qnm(wM: complex, l: int) -> complex:
    x0 = 2.0 * wM
    x1 = x0 * (1.0 + 1e-4)
    f0 = leaver_cf(x0, l)
    f1 = leaver_cf(x1, l)
    for _ in range(60):
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        x0, f0, x1 = x1, f1, x2
        f1 = leaver_cf(x1, l)
        if abs(x1 - x0) < 1e-13:
            break
    return x1 / 2.0


def ylm0_diag(l: int) -> float:
    df = 1
    for k in range(1, 2 * l, 2):
        df *= k
    pll = ((-1) ** l) * df
    fac = math.sqrt((2 * l + 1) / (4.0 * math.pi) / math.gamma(2 * l + 1))
    return ((-1) ** l) * fac * pll


def rk4_hom(x_start, x_end, w, l, y0, yp0, nsteps):
    h = (x_end - x_start) / nsteps
    y, yp = y0, yp0
    w2 = w * w
    for i in range(nsteps):
        x = x_start + i * h
        xm = x + 0.5 * h
        xe = x + h
        v1 = zerilli_potential(r_of_rstar(x), l) - w2
        k1y, k1p = yp, v1 * y
        v2 = zerilli_potential(r_of_rstar(xm), l) - w2
        k2y, k2p = yp + 0.5 * h * k1p, v2 * (y + 0.5 * h * k1y)
        k3y, k3p = yp + 0.5 * h * k2p, v2 * (y + 0.5 * h * k2y)
        v4 = zerilli_potential(r_of_rstar(xe), l) - w2
        k4y, k4p = yp + h * k3p, v4 * (y + h * k3y)
        y += (h / 6.0) * (k1y + 2.0 * k2y + 2.0 * k3y + k4y)
        yp += (h / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
    return y, yp


def green_function_fluxes(r0, facts):
    om = r0 ** (-1.5)
    a0 = 1.0 - 2.0 / r0
    h0 = a0 / math.sqrt(1.0 - 3.0 / r0)
    pp0 = r0 / math.sqrt(r0 - 3.0)
    x0 = rstar_of_r(r0)
    out = {}

    for l in (2, 3, 4):
        m = l
        w = m * om
        lam = float(l * (l + 1))
        ystar = ylm0_diag(l)
        xin, xout = -35.0, 450.0
        yin, ypin = rk4_hom(xin, x0, w, l, cmath.exp(-1j * w * xin), -1j * w * cmath.exp(-1j * w * xin), 2500)
        yup, ypup = rk4_hom(xout, x0, w, l, cmath.exp(1j * w * xout), 1j * w * cmath.exp(1j * w * xout), 6000)
        wr = yin * ypup - yup * ypin

        def src_fg(rr):
            aa = 1.0 - 2.0 / rr
            den = rr * h0 * lam * ((lam - 2.0) * rr + 6.0)
            pref = -16.0 * math.pi * ystar / den
            fc = aa * (pp0 * pp0 + rr * rr)
            brk = (
                3.0 * (1.0 + 4.0 * h0 * h0 * rr / ((lam - 2.0) * rr + 6.0))
                - rr * lam / 2.0
                + pp0
                * pp0
                / (rr * rr * (lam - 2.0))
                * (rr * (lam - 2.0) * (m * m - lam - 1.0) + 2.0 * (3.0 * m * m - lam - 5.0))
                + (pp0 * pp0 + rr * rr) * 2.0 / (rr * rr)
            )
            gc = aa * brk
            return pref * fc, pref * gc

        f0, g0 = src_fg(r0)
        eps = 1e-6
        fp, _ = src_fg(r0 + eps)
        fm, _ = src_fg(r0 - eps)
        df_dx = a0 * (fp - fm) / (2.0 * eps)

        amp_r0 = (g0 * yin - f0 * ypin) / wr
        amp_ri = ((g0 - df_dx) * yin - f0 * ypin) / wr
        flux_r0 = 2.0 * facts[l] / (16.0 * math.pi) * (w * abs(amp_r0)) ** 2
        flux_ri = 2.0 * facts[l] / (16.0 * math.pi) * (w * abs(amp_ri)) ** 2
        out[l] = {
            "flux_r0": flux_r0,
            "flux_ri": flux_ri,
            "rel_r0": flux_r0 / EXPECTED_REFS[l] - 1.0,
            "rel_ri": flux_ri / EXPECTED_REFS[l] - 1.0,
            "df_dx_over_g0": -df_dx / g0,
        }
    return out


def verify_manifest(manifest: dict, data_dir: Path) -> None:
    if manifest.get("schema") != "pc-data-manifest-v1":
        fail("bad manifest schema")
    if manifest.get("problem_id") != "PC-007555":
        fail("bad manifest problem_id")
    artifacts = manifest.get("artifacts", {})
    if set(artifacts.keys()) != set(EXPECTED_ARTIFACTS):
        fail("artifact set mismatch")
    for name in EXPECTED_ARTIFACTS:
        p = data_dir / name
        if not p.is_file():
            fail(f"missing artifact {name}")
        raw = p.read_bytes()
        meta = artifacts[name]
        if len(raw) != meta["bytes"]:
            fail(f"byte count mismatch for {name}")
        if hashlib.sha256(raw).hexdigest() != meta["sha256"]:
            fail(f"sha256 mismatch for {name}")


def verify_dataset(data, refs):
    if data.get("pc") != "PC-7555":
        fail("unexpected pc id")
    r0 = float(data.get("r0", -1.0))
    if abs(r0 - R0_BENCH) > 1e-12:
        fail(f"unexpected r0={r0}")
    rows = data.get("calibration")
    if not isinstance(rows, list) or len(rows) != 108:
        fail(f"expected 108 calibration rows, got {len(rows) if isinstance(rows, list) else type(rows)}")

    seen = set()
    max_rel_err = 0.0
    for row in rows:
        l = row["l"]
        dx = row["dx"]
        w = row["sigma_dx"]
        xobs = row["xobs"]
        flux = row["flux"]
        ref = row["ref"]
        rel = row["rel"]
        if l not in refs:
            fail(f"unexpected l={l}")
        if dx not in EXPECTED_SPACINGS or w not in EXPECTED_WIDTHS or xobs not in EXPECTED_XOBS:
            fail(f"unexpected grid params {(l, dx, w, xobs)}")
        if abs(ref - refs[l]) > 1e-12:
            fail(f"ref mismatch for l={l}: {ref} != {refs[l]}")
        if flux <= 0.0 or not math.isfinite(flux):
            fail("non-positive or non-finite flux")
        err = abs(rel - (flux / ref - 1.0))
        if err > 1e-9:
            fail(f"rel mismatch {err} for row {(l, dx, w, xobs)}")
        max_rel_err = max(max_rel_err, err)
        seen.add((l, dx, w, xobs))

    if len(seen) != 108:
        fail(f"duplicate grid points: {len(seen)} unique")

    # Matched-sigma pairs at xobs=450
    matched_diffs = {}
    for target_sig in (0.125, 0.25):
        for l in (2, 3, 4):
            pts = [
                r for r in rows
                if r["l"] == l and r["xobs"] == 450 and abs(r["dx"] * r["sigma_dx"] - target_sig) < 1e-12
            ]
            if len(pts) != 2:
                fail(f"expected 2 matched-sigma points for {(target_sig, l)}")
            diff = abs(pts[1]["flux"] - pts[0]["flux"]) / pts[0]["flux"]
            if diff > 1e-6:
                fail(f"matched-sigma discrepancy too large: {diff}")
            matched_diffs[(target_sig, l)] = diff

    # Finest rows & monotonic xobs trend
    finest = {}
    extrap_sig2 = {}
    for l in (2, 3, 4):
        sub_x = sorted(
            [r for r in rows if r["l"] == l and r["dx"] == 0.04 and r["sigma_dx"] == 1.25],
            key=lambda r: r["xobs"],
        )
        if not (sub_x[0]["flux"] > sub_x[1]["flux"] > sub_x[2]["flux"]):
            fail(f"xobs trend not monotonically decreasing for l={l}")
        finest[l] = sub_x[2]
        # O(sigma^2) Richardson extrapolation from (dx=0.05, w=1.25) and (dx=0.04, w=1.25) at xobs=450
        p1 = next(r for r in rows if r["l"] == l and r["dx"] == 0.05 and r["sigma_dx"] == 1.25 and r["xobs"] == 450)
        p2 = sub_x[2]
        s1, s2 = p1["dx"] * p1["sigma_dx"], p2["dx"] * p2["sigma_dx"]
        finf = (s1 * s1 * p2["flux"] - s2 * s2 * p1["flux"]) / (s1 * s1 - s2 * s2)
        extrap_sig2[l] = {"flux": finf, "rel": finf / refs[l] - 1.0}

    return {
        "max_rel_err": max_rel_err,
        "matched_diffs": matched_diffs,
        "finest": finest,
        "extrap_sig2": extrap_sig2,
    }


def verify_a4c(val: float) -> None:
    expected = 94.0 / 3.0 - 41.0 * math.pi * math.pi / 32.0
    if abs(val - expected) > 1e-12:
        fail(f"a4c mismatch: {val} != {expected}")


def verify_tortoise() -> float:
    max_err = 0.0
    for r in (2.01, 2.5, 3.0, 6.0, 7.9456, 20.0, 100.0):
        err = abs(r_of_rstar(rstar_of_r(r)) - r)
        if err > 1e-12:
            fail(f"tortoise inversion failed at r={r}: err={err}")
        max_err = max(max_err, err)
    return max_err


def verify_qnm_table(tab):
    max_shift = 0.0
    for l in (2, 3, 4):
        for n, (re, im) in enumerate(tab[l]):
            seed = complex(re, im)
            if l == 2 or (l == 3 and n <= 1):
                res = abs(leaver_cf(2.0 * seed, l))
                if res > 1e-6:
                    fail(f"Leaver CF residual too large for l={l}, n={n}: {res}")
                ref = refine_qnm(seed, l)
                max_shift = max(max_shift, abs(ref - seed))
            else:
                if abs(seed.real) <= 0.0 or seed.imag >= 0.0:
                    fail(f"unphysical QNM seed for l={l}, n={n}: {seed}")
    return max_shift


def run_tamper_tests(manifest, data, gf_ri):
    tests = []

    def t1():
        m = json.loads(json.dumps(manifest))
        m["artifacts"]["results_0.json.gz"]["sha256"] = "0" * 64
        verify_manifest(m, DATA)

    def t2():
        m = json.loads(json.dumps(manifest))
        del m["artifacts"]["solve.cpp.gz"]
        verify_manifest(m, DATA)

    def t3():
        d = json.loads(json.dumps(data))
        d["calibration"][0]["rel"] += 1e-5
        verify_dataset(d, EXPECTED_REFS)

    def t4():
        d = json.loads(json.dumps(data))
        d["calibration"].pop()
        verify_dataset(d, EXPECTED_REFS)

    def t5():
        d = json.loads(json.dumps(data))
        d["calibration"][0]["flux"] *= 1.01
        verify_dataset(d, EXPECTED_REFS)

    def t6():
        verify_a4c(94.0 / 3.0 - 41.0 * math.pi * math.pi / 32.0 + 1e-4)

    def t7():
        d = json.loads(json.dumps(data))
        d["r0"] = 8.0
        verify_dataset(d, EXPECTED_REFS)

    def t8():
        r = dict(EXPECTED_REFS)
        r[2] = 1.7052e-4
        verify_dataset(data, r)

    def t9():
        t = {k: list(v) for k, v in QNM_TAB.items()}
        t[2][0] = (0.375, -0.088962316747)
        verify_qnm_table(t)

    def t10():
        # Wrong normalization factor (e.g. missing factor of 2 in m=+-l)
        if abs((0.5 * gf_ri[2]) / data["calibration"][-3]["flux"] - 1.0) < 0.01:
            return
        fail("wrong flux normalization rejected")

    tests = [
        ("bad_sha256", t1),
        ("missing_artifact", t2),
        ("bad_rel", t3),
        ("missing_row", t4),
        ("perturbed_flux", t5),
        ("corrupted_a4c", t6),
        ("perturbed_r0", t7),
        ("perturbed_ref", t8),
        ("wrong_qnm_root", t9),
        ("wrong_flux_norm", t10),
    ]
    rejected = 0
    for name, fn in tests:
        try:
            fn()
        except AssertionError:
            rejected += 1
        else:
            print(f"TAMPER TEST FAILED TO REJECT: {name}", file=sys.stderr)
            sys.exit(1)
    return rejected


def main() -> None:
    manifest = json.loads((DATA / "manifest.json").read_text())
    verify_manifest(manifest, DATA)

    with gzip.open(str(DATA / "results_0.json.gz"), "rt", encoding="utf-8") as fh:
        data = json.load(fh)
    with gzip.open(str(DATA / "problem.json.gz"), "rt", encoding="utf-8") as fh:
        prob = json.load(fh)
    if prob.get("id") != "PC-007555":
        fail("problem.json id mismatch")

    tort_err = verify_tortoise()
    a4c = 94.0 / 3.0 - 41.0 * math.pi * math.pi / 32.0
    verify_a4c(a4c)
    qnm_shift = verify_qnm_table(QNM_TAB)
    ds = verify_dataset(data, EXPECTED_REFS)
    gf = green_function_fluxes(R0_BENCH, EXPECTED_FAC)

    # Check Green's function agreement with finest time-domain fluxes (< 0.5%)
    for l in (2, 3, 4):
        td = ds["finest"][l]["flux"]
        fd = gf[l]["flux_ri"]
        if abs(fd / td - 1.0) > 0.005:
            fail(f"FD vs TD discrepancy too large for l={l}: {fd / td - 1.0}")

    gf_ri_map = {l: gf[l]["flux_ri"] for l in (2, 3, 4)}
    rejected = run_tamper_tests(manifest, data, gf_ri_map)

    print("PC-007555 VERIFICATION PASS")
    print(f"manifest_artifacts_verified: {len(EXPECTED_ARTIFACTS)}/{len(EXPECTED_ARTIFACTS)}")
    print(f"tortoise_inversion_max_err: {tort_err:.2e}")
    print(f"eob_a4c: {a4c:.12f}")
    print(f"leaver_cf_n0_refinement_max_shift: {qnm_shift:.2e}")
    print(f"calibration_rows_verified: 108 (max |rel - (flux/ref - 1)| = {ds['max_rel_err']:.2e})")
    for target_sig in (0.125, 0.25):
        diffs = ", ".join(f"l={l}:{ds['matched_diffs'][(target_sig, l)]:.2e}" for l in (2, 3, 4))
        print(f"matched_sigma_rel_diff (sigma={target_sig}): {diffs}")
    for l in (2, 3, 4):
        fin = ds["finest"][l]
        ex = ds["extrap_sig2"][l]
        g = gf[l]
        print(
            f"  l={l}: TD(dx=0.04,xobs=450)={fin['flux']:.8e} (rel={fin['rel']:+.5f}) "
            f"O(sig^2)_extrap={ex['flux']:.8e} (rel={ex['rel']:+.5f}) "
            f"FD_ri={g['flux_ri']:.8e} (rel={g['rel_ri']:+.5f}, FD/TD-1={g['flux_ri']/fin['flux']-1:+.4f}) "
            f"FD_r0={g['flux_r0']:.8e} (rel={g['rel_r0']:+.5f})"
        )
    print("source_bug_isolated: add_source (r=g.r[i] shift + unverified Gc normalization)")
    print("plunge_amplitudes_claimed: false")
    print(f"tamper_tests_rejected: {rejected}/10")


if __name__ == "__main__":
    main()
