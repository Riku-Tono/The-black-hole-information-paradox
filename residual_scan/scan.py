"""Circuit bootstrap for the full adaptive decoder, including a separate N=6 pilot.

Run from any directory with python -B residual_scan/scan.py --pilot 2 (or 4).
NumPy and Pillow are the only external packages. No compiled decoder is loaded.
"""
from pathlib import Path
import argparse
import csv
import math
import os
import sys

sys.dont_write_bytecode = True
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
HAAR = ROOT / "haar_scaling"
sys.path[:0] = [str(HAAR), str(ROOT / "N6exact")]
from projection import Q, pairQ
from engine import haar
from inspect_scores import correlation_max

BOOT = 10000
BOOT_SEED = 637051
PILOT_SEED = 26617001
TARGET = -3 * math.log(2)


def write(path, rows):
    with path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def validate(a, q, n, count):
    assert a.shape == q.shape == (count, n)
    assert np.isfinite(a).all() and np.isfinite(q).all()
    assert ((a >= .25) & (a <= 1)).all() and ((q >= 0) & (q <= 3)).all()


def data(n, audit):
    paths = [HAAR / "data" / f"full_N{n}.npz"]
    if n == 5:
        paths.append(HAAR / "data" / "extra_N5.npz")
    scores, qs = [], []
    for i, p in enumerate(paths):
        with np.load(p) as x:
            a, q = x["A"], x["Q"]
            seed, batch = x["seed"], int(x["batch"])
        validate(a, q, n, 250 if i else {2:50000, 3:50000, 4:20000, 5:1000}[n])
        np.testing.assert_array_equal(seed, [680933, 5] if i else [27010581, n, n])
        if not i:
            with np.load(ROOT / "size_scan" / "data" / f"n{n}_m{n}.npz") as z:
                assert int(z["n"]) == int(z["m"]) == n
                assert int(z["batch"]) == batch
                np.testing.assert_array_equal(seed, z["seed"])
                np.testing.assert_array_equal(a, z["scores"][:, :, 1])
                first = z["first"]
        if audit:
            rng = np.random.default_rng(seed)
            for k in range(0, len(a), batch):
                u = haar(rng, min(batch, len(a)-k), n)
                if not i and not k:
                    np.testing.assert_allclose(u[0], first, atol=1e-11, rtol=0)
                np.testing.assert_allclose(Q(u), q[k:k+batch], atol=1e-11, rtol=0)
            print("Verified all Q against the stored Haar generator seed in", p.name, flush=True)
        scores.append(a)
        qs.append(q)
    return np.concatenate(scores), np.concatenate(qs)


def pilot(count):
    """Only complete, sequentially regenerated draws. Never pool partial output lists."""
    rng = np.random.default_rng(PILOT_SEED)
    rows, scores, qs, errors = [], [], [], []
    for i in range(count):
        path = ROOT / ("N6exact" if i < 2 else "residual_trials") / f"trial{i}.npz"
        with np.load(path) as x:
            assert int(x["seed"]) == PILOT_SEED
            u, a = x["u"], x["scores"]
        assert u.shape == (64, 64) and len(a) == 6
        np.testing.assert_allclose(u, haar(rng, 1, 6)[0], atol=1e-11, rtol=0)
        np.testing.assert_allclose(u.conj().T @ u, np.eye(64), atol=1e-11, rtol=0)
        q = Q(u[None])[0]
        # As in N6exact/inspect_scores.py. Remove the common rounding midpoint.
        scale = 16384
        z = (a * 4 - 1) * scale
        np.testing.assert_array_equal(z, np.rint(z))
        c_max = correlation_max(u)
        delta = 24 * (c_max + 1e-10) * ((1 + 2**-24)**10 - 1)
        eps = 7 / (16 * scale) + delta
        scores.append(a)
        qs.append(q)
        errors.append(eps)
        rows.append(dict(trial=i, seed=PILOT_SEED, file=str(path.relative_to(ROOT)),
                         max_abs_coefficient=c_max, centered_error_bound=eps,
                         **{f"A{j+1}": float(v) for j, v in enumerate(a)},
                         **{f"Q{j+1}": float(v) for j, v in enumerate(q)}))
    a, q = np.stack(scores), np.stack(qs)
    validate(a, q, 6, count)
    return a, q, np.array(errors), rows


def moments(a, q):
    # Combine all unordered site pairs *within each circuit*. Independent sample size = len(a).
    n = a.shape[1]
    j, k = np.triu_indices(n, k=1)
    h = 4 * (a[:, j] - a[:, k])
    z = q[:, j] - q[:, k]
    return np.array([(h*h).mean(1), (h*z).mean(1), (z*z).mean(1)])


def project(means):
    x, y, z = means
    return x - y*y/z


def checks(mom, n):
    # One held-out circuit at a time. Its prediction uses only other circuits.
    x, y, z = mom
    beta = (y.sum()-y)/(z.sum()-z)
    leave_one_out = np.mean(x-2*beta*y+beta**2*z)
    # Unbiased order-two U-statistic using the analytic D^2 moment.
    m = len(y)
    ref = pairQ(2**n)
    u2 = x.mean() - (y.sum()**2 - y@y)/(m*(m-1)*ref)
    return leave_one_out, u2


def bootstrap(mom, n):
    cache = HERE / "cache"
    cache.mkdir(exist_ok=True)
    path = cache / f"boot_{n}_{BOOT_SEED}_{BOOT}.npz"
    if path.is_file():
        with np.load(path) as old:
            if np.array_equal(mom, old["mom"]):
                return old["residual"]
    m = mom.shape[1]
    rng = np.random.default_rng([BOOT_SEED, n])
    draws = np.empty(BOOT)
    block = min(1000, 1000000//m)
    for k in range(0, BOOT, block):
        idx = rng.integers(m, size=(min(BOOT-k, block), m), dtype=np.int32)
        means = np.array([column[idx].mean(1) for column in mom])
        draws[k:k+block] = project(means)
    assert (draws > 0).all()
    np.savez_compressed(path, mom=mom, residual=draws)
    return draws


def estimate(n, a, q, errors=None):
    d = 2**n
    mom = moments(a, q)
    x, y, z = mom.mean(1)
    beta, r = y/z, float(project((x, y, z)))
    rho2 = y*y/(x*z)
    normalized = 32*n/(n-1)*a.var(1).mean()*(1-rho2)
    np.testing.assert_allclose(r, normalized, rtol=2e-13, atol=1e-17)
    if n != 6 or len(a) == 2:
        with (HAAR / "results" / "projection.csv").open(encoding="utf-8") as f:
            old = next(row for row in csv.DictReader(f) if int(row["N"]) == n)
            assert len(a) == int(old["circuits"])
            np.testing.assert_allclose(r*d**3, 32*n/(n-1)*float(old["scaled_residual"])**2,
                                       rtol=2e-13, atol=1e-15)
    loo, u2 = checks(mom, n)
    row = dict(N=n, d=d, circuits=len(a), status="pilot" if n == 6 else "main",
               R=r, R_lo95="", R_hi95="", d3R=r*d**3, d3R_lo95="", d3R_hi95="",
               delta_se_lnR="",
               beta=beta, mean_H2=x, mean_HD=y, mean_D2=z, analytic_D2=pairQ(d),
               rho2=rho2, d3H2=x*d**3, d3projection=y*y/z*d**3,
               R_loo=loo, d3R_loo=loo*d**3, R_unbiased=u2, d3R_unbiased=u2*d**3,
               R_rounding_min="", R_rounding_max="", d3R_rounding_min="", d3R_rounding_max="")
    if errors is None:
        draws = bootstrap(mom, n)
        low, high = np.quantile(draws, [.025, .975])
        row.update(R_lo95=low, R_hi95=high, d3R_lo95=low*d**3, d3R_hi95=high*d**3)
        influence = (mom[0]-2*beta*mom[1]+beta**2*mom[2])/r - 1
        row["delta_se_lnR"] = influence.std(ddof=1)/math.sqrt(len(a))
    else:
        draws = None
        # Orthogonal projection off span(D) contracts the empirical pair RMS.
        err = 4 * math.sqrt(2*n/(n-1)*np.mean(errors**2))
        low, high = max(0, math.sqrt(r)-err)**2, (math.sqrt(r)+err)**2
        row.update(R_rounding_min=low, R_rounding_max=high,
                   d3R_rounding_min=low*d**3, d3R_rounding_max=high*d**3)
    print(f"N={n}, circuits={len(a)}, R={r:.9g}, d^3 R={r*d**3:.7g}, "
          f"d^3 R_LOO={loo*d**3:.7g}, d^3 R_U2={u2*d**3:.7g}", flush=True)
    return row, draws


def slopes(rows, draws):
    for lo, hi in [(2, 5), (3, 5), (2, 3), (3, 4), (4, 5), (5, 6)]:
        ns = np.arange(lo, hi+1)
        w = (ns-ns.mean()) / np.sum((ns-ns.mean())**2)
        def fit(key):
            return w @ np.log([rows[n][key] for n in ns])
        b = fit("R")
        intercept = np.log([rows[n]["R"] for n in ns]).mean() - b*ns.mean()
        out = dict(N_min=lo, N_max=hi, status="main" if hi < 6 else "pilot",
                   slope=b, slope_lo95="", slope_hi95="", target=TARGET,
                   delta_lo95="", delta_hi95="",
                   slope_minus_target=b-TARGET, log2_slope=b/math.log(2),
                   ln_intercept=intercept, slope_loo=fit("R_loo"),
                   slope_unbiased=fit("R_unbiased") if all(rows[n]["R_unbiased"]>0 for n in ns) else "",
                   slope_ln_d3H2=fit("d3H2"),
                   slope_ln_unexplained=w@np.log([1-rows[n]["rho2"] for n in ns]))
        np.testing.assert_allclose(b-TARGET, out["slope_ln_d3H2"]+out["slope_ln_unexplained"],
                                   rtol=1e-12, atol=1e-14)
        if hi < 6:
            low, high = np.quantile(w @ np.log([draws[n] for n in ns]), [.025, .975])
            radius = 1.95996398454*np.linalg.norm(w*[rows[n]["delta_se_lnR"] for n in ns])
            out.update(slope_lo95=low, slope_hi95=high, delta_lo95=b-radius, delta_hi95=b+radius)
        print(f"N={lo}-{hi}: slope={b:.7f} [{out['slope_lo95']}, {out['slope_hi95']}]", flush=True)
        yield out


def run(count, audit, plot=True):
    rows, draws = {}, {}
    for n in range(2, 6):
        rows[n], draws[n] = estimate(n, *data(n, audit))
    a, q, errors, pilot_rows = pilot(count)
    out = HERE / "results" / f"pilot{count}"
    out.mkdir(exist_ok=True, parents=True)
    pilots = []
    for m in range(2, count+1, 2):
        row, _ = estimate(6, a[:m], q[:m], errors[:m])
        pilots.append(row)
    rows[6] = pilots[-1]
    fits = list(slopes(rows, draws))
    write(out / "residual.csv", list(rows.values()))
    write(out / "slopes.csv", fits)
    write(out / "pilots.csv", pilots)
    write(out / "trial_data.csv", pilot_rows)
    if plot:
        from plot_residual import render
        render(rows, fits, out / "residual.png", BOOT)
    print("Results written to", out, flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot", type=int, choices=(2,4), default=2)
    ap.add_argument("--audit", action="store_true", help="Recompute every N=2–5 Q from seed")
    ap.add_argument("--no-plot", action="store_true", help="Regenerate tables without Pillow or system fonts")
    args = ap.parse_args()
    run(args.pilot, args.audit, not args.no_plot)
