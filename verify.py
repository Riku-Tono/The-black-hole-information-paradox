"""Verify saved Hayden–Preskill experiments. The full --open-chain suite needs C++17."""
from argparse import ArgumentParser
import csv
import hashlib
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parent
PROJECTS = ("log/verification", "size_scan", "N6exact", "haar_scaling",
            "residual_trials", "residual_scan", "four_conditions")
ONSET_CHECKS = (
    "first_lower", "coarse", "history", "clip", "thirds",
    "synthesis", "shift_barrier", "variable", "minor_numeric",
    "precursors", "cubic", "quadratic", "product", "dilation", "cap",
)


def check_manifest():
    manifest = ROOT / "SHA256SUMS"
    if not manifest.exists():
        print("Source tree (no ZIP manifest).")
        return
    names = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, name = line.split("  ", 1)
        file = (ROOT / name).resolve()
        if not file.is_relative_to(ROOT) or name in names:
            raise ValueError(f"Invalid manifest entry: {name}")
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Changed file: {name}")
        names.add(name)
    if "verify.py" not in names:
        raise ValueError("Incomplete manifest")
    print(f"PASS  SHA-256 of {len(names)} archived files", flush=True)


def run(folder, *args):
    env = dict(os.environ, PYTHONUTF8="1", OPENBLAS_NUM_THREADS="1",
               MKL_NUM_THREADS="1", OMP_NUM_THREADS="1", PYTHONOPTIMIZE="")
    proc = subprocess.run([sys.executable, "-B", *args], cwd=folder, env=env,
                          capture_output=True, encoding="utf-8",
                          creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if proc.returncode or proc.stderr:
        print(proc.stdout, proc.stderr, file=sys.stderr)
    proc.check_returncode()
    print("PASS ", folder.name + "/" + " ".join(args), flush=True)


def check_onset_bounds():
    """Run the finite checks in the follow-up notes using only the standard library."""
    for name in ONSET_CHECKS:
        run(ROOT / "open_chain/exponential", f"check_{name}.py")
    print(f"PASS  {len(ONSET_CHECKS)} checks of onset bounds and phase correlations.", flush=True)


def equivalent(x, y):
    if x == y:
        return True
    try:
        a, b = float(x), float(y)
    except ValueError:
        return x.replace("\\", "/") == y.replace("\\", "/")
    return math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-12)


def compare(work, rel):
    def read(path):
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return list(csv.reader(stream))
    ref, got = read(ROOT / rel), read(work / rel)
    if len(ref) < 2 or len(ref) != len(got) or ref[0] != got[0]:
        raise ValueError(f"{rel}: unexpected header or number of rows")
    for i, (row, copy) in enumerate(zip(ref, got), 1):
        if len(row) != len(copy):
            raise ValueError(f"{rel}:{i}: different column counts")
        for field, x, y in zip(ref[0], row, copy):
            if not equivalent(x, y):
                raise ValueError(f"{rel}:{i} {field}: expected {x}, got {y}")


def check_projection():
    """Independent regression using centered site scores instead of enumerating pairs."""
    import numpy as np
    with (ROOT / "residual_scan/results/pilot4/residual.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    assert [int(r["N"]) for r in rows] == [2, 3, 4, 5, 6]
    for n, count, r in zip(range(2, 6), (50000, 50000, 20000, 1250), rows):
        files = [f"full_N{n}.npz"] + (["extra_N5.npz"] if n == 5 else [])
        data = []
        for name in files:
            with np.load(ROOT / "haar_scaling/data" / name) as z:
                data.append(np.stack([z["A"], z["Q"]]))
        a, q = np.concatenate(data, axis=1)
        assert a.shape == q.shape == (count, n) and int(r["circuits"]) == count
        h = 4 * (a - a.mean(1, keepdims=True))
        d = q - q.mean(1, keepdims=True)
        beta = (h * d).sum() / (d * d).sum()
        v = 2 * n / (n-1) * np.mean((h-beta*d)**2)
        np.testing.assert_allclose([beta, v, 8**n*v],
                                   [float(r[k]) for k in ("beta", "R", "d3R")],
                                   rtol=1e-10, atol=1e-13)
    assert rows[-1]["status"] == "pilot" and int(rows[-1]["circuits"]) == 4
    print("PASS  Full adaptive regression, N=2..5 (121,250 circuits)", flush=True)


def recompute(work):
    # Start with scripts and samples only. No old output tables or bootstrap caches.
    for folder in PROJECTS:
        for src in (ROOT / folder).rglob("*"):
            if src.suffix not in {".py", ".npz", ".npy"} or "cache" in src.parts:
                continue
            dst = work / src.relative_to(ROOT)
            dst.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(src, dst)
    tables = []
    def batch(folder, args, names):
        run(work / folder, *args)
        for name in names:
            rel = Path(folder) / name
            compare(work, rel)
            tables.append(rel)

    batch("log/verification", ["hp_nonmovable.py", "--csv", "hp_sweep.csv"], ["hp_sweep.csv"])
    batch("size_scan", ["summarize.py"], [f"output/HP_size_{x}.csv"
          for x in ("summary", "intervals", "thresholds")])
    batch("size_scan/analysis", ["measure.py"], [f"results/{x}.csv"
          for x in ("measurements", "differences", "bounds")])
    batch("N6exact", ["inspect_scores.py"], ["state_counts.csv"])
    batch("haar_scaling", ["analysis.py"], [f"results/{x}.csv" for x in
          ("SD", "projection", "slopes", "frame_band", "gaussian", "pilot6", "pilot_interval")])
    run(work / "haar_scaling", "moments.py")
    for pilot in ("2", "4"):
        args = ["scan.py", "--pilot", pilot, "--no-plot"]
        batch("residual_scan", args + (["--audit"] if pilot == "2" else []),
              [f"results/pilot{pilot}/{x}.csv" for x in ("residual", "pilots", "slopes", "trial_data")])
    batch("residual_trials", ["sectors.py"], ["quadratic.csv"])
    batch("four_conditions", ["statistics_haar.py"], ["residual.csv", "slopes.csv", "decomposition.csv"])
    print(f"PASS  {len(tables)} CSV files reproduced in a fresh temporary directory.")


def main():
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--recompute", action="store_true", help="Also rebuild the statistics (requires SymPy)")
    ap.add_argument("--open-chain", action="store_true",
                    help="Also verify the four-site example, lengths, onsets and bounds (C++17)")
    ap.add_argument("--bounds-only", action="store_true",
                    help="Only verify the onset bounds and phase calculations (standard library)")
    ap.add_argument("--manifest-only", action="store_true", help="Only check the extracted ZIP with the standard library")
    args = ap.parse_args()
    if not __debug__:
        ap.error("Run without -O or PYTHONOPTIMIZE so assertions are active.")
    if (args.bounds_only and args.manifest_only) or (
            (args.bounds_only or args.manifest_only) and (args.open_chain or args.recompute)):
        ap.error("Use --bounds-only or --manifest-only on its own.")
    if args.manifest_only and not (ROOT / "SHA256SUMS").is_file():
        ap.error("No SHA256SUMS file. Use --manifest-only in an extracted archive.")
    check_manifest()
    if args.manifest_only:
        return
    if args.bounds_only:
        check_onset_bounds()
        return
    run(ROOT / "log/verification", "hp_recovery.py", "--en")
    run(ROOT / "size_scan", "check_counts.py")
    run(ROOT / "size_scan/analysis", "count_dirs.py")
    check_projection()
    run(ROOT / "four_conditions", "check.py")
    if args.recompute:
        with TemporaryDirectory(prefix="hp-verify-") as tmp:
            recompute(Path(tmp))
    if args.open_chain:
        chain = ROOT / "open_chain"
        run(chain, "example.py")
        run(chain, "run_verify.py", "--small")
        run(chain, "run_verify.py")
        run(chain / "all_lengths", "certificate.py")
        run(chain / "all_lengths", "crosscheck.py")
        run(chain / "exponential", "target.py")
        run(chain / "exponential", "onsets.py")
        check_onset_bounds()
    print("PASS  All requested numerical checks completed.")


if __name__ == "__main__":
    main()
