"""Extend the existing N=6 series without modifying the original data."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "1"
from pathlib import Path
import sys
import time
import numpy as np

dest = Path(__file__).resolve().parent
orig = dest.parent / "N6exact"
sys.path.insert(0, str(orig))
from run6 import solve, bound, corr, haar

seed = 26617001
rng = np.random.default_rng(seed)
for i in range(4):
    u = haar(rng, 1, 6)
    path = (orig if i < 2 else dest) / f"trial{i}.npz"
    scores = []
    if path.exists():
        with np.load(path) as old:
            np.testing.assert_allclose(u[0], old["u"], rtol=0, atol=1e-11)
            scores = list(old["scores"])
    if i < 2:
        assert len(scores)==6
    if len(scores) == 6:
        print("verified seed",i, flush=True)
        continue
    coefficients = corr(u,6)[0]
    for j in range(len(scores),6):
        print("start",i,j,time.asctime(),flush=True)
        s = solve(6,coefficients[j])[0]
        scores.append(s)
        temp = dest/f"progress_{i}.npz"
        np.savez(temp,seed=seed,u=u[0],scores=scores,bound=bound(6))
        temp.replace(path)
        print("saved",i,j,s,time.asctime(),flush=True)
