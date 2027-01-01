"""Reproduce the four-site t=4 comparison, including the half-strength bond."""
from functools import reduce
import os
from pathlib import Path
import shutil
import sys
from tempfile import TemporaryDirectory


def compare():
    import numpy as np
    from engine import Engine, I, X, Z, corr

    def site(p, j):
        return reduce(np.kron, [p if k == j else I for k in range(4)])

    z = [site(Z, j) for j in range(4)]
    h = (sum(site(X, j) for j in range(4)) +
         sum(z[j] @ z[j+1] for j in range(3))) / 2
    solver = Engine(4)
    try:
        scores = []
        for strength in (0, 0.5):
            eig, v = np.linalg.eigh(h + strength * (z[3] @ z[0]) / 2)
            u = (v * np.exp(-4j * eig)) @ v.conj().T
            np.testing.assert_allclose(u @ u.conj().T, np.eye(16), atol=1e-12)
            x = solver.solve(corr(u[None], 4), fast=False)[0]
            print(f"Bond 3-0 relative strength {strength}, t=4")
            print("output   fixed      adaptive")
            for j, (fixed, adaptive) in enumerate(x):
                print(f"{j:3d}    {fixed:.8f}  {adaptive:.8f}")
            scores.append(x)
    finally:
        solver.close()
    chain, weak = scores
    np.testing.assert_allclose(chain, [[.51772440, .51772440], [.46765232, .57126283],
                                       [.54222885, .72680801], [.56502212, .56502212]],
                               rtol=0, atol=6e-9)
    np.testing.assert_allclose(weak[3], [.4297448165, .5957397074], rtol=0, atol=6e-11)
    np.testing.assert_array_equal(chain.argmax(axis=0), [3, 2])
    print(f"Open chain, adaptive output 2 vs 3: {100*(chain[2,1]-chain[3,1]):.6f} pp")
    print(f"Weak link, adaptive vs fixed at 3: {100*(weak[3,1]-weak[3,0]):.6f} pp")
    print("PASS: four-site example")


def main():
    from run_verify import msvc, run
    source = Path(__file__).resolve().parents[1] / "haar_scaling"
    with TemporaryDirectory(prefix="hp_example_") as folder:
        work = Path(folder)
        for name in ("engine.py", "stabilizer.cpp"):
            shutil.copyfile(source / name, work / name)
        shutil.copyfile(__file__, work / "example.py")
        if os.name == "nt":
            msvc(work, "cl.exe /nologo /LD /EHsc /O2 /std:c++17 /fp:precise "
                 "stabilizer.cpp /link /OUT:stabilizer.dll")
        else:
            run([os.getenv("CXX", "c++"), "-std=c++17", "-O3", "-fPIC", "-shared",
                 "stabilizer.cpp", "-o", "stabilizer.so"], work)
        # Exit the worker before deleting its loaded DLL on Windows.
        run([sys.executable, "-B", "-c", "from example import compare; compare()"], work)


if __name__ == "__main__":
    main()
