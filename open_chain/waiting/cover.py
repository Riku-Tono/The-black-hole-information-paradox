"""Build the integer verifier in a temporary directory and certify its inputs."""
import os
import shutil
import subprocess
import tempfile
from fractions import Fraction as F
from math import factorial
from pathlib import Path

SOURCE = Path(__file__).with_name("cover.cpp").resolve()
LOW, HIGH, Q = -30, 22, 1 << 58
SIZES = (5, 6, 7, 8)


def nearest(x, d):
    return (2*x+d)//(2*d)


def matrix(n, t, scale):
    """Enclose exp(t K / 2^scale) by a matrix with denominator 2^256."""
    d, unit, order = 2*n, 1 << 256, 56
    step = t/(1 << scale)
    assert 2*abs(step) <= F(1, 2)
    p, q = step.numerator, step.denominator
    mat = [[int(i == j) for j in range(d)] for i in range(d)]
    den = 1
    for k in range(order, 0, -1):
        den *= k*q
        rows = [[0]*d, *mat, [0]*d]
        mat = [[(den if i == j else 0)+p*(rows[i+2][j]-rows[i][j])
                for j in range(d)] for i in range(d)]
    mat = [[nearest(unit*x, den) for x in row] for row in mat]
    error = (2*abs(step))**(order+1)/factorial(order+1) + F(n, unit)
    return mat, error, unit


def square(mat, error, unit):
    assert error < 1
    cols = list(zip(*mat))
    out = [[nearest(sum(a*b for a, b in zip(row, col)), unit)
            for col in cols] for row in mat]
    return out, 3*error+F(len(mat)//2, unit), unit


def tables(n):
    mat, err, unit = matrix(n, F(1, 1 << -LOW), 0)
    yield str(n)
    for p in range(LOW, HIGH+1):
        if p > LOW:
            mat, err, unit = square(mat, err, unit)
        assert err < F(1, 2*Q)
        for col in zip(*mat):
            yield " ".join(str(nearest(x*Q, unit)) for x in col)


def execute(command, work, data=""):
    result = subprocess.run(command, cwd=work, text=True, errors="replace",
                            input=data, capture_output=True,
                            creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
    if result.stderr:
        print(result.stderr, flush=True)
    if result.returncode:
        print(result.stdout, flush=True)
        result.check_returncode()
    return result.stdout


def build(work):
    shutil.copyfile(SOURCE, work/"cover.cpp")
    if os.name != "nt":
        print(execute([os.getenv("CXX", "c++"), "-O3", "-std=c++17", "cover.cpp",
                       "-o", "cover"], work), flush=True)
        return str(work/"cover")
    vcvars = os.getenv("VCVARS64")
    if not vcvars and not shutil.which("cl.exe"):
        for base in ("ProgramFiles", "ProgramFiles(x86)"):
            if not os.getenv(base):
                continue
            vs = Path(os.environ[base])/"Microsoft Visual Studio"
            paths = sorted(vs.glob("*/*/VC/Auxiliary/Build/vcvars64.bat"))
            if paths:
                vcvars = str(paths[-1])
                break
        if not vcvars:
            raise SystemExit("Set VCVARS64 to the path of vcvars64.bat.")
    lines = ["@echo off"]
    if vcvars:
        os.environ["CHAIN_VCVARS"] = str(Path(vcvars).resolve(strict=True))
        lines += ['call "%CHAIN_VCVARS%" >nul', 'if errorlevel 1 exit /b 1']
    lines += ["cl.exe /nologo /std:c++17 /O2 /EHsc /W4 cover.cpp"]
    (work/"build.cmd").write_text("\n".join(lines)+"\n", encoding="ascii")
    print(execute([os.environ["COMSPEC"], "/d", "/c", "build.cmd"], work), flush=True)
    return str(work/"cover.exe")


def cover():
    if not __debug__:
        raise SystemExit("Run without -O.")
    result = {}
    with tempfile.TemporaryDirectory(prefix="chain_cover_") as folder:
        work = Path(folder)
        exe = build(work)
        data = "\n".join(row for n in SIZES for row in tables(n)) + "\n"
        lines = execute([exe], work, data).splitlines()
        assert len(lines) == len(SIZES)
        for n, out in zip(SIZES, lines):
            print(out, flush=True)
            label, size, k, p, count, left, right = out.split()
            assert label == "STOP" and int(size) == n and int(p) == LOW
            assert int(count) > 0 and int(left) > 65536 and int(right) < -65536
            result[n] = F(int(k), 1 << -LOW)
    return result


if __name__ == "__main__":
    print(cover())
