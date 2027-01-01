"""Build the N=4 integer certificate or its N=2,3 extension in a temporary directory."""
import argparse
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

SOURCE = Path(__file__).resolve().with_name("verify.cpp")


def run(args, work):
    result = subprocess.run(args, cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            text=True, errors="replace",
                            creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0)
    print(result.stdout, end="", flush=True)
    result.check_returncode()


def msvc(work, command):
    vcvars = os.getenv("VCVARS64")
    if not vcvars and not shutil.which("cl.exe"):
        for base in ("ProgramFiles", "ProgramFiles(x86)"):
            if not os.getenv(base):
                continue
            vs = Path(os.environ[base]) / "Microsoft Visual Studio"
            paths = sorted(vs.glob("*/*/VC/Auxiliary/Build/vcvars64.bat"))
            if paths:
                vcvars = str(paths[-1])
                break
        if not vcvars:
            raise SystemExit("Set VCVARS64 to the path of vcvars64.bat.")
    lines = ["@echo off"]
    if vcvars:
        os.environ["HP_VERIFY_VCVARS"] = str(Path(vcvars).resolve(strict=True))
        lines += ['call "%HP_VERIFY_VCVARS%" >nul', "if errorlevel 1 exit /b 1"]
    lines.append(command)
    (work / "build.cmd").write_text("\n".join(lines) + "\n", encoding="ascii")
    run([os.environ["COMSPEC"], "/d", "/c", "build.cmd"], work)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--small", action="store_true", help="check N=2 and N=3")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="hp_open_chain_") as tmp:
        work = Path(tmp)
        shutil.copyfile(SOURCE, work / SOURCE.name)
        if args.small:
            work = work / "general"
            work.mkdir()
            # small.cpp includes the parent directory's integer interval code.
            shutil.copyfile(SOURCE.parent / "general" / "small.cpp", work / SOURCE.name)
        if os.name == "nt":
            # A fixed batch file keeps installation paths outside the command text.
            msvc(work, "cl.exe /nologo /std:c++17 /O2 /EHsc /W4 verify.cpp")
            exe = work / "verify.exe"
        else:
            exe = work / "verify"
            run([os.environ.get("CXX", "c++"), "-std=c++17", "-O2", "-Wall",
                 "-Wextra", SOURCE.name, "-o", exe.name], work)
        run([str(exe)], work)


if __name__ == "__main__":
    main()
