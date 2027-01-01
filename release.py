"""Build the bilingual research archive from an explicit list of public files."""
from argparse import ArgumentParser
import hashlib
from html.parser import HTMLParser
import os
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tempfile
from urllib.parse import unquote
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

ROOT = Path(__file__).resolve().parent
ARCHIVE = ROOT / "reproduction.zip"
PREFIX = "hayden-preskill/"
FLAGS = getattr(subprocess, "CREATE_NO_WINDOW", 0)


class Links(HTMLParser):
    def __init__(self):
        super().__init__()
        self.targets = []
        self.ids = set()

    def handle_starttag(self, tag, attrs):
        attrs = dict(attrs)
        if "id" in attrs:
            self.ids.add(attrs["id"])
        if tag == "a" and "href" in attrs:
            self.targets.append(attrs["href"])
        if tag == "img" and not attrs["src"].startswith("data:image/"):
            raise ValueError("Expected an embedded figure")


def check_links(path, data, files):
    html = path.suffix == ".html"
    if html:
        if "<merror" in data or "<script" in data:
            raise ValueError(f"{path}: unexpected script or invalid MathML")
        parser = Links()
        parser.feed(data)
        links = parser.targets
    else:
        links = re.findall(r"\]\(([^()\n]+)\)", data)
    for target in links:
        if target.startswith(("https://", "http://", "%%")):
            continue
        if target.startswith("#"):
            if html and unquote(target[1:]) not in parser.ids:
                raise ValueError(f"{path}: unresolved anchor {target}")
            continue
        resolved = (ROOT / path.parent / unquote(target.split("#")[0])).resolve()
        if resolved.relative_to(ROOT).as_posix() not in files:
            raise ValueError(f"{path}: missing archive target {target}")


def render_notes(guides_only=False):
    if not guides_only:
        for project, script in (("haar_scaling", "report_en.py"), ("four_conditions", "build.py")):
            subprocess.run([sys.executable, "-B", script], cwd=ROOT / project,
                           check=True, creationflags=FLAGS)
    titles = {
        "VERIFICATION": "Verification and reproduction",
        "VERIFICATION_ja": "検証と再現の手順",
        "open_chain/exponential/synthesis_en": "What must happen before adaptive decoding first helps?",
        "log/verification/HP_recovery_notes_en": "When measurement reverses the preferred output",
        "log/verification/HP_nonmovable_en": "Ranking reversals beyond rotations on early radiation",
        "size_scan/analysis/analysis_en": "Recovery fidelity and rank reversals across radiation sites",
        "size_scan/analysis/directions_en": "Counting directions for a three-qubit receiver",
        "residual_scan/results/pilot2/residual_proof_en": "Residuals in adaptive decoding with all early radiation (two-circuit pilot)",
        "residual_scan/results/pilot4/residual_proof_en": "Residuals in adaptive decoding with all early radiation",
        "residual_followup/analysis_en": "Residuals and changes of optimal measurement",
        "tree_correlation/tree_overlap_en": "Optimal tree overlap and divergence of the scaled residual",
    }
    for stem, title in titles.items():
        if guides_only and not (stem.startswith("VERIFICATION") or stem.endswith("/synthesis_en")):
            continue
        src = ROOT / (stem + ".md")
        css = src.parent / "theme.css"
        if not css.exists():
            css = ROOT / "size_scan/analysis/proof.css"
        body = src.read_text(encoding="utf-8").lstrip()
        if body.startswith("# "):
            title, body = body[2:].split("\n", 1)
        for name in ("directions_en", "HP_recovery_notes_en", "HP_nonmovable_en",
                     "VERIFICATION", "VERIFICATION_ja", "open_chain/exponential/synthesis_en",
                     "open_chain/exponential/onset_bias_ja", "synthesis_ja", "onset_bias_ja"):
            body = body.replace(f"]({name}.md)", f"]({name}.html)")
        body = re.sub(r"\\tag\{(\d+)\}", r"\\qquad (\1)", body)
        lang = "ja" if stem.endswith("_ja") else "en"
        cmd = ["pandoc", "-f", "markdown", "-t", "html5", "--mathml", "--standalone",
               "--toc", "--toc-depth=2", "--embed-resources", "--css=" + str(css),
               "-M", "lang=" + lang, "-M", "title=" + title, "--wrap=none", "--fail-if-warnings"]
        result = subprocess.run(cmd, input=body.encode("utf-8"), stdout=subprocess.PIPE,
                                cwd=src.parent, check=True, creationflags=FLAGS)
        html = result.stdout.decode("utf-8")
        if "$" in html or "<merror" in html or html.count('<math display="block"') != body.count("$$")//2:
            raise ValueError(f"Check math in {stem}")
        # Pandoc on Windows emits CRLF and may pad its syntax-highlighting CSS.
        html = re.sub(r"(?m)^(code span\.[^\n]+?})[ \t]+$", r"\1", html.replace("\r\n", "\n"))
        src.with_suffix(".html").write_text(html, encoding="utf-8", newline="\n")
        print(stem, html.count("<math "), "expressions")


def payload(name, files):
    src = ROOT / name
    if not src.resolve().is_relative_to(ROOT) or src.is_symlink():
        raise ValueError(name)
    data = src.read_bytes()
    # Keep the same bytes in a Windows checkout, a GitHub archive and the ZIP.
    if src.suffix in (".py", ".cpp", ".md", ".html", ".css", ".txt", ".json", ".svg") or name in (".gitignore", ".gitattributes"):
        # Some legacy HTML was saved with doubled CRs. Normalize in one pass.
        data = re.sub(rb"\r+\n", b"\n", data)
    elif src.suffix == ".cmd":
        data = data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
    if name in ("README.md", "README_ja.md"):
        # The extracted package has a per-file manifest instead of a nested ZIP.
        data = re.sub(r"\[[^\]]+\]\((?:https://[^)\s]+/)?reproduction\.zip\) · \[SHA-256\]\(reproduction\.zip\.sha256\)",
                      "[SHA-256](SHA256SUMS)", data.decode("utf-8")).encode("utf-8")
    if src.suffix in (".html", ".md"):
        check_links(Path(name), data.decode("utf-8"), files)
    return data


def build():
    names = (ROOT / "release-files.txt").read_text(encoding="utf-8").splitlines()
    files = set(names) | {"SHA256SUMS"}
    if len(files) != len(names)+1 or not {"README.md", "README_ja.md", "verify.py"} <= files:
        raise ValueError("Duplicate entries or missing files in release-files.txt")
    manifest = []
    with tempfile.TemporaryDirectory(dir=ROOT) as temp:
        tmp = Path(temp) / ARCHIVE.name
        with ZipFile(tmp, "w") as z:
            for name in sorted(names):
                path = PurePosixPath(name)
                if path.is_absolute() or ".." in path.parts or "\\" in name or ":" in name:
                    raise ValueError(name)
                data = payload(name, files)
                manifest.append(hashlib.sha256(data).hexdigest() + "  " + name + "\n")
                z.writestr(ZipInfo(PREFIX + name), data, compress_type=ZIP_DEFLATED)
            z.writestr(ZipInfo(PREFIX + "SHA256SUMS"), "".join(manifest).encode("utf-8"),
                       compress_type=ZIP_DEFLATED)
        with ZipFile(tmp) as z:
            if z.testzip() or set(z.namelist()) != {PREFIX + f for f in files}:
                raise ValueError("Archive validation failed")
        tmp.replace(ARCHIVE)
    digest = hashlib.sha256(ARCHIVE.read_bytes()).hexdigest()
    ARCHIVE.with_suffix(".zip.sha256").write_text(f"{digest}  {ARCHIVE.name}\n", encoding="ascii", newline="\n")
    print(f"{ARCHIVE.name}  {len(files)} files, {ARCHIVE.stat().st_size} bytes\nSHA-256  {digest}")


if __name__ == "__main__":
    ap = ArgumentParser(description=__doc__)
    ap.add_argument("--html", action="store_true", help="Regenerate English reports first using Pandoc")
    ap.add_argument("--guides", action="store_true", help="Regenerate the verification guides and English onset overview")
    args = ap.parse_args()
    if args.html or args.guides:
        render_notes(guides_only=not args.html)
    build()
