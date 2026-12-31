"""Build the English Markdown and offline MathML report from the original tables."""
import json
import os
import re
import subprocess

from report import R, num, read, root


def interval(r):
    if not r["lo95"]:
        return "—"
    return f"{num(r['lo95'])} to {num(r['hi95'])}"


def fit(r):
    return f"{float(r['ln_slope']):.5f} [{float(r['lo95']):.5f}, {float(r['hi95']):.5f}]"


def source():
    sd = read("SD.csv")
    full = [r for r in sd if r["model"] == "global"]
    control = [r for r in sd if r["model"] == "k3"]
    slope = {(r["model"], r["points"]): r for r in read("slopes.csv")}
    pi = read("pilot_interval.csv")[0]
    a, b = json.loads((R / "C3_minus_C2.json").read_text(encoding="utf8"))
    pilot = num(next(r["S"] for r in full if r["N"] == "6"))
    data = {
        "FULL": "\n".join(
            f"| {r['N']} | {int(r['circuits']):,} | {num(r['S'])} | {interval(r)} | {float(r['d32S']):.4f} |"
            for r in full
        ),
        "FIT": fit(slope["global", "2-5"]),
        "FIT_SMALL": fit(slope["global", "3-5"]),
        "FIT_PILOT": f"{float(slope['global', '2-6_pilot']['ln_slope']):.5f}",
        "DIFF": f"[{a:.4f}, {b:.4f}]",
        "PILOTS": " and ".join(num(r["s"]) for r in read("pilot6.csv")),
        "RANGE": f"[{num(pi['conservative95_lower'])}, {num(pi['deterministic_upper'])}]",
        "COMPARISON": "\n".join(
            f"| {r['N']} | {num(.60 / 2 ** (1.5 * int(r['N'])))} | {pilot + ' (pilot)' if r['N']=='6' else 'Unmeasured'} "
            f"| {int(r['circuits']):,} | {num(r['S'])} | {interval(r)} |"
            for r in control
        ),
        "FITS": "\n".join(
            f"| {r['k']} | {fit(s)} | {float(s['log2_slope']):.5f} | {num(r['sigma'])} | {num(r['sigma_se'])} |"
            for r in read("gaussian.csv")
            for s in [slope["k" + r["k"], "6,8,10,12"]]
        ),
        "FRAMES": "\n".join(
            f"| {r['N']} | {num(r['S_direct'])} | {num(r['gaussian_limit_at_N'])} "
            f"| {num(r['lo_with_SE'])} to {num(r['hi_with_SE'])} |"
            for r in read("frame_band.csv") if r["k"] == "3"
        ),
        "PROJECTION": "\n".join(
            f"| {r['N']} | {num(r['meanD2_theory'])} | {num(r['meanD2'])} | {float(r['rho2']):.1%} "
            f"| {float(r['scaled_projection']):.4f} | {float(r['scaled_residual']):.4f} |"
            for r in read("projection.csv") if int(r["N"]) <= 5
        ),
    }
    template = (root / "report_template_en.md").read_text(encoding="utf8")
    return re.sub(r"@([A-Z_]+)@", lambda m: data[m[1]], template)


def main():
    md = source()
    title, body = md.split("\n", 1)
    cmd = [
        "pandoc", "-f", "markdown", "--standalone", "-t", "html5", "--mathml",
        "--toc", "--toc-depth=2", "--css=theme.css", "--embed-resources",
        "-M", "lang=en", "-M", "title=" + title.removeprefix("# "), "--wrap=none",
        "--fail-if-warnings",
    ]
    result = subprocess.run(
        cmd, input=body.encode("utf8"), cwd=root, stdout=subprocess.PIPE, check=True,
        creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
    )
    html = result.stdout.decode("utf8")
    assert html.count("data:image/png;base64,") == 1 and html.count("<table") == 5
    assert html.count('<math display="block"') == md.count("$$") // 2
    assert html.count("<math ") > 180 and "$" not in html and "<merror" not in html
    assert not re.search(r"[\u3040-\u30ff\u4e00-\u9fff]", html)
    assert all(f'id="{anchor}"' in html for anchor in re.findall(r'href="#([^"]+)"', html))
    (root / "calculation_en.md").write_text(md, encoding="utf8", newline="\n")
    (R / "Haar_proof_en.html").write_bytes(result.stdout)
    print("Checked English Haar report:", html.count("<math "), "equations, 5 tables, 1 embedded figure")


if __name__ == "__main__":
    main()
