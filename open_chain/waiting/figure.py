"""Logarithmic plot of certified first-onset times. Run after verify.py."""
from math import log10
from pathlib import Path
from verify import START

def make():
    def x(value):
        return 145 + 258*(log10(value)-4)
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="420" viewBox="0 0 1120 420" role="img" aria-labelledby="ttl desc">',
           '<title id="ttl">最初に利得が正になる境界時刻</title>',
           '<desc id="desc">横軸は物理時刻の対数目盛。N=6 が最も早く、次に 8、5、7 の順。</desc>',
           '<style>text{font-family:"Yu Gothic","Meiryo",sans-serif;fill:#15384b;font-size:20px}.val{font-family:Consolas,monospace;font-size:22px;font-weight:bold}.small{fill:#496371;font-size:17px}</style>',
           '<rect width="1120" height="420" rx="18" fill="#f5f8f9"/>',
           '<text x="44" y="48" font-weight="bold" style="font-size:25px">遠端の適応利得が立ち上がる時刻</text>',
           '<text x="1070" y="48" text-anchor="end" class="small">物理時刻 t  ／  対数目盛</text>']
    for k in range(4, 8):
        coord = x(10**k)
        out += [f'<line x1="{coord}" y1="79" x2="{coord}" y2="350" stroke="#abc3cb" stroke-dasharray="4 5"/>',
                f'<text x="{coord}" y="384" text-anchor="middle" class="small">{10**k:,}</text>']
    for n, time in START.items():
        t = float(time)
        y = 112+68*(n-5)
        shade = "#ae491b" if n == 7 else "#007773"
        out += [f'<text x="44" y="{y+7}" font-weight="bold">N = {n}</text>',
                f'<line x1="117" y1="{y}" x2="920" y2="{y}" stroke="#d8e4e9" stroke-width="2"/>',
                f'<line x1="117" y1="{y}" x2="{x(t):.4f}" y2="{y}" stroke="{shade}" stroke-width="4"/>',
                f'<circle cx="{x(t):.4f}" cy="{y}" r="9" fill="{shade}" stroke="white" stroke-width="2"/>',
                f'<text x="{x(t)+18:.4f}" y="{y+7}" class="val" stroke="#f5f8f9" paint-order="stroke" stroke-width="7">{t:,.6f}</text>']
    out.append('</svg>')
    return "\n".join(out)+"\n"


if __name__ == "__main__":
    Path(__file__).with_name("times.svg").write_text(make(), encoding="utf-8")
