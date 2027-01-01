"""Plot the six enclosed onsets. Floating point is only used for display."""
from math import log
from pathlib import Path
from onsets import START, SIZES


def make():
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="420" viewBox="0 0 1060 420" role="img" aria-labelledby="t d">',
           '<title id="t">初回の境界時刻の自然対数と鎖長あたりの値</title>',
           '<desc id="d">鎖長5から10まで。いずれの量も6で下がり、7で上がり、8で下がる。</desc>',
           '<rect width="1060" height="420" rx="14" fill="#f5f8f9"/>',
           '<style>text{fill:#133549;font:17px "Yu Gothic","Meiryo",sans-serif}.title{font-size:21px;font-weight:700}.v{font: bold 17px Consolas,monospace}.tick{fill:#536d7b;font-size:15px}</style>']
    for side, heading, ticks, colour in [
            (0, '初回時刻の自然対数　ln τ<tspan dy="5" font-size="14">N</tspan>', [8, 10, 12, 14, 16], "#036b72"),
            (1, '鎖長あたりの値　(ln τ<tspan dy="5" font-size="14">N</tspan><tspan dy="-5">) / N</tspan>', [1, 1.4, 1.8, 2.2, 2.6], "#a64817")]:
        left = 72 + side*524
        out.append(f'<text x="{left-26}" y="45" class="title">{heading}</text>')
        def y(z):
            return round(338-246*(z-ticks[0])/(ticks[-1]-ticks[0]), 3)
        for v in ticks:
            out.append(f'<path d="M{left},{y(v)}h410" stroke="#c3d3d8"/>')
            out.append(f'<text class="tick" x="{left-14}" y="{y(v)+5}" text-anchor="end">{v:g}</text>')
        for n in SIZES:
            x = left+20+74*(n-5)
            val = log(float(START[n])) / (n if side else 1)
            cy = y(val)
            out.append(f'<text x="{x}" y="366" text-anchor="middle">{n}</text>')
            out.append(f'<path d="M{x},338V{cy}" stroke="{colour}" stroke-width="2" opacity=".35"/>')
            out.append(f'<circle cx="{x}" cy="{cy}" r="7.5" fill="{colour}"/>')
            out.append(f'<text class="v" x="{x}" y="{cy-15}" text-anchor="middle" stroke="#f5f8f9" paint-order="stroke" stroke-width="6">{val:.2f}</text>')
        out.append(f'<text x="{left+205}" y="400" text-anchor="middle">鎖長 N</text>')
    return "\n".join([*out, "</svg>", ""])


if __name__ == "__main__":
    Path(__file__).with_name("log_times.svg").write_text(make(), encoding="utf-8")
