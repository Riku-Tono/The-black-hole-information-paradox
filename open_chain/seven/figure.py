"""Plot the N=7 search window. Bounds come from certificate.py."""
from pathlib import Path
import numpy as np
from search import gain, W4

ROOT = Path(__file__).resolve().parent
ticks = np.arange(26200, 26651)
points = 100*gain((9772221 + ticks[:, None]/100000)*W4)
x = lambda i: 106 + 828*(i-26200)/450
y = lambda v: 375 - 258*v/.005
path = " ".join(f"{x(i):.2f},{y(v):.2f}" for i,v in zip(ticks, points))
svg = ['''<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc" viewBox="0 0 1000 485" width="1000" height="485">
<title id="title">7量子ビット開放鎖の出力6における利得</title>
<desc id="desc">時刻9772221.263から9772221.265までの閉区間で利得は0.001251パーセントポイントより大きい。丸印は二つの方法で検証した時刻。</desc>
<rect width="1000" height="485" fill="#f8fafb"/>
<g font-family="Meiryo, Yu Gothic, sans-serif" font-size="17" fill="#17374b">
<text x="30" y="41" font-size="22" font-weight="bold">適応測定の利得（パーセントポイント）</text>
<rect x="622" y="23" width="30" height="18" fill="#cdebe6"/>
<text x="666" y="39">全時刻で正と証明した区間</text>''',
       f'<rect x="{x(26300)}" y="87" width="{x(26500)-x(26300)}" height="288" fill="#d9f1ed"/>']
for j in range(6):
    pos = y(j*.001)
    svg.append(f'<path d="M106 {pos}H934" stroke="#b6cdd3"/><text x="91" text-anchor="end" y="{pos+6}">{j*.001:.3f}</text>')
for i in range(26200, 26651, 50):
    svg.append(f'<path d="M{x(i)} 375v7" stroke="#567081"/><text x="{x(i)}" text-anchor="middle" y="405">{i/100000:.4f}</text>')
for i in (26300,26500):
    svg.append(f'<path d="M{x(i)} 87V375" stroke="#14877b" stroke-dasharray="4 4"/>')
lo = y(.001251)
xx, yy = x(26400), y(points[200])
svg.extend([f'<path d="M{x(26300)} {lo}H{x(26500)}" stroke="#168174" stroke-width="2" stroke-dasharray="7 5"/>',
            f'<text x="{x(26400)}" text-anchor="middle" y="{lo+26}" fill="#075854">保証下限 0.001251</text>',
            f'<polyline points="{path}" fill="none" stroke="#076566" stroke-linejoin="round" stroke-width="4"/>',
            f'<circle cx="{xx}" cy="{yy:.2f}" r="7" fill="#b94411" stroke="#fff" stroke-width="2"/>',
            f'<path d="M{xx+5} {yy-5:.2f}l44 -54h30" fill="none" stroke="#b94411" stroke-width="1.5"/>',
            f'<text x="{xx+90}" y="{yy-53:.2f}" font-size="18" fill="#983507" font-weight="bold">t = 9772221.264</text>',
            '<text x="520" text-anchor="middle" y="452" font-size="19">時刻 t − 9772221</text></g></svg>'])
(ROOT/'gain.svg').write_text("\n".join(svg)+"\n", encoding='utf-8', newline='\n')
print(f"points={len(ticks)} peak sample={ticks[points.argmax()]/100000:.5f} max={points.max():.8f}")
