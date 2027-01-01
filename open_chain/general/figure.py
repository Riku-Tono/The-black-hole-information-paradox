"""Make the numerical gain plot. The interval guarantee comes from certificate.py."""
from pathlib import Path
import numpy as np
from search import excess
d=Path(__file__).resolve().parent
t=np.arange(2160,2341)/10000
values=100*np.maximum(0,excess(274631+t))
def x(z):
    return 103+825*(z-.216)/.018
def y(v):
    return 354-257*v/.02
i=np.argmax(values)
print(t[i],values[i],values[0],values[-1])
assert .01774<values[i]<.01775 and t[i]==.2211
path=' '.join(f"{x(a):.2f},{y(b):.2f}" for a,b in zip(t,values))
parts=['''<svg xmlns="http://www.w3.org/2000/svg" role="img" aria-labelledby="title desc" viewBox="0 0 1000 450" width="1000" height="450">
<title id="title">5量子ビット開放鎖の遠端での利得</title>
<desc id="desc">時刻274631.22から274631.23までの区間全体で利得が正。点は反例時刻274631.2211。</desc>
<rect width="1000" height="450" fill="#f9fafb"/>
<g font-family="Meiryo, Yu Gothic, sans-serif" font-size="17" fill="#17374b">
<text x="33" y="41" font-size="22" font-weight="bold">適応測定の利得（パーセントポイント）</text>
<rect x="660" y="23" width="30" height="18" fill="#cdebe6"/>
<text x="702" y="39">正の利得を保証した区間</text>''',
f'<rect x="{x(.22):.2f}" y="97" width="{x(.23)-x(.22):.2f}" height="257" fill="#d9f1ed"/>']
for j in range(5):
    pos=y(.005*j)
    parts.append(f'<path d="M103 {pos}H928" stroke="#b6cdd3"/><text x="90" text-anchor="end" y="{pos+6}">{.005*j:.3f}</text>')
for j in [216,218,220,222,224,226,228,230,232,234]:
    xx=x(j/1000)
    parts.append(f'<path d="M{xx:.2f} 354v7" stroke="#567081"/><text x="{xx:.2f}" text-anchor="middle" y="384">0.{j}</text>')
for j in [.22,.23]:
    xx=x(j)
    parts.append(f'<path d="M{xx:.2f} 97V354" stroke="#14877b" stroke-dasharray="4 4"/>')
xx,yy=x(t[i]),y(values[i])
parts += [f'<polyline points="{path}" fill="none" stroke="#086e6e" stroke-linejoin="round" stroke-width="4"/>',
f'<circle cx="{xx:.2f}" cy="{yy:.2f}" r="6.5" fill="#bb4716" stroke="#fff" stroke-width="2"/>',
f'<path d="M{xx+4:.2f} {yy-6:.2f}l32 -37h25" fill="none" stroke="#bb4716" stroke-width="1.5"/>',
'<text x="412" y="88" font-size="18" fill="#a6380d" font-weight="bold">t = 274631.2211</text>',
'<text x="510" text-anchor="middle" y="426" font-size="19">時刻 t − 274631</text></g></svg>']
(d/'gain.svg').write_text('\n'.join(parts)+'\n',encoding='utf-8',newline='\n')
