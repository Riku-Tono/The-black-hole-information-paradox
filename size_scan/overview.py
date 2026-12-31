"""Compact pair of data plots for sharing the full-receiver result."""
from pathlib import Path
from reportlab.pdfgen import canvas
import report as r
import sys
def draw(output):
    r.load(output)
    r.W,r.H=790,334
    r.M,r.R=26,764
    r.c=canvas.Canvas('tmp/pdfs/overview.pdf',pagesize=(r.W,r.H))
    r.c.setTitle('首位の交代率と選び直しの効果')
    r.box(0,0,r.W,r.H,'#FFFFFF')
    r.t(25,24,'HAAR     /     FULL RECEIVER',9.2,'b',r.water)
    r.t(764,24,'早期放射はすべて受信  ｜  N は出力の本数',9.0,'jb',r.gray,'r')
    r.line(25,34,764,34)
    r.line(394,51,394,283)
    r.t(25,66,'首位が変わる確率',15.3,'jb')
    r.t(417,66,'選び直しで増える忠実度',15.3,'jb')
    r.t(25,86,'全回路に占める割合と 95% 信頼区間',9.6,'j',r.gray)
    r.t(417,86,'首位が変わった回路での中央値',9.6,'j',r.gray)
    for panel in [0,1]:
        x0=25+panel*392
        left=x0+40
        right=x0+342
        y0=252
        top=116
        scale=[.8,.04][panel]
        def Y(f):return y0-(y0-top)*f/scale
        def X(n):return left+22+(right-left-44)*(n-2)/3
        for k in range(5):
            f=k*scale/4
            r.line(left,Y(f),right,Y(f))
            r.t(left-8,Y(f)+3.5,(f'{f:.2f}' if panel else r.pct(f,0)),9.5,'s',r.gray,'r')
        last=None
        color=r.water if panel==0 else r.rust
        for n,b in r.full.items():
            x=X(n)
            r.t(x,271,n,11,'b',r.gray,'c')
            val=b['switch' if panel==0 else 'median_switch_loss']
            y=Y(val)
            if panel==0:
                if last:r.line(*last,x,y,color,2)
                for edge in ('switch_lo','switch_hi'):
                    ey=Y(b[edge])
                    r.line(x,y,x,ey,color,1.4)
                    r.line(x-5,ey,x+5,ey,color,1.4)
                r.dot(x,y,3.5,color)
                r.box(x-21,Y(b['switch_hi'])-19,42,12,'#FFFFFF')
                r.t(x,Y(b['switch_hi'])-10,r.pct(val),10.6,'b',color,'c')
                last=x,y
            else:
                r.box(x-19,y,38,y0-y,color)
                r.t(x,y-8,f'{val:.5f}',10.6,'b',color,'c')
        r.t(right,271,'N',10,'b',r.gray,'r')
    r.box(25,293,739,27,r.pale)
    r.t(394,311,'同じ回路で固定復号と測定ありの復号を比較。改善幅は、測定ありでの最適出力と固定首位の忠実度差。',10,'j',r.midnight,'c')
    r.c.showPage()
    r.c.save()
if __name__=='__main__':
    Path('tmp/pdfs').mkdir(exist_ok=True,parents=True)
    draw(Path(sys.argv[1] if len(sys.argv)>1 else 'output'))

