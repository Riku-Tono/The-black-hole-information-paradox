"""Plot the two restricted decoders. Use --lang en for the English edition."""
import argparse
import csv
from functools import lru_cache
from math import log2,hypot
from pathlib import Path
from PIL import Image,ImageDraw,ImageFont

ROOT=Path(__file__).resolve().parent
def render(lang='ja'):
    english=lang=='en'
    def caption(ja,en):
        return en if english else ja
    data=list(csv.DictReader((ROOT/'residual.csv').open(encoding='utf-8')))
    paired,both=([r for r in data if r['model']==k] for k in ('paired','both_F'))
    S=2
    paper=Image.new('RGB',(1410*S,765*S),'white')
    d=ImageDraw.Draw(paper)
    ink,muted,grid,green,orange,slate='#103349','#445F70','#D8E3E8','#007670','#AC481F','#637485'
    @lru_cache(None)
    def font(size,b):
        weight='Bold' if b else 'Regular'
        paths=['C:/Windows/Fonts/meiryo'+('b' if b else '')+'.ttc',
               '/usr/share/fonts/opentype/noto/NotoSansCJK-'+weight+'.ttc']
        if english:
            paths=['C:/Windows/Fonts/arial'+('bd' if b else '')+'.ttf',
                   '/usr/share/fonts/truetype/dejavu/DejaVuSans'+('-Bold' if b else '')+'.ttf',
                   '/System/Library/Fonts/Supplemental/Arial'+(' Bold' if b else '')+'.ttf']+paths
        path=next((p for p in paths if Path(p).is_file()),None)
        if path is None:
            raise FileNotFoundError('No suitable font found. See the figure requirements in the README.')
        return ImageFont.truetype(path,size*S)
    def xy(x,y):return round(S*x),round(S*y)
    def label(x,y,st,size=19,color=ink,b=False,anchor='lm'):
        d.text(xy(x,y),str(st),font=font(size,b),fill=color,anchor=anchor)
    def line(x1,y1,x2,y2,color=grid,w=1):
        d.line([xy(x1,y1),xy(x2,y2)],fill=color,width=round(w*S))
    def dash(x1,y1,x2,y2):
        h=hypot(x2-x1,y2-y1)
        for start in range(0,int(h),14):
            a,b=start/h,min(1,(start+8)/h)
            line(x1+(x2-x1)*a,y1+(y2-y1)*a,x1+(x2-x1)*b,y1+(y2-y1)*b,slate,2.2)
    def marker(x,y,color):
        if color==orange:
            d.polygon([xy(x-7,y),xy(x,y-7),xy(x+7,y),xy(x,y+7)],fill='white',outline=color,width=2*S)
        else:
            d.ellipse([xy(x-6.5,y-6.5),xy(x+6.5,y+6.5)],fill=color,outline='white',width=1*S)
    line(45,24,1365,24,green,5)
    label(45,66,caption('4 条件を満たす測定木で、残差はどう縮むか',
                        'How fast does the residual shrink under the four conditions?'),32,ink,True)
    label(47,113,caption('同じ Haar 回路で出力 2 地点を比較。各サイズで D への回帰をやり直した。',
                         'We compare two output sites on each Haar circuit and refit the regression on D at each size.'),20,muted)
    marker(66,163,green)
    label(86,163,caption('反例（基底測定 ＋ パウリ 1 本）','Counterexample (basis + one Pauli)'),19,green,True)
    marker(495,163,orange)
    label(515,163,caption('対照（両枝とも基底測定）','Control (basis on both branches)'),19,orange,True)
    dash(888,163,939,163)
    label(953,163,caption('N = 3 を通る d の −3 乗の基準線','Reference scaled as 1/d³ from N = 3'),18,slate)
    top,base=260,583
    for side in (0,1):
        left=110+side*689
        right=left+530
        lo,hi=((-18,-7) if not side else (0,8))
        keys=('V','lo95','hi95') if side==0 else ('d3V','d3lo95','d3hi95')
        def xt(n):return left+34+(n-3)*(right-left-68)/3
        def yt(v):return base-(base-top)*(v-lo)/(hi-lo)
        def get(r,key):
            v=float(r[key])
            return v if side else log2(v)
        panel=caption(['A    残差の対数   log₂ V','B    規格化した残差   d³ V'],
                      ['A    Base-2 logarithm of the residual V','B    Scaled residual   d³ V'])
        label(left-49,220,panel[side],23,ink,True)
        for level in (range(-18,-7,2) if not side else range(0,9,2)):
            line(left,yt(level),right,yt(level))
            label(left-15,yt(level),str(level).replace('-','−'),17,muted,False,'rm')
        a=get(paired[0],keys[0])
        dash(xt(3),yt(a),xt(6),yt(a if side else a-9))
        for n in range(3,7):
            label(xt(n),base+24,'N = '+str(n),17,ink,True,'mm')
            label(xt(n),base+50,'{:,}'.format(int(paired[n-3]['circuits']))+caption(' 回',' circuits'),15,muted,False,'mm')
        for series,color,dx in [(both,orange,6),(paired,green,-6)]:
            prev=None
            for r in series:
                n=int(r['N'])
                x=xt(n)+dx
                y,yl,yh=[yt(get(r,k)) for k in keys]
                if prev:line(prev[0],prev[1],x,y,color,2.4)
                prev=x,y
                line(x,yl,x,yh,color,1.8)
                for py in (yl,yh):line(x-5,py,x+5,py,color,1.8)
            for r in series:
                n=int(r['N'])
                x,y=xt(n)+dx,yt(get(r,keys[0]))
                marker(x,y,color)
                if side and color==green:
                    label(x,yt(get(r,'d3lo95'))+21,"%.2f"%float(r['d3V']),17,green,True,'mm')
    line(45,666,1365,666)
    label(49,696,caption('縦線は回路ごとに再抽出した 95% 区間（5,000 回）。重なる点は左右にずらして表示。',
                         'Bars show 95% bootstrap intervals from 5,000 circuit resamples. Points are offset horizontally for clarity.'),17,muted)
    label(49,730,caption('N = 3 では両方式の得点が一致する。ここでの最適化は各方式が許す測定木に限る。',
                         'The scores coincide at N = 3. Each decoder optimizes over its own set of allowed measurement trees.'),17,muted)
    paper.save(ROOT/caption('scaling.png','scaling_en.png'),optimize=True)
    if not english:
        paper.resize((1269,689),Image.Resampling.LANCZOS).save(ROOT/'preview.png')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--lang',choices=('ja','en'),default='ja')
    render(parser.parse_args().lang)
