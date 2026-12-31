"""Log-linear plot and expanded, linear-scale confidence bars. Uses Pillow for chart drawing."""
import argparse
from pathlib import Path
import math,csv
from functools import lru_cache
from PIL import Image,ImageFont,ImageDraw
ROOT=Path(__file__).resolve().parent
R=ROOT/'results'
def read(f):
    with (R/f).open(encoding='utf8') as a:return list(csv.DictReader(a))
def render(en=False):
    def label(ja, english):
        return english if en else ja
    data=read('SD.csv')
    series=lambda m:[{k:float(v) if v else None for k,v in r.items() if k!='model'} for r in data if r['model']==m]
    glob=series('global')
    ctl=series('k3')
    lines=read('slopes.csv')
    fit=[r for r in lines if r['model']=='k3'][0]
    full=lines[0]
    scale=2
    W,H=1440,1200
    im=Image.new('RGB',(W*scale,H*scale),'white')
    g=ImageDraw.Draw(im)
    ink='#112D42';sub='#4A6476';grid='#D6E2EA';orange='#B74716';teal='#007C7B';faint='#96ABB9';grey='#657589'
    @lru_cache(None)
    def font(h,b):
        choices=['C:/Windows/Fonts/meiryo'+('b' if b else '')+'.ttc','/usr/share/fonts/opentype/noto/NotoSansCJK-'+('Bold' if b else 'Regular')+'.ttc']
        if en:
            choices = [
                'C:/Windows/Fonts/arial' + ('bd' if b else '') + '.ttf',
                '/usr/share/fonts/truetype/dejavu/DejaVuSans' + ('-Bold' if b else '') + '.ttf',
                '/System/Library/Fonts/Supplemental/Arial' + (' Bold' if b else '') + '.ttf',
            ] + choices
        return ImageFont.truetype(next(f for f in choices if Path(f).exists()),h*scale)
    def t(x,y,val,h=20,c=ink,b=False,a='lm'):
        g.text((round(x*scale),round(y*scale)),str(val),font=font(h,b),fill=c,anchor=a)
    def xy(points):return [(round(i*scale),round(j*scale)) for i,j in points]
    def line(points,c=grid,w=1):
        g.line(xy(points),fill=c,width=max(1,round(w*scale)),joint='curve')
    def dash(p1,p2,c,w=2,period=17):
        x,y=p1;u,v=p2;length=math.hypot(x-u,y-v)
        for i in range(0,int(length),period):
            line([(x+(u-x)*r/length,y+(v-y)*r/length) for r in [i,min(length,i+period*.55)]],c,w)
    def dot(x,y,c,r=6,diamond=False):
        if diamond:
            v=[(x-r,y),(x,y-r),(x+r,y),(x,y+r),(x-r,y)]
            g.polygon(xy(v),fill='white');line(v,c,3)
        else:
            g.ellipse(xy([(x-r,y-r),(x+r,y+r)]),fill=c,outline='white',width=2*scale)
    def ci(x,y,z,c,w=7):
        line([(x,y),(x,z)],c,2.4)
        for i in (y,z):line([(x-w,i),(x+w,i)],c,2.3)
    t(64,51,label('早期放射をすべて使うときの、出力地点間の忠実度のばらつき','How fidelity varies across output sites when using all early radiation'),35,ink,True)
    t(66,101,label('同じ Haar 回路の N 地点で標準偏差を取り、回路間で二乗平均平方根を計算。縦軸は対数目盛。','S is the root mean square over Haar circuits of the standard deviation across N sites. The vertical axis is logarithmic.'),21,sub)
    dot(80,157,orange,9);t(99,157,label('全手順を最適化','Full optimization'),20,orange,True)
    dot(339,157,orange,10,True);t(359,157,label('全探索の予備値（2 回路）','Full search, pilot (2 circuits)'),20,orange)
    dash((676,157),(746,157),grey,2.8);t(757,157,label('予想  0.60 × 2','Conjecture  0.60 × 2'),20,grey)
    t(940 if en else 903,147,'−3N/2',15,grey)
    dot(1054,157,teal,9);t(1073,157,label('最後の 3 本を最適化','Optimize final 3 qubits'),20,teal,True)
    l,r,top,bot=144,1326,220,689
    X=lambda n:l+(r-l)*(n-2)/10
    Y=lambda y:top+(bot-top)*(-1-math.log10(y))/5
    for i in range(1,7):
        y=Y(10**-i)
        line([(l,y),(r,y)])
        t(l-33,y,'10',22,sub,False,'rm');t(l-34,y-10,'−'+str(i),14,sub)
    for i in (2,3,4,5,6,8,10,12):
        x=X(i)
        line([(x,top),(x,bot)],'#ECF1F4')
        t(x,bot+25,i,21,sub,True,'mm')
    line([(l,top),(l,bot),(r,bot)],faint,1.5)
    t(r+60,bot+25,'N',22,ink,True,'mm')
    dash((X(2),Y(.6/8)),(X(12),Y(.6/2**18)),grey,3,20)
    for fitrow,a,b,c in [(full,2,5,orange),(fit,6,12,teal)]:
        line([(X(n),Y(math.exp(float(fitrow['ln_intercept'])+n*float(fitrow['ln_slope'])))) for n in (a,b)],c,3)
    for tab,c in [(glob,orange),(ctl,teal)]:
        for m in tab:
            x,y=X(m['N']),Y(m['S'])
            if m['lo95']:ci(x,Y(m['lo95']),Y(m['hi95']),c,11)
            else:
                p=read('pilot_interval.csv')[0]
                lo,hi=Y(float(p['conservative95_lower'])),Y(float(p['deterministic_upper']))
                dash((x,hi),(x,lo),orange,2,9)
                for y0 in (lo,hi):line([(x-8,y0),(x+8,y0)],orange,2)
            dot(x,y,c,10 if m['lo95'] else 12,not m['lo95'])
    t(458,250,label('全探索   N = 2–5','Full search   N = 2–5'),22,orange,True)
    t(458,286,label('ln S の傾き  ','Slope of ln S  ')+f"{float(full['ln_slope']):.4f}".replace('-','−'),22,orange)
    t(929,342,label('最後の 3 本   N = 6, 8, 10, 12','Final 3 qubits   N = 6, 8, 10, 12'),21,teal,True)
    t(929,378,label('ln S の傾き  ','Slope of ln S  ')+f"{float(fit['ln_slope']):.4f}".replace('-','−'),22,teal)
    t(835,637,label('予想の傾き  −1.0397','Conjectured slope  −1.0397'),21,grey,True)
    t(835,670,label('N = 8, 10, 12 の全探索は未測定','No full search at N = 8, 10, 12'),19,grey)
    line([(60,753),(1380,753)],grid,2)
    t(66,799,label('全探索    2','Full search    2'),24,orange,True)
    t(237 if en else 191,786,'3N/2',16,orange,True)
    t(284 if en else 248,799,'× S',24,orange,True)
    t(765,799,label('最後の 3 本    2','Final 3 qubits    2'),24,teal,True)
    t(967 if en else 942,786,'N',16,teal,True)
    t(991 if en else 970,799,'× S',24,teal,True)
    t(66,842,label('破線は予想係数 0.60。N = 6 は回路数不足で除外。','Dashes mark 0.60. The N = 6 pilot has too few circuits to include.'),18,sub)
    t(765,842,label('灰色の縦帯は別の Haar 計算で求めた範囲。','Gray bands show ranges from an independent Haar calculation.'),18,sub)
    band={int(b['N']):b for b in read('frame_band.csv') if b['k']=='3'}
    for tab,c,x1,x2,low,high,ticks,pow in [(glob[:4],orange,148,637,.58,.62,[.58,.59,.60,.61,.62],1.5),(ctl,teal,861,1347,.148,.19,[.15,.16,.17,.18,.19],1)]:
        yy=lambda y:1081-(y-low)*189/(high-low)
        for level in ticks:
            line([(x1,yy(level)),(x2,yy(level))])
            t(x1-16,yy(level),f'{level:.2f}',18,sub,False,'rm')
        if pow>1:dash((x1,yy(.6)),(x2,yy(.6)),grey,2)
        for i,m in enumerate(tab):
            n=int(m['N']);x=x1+(i+.5)/4*(x2-x1)
            q=2**(n*pow)
            if pow==1:
                y,z=[yy(float(band[n][key])*q) for key in ('lo_with_SE','hi_with_SE')]
                g.rectangle(xy([(x-20,z),(x+20,y)]),fill='#BDCDD8')
            ci(x,yy(m['lo95']*q),yy(m['hi95']*q),c,12)
            dot(x,yy(m['S']*q),c,7)
            t(x,1108,str(n),19,sub,True,'mm')
        t(x2+10,1108,'N',18,sub,True,'mm')
    t(66,1160,label('縦線は 95% 区間。白抜きの点のみ保守的な範囲、他は回路単位のブートストラップ。下段は線形目盛。','Bars show 95% intervals. The open diamond uses a conservative bound. Other bars use circuit bootstraps. Lower panels use linear scales.'),18,sub)
    im.save(R/label('Haar_scaling.png','Haar_scaling_en.png'))
    if not en:
        im.resize((1152,960),Image.Resampling.LANCZOS).save(ROOT/'check.png')
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--en', action='store_true', help='render the English figure')
    render(parser.parse_args().en)

