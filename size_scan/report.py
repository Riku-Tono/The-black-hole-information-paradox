"""Japanese research note, generated from the final counts (Windows Japanese fonts)."""
from pathlib import Path
import csv
from decimal import Decimal, ROUND_HALF_UP
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics as pm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.pagesizes import A4

W,H=A4
M=39
R=W-M
D=R-M
for alias,f in [('j','meiryo.ttc'),('jb','meiryob.ttc'),('s','segoeui.ttf'),('b','segoeuib.ttf')]:
    pm.registerFont(TTFont(alias,'C:/Windows/Fonts/'+f,subfontIndex=0))
midnight='#112F43'
gray='#466277'
rule='#D3E0E5'
pale='#F0F6F7'
water='#00796F'
sea='#DDF3EE'
sand='#FFF1E8'
rust='#AD481C'
blue='#32559A'
white='#FFFFFF'

def read(path):
    with path.open(encoding='utf8') as f:
        return list(csv.DictReader(f))
def load(where):
    global full,control,delta
    rows=read(where/'HP_size_summary.csv')
    v=[{k:float(x) if k!='group' and x else x for k,x in r.items()} for r in rows]
    full={int(r['N']):r for r in v if r['group']=='full'}
    control={int(r['N']):r for r in v if r['group']=='receiver3'}
    delta=read(where/'HP_size_intervals.csv')
def pct(v,digits=2):
    value=(100*Decimal(str(v))).quantize(Decimal(1).scaleb(-digits),rounding=ROUND_HALF_UP)
    return f'{value}%'
def ci(r,key='switch'):
    return f"{100*r[key+'_lo']:.2f} - {100*r[key+'_hi']:.2f}"
def fmt(x):
    return f'{x:,.0f}'
def t(x,y,s,size=10,font='j',color=midnight,align='l',limit=None):
    s=str(s)
    w=pm.stringWidth(s,font,size)
    if limit and w>limit:
        print('text too long',s,round(w-limit,1))
    pos=x-{'l':0,'r':w,'c':w/2}[align]
    if pos<12 or pos+w>W-12:print('page overflow',pos,pos+w,s)
    c.setFillColor(HexColor(color))
    c.setFont(font,size)
    c.drawString(pos,H-y,s)
def line(x,y,x1,y1,color=rule,width=.65):
    c.setStrokeColor(HexColor(color))
    c.setLineWidth(width)
    c.line(x,H-y,x1,H-y1)
def box(x,y,w,h,col):
    c.setFillColor(HexColor(col))
    c.rect(x,H-y-h,w,h,fill=1,stroke=0)
def dot(x,y,r,col,ring=False):
    c.setFillColor(HexColor(white if ring else col))
    c.setStrokeColor(HexColor(col))
    c.setLineWidth(1.6)
    c.circle(x,H-y,r,fill=1,stroke=int(ring))
def lines(y,items,size=10.3,leading=17,x=M,color=midnight,width=D,font='j'):
    for s in items:
        t(x,y,s,size,font,color,limit=width)
        y+=leading
def start(num,slug,title,subtitle):
    c.bookmarkPage(str(num))
    c.addOutlineEntry(title,str(num),level=0)
    box(M,27,12,4,water)
    t(M+19,32,'QUANTUM INFORMATION     /     SIZE SCALING',8.6,'b',water)
    t(R,32,slug,8.6,'b',gray,'r')
    line(M,43,R,43)
    t(M,82,title,21.2,'jb',limit=D)
    t(M,107,subtitle,10.2,'j',gray,limit=D)
    line(M,798,R,798)
    t(M,815,'HAYDEN-PRESKILL     /     HAAR UNITARIES',8.4,'b',gray)
    t(R,815,f'0{num}    /    04',8.7,'b',water,'r')
def sub(y,title):
    t(M,y,title,12.4,'jb')
def note(y,items,shade=sea):
    box(M,y,D,17*len(items)+20,shade)
    lines(y+21,items,10.05,17,M+12,midnight,D-24)
def table(y,widths,labels,body,highlight=(),rowh=27,sz=10.7,head=9.0):
    assert abs(sum(widths)-D)<.01
    box(M,y,D,25,midnight)
    x=M
    for i,(w,s) in enumerate(zip(widths,labels)):
        t(x+w/2,y+16.5,s,head,'jb',white,'c',w-3)
        x+=w
    for j,row in enumerate(body):
        top=y+25+j*rowh
        if j%2==0:box(M,top,D,rowh,pale)
        x=M
        for i,(w,s) in enumerate(zip(widths,row)):
            a=i in highlight
            t(x+w/2,top+rowh/2+sz*.34,s,sz,'b' if a or i==0 else 's',water if a else midnight,'c',w-3)
            x+=w
        line(M,top+rowh,R,top+rowh)
def graph(y,h,numbers,series,levels,offset=0):
    left=M+37
    right=R-24
    X=lambda n:left+18+(right-left-36)*(n-min(numbers))/(max(numbers)-min(numbers))
    Y=lambda f:y+h-h*(f-levels[0])/(levels[-1]-levels[0])
    for level in levels:
        line(left,Y(level),right,Y(level))
        t(left-8,Y(level)+3,pct(level,0),9,'s',gray,'r')
    for n in numbers:
        t(X(n),y+h+18,str(n),10.4,'b',midnight,'c')
    t(R,y+h+18,'N',9.6,'b',gray,'r')
    for rows,key,col,tag,ring in series:
        last=None
        for n in numbers:
            if n not in rows or rows[n].get(key,'')=='':continue
            a=rows[n]
            x=X(n)
            cy=Y(a[key])
            if last:line(*last,x,cy,col,1.6)
            if key+'_lo' in a:
                for q in ['_lo','_hi']:
                    vy=Y(a[key+q])
                    line(x,cy,x,vy,col,1.05)
                    line(x-4,vy,x+4,vy,col,1.05)
            dot(x,cy,3.2,col,ring)
            if tag and not (ring and n==numbers[0]):
                dy=(max(0,Y(a.get(key+'_lo',a[key]))-cy)+13 if tag=='below' else
                    min(0,Y(a.get(key+'_hi',a[key]))-cy)-8)
                t(x,cy+dy,pct(a[key],1),9.4,'b',col,'c')
            last=(x,cy)
def legend(y,items):
    x=M
    for name,col,hollow in items:
        dot(x+4,y-3,3.1,col,hollow)
        t(x+14,y,name,9.6,'jb',col)
        x+=pm.stringWidth(name,'jb',9.6)+37
def page1():
    start(1,'01    /    MAIN RESULT','系が大きくなるほど、首位は入れ替わるか',
       '固定 Clifford 復号と、パウリ測定の結果を使える復号で、最適な出力が変わる頻度を測った。')
    lines(148,[f"首位交代率は、出力が 2 本のときの {pct(full[2]['switch'])} から、5 本では {pct(full[5]['switch'])} に上昇した。",
               '4 本で初めて半数を超え、5 本では少なくとも一組の順位が逆転する回路が大半を占めた。'],10.6,18)
    legend(204,[('単独首位が交代',water,False),('少なくとも一組で逆転',blue,True)])
    graph(232,160,[2,3,4,5],[(full,'any_pair',blue,'above',True),(full,'switch',water,'below',False)],[0,.25,.5,.75,1])
    t(M,434,'N は出力の本数。点は実測値、縦線は各首位交代率・逆転率の 95% 信頼区間。線は点を結ぶ補助線。',8.6,'j',gray,limit=D)
    sub(473,'主実験  ｜  各出力候補と早期放射すべてを受信')
    table(489,[43,67,82,81,74,105,D-452],
          ['N','全量子ビット','回路数','交代件数','交代率','95% 区間（%）','一組以上'],
          [[n,2*n,fmt(r['trials']),fmt(r['switch_count']),pct(r['switch']),ci(r),pct(r['any_pair'])] for n,r in full.items()],
          [4],27,10.5,8.8)
    lines(648,[f"全 {fmt(sum(r['trials'] for r in full.values()))} 回路。参照と入力で 1 組、内部と早期放射で N − 1 組のベル対を作る。入力と内部に",
               'Haar 分布のユニタリーを作用させ、同じ回路の N 個の出力を一つずつ評価する。'],9.6,16)
    d=next(r for r in delta if r['group']=='full' and r['N1']=='4' and r['N2']=='5' and r['metric']=='switch')
    note(697,[f"4 本から 5 本への上昇幅は {float(d['difference'])*100:.2f} ポイント。差の 95% 区間は {float(d['lo'])*100:.2f} ～ {float(d['hi'])*100:.2f} ポイント。",
              '5 本の試行数は少ないため、区間は広い。この範囲の結果だけで、大きな系での極限値や',
              'すべての N での単調性を決めることはできない。'])
    c.showPage()
def page2():
    start(2,'02    /    CONTROLS','出力の本数と、選べる候補の数を分ける',
          '同じ回路で候補を 3 本に絞る比較と、復号に使う量子ビットを 3 本に絞る比較を行った。')
    sub(150,'候補だけを 3 本に絞っても、首位交代は増えた')
    lines(177,['早期放射はすべて使い、出力から 3 本を一様に選んで比べる。各回路のすべての三つ組で',
               '交代の有無を判定し、回路内で平均してから、独立な回路間で平均した。'],9.9,17)
    table(213,[50,96,102,112,90,D-450],
        ['N','全候補で交代','3 候補で交代','3 候補の区間（%）','一対の逆転','最下位→首位'],
        [[n,pct(r['switch']),pct(r['random_three']),ci(r,'random_three'),pct(r['random_pair']),pct(r['rise'])]
          for n,r in full.items() if n>=3],[2],27,10.4,8.6)
    lines(345,['「一対」は無作為に選んだ 2 出力の逆転率。「最下位→首位」は全候補で比較したときの割合。'],9.2,16,color=gray)
    note(367,[f"4 出力の全候補での交代率は {pct(full[4]['switch'])}。候補を 3 本に絞ると {pct(full[4]['random_three'])} まで下がる。",
              f"それでも 3 出力の {pct(full[3]['switch'])} より {100*(full[4]['random_three']-full[3]['switch']):.2f} ポイント高い。候補の増加だけでは説明しきれない。"])
    sub(462,'受信側を 3 量子ビットに制限するとどうなるか')
    lines(487,['各候補に早期放射の最初の 2 本だけを加え、残りは使わない。N = 3 では主実験と一致し、',
               'N = 4, 5 では主実験と同じ回路で再計算した。N = 6 ～ 8 はこの制約の下だけで測定した。'],9.9,17)
    table(526,[46,76,86,77,115,D-400],
        ['N','回路数','交代件数','交代率','95% 区間（%）','3 候補で交代'],
        [[n,fmt(r['trials']),fmt(r['switch_count']),pct(r['switch']),ci(r),pct(r['random_three'])] for n,r in control.items()],
        [3],23,10.2,8.8)
    lines(718,[f"5 出力では、早期放射を全 4 本使うと {pct(full[5]['switch'])}、2 本だけ使うと {pct(control[5]['switch'])}。",
               '受信できる範囲によっても交代率は変わる。制約を設けた実験から、全早期放射を使う場合の',
               '6 出力以上の値を推定したり、その上限や下限を決めたりすることはできない。'],9.9,17)
    c.showPage()
def page3():
    start(3,'03    /    FIDELITY','首位交代が増える一方で、得られる差は縮む',
          '固定復号で選んだ出力を、測定ありの復号でも使い続けたときの損失を調べた。')
    sub(150,'交代した回路で、選び直すとどれだけ改善するか')
    lines(177,['固定復号の首位を j とし、測定ありの最高忠実度から、測定ありでの j の忠実度を引く。',
               'この差は、測定を許可したこと自体の効果を含まず、出力を選び直す効果を表す。'],10,17)
    for n,r in full.items():
        yy=224+33*(n-2)
        t(M,yy+11,f'{n} 出力',9.7,'jb')
        v=r['median_switch_loss']
        box(M+60,yy,340,14,pale)
        box(M+60,yy,340*v/.04,14,water)
        t(M+410,yy+12,f'{v:.5f}',11.2,'b',water)
    t(M,366,'交代例での改善幅の中央値。横軸は各行共通で 0 から 0.04 まで。忠実度は 0 から 1 の確率。',9.1,'j',gray,limit=D)
    sub(412,'小さな差を除いて数える')
    lines(437,['両方式で首位と次点の差がそれぞれ 0.01 を超える交代と、選び直しによる改善幅が 0.01 を',
               '超える交代を別々に数えた。どちらも分母は、交代しなかった回路を含む全試行数。'],9.9,17)
    table(477,[46,79,121,110,80,D-436],
          ['N','交代率','両首位差 > 0.01','改善幅 > 0.01','固定の最高値','測定の最高値'],
          [[n,pct(r['switch']),pct(r['both_gaps_gt_001']),pct(r['loss_gt_001']),f"{r['mean_fixed_best']:.4f}",f"{r['mean_adapt_best']:.4f}"] for n,r in full.items()],
          [2],27,10.7,8.6)
    lines(637,['右の 2 列は各方式の最高忠実度を全回路で平均した値。測定ありでは全結果を採用する。'],9.2,17,color=gray)
    a=full[5]
    note(666,[f"5 出力で両首位差が 0.01 を超えた交代は {fmt(a['both_gaps_gt_001_count'])} / {fmt(a['trials'])} 件。95% 区間の上端は {pct(a['both_gaps_gt_001_hi'])}。",
              f"一方、選び直しだけで 0.01 を超える改善が得られた回路は {fmt(a['loss_gt_001_count'])} 件あった。"],sand)
    lines(754,['順位そのものが変わる確率と、選択の違いが回収性能に与える影響は、別々に評価する必要がある。'],9.8,17)
    c.showPage()
def page4():
    start(4,'04    /    METHODS','どのように確率を測ったか',
          '各回路の復号忠実度を全探索で求め、乱数で生成した独立な回路の間で頻度を推定した。')
    sub(151,'01   回路と復号')
    lines(178,['N 個の出力を持つユニタリーを、複素ガウス行列の QR 分解と対角位相の補正で Haar 分布',
               'から生成した。入力は 1 量子ビット。参照と復号出力へのベル射影確率を忠実度 F とした。',
               '固定方式は、受信ビット上で反交換する論理 X, Z の全候補と符号を比較する。測定ありでは',
               'パウリの積を測り、各結果の後で次の測定軸と Clifford 補正を別々に選ぶ。全分岐を採用し、',
               '測定結果の有限ショットによる誤差は含めない。'],9.9,16.5)
    sub(286,'02   適応的な測定の全探索')
    lines(313,['可換で独立な既測定パウリの生成する部分空間と、その測定結果で枝をまとめた。残りが',
               '論理 1 量子ビットになった段階で、24 通りの Clifford 回転と、さらに 1 軸を測って結果に',
               '応じたパウリ固有状態を返す方法を比較した。各候補測定の両結果の寄与を足してから、',
               'その段階で最大の測定を採用する。この手順を初期状態まで繰り返した。'],9.9,16.5)
    table(390,[63,123,151,D-337],['受信本数','固定の軸と符号','論理 1 本を残す可換群','結果の符号も区別した枝'],
          [[n,fmt(2*(4**n-1)*4**n),fmt(q),fmt(q*2**(n-1))] for n,q in enumerate([15,315,11475,782595],2)],
          [],22,10.3,8.7)
    sub(532,'03   判定と区間推定')
    lines(559,['両方式とも単独首位で、首位の番号が異なる回路を数えた。同点の許容差は 1e-10。今回の',
               '全回路で単独首位が得られた。首位交代などの二項比率には Wilson 区間、独立な 2 比率の',
               '差には Newcombe 区間を使った。部分集合の平均には回路単位の標準誤差を使い、同じ回路の',
               '三つ組を独立標本として数えていない。区間はいずれも個別の 95% 区間。'],9.9,16.5)
    sub(653,'04   数値検算')
    lines(679,['前回の保存標本 80 回路・240 候補の忠実度と一致した。新しい 2 ～ 4 出力の各先頭回路では',
               '密度行列を射影して測定順序を直接列挙した。5 出力の先頭回路では、最初の測定 1,023 通りの',
               '両結果を直接射影し、残りを 4 量子ビットとして解き直した。主実験の検算での最大絶対差は',
               '2.23e-16 未満。全候補の忠実度と生成用の乱数シードを再現用ファイルに保存した。'],9.9,16.5)
    t(M,773,'集計表・検算記録・再現手順は付属の ZIP に収録。旧標本は検算専用で、今回の分母には含めていない。',8.6,'j',gray,limit=D)
    c.showPage()
def main(folder):
    global c
    load(folder)
    (folder/'pdf').mkdir(exist_ok=True)
    c=canvas.Canvas(str(folder/'pdf'/'HP_size_scaling.pdf'),pagesize=A4)
    c.setTitle('系のサイズと最適な放射の順位逆転')
    c.setAuthor('Quantum information | numerical study')
    for page in (page1,page2,page3,page4):
        page()
    c.save()
if __name__=='__main__':
    import sys
    main(Path(sys.argv[1] if len(sys.argv)>1 else 'output'))

