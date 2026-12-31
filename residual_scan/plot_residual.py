"""Two-panel chart for scan.py. Uses standard Windows fonts or Noto CJK on Linux."""
from functools import lru_cache
from pathlib import Path
import math

from PIL import Image, ImageDraw, ImageFont


def render(rows, fits, path, draws, en=False):
    scale = 2
    width, height = 1460, 990
    paper = Image.new("RGB", (width * scale, height * scale), "white")
    draw = ImageDraw.Draw(paper)
    ink, muted, grid = "#122F43", "#435F72", "#D6E2E7"
    data, pilot, benchmark = "#006E79", "#B04713", "#8292AA"

    @lru_cache(None)
    def font(size, bold):
        candidates = [
            Path("C:/Windows/Fonts/meiryo" + ("b" if bold else "") + ".ttc"),
            Path("/usr/share/fonts/opentype/noto/NotoSansCJK-" +
                 ("Bold" if bold else "Regular") + ".ttc")]
        if en:
            candidates[:0] = [
                Path("C:/Windows/Fonts/arial" + ("bd" if bold else "") + ".ttf"),
                Path("/usr/share/fonts/truetype/dejavu/DejaVuSans" +
                     ("-Bold" if bold else "") + ".ttf")]
        return ImageFont.truetype(str(next(f for f in candidates if f.exists())), size*scale)

    def xy(x, y):
        return round(scale*x), round(scale*y)

    def label(x, y, s, size=19, color=ink, bold=False, anchor="lm", backdrop=False):
        if backdrop:
            bounds = draw.textbbox(xy(x,y), str(s), font=font(size,bold), anchor=anchor, stroke_width=4)
            draw.rectangle(bounds, fill="white")
        draw.text(xy(x, y), str(s), font=font(size, bold), fill=color, anchor=anchor)

    def line(x, y, x2, y2, color=grid, weight=1.2):
        draw.line([xy(x,y), xy(x2,y2)], fill=color, width=round(weight*scale))

    def dashed(x, y, x2, y2):
        length = math.hypot(x2-x, y2-y)
        for i in range(0, int(length), 16):
            a, b = i/length, min(1, (i+9)/length)
            line(x+a*(x2-x), y+a*(y2-y), x+b*(x2-x), y+b*(y2-y), benchmark, 2.5)

    def dot(x, y, is_pilot=False, radius=7):
        if is_pilot:
            r = radius+2
            draw.polygon([xy(x-r,y), xy(x,y-r), xy(x+r,y), xy(x,y+r)],
                         fill="white", outline=pilot, width=round(2.5*scale))
        else:
            draw.ellipse([xy(x-radius,y-radius), xy(x+radius,y+radius)],
                         fill=data, outline="white", width=round(1.3*scale))

    def signed(x, digits=4):
        return f"{x:.{digits}f}".replace("-", "−")

    def ci(x, y, z):
        line(x,y,x,z,data,2.2)
        for a in (y,z):
            line(x-10,a,x+10,a,data,2.2)

    count = rows[6]["circuits"]
    target = fits[0]["target"]
    label(58, 53, ("Residual after projection with full adaptive decoding" if en else "全早期放射を使う適応復号で、射影後の残差はどう縮むか"), 34, ink, True)
    prefix = ("R estimates the mean squared error after projecting the score difference H onto D. N counts outputs, d = 2" if en else "H = 4(A₁ − A₂) を Q₁ − Q₂ に線形射影し、残差の二乗平均 R を推定。各回路の全地点対を使用。N は出力数、d = 2")
    label(60, 108, prefix, 21, muted)
    label(61+draw.textlength(prefix,font=font(21,False))/scale, 97,"N",15,muted)
    dot(71, 162, radius=9)
    label(94, 162, ("Full optimization" if en else "全手順を最適化"), 19, data, True)
    line(319,162,381,162,data,2.8)
    label(396,162,("Log fit, N = 2–5" if en else "対数回帰  N = 2–5"),19,data)
    dashed(660,162,723,162)
    label(736,162,(f"Reference  −3 ln 2 = {signed(target)}" if en else f"基準の傾き  −3 ln 2 = {signed(target)}"),19,muted)
    dot(1145,162,True,9)
    label(1169,162,(f"Pilot, N = 6 ({count} circuits)" if en else f"予備値  N = 6（{count} 回路）"),19,pilot,True)
    line(56,199,1404,199)
    label(60,242,("Residual R" if en else "残差 R"),24,ink,True)
    label(224 if en else 166,242,("log scale" if en else "対数目盛"),18,muted)
    label(771,242,"d³ R",24,ink,True)
    label(856,242,("linear scale" if en else "線形目盛"),18,muted)
    top,bot=284,639
    for index, (left,right,key) in enumerate(((125,685,"R"),(826,1393,"d3R"))):
        x = lambda n: left+(right-left)*(n-1.65)/4.7
        if index == 0:
            y = lambda v: top+(bot-top)*(-.61-math.log10(v))/4.5
            for i in range(1,6):
                pos = y(10**-i)
                line(left,pos,right,pos)
                label(left-37,pos,"10",19,muted,False,"rm")
                label(left-36,pos-9,"−"+str(i),13,muted)
        else:
            largest = max([rows[n]["d3R_hi95"] for n in range(2,6)]+[rows[6]["d3R"]])
            high = max(12, 2*math.ceil((largest+1)/2))
            y = lambda v: bot-(bot-top)*v/high
            for i in range(0,high+1,2):
                line(left,y(i),right,y(i))
                label(left-16,y(i),i,19,muted,False,"rm")
        for n in range(2,7):
            line(x(n),top,x(n),bot,"#EBF0F3",1)
            label(x(n),bot+26,n,20,ink,True,"mm")
        line(left,top,left,bot,benchmark)
        line(left,bot,right,bot,benchmark)
        label(right+8,bot+26,"N",20,ink,True,"mm")
        if index == 0:
            reference = lambda n: rows[5]["R"]*math.exp(target*(n-5))
            fitted = lambda n: math.exp(fits[0]["ln_intercept"]+fits[0]["slope"]*n)
            dashed(x(2),y(reference(2)),x(6),y(reference(6)))
            line(x(2),y(fitted(2)),x(5),y(fitted(5)),data,2.6)
        for n in range(2,7):
            row = rows[n]
            px, py = x(n), y(row[key])
            if n < 6:
                ci(px,y(row[key+"_lo95"]),y(row[key+"_hi95"]))
            dot(px,py,n==6,8)
            if index == 1:
                pos = py if n == 6 else y(row[key+"_hi95"])
                label(px,pos-22,f"{row[key]:.2f}",19,pilot if n==6 else data,True,"mm",True)

    line(56,707,1404,707)
    label(60,751,("Slope of ln R" if en else "ln R の傾き"),21,ink,True)
    label(60,795,("Circuit bootstrap" if en else "回路単位の"),18,muted)
    label(60,825,("95% interval" if en else "95% 区間"),18,muted)
    for center, fit in zip((429,838,1242), (fits[0],fits[1],fits[4])):
        label(center,749,f"N = {fit['N_min']}–{fit['N_max']}",19,muted,True,"mm")
        label(center,795,signed(fit["slope"]),30,data,True,"mm")
        label(center,843,f"[{signed(fit['slope_lo95'])},  {signed(fit['slope_hi95'])}]",
              19,muted,False,"mm")
    line(56,881,1404,881)
    label(60,919,(f"Bars show 95% intervals from {draws:,} resamples. Some bars lie under markers on the log scale. The dashed line passes through N = 5." if en else f"縦線は {draws:,} 回のブートストラップによる 95% 区間。対数目盛では点と重なる。破線は N = 5 の推定値を通る。"),18,muted)
    counts = (", " if en else "、").join(f"{rows[n]['circuits']:,}" for n in range(2,6))
    label(60,954,(f"We used {counts} circuits for N = 2–5, respectively. The fit and intervals exclude the small N = 6 pilot." if en else f"N = 2–5 の回路数は順に {counts}。N = 6 は少数のため、回帰と区間推定から除外。"),18,muted)
    paper.save(path)


if __name__ == "__main__":
    import csv
    from scan import BOOT

    def read_table(file):
        with file.open(encoding="utf-8") as stream:
            return [{k: int(v) if k in ("N", "N_min", "N_max", "circuits")
                     else float(v) if v and k != "status" else v
                     for k, v in row.items()} for row in csv.DictReader(stream)]

    for samples in (2, 4):
        dest = Path(__file__).resolve().parent / "results" / f"pilot{samples}"
        rows = {row["N"]: row for row in read_table(dest / "residual.csv")}
        render(rows, read_table(dest / "slopes.csv"), dest / "residual_en.png", BOOT, en=True)
