"""Make the self-contained Japanese analysis with embedded MathML and the measured plot."""
from pathlib import Path
import csv,sys,re,subprocess,os

here=Path(__file__).resolve().parent
root=here.parent
pilot=int(sys.argv[1]) if len(sys.argv)>1 else 4
assert pilot in (2,4)
dest=here/'results'/f'pilot{pilot}'
def read(p):
    return p.read_text(encoding='utf8')
def table(p):
    with p.open(encoding='utf-8',newline='') as stream:
        return list(csv.DictReader(stream))
rows=table(dest/'residual.csv')
quads=table(root/'residual_trials'/'quadratic.csv')
assert len(rows)==len(quads)==5
for row,quad in zip(rows,quads):
    assert int(row['N'])==int(quad['N'])
    if int(row['N'])==6 and pilot==2 and int(quad['circuits'])!=2:continue
    assert int(row['circuits'])==int(quad['circuits'])
    assert abs(float(row['d3R'])-float(quad['d3_resid']))<2e-9
    assert abs(float(row['d3R'])-float(quad['d3_quadratic'])-float(quad['d3_remainder']))<2e-9
lines=['| $N$ | 回路数 | $\\widehat V$ | $d^3\\widehat V$ | 規格化後の 95% 区間 |',
       '|---:|---:|---:|---:|---:|']
for r in rows:
    interval=f"[{float(r['d3R_lo95']):.3f}, {float(r['d3R_hi95']):.3f}]" if r['d3R_lo95'] else '予備値'
    lines.append(f"| {r['N']} | {int(r['circuits']):,} | {float(r['R']):.7g} | {float(r['d3R']):.4f} | {interval} |")
r=rows[-1]
lines.extend(['',f"6 出力の {pilot} 回路の規格化残差は、保存時の丸め誤差だけを考慮すると [{float(r['d3R_rounding_min']):.3f}, {float(r['d3R_rounding_max']):.3f}] に収まる。これは入力相関を所与とした数値誤差の範囲である。母集団の標本誤差を含まない。"])
model=read(root/'haar_scaling'/'model.md').strip()
model=model.replace(r'$\mathbb E s_A$ との違いも集計表に残した。','')
model=model.replace('手順には測定結果に応じた次の測定','手順には最初の任意の多量子ビットパウリ測定、測定結果に応じた次のパウリ測定')
model=model.replace('任意の量子チャネルまで最適化を拡張した場合には、本稿の下界の証明はそのままでは使えない。','一般の非 Clifford ゲートや任意の量子チャネルへの拡張は扱わない。')
text=read(here/'note_template.md').replace('%%MODEL%%',model)
text=text.replace('%%RESULTS%%','\n'.join(lines)).replace('%%PNG%%','residual.png')
assert '%%' not in text
(dest/'residual_proof.md').write_text(text,encoding='utf-8')
css=read(root/'haar_scaling'/'theme.css').replace("QUANTUM INFORMATION     /     HAAR   •   01","QUANTUM INFORMATION     /     HAAR   •   02")
css+='\n#TOC ul{display:grid;grid-template-columns:repeat(auto-fit,minmax(290px,1fr));column-gap:1.5em;padding:.5em}#TOC ul ul{display:none}html{scroll-padding-top:2rem}h2,h3{scroll-margin:1rem}h4{color:#163044}#TOC a{line-height:1.55}math[display=block]{overflow-x:auto}p{overflow-wrap:break-word}\n'
(dest/'theme.css').write_text(css,encoding='utf8')
args=['pandoc','residual_proof.md','-f','markdown','-t','html5','--mathml','--standalone','--toc','--toc-depth=2','--embed-resources','--css=theme.css','-M','lang=ja','-M','title=全早期放射を使う適応復号の残差はどこまで縮むか','--wrap=none']
proc=subprocess.run(args,cwd=dest,capture_output=True,check=True,creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
if proc.stderr:print(proc.stderr.decode('utf8'))
html=proc.stdout.decode('utf8')
assert html.count('<math ')>200 and 'data:image/png' in html
assert not [a for a in re.findall(r'href="#([^"]+)"',html) if 'id="'+a+'"' not in html]
noimage=re.sub(r'data:image/[^"]+','png',html)
for line in noimage.splitlines():
    if '$' in line or 'class="math display"' in line and '<math ' not in line:
        print('Check:',line[:240])
assert '$' not in noimage and '<merror' not in html
print('equations',html.count('<math '),'tables',html.count('<table'),'size',len(proc.stdout))
(dest/'residual_proof.html').write_bytes(proc.stdout)
