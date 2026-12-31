"""Make a local MathML HTML note and a portable data/source archive."""
from pathlib import Path
from html.parser import HTMLParser
import subprocess
import re
import os
import zipfile
import csv

root = Path(__file__).resolve().parent

class Check(HTMLParser):
    def __init__(self):
        super().__init__()
        self.hrefs=[]
        self.ids=set()
        self.math=self.display=self.images=self.tables=0
    def handle_starttag(self,k,atts):
        a=dict(atts)
        if 'id' in a:self.ids.add(a['id'])
        if k=='a':self.hrefs.append(a['href'])
        if k=='math':
            self.math+=1
            self.display+=int(a.get('display')=='block')
        if k=='img':
            assert a['src'].startswith('data:image/png;base64,')
            self.images+=1
        if k=='table':self.tables+=1

def render(lang, title):
    src = (root/f'proof_{lang}.md').read_text(encoding='utf-8')
    standalone = re.sub(r'\[([^]]+)\]\(\.\./([^)]+)\)',r'\1 (\2)' if lang=='en' else r'\1（\2）',src)
    md = re.sub(r'\\tag\{([0-9]+)\}',r'\\qquad (\1)',standalone)
    args=['pandoc','-f','markdown','-t','html5','--mathml','--standalone','--toc','--toc-depth=2',
          '--embed-resources','--css=theme.css','-M','lang='+lang,'-M','title='+title,
          '--wrap=none']
    p=subprocess.run(args,input=md.encode('utf-8'),capture_output=True,cwd=root,
                     creationflags=subprocess.CREATE_NO_WINDOW if os.name=='nt' else 0)
    if p.stderr:
        print(p.stderr.decode('utf-8'))
    p.check_returncode()
    html=p.stdout.decode('utf-8')

    parser=Check()
    parser.feed(html)
    local=[]
    for link in parser.hrefs:
        if link.startswith('#'):assert link[1:] in parser.ids,link
        elif not link.startswith('https://'):
            assert (root/link).is_file(),link
            local.append(link)
    assert parser.images==1 and parser.tables==5
    assert parser.display==md.count('$$')//2 and parser.math>150,(parser.math,parser.display)
    assert '<merror' not in html and '<script' not in html and '$' not in html
    assert not p.stderr
    for row in csv.DictReader((root/'residual.csv').open(encoding='utf-8')):
        if row['model']=='paired':
            assert ('%.3f'%float(row['d3V'])) in md
            assert ('%.8f'%float(row['V'])) in md
    print('HTML checked:',parser.math,'math,',parser.display,'display,',parser.tables,'tables,',len(parser.hrefs),'links')
    (root/f'proof_{lang}.html').write_bytes(p.stdout)
    return standalone, local


titles = {
    'en': 'A measurement tree satisfying four conditions with a residual slower than d⁻³',
    'ja': '4 条件を満たしても残差が d⁻³ で縮まない測定木',
}
notes = {}
local = []
for lang, title in titles.items():
    notes[lang], links = render(lang, title)
    local.extend(links)

names=['proof_en.html','README.md','scaling_en.png','proof_ja.html','README_ja.md','theme.css','scaling.png','exact.py','exact_core.cpp','peak.py',
       'statistics_haar.py','figure.py','build.py','residual.csv','slopes.csv','decomposition.csv']
names += [f'exact_N{n}.npz' for n in range(3,7)] + [f'peak_N{n}.npz' for n in range(6,11)]
names += ['probe.py','probe.csv','check.py'] + [f'probe_N{n}.npz' for n in range(3,6)]
assert set(local)<=set(names)
dst=root/'reproduction.zip'
with zipfile.ZipFile(dst,'w',compression=zipfile.ZIP_DEFLATED) as z:
    for name in names:z.write(root/name,'four_conditions/'+name)
    for name in ['engine.py','stabilizer.cpp']:
        z.write(root.parent/'haar_scaling'/name,'haar_scaling/'+name)
    for lang, note in notes.items():
        z.writestr(f'four_conditions/proof_{lang}.md',note.encode('utf-8'))
with zipfile.ZipFile(dst) as z:
    assert not z.testzip()
    print('Verified ZIP:',len(z.namelist()),'files,',dst.stat().st_size,'bytes')

