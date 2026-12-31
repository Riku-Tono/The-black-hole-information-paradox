from pathlib import Path
import csv,zipfile,re
from measure import ROOT,OUT
from count_dirs import count
files=[ROOT.parent/p for p in ['README.md','engine.py','run.py','stabilizer.cpp','validate_direct.py','report.py','summarize.py','audit.py','audit.json','check_counts.py']]
files+=[ROOT/p for p in ['README.md','checks.py','larger.py','measure.py','count_dirs.py','directions.md','analysis_ja.md','gaussian.py','overview.py','proof.css','proof.html','proof_html.py','package.py']]
files+=sorted((ROOT.parent/'data').glob('*.npz'))+sorted((ROOT/'data').glob('n*_m3.npz'))
files+=sorted(OUT.glob('*.csv'))+[OUT/'pdf'/'HP_rank_mechanism.pdf']
files=[p for p in files if p.name!='prior80.npz']+[ROOT.parent/'data'/'prior80.npz']
assert all(p.is_file() for p in files)
assert count()['M_A']==57767424
assert len(list(csv.DictReader((OUT/'measurements.csv').open(encoding='utf8'))))==12
html=(ROOT/'proof.html').read_text(encoding='utf8')
assert '<merror' not in html and '<span class="math' not in html and html.count('<math ')>380
for p in re.findall(r'href="([^"]+)"',html):
    if not p.startswith(('#','https:')):assert (ROOT/p).is_file(),p
path=OUT/'HP_rank_analysis.zip'
with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED) as archive:
    for p in files: archive.write(p,p.relative_to(ROOT.parent).as_posix())
with zipfile.ZipFile(path) as archive:
    assert archive.testzip() is None
    for p in files:assert archive.read(p.relative_to(ROOT.parent).as_posix())==p.read_bytes()
    print('verified',len(files),'files',path.stat().st_size,'bytes')

