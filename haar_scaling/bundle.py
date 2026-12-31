"""Bundle without native binaries, caches, or partial runs."""
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
import json,numpy as np
root=Path(__file__).resolve().parent
six=root/'N6exact' if (root/'N6exact').exists() else root.parent/'N6exact'
assert len(json.loads((six/'summary.json').read_text())['trials'])==2
R=root/'results'
out=R/'Haar_reproduction.zip'
with ZipFile(out,'w',compression=ZIP_DEFLATED,compresslevel=6) as z:
    for d in (root,root/'data',R,six):
        for p in sorted(d.iterdir()):
            if p.suffix.lower() not in ('.npy','.npz','.csv','.md','.py','.cpp','.html','.css','.cmd','.png','.json') or p.name=='check.png':continue
            assert '.tmp.' not in p.name
            sub=Path('N6exact')/p.name if d==six else p.relative_to(root)
            z.write(p,sub)
with ZipFile(out) as z:
    assert z.testzip() is None
    names=z.namelist()
    assert 'N6exact/trial1.npz' in names and 'results/pilot_interval.csv' in names
    assert all('..' not in n for n in names)
    print('zip entries',len(names),'size',out.stat().st_size)

