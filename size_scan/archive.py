"""Bundle the source, fidelity data and rendered outputs. Excludes local build files."""
from pathlib import Path
import zipfile
from io import BytesIO
import numpy as np
import json

def main():
    dst=Path('output/HP_size_reproduction.zip')
    paths=[Path(s) for s in ('README.md','engine.py','stabilizer.cpp','run.py','audit.py','validate_direct.py','check_counts.py',
          'audit.json','summarize.py','report.py','overview.py','data/prior80.npz',
          'output/pdf/HP_size_scaling.pdf','output/HP_size_summary.csv','output/HP_size_thresholds.csv',
          'output/HP_size_intervals.csv','output/HP_size_overview.png')]
    for n in range(2,9):
        m=n if n<=5 else 3
        paths.append(Path(f'data/n{n}_m{m}.npz'))
    assert all(p.is_file() and p.stat().st_size>0 for p in paths)
    stats=json.loads(Path('audit.json').read_text(encoding='utf8'))
    assert len(stats)==10 and max(r['max_abs_error'] for r in stats.values())<1.e-12
    with zipfile.ZipFile(dst,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for p in paths:z.write(p,p.as_posix())
    with zipfile.ZipFile(dst) as z:
        assert z.testzip() is None
        assert set(z.namelist())=={p.as_posix() for p in paths}
        for p in paths:assert p.read_bytes()==z.read(p.as_posix())
        for n in range(2,9):
            m=n if n<=5 else 3
            with np.load(BytesIO(z.read(f'data/n{n}_m{m}.npz'))) as d:
                assert d['scores'].shape==([0,0,50000,50000,20000,1000,10000,5000,2000][n],n,2)
                assert d['max_unitarity_error']<1e-11
                print(n,m,d['scores'].shape,d['max_unitarity_error'])
    print('archive verified',len(paths),'files',dst.stat().st_size,'bytes')
if __name__=='__main__':main()

