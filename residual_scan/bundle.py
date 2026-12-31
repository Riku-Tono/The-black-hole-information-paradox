"""Bundle the raw arrays needed to reaggregate, source files and checked outputs."""
from pathlib import Path
import zipfile
here=Path(__file__).resolve().parent
root=here.parent
dst=here/'results'/'residual_reproduction.zip'
paths=[]
def include(folder,names):
    for n in names.split():
        f=root/folder/n
        assert f.is_file(),f
        paths.append(f)
include('residual_scan','note_template.md note.py scan.py plot_residual.py README_ja.md bundle.py')
include('residual_scan/results/pilot4','residual_proof.html residual_proof.md residual.png residual.csv slopes.csv pilots.csv trial_data.csv theme.css')
include('residual_trials','extend.py sectors.py trial2.npz trial3.npz quadratic.csv')
include('haar_scaling','model.md theme.css projection.py engine.py moments.py results/projection.csv data/extra_N5.npz')
include('N6exact','README_ja.md reference.py run6.py inspect_scores.py compact.cpp verify.cpp verify.cmd build.cmd reference45.npz trial0.npz trial1.npz')
for n in range(2,6):
    include('haar_scaling',f'data/full_N{n}.npz')
    include('size_scan',f'data/n{n}_m{n}.npz')
with zipfile.ZipFile(dst,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
    for p in paths:
        z.write(p,p.relative_to(root).as_posix())
    z.writestr('README.md','# 全手順を最適化したときの残差\n\n[図・数式入りの解析ノート](residual_scan/results/pilot4/residual_proof.html) と [再集計手順](residual_scan/README_ja.md) を参照してください。既存の標本と今回の追加標本を含みます。再集計と数式検算にコンパイルは必要ありません。\n')
with zipfile.ZipFile(dst) as z:
    assert z.testzip() is None
    assert all(z.read(p.relative_to(root).as_posix())==p.read_bytes() for p in paths)
    print('Verified files:',len(z.namelist()),'bytes:',dst.stat().st_size)
